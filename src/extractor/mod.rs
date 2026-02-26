pub mod cli;
pub mod processor;
pub mod types;

use anyhow::{Context, Result};
use clap::Parser;
use crossbeam::channel;
use indicatif::{ProgressBar, ProgressStyle};
use needletail::parse_fastx_file;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use std::thread;

use crate::extractor::cli::{Args, Region};
use crate::extractor::processor::process_batch;
use crate::extractor::types::{PackedBatch, ProcessedBatch};

pub fn run() -> Result<()> {
    // Parse command line arguments
    let args = Args::parse();

    // Save paths for later use
    let input_path = args.input.clone();
    let output_path = args.output.clone();

    // Check if output needs gzip compression
    let is_output_gzipped = output_path.extension().map_or(false, |ext| ext == "gz");

    let n_threads = args.threads.max(1);

    // Parse regions
    let regions: Vec<Region> = args
        .regions
        .split(',')
        .map(Region::parse)
        .collect::<Result<_>>()?;

    // Statistics
    let total_records = Arc::new(AtomicUsize::new(0));
    let processed_records = Arc::new(AtomicUsize::new(0));

    // Create progress bar
    let progress_bar = ProgressBar::new_spinner();
    progress_bar.set_style(
        ProgressStyle::default_spinner()
            .template(
                "{spinner:.green} [{elapsed_precise}] {pos} ({per_sec}, {elapsed_precise}) {msg}",
            )
            .unwrap()
            .progress_chars("#>-"),
    );
    progress_bar.enable_steady_tick(std::time::Duration::from_millis(100));

    progress_bar.println("Extracting regions:");
    for (i, region) in regions.iter().enumerate() {
        progress_bar.println(format!(
            "  Region {}: {}:{}",
            i + 1,
            region.start + 1,
            region.end
        ));
    }
    progress_bar.println("Processing FASTQ file...");

    // 动态 BUFFER_SIZE，保证流水线充分流动同时通过背压控制内存
    let buffer_size = n_threads * 2 + 4;
    let (batch_sender, batch_receiver) = channel::bounded::<PackedBatch>(buffer_size);

    // Create channel for sending processed results
    let (result_sender, result_receiver) = channel::bounded::<ProcessedBatch>(buffer_size);

    // Create channel for termination signal
    let (done_sender, done_receiver) = channel::bounded::<()>(1);

    // Shared reference to regions
    let regions_arc = Arc::new(regions);

    // Start processing threads
    let processing_thread_count = n_threads;
    let processing_regions = regions_arc.clone();

    // Create multiple processing threads
    let mut processing_threads = Vec::new();
    for _ in 0..processing_thread_count {
        let batch_receiver = batch_receiver.clone();
        let result_sender = result_sender.clone();
        let regions = processing_regions.clone();

        let thread = thread::spawn(move || {
            while let Ok(batch) = batch_receiver.recv() {
                // Use the process function
                match process_batch(batch, &regions, is_output_gzipped) {
                    Ok(processed_batch) => {
                        if result_sender.send(processed_batch).is_err() {
                            break;
                        }
                    }
                    Err(e) => {
                        eprintln!("Error processing batch: {:?}", e);
                        break;
                    }
                }
            }
        });

        processing_threads.push(thread);
    }

    // Start writer thread
    let writer_thread = {
        let progress_bar = progress_bar.clone();
        let total_records = total_records.clone();
        let processed_records = processed_records.clone();
        let done_sender = done_sender.clone();
        let output_path = output_path.clone();

        thread::spawn(move || -> Result<()> {
            // Create output file
            let output_file = File::create(&output_path)
                .with_context(|| format!("Failed to create output file: {:?}", output_path))?;

            // 使用 4MB 写入缓冲，减少系统调用次数
            let mut writer = BufWriter::with_capacity(4 * 1024 * 1024, output_file);

            // Buffer for maintaining batch order
            let mut pending_batches = std::collections::BTreeMap::new();
            let mut next_batch_index = 0;

            loop {
                match result_receiver.recv() {
                    Ok(batch) => {
                        // Add to pending batches
                        pending_batches.insert(batch.batch_index, batch);

                        // Write all batches that can be written in order
                        while let Some(batch) = pending_batches.remove(&next_batch_index) {
                            writer.write_all(&batch.data)?;

                            let local_count = batch.record_count;

                            // 一次性更新计数器，减少原子操作
                            processed_records.fetch_add(local_count, Ordering::Relaxed);

                            let processed = processed_records.load(Ordering::Relaxed);
                            if processed % 10000 == 0 {
                                progress_bar.set_message(format!(
                                    "Processed {}/{} records",
                                    processed,
                                    total_records.load(Ordering::Relaxed)
                                ));
                                progress_bar.set_position(processed as u64);
                            }

                            next_batch_index += 1;
                        }
                    }
                    Err(_) => {
                        // Channel closed, BTreeMap 本身有序，into_values() 直接升序输出
                        for batch in pending_batches.into_values() {
                            writer.write_all(&batch.data)?;
                            processed_records.fetch_add(batch.record_count, Ordering::Relaxed);
                        }
                        break;
                    }
                }
            }

            // Ensure all buffered data is written
            writer.flush()?;

            // Notify main thread of completion
            let _ = done_sender.send(());

            Ok(())
        })
    };

    // Reader thread (main thread)

    // needletail transparently handles both .gz and plain FASTQ
    let mut fastq_reader = parse_fastx_file(&input_path)
        .with_context(|| format!("Failed to open input file: {:?}", input_path))?;

    let mut batch_index = 0;
    const BATCH_SIZE: usize = 100_000;
    let mut current_batch = PackedBatch::with_capacity(batch_index, BATCH_SIZE);
    let mut record_count = 0;

    while let Some(record) = fastq_reader.next() {
        let record =
            record.with_context(|| format!("Failed to read FASTQ record {}", record_count + 1))?;

        current_batch.push(
            record.id(),
            record.seq().as_ref(),
            record.qual().unwrap_or(&[]),
        );
        record_count += 1;

        if current_batch.record_count >= BATCH_SIZE {
            let next_batch = PackedBatch::with_capacity(batch_index + 1, BATCH_SIZE);
            let batch = std::mem::replace(&mut current_batch, next_batch);

            total_records.fetch_add(BATCH_SIZE, Ordering::Relaxed);

            match batch_sender.send(batch) {
                Ok(_) => {
                    batch_index += 1;
                }
                Err(_) => {
                    break;
                }
            }
        }
    }

    // Send last incomplete batch
    if !current_batch.is_empty() {
        total_records.fetch_add(current_batch.record_count, Ordering::Relaxed);
        let _ = batch_sender.send(current_batch);
    }

    // Close sender channel to notify processing threads no more batches
    drop(batch_sender);

    // Wait for all processing threads to complete
    for thread in processing_threads {
        let _ = thread.join();
    }

    // Wait for writer thread to complete
    drop(result_sender);
    match done_receiver.recv() {
        Ok(_) => {
            if let Err(e) = writer_thread.join() {
                eprintln!("Writer thread terminated abnormally: {:?}", e);
            }
        }
        Err(_) => {
            eprintln!("Writer thread terminated abnormally");
        }
    }

    let total = total_records.load(Ordering::Relaxed);
    progress_bar.finish_with_message(format!("Done! Processed {} records", total));

    println!("Results saved to: {:?}", output_path);
    println!("Statistics:");
    println!("  Total records processed: {}", total);
    println!("  Number of regions extracted: {}", regions_arc.len());

    Ok(())
}
