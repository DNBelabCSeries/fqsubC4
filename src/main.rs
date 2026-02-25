use anyhow::{Context, Result};
use clap::Parser;
use crossbeam::channel;
use flate2::write::GzEncoder;
use flate2::Compression;
use indicatif::{ProgressBar, ProgressStyle};
use mimalloc::MiMalloc;
use needletail::parse_fastx_file;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use std::thread;

#[global_allocator]
static GLOBAL: MiMalloc = MiMalloc;

/// Extracts regions from FASTQ sequences
#[derive(Parser, Debug)]
#[clap(author, version, about, long_about = None)]
struct Args {
    /// Path to input FASTQ file (supports both uncompressed and gzipped formats)
    ///
    /// Supported formats: .fq, .fastq, .fq.gz, .fastq.gz
    #[clap(short, long, value_parser, value_name = "FILE")]
    input: PathBuf,

    /// Path to output FASTQ file （output will be automatically compressed if filename ends with .gz）
    ///
    /// GZIP compression will significantly reduce processing speed
    #[clap(short, long, value_parser, value_name = "FILE")]
    output: PathBuf,

    /// Comma-separated regions in format start:end (e.g., 7:16,23:32,38:47)
    ///
    /// Positions are 1-based (first base is position 1)
    #[clap(short, long, value_parser, value_name = "REGIONS")]
    regions: String,

    /// Number of threads to use for parallel processing
    #[clap(short, long, value_parser, default_value_t = num_cpus::get())]
    threads: usize,
}

#[derive(Debug, Clone)]
struct Region {
    start: usize,
    end: usize,
}

impl Region {
    fn parse(s: &str) -> Result<Self> {
        let parts: Vec<&str> = s.split(':').collect();
        if parts.len() != 2 {
            anyhow::bail!("Invalid region format: {}", s);
        }

        let start = parts[0]
            .parse::<usize>()
            .with_context(|| format!("Failed to parse start position: {}", parts[0]))?;
        let end = parts[1]
            .parse::<usize>()
            .with_context(|| format!("Failed to parse end position: {}", parts[1]))?;

        if start >= end {
            anyhow::bail!(
                "Start position must be less than end position: {}:{}",
                start,
                end
            );
        }

        // Fastq positions are 1-based, but we'll use 0-based internally
        Ok(Region {
            start: start - 1,
            end,
        })
    }
}

#[derive(Debug, Clone)]
struct FastqRecord {
    id: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
}

#[derive(Debug, Clone)]
struct RecordBatch {
    records: Vec<FastqRecord>,
    batch_index: usize,
}

// Struct to hold a batch of processed records
struct ProcessedBatch {
    data: Vec<u8>,       // Compressed or raw data
    record_count: usize, // Number of records in this batch (for statistics)
    batch_index: usize,
}

fn process_batch(batch: RecordBatch, regions: &[Region], compress: bool) -> Result<ProcessedBatch> {
    let estimated_size = batch.records.len() * 150;
    let mut raw_buffer = Vec::with_capacity(estimated_size);
    let record_count = batch.records.len();

    for record in &batch.records {
        let seq = &record.seq;
        let qual = &record.qual;

        raw_buffer.push(b'@');
        raw_buffer.extend_from_slice(&record.id);
        raw_buffer.push(b'\n');

        for region in regions {
            let end = seq.len().min(region.end);
            if region.start < end {
                raw_buffer.extend_from_slice(&seq[region.start..end]);
            }
        }
        raw_buffer.extend_from_slice(b"\n+\n");

        for region in regions {
            let end = qual.len().min(region.end);
            if region.start < end {
                raw_buffer.extend_from_slice(&qual[region.start..end]);
            }
        }
        raw_buffer.push(b'\n');
    }

    // Compress if needed — use fast (level 1) for best speed/size tradeoff
    let final_data = if compress {
        let mut encoder = GzEncoder::new(
            Vec::with_capacity(raw_buffer.len() / 2),
            Compression::fast(),
        );
        encoder.write_all(&raw_buffer)?;
        encoder.finish()?
    } else {
        raw_buffer
    };

    Ok(ProcessedBatch {
        data: final_data,
        record_count,
        batch_index: batch.batch_index,
    })
}

fn main() -> Result<()> {
    // Initialize logger
    env_logger::init();

    // Parse command line arguments
    let args = Args::parse();

    // Save paths for later use
    let input_path = args.input.clone();
    let output_path = args.output.clone();

    // Check if output needs gzip compression
    let is_output_gzipped = output_path.extension().map_or(false, |ext| ext == "gz");

    // Set up thread pool
    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build_global()
        .unwrap();

    // println!("Using {} threads for parallel processing", args.threads);

    // Parse regions
    let regions: Vec<Region> = args
        .regions
        .split(',')
        .map(Region::parse)
        .collect::<Result<_>>()?;

    // Region info is printed after spinner creation below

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

    // Create channel for sending record batches
    const BUFFER_SIZE: usize = 500;
    let (batch_sender, batch_receiver) = channel::bounded::<RecordBatch>(BUFFER_SIZE);

    // Create channel for sending processed results
    let (result_sender, result_receiver) = channel::bounded::<ProcessedBatch>(BUFFER_SIZE);

    // Create channel for termination signal
    let (done_sender, done_receiver) = channel::bounded::<()>(1);

    // Shared reference to regions
    let regions_arc = Arc::new(regions);

    // Start processing threads
    let processing_thread_count = args.threads;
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

            // Writer thread ONLY writes raw bytes now.
            // Compression is handled by workers.
            let mut writer = BufWriter::new(output_file);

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
                        // Channel closed, check if all batches are written
                        if pending_batches.is_empty() {
                            break;
                        }

                        // Write any remaining batches (in order)
                        let mut batch_indexes: Vec<usize> =
                            pending_batches.keys().cloned().collect();
                        batch_indexes.sort();

                        for idx in batch_indexes {
                            if let Some(batch) = pending_batches.remove(&idx) {
                                writer.write_all(&batch.data)?;
                                processed_records.fetch_add(batch.record_count, Ordering::Relaxed);
                            }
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
    let mut current_batch: Vec<FastqRecord> = Vec::with_capacity(BATCH_SIZE);
    let mut record_count = 0;

    while let Some(record) = fastq_reader.next() {
        let record =
            record.with_context(|| format!("Failed to read FASTQ record {}", record_count + 1))?;

        current_batch.push(FastqRecord {
            id: record.id().to_vec(),
            seq: record.seq().to_vec(),
            qual: record.qual().unwrap_or(&[]).to_vec(),
        });
        record_count += 1;
        total_records.fetch_add(1, Ordering::Relaxed);

        if current_batch.len() >= BATCH_SIZE {
            // 使用 mem::take 代替 clone 和 clear
            let batch = RecordBatch {
                records: std::mem::take(&mut current_batch),
                batch_index,
            };

            current_batch = Vec::with_capacity(BATCH_SIZE);

            match batch_sender.send(batch) {
                Ok(_) => {
                    batch_index += 1;
                }
                Err(_) => {
                    break;
                }
            }
        }

        // 减少进度更新频率
        if record_count % 500000 == 0 {
            progress_bar.set_message(format!("Read {} records", record_count));
            progress_bar.set_position(record_count as u64);
        }
    }

    // Send last incomplete batch
    if !current_batch.is_empty() {
        let batch = RecordBatch {
            records: current_batch,
            batch_index,
        };

        let _ = batch_sender.send(batch);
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

    let total = total_records.load(Ordering::SeqCst);
    progress_bar.finish_with_message(format!("Done! Processed {} records", total));

    println!("Results saved to: {:?}", output_path);
    println!("Statistics:");
    println!("  Total records processed: {}", total);
    println!("  Number of regions extracted: {}", regions_arc.len());

    Ok(())
}
