pub mod cli;
mod paired;
pub mod presets;
pub mod processor;
pub mod types;

use anyhow::{Context, Result};
use clap::Parser;
use crossbeam::channel;
use flate2::bufread::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use indicatif::{MultiProgress, ProgressBar, ProgressStyle};
use libdeflater::{CompressionLvl, Compressor};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufReader, BufWriter, Write};
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use std::thread;

use crate::batch::{is_gzip_file, FastqChunkReader, RawChunk, RAW_CHUNK_SIZE};
use crate::extractor::cli::{validate_paired_outputs, validate_paths, Args, IoMode};
use crate::extractor::paired::validate_pairs;
use crate::extractor::presets::{
    detect_dark_reaction, parse_regions, preset_regions, DetectionOutcome, LibraryType, ReadEnd,
    Region,
};
use crate::extractor::processor::process_chunk;
use crate::extractor::types::ProcessedBatch;

/// Copy/re-encode a FASTQ file when no region cutting is needed (e.g., R2 in cDNA/VDJ or dark-reaction end).
pub fn passthrough_copy(input: &Path, output: &Path, compression_level: u32) -> Result<()> {
    validate_paths(&[input], &[output])?;
    let in_gz = is_gzip_file(input)?;
    let out_gz = output
        .extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"));

    if in_gz == out_gz {
        std::fs::copy(input, output).with_context(|| {
            format!("Failed to copy {} to {}", input.display(), output.display())
        })?;
        return Ok(());
    }

    let in_file =
        File::open(input).with_context(|| format!("Failed to open {}", input.display()))?;
    let mut reader = BufReader::with_capacity(2 * 1024 * 1024, in_file);
    let out_file =
        File::create(output).with_context(|| format!("Failed to create {}", output.display()))?;
    let mut writer = BufWriter::with_capacity(4 * 1024 * 1024, out_file);

    if !in_gz && out_gz {
        let mut encoder = GzEncoder::new(writer, Compression::new(compression_level));
        std::io::copy(&mut reader, &mut encoder)?;
        encoder.finish()?.flush()?;
    } else {
        let mut decoder = MultiGzDecoder::new(reader);
        std::io::copy(&mut decoder, &mut writer)?;
        writer.flush()?;
    }

    Ok(())
}

/// Extract specified regions from `input` and write to `output` (or stdout if `output == "-"`).
pub fn extract_file(
    input: &Path,
    output: &Path,
    regions: &[Region],
    n_threads: usize,
    compression_level: u32,
    multi_progress: Option<&MultiProgress>,
) -> Result<usize> {
    let is_stdout = output == Path::new("-");
    if !is_stdout {
        validate_paths(&[input], &[output])?;
    }
    let mut chunk_reader = FastqChunkReader::from_path(input)?;
    let n_threads = n_threads.max(1);
    let is_output_gzipped = !is_stdout
        && output
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"));

    let total_records = Arc::new(AtomicUsize::new(0));
    let processed_records = Arc::new(AtomicUsize::new(0));

    let pb = ProgressBar::new_spinner();
    let progress_bar = match multi_progress {
        Some(mp) => mp.add(pb),
        None => pb,
    };
    progress_bar.set_style(
        ProgressStyle::default_spinner()
            .template("{spinner:.green} [{elapsed_precise}] {pos} ({per_sec}) {msg}")
            .unwrap()
            .progress_chars("#>-"),
    );
    progress_bar.enable_steady_tick(std::time::Duration::from_millis(100));

    progress_bar.println(format!(
        "Extracting regions from {} -> {}:",
        input.display(),
        if is_stdout {
            "stdout".to_string()
        } else {
            output.display().to_string()
        }
    ));
    for (i, region) in regions.iter().enumerate() {
        progress_bar.println(format!("  Region {}: {}", i + 1, region));
    }

    let buffer_size = n_threads * 2 + 4;
    let (chunk_sender, chunk_receiver) = channel::bounded::<RawChunk>(buffer_size);
    let (result_sender, result_receiver) = channel::bounded::<ProcessedBatch>(buffer_size);
    let (pool_sender, pool_receiver) = channel::bounded::<RawChunk>(buffer_size);

    for _ in 0..buffer_size {
        let _ = pool_sender.send(RawChunk::with_capacity(RAW_CHUNK_SIZE + 64 * 1024));
    }

    let regions_arc = Arc::new(regions.to_vec());
    let comp_lvl = CompressionLvl::new(compression_level as i32)
        .map_err(|e| anyhow::anyhow!("Invalid compression level {}: {:?}", compression_level, e))?;

    let mut processing_threads = Vec::with_capacity(n_threads);
    for _ in 0..n_threads {
        let chunk_receiver = chunk_receiver.clone();
        let result_sender = result_sender.clone();
        let pool_sender = pool_sender.clone();
        let regions = regions_arc.clone();

        let handle = thread::spawn(move || -> Result<()> {
            let mut scratch = Vec::new();
            let mut compressor = if is_output_gzipped {
                Some(Compressor::new(comp_lvl))
            } else {
                None
            };
            while let Ok(mut chunk) = chunk_receiver.recv() {
                let processed = process_chunk(&chunk, &regions, &mut scratch, &mut compressor)?;
                chunk.clear();
                let _ = pool_sender.send(chunk);
                if result_sender.send(processed).is_err() {
                    break;
                }
            }
            Ok(())
        });

        processing_threads.push(handle);
    }
    drop(chunk_receiver);
    drop(pool_sender);
    drop(result_sender);

    let writer_thread = {
        let progress_bar = progress_bar.clone();
        let total_records = total_records.clone();
        let processed_records = processed_records.clone();
        let output_path = output.to_path_buf();

        thread::spawn(move || -> Result<()> {
            let mut writer: BufWriter<Box<dyn Write + Send>> = if is_stdout {
                BufWriter::with_capacity(4 * 1024 * 1024, Box::new(std::io::stdout()))
            } else {
                let output_file = File::create(&output_path)
                    .with_context(|| format!("Failed to create output file: {:?}", output_path))?;
                BufWriter::with_capacity(4 * 1024 * 1024, Box::new(output_file))
            };

            let mut pending_batches = BTreeMap::new();
            let mut next_batch_index = 0;

            while let Ok(batch) = result_receiver.recv() {
                pending_batches.insert(batch.batch_index, batch);

                while let Some(batch) = pending_batches.remove(&next_batch_index) {
                    writer.write_all(&batch.data)?;
                    let processed = processed_records
                        .fetch_add(batch.record_count, Ordering::Relaxed)
                        + batch.record_count;
                    progress_bar.set_position(processed as u64);
                    progress_bar.set_message(format!(
                        "Processed {}/{} records",
                        processed,
                        total_records.load(Ordering::Relaxed)
                    ));
                    next_batch_index += 1;
                }
            }

            for batch in pending_batches.into_values() {
                writer.write_all(&batch.data)?;
                processed_records.fetch_add(batch.record_count, Ordering::Relaxed);
            }

            if is_output_gzipped && processed_records.load(Ordering::Relaxed) == 0 {
                GzEncoder::new(&mut writer, Compression::new(compression_level)).finish()?;
            }
            writer.flush()?;
            Ok(())
        })
    };

    let mut read_error: Option<anyhow::Error> = None;

    loop {
        let buf = pool_receiver
            .recv()
            .unwrap_or_else(|_| RawChunk::with_capacity(RAW_CHUNK_SIZE + 64 * 1024));
        match chunk_reader.next_chunk(buf, None) {
            Ok(Some(chunk)) => {
                total_records.fetch_add(chunk.record_count, Ordering::Relaxed);
                if chunk_sender.send(chunk).is_err() {
                    break;
                }
            }
            Ok(None) => break,
            Err(e) => {
                read_error = Some(e);
                break;
            }
        }
    }

    drop(chunk_sender);

    let mut worker_error: Option<anyhow::Error> = None;
    for handle in processing_threads {
        match handle.join() {
            Ok(Ok(())) => {}
            Ok(Err(e)) => {
                if worker_error.is_none() {
                    worker_error = Some(e);
                }
            }
            Err(_) => {
                if worker_error.is_none() {
                    worker_error = Some(anyhow::anyhow!("Worker thread panicked"));
                }
            }
        }
    }

    let writer_result = writer_thread
        .join()
        .map_err(|_| anyhow::anyhow!("Writer thread panicked"))?;

    if let Some(e) = read_error {
        progress_bar.abandon();
        return Err(e);
    }
    if let Some(e) = worker_error {
        progress_bar.abandon();
        return Err(e);
    }
    writer_result?;

    let total = total_records.load(Ordering::Relaxed);
    progress_bar.finish_with_message(format!("Done! Processed {} records", total));
    Ok(total)
}

enum EndAction {
    Cut(Vec<Region>),
    Passthrough(String),
}

fn resolve_preset_end_action(
    path: &Path,
    lib_type: LibraryType,
    read_end: ReadEnd,
    force: bool,
    detect_reads: usize,
) -> Result<EndAction> {
    let Some(regions) = preset_regions(lib_type, read_end) else {
        return Ok(EndAction::Passthrough(format!(
            "{} {} does not require cutting",
            lib_type, read_end
        )));
    };

    if force {
        return Ok(EndAction::Cut(regions));
    }

    let report = detect_dark_reaction(path, lib_type, read_end, detect_reads)?;
    match report.outcome {
        DetectionOutcome::NonDark => Ok(EndAction::Cut(regions)),
        DetectionOutcome::Dark => Ok(EndAction::Passthrough(format!(
            "{} {} is already dark-reaction (dark={}/{}, non_dark={}, other={})",
            lib_type,
            read_end,
            report.dark_count,
            report.sampled,
            report.non_dark_count,
            report.other_count
        ))),
        DetectionOutcome::Unknown => {
            eprintln!(
                "Warning: could not confidently classify {} {} in {} (sampled={}, dark={}, non_dark={}, other={}); proceeding with preset cut.",
                lib_type,
                read_end,
                path.display(),
                report.sampled,
                report.dark_count,
                report.non_dark_count,
                report.other_count
            );
            Ok(EndAction::Cut(regions))
        }
    }
}

pub fn run() -> Result<()> {
    let args = Args::parse();
    let io_mode = args.validate()?;
    let n_threads = args.threads.max(1);

    match io_mode {
        IoMode::Single { input, output } => {
            let is_stdout = output == Path::new("-");
            let regions = if let Some(lib_type) = args.lib_type {
                match resolve_preset_end_action(
                    input,
                    lib_type,
                    args.read,
                    args.force,
                    args.detect_reads,
                )? {
                    EndAction::Cut(regions) => regions,
                    EndAction::Passthrough(reason) => {
                        if preset_regions(lib_type, args.read).is_none() {
                            anyhow::bail!("{}; no output written in single-end mode", reason);
                        }
                        anyhow::bail!("{}; refusing to cut. Pass --force to override.", reason);
                    }
                }
            } else {
                parse_regions(args.regions.as_deref().unwrap())?
            };

            let total = extract_file(
                input,
                output,
                &regions,
                n_threads,
                args.compression_level,
                None,
            )?;
            if is_stdout {
                eprintln!("Results written to stdout");
                eprintln!("Statistics:");
                eprintln!("  Total records processed: {}", total);
                eprintln!("  Number of regions extracted: {}", regions.len());
            } else {
                println!("Results saved to: {:?}", output);
                println!("Statistics:");
                println!("  Total records processed: {}", total);
                println!("  Number of regions extracted: {}", regions.len());
            }
        }
        IoMode::Paired {
            input1,
            input2,
            out1,
            out2,
        } => {
            let (action1, action2) = if let Some(lib_type) = args.lib_type {
                let a1 = resolve_preset_end_action(
                    input1,
                    lib_type,
                    ReadEnd::R1,
                    args.force,
                    args.detect_reads,
                )?;
                let a2 = resolve_preset_end_action(
                    input2,
                    lib_type,
                    ReadEnd::R2,
                    args.force,
                    args.detect_reads,
                )?;

                if let (EndAction::Passthrough(r1_reason), EndAction::Passthrough(r2_reason)) =
                    (&a1, &a2)
                {
                    if !args.force {
                        anyhow::bail!(
                            "Neither R1 nor R2 requires cutting (R1: {}; R2: {}). Pass --force to override.",
                            r1_reason,
                            r2_reason
                        );
                    }
                }
                (a1, a2)
            } else {
                let regions1 = parse_regions(args.regions.as_deref().unwrap())?;
                let a2 = if let Some(ref reg2_str) = args.regions2 {
                    EndAction::Cut(parse_regions(reg2_str)?)
                } else {
                    EndAction::Passthrough("no --regions2 specified".to_string())
                };
                (EndAction::Cut(regions1), a2)
            };

            let pair_limit = (!args.check_all_pairs).then_some(args.detect_reads);
            validate_pairs(input1, input2, pair_limit)?;
            validate_paired_outputs([input1, input2], [out1, out2])?;

            let (threads1, threads2) = match (&action1, &action2) {
                (EndAction::Cut(_), EndAction::Cut(_)) => {
                    let t1 = (n_threads / 2).max(1);
                    let t2 = (n_threads - t1).max(1);
                    (t1, t2)
                }
                (EndAction::Cut(_), EndAction::Passthrough(_)) => (n_threads, 1),
                (EndAction::Passthrough(_), EndAction::Cut(_)) => (1, n_threads),
                (EndAction::Passthrough(_), EndAction::Passthrough(_)) => (1, 1),
            };

            let mp = MultiProgress::new();
            let comp_level = args.compression_level;

            let (res1, res2) = thread::scope(|s| {
                let h1 = s.spawn(|| -> Result<Option<usize>> {
                    match &action1 {
                        EndAction::Cut(regions) => {
                            let total = extract_file(
                                input1,
                                out1,
                                regions,
                                threads1,
                                comp_level,
                                Some(&mp),
                            )?;
                            Ok(Some(total))
                        }
                        EndAction::Passthrough(reason) => {
                            mp.println(format!(
                                "R1 passthrough ({}): {:?} -> {:?}",
                                reason, input1, out1
                            ))?;
                            passthrough_copy(input1, out1, comp_level)?;
                            Ok(None)
                        }
                    }
                });

                let h2 = s.spawn(|| -> Result<Option<usize>> {
                    match &action2 {
                        EndAction::Cut(regions) => {
                            let total = extract_file(
                                input2,
                                out2,
                                regions,
                                threads2,
                                comp_level,
                                Some(&mp),
                            )?;
                            Ok(Some(total))
                        }
                        EndAction::Passthrough(reason) => {
                            mp.println(format!(
                                "R2 passthrough ({}): {:?} -> {:?}",
                                reason, input2, out2
                            ))?;
                            passthrough_copy(input2, out2, comp_level)?;
                            Ok(None)
                        }
                    }
                });

                let r1 = h1
                    .join()
                    .map_err(|_| anyhow::anyhow!("R1 processing thread panicked"))?;
                let r2 = h2
                    .join()
                    .map_err(|_| anyhow::anyhow!("R2 processing thread panicked"))?;
                Ok::<_, anyhow::Error>((r1, r2))
            })?;

            if let Some(total1) = res1? {
                println!("R1 saved to: {:?} ({} records)", out1, total1);
            }
            if let Some(total2) = res2? {
                println!("R2 saved to: {:?} ({} records)", out2, total2);
            }
        }
    }

    Ok(())
}
