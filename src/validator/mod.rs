pub mod cli;
pub mod processor;
pub mod types;

use anyhow::Result;
use clap::Parser;
use crossbeam::channel;
use indicatif::{ProgressBar, ProgressStyle};
use std::path::Path;
use std::thread;
use std::time::Instant;

use crate::batch::{FastqChunkReader, RawChunk, RAW_CHUNK_SIZE};
use crate::validator::cli::Args;
use crate::validator::processor::{phred_table, process_chunk};
use crate::validator::types::BatchStats;

const MAX_ERRORS: usize = 20;

pub fn verify_file(
    file_path: &str,
    n_threads: usize,
    expected_len: Option<usize>,
    max_records: usize,
) -> Result<()> {
    let n_threads = n_threads.max(1);
    println!("\n>>> [{}] Verifying...", file_path);

    let buffer_size = n_threads + 2;
    let (chunk_tx, chunk_rx) = channel::bounded::<RawChunk>(buffer_size);
    let (stats_tx, stats_rx) = channel::bounded::<BatchStats>(n_threads * 4);
    let (pool_tx, pool_rx) = channel::bounded::<RawChunk>(buffer_size);

    for _ in 0..buffer_size {
        let _ = pool_tx.send(RawChunk::with_capacity(RAW_CHUNK_SIZE + 64 * 1024));
    }

    let pb = ProgressBar::new_spinner();
    pb.set_style(
        ProgressStyle::default_spinner()
            .template("{spinner:.green} [{elapsed_precise}] {pos} reads ({per_sec}) {msg}")
            .unwrap(),
    );
    pb.enable_steady_tick(std::time::Duration::from_millis(100));

    let mut workers = Vec::with_capacity(n_threads);
    for _ in 0..n_threads {
        let rx = chunk_rx.clone();
        let tx = stats_tx.clone();
        let p_tx = pool_tx.clone();
        workers.push(thread::spawn(move || {
            while let Ok(mut chunk) = rx.recv() {
                let stats = process_chunk(&chunk, expected_len, MAX_ERRORS);
                chunk.clear();
                let _ = p_tx.send(chunk);
                let _ = tx.send(stats);
            }
        }));
    }
    drop(chunk_rx);
    drop(pool_tx);
    drop(stats_tx);

    let merger = thread::spawn(move || {
        let mut global = BatchStats::new();
        while let Ok(s) = stats_rx.recv() {
            global.merge(s, MAX_ERRORS);
        }
        global
    });

    let start = Instant::now();
    let mut reader = FastqChunkReader::from_path(Path::new(file_path))?;

    let mut total_sent: usize = 0;
    let mut parse_error: Option<anyhow::Error> = None;

    while total_sent < max_records {
        let remaining = max_records - total_sent;
        let buf = pool_rx
            .recv()
            .unwrap_or_else(|_| RawChunk::with_capacity(RAW_CHUNK_SIZE + 64 * 1024));
        match reader.next_chunk(buf, Some(remaining)) {
            Ok(Some(chunk)) => {
                total_sent += chunk.record_count;
                pb.set_position(total_sent as u64);
                if chunk_tx.send(chunk).is_err() {
                    break;
                }
            }
            Ok(None) => break,
            Err(e) => {
                parse_error = Some(e);
                break;
            }
        }
    }

    drop(chunk_tx);
    for w in workers {
        let _ = w.join();
    }

    let stats = merger.join().expect("merger thread panicked");
    let elapsed = start.elapsed();
    pb.finish_and_clear();

    if let Some(err) = parse_error {
        return Err(err);
    }

    let record_count = stats.record_count;
    let sorted_lengths = stats.sorted_length_counts();
    let is_uniform = sorted_lengths.len() == 1;

    let avg_len = if record_count > 0 {
        stats.total_bases as f64 / record_count as f64
    } else {
        0.0
    };

    let avg_qual = stats.avg_qual(phred_table());
    let q30_bases = stats.q30_bases();
    let q30_pct = if stats.total_bases > 0 {
        q30_bases as f64 / stats.total_bases as f64 * 100.0
    } else {
        0.0
    };

    let rate = if elapsed.as_secs_f64() > 0.0 {
        record_count as f64 / elapsed.as_secs_f64()
    } else {
        0.0
    };

    println!();
    println!("══════════════════════════════════════════");
    println!(" FASTQ Validation Report");
    println!("══════════════════════════════════════════");
    println!("  File             : {}", file_path);
    println!("  Total reads      : {}", record_count);
    println!("  Total bases      : {} bp", stats.total_bases);
    println!(
        "  Min read length  : {} bp",
        if record_count > 0 { stats.min_len } else { 0 }
    );
    println!("  Max read length  : {} bp", stats.max_len);
    println!("  Avg read length  : {:.1} bp", avg_len);
    println!(
        "  Uniform length   : {}",
        if is_uniform { "YES ✓" } else { "NO  ✗" }
    );
    println!("  Avg quality (Q)  : {:.2}", avg_qual);
    println!(
        "  Q30 bases        : {} / {} ({:.1}%)",
        q30_bases, stats.total_bases, q30_pct
    );
    println!("  Processing time  : {:.2?}", elapsed);
    println!("  Processing rate  : {:.0} reads/sec", rate);

    if !is_uniform && !sorted_lengths.is_empty() && sorted_lengths.len() <= 15 {
        println!();
        println!("  Length distribution:");
        for (len, cnt) in sorted_lengths {
            println!("    {:>6} bp : {} reads", len, cnt);
        }
    }

    println!();
    if stats.total_errors == 0 {
        println!("  Validation       : PASSED ✓  (no errors found)");
    } else {
        println!(
            "  Validation       : FAILED ✗  ({} error(s){})",
            stats.total_errors,
            if stats.total_errors as usize > stats.errors.len() {
                format!(", first {} shown", stats.errors.len())
            } else {
                String::new()
            }
        );
        println!();
        for e in &stats.errors {
            println!("    ✗ {}", e);
        }
        anyhow::bail!("Validation failed for {}", file_path);
    }

    Ok(())
}

pub fn run() -> Result<()> {
    let args = Args::parse();

    // Warm up the lookup table before spawning threads
    let _ = phred_table();

    let files: Vec<&str> = args
        .input
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .collect();

    if files.is_empty() {
        anyhow::bail!("No input files provided");
    }

    println!("══════════════════════════════════════════");
    println!(" FASTQ Batch Validation");
    println!("══════════════════════════════════════════");
    println!("  Threads      : {}", args.threads.max(1));
    println!("  Files found  : {}", files.len());
    for (i, file) in files.iter().enumerate() {
        println!("    {}. {}", i + 1, file);
    }
    println!("══════════════════════════════════════════");

    let mut failed_files = Vec::new();
    for file_path in files {
        if let Err(e) = verify_file(
            file_path,
            args.threads.max(1),
            args.expected_length,
            args.max_records.unwrap_or(usize::MAX),
        ) {
            eprintln!("\nError verifying {}: {:?}", file_path, e);
            failed_files.push(file_path.to_string());
        }
    }

    if !failed_files.is_empty() {
        anyhow::bail!(
            "{} file(s) failed validation: {}",
            failed_files.len(),
            failed_files.join(", ")
        );
    }

    Ok(())
}
