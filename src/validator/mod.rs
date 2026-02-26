pub mod cli;
pub mod processor;
pub mod types;

use anyhow::{Context, Result};
use clap::Parser;
use crossbeam::channel;
use indicatif::{ProgressBar, ProgressStyle};
use needletail::parse_fastx_file;
use std::thread;
use std::time::Instant;

use crate::validator::cli::Args;
use crate::validator::processor::{phred_table, process_batch};
use crate::validator::types::{BatchStats, PackedBatch};

fn verify_file(
    file_path: &str,
    n_threads: usize,
    expected_len: Option<usize>,
    max_records: usize,
) -> Result<()> {
    const MAX_ERRORS: usize = 20;
    const BATCH_SIZE: usize = 100_000;

    println!("\n>>> [{}] Verifying...", file_path);

    // Channels
    let (batch_tx, batch_rx) = channel::bounded::<PackedBatch>(n_threads + 2);
    let (stats_tx, stats_rx) = channel::bounded::<BatchStats>(n_threads * 4);

    // Progress bar
    let pb = ProgressBar::new_spinner();
    pb.set_style(
        ProgressStyle::default_spinner()
            .template("{spinner:.green} [{elapsed_precise}] {pos} reads ({per_sec}) {msg}")
            .unwrap(),
    );
    pb.enable_steady_tick(std::time::Duration::from_millis(100));

    // Worker threads
    let mut workers = Vec::new();
    for _ in 0..n_threads {
        let rx = batch_rx.clone();
        let tx = stats_tx.clone();
        workers.push(thread::spawn(move || {
            while let Ok(batch) = rx.recv() {
                let stats = process_batch(batch, expected_len, MAX_ERRORS);
                let _ = tx.send(stats);
            }
        }));
    }
    drop(batch_rx);
    drop(stats_tx);

    // Stats merger thread
    let merger = thread::spawn(move || {
        let mut global = BatchStats::new();
        while let Ok(s) = stats_rx.recv() {
            global.merge(s);
        }
        global
    });

    let start = Instant::now();
    let mut reader =
        parse_fastx_file(file_path).with_context(|| format!("Failed to open {}", file_path))?;

    let mut total_sent: u64 = 0;
    let mut batch = PackedBatch::with_capacity(BATCH_SIZE);
    let mut batch_base_idx: u64 = 0;

    while let Some(record) = reader.next() {
        match record {
            Ok(rec) => {
                batch.push(rec.id(), rec.seq().as_ref(), rec.qual().unwrap_or(&[]));
                total_sent += 1;

                if total_sent % 100_000 == 0 {
                    pb.set_position(total_sent);
                }

                if batch.record_count >= BATCH_SIZE {
                    batch.base_idx = batch_base_idx;
                    let to_send =
                        std::mem::replace(&mut batch, PackedBatch::with_capacity(BATCH_SIZE));
                    let _ = batch_tx.send(to_send);
                    batch_base_idx += BATCH_SIZE as u64;
                }

                if total_sent as usize >= max_records {
                    break;
                }
            }
            Err(e) => {
                pb.finish_and_clear();
                anyhow::bail!("Parse error at record {}: {}", total_sent + 1, e);
            }
        }
    }

    // Send remaining records
    if !batch.is_empty() {
        batch.base_idx = batch_base_idx;
        let _ = batch_tx.send(batch);
    }

    drop(batch_tx);
    for w in workers {
        let _ = w.join();
    }

    let stats = merger.join().expect("merger thread panicked");
    let elapsed = start.elapsed();
    pb.finish_and_clear();

    // Report
    let record_count = stats.record_count;
    let is_uniform = stats.length_counts.len() == 1;

    let avg_len = if record_count > 0 {
        stats.total_bases as f64 / record_count as f64
    } else {
        0.0
    };

    let avg_qual = if stats.total_bases > 0 {
        let mean_err = stats.qual_prob_sum / stats.total_bases as f64;
        -10.0 * mean_err.log10()
    } else {
        0.0
    };

    let q30_pct = if stats.total_bases > 0 {
        stats.q30_bases as f64 / stats.total_bases as f64 * 100.0
    } else {
        0.0
    };

    let rate = record_count as f64 / elapsed.as_secs_f64();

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
        stats.q30_bases, stats.total_bases, q30_pct
    );
    println!("  Processing time  : {:.2?}", elapsed);
    println!("  Processing rate  : {:.0} reads/sec", rate);

    if !is_uniform && stats.length_counts.len() <= 15 {
        println!();
        println!("  Length distribution:");
        let mut lens: Vec<_> = stats.length_counts.iter().collect();
        lens.sort_by_key(|(&k, _)| k);
        for (len, cnt) in lens {
            println!("    {:>6} bp : {} reads", len, cnt);
        }
    }

    println!();
    let error_count = stats.errors.len();
    if error_count == 0 {
        println!("  Validation       : PASSED ✓  (no errors found)");
    } else {
        println!(
            "  Validation       : FAILED ✗  ({} error(s){})",
            error_count,
            if error_count >= MAX_ERRORS {
                ", first 20 shown"
            } else {
                ""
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

    for file_path in files {
        if let Err(e) = verify_file(
            file_path,
            args.threads.max(1),
            args.expected_length,
            args.max_records.unwrap_or(usize::MAX),
        ) {
            eprintln!("\nError verifying {}: {:?}", file_path, e);
            std::process::exit(1);
        }
    }

    Ok(())
}
