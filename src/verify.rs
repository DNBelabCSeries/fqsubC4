use anyhow::{Context, Result};
use clap::Parser;
use crossbeam::channel;
use indicatif::{ProgressBar, ProgressStyle};
use mimalloc::MiMalloc;
use needletail::parse_fastx_file;
use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::OnceLock;
use std::thread;
use std::time::Instant;

#[global_allocator]
static GLOBAL: MiMalloc = MiMalloc;

// ---------------------------------------------------------------------------
// Precomputed error probabilities for Phred scores 0-92.
// Replaces per-base `10f64.powf(-(phred as f64) / 10.0)` with a table lookup.
// ---------------------------------------------------------------------------
static PHRED_TABLE: OnceLock<[f64; 93]> = OnceLock::new();

#[inline]
fn phred_table() -> &'static [f64; 93] {
    PHRED_TABLE.get_or_init(|| {
        let mut t = [0.0f64; 93];
        for i in 0..93usize {
            t[i] = 10f64.powf(-(i as f64) / 10.0);
        }
        t
    })
}

// ---------------------------------------------------------------------------
// CLI
// ---------------------------------------------------------------------------

/// Validates a FASTQ file and reports detailed statistics
#[derive(Parser, Debug)]
#[clap(author, version, about = "Validates a FASTQ file and reports detailed statistics", long_about = None)]
struct Args {
    /// Path to FASTQ file (supports .fq, .fastq, .fq.gz, .fastq.gz)
    #[clap(value_name = "FILE")]
    input: PathBuf,

    /// Only validate the first N records
    #[clap(short, long, value_name = "N")]
    max_records: Option<usize>,

    /// Expected read length (triggers error if any record differs)
    #[clap(short, long, value_name = "LEN")]
    expected_length: Option<usize>,

    /// Number of worker threads
    #[clap(short, long, value_name = "THREADS", default_value_t = num_cpus::get())]
    threads: usize,
}

// ---------------------------------------------------------------------------
// PackedBatch — flat contiguous buffers, far fewer heap allocations than
// Vec<OwnedRecord> (was 3 allocs/record → now 6 allocs/batch).
// ---------------------------------------------------------------------------

struct PackedBatch {
    base_idx: u64,
    record_count: usize,
    seq_buf: Vec<u8>,  // all sequences concatenated
    qual_buf: Vec<u8>, // all qual strings concatenated
    id_buf: Vec<u8>,   // all ids concatenated (for error messages only)
    seq_lens: Vec<u32>,
    qual_lens: Vec<u32>,
    id_lens: Vec<u32>,
}

impl PackedBatch {
    fn with_capacity(n: usize) -> Self {
        // 150 bp average read length as a pre-allocation hint
        PackedBatch {
            base_idx: 0,
            record_count: 0,
            seq_buf: Vec::with_capacity(n * 150),
            qual_buf: Vec::with_capacity(n * 150),
            id_buf: Vec::with_capacity(n * 30),
            seq_lens: Vec::with_capacity(n),
            qual_lens: Vec::with_capacity(n),
            id_lens: Vec::with_capacity(n),
        }
    }

    #[inline]
    fn push(&mut self, id: &[u8], seq: &[u8], qual: &[u8]) {
        self.id_buf.extend_from_slice(id);
        self.id_lens.push(id.len() as u32);
        self.seq_buf.extend_from_slice(seq);
        self.seq_lens.push(seq.len() as u32);
        self.qual_buf.extend_from_slice(qual);
        self.qual_lens.push(qual.len() as u32);
        self.record_count += 1;
    }

    fn is_empty(&self) -> bool {
        self.record_count == 0
    }
}

// ---------------------------------------------------------------------------
// Per-batch statistics
// ---------------------------------------------------------------------------

#[derive(Default)]
struct BatchStats {
    record_count: u64,
    total_bases: u64,
    q30_bases: u64,
    qual_prob_sum: f64,
    min_len: usize,
    max_len: usize,
    length_counts: HashMap<usize, u64>,
    errors: Vec<String>,
}

impl BatchStats {
    fn new() -> Self {
        Self {
            min_len: usize::MAX,
            ..Default::default()
        }
    }

    fn merge(&mut self, other: BatchStats) {
        self.record_count += other.record_count;
        self.total_bases += other.total_bases;
        self.q30_bases += other.q30_bases;
        self.qual_prob_sum += other.qual_prob_sum;
        self.min_len = self.min_len.min(other.min_len);
        self.max_len = self.max_len.max(other.max_len);
        for (k, v) in other.length_counts {
            *self.length_counts.entry(k).or_insert(0) += v;
        }
        self.errors.extend(other.errors);
    }
}

// ---------------------------------------------------------------------------
// Batch processing (runs in worker threads)
// ---------------------------------------------------------------------------

fn process_batch(
    batch: PackedBatch,
    expected_length: Option<usize>,
    max_errors: usize,
) -> BatchStats {
    let ptable = phred_table();
    let mut stats = BatchStats::new();
    let mut seq_off = 0usize;
    let mut qual_off = 0usize;
    let mut id_off = 0usize;

    for i in 0..batch.record_count {
        let record_no = batch.base_idx + i as u64 + 1;
        let seq_len = batch.seq_lens[i] as usize;
        let qual_len = batch.qual_lens[i] as usize;
        let id_len = batch.id_lens[i] as usize;

        let seq = &batch.seq_buf[seq_off..seq_off + seq_len];
        let qual = &batch.qual_buf[qual_off..qual_off + qual_len];
        let id = &batch.id_buf[id_off..id_off + id_len];

        seq_off += seq_len;
        qual_off += qual_len;
        id_off += id_len;

        stats.record_count += 1;

        // 1. seq / qual length mismatch
        if seq_len != qual_len && stats.errors.len() < max_errors {
            stats.errors.push(format!(
                "Record {} ({}): seq_len={} qual_len={}",
                record_no,
                String::from_utf8_lossy(id),
                seq_len,
                qual_len,
            ));
        }

        // 2. expected length
        if let Some(exp) = expected_length {
            if seq_len != exp && stats.errors.len() < max_errors {
                stats.errors.push(format!(
                    "Record {} ({}): expected len={}, got {}",
                    record_no,
                    String::from_utf8_lossy(id),
                    exp,
                    seq_len,
                ));
            }
        }

        // 3. invalid bases (IUPAC whitelist)
        let has_invalid = seq.iter().any(|&b| {
            !matches!(
                b | 0x20,
                b'a' | b't'
                    | b'g'
                    | b'c'
                    | b'n'
                    | b'r'
                    | b'y'
                    | b's'
                    | b'w'
                    | b'k'
                    | b'm'
                    | b'b'
                    | b'd'
                    | b'h'
                    | b'v'
            )
        });
        if has_invalid && stats.errors.len() < max_errors {
            stats.errors.push(format!(
                "Record {} ({}): contains invalid base character",
                record_no,
                String::from_utf8_lossy(id),
            ));
        }

        // Statistics
        stats.min_len = stats.min_len.min(seq_len);
        stats.max_len = stats.max_len.max(seq_len);
        stats.total_bases += seq_len as u64;
        *stats.length_counts.entry(seq_len).or_insert(0) += 1;

        // Quality: lookup table instead of powf() per base
        for &q in qual {
            let phred = (q.saturating_sub(33) as usize).min(92);
            if phred >= 30 {
                stats.q30_bases += 1;
            }
            stats.qual_prob_sum += ptable[phred];
        }
    }

    stats
}

// ---------------------------------------------------------------------------
// main
// ---------------------------------------------------------------------------

fn main() -> Result<()> {
    let args = Args::parse();
    let max_records = args.max_records.unwrap_or(usize::MAX);
    let expected_len = args.expected_length;
    let n_threads = args.threads.max(1);
    const MAX_ERRORS: usize = 20;
    const BATCH_SIZE: usize = 100_000;

    // Warm up the lookup table before spawning threads
    let _ = phred_table();

    println!("Verifying : {:?}", args.input);
    println!("Threads   : {}", n_threads);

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

    // Reader (main thread)
    let start = Instant::now();
    let mut reader = parse_fastx_file(&args.input)
        .with_context(|| format!("Failed to open {:?}", args.input))?;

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

    // ── Report ─────────────────────────────────────────────────────────────────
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
    println!("  File             : {:?}", args.input);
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
        std::process::exit(1);
    }

    Ok(())
}
