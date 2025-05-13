use std::fs::File;
use std::io::{self, BufReader, BufWriter, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use std::thread;
use anyhow::{Context, Result};
use bio::io::fastq;
use clap::Parser;
use crossbeam::channel;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use indicatif::{ProgressBar, ProgressStyle};
use mimalloc::MiMalloc;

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
    #[clap(short, long, value_parser, default_value_t = num_cpus::get(), hide = true)]
    threads: usize,
    
    /// Batch size for processing (number of records processed in one batch)
    /// 
    /// Higher values use more memory but may improve performance
    #[clap(short, long, value_parser, default_value_t = 100000)]
    batch_size: usize,
    
    /// Buffer size for channel between reader and writer
    /// 
    /// Adjust this for better throughput with large files
    #[clap(long, value_parser, default_value_t = 500)]
    buffer_size: usize,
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
        
        let start = parts[0].parse::<usize>()
            .with_context(|| format!("Failed to parse start position: {}", parts[0]))?;
        let end = parts[1].parse::<usize>()
            .with_context(|| format!("Failed to parse end position: {}", parts[1]))?;
            
        if start >= end {
            anyhow::bail!("Start position must be less than end position: {}:{}", start, end);
        }
        
        // Fastq positions are 1-based, but we'll use 0-based internally
        Ok(Region {
            start: start - 1,
            end,
        })
    }
    
    fn extract(&self, seq: &[u8], qual: &[u8]) -> (Vec<u8>, Vec<u8>) {
        let end = std::cmp::min(self.end, seq.len());
        if self.start >= end {
            return (Vec::new(), Vec::new());
        }
        
        // 直接使用 to_vec 而不是创建新的 Vec 然后 extend
        (
            seq[self.start..end].to_vec(),
            qual[self.start..end].to_vec(),
        )
    }
}

#[derive(Debug, Clone)]
struct RecordBatch {
    records: Vec<fastq::Record>,
    batch_index: usize,
}

// Struct to hold a batch of processed records
struct ProcessedBatch {
    fastq_strings: Vec<String>,
    batch_index: usize,
}

fn process_batch(batch: RecordBatch, regions: &[Region]) -> ProcessedBatch {
    let mut fastq_strings = Vec::with_capacity(batch.records.len());

    // Process each record
    for record in batch.records {
        // 预先计算总长度以避免多次重新分配
        let mut total_seq_len = 0;
        let mut total_qual_len = 0;
        
        for region in regions {
            let end = std::cmp::min(region.end, record.seq().len());
            if region.start < end {
                total_seq_len += end - region.start;
                total_qual_len += end - region.start;
            }
        }
        
        // 预分配足够的容量
        let mut combined_seq = Vec::with_capacity(total_seq_len);
        let mut combined_qual = Vec::with_capacity(total_qual_len);
        
        for region in regions {
            let (seq_part, qual_part) = region.extract(record.seq(), record.qual());
            combined_seq.extend_from_slice(&seq_part);
            combined_qual.extend_from_slice(&qual_part);
        }
        
        // 避免不必要的UTF-8验证，直接使用unsafe转换
        // 注意：这是安全的，因为FASTQ序列和质量分数都是有效的ASCII
        let seq_str = unsafe { String::from_utf8_unchecked(combined_seq) };
        let qual_str = unsafe { String::from_utf8_unchecked(combined_qual) };
        let id = record.id();
        
        // 预先计算字符串长度以避免多次重新分配
        let fastq_str = {
            let mut s = String::with_capacity(id.len() + seq_str.len() + qual_str.len() + 8);
            s.push('@');
            s.push_str(id);
            s.push('\n');
            s.push_str(&seq_str);
            s.push_str("\n+\n");
            s.push_str(&qual_str);
            s.push('\n');
            s
        };
        
        fastq_strings.push(fastq_str);
    }

    ProcessedBatch {
        fastq_strings,
        batch_index: batch.batch_index,
    }
}

fn main() -> Result<()> {
    // Initialize logger
    env_logger::init();
    
    // Parse command line arguments
    let args = Args::parse();
    
    // Save paths for later use
    let input_path = args.input.clone();
    let output_path = args.output.clone();

    // Set up thread pool
    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build_global()
        .unwrap();
    
    // println!("Using {} threads for parallel processing", args.threads);
    
    // Parse regions
    let regions: Vec<Region> = args.regions
        .split(',')
        .map(Region::parse)
        .collect::<Result<_>>()?;
    
    println!("Extracting regions:");
    for (i, region) in regions.iter().enumerate() {
        println!("  Region {}: {}:{}", i + 1, region.start + 1, region.end);
    }
    
    // Statistics
    let total_records = Arc::new(AtomicUsize::new(0));
    let processed_records = Arc::new(AtomicUsize::new(0));
    
    // Create progress bar
    let progress_bar = ProgressBar::new_spinner();
    progress_bar.set_style(ProgressStyle::default_spinner()
        .template("{spinner:.green} [{elapsed_precise}] {pos} ({per_sec}, {elapsed_precise}) {msg}")
        .unwrap()
        .progress_chars("#>-"));
    progress_bar.enable_steady_tick(std::time::Duration::from_millis(100));
    
    // Create channel for sending record batches
    let (batch_sender, batch_receiver) = channel::bounded::<RecordBatch>(args.buffer_size);

    // Create channel for sending processed results
    let (result_sender, result_receiver) = channel::bounded::<ProcessedBatch>(args.buffer_size);
    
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
                let processed_batch = process_batch(batch, &regions);
                if result_sender.send(processed_batch).is_err() {
                    break;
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
            
            // Check if output needs gzip compression
            let is_output_gzipped = output_path.extension().map_or(false, |ext| ext == "gz");
            
            // Create appropriate writer
            let writer: Box<dyn io::Write> = if is_output_gzipped {
                Box::new(GzEncoder::new(output_file, Compression::default()))
            } else {
                Box::new(output_file)
            };
            
            let mut writer = BufWriter::new(writer);
            
            // Buffer for maintaining batch order
            let mut pending_batches = std::collections::BTreeMap::new();
            let mut next_batch_index = 0;
            
            loop {
                match result_receiver.recv() {
                    Ok(batch) => {
                        // Add to pending batches
                        pending_batches.insert(batch.batch_index, batch);
                        
                        // Write all batches that can be written in order
                        // 在写入线程中
                        while let Some(batch) = pending_batches.remove(&next_batch_index) {
                        let mut local_count = 0;
                        
                        for fastq_str in batch.fastq_strings {
                        writer.write_all(fastq_str.as_bytes())?;
                        local_count += 1;
                        }
                        
                        // 一次性更新计数器，减少原子操作
                        processed_records.fetch_add(local_count, Ordering::SeqCst);
                        
                        let processed = processed_records.load(Ordering::SeqCst);
                        if processed % 10000 == 0 {
                        progress_bar.set_message(format!("Processed {}/{} records", 
                        processed, total_records.load(Ordering::SeqCst)));
                        progress_bar.set_position(processed as u64);
                        }
                        
                        next_batch_index += 1;
                        }
                    },
                    Err(_) => {
                        // Channel closed, check if all batches are written
                        if pending_batches.is_empty() {
                            break;
                        }
                        
                        // Write any remaining batches (in order)
                        let mut batch_indexes: Vec<usize> = pending_batches.keys().cloned().collect();
                        batch_indexes.sort();
                        
                        for idx in batch_indexes {
                            if let Some(batch) = pending_batches.remove(&idx) {
                                for fastq_str in batch.fastq_strings {
                                    writer.write_all(fastq_str.as_bytes())?;
                                    processed_records.fetch_add(1, Ordering::SeqCst);
                                }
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
    println!("Processing FASTQ file...");
    
    // Open input file
    let input_file = File::open(&input_path)
        .with_context(|| format!("Failed to open input file: {:?}", input_path))?;
    
    // Check if input is gzipped
    let is_input_gzipped = input_path.extension().map_or(false, |ext| ext == "gz");
    
    // Create appropriate reader
    let reader: Box<dyn io::Read> = if is_input_gzipped {
        // 使用MultiGzDecoder支持多段gzip文件
        Box::new(MultiGzDecoder::new(input_file))
    } else {
        Box::new(input_file)
    };
    
    // Read FASTQ records
    let reader = BufReader::with_capacity(16 * 1024 * 1024, reader);
    let fastq_reader = fastq::Reader::new(reader);
    
    // Batch read and send records
    let mut batch_index = 0;
    let mut current_batch = Vec::with_capacity(args.batch_size);
    let mut record_count = 0;
    
    for record_result in fastq_reader.records() {
        let record = record_result.with_context(|| format!("Failed to read FASTQ record {}", record_count + 1))?;
        current_batch.push(record);
        record_count += 1;
        total_records.fetch_add(1, Ordering::SeqCst);
        
        if current_batch.len() >= args.batch_size {
            // 使用 mem::take 代替 clone 和 clear
            let batch = RecordBatch {
                records: std::mem::take(&mut current_batch),
                batch_index,
            };
            
            current_batch = Vec::with_capacity(args.batch_size);
            
            match batch_sender.send(batch) {
                Ok(_) => {
                    batch_index += 1;
                },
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
        },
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