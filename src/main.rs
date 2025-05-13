use std::fs::File;
use std::io::{self, BufReader, BufWriter, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use anyhow::{Context, Result};
use bio::io::fastq;
use clap::Parser;
use flate2::read::GzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use indicatif::{ProgressBar, ProgressStyle};
use mimalloc::MiMalloc;
use rayon::prelude::*;

#[global_allocator]
static GLOBAL: MiMalloc = MiMalloc;

/// Extracts regions from FASTQ sequences
#[derive(Parser, Debug)]
#[clap(author, version, about, long_about = None)]
struct Args {
    /// Path to input FASTQ file (supports both uncompressed and gzipped formats)
    #[clap(short, long, value_parser, value_name = "FILE")]
    input: PathBuf,

    /// Path to output FASTQ file (will be gzipped if extension is .gz)
    #[clap(short, long, value_parser, value_name = "FILE")]
    output: PathBuf,

    /// Comma-separated regions in format start:end (e.g., 7:16,23:32,38:47)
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
        (
            seq[self.start..end].to_vec(),
            qual[self.start..end].to_vec(),
        )
    }
}

struct FastqRecord {
    id: String,
    seq: Vec<u8>,
    qual: Vec<u8>,
    index: usize,
}

fn main() -> Result<()> {
    // Initialize logger
    env_logger::init();
    
    // Parse command line arguments
    let args = Args::parse();

    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build_global()
        .unwrap();
    
    println!("Using {} threads for parallel processing", args.threads);
    
    // Parse regions
    let regions: Vec<Region> = args.regions
        .split(',')
        .map(Region::parse)
        .collect::<Result<_>>()?;
    
    println!("Extracting regions:");
    for (i, region) in regions.iter().enumerate() {
        println!("  Region {}: {}:{}", i + 1, region.start + 1, region.end);
    }
    
    // Open input file
    let input_file = File::open(&args.input)
        .with_context(|| format!("Failed to open input file: {:?}", args.input))?;
    
    // Check if input is gzip compressed
    let is_input_gzipped = args.input.extension().map_or(false, |ext| ext == "gz");
    
    // Create appropriate reader
    let reader: Box<dyn io::Read> = if is_input_gzipped {
        Box::new(GzDecoder::new(input_file))
    } else {
        Box::new(input_file)
    };
    
    // Create output file
    let output_file = File::create(&args.output)
        .with_context(|| format!("Failed to create output file: {:?}", args.output))?;
    
    // Check if output should be gzip compressed
    let is_output_gzipped = args.output.extension().map_or(false, |ext| ext == "gz");
    
    // Create appropriate writer
    let writer: Box<dyn io::Write> = if is_output_gzipped {
        Box::new(GzEncoder::new(output_file, Compression::default()))
    } else {
        Box::new(output_file)
    };
    
    let writer = BufWriter::new(writer);
    let writer = Arc::new(Mutex::new(writer));
    
    // Read FASTQ records
    let reader = BufReader::new(reader);
    let fastq_reader = fastq::Reader::new(reader);
    
    // Statistics
    let total_records = Arc::new(AtomicUsize::new(0));
    let processed_records = Arc::new(AtomicUsize::new(0));
    
    // Create progress bar
    let progress_bar = ProgressBar::new_spinner();
    progress_bar.set_style(ProgressStyle::default_spinner()
        .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} ({eta}) {msg}")
        .unwrap()
        .progress_chars("#>-"));
    progress_bar.enable_steady_tick(std::time::Duration::from_millis(100));
    
    println!("Starting to process FASTQ file...");
    
    // Read all records and save their indices
    let mut records = Vec::new();
    for (i, record_result) in fastq_reader.records().enumerate() {
        let record = record_result.with_context(|| format!("Failed to read FASTQ record {}", i + 1))?;
        
        let id = String::from_utf8_lossy(record.id().as_bytes());
        
        records.push(FastqRecord {
            id: id.to_string(),
            seq: record.seq().to_vec(),
            qual: record.qual().to_vec(),
            index: i,
        });
        
        total_records.fetch_add(1, Ordering::SeqCst);
        
        if i % 100000 == 0 {
            progress_bar.set_message(format!("Read {} records", i));
        }
    }
    
    let total = total_records.load(Ordering::SeqCst);
    progress_bar.set_length(total as u64);
    progress_bar.set_message("Processing records...");
    
    // Process records in parallel
    let batches: Vec<_> = records
        .par_chunks(10000)
        .map(|batch| {
            let mut output_batch = Vec::new();
            
            for record in batch {
                // Extract all regions and concatenate
                let mut combined_seq = Vec::new();
                let mut combined_qual = Vec::new();
                
                for region in &regions {
                    let (seq_part, qual_part) = region.extract(&record.seq, &record.qual);
                    combined_seq.extend_from_slice(&seq_part);
                    combined_qual.extend_from_slice(&qual_part);
                }
                
                // Create new FASTQ format string
                let seq_str = String::from_utf8_lossy(&combined_seq);
                let qual_str = String::from_utf8_lossy(&combined_qual);
                
                let fastq_str = format!(
                    "@{}\n{}\n+\n{}\n",
                    record.id,
                    seq_str,
                    qual_str
                );
                
                output_batch.push((record.index, fastq_str));
                processed_records.fetch_add(1, Ordering::SeqCst);
                
                let processed = processed_records.load(Ordering::SeqCst);
                if processed % 10000 == 0 {
                    progress_bar.set_position(processed as u64);
                }
            }
            
            output_batch
        })
        .collect();
    
    // Merge and write results in original order
    let mut all_results = Vec::new();
    for batch in batches {
        all_results.extend(batch);
    }
    
    // Sort by index to maintain original order
    all_results.sort_by_key(|(idx, _)| *idx);
    
    // Write results
    {
        let mut writer = writer.lock().unwrap();
        for (_, fastq_str) in all_results {
            writer.write_all(fastq_str.as_bytes())?;
        }
    }
    
    progress_bar.finish_with_message(format!("Done! Processed {} records", total));
    
    println!("Results saved to: {:?}", args.output);
    println!("Statistics:");
    println!("  Total records processed: {}", total);
    println!("  Number of extracted regions: {}", regions.len());
    
    Ok(())
}