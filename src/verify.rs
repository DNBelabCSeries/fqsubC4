use std::env;
use std::fs::File;
use std::io::{self, BufReader};
use std::path::PathBuf;
use std::time::{Instant, Duration};

use bio::io::fastq;
use flate2::read::MultiGzDecoder;
use indicatif::{ProgressBar, ProgressStyle};

fn main() -> io::Result<()> {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!("Usage: {} <fastq_file> [max_records]", args[0]);
        std::process::exit(1);
    }

    let path = PathBuf::from(&args[1]);
    let max_records = if args.len() > 2 {
        args[2].parse::<usize>().unwrap_or(usize::MAX)
    } else {
        usize::MAX
    };

    println!("Verifying file: {:?}", path);
    println!("Max records: {}", if max_records == usize::MAX { "unlimited".to_string() } else { max_records.to_string() });

    // Open input file
    let input_file = File::open(&path)?;
    
    // Check if input is gzipped
    let is_gzipped = path.extension().map_or(false, |ext| ext == "gz");
    
    // Create appropriate reader
    let reader: Box<dyn io::Read> = if is_gzipped {
        println!("Detected gzipped file");
        Box::new(MultiGzDecoder::new(input_file))
    } else {
        Box::new(input_file)
    };
    
    // Read file with large buffer
    let reader = BufReader::with_capacity(16 * 1024 * 1024, reader);
    let fastq_reader = fastq::Reader::new(reader);
    
    // Create progress bar
    let progress_bar = ProgressBar::new_spinner();
    progress_bar.set_style(ProgressStyle::default_spinner()
        .template("{spinner:.green} [{elapsed_precise}] {pos} {msg}")
        .unwrap()
        .progress_chars("#>-"));
    progress_bar.enable_steady_tick(std::time::Duration::from_millis(100));
    
    // Counters and timers
    let mut record_count = 0;
    let start_time = Instant::now();
    let mut last_update = Instant::now();
    let mut _last_output = Instant::now();
    
    // Statistics for quality scores and lengths
    let mut min_length = usize::MAX;
    let mut max_length = 0;
    let mut total_length = 0;
    
    // Checkpoints
    let checkpoints = [100, 1000, 10000, 100000, 500000, 1000000, 5000000];
    let mut next_checkpoint = 0;
    
    // Read and validate records
    for (i, record_result) in fastq_reader.records().enumerate() {
        match record_result {
            Ok(record) => {
                record_count += 1;
                
                // Collect basic statistics
                let seq_len = record.seq().len();
                min_length = min_length.min(seq_len);
                max_length = max_length.max(seq_len);
                total_length += seq_len;
                
                // Checkpoint reporting
                if next_checkpoint < checkpoints.len() && record_count >= checkpoints[next_checkpoint] {
                    println!("Checkpoint {} - successfully processed {} records", checkpoints[next_checkpoint], record_count);
                    next_checkpoint += 1;
                }
                
                // Periodic progress update
                if record_count % 1_000_000 == 0 || last_update.elapsed().as_secs() >= 5 {
                    let elapsed = start_time.elapsed();
                    let rate = if elapsed.as_secs() > 0 {
                        record_count as f64 / elapsed.as_secs() as f64
                    } else {
                        0.0
                    };
                    
                    progress_bar.set_message(format!("Verified {} records ({:.2} records/sec)", 
                        record_count, rate));
                    progress_bar.set_position(record_count as u64);
                    last_update = Instant::now();
                }
                
                // Detailed statistics every 10 million records
                if record_count % 10_000_000 == 0 {
                    print_statistics(record_count, min_length, max_length, total_length, start_time.elapsed());
                    _last_output = Instant::now();
                }
                
                // Exit if max records limit reached
                if record_count >= max_records {
                    println!("Reached specified max records: {}", max_records);
                    break;
                }
            },
            Err(e) => {
                progress_bar.finish_with_message(format!("Error detected at record {}", i + 1));
                eprintln!("Error details: {:?}", e);
                
                // Provide more context
                println!("\nRecord context around error:");
                println!("  Error occurred at record {}", i + 1);
                println!("  Successfully processed {} records", record_count);
                
                return Err(io::Error::new(io::ErrorKind::InvalidData, 
                    format!("FASTQ record {} parsing failed: {:?}", i + 1, e)));
            }
        }
    }
    
    let duration = start_time.elapsed();
    let avg_length = if record_count > 0 { total_length / record_count } else { 0 };
    
    progress_bar.finish_with_message(format!(
        "Verification complete: {} records, average length {} bp",
        record_count, avg_length
    ));
    
    // Print final statistics
    print_statistics(record_count, min_length, max_length, total_length, duration);
    
    Ok(())
}

fn print_statistics(count: usize, min_len: usize, max_len: usize, total_len: usize, duration: Duration) {
    let avg_len = if count > 0 { total_len / count } else { 0 };
    let rate = if duration.as_secs() > 0 { 
        count as f64 / duration.as_secs() as f64 
    } else { 
        0.0 
    };
    
    println!("\nStatistics ({} records):", count);
    println!("  Processing time: {:?}", duration);
    println!("  Processing rate: {:.2} records/sec", rate);
    println!("  Shortest sequence: {} bp", min_len);
    println!("  Longest sequence: {} bp", max_len);
    println!("  Average length: {} bp", avg_len);
    println!("  Total bases: {} bp", total_len);
}