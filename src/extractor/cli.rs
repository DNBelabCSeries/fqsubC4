use anyhow::{Context, Result};
use clap::Parser;
use std::path::PathBuf;

/// Extracts regions from FASTQ sequences
#[derive(Parser, Debug)]
#[clap(author, version, about, long_about = None)]
pub struct Args {
    /// Path to input FASTQ file (supports both uncompressed and gzipped formats)
    ///
    /// Supported formats: .fq, .fastq, .fq.gz, .fastq.gz
    #[clap(short, long, value_parser, value_name = "FILE")]
    pub input: PathBuf,

    /// Path to output FASTQ file （output will be automatically compressed if filename ends with .gz）
    ///
    /// GZIP compression will significantly reduce processing speed
    #[clap(short, long, value_parser, value_name = "FILE")]
    pub output: PathBuf,

    /// Comma-separated regions in format start:end (e.g., 7:16,23:32,38:47)
    ///
    /// Positions are 1-based (first base is position 1)
    #[clap(short, long, value_parser, value_name = "REGIONS")]
    pub regions: String,

    /// Number of threads to use for parallel processing
    #[clap(short, long, value_parser, default_value_t = num_cpus::get())]
    pub threads: usize,
}

#[derive(Debug, Clone)]
pub struct Region {
    pub start: usize,
    pub end: usize,
}

impl Region {
    pub fn parse(s: &str) -> Result<Self> {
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
