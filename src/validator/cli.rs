use clap::Parser;

/// Validates a FASTQ file and reports detailed statistics
#[derive(Parser, Debug)]
#[clap(author, version, about = "Validates a FASTQ file and reports detailed statistics", long_about = None)]
pub struct Args {
    /// Path to FASTQ file(s), comma-separated (supports .fq, .fastq, .fq.gz, .fastq.gz)
    #[clap(value_name = "FILE(S)")]
    pub input: String,

    /// Only validate the first N records
    #[clap(short, long, value_name = "N")]
    pub max_records: Option<usize>,

    /// Expected read length (triggers error if any record differs)
    #[clap(short, long, value_name = "LEN")]
    pub expected_length: Option<usize>,

    /// Number of worker threads
    #[clap(short, long, value_name = "THREADS", default_value_t = num_cpus::get())]
    pub threads: usize,
}
