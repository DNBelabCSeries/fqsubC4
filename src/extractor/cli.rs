use anyhow::{Context, Result};
use clap::{value_parser, Parser};
use same_file::Handle;
use std::fs::{self, File};
use std::io::ErrorKind;
use std::path::{Path, PathBuf};

use crate::extractor::presets::{LibraryType, ReadEnd};

/// Extracts regions from FASTQ sequences with preset library support or custom coordinates
#[derive(Parser, Debug)]
#[clap(author, version, about, long_about = None)]
pub struct Args {
    /// Path to input FASTQ file (single-end mode; supports .fq, .fastq, .gz)
    #[clap(short, long, value_parser, value_name = "FILE")]
    pub input: Option<PathBuf>,

    /// Path to output FASTQ file (single-end mode; use '-' for uncompressed stdout, or '.gz' for gzip)
    #[clap(short, long, value_parser, value_name = "FILE")]
    pub output: Option<PathBuf>,

    /// Path to R1 input FASTQ file (paired-end mode)
    #[clap(short = '1', long, value_parser, value_name = "FILE")]
    pub input1: Option<PathBuf>,

    /// Path to R2 input FASTQ file (paired-end mode)
    #[clap(short = '2', long, value_parser, value_name = "FILE")]
    pub input2: Option<PathBuf>,

    /// Path to R1 output FASTQ file (paired-end mode)
    #[clap(long, value_parser, value_name = "FILE")]
    pub out1: Option<PathBuf>,

    /// Path to R2 output FASTQ file (paired-end mode)
    #[clap(long, value_parser, value_name = "FILE")]
    pub out2: Option<PathBuf>,

    /// Preset library type (mutually exclusive with --regions)
    #[clap(short = 'T', long = "type", value_enum, conflicts_with_all = ["regions", "regions2"])]
    pub lib_type: Option<LibraryType>,

    /// Read end for single-end preset mode (r1 or r2)
    #[clap(long, value_enum, default_value_t = ReadEnd::R1)]
    pub read: ReadEnd,

    /// Comma-separated 1-based regions: START:END or START: (e.g., 7:16,23:32,38:47)
    #[clap(short, long, value_parser, value_name = "REGIONS")]
    pub regions: Option<String>,

    /// Comma-separated 1-based regions for R2 in paired-end custom mode
    #[clap(long, value_parser, value_name = "REGIONS")]
    pub regions2: Option<String>,

    /// Number of threads to use for parallel processing
    #[clap(short, long, value_parser, default_value_t = num_cpus::get())]
    pub threads: usize,

    /// GZIP compression level (1-9, default: 1 for fastest compression)
    #[clap(short = 'l', long, value_parser = value_parser!(u32).range(1..=9), default_value_t = 1)]
    pub compression_level: u32,

    /// Force cutting even if automatic detection indicates the input is already dark-reaction
    #[clap(long)]
    pub force: bool,

    /// Number of reads to sample for automatic dark-reaction detection and default pair validation
    #[clap(long, value_parser, default_value_t = 10_000)]
    pub detect_reads: usize,

    /// Validate read IDs and record counts across all paired-end records instead of only the first --detect-reads pairs
    #[clap(long)]
    pub check_all_pairs: bool,
}

#[derive(Debug)]
pub enum IoMode<'a> {
    Single {
        input: &'a PathBuf,
        output: &'a PathBuf,
    },
    Paired {
        input1: &'a PathBuf,
        input2: &'a PathBuf,
        out1: &'a PathBuf,
        out2: &'a PathBuf,
    },
}

impl Args {
    pub fn validate(&self) -> Result<IoMode<'_>> {
        let has_single = self.input.is_some() || self.output.is_some();
        let has_paired = self.input1.is_some()
            || self.input2.is_some()
            || self.out1.is_some()
            || self.out2.is_some();

        if has_single && has_paired {
            anyhow::bail!(
                "Cannot mix single-end (-i/-o) and paired-end (-1/-2/--out1/--out2) arguments"
            );
        }

        let io_mode = if has_paired {
            let input1 = self
                .input1
                .as_ref()
                .ok_or_else(|| anyhow::anyhow!("Paired-end mode requires -1/--input1"))?;
            let input2 = self
                .input2
                .as_ref()
                .ok_or_else(|| anyhow::anyhow!("Paired-end mode requires -2/--input2"))?;
            let out1 = self
                .out1
                .as_ref()
                .ok_or_else(|| anyhow::anyhow!("Paired-end mode requires --out1"))?;
            let out2 = self
                .out2
                .as_ref()
                .ok_or_else(|| anyhow::anyhow!("Paired-end mode requires --out2"))?;

            if input1.as_os_str() == "-" || input2.as_os_str() == "-" {
                anyhow::bail!("'-' (stdin) is not supported for paired-end inputs");
            }
            if out1.as_os_str() == "-" || out2.as_os_str() == "-" {
                anyhow::bail!("'-' (stdout) is only supported in single-end mode (-o -)");
            }

            IoMode::Paired {
                input1,
                input2,
                out1,
                out2,
            }
        } else {
            let input = self.input.as_ref().ok_or_else(|| {
                anyhow::anyhow!(
                    "Missing input file: provide -i/--input or paired-end -1/-2/--out1/--out2"
                )
            })?;
            let output = self
                .output
                .as_ref()
                .ok_or_else(|| anyhow::anyhow!("Missing output file: provide -o/--output"))?;

            if input.as_os_str() == "-" {
                anyhow::bail!("'-' (stdin) is not supported for input");
            }

            IoMode::Single { input, output }
        };

        if self.lib_type.is_none() && self.regions.is_none() {
            anyhow::bail!("Must specify either -T/--type <PRESET> or -r/--regions <REGIONS>");
        }

        if self.regions2.is_some() && !matches!(io_mode, IoMode::Paired { .. }) {
            anyhow::bail!("--regions2 can only be used in paired-end mode (-1/-2/--out1/--out2)");
        }

        if self.detect_reads == 0 {
            anyhow::bail!("--detect-reads must be > 0");
        }

        match io_mode {
            IoMode::Single { input, output } if output.as_os_str() != "-" => {
                validate_paths(&[input], &[output])?;
            }
            IoMode::Paired {
                input1,
                input2,
                out1,
                out2,
            } => {
                validate_paths(&[input1, input2], &[out1, out2])?;
            }
            IoMode::Single { .. } => {}
        }

        Ok(io_mode)
    }
}

#[derive(PartialEq, Eq)]
enum OutputIdentity {
    Existing(Handle),
    New(PathBuf),
}

impl OutputIdentity {
    fn from_path(path: &Path) -> Result<Self> {
        let handle = Handle::from_path(path).or_else(|err| {
            if err.kind() == ErrorKind::PermissionDenied {
                Handle::from_file(File::options().write(true).open(path)?)
            } else {
                Err(err)
            }
        });
        match handle {
            Ok(handle) => Ok(Self::Existing(handle)),
            Err(err) if err.kind() == ErrorKind::NotFound => {
                // A dangling symlink could start pointing at another output mid-run.
                match fs::symlink_metadata(path) {
                    Ok(_) => anyhow::bail!("Output path does not resolve: {}", path.display()),
                    Err(err) if err.kind() == ErrorKind::NotFound => {}
                    Err(err) => return Err(err.into()),
                }
                let name = path.file_name().context("Output path has no file name")?;
                let parent = path.parent().filter(|p| !p.as_os_str().is_empty());
                let parent = fs::canonicalize(parent.unwrap_or(Path::new(".")))?;
                Ok(Self::New(parent.join(name)))
            }
            Err(err) => Err(err.into()),
        }
    }
}

pub(super) fn validate_paths(inputs: &[&Path], outputs: &[&Path]) -> Result<()> {
    let inputs = inputs
        .iter()
        .map(|path| {
            Handle::from_path(path)
                .with_context(|| format!("Failed to inspect input path {}", path.display()))
        })
        .collect::<Result<Vec<_>>>()?;

    let mut seen = Vec::with_capacity(outputs.len());
    for output in outputs {
        let identity = OutputIdentity::from_path(output)
            .with_context(|| format!("Failed to inspect output path {}", output.display()))?;
        if matches!(&identity, OutputIdentity::Existing(handle) if inputs.contains(handle)) {
            anyhow::bail!("Output resolves to an input file: {}", output.display());
        }
        if seen.contains(&identity) {
            anyhow::bail!(
                "Output paths must refer to distinct files: {}",
                output.display()
            );
        }
        seen.push(identity);
    }
    Ok(())
}

pub(super) fn validate_paired_outputs(inputs: [&Path; 2], outputs: [&Path; 2]) -> Result<()> {
    // Creating the first name exposes aliases on case-insensitive filesystems
    // even if neither destination existed when parsing the arguments.
    let reserved = match File::options()
        .write(true)
        .create_new(true)
        .open(outputs[0])
    {
        Ok(_) => true,
        Err(err) if err.kind() == ErrorKind::AlreadyExists => false,
        Err(err) => {
            return Err(err).with_context(|| format!("Failed to create {}", outputs[0].display()));
        }
    };

    if let Err(err) = validate_paths(&inputs, &outputs) {
        if reserved {
            fs::remove_file(outputs[0]).with_context(|| {
                format!(
                    "Failed to remove reserved output {} after {err}",
                    outputs[0].display()
                )
            })?;
        }
        return Err(err);
    }
    Ok(())
}
