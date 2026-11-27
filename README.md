# fqsubC4

[![Rust](https://img.shields.io/badge/language-Rust-orange.svg)](https://www.rust-lang.org)
[![Version](https://img.shields.io/badge/version-2.0.0-blue.svg)](Cargo.toml)

A high-performance, memory-efficient toolkit for processing and validating FASTQ files in DNBelab C-series single-cell workflows.

---

`fqsubC4` is designed for ultra-fast extraction and concatenation of specific regions from FASTQ sequences. It uses a streaming, multi-threaded pipeline with buffer pooling to handle massive datasets with minimal memory overhead.

### 🚀 Key Features

- **Library Presets & Auto Dark-Reaction Detection**: Built-in `-T/--type` presets (`cdna`, `oligo`, `atac`, `vdj`, `c6-cdna`, `c6-oligo`) with automatic dark-reaction detection to prevent accidental re-cutting.
- **Single-End & Paired-End Modes**: Cut a single file (`-i/-o`) or both R1 and R2 simultaneously (`-1/-2 --out1/--out2`).
- **Flexible Custom Regions**: Extract and concatenate multiple non-contiguous 1-based regions (`START:END`), including open-ended `START:` (slice to end of read).
- **Extremely Fast**: Optimized with `mimalloc`, `memchr` SIMD parallel parsing, `RawChunk` zero-copy chunking, `libdeflater` whole-buffer gzip compression, and concurrent R1/R2 paired-end processing.
- **Stdout Pipe Support**: Use `-o -` in single-end mode to stream uncompressed FASTQ directly to downstream tools without disk I/O.
- **Seamless Compression**: Transparently handles `.gz` input and output with configurable `-l/--compression-level` (1–9).
- **Data Validation**: Includes `fqvalidator`, a high-speed FASTQ integrity checker and statistics reporter.

### 📦 Installation

#### Prerequisites
- Rust and Cargo (latest stable)
- C compiler / CMake (for `zlib-ng` / `mimalloc` build)

#### Build from source
```bash
git clone https://github.com/lishuangshuang0616/fqsubC4.git
cd fqsubC4
RUSTFLAGS="-C target-cpu=native" cargo build --release
```
The binaries `fqsubC4` and `fqvalidator` will be located in `target/release/`.

### 🛠 Usage

#### `fqsubC4` - Region Extractor

**1. Preset Mode (Single-End & Paired-End)**
```bash
# cDNA R1 (auto-detects dark reaction)
./fqsubC4 -i R1.fq.gz -o R1.cut.fq.gz -T cdna

# Oligo R2
./fqsubC4 -i R2.fq.gz -o R2.cut.fq.gz -T oligo --read r2

# Paired-end ATAC (cuts R1 and R2 simultaneously)
./fqsubC4 -1 R1.fq.gz -2 R2.fq.gz --out1 R1.cut.fq.gz --out2 R2.cut.fq.gz -T atac

# Paired-end C6 Oligo
./fqsubC4 -1 R1.fq.gz -2 R2.fq.gz --out1 R1.cut.fq.gz --out2 R2.cut.fq.gz -T c6-oligo
```

Paired-end mode scans both input files before writing and checks that read IDs match in order and record counts agree. Read IDs are the first field of each header, with optional `/1` and `/2` mate suffixes.

| Preset (`-T/--type`) | R1 Regions | R2 Regions |
| :--- | :--- | :--- |
| `cdna` | `7:16,23:32,38:47` (30 bp) | passthrough (no cut) |
| `oligo` | `7:16,23:32` (20 bp) | `1:10,17:26,33:42` (30 bp) |
| `atac` | `7:16,23:32,66:115` (70 bp) | `20:69` (50 bp) |
| `vdj` | `7:16,23:32,38:47,61:` (30 bp + tail) | passthrough (no cut) |
| `c6-cdna` | `1:10,14:23,27:36,43:52,85:94` (50 bp) | passthrough (no cut) |
| `c6-oligo` | `1:10,14:23,27:36,43:52` (40 bp) | `1:10,17:26,30:39,43:52` (40 bp) |

**2. Custom Region Mode**
```bash
# Single-end custom regions
./fqsubC4 -i input.fq.gz -o output.fq.gz -r 7:16,23:32,38:47 -t 8

# Open-ended region (from base 61 to end of read)
./fqsubC4 -i input.fq.gz -o output.fq.gz -r 7:16,23:32,38:47,61:

# Paired-end custom regions
./fqsubC4 -1 R1.fq.gz -2 R2.fq.gz --out1 R1.cut.fq.gz --out2 R2.cut.fq.gz -r 7:16,23:32 --regions2 1:10,17:26,33:42

# Stream uncompressed FASTQ to stdout
./fqsubC4 -i R1.fq.gz -o - -T cdna | head -n 40
```

| Argument | Description |
| :--- | :--- |
| `-i, --input` | Input FASTQ file (single-end; supports `.fq`, `.fastq`, `.gz`) |
| `-o, --output` | Output FASTQ file (single-end; use `-` for stdout, or `.gz` for gzip) |
| `-1, --input1` / `-2, --input2` | Input R1 / R2 FASTQ files (paired-end) |
| `--out1` / `--out2` | Output R1 / R2 FASTQ files (paired-end) |
| `-T, --type` | Preset library type (`cdna`, `oligo`, `atac`, `vdj`, `c6-cdna`, `c6-oligo`) |
| `--read` | Read end for single-end preset mode (`r1` or `r2`, default: `r1`) |
| `-r, --regions` | Comma-separated 1-based regions (`START:END` or `START:`) |
| `--regions2` | Comma-separated 1-based regions for R2 in paired-end custom mode |
| `-t, --threads` | Number of worker threads (default: all CPUs) |
| `-l, --compression-level` | GZIP compression level `1`–`9` (default: `1`) |
| `--force` | Force cutting even if dark-reaction input is detected |
| `--detect-reads` | Reads to sample for dark-reaction detection and default pair check (default: `10000`) |
| `--check-all-pairs` | Validate read IDs and record counts across all paired-end records |

#### `fqvalidator` - FASTQ Validator
A high-speed tool to validate FASTQ integrity and report base quality statistics. Supports validating multiple files sequentially via comma-separated inputs.

```bash
./fqvalidator input1.fq.gz,input2.fq.gz --expected-length 150
```

### 🏎 Performance Optimization
- **Zero-Copy Raw Chunking + `memchr` SIMD**: Reader threads stream 4MB record-aligned raw byte blocks without per-read allocation; worker threads parse 4-line FASTQ records in parallel using SIMD `memchr`.
- **`libdeflater` Batch Compression**: Workers compress complete output buffers directly with `libdeflater` (default level 1, configurable `1`–`9`).
- **Concurrent Paired-End Execution**: Paired-end mode processes R1 and R2 simultaneously on separate thread pools.
- **Histogram-Based Validation**: `fqvalidator` accumulates quality scores in an integer `[u64; 93]` histogram with zero floating-point operations in the hot loop.
- **Global Allocator & Buffer Pooling**: Uses `mimalloc` and reusable `RawChunk` / scratch buffer pools.

---

## License
[MIT](LICENSE)
