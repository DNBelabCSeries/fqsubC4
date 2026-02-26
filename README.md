# fqsubC4

[![Rust](https://img.shields.io/badge/language-Rust-orange.svg)](https://www.rust-lang.org)
[![Version](https://img.shields.io/badge/version-2.0.0-blue.svg)](Cargo.toml)

A high-performance, memory-efficient toolkit for processing and validating FASTQ files in scRNA-seq workflows.

---

`fqsubC4` is designed for ultra-fast extraction and concatenation of specific regions from FASTQ sequences. It uses a streaming, multi-threaded architecture to handle massive datasets with minimal memory overhead.

### 🚀 Key Features

- **Extremely Fast**: Optimized with `mimalloc`, `rayon`, and `zlib-ng` for maximum throughput.
- **Memory Efficient**: Streaming architecture allows processing of TB-scale FASTQ files on machines with standard RAM.
- **Multi-Region Support**: Extract and concatenate multiple non-contiguous regions from each read.
- **Seamless Compression**: Transparently handles `.gz` input and output.
- **Data Validation**: Includes `fqvalidator`, a high-speed FASTQ integrity checker and statistics reporter.

### 📦 Installation

#### Prerequisites
- Rust and Cargo (latest stable)
- `zlib` / `zlib-ng` development libraries

#### Build from source
```bash
git clone https://github.com/lishuangshuang0616/fqsubC4.git
cd fqsubC4
RUSTFLAGS="-C target-cpu=native" cargo build --release
```
The binaries `fqsubC4` and `fqvalidator` will be located in `target/release/`.

### 🛠 Usage

#### fqsubC4 - Region Extractor
Extract specific regions and concatenate them into a new FASTQ.

```bash
./fqsubC4 -i input.fq.gz -o output.fq.gz -r 7:16,23:32,38:47 -t 8
```

| Argument | Description |
| :--- | :--- |
| `-i, --input` | Input FASTQ file (supports `.fq`, `.fastq`, `.gz`) |
| `-o, --output` | Output FASTQ file (compressed if filename ends in `.gz`) |
| `-r, --regions` | Comma-separated 1-based regions (e.g., `START:END`) |
| `-t, --threads` | Number of processing threads (default: all CPUs) |

#### fqvalidator - FASTQ Validator
A high-speed tool to validate FASTQ integrity and report base quality statistics. Supports validating multiple files sequentially via comma-separated inputs.

```bash
./fqvalidator input1.fq.gz,input2.fq.gz --expected-length 150
```

### 🏎 Performance Optimization
- **Global Allocator**: Uses `mimalloc` to significantly reduce memory allocation overhead.
- **Fast Compression**: Uses `flate2` with `Compression::fast()` to balance speed and compression ratio.
- **Work Stealing**: Uses multi-threaded producers and consumers to maximize CPU utilization.

---

## License
[MIT](LICENSE)