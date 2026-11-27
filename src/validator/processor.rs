use std::sync::OnceLock;

use crate::batch::{strip_cr, RawChunk};
use crate::validator::types::BatchStats;

static PHRED_TABLE: OnceLock<[f64; 93]> = OnceLock::new();

const fn build_valid_iupac() -> [bool; 256] {
    let mut table = [false; 256];
    let bases = b"ATGCNRYSWKMBDHVatgcnryswkmbdhv";
    let mut i = 0;
    while i < bases.len() {
        table[bases[i] as usize] = true;
        i += 1;
    }
    table
}

static VALID_IUPAC: [bool; 256] = build_valid_iupac();

#[inline]
pub fn phred_table() -> &'static [f64; 93] {
    PHRED_TABLE.get_or_init(|| {
        let mut t = [0.0f64; 93];
        for (i, slot) in t.iter_mut().enumerate() {
            *slot = 10f64.powf(-(i as f64) / 10.0);
        }
        t
    })
}

pub fn process_chunk(
    chunk: &RawChunk,
    expected_length: Option<usize>,
    max_errors: usize,
) -> BatchStats {
    let mut stats = BatchStats::new();
    let data = &chunk.data;
    let mut pos = 0usize;
    let mut i = 0usize;

    while pos < data.len() {
        let record_no = chunk.base_idx + i as u64 + 1;
        i += 1;

        let Some(nl1) = memchr::memchr(b'\n', &data[pos..]) else {
            break;
        };
        let line1 = strip_cr(&data[pos..pos + nl1]);
        let l2_start = pos + nl1 + 1;

        let Some(nl2) = memchr::memchr(b'\n', &data[l2_start..]) else {
            break;
        };
        let seq = strip_cr(&data[l2_start..l2_start + nl2]);
        let l3_start = l2_start + nl2 + 1;

        let Some(nl3) = memchr::memchr(b'\n', &data[l3_start..]) else {
            break;
        };
        let line3 = strip_cr(&data[l3_start..l3_start + nl3]);
        let l4_start = l3_start + nl3 + 1;

        let Some(nl4) = memchr::memchr(b'\n', &data[l4_start..]) else {
            break;
        };
        let qual = strip_cr(&data[l4_start..l4_start + nl4]);
        pos = l4_start + nl4 + 1;

        stats.record_count += 1;

        let id = line1.strip_prefix(b"@").unwrap_or(line1);
        if !line1.starts_with(b"@") {
            stats.total_errors += 1;
            if stats.errors.len() < max_errors {
                stats.errors.push(format!(
                    "Record {} ({}): header does not start with '@'",
                    record_no,
                    String::from_utf8_lossy(id),
                ));
            }
        }
        if !line3.starts_with(b"+") {
            stats.total_errors += 1;
            if stats.errors.len() < max_errors {
                stats.errors.push(format!(
                    "Record {} ({}): separator line does not start with '+'",
                    record_no,
                    String::from_utf8_lossy(id),
                ));
            }
        }

        let seq_len = seq.len();
        let qual_len = qual.len();

        // 1. seq / qual length mismatch
        if seq_len != qual_len {
            stats.total_errors += 1;
            if stats.errors.len() < max_errors {
                stats.errors.push(format!(
                    "Record {} ({}): seq_len={} qual_len={}",
                    record_no,
                    String::from_utf8_lossy(id),
                    seq_len,
                    qual_len,
                ));
            }
        }

        // 2. expected length
        if let Some(exp) = expected_length {
            if seq_len != exp {
                stats.total_errors += 1;
                if stats.errors.len() < max_errors {
                    stats.errors.push(format!(
                        "Record {} ({}): expected len={}, got {}",
                        record_no,
                        String::from_utf8_lossy(id),
                        exp,
                        seq_len,
                    ));
                }
            }
        }

        // 3. invalid bases (IUPAC whitelist lookup table)
        if seq.iter().any(|&b| !VALID_IUPAC[b as usize]) {
            stats.total_errors += 1;
            if stats.errors.len() < max_errors {
                stats.errors.push(format!(
                    "Record {} ({}): contains invalid base character",
                    record_no,
                    String::from_utf8_lossy(id),
                ));
            }
        }

        // Statistics
        stats.min_len = stats.min_len.min(seq_len);
        stats.max_len = stats.max_len.max(seq_len);
        stats.total_bases += seq_len as u64;
        if seq_len < stats.length_counts_small.len() {
            stats.length_counts_small[seq_len] += 1;
        } else {
            *stats.length_counts_large.entry(seq_len).or_insert(0) += 1;
        }

        // Quality: pure integer histogram (zero floating-point ops in hot loop)
        for &q in qual {
            let phred = (q.saturating_sub(33) as usize).min(92);
            stats.qual_hist[phred] += 1;
        }
    }

    stats
}
