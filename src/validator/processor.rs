use crate::validator::types::{BatchStats, PackedBatch};
use std::sync::OnceLock;

static PHRED_TABLE: OnceLock<[f64; 93]> = OnceLock::new();

#[inline]
pub fn phred_table() -> &'static [f64; 93] {
    PHRED_TABLE.get_or_init(|| {
        let mut t = [0.0f64; 93];
        for i in 0..93usize {
            t[i] = 10f64.powf(-(i as f64) / 10.0);
        }
        t
    })
}

pub fn process_batch(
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
