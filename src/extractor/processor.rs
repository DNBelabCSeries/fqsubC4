use anyhow::Result;
use flate2::write::GzEncoder;
use flate2::Compression;
use std::io::Write;

use crate::extractor::cli::Region;
use crate::extractor::types::{PackedBatch, ProcessedBatch};

pub fn process_batch(
    batch: PackedBatch,
    regions: &[Region],
    compress: bool,
) -> Result<ProcessedBatch> {
    let mut raw_buffer =
        Vec::with_capacity(batch.seq_buf.len() + batch.id_buf.len() + batch.record_count * 5);
    let record_count = batch.record_count;

    let mut seq_off = 0usize;
    let mut qual_off = 0usize;
    let mut id_off = 0usize;

    for i in 0..record_count {
        let seq_len = batch.seq_lens[i] as usize;
        let qual_len = batch.qual_lens[i] as usize;
        let id_len = batch.id_lens[i] as usize;

        let seq = &batch.seq_buf[seq_off..seq_off + seq_len];
        let qual = if qual_len > 0 {
            &batch.qual_buf[qual_off..qual_off + qual_len]
        } else {
            &[]
        };
        let id = &batch.id_buf[id_off..id_off + id_len];

        seq_off += seq_len;
        qual_off += qual_len;
        id_off += id_len;

        raw_buffer.push(b'@');
        raw_buffer.extend_from_slice(id);
        raw_buffer.push(b'\n');

        for region in regions {
            let end = seq.len().min(region.end);
            if region.start < end {
                raw_buffer.extend_from_slice(&seq[region.start..end]);
            }
        }
        raw_buffer.extend_from_slice(b"\n+\n");

        if qual_len > 0 {
            for region in regions {
                let end = qual.len().min(region.end);
                if region.start < end {
                    raw_buffer.extend_from_slice(&qual[region.start..end]);
                }
            }
        }
        raw_buffer.push(b'\n');
    }

    // Compress if needed — use fast (level 1) for best speed/size tradeoff
    let final_data = if compress {
        let mut encoder = GzEncoder::new(
            Vec::with_capacity(raw_buffer.len() / 2),
            Compression::fast(),
        );
        encoder.write_all(&raw_buffer)?;
        encoder.finish()?
    } else {
        raw_buffer
    };

    Ok(ProcessedBatch {
        data: final_data,
        record_count,
        batch_index: batch.batch_index,
    })
}
