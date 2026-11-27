use anyhow::{Context, Result};
use libdeflater::Compressor;

use crate::batch::{strip_cr, RawChunk};
use crate::extractor::presets::Region;
use crate::extractor::types::ProcessedBatch;

pub(super) struct FastqRecord<'a> {
    pub header: &'a [u8],
    pub seq: &'a [u8],
    pub qual: &'a [u8],
}

pub(super) fn read_record<'a>(data: &mut &'a [u8], record_no: u64) -> Result<FastqRecord<'a>> {
    let mut line = |name| {
        let end = memchr::memchr(b'\n', data)
            .with_context(|| format!("Malformed FASTQ {name} at record {record_no}"))?;
        let bytes = strip_cr(&data[..end]);
        *data = &data[end + 1..];
        Ok::<_, anyhow::Error>(bytes)
    };

    let header = line("header")?;
    if !header.starts_with(b"@") {
        anyhow::bail!("Invalid FASTQ header at record {record_no}: expected '@'");
    }
    let seq = line("sequence")?;
    if !line("'+' line")?.starts_with(b"+") {
        anyhow::bail!("Invalid FASTQ '+' separator at record {record_no}");
    }
    let qual = line("quality")?;
    if seq.len() != qual.len() {
        anyhow::bail!(
            "Invalid FASTQ at record {record_no}: sequence length {} differs from quality length {}",
            seq.len(),
            qual.len()
        );
    }
    Ok(FastqRecord { header, seq, qual })
}

pub fn process_chunk(
    chunk: &RawChunk,
    regions: &[Region],
    raw_buffer: &mut Vec<u8>,
    compressor: &mut Option<Compressor>,
) -> Result<ProcessedBatch> {
    raw_buffer.clear();
    raw_buffer.reserve(chunk.data.len());

    let mut data = chunk.data.as_slice();
    let mut record_no = chunk.base_idx;
    while !data.is_empty() {
        record_no += 1;
        let FastqRecord { header, seq, qual } = read_record(&mut data, record_no)?;

        raw_buffer.extend_from_slice(header);
        raw_buffer.push(b'\n');
        for region in regions {
            raw_buffer.extend_from_slice(region.slice(seq));
        }
        raw_buffer.extend_from_slice(b"\n+\n");
        for region in regions {
            raw_buffer.extend_from_slice(region.slice(qual));
        }
        raw_buffer.push(b'\n');
    }

    let final_data = if let Some(comp) = compressor.as_mut() {
        let max_len = comp.gzip_compress_bound(raw_buffer.len());
        let mut out = vec![0u8; max_len];
        let actual_len = comp
            .gzip_compress(raw_buffer, &mut out)
            .map_err(|e| anyhow::anyhow!("libdeflater gzip compression failed: {:?}", e))?;
        out.truncate(actual_len);
        out
    } else {
        std::mem::take(raw_buffer)
    };

    Ok(ProcessedBatch {
        data: final_data,
        record_count: chunk.record_count,
        batch_index: chunk.chunk_index,
    })
}
