use anyhow::{Context, Result};
use std::path::Path;

use crate::batch::{FastqChunkReader, RawChunk, RAW_CHUNK_SIZE};

use super::processor::read_record;

struct MateReader {
    reader: FastqChunkReader,
    chunk: RawChunk,
    offset: usize,
    read_so_far: usize,
}

impl MateReader {
    fn open(path: &Path) -> Result<Self> {
        Ok(Self {
            reader: FastqChunkReader::from_path(path)?,
            chunk: RawChunk::with_capacity(RAW_CHUNK_SIZE),
            offset: 0,
            read_so_far: 0,
        })
    }

    fn next_header(&mut self, record_no: u64, max_pairs: Option<usize>) -> Result<Option<&[u8]>> {
        if max_pairs.is_some_and(|limit| self.read_so_far >= limit) {
            return Ok(None);
        }

        if self.offset == self.chunk.data.len() {
            let remaining = max_pairs.map(|limit| limit.saturating_sub(self.read_so_far));
            let buffer = std::mem::replace(&mut self.chunk, RawChunk::with_capacity(0));
            let Some(chunk) = self.reader.next_chunk(buffer, remaining)? else {
                return Ok(None);
            };
            self.chunk = chunk;
            self.offset = 0;
        }

        let mut remaining = &self.chunk.data[self.offset..];
        let record = read_record(&mut remaining, record_no)?;
        self.offset = self.chunk.data.len() - remaining.len();
        self.read_so_far += 1;
        Ok(Some(record.header))
    }
}

fn mate_id<'a>(header: &'a [u8], mate_suffix: &[u8]) -> Option<&'a [u8]> {
    let id = header[1..].split(u8::is_ascii_whitespace).next()?;
    let id = id.strip_suffix(mate_suffix).unwrap_or(id);
    (!id.is_empty()).then_some(id)
}

pub(super) fn validate_pairs(
    input1: &Path,
    input2: &Path,
    max_pairs: Option<usize>,
) -> Result<()> {
    let mut r1 = MateReader::open(input1)?;
    let mut r2 = MateReader::open(input2)?;
    let mut record_no = 1;
    loop {
        if max_pairs.is_some_and(|limit| (record_no as usize) > limit) {
            return Ok(());
        }
        let a = r1
            .next_header(record_no, max_pairs)
            .with_context(|| format!("Reading R1 {}", input1.display()))?;
        let b = r2
            .next_header(record_no, max_pairs)
            .with_context(|| format!("Reading R2 {}", input2.display()))?;
        match (a, b) {
            (None, None) => return Ok(()),
            (Some(a), Some(b)) => {
                let id1 = mate_id(a, b"/1");
                if id1.is_none() || id1 != mate_id(b, b"/2") {
                    anyhow::bail!(
                        "R1 and R2 read IDs differ or are empty at record {record_no}: {:?} vs {:?}",
                        String::from_utf8_lossy(a),
                        String::from_utf8_lossy(b)
                    );
                }
            }
            _ => anyhow::bail!("R1 and R2 have different record counts at record {record_no}"),
        }
        record_no += 1;
    }
}
