use anyhow::{Context, Result};
use flate2::bufread::MultiGzDecoder;
use std::fs::File;
use std::io::{BufReader, Read};
use std::path::Path;

pub const RAW_CHUNK_SIZE: usize = 4 * 1024 * 1024;

/// A contiguous raw byte chunk containing an exact integer number of complete 4-line FASTQ records.
#[derive(Debug, Clone)]
pub struct RawChunk {
    pub chunk_index: usize,
    pub base_idx: u64,
    pub record_count: usize,
    pub data: Vec<u8>,
}

impl RawChunk {
    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            chunk_index: 0,
            base_idx: 0,
            record_count: 0,
            data: Vec::with_capacity(capacity),
        }
    }

    #[inline]
    pub fn clear(&mut self) {
        self.chunk_index = 0;
        self.base_idx = 0;
        self.record_count = 0;
        self.data.clear();
    }
}

#[inline]
pub fn strip_cr(line: &[u8]) -> &[u8] {
    line.strip_suffix(b"\r").unwrap_or(line)
}

/// Check if a file is gzip-compressed by inspecting magic bytes (`\x1f\x8b`) or `.gz` extension.
pub fn is_gzip_file(path: &Path) -> Result<bool> {
    let mut file =
        File::open(path).with_context(|| format!("Failed to open file: {}", path.display()))?;
    let mut magic = [0u8; 2];
    let n = file.read(&mut magic)?;
    if n == 2 && magic == [0x1f, 0x8b] {
        return Ok(true);
    }
    Ok(path
        .extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz")))
}

/// Open a buffered reader (2MB) with transparent multi-member gzip decoding.
pub fn open_raw_reader(path: &Path) -> Result<Box<dyn Read>> {
    let is_gz = is_gzip_file(path)?;
    let file = File::open(path)
        .with_context(|| format!("Failed to open input file: {}", path.display()))?;
    let buf_reader = BufReader::with_capacity(2 * 1024 * 1024, file);
    if is_gz {
        Ok(Box::new(MultiGzDecoder::new(buf_reader)))
    } else {
        Ok(Box::new(buf_reader))
    }
}

/// Streaming FASTQ chunk reader that aligns chunk boundaries to complete 4-line FASTQ records using SIMD `memchr`.
pub struct FastqChunkReader {
    reader: Box<dyn Read>,
    leftover: Vec<u8>,
    eof: bool,
    next_chunk_index: usize,
    next_base_idx: u64,
    target_chunk_size: usize,
}

impl FastqChunkReader {
    pub fn from_path(path: &Path) -> Result<Self> {
        Self::from_reader(open_raw_reader(path)?, RAW_CHUNK_SIZE)
    }

    pub fn from_reader(reader: Box<dyn Read>, target_chunk_size: usize) -> Result<Self> {
        Ok(Self {
            reader,
            leftover: Vec::with_capacity(64 * 1024),
            eof: false,
            next_chunk_index: 0,
            next_base_idx: 0,
            target_chunk_size: target_chunk_size.max(1),
        })
    }

    fn fill_until(&mut self, buf: &mut Vec<u8>, target_len: usize) -> Result<()> {
        while !self.eof && buf.len() < target_len {
            let old_len = buf.len();
            let to_read = target_len - old_len;
            buf.resize(old_len + to_read, 0);
            match self.reader.read(&mut buf[old_len..]) {
                Ok(0) => {
                    buf.truncate(old_len);
                    self.eof = true;
                }
                Ok(n) => {
                    buf.truncate(old_len + n);
                }
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {
                    buf.truncate(old_len);
                }
                Err(e) => {
                    buf.truncate(old_len);
                    return Err(e.into());
                }
            }
        }
        Ok(())
    }

    pub fn next_chunk(
        &mut self,
        mut chunk: RawChunk,
        max_records: Option<usize>,
    ) -> Result<Option<RawChunk>> {
        if max_records == Some(0) {
            return Ok(None);
        }

        chunk.clear();
        chunk.data.extend_from_slice(&self.leftover);
        self.leftover.clear();

        if self.eof && chunk.data.is_empty() {
            return Ok(None);
        }

        self.fill_until(&mut chunk.data, self.target_chunk_size)?;

        let mut record_count = 0usize;
        let mut last_complete_end = 0usize;
        let mut newline_in_record = 0usize;
        let mut scan_from = 0usize;
        let limit = max_records.unwrap_or(usize::MAX);

        loop {
            for pos in memchr::memchr_iter(b'\n', &chunk.data[scan_from..]) {
                let abs_pos = scan_from + pos;
                newline_in_record += 1;
                if newline_in_record == 4 {
                    record_count += 1;
                    last_complete_end = abs_pos + 1;
                    newline_in_record = 0;
                    if record_count >= limit {
                        break;
                    }
                }
            }

            if record_count >= limit || record_count > 0 || self.eof {
                break;
            }

            scan_from = chunk.data.len();
            let next_target = chunk.data.len() + 1024 * 1024;
            self.fill_until(&mut chunk.data, next_target)?;
        }

        // Handle EOF trailing bytes (e.g., final FASTQ record missing trailing '\n')
        if self.eof && record_count < limit && last_complete_end < chunk.data.len() {
            let trailing = &chunk.data[last_complete_end..];
            let nl_count = memchr::memchr_iter(b'\n', trailing).count();
            if nl_count == 3 && !trailing.ends_with(b"\n") {
                chunk.data.push(b'\n');
                last_complete_end = chunk.data.len();
                record_count += 1;
            } else if trailing.iter().any(|b| !b.is_ascii_whitespace()) {
                anyhow::bail!(
                    "Truncated FASTQ record at EOF (record {}, {} trailing newline(s))",
                    self.next_base_idx + record_count as u64 + 1,
                    nl_count
                );
            }
        }

        if record_count == 0 {
            return Ok(None);
        }

        if last_complete_end < chunk.data.len() {
            self.leftover
                .extend_from_slice(&chunk.data[last_complete_end..]);
            chunk.data.truncate(last_complete_end);
        }

        chunk.chunk_index = self.next_chunk_index;
        chunk.base_idx = self.next_base_idx;
        chunk.record_count = record_count;

        self.next_chunk_index += 1;
        self.next_base_idx += record_count as u64;

        Ok(Some(chunk))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn test_chunk_reader_splits_on_record_boundaries() {
        let fq = b"@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nFFFF\n@r3\nGGGG\n+\nHHHH\n";
        let mut reader = FastqChunkReader::from_reader(Box::new(Cursor::new(fq)), 20).unwrap();

        let c1 = reader
            .next_chunk(RawChunk::with_capacity(64), None)
            .unwrap()
            .unwrap();
        assert_eq!(c1.chunk_index, 0);
        assert_eq!(c1.base_idx, 0);
        assert_eq!(c1.record_count, 1);
        assert_eq!(c1.data, b"@r1\nACGT\n+\nIIII\n");

        let c2 = reader
            .next_chunk(RawChunk::with_capacity(64), None)
            .unwrap()
            .unwrap();
        assert_eq!(c2.chunk_index, 1);
        assert_eq!(c2.base_idx, 1);
        assert_eq!(c2.record_count, 1);
        assert_eq!(c2.data, b"@r2\nTGCA\n+\nFFFF\n");

        let c3 = reader
            .next_chunk(RawChunk::with_capacity(64), None)
            .unwrap()
            .unwrap();
        assert_eq!(c3.chunk_index, 2);
        assert_eq!(c3.base_idx, 2);
        assert_eq!(c3.record_count, 1);
        assert_eq!(c3.data, b"@r3\nGGGG\n+\nHHHH\n");

        assert!(reader
            .next_chunk(RawChunk::with_capacity(64), None)
            .unwrap()
            .is_none());
    }

    #[test]
    fn test_chunk_reader_missing_trailing_newline_and_crlf() {
        let fq = b"@r1\r\nACGT\r\n+\r\nIIII\r\n@r2\r\nTGCA\r\n+\r\nFFFF";
        let mut reader = FastqChunkReader::from_reader(Box::new(Cursor::new(fq)), 1024).unwrap();
        let c1 = reader
            .next_chunk(RawChunk::with_capacity(64), None)
            .unwrap()
            .unwrap();
        assert_eq!(c1.record_count, 2);
        assert!(c1.data.ends_with(b"\n"));
        assert!(reader
            .next_chunk(RawChunk::with_capacity(64), None)
            .unwrap()
            .is_none());
    }

    #[test]
    fn test_chunk_reader_truncated_error() {
        let fq = b"@r1\nACGT\n+\n";
        let mut reader = FastqChunkReader::from_reader(Box::new(Cursor::new(fq)), 1024).unwrap();
        assert!(reader
            .next_chunk(RawChunk::with_capacity(64), None)
            .is_err());
    }

    #[test]
    fn test_chunk_reader_max_records() {
        let fq = b"@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nFFFF\n@r3\nGGGG\n+\nHHHH\n";
        let mut reader = FastqChunkReader::from_reader(Box::new(Cursor::new(fq)), 1024).unwrap();
        let c1 = reader
            .next_chunk(RawChunk::with_capacity(64), Some(2))
            .unwrap()
            .unwrap();
        assert_eq!(c1.record_count, 2);
        assert_eq!(c1.data, b"@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nFFFF\n");
    }
}
