use anyhow::{Context, Result};
use clap::ValueEnum;
use std::fmt;
use std::path::Path;

use crate::batch::{strip_cr, FastqChunkReader, RawChunk, RAW_CHUNK_SIZE};

#[derive(ValueEnum, Debug, Clone, Copy, PartialEq, Eq)]
pub enum LibraryType {
    /// C4 scRNA cDNA (v2/v3/5P): R1 -> 7:16,23:32,38:47 (30bp); R2 -> no cut
    Cdna,
    /// C4 Oligo: R1 -> 7:16,23:32 (20bp); R2 -> 1:10,17:26,33:42 (30bp)
    Oligo,
    /// C4 scATAC: R1 -> 7:16,23:32,66:115 (70bp); R2 -> 20:69 (50bp)
    Atac,
    /// C4 scVDJ: R1 -> 7:16,23:32,38:47,61: (30bp + tail); R2 -> no cut
    Vdj,
    /// C6 / multi-sample cDNA: R1 -> 1:10,14:23,27:36,43:52,85:94 (50bp); R2 -> no cut
    C6Cdna,
    /// C6 / multi-sample Oligo: R1 -> 1:10,14:23,27:36,43:52 (40bp); R2 -> 1:10,17:26,30:39,43:52 (40bp)
    C6Oligo,
}

impl fmt::Display for LibraryType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            LibraryType::Cdna => write!(f, "cdna"),
            LibraryType::Oligo => write!(f, "oligo"),
            LibraryType::Atac => write!(f, "atac"),
            LibraryType::Vdj => write!(f, "vdj"),
            LibraryType::C6Cdna => write!(f, "c6-cdna"),
            LibraryType::C6Oligo => write!(f, "c6-oligo"),
        }
    }
}

#[derive(ValueEnum, Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReadEnd {
    R1,
    R2,
}

impl fmt::Display for ReadEnd {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ReadEnd::R1 => write!(f, "R1"),
            ReadEnd::R2 => write!(f, "R2"),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Region {
    /// 0-based inclusive start position
    pub start: usize,
    /// 0-based exclusive end position (1-based inclusive), or `None` for open-ended (`start:`)
    pub end: Option<usize>,
}

impl Region {
    pub fn parse(s: &str) -> Result<Self> {
        let s = s.trim();
        let parts: Vec<&str> = s.split(':').collect();
        if parts.len() != 2 {
            anyhow::bail!(
                "Invalid region format: '{}'. Expected START:END or START:",
                s
            );
        }

        let start = parts[0]
            .trim()
            .parse::<usize>()
            .with_context(|| format!("Failed to parse start position: '{}'", parts[0]))?;
        if start == 0 {
            anyhow::bail!("Start position must be >= 1 (1-based), got 0 in '{}'", s);
        }

        let end_str = parts[1].trim();
        let end = if end_str.is_empty() {
            None
        } else {
            let end_val = end_str
                .parse::<usize>()
                .with_context(|| format!("Failed to parse end position: '{}'", parts[1]))?;
            if start > end_val {
                anyhow::bail!(
                    "Start position must be <= end position: {}:{}",
                    start,
                    end_val
                );
            }
            Some(end_val)
        };

        Ok(Region {
            start: start - 1,
            end,
        })
    }

    #[inline]
    pub fn slice<'a>(&self, data: &'a [u8]) -> &'a [u8] {
        let end = self.end.map_or(data.len(), |e| e.min(data.len()));
        if self.start < end {
            &data[self.start..end]
        } else {
            &[]
        }
    }
}

impl fmt::Display for Region {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.end {
            Some(e) => write!(f, "{}:{}", self.start + 1, e),
            None => write!(f, "{}:", self.start + 1),
        }
    }
}

pub fn parse_regions(s: &str) -> Result<Vec<Region>> {
    let regions: Vec<Region> = s
        .split(',')
        .map(str::trim)
        .filter(|part| !part.is_empty())
        .map(Region::parse)
        .collect::<Result<_>>()?;
    if regions.is_empty() {
        anyhow::bail!("Regions list cannot be empty");
    }
    Ok(regions)
}

/// Return preset regions for a given library type and read end.
/// Returns `None` when that read end does not require cutting (e.g. cDNA/VDJ/C6-cDNA R2).
pub fn preset_regions(lib_type: LibraryType, read_end: ReadEnd) -> Option<Vec<Region>> {
    let r = |start: usize, end: usize| Region {
        start: start - 1,
        end: Some(end),
    };
    let r_open = |start: usize| Region {
        start: start - 1,
        end: None,
    };

    match (lib_type, read_end) {
        (LibraryType::Cdna, ReadEnd::R1) => Some(vec![r(7, 16), r(23, 32), r(38, 47)]),
        (LibraryType::Cdna, ReadEnd::R2) => None,

        (LibraryType::Oligo, ReadEnd::R1) => Some(vec![r(7, 16), r(23, 32)]),
        (LibraryType::Oligo, ReadEnd::R2) => Some(vec![r(1, 10), r(17, 26), r(33, 42)]),

        (LibraryType::Atac, ReadEnd::R1) => Some(vec![r(7, 16), r(23, 32), r(66, 115)]),
        (LibraryType::Atac, ReadEnd::R2) => Some(vec![r(20, 69)]),

        (LibraryType::Vdj, ReadEnd::R1) => Some(vec![r(7, 16), r(23, 32), r(38, 47), r_open(61)]),
        (LibraryType::Vdj, ReadEnd::R2) => None,

        (LibraryType::C6Cdna, ReadEnd::R1) => {
            Some(vec![r(1, 10), r(14, 23), r(27, 36), r(43, 52), r(85, 94)])
        }
        (LibraryType::C6Cdna, ReadEnd::R2) => None,

        (LibraryType::C6Oligo, ReadEnd::R1) => {
            Some(vec![r(1, 10), r(14, 23), r(27, 36), r(43, 52)])
        }
        (LibraryType::C6Oligo, ReadEnd::R2) => {
            Some(vec![r(1, 10), r(17, 26), r(30, 39), r(43, 52)])
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DetectionOutcome {
    NonDark,
    Dark,
    Unknown,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DetectionReport {
    pub outcome: DetectionOutcome,
    pub dark_count: usize,
    pub non_dark_count: usize,
    pub other_count: usize,
    pub sampled: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ReadClass {
    Dark,
    NonDark,
    Other,
}

#[inline]
fn eq_ci(observed: &[u8], expected: &[u8]) -> bool {
    observed.len() == expected.len() && observed.eq_ignore_ascii_case(expected)
}

#[inline]
fn hamming_ci(observed: &[u8], expected: &[u8]) -> usize {
    observed
        .iter()
        .zip(expected.iter())
        .filter(|(&a, &b)| !a.eq_ignore_ascii_case(&b))
        .count()
}

#[inline]
fn anchor_matches(seq: &[u8], expected: &[u8], start: usize, end: usize, max_mm: usize) -> bool {
    seq.len() >= end && hamming_ci(&seq[start..end], expected) <= max_mm
}

fn classify_read(seq: &[u8], lib_type: LibraryType, read_end: ReadEnd) -> ReadClass {
    let len = seq.len();
    match (lib_type, read_end) {
        (LibraryType::Cdna, ReadEnd::R1) | (LibraryType::Vdj, ReadEnd::R1) => {
            if matches!(len, 30 | 120) {
                ReadClass::Dark
            } else if len > 30
                && ((len >= 6 && eq_ci(&seq[0..6], b"TCTGCG"))
                    || (len >= 22 && eq_ci(&seq[16..22], b"CCTTCC"))
                    || (len >= 37 && eq_ci(&seq[32..37], b"CGATG")))
            {
                ReadClass::NonDark
            } else {
                ReadClass::Other
            }
        }
        (LibraryType::Oligo, ReadEnd::R1) => {
            if matches!(len, 20 | 30 | 120) {
                ReadClass::Dark
            } else if len > 30
                && ((len >= 6 && eq_ci(&seq[0..6], b"TCTGCG"))
                    || (len >= 22 && eq_ci(&seq[16..22], b"CCTTCC")))
            {
                ReadClass::NonDark
            } else {
                ReadClass::Other
            }
        }
        (LibraryType::Oligo, ReadEnd::R2) => {
            if len == 30 {
                ReadClass::Dark
            } else if len > 30
                && ((len >= 16 && eq_ci(&seq[10..16], b"TCTGCG"))
                    || (len >= 32 && eq_ci(&seq[26..32], b"CCTTCC")))
            {
                ReadClass::NonDark
            } else {
                ReadClass::Other
            }
        }
        (LibraryType::Atac, ReadEnd::R1) => {
            if len >= 22 && (eq_ci(&seq[0..6], b"TCTGCG") || eq_ci(&seq[16..22], b"CCTTCC")) {
                ReadClass::NonDark
            } else if len <= 105 {
                ReadClass::Dark
            } else {
                ReadClass::Other
            }
        }
        (LibraryType::Atac, ReadEnd::R2) => {
            if len == 50 {
                ReadClass::Dark
            } else if len >= 19 && hamming_ci(&seq[0..19], b"AGATGTGTATAAGAGACAG") <= 2 {
                ReadClass::NonDark
            } else {
                ReadClass::Other
            }
        }
        (LibraryType::C6Cdna, ReadEnd::R1) => {
            if len == 50 {
                ReadClass::Dark
            } else if len >= 94 {
                let anchors: &[(&[u8], usize, usize, usize)] = &[
                    (b"TCC", 10, 13, 0),
                    (b"TGC", 23, 26, 0),
                    (b"CCACTG", 36, 42, 1),
                    (b"ACGACGCTGACGAGCTAGGCCAGAGCATTCGG", 52, 84, 3),
                ];
                let hits = anchors
                    .iter()
                    .filter(|&&(exp, s, e, mm)| anchor_matches(seq, exp, s, e, mm))
                    .count();
                if hits >= 2 {
                    ReadClass::NonDark
                } else {
                    ReadClass::Other
                }
            } else {
                ReadClass::Other
            }
        }
        (LibraryType::C6Oligo, ReadEnd::R1) => {
            if matches!(len, 40 | 50) {
                ReadClass::Dark
            } else if len >= 52 {
                let anchors: &[(&[u8], usize, usize, usize)] = &[
                    (b"TCC", 10, 13, 0),
                    (b"TGC", 23, 26, 0),
                    (b"CCACTG", 36, 42, 1),
                    (b"ACGACGCTGACGAGCTAGTCCAAGAAGTGAGCATCT", 52, 88, 3),
                ];
                let hits = anchors
                    .iter()
                    .filter(|&&(exp, s, e, mm)| anchor_matches(seq, exp, s, e, mm))
                    .count();
                if hits >= 2 {
                    ReadClass::NonDark
                } else {
                    ReadClass::Other
                }
            } else {
                ReadClass::Other
            }
        }
        (LibraryType::C6Oligo, ReadEnd::R2) => {
            if len == 40 {
                ReadClass::Dark
            } else if len >= 52 && anchor_matches(seq, b"TAGGCT", 10, 16, 1) {
                ReadClass::NonDark
            } else {
                ReadClass::Other
            }
        }
        (LibraryType::Cdna | LibraryType::Vdj | LibraryType::C6Cdna, ReadEnd::R2) => {
            ReadClass::Other
        }
    }
}

pub fn detect_dark_reaction(
    path: &Path,
    lib_type: LibraryType,
    read_end: ReadEnd,
    max_reads: usize,
) -> Result<DetectionReport> {
    let mut reader = FastqChunkReader::from_path(path)?;
    let mut chunk = RawChunk::with_capacity(RAW_CHUNK_SIZE);
    let mut dark_count = 0usize;
    let mut non_dark_count = 0usize;
    let mut other_count = 0usize;
    let mut sampled = 0usize;

    while sampled < max_reads {
        let remaining = max_reads - sampled;
        let Some(filled) = reader.next_chunk(chunk, Some(remaining))? else {
            break;
        };
        let data = &filled.data;
        let mut pos = 0usize;
        while pos < data.len() && sampled < max_reads {
            let nl1 = memchr::memchr(b'\n', &data[pos..])
                .with_context(|| format!("Invalid FASTQ header in {}", path.display()))?;
            let line2_start = pos + nl1 + 1;
            let nl2 = memchr::memchr(b'\n', &data[line2_start..])
                .with_context(|| format!("Invalid FASTQ sequence line in {}", path.display()))?;
            let seq = strip_cr(&data[line2_start..line2_start + nl2]);

            let line3_start = line2_start + nl2 + 1;
            let nl3 = memchr::memchr(b'\n', &data[line3_start..])
                .with_context(|| format!("Invalid FASTQ separator line in {}", path.display()))?;
            let line4_start = line3_start + nl3 + 1;
            let nl4 = memchr::memchr(b'\n', &data[line4_start..])
                .with_context(|| format!("Invalid FASTQ quality line in {}", path.display()))?;
            pos = line4_start + nl4 + 1;

            match classify_read(seq, lib_type, read_end) {
                ReadClass::Dark => dark_count += 1,
                ReadClass::NonDark => non_dark_count += 1,
                ReadClass::Other => other_count += 1,
            }
            sampled += 1;
        }
        chunk = filled;
    }

    let outcome = if sampled == 0 {
        DetectionOutcome::Unknown
    } else if dark_count * 2 > sampled {
        DetectionOutcome::Dark
    } else if non_dark_count * 2 > sampled {
        DetectionOutcome::NonDark
    } else {
        DetectionOutcome::Unknown
    };

    Ok(DetectionReport {
        outcome,
        dark_count,
        non_dark_count,
        other_count,
        sampled,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_region_parse_cases() {
        let r = Region::parse("7:16").unwrap();
        assert_eq!(r.start, 6);
        assert_eq!(r.end, Some(16));
        assert_eq!(r.to_string(), "7:16");

        let single = Region::parse(" 5 : 5 ").unwrap();
        assert_eq!(single.start, 4);
        assert_eq!(single.end, Some(5));
        assert_eq!(single.slice(b"ACGTACGT"), b"A");

        let open = Region::parse("61:").unwrap();
        assert_eq!(open.start, 60);
        assert_eq!(open.end, None);
        assert_eq!(open.to_string(), "61:");
        let mut seq = vec![b'A'; 60];
        seq.extend_from_slice(b"TGCA");
        assert_eq!(open.slice(&seq), b"TGCA");

        assert!(Region::parse("0:10").is_err());
        assert!(Region::parse("10:5").is_err());
        assert!(Region::parse("bad").is_err());
    }

    #[test]
    fn test_all_presets_r1_r2() {
        assert_eq!(
            preset_regions(LibraryType::Cdna, ReadEnd::R1)
                .unwrap()
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>(),
            vec!["7:16", "23:32", "38:47"]
        );
        assert!(preset_regions(LibraryType::Cdna, ReadEnd::R2).is_none());

        assert_eq!(
            preset_regions(LibraryType::Oligo, ReadEnd::R1)
                .unwrap()
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>(),
            vec!["7:16", "23:32"]
        );
        assert_eq!(
            preset_regions(LibraryType::Oligo, ReadEnd::R2)
                .unwrap()
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>(),
            vec!["1:10", "17:26", "33:42"]
        );

        assert_eq!(
            preset_regions(LibraryType::Atac, ReadEnd::R1)
                .unwrap()
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>(),
            vec!["7:16", "23:32", "66:115"]
        );
        assert_eq!(
            preset_regions(LibraryType::Atac, ReadEnd::R2)
                .unwrap()
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>(),
            vec!["20:69"]
        );

        assert_eq!(
            preset_regions(LibraryType::Vdj, ReadEnd::R1)
                .unwrap()
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>(),
            vec!["7:16", "23:32", "38:47", "61:"]
        );
        assert!(preset_regions(LibraryType::Vdj, ReadEnd::R2).is_none());

        assert_eq!(
            preset_regions(LibraryType::C6Cdna, ReadEnd::R1)
                .unwrap()
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>(),
            vec!["1:10", "14:23", "27:36", "43:52", "85:94"]
        );
        assert!(preset_regions(LibraryType::C6Cdna, ReadEnd::R2).is_none());

        assert_eq!(
            preset_regions(LibraryType::C6Oligo, ReadEnd::R1)
                .unwrap()
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>(),
            vec!["1:10", "14:23", "27:36", "43:52"]
        );
        assert_eq!(
            preset_regions(LibraryType::C6Oligo, ReadEnd::R2)
                .unwrap()
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>(),
            vec!["1:10", "17:26", "30:39", "43:52"]
        );
    }

    #[test]
    fn test_classify_read_all_modalities() {
        // cDNA / VDJ R1
        let mut cdna_nondark = vec![b'A'; 50];
        cdna_nondark[0..6].copy_from_slice(b"tctgcg");
        assert_eq!(
            classify_read(&cdna_nondark, LibraryType::Cdna, ReadEnd::R1),
            ReadClass::NonDark
        );
        assert_eq!(
            classify_read(&cdna_nondark, LibraryType::Vdj, ReadEnd::R1),
            ReadClass::NonDark
        );
        assert_eq!(
            classify_read(&[b'A'; 30], LibraryType::Cdna, ReadEnd::R1),
            ReadClass::Dark
        );
        assert_eq!(
            classify_read(&[b'A'; 120], LibraryType::Vdj, ReadEnd::R1),
            ReadClass::Dark
        );

        // Oligo R1 & R2
        let mut oligo_r1 = vec![b'A'; 50];
        oligo_r1[16..22].copy_from_slice(b"CCTTCC");
        assert_eq!(
            classify_read(&oligo_r1, LibraryType::Oligo, ReadEnd::R1),
            ReadClass::NonDark
        );
        assert_eq!(
            classify_read(&[b'A'; 20], LibraryType::Oligo, ReadEnd::R1),
            ReadClass::Dark
        );
        let mut oligo_r2 = vec![b'A'; 50];
        oligo_r2[10..16].copy_from_slice(b"TCTGCG");
        assert_eq!(
            classify_read(&oligo_r2, LibraryType::Oligo, ReadEnd::R2),
            ReadClass::NonDark
        );
        assert_eq!(
            classify_read(&[b'A'; 30], LibraryType::Oligo, ReadEnd::R2),
            ReadClass::Dark
        );

        // ATAC R1 & R2
        let mut atac_r1 = vec![b'A'; 115];
        atac_r1[0..6].copy_from_slice(b"TCTGCG");
        assert_eq!(
            classify_read(&atac_r1, LibraryType::Atac, ReadEnd::R1),
            ReadClass::NonDark
        );
        assert_eq!(
            classify_read(&[b'A'; 70], LibraryType::Atac, ReadEnd::R1),
            ReadClass::Dark
        );
        let mut atac_r2 = vec![b'A'; 69];
        atac_r2[0..19].copy_from_slice(b"AGATGTGTATAAGAGACAG");
        assert_eq!(
            classify_read(&atac_r2, LibraryType::Atac, ReadEnd::R2),
            ReadClass::NonDark
        );
        assert_eq!(
            classify_read(&[b'A'; 50], LibraryType::Atac, ReadEnd::R2),
            ReadClass::Dark
        );

        // C6 cDNA R1
        let mut c6_cdna = vec![b'A'; 94];
        c6_cdna[10..13].copy_from_slice(b"TCC");
        c6_cdna[23..26].copy_from_slice(b"TGC");
        assert_eq!(
            classify_read(&c6_cdna, LibraryType::C6Cdna, ReadEnd::R1),
            ReadClass::NonDark
        );
        assert_eq!(
            classify_read(&[b'A'; 50], LibraryType::C6Cdna, ReadEnd::R1),
            ReadClass::Dark
        );

        // C6 Oligo R1 & R2
        let mut c6_oligo_r1 = vec![b'A'; 52];
        c6_oligo_r1[10..13].copy_from_slice(b"TCC");
        c6_oligo_r1[36..42].copy_from_slice(b"CCACTA"); // 1 mismatch allowed
        assert_eq!(
            classify_read(&c6_oligo_r1, LibraryType::C6Oligo, ReadEnd::R1),
            ReadClass::NonDark
        );
        assert_eq!(
            classify_read(&[b'A'; 40], LibraryType::C6Oligo, ReadEnd::R1),
            ReadClass::Dark
        );
        let mut c6_oligo_r2 = vec![b'A'; 52];
        c6_oligo_r2[10..16].copy_from_slice(b"TAGGCA"); // 1 mismatch allowed
        assert_eq!(
            classify_read(&c6_oligo_r2, LibraryType::C6Oligo, ReadEnd::R2),
            ReadClass::NonDark
        );
        assert_eq!(
            classify_read(&[b'A'; 40], LibraryType::C6Oligo, ReadEnd::R2),
            ReadClass::Dark
        );
    }
}
