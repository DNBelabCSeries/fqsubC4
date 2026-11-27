use flate2::read::MultiGzDecoder;
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

static COUNTER: AtomicUsize = AtomicUsize::new(0);

struct TempDir {
    path: PathBuf,
}

impl TempDir {
    fn new(prefix: &str) -> Self {
        let id = COUNTER.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "fqsub_c4_test_{}_{}_{}",
            prefix,
            std::process::id(),
            id
        ));
        fs::create_dir_all(&path).unwrap();
        Self { path }
    }

    fn file(&self, name: &str) -> PathBuf {
        self.path.join(name)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.path);
    }
}

fn fqsub_bin() -> &'static str {
    env!("CARGO_BIN_EXE_fqsubC4")
}

fn fqval_bin() -> &'static str {
    env!("CARGO_BIN_EXE_fqvalidator")
}

fn write_fastq(path: &Path, records: &[(&str, &str, &str)]) {
    let mut content = String::new();
    for (id, seq, qual) in records {
        content.push('@');
        content.push_str(id);
        content.push('\n');
        content.push_str(seq);
        content.push_str("\n+\n");
        content.push_str(qual);
        content.push('\n');
    }
    fs::write(path, content).unwrap();
}

fn read_maybe_gz(path: &Path) -> String {
    if path.extension().is_some_and(|e| e == "gz") {
        let file = fs::File::open(path).unwrap();
        let mut decoder = MultiGzDecoder::new(file);
        let mut s = String::new();
        decoder.read_to_string(&mut s).unwrap();
        s
    } else {
        fs::read_to_string(path).unwrap()
    }
}

fn make_seq_with_anchors(len: usize, anchors: &[(usize, &str)]) -> (String, String) {
    let mut bytes = vec![b'A'; len];
    for &(pos, anchor) in anchors {
        bytes[pos..pos + anchor.len()].copy_from_slice(anchor.as_bytes());
    }
    // Put distinct bases in barcode/UMI positions so we can verify exact slicing
    let mut qual = vec![b'I'; len];
    for i in 0..len {
        if bytes[i] == b'A' {
            bytes[i] = match i % 4 {
                0 => b'A',
                1 => b'C',
                2 => b'G',
                _ => b'T',
            };
        }
        qual[i] = b'F';
    }
    // Re-apply anchors cleanly
    for &(pos, anchor) in anchors {
        bytes[pos..pos + anchor.len()].copy_from_slice(anchor.as_bytes());
    }
    (
        String::from_utf8(bytes).unwrap(),
        String::from_utf8(qual).unwrap(),
    )
}

#[test]
fn test_custom_single_base_and_open_ended_gz() {
    let dir = TempDir::new("custom");
    let input = dir.file("in.fq");
    let output = dir.file("out.fq.gz");

    let seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTGGGG";
    let qual = "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIFFFF";
    write_fastq(&input, &[("read1", seq, qual)]);

    let status = Command::new(fqsub_bin())
        .args([
            "-i",
            input.to_str().unwrap(),
            "-o",
            output.to_str().unwrap(),
            "-r",
            "5:5,61:",
            "-l",
            "3",
        ])
        .status()
        .unwrap();
    assert!(status.success());

    let out = read_maybe_gz(&output);
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines[0], "@read1");
    assert_eq!(lines[1], format!("{}{}", &seq[4..5], &seq[60..]));
    assert_eq!(lines[2], "+");
    assert_eq!(lines[3], format!("{}{}", &qual[4..5], &qual[60..]));
}

#[test]
fn test_preset_cdna_single_end_and_dark_block() {
    let dir = TempDir::new("cdna");
    let input = dir.file("cdna_r1.fq");
    let output = dir.file("cdna_r1.cut.fq");

    let (seq, qual) = make_seq_with_anchors(100, &[(0, "TCTGCG"), (16, "CCTTCC"), (32, "CGATG")]);
    write_fastq(&input, &[("r1", &seq, &qual), ("r2", &seq, &qual)]);

    let status = Command::new(fqsub_bin())
        .args([
            "-i",
            input.to_str().unwrap(),
            "-o",
            output.to_str().unwrap(),
            "-T",
            "cdna",
        ])
        .status()
        .unwrap();
    assert!(status.success());

    let out = read_maybe_gz(&output);
    let lines: Vec<&str> = out.lines().collect();
    let expected_seq = format!("{}{}{}", &seq[6..16], &seq[22..32], &seq[37..47]);
    assert_eq!(lines[1], expected_seq);
    assert_eq!(lines[1].len(), 30);

    // Passing the already-cut 30bp dark output back into -T cdna must fail without --force
    let blocked_out = dir.file("blocked.fq");
    let blocked = Command::new(fqsub_bin())
        .args([
            "-i",
            output.to_str().unwrap(),
            "-o",
            blocked_out.to_str().unwrap(),
            "-T",
            "cdna",
        ])
        .output()
        .unwrap();
    assert!(!blocked.status.success());
    assert!(!blocked_out.exists());

    // With --force it succeeds
    let forced = Command::new(fqsub_bin())
        .args([
            "-i",
            output.to_str().unwrap(),
            "-o",
            blocked_out.to_str().unwrap(),
            "-T",
            "cdna",
            "--force",
        ])
        .status()
        .unwrap();
    assert!(forced.success());
}

#[test]
fn test_preset_paired_end_oligo_atac_vdj_c6() {
    let dir = TempDir::new("paired");

    // 1. Oligo paired-end
    let (oligo_r1_seq, oligo_r1_qual) = make_seq_with_anchors(50, &[(0, "TCTGCG"), (16, "CCTTCC")]);
    let (oligo_r2_seq, oligo_r2_qual) =
        make_seq_with_anchors(50, &[(10, "TCTGCG"), (26, "CCTTCC")]);
    let in1 = dir.file("oligo_1.fq");
    let in2 = dir.file("oligo_2.fq");
    let out1 = dir.file("oligo_1.cut.fq");
    let out2 = dir.file("oligo_2.cut.fq");
    write_fastq(&in1, &[("r1", &oligo_r1_seq, &oligo_r1_qual)]);
    write_fastq(&in2, &[("r1", &oligo_r2_seq, &oligo_r2_qual)]);
    assert!(Command::new(fqsub_bin())
        .args([
            "-1",
            in1.to_str().unwrap(),
            "-2",
            in2.to_str().unwrap(),
            "--out1",
            out1.to_str().unwrap(),
            "--out2",
            out2.to_str().unwrap(),
            "-T",
            "oligo",
        ])
        .status()
        .unwrap()
        .success());
    assert_eq!(read_maybe_gz(&out1).lines().nth(1).unwrap().len(), 20);
    assert_eq!(read_maybe_gz(&out2).lines().nth(1).unwrap().len(), 30);

    // 2. ATAC paired-end (strict fixed lengths: 70bp and 50bp)
    let (atac_r1_seq, atac_r1_qual) = make_seq_with_anchors(120, &[(0, "TCTGCG"), (16, "CCTTCC")]);
    let (atac_r2_seq, atac_r2_qual) = make_seq_with_anchors(100, &[(0, "AGATGTGTATAAGAGACAG")]);
    let in1 = dir.file("atac_1.fq");
    let in2 = dir.file("atac_2.fq");
    let out1 = dir.file("atac_1.cut.fq");
    let out2 = dir.file("atac_2.cut.fq");
    write_fastq(&in1, &[("r1", &atac_r1_seq, &atac_r1_qual)]);
    write_fastq(&in2, &[("r1", &atac_r2_seq, &atac_r2_qual)]);
    assert!(Command::new(fqsub_bin())
        .args([
            "-1",
            in1.to_str().unwrap(),
            "-2",
            in2.to_str().unwrap(),
            "--out1",
            out1.to_str().unwrap(),
            "--out2",
            out2.to_str().unwrap(),
            "-T",
            "atac",
        ])
        .status()
        .unwrap()
        .success());
    assert_eq!(read_maybe_gz(&out1).lines().nth(1).unwrap().len(), 70);
    assert_eq!(read_maybe_gz(&out2).lines().nth(1).unwrap().len(), 50);

    // 3. VDJ paired-end (R1 cut to 30 + (150-60) = 120bp, R2 passthrough)
    let (vdj_r1_seq, vdj_r1_qual) =
        make_seq_with_anchors(150, &[(0, "TCTGCG"), (16, "CCTTCC"), (32, "CGATG")]);
    let (vdj_r2_seq, vdj_r2_qual) = make_seq_with_anchors(150, &[]);
    let in1 = dir.file("vdj_1.fq");
    let in2 = dir.file("vdj_2.fq");
    let out1 = dir.file("vdj_1.cut.fq");
    let out2 = dir.file("vdj_2.cut.fq");
    write_fastq(&in1, &[("r1", &vdj_r1_seq, &vdj_r1_qual)]);
    write_fastq(&in2, &[("r1", &vdj_r2_seq, &vdj_r2_qual)]);
    assert!(Command::new(fqsub_bin())
        .args([
            "-1",
            in1.to_str().unwrap(),
            "-2",
            in2.to_str().unwrap(),
            "--out1",
            out1.to_str().unwrap(),
            "--out2",
            out2.to_str().unwrap(),
            "-T",
            "vdj",
        ])
        .status()
        .unwrap()
        .success());
    assert_eq!(read_maybe_gz(&out1).lines().nth(1).unwrap().len(), 120);
    assert_eq!(read_maybe_gz(&out2), read_maybe_gz(&in2));

    // 4. C6-cDNA paired-end (R1 -> 50bp, R2 passthrough)
    let (c6_cdna_r1, c6_cdna_q1) = make_seq_with_anchors(
        100,
        &[
            (10, "TCC"),
            (23, "TGC"),
            (36, "CCACTG"),
            (52, "ACGACGCTGACGAGCTAGGCCAGAGCATTCGG"),
        ],
    );
    let in1 = dir.file("c6_cdna_1.fq");
    let in2 = dir.file("c6_cdna_2.fq");
    let out1 = dir.file("c6_cdna_1.cut.fq");
    let out2 = dir.file("c6_cdna_2.cut.fq");
    write_fastq(&in1, &[("r1", &c6_cdna_r1, &c6_cdna_q1)]);
    write_fastq(&in2, &[("r1", &vdj_r2_seq, &vdj_r2_qual)]);
    assert!(Command::new(fqsub_bin())
        .args([
            "-1",
            in1.to_str().unwrap(),
            "-2",
            in2.to_str().unwrap(),
            "--out1",
            out1.to_str().unwrap(),
            "--out2",
            out2.to_str().unwrap(),
            "-T",
            "c6-cdna",
        ])
        .status()
        .unwrap()
        .success());
    assert_eq!(read_maybe_gz(&out1).lines().nth(1).unwrap().len(), 50);
    assert_eq!(read_maybe_gz(&out2), read_maybe_gz(&in2));

    // 5. C6-Oligo paired-end (R1 -> 40bp, R2 -> 40bp)
    let (c6_oligo_r1, c6_oligo_q1) = make_seq_with_anchors(
        90,
        &[
            (10, "TCC"),
            (23, "TGC"),
            (36, "CCACTG"),
            (52, "ACGACGCTGACGAGCTAGTCCAAGAAGTGAGCATCT"),
        ],
    );
    let (c6_oligo_r2, c6_oligo_q2) = make_seq_with_anchors(60, &[(10, "TAGGCT")]);
    let in1 = dir.file("c6_oligo_1.fq");
    let in2 = dir.file("c6_oligo_2.fq");
    let out1 = dir.file("c6_oligo_1.cut.fq");
    let out2 = dir.file("c6_oligo_2.cut.fq");
    write_fastq(&in1, &[("r1", &c6_oligo_r1, &c6_oligo_q1)]);
    write_fastq(&in2, &[("r1", &c6_oligo_r2, &c6_oligo_q2)]);
    assert!(Command::new(fqsub_bin())
        .args([
            "-1",
            in1.to_str().unwrap(),
            "-2",
            in2.to_str().unwrap(),
            "--out1",
            out1.to_str().unwrap(),
            "--out2",
            out2.to_str().unwrap(),
            "-T",
            "c6-oligo",
        ])
        .status()
        .unwrap()
        .success());
    assert_eq!(read_maybe_gz(&out1).lines().nth(1).unwrap().len(), 40);
    assert_eq!(read_maybe_gz(&out2).lines().nth(1).unwrap().len(), 40);
}

#[test]
fn test_fqvalidator_max_records_zero_and_error_cap() {
    let dir = TempDir::new("val");
    let valid_fq = dir.file("valid.fq");
    write_fastq(&valid_fq, &[("r1", "ACGT", "IIII"), ("r2", "TGCA", "IIII")]);

    let out = Command::new(fqval_bin())
        .args([valid_fq.to_str().unwrap(), "--max-records", "0"])
        .output()
        .unwrap();
    assert!(out.status.success());
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("Total reads      : 0"));

    // Create file with 25 invalid-length records to verify error capping at 20
    let bad_fq = dir.file("bad.fq");
    let recs: Vec<(String, &str, &str)> = (0..25)
        .map(|i| (format!("r{}", i), "ACGT", "IIII"))
        .collect();
    let refs: Vec<(&str, &str, &str)> = recs
        .iter()
        .map(|(id, s, q)| (id.as_str(), *s, *q))
        .collect();
    write_fastq(&bad_fq, &refs);

    let out_bad = Command::new(fqval_bin())
        .args([
            bad_fq.to_str().unwrap(),
            "--expected-length",
            "10",
            "-t",
            "4",
        ])
        .output()
        .unwrap();
    assert!(!out_bad.status.success());
    let stdout_bad = String::from_utf8_lossy(&out_bad.stdout);
    assert!(stdout_bad.contains("25 error(s), first 20 shown"));
    let shown_errors = stdout_bad.matches("    ✗ ").count();
    assert_eq!(shown_errors, 20);
}

#[test]
fn test_stdout_pipe_mode() {
    let dir = TempDir::new("stdout");
    let input = dir.file("in.fq");
    let (seq, qual) = make_seq_with_anchors(100, &[(0, "TCTGCG"), (16, "CCTTCC"), (32, "CGATG")]);
    write_fastq(&input, &[("r1", &seq, &qual), ("r2", &seq, &qual)]);

    let out = Command::new(fqsub_bin())
        .args(["-i", input.to_str().unwrap(), "-o", "-", "-T", "cdna"])
        .output()
        .unwrap();
    assert!(out.status.success());

    let stdout = String::from_utf8(out.stdout).unwrap();
    let lines: Vec<&str> = stdout.lines().collect();
    assert_eq!(lines.len(), 8);
    assert_eq!(lines[0], "@r1");
    assert_eq!(lines[1].len(), 30);
    assert_eq!(lines[4], "@r2");
    assert_eq!(lines[5].len(), 30);

    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(stderr.contains("Results written to stdout"));
}

#[test]
fn test_multi_chunk_gz_roundtrip_and_ordering() {
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;

    let dir = TempDir::new("multichunk");
    let input_gz = dir.file("large.fq.gz");
    let output_gz = dir.file("large.out.fq.gz");

    // Generate ~6MB uncompressed (> 4MB RAW_CHUNK_SIZE) so multiple chunks are processed across workers
    let n_reads = 25_000usize;
    {
        let file = fs::File::create(&input_gz).unwrap();
        let mut enc = GzEncoder::new(file, Compression::fast());
        let seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let qual = "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII";
        for i in 0..n_reads {
            writeln!(enc, "@read_{:06}", i).unwrap();
            writeln!(enc, "{}", seq).unwrap();
            writeln!(enc, "+").unwrap();
            writeln!(enc, "{}", qual).unwrap();
        }
        enc.finish().unwrap();
    }

    let status = Command::new(fqsub_bin())
        .args([
            "-i",
            input_gz.to_str().unwrap(),
            "-o",
            output_gz.to_str().unwrap(),
            "-r",
            "7:16,23:32,38:47",
            "-t",
            "4",
        ])
        .status()
        .unwrap();
    assert!(status.success());

    let out = read_maybe_gz(&output_gz);
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines.len(), n_reads * 4);
    assert_eq!(lines[0], "@read_000000");
    assert_eq!(lines[1].len(), 30);
    assert_eq!(
        lines[(n_reads - 1) * 4],
        format!("@read_{:06}", n_reads - 1)
    );

    // Also validate the libdeflater multi-member gzip output with fqvalidator
    let val_status = Command::new(fqval_bin())
        .args([
            output_gz.to_str().unwrap(),
            "--expected-length",
            "30",
            "-t",
            "4",
        ])
        .status()
        .unwrap();
    assert!(val_status.success());
}

#[test]
fn test_output_cannot_alias_an_input_or_another_output() {
    let dir = TempDir::new("alias");
    let input = dir.file("in.fq");
    let mate = dir.file("mate.fq");
    let alias = dir.file("alias.fq");
    let output = dir.file("out.fq");
    write_fastq(&input, &[("read", "AC", "II")]);
    write_fastq(&mate, &[("read", "GT", "II")]);
    let original = fs::read(&input).unwrap();
    fs::hard_link(&input, &alias).unwrap();

    let single = Command::new(fqsub_bin())
        .arg("-i")
        .arg(&input)
        .arg("-o")
        .arg(&alias)
        .args(["-r", "1:1", "-t", "1"])
        .output()
        .unwrap();
    assert!(!single.status.success());
    assert_eq!(fs::read(&input).unwrap(), original);

    #[cfg(unix)]
    {
        fs::remove_file(&alias).unwrap();
        std::os::unix::fs::symlink(&input, &alias).unwrap();
    }

    let paired = |out1: &Path, out2: &Path| {
        Command::new(fqsub_bin())
            .arg("-1")
            .arg(&input)
            .arg("-2")
            .arg(&mate)
            .arg("--out1")
            .arg(out1)
            .arg("--out2")
            .arg(out2)
            .args(["-r", "1:1", "-t", "1"])
            .output()
            .unwrap()
    };
    assert!(!paired(&output, &alias).status.success());
    assert!(!output.exists());
    assert_eq!(fs::read(&input).unwrap(), original);

    fs::remove_file(&alias).unwrap();
    fs::write(&output, b"existing output").unwrap();
    fs::hard_link(&output, &alias).unwrap();
    assert!(!paired(&output, &alias).status.success());
    assert_eq!(fs::read(&output).unwrap(), b"existing output");

    if dir.file("OUT.FQ").exists() {
        let lower = dir.file("new.fq");
        let upper = dir.file("NEW.FQ");
        assert!(!paired(&lower, &upper).status.success());
        assert!(!lower.exists());
    }
}

#[test]
fn test_paired_validates_read_ids_and_counts_before_writing() {
    let dir = TempDir::new("pair_validation");
    let r1 = dir.file("r1.fq");
    let r2 = dir.file("r2.fq");
    let out1 = dir.file("out1.fq");
    let out2 = dir.file("out2.fq");
    write_fastq(&r1, &[("a/1 1:N:0:1", "AC", "II"), ("b/1", "GT", "II")]);

    let paired = || {
        Command::new(fqsub_bin())
            .arg("-1")
            .arg(&r1)
            .arg("-2")
            .arg(&r2)
            .arg("--out1")
            .arg(&out1)
            .arg("--out2")
            .arg(&out2)
            .args(["-r", "1:1", "-t", "1"])
            .output()
            .unwrap()
    };
    write_fastq(&r2, &[("a/2 2:N:0:1", "GT", "II")]);
    let result = paired();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("different record counts at record 2"));
    assert!(!out1.exists() && !out2.exists());

    write_fastq(&r2, &[("b/2", "GT", "II"), ("a/2", "AC", "II")]);
    let result = paired();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr)
        .contains("read IDs differ or are empty at record 1"));
    assert!(!out1.exists() && !out2.exists());

    write_fastq(&r2, &[("a/2 2:N:0:1", "GT", "II"), ("b/2", "AC", "II")]);
    assert!(paired().status.success());
    assert_eq!(fs::read(&out2).unwrap(), fs::read(&r2).unwrap());

    // Sampled pair validation (--detect-reads 1) only checks record 1; --check-all-pairs checks all
    write_fastq(&r2, &[("a/2 2:N:0:1", "GT", "II")]);
    assert!(Command::new(fqsub_bin())
        .arg("-1")
        .arg(&r1)
        .arg("-2")
        .arg(&r2)
        .arg("--out1")
        .arg(&out1)
        .arg("--out2")
        .arg(&out2)
        .args(["-r", "1:1", "-t", "1", "--detect-reads", "1"])
        .status()
        .unwrap()
        .success());

    let full_check = Command::new(fqsub_bin())
        .arg("-1")
        .arg(&r1)
        .arg("-2")
        .arg(&r2)
        .arg("--out1")
        .arg(&out1)
        .arg("--out2")
        .arg(&out2)
        .args(["-r", "1:1", "-t", "1", "--detect-reads", "1", "--check-all-pairs"])
        .output()
        .unwrap();
    assert!(!full_check.status.success());
    assert!(String::from_utf8_lossy(&full_check.stderr)
        .contains("different record counts at record 2"));
}

#[test]
fn test_atac_r2_without_anchor_uses_length_to_detect_dark_reads() {
    let dir = TempDir::new("atac_detection");
    let input = dir.file("r2.fq");
    let output = dir.file("out.fq");
    let run = || {
        Command::new(fqsub_bin())
            .arg("-i")
            .arg(&input)
            .arg("-o")
            .arg(&output)
            .args(["-T", "atac", "--read", "r2", "-t", "1"])
            .output()
            .unwrap()
    };

    write_fastq(&input, &[("read", &"A".repeat(50), &"I".repeat(50))]);
    let result = run();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("already dark-reaction"));
    assert!(!output.exists());

    write_fastq(&input, &[("read", &"A".repeat(100), &"I".repeat(100))]);
    let result = run();
    assert!(result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("could not confidently classify"));
    assert_eq!(read_maybe_gz(&output).lines().nth(1).unwrap().len(), 50);
}

#[test]
fn test_extraction_handles_extreme_regions_empty_gzip_and_invalid_lengths() {
    let dir = TempDir::new("extract_edges");
    let input = dir.file("in.fq");
    let output = dir.file("out.fq.gz");
    let extract = |region: &str| {
        Command::new(fqsub_bin())
            .arg("-i")
            .arg(&input)
            .arg("-o")
            .arg(&output)
            .args(["-r", region, "-t", "1"])
            .output()
            .unwrap()
    };

    fs::write(&input, b"").unwrap();
    assert!(extract("1:2").status.success());
    assert!(fs::read(&output).unwrap().starts_with(&[0x1f, 0x8b]));
    assert_eq!(read_maybe_gz(&output), "");

    write_fastq(&input, &[("read", "ACGT", "IIII")]);
    assert!(extract(&format!("1:{0},1:{0}", usize::MAX))
        .status
        .success());
    assert_eq!(read_maybe_gz(&output), "@read\nACGTACGT\n+\nIIIIIIII\n");

    write_fastq(&input, &[("read", "ACGT", "II")]);
    let result = extract("1:1");
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr)
        .contains("at record 1: sequence length 4 differs from quality length 2"));
}
