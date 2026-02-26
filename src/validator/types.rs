use std::collections::HashMap;

pub struct PackedBatch {
    pub base_idx: u64,
    pub record_count: usize,
    pub seq_buf: Vec<u8>,
    pub qual_buf: Vec<u8>,
    pub id_buf: Vec<u8>,
    pub seq_lens: Vec<u32>,
    pub qual_lens: Vec<u32>,
    pub id_lens: Vec<u32>,
}

impl PackedBatch {
    pub fn with_capacity(n: usize) -> Self {
        PackedBatch {
            base_idx: 0,
            record_count: 0,
            seq_buf: Vec::with_capacity(n * 150),
            qual_buf: Vec::with_capacity(n * 150),
            id_buf: Vec::with_capacity(n * 30),
            seq_lens: Vec::with_capacity(n),
            qual_lens: Vec::with_capacity(n),
            id_lens: Vec::with_capacity(n),
        }
    }

    #[inline]
    pub fn push(&mut self, id: &[u8], seq: &[u8], qual: &[u8]) {
        self.id_buf.extend_from_slice(id);
        self.id_lens.push(id.len() as u32);
        self.seq_buf.extend_from_slice(seq);
        self.seq_lens.push(seq.len() as u32);
        self.qual_buf.extend_from_slice(qual);
        self.qual_lens.push(qual.len() as u32);
        self.record_count += 1;
    }

    pub fn is_empty(&self) -> bool {
        self.record_count == 0
    }
}

#[derive(Default)]
pub struct BatchStats {
    pub record_count: u64,
    pub total_bases: u64,
    pub q30_bases: u64,
    pub qual_prob_sum: f64,
    pub min_len: usize,
    pub max_len: usize,
    pub length_counts: HashMap<usize, u64>,
    pub errors: Vec<String>,
}

impl BatchStats {
    pub fn new() -> Self {
        Self {
            min_len: usize::MAX,
            ..Default::default()
        }
    }

    pub fn merge(&mut self, other: BatchStats) {
        self.record_count += other.record_count;
        self.total_bases += other.total_bases;
        self.q30_bases += other.q30_bases;
        self.qual_prob_sum += other.qual_prob_sum;
        self.min_len = self.min_len.min(other.min_len);
        self.max_len = self.max_len.max(other.max_len);
        for (k, v) in other.length_counts {
            *self.length_counts.entry(k).or_insert(0) += v;
        }
        self.errors.extend(other.errors);
    }
}
