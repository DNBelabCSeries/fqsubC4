#[derive(Debug, Clone)]
pub struct PackedBatch {
    pub batch_index: usize,
    pub record_count: usize,
    pub seq_buf: Vec<u8>,
    pub qual_buf: Vec<u8>,
    pub id_buf: Vec<u8>,
    pub seq_lens: Vec<u32>,
    pub qual_lens: Vec<u32>,
    pub id_lens: Vec<u32>,
}

impl PackedBatch {
    pub fn with_capacity(batch_index: usize, capacity: usize) -> Self {
        // 150 bp average read length, 30 average id length
        PackedBatch {
            batch_index,
            record_count: 0,
            seq_buf: Vec::with_capacity(capacity * 150),
            qual_buf: Vec::with_capacity(capacity * 150),
            id_buf: Vec::with_capacity(capacity * 30),
            seq_lens: Vec::with_capacity(capacity),
            qual_lens: Vec::with_capacity(capacity),
            id_lens: Vec::with_capacity(capacity),
        }
    }

    #[inline]
    pub fn push(&mut self, id: &[u8], seq: &[u8], qual: &[u8]) {
        self.id_buf.extend_from_slice(id);
        self.id_lens.push(id.len() as u32);
        self.seq_buf.extend_from_slice(seq);
        self.seq_lens.push(seq.len() as u32);
        if !qual.is_empty() {
            self.qual_buf.extend_from_slice(qual);
            self.qual_lens.push(qual.len() as u32);
        } else {
            self.qual_lens.push(0);
        }
        self.record_count += 1;
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.record_count == 0
    }
}

// Struct to hold a batch of processed records
pub struct ProcessedBatch {
    pub data: Vec<u8>,       // Compressed or raw data
    pub record_count: usize, // Number of records in this batch (for statistics)
    pub batch_index: usize,
}
