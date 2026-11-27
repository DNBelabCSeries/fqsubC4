/// Struct to hold a batch of processed records ready for writing.
pub struct ProcessedBatch {
    pub data: Vec<u8>,       // Compressed or raw data
    pub record_count: usize, // Number of records in this batch (for statistics)
    pub batch_index: usize,
}
