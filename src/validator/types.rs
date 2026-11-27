use std::collections::HashMap;

pub struct BatchStats {
    pub record_count: u64,
    pub total_bases: u64,
    pub qual_hist: [u64; 93],
    pub min_len: usize,
    pub max_len: usize,
    pub length_counts_small: [u64; 512],
    pub length_counts_large: HashMap<usize, u64>,
    pub total_errors: u64,
    pub errors: Vec<String>,
}

impl Default for BatchStats {
    fn default() -> Self {
        Self::new()
    }
}

impl BatchStats {
    pub fn new() -> Self {
        Self {
            record_count: 0,
            total_bases: 0,
            qual_hist: [0; 93],
            min_len: usize::MAX,
            max_len: 0,
            length_counts_small: [0; 512],
            length_counts_large: HashMap::new(),
            total_errors: 0,
            errors: Vec::new(),
        }
    }

    pub fn merge(&mut self, other: BatchStats, max_errors: usize) {
        self.record_count += other.record_count;
        self.total_bases += other.total_bases;
        for (dst, src) in self.qual_hist.iter_mut().zip(other.qual_hist.iter()) {
            *dst += *src;
        }
        self.min_len = self.min_len.min(other.min_len);
        self.max_len = self.max_len.max(other.max_len);
        for (dst, src) in self
            .length_counts_small
            .iter_mut()
            .zip(other.length_counts_small.iter())
        {
            *dst += *src;
        }
        for (k, v) in other.length_counts_large {
            *self.length_counts_large.entry(k).or_insert(0) += v;
        }
        self.total_errors += other.total_errors;
        if self.errors.len() < max_errors {
            let remaining = max_errors - self.errors.len();
            self.errors.extend(other.errors.into_iter().take(remaining));
        }
    }

    pub fn q30_bases(&self) -> u64 {
        self.qual_hist[30..].iter().sum()
    }

    pub fn avg_qual(&self, ptable: &[f64; 93]) -> f64 {
        if self.total_bases == 0 {
            return 0.0;
        }
        let prob_sum: f64 = self
            .qual_hist
            .iter()
            .enumerate()
            .filter(|(_, &cnt)| cnt > 0)
            .map(|(phred, &cnt)| ptable[phred] * cnt as f64)
            .sum();
        let mean_err = prob_sum / self.total_bases as f64;
        -10.0 * mean_err.log10()
    }

    pub fn sorted_length_counts(&self) -> Vec<(usize, u64)> {
        let mut counts = Vec::new();
        for (len, &cnt) in self.length_counts_small.iter().enumerate() {
            if cnt > 0 {
                counts.push((len, cnt));
            }
        }
        let mut large: Vec<(usize, u64)> = self
            .length_counts_large
            .iter()
            .map(|(&k, &v)| (k, v))
            .collect();
        large.sort_by_key(|&(k, _)| k);
        counts.extend(large);
        counts
    }
}
