//! Gaps that at least half of the reads share.
//!
//! A single read cannot tell a sequencing error from a real gap that the
//! aligner placed badly; all reads together can.
//!
//! - A shared gap that is not whole codons is part of the sample. Other gaps next
//!   to it stay as the aligner placed them, so that the reads still agree and
//!   a later step can solve the frameshift from the consensus of all reads.
//! - A shared deletion of whole codons looks longer or shorter in reads with an
//!   error next to it. Their deletion moves to the start or end of the shared
//!   one, so that the codon next to the deletion is complete.

use std::collections::HashMap;

use crate::ends::{in_read, in_ref, size, Cigar};

/// A gap is shared if at least this percentage of the reads has it.
pub const SHARED: usize = 50;
/// Missing bases of a homopolymer can be a real deletion from this percentage on.
/// Three of seven A can be missing in 20% of all Nanopore reads, and by chance in
/// more of a small sample.
pub const COMMON: usize = 33;
/// Difference to the length of the shared deletion that can be an error.
const MAX_LENGTH_ERROR: usize = 2;
/// Bases that move from one side of a deletion to the other.
const MAX_MOVE: usize = 2;

/// Number of reference bases before the gap, `I` or `D`, length.
pub type Gap = (usize, u8, usize);
/// Gaps that at least [`COMMON`] percent of the reads have, with the percentage.
pub type CommonGaps = HashMap<Gap, usize>;

/// Gaps and depth, counted in a part of the reads.
pub struct GapCounts {
    starts: Vec<usize>,
    ends: Vec<usize>,
    gaps: HashMap<Gap, usize>,
}

impl GapCounts {
    pub fn new(ref_len: usize) -> Self {
        GapCounts { starts: vec![0; ref_len + 1], ends: vec![0; ref_len + 1], gaps: HashMap::new() }
    }

    /// Count a read. `start` is the number of reference bases before it.
    pub fn add(&mut self, start: usize, cigar: &[(usize, u8)], is_counted: impl Fn(Gap) -> bool) {
        let end = start + size(cigar, in_ref);
        if end >= self.ends.len() {
            return;
        }
        self.starts[start] += 1;
        self.ends[end] += 1;
        let mut ref_idx = start;
        for &(len, op) in cigar {
            if matches!(op, b'I' | b'D') && is_counted((ref_idx, op, len)) {
                *self.gaps.entry((ref_idx, op, len)).or_default() += 1;
            }
            ref_idx += if in_ref(op) { len } else { 0 };
        }
    }

    pub fn merge(&mut self, other: GapCounts) {
        let add = |sum: &mut [usize], part: &[usize]| sum.iter_mut().zip(part).for_each(|(a, b)| *a += b);
        add(&mut self.starts, &other.starts);
        add(&mut self.ends, &other.ends);
        other.gaps.into_iter().for_each(|(gap, n)| *self.gaps.entry(gap).or_default() += n);
    }

    pub fn common(self) -> CommonGaps {
        // reads with a base on both sides of each position
        let mut spanning = Vec::with_capacity(self.starts.len());
        let mut depth = 0;
        for (starts, ends) in self.starts.iter().zip(&self.ends) {
            depth -= ends;
            spanning.push(depth);
            depth += starts;
        }
        let percentage = |(gap, n): (Gap, usize)| (gap, n * 100 / spanning[gap.0].max(n));
        let is_common = |one: &(Gap, usize)| one.1 >= COMMON;
        self.gaps.into_iter().filter(|one| one.1 >= 2).map(percentage).filter(is_common).collect()
    }
}

/// Deletions of codon-aligned reads.
pub struct Deletions {
    /// Shared deletions of whole codons, by position.
    pub shared: Vec<(usize, usize)>,
    common: CommonGaps,
}

impl Deletions {
    pub fn new(common: CommonGaps) -> Self {
        let is_shared = |(gap, percentage): &(&Gap, &usize)| gap.2 % 3 == 0 && **percentage >= SHARED;
        let mut shared: Vec<_> = common.iter().filter(is_shared).map(|(gap, _)| (gap.0, gap.0 + gap.2)).collect();
        shared.sort_unstable();
        Deletions { shared, common }
    }
}

/// Move deletions with an error to the shared deletion that they overlap.
/// Returns the new CIGAR, `None` if it does not change.
pub fn move_deletions(
    start: usize,
    cigar: &[(usize, u8)],
    seq: &[u8],
    refseq: &[u8],
    deletions: &Deletions,
) -> Option<Cigar> {
    let shared = &deletions.shared[..];
    let mut new: Option<Cigar> = None;
    let (mut ref_idx, mut seq_idx) = (start, 0);
    for (i, &(len, op)) in cigar.iter().enumerate() {
        // a common deletion is not an error
        let is_error = op == b'D' && len % 3 != 0 && !deletions.common.contains_key(&(ref_idx, op, len));
        if is_error && i > 0 && i + 1 < cigar.len() {
            let (begin, end) = (ref_idx, ref_idx + len);
            let is_same = |&&(s, e): &&(usize, usize)| s < end && begin < e && (e - s).abs_diff(len) <= MAX_LENGTH_ERROR;
            let first = shared.partition_point(|one| one.0 + len + MAX_LENGTH_ERROR < begin);
            let near = shared[first..].iter().take_while(|one| one.0 < end);
            if let Some(&(s, e)) = near.clone().find(is_same) {
                // positive: to the right
                let moves = [s as isize - begin as isize, e as isize - end as isize];
                let ops = new.as_deref().unwrap_or(cigar);
                let (before, after) = (ops[i - 1], ops[i + 1]);
                let mismatches = |shift: isize| {
                    // the bases that change sides, in the read and in the reference
                    let n = shift.unsigned_abs();
                    let (from, to) = if shift > 0 { (seq_idx, begin) } else { (seq_idx - n, end - n) };
                    let pairs = seq[from..from + n].iter().zip(&refseq[to..to + n]);
                    pairs.filter(|(a, b)| !a.eq_ignore_ascii_case(b)).count()
                };
                let is_possible = |shift: &isize| {
                    let n = shift.unsigned_abs();
                    let side = if *shift > 0 { after } else { before };
                    n <= MAX_MOVE && (n == 0 || side.1 == b'M' && side.0 > n)
                };
                let is_placed = moves.contains(&0);
                let best = moves.into_iter().filter(is_possible).min_by_key(|m| (mismatches(*m), m.unsigned_abs()));
                if let (false, Some(shift)) = (is_placed, best) {
                    let resized = |len: usize, by: isize| len.checked_add_signed(by).unwrap();
                    if before.1 == b'M' && after.1 == b'M' {
                        let ops = new.get_or_insert_with(|| cigar.to_vec());
                        ops[i - 1].0 = resized(before.0, shift);
                        ops[i + 1].0 = resized(after.0, -shift);
                    }
                }
            }
        }
        seq_idx += if in_read(op) { len } else { 0 };
        ref_idx += if in_ref(op) { len } else { 0 };
    }
    new
}
