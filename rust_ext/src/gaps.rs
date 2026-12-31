//! Gaps of aligned reads, and how many of the reads have them.

use std::collections::HashMap;

/// Alignment of a read: `(length, operation)`, with `M` for `=` and `X`.
pub type Cigar = Vec<(usize, u8)>;
/// Number of reference bases before the gap, `I` or `D`, length.
pub type Gap = (usize, u8, usize);
/// Gaps with the number of reads that clearly do not have them. For a deletion, these are
/// the reads with some of its bases, also those that do not span it.
pub type CommonGaps = HashMap<Gap, usize>;

/// Common gaps of whole codons can be variants of a part of the sample.
pub const COMMON_CODONS: usize = 5;
/// Other gaps are mostly errors, unless many reads have them.
pub const COMMON_FRAMESHIFT: usize = 33;

pub fn in_read(op: u8) -> bool {
    matches!(op, b'M' | b'I' | b'S')
}

pub fn in_ref(op: u8) -> bool {
    matches!(op, b'M' | b'D')
}

pub fn size(cigar: &[(usize, u8)], counted: fn(u8) -> bool) -> usize {
    cigar.iter().filter(|op| counted(op.1)).map(|op| op.0).sum()
}

pub fn push_op(ops: &mut Cigar, len: usize, op: u8) {
    match ops.last_mut() {
        _ if len == 0 => {}
        Some((last_len, last_op)) if *last_op == op => *last_len += len,
        _ => ops.push((len, op)),
    }
}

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
    pub fn add(&mut self, start: usize, cigar: &[(usize, u8)]) {
        self.starts[start] += 1;
        self.ends[start + size(cigar, in_ref)] += 1;
        let mut ref_idx = start;
        for &(len, op) in cigar {
            if matches!(op, b'I' | b'D') {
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

    /// Gaps of at least two reads that are common and no errors.
    pub fn common(self) -> CommonGaps {
        // reads with a base on both sides of each position
        let mut spanning = Vec::with_capacity(self.starts.len());
        let mut depth = 0;
        for (starts, ends) in self.starts.iter().zip(&self.ends) {
            depth -= ends;
            spanning.push(depth);
            depth += starts;
        }
        // More reads can be inside a deletion than on its border, if the sample is a
        // mixture of amplicons.
        let others = |(gap, n): (Gap, usize)| {
            let end = if gap.1 == b'D' { gap.0 + gap.2 } else { gap.0 };
            (gap, n, spanning[gap.0..=end].iter().max().unwrap().saturating_sub(n))
        };
        let errors = Errors::new(&self.gaps);
        let is_common = |&(gap, n, others): &(Gap, usize, usize)| {
            n * 100 >= (n + others) * if gap.2 % 3 == 0 { COMMON_CODONS } else { COMMON_FRAMESHIFT }
        };
        let gaps = self.gaps.iter().map(|(gap, n)| (*gap, *n)).filter(|&(gap, n)| n >= 2 && !errors.explain(gap, n));
        gaps.map(others).filter(is_common).map(|(gap, _, others)| (gap, others)).collect()
    }
}

/// Frameshifts are errors, except those that most reads have.
struct Errors(Vec<(Gap, usize)>);

impl Errors {
    /// Difference in length of the errors at one place.
    const SPREAD: usize = 2;

    fn new(gaps: &HashMap<Gap, usize>) -> Self {
        let mut errors: Vec<_> = gaps.iter().filter(|one| one.0 .2 % 3 != 0).map(|(gap, n)| (*gap, *n)).collect();
        errors.sort_unstable();
        Errors(errors)
    }

    /// Is a gap of whole codons one of the errors? They have other lengths as well: if
    /// one or two of seven A are often missing, three are sometimes missing.
    fn explain(&self, (pos, op, len): Gap, n: usize) -> bool {
        if len % 3 != 0 {
            return false;
        }
        let first = self.0.partition_point(|one| one.0 .0 + len + Self::SPREAD < pos);
        let near = self.0[first..].iter().take_while(|one| one.0 .0 < pos + len);
        near.filter(|(error, _)| error.1 == op && error.2.abs_diff(len) <= Self::SPREAD).any(|&(error, n_errors)| {
            let is_same_place = if op == b'D' { pos < error.0 + error.2 } else { pos == error.0 };
            is_same_place && n_errors >= n
        })
    }
}
