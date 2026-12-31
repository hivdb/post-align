//! Alignment of the reads to the sequences that the sample contains.
//!
//! Every read has its own errors, and an aligner sees one read at a time. The same
//! insertion or deletion can therefore be at different codons in different reads,
//! and close to the end of a read it is clipped or looks like mismatches. All
//! reads together show what the sample contains:
//!
//! 1. Common gaps that are close to each other are in one [`Region`].
//! 2. The reads that span a region are grouped by the common gaps they have. The
//!    consensus of a frequent group is a [`Haplotype`].
//! 3. Each read is aligned to the haplotype of the region that it fits best, and
//!    has the gaps of this haplotype plus its own errors. If the same sequence has
//!    gaps at several places, the most frequent place wins.
//!
//! A read that ends in a region covers only the codons that are the same in all
//! haplotypes that it fits.
//!
//! This solves problems of the alignment, not of the reads. A read with many errors
//! stays as it is, and so do all reads of a region where many have them.

use std::cell::RefCell;
use std::collections::HashMap;
use std::ops::Range;

use crate::gaps::{in_read, in_ref, push_op, size, Cigar, CommonGaps, Gap, COMMON_CODONS};

/// Common gaps with fewer bases between them are in one region.
const DISTANCE: usize = 15;
/// Bases of the reference before and after the gaps of a region.
const FLANK: usize = 12;
/// The reads would have too many combinations of gaps in a longer region.
const MAX_REGION: usize = 240;
/// Haplotypes of a region to compare a read with.
const MAX_HAPLOTYPES: usize = 12;
/// Bases of the reference beyond a region to align the ends of reads with.
const BEYOND: usize = 100;
/// A gap of this length is no sequencing error, or a haplotype that is too rare.
const RARE_GAP: usize = 3;
/// Even reads of 75 bases without a deletion of this length span its region.
const LONG_GAP: usize = 48;
/// Percentage of errors above which a read stays as it is: nobody can be sure that
/// only its alignment is wrong.
const MAX_ERRORS: usize = 15;
/// Percentage of the reads that have to be good enough to change those of a region.
const MIN_CLEAR: usize = 75;
/// Reads that end soon after a region only count if there are few others: fewer
/// than this percentage of them. The same for reads that do not have a long deletion:
/// those that span the region only show it if they are not few of them.
const MIN_LONG: usize = 10;
/// Reads to check [`MIN_CLEAR`] with.
const SAMPLE: usize = 500;

// scores of minimap2 for reads
const MATCH: i32 = 2;
const MISMATCH: i32 = -4;
const OPEN: i32 = -4;
const EXTEND: i32 = -2;
/// Score for not clipping an end of the read more than the aligner did. Otherwise
/// a mutation or an error close to the end would always be clipped.
const END_BONUS: i32 = 10;
/// Shift of the alignment to a haplotype because of errors.
const BAND: isize = 8;
/// Score for a haplotype that is e times as frequent. An inserted or deleted base
/// is as probable as 3%.
const PER_LOG: f64 = 1.7;
/// A read is too short to tell two haplotypes apart if the scores differ by less:
/// two bases that match one of them and not the other.
const CLEAR: i32 = 2 * (MATCH - MISMATCH);

/// Part of the reference with common gaps.
#[derive(Debug, PartialEq, Eq)]
pub struct Region {
    start: usize,
    end: usize,
    /// Sorted by position.
    gaps: Vec<Gap>,
    /// Deletions, with the number of reads that clearly do not have them.
    deletions: Vec<(Gap, usize)>,
}

/// Regions by position.
pub fn regions(common: CommonGaps, ref_len: usize) -> Vec<Region> {
    let mut gaps: Vec<(Gap, usize)> = common.into_iter().collect();
    gaps.sort_unstable();
    let mut regions: Vec<Region> = Vec::new();
    for (gap, others) in gaps {
        let end = gap.0 + if gap.1 == b'D' { gap.2 } else { 0 };
        match regions.last_mut() {
            Some(last) if gap.0 <= last.end + DISTANCE => {
                last.end = last.end.max(end);
                last.gaps.push(gap);
            }
            _ => regions.push(Region { start: gap.0, end, gaps: vec![gap], deletions: Vec::new() }),
        }
        if gap.1 == b'D' {
            regions.last_mut().unwrap().deletions.push((gap, others));
        }
    }
    // neighbors share the bases between them
    for i in 0..regions.len() {
        let after = regions.get(i + 1).map_or(ref_len - regions[i].end, |next| (next.start - regions[i].end) / 2);
        if i == 0 {
            regions[i].start -= regions[i].start.min(FLANK);
        }
        if let Some(next) = regions.get_mut(i + 1) {
            next.start -= after.min(FLANK);
        }
        regions[i].end += after.min(FLANK);
    }
    regions.retain(|one| one.end - one.start <= MAX_REGION);
    regions
}

/// A border of a region in an alignment, between two aligned bases or next to one.
#[derive(Clone, Copy)]
struct Cut {
    /// Index of the operation and the part of it before the border.
    op: usize,
    before: usize,
    /// Bases of the read before the border.
    seq_idx: usize,
}

/// Find a border. It is before (`is_start`) or after an aligned base.
fn cut(start: usize, cigar: &[(usize, u8)], pos: usize, is_start: bool) -> Option<Cut> {
    let (mut ref_idx, mut seq_idx) = (start, 0);
    for (i, &(len, op)) in cigar.iter().enumerate() {
        let range = if is_start { ref_idx..ref_idx + len } else { ref_idx + 1..ref_idx + len + 1 };
        if op == b'M' && range.contains(&pos) {
            return Some(Cut { op: i, before: pos - ref_idx, seq_idx: seq_idx + pos - ref_idx });
        }
        seq_idx += if in_read(op) { len } else { 0 };
        ref_idx += if in_ref(op) { len } else { 0 };
    }
    None
}

/// Operations between the borders of a region.
fn part(cigar: &[(usize, u8)], from: Cut, to: Cut) -> Cigar {
    let mut ops = cigar[from.op..=to.op].to_vec();
    ops.last_mut().unwrap().0 = to.before;
    ops[0].0 -= from.before;
    ops
}

/// Reads that span a region.
#[derive(Default)]
struct Spanning {
    /// Grouped by their common gaps.
    groups: HashMap<Vec<Gap>, Group>,
    /// Bases of the first reads.
    sample: Vec<Vec<u8>>,
}

impl Spanning {
    fn len(&self) -> usize {
        self.groups.values().map(|one| one.n).sum()
    }

    fn merge(&mut self, other: Spanning) {
        let n = SAMPLE - self.sample.len();
        self.sample.extend(other.sample.into_iter().take(n));
        for (gaps, group) in other.groups {
            let sum = self.groups.entry(gaps).or_default();
            sum.n += group.n;
            sum.columns.resize(group.columns.len(), [0; 4]);
            for (a, b) in sum.columns.iter_mut().zip(group.columns) {
                (0..4).for_each(|base| a[base] += b[base]);
            }
        }
    }
}

/// Reads with the same common gaps.
#[derive(Default)]
struct Group {
    n: usize,
    /// Counts of A, C, G and T by column: the bases of the reference and of the insertions.
    columns: Vec<[u32; 4]>,
}

/// The reads that span the regions. Counted in a part of the reads.
pub struct Groups<'a> {
    regions: &'a [Region],
    /// By region, the reads with at least [`FLANK`] more bases on both sides, and
    /// the others: a gap close to the end of a read can be hidden.
    spanning: Vec<[Spanning; 2]>,
}

impl<'a> Groups<'a> {
    pub fn new(regions: &'a [Region]) -> Self {
        Groups { regions, spanning: regions.iter().map(|_| Default::default()).collect() }
    }

    /// Count a read. `start` is the number of reference bases before it.
    pub fn add(&mut self, start: usize, cigar: &[(usize, u8)], seq: &[u8]) {
        let end = start + size(cigar, in_ref);
        let first = self.regions.partition_point(|one| one.start < start);
        let spanned = self.regions.iter().zip(&mut self.spanning).skip(first);
        for (region, spanning) in spanned.take_while(|(one, _)| one.end <= end) {
            let from = cut(start, cigar, region.start, true);
            let to = cut(start, cigar, region.end, false);
            let (Some(from), Some(to)) = (from, to) else { continue };
            let is_near_end = region.start < start + FLANK || region.end + FLANK > end;
            let Spanning { groups, sample } = &mut spanning[is_near_end as usize];
            let read = &seq[from.seq_idx..to.seq_idx];
            if sample.len() < SAMPLE {
                sample.push(read.to_ascii_uppercase());
            }
            add_to_group(groups, region, part(cigar, from, to), read);
        }
    }

    pub fn merge(&mut self, other: Groups) {
        for (mine, theirs) in self.spanning.iter_mut().flatten().zip(other.spanning.into_iter().flatten()) {
            mine.merge(theirs);
        }
    }

    pub fn aligner(self, refseq: &'a [u8]) -> Aligner<'a> {
        let haplotypes = self.regions.iter().zip(self.spanning).map(|(region, [mut reads, near_end])| {
            // the reads can be too short for more bases on both sides
            if reads.len() * 100 < near_end.len() * MIN_LONG {
                reads.merge(near_end);
            }
            let haplotypes = find_haplotypes(region, reads.groups, refseq);
            // If many reads stay as they are, the others would only differ from them
            let n_clear = reads.sample.iter().filter(|read| align_spanning(read, &haplotypes).is_some()).count();
            if n_clear * 100 >= reads.sample.len() * MIN_CLEAR { haplotypes } else { Vec::new() }
        });
        let haplotypes = haplotypes.collect();
        Aligner { refseq, regions: self.regions, haplotypes }
    }
}

/// Count the part of a read in a region. Reads with a rare gap do not count.
fn add_to_group(groups: &mut HashMap<Vec<Gap>, Group>, region: &Region, ops: Cigar, seq: &[u8]) {
    let mut gaps = Vec::new();
    let mut columns: Vec<Option<usize>> = Vec::with_capacity(region.end - region.start + FLANK);
    let (mut pos, mut i) = (region.start, 0);
    for (len, op) in ops {
        let is_common = op != b'M' && region.gaps.binary_search(&(pos, op, len)).is_ok();
        if is_common {
            gaps.push((pos, op, len));
        } else if op != b'M' && len >= RARE_GAP {
            return;
        }
        // errors do not change the columns
        if op == b'M' || op == b'I' && is_common {
            let base = |b: &u8| b"ACGT".iter().position(|one| *one == b.to_ascii_uppercase());
            columns.extend(seq[i..i + len].iter().map(base));
        } else if op == b'D' && !is_common {
            columns.resize(columns.len() + len, None);
        }
        i += if in_read(op) { len } else { 0 };
        pos += if in_ref(op) { len } else { 0 };
    }
    let group = groups.entry(gaps).or_default();
    group.n += 1;
    group.columns.resize(columns.len(), [0; 4]);
    for (counts, base) in group.columns.iter_mut().zip(columns) {
        if let Some(base) = base {
            counts[base] += 1;
        }
    }
}

/// Bases that the gaps insert, minus those that they delete.
fn net_size(gaps: &[Gap]) -> isize {
    gaps.iter().map(|gap| if gap.1 == b'I' { gap.2 as isize } else { -(gap.2 as isize) }).sum()
}

/// Haplotypes of a region, the most frequent one first.
fn find_haplotypes(region: &Region, groups: HashMap<Vec<Gap>, Group>, refseq: &[u8]) -> Vec<Haplotype> {
    let total: usize = groups.values().map(|one| one.n).sum();
    let is_common = |one: &Group| one.n >= 2 && one.n * 100 >= total * COMMON_CODONS;
    // Reads can be too short to span a long deletion if they do not have it
    let n_without = |gap: &Gap| groups.iter().filter(|one| !one.0.contains(gap)).map(|one| one.1.n).sum::<usize>();
    let hidden = region.deletions.iter().filter(|(gap, others)| n_without(gap) * 100 < others * MIN_LONG);
    let hidden = hidden.filter(|one| one.0 .2 > LONG_GAP).map(|one| one.1).max().unwrap_or(0);
    let mut groups: Vec<_> = groups.into_iter().filter(|(_, one)| is_common(one)).collect();
    if !groups.is_empty() && hidden >= 2 && hidden * 100 >= (total + hidden) * COMMON_CODONS {
        // nobody knows their consensus
        let columns = vec![[0; 4]; region.end - region.start];
        groups.push((Vec::new(), Group { n: hidden, columns }));
    }
    groups.sort_unstable_by(|a, b| b.1.n.cmp(&a.1.n).then_with(|| a.0.cmp(&b.0)));
    let mut results: Vec<Haplotype> = Vec::new();
    for (i, (gaps, group)) in groups.into_iter().enumerate() {
        // A sequence that is not whole codons longer or shorter is one of the others
        // with an error, mostly in a homopolymer. Its reads still show the error.
        if i > 0 && net_size(&gaps) % 3 != 0 {
            continue;
        }
        let one = Haplotype::new(region, &gaps, &group, refseq);
        if let Some(other) = results.iter_mut().find(|other| other.seq == one.seq) {
            // The same sequence, but the gaps are at another place in fewer reads
            other.n += one.n;
        } else if results.len() < MAX_HAPLOTYPES {
            results.push(one);
        }
    }
    results.sort_by_key(|one| std::cmp::Reverse(one.n));
    results
}

/// Where a base belongs in the reference.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Place {
    /// Number of reference bases before it.
    pos: usize,
    is_inserted: bool,
}

/// A sequence that the sample contains, and the reference on both sides.
#[derive(Debug)]
struct Haplotype {
    /// Number of reads.
    n: usize,
    seq: Vec<u8>,
    places: Vec<Place>,
    /// The part in the region.
    inner: Range<usize>,
    /// Inserted and deleted bases.
    gap_size: usize,
}

impl Haplotype {
    /// Consensus of a group.
    fn new(region: &Region, gaps: &[Gap], group: &Group, refseq: &[u8]) -> Self {
        let on_ref = |pos: usize| (refseq[pos].to_ascii_uppercase(), Place { pos, is_inserted: false });
        let mut bases: Vec<_> = (region.start.saturating_sub(BEYOND)..region.start).map(on_ref).collect();
        let first = bases.len();
        let mut columns = group.columns.iter();
        let mut push = |pos: usize, is_inserted: bool| {
            let other = if is_inserted { b'N' } else { on_ref(pos).0 };
            let counts = columns.next().unwrap();
            let most = (0..4).max_by_key(|&i| (counts[i], b"ACGT"[i] == other)).unwrap();
            let base = if counts[most] > 0 { b"ACGT"[most] } else { other };
            bases.push((base, Place { pos, is_inserted }));
        };
        let mut pos = region.start;
        for &(start, op, len) in gaps {
            (pos..start).for_each(|pos| push(pos, false));
            if op == b'I' {
                (0..len).for_each(|_| push(start, true));
            }
            pos = start + if op == b'D' { len } else { 0 };
        }
        (pos..region.end).for_each(|pos| push(pos, false));
        let inner = first..bases.len();
        bases.extend((region.end..(region.end + BEYOND).min(refseq.len())).map(on_ref));
        let (seq, places) = bases.into_iter().unzip();
        Haplotype { n: group.n, seq, places, inner, gap_size: gaps.iter().map(|gap| gap.2).sum() }
    }

    fn inner(&self) -> &[u8] {
        &self.seq[self.inner.clone()]
    }

    /// Score for the frequency, compared with the most frequent haplotype.
    fn weight(&self, haplotypes: &[Haplotype]) -> f64 {
        PER_LOG * (self.n as f64 / haplotypes[0].n as f64).ln()
    }
}

/// Alignment of a part of a read to a haplotype.
#[derive(Default)]
struct Fit {
    score: i32,
    /// First aligned base of the read and of the haplotype.
    start: (usize, usize),
    path: Cigar,
}

/// Alignment of a base of a read by its haplotype.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Base {
    place: Place,
    /// Is the next base of the haplotype inserted?
    is_before_insertion: bool,
}

impl Fit {
    /// Is the read good enough to be sure that it is this haplotype?
    fn is_clear(&self, read: &[u8], haplotype: &Haplotype) -> bool {
        let (mut i, mut j) = self.start;
        let (mut errors, mut size) = (0, 0);
        for &(len, op) in &self.path {
            errors += match op {
                b'M' => (0..len).filter(|k| read[i + k] != haplotype.seq[j + k]).count(),
                _ => len,
            };
            size += len;
            i += if op != b'D' { len } else { 0 };
            j += if op != b'I' { len } else { 0 };
        }
        errors * 100 <= size * MAX_ERRORS
    }

    /// By base of the read, `None` for bases that are not aligned.
    fn bases(&self, haplotype: &Haplotype, len: usize) -> Vec<Option<Base>> {
        let mut bases = vec![None; len];
        let (mut i, mut j) = self.start;
        for &(len, op) in &self.path {
            for _ in 0..len {
                let next = j + (op != b'I') as usize;
                if op != b'D' {
                    let mut place = haplotype.places[j.min(haplotype.places.len() - 1)];
                    place.is_inserted |= op == b'I';
                    let is_before_insertion = haplotype.places.get(next).is_some_and(|one| one.is_inserted);
                    bases[i] = Some(Base { place, is_before_insertion });
                    i += 1;
                }
                j = next;
            }
        }
        bases
    }
}

/// Scores and previous states of [`align`], used again for the next read.
#[derive(Default)]
struct Buffer {
    scores: Vec<[i32; 3]>,
    from: Vec<[u8; 3]>,
}

thread_local! {
    static BUFFER: RefCell<Buffer> = RefCell::default();
}

/// Align with affine gap scores. The alignment begins and ends with aligned bases:
/// the first and the last ones of both sequences, or any others if the start or the
/// end `is_free`. `shift` limits how many bases the haplotype can be ahead of the read,
/// `clipped` are the bases that the aligner clipped at both ends.
fn align(
    read: &[u8],
    hap: &[u8],
    shift: Range<isize>,
    is_free: (bool, bool),
    clipped: (usize, usize),
) -> Option<Fit> {
    const LOW: i32 = i32::MIN / 2;
    const INS: usize = 1;
    const DEL: usize = 2;
    const START: u8 = 3;
    let (n, m) = (read.len(), hap.len());
    // rows with at least one base of the haplotype in reach
    let first_row = (2 - shift.end).max(1) as usize;
    let last_row = (m as isize - shift.start).clamp(0, n as isize) as usize;
    if first_row > last_row {
        return None;
    }
    // an unused row before the first one, and an unused column on both sides
    let n_rows = last_row - first_row + 2;
    let width = (shift.end - shift.start) as usize + 2;
    let at = |i: usize, j: usize| {
        (i + 1 - first_row) * width + (j as isize - i as isize - shift.start + 1) as usize
    };
    BUFFER.with_borrow_mut(|buffer| {
        let Buffer { scores, from } = buffer;
        scores.clear();
        scores.resize(n_rows * width, [LOW; 3]);
        from.clear();
        from.resize(n_rows * width, [START; 3]);
        // the first of the best states
        let best_of = |s: [i32; 3], [a, b]: [usize; 2]| if s[a] >= s[b] { a } else { b };
        let mut best = (0, 0, 0);
        for i in first_row..=last_row {
            let columns = (i as isize + shift.start).max(1)..(i as isize + shift.end).min(m as isize + 1);
            let start_score = if is_free.0 && i <= clipped.0 + 1 { END_BONUS } else { 0 };
            let end_score = if i + clipped.1 >= n { END_BONUS } else { 0 };
            for j in columns.map(|j| j as usize) {
                let here = at(i, j);
                let before = scores[at(i - 1, j - 1)];
                let state = best_of(before, [best_of(before, [0, INS]), DEL]);
                let can_start = is_free.0 || i == 1 && j == 1;
                let is_start = can_start && before[state] <= start_score;
                let (score, state) = if is_start { (start_score, START) } else { (before[state], state as u8) };
                scores[here][0] = score + if read[i - 1] == hap[j - 1] { MATCH } else { MISMATCH };
                from[here][0] = state;
                if is_free.1 && scores[here][0] + end_score >= best.0 {
                    best = (scores[here][0] + end_score, i, j);
                }
                for (gap, previous) in [(INS, at(i - 1, j)), (DEL, here - 1)] {
                    // the unused columns keep the lowest score
                    let before = scores[previous];
                    let state = best_of(before, [0, INS + DEL - gap]);
                    let (new, longer) = (before[state] + OPEN + EXTEND, before[gap] + EXTEND);
                    scores[here][gap] = new.max(longer);
                    from[here][gap] = if longer >= new { gap } else { state } as u8;
                }
            }
        }
        let (score, mut i, mut j) = if is_free.1 { best } else { (scores[at(n, m)][0], n, m) };
        if i == 0 || score < LOW / 2 {
            return None;
        }
        let mut path = Cigar::new();
        let mut state = 0;
        while state != START as usize {
            push_op(&mut path, 1, b"MID"[state]);
            let next = from[at(i, j)][state] as usize;
            i -= (state != DEL) as usize;
            j -= (state != INS) as usize;
            state = next;
        }
        path.reverse();
        Some(Fit { score, start: (i, j), path })
    })
}

/// Aligns reads to the haplotypes.
pub struct Aligner<'a> {
    refseq: &'a [u8],
    regions: &'a [Region],
    haplotypes: Vec<Vec<Haplotype>>,
}

impl Aligner<'_> {
    /// New start and CIGAR of a read, `None` if they do not change.
    pub fn align(&self, start: usize, cigar: &[(usize, u8)], seq: &[u8]) -> Option<(usize, Cigar)> {
        let end = start + size(cigar, in_ref);
        let first = self.regions.partition_point(|one| one.end <= start);
        if self.regions.get(first).is_none_or(|one| one.start >= end) {
            return None;
        }
        let seq = seq.to_ascii_uppercase();
        let mut now = (start, cigar.to_vec());
        let mut realign = |idx: usize| {
            let end = now.0 + size(&now.1, in_ref);
            let (region, haplotypes) = (&self.regions[idx], &self.haplotypes[idx][..]);
            let has_overlap = region.start < end && region.end > now.0;
            if has_overlap && !haplotypes.is_empty() {
                if let Some(new) = align_region(self.refseq, region, haplotypes, now.0, &now.1, &seq) {
                    now = new;
                }
            }
            has_overlap
        };
        // clipped bases can reach the next region, on both sides
        for idx in first..self.regions.len() {
            if !realign(idx) {
                break;
            }
        }
        for idx in (0..first).rev() {
            if !realign(idx) {
                break;
            }
        }
        (now.0 != start || now.1 != cigar).then_some(now)
    }
}

/// Align the part of a read in a region to the best haplotype.
fn align_region(
    refseq: &[u8],
    region: &Region,
    haplotypes: &[Haplotype],
    start: usize,
    cigar: &[(usize, u8)],
    seq: &[u8],
) -> Option<(usize, Cigar)> {
    let end = start + size(cigar, in_ref);
    // without a border, the part includes the clipped bases
    let from = cut(start, cigar, region.start, true).filter(|_| region.start >= start);
    let to = cut(start, cigar, region.end, false).filter(|_| region.end <= end);
    if from.is_none() && region.start >= start || to.is_none() && region.end <= end {
        return None;
    }
    if let (Some(from), Some(to)) = (from, to) {
        let read = &seq[from.seq_idx..to.seq_idx];
        if let Some(bases) = align_spanning(read, haplotypes) {
            return Some(replace(start, cigar, region, (Some(from), Some(to)), &bases, 0..read.len()));
        }
    }
    // The read ends in the region, or so close to it that the aligner did not see a gap
    let from = from.filter(|_| region.start >= start + FLANK);
    let to = to.filter(|_| region.end + FLANK <= end);
    if from.is_some() && to.is_some() {
        return None;
    }
    let range = from.map_or(0, |cut| cut.seq_idx)..to.map_or(seq.len(), |cut| cut.seq_idx);
    let is_free = (from.is_none(), to.is_none());
    let old_score = score_of(refseq, start, cigar, seq, &range);
    let (bases, kept) = align_end(&seq[range], haplotypes, is_free, start, cigar, region, old_score)?;
    Some(replace(start, cigar, region, (from, to), &bases, kept))
}

/// Align a part of a read that spans the region. `None` if it has a gap that no
/// haplotype has; its codons are already aligned.
fn align_spanning(read: &[u8], haplotypes: &[Haplotype]) -> Option<Vec<Option<Base>>> {
    if let Some(one) = haplotypes.iter().find(|one| one.inner() == read) {
        let path = vec![(read.len(), b'M')];
        return Some(Fit { score: 0, start: (0, one.inner.start), path }.bases(one, read.len()));
    }
    let mut best: Option<(f64, Fit, &Haplotype)> = None;
    for one in haplotypes {
        let weight = one.weight(haplotypes);
        let max_score = MATCH * read.len().min(one.inner.len()) as i32;
        if best.as_ref().is_some_and(|(score, ..)| *score >= max_score as f64 + weight) {
            continue;
        }
        let net = one.inner.len() as isize - read.len() as isize;
        // too different to be clear
        if net.unsigned_abs() * 100 > (one.inner.len() + read.len()) * MAX_ERRORS {
            continue;
        }
        let shift = net.min(0) - BAND..net.max(0) + BAND + 1;
        let Some(mut fit) = align(read, one.inner(), shift, (false, false), (0, 0)) else { continue };
        fit.start.1 += one.inner.start;
        let score = fit.score as f64 + weight;
        if best.as_ref().is_none_or(|(other, ..)| score > *other) {
            best = Some((score, fit, one));
        }
    }
    let (_, fit, one) = best?;
    let has_rare_gap = fit.path.iter().any(|&(len, op)| op != b'M' && len >= RARE_GAP);
    (!has_rare_gap && fit.is_clear(read, one)).then(|| fit.bases(one, read.len()))
}

/// Score of a part of a read in its present alignment, like that of [`align`]
/// but without [`END_BONUS`].
fn score_of(
    refseq: &[u8],
    start: usize,
    cigar: &[(usize, u8)],
    seq: &[u8],
    range: &Range<usize>,
) -> i32 {
    let (mut ref_idx, mut seq_idx) = (start, 0);
    let mut score = 0;
    for &(len, op) in cigar {
        match op {
            b'M' => {
                let part = range.start.max(seq_idx)..range.end.min(seq_idx + len);
                let is_match = |i: usize| seq[i] == refseq[ref_idx + i - seq_idx].to_ascii_uppercase();
                score += part.map(|i| if is_match(i) { MATCH } else { MISMATCH }).sum::<i32>();
            }
            b'I' | b'D' if range.start < seq_idx && seq_idx < range.end => score += OPEN + EXTEND * len as i32,
            _ => {}
        }
        seq_idx += if in_read(op) { len } else { 0 };
        ref_idx += if in_ref(op) { len } else { 0 };
    }
    score
}

/// Align a part of a read with one or both ends of the read (`is_free`). Also
/// returns the part that is the same in all haplotypes that fit. `None` if the
/// present alignment is clearly better: the reads that span the region can all have a
/// gap that this one does not have.
fn align_end(
    read: &[u8],
    haplotypes: &[Haplotype],
    is_free: (bool, bool),
    start: usize,
    cigar: &[(usize, u8)],
    region: &Region,
    old_score: i32,
) -> Option<(Vec<Option<Base>>, Range<usize>)> {
    let mut pos = start;
    let mut gaps = 0;
    for &(len, op) in cigar {
        let is_inside = pos >= region.start && pos <= region.end;
        gaps += if is_inside && matches!(op, b'I' | b'D') { len.min(MAX_REGION) } else { 0 };
        pos += if in_ref(op) { len } else { 0 };
    }
    let is_match = |op: &(usize, u8)| op.1 == b'M';
    let clipped = size(&cigar[..cigar.iter().position(is_match)?], in_read);
    let clipped = (clipped, size(&cigar[cigar.iter().rposition(is_match)? + 1..], in_read));
    let mut fits = Vec::new();
    for one in haplotypes {
        let first = if is_free.0 { 0 } else { one.inner.start };
        let last = if is_free.1 { one.seq.len() } else { one.inner.end };
        let hap = &one.seq[first..last];
        let (expected, band) = match is_free {
            (false, _) => (0, BAND),
            (_, false) => (hap.len() as isize - read.len() as isize, BAND),
            // the old alignment can be wrong by all gaps
            _ => {
                let first = one.places.partition_point(|place| place.pos < start);
                (first as isize - clipped.0 as isize, BAND + one.gap_size as isize)
            }
        };
        let band = band + gaps as isize;
        let Some(mut fit) = align(read, hap, expected - band..expected + band + 1, is_free, clipped) else { continue };
        fit.start.1 += first;
        fits.push((fit.score as f64 + one.weight(haplotypes), fit, one));
    }
    // the first one if several are the best
    fits.sort_by(|a, b| b.0.total_cmp(&a.0));
    let (_, best, one) = fits.first()?;
    if best.score + CLEAR <= old_score || !best.is_clear(read, one) {
        return None;
    }
    let bases = best.bases(one, read.len());
    let similar = fits[1..].iter().filter(|(_, fit, _)| fit.score + CLEAR > best.score);
    let similar: Vec<_> = similar.map(|(_, fit, one)| fit.bases(one, read.len())).collect();

    let is_same = |i: usize| {
        let place = |bases: &[Option<Base>]| bases[i].map(|base| base.place);
        bases[i].is_some() && similar.iter().all(|other| place(other) == place(&bases))
    };
    // the part next to the border of the region, or the longest one
    let mut parts: Vec<Range<usize>> = Vec::new();
    for i in (0..read.len()).filter(|&i| is_same(i)) {
        match parts.last_mut() {
            Some(part) if part.end == i => part.end += 1,
            _ => parts.push(i..i + 1),
        }
    }
    let mut kept = match is_free {
        (false, _) => parts.into_iter().next().filter(|part| part.start == 0),
        (_, false) => parts.pop().filter(|part| part.end == read.len()),
        _ => parts.into_iter().rev().max_by_key(|part| part.len()),
    }?;
    let is_inserted = |i: usize| bases[i].is_some_and(|base| base.place.is_inserted);
    while is_free.0 && kept.start < kept.end && is_inserted(kept.start) {
        kept.start += 1;
    }
    let trim = |kept: &mut Range<usize>| {
        while is_free.1 && kept.start < kept.end && is_inserted(kept.end - 1) {
            kept.end -= 1;
        }
    };
    trim(&mut kept);
    // An insertion belongs to the codon before it. Without all of the insertion,
    // this codon would look like one without it
    let is_incomplete = |i: usize| {
        [&bases].into_iter().chain(&similar).any(|one| one[i].is_some_and(|base| base.is_before_insertion))
    };
    if is_free.1 && kept.start < kept.end && is_incomplete(kept.end - 1) {
        let last = bases[kept.end - 1]?.place.pos;
        while kept.start < kept.end && bases[kept.end - 1]?.place.pos + 3 > last {
            kept.end -= 1;
        }
        trim(&mut kept);
    }
    (kept.start < kept.end).then_some((bases, kept))
}

/// New start and CIGAR of a read. The operations between the borders are those of
/// the `kept` bases. Without a border, the other bases are clipped.
fn replace(
    start: usize,
    cigar: &[(usize, u8)],
    region: &Region,
    (from, to): (Option<Cut>, Option<Cut>),
    bases: &[Option<Base>],
    kept: Range<usize>,
) -> (usize, Cigar) {
    let hard_clip = |op: Option<&(usize, u8)>| op.copied().filter(|op| op.1 == b'H');
    let first = bases[kept.start].map_or(region.start, |base| base.place.pos);
    let mut new = Cigar::with_capacity(cigar.len() + 4);
    let mut pos = first;
    if let Some(cut) = from {
        new.extend_from_slice(&cigar[..cut.op]);
        push_op(&mut new, cut.before, b'M');
        pos = region.start;
    } else {
        new.extend(hard_clip(cigar.first()));
        push_op(&mut new, kept.start, b'S');
    }
    for base in bases[kept.clone()].iter().flatten() {
        if base.place.is_inserted {
            push_op(&mut new, 1, b'I');
        } else {
            push_op(&mut new, base.place.pos - pos, b'D');
            push_op(&mut new, 1, b'M');
            pos = base.place.pos + 1;
        }
    }
    if let Some(cut) = to {
        push_op(&mut new, region.end - pos, b'D');
        push_op(&mut new, cigar[cut.op].0 - cut.before, b'M');
        new.extend_from_slice(&cigar[cut.op + 1..]);
    } else {
        push_op(&mut new, bases.len() - kept.end, b'S');
        new.extend(hard_clip(cigar.last()));
    }
    (if from.is_some() { start } else { first }, new)
}
