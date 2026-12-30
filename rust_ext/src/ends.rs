//! Realignment of reads that start or end next to a common insertion.
//!
//! An aligner cannot place an insertion close to the end of a read. It clips
//! the inserted bases or aligns them as mismatches, so the read looks like one
//! without the insertion. If other reads show the insertion, such ends can be
//! compared with it. The bases beyond the insertion are aligned like those of
//! the other reads, because another gap can follow.

use std::collections::{BTreeMap, HashMap};

use crate::core::Params;

/// Alignment of a read: `(length, operation)`, with `M` for `=` and `X`.
pub type Cigar = Vec<(usize, u8)>;

/// An insertion is common if one in this number of reads has it.
const COMMON_ONE_IN: usize = 20;
/// Different sequences of an insertion to compare a read with.
const MAX_SEQUENCES: usize = 5;
/// Bases that a read must have beyond the insertion.
const MIN_ANCHOR: usize = 3;
/// Bases beyond the insertion to compare.
const MAX_ANCHOR: usize = 12;
/// Mismatches that the insertion must save.
const MIN_IMPROVEMENT: usize = 2;
/// Bases beyond an insertion to learn the alignment from.
const TEMPLATE_SIZE: usize = 45;
/// Different alignments beyond an insertion to compare a read with.
const MAX_TEMPLATES: usize = 3;
/// Score that a gap beyond the insertion must gain.
const MIN_TEMPLATE_GAIN: i32 = 6;

pub fn in_read(op: u8) -> bool {
    matches!(op, b'M' | b'I' | b'S')
}

pub fn in_ref(op: u8) -> bool {
    matches!(op, b'M' | b'D')
}

fn is_clip(op: u8) -> bool {
    matches!(op, b'S' | b'H')
}

pub fn size(cigar: &[(usize, u8)], counted: fn(u8) -> bool) -> usize {
    cigar.iter().filter(|op| counted(op.1)).map(|op| op.0).sum()
}

fn reversed<T: Copy>(items: &[T]) -> Vec<T> {
    items.iter().rev().copied().collect()
}

/// Keys of the highest counts. Sorts by the key if counts are the same.
fn most_common<K: Ord + Clone>(counts: impl IntoIterator<Item = (K, usize)>) -> Vec<(K, usize)> {
    let mut items: Vec<_> = counts.into_iter().collect();
    items.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    items
}

/// Insertions of whole codons, and the depth, counted in a part of the reads.
///
/// All positions are the number of reference bases before them.
pub struct Counts {
    /// By position: does a codon end here?
    codon_ends: Vec<bool>,
    starts: Vec<usize>,
    ends: Vec<usize>,
    insertions: BTreeMap<usize, HashMap<Vec<u8>, usize>>,
}

impl Counts {
    pub fn new(ref_len: usize, steps: &[Params]) -> Self {
        let mut codon_ends = vec![false; ref_len + 1];
        for step in steps {
            let first = step.ref_start.max(1) as usize + 2;
            let last = (step.ref_end.max(0) as usize).min(ref_len);
            (first..=last).step_by(3).for_each(|pos| codon_ends[pos] = true);
        }
        Counts { codon_ends, starts: vec![0; ref_len + 1], ends: vec![0; ref_len + 1], insertions: BTreeMap::new() }
    }

    /// Count a read. `start` is the number of reference bases before it.
    pub fn add(&mut self, start: usize, cigar: &[(usize, u8)], seq: &[u8]) {
        let end = start + size(cigar, in_ref);
        if end >= self.ends.len() {
            return;
        }
        self.starts[start] += 1;
        self.ends[end] += 1;
        let (mut ref_idx, mut seq_idx) = (start, 0);
        for &(len, op) in cigar {
            if op == b'I' && len % 3 == 0 && self.codon_ends[ref_idx] {
                let inserted = seq[seq_idx..seq_idx + len].to_ascii_uppercase();
                *self.insertions.entry(ref_idx).or_default().entry(inserted).or_default() += 1;
            }
            seq_idx += if in_read(op) { len } else { 0 };
            ref_idx += if in_ref(op) { len } else { 0 };
        }
    }

    pub fn merge(&mut self, other: Counts) {
        let add = |sum: &mut [usize], part: &[usize]| sum.iter_mut().zip(part).for_each(|(a, b)| *a += b);
        add(&mut self.starts, &other.starts);
        add(&mut self.ends, &other.ends);
        for (pos, seqs) in other.insertions {
            let sum = self.insertions.entry(pos).or_default();
            seqs.into_iter().for_each(|(seq, n)| *sum.entry(seq).or_default() += n);
        }
    }

    /// Inserted sequences by position, the most frequent ones first.
    pub fn common_insertions(self) -> BTreeMap<usize, Vec<Vec<u8>>> {
        let mut results = BTreeMap::new();
        let (mut depth, mut next) = (0, 0);
        for (pos, seqs) in self.insertions {
            // reads with a base on both sides of the insertion
            while next <= pos {
                depth = depth + self.starts[next] - self.ends[next];
                next += 1;
            }
            let spanning = depth - self.starts[pos];
            let total: usize = seqs.values().sum();
            if total < 2 || total * COMMON_ONE_IN < spanning {
                continue;
            }
            let common: Vec<_> = most_common(seqs)
                .into_iter()
                .take(MAX_SEQUENCES)
                .filter(|(_, n)| n * COMMON_ONE_IN * MAX_SEQUENCES >= spanning)
                .map(|(seq, _)| seq)
                .collect();
            if !common.is_empty() {
                results.insert(pos, common);
            }
        }
        results
    }
}

/// How reads continue beyond an insertion: bases and their alignment.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct Template {
    cigar: Cigar,
    seq: Vec<u8>,
}

/// An inserted sequence with the templates beyond it.
#[derive(Clone, Debug, Default)]
struct Insertion {
    seq: Vec<u8>,
    templates: Vec<Template>,
}

/// Templates before and after the common insertions, counted in some reads.
pub struct TemplateCounts<'a> {
    insertions: &'a BTreeMap<usize, Vec<Vec<u8>>>,
    /// By position, index of the insertion, and side (0 before, 1 after).
    counts: HashMap<(usize, usize, usize), HashMap<Template, usize>>,
}

impl<'a> TemplateCounts<'a> {
    pub fn new(insertions: &'a BTreeMap<usize, Vec<Vec<u8>>>) -> Self {
        TemplateCounts { insertions, counts: HashMap::new() }
    }

    pub fn add(&mut self, start: usize, cigar: &[(usize, u8)], seq: &[u8]) {
        let (mut ref_idx, mut seq_idx) = (start, 0);
        for (i, &(len, op)) in cigar.iter().enumerate() {
            if let (b'I', Some(common)) = (op, self.insertions.get(&ref_idx)) {
                let inserted = &seq[seq_idx..seq_idx + len];
                if let Some(idx) = common.iter().position(|one| one.eq_ignore_ascii_case(inserted)) {
                    let before = (reversed(&cigar[..i]), reversed(&seq[..seq_idx]));
                    let after = (cigar[i + 1..].to_vec(), seq[seq_idx + len..].to_vec());
                    for (side, (mut path, mut bases)) in [before, after].into_iter().enumerate() {
                        path.retain(|op| !is_clip(op.1));
                        if size(&path, in_read) < TEMPLATE_SIZE {
                            continue;
                        }
                        let path = cut_cigar(&path, TEMPLATE_SIZE);
                        bases.truncate(size(&path, in_read));
                        bases.make_ascii_uppercase();
                        let templates = self.counts.entry((ref_idx, idx, side)).or_default();
                        *templates.entry(Template { cigar: path, seq: bases }).or_default() += 1;
                    }
                }
            }
            seq_idx += if in_read(op) { len } else { 0 };
            ref_idx += if in_ref(op) { len } else { 0 };
        }
    }

    pub fn merge(&mut self, other: TemplateCounts) {
        for (key, templates) in other.counts {
            let sum = self.counts.entry(key).or_default();
            templates.into_iter().for_each(|(one, n)| *sum.entry(one).or_default() += n);
        }
    }

    /// Alignments with a gap that at least a tenth of the reads have, each
    /// with its most frequent bases.
    fn common_templates(&self, key: (usize, usize, usize)) -> Vec<Template> {
        let Some(templates) = self.counts.get(&key) else { return Vec::new() };
        let mut paths: HashMap<&Cigar, usize> = HashMap::new();
        templates.iter().for_each(|(one, n)| *paths.entry(&one.cigar).or_default() += n);
        let total: usize = templates.values().sum();
        most_common(paths)
            .into_iter()
            .take(MAX_TEMPLATES)
            .filter(|(path, n)| path.len() > 1 && path[0].0 >= MIN_ANCHOR && *n >= 2 && n * 10 >= total)
            .map(|(path, _)| {
                let same_path = templates.iter().filter(|(one, _)| one.cigar == *path);
                most_common(same_path.map(|(one, &n)| (one, n)))[0].0.clone()
            })
            .collect()
    }

    pub fn realigner(self, refseq: &'a [u8]) -> Realigner<'a> {
        let sites = self.insertions.iter().map(|(&pos, seqs)| {
            let side = |side: usize| {
                seqs.iter().enumerate().map(|(idx, seq)| Insertion {
                    seq: if side == 0 { reversed(seq) } else { seq.clone() },
                    templates: self.common_templates((pos, idx, side)),
                }).collect()
            };
            Site { pos, before: side(0), after: side(1) }
        }).collect();
        Realigner { refseq, sites }
    }
}

/// Cut an alignment after some bases of the read; it never ends with a gap.
fn cut_cigar(cigar: &[(usize, u8)], mut seq_len: usize) -> Cigar {
    let mut results = Cigar::new();
    for &(len, op) in cigar {
        if seq_len == 0 {
            break;
        }
        let len = if in_read(op) { len.min(seq_len) } else { len };
        seq_len -= if in_read(op) { len } else { 0 };
        results.push((len, op));
    }
    while results.last().is_some_and(|op| op.1 != b'M') {
        results.pop();
    }
    results
}

fn mismatches<'a>(seq: &[u8], other: impl Iterator<Item = &'a u8>) -> usize {
    seq.iter().zip(other).filter(|(a, b)| !a.eq_ignore_ascii_case(b)).count()
}

/// Score and size of the start of a sequence that matches another one. The
/// scores have the same ratio as those of minimap2.
fn matching_prefix(seq: &[u8], other: &[u8]) -> (i32, usize) {
    let (mut score, mut best) = (0, (0, 0));
    for (i, (a, b)) in seq.iter().zip(other).enumerate() {
        score += if a.eq_ignore_ascii_case(b) { 1 } else { -2 };
        if score > best.0 {
            best = (score, i + 1);
        } else if score < best.0 - 12 {
            break;
        }
    }
    best
}

/// Align the bases beyond an insertion. Those that do not match are left out.
fn extend(seq: &[u8], refseq: &[u8], templates: &[Template]) -> Cigar {
    let (score, len) = matching_prefix(seq, refseq);
    let mut best = if len > 0 { vec![(len, b'M')] } else { Vec::new() };
    let mut best_score = score + MIN_TEMPLATE_GAIN;
    for template in templates {
        let (mut score, len) = matching_prefix(seq, &template.seq);
        let mut cigar = cut_cigar(&template.cigar, len);
        if len == template.seq.len() {
            let ref_rest = refseq.get(size(&template.cigar, in_ref)..).unwrap_or_default();
            let (more_score, more) = matching_prefix(&seq[len..], ref_rest);
            score += more_score;
            cigar.last_mut().unwrap().0 += more;
        }
        if cigar.len() > 1 && score >= best_score {
            (best, best_score) = (cigar, score);
        }
    }
    best
}

#[derive(Debug, PartialEq, Eq)]
enum End {
    /// The read does not have the insertion.
    Without,
    /// The read is too short to know.
    TooShort,
    /// Size of the insertion and the alignment beyond it.
    With(usize, Cigar),
}

/// Compare the end of a read with the reference and with insertions.
///
/// `tail` and `refseq` begin at the position of the insertion.
fn compare_end(tail: &[u8], refseq: &[u8], insertions: &[Insertion]) -> End {
    let max_len = insertions.iter().map(|one| one.seq.len()).max().unwrap_or(0);
    if tail.len() < max_len + MIN_ANCHOR {
        return End::TooShort;
    }
    let near = &tail[..tail.len().min(max_len + MAX_ANCHOR)];
    let best = insertions
        .iter()
        .map(|one| {
            let beyond = one.templates.iter().map(|template| &template.seq[..]).chain([refseq]);
            (beyond.map(|seq| mismatches(near, one.seq.iter().chain(seq))).min().unwrap_or(usize::MAX), one)
        })
        .min_by_key(|(n, _)| *n);
    let Some((n, insertion)) = best else { return End::Without };
    if n > near.len() / 4 || n + MIN_IMPROVEMENT > mismatches(near, refseq.iter()) {
        return End::Without;
    }
    let aligned = extend(&tail[insertion.seq.len()..], refseq, &insertion.templates);
    match aligned.first() {
        Some(&(len, _)) if len >= MIN_ANCHOR => End::With(insertion.seq.len(), aligned),
        _ => End::TooShort,
    }
}

/// A position with common insertions.
struct Site {
    pos: usize,
    /// Reversed, like the part of a read before the insertion.
    before: Vec<Insertion>,
    after: Vec<Insertion>,
}

impl Site {
    /// New start and CIGAR of a read, `None` if they do not change.
    fn realign(&self, start: usize, cigar: &[(usize, u8)], seq: &[u8], refseq: &[u8]) -> Option<(usize, Cigar)> {
        let pos = self.pos;
        let (mut ref_idx, mut seq_idx) = (start, 0);
        let idx = cigar.iter().position(|&(len, op)| {
            if op == b'M' && ref_idx <= pos && ref_idx + len >= pos {
                return true;
            }
            seq_idx += if in_read(op) { len } else { 0 };
            ref_idx += if in_ref(op) { len } else { 0 };
            false
        })?;
        // aligned bases before and after the insertion
        let left = pos - ref_idx;
        let right = cigar[idx].0 - left;
        let split = seq_idx + left;
        let (before, after) = (&cigar[..idx], &cigar[idx + 1..]);
        let hard = |ops: &[(usize, u8)]| ops.iter().copied().filter(|op| op.1 == b'H').collect::<Cigar>();
        let clip = |len: usize| (len > 0).then_some((len, b'S'));

        if left >= 3 && after.iter().all(|op| is_clip(op.1)) {
            let ends = match compare_end(&seq[split..], &refseq[pos..], &self.after) {
                End::Without => None,
                // Do not count the codon before the insertion
                End::TooShort if left > 3 => Some((left - 3, Cigar::new(), seq.len() - split + 3)),
                End::TooShort => return None,
                End::With(len, mut aligned) => {
                    let rest = seq.len() - split - len - size(&aligned, in_read);
                    aligned.insert(0, (len, b'I'));
                    Some((left, aligned, rest))
                }
            };
            if let Some((left, aligned, rest)) = ends {
                let new = [before, &[(left, b'M')], &aligned].concat();
                return Some((start, new.into_iter().chain(clip(rest)).chain(hard(after)).collect()));
            }
        }
        if right > 0 && before.iter().all(|op| is_clip(op.1)) {
            let ref_before = reversed(&refseq[pos.saturating_sub(seq.len())..pos]);
            let (new_start, rest, mut aligned) = match compare_end(&reversed(&seq[..split]), &ref_before, &self.before) {
                End::Without => return None,
                End::TooShort if left == 0 => return None,
                End::TooShort => (pos, split, Cigar::new()),
                End::With(len, mut aligned) => {
                    let (rest, ref_len) = (split - len - size(&aligned, in_read), size(&aligned, in_ref));
                    aligned.insert(0, (len, b'I'));
                    (pos - ref_len, rest, aligned)
                }
            };
            aligned.reverse();
            let new = hard(before).into_iter().chain(clip(rest)).chain(aligned).chain([(right, b'M')]);
            return Some((new_start, new.chain(after.iter().copied()).collect()));
        }
        None
    }
}

pub struct Realigner<'a> {
    refseq: &'a [u8],
    sites: Vec<Site>,
}

impl Realigner<'_> {
    /// New start and CIGAR of a read, `None` if they do not change.
    ///
    /// Reads that are too short to show a common insertion no longer cover the
    /// codon before it, so that they do not count as reads without it.
    pub fn realign(&self, start: usize, cigar: &[(usize, u8)], seq: &[u8]) -> Option<(usize, Cigar)> {
        let mut new: Option<(usize, Cigar)> = None;
        let mut end = start + size(cigar, in_ref);
        // Realigned ends can reach the next insertion, on both sides
        for site in self.sites.iter().chain(self.sites.iter().rev().skip(1)) {
            let (start, cigar) = new.as_ref().map_or((start, cigar), |(start, cigar)| (*start, cigar));
            if site.pos < start || site.pos > end {
                continue;
            }
            if let Some(one) = site.realign(start, cigar, seq, self.refseq) {
                end = one.0 + size(&one.1, in_ref);
                new = Some(one);
            }
        }
        new
    }
}
