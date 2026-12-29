//! Codon-alignment core.
//!
//! This is the only implementation of the algorithm: complete sequences and
//! NGS short reads both go through [`codon_align`].  It has no Python types.
//!
//! 1. Gather gaps closer than `min_gap_distance` into one gap per window.
//! 2. Split the alignment into reference codons.
//! 3. Slide each gap in steps of one codon to its best scoring placement.
//! 4. Move the remaining gaps of each sequence codon to the codon end.

use crate::scoring::{self, is_gap, BASE_CODE, CODE_GAP, CODE_OTHER};

/// One side of an alignment column.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Na {
    pub notation: u8,
    /// 1-based position in the unaligned sequence, -1 for a gap.
    pub pos: i32,
    pub flag: i32,
}

impl Na {
    #[inline(always)]
    fn is_gap(&self) -> bool {
        is_gap(self.notation)
    }
}

/// Bonus or penalty for a gap at a reference position.
#[derive(Clone, Copy, Debug)]
pub struct PlacementScore {
    pub pos: i32,
    /// Gap length the score applies to, 0 for any length.
    pub size: i32,
    pub score: i32,
}

/// One codon-alignment step.
#[derive(Clone, Debug)]
pub struct Params {
    pub min_gap_distance: i64,
    pub window_size: usize,
    pub ins_scores: Vec<PlacementScore>,
    pub del_scores: Vec<PlacementScore>,
    pub ref_start: i32,
    pub ref_end: i32,
}

/// Replacement for columns `start..end` of the input alignment.
pub struct Realigned {
    pub start: usize,
    pub end: usize,
    pub refnas: Vec<Na>,
    pub seqnas: Vec<Na>,
    /// Columns before the first reference codon, which the output leaves out.
    pub leading: Vec<(Na, Na)>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum GapType {
    None,
    Ref,
    Seq,
}

/// Column range covering reference positions `start..=end` and adjacent gaps.
fn column_range(refnas: &[Na], start: i32, end: i32) -> Option<(usize, usize)> {
    let first = refnas.iter().position(|n| n.pos > 0)?;
    let last = refnas.iter().rposition(|n| n.pos > 0)?;
    let (mut lo, mut hi);
    if start > refnas[last].pos {
        (lo, hi) = (last, last);
    } else if end < refnas[first].pos {
        (lo, hi) = (first, first);
    } else {
        lo = refnas.iter().position(|n| n.pos > 0 && n.pos >= start)?;
        hi = refnas.iter().rposition(|n| n.pos > 0 && n.pos <= end)? + 1;
        if lo >= hi {
            return None;
        }
    }
    while lo > 0 && refnas[lo - 1].is_gap() {
        lo -= 1;
    }
    while hi < refnas.len() && refnas[hi].is_gap() {
        hi += 1;
    }
    Some((lo, hi))
}

/// Codon-align the columns inside `params.ref_start..=params.ref_end`.
///
/// Returns `None` when there is nothing to change.
pub fn codon_align(refnas: &[Na], seqnas: &[Na], params: &Params) -> Option<Realigned> {
    let (mut start, end) = column_range(refnas, params.ref_start, params.ref_end)?;
    let end = end.min(seqnas.len());

    // begin at the first complete reference codon
    while let Some(i) = refnas.get(start..)?.iter().position(|n| n.pos > 0) {
        if (refnas[start + i].pos - params.ref_start) % 3 == 0 {
            break;
        }
        start += i + 1;
    }
    if start >= end {
        return None;
    }
    let (win_ref, win_seq) = (&refnas[start..end], &seqnas[start..end]);
    if !win_ref.iter().chain(win_seq).any(Na::is_gap) {
        return None;
    }

    let is_seq_start = seqnas.iter().position(|n| n.pos > 0).is_some_and(|i| start <= i);
    let is_seq_end = seqnas.iter().rposition(|n| n.pos > 0).is_none_or(|i| end > i);

    let (mut refnas, mut seqnas) = gather_gaps(win_ref, win_seq, params.min_gap_distance);
    let lead = refnas.iter().position(|n| !n.is_gap()).unwrap_or(refnas.len());
    let leading = refnas.drain(..lead).zip(seqnas.drain(..lead)).collect();
    adjust_gap_placement(&mut refnas, &mut seqnas, params, is_seq_start, is_seq_end);
    Some(Realigned { start, end, refnas, seqnas, leading })
}

/// Merge nearby gaps, dropping the ones present on both sides of a window.
fn gather_gaps(refnas: &[Na], seqnas: &[Na], min_gap_distance: i64) -> (Vec<Na>, Vec<Na>) {
    let mut out_ref = Vec::with_capacity(refnas.len());
    let mut out_seq = Vec::with_capacity(seqnas.len());
    let mut done = 0;
    let mut flush = |done: &mut usize, start: usize, end: usize| {
        let (r, s) = (&refnas[start..end], &seqnas[start..end]);
        let count = |nas: &[Na]| nas.iter().filter(|n| n.is_gap()).count();
        let (ref_gaps, seq_gaps) = (count(r), count(s));
        let redundant = ref_gaps.min(seq_gaps);
        out_ref.extend_from_slice(&refnas[*done..start]);
        out_seq.extend_from_slice(&seqnas[*done..start]);
        push_gap_centered(&mut out_ref, r, ref_gaps, redundant);
        push_gap_centered(&mut out_seq, s, seq_gaps, redundant);
        *done = end;
    };

    let mut window: Option<(usize, usize)> = None;
    for (i, (r, s)) in refnas.iter().zip(seqnas).enumerate() {
        if !r.is_gap() && !s.is_gap() {
            continue;
        }
        window = match window {
            Some((first, last)) if (i - last) as i64 > min_gap_distance => {
                flush(&mut done, first, last + 1);
                Some((i, i))
            }
            Some((first, _)) => Some((first, i)),
            None => Some((i, i)),
        };
    }
    if let Some((first, last)) = window {
        flush(&mut done, first, last + 1);
    }
    out_ref.extend_from_slice(&refnas[done..]);
    out_seq.extend_from_slice(&seqnas[done..]);
    (out_ref, out_seq)
}

fn push_gap_centered(out: &mut Vec<Na>, nas: &[Na], gaps: usize, redundant: usize) {
    if gaps == 0 {
        out.extend_from_slice(nas);
        return;
    }
    let center = (nas.len() - gaps) / 2;
    let bases = || nas.iter().filter(|n| !n.is_gap());
    out.extend(bases().take(center));
    out.extend(nas.iter().filter(|n| n.is_gap()).skip(redundant));
    out.extend(bases().skip(center));
}

fn any_gap(nas: &[Na]) -> bool {
    nas.iter().any(Na::is_gap)
}

/// Append the start column of every reference codon in `refnas[from..to]`.
fn push_codon_starts(starts: &mut Vec<usize>, refnas: &[Na], from: usize, to: usize) {
    let bases = (from..to).filter(|&i| !refnas[i].is_gap());
    starts.extend(bases.step_by(3));
}

fn adjust_gap_placement(
    refnas: &mut Vec<Na>,
    seqnas: &mut Vec<Na>,
    params: &Params,
    is_seq_start: bool,
    is_seq_end: bool,
) {
    // `starts[i]..starts[i + 1]` are the columns of codon `i`
    let mut starts = Vec::with_capacity(refnas.len() / 3 + 2);
    push_codon_starts(&mut starts, refnas, 0, refnas.len());
    let n_codons = starts.len();
    starts.push(refnas.len());

    let is_deleted = |i: usize| seqnas[starts[i]..starts[i + 1]].iter().all(Na::is_gap);
    let trim_start = (0..n_codons).find(|&i| !is_deleted(i)).unwrap_or(n_codons);
    let trim_end = (0..n_codons).rfind(|&i| !is_deleted(i)).map_or(0, |i| i + 1);

    // runs of consecutive codons with the same gap type
    let mut groups: Vec<(GapType, usize, usize)> = Vec::new();
    for i in trim_start..trim_end {
        let columns = starts[i]..starts[i + 1];
        let gap_type = if any_gap(&refnas[columns.clone()]) {
            GapType::Ref
        } else if any_gap(&seqnas[columns]) {
            GapType::Seq
        } else {
            GapType::None
        };
        match groups.last_mut() {
            Some((last_type, _, end)) if *last_type == gap_type => *end = i + 1,
            _ => groups.push((gap_type, i, i + 1)),
        }
    }

    let mut scratch = Scratch::default();
    for (gap_type, group_start, group_end) in groups {
        if gap_type == GapType::None {
            continue;
        }
        // extend over gap-free neighbors
        let has_gap = |i: usize| {
            any_gap(&refnas[starts[i]..starts[i + 1]]) || any_gap(&seqnas[starts[i]..starts[i + 1]])
        };
        let (mut first, mut last) = (group_start, group_end);
        while first > 0 && group_start - first < params.window_size && !has_gap(first - 1) {
            first -= 1;
        }
        while last < n_codons && last - group_end < params.window_size && !has_gap(last) {
            last += 1;
        }

        let (from, to) = (starts[first], starts[last]);
        let (win_ref, win_seq) = (&mut refnas[from..to], &mut seqnas[from..to]);
        if gap_type == GapType::Seq {
            let start_free = is_seq_start && first == trim_start;
            let end_free = is_seq_end && last == trim_end;
            place_gap(win_seq, win_ref, gap_type, &params.del_scores, start_free, end_free, &mut scratch);
        } else if win_ref.iter().filter(|n| !n.is_gap()).count() < 3 {
            // An insertion inside an incomplete last codon has no placement:
            // the alignment ends with the reference.
            let mut kept = from;
            for i in from..to {
                if !refnas[i].is_gap() {
                    refnas[kept] = refnas[i];
                    kept += 1;
                }
            }
            refnas.truncate(kept);
            seqnas.truncate(kept);
            starts[n_codons] = kept;
        } else {
            // insertions are penalized at sequence ends too
            place_gap(win_ref, win_seq, gap_type, &params.ins_scores, false, false, &mut scratch);
            scratch.starts.clear();
            push_codon_starts(&mut scratch.starts, refnas, from, to);
            starts[first..last].copy_from_slice(&scratch.starts);
        }
    }

    for codon in starts.windows(2) {
        let codon = &mut seqnas[codon[0]..codon[1]];
        if any_gap(codon) {
            codon.sort_by_key(Na::is_gap); // stable
        }
    }
}

/// Buffers reused between gaps.
#[derive(Default)]
struct Scratch {
    bases: Vec<Na>,
    gaps: Vec<Na>,
    my_codes: Vec<u8>,
    other_codes: Vec<u8>,
    before: Vec<i32>,
    inside: Vec<i32>,
    after: Vec<i32>,
    starts: Vec<usize>,
}

/// Move the gaps of `mynas` to the codon boundary with the best score.
///
/// Equal scores prefer a boundary of the reference reading frame, then the
/// original place of the gap, then the leftmost place.
fn place_gap(
    mynas: &mut [Na],
    othernas: &[Na],
    gap_type: GapType,
    placement_scores: &[PlacementScore],
    start_free: bool,
    end_free: bool,
    scratch: &mut Scratch,
) {
    let Some(orig_idx) = mynas.iter().position(Na::is_gap) else { return };
    let on_ref = gap_type == GapType::Ref;
    let s = scratch;
    s.bases.clear();
    s.gaps.clear();
    for na in mynas.iter() {
        if na.is_gap() { s.gaps.push(*na) } else { s.bases.push(*na) }
    }
    s.my_codes.clear();
    s.my_codes.extend(s.bases.iter().map(|n| BASE_CODE[n.notation as usize]));
    s.other_codes.clear();
    s.other_codes.extend(othernas.iter().map(|n| BASE_CODE[n.notation as usize]));

    let (n_bases, n_gaps) = (s.bases.len(), s.gaps.len());
    // Codon starts of the reference reading frame. The reference has no gap when
    // the gap is in the sequence, so then every candidate is a codon start.
    s.starts.clear();
    if on_ref {
        push_codon_starts(&mut s.starts, mynas, 0, mynas.len());
    }

    let clean = !s.my_codes.iter().chain(&s.other_codes).any(|&c| c == CODE_OTHER);
    if clean {
        prepare_scores(s, n_gaps);
    }
    let gap_len = n_gaps as i32;
    let first_idx = if on_ref { 3 } else { 0 };
    let mut best: Option<(f64, u8, usize)> = None;
    for idx in (first_idx..=n_bases).step_by(3) {
        let is_free = start_free && idx == 0 || end_free && idx + 3 > n_bases;
        let gap_penalty = if is_free { 0 } else { -gap_len };
        let mut score = if clean {
            (gap_penalty + window_score(s, idx, n_gaps)) as f64
        } else {
            window_score_ambiguous(&s.bases, &s.gaps, othernas, idx, gap_penalty as f64)
        };
        if !placement_scores.is_empty() {
            let pos = if on_ref { s.bases[idx - 1].pos } else { othernas[idx].pos };
            let find = |size| placement_scores.iter().find(|p| p.pos == pos && p.size == size);
            if let Some(p) = find(gap_len).or_else(|| find(0)) {
                score += p.score as f64;
            }
        }
        let is_codon_start =
            if on_ref { s.starts.binary_search(&idx).is_ok() } else { idx < othernas.len() };
        let priority = if is_codon_start {
            score += 1.0;
            2
        } else {
            (idx == orig_idx) as u8
        };
        if best.is_none_or(|(s0, p0, _)| score > s0 || score == s0 && priority > p0) {
            best = Some((score, priority, idx));
        }
    }

    if let Some((_, _, idx)) = best {
        mynas[..idx].copy_from_slice(&s.bases[..idx]);
        mynas[idx..idx + n_gaps].copy_from_slice(&s.gaps);
        mynas[idx + n_gaps..].copy_from_slice(&s.bases[idx..]);
    }
}

/// Precompute cumulative codon scores so each placement costs O(1).
///
/// Bases left of the gap pair with the other side unshifted, bases right of it
/// are shifted by the gap length; neither depends on where exactly the gap is.
fn prepare_scores(s: &mut Scratch, n_gaps: usize) {
    let (mine, other) = (&s.my_codes, &s.other_codes);
    let n_columns = other.len();
    let n_codons = n_columns.div_ceil(3);
    let columns = |ci: usize| ci * 3..(ci * 3 + 3).min(n_columns);
    const DELETION: [u8; 3] = [CODE_GAP; 3];

    s.before.clear();
    s.before.push(0);
    for (ci, codon) in mine.chunks_exact(3).enumerate() {
        s.before.push(s.before[ci] + scoring::codon_score_codes(codon, &other[columns(ci)]));
    }
    s.inside.clear();
    s.inside.push(0);
    for ci in 0..n_columns / 3 {
        s.inside.push(s.inside[ci] + scoring::codon_score_codes(&DELETION, &other[columns(ci)]));
    }
    s.after.clear();
    s.after.resize(n_codons + 1, 0);
    for ci in (n_gaps.div_ceil(3)..n_codons).rev() {
        let c = columns(ci);
        s.after[ci] = s.after[ci + 1]
            + scoring::codon_score_codes(&mine[c.start - n_gaps..c.end - n_gaps], &other[c]);
    }
}

#[inline]
fn window_score(s: &Scratch, idx: usize, n_gaps: usize) -> i32 {
    let gap_end = idx + n_gaps;
    let (first, last) = (idx / 3, gap_end / 3);
    let mut score = s.before[first] + s.inside[last] - s.inside[first] + s.after[gap_end.div_ceil(3)];
    let in_codon = gap_end % 3;
    if in_codon > 0 {
        // the gap ends inside this codon
        let end = (last * 3 + 3).min(s.other_codes.len());
        let mut codon = [CODE_GAP; 3];
        let tail = &s.my_codes[idx..end - n_gaps];
        codon[in_codon..in_codon + tail.len()].copy_from_slice(tail);
        score += scoring::codon_score_codes(&codon[..end - last * 3], &s.other_codes[last * 3..end]);
    }
    score
}

/// Score one placement with ambiguous nucleotides.
///
/// These scores are fractions, so rounding decides which placements tie.  The
/// order of the additions (all nucleotides, then all codons) and the rounding of
/// every score and of the total to single precision are those of the compiled
/// Cython releases; changing them would change the output of existing pipelines.
fn window_score_ambiguous(bases: &[Na], gaps: &[Na], othernas: &[Na], idx: usize, penalty: f64) -> f64 {
    let mine: Vec<u8> = bases[..idx].iter().chain(gaps).chain(&bases[idx..]).map(|n| n.notation).collect();
    let other: Vec<u8> = othernas.iter().map(|n| n.notation).collect();
    let mut score = penalty;
    for (&a, &b) in mine.iter().zip(&other) {
        score += scoring::iupac_score(a, b) as f32 as f64;
    }
    for (a, b) in mine.chunks(3).zip(other.chunks(3)) {
        score += scoring::blosum62_score(scoring::translate(a), scoring::translate(b)) as f32 as f64;
    }
    score as f32 as f64
}
