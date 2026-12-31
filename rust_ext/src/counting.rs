//! The CodFreq file of aligned reads (`save-codfreq`): the codons of genes, and the
//! consensus sequences of untranslated regions.

use std::collections::HashMap;
use std::io::{self, Write};

use memchr::memchr_iter;

use crate::core::{self, Na, Params, PlacementScore};
use crate::reads::{parse_flag, parse_record, Record, Reference, SECONDARY};
use crate::scoring::{is_gap, GAP};

/// A name and its ranges in the reference, 1-based and inclusive. Several ranges
/// are read as one sequence, for example the exons of a gene.
#[derive(Clone, Debug)]
pub struct Region {
    pub name: String,
    pub ranges: Vec<(usize, usize)>,
}

impl Region {
    /// Number of nucleotides.
    fn size(&self) -> usize {
        self.ranges.iter().map(|(start, end)| end + 1 - start).sum()
    }

    /// Offsets of a reference position in the region. There are two if the ranges
    /// overlap, as at a ribosomal slippage site.
    fn offsets(&self, pos: usize) -> impl Iterator<Item = usize> + '_ {
        let mut done = 0;
        self.ranges.iter().filter_map(move |&(start, end)| {
            let offset = (start <= pos && pos <= end).then(|| done + pos - start);
            done += end + 1 - start;
            offset
        })
    }
}

/// A base of a read, or a gap, with the reference position that it belongs to.
/// Inserted bases belong to the position before them.
struct Base {
    pos: usize,
    na: u8,
    quality: u64,
}

/// List the bases of a read. `None` if the read has no bases or no alignment.
///
/// Inserted and clipped bases at both ends are left out. A deletion has the quality
/// of the base before it.
fn list_bases(record: &Record, bases: &mut Vec<Base>) -> Option<()> {
    let (seq, quals) = (record.fields[9], record.fields[10]);
    let in_read = |op: u8| matches!(op, b'M' | b'=' | b'X' | b'I' | b'S');
    let size: usize = record.cigar.iter().filter(|op| in_read(op.1)).map(|op| op.0).sum();
    if size != seq.len() || record.pos == 0 || (quals != b"*" && quals.len() != size) {
        return None;
    }
    let quality = |idx: usize| if quals == b"*" { 1 } else { quals[idx].saturating_sub(b'!') as u64 };
    let (mut next_pos, mut idx) = (record.pos, 0);
    bases.clear();
    let mut end = 0;
    for &(len, op) in &record.cigar {
        for _ in 0..len {
            match op {
                b'M' | b'=' | b'X' => {
                    bases.push(Base { pos: next_pos, na: seq[idx].to_ascii_uppercase(), quality: quality(idx) });
                    (next_pos, idx, end) = (next_pos + 1, idx + 1, bases.len());
                }
                b'I' | b'S' => {
                    if !bases.is_empty() {
                        let na = seq[idx].to_ascii_uppercase();
                        bases.push(Base { pos: next_pos - 1, na, quality: quality(idx) });
                    }
                    idx += 1;
                }
                b'D' | b'N' => {
                    bases.push(Base { pos: next_pos, na: GAP, quality: quality(idx.saturating_sub(1)) });
                    (next_pos, end) = (next_pos + 1, bases.len());
                }
                _ => {}
            }
        }
    }
    bases.truncate(end);
    Some(())
}

/// Call `count` for the bases of every read of a SAM text. A secondary alignment is the
/// same read again, so it does not count.
fn for_each_read(text: &[u8], reference: Reference, mut count: impl FnMut(&[Base])) {
    let mut bases = Vec::new();
    let mut begin = 0;
    for end in memchr_iter(b'\n', text).chain([text.len()]) {
        let line = &text[begin..end];
        begin = (end + 1).min(text.len());
        if line.first().is_none_or(|&b| b == b'@') || !reference.has_read(line) {
            continue;
        }
        if let Some(record) = parse_record(line, |_| true).filter(|r| parse_flag(r.fields[1]) & SECONDARY == 0) {
            if list_bases(&record, &mut bases).is_some() {
                count(&bases);
            }
        }
    }
}

/// Groups of bases at the same reference position.
fn columns(bases: &[Base]) -> impl Iterator<Item = &[Base]> {
    bases.chunk_by(|a, b| a.pos == b.pos)
}

/// Round to the nearest integer, and halves to the even one, like Python.
fn mean(total: u64, count: u64) -> u64 {
    let (quotient, rest) = (total / count, total % count);
    quotient + (2 * rest + quotient % 2 > count) as u64
}

/// Codons at one position, in the order of their first read.
#[derive(Clone, Default)]
struct CodonCounts {
    index: HashMap<Vec<u8>, usize>,
    /// Codon, number of reads, and sum of their mean qualities.
    rows: Vec<(Vec<u8>, u64, u64)>,
}

impl CodonCounts {
    fn add(&mut self, codon: &[u8], count: u64, quality: u64) {
        match self.index.get(codon) {
            Some(&i) => {
                self.rows[i].1 += count;
                self.rows[i].2 += quality;
            }
            None => {
                self.index.insert(codon.to_vec(), self.rows.len());
                self.rows.push((codon.to_vec(), count, quality));
            }
        }
    }

    /// The most frequent codon, the first one if there are several.
    fn consensus(&self) -> Option<&[u8]> {
        let mut best = self.rows.first()?;
        for row in &self.rows {
            if row.1 > best.1 {
                best = row;
            }
        }
        Some(&best.0)
    }

    /// Count the reads with codon `old` as `new`.
    fn replace(&mut self, old: &[u8], new: &[u8]) {
        let Some(&i) = self.index.get(old) else { return };
        let (count, quality) = (self.rows[i].1, self.rows[i].2);
        (self.rows[i].1, self.rows[i].2) = (0, 0);
        self.add(new, count, quality);
    }
}

/// Codons of each gene, counted by position.
struct CodonTable<'a> {
    genes: &'a [Region],
    counts: Vec<Vec<CodonCounts>>,
}

impl<'a> CodonTable<'a> {
    fn new(genes: &'a [Region]) -> Self {
        let counts = genes.iter().map(|gene| vec![CodonCounts::default(); gene.size() / 3]).collect();
        CodonTable { genes, counts }
    }

    /// Count the codons of a read that it covers completely.
    fn add(&mut self, bases: &[Base]) {
        let mut codon = Vec::new();
        for (gene, counts) in self.genes.iter().zip(&mut self.counts) {
            // current codon, how many of its three positions are covered, and its quality
            let (mut current, mut covered, mut quality) = (usize::MAX, 0, 0);
            for column in columns(bases) {
                for offset in gene.offsets(column[0].pos) {
                    if offset / 3 != current {
                        (current, covered, quality) = (offset / 3, 0, 0);
                        codon.clear();
                    }
                    covered += 1;
                    codon.extend(column.iter().map(|base| base.na));
                    quality += column.iter().map(|base| base.quality).sum::<u64>();
                    if covered == 3 {
                        counts[current].add(&codon, 1, mean(quality, codon.len() as u64));
                    }
                }
            }
        }
    }

    fn merge(&mut self, other: Self) {
        for (counts, others) in self.counts.iter_mut().flatten().zip(other.counts.iter().flatten()) {
            for (codon, count, quality) in &others.rows {
                counts.add(codon, *count, *quality);
            }
        }
    }

    /// Codon-align the consensus codons of each gene, and replace those that change.
    ///
    /// Reads can keep their frameshifts, because most of them are errors. If most
    /// reads have the same ones, they are real or come from the aligner, for example
    /// a deletion and an insertion instead of mismatches. The consensus is aligned
    /// like a complete sequence, which merges them.
    fn align_consensus(&mut self, refseq: &[u8], steps: &[Params]) {
        for (gene, counts) in self.genes.iter().zip(&mut self.counts) {
            align_consensus(gene, counts, refseq, steps);
        }
    }

    /// Write the table as CSV, sorted by gene, position and codon.
    fn write(&self, out: &mut impl Write) -> io::Result<()> {
        writeln!(out, "gene,position,total,codon,count,total_quality_score")?;
        for (gene, counts) in self.genes.iter().zip(&self.counts) {
            for (idx, codons) in counts.iter().enumerate() {
                let total: u64 = codons.rows.iter().map(|row| row.1).sum();
                let mut rows: Vec<_> = codons.rows.iter().filter(|row| row.1 > 0).collect();
                rows.sort();
                for (codon, count, quality) in rows {
                    let codon = String::from_utf8_lossy(codon);
                    writeln!(out, "{},{},{total},{codon},{count},{quality}", gene.name, idx + 1)?;
                }
            }
        }
        Ok(())
    }
}

/// Translate the steps to positions in the gene. They begin and end with a whole codon.
///
/// Where two ranges of the gene meet, their steps with the same options become one.
fn steps_of_gene(gene: &Region, steps: &[Params]) -> Vec<Params> {
    let mut results: Vec<Params> = Vec::new();
    for step in steps {
        let mut done = 0;
        for &(start, end) in &gene.ranges {
            let (first, last) = (start.max(step.ref_start.max(1) as usize), end.min(step.ref_end.max(0) as usize));
            let offset = done;
            done += end + 1 - start;
            if first > last {
                continue;
            }
            let to_gene = |pos: usize| offset + pos + 1 - start;
            let ref_start = (to_gene(first) - 1).next_multiple_of(3) + 1;
            let ref_end = to_gene(last) / 3 * 3;
            if ref_start > ref_end {
                continue;
            }
            let scores = |scores: &[PlacementScore]| -> Vec<PlacementScore> {
                let is_inside = |score: &&PlacementScore| (first as i32..=last as i32).contains(&score.pos);
                let shift = offset as i32 + 1 - start as i32;
                scores.iter().filter(is_inside).map(|s| PlacementScore { pos: s.pos + shift, ..*s }).collect()
            };
            let (ins_scores, del_scores) = (scores(&step.ins_scores), scores(&step.del_scores));
            if let Some(previous) = results.last_mut() {
                // up to one codon belongs to both ranges
                let meets = offset > 0 && ref_start <= offset + 3 && previous.ref_end as usize + 3 > offset;
                let same = previous.min_gap_distance == step.min_gap_distance
                    && previous.window_size == step.window_size
                    && (previous.ref_end as usize) < ref_start;
                if meets && same {
                    previous.ref_end = ref_end as i32;
                    previous.ins_scores.extend(ins_scores);
                    previous.del_scores.extend(del_scores);
                    continue;
                }
            }
            results.push(Params {
                ins_scores,
                del_scores,
                ref_start: ref_start as i32,
                ref_end: ref_end as i32,
                keep_frameshifts: false,
                ..*step
            });
        }
    }
    results
}

fn align_consensus(gene: &Region, counts: &mut [CodonCounts], refseq: &[u8], steps: &[Params]) {
    let steps = steps_of_gene(gene, steps);
    let is_covered = |codons: &CodonCounts| !codons.rows.is_empty();
    let (Some(first), Some(last)) = (counts.iter().position(is_covered), counts.iter().rposition(is_covered)) else {
        return;
    };
    if steps.is_empty() {
        return;
    }

    let gene_seq = gene.ranges.iter().flat_map(|&(start, end)| start..=end);
    let gene_seq: Vec<u8> =
        gene_seq.map(|pos| refseq.get(pos - 1).map_or(b'N', |na| na.to_ascii_uppercase())).collect();
    let (mut refnas, mut seqnas): (Vec<Na>, Vec<Na>) = (Vec::new(), Vec::new());
    let mut num_bases = 0;
    for (idx, codons) in counts.iter().enumerate() {
        let codon = codons.consensus().unwrap_or(&[GAP; 3]);
        for (i, &na) in codon.iter().enumerate() {
            let pos = idx * 3 + i;
            refnas.push(match i {
                0..=2 => Na { notation: gene_seq[pos], pos: pos as i32 + 1, flag: 0 },
                _ => Na { notation: GAP, pos: -1, flag: 0 },
            });
            num_bases += !is_gap(na) as i32;
            seqnas.push(Na { notation: na, pos: if is_gap(na) { -1 } else { num_bases }, flag: 0 });
        }
    }
    let (first, last) = (first as i32 * 3 + 1, last as i32 * 3 + 3);
    for step in steps {
        if step.ref_start > last || step.ref_end < first {
            continue;
        }
        let step = Params { ref_start: step.ref_start.max(first), ref_end: step.ref_end.min(last), ..step };
        if let Some(new) = core::codon_align(&refnas, &seqnas, &step) {
            refnas.splice(new.start..new.end, new.refnas);
            seqnas.splice(new.start..new.end, new.seqnas);
        }
    }

    let mut aligned: Vec<Vec<u8>> = Vec::with_capacity(counts.len());
    let mut num_ref = 0;
    for (r, s) in refnas.iter().zip(&seqnas) {
        if !is_gap(r.notation) {
            if num_ref % 3 == 0 {
                aligned.push(Vec::new());
            }
            num_ref += 1;
        }
        if let Some(codon) = aligned.last_mut() {
            codon.push(s.notation);
        }
    }
    for (codons, new) in counts.iter_mut().zip(aligned) {
        match codons.consensus().map(<[u8]>::to_vec) {
            Some(old) if old != new => codons.replace(&old, &new),
            _ => {}
        }
    }
}

/// How often each base occurs, in the order of their first read.
#[derive(Clone, Default)]
struct BaseCounts(Vec<(u8, u64)>);

impl BaseCounts {
    fn add(&mut self, na: u8, count: u64) {
        match self.0.iter_mut().find(|row| row.0 == na) {
            Some(row) => row.1 += count,
            None => self.0.push((na, count)),
        }
    }

    /// The most frequent base, the first one if there are several.
    fn consensus(&self) -> (u8, u64) {
        self.0.iter().fold((b'N', 0), |best, &row| if row.1 > best.1 { row } else { best })
    }
}

/// Bases of each region, counted by position and by position inside an insertion.
struct BaseTable<'a> {
    regions: &'a [Region],
    /// For each region and position: the aligned base, then the inserted ones.
    counts: Vec<Vec<Vec<BaseCounts>>>,
}

impl<'a> BaseTable<'a> {
    fn new(regions: &'a [Region]) -> Self {
        BaseTable { regions, counts: regions.iter().map(|region| vec![Vec::new(); region.size()]).collect() }
    }

    fn add(&mut self, bases: &[Base]) {
        for (region, counts) in self.regions.iter().zip(&mut self.counts) {
            for column in columns(bases) {
                for offset in region.offsets(column[0].pos) {
                    let counts = &mut counts[offset];
                    if counts.len() < column.len() {
                        counts.resize_with(column.len(), BaseCounts::default);
                    }
                    counts.iter_mut().zip(column).for_each(|(count, base)| count.add(base.na, 1));
                }
            }
        }
    }

    fn merge(&mut self, other: Self) {
        for (counts, others) in self.counts.iter_mut().flatten().zip(other.counts.iter().flatten()) {
            if counts.len() < others.len() {
                counts.resize_with(others.len(), BaseCounts::default);
            }
            for (count, other) in counts.iter_mut().zip(others) {
                other.0.iter().for_each(|&(na, num)| count.add(na, num));
            }
        }
    }

    /// Write the consensus sequences as comments: `N` where no read is aligned, `-` for a
    /// deletion, and an inserted base if more than half as many reads have it as have
    /// the consensus base before it.
    fn write(&self, out: &mut impl Write) -> io::Result<()> {
        writeln!(out, "# --- untranslated regions begin ---")?;
        for (region, counts) in self.regions.iter().zip(&self.counts) {
            let mut consensus = Vec::with_capacity(counts.len());
            for bases in counts {
                let (na, count) = bases.first().map_or((b'N', 0), BaseCounts::consensus);
                consensus.push(na);
                let inserted = bases.iter().skip(1).map(BaseCounts::consensus);
                consensus.extend(inserted.take_while(|row| row.1 * 2 > count).map(|row| row.0));
            }
            let ranges: Vec<String> = region.ranges.iter().map(|(start, end)| format!("{start}..{end}")).collect();
            writeln!(out, "# {} {}: {}", region.name, ranges.join(","), String::from_utf8_lossy(&consensus))?;
        }
        writeln!(out, "# --- untranslated regions end ---")
    }
}

/// Everything in a CodFreq file.
pub struct CodFreq<'a> {
    codons: CodonTable<'a>,
    bases: BaseTable<'a>,
}

impl<'a> CodFreq<'a> {
    pub fn new(genes: &'a [Region], untranslated: &'a [Region]) -> Self {
        CodFreq { codons: CodonTable::new(genes), bases: BaseTable::new(untranslated) }
    }

    /// Count the reads of a SAM text.
    pub fn count(&mut self, text: &[u8], reference: Reference) {
        for_each_read(text, reference, |bases| {
            self.codons.add(bases);
            self.bases.add(bases);
        });
    }

    pub fn merge(&mut self, other: Self) {
        self.codons.merge(other.codons);
        self.bases.merge(other.bases);
    }

    /// Finish and write the file. `steps` align the consensus of the genes.
    pub fn write(mut self, refseq: &[u8], steps: &[Params], mut out: impl Write) -> io::Result<()> {
        self.codons.align_consensus(refseq, steps);
        if !self.bases.regions.is_empty() {
            self.bases.write(&mut out)?;
        }
        self.codons.write(&mut out)?;
        out.flush()
    }
}
