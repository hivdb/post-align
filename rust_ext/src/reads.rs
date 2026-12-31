//! Codon alignment of short reads in SAM format.
//!
//! A read is expanded from its CIGAR to alignment columns, passed through the
//! same [`core::codon_align`] steps as a complete sequence, and written back
//! with a new CIGAR. Reads without an insertion or deletion are copied as is.
//! Optionally, the reads are compared with each other, see [`align_sam_together`].

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, Write};

use lz4_flex::frame::{FrameDecoder, FrameEncoder};
use memchr::memchr_iter;
use rayon::prelude::*;

use crate::core::{self, Na, Params};
use crate::gaps::{in_read, in_ref, push_op, size, Cigar, Gap, GapCounts};
use crate::haplotypes::{regions, Aligner, Groups};
use crate::scoring::{is_gap, GAP};

const CHUNK_BYTES: usize = 32 << 20;

#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
pub struct Stats {
    pub reads: usize,
    /// Reads with an insertion or deletion.
    pub gapped: usize,
    /// Reads written with a different alignment. Counted twice if both the
    /// codon alignment and the comparison with other reads change it.
    pub changed: usize,
}

impl Stats {
    fn add(&mut self, part: Stats) {
        self.reads += part.reads;
        self.gapped += part.gapped;
        self.changed += part.changed;
    }
}

fn parse_cigar(text: &[u8]) -> Option<Cigar> {
    let mut ops = Cigar::new();
    let mut len = 0usize;
    let mut has_len = false;
    for &b in text {
        if b.is_ascii_digit() {
            len = len.checked_mul(10)?.checked_add((b - b'0') as usize)?;
            has_len = true;
        } else {
            if !has_len {
                return None;
            }
            ops.push((len, b));
            (len, has_len) = (0, false);
        }
    }
    (!has_len && !ops.is_empty()).then_some(ops)
}

/// New position, CIGAR and edit distance of a read.
#[derive(Debug, PartialEq, Eq)]
pub struct ReadAlignment {
    pub pos: usize,
    pub cigar: Vec<(usize, u8)>,
    pub edit_distance: usize,
}

/// Codon-align one read. `pos` is 1-based, as in SAM.
///
/// Returns `None` if the alignment stays the same, or if the read uses CIGAR
/// operations without meaning here (`N`, `P`) or does not fit the reference.
pub fn align_read(refseq: &[u8], pos: usize, cigar: &[(usize, u8)], seq: &[u8], steps: &[Params]) -> Option<ReadAlignment> {
    let is_clip = |op: &(usize, u8)| matches!(op.1, b'S' | b'H');
    let head = cigar.iter().take_while(|op| is_clip(op)).count();
    let tail = cigar.len() - cigar[head..].iter().rev().take_while(|op| is_clip(op)).count();
    let clipped = |ops: &[(usize, u8)]| ops.iter().filter(|op| op.1 == b'S').map(|op| op.0).sum::<usize>();

    let (mut ref_idx, mut seq_idx) = (pos.checked_sub(1)?, clipped(&cigar[..head]));
    let ref_begin = ref_idx;
    let gap = Na { notation: GAP, pos: -1, flag: 0 };
    let base = |seq: &[u8], i: usize| -> Option<Na> {
        Some(Na { notation: seq.get(i)?.to_ascii_uppercase(), pos: i as i32 + 1, flag: 0 })
    };
    let columns = cigar[head..tail].iter().map(|op| op.0).sum::<usize>();
    if columns > refseq.len() + seq.len() {
        return None;
    }
    let mut refnas = Vec::with_capacity(columns);
    let mut seqnas = Vec::with_capacity(columns);
    for &(len, op) in &cigar[head..tail] {
        for _ in 0..len {
            let (in_ref, in_seq) = match op {
                b'M' | b'=' | b'X' => (true, true),
                b'I' => (false, true),
                b'D' => (true, false),
                _ => return None,
            };
            refnas.push(if in_ref { base(refseq, ref_idx)? } else { gap });
            seqnas.push(if in_seq { base(seq, seq_idx)? } else { gap });
            ref_idx += in_ref as usize;
            seq_idx += in_seq as usize;
        }
    }
    if seq_idx + clipped(&cigar[tail..]) != seq.len() {
        return None;
    }

    for step in steps {
        if step.ref_start > ref_idx as i32 || step.ref_end <= ref_begin as i32 {
            continue;
        }
        let Some(mut new) = core::codon_align(&refnas, &seqnas, step) else { continue };
        let bases = |nas: &[Na]| nas.iter().filter(|n| !is_gap(n.notation)).count();
        // Bases inserted before the first codon are not part of any codon. The
        // sequence pipeline drops them; a read has to keep all its bases.
        let (lead_ref, lead_seq): (Vec<Na>, Vec<Na>) = new.leading.drain(..).unzip();
        new.refnas.splice(0..0, lead_ref);
        new.seqnas.splice(0..0, lead_seq);
        if bases(&new.refnas) != bases(&refnas[new.start..new.end])
            || bases(&new.seqnas) != bases(&seqnas[new.start..new.end])
        {
            continue;
        }
        refnas.splice(new.start..new.end, new.refnas);
        seqnas.splice(new.start..new.end, new.seqnas);
    }

    let mut ops = Cigar::with_capacity(cigar.len() + 4);
    let mut edit_distance = 0;
    for (r, s) in refnas.iter().zip(&seqnas) {
        let op = match (is_gap(r.notation), is_gap(s.notation)) {
            (false, false) => b'M',
            (true, false) => b'I',
            (false, true) => b'D',
            (true, true) => continue,
        };
        edit_distance += (r.notation != s.notation) as usize;
        push_op(&mut ops, 1, op);
    }
    if !ops.iter().any(|op| op.1 == b'M') {
        return None;
    }

    // SAM alignments begin and end with an aligned base
    let mut new_pos = pos;
    let mut new_cigar = cigar[..head].to_vec();
    let first = ops.iter().position(|op| op.1 == b'M')?;
    let last = ops.iter().rposition(|op| op.1 == b'M')?;
    for &(len, op) in &ops[..first] {
        edit_distance -= len;
        if op == b'D' { new_pos += len } else { push_op(&mut new_cigar, len, b'S') }
    }
    new_cigar.extend_from_slice(&ops[first..=last]);
    for &(len, op) in &ops[last + 1..] {
        edit_distance -= len;
        if op == b'I' {
            push_op(&mut new_cigar, len, b'S');
        }
    }
    for &(len, op) in &cigar[tail..] {
        push_op(&mut new_cigar, len, op);
    }

    let mut old_cigar = Cigar::with_capacity(cigar.len());
    for &(len, op) in cigar {
        push_op(&mut old_cigar, len, if matches!(op, b'=' | b'X') { b'M' } else { op });
    }
    (new_pos != pos || new_cigar != old_cigar)
        .then_some(ReadAlignment { pos: new_pos, cigar: new_cigar, edit_distance })
}

/// Columns of a SAM line: QNAME FLAG RNAME POS MAPQ CIGAR RNEXT PNEXT TLEN SEQ
/// QUAL, and the tags.
pub struct Record<'a> {
    pub fields: [&'a [u8]; 11],
    tags: &'a [u8],
    pub pos: usize,
    pub cigar: Cigar,
}

/// Read a line. `None` if it is not an alignment with all columns, or if
/// `is_wanted` refuses its CIGAR.
pub fn parse_record(line: &[u8], is_wanted: impl Fn(&[u8]) -> bool) -> Option<Record<'_>> {
    let mut fields: [&[u8]; 11] = [b""; 11];
    let mut begin = 0;
    let mut ends = memchr_iter(b'\t', line).chain([line.len()]);
    for (i, field) in fields.iter_mut().enumerate() {
        let end = ends.next()?;
        *field = &line[begin..end];
        begin = end + 1;
        if i == 5 && !is_wanted(field) {
            return None;
        }
    }
    let pos = std::str::from_utf8(fields[3]).ok()?.parse().ok()?;
    Some(Record { fields, tags: line.get(begin..).unwrap_or_default(), pos, cigar: parse_cigar(fields[5])? })
}

/// Write a record with a new alignment.
fn write_record(record: &Record, new: &ReadAlignment, out: &mut Vec<u8>) {
    for (i, field) in record.fields.iter().enumerate() {
        if i > 0 {
            out.push(b'\t');
        }
        match i {
            3 => write!(out, "{}", new.pos).unwrap(),
            5 => new.cigar.iter().for_each(|&(len, op)| write!(out, "{len}{}", op as char).unwrap()),
            _ => out.extend_from_slice(field),
        }
    }
    for tag in record.tags.split(|&b| b == b'\t').filter(|t| !t.is_empty()) {
        match tag.get(..5) {
            Some(b"NM:i:") => write!(out, "\tNM:i:{}", new.edit_distance).unwrap(),
            // these describe the old alignment base by base
            Some(b"MD:Z:" | b"cs:Z:" | b"cg:B:") => {}
            _ => {
                out.push(b'\t');
                out.extend_from_slice(tag);
            }
        }
    }
    out.push(b'\n');
}

fn copy_line(line: &[u8], out: &mut Vec<u8>) {
    if !line.is_empty() {
        out.extend_from_slice(line);
        out.push(b'\n');
    }
}

/// The sequence that reads are aligned to.
#[derive(Clone, Copy)]
pub struct Reference<'a> {
    pub seq: &'a [u8],
    /// Its RNAME, if the SAM file has reads of other references too.
    pub name: Option<&'a [u8]>,
}

impl<'a> Reference<'a> {
    /// Find the reference `name` in the header of a SAM file.
    ///
    /// Its name does not matter if the file has only one reference.
    pub fn new(seq: &'a [u8], name: &'a [u8], header: &[u8]) -> Result<Self, String> {
        let mut references = Vec::new();
        for line in header.split(|&b| b == b'\n').filter(|line| line.starts_with(b"@SQ\t")) {
            let line = line.strip_suffix(b"\r").unwrap_or(line);
            let value = |key: &[u8]| line.split(|&b| b == b'\t').find_map(|field| field.strip_prefix(key));
            references.push((value(b"SN:").unwrap_or_default(), value(b"LN:").unwrap_or_default()));
        }
        let text = |bytes| String::from_utf8_lossy(bytes).into_owned();
        let found = match references[..] {
            [] => return Ok(Reference { seq, name: None }),
            [only] => only,
            _ => *references.iter().find(|one| one.0 == name).ok_or_else(|| {
                format!("The SAM file has {} references, and none of them is {:?}", references.len(), text(name))
            })?,
        };
        if text(found.1).parse().is_ok_and(|size: usize| size != seq.len()) {
            let (name, size) = (text(found.0), text(found.1));
            return Err(format!("The reference {name:?} has {size} bases in the SAM file, but {} in the FASTA file", seq.len()));
        }
        Ok(Reference { seq, name: (references.len() > 1).then_some(name) })
    }

    /// Is this SAM line a read, aligned to the reference?
    pub fn has_read(&self, line: &[u8]) -> bool {
        let mut fields = line.splitn(4, |&b| b == b'\t').skip(1);
        let (Some(flag), Some(name)) = (fields.next(), fields.next()) else { return false };
        // some aligners write a position and a CIGAR for unmapped reads
        let is_unmapped = parse_flag(flag) & UNMAPPED != 0;
        !is_unmapped && self.name.is_none_or(|expected| expected == name)
    }
}

const UNMAPPED: u16 = 0x4;
pub const SECONDARY: u16 = 0x100;

pub fn parse_flag(text: &[u8]) -> u16 {
    std::str::from_utf8(text).ok().and_then(|text| text.parse().ok()).unwrap_or(0)
}

/// Read the header lines of a SAM stream.
pub fn read_header(input: &mut impl BufRead) -> io::Result<Vec<u8>> {
    let mut header = Vec::new();
    while input.fill_buf()?.first() == Some(&b'@') {
        input.read_until(b'\n', &mut header)?;
    }
    Ok(header)
}

/// Tell if the text after the header cannot be SAM, such as FASTA, FASTQ or a BAM file.
///
/// `text` is the begin of it, or empty if there are no reads.
pub fn is_other_format(text: &[u8]) -> bool {
    let line_end = memchr::memchr(b'\n', text);
    let line = &text[..line_end.unwrap_or(text.len())];
    let num_fields = line.split(|&b| b == b'\t').count();
    text.starts_with(b"\x1f\x8b") || text.starts_with(b">") || (line_end.is_some() && !line.is_empty() && num_fields < 11)
}

/// Rewrite one SAM line (without line end) into `out`.
fn align_line(line: &[u8], reference: Reference, steps: &[Params], out: &mut Vec<u8>, stats: &mut Stats) {
    if line.first().is_some_and(|&b| b != b'@') {
        stats.reads += 1;
        let has_gap = |cigar: &[u8]| memchr::memchr2(b'I', b'D', cigar).is_some();
        if let Some(record) = parse_record(line, has_gap).filter(|_| reference.has_read(line)) {
            stats.gapped += 1;
            if let Some(new) = align_read(reference.seq, record.pos, &record.cigar, record.fields[9], steps) {
                stats.changed += 1;
                return write_record(&record, &new, out);
            }
        }
    }
    copy_line(line, out);
}

/// Read an alignment for [`gaps`](crate::gaps), with `M` for `=` and `X`. `None` if the
/// read uses operations without meaning here or does not fit the reference.
fn parse_alignment<'a>(line: &'a [u8], reference: Reference) -> Option<Record<'a>> {
    if line.first() == Some(&b'@') || !reference.has_read(line) {
        return None;
    }
    let mut record = parse_record(line, |_| true)?;
    let mut cigar = Cigar::with_capacity(record.cigar.len());
    for &(len, op) in &record.cigar {
        match op {
            b'=' | b'X' => push_op(&mut cigar, len, b'M'),
            b'M' | b'I' | b'D' | b'S' | b'H' => push_op(&mut cigar, len, op),
            _ => return None,
        }
    }
    let is_inside = record.pos > 0 && record.pos - 1 + size(&cigar, in_ref) <= reference.seq.len();
    let fits = is_inside && size(&cigar, in_read) == record.fields[9].len();
    record.cigar = cigar;
    fits.then_some(record)
}

fn edit_distance(refseq: &[u8], start: usize, cigar: &[(usize, u8)], seq: &[u8]) -> usize {
    let (mut ref_idx, mut seq_idx, mut distance) = (start, 0, 0);
    for &(len, op) in cigar {
        match op {
            b'M' => {
                let pairs = refseq[ref_idx..ref_idx + len].iter().zip(&seq[seq_idx..seq_idx + len]);
                distance += pairs.filter(|(a, b)| !a.eq_ignore_ascii_case(b)).count();
                (ref_idx, seq_idx) = (ref_idx + len, seq_idx + len);
            }
            b'I' => (seq_idx, distance) = (seq_idx + len, distance + len),
            b'D' => (ref_idx, distance) = (ref_idx + len, distance + len),
            b'S' => seq_idx += len,
            _ => {}
        }
    }
    distance
}

/// Call `work` for pieces of the text in parallel, then `finish` in order.
fn for_each_piece<T: Send>(
    mut input: impl BufRead,
    work: impl Fn(&mut dyn Iterator<Item = &[u8]>, usize) -> T + Sync,
    mut finish: impl FnMut(T) -> io::Result<()>,
) -> io::Result<()> {
    let mut buffer = Vec::with_capacity(CHUNK_BYTES + (1 << 20));
    loop {
        buffer.clear();
        let read = (&mut input).take(CHUNK_BYTES as u64).read_to_end(&mut buffer)?;
        if read == 0 {
            return Ok(());
        }
        input.read_until(b'\n', &mut buffer)?;

        // split at line ends into pieces of similar size, a few per thread
        let piece = (buffer.len() / (rayon::current_num_threads() * 4)).max(1 << 16);
        let mut pieces = Vec::new();
        let mut begin = 0;
        while begin < buffer.len() {
            let probe = (begin + piece).min(buffer.len());
            let end = memchr::memchr(b'\n', &buffer[probe..]).map_or(buffer.len(), |i| probe + i + 1);
            pieces.push(&buffer[begin..end]);
            begin = end;
        }
        let results: Vec<T> = pieces
            .par_iter()
            .map(|text| {
                let mut begin = 0;
                let mut lines = memchr_iter(b'\n', text).chain([text.len()]).map(|end| {
                    let line = &text[begin..end];
                    begin = (end + 1).min(text.len());
                    line.strip_suffix(b"\r").unwrap_or(line)
                });
                work(&mut lines, text.len())
            })
            .collect();
        results.into_iter().try_for_each(&mut finish)?;
    }
}

/// Codon-align a SAM stream in parallel. Records keep their order. With
/// `compare_reads`, the reads are also compared, see [`align_sam_together`].
///
/// `convert` gets the new text in pieces, in parallel, and `finish` gets the results
/// in order.
pub fn align_sam<T: Send>(
    input: impl BufRead,
    reference: Reference,
    steps: &[Params],
    compare_reads: bool,
    convert: impl Fn(Vec<u8>) -> T + Sync,
    finish: impl FnMut(T) -> io::Result<()>,
) -> io::Result<Stats> {
    match compare_reads {
        true => align_sam_together(input, reference, steps, convert, finish),
        false => align_sam_one_by_one(input, reference, steps, convert, finish),
    }
}

fn align_sam_one_by_one<T: Send>(
    input: impl BufRead,
    reference: Reference,
    steps: &[Params],
    convert: impl Fn(Vec<u8>) -> T + Sync,
    mut finish: impl FnMut(T) -> io::Result<()>,
) -> io::Result<Stats> {
    let mut stats = Stats::default();
    for_each_piece(
        input,
        |lines, size| {
            let mut out = Vec::with_capacity(size + 1024);
            let mut stats = Stats::default();
            lines.for_each(|line| align_line(line, reference, steps, &mut out, &mut stats));
            (convert(out), stats)
        },
        |(result, part)| {
            stats.add(part);
            finish(result)
        },
    )?;
    Ok(stats)
}

/// Compressed temporary file with a SAM stream.
struct Spool(File);

impl Spool {
    /// Create the file from what `write` writes.
    fn new<T>(write: impl FnOnce(&mut FrameEncoder<&File>) -> io::Result<T>) -> io::Result<(Self, T)> {
        let file = tempfile::tempfile()?;
        let mut encoder = FrameEncoder::new(&file);
        let result = write(&mut encoder)?;
        encoder.finish().map_err(io::Error::other)?;
        Ok((Spool(file), result))
    }

    /// Read the file from the start. Only one reader can be in use.
    fn open(&self) -> io::Result<impl BufRead + '_> {
        (&self.0).rewind()?;
        Ok(BufReader::new(FrameDecoder::new(BufReader::new(&self.0))))
    }
}

/// Can a gap be one of the sample? It is in a range to align, and a gap of whole
/// codons is between two codons.
fn is_aligned(gap: &Gap, steps: &[Params]) -> bool {
    steps.iter().any(|step| {
        let offset = gap.0 as i64 + 1 - step.ref_start as i64;
        offset >= 0 && gap.0 as i64 <= step.ref_end as i64 && (gap.2 % 3 > 0 || offset % 3 == 0)
    })
}

/// Write a line into `out`, aligned to the haplotypes.
fn align_to_haplotypes(line: &[u8], reference: Reference, aligner: &Aligner, out: &mut Vec<u8>, stats: &mut Stats) {
    if let Some(record) = parse_alignment(line, reference) {
        let seq = record.fields[9];
        if let Some((start, cigar)) = aligner.align(record.pos - 1, &record.cigar, seq) {
            let edit_distance = edit_distance(reference.seq, start, &cigar, seq);
            stats.changed += 1;
            return write_record(&record, &ReadAlignment { pos: start + 1, cigar, edit_distance }, out);
        }
    }
    copy_line(line, out);
}

/// Codon-align each read like [`align_sam`] and count the gaps of the result.
fn align_and_count(
    input: impl BufRead,
    mut output: impl Write,
    reference: Reference,
    steps: &[Params],
) -> io::Result<(GapCounts, Stats)> {
    let mut counts = GapCounts::new(reference.seq.len());
    let mut stats = Stats::default();
    for_each_piece(
        input,
        |lines, size| {
            let mut out = Vec::with_capacity(size + 1024);
            let mut stats = Stats::default();
            lines.for_each(|line| align_line(line, reference, steps, &mut out, &mut stats));
            let mut counts = GapCounts::new(reference.seq.len());
            for record in out.split(|&b| b == b'\n').filter_map(|line| parse_alignment(line, reference)) {
                counts.add(record.pos - 1, &record.cigar);
            }
            (out, counts, stats)
        },
        |(text, part, part_stats)| {
            counts.merge(part);
            stats.add(part_stats);
            output.write_all(&text)
        },
    )?;
    Ok((counts, stats))
}

/// Codon-align each read like [`align_sam`], then align the reads to the haplotypes
/// that they have in common, see [`haplotypes`](crate::haplotypes). The reads wait in
/// a compressed temporary file, because all of them are needed first.
fn align_sam_together<T: Send>(
    input: impl BufRead,
    reference: Reference,
    steps: &[Params],
    convert: impl Fn(Vec<u8>) -> T + Sync,
    mut finish: impl FnMut(T) -> io::Result<()>,
) -> io::Result<Stats> {
    let (aligned, (counts, mut stats)) = Spool::new(|file| align_and_count(input, file, reference, steps))?;
    let mut common = counts.common();
    common.retain(|gap, _| is_aligned(gap, steps));
    let regions = regions(common, reference.seq.len());
    let mut groups = Groups::new(&regions);
    if !regions.is_empty() {
        for_each_piece(
            aligned.open()?,
            |lines, _| {
                let mut part = Groups::new(&regions);
                for record in lines.filter_map(|line| parse_alignment(line, reference)) {
                    part.add(record.pos - 1, &record.cigar, record.fields[9]);
                }
                part
            },
            |part| {
                groups.merge(part);
                Ok(())
            },
        )?;
    }
    let aligner = groups.aligner(reference.seq);
    for_each_piece(
        aligned.open()?,
        |lines, size| {
            let mut out = Vec::with_capacity(size + 1024);
            let mut stats = Stats::default();
            lines.for_each(|line| align_to_haplotypes(line, reference, &aligner, &mut out, &mut stats));
            (convert(out), stats)
        },
        |(result, part)| {
            stats.add(part);
            finish(result)
        },
    )?;
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn step(ref_end: i32) -> Params {
        Params {
            min_gap_distance: 30,
            window_size: 10,
            ins_scores: vec![],
            del_scores: vec![],
            ref_start: 1,
            ref_end,
            keep_frameshifts: false,
        }
    }

    const REF: &[u8] = b"ATGGCTTGGAAACATCCCGATTTC";

    fn sam(line: &str) -> (String, Stats) {
        let mut out = Vec::new();
        let stats = align_sam(line.as_bytes(), Reference { seq: REF, name: None }, &[step(24)], false, |text| text, |text| out.write_all(&text)).unwrap();
        (String::from_utf8(out).unwrap(), stats)
    }

    #[test]
    fn out_of_frame_deletion_moves_to_the_codon() {
        // AAA (10-12) is deleted but was reported one base early
        let read = b"ATGGCTTGGCATCCCGATTTC";
        let new = align_read(REF, 1, &[(8, b'M'), (3, b'D'), (13, b'M')], read, &[step(24)]).unwrap();
        assert_eq!(new, ReadAlignment { pos: 1, cigar: vec![(9, b'M'), (3, b'D'), (12, b'M')], edit_distance: 3 });
    }

    #[test]
    fn clips_and_tags_are_kept() {
        let line = "r\t0\tR\t1\t60\t2H2S8M3D13M1S\t*\t0\t0\tGGATGGCTTGGCATCCCGATTTCA\t*\tNM:i:9\tMD:Z:x\tRG:Z:a\n";
        let (out, stats) = sam(line);
        assert_eq!(out, "r\t0\tR\t1\t60\t2H2S9M3D12M1S\t*\t0\t0\tGGATGGCTTGGCATCCCGATTTCA\t*\tNM:i:3\tRG:Z:a\n");
        assert_eq!(stats, Stats { reads: 1, gapped: 1, changed: 1 });
    }

    #[test]
    fn other_lines_are_copied() {
        let text = "@SQ\tSN:R\tLN:24\nr\t0\tR\t1\t60\t9M\t*\t0\t0\tATGGCTTGG\t*\nu\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n\
                    n\t0\tR\t1\t60\t3M3N3I3M\t*\t0\t0\tATGGCTTGG\t*\nbad\t0\tR\t20\t60\t3M1D30M\t*\t0\t0\tAC\t*\nshort\t0\tR\t1\t1\t1I\n";
        assert_eq!(sam(text).0, text);
    }
}
