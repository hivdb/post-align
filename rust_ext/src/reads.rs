//! Codon alignment of short reads in SAM format.
//!
//! A read is expanded from its CIGAR to alignment columns, passed through the
//! same [`core::codon_align`] steps as a complete sequence, and written back
//! with a new CIGAR. Reads without an insertion or deletion are copied as is.
//! Optionally, the reads are compared with each other, see [`align_sam_and_ends`].

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, Write};
use std::sync::Arc;

use lz4_flex::frame::{FrameDecoder, FrameEncoder};
use memchr::memchr_iter;
use rayon::prelude::*;

use crate::core::{self, Na, Params};
use crate::ends::{Counts, Realigner, TemplateCounts};
use crate::scoring::{is_gap, GAP};
use crate::shared::{move_deletions, shared_deletions, Gap, GapCounts, SharedGaps};

const CHUNK_BYTES: usize = 32 << 20;

#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
pub struct Stats {
    pub reads: usize,
    /// Reads with an insertion or deletion.
    pub gapped: usize,
    /// Reads written with a different alignment. Counted twice if both the
    /// codon alignment and the realignment of the ends change it.
    pub changed: usize,
}

type Cigar = Vec<(usize, u8)>;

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

fn push_op(ops: &mut Cigar, len: usize, op: u8) {
    match ops.last_mut() {
        _ if len == 0 => {}
        Some((last_len, last_op)) if *last_op == op => *last_len += len,
        _ => ops.push((len, op)),
    }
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
struct Record<'a> {
    fields: [&'a [u8]; 11],
    tags: &'a [u8],
    pos: usize,
    cigar: Cigar,
}

/// Read a line. `None` if it is not an alignment with all columns, or if
/// `is_wanted` refuses its CIGAR.
fn parse_record(line: &[u8], is_wanted: impl Fn(&[u8]) -> bool) -> Option<Record<'_>> {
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

/// Rewrite one SAM line (without line end) into `out`.
fn align_line(line: &[u8], refseq: &[u8], steps: &[Params], out: &mut Vec<u8>, stats: &mut Stats) {
    if line.is_empty() {
        return;
    }
    if line[0] != b'@' {
        stats.reads += 1;
        let has_gap = |cigar: &[u8]| memchr::memchr2(b'I', b'D', cigar).is_some();
        if let Some(record) = parse_record(line, has_gap) {
            stats.gapped += 1;
            if let Some(new) = align_read(refseq, record.pos, &record.cigar, record.fields[9], steps) {
                stats.changed += 1;
                return write_record(&record, &new, out);
            }
        }
    }
    out.extend_from_slice(line);
    out.push(b'\n');
}

/// Read an alignment for [`ends`], with `M` for `=` and `X`. `None` if the
/// read uses operations without meaning here or does not fit the reference.
fn parse_for_ends<'a>(line: &'a [u8], refseq: &[u8]) -> Option<Record<'a>> {
    if line.first() == Some(&b'@') {
        return None;
    }
    let mut record = parse_record(line, |_| true)?;
    let mut cigar = Cigar::with_capacity(record.cigar.len());
    let (mut ref_len, mut seq_len) = (0, 0);
    for &(len, op) in &record.cigar {
        let op = if matches!(op, b'=' | b'X') { b'M' } else { op };
        match op {
            b'M' => (ref_len, seq_len) = (ref_len + len, seq_len + len),
            b'D' => ref_len += len,
            b'I' | b'S' => seq_len += len,
            b'H' => {}
            _ => return None,
        }
        push_op(&mut cigar, len, op);
    }
    record.cigar = cigar;
    let fits = record.pos > 0 && record.pos - 1 + ref_len <= refseq.len() && seq_len == record.fields[9].len();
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

/// Codon-align a SAM stream in parallel. Records keep their order.
pub fn align_sam(
    input: impl BufRead,
    mut output: impl Write,
    refseq: &[u8],
    steps: &[Params],
) -> io::Result<Stats> {
    let mut stats = Stats::default();
    for_each_piece(
        input,
        |lines, size| {
            let mut out = Vec::with_capacity(size + 1024);
            let mut stats = Stats::default();
            lines.for_each(|line| align_line(line, refseq, steps, &mut out, &mut stats));
            (out, stats)
        },
        |(text, part)| {
            stats.reads += part.reads;
            stats.gapped += part.gapped;
            stats.changed += part.changed;
            output.write_all(&text)
        },
    )?;
    output.flush()?;
    Ok(stats)
}

/// Realign the reads of a codon-aligned SAM file next to common insertions and
/// deletions, see [`ends`](crate::ends) and [`shared`](crate::shared). Reads the file up to three times. Returns the number of changed
/// reads.
pub fn realign_ends<R: BufRead>(
    open: impl Fn() -> io::Result<R>,
    mut output: impl Write,
    refseq: &[u8],
    steps: &[Params],
) -> io::Result<usize> {
    // without frameshifts, there are no deletions with an error
    let is_deletion = |gap: Gap| gap.1 == b'D' && gap.2 % 3 == 0 && steps.iter().any(|step| step.keep_frameshifts);
    let new_counts = || (Counts::new(refseq.len(), steps), GapCounts::new(refseq.len()));
    let (mut counts, mut gap_counts) = new_counts();
    for_each_piece(
        open()?,
        |lines, _| {
            let mut part = new_counts();
            for record in lines.filter_map(|line| parse_for_ends(line, refseq)) {
                part.0.add(record.pos - 1, &record.cigar, record.fields[9]);
                part.1.add(record.pos - 1, &record.cigar, is_deletion);
            }
            part
        },
        |part| {
            counts.merge(part.0);
            gap_counts.merge(part.1);
            Ok(())
        },
    )?;
    let insertions = counts.common_insertions();
    let deletions = shared_deletions(&gap_counts.shared());
    if insertions.is_empty() && deletions.is_empty() {
        io::copy(&mut open()?, &mut output)?;
        output.flush()?;
        return Ok(0);
    }

    let mut templates = TemplateCounts::new(&insertions);
    let template_input: Box<dyn BufRead> = if insertions.is_empty() { Box::new(io::empty()) } else { Box::new(open()?) };
    for_each_piece(
        template_input,
        |lines, _| {
            let mut part = TemplateCounts::new(&insertions);
            for record in lines.filter_map(|line| parse_for_ends(line, refseq)) {
                part.add(record.pos - 1, &record.cigar, record.fields[9]);
            }
            part
        },
        |part| {
            templates.merge(part);
            Ok(())
        },
    )?;
    let realigner = templates.realigner(refseq);

    let mut changed = 0;
    for_each_piece(
        open()?,
        |lines, size| {
            let mut out = Vec::with_capacity(size + 1024);
            let changed = lines.filter(|line| realign_line(line, refseq, &realigner, &deletions, &mut out)).count();
            (out, changed)
        },
        |(text, part)| {
            changed += part;
            output.write_all(&text)
        },
    )?;
    output.flush()?;
    Ok(changed)
}

/// Write a line into `out`. Returns if the read changes.
fn realign_line(
    line: &[u8],
    refseq: &[u8],
    realigner: &Realigner,
    deletions: &[(usize, usize)],
    out: &mut Vec<u8>,
) -> bool {
    if let Some(record) = parse_for_ends(line, refseq) {
        let (start, seq) = (record.pos - 1, record.fields[9]);
        let moved = move_deletions(start, &record.cigar, seq, refseq, deletions);
        let realigned = realigner.realign(start, moved.as_ref().unwrap_or(&record.cigar), seq);
        if let Some((start, cigar)) = realigned.or(moved.map(|cigar| (start, cigar))) {
            let edit_distance = edit_distance(refseq, start, &cigar, seq);
            write_record(&record, &ReadAlignment { pos: start + 1, cigar, edit_distance }, out);
            return true;
        }
    }
    if !line.is_empty() {
        out.extend_from_slice(line);
        out.push(b'\n');
    }
    false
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

/// Copy a SAM stream and find the gaps that most reads share.
fn find_shared_gaps(input: impl BufRead, mut output: impl Write, refseq: &[u8]) -> io::Result<SharedGaps> {
    let mut counts = GapCounts::new(refseq.len());
    for_each_piece(
        input,
        |lines, size| {
            let mut text = Vec::with_capacity(size + 1);
            let mut part = GapCounts::new(refseq.len());
            for line in lines {
                if let Some(record) = parse_for_ends(line, refseq) {
                    part.add(record.pos - 1, &record.cigar, |_| true);
                }
                text.extend_from_slice(line);
                text.push(b'\n');
            }
            (text, part)
        },
        |(text, part)| {
            counts.merge(part);
            output.write_all(&text)
        },
    )?;
    Ok(counts.shared())
}

/// [`align_sam`], then [`realign_ends`]. The reads wait in compressed temporary
/// files, because all of them are needed to find common gaps.
pub fn align_sam_and_ends(
    input: impl BufRead,
    output: impl Write,
    refseq: &[u8],
    steps: &[Params],
) -> io::Result<Stats> {
    let (spool, shared) = Spool::new(|file| find_shared_gaps(input, file, refseq))?;
    let shared = Arc::new(shared);
    let with_shared = |step: &Params| Params { shared_gaps: Some(shared.clone()), ..step.clone() };
    let steps: Vec<Params> = steps.iter().map(with_shared).collect();
    let (aligned, mut stats) = Spool::new(|file| align_sam(spool.open()?, file, refseq, &steps))?;
    drop(spool);
    stats.changed += realign_ends(|| aligned.open(), output, refseq, &steps)?;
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
            shared_gaps: None,
        }
    }

    const REF: &[u8] = b"ATGGCTTGGAAACATCCCGATTTC";

    fn sam(line: &str) -> (String, Stats) {
        let mut out = Vec::new();
        let stats = align_sam(line.as_bytes(), &mut out, REF, &[step(24)]).unwrap();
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
