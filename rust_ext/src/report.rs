//! Gene reports of `save-json`, written directly as indented JSON.

use std::fmt::Write;

use crate::core::Na;
use crate::scoring::{amino_acids, is_gap};

/// Indentation level of the `GeneReports` value in the output file.
const BASE_DEPTH: usize = 2;

/// `(gene name as JSON string, [(first, last) reference position])`
pub type Gene = (String, Vec<(i32, i32)>);

/// Minimal writer for `json.dumps(..., indent=2)` style output.
struct Json {
    out: String,
    depth: usize,
    is_empty: bool,
}

impl Json {
    fn separator(&mut self) {
        if !self.is_empty {
            self.out.push(',');
        }
        self.newline();
        self.is_empty = false;
    }

    fn newline(&mut self) {
        self.out.push('\n');
        self.out.extend(std::iter::repeat_n("  ", self.depth));
    }

    fn open(&mut self, bracket: char) {
        self.out.push(bracket);
        self.depth += 1;
        self.is_empty = true;
    }

    fn close(&mut self, bracket: char) {
        self.depth -= 1;
        if !self.is_empty {
            self.newline();
        }
        self.out.push(bracket);
        self.is_empty = false;
    }

    fn key(&mut self, name: &str) {
        self.separator();
        write!(self.out, "\"{name}\": ").unwrap();
    }

    fn field(&mut self, name: &str, value: impl std::fmt::Display) {
        self.key(name);
        write!(self.out, "{value}").unwrap();
    }

    fn string(&mut self, name: &str, value: impl Iterator<Item = u8>) {
        self.key(name);
        self.out.push('"');
        self.out.extend(value.map(char::from));
        self.out.push('"');
    }
}

struct Codon<'a> {
    position: usize,
    refnas: &'a [Na],
    seqnas: &'a [Na],
    /// Number of nucleotides in the sequence codon.
    size: usize,
}

impl Codon<'_> {
    /// Nucleotides inserted out of frame.
    fn extra(&self) -> usize {
        if self.size < 3 { 0 } else { self.size % 3 }
    }

    /// Nucleotides missing from an incomplete codon.
    fn missing(&self) -> usize {
        if (1..3).contains(&self.size) { 3 - self.size } else { 0 }
    }

    fn is_insertion(&self) -> bool {
        self.refnas.len() > 5
    }

    fn amino_acids(nas: &[Na]) -> Vec<u8> {
        amino_acids(&[nas[0].notation, nas[1].notation, nas[2].notation])
    }
}

fn notations(nas: &[Na]) -> impl Iterator<Item = u8> + '_ {
    nas.iter().map(|na| na.notation)
}

/// Columns covering reference positions `start..=end`, without boundary gaps.
fn gene_columns(refnas: &[Na], start: i32, end: i32) -> std::ops::Range<usize> {
    let first = refnas.iter().position(|na| na.pos > 0 && na.pos >= start);
    let last = refnas.iter().rposition(|na| na.pos > 0 && na.pos <= end);
    match (first, last) {
        (Some(first), Some(last)) if first <= last => first..last + 1,
        _ => 0..0,
    }
}

/// Split the gene into codons; `position` counts from 1 over all its ranges.
fn gene_codons<'a>(refnas: &'a [Na], seqnas: &'a [Na], ranges: &[(i32, i32)]) -> Vec<Codon<'a>> {
    let mut codons = Vec::new();
    for &(start, end) in ranges {
        let columns = gene_columns(refnas, start, end);
        let mut starts: Vec<usize> =
            columns.clone().filter(|&i| !is_gap(refnas[i].notation)).step_by(3).collect();
        starts.push(columns.end);
        for bounds in starts.windows(2) {
            let seqnas = &seqnas[bounds[0]..bounds[1]];
            codons.push(Codon {
                position: codons.len() + 1,
                refnas: &refnas[bounds[0]..bounds[1]],
                seqnas,
                size: seqnas.iter().filter(|na| !is_gap(na.notation)).count(),
            });
        }
    }
    // codons deleted at both ends are not covered by the sequence
    codons.truncate(codons.iter().rposition(|c| c.size > 0).map_or(0, |i| i + 1));
    codons.drain(..codons.iter().position(|c| c.size > 0).unwrap_or(0));
    codons
}

/// Write the reports of all genes. Codons with `trim_flag` are left out.
pub fn gene_reports(refnas: &[Na], seqnas: &[Na], genes: &[Gene], trim_flag: i32) -> String {
    // in an MSA, both have a gap where another sequence has an insertion
    let columns = refnas.iter().zip(seqnas).filter(|(r, s)| !is_gap(r.notation) || !is_gap(s.notation));
    let (refnas, seqnas): (Vec<Na>, Vec<Na>) = columns.map(|(r, s)| (*r, *s)).unzip();
    let mut json = Json { out: String::with_capacity(1 << 16), depth: BASE_DEPTH, is_empty: true };
    json.open('[');
    for (name, ranges) in genes {
        let mut codons = gene_codons(&refnas, &seqnas, ranges);
        codons.retain(|c| c.refnas.len() > 2 && c.seqnas[..3].iter().all(|na| na.flag & trim_flag == 0));

        json.separator();
        json.open('{');
        json.field("Gene", name);
        json.key("Report");
        json.open('{');
        if let (Some(first), Some(last)) = (codons.first(), codons.last()) {
            json.field("FirstAA", first.position);
            json.field("LastAA", last.position);
            write_aligned_sites(&mut json, &codons);
            write_mutations(&mut json, &codons);
            write_frameshifts(&mut json, &codons);
        }
        json.close('}');
        json.field("Error", if codons.is_empty() { "\"Sequence is not aligned\"" } else { "\"\"" });
        json.close('}');
    }
    json.close(']');
    json.out
}

fn write_aligned_sites(json: &mut Json, codons: &[Codon]) {
    json.key("AlignedSites");
    json.open('[');
    for codon in codons {
        json.separator();
        json.open('{');
        json.field("PosAA", codon.position);
        json.key("PosNAs");
        json.open('[');
        for na in codon.seqnas {
            json.separator();
            if na.pos > -1 {
                write!(json.out, "{}", na.pos).unwrap();
            } else {
                json.out.push_str("null");
            }
        }
        json.close(']');
        json.field("LengthNA", codon.size);
        json.close('}');
    }
    json.close(']');
}

fn write_mutations(json: &mut Json, codons: &[Codon]) {
    json.key("Mutations");
    json.open('[');
    for codon in codons {
        let (ref_aas, seq_aas) = (Codon::amino_acids(codon.refnas), Codon::amino_acids(codon.seqnas));
        if ref_aas == seq_aas && !codon.is_insertion() {
            continue;
        }
        let end = (codon.seqnas.len() - codon.extra()).max(3);
        json.separator();
        json.open('{');
        json.field("Position", codon.position);
        json.string("RefCodonText", notations(&codon.refnas[..3]));
        json.string("CodonText", notations(&codon.seqnas[..3]));
        json.string("RefAminoAcidText", ref_aas.into_iter());
        json.string("AminoAcidText", seq_aas.into_iter());
        json.string("InsertedCodonsText", notations(&codon.seqnas[3..end]));
        json.field("IsInsertion", codon.is_insertion());
        json.field("IsDeletion", notations(&codon.seqnas[..3]).all(|b| b == b'-'));
        json.close('}');
    }
    json.close(']');
}

fn write_frameshifts(json: &mut Json, codons: &[Codon]) {
    json.key("FrameShifts");
    json.open('[');
    for codon in codons {
        let (extra, missing) = (codon.extra(), codon.missing());
        if extra + missing == 0 {
            continue;
        }
        json.separator();
        json.open('{');
        json.field("Position", codon.position);
        json.field("GapLength", extra + missing);
        if extra > 0 {
            json.string("NucleicAcidsText", notations(&codon.seqnas[codon.seqnas.len() - extra..]));
        }
        json.field("IsInsertion", extra > 0);
        json.close('}');
    }
    json.close(']');
}
