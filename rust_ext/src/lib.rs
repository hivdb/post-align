//! postalign_rs: Rust core of post-align, exposed to Python with PyO3.

mod core;
mod ends;
mod position;
mod reads;
mod report;
mod scoring;
mod shared;

use std::fs::File;
use std::io::{BufReader, BufWriter};

use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::core::{Params, PlacementScore};
use crate::position::NAPositionList;

const REFGAP: i32 = 1;
const SEQGAP: i32 = 2;

/// Read one gap type of `{gap_type: {(napos, gaplen): score}}`.
fn placement_scores(scores: &Bound<'_, PyDict>, gap_type: i32) -> PyResult<Vec<PlacementScore>> {
    let Some(inner) = scores.get_item(gap_type)? else { return Ok(Vec::new()) };
    inner
        .downcast::<PyDict>()?
        .iter()
        .map(|(key, score)| {
            let (pos, size) = key.extract()?;
            Ok(PlacementScore { pos, size, score: score.extract()? })
        })
        .collect()
}

fn make_params(
    min_gap_distance: i64,
    window_size: i64,
    gap_placement_score: &Bound<'_, PyDict>,
    ref_start: i32,
    ref_end: i32,
) -> PyResult<Params> {
    Ok(Params {
        min_gap_distance,
        window_size: window_size.max(0) as usize,
        ins_scores: placement_scores(gap_placement_score, REFGAP)?,
        del_scores: placement_scores(gap_placement_score, SEQGAP)?,
        ref_start,
        ref_end,
        keep_frameshifts: false,
        shared_gaps: None,
    })
}

/// Codon-align one sequence pair.
///
/// Returns `None` if nothing changes, otherwise the complete new pair.
#[pyfunction]
fn codon_align(
    refnas: &NAPositionList,
    seqnas: &NAPositionList,
    min_gap_distance: i64,
    window_size: i64,
    gap_placement_score: &Bound<'_, PyDict>,
    ref_start: i32,
    ref_end: i32,
) -> PyResult<Option<(NAPositionList, NAPositionList)>> {
    let params = make_params(min_gap_distance, window_size, gap_placement_score, ref_start, ref_end)?;
    let result = core::codon_align(&refnas.nas, &seqnas.nas, &params);
    Ok(result.map(|new| {
        let splice = |old: &NAPositionList, middle: &[core::Na]| NAPositionList {
            nas: [&old.nas[..new.start], middle, &old.nas[new.end..]].concat(),
        };
        (splice(refnas, &new.refnas), splice(seqnas, &new.seqnas))
    }))
}

/// Write the `GeneReports` value of one `save-json` record as indented JSON.
///
/// `genes` are `(name as JSON string, [(first, last) position])` tuples.
#[pyfunction]
fn gene_reports_json(
    refnas: &NAPositionList,
    seqnas: &NAPositionList,
    genes: Vec<report::Gene>,
    trim_flag: i32,
) -> String {
    report::gene_reports(&refnas.nas, &seqnas.nas, &genes, trim_flag)
}

/// Open a duplicate of a file descriptor, so that closing it leaves the
/// caller's file open.
#[cfg(unix)]
fn open_duplicate(_py: Python<'_>, fd: i32) -> PyResult<File> {
    use std::os::fd::BorrowedFd;
    if fd < 0 {
        return Err(pyo3::exceptions::PyValueError::new_err("invalid file descriptor"));
    }
    Ok(unsafe { BorrowedFd::borrow_raw(fd) }.try_clone_to_owned()?.into())
}

/// Windows has handles; Python knows the one behind a file descriptor.
#[cfg(windows)]
fn open_duplicate(py: Python<'_>, fd: i32) -> PyResult<File> {
    use std::os::windows::io::{BorrowedHandle, RawHandle};
    let handle: isize = py.import("msvcrt")?.call_method1("get_osfhandle", (fd,))?.extract()?;
    Ok(unsafe { BorrowedHandle::borrow_raw(handle as RawHandle) }.try_clone_to_owned()?.into())
}

/// Codon-align a SAM stream between two open file descriptors.
///
/// `steps` are `(min_gap_distance, window_size, gap_placement_score, ref_start,
/// ref_end)` tuples, applied in order. Uses all cores if `threads` is 0.
/// `keep_frameshifts` leaves gaps that are not whole codons in place.
/// `realign_ends` compares each read with the others, see `ends.rs` and `shared.rs`.
/// Returns the numbers of reads, reads with gaps, and changed reads.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn codon_align_sam(
    py: Python<'_>,
    input_fd: i32,
    output_fd: i32,
    refseq: &[u8],
    steps: Vec<(i64, i64, Bound<'_, PyDict>, i32, i32)>,
    threads: usize,
    keep_frameshifts: bool,
    realign_ends: bool,
) -> PyResult<(usize, usize, usize)> {
    let steps = steps
        .iter()
        .map(|(distance, window, scores, start, end)| {
            let params = make_params(*distance, *window, scores, *start, *end)?;
            Ok(Params { keep_frameshifts, ..params })
        })
        .collect::<PyResult<Vec<_>>>()?;
    let input = BufReader::new(open_duplicate(py, input_fd)?);
    let output = BufWriter::new(open_duplicate(py, output_fd)?);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))?;
    let stats = py.allow_threads(|| {
        pool.install(|| match realign_ends {
            true => reads::align_sam_and_ends(input, output, refseq, &steps),
            false => reads::align_sam(input, output, refseq, &steps),
        })
    })?;
    Ok((stats.reads, stats.gapped, stats.changed))
}

#[pymodule]
fn postalign_rs(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<position::NAPosition>()?;
    m.add_class::<NAPositionList>()?;
    m.add_class::<position::NAPositionListIter>()?;
    m.add_class::<position::AAPosition>()?;
    m.add_function(wrap_pyfunction!(position::enumerate_seq_pos, m)?)?;
    m.add_function(wrap_pyfunction!(codon_align, m)?)?;
    m.add_function(wrap_pyfunction!(codon_align_sam, m)?)?;
    m.add_function(wrap_pyfunction!(gene_reports_json, m)?)?;
    Ok(())
}
