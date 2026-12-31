//! Rust-backed NAPosition and AAPosition types exposed to Python via PyO3.

use std::borrow::Cow;
use std::collections::HashSet;

use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyList, PySlice};

use crate::core::Na;
use crate::scoring::{is_gap as is_gap_byte, GAP as GAP_DASH};

const GAP: Na = Na { notation: GAP_DASH, pos: -1, flag: 0 };

/// Clone helper for `Option<Py<PyAny>>`.  `Py::clone_ref` requires
/// the GIL token, so we grab it ourselves.
#[inline]
fn clone_opt_pyobj(opt: &Option<Py<PyAny>>) -> Option<Py<PyAny>> {
    opt.as_ref().map(|o| Python::attach(|py| o.clone_ref(py)))
}

// ---------------------------------------------------------------------------
// NAPosition
// ---------------------------------------------------------------------------

/// One nucleotide or gap.
///
/// The static methods work on lists of them; `NAPositionList` is faster.
#[pyclass(module = "postalign_rs")]
#[derive(Debug)]
pub struct NAPosition {
    /// Letter, as its ASCII code.
    #[pyo3(get, set)]
    pub notation: i32,
    /// Position in the sequence from 1, or -1 for a gap.
    #[pyo3(get, set)]
    pub pos: i32,
    /// Bits of `PositionFlag`.
    // NOTE: we do NOT use `#[pyo3(set)]` on `flag` because PyO3
    // would generate `set_flag` which clashes with our static method
    // of the same name.  We implement the setter manually instead.
    #[pyo3(get)]
    pub flag: i32,
    /// Whether it is `-` or `.`.
    #[pyo3(get)]
    pub is_gap: bool,
    /// Anything that belongs to it, or `None`.
    #[pyo3(get, set)]
    pub payload: Option<Py<PyAny>>,
}

impl Clone for NAPosition {
    fn clone(&self) -> Self {
        NAPosition {
            notation: self.notation,
            pos: self.pos,
            flag: self.flag,
            is_gap: self.is_gap,
            payload: clone_opt_pyobj(&self.payload),
        }
    }
}

#[pymethods]
impl NAPosition {
    #[new]
    #[pyo3(signature = (notation, pos, flag, payload=None))]
    fn new(notation: i32, pos: i32, flag: i32, payload: Option<Py<PyAny>>) -> Self {
        NAPosition {
            notation,
            pos,
            flag,
            is_gap: is_gap_byte(notation as u8),
            payload,
        }
    }

    /// Manual setter for `flag` so that `obj.flag = x` works from
    /// Python without colliding with the `set_flag` static method.
    #[setter(flag)]
    fn _set_flag(&mut self, value: i32) {
        self.flag = value;
    }

    fn __str__(&self) -> String {
        String::from(self.notation as u8 as char)
    }

    fn __bytes__<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, &[self.notation as u8])
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        match &self.payload {
            None => Ok(format!(
                "NAPosition({:?}, {:?}, {:?}, None)",
                self.notation, self.pos, self.flag
            )),
            Some(obj) => {
                let repr_str = obj.bind(py).repr()?.to_string();
                Ok(format!(
                    "NAPosition({:?}, {:?}, {:?}, {})",
                    self.notation, self.pos, self.flag, repr_str
                ))
            }
        }
    }

    fn __copy__(&self) -> Self {
        self.clone()
    }

    fn __deepcopy__(&self, memo: &Bound<'_, PyAny>) -> PyResult<Self> {
        let mut copied = self.clone();
        if let Some(payload) = &self.payload {
            let py = memo.py();
            let deepcopy = py.import("copy")?.getattr("deepcopy")?;
            copied.payload = Some(deepcopy.call1((payload, memo))?.unbind());
        }
        Ok(copied)
    }

    // -- Class methods -------------------------------------------------------

    /// Create a list of gap NAPositions.
    #[classmethod]
    #[pyo3(signature = (gaplen,))]
    fn init_gaps(_cls: &Bound<'_, pyo3::types::PyType>, gaplen: usize) -> Vec<NAPosition> {
        (0..gaplen)
            .map(|_| NAPosition {
                notation: GAP_DASH as i32,
                pos: -1,
                flag: 0, // PositionFlag.NONE
                is_gap: true,
                payload: None,
            })
            .collect()
    }

    /// Create NAPosition list from a byte sequence.
    #[classmethod]
    #[pyo3(signature = (seq_text, seq_payload=None))]
    fn init_from_bytes(
        _cls: &Bound<'_, pyo3::types::PyType>,
        seq_text: Cow<'_, [u8]>,
        seq_payload: Option<Vec<Py<PyAny>>>,
    ) -> Vec<NAPosition> {
        let upper: Vec<u8> = seq_text.iter().map(|b| b.to_ascii_uppercase()).collect();
        let payloads = seq_payload.unwrap_or_default();
        let mut offset: i32 = 1;
        upper
            .iter()
            .enumerate()
            .map(|(i, &b)| {
                let is_g = is_gap_byte(b);
                let pos = if is_g {
                    -1
                } else {
                    let p = offset;
                    offset += 1;
                    p
                };
                NAPosition {
                    notation: b as i32,
                    pos,
                    flag: 0,
                    is_gap: is_g,
                    payload: payloads.get(i).map(|o| {
                        Python::attach(|py| o.clone_ref(py))
                    }),
                }
            })
            .collect()
    }

    // -- Static methods operating on lists -----------------------------------
    //
    // All methods accept `&Bound<'_, PyList>` and borrow each element
    // lazily via `downcast::<NAPosition>()?.borrow()`.  This avoids the
    // O(n) upfront extraction cost of `Vec<PyRef<'_, NAPosition>>`
    // and enables truly early-return behaviour for methods like
    // `min_pos` / `max_pos`.

    /// Return the first positive position, or -1.
    #[staticmethod]
    fn min_pos(nas: &Bound<'_, PyList>) -> PyResult<i32> {
        for i in 0..nas.len() {
            let na = nas.get_item(i)?.cast_into::<NAPosition>()?;
            let r = na.borrow();
            if r.pos > 0 {
                return Ok(r.pos);
            }
        }
        Ok(-1)
    }

    /// Return the last positive position, or -1.
    #[staticmethod]
    fn max_pos(nas: &Bound<'_, PyList>) -> PyResult<i32> {
        let len = nas.len();
        for i in (0..len).rev() {
            let na = nas.get_item(i)?.cast_into::<NAPosition>()?;
            let r = na.borrow();
            if r.pos > 0 {
                return Ok(r.pos);
            }
        }
        Ok(-1)
    }

    /// Index of first non-gap element in [start..stop), or -1.
    #[staticmethod]
    #[pyo3(signature = (nas, start=-1, stop=-1))]
    fn min_nongap_index(
        nas: &Bound<'_, PyList>,
        start: i32,
        stop: i32,
    ) -> PyResult<i32> {
        let len = nas.len() as i32;
        for idx in 0..len {
            if start > -1 && idx < start {
                continue;
            }
            if stop > -1 && idx >= stop {
                break;
            }
            let na = nas.get_item(idx as usize)?.cast_into::<NAPosition>()?;
            if na.borrow().pos > 0 {
                return Ok(idx);
            }
        }
        Ok(-1)
    }

    /// Index of last non-gap element in [start..stop), or -1.
    #[staticmethod]
    #[pyo3(signature = (nas, start=-1, stop=-1))]
    fn max_nongap_index(
        nas: &Bound<'_, PyList>,
        start: i32,
        stop: i32,
    ) -> PyResult<i32> {
        let length = nas.len() as i32;
        for revidx in 0..length {
            let idx = length - 1 - revidx;
            if start > -1 && idx < start {
                break;
            }
            if stop > -1 && idx >= stop {
                continue;
            }
            let na = nas.get_item(idx as usize)?.cast_into::<NAPosition>()?;
            if na.borrow().pos > 0 {
                return Ok(idx);
            }
        }
        Ok(-1)
    }

    /// Set flag (bitwise OR) on every element.
    #[staticmethod]
    #[pyo3(name = "set_flag")]
    fn set_flag_static(nas: &Bound<'_, PyList>, flag: i32) -> PyResult<()> {
        for i in 0..nas.len() {
            let item = nas.get_item(i)?;
            let mut na = item.cast::<NAPosition>()?.borrow_mut();
            na.flag |= flag;
        }
        Ok(())
    }

    /// True if any element has the given flag bits set.
    #[staticmethod]
    fn any_has_flag(nas: &Bound<'_, PyList>, flag: i32) -> PyResult<bool> {
        for i in 0..nas.len() {
            let na = nas.get_item(i)?.cast_into::<NAPosition>()?;
            if (na.borrow().flag & flag) != 0 {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// True if all elements have the given flag bits set.
    #[staticmethod]
    fn all_have_flag(nas: &Bound<'_, PyList>, flag: i32) -> PyResult<bool> {
        for i in 0..nas.len() {
            let na = nas.get_item(i)?.cast_into::<NAPosition>()?;
            if (na.borrow().flag & flag) == 0 {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Number of gap elements.
    #[staticmethod]
    fn count_gaps(nas: &Bound<'_, PyList>) -> PyResult<usize> {
        let mut count = 0;
        for i in 0..nas.len() {
            let na = nas.get_item(i)?.cast_into::<NAPosition>()?;
            if na.borrow().is_gap {
                count += 1;
            }
        }
        Ok(count)
    }

    /// Number of non-gap elements.
    #[staticmethod]
    fn count_nongaps(nas: &Bound<'_, PyList>) -> PyResult<usize> {
        let mut count = 0;
        for i in 0..nas.len() {
            let na = nas.get_item(i)?.cast_into::<NAPosition>()?;
            if !na.borrow().is_gap {
                count += 1;
            }
        }
        Ok(count)
    }

    /// True if any element is a gap.
    #[staticmethod]
    fn any_has_gap(nas: &Bound<'_, PyList>) -> PyResult<bool> {
        for i in 0..nas.len() {
            let na = nas.get_item(i)?.cast_into::<NAPosition>()?;
            if na.borrow().is_gap {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// True if all elements are gaps.
    #[staticmethod]
    fn all_have_gap(nas: &Bound<'_, PyList>) -> PyResult<bool> {
        for i in 0..nas.len() {
            let na = nas.get_item(i)?.cast_into::<NAPosition>()?;
            if !na.borrow().is_gap {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Return only non-gap elements (as references to existing objects).
    #[staticmethod]
    fn remove_gaps<'py>(nas: &Bound<'py, PyList>) -> PyResult<Bound<'py, PyList>> {
        let py = nas.py();
        let len = nas.len();
        let result = PyList::empty(py);
        for i in 0..len {
            let item = nas.get_item(i)?;
            let na: &Bound<'_, NAPosition> = item.cast()?;
            if !na.borrow().is_gap {
                result.append(&item)?;
            }
        }
        Ok(result)
    }

    /// Concatenate notations into bytes.
    #[staticmethod]
    fn as_bytes<'py>(
        py: Python<'py>,
        nas: &Bound<'py, PyList>,
    ) -> PyResult<Bound<'py, PyBytes>> {
        let mut v: Vec<u8> = Vec::with_capacity(nas.len());
        for i in 0..nas.len() {
            let na = nas.get_item(i)?.cast_into::<NAPosition>()?;
            v.push(na.borrow().notation as u8);
        }
        Ok(PyBytes::new(py, &v))
    }

    /// Concatenate notations into a string.
    #[classmethod]
    fn as_str(
        _cls: &Bound<'_, pyo3::types::PyType>,
        nas: &Bound<'_, PyList>,
    ) -> PyResult<String> {
        let mut s = String::with_capacity(nas.len());
        for i in 0..nas.len() {
            let na = nas.get_item(i)?.cast_into::<NAPosition>()?;
            s.push(na.borrow().notation as u8 as char);
        }
        Ok(s)
    }

    /// Map position range to index range.
    #[staticmethod]
    #[pyo3(signature = (nas, pos_start, pos_end, include_boundary_gaps=false))]
    fn posrange2indexrange(
        nas: &Bound<'_, PyList>,
        pos_start: i32,
        pos_end: i32,
        include_boundary_gaps: bool,
    ) -> PyResult<(usize, usize)> {
        let len = nas.len();
        let max_p = Self::_max_pos_list(nas)?;
        let min_p = Self::_min_pos_list(nas)?;
        if max_p < 0 || min_p < 0 {
            return Ok((0, 0));
        }

        let mut idx_start: i32;
        let mut idx_end: i32;

        if pos_start > max_p {
            let v = Self::_pos2index_list(nas, max_p, false)?;
            idx_start = v;
            idx_end = v;
        } else if pos_end < min_p {
            let v = Self::_pos2index_list(nas, min_p, true)?;
            idx_start = v;
            idx_end = v;
        } else {
            let ps = if min_p > pos_start { min_p } else { pos_start };
            let pe = if max_p < pos_end { max_p } else { pos_end };

            idx_start = -1;
            for pos in ps..=pe {
                idx_start = Self::_pos2index_list(nas, pos, true)?;
                if idx_start > -1 {
                    break;
                }
            }

            idx_end = -1;
            for pos in (ps..=pe).rev() {
                let v = Self::_pos2index_list(nas, pos, false)?;
                if v > -1 {
                    idx_end = v + 1;
                    break;
                }
            }
        }

        if include_boundary_gaps {
            let len_i32 = len as i32;
            let mut is = idx_start;
            let mut ie = idx_end;
            while is > 0 {
                let na = nas.get_item((is - 1) as usize)?
                    .cast_into::<NAPosition>()?;
                if !na.borrow().is_gap {
                    break;
                }
                is -= 1;
            }
            while ie < len_i32 {
                let na = nas.get_item(ie as usize)?
                    .cast_into::<NAPosition>()?;
                if !na.borrow().is_gap {
                    break;
                }
                ie += 1;
            }
            Ok((is as usize, ie as usize))
        } else {
            Ok((idx_start as usize, idx_end as usize))
        }
    }
}

// Private helpers (not exposed to Python).
impl NAPosition {
    fn _min_pos_list(nas: &Bound<'_, PyList>) -> PyResult<i32> {
        for i in 0..nas.len() {
            let na = nas.get_item(i)?.cast_into::<NAPosition>()?;
            let r = na.borrow();
            if r.pos > 0 {
                return Ok(r.pos);
            }
        }
        Ok(-1)
    }

    fn _max_pos_list(nas: &Bound<'_, PyList>) -> PyResult<i32> {
        let len = nas.len();
        for i in (0..len).rev() {
            let na = nas.get_item(i)?.cast_into::<NAPosition>()?;
            let r = na.borrow();
            if r.pos > 0 {
                return Ok(r.pos);
            }
        }
        Ok(-1)
    }

    /// Find index of element with given pos.  `first=true` → first match,
    /// `first=false` → last match.
    fn _pos2index_list(nas: &Bound<'_, PyList>, pos: i32, first: bool) -> PyResult<i32> {
        let len = nas.len();
        if first {
            for i in 0..len {
                let na = nas.get_item(i)?.cast_into::<NAPosition>()?;
                if na.borrow().pos == pos {
                    return Ok(i as i32);
                }
            }
        } else {
            for i in (0..len).rev() {
                let na = nas.get_item(i)?.cast_into::<NAPosition>()?;
                if na.borrow().pos == pos {
                    return Ok(i as i32);
                }
            }
        }
        Ok(-1)
    }
}

// ---------------------------------------------------------------------------
// NAPositionList
// ---------------------------------------------------------------------------

impl From<Na> for NAPosition {
    fn from(na: Na) -> Self {
        NAPosition {
            notation: na.notation as i32,
            pos: na.pos,
            flag: na.flag,
            is_gap: is_gap_byte(na.notation),
            payload: None,
        }
    }
}

/// Iterator over `NAPositionList`, yielding `NAPosition` objects.
#[pyclass(module = "postalign_rs")]
pub struct NAPositionListIter {
    list: Py<NAPositionList>,
    index: usize,
}

#[pymethods]
impl NAPositionListIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&mut self, py: Python<'_>) -> Option<NAPosition> {
        let na = self.list.borrow(py).nas.get(self.index).copied()?;
        self.index += 1;
        Some(na.into())
    }
}

/// Sequence of nucleotide positions stored in one Rust vector.
#[pyclass(module = "postalign_rs")]
#[derive(Clone, Debug, Default)]
pub struct NAPositionList {
    pub nas: Vec<Na>,
}

#[pymethods]
impl NAPositionList {
    #[new]
    fn new() -> Self {
        Self::default()
    }

    fn __len__(&self) -> usize {
        self.nas.len()
    }

    fn __bool__(&self) -> bool {
        !self.nas.is_empty()
    }

    fn __repr__(&self) -> String {
        let (len, s) = (self.nas.len(), self.as_str());
        if len <= 10 {
            format!("NAPositionList({len}, '{s}')")
        } else {
            let chars: Vec<char> = s.chars().collect();
            let (prefix, suffix): (String, String) =
                (chars[..5].iter().collect(), chars[len - 5..].iter().collect());
            format!("NAPositionList({len}, '{prefix}...{suffix}')")
        }
    }

    fn __getitem__(&self, py: Python<'_>, index: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        if let Ok(slice) = index.cast::<PySlice>() {
            let range = slice.indices(self.nas.len() as isize)?;
            let nas = if range.step == 1 {
                let start = range.start as usize;
                self.nas[start..(range.stop as usize).max(start)].to_vec()
            } else {
                (0..range.slicelength as isize)
                    .map(|i| self.nas[(range.start + i * range.step) as usize])
                    .collect()
            };
            return Ok(NAPositionList { nas }.into_pyobject(py)?.into_any().unbind());
        }
        let Ok(idx) = index.extract::<isize>() else {
            return Err(pyo3::exceptions::PyTypeError::new_err("indices must be integers or slices"));
        };
        let idx = if idx < 0 { idx + self.nas.len() as isize } else { idx };
        match usize::try_from(idx).ok().and_then(|i| self.nas.get(i)) {
            Some(&na) => Ok(NAPosition::from(na).into_pyobject(py)?.into_any().unbind()),
            None => Err(pyo3::exceptions::PyIndexError::new_err("index out of range")),
        }
    }

    fn __iter__(slf: Py<Self>) -> NAPositionListIter {
        NAPositionListIter { list: slf, index: 0 }
    }

    fn __add__(&self, other: &NAPositionList) -> NAPositionList {
        NAPositionList { nas: [&self.nas[..], &other.nas].concat() }
    }

    // -- Constructors --------------------------------------------------------

    /// Create from a byte sequence.
    #[classmethod]
    fn from_bytes(_cls: &Bound<'_, pyo3::types::PyType>, seq_text: Cow<'_, [u8]>) -> NAPositionList {
        let mut pos = 0;
        let nas = seq_text
            .iter()
            .map(|b| {
                let notation = b.to_ascii_uppercase();
                if is_gap_byte(notation) {
                    Na { notation, ..GAP }
                } else {
                    pos += 1;
                    Na { notation, pos, flag: 0 }
                }
            })
            .collect();
        NAPositionList { nas }
    }

    /// Create from flat arrays.
    #[classmethod]
    fn from_arrays(
        _cls: &Bound<'_, pyo3::types::PyType>,
        notations: Vec<u8>,
        positions: Vec<i32>,
        flags: Vec<i32>,
    ) -> PyResult<NAPositionList> {
        if positions.len() != notations.len() || flags.len() != notations.len() {
            return Err(pyo3::exceptions::PyValueError::new_err(
                "notations, positions, and flags must have equal length",
            ));
        }
        let nas = notations
            .into_iter()
            .zip(positions)
            .zip(flags)
            .map(|((notation, pos), flag)| Na { notation, pos, flag })
            .collect();
        Ok(NAPositionList { nas })
    }

    /// Create a list of gap positions.
    #[classmethod]
    fn init_gaps(_cls: &Bound<'_, pyo3::types::PyType>, gaplen: usize) -> NAPositionList {
        NAPositionList { nas: vec![GAP; gaplen] }
    }

    /// Convert from list[NAPosition] to NAPositionList.
    #[classmethod]
    fn from_list(_cls: &Bound<'_, pyo3::types::PyType>, nas: &Bound<'_, PyList>) -> PyResult<NAPositionList> {
        let nas = nas
            .iter()
            .map(|na| {
                let na = na.cast::<NAPosition>()?.borrow();
                Ok(Na { notation: na.notation as u8, pos: na.pos, flag: na.flag })
            })
            .collect::<PyResult<_>>()?;
        Ok(NAPositionList { nas })
    }

    /// Convert to list[NAPosition].
    fn to_list(&self) -> Vec<NAPosition> {
        self.nas.iter().map(|&na| na.into()).collect()
    }

    // -- Bulk read operations ------------------------------------------------

    /// Number of gaps.
    fn count_gaps(&self) -> usize {
        self.nas.iter().filter(|na| is_gap_byte(na.notation)).count()
    }

    /// Number of elements that are not gaps.
    fn count_nongaps(&self) -> usize {
        self.nas.len() - self.count_gaps()
    }

    /// True if any element is a gap.
    fn any_has_gap(&self) -> bool {
        self.nas.iter().any(|na| is_gap_byte(na.notation))
    }

    /// True if all elements are gaps.
    fn all_have_gap(&self) -> bool {
        self.nas.iter().all(|na| is_gap_byte(na.notation))
    }

    /// True if any element has one of the flag bits.
    fn any_has_flag(&self, flag: i32) -> bool {
        self.nas.iter().any(|na| na.flag & flag != 0)
    }

    /// True if every element has one of the flag bits.
    fn all_have_flag(&self, flag: i32) -> bool {
        self.nas.iter().all(|na| na.flag & flag != 0)
    }

    /// The notations as bytes.
    fn as_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        let notations: Vec<u8> = self.nas.iter().map(|na| na.notation).collect();
        PyBytes::new(py, &notations)
    }

    /// The notations as text.
    fn as_str(&self) -> String {
        self.nas.iter().map(|na| na.notation as char).collect()
    }

    /// Position of every element, -1 for gaps.
    fn positions(&self) -> Vec<i32> {
        self.nas.iter().map(|na| na.pos).collect()
    }

    /// Distinct notations that are not in `valid`, sorted.
    fn invalid_notations<'py>(&self, py: Python<'py>, valid: &[u8]) -> Bound<'py, PyBytes> {
        let mut seen = [false; 256];
        for na in &self.nas {
            seen[na.notation as usize] = true;
        }
        let invalids: Vec<u8> = (0..=255).filter(|b| seen[*b as usize] && !valid.contains(b)).collect();
        PyBytes::new(py, &invalids)
    }

    /// Copy without the given notations.
    fn without(&self, notations: &[u8]) -> NAPositionList {
        let nas = self.nas.iter().filter(|na| !notations.contains(&na.notation)).copied().collect();
        NAPositionList { nas }
    }

    /// Copy without gaps.
    fn remove_gaps(&self) -> NAPositionList {
        self.without(b"-.")
    }

    // -- In-place changes ----------------------------------------------------

    /// Set flag (bitwise OR) on every element, in-place.
    fn set_flag(&mut self, flag: i32) {
        for na in &mut self.nas {
            na.flag |= flag;
        }
    }

    /// Append all elements of `other`.
    fn extend(&mut self, other: PyRef<'_, NAPositionList>) {
        self.nas.extend_from_slice(&other.nas);
    }

    /// Replace elements `start..end` by `other`, like list slice assignment.
    fn splice(&mut self, start: usize, end: usize, other: PyRef<'_, NAPositionList>) {
        let start = start.min(self.nas.len());
        let end = end.clamp(start, self.nas.len());
        self.nas.splice(start..end, other.nas.iter().copied());
    }

    /// Replace flagged elements by gaps if an unflagged one has the same position.
    fn mask_repeated(&mut self, flag: i32) {
        if !self.any_has_flag(flag) {
            return;
        }
        let kept: HashSet<i32> =
            self.nas.iter().filter(|na| na.flag & flag == 0 && na.pos > -1).map(|na| na.pos).collect();
        for na in &mut self.nas {
            if na.flag & flag != 0 && na.pos > -1 && kept.contains(&na.pos) {
                *na = GAP;
            }
        }
    }

    // -- Index operations ----------------------------------------------------

    /// The first position, or -1 if there are only gaps.
    fn min_pos(&self) -> i32 {
        self.nas.iter().map(|na| na.pos).find(|&p| p > 0).unwrap_or(-1)
    }

    /// The last position, or -1 if there are only gaps.
    fn max_pos(&self) -> i32 {
        self.nas.iter().rev().map(|na| na.pos).find(|&p| p > 0).unwrap_or(-1)
    }

    /// Index of the first element in `start..stop` that is not a gap, or -1.
    #[pyo3(signature = (start=-1, stop=-1))]
    fn min_nongap_index(&self, start: i64, stop: i64) -> i64 {
        self.nongap_indices(start, stop).next().unwrap_or(-1)
    }

    /// Index of the last element in `start..stop` that is not a gap, or -1.
    #[pyo3(signature = (start=-1, stop=-1))]
    fn max_nongap_index(&self, start: i64, stop: i64) -> i64 {
        self.nongap_indices(start, stop).next_back().unwrap_or(-1)
    }

    /// Map a position range to an index range.
    #[pyo3(signature = (pos_start, pos_end, include_boundary_gaps=false))]
    fn posrange2indexrange(&self, pos_start: i32, pos_end: i32, include_boundary_gaps: bool) -> (usize, usize) {
        let nongaps = || self.nas.iter().enumerate().filter(|(_, na)| na.pos > 0);
        let (Some((first, first_na)), Some((last, last_na))) = (nongaps().next(), nongaps().next_back()) else {
            return (0, 0);
        };
        let (mut start, mut end) = if pos_start > last_na.pos {
            (last, last)
        } else if pos_end < first_na.pos {
            (first, first)
        } else {
            let start = nongaps().find(|(_, na)| na.pos >= pos_start).map_or(0, |(i, _)| i);
            let end = nongaps().rfind(|(_, na)| na.pos <= pos_end).map_or(0, |(i, _)| i + 1);
            (start, end)
        };
        if include_boundary_gaps {
            while start > 0 && is_gap_byte(self.nas[start - 1].notation) {
                start -= 1;
            }
            while end < self.nas.len() && is_gap_byte(self.nas[end].notation) {
                end += 1;
            }
        }
        (start, end)
    }
}

impl NAPositionList {
    fn nongap_indices(&self, start: i64, stop: i64) -> impl DoubleEndedIterator<Item = i64> + '_ {
        let len = self.nas.len() as i64;
        let stop = if stop > -1 { stop.min(len) } else { len };
        (start.max(0)..stop).filter(|&i| self.nas[i as usize].pos > 0)
    }
}

// ---------------------------------------------------------------------------
// AAPosition (stub — all methods raise NotImplementedError)
// ---------------------------------------------------------------------------

/// One amino acid. No command uses it yet.
#[pyclass(module = "postalign_rs")]
#[derive(Debug)]
pub struct AAPosition {
    /// Letter, as its ASCII code.
    #[pyo3(get, set)]
    pub notation: i32,
    /// Position in the sequence from 1, or -1 for a gap.
    #[pyo3(get, set)]
    pub pos: i32,
    #[pyo3(get, set)]
    pub flag: i32,
    /// Whether it is `-` or `.`.
    #[pyo3(get)]
    pub is_gap: bool,
    /// Anything that belongs to it, or `None`.
    #[pyo3(get, set)]
    pub payload: Option<Py<PyAny>>,
}

impl Clone for AAPosition {
    fn clone(&self) -> Self {
        AAPosition {
            notation: self.notation,
            pos: self.pos,
            flag: self.flag,
            is_gap: self.is_gap,
            payload: clone_opt_pyobj(&self.payload),
        }
    }
}

#[pymethods]
impl AAPosition {
    #[new]
    #[pyo3(signature = (notation, pos, flag, payload=None))]
    fn new(notation: i32, pos: i32, flag: i32, payload: Option<Py<PyAny>>) -> Self {
        AAPosition {
            notation,
            pos,
            flag,
            is_gap: is_gap_byte(notation as u8),
            payload,
        }
    }

    fn __copy__(&self) -> PyResult<Self> {
        Err(pyo3::exceptions::PyNotImplementedError::new_err(
            "Amino acid sequence is not yet supported",
        ))
    }

    /// Create a list of gaps.
    #[classmethod]
    #[pyo3(signature = (gaplen,))]
    fn init_gaps(
        _cls: &Bound<'_, pyo3::types::PyType>,
        gaplen: usize,
    ) -> PyResult<Vec<AAPosition>> {
        let _ = gaplen;
        Err(pyo3::exceptions::PyNotImplementedError::new_err(
            "Amino acid sequence is not yet supported",
        ))
    }

    /// Create a list from a byte sequence.
    #[classmethod]
    #[pyo3(signature = (seq_text, seq_payload=None))]
    fn init_from_bytes(
        _cls: &Bound<'_, pyo3::types::PyType>,
        seq_text: &[u8],
        seq_payload: Option<Vec<Py<PyAny>>>,
    ) -> PyResult<Vec<AAPosition>> {
        let _ = (seq_text, seq_payload);
        Err(pyo3::exceptions::PyNotImplementedError::new_err(
            "Amino acid sequence is not yet supported",
        ))
    }
}

// ---------------------------------------------------------------------------
// Standalone function: enumerate_seq_pos
// ---------------------------------------------------------------------------

/// Assign sequential 1-based positions to non-gap bytes, -1 for gaps.
#[pyfunction]
pub fn enumerate_seq_pos(seq_text: &[u8]) -> Vec<i32> {
    let mut offset: i32 = 1;
    seq_text
        .iter()
        .map(|&b| {
            if is_gap_byte(b) {
                -1
            } else {
                let p = offset;
                offset += 1;
                p
            }
        })
        .collect()
}
