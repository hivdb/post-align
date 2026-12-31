# Codon Alignment — Technical Reference

## Module Layout

```
postalign/processors/
├── codon_alignment.py          # Python/Cython backend + CLI entry point
├── codon_alignment_rust.py     # Rust backend (thin PyO3 wrapper)
└── __init__.py                 # re-exports codon_alignment

rust_ext/src/
├── lib.rs                      # PyO3 bindings, batch API, boundary detection
├── align.rs                    # Core alignment algorithm (gap gathering,
│                               #   codon grouping, gap placement search)
└── scoring.rs                  # IUPAC table, BLOSUM62 table, codon translation,
                                #   InlineAA, scoring functions
```

---

## Python API

### `codon_alignment.codon_align`

```python
def codon_align(
    refseq: Sequence,
    seq: Sequence,
    min_gap_distance: int,
    window_size: int,
    gap_placement_score: dict[int, dict[tuple[int, int], int]],
    ref_start: int,
    ref_end: int,
) -> RefSeqPair:
```

Main entry point for the **Python/Cython** backend.

| Parameter | Type | Description |
|-----------|------|-------------|
| `refseq` | `Sequence` | Reference sequence (immutable `NAPosition` list). |
| `seq` | `Sequence` | Target sequence to realign. |
| `min_gap_distance` | `int` | Merge gap windows within this NA distance. |
| `window_size` | `int` | Flanking codons for gap search. |
| `gap_placement_score` | `dict` | `{gap_type: {(pos, size): score}}`. |
| `ref_start` | `int` | First reference position (1-based, inclusive). |
| `ref_end` | `int` | Last reference position (1-based, inclusive). |

**Returns** `(refseq, seq)` — updated `Sequence` objects with a new
`seqtext` layer tagged `codonalign(ref_start,ref_end)`.

### `codon_alignment_rust.codon_align`

Identical signature and return type.  Passes the `NAPositionList` objects to
`postalign_rs.codon_align` and wraps the result in `Sequence` objects.

---

## Internal Functions (Python backend)

### Gap Gathering

| Function | Description |
|----------|-------------|
| `_find_windows_with_gap(refnas, seqnas, min_gap_distance)` | Scan paired NAs; merge gap indices within `min_gap_distance` into `(start, end)` windows. |
| `_remove_redundant_gaps(refnas, seqnas)` | Strip `min(ref_gaps, seq_gaps)` paired gaps. |
| `_move_gaps_to_center(nas)` | Separate gaps from non-gaps, re-insert gaps at centre. |
| `_gather_gaps(refnas, seqnas, min_gap_distance)` | Orchestrates the above per window, right-to-left. |

### Codon Grouping

| Function | Description |
|----------|-------------|
| `group_by_codons(refnas, seqnas)` | Split into codon-aligned `(refcodons, seqcodons)` lists. New group every 3 non-gap ref bases. |
| `_find_codon_trim_slice(codons)` | Trim leading/trailing all-gap codons (boundary gaps). |

### Gap Placement Search

| Function | Description |
|----------|-------------|
| `_find_best_matches(mynas, othernas, bp1_indices, gap_type, gps, is_start, is_end)` | Try every codon-aligned position for the gap block from left to right.  Compute IUPAC + BLOSUM62 score at each, apply GPS bonuses, select the best with tie-breaking. |
| `_paired_find_best_matches(refnas, seqnas, gap_type, gps, is_start, is_end)` | Compute `bp1_indices` then dispatch to `_find_best_matches` for the gapped side. |
| `_adjust_gap_placement(refcodons, seqcodons, window_size, gps, is_start, is_end)` | Iterate gap groups, extend windows, call `_paired_find_best_matches`, splice results back. |

### Top-Level

| Function | Description |
|----------|-------------|
| `realign_gaps(refnas, seqnas, min_gap_distance, window_size, gps, is_start, is_end)` | `gather_gaps` → `group_by_codons` → `adjust_gap_placement` → `move_gap_to_codon_end` → flatten. |
| `codon_align(...)` | Boundary detection → `realign_gaps` → `push_seqtext`. |

---

## Rust API (`postalign_rs`)

| Function | Description |
|----------|-------------|
| `codon_align(refnas, seqnas, min_gap_distance, window_size, gps, ref_start, ref_end)` | Codon-align one pair.  Returns the new pair, or `None` if nothing changes. |
| `codon_align_sam(input_fd, output_fd, refseq, steps, threads, keep_frameshifts, compare_reads, codfreq)` | Codon-align every read of a SAM stream, in parallel and in the input order.  `steps` are the options of the `codon-alignment` commands; `keep_frameshifts` and `compare_reads` are options of `save-sam`.  `codfreq` has the genes and untranslated regions of `save-codfreq`, or is `None` to write SAM. |
| `gene_reports_json(refnas, seqnas, genes, trim_flag)` | The `GeneReports` value of one `save-json` record. |

Types are declared in `stubs/postalign_rs/__init__.pyi`.

---

## Rust Internals

| File | Description |
|------|-------------|
| `core.rs` | The algorithm, free of Python types: `codon_align`.  The only implementation, used for complete sequences and for short reads. |
| `scoring.rs` | Compile-time IUPAC and BLOSUM62 tables, and scores of (ambiguous) codons. |
| `reads.rs` | SAM records: build the pair from POS/CIGAR/SEQ, align, write POS/CIGAR/NM back. |
| `counting.rs` | The CodFreq file of `save-codfreq`: codons of genes, consensus of untranslated regions. |
| `report.rs` | JSON gene reports. |
| `position.rs` | `NAPosition`, `NAPositionList`, `AAPosition`. |

---

## CLI

The `codon-alignment` command is registered via Click in
`codon_alignment.py`:

```
postalign codon-alignment [OPTIONS]
```

| Option | Type | Default | Description |
|--------|------|---------|-------------|
| `--min-gap-distance` | `INT` | 30 | Merge gap windows within this distance. |
| `--window-size` | `INT` | 10 | Flanking codons for search. |
| `--gap-placement-score` | `TEXT` | `""` | Comma-separated `pos/sizeType:score` tokens. |
| `--backend` | `python\|rust` | `rust` | Execution backend. |

The command returns a `Processor` callable that is applied to each
`(refseq, seq)` pair in the post-alignment pipeline.

---

## Constants

| Name | Value | Meaning |
|------|-------|---------|
| `REFGAP` | `1` | Gap type: gap in reference. |
| `SEQGAP` | `2` | Gap type: gap in sequence. |
| `NOGAP` | `0` | No gap in either side. |

---

## Testing

```bash
# Unit + property-based tests (both backends)
uv run pytest tests/test_codon_alignment.py tests/test_hypothesis.py -v

# With coverage
uv run pytest tests/ --cov=postalign.processors.codon_alignment \
                         --cov=postalign.processors.codon_alignment_rust \
                         --cov-report=term-missing
```

Tests are parametrised over both `python` and `rust` backends via an
autouse fixture.  Property-based tests use Hypothesis to verify
structural invariants (length preservation, non-gap content
preservation) on random sequences.
