# post-align

A post alignment toolkit for refining pairwise/multiple alignment sequences.

## Installation

```bash
pip install post-align
```

Needs Python 3.11 or later, on Linux (glibc or Alpine), macOS or Windows. Aligning
sequences that are not aligned yet (`-f MINIMAP2`) also needs
[minimap2](https://github.com/lh3/minimap2) on the `PATH`.

minimap2 publishes no Windows program, but its source compiles on Windows with
MinGW-w64 (`make CC=gcc`) and gives the same alignments as on Linux.

## Features

### Codon alignment

Realigns gaps within coding regions to respect codon boundaries, improving
downstream translation and mutation calling accuracy.

### Adjust gap placement

Repositions gaps to maximize BLOSUM62 amino-acid similarity scores, using
configurable gap placement scoring.

### Generate paired codon / mutation report

### Codon-align NGS short reads

The same codon alignment runs on every read of a SAM file. Reads, gaps and
options are handled by the same Rust code as complete sequences:

```bash
samtools view -h sample.bam | \
  postalign -f SAM -i - -o - -r reference.fasta \
    codon-alignment --min-gap-distance=15 790 2085 \
    save-sam --keep-frameshifts --realign-ends --threads 4 | \
  samtools sort -o sample.codonaligned.bam
```

- Add `--keep-frameshifts` to `save-sam` for sequencing reads. Without it, reads
  follow the rules for complete sequences, which merge nearby gaps: an inserted
  and a deleted base (two sequencing errors) cancel out, and the codons between
  them look mutated. With it, only whole codons are merged and moved, and other
  gaps stay where the aligner placed them.
  In Nanopore reads, still doubt deleted codons at low frequency: some of the
  aligner's 3-base deletions are errors.
- Add `--realign-ends` to count insertions correctly. An aligner cannot place an
  insertion close to the end of a read, so it clips the inserted bases or aligns
  them as mismatches, and the read looks like one without the insertion. With
  this option, reads that start or end next to an insertion of whole codons are
  compared with it, if at least 5% of the reads there have it. Reads that are too
  short to show the insertion no longer cover the codon before it.
  It also compares gaps with those that at least half of the reads share. A
  deletion that is up to two bases longer or shorter than a shared one, because
  of a sequencing error, moves next to it. Whole-codon gaps close to a shared
  frameshift stay in place, so that the reads still agree there; solve such a
  frameshift from their consensus. A deletion inside a run of six or more
  identical bases also stays in place if less than a third of the reads have it: it
  is probably a sequencing error.
  This needs all reads, which wait in compressed temporary files (in `TMPDIR`).
- `POS`, `CIGAR` and `NM` are updated. `MD`, `cs` and `cg` are dropped from
  changed reads, because they no longer apply.
- `PNEXT` and `TLEN` are not updated; run `samtools fixmate` if you need them.
- Spliced (`N`) and padded (`P`) reads are copied unchanged, and without
  `--realign-ends` also reads without insertion or deletion.
- `POS` can change, so sort the output again before indexing.
- All alignments must be to the one reference sequence given with `-r`.

## Performance

Measured on a 4-core cloud machine; "before" is the release used in
production (8e2ee11, compiled with Cython).

| Input | Before | Now |
|-------|--------|-----|
| 100 HIV-1 *pol* sequences, including minimap2 | 7.9-8.6 s | 0.3 s |
| 100 HIV-1 genomes, including minimap2 (about 3.5 s) | 15-16.6 s | 4.1 s |
| 572,571 aligned reads, 180,848 with gaps (DRR030225) | not supported | 2.0 s (1 thread), 1.3 s (4 threads) |

## Development

### Prerequisites

- [uv](https://docs.astral.sh/uv/), which also installs Python
- Rust toolchain

### Setup

```bash
make install-dev
```

This also compiles the Rust module. `uv run` compiles it again after a change in
`rust_ext`.

The Python backend (`codon-alignment --backend python`) is a readable
reference of the algorithm. `make build-ext` compiles it with Cython.

### Run tests

```bash
make test
```

`tests/test_regression.py` compares both backends with results of the version
in production: public GenBank sequences (HIV-1, HIV-2, HBV, SARS-CoV-2, Ebola
virus), handmade edge cases, random cases, and public SRA reads. To add an edge
case, add a line to `tests/regression/crafted_cases.py` and follow
`tests/regression/generate.py`. Regenerate expected results only from a
released version, never from the code under test.

`tests/test_keep_frameshifts.py` covers `--keep-frameshifts`, with handmade cases
and SRA reads of five platforms (`tests/regression/read_sets.py`).

### Run benchmarks

```bash
make benchmark
```

### Release

1. Change `VERSION` in `postalign/version.py`, describe the changes in
   `CHANGELOG.md`, and merge both.
2. Tag that commit and push the tag: `git tag v0.2.0 && git push origin v0.2.0`.

GitHub Actions then builds the packages, runs the tests with each of them, and
publishes them on PyPI (`.github/workflows/release.yml`).
