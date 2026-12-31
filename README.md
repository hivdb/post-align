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
    save-sam --keep-frameshifts --compare-reads --threads 4 | \
  samtools sort -o sample.codonaligned.bam
```

- Add `--keep-frameshifts` to `save-sam` for sequencing reads. Without it, reads
  follow the rules for complete sequences, which merge nearby gaps: an inserted
  and a deleted base (two sequencing errors) cancel out, and the codons between
  them look mutated. With it, only whole codons are merged and moved, and other
  gaps stay where the aligner placed them.
  In Nanopore reads, still doubt deleted codons at low frequency: some of the
  aligner's 3-base deletions are errors.
- Add `--compare-reads` to align the reads of a sample consistently. An aligner
  sees one read at a time: the same insertion or deletion can be at different
  codons in different reads, and close to the end of a read it is clipped or looks
  like mismatches. With this option, post-align finds the sequences that the sample
  contains (haplotypes) around insertions and deletions that at least 5% of the
  reads have, and gives every read the alignment of the haplotype that it fits
  best, plus its own errors. A frameshift that most reads have stays one, at the
  same place in all of them; solve it from their consensus.
  Reads that end there no longer cover the codons in which the haplotypes that they
  fit differ.
  Only alignments are corrected, not reads: a read that differs from the haplotype
  in more than 15% of the bases stays as it is, and so do all reads if more than a
  quarter of them do.
  This needs all reads, which wait in a compressed temporary file (in `TMPDIR`).
- `POS`, `CIGAR` and `NM` are updated. `MD`, `cs` and `cg` are dropped from
  changed reads, because they no longer apply.
- `PNEXT` and `TLEN` are not updated; run `samtools fixmate` if you need them.
- Spliced (`N`) and padded (`P`) reads are copied unchanged, and without
  `--compare-reads` also reads without insertion or deletion.
- `POS` can change, so sort the output again before indexing.
- All alignments must be to the one reference sequence given with `-r`.

### Count the codons of NGS short reads

`save-codfreq` takes the place of `save-sam` if you want a table of codons, in the
CodFreq format that HIVDB reads:

```bash
samtools view -h sample.bam | \
  postalign -f SAM -i - -o sample.codfreq -r reference.fasta \
    codon-alignment --min-gap-distance=15 2253 2549 \
    save-codfreq --keep-frameshifts --compare-reads \
      --gene PR:2253-2549 --untranslated pre-gag:1-789
```

```
# --- untranslated regions begin ---
# pre-gag 1..789: TGGAAGGGCTAATTTACTCC...
# --- untranslated regions end ---
gene,position,total,codon,count,total_quality_score
PR,1,1234,CCT,1230,44280
```

- `--gene NAME:START-END` can be given more than once, and can have several ranges, such
  as `tat:5831-6046,8380-8466`. A read counts for the codons that it covers completely.
  A codon includes the bases inserted after it, and `-` for each deleted base.
- `total_quality_score` is the sum of the mean qualities of the codon in each read.
- The `codon-alignment` steps align the reads, and then also the most frequent codons of
  each gene: a frameshift that most reads have is merged with others nearby, as in a
  complete sequence.
- If genes overlap in different reading frames, run the command once for each of them.
- `--untranslated NAME:START-END` writes a consensus sequence: `N` where no read is
  aligned, `-` for a deletion, and insertions that more than half of the reads have.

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
