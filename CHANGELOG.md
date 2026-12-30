# Changelog

## 0.2.1

### Added

- `save-sam --realign-ends`, for reads that start or end next to an insertion.
  They are compared with the insertion of the other reads, instead of looking
  like reads without it. Gaps are also compared with those that at least half of
  the reads share, so that sequencing errors next to them do less harm.

### Changed

- `save-sam --keep-frameshifts` moves a gap of whole codons to a codon boundary
  even if the next codon has a sequencing error. Before, about 8% of the
  Nanopore reads kept the deletion of N 31-33 in SARS-CoV-2 out of frame.

## 0.2.0

First release on PyPI. Compared with 0.1.0, the version installed from GitHub
(commit 8e2ee11).

### Added

- Codon alignment of NGS short reads: input format `SAM` (`-f SAM`) and the
  command `save-sam`, with `--threads`. 572,571 aligned reads take 2.0 s on one
  thread.
- `save-sam --keep-frameshifts`, recommended for sequencing reads. It keeps
  sequencing errors as frameshifts instead of turning them into false mutations.
- `codon-alignment --backend python`, a readable reference of the algorithm. The
  default is `rust`.
- Packages for Linux (glibc and Alpine), macOS and Windows, on x86-64 and ARM.
  Installing them needs no compiler.

### Changed

- Codon alignment is rewritten in Rust and much faster: 100 HIV-1 *pol* sequences
  take 0.3 s instead of about 8 s, including minimap2. Results for complete
  sequences are the same as in 0.1.0, checked on public sequences of HIV-1, HIV-2,
  HBV, SARS-CoV-2 and Ebola virus.
- Needs Python 3.11 or later.
- For users of the Python API: a nucleotide `Sequence` now keeps its nucleotides
  in an `NAPositionList` instead of a `list` of `NAPosition`.

### Fixed

- `-r` with the header of the reference sequence no longer crashes for MSA input.

### Removed

- The Dockerfile. Use `pip install post-align`.
