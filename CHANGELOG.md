# Changelog

## 0.3.2

### Added

- `--fix-misassembly` repairs sequences that were joined in a wrong way, with `-f MINIMAP2`: parts
  that are reverse complements, and parts in the wrong order. It is off by default. `Messages` of
  `save-json` says what was changed, and has the parts in a new field, `parts`.

## 0.3.1

Input files of other programs than minimap2 were hardly tested before. Now the output of
9 aligners and 3 programs for multiple alignments is part of the tests.

### Added

- Documentation on <https://hivdb.github.io/post-align/>.

### Fixed

- `-f PAF` works with files of real programs: sequences are found by name, not only by
  number, `=` and `X` in the CIGAR count as aligned, and alignments to other references are
  ignored.
- Files that cannot be used with `-f PAF`, `-f MSA` or `-f SAM` give a message that says what is
  wrong and what the format needs, with an example. This includes a BAM or FASTA file for
  `-f SAM`, which was copied or gave an empty result.
- `-f MSA`: columns where both sequences have a gap no longer give false insertions in
  `save-json`. Rows of different length and empty files give a message, instead of a wrong
  result.
- `-f MINIMAP2`: gaps in the sequences are removed before the alignment. They were kept by
  mistake, which changed some alignments. If minimap2 is not installed, the message says so.
- `-f SAM`: if the file has several references, only reads of the one given with `-r` are
  aligned and counted. All were taken for reads of it before.
- `save-codfreq` no longer counts secondary alignments (such as of `bowtie2 -k`), which are the
  same read again.
- `save-json`: `Name` is the complete header line again for `-f MSA` and `-f PAF`.

### Changed

- All dependencies of the Rust module are up to date.
- Cython is gone: it is no longer a dependency, and the optional `make build-ext` that
  compiled the Python code is removed. The work is done in Rust since 0.2.0, and the
  results are the same.

## 0.3.0

### Added

- `save-codfreq` counts the codons of the reads in a SAM file (`-f SAM`) and writes a
  CodFreq file: `--gene` for the genes, and `--untranslated` for regions whose consensus
  sequence is wanted. It has the options of `save-sam`, and it does in Rust what codfreq
  did in Python, with the same results.

### Fixed

- `--compare-reads`: a long deletion in a few reads made all reads that begin or end
  inside it look like reads with the deletion, if only few reads were at its border
  (amplicons), or if the others were too short to span it. The deletion is now
  compared with all reads that have some of its bases, reads without it count even if
  none of them spans it, and a read keeps an alignment that is clearly better.

## 0.2.1

### Added

- `save-sam --compare-reads` aligns the reads of a sample consistently. It finds the
  sequences that the sample contains around common insertions and deletions, and
  aligns the reads to them. Reads that start or end next to an insertion no longer
  look like reads without it. Reads with many errors stay as they are.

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
