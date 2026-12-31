# post-align

Refines alignments of coding sequences. An aligner sees nucleotides, so it often places a
gap in the middle of a codon, where it looks like several mutations. post-align moves such
gaps to the codons where the amino acids fit best (BLOSUM62).

**Documentation: <https://hivdb.github.io/post-align/>**

## Installation

```bash
pip install post-align
```

Needs Python 3.11 or later, on Linux, macOS or Windows. Aligning sequences that are not
aligned yet (`-f MINIMAP2`) also needs [minimap2](https://github.com/lh3/minimap2) on the
`PATH`.

## Examples

Report the mutations of HIV-1 sequences, which are aligned with minimap2:

```bash
postalign -f MINIMAP2 -i sequences.fasta -r hxb2.fasta -o report.json \
  codon-alignment 2253 2549 \
  save-json PR 2253 2549
```

Codon-align NGS reads, aligned by any program:

```bash
samtools view -h sample.bam | \
  postalign -f SAM -i - -o - -r reference.fasta \
    codon-alignment --min-gap-distance=15 790 2085 \
    save-sam --keep-frameshifts --compare-reads | \
  samtools sort -o sample.codonaligned.bam
```

`save-codfreq` instead of `save-sam` counts the codons. Other inputs are PAF and aligned
FASTA files, and the other output is FASTA. See the
[user guide](https://hivdb.github.io/post-align/usage.html).

## Performance

Measured on a 4-core cloud machine; "before" is the release used in
production (8e2ee11, compiled with Cython).

| Input | Before | Now |
|-------|--------|-----|
| 100 HIV-1 *pol* sequences, including minimap2 | 7.9-8.6 s | 0.3 s |
| 100 HIV-1 genomes, including minimap2 (about 3.5 s) | 15-16.6 s | 4.1 s |
| 572,571 aligned reads, 180,848 with gaps (DRR030225) | not supported | 2.0 s (1 thread), 1.3 s (4 threads) |

## Development

See the [developer guide](https://hivdb.github.io/post-align/development.html), or
[`docs/development.rst`](https://github.com/hivdb/post-align/blob/master/docs/development.rst).
