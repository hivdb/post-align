"""Errors about input files, with a description of the files that work."""

import click

DOCS_URL = 'https://hivdb.github.io/post-align/inputs.html'

HINTS: dict[str, str] = {
    'PAF': """\
  -i  PAF file with the CIGAR (tag "cg")
  -p  FASTA file with the sequences that were aligned, each with its own name
  -r  FASTA file with the reference that they were aligned to
For example:
  minimap2 -c reference.fasta sequences.fasta > sequences.paf
  postalign -f PAF -i sequences.paf -p sequences.fasta -r reference.fasta ...
If names are repeated, let post-align run minimap2:
  postalign -f MINIMAP2 -i sequences.fasta -r reference.fasta ...""",
    'MSA': """\
  -i  FASTA file in which all sequences are aligned, with "-" or "." for gaps. All rows, also that
      of the reference, have the same number of columns
  -r  name of the reference row (up to the first space), or a FASTA file with that name
For example:
  >HXB2
  CCTCAG---ATC
  >sample1
  CCTCAGGGAATC
  postalign -f MSA -i aligned.fasta -r HXB2 ...
If the sequences are not aligned yet:
  postalign -f MINIMAP2 -i sequences.fasta -r reference.fasta ...""",
    'SAM': """\
  -i  SAM file (text, not BAM) with its header
  -r  FASTA file with the reference that the reads were aligned to. If the SAM file has several
      references (@SQ), one of them has the name of the first sequence in the FASTA file
For example:
  samtools view -h reads.bam | postalign -f SAM -i - -r reference.fasta ...""",
}


class InputError(click.ClickException):
    """An input file cannot be used."""

    def __init__(self: 'InputError', alignment_format: str, problem: str) -> None:
        """Add to the problem what the format needs.

        :param alignment_format: value of ``-f/--alignment-format``
        :param problem: what is wrong
        """
        super().__init__(
            f'{problem}\n\n-f {alignment_format} needs:\n{HINTS[alignment_format]}\nMore about it: {DOCS_URL}'
        )
