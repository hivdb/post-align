"""Codon-align two sequences that are aligned already."""

from io import StringIO

from postalign.models import NAPosition
from postalign.parsers import msa
from postalign.processors.codon_alignment_rust import codon_align

ALIGNED = """\
>reference
CCTCAGATCACTCTTTGGCAACGA
>sample
CCTCAGATCAC---TTGGCAACGA
"""

for ref, seq in msa.load(StringIO(ALIGNED), 'reference', NAPosition):
    ref, seq = codon_align(ref, seq, 30, 10, {1: {}, 2: {}}, 1, 24)
    print(ref.seqtext_as_str)
    print(seq.seqtext_as_str)
