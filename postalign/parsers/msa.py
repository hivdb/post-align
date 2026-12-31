from collections.abc import Generator, Iterable
from itertools import tee
from typing import TextIO

import click

from ..models import Position, RefSeqPair, Sequence
from . import fasta


def load(msafp: TextIO, reference: str, seqtype: type[Position]) -> Generator[RefSeqPair, None, None]:
    ref_finder: Iterable[Sequence]
    sequences: Iterable[Sequence] = fasta.load(msafp, seqtype)
    ref_finder, sequences = tee(sequences, 2)

    if reference:
        try:
            refseq = next(ref for ref in ref_finder if ref.header == reference)
        except StopIteration:
            raise click.ClickException(f'Unable to locate reference {reference!r} (--reference)') from None
    else:
        try:
            refseq = next(iter(ref_finder))
        except StopIteration:
            raise click.ClickException('The alignment file has no sequence') from None

    for seq in sequences:
        if seq is refseq:
            continue
        if len(seq) != len(refseq):
            raise click.ClickException(
                f'{seq.header!r} is not aligned to the reference {refseq.header!r}: it has {len(seq)} columns '
                f'(only letters of nucleotides, "-" and "." count) instead of {len(refseq)}'
            )
        yield refseq, seq
