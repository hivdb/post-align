"""FASTA files."""

from collections.abc import Generator
from typing import TextIO

import click

from ..models import NAPositionList, Position, Sequence

GAP_CHARS = b'.-'


def load(fp: TextIO, seqtype: type[Position], *, remove_gaps: bool = False) -> Generator[Sequence, None, None]:
    """Read a FASTA file.

    Lines that begin with ``#`` are comments. Letters that are no nucleotides are left out.

    :param fp: the FASTA file
    :param seqtype: type of the positions, ``NAPosition``
    :param remove_gaps: remove ``-`` and ``.``
    :returns: the sequences, numbered from 1
    """
    header: str = ''
    curseq: bytearray = bytearray()
    seqid: int = 0

    def make_seq() -> Sequence:
        nonlocal curseq, seqid
        seqid += 1
        if remove_gaps:
            curseq = curseq.translate(None, GAP_CHARS)

        headerdesc = header.split(' ', 1)
        description = ''
        if len(headerdesc) == 2:
            description = headerdesc[1]
        return Sequence(
            header=headerdesc[0],
            description=description,
            seqtext=NAPositionList.from_bytes(bytes(curseq)),
            seqid=seqid,
            seqtype=seqtype,
            abs_seqstart=0,
            skip_invalid=True,
        )

    for line in fp:
        if line.startswith('>'):
            if header:
                yield make_seq()
            header = line[1:].strip()
            curseq = bytearray()
        elif line.startswith('#'):
            continue
        else:
            curseq.extend(bytes(line.strip(), 'ASCII', 'ignore'))
    if header:
        yield make_seq()


def load_first(fp: TextIO, seqtype: type[Position]) -> Sequence:
    """Read the first sequence of a FASTA file, without gaps. This is how a reference is given.

    :param fp: the FASTA file
    :param seqtype: type of the positions, ``NAPosition``
    :returns: the sequence
    :raises click.ClickException: if the file has no sequence
    """
    seq: Sequence | None = next(load(fp, seqtype, remove_gaps=True), None)
    if seq is None:
        raise click.ClickException('The reference file (-r/--reference) has no sequence')
    return seq
