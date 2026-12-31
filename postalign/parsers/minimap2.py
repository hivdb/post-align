"""Sequences that are not aligned yet, aligned with minimap2."""

from collections.abc import Iterable
from io import StringIO
from pathlib import Path
from subprocess import PIPE, Popen, TimeoutExpired
from tempfile import TemporaryDirectory
from typing import TextIO

import click

from ..models import Message
from ..models.sequence import Position, RefSeqPair
from . import fasta, paf

DEFAULT_TIMEOUT = 300


def load(
    fastafp: TextIO,
    reference: TextIO,
    seqtype: type[Position],
    messages: list[Message],
    *,
    minimap2_execute: list[str] | None = None,
) -> Iterable[RefSeqPair]:
    """Align sequences with minimap2, and read the result.

    minimap2 gets the number of each sequence as its name, so the original header line becomes
    the description of the sequence.

    :param fastafp: FASTA file with the sequences; gaps are removed
    :param reference: FASTA file, of which the first sequence is the reference
    :param seqtype: type of the positions, ``NAPosition``
    :param messages: list to add warnings to
    :param minimap2_execute: the program and its options
    :returns: pairs of the reference and a sequence, see :func:`postalign.parsers.paf.load`
    :raises click.ClickException: if minimap2 is missing, fails, or takes more than 5 minutes
    """
    dirname: str
    mm2_cmd: list[str] = ['minimap2'] if minimap2_execute is None else list(minimap2_execute)
    with TemporaryDirectory(prefix='postalign-minimap2-') as dirname:
        tempdir = Path(dirname)
        ref = fasta.load_first(reference, seqtype)
        refpath = tempdir / 'target.fa'
        with refpath.open('w') as fp:
            fp.write(f'>{ref.headerdesc}\n{ref.seqtext_as_str}')
        seqpath = tempdir / 'query.fa'
        with seqpath.open('w') as fp:
            for seq in fasta.load(fastafp, seqtype, remove_gaps=True):
                fp.write(f'>{seq.seqid} {seq.headerdesc}\n{seq.seqtext_as_str}\n')
        try:
            proc = Popen(
                [
                    *mm2_cmd,
                    '-c',  # output CIGAR in PAF
                    str(refpath),  # target.fa
                    str(seqpath),
                ],  # query.fa
                stdout=PIPE,
                stderr=PIPE,
                encoding='utf-8',
            )
        except FileNotFoundError as exc:
            raise click.ClickException(f'{mm2_cmd[0]!r} is not installed, or not on the PATH') from exc
        try:
            # TODO: allow to specify timeout through input
            outs, errs = proc.communicate(timeout=DEFAULT_TIMEOUT)
        except TimeoutExpired:
            proc.kill()
            outs, errs = proc.communicate()
        if proc.returncode != 0:
            raise click.ClickException(f'Error happened while executing minimap2: {errs}')
        paffp = StringIO(outs)
        # read before the folder is deleted: Windows cannot delete open files
        seqfp, reffp = StringIO(seqpath.read_text()), StringIO(refpath.read_text())
        return paf.load(paffp, seqfp, reffp, seqtype, messages)
