"""Sequences that are not aligned yet, aligned with minimap2."""

from collections.abc import Iterable
from io import StringIO
from pathlib import Path
from subprocess import PIPE, Popen, TimeoutExpired
from tempfile import TemporaryDirectory
from typing import TextIO

import click

from ..models import Message, Sequence
from ..models.sequence import Position, RefSeqPair
from . import fasta, misassembly, paf

DEFAULT_TIMEOUT = 300


def run(command: list[str], refpath: Path, seqpath: Path) -> str:
    """Run minimap2.

    :param command: the program and its options
    :param refpath: FASTA file with the reference
    :param seqpath: FASTA file with the sequences
    :returns: alignments in PAF format
    :raises click.ClickException: if minimap2 is missing, fails, or takes more than 5 minutes
    """
    try:
        proc = Popen(
            [
                *command,
                '-c',  # output CIGAR in PAF
                str(refpath),  # target.fa
                str(seqpath),  # query.fa
            ],
            stdout=PIPE,
            stderr=PIPE,
            encoding='utf-8',
        )
    except FileNotFoundError as exc:
        raise click.ClickException(f'{command[0]!r} is not installed, or not on the PATH') from exc
    try:
        # TODO: allow to specify timeout through input
        outs, errs = proc.communicate(timeout=DEFAULT_TIMEOUT)
    except TimeoutExpired:
        proc.kill()
        outs, errs = proc.communicate()
    if proc.returncode != 0:
        raise click.ClickException(f'Error happened while executing minimap2: {errs}')
    return outs


def write_sequences(seqpath: Path, seqs: list[Sequence], seqtexts: list[str]) -> None:
    """Write the FASTA file for minimap2, with numbers as names.

    :param seqpath: the file
    :param seqs: sequences, for their numbers and header lines
    :param seqtexts: nucleotides of each sequence
    """
    with seqpath.open('w') as fp:
        for seq, seqtext in zip(seqs, seqtexts, strict=True):
            fp.write(f'>{seq.seqid} {seq.headerdesc}\n{seqtext}\n')


def load(
    fastafp: TextIO,
    reference: TextIO,
    seqtype: type[Position],
    messages: list[Message],
    *,
    minimap2_execute: list[str] | None = None,
    fix_misassembly: bool = False,
) -> Iterable[RefSeqPair]:
    """Align sequences with minimap2, and read the result.

    minimap2 gets the number of each sequence as its name, so the original header line becomes
    the description of the sequence.

    :param fastafp: FASTA file with the sequences; gaps are removed
    :param reference: FASTA file, of which the first sequence is the reference
    :param seqtype: type of the positions, ``NAPosition``
    :param messages: list to add warnings to
    :param minimap2_execute: the program and its options
    :param fix_misassembly: before the alignment, put parts right that were joined in the wrong
        direction or order, see :mod:`postalign.parsers.misassembly`
    :returns: pairs of the reference and a sequence, see :func:`postalign.parsers.paf.load`
    :raises click.ClickException: if minimap2 is missing, fails, or takes more than 5 minutes
    """
    mm2_cmd: list[str] = ['minimap2'] if minimap2_execute is None else list(minimap2_execute)
    with TemporaryDirectory(prefix='postalign-minimap2-') as dirname:
        tempdir = Path(dirname)
        ref = fasta.load_first(reference, seqtype)
        refpath = tempdir / 'target.fa'
        with refpath.open('w') as fp:
            fp.write(f'>{ref.headerdesc}\n{ref.seqtext_as_str}')
        seqpath = tempdir / 'query.fa'
        seqs: list[Sequence] = list(fasta.load(fastafp, seqtype, remove_gaps=True))
        seqtexts: list[str] = [seq.seqtext_as_str for seq in seqs]
        write_sequences(seqpath, seqs, seqtexts)
        if fix_misassembly:
            hits = misassembly.load_hits(
                run([mm2_cmd[0], *misassembly.MINIMAP2_OPTS], refpath, seqpath).splitlines(),
            )
            repeats = misassembly.find_repeats(ref.seqtext_as_str)
            for idx, seq in enumerate(seqs):
                parts = misassembly.find_parts(
                    misassembly.remove_repeats(hits.get(str(seq.seqid), []), repeats), seqtexts[idx]
                )
                if parts:
                    seqtexts[idx] = misassembly.join_parts(seqtexts[idx], parts)
                    messages.append(misassembly.create_message(seq.seqid, parts))
            write_sequences(seqpath, seqs, seqtexts)
        paffp = StringIO(run(mm2_cmd, refpath, seqpath))
        # read before the folder is deleted: Windows cannot delete open files
        seqfp, reffp = StringIO(seqpath.read_text()), StringIO(refpath.read_text())
        return paf.load(paffp, seqfp, reffp, seqtype, messages)
