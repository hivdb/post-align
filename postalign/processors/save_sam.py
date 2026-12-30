"""Codon alignment of NGS short reads.

``save-sam`` ends a pipeline whose input is a SAM file (``-f SAM``).  The
preceding ``codon-alignment`` steps are the ones used for complete sequences,
but the whole pipeline runs in Rust and never creates Python objects per read.
"""

from collections.abc import Iterable
from typing import TextIO

import click
import postalign_rs

from ..cli import cli
from ..models import Message, NAPosition, RefSeqPair
from ..parsers import fasta
from ..processor import CodonAlignmentParams, Processor, output_processor


class SamProcessor(Processor[Iterable[str]]):
    """Output processor that also carries the number of threads."""

    threads: int
    keep_frameshifts: bool
    compare_reads: bool


@cli.command('save-sam')
@click.option(
    '--threads',
    type=click.IntRange(min=0),
    default=0,
    help='Number of threads, 0 (default) for all CPU cores',
)
@click.option(
    '--keep-frameshifts/--merge-frameshifts',
    default=False,
    show_default=True,
    help=(
        'Leave gaps that are not whole codons in place. Recommended for reads: '
        'merging the insertion and deletion errors of a read creates false mutations'
    ),
)
@click.option(
    '--compare-reads/--no-compare-reads',
    default=False,
    show_default=True,
    help=(
        'Align the reads around common insertions and deletions to the sequences that the sample contains, '
        'so that the same gap is at the same codon in all reads. Reads with many errors stay as they are. '
        'Needs a temporary file'
    ),
)
def save_sam(threads: int, keep_frameshifts: bool, compare_reads: bool) -> Processor[Iterable[str]]:
    """Save codon-aligned short reads as a SAM file (requires -f SAM)"""

    @output_processor('save-sam')
    def processor(iterator: Iterable[RefSeqPair], messages: list[Message]) -> Iterable[str]:
        raise click.ClickException("save-sam only works with -f/--alignment-format 'SAM'")

    sam_processor = SamProcessor(processor.command_name, True, processor._processor)
    sam_processor.threads = threads
    sam_processor.keep_frameshifts = keep_frameshifts
    sam_processor.compare_reads = compare_reads
    return sam_processor


def process_sam(
    processors: list[Processor],
    input_sam: TextIO,
    output_sam: TextIO,
    reference: TextIO,
    verbose: bool,
) -> None:
    """Apply the ``codon-alignment`` steps of *processors* to every read."""
    last_processor = processors[-1]
    if not isinstance(last_processor, SamProcessor):
        raise click.ClickException("alignment format 'SAM' must be saved with save-sam")

    refseq: bytes = next(fasta.load(reference, NAPosition, remove_gaps=True)).seqtext_as_str.encode('ASCII')
    steps: list[CodonAlignmentParams] = []
    for processor in processors[:-1]:
        params = processor.codon_alignment_params
        if params is None:
            raise click.ClickException(f"{processor.command_name} does not support alignment format 'SAM'")
        steps.append(params if params.ref_end > 0 else params._replace(ref_end=len(refseq)))

    output_sam.flush()
    reads, gapped, changed = postalign_rs.codon_align_sam(
        input_sam.fileno(),
        output_sam.fileno(),
        refseq,
        steps,
        last_processor.threads,
        last_processor.keep_frameshifts,
        last_processor.compare_reads,
    )
    if verbose:
        click.echo(f'{reads} reads, {gapped} with gaps, {changed} realigned', err=True)
