"""Codon alignment of NGS short reads.

``save-sam`` ends a pipeline whose input is a SAM file (``-f SAM``).  The
preceding ``codon-alignment`` steps are the ones used for complete sequences,
but the whole pipeline runs in Rust and never creates Python objects per read.
"""

from collections.abc import Callable, Iterable
from typing import TextIO

import click
import postalign_rs

from ..cli import cli
from ..models import Message, NAPosition, RefSeqPair, Sequence
from ..parsers import fasta
from ..parsers.errors import InputError
from ..processor import CodonAlignmentParams, Processor, output_processor

# name, and first and last position of each range
Region = tuple[str, list[tuple[int, int]]]


class SamProcessor(Processor[Iterable[str]]):
    """Output processor that also carries the options for short reads."""

    threads: int
    keep_frameshifts: bool
    compare_reads: bool
    # genes and untranslated regions of a CodFreq file, None to write SAM
    codfreq: tuple[list[Region], list[Region]] | None


def make_sam_processor(
    command_name: str,
    threads: int,
    keep_frameshifts: bool,
    compare_reads: bool,
    codfreq: tuple[list[Region], list[Region]] | None = None,
) -> SamProcessor:
    """Create an output processor that only holds the options, as Rust does the work.

    :param command_name: name of the subcommand
    :param threads: number of threads, 0 for all CPU cores
    :param keep_frameshifts: leave gaps that are not whole codons in place
    :param compare_reads: align the reads to the haplotypes of the sample
    :param codfreq: genes and untranslated regions to count, or ``None`` to write SAM
    :returns: the processor
    """

    @output_processor(command_name)
    def processor(iterator: Iterable[RefSeqPair], messages: list[Message]) -> Iterable[str]:
        raise click.ClickException(f"{command_name} only works with -f/--alignment-format 'SAM'")

    sam_processor = SamProcessor(processor.command_name, True, processor._processor)
    sam_processor.threads = threads
    sam_processor.keep_frameshifts = keep_frameshifts
    sam_processor.compare_reads = compare_reads
    sam_processor.codfreq = codfreq
    return sam_processor


THREADS = click.option(
    '--threads',
    type=click.IntRange(min=0),
    default=0,
    help='Number of threads, 0 (default) for all CPU cores',
)
KEEP_FRAMESHIFTS = click.option(
    '--keep-frameshifts/--merge-frameshifts',
    default=False,
    show_default=True,
    help=(
        'Leave gaps that are not whole codons in place. Recommended for reads: '
        'merging the insertion and deletion errors of a read creates false mutations'
    ),
)
COMPARE_READS = click.option(
    '--compare-reads/--no-compare-reads',
    default=False,
    show_default=True,
    help=(
        'Align the reads around common insertions and deletions to the sequences that the sample contains, '
        'so that the same gap is at the same codon in all reads. Reads with many errors stay as they are. '
        'Needs a temporary file'
    ),
)


def sam_options(command: Callable[..., Processor[Iterable[str]]]) -> Callable[..., Processor[Iterable[str]]]:
    """Add the options that the output commands for short reads share"""
    return THREADS(KEEP_FRAMESHIFTS(COMPARE_READS(command)))


@cli.command('save-sam')
@sam_options
def save_sam(threads: int, keep_frameshifts: bool, compare_reads: bool) -> Processor[Iterable[str]]:
    """Save codon-aligned short reads as a SAM file (requires -f SAM)"""
    return make_sam_processor('save-sam', threads, keep_frameshifts, compare_reads)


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
        raise click.ClickException("alignment format 'SAM' must be saved with save-sam or save-codfreq")

    refseq: Sequence = fasta.load_first(reference, NAPosition)
    refsize: int = len(refseq)
    steps: list[CodonAlignmentParams] = []
    for processor in processors[:-1]:
        params = processor.codon_alignment_params
        if params is None:
            raise click.ClickException(f"{processor.command_name} does not support alignment format 'SAM'")
        steps.append(params if params.ref_end > 0 else params._replace(ref_end=refsize))

    output_sam.flush()
    try:
        reads, gapped, changed = postalign_rs.codon_align_sam(
            input_sam.fileno(),
            output_sam.fileno(),
            refseq.nas.as_bytes(),
            refseq.header.encode('ASCII', 'ignore'),
            steps,
            last_processor.threads,
            last_processor.keep_frameshifts,
            last_processor.compare_reads,
            last_processor.codfreq,
        )
    except ValueError as exc:
        raise InputError('SAM', str(exc)) from exc
    if verbose:
        click.echo(f'{reads} reads, {gapped} with gaps, {changed} realigned', err=True)
