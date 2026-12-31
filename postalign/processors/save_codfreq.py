"""Codon counts of NGS short reads.

``save-codfreq`` ends a pipeline whose input is a SAM file (``-f SAM``), like
``save-sam``, but it writes what the reads contain: a CodFreq file.
"""

import re
from collections.abc import Iterable

import click

from ..cli import cli
from ..processor import Processor
from .save_sam import Region, make_sam_processor, sam_options


def parse_regions(ctx: click.Context, param: click.Parameter, values: tuple[str, ...]) -> list[Region]:
    """Read ``NAME:START-END[,START-END...]``"""
    regions: list[Region] = []
    for value in values:
        name, _, text = value.rpartition(':')
        if not re.fullmatch(r'[^\s,"#][^\n\r,"]*', name) or not re.fullmatch(r'\d+-\d+(,\d+-\d+)*', text):
            raise click.BadParameter(f'{value!r} is not in the format NAME:START-END[,START-END...]')
        ranges = [(int(start), int(end)) for start, end in (part.split('-') for part in text.split(','))]
        if any(not 0 < start <= end for start, end in ranges):
            raise click.BadParameter(f'{value!r} has a range that ends before it starts or that starts before 1')
        if name in (region[0] for region in regions):
            raise click.BadParameter(f'{name!r} is given twice')
        regions.append((name, ranges))
    return regions


@cli.command('save-codfreq')
@click.option(
    '--gene',
    'genes',
    multiple=True,
    callback=parse_regions,
    metavar='NAME:START-END[,START-END...]',
    help=(
        'Count the codons of this gene. The positions are those of the reference; '
        'a gene can have several ranges, such as exons. Can be given more than once'
    ),
)
@click.option(
    '--untranslated',
    multiple=True,
    callback=parse_regions,
    metavar='NAME:START-END[,START-END...]',
    help='Write the consensus sequence of this region at the top of the file. Can be given more than once',
)
@sam_options
def save_codfreq(
    genes: list[Region], untranslated: list[Region], threads: int, keep_frameshifts: bool, compare_reads: bool
) -> Processor[Iterable[str]]:
    """Save the codon counts of short reads as a CodFreq file (requires -f SAM)

    A read counts for the codons that it covers completely. The preceding
    codon-alignment commands are also applied to the consensus codons of each gene.
    """
    if not genes and not untranslated:
        raise click.UsageError('save-codfreq needs --gene or --untranslated')
    return make_sam_processor('save-codfreq', threads, keep_frameshifts, compare_reads, (genes, untranslated))
