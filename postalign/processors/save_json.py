"""``save-json``: write the codons, mutations and frameshifts of each gene."""

from collections.abc import Iterable

import click
import orjson
import postalign_rs
from more_itertools import chunked

from ..cli import cli
from ..models import JSONMessage, Message, PositionFlag, RefSeqPair, Sequence
from ..processor import Processor, output_processor


def gene_range_tuples_callback(
    ctx: click.Context, param: str, value: tuple[str]
) -> list[tuple[str, list[tuple[int, int]]]]:
    """Read the genes and their ranges from the arguments.

    :param ctx: context of the command
    :param param: the argument
    :param value: names, each followed by the first and last position of every range
    :returns: names and ranges
    :raises click.ClickException: if a position is missing, or if a range is too short
    """
    one: str
    tuples: list[tuple[str, list[tuple[int, int]]]] = []
    cur_gene: str = ''
    cur_ranges: list[int] = []
    # use $$ as the end, it never goes into the results
    for one in (*value, '$$'):
        if one.isdigit():
            cur_ranges.append(int(one))
        else:
            if cur_gene and cur_ranges:
                if len(cur_ranges) % 2 != 0:
                    raise click.ClickException(f'Missing paired range values: <GENE>{cur_gene}')
                cur_range_chunks: list[tuple[int, int]] = []

                for refstart, refend in chunked(cur_ranges, 2):
                    if refstart < 1:
                        raise click.ClickException(f'argument <REF_START>:{refstart} must be not less than 1')
                    if refend - 2 < refstart:
                        raise click.ClickException(
                            f'no enough codon between arguments <REF_START>:{refstart} and <REF_END>:{refend}'
                        )
                    cur_range_chunks.append((refstart, refend))
                tuples.append((cur_gene, cur_range_chunks))
            cur_gene = one
            cur_ranges = []
    return tuples


def dump_fields(fields: dict[str, str | list[list[str]] | list[JSONMessage]]) -> str:
    """Dump the fields of a JSON object, without its braces, as part of a list"""
    lines: list[str] = orjson.dumps(fields, option=orjson.OPT_INDENT_2).decode('ASCII').split('\n')
    return '\n'.join(f'  {line}' for line in lines[1:-1])


@cli.command('save-json')
@click.argument('gene_range_tuples', callback=gene_range_tuples_callback, nargs=-1)
def save_json(
    gene_range_tuples: list[tuple[str, list[tuple[int, int]]]],
) -> Processor[Iterable[str]]:
    """Save as NucAmino style JSON reports

    <GENE_RANGE_TUPLES>:
        2n+1-tuples of
        <GENE> <REF_START1> <REF_END1> <REF_START2> <REF_END2> ...
        Use to calculate codon position within the protein/gene.
    """
    # gene names go into the JSON text as is
    genes: list[tuple[str, list[tuple[int, int]]]] = [
        (orjson.dumps(gene).decode('ASCII'), ranges) for gene, ranges in gene_range_tuples
    ]

    @output_processor('save-json')
    def processor(iterator: Iterable[RefSeqPair], messages: list[Message]) -> Iterable[str]:
        # TODO: MSA remap?
        refseq: Sequence
        seq: Sequence
        yield '[\n'
        for idx, (refseq, seq) in enumerate(iterator):
            reports: str = postalign_rs.gene_reports_json(refseq.nas, seq.nas, genes, PositionFlag.TRIM_BY_SEQ)
            # minimap2 gets numbers as names, which come before the original ones
            name: str = seq.description if seq.header == str(seq.seqid) else seq.headerdesc
            head: str = dump_fields(
                {
                    'Name': name,
                    'Modifiers': [[str(mod) for mod in mods] for _, mods in seq.modifiers],
                }
            )
            tail: str = dump_fields({'Messages': [m.to_dict() for m in messages if m.seqid == seq.seqid]})
            if idx > 0:
                yield ',\n'
            yield f'  {{\n{head},\n    "GeneReports": {reports},\n{tail}\n  }}'
        yield '\n]\n'

    return processor
