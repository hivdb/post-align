"""``save-fasta``: write the alignment as FASTA."""

from collections.abc import Iterable

import click

from ..cli import cli
from ..models import RefSeqPair, Sequence
from ..models.message import Message
from ..processor import Processor, output_processor


@cli.command('save-fasta')
@click.option(
    '--preserve-order',
    is_flag=True,
    help=('Write the reference where it is in the input, instead of at the begin'),
)
@click.option(
    '--modifiers/--no-modifiers',
    default=True,
    help=('Include/exclude modification steps (modifiers) in sequence headers'),
)
@click.option('--pairwise/--msa', default=False, help='Write the reference before each sequence, or only once')
def save_fasta(preserve_order: bool, modifiers: bool, pairwise: bool) -> Processor[Iterable[str]]:
    """Save the alignment as a FASTA file

    An insertion adds columns to one pair only. Use --pairwise if there can be any that the
    input does not have in all rows, as after codon-alignment.
    """

    @output_processor('save-fasta')
    def processor(iterator: Iterable[RefSeqPair], messages: list[Message]) -> Iterable[str]:
        # TODO: MSA remap?
        idx: int
        refseq: Sequence
        seq: Sequence
        for idx, (refseq, seq) in enumerate(iterator):
            if pairwise or (not preserve_order and idx == 0) or (preserve_order and refseq.seqid + 1 == seq.seqid):
                if modifiers:
                    yield f'>{refseq.header_with_modifiers}\n'
                else:
                    yield f'>{refseq.header}\n'
                yield f'{refseq.seqtext_as_str}\n'

            if modifiers:
                yield f'>{seq.header_with_modifiers}\n'
            else:
                yield f'>{seq.header}\n'
            yield f'{seq.seqtext_as_str}\n'

    return processor
