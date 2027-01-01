"""The ``postalign`` command: reads an alignment and passes it through a chain of processors.

Each subcommand creates a :class:`~postalign.processor.Processor`. After the command line is
read, :func:`process_pipeline` loads the input and connects the processors.
"""

from collections.abc import Iterable
from typing import TextIO

import click

from .models import Message
from .models.sequence import NAPosition, RefSeqPair, Sequence
from .parsers import fasta, minimap2, msa, paf
from .processor import Processor

INPUT_FORMAT = ['MSA', 'PAF', 'MINIMAP2', 'SAM']


def reference_callback(ctx: click.Context, param: click.Option, value: str) -> TextIO | str:
    """Pre-process -r/--reference input"""
    if not param.name:
        raise click.BadParameter('Internal error (reference_callback:1)', ctx, param)
    retvalue: TextIO | str
    alignment_format: str = ctx.params['alignment_format']
    try:
        retvalue = open(value)  # noqa: SIM115
        if alignment_format == 'MSA':
            ref: Sequence = next(fasta.load(retvalue, seqtype=NAPosition))
            retvalue = ref.header
    except (KeyboardInterrupt, SystemExit):
        raise
    except Exception as exc:
        if alignment_format != 'MSA':
            raise click.BadOptionUsage(
                param.name,
                f'-r/--reference must provided as a file path if alignment is {alignment_format!r}',
                ctx,
            ) from exc
        retvalue = value
    return retvalue


def seqs_prior_alignment_callback(ctx: click.Context, param: click.Option, value: TextIO | None) -> TextIO | None:
    """Pre-process -p/--seqs-prior-alignment input"""
    if not param.name:
        raise click.BadParameter('Internal error (seqs_prior_alignment_callback:1)', ctx, param)
    alignment_format: str = ctx.params['alignment_format']
    if alignment_format in ('PAF',):
        if not value:
            raise click.BadOptionUsage(
                param.name,
                f'-p/--seqs-prior-alignment must provided for alignment format {alignment_format!r}',
            )
        return value
    elif value:
        click.echo(
            f'Warning: ignore -p/--seqs-prior-alignment for alignment format {alignment_format!r}',
            err=True,
        )
    return None


@click.group(chain=True, invoke_without_command=True)
@click.option(
    '-i',
    '--input-alignment',
    type=click.File('r'),
    required=True,
    help=('Input alignment file. Formats: {}'.format(', '.join(INPUT_FORMAT))),
)
@click.option(
    '-p',
    '--seqs-prior-alignment',
    type=click.File('r'),
    callback=seqs_prior_alignment_callback,
    help=("FASTA file with the sequences before the alignment; required by the format 'PAF'"),
)
@click.option('-o', '--output', type=click.File('w'), required=True, help='Output file')
@click.option(
    '-f',
    '--alignment-format',
    required=True,
    is_eager=True,
    type=click.Choice(INPUT_FORMAT, case_sensitive=False),
    help='Format of the input file',
)
@click.option(
    '-r',
    '--reference',
    type=str,
    required=True,
    callback=reference_callback,
    help=(
        'FASTA file, of which the first sequence is the reference. '
        "With -f/--alignment-format 'MSA', the reference is the row with the name of "
        'that sequence, and the name can also be given itself'
    ),
)
@click.option(
    '-n/-a',
    '--nucleotides/--amino-acids',
    default=True,
    help='The input sequences are nucleotides or amino acids; amino acids are not supported yet',
)
@click.option('-V/-q', '--verbose/--quiet', default=True, help='Verbose/quiet output')
@click.option('--enable-profile/--disable-profile', default=False, help='Enable cProfile')
@click.option(
    '--minimap2-opts',
    type=str,
    help=('More options for minimap2 (when -f is MINIMAP2)'),
)
@click.option(
    '--fix-misassembly/--no-fix-misassembly',
    default=False,
    help=(
        'Before the alignment, repair sequences of which parts are reverse complements or in the '
        'wrong order (when -f is MINIMAP2)'
    ),
)
def cli(
    input_alignment: TextIO,
    seqs_prior_alignment: TextIO | None,
    output: TextIO,
    alignment_format: str,
    reference: TextIO | str,
    nucleotides: bool,
    verbose: bool,
    enable_profile: bool,
    minimap2_opts: str,
    fix_misassembly: bool,
) -> None:
    """Refine an alignment.

    COMMANDs are applied in the order given. The last one must be an output command
    (save-...), and all others must not.
    """
    pass


def call_processors(
    processors: list[Processor], iterator: Iterable[RefSeqPair], messages: list[Message]
) -> Iterable[str]:
    """Connect the processors, each to the result of the one before.

    :param processors: intermediate processors, and an output processor at the end
    :param iterator: pairs of the reference and a sequence aligned to it
    :param messages: warnings about the sequences, which the output may include
    :returns: pieces of the output text
    """
    processor: Processor[Iterable[RefSeqPair]]
    for processor in processors[:-1]:
        iterator = processor(iterator, messages)
    last_processor: Processor[Iterable[str]] = processors[-1]
    return last_processor(iterator, messages)


def check_processors(processors: list[Processor]) -> None:
    """Check that the last processor, and no other, is an output command.

    :param processors: processors in the order of the command line
    :raises click.ClickException: if there is none, or if the order is wrong
    """
    if not processors:
        raise click.ClickException('No processor is specified')
    last_processor: Processor = processors[-1]
    if not last_processor.is_output_command:
        raise click.ClickException(f'The last pipeline command {last_processor.command_name!r} is not an output method')
    extra_output_commands: list[str] = []
    for processor in processors[:-1]:
        if processor.is_output_command:
            extra_output_commands.append(processor.command_name)
    if extra_output_commands:
        raise click.ClickException(
            'Following pipeline command(s) are output methods: {}'.format(', '.join(extra_output_commands))
        )


@cli.result_callback()
def process_pipeline(
    processors: list[Processor],
    input_alignment: TextIO,
    seqs_prior_alignment: TextIO | None,
    output: TextIO,
    alignment_format: str,
    reference: TextIO | str,
    nucleotides: bool,
    verbose: bool,
    enable_profile: bool,
    minimap2_opts: str,
    fix_misassembly: bool,
) -> None:
    """Load the input, run the processors, and write the output.

    :param processors: what the subcommands returned
    :param input_alignment: file of ``-i``
    :param seqs_prior_alignment: file of ``-p``, only for PAF
    :param output: file of ``-o``
    :param alignment_format: one of ``INPUT_FORMAT``
    :param reference: FASTA file, or for an MSA the name of a row
    :param nucleotides: must be true, amino acids are not supported yet
    :param verbose: print the number of reads (SAM only)
    :param enable_profile: print the profile of the run
    :param minimap2_opts: more options for minimap2, separated by spaces
    :param fix_misassembly: repair parts in the wrong direction or order before the alignment
    :raises click.ClickException: if options do not fit together
    """
    seqtype: type[NAPosition] = NAPosition
    iterator: Iterable[RefSeqPair]
    check_processors(processors)
    messages: list[Message] = []

    if not nucleotides:
        raise click.ClickException('Amino acid sequences is not yet supported (--amino-acids)')

    if alignment_format == 'SAM':
        from .processors.save_sam import process_sam

        if isinstance(reference, str):
            raise click.ClickException('-r/--reference must be a FASTA file')
        process_sam(processors, input_alignment, output, reference, verbose)
        return

    if processors[-1].command_name in ('save-sam', 'save-codfreq'):
        raise click.ClickException(f"{processors[-1].command_name} only works with -f/--alignment-format 'SAM'")

    if isinstance(reference, str):
        if alignment_format == 'MSA':
            iterator = msa.load(input_alignment, reference, seqtype)
    elif alignment_format == 'PAF' and seqs_prior_alignment:
        iterator = paf.load(input_alignment, seqs_prior_alignment, reference, seqtype, messages)
    elif alignment_format == 'MINIMAP2':
        minimap2_execute = ['minimap2']
        if minimap2_opts:
            minimap2_execute.extend(minimap2_opts.split())
        iterator = minimap2.load(
            input_alignment,
            reference,
            seqtype,
            messages,
            minimap2_execute=minimap2_execute,
            fix_misassembly=fix_misassembly,
        )
    else:
        raise click.ClickException(f'Unsupport alignment format: {alignment_format}')

    if enable_profile:
        import cProfile
        import pstats

        with cProfile.Profile() as profile:
            for partial in call_processors(processors, iterator, messages):
                output.write(partial)
            ps = pstats.Stats(profile)
            ps.print_stats()
    else:
        for partial in call_processors(processors, iterator, messages):
            output.write(partial)
