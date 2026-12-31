"""Processors, the steps of a pipeline.

A processor gets an iterable of :data:`~postalign.models.sequence.RefSeqPair`. An
*intermediate* processor returns such an iterable again, and an *output* processor returns
pieces of text. Create one with :func:`intermediate_processor` or :func:`output_processor`.
"""

from collections.abc import Callable, Iterable
from typing import Generic, NamedTuple, TypeVar

from .models import Message
from .models.sequence import RefSeqPair

ReturnType = TypeVar('ReturnType', Iterable[RefSeqPair], Iterable[str])


class CodonAlignmentParams(NamedTuple):
    """Arguments of one ``codon-alignment`` step.

    The field order is the one ``postalign_rs.codon_align_sam`` expects.
    """

    min_gap_distance: int
    window_size: int
    gap_placement_score: dict[int, dict[tuple[int, int], int]]
    ref_start: int
    ref_end: int


class Processor(Generic[ReturnType]):
    """A step of a pipeline: a function with the name of its command.

    :ivar command_name: the subcommand, such as ``save-fasta``
    :ivar is_output_command: whether it returns text
    :ivar codon_alignment_params: options of a ``codon-alignment`` step, which SAM input needs,
        because its steps run in Rust
    """

    command_name: str
    is_output_command: bool
    codon_alignment_params: CodonAlignmentParams | None
    _processor: Callable[[Iterable[RefSeqPair], list[Message]], ReturnType]

    def __init__(
        self,
        command_name: str,
        is_output_command: bool,
        processor: Callable[[Iterable[RefSeqPair], list[Message]], ReturnType],
        codon_alignment_params: CodonAlignmentParams | None = None,
    ) -> None:
        """Create a processor.

        :param command_name: name of the subcommand
        :param is_output_command: whether *processor* returns text
        :param processor: gets the pairs and the list of messages
        :param codon_alignment_params: options, if this is a ``codon-alignment`` step
        """
        self.command_name = command_name
        self.is_output_command = is_output_command
        self.codon_alignment_params = codon_alignment_params
        # XXX: use setattr to avoid mypy warning:
        # https://github.com/python/mypy/issues/2427
        self._processor = processor

    def __call__(self, iterator: Iterable[RefSeqPair], messages: list[Message]) -> ReturnType:
        """Run the step.

        :param iterator: pairs of the step before
        :param messages: warnings about the sequences; a step may add some
        :returns: new pairs, or the pieces of the output text
        """
        return self._processor(iterator, messages)  # type: ignore


def output_processor(
    command_name: str,
) -> Callable[
    [Callable[[Iterable[RefSeqPair], list[Message]], Iterable[str]]],
    Processor[Iterable[str]],
]:
    """Make a decorator that turns a function into an output processor.

    :param command_name: name of the subcommand
    :returns: the decorator
    """

    def wrapper(
        processor: Callable[[Iterable[RefSeqPair], list[Message]], Iterable[str]],
    ) -> Processor[Iterable[str]]:
        return Processor(command_name, True, processor)

    return wrapper


def intermediate_processor(
    command_name: str,
    codon_alignment_params: CodonAlignmentParams | None = None,
) -> Callable[
    [Callable[[Iterable[RefSeqPair], list[Message]], Iterable[RefSeqPair]]],
    Processor[Iterable[RefSeqPair]],
]:
    """Make a decorator that turns a function into an intermediate processor.

    :param command_name: name of the subcommand
    :param codon_alignment_params: options, if this is a ``codon-alignment`` step
    :returns: the decorator
    """

    def wrapper(
        processor: Callable[[Iterable[RefSeqPair], list[Message]], Iterable[RefSeqPair]],
    ) -> Processor[Iterable[RefSeqPair]]:
        return Processor(command_name, False, processor, codon_alignment_params)

    return wrapper
