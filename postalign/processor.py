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


class Processor(Generic[ReturnType]):  # noqa: UP046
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
        self.command_name = command_name
        self.is_output_command = is_output_command
        self.codon_alignment_params = codon_alignment_params
        # XXX: use setattr to avoid mypy warning:
        # https://github.com/python/mypy/issues/2427
        self._processor = processor

    def __call__(self, iterator: Iterable[RefSeqPair], messages: list[Message]) -> ReturnType:
        return self._processor(iterator, messages)  # type: ignore


def output_processor(
    command_name: str,
) -> Callable[
    [Callable[[Iterable[RefSeqPair], list[Message]], Iterable[str]]],
    Processor[Iterable[str]],
]:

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

    def wrapper(
        processor: Callable[[Iterable[RefSeqPair], list[Message]], Iterable[RefSeqPair]],
    ) -> Processor[Iterable[RefSeqPair]]:
        return Processor(command_name, False, processor, codon_alignment_params)

    return wrapper
