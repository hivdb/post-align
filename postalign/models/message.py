"""Warnings about single sequences, for the ``Messages`` of ``save-json``."""

from enum import Enum
from typing import NamedTuple


class MessageLevel(Enum):
    """How serious a message is."""

    INFO = 0
    WARNING = 1
    ERROR = 2


class SequencePart(NamedTuple):
    """A part of a sequence that was repaired before the alignment.

    :ivar start: first base in the original sequence, from 1
    :ivar end: last base in the original sequence
    :ivar reverse: the part was replaced by its reverse complement
    """

    start: int
    end: int
    reverse: bool


# what ``save-json`` writes
JSONMessage = dict[str, str | list[dict[str, int | bool]]]


class Message:
    """Something that the user should know about a sequence.

    :ivar seqid: number of the sequence in the input, from 1
    :ivar level: how serious it is
    :ivar message: the text
    :ivar parts: if the sequence was repaired, all its parts in their new order
    """

    def __init__(self, seqid: int, level: MessageLevel, message: str, parts: list[SequencePart] | None = None):
        """Create a message.

        :param seqid: number of the sequence in the input, from 1
        :param level: how serious it is
        :param message: the text
        :param parts: if the sequence was repaired, all its parts in their new order
        """
        self.seqid = seqid
        self.level = level
        self.message = message
        self.parts: list[SequencePart] = parts or []

    def __str__(self) -> str:
        """Level, sequence number and text."""
        return f'[{self.level.name}] {self.seqid}:{self.message}'

    def __repr__(self) -> str:
        """Text for debugging."""
        return f'<Message {self}>'

    def to_dict(self) -> JSONMessage:
        """Return the object that ``save-json`` writes; it has ``parts`` only if the sequence was repaired."""
        data: JSONMessage = {'level': self.level.name, 'message': self.message}
        if self.parts:
            data['parts'] = [part._asdict() for part in self.parts]
        return data
