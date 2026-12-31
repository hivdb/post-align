"""Warnings about single sequences, for the ``Messages`` of ``save-json``."""

from enum import Enum


class MessageLevel(Enum):
    """How serious a message is."""

    INFO = 0
    WARNING = 1
    ERROR = 2


class Message:
    """Something that the user should know about a sequence.

    :ivar seqid: number of the sequence in the input, from 1
    :ivar level: how serious it is
    :ivar message: the text
    """

    def __init__(self, seqid: int, level: MessageLevel, message: str):
        """Create a message.

        :param seqid: number of the sequence in the input, from 1
        :param level: how serious it is
        :param message: the text
        """
        self.seqid = seqid
        self.level = level
        self.message = message

    def __str__(self) -> str:
        """Level, sequence number and text."""
        return f'[{self.level.name}] {self.seqid}:{self.message}'

    def __repr__(self) -> str:
        """Text for debugging."""
        return f'<Message {self}>'

    def to_dict(self) -> dict[str, str]:
        """Return the object that ``save-json`` writes."""
        return {'level': self.level.name, 'message': self.message}
