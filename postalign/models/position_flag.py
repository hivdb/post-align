"""Flags of single positions."""

from enum import IntFlag


class PositionFlag(IntFlag):
    """How a position came into the alignment.

    ``UNALIGNED`` marks bases that the aligner left out and that were put next to the aligned ones.
    ``TRIM_BY_SEQ`` marks positions that ``save-json`` leaves out.
    """

    UNALIGNED = 0x10
    TRIM_BY_SEQ = 0x01
    NONE = 0x00
