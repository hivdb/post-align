"""CIGAR texts of pairwise alignments."""

import re

from ..models import NAPositionList

CIGAR_PATTERN = re.compile(r'(\d+)([MNDI=X])')


def _get_alignment(
    cigar: 'CIGAR', refseq: NAPositionList, seq: NAPositionList
) -> tuple[NAPositionList, NAPositionList]:
    num: int
    op: str
    aligned_refseq = NAPositionList()
    aligned_seq = NAPositionList()
    ref_offset: int = cigar.ref_start
    seq_offset: int = cigar.seq_start
    for num, op in cigar.cigar_tuple:
        if op == 'I':
            aligned_refseq.extend(NAPositionList.init_gaps(num))
        else:
            aligned_refseq.extend(refseq[ref_offset : ref_offset + num])
            ref_offset += num
        if op in ('D', 'N'):
            aligned_seq.extend(NAPositionList.init_gaps(num))
        else:
            aligned_seq.extend(seq[seq_offset : seq_offset + num])
            seq_offset += num
    if len(aligned_refseq) != len(aligned_seq):
        raise ValueError(f'it needs more bases than there are ({len(aligned_refseq)} and {len(aligned_seq)} columns)')

    return aligned_refseq, aligned_seq


class CIGAR:
    """An alignment, given by where it begins and by its operations.

    :ivar ref_start: number of reference positions before the alignment
    :ivar seq_start: number of bases before the alignment
    :ivar cigar_string: the text, such as ``40M3D77M``
    :ivar cigar_tuple: size and letter of each operation
    """

    ref_start: int
    seq_start: int
    cigar_string: str
    cigar_tuple: list[tuple[int, str]]

    def __init__(self: 'CIGAR', ref_start: int, seq_start: int, cigar_string: str) -> None:
        """Read a CIGAR text.

        :param ref_start: number of reference positions before the alignment
        :param seq_start: number of bases before the alignment
        :param cigar_string: operations ``M``, ``=``, ``X``, ``I``, ``D`` and ``N``
        :raises ValueError: if there are other operations
        """
        self.ref_start = ref_start
        self.seq_start = seq_start
        self.cigar_string = cigar_string
        if not re.fullmatch(rf'({CIGAR_PATTERN.pattern})*', cigar_string):
            raise ValueError(f'Unsupported CIGAR: {cigar_string!r}')
        self.cigar_tuple = [(int(num), op) for num, op in CIGAR_PATTERN.findall(cigar_string)]

    def get_cigar_string(self: 'CIGAR') -> str:
        """Return the CIGAR text."""
        return self.cigar_string

    def shrink_by_ref(self: 'CIGAR', keep_size: int) -> 'CIGAR':
        """Shorten the alignment at its end.

        :param keep_size: number of reference positions to keep
        :returns: the shorter alignment
        """
        new_string: str
        new_tuple: list[tuple[int, str]] = []
        remain_size: int = keep_size
        for num, op in self.cigar_tuple:
            if op == 'I':
                new_tuple.append((num, op))
            elif num < remain_size:
                new_tuple.append((num, op))
                remain_size -= num
            else:
                new_tuple.append((remain_size, op))
                break
        new_string = ''.join([f'{num}{op}' for num, op in new_tuple])
        return CIGAR(self.ref_start, self.seq_start, new_string)

    def get_alignment(
        self: 'CIGAR', refseq: NAPositionList, seq: NAPositionList
    ) -> tuple[NAPositionList, NAPositionList]:
        """Put the gaps into both sequences.

        :param refseq: the whole reference
        :param seq: the whole sequence
        :returns: the aligned parts of both, of the same length
        :raises ValueError: if the alignment is longer than the sequences
        """
        return _get_alignment(self, refseq, seq)

    def __repr__(self: 'CIGAR') -> str:
        """Text for debugging."""
        return f'<CIGAR {self.cigar_string!r} ref_start={self.ref_start!r} seq_start={self.seq_start!r}>'
