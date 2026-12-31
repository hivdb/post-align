"""Sequences of which parts were joined in the wrong direction or order.

Some submitted sequences are joined from several fragments, of which one is still a reverse
complement, or which are in the wrong order. An alignment of such a sequence loses the wrong parts,
or aligns them by force. This module finds the parts from alignments of both strands, and puts them
right.
"""

from collections import Counter
from collections.abc import Iterable
from typing import NamedTuple

from pafpy import MalformattedRecord, PafRecord, Strand  # type: ignore

from ..models import Message, MessageLevel, SequencePart
from .errors import InputError

# Stricter than what is good for the final alignment: a longer k-mer and a low Z-drop end an
# alignment where a part begins that does not fit, instead of aligning it by force. The low scores
# (-s, -m, -n) are for short parts.
MINIMAP2_OPTS = [
    *('-k', '10', '-w', '3', '-z', '100,50', '-s', '40', '-m', '20', '-n', '2'),
    *('--score-N', '0', '--secondary', 'no', '--no-long-join'),
]
# aligned bases that are the same as in the reference; shorter alignments can be chance
MIN_MATCHES = 60
# a region of the reference is a repeat if words of this length are in it more than once
REPEAT_SIZE = 20
COMPLEMENT = str.maketrans('ACGTURYMKBDHVacgturymkbdhv', 'TGCAAYRKMVHDBtgcaayrkmvhdb')


class Hit(NamedTuple):
    """An alignment of a sequence, on either strand; positions begin at 0, without the end."""

    seq_start: int
    seq_end: int
    ref_start: int
    ref_end: int
    reverse: bool
    matches: int


class Part(NamedTuple):
    """A part of a sequence, and where it is in the reference."""

    seq_start: int
    seq_end: int
    ref_start: int
    ref_end: int
    reverse: bool


def load_hits(paflines: Iterable[str]) -> dict[str, list[Hit]]:
    """Read the alignments of both strands.

    :param paflines: lines of a PAF file
    :returns: alignments by sequence name
    :raises InputError: if a line is not PAF
    """
    hits: dict[str, list[Hit]] = {}
    for lineno, line in enumerate(paflines, 1):
        try:
            rec: PafRecord = PafRecord.from_str(line.strip())
        except (MalformattedRecord, ValueError) as exc:
            raise InputError('PAF', f'Line {lineno} of the alignment file is not PAF: {exc}') from exc
        if rec.strand != Strand.Unmapped:
            hits.setdefault(rec.qname, []).append(
                Hit(rec.qstart, rec.qend, rec.tstart, rec.tend, rec.strand == Strand.Reverse, rec.mlen)
            )
    return hits


def overlap(start1: int, end1: int, start2: int, end2: int) -> int:
    """Number of positions that two ranges share"""
    return max(0, min(end1, end2) - max(start1, start2))


def find_repeats(reftext: str) -> list[int]:
    """Find regions that the reference has more than once, such as the LTRs of HIV-1.

    :param reftext: the reference
    :returns: for each position from 0 to the end, the number of repeated bases before it
    """
    reftext = reftext.upper()
    words: list[str] = [reftext[idx : idx + REPEAT_SIZE] for idx in range(len(reftext) - REPEAT_SIZE + 1)]
    counts: Counter[str] = Counter(words)
    totals: list[int] = [0]
    repeat_end: int = 0
    for idx in range(len(reftext)):
        if idx < len(words) and counts[words[idx]] > 1:
            repeat_end = idx + REPEAT_SIZE
        totals.append(totals[-1] + (idx < repeat_end))
    return totals


def remove_repeats(hits: list[Hit], repeats: list[int]) -> list[Hit]:
    """Leave out alignments to repeats, which say nothing about the order.

    :param hits: all alignments of the sequence
    :param repeats: from :func:`find_repeats`
    :returns: the other alignments, or all if there is no other
    """
    return [
        hit for hit in hits if (repeats[hit.ref_end] - repeats[hit.ref_start]) * 2 < hit.ref_end - hit.ref_start
    ] or hits


def select_hits(hits: list[Hit]) -> list[Hit]:
    """Keep the best alignment of each region of a sequence.

    :param hits: all alignments of the sequence
    :returns: alignments in the order of the sequence, which overlap by less than a half
    """
    kept: list[Hit] = []
    for hit in sorted(hits, key=lambda hit: hit.matches, reverse=True):
        shared = sum(overlap(hit.seq_start, hit.seq_end, other.seq_start, other.seq_end) for other in kept)
        if hit.matches >= MIN_MATCHES and shared * 2 < hit.seq_end - hit.seq_start:
            kept.append(hit)
    return sorted(kept)


def is_continued(part: Part, hit: Hit) -> bool:
    """Tell if an alignment goes on where the part before it ends.

    :param part: the part before
    :param hit: the next alignment in the sequence
    :returns: false if the direction or the order is different
    """
    if part.reverse != hit.reverse:
        return False
    if hit.ref_start <= part.ref_start if hit.reverse else hit.ref_start >= part.ref_start:
        return True
    # the same region again is a repeat, not a wrong order
    shared = overlap(part.ref_start, part.ref_end, hit.ref_start, hit.ref_end)
    return shared * 2 >= min(part.ref_end - part.ref_start, hit.ref_end - hit.ref_start)


def find_parts(hits: list[Hit], seqtext: str) -> list[Part]:
    """Find the parts of a sequence that must be turned around or moved.

    A border between two parts is in the middle of the bases that neither or both of them align.

    :param hits: alignments of the sequence, on both strands
    :param seqtext: the sequence without gaps
    :returns: all parts in the order of the reference; empty if the sequence is fine as it is
    """
    kept: list[Hit] = select_hits(hits)
    parts: list[Part] = []
    start: int = 0
    for idx, hit in enumerate(kept):
        end: int = len(seqtext)
        if idx + 1 < len(kept):
            following: Hit = kept[idx + 1]
            end = max(start, (hit.seq_end + following.seq_start) // 2)
            # N's between two parts belong to the forward one, which keeps them between both
            if following.reverse and not hit.reverse:
                while end < following.seq_start and seqtext[end] in 'Nn':
                    end += 1
            else:
                while end > max(start, hit.seq_end) and seqtext[end - 1] in 'Nn':
                    end -= 1
        if parts and is_continued(parts[-1], hit):
            prev: Part = parts[-1]
            parts[-1] = Part(
                prev.seq_start, end, min(prev.ref_start, hit.ref_start), max(prev.ref_end, hit.ref_end), hit.reverse
            )
        else:
            parts.append(Part(start, end, hit.ref_start, hit.ref_end, hit.reverse))
        start = end
    if len(parts) == 1 and not parts[0].reverse:
        return []
    return sorted(parts, key=lambda part: (part.ref_start, part.ref_end))


def join_parts(seqtext: str, parts: list[Part]) -> str:
    """Join the parts of a sequence in the given order.

    :param seqtext: the sequence without gaps
    :param parts: the parts, of which reverse ones are turned into their reverse complement
    :returns: the repaired sequence, as long as before
    """
    return ''.join(
        seqtext[part.seq_start : part.seq_end].translate(COMPLEMENT)[::-1]
        if part.reverse
        else seqtext[part.seq_start : part.seq_end]
        for part in parts
    )


def create_message(seqid: int, parts: list[Part]) -> Message:
    """Describe what was changed.

    :param seqid: number of the sequence in the input, from 1
    :param parts: the parts in their new order
    :returns: a warning, or an information if the whole sequence was a reverse complement
    """
    seqparts: list[SequencePart] = [SequencePart(part.seq_start + 1, part.seq_end, part.reverse) for part in parts]
    if len(parts) == 1:
        return Message(
            seqid, MessageLevel.INFO, 'The sequence is a reverse complement, and was turned around.', seqparts
        )
    texts: list[str] = []
    turned: list[str] = [f'{start}-{end}' for start, end, reverse in sorted(seqparts) if reverse]
    if turned:
        texts.append(f'bases {", ".join(turned)} are reverse complements')
    if seqparts != sorted(seqparts):
        order: str = ', '.join(f'{start}-{end}' for start, end, _ in seqparts)
        texts.append(f'the order must be {order}')
    return Message(
        seqid,
        MessageLevel.WARNING,
        f'Parts of the sequence are not joined correctly: {", and ".join(texts)}. '
        'The sequence was repaired before the alignment.',
        seqparts,
    )
