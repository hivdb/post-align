"""PAF files, the format of minimap2 for pairwise alignments."""

from collections import Counter, defaultdict
from collections.abc import Iterable
from operator import eq
from typing import NamedTuple, TextIO

import click
from pafpy import MalformattedRecord, PafRecord, Strand  # type: ignore

from ..models import Message, MessageLevel, NAPositionList, PositionFlag, RefSeqPair, Sequence
from ..models.sequence import Position
from ..utils.cigar import CIGAR
from . import fasta


def insert_unaligned_region(
    reftext: NAPositionList,
    seqtext: NAPositionList,
    orig_seqtext: NAPositionList,
    align1_ref_end: int,
    align1_seq_end: int,
    align2_ref_start: int,
    align2_seq_start: int,
    insert_close_to: int = 1,
) -> None:
    """Put bases that the aligner left out between two alignments.

    For example, the bases ``ABC`` are not aligned to ``DEFG`` of the reference, because they
    are too different. The result is::

        reftext: ...<ALIGNMENT_1>...DEF---G...<ALIGNMENT_2>...
        seqtext: ...<ALIGNMENT_1>...---ABC-...<ALIGNMENT_2>...

    :param reftext: aligned reference, which is changed
    :param seqtext: aligned sequence, which is changed
    :param orig_seqtext: the whole sequence without gaps
    :param align1_ref_end: end of the first alignment in the reference
    :param align1_seq_end: end of the first alignment in the sequence
    :param align2_ref_start: start of the second alignment in the reference
    :param align2_seq_start: start of the second alignment in the sequence
    :param insert_close_to: 1 or 2, the alignment that the bases should be close to
    """
    unaligned_ref_size: int = align2_ref_start - align1_ref_end
    unaligned_seq_size: int = align2_seq_start - align1_seq_end
    offset: int = min(unaligned_ref_size, unaligned_seq_size)
    if insert_close_to == 2:
        offset = unaligned_ref_size - offset

    if unaligned_seq_size < 0:
        # sequence is incorrectly concatenated (e.g. PR/RT switched);
        # return to avoid further damaged alignment
        return
    if unaligned_ref_size == 0 and unaligned_seq_size == 0:
        return

    insert_at: int = align1_ref_end + offset
    reftext.splice(insert_at, insert_at, NAPositionList.init_gaps(unaligned_seq_size))

    unaligneds: NAPositionList = orig_seqtext[align1_seq_end:align2_seq_start]
    unaligneds.set_flag(PositionFlag.UNALIGNED)
    seqtext.splice(insert_at, insert_at, unaligneds)


# reference start and end, sequence start and end, and CIGAR
Alignment = tuple[int, int, int, int, str]


class Record(NamedTuple):
    """A line of a PAF file."""

    alignment: Alignment
    #: length of the whole sequence
    seq_size: int
    #: number of bases that are the same as in the reference
    num_matches: int
    is_secondary: bool


def load_records(paffp: TextIO, refname: str) -> dict[str, list[Record]]:
    """Read the alignments of a PAF file by sequence name, except those of the reverse strand.

    :param paffp: the PAF file
    :param refname: name of the reference. It matters only if the file has several.
    :returns: the alignments to the reference
    :raises click.ClickException: if a line is not PAF, if it has no CIGAR, or if none of
        several references is *refname*
    """
    lookup: dict[str, dict[str, list[Record]]] = defaultdict(lambda: defaultdict(list))
    for lineno, line in enumerate(paffp, 1):
        if not line.strip():
            continue
        try:
            pafrec: PafRecord = PafRecord.from_str(line.strip())
        except (MalformattedRecord, ValueError) as exc:
            raise click.ClickException(f'Line {lineno} of the alignment file is not PAF: {exc}') from exc
        if pafrec.strand == Strand.Unmapped:
            continue
        # also a sequence with only reverse alignments is a known one
        found: list[Record] = lookup[pafrec.tname][pafrec.qname]
        if pafrec.strand == Strand.Reverse:
            continue
        if 'cg' not in (pafrec.tags or {}):
            raise click.ClickException(
                f'Line {lineno} of the alignment file has no "cg" tag; use option -c of minimap2 to add it'
            )
        alignment = (pafrec.tstart, pafrec.tend, pafrec.qstart, pafrec.qend, pafrec.tags['cg'].value)
        is_secondary = 'tp' in pafrec.tags and pafrec.tags['tp'].value in 'Ss'
        found.append(Record(alignment, pafrec.qlen, pafrec.mlen, is_secondary))
    if len(lookup) > 1 and refname not in lookup:
        raise click.ClickException(f'The PAF file has {len(lookup)} references, and none of them is {refname!r}')
    return dict(next(iter(lookup.values())) if len(lookup) == 1 else lookup[refname])


def count_matches(refseq: Sequence, seq: Sequence, alignment: Alignment) -> int:
    """Count the bases that are the same as in the reference.

    :param refseq: the reference
    :param seq: the sequence without gaps
    :param alignment: how they are aligned
    :returns: the number of bases, or -1 if the alignment does not fit the sequences
    """
    ref_start, _, seq_start, _, cigar_text = alignment
    try:
        reftext, seqtext = CIGAR(ref_start, seq_start, cigar_text).get_alignment(refseq.nas, seq.nas)
    except ValueError:
        return -1
    return sum(map(eq, reftext.as_bytes().upper(), seqtext.as_bytes().upper()))


def is_overlapping(record: Record, other: Record) -> bool:
    """Tell if two alignments share more than half of the bases of the shorter one."""
    (_, _, start1, end1, _), (_, _, start2, end2, _) = record.alignment, other.alignment
    return 2 * (min(end1, end2) - max(start1, start2)) > min(end1 - start1, end2 - start2)


def follow_order(records: list[Record], candidates: list[list[int]], num_seqs: int) -> list[int] | None:
    """Choose a sequence for each alignment, if both are in the same order.

    Of all choices, take the one with the fewest sequences without an alignment, and with the
    fewest bases that are aligned again.

    :param records: alignments
    :param candidates: for each alignment, the sequences that it can belong to, in their order
    :param num_seqs: number of sequences
    :returns: the sequence of each alignment, or ``None`` if the order is not the same
    """
    # for each sequence that the alignment can belong to: the lowest cost, and the sequence before
    steps: list[dict[int, tuple[int, int]]] = []
    costs: dict[int, tuple[int, int]] = {-1: (0, -1)}
    for i, (record, indices) in enumerate(zip(records, candidates, strict=True)):
        repeats = i > 0 and not record.is_secondary and is_overlapping(record, records[i - 1])
        earlier = sorted(costs, reverse=True)
        best: tuple[int, int] | None = None  # cost without the sequences left out after it
        new_costs: dict[int, tuple[int, int]] = {}
        for idx in indices:
            while earlier and earlier[-1] < idx:
                prev = earlier.pop()
                option = (costs[prev][0] - prev - 1, prev)
                best = option if best is None else min(best, option)
            options = [(best[0] + idx, best[1])] if best else []
            if idx in costs:
                options.append((costs[idx][0] + repeats, idx))
            if options:
                new_costs[idx] = min(options)
        if not new_costs:
            return None
        steps.append(new_costs)
        costs = new_costs
    choice = min(costs, key=lambda idx: (costs[idx][0] + num_seqs - 1 - idx, idx))
    choices: list[int] = []
    for step in reversed(steps):
        choices.append(choice)
        choice = step[choice][1]
    return choices[::-1]


def share_records(refseq: Sequence, seqs: list[Sequence], records: list[Record]) -> list[set[Alignment]]:
    """Find out which alignment is of which sequence, if the sequences have the same name.

    An alignment can only belong to a sequence that has the length and the number of matches in
    the PAF file. If there are several, the order of the file tells which one: aligners keep the
    order of the sequences, but a sequence can have several alignments, or none.

    :param refseq: the reference
    :param seqs: sequences with the same name
    :param records: alignments with that name, in the order of the file
    :returns: alignments of each sequence
    :raises click.ClickException: if it cannot be found out
    """
    name: str = seqs[0].header
    candidates: list[list[int]] = []
    for record in records:
        distances: dict[int, int] = {}
        for idx, seq in enumerate(seqs):
            if len(seq) == record.seq_size:
                num_matches = count_matches(refseq, seq, record.alignment)
                if num_matches >= 0:
                    distances[idx] = abs(num_matches - record.num_matches)
        if not distances:
            raise click.ClickException(f'An alignment of {name!r} fits none of the sequences with this name')
        best = min(distances.values())
        candidates.append([idx for idx, distance in distances.items() if distance == best])

    choices: list[int] | None = follow_order(records, candidates, len(seqs))
    if choices is None:
        # the file is sorted in another way
        if any(len(indices) > 1 for indices in candidates):
            raise click.ClickException(
                f'{len(seqs)} sequences have the name {name!r}, and the PAF file is not in their order; '
                'use different names, or do not sort the file'
            )
        choices = [idx for (idx,) in candidates]
    results: list[set[Alignment]] = [set() for _ in seqs]
    for idx, record in zip(choices, records, strict=True):
        results[idx].add(record.alignment)
    return results


def match_records(refseq: Sequence, seqs: list[Sequence], records: dict[str, list[Record]]) -> list[set[Alignment]]:
    """Find the alignments of each sequence, by its name or by its number in the file.

    :param refseq: the reference
    :param seqs: sequences prior to the alignment
    :param records: alignments by the name in the PAF file
    :returns: alignments of each sequence
    :raises click.ClickException: if the names do not fit
    """
    names: list[str] = [seq.header.split(maxsplit=1)[0] for seq in seqs]
    if records and records.keys().isdisjoint(names):
        names = [str(seq.seqid) for seq in seqs]
        if not records.keys() <= set(names):
            raise click.ClickException('The PAF file has none of the sequences given with -p/--seqs-prior-alignment')
    results: list[set[Alignment]] = [{record.alignment for record in records.get(name, [])} for name in names]
    for repeated in [name for name, count in Counter(names).items() if count > 1 and name in records]:
        indices = [idx for idx, name in enumerate(names) if name == repeated]
        shared = share_records(refseq, [seqs[idx] for idx in indices], records[repeated])
        for idx, alignments in zip(indices, shared, strict=True):
            results[idx] = alignments
    return results


def range_mask(start: int, end: int) -> int:
    """Set of the integers in ``range(start, end)``, as the bits of an int"""
    return ((1 << (end - start)) - 1) << start


def load(
    paffp: TextIO,
    seqs_prior_alignment: TextIO,
    reference: TextIO,
    seqtype: type[Position],
    messages: list[Message],
) -> Iterable[RefSeqPair]:
    """Read a PAF file as pairs of the reference and each sequence.

    Alignments of a sequence are joined, from the end of the reference to its begin. One that
    aligns bases or reference positions again is left out or shortened, with a warning. Bases
    between two alignments, and at both ends, are kept next to the aligned ones.

    :param paffp: the PAF file, with a ``cg`` tag in each line
    :param seqs_prior_alignment: FASTA file with the sequences
    :param reference: FASTA file, of which the first sequence is the reference
    :param seqtype: type of the positions, ``NAPosition``
    :param messages: list to add warnings to
    :returns: a pair for each sequence, both empty if the sequence is not aligned
    :raises click.ClickException: if the files do not fit together
    """
    seq: Sequence
    ref_start: int
    ref_end: int
    seq_start: int
    seq_end: int
    cigar_text: str
    refseq: Sequence = fasta.load_first(reference, seqtype)
    seqs: list[Sequence] = list(fasta.load(seqs_prior_alignment, seqtype, remove_gaps=True))

    pafs: set[Alignment]
    records: dict[str, list[Record]] = load_records(paffp, refseq.header)
    for seq, pafs in zip(seqs, match_records(refseq, seqs, records), strict=True):
        if not pafs:
            # not aligned, or only to the reverse strand
            yield (
                refseq.push_seqtext([], modtext='error()', start_offset=0),
                seq.push_seqtext([], modtext='error()', start_offset=0),
            )
            continue
        orig_reftext: NAPositionList = refseq.nas
        orig_seqtext: NAPositionList = seq.nas
        final_reftext: NAPositionList = orig_reftext[:]
        final_seqtext: NAPositionList = NAPositionList.init_gaps(len(final_reftext))
        prev_ref_start: int = len(refseq)
        prev_seq_start: int = len(seq)
        ref_paf_params: list[str] = []
        seq_paf_params: list[str] = []
        scanned_ref_range: int = 0
        scanned_seq_range: int = 0
        for ref_start, ref_end, seq_start, seq_end, cigar_text in sorted(
            pafs, key=lambda x: (x[1], x[0]), reverse=True
        ):
            # scan PAF from end to begining

            is_shrunken: bool = False
            cigar_obj: CIGAR = CIGAR(ref_start, seq_start, cigar_text)

            # deal with alignment overlaps
            ref_range = range_mask(ref_start, ref_end)
            seq_range = range_mask(seq_start, seq_end)

            if seq_range & scanned_seq_range:
                # same sequence is aligned again partially/fully, skip but warn
                messages.append(
                    Message(
                        seq.seqid,
                        MessageLevel.WARNING,
                        f'Alignment of {seq_start}-{seq_end} to reference '
                        f'region {ref_start}-{ref_end} is omitted, '
                        'since the SEQ has already been aligned.',
                    )
                )
                continue

            if ref_range & scanned_ref_range:
                # same reference is aligned again partially/fully
                ref_range &= ~scanned_ref_range
                if not ref_range:
                    # whole ref_range has already been aligned previously,
                    # skip but warn
                    messages.append(
                        Message(
                            seq.seqid,
                            MessageLevel.WARNING,
                            f'Alignment of {seq_start}-{seq_end} to reference '
                            f'region {ref_start}-{ref_end} is omitted, '
                            'since the REF has already been aligned.',
                        )
                    )
                    continue
                else:
                    # shrink the ref_end to the max scanned position;
                    # note this also shrink the cigar.
                    # also leave a warning message for the user
                    messages.append(
                        Message(
                            seq.seqid,
                            MessageLevel.WARNING,
                            f'Alignment of {seq_start}-{seq_end} to reference '
                            f'region {ref_start}-{ref_end} is partially omitted, '
                            'since the REF has already been aligned.',
                        )
                    )
                    is_shrunken = True
                    ref_end = ref_range.bit_length()
                    cigar_obj = cigar_obj.shrink_by_ref(ref_end - ref_start)
                    cigar_text = cigar_obj.get_cigar_string()

            scanned_ref_range |= ref_range
            scanned_seq_range |= seq_range

            try:
                reftext, seqtext = cigar_obj.get_alignment(orig_reftext, orig_seqtext)
            except ValueError as exc:
                raise click.ClickException(f'The alignment of {seq.header!r} does not fit the sequence: {exc}') from exc

            if is_shrunken:
                seq_end = seq_start + seqtext.count_nongaps()

            ref_paf_params.append(f'{ref_start},{ref_end},{cigar_text}')
            seq_paf_params.append(f'{seq_start},{seq_end},{cigar_text}')

            insert_unaligned_region(
                final_reftext,
                final_seqtext,
                orig_seqtext,
                ref_end,
                seq_end,
                prev_ref_start,
                prev_seq_start,
            )

            prev_ref_start = ref_start
            prev_seq_start = seq_start

            final_reftext.splice(ref_start, ref_end, reftext)
            final_seqtext.splice(ref_start, ref_end, seqtext)

        insert_unaligned_region(
            final_reftext,
            final_seqtext,
            orig_seqtext,
            0,
            0,
            prev_ref_start,
            prev_seq_start,
            2,
        )

        # Mask positions that has been aligned but repeated used as
        # unaligned. This is typically happened when sequence was
        # incorrectly concatenated. e.g. RT + PR
        final_seqtext.mask_repeated(PositionFlag.UNALIGNED)

        yield (
            refseq.push_seqtext(
                final_reftext,
                modtext='paf({})'.format(';'.join(ref_paf_params)),
                start_offset=ref_start,
            ),
            seq.push_seqtext(
                final_seqtext,
                modtext='paf({})'.format(';'.join(seq_paf_params)),
                start_offset=seq_start,
            ),
        )
