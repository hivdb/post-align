"""PAF files, the format of minimap2 for pairwise alignments."""

from collections import Counter, defaultdict
from collections.abc import Iterable
from typing import TextIO

from pafpy import MalformattedRecord, PafRecord, Strand  # type: ignore

from ..models import Message, MessageLevel, NAPositionList, PositionFlag, RefSeqPair, Sequence
from ..models.sequence import Position
from ..utils.cigar import CIGAR
from . import fasta
from .errors import InputError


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


def load_records(paffp: TextIO, refname: str) -> dict[str, set[Alignment]]:
    """Read the alignments of a PAF file by sequence name, except those of the reverse strand.

    :param paffp: the PAF file
    :param refname: name of the reference. It matters only if the file has several.
    :returns: the alignments to the reference
    :raises InputError: if a line is not PAF, if it has no CIGAR, or if none of
        several references is *refname*
    """
    lookup: dict[str, dict[str, set[Alignment]]] = defaultdict(lambda: defaultdict(set))
    for lineno, line in enumerate(paffp, 1):
        if not line.strip():
            continue
        try:
            pafrec: PafRecord = PafRecord.from_str(line.strip())
        except (MalformattedRecord, ValueError) as exc:
            raise InputError('PAF', f'Line {lineno} of the alignment file is not PAF: {exc}') from exc
        if pafrec.strand == Strand.Unmapped:
            continue
        # also a sequence with only reverse alignments is a known one
        alignments: set[Alignment] = lookup[pafrec.tname][pafrec.qname]
        if pafrec.strand == Strand.Reverse:
            continue
        if 'cg' not in (pafrec.tags or {}):
            raise InputError(
                'PAF',
                f'Line {lineno} of the alignment file has no "cg" tag; use option -c of minimap2 to add it',
            )
        alignments.add((pafrec.tstart, pafrec.tend, pafrec.qstart, pafrec.qend, pafrec.tags['cg'].value))
    if len(lookup) > 1 and refname not in lookup:
        raise InputError('PAF', f'The PAF file has {len(lookup)} references, and none of them is {refname!r}')
    return dict(next(iter(lookup.values())) if len(lookup) == 1 else lookup[refname])


def match_names(seqs: list[Sequence], records: dict[str, set[Alignment]]) -> list[str]:
    """Find out how the PAF file names each sequence: by its name, or by its number in the file.

    :param seqs: sequences prior to the alignment
    :param records: alignments by the name in the PAF file
    :returns: name in the PAF file of each sequence
    :raises InputError: if the names do not fit
    """
    names: list[str] = [seq.header.split(maxsplit=1)[0] for seq in seqs]
    if not records or not records.keys().isdisjoint(names):
        repeated: set[str] = {name for name, count in Counter(names).items() if count > 1 and name in records}
        if repeated:
            raise InputError(
                'PAF', f'More than one sequence has the name {min(repeated)!r}; give each its own name, and align again'
            )
        return names
    numbers: list[str] = [str(seq.seqid) for seq in seqs]
    if records.keys() <= set(numbers):
        return numbers
    raise InputError(
        'PAF',
        'The PAF file has none of the sequences given with -p/--seqs-prior-alignment. '
        f'It has {min(records)!r}, and the first sequence is {names[0] if names else None!r}',
    )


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
    :raises InputError: if the files do not fit together
    """
    seq: Sequence
    ref_start: int
    ref_end: int
    seq_start: int
    seq_end: int
    cigar_text: str
    refseq: Sequence = fasta.load_first(reference, seqtype)
    seqs: list[Sequence] = list(fasta.load(seqs_prior_alignment, seqtype, remove_gaps=True))

    records: dict[str, set[Alignment]] = load_records(paffp, refseq.header)
    for name, seq in zip(match_names(seqs, records), seqs, strict=True):
        pafs: set[Alignment] = records.get(name, set())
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
                raise InputError('PAF', f'The alignment of {name!r} does not fit the sequence: {exc}') from exc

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
