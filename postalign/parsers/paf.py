from collections import defaultdict
from collections.abc import Iterable
from typing import TextIO

from pafpy import PafRecord, Strand  # type: ignore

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
    """populate unaligned region into reftext & seqtext

    For example, seq has NAs "ABC" not aligned to ref "DEFG" since
    they are too different. The three unaligned NAs are added as below:

    reftext: ...<ALIGNMENT_1>...DEF---...<ALIGNMENT_2>...
    seqtext: ...<ALIGNMENT_1>...---ABC...<ALIGNMENT_2>...

    The parameter `insert_close_to` determined if the unaligned region should
    be placed close to <ALIGNMENT_1> or <ALIGNMENT_2>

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
    seq: Sequence
    ref_start: int
    ref_end: int
    seq_start: int
    seq_end: int
    cigar_text: str
    refseq: Sequence = next(fasta.load(reference, seqtype, remove_gaps=True))
    seqs: Iterable[Sequence] = fasta.load(seqs_prior_alignment, seqtype, remove_gaps=True)

    pafstr_iter = (pafstr.strip() for pafstr in paffp)
    pafrec_iter = (PafRecord.from_str(pafstr) for pafstr in pafstr_iter if pafstr)
    paf_lookup: dict[str, set[tuple[int, int, int, int, str]]] = defaultdict(set)
    for pafrec in pafrec_iter:
        if pafrec.strand == Strand.Reverse:
            continue
        paf_lookup[pafrec.qname].add(
            (
                pafrec.tstart,
                pafrec.tend,
                pafrec.qstart,
                pafrec.qend,
                pafrec.tags['cg'].value,
            )
        )

    for seq in seqs:
        try:
            pafs: set[tuple[int, int, int, int, str]] = paf_lookup[str(seq.seqid)]
        except KeyError:
            # alignment for sequence is not found
            yield (
                refseq.push_seqtext([], modtext='error()', start_offset=0),
                seq.push_seqtext([], modtext='error()', start_offset=0),
            )
            continue
        if not pafs:
            # skip reverse strand alignment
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

            reftext, seqtext = cigar_obj.get_alignment(orig_reftext, orig_seqtext)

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
