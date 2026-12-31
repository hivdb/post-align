"""Rust-accelerated codon alignment.

Thin wrapper around ``postalign_rs.codon_align``.  It exposes the same
``codon_align`` API as the pure-Python backend in ``codon_alignment`` so the
two are interchangeable.  Short reads (``save-sam``) use the same Rust core.
"""

import postalign_rs

from ..models import RefSeqPair, Sequence


def codon_align(
    refseq: Sequence,
    seq: Sequence,
    min_gap_distance: int,
    window_size: int,
    gap_placement_score: dict[int, dict[tuple[int, int], int]],
    ref_start: int,
    ref_end: int,
) -> RefSeqPair:
    """Perform codon-aware gap realignment via the Rust backend.

    :param refseq: Reference ``Sequence`` object.
    :param seq: Target ``Sequence`` object.
    :param min_gap_distance: Merge gaps within this NA distance.
    :param window_size: Flanking codons used during gap search.
    :param gap_placement_score: ``{gap_type: {(pos, size): score}}`` map.
    :param ref_start: First reference position (1-based, inclusive).
    :param ref_end: Last reference position (1-based, inclusive).
    :returns: Updated ``(refseq, seq)`` pair with codon-aligned gaps.
    """
    result = postalign_rs.codon_align(
        refseq.nas,
        seq.nas,
        min_gap_distance,
        window_size,
        gap_placement_score,
        ref_start,
        ref_end,
    )

    if result is None:
        return refseq, seq

    refnas, seqnas = result
    modtext = f'codonalign({ref_start},{ref_end})'
    return refseq.push_seqtext(refnas, modtext, 0), seq.push_seqtext(seqnas, modtext, 0)
