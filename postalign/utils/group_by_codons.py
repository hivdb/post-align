"""Split an alignment into codons of the reference."""

from ..models import NAPosition
from ..models.na_position import NAPositionList


def group_by_codons(
    refnas: list[NAPosition], seqnas: list[NAPosition]
) -> tuple[list[list[NAPosition]], list[list[NAPosition]]]:
    """Split a pair into codons. Each begins at a reference base; insertions belong to the codon before.

    :param refnas: the reference, beginning with a codon
    :param seqnas: the sequence aligned to it
    :returns: the codons of both
    """
    refcodons: list[list[NAPosition]] = []
    seqcodons: list[list[NAPosition]] = []
    lastrefcodon: list[NAPosition] | None = None
    lastseqcodon: list[NAPosition] | None = None
    bp = -1
    for refna, seqna in zip(refnas, seqnas, strict=False):
        if not refna.is_gap:
            bp = (bp + 1) % 3
            if bp == 0:
                # begin new codon
                lastrefcodon = []
                lastseqcodon = []
                refcodons.append(lastrefcodon)
                seqcodons.append(lastseqcodon)
        if lastrefcodon is not None and lastseqcodon is not None:
            lastrefcodon.append(refna)
            lastseqcodon.append(seqna)
    return refcodons, seqcodons


def find_codon_trim_slice(codons: list[list[NAPosition]]) -> slice:
    """Find the part without the deleted codons at both ends.

    :param codons: codons of a sequence
    :returns: the slice to keep
    """
    left_trim: int = 0
    for idx, codon in enumerate(codons):
        if NAPosition.all_have_gap(codon):
            left_trim = idx + 1
        else:
            break
    codons_len: int = len(codons)
    right_trim: int = codons_len
    for idx, codon in enumerate(reversed(codons)):
        if NAPosition.all_have_gap(codon):
            right_trim = codons_len - 1 - idx
        else:
            break
    return slice(left_trim, right_trim)


def group_by_gene_codons(
    refnas: NAPositionList,
    seqnas: NAPositionList,
    gene_range_tuples: list[tuple[str, list[tuple[int, int]]]],
) -> list[tuple[str, list[list[NAPosition]], list[list[NAPosition]]]]:
    """Split the genes of a pair into codons.

    :param refnas: the reference
    :param seqnas: the sequence aligned to it
    :param gene_range_tuples: names and ranges of the genes, in reference positions from 1
    :returns: name, codons of the reference and codons of the sequence for each gene
    """
    gene: str
    ranges: list[tuple[int, int]]
    results: list[tuple[str, list[list[NAPosition]], list[list[NAPosition]]]] = []

    for gene, ranges in gene_range_tuples:
        refcodons = []
        seqcodons = []
        for refstart, refend in ranges:
            idxstart, idxend = refnas.posrange2indexrange(refstart, refend)
            partial_refcodons, partial_seqcodons = group_by_codons(
                list(refnas[idxstart:idxend]),
                list(seqnas[idxstart:idxend]),
            )
            refcodons.extend(partial_refcodons)
            seqcodons.extend(partial_seqcodons)
        results.append((gene, refcodons, seqcodons))
    return results
