"""Reads with errors next to the common gaps of a sample, with ``save-sam --compare-reads``.

The expected alignments are written by hand.
"""

from pathlib import Path

import pytest

from tests.test_compare_reads import REF, Read, realign

# codons 23 to 25 are deleted
DELETED: Read = (1, '66M9D51M', REF[:66] + REF[75:])
# two bases are missing in codon 24, and codon 27 has two more
FRAMESHIFTS: Read = (1, '71M2D5M2I48M', REF[:71] + REF[73:78] + 'GG' + REF[78:])


@pytest.mark.parametrize(
    ('begin', 'end', 'new'),
    [
        # the read has more bases than the others: the deletion is the same, with an inserted error
        (68, 76, '66M9D1M1I50M'),
        (65, 73, '66M1I9D51M'),
        (68, 75, '66M2I9D51M'),
        # it has fewer bases
        (64, 74, '64M1D1M9D51M'),
        (62, 73, '61M1D2M1D1M9D51M'),
        (62, 72, '61M1D4M9D51M'),
        # another deletion
        (57, 74, '57M17D52M'),
        (66, 70, '66M4D56M'),
        (76, 84, '76M8D42M'),
    ],
)
def test_error_next_to_deletion(tmp_path: Path, begin: int, end: int, new: str) -> None:
    read = (1, f'{begin}M{end - begin}D{126 - end}M', REF[:begin] + REF[end:])
    assert realign(tmp_path, [DELETED] * 4 + [read]) == [DELETED[:2]] * 4 + [(1, new)]
    # not without the option
    assert realign(tmp_path, [DELETED] * 4 + [read], '--threads=1')[-1] == read[:2]


def test_common_frameshifts(tmp_path: Path) -> None:
    """They are at the same place in all reads, so that their consensus can solve them"""
    other = (1, '73M2D3M2I48M', FRAMESHIFTS[2])
    assert realign(tmp_path, [FRAMESHIFTS] * 4 + [other]) == [FRAMESHIFTS[:2]] * 5
    # one more base is missing
    read = (1, '72M3D3M2I48M', REF[:70] + REF[73:78] + 'GG' + REF[78:])
    assert realign(tmp_path, [FRAMESHIFTS] * 4 + [read])[-1] == (1, '70M3D5M2I48M')


def test_common_frameshift(tmp_path: Path) -> None:
    seq = REF[:71] + REF[73:]
    reads = [(1, '71M2D53M', seq)] * 5 + [(1, '71M2D50M3S', seq[:-3] + 'AAA')]
    assert realign(tmp_path, reads) == [read[:2] for read in reads]


def test_homopolymer_errors_are_no_haplotype(tmp_path: Path) -> None:
    """45% of the reads lack a base of AAAAAA. They still have the deletion of the others"""
    left, right = REF[:30] + 'GTTAAAAAAGACC', REF[30:]
    ref = left + 'CGGTCA' + right
    full = (1, '42M3D100M', left[:42] + ref[45:])
    short = (1, '33M1D8M3D100M', left[:33] + left[34:42] + ref[45:])
    results = realign(tmp_path, [full] * 6 + [short] * 5, ref=ref)
    assert results == [full[:2]] * 6 + [short[:2]] * 5
    # the same read with the deletion at another place
    other = (1, '33M1D9M3D99M', short[2])
    assert realign(tmp_path, [full] * 6 + [short] * 5 + [other], ref=ref)[-1] == short[:2]


def test_errors_of_similar_length(tmp_path: Path) -> None:
    """Three of seven A are missing, but one is missing as often: no codon is deleted"""
    left, right = REF[:30] + 'GTTAAAAAAAGA', REF[30:]
    ref = left + right
    full, one = (1, f'{len(ref)}M', ref), (1, f'33M1D{len(ref) - 34}M', ref[:33] + ref[34:])
    three = (1, f'34M3D{len(ref) - 37}M', ref[:34] + ref[37:])
    # its codons are not aligned one by one, because of the error next to the deletion
    read = (1, f'34M3D1M1I{len(ref) - 38}M', ref[:34] + ref[37:38] + 'C' + ref[38:])
    assert realign(tmp_path, [full] * 9 + [three] * 3 + [read], ref=ref)[-1] == (1, f'33M3D2M1I{len(ref) - 38}M')
    assert realign(tmp_path, [full] * 9 + [three] * 3 + [one] * 4 + [read], ref=ref)[-1] == read[:2]


def mutate(seq: str, *places: int) -> str:
    """Exchange C with A and G with T"""
    return ''.join(base.translate(str.maketrans('ACGT', 'CATG')) if i in places else base for i, base in enumerate(seq))


def test_bad_read_stays(tmp_path: Path) -> None:
    """The deletion moves only if the rest of the read is good enough to be sure"""
    seq = REF[:68] + REF[76:]
    good = (1, '68M8D50M', mutate(seq, 57, 73))
    bad = (1, '68M8D50M', mutate(seq, 57, 60, 63, 73, 76))
    # errors that are not close to the gap do not matter
    far = (1, '68M8D50M', mutate(seq, 3, 7, 11, 15, 19, 23))
    results = realign(tmp_path, [DELETED] * 20 + [good, bad, far])
    assert results[20:] == [(1, '66M9D1M1I50M'), bad[:2], (1, '66M9D1M1I50M')]


def test_all_stay_if_many_reads_are_bad(tmp_path: Path) -> None:
    seq = REF[:68] + REF[76:]
    read = (1, '68M8D50M', seq)
    bad = (1, '68M8D50M', mutate(seq, 57, 60, 63, 73, 76))
    assert realign(tmp_path, [DELETED] * 11 + [read] + [bad] * 4)[11] == (1, '66M9D1M1I50M')
    assert realign(tmp_path, [DELETED] * 11 + [read] + [bad] * 5)[11] == read[:2]


def test_short_reads(tmp_path: Path) -> None:
    """Too short for 24 bases on both sides of the gaps, 12 have to be enough"""
    ref, inserted = REF[:120], 'GAGCCAGAA'
    seq = ref[:51] + ref[54:63] + inserted + ref[63:]
    reads = [(37 + i, f'{15 - i}M3D9M9I{15 + i}M', seq[36 + i : 84 + i]) for i in range(3)]
    # one read ends with the first inserted bases, the other one after them
    ends = [(20, '32M3D9M3S', seq[19:63]), (20, '32M3D9M12S', seq[19:72])]
    results = realign(tmp_path, reads * 3 + ends, ref=ref)
    assert results == [read[:2] for read in reads * 3] + [(20, '32M3D6M6S'), (20, '32M3D9M9I3M')]


def test_long_rare_insertion(tmp_path: Path) -> None:
    read = (1, '66M3000I60M', REF[:66] + 'ACGTTC' * 500 + REF[66:])
    assert realign(tmp_path, [DELETED] * 4 + [read])[-1] == read[:2]
