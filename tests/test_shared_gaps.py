"""Reads next to a gap that most reads share, with ``save-sam --realign-ends``.

The expected alignments are written by hand.
"""

from pathlib import Path

import pytest

from tests.test_realign_ends import REF, Read, realign

# codons 23 to 25 are deleted
DELETED: Read = (1, '66M9D51M', REF[:66] + REF[75:])
# two bases are missing in codon 24, and codon 27 has two more
FRAMESHIFTS: Read = (1, '71M2D5M2I48M', REF[:71] + REF[73:78] + 'GG' + REF[78:])


@pytest.mark.parametrize(
    ('begin', 'end', 'new'),
    [
        # an additional base: the deletion moves to the end or start of codons 23 to 25
        (68, 76, '67M8D51M'),
        (65, 73, '66M8D52M'),
        (68, 75, '68M7D51M'),
        # a missing base
        (64, 74, '65M10D51M'),
        (62, 73, '64M11D51M'),
        # too far or too different
        (62, 72, '62M10D54M'),
        (61, 74, '61M13D52M'),
        (66, 70, '66M4D56M'),
        (76, 84, '76M8D42M'),
    ],
)
def test_deletion_with_error(tmp_path: Path, begin: int, end: int, new: str) -> None:
    read = (1, f'{begin}M{end - begin}D{126 - end}M', REF[:begin] + REF[end:])
    assert realign(tmp_path, [DELETED] * 4 + [read]) == [DELETED[:2]] * 4 + [(1, new)]
    # not without the option, or if fewer reads have the deletion
    assert realign(tmp_path, [DELETED] * 4 + [read], '--threads=1')[-1] == read[:2]
    assert realign(tmp_path, [DELETED] * 2 + [read] * 3)[-1] == read[:2]


def test_common_deletion_is_no_error(tmp_path: Path) -> None:
    read = (1, '68M8D50M', REF[:68] + REF[76:])
    assert realign(tmp_path, [DELETED] * 6 + [read] * 2)[-1] == read[:2]
    assert realign(tmp_path, [DELETED] * 7 + [read] * 2)[-1] == (1, '67M8D51M')


def test_no_room_to_move(tmp_path: Path) -> None:
    """The next gap is too close"""
    read = (1, '67M1I1M8D50M', REF[:67] + 'C' + REF[67] + REF[76:])
    assert realign(tmp_path, [DELETED] * 4 + [read])[-1] == read[:2]


def test_deleted_codon_next_to_shared_frameshift(tmp_path: Path) -> None:
    """One more base is missing: this read has to stay like the others"""
    read = (1, '70M3D5M2I48M', REF[:70] + REF[73:78] + 'GG' + REF[78:])
    assert realign(tmp_path, [FRAMESHIFTS] * 3 + [read]) == [FRAMESHIFTS[:2]] * 3 + [read[:2]]
    # a frameshift that few reads have is an error
    assert realign(tmp_path, [(1, '126M', REF)] * 5 + [read])[-1] == (1, '69M3D6M2I48M')
    assert realign(tmp_path, [FRAMESHIFTS] * 3 + [read], '--threads=1')[-1] == (1, '69M3D6M2I48M')


def test_shared_deletion_next_to_shared_frameshift(tmp_path: Path) -> None:
    """It moves in all reads that have it, and another read follows"""
    read = (1, '70M3D5M2I48M', REF[:70] + REF[73:78] + 'GG' + REF[78:])
    assert set(realign(tmp_path, [read] * 3 + [FRAMESHIFTS])) == {(1, '69M3D6M2I48M'), (1, '70M2D6M2I48M')}


def test_deleted_codon_far_from_shared_frameshift(tmp_path: Path) -> None:
    shared = (1, '20M2D104M', REF[:20] + REF[22:])
    read = (1, '20M2D48M3D53M', REF[:20] + REF[22:70] + REF[73:])
    assert realign(tmp_path, [shared] * 3 + [read])[-1] == (1, '20M2D47M3D54M')


def test_deletion_error_in_homopolymer(tmp_path: Path) -> None:
    """Nanopore reads of RT 98 to 109 often lack bases of AAAAAA: codon 101 is not deleted"""
    ref = 'GCAGGGTTAAAAAAGAAAAAATCAGTAACAGTACTG'
    full = (1, '36M', ref)
    read = (1, '8M3D25M', ref[:8] + ref[11:])
    assert realign(tmp_path, [full] * 4 + [read], ref=ref)[-1] == read[:2]
    # a deletion that a quarter of the reads have can be real
    assert realign(tmp_path, [full] * 6 + [read] * 2, ref=ref)[-1] == (1, '9M3D24M')
    assert realign(tmp_path, [full] * 7 + [read] * 2, ref=ref)[-1] == read[:2]
    assert realign(tmp_path, [full] * 3 + [read], '--threads=1', ref=ref)[-1] == (1, '9M3D24M')
