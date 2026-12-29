import pytest

from postalign.models import NAPosition
from postalign.utils.codonutils import compare_codon, get_codons, translate_codon, translate_codons


@pytest.mark.parametrize(
    ('codon', 'expected'),
    [
        (b'ATG', b'M'),
        (b'TAA', b'*'),
        (b'AAR', b'K'),
        (b'RAT', b'DN'),
        (b'TAR', b'*'),
        (b'---', b'-'),
        (b'A-G', b'X'),
        (b'AT', b'X'),
        (b'ATGA', b'M'),
    ],
)
def test_translate_codon(codon: bytes, expected: bytes) -> None:
    assert translate_codon(NAPosition.init_from_bytes(codon)) == expected


def test_translate_codon_symbols() -> None:
    assert translate_codon(NAPosition.init_from_bytes(b'A-G'), fs_as=b'?') == b'?'
    assert translate_codon(NAPosition.init_from_bytes(b'---'), del_as=b'd') == b'd'


def test_translate_codons() -> None:
    assert translate_codons(NAPosition.init_from_bytes(b'ATGRAT---A-GAC')) == [b'M', b'DN', b'-', b'X', b'X']


def test_get_codons() -> None:
    assert get_codons(ord('M')) == [b'ATG']
    assert sorted(get_codons(ord('*'))) == [b'TAA', b'TAG', b'TGA']


@pytest.mark.parametrize(
    ('target', 'expected'), [(b'ATG', True), (b'ATA', False), (b'ATR', True), (b'ATY', False), (b'ATN', False)]
)
def test_compare_codon(target: bytes, expected: bool) -> None:
    assert compare_codon(b'ATG', target) is expected
