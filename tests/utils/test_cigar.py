import pytest

from postalign.models import NAPositionList
from postalign.utils.cigar import CIGAR

REF = NAPositionList.from_bytes(b'ATGGCTTGGAAA')
SEQ = NAPositionList.from_bytes(b'CATGCCCTTGG')


def align(cigar: CIGAR) -> tuple[str, str]:
    ref, seq = cigar.get_alignment(REF, SEQ)
    return ref.as_str(), seq.as_str()


@pytest.mark.parametrize('deletion', ['D', 'N'])
def test_alignment(deletion: str) -> None:
    cigar = CIGAR(0, 1, f'3M1{deletion}1M2I4M')
    assert align(cigar) == ('ATGGC--TTGG', 'ATG-CCCTTGG')


def test_cigar_beyond_the_sequence() -> None:
    with pytest.raises(ValueError, match='it needs more bases than there are'):
        align(CIGAR(0, 1, '12M'))


@pytest.mark.parametrize(('size', 'expected'), [(2, '2M'), (4, '3M1D'), (5, '3M1D1M'), (6, '3M1D1M2I1M')])
def test_shrink_by_ref(size: int, expected: str) -> None:
    shrunken = CIGAR(0, 1, '3M1D1M2I4M').shrink_by_ref(size)
    assert shrunken.get_cigar_string() == expected
    assert sum(num for num, op in shrunken.cigar_tuple if op != 'I') == size


def test_repr() -> None:
    assert repr(CIGAR(3, 1, '3M')) == "<CIGAR '3M' ref_start=3 seq_start=1>"


def test_unsupported_operation() -> None:
    with pytest.raises(ValueError, match="Unsupported CIGAR: '2S3M'"):
        CIGAR(0, 1, '2S3M')
