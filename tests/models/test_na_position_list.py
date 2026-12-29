"""``NAPositionList`` must agree with the functions on ``list[NAPosition]``."""

from copy import copy, deepcopy

import pytest
from hypothesis import given
from hypothesis import strategies as st

from postalign.models import AAPosition, NAPosition, NAPositionList
from postalign.models.na_position import enumerate_seq_pos

TEXT = st.text('ACGTN-.', max_size=40).map(str.encode)
BOUND = st.integers(-1, 45)


def fields(nas: list[NAPosition] | NAPositionList) -> list[tuple[int, int, int, bool]]:
    return [(na.notation, na.pos, na.flag, na.is_gap) for na in nas]


@given(TEXT)
def test_reading(text: bytes) -> None:
    one, many = NAPositionList.from_bytes(text), NAPosition.init_from_bytes(text)
    assert fields(one) == fields(many) == fields(one.to_list()) == fields(NAPositionList.from_list(many))
    assert one.positions() == enumerate_seq_pos(text)
    assert one.as_bytes() == NAPosition.as_bytes(many) == text
    assert one.as_str() == NAPosition.as_str(many) == text.decode()
    for name in ('count_gaps', 'count_nongaps', 'any_has_gap', 'all_have_gap', 'min_pos', 'max_pos'):
        assert getattr(one, name)() == getattr(NAPosition, name)(many), name
    assert fields(one.remove_gaps()) == fields(NAPosition.remove_gaps(many))
    assert bool(one) == bool(text)


@given(TEXT, BOUND, BOUND)
def test_nongap_index(text: bytes, start: int, stop: int) -> None:
    one, many = NAPositionList.from_bytes(text), NAPosition.init_from_bytes(text)
    assert one.min_nongap_index(start, stop) == NAPosition.min_nongap_index(many, start, stop)
    assert one.max_nongap_index(start, stop) == NAPosition.max_nongap_index(many, start, stop)


@given(TEXT, st.integers(1, 45), st.integers(0, 10), st.booleans())
def test_posrange2indexrange(text: bytes, start: int, size: int, gaps: bool) -> None:
    one, many = NAPositionList.from_bytes(text), NAPosition.init_from_bytes(text)
    assert one.posrange2indexrange(start, start + size, gaps) == NAPosition.posrange2indexrange(
        many, start, start + size, gaps
    )


def test_posrange2indexrange_examples() -> None:
    nas = NAPositionList.from_bytes(b'-A--CG-')
    assert nas.posrange2indexrange(2, 3) == (4, 6)
    assert nas.posrange2indexrange(2, 3, True) == (2, 7)
    assert nas.posrange2indexrange(9, 12) == (5, 5)
    assert nas[4:].posrange2indexrange(1, 1) == (0, 0)


@given(TEXT, TEXT, BOUND, BOUND, st.sampled_from([1, 2, -1]))
def test_like_a_list(text: bytes, other: bytes, start: int, stop: int, step: int) -> None:
    one, many = NAPositionList.from_bytes(text), NAPosition.init_from_bytes(text)
    more = NAPositionList.from_bytes(other)
    assert len(one) == len(many)
    assert fields(one[start:stop:step]) == fields(many[start:stop:step])
    assert fields(one + more) == fields(many) + fields(more)
    changed = one[:]
    changed.extend(more)
    assert fields(changed) == fields(one + more)
    assert fields(one) == fields(many)
    if 0 <= start <= stop:
        changed = one[:]
        changed.splice(start, stop, more)
        many[start:stop] = more.to_list()
        assert fields(changed) == fields(many)


def test_index() -> None:
    nas = NAPositionList.from_bytes(b'ac-')
    assert (str(nas[0]), str(nas[-1])) == ('A', '-')
    for index in (3, -4):
        with pytest.raises(IndexError):
            nas[index]
    with pytest.raises(TypeError):
        nas['0']  # type: ignore[call-overload]


def test_iterator_is_iterable() -> None:
    iterator = iter(NAPositionList.from_bytes(b'AC'))
    next(iterator)
    assert [na.pos for na in iter(iterator)] == [2]


def test_repr() -> None:
    assert repr(NAPositionList.from_bytes(b'ACGT')) == "NAPositionList(4, 'ACGT')"
    assert repr(NAPositionList.from_bytes(b'ACGTACGTACGT')) == "NAPositionList(12, 'ACGTA...TACGT')"


def test_from_arrays() -> None:
    nas = NAPositionList.from_arrays(list(b'A-'), [7, -1], [1, 0])
    assert fields(nas) == [(ord('A'), 7, 1, False), (ord('-'), -1, 0, True)]
    with pytest.raises(ValueError, match='equal length'):
        NAPositionList.from_arrays(list(b'A-'), [7], [1, 0])


def test_flags() -> None:
    nas, many = NAPositionList.from_bytes(b'AC'), NAPosition.init_from_bytes(b'AC')
    assert not nas.any_has_flag(1) and not NAPosition.any_has_flag(many, 1)
    nas = nas + nas[:0]
    head = nas[:1]
    head.set_flag(1)
    head.set_flag(16)
    mixed = head + nas[1:]
    assert head[0].flag == 17
    for flag, any_has, all_have in [(1, True, False), (2, False, False)]:
        assert (mixed.any_has_flag(flag), mixed.all_have_flag(flag)) == (any_has, all_have)
        as_list = mixed.to_list()
        assert NAPosition.any_has_flag(as_list, flag) == any_has
        assert NAPosition.all_have_flag(as_list, flag) == all_have
    assert head.all_have_flag(1)


def test_mask_repeated() -> None:
    nas = NAPositionList.from_arrays(list(b'ACA-G'), [1, 2, 1, -1, 3], [0, 0, 16, 16, 16])
    nas.mask_repeated(16)
    assert nas.as_str() == 'AC--G'
    unflagged = NAPositionList.from_bytes(b'ACG')
    unflagged.mask_repeated(16)
    assert unflagged.as_str() == 'ACG'


def test_copies_of_a_position() -> None:
    payload = ['x']
    na = NAPosition(ord('A'), 1, 0, payload)
    assert copy(na).payload is payload
    copied = deepcopy(na)
    assert copied.payload == payload and copied.payload is not payload
    assert deepcopy(NAPosition(ord('A'), 1, 0)).payload is None


def test_amino_acid_positions_are_not_supported() -> None:
    aa = AAPosition(ord('M'), 1, 0)
    assert (aa.notation, aa.pos, aa.is_gap) == (ord('M'), 1, False)
    with pytest.raises(NotImplementedError):
        copy(aa)
    with pytest.raises(NotImplementedError):
        AAPosition.init_gaps(1)
    with pytest.raises(NotImplementedError):
        AAPosition.init_from_bytes(b'M')
