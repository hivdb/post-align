import pytest

from postalign.models import AAPosition, NAPosition, NAPositionList, Sequence


def make(text: str, seqid: int = 1, skip_invalid: bool = True, description: str = '') -> Sequence:
    return Sequence(
        header='seq',
        description=description,
        seqtext=NAPositionList.from_bytes(text.encode()),
        seqid=seqid,
        seqtype=NAPosition,
        abs_seqstart=0,
        skip_invalid=skip_invalid,
    )


def test_invalid_notations_are_removed_or_refused() -> None:
    assert make('AC*GT!').seqtext_as_str == 'ACGT'
    with pytest.raises(ValueError, match=r'sequence seq contains invalid notation\(s\) \(!\*\)'):
        make('AC*GT!', skip_invalid=False)
    assert make('ACGTUWSMKRYBDHVN.-', skip_invalid=False).seqtext_as_str == 'ACGTUWSMKRYBDHVN.-'


def test_seqtext_from_a_list() -> None:
    seq = make('A')
    assert seq.push_seqtext(NAPosition.init_from_bytes(b'AC-'), 'x()', 0).seqtext_as_str == 'AC-'
    with pytest.raises(ValueError, match='list of NAPosition'):
        seq.push_seqtext(['A'], 'x()', 0)  # type: ignore[list-item]


def test_amino_acids_are_not_supported() -> None:
    with pytest.raises(NotImplementedError):
        Sequence(header='', description='', seqtext=[], seqid=1, seqtype=AAPosition, abs_seqstart=0)


def test_header() -> None:
    seq = make('ACGT', description='some text')
    assert seq.headerdesc == 'seq some text'
    assert make('ACGT').headerdesc == 'seq'
    assert seq.header_with_modifiers == 'seq'
    assert seq[1:3].header_with_modifiers == 'seq MOD::1:slice(1,3)'


def test_slice_counts_the_removed_bases() -> None:
    seq = make('A--CGTACG')
    part = seq[4:8]
    assert (part.seqtext_as_str, part.abs_seqstart) == ('GTAC', 2)
    # a slice of a slice is one step, relative to the whole sequence
    again = part[1:3]
    assert (again.seqtext_as_str, again.abs_seqstart) == ('TA', 3)
    assert str(again.modifiers) == '1:slice(5,7)'


def test_index_and_iteration() -> None:
    seq = make('AC-T')
    assert len(seq) == 4
    assert (seq[1].notation, seq[1].pos) == (ord('C'), 2)
    assert [na.pos for na in seq] == [1, 2, -1, 3]
    with pytest.raises(ValueError, match='step slicing'):
        seq[::2]


def test_add_joins_slices() -> None:
    seq = make('ACGTACGT')
    joined = seq.push_seqtext(seq.nas, 'paf()', 0)
    joined = joined[:2] + joined[6:]
    assert joined.seqtext_as_str == 'ACGT'
    assert [na.pos for na in joined] == [1, 2, 7, 8]
    assert str(joined.modifiers) == '1:paf()|2:join(0..2,6..8)'
    whole = joined[:]
    assert str(whole.modifiers) == '1:paf()|2:join(0..2,6..8)'


def test_add_errors() -> None:
    with pytest.raises(TypeError, match='unsupported operand'):
        make('A') + 'C'  # type: ignore[operator]
    with pytest.raises(ValueError, match='different seqid'):
        make('A') + make('C', seqid=2)


def test_replace_seqtext_replaces_the_last_step() -> None:
    seq = make('ACGT').push_seqtext(NAPositionList.from_bytes(b'ACG'), 'first()', 1)
    seq = seq.replace_seqtext(NAPositionList.from_bytes(b'AC'), 'second()', 2)
    assert (seq.seqtext_as_str, seq.abs_seqstart, str(seq.modifiers)) == ('AC', 3, '1:second()')
