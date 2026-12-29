"""History of the changes made to a sequence, shown in the output."""

import pytest

from postalign.models.modifier import Modifier, ModifierLinkedList


def test_push_adds_a_step() -> None:
    history = ModifierLinkedList().push('paf(0,9,9M)').push('codonalign(1,9)')
    assert str(history) == '1:paf(0,9,9M)|2:codonalign(1,9)'
    assert history.last_modifier.step == 2


def test_replace_last_keeps_the_step() -> None:
    history = ModifierLinkedList().push('slice(0,9)').replace_last('slice(3,9)').push('codonalign(1,6)')
    assert str(history) == '1:slice(3,9)|2:codonalign(1,6)'


def test_branches_share_steps() -> None:
    root = ModifierLinkedList()
    root.push('a')
    assert str(root.push('b')) in ('1:a,b', '1:b,a')


def test_adding_slices_of_the_same_parent_joins_them() -> None:
    parent = ModifierLinkedList().push('paf()')
    left = parent.push('slice(0,3)', slicetuples=[(0, 3)])
    right = parent.push('slice(6,9)', slicetuples=[(6, 9)])
    joined = left + right
    assert str(joined) == '1:paf()|2:join(0..3,6..9)'
    assert joined.last_modifier.slicetuples == [(0, 3), (6, 9)]


def test_adding_other_changes_concatenates() -> None:
    parent = ModifierLinkedList().push('paf()')
    merged = parent.push('a') + parent.push('b').push('c')
    assert merged.last_modifier.step == 4
    assert str(merged).endswith('4:concat(step2,step3)')


def test_remove_unknown_child() -> None:
    with pytest.raises(KeyError, match='other'):
        Modifier('root()').remove_child_mod(Modifier('other'))


def test_add_needs_the_same_type() -> None:
    with pytest.raises(TypeError, match="'Modifier' and 'str'"):
        Modifier('a') + 'b'  # type: ignore[operator]
    with pytest.raises(TypeError, match="'ModifierLinkedList' and 'str'"):
        ModifierLinkedList() + 'b'  # type: ignore[operator]
