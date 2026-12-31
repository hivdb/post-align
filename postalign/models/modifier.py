"""History of a sequence: which steps changed it.

The steps form a graph, because two parts of a sequence can be joined again. A sequence
only knows its last step.
"""

import weakref
from collections import Counter
from collections.abc import Callable, Iterable, Iterator
from itertools import groupby
from operator import attrgetter


class Modifier:
    """One change of a sequence.

    :ivar text: description, such as ``codonalign(1,297)``
    :ivar slicetuples: ranges that the change kept, if it was a slice
    :ivar child_mods: changes made after this one, with the number of times
    :ivar parent_mods: changes made before it
    :ivar step: distance from the first modifier, ``root()``
    :ivar root_modifier: the first modifier
    """

    text: str
    slicetuples: list[tuple[int, int]]
    child_mods: Counter['Modifier']
    parent_mods: list[weakref.ref['Modifier']]
    step: int | None
    root_modifier: 'Modifier'

    def __init__(
        self: 'Modifier',
        text: str,
        *,
        slicetuples: list[tuple[int, int]] | None = None,
    ) -> None:
        """Create a modifier without connections.

        :param text: description of the change
        :param slicetuples: ranges that the change keeps, if it is a slice
        """
        self.text = text
        self.slicetuples = slicetuples or []
        self.child_mods = Counter()
        self.parent_mods = []
        is_root: bool = text == 'root()'
        self.step = 0 if is_root else None
        self.root_modifier = self

    def add_child_mod(self: 'Modifier', mod: 'Modifier') -> None:
        """Add a change made after this one.

        :param mod: the later change
        """
        self.child_mods[mod] += 1
        mod.parent_mods.append(weakref.ref(self))
        mod.root_modifier = self.root_modifier
        if self.step is not None:
            mod.step = self.step + 1

    def remove_child_mod(self: 'Modifier', mod: 'Modifier') -> None:
        """Remove a change made after this one, once.

        :param mod: the later change
        :raises KeyError: if it is not a child
        """
        if mod not in self.child_mods:
            raise KeyError(f'Modifier {mod} not found')
        self.child_mods[mod] -= 1

    def get_all_offspring_mods(self: 'Modifier') -> set['Modifier']:
        """Return all changes made after this one, directly or not."""
        mod: Modifier
        count: int
        offspring_mods: set[Modifier] = set()
        for mod, count in self.child_mods.items():
            if count <= 0:
                continue  # ignore removed child_mod
            offspring_mods.add(mod)
            offspring_mods |= mod.get_all_offspring_mods()
        return offspring_mods

    def __add__(self: 'Modifier', other: 'Modifier') -> 'Modifier':
        """Create the change that joins two sequences. Two slices of the same sequence become one step.

        :param other: last change of the other sequence
        :returns: the new last change
        """
        if not isinstance(other, Modifier):
            raise TypeError(
                f'unsupported operand type(s) for +: {self.__class__.__name__!r} and {other.__class__.__name__!r}'
            )
        if (
            self.slicetuples
            and other.slicetuples
            and len(self.parent_mods) == len(other.parent_mods)
            and self.parent_mods[0]() == other.parent_mods[0]()
        ):
            # special case compress modifier: two slice + join
            slicetuples = self.slicetuples + other.slicetuples
            modtext = 'join({})'.format(','.join('{}..{}'.format(*st) for st in slicetuples))
            merged = Modifier(modtext, slicetuples=slicetuples)
            parent: Modifier | None = self.parent_mods[0]()
            if parent:
                parent.remove_child_mod(self)
                parent.remove_child_mod(other)
                parent.add_child_mod(merged)
        else:
            merged = Modifier(f'concat(step{self.step},step{other.step})')
            self.add_child_mod(merged)
            other.add_child_mod(merged)
            merged.root_modifier = self.root_modifier
            if self.step and other.step:
                merged.step = max(self.step, other.step) + 1
        return merged

    def __str__(self: 'Modifier') -> str:
        """The description."""
        return self.text


class ModifierLinkedList:
    """History of a sequence, given by its last change.

    Iterating yields the step number and the modifiers of each step. The text looks like
    ``1:paf(0,297,297M)|2:codonalign(1,297)``.
    """

    def __init__(self: 'ModifierLinkedList', last_modifier: Modifier | None = None) -> None:
        """Create a history.

        :param last_modifier: last change, or ``None`` for a new sequence
        """
        if last_modifier is None:
            last_modifier = Modifier('root()')
        self._last_modifier = last_modifier

    def push(
        self: 'ModifierLinkedList',
        modtext: str,
        *,
        slicetuples: list[tuple[int, int]] | None = None,
    ) -> 'ModifierLinkedList':
        """Add a change.

        :param modtext: description of the change
        :param slicetuples: ranges that the change keeps, if it is a slice
        :returns: the new history; this one stays the same
        """
        modifier: Modifier = Modifier(modtext, slicetuples=slicetuples)
        self._last_modifier.add_child_mod(modifier)
        return ModifierLinkedList(modifier)

    def replace_last(
        self: 'ModifierLinkedList',
        modtext: str,
        *,
        slicetuples: list[tuple[int, int]] | None = None,
    ) -> 'ModifierLinkedList':
        """Put a change in the place of the last one.

        :param modtext: description of the change
        :param slicetuples: ranges that the change keeps, if it is a slice
        :returns: the new history
        """
        parent_ref: weakref.ref[Modifier]
        modifier: Modifier = Modifier(modtext, slicetuples=slicetuples)
        last_modifier: Modifier = self._last_modifier
        for parent_ref in last_modifier.parent_mods:
            parent: Modifier | None = parent_ref()
            if parent:
                parent.remove_child_mod(last_modifier)
                parent.add_child_mod(modifier)
        return ModifierLinkedList(modifier)

    @property
    def last_modifier(self: 'ModifierLinkedList') -> Modifier:
        """The last change."""
        return self._last_modifier

    def __add__(self: 'ModifierLinkedList', other: 'ModifierLinkedList') -> 'ModifierLinkedList':
        """Create the history of two joined sequences."""
        if not isinstance(other, ModifierLinkedList):
            raise TypeError(
                f'unsupported operand type(s) for +: {self.__class__.__name__!r} and {other.__class__.__name__!r}'
            )
        last_modifier: Modifier = self._last_modifier + other._last_modifier
        return ModifierLinkedList(last_modifier)

    def __str__(self: 'ModifierLinkedList') -> str:
        """All steps as text, as in the names of ``save-fasta``."""
        step: int
        group: Iterable[Modifier]
        text_buffer: list[str] = []
        for step, group in self:
            text_buffer.append('{}:{}'.format(step, ','.join(str(m) for m in group)))
        return '|'.join(text_buffer)

    def __iter__(
        self: 'ModifierLinkedList',
    ) -> Iterator[tuple[int, Iterable[Modifier]]]:
        """Yield the number and the modifiers of each step."""
        root = self.last_modifier.root_modifier
        all_mods = root.get_all_offspring_mods()
        get_step: Callable[[Modifier], int] = attrgetter('step')
        return groupby(sorted(all_mods, key=get_step), get_step)
