import io
import itertools
import lzma

import click
import pytest

from postalign.models import Message, NAPosition
from postalign.parsers import paf
from tests.regression import common

REF = 'ATGGCTTGGAAACATCCC'
SEQ = 'ATGGCTAAACATCCC'
SEQS = f'>first one\n{SEQ}\n>second\t2\n{REF}\n'


def record(name: str, *, size: int = 15, strand: str = '+', ref: str = 'ref', tags: str = 'tp:A:P\tcg:Z:6M3D9M') -> str:
    return f'{name}\t{size}\t0\t{size}\t{strand}\t{ref}\t18\t0\t18\t15\t18\t60\t{tags}\n'


def load(records: str, seqs: str = SEQS) -> list[str]:
    messages: list[Message] = []
    files = [io.StringIO(text) for text in (records, seqs, f'>ref\n{REF}\n')]
    return [seq.seqtext_as_str for _, seq in paf.load(*files, NAPosition, messages)]


ALIGNED = 'ATGGCT---AAACATCCC'


@pytest.mark.parametrize('names', [('first', 'second'), ('1', '2')])
def test_sequences_are_found_by_name_or_number(names: tuple[str, str]) -> None:
    records = record(names[1], size=18, tags='cg:Z:18M') + '\n' + record(names[0])
    assert load(records) == [ALIGNED, REF]


def test_a_number_can_be_a_name() -> None:
    seqs = f'>2\n{SEQ}\n>1\n{REF}\n'
    assert load(record('2') + record('1', size=18, tags='cg:Z:18M'), seqs) == [ALIGNED, REF]


def test_cigar_with_matches_and_mismatches() -> None:
    assert load(record('first', tags='cg:Z:5=1X3D4=2X3='))[0] == ALIGNED


@pytest.mark.parametrize('strand', ['-', '*'])
def test_not_aligned(strand: str) -> None:
    assert load(record('first', strand=strand)) == ['', '']


def test_other_references_are_left_out() -> None:
    records = record('first', ref='x', tags='cg:Z:9M3D6M') + record('first')
    assert load(records)[0] == ALIGNED
    # the name does not matter if there is only one
    assert load(record('first', ref='x'))[0] == ALIGNED


@pytest.mark.parametrize(
    ('records', 'message'),
    [
        (record('first', tags='tp:A:P'), 'Line 1 .* has no "cg" tag; use option -c of minimap2'),
        ('\nfirst\t15\n', 'Line 2 of the alignment file is not PAF'),
        (record('first').replace('\t60\t', '\tx\t'), 'Line 1 of the alignment file is not PAF'),
        (record('first', ref='x') + record('first', ref='y'), "has 2 references, and none of them is 'ref'"),
        (record('third'), 'has none of the sequences'),
        (record('first', tags='cg:Z:6M30D9M'), "The alignment of 'first' does not fit the sequence"),
    ],
)
def test_errors(records: str, message: str) -> None:
    with pytest.raises(click.ClickException, match=message):
        load(records)


# the same name three times: a deletion, two mismatches, and the reference itself
SAME = [SEQ, 'ATGGCTTGGTTACATCCC', REF]
SAME_SEQS = ''.join(f'>same {i}\n{seq}\n' for i, seq in enumerate(SAME))
SAME_RECORDS = [
    record('same'),
    record('same', size=18, tags='cg:Z:18M').replace('\t15\t18\t60', '\t16\t18\t60'),
    record('same', size=18, tags='cg:Z:18M').replace('\t15\t18\t60', '\t18\t18\t60'),
]


@pytest.mark.parametrize('order', list(itertools.permutations(range(3))))
def test_repeated_names(order: tuple[int, ...]) -> None:
    """The order of the lines does not matter, and any of the sequences can be missing"""
    expected = [ALIGNED, *SAME[1:]]
    assert load(''.join(SAME_RECORDS[i] for i in order), SAME_SEQS) == expected
    for size in (1, 2):
        kept = order[:size]
        texts = load(''.join(SAME_RECORDS[i] for i in kept), SAME_SEQS)
        assert texts == [text if i in kept else '' for i, text in enumerate(expected)]


def part(start: int, end: int, *, kind: str = 'P', matches: int | None = None) -> str:
    """A line for a part of the reference that is not changed"""
    size = end - start
    where = f'{start}\t{end}\t{matches or size}\t{size}'
    return f'same\t18\t{start}\t{end}\t+\tref\t18\t{where}\t60\ttp:A:{kind}\tcg:Z:{size}M\n'


def alignments_of(records: str, seqs: list[str]) -> list[str]:
    """Return the last step of each sequence, with its alignments"""
    text = ''.join(f'>same\n{seq}\n' for seq in seqs)
    files = [io.StringIO(text) for text in (records, text, f'>ref\n{REF}\n')]
    return [seq.modifiers.last_modifier.text for _, seq in paf.load(*files, NAPosition, [])]


def test_equal_sequences_get_a_copy_each() -> None:
    lines = [part(0, 9), part(9, 18), part(0, 6, kind='S')]
    first, second = alignments_of(''.join(lines * 2), [REF, REF])
    assert first == second != 'error()'
    assert '9,18,9M' in first
    # only one of them is aligned
    assert alignments_of(part(0, 18), [REF, REF]) == ['paf(0,18,18M)', 'error()']


def test_part_that_is_the_same_in_two_sequences() -> None:
    """The short line fits both, but the first sequence has a longer alignment there"""
    other = REF[:9] + 'CCCGGGTTT'
    assert alignments_of(part(0, 9) + part(0, 18), [other, REF]) == ['paf(0,9,9M)', 'paf(0,18,18M)']
    assert alignments_of(part(0, 18) + part(0, 9), [REF, other]) == ['paf(0,18,18M)', 'paf(0,9,9M)']


def test_repeated_names_in_a_sorted_file() -> None:
    with pytest.raises(click.ClickException, match="3 sequences have the name 'same', and the PAF file is not in"):
        alignments_of(part(0, 18) + part(0, 9, matches=1), ['CCCGGGTTTAAACATCCC', REF, REF])


def test_repeated_name_without_a_fitting_sequence() -> None:
    message = "An alignment of 'same' fits none of the sequences with this name"
    for line in (record('same', size=17), record('same', tags='cg:Z:30M')):
        with pytest.raises(click.ClickException, match=message):
            load(line, SAME_SEQS)


@pytest.mark.parametrize('name', ['hiv1_indel', 'hiv1_pol'])
def test_public_sequences_with_the_same_name(name: str) -> None:
    """The result is the same as with different names"""
    texts = [
        lzma.decompress((common.DATA / f'{name}.{suffix}.xz').read_bytes()).decode() for suffix in ('paf', 'fasta')
    ]
    lines, seqs = texts[0].splitlines(), texts[1].split('>')[1:]
    seqs = [seq.split('\n', 1)[1] for seq in seqs]
    ref = (common.DATA / 'hiv1.reference.fasta').read_text()

    def load_named(records: list[str], names: list[str]) -> list[str]:
        fasta = ''.join(f'>{name}\n{seq}\n' for name, seq in zip(names, seqs, strict=True))
        files = [io.StringIO(text) for text in ('\n'.join(records), fasta, ref)]
        return [seq.seqtext_as_str for _, seq in paf.load(*files, NAPosition, [])]

    expected = load_named(lines, [f'{idx} name' for idx in range(1, len(seqs) + 1)])
    renamed = ['same\t' + line.split('\t', 1)[1] for line in lines]
    assert load_named(renamed, ['same'] * len(seqs)) == expected
    assert len(set(expected)) > len(seqs) / 2
