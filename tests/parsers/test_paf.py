import io

import click
import pytest

from postalign.models import Message, NAPosition
from postalign.parsers import paf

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


def test_repeated_name() -> None:
    with pytest.raises(click.ClickException, match="More than one sequence has the name 'first'") as error:
        load(record('first'), SEQS + '>first\nACGT\n')
    assert 'minimap2 -c reference.fasta sequences.fasta > sequences.paf' in error.value.message


def test_several_lines_are_parts_of_one_sequence() -> None:
    tail = 'first\t15\t6\t15\t+\tref\t18\t9\t18\t9\t9\t60\tcg:Z:9M\n'
    head = 'first\t15\t0\t6\t+\tref\t18\t0\t6\t6\t6\t60\tcg:Z:6M\n'
    assert load(tail + record('second', size=18, tags='cg:Z:18M') + head) == [ALIGNED, REF]
