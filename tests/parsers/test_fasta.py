import io

import click
import pytest

from postalign.models import NAPosition
from postalign.parsers import fasta

TEXT = 'before any name\n>a first one\nAC-g\r\n\n# comment\nT.\n>b\n>c\tthird\nA C*?\n'


def test_load() -> None:
    seqs = list(fasta.load(io.StringIO(TEXT), NAPosition))
    assert [(seq.seqid, seq.header, seq.description, seq.seqtext_as_str) for seq in seqs] == [
        (1, 'a', 'first one', 'AC-GT.'),
        (2, 'b', '', ''),
        (3, 'c\tthird', '', 'AC'),
    ]


def test_remove_gaps() -> None:
    seq = next(fasta.load(io.StringIO(TEXT), NAPosition, remove_gaps=True))
    assert seq.seqtext_as_str == 'ACGT'
    assert seq.nas.positions() == [1, 2, 3, 4]


def test_load_first() -> None:
    assert fasta.load_first(io.StringIO('>a\nA-C\n>b\nT\n'), NAPosition).seqtext_as_str == 'AC'
    with pytest.raises(click.ClickException, match='has no sequence'):
        fasta.load_first(io.StringIO(''), NAPosition)
