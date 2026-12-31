import io

import click
import pytest

from postalign.models import NAPosition
from postalign.parsers import msa


def load(text: str, reference: str = '') -> list[tuple[str, str]]:
    return [(ref.header, seq.header) for ref, seq in msa.load(io.StringIO(text), reference, NAPosition)]


def test_reference() -> None:
    text = '>a\nA-C\n>b\nATC\n>c\n.tc\n'
    assert load(text) == [('a', 'b'), ('a', 'c')]
    assert load(text, 'b') == [('b', 'a'), ('b', 'c')]


@pytest.mark.parametrize(
    ('text', 'message'),
    [
        ('', 'has no sequence'),
        ('>a\nACGT\n>b\nACG\n', "'b' is not aligned to the reference 'a': it has 3 columns"),
        ('>a\nACGT\n>b\nAC?T\n', "'b' is not aligned"),  # not a nucleotide
    ],
)
def test_errors(text: str, message: str) -> None:
    with pytest.raises(click.ClickException, match=message):
        load(text)
