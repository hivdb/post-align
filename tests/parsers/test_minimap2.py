import io
import sys
from pathlib import Path

import click
import pytest

from postalign.models import Message, NAPosition
from postalign.parsers import minimap2


def load(program: list[str]) -> list[str]:
    messages: list[Message] = []
    pairs = minimap2.load(
        io.StringIO('>seq1\nATGGCT\n'), io.StringIO('>ref\nATGGCT\n'), NAPosition, messages, minimap2_execute=program
    )
    return [seq.seqtext_as_str for _, seq in pairs]


def script(folder: Path, code: str) -> list[str]:
    (folder / 'program.py').write_text(code)
    return [sys.executable, str(folder / 'program.py')]


def test_aligned(tmp_path: Path) -> None:
    fields = ['1', '6', '0', '6', '+', 'ref', '6', '0', '6', '6', '6', '60', 'cg:Z:6M']
    assert load(script(tmp_path, f'print({chr(9).join(fields)!r})')) == ['ATGGCT']


def test_failure_shows_the_error_output(tmp_path: Path) -> None:
    with pytest.raises(click.ClickException, match='out of memory'):
        load(script(tmp_path, 'import sys; sys.exit("out of memory")'))


def test_timeout_is_an_error(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(minimap2, 'DEFAULT_TIMEOUT', 0.1)
    with pytest.raises(click.ClickException):
        load(script(tmp_path, 'import time; time.sleep(60)'))


def test_missing_program() -> None:
    with pytest.raises(click.ClickException, match="'no-such-program' is not installed"):
        load(['no-such-program'])


def test_gaps_are_removed_before_the_alignment(tmp_path: Path) -> None:
    code = 'import sys; print(open(sys.argv[-1]).read() + open(sys.argv[-2]).read(), file=sys.stderr); sys.exit(1)'
    files = io.StringIO('>seq1\nATG-G.CT\n'), io.StringIO('>ref\nAT-GGCT\n')
    with pytest.raises(click.ClickException, match=r'>1 seq1\nATGGCT\n>ref\nATGGCT'):
        minimap2.load(*files, NAPosition, [], minimap2_execute=script(tmp_path, code))
