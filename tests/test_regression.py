"""Compare results with those of the released version (see ``regression``)."""

import json
import lzma
import random
from collections.abc import Callable
from pathlib import Path

import pytest
from click.testing import CliRunner

from postalign.entry import cli
from postalign.processors import codon_alignment, codon_alignment_rust
from tests.regression import common
from tests.regression.crafted_cases import CASES, Case

HIV1 = common.PROFILES['hiv1_pol']
HIV1_REFERENCE = str(common.DATA / HIV1['reference'])
HIV1_STEPS = HIV1['args'][: HIV1['args'].index('save-json')]

BACKENDS = {'python': codon_alignment.codon_align, 'rust': codon_alignment_rust.codon_align}


@pytest.fixture(params=BACKENDS)
def codon_align(request: pytest.FixtureRequest) -> Callable:
    return BACKENDS[request.param]


@pytest.mark.parametrize('case', CASES, ids=lambda case: case.name)
def test_crafted_alignment(case: Case, codon_align: Callable) -> None:
    expected = json.loads((common.DATA / 'crafted.json').read_text())
    assert common.align_case(codon_align, common.crafted_to_dict(case)) == expected[case.name]


def test_random_alignments(codon_align: Callable) -> None:
    cases = common.load_random_cases()
    assert len(cases) == 20000
    if codon_align is BACKENDS['python']:
        cases = random.Random(0).sample(cases, 3000)
    for case in cases:
        assert common.align_case(codon_align, case) == case['expected'], case


@pytest.mark.parametrize('name', common.PROFILES)
def test_genbank_sequences(name: str) -> None:
    expected = [tuple(row.split('\t')) for row in (common.DATA / f'{name}.expected.tsv').read_text().splitlines()]
    assert common.run_sequences(name) == expected


# -----------------------------------------------------------------------
# Short reads
# -----------------------------------------------------------------------


def run_sam(tmp_path: Path, text: str, *save_args: str) -> str:
    (tmp_path / 'in.sam').write_text(text)
    args = ['-f', 'SAM', '-i', str(tmp_path / 'in.sam'), '-o', str(tmp_path / 'out.sam'), '-r', HIV1_REFERENCE]
    cli([*args, *HIV1_STEPS, 'save-sam', *save_args], standalone_mode=False)
    return (tmp_path / 'out.sam').read_text()


@pytest.mark.parametrize('threads', ['1', '4'])
def test_sra_reads(tmp_path: Path, threads: str) -> None:
    text = lzma.decompress((common.DATA / 'reads.sam.xz').read_bytes()).decode()
    expected = lzma.decompress((common.DATA / 'reads.expected.sam.xz').read_bytes()).decode()
    assert run_sam(tmp_path, text, '--threads', threads) == expected


def test_large_sam_keeps_order(tmp_path: Path) -> None:
    """More than one chunk, and a last line without line end"""
    header, reads = lzma.decompress((common.DATA / 'reads.sam.xz').read_bytes()).decode().split('\n', 1)
    _, expected = lzma.decompress((common.DATA / 'reads.expected.sam.xz').read_bytes()).decode().split('\n', 1)
    assert len(reads) * 40 > 32 << 20
    result = run_sam(tmp_path, f'{header}\n{reads * 40}'.rstrip('\n'))
    assert result == f'{header}\n{expected * 40}'


@pytest.mark.parametrize(
    ('args', 'message'),
    [
        (['-f', 'SAM', 'codon-alignment', '790', '2085', 'save-json'], 'must be saved with save-sam'),
        (['-f', 'SAM', 'trim-by-ref', 'save-sam'], 'trim-by-ref does not support'),
        (
            ['-f', 'MINIMAP2', 'codon-alignment', '790', '2085', 'save-sam'],
            "only works with -f/--alignment-format 'SAM'",
        ),
    ],
)
def test_sam_usage_errors(tmp_path: Path, args: list[str], message: str) -> None:
    (tmp_path / 'in.sam').write_text('')
    options = ['-i', str(tmp_path / 'in.sam'), '-o', str(tmp_path / 'out.sam'), '-r', HIV1_REFERENCE]
    result = CliRunner().invoke(cli, [*options, *args])
    assert result.exit_code == 1
    assert message in result.output


def test_sam_deletion_moves_to_codon(tmp_path: Path) -> None:
    (tmp_path / 'ref.fa').write_text('>ref\nATGGCTTGGAAACATCCCGATTTCGGATGC\n')
    read = 'r1\t0\tref\t1\t60\t{}\t*\t0\t0\tATGGCTTGGCCCGATTTCGGATGC\t*\n'
    (tmp_path / 'in.sam').write_text(read.format('8M6D16M'))
    files = ['-i', str(tmp_path / 'in.sam'), '-o', str(tmp_path / 'out.sam'), '-r', str(tmp_path / 'ref.fa')]
    cli(['-f', 'SAM', *files, 'codon-alignment', '1', '30', 'save-sam'], standalone_mode=False)
    assert (tmp_path / 'out.sam').read_text() == read.format('9M6D15M')
