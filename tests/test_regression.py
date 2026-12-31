"""Compare results with those of the released version (see ``regression``)."""

import json
import lzma
import os
import random
import re
import sys
from collections.abc import Callable
from pathlib import Path

import pytest
from click.testing import CliRunner

from postalign.entry import cli
from postalign.models import NAPosition
from postalign.parsers import fasta
from postalign.processors import codon_alignment, codon_alignment_rust
from tests.regression import common, pipeline_cases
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


@pytest.mark.parametrize('case', pipeline_cases.CASES)
def test_pipeline(case: str) -> None:
    with lzma.open(common.DATA / 'pipeline.json.xz', 'rt') as fp:
        expected = json.load(fp)
    # The release reported false insertions, and names without their first word, for an MSA.
    # These results are those of 0.3.1, reviewed by hand.
    with lzma.open(common.DATA / 'pipeline_msa.json.xz', 'rt') as fp:
        expected |= json.load(fp)
    assert common.run_pipeline(case) == expected[case]


# stands in for minimap2: keeps its arguments and input, prints a stored result
MINIMAP2 = """#!{python}
import json, pathlib, shutil, sys
folder = pathlib.Path(__file__).parent
(folder / 'args.json').write_text(json.dumps(sys.argv[1:-2]))
shutil.copy(sys.argv[-2], folder / 'target.fa')
shutil.copy(sys.argv[-1], folder / 'query.fa')
sys.stdout.write((folder / 'result.paf').read_text())
"""


@pytest.mark.skipif(sys.platform == 'win32', reason='Windows cannot start the stand-in, a script, by name')
@pytest.mark.parametrize('name', ['hiv1_env', 'hiv2_a', 'hbv'])
def test_minimap2_pipeline(name: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """The command of the Sierra services: sequences in, JSON out"""
    profile = common.PROFILES[name]
    program = tmp_path / 'minimap2'
    program.write_text(MINIMAP2.format(python=sys.executable))
    program.chmod(0o755)
    monkeypatch.setenv('PATH', str(tmp_path), prepend=os.pathsep)
    (tmp_path / 'result.paf').write_bytes(lzma.decompress((common.DATA / f'{name}.paf.xz').read_bytes()))
    numbered = lzma.decompress((common.DATA / f'{name}.fasta.xz').read_bytes()).decode()
    (tmp_path / 'input.fa').write_text(re.sub(r'^>\d+ ', '>', numbered, flags=re.MULTILINE))
    reference = common.DATA / profile['reference']

    files = ['-i', str(tmp_path / 'input.fa'), '-r', str(reference), '-o', str(tmp_path / 'output.json')]
    options = ['-f', 'MINIMAP2', '--minimap2-opts', '-k 6 -w 3', *files]
    cli([*options, *profile['args']], standalone_mode=False)

    expected = [tuple(row.split('\t')) for row in (common.DATA / f'{name}.expected.tsv').read_text().splitlines()]
    assert common.digest_records((tmp_path / 'output.json').read_text()) == expected
    assert json.loads((tmp_path / 'args.json').read_text()) == ['-k', '6', '-w', '3', '-c']
    assert (tmp_path / 'query.fa').read_text().split() == numbered.split()
    with (tmp_path / 'target.fa').open() as target, reference.open() as original:
        assert [seq.seqtext_as_str for seq in fasta.load(target, NAPosition)] == [
            seq.seqtext_as_str for seq in fasta.load(original, NAPosition)
        ]


# -----------------------------------------------------------------------
# Short reads
# -----------------------------------------------------------------------


def run_sam(tmp_path: Path, text: str, *save_args: str) -> str:
    (tmp_path / 'in.sam').write_text(text, newline='\n')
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
    (tmp_path / 'in.sam').write_text('', newline='\n')
    options = ['-i', str(tmp_path / 'in.sam'), '-o', str(tmp_path / 'out.sam'), '-r', HIV1_REFERENCE]
    result = CliRunner().invoke(cli, [*options, *args])
    assert result.exit_code == 1
    assert message in result.output


def test_sam_deletion_moves_to_codon(tmp_path: Path) -> None:
    (tmp_path / 'ref.fa').write_text('>ref\nATGGCTTGGAAACATCCCGATTTCGGATGC\n')
    read = 'r1\t0\tref\t1\t60\t{}\t*\t0\t0\tATGGCTTGGCCCGATTTCGGATGC\t*\n'
    (tmp_path / 'in.sam').write_text(read.format('8M6D16M'), newline='\n')
    files = ['-i', str(tmp_path / 'in.sam'), '-o', str(tmp_path / 'out.sam'), '-r', str(tmp_path / 'ref.fa')]
    cli(['-f', 'SAM', *files, 'codon-alignment', '1', '30', 'save-sam'], standalone_mode=False)
    assert (tmp_path / 'out.sam').read_text() == read.format('9M6D15M')


GENE = 'ATGGCTTGGAAACATCCCGATTTCGGATGC'


@pytest.mark.parametrize(
    ('pos', 'cigar', 'seq'),
    [
        ('1', '8M6D', 'ATGGCTTGGCCCGATTTCGGATGC'),  # shorter than the read
        ('1', '8M6D40M', 'ATGGCTTGGCCCGATTTCGGATGC'),  # longer than the read
        ('8', '8M6D16M', 'ATGGCTTGGCCCGATTTCGGATGC'),  # beyond the reference
        ('0', '8M6D16M', 'ATGGCTTGGCCCGATTTCGGATGC'),
        ('x', '8M6D16M', 'ATGGCTTGGCCCGATTTCGGATGC'),
        ('1', '8M6DM', 'ATGGCTTGGCCCGATTTCGGATGC'),
        ('1', '8M6D16', 'ATGGCTTGGCCCGATTTCGGATGC'),
        ('1', '8M6D16Z', 'ATGGCTTGGCCCGATTTCGGATGC'),
        ('1', '99999999999999999999999M6D', 'ATGGCTTGGCCCGATTTCGGATGC'),
        ('1', '8M6D16M', '*'),  # secondary alignment without bases
        ('1', '6D', '*'),
        ('1', '24I', 'ATGGCTTGGCCCGATTTCGGATGC'),
    ],
)
def test_unusable_reads_are_unchanged(tmp_path: Path, pos: str, cigar: str, seq: str) -> None:
    (tmp_path / 'ref.fa').write_text(f'>ref\n{GENE}\n')
    read = f'r1\t0\tref\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t*\n'
    (tmp_path / 'in.sam').write_text(read, newline='\n')
    files = ['-i', str(tmp_path / 'in.sam'), '-o', str(tmp_path / 'out.sam'), '-r', str(tmp_path / 'ref.fa')]
    cli(['-q', '-f', 'SAM', *files, 'codon-alignment', '1', '30', 'save-sam'], standalone_mode=False)
    assert (tmp_path / 'out.sam').read_text() == read


@pytest.mark.parametrize(('start', 'end'), [('28', '30'), ('1', '3')])
def test_reads_outside_the_gene_are_unchanged(tmp_path: Path, start: str, end: str) -> None:
    (tmp_path / 'ref.fa').write_text(f'>ref\n{GENE}\n')
    read = 'r1\t0\tref\t7\t60\t5M3D6M\t*\t0\t0\tTGGAACCCGAT\t*\n'
    (tmp_path / 'in.sam').write_text(read, newline='\n')
    files = ['-i', str(tmp_path / 'in.sam'), '-o', str(tmp_path / 'out.sam'), '-r', str(tmp_path / 'ref.fa')]
    cli(['-q', '-f', 'SAM', *files, 'codon-alignment', start, end, 'save-sam'], standalone_mode=False)
    assert (tmp_path / 'out.sam').read_text() == read
