"""Usage errors and options of the command line; results are in ``test_regression``."""

import json
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from postalign.entry import cli

ROWS = '>ref\nATGGCTTGG\n>seq1 first\nATG---TGG\n'
SAVE = ['save-fasta', '--no-modifiers']


@pytest.fixture(autouse=True)
def folder(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    (tmp_path / 'rows.fa').write_text(ROWS)
    (tmp_path / 'empty').write_text('')
    monkeypatch.chdir(tmp_path)
    return tmp_path


def run(*args: str, form: str = 'MSA', ref: str = 'rows.fa') -> Result:
    return CliRunner().invoke(cli, ['-i', 'rows.fa', '-o', '-', '-f', form, '-r', ref, *args])


@pytest.mark.parametrize('ref', ['rows.fa', 'ref'])
def test_msa_reference_is_a_file_or_a_name(ref: str) -> None:
    result = run(*SAVE, ref=ref)
    assert result.exit_code == 0
    assert result.output == '>ref\nATGGCTTGG\n>seq1\nATG---TGG\n'


@pytest.mark.parametrize(
    ('form', 'ref', 'args', 'message'),
    [
        ('MSA', 'other', SAVE, "no sequence with the name of the reference, 'other'"),
        ('PAF', 'missing.fa', ['-p', 'rows.fa', *SAVE], 'must provided as a file path'),
        ('PAF', 'rows.fa', SAVE, '-p/--seqs-prior-alignment must provided'),
        ('MSA', 'rows.fa', [], 'No processor is specified'),
        ('MSA', 'rows.fa', ['trim-by-ref'], "'trim-by-ref' is not an output method"),
        ('MSA', 'rows.fa', ['save-fasta', 'save-json'], 'are output methods: save-fasta'),
        ('MSA', 'rows.fa', ['-a', *SAVE], 'Amino acid sequences is not yet supported'),
        ('MSA', 'rows.fa', ['codon-alignment', '0', '9', *SAVE], 'must be not less than 1'),
        ('MSA', 'rows.fa', ['codon-alignment', '5', '6', *SAVE], 'no enough codon between'),
        ('MSA', 'rows.fa', ['save-json', 'gene', '1', '9', '12'], 'Missing paired range values: <GENE>gene'),
        ('MSA', 'rows.fa', ['save-json', 'gene', '0', '9'], 'must be not less than 1'),
        ('MSA', 'rows.fa', ['save-json', 'gene', '5', '6'], 'no enough codon between'),
    ],
)
def test_usage_errors(form: str, ref: str, args: list[str], message: str) -> None:
    result = run(*args, form=form, ref=ref)
    assert result.exit_code != 0
    assert message in ' '.join(result.output.split())


def test_unused_sequences_option_warns() -> None:
    result = run('-p', 'rows.fa', *SAVE)
    assert result.exit_code == 0
    assert 'Warning: ignore -p/--seqs-prior-alignment' in result.stderr


def test_profile_is_printed(folder: Path) -> None:
    result = CliRunner().invoke(
        cli, ['-i', 'rows.fa', '-o', 'out.fa', '-f', 'MSA', '-r', 'ref', '--enable-profile', *SAVE]
    )
    assert result.exit_code == 0
    assert 'function calls' in result.output
    assert (folder / 'out.fa').read_text() == '>ref\nATGGCTTGG\n>seq1\nATG---TGG\n'


def test_python_backend() -> None:
    results = [run('codon-alignment', '--backend', name, '1', '9', *SAVE) for name in ('python', 'rust')]
    assert results[0].exit_code == 0
    assert results[0].output == results[1].output


def test_empty_paf_gives_empty_alignments() -> None:
    args = ['-i', 'empty', '-o', '-', '-f', 'PAF', '-r', 'rows.fa', '-p', 'rows.fa']
    result = CliRunner().invoke(cli, [*args, 'codon-alignment', '1', '9', 'save-json', 'gene', '1', '9'])
    assert result.exit_code == 0
    records = json.loads(result.output)
    assert [record['Modifiers'] for record in records] == [[['error()']], [['error()']]]


def test_save_sam_cannot_process_sequences() -> None:
    context = cli.make_context('postalign', ['-i', 'rows.fa', '-o', '-', '-f', 'SAM', '-r', 'rows.fa', 'save-sam'])
    command = cli.commands['save-sam']
    processor = command.invoke(command.make_context('save-sam', [], parent=context))
    with pytest.raises(Exception, match='save-sam only works with'):
        processor([], [])
