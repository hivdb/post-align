"""Alignments of programs other than minimap2, see ``tests/regression/aligner_sets.py``."""

import csv
import gzip
import json
import lzma
import re
from collections import defaultdict
from pathlib import Path

import pytest

from postalign.entry import cli
from postalign.models import NAPosition
from postalign.parsers import fasta
from postalign.parsers.errors import InputError
from tests.regression import aligner_sets, common

SAMS = aligner_sets.load()
GENES = ['--gene', 'PR:2253-2549', '--gene', 'RT:2550-4229']
CodonShares = dict[tuple[str, str], dict[str, float]]


def reference() -> str:
    with aligner_sets.REFERENCE.open() as fp:
        return fasta.load_first(fp, NAPosition).seqtext_as_str


REFERENCE = reference()


def check_read(row: list[str]) -> None:
    """The alignment must be valid, and the edit distance must fit."""
    ref_idx, seq_idx, distance = int(row[3]) - 1, 0, 0
    operations = [(int(size), op) for size, op in re.findall(r'(\d+)(\D)', row[5])]
    assert all(size > 0 for size, _ in operations)
    assert ''.join(op for _, op in operations).strip('SH')[0] in 'M=X'
    assert ''.join(op for _, op in operations).strip('SH')[-1] in 'M=X'
    for size, op in operations:
        if op in 'M=X':
            pairs = zip(REFERENCE[ref_idx : ref_idx + size], row[9][seq_idx : seq_idx + size], strict=True)
            distance += sum(a != b.upper() for a, b in pairs)
        elif op in 'ID':
            distance += size
        ref_idx += size if op in 'M=XDN' else 0
        seq_idx += size if op in 'M=XIS' else 0
    assert seq_idx == len(row[9])
    assert [tag for tag in row[11:] if tag.startswith('NM:i:')] in ([], [f'NM:i:{distance}'])


@pytest.mark.parametrize('kind', aligner_sets.KINDS)
@pytest.mark.parametrize('name', aligner_sets.COMMANDS)
def test_save_sam(name: str, kind: str) -> None:
    result = aligner_sets.run(SAMS[name], 'save-sam', *aligner_sets.KINDS[kind])
    assert aligner_sets.summarize(result) == aligner_sets.load('aligners.expected.json.xz')[f'{name}-{kind}']
    before, after = aligner_sets.reads(SAMS[name]), aligner_sets.reads(result)
    kept = [0, 1, 2, 4, 6, 7, 8, 9, 10]
    assert [[row[i] for i in kept] for row in after] == [[row[i] for i in kept] for row in before]
    changed = [row for old, row in zip(before, after, strict=True) if old != row]
    assert changed or kind != 'merged' or name == 'hisat2'
    for row in changed:
        check_read(row)


def codon_shares(name: str) -> CodonShares:
    text = aligner_sets.run(SAMS[name], 'save-codfreq', '--keep-frameshifts', '--compare-reads', *GENES)
    shares: CodonShares = defaultdict(dict)
    for row in csv.DictReader(text.splitlines()):
        if int(row['total']) >= 10:
            shares[row['gene'], row['position']][row['codon']] = int(row['count']) / int(row['total'])
    return shares


@pytest.mark.parametrize('name', ['bowtie2', 'bowtie2_local', 'bowtie2_all', 'bwa'])
def test_codon_counts_agree_with_minimap2(name: str) -> None:
    expected, actual = codon_shares('minimap2'), codon_shares(name)
    common_positions = expected.keys() & actual.keys()
    assert len(common_positions) > 0.9 * len(expected)
    different = {
        position
        for position in common_positions
        for codon in expected[position].keys() | actual[position].keys()
        if abs(expected[position].get(codon, 0) - actual[position].get(codon, 0)) > 0.1
    }
    # programs open gaps for different numbers of mismatches
    assert len(different) <= 0.02 * len(common_positions), sorted(different)


@pytest.mark.parametrize('program', ['mafft', 'clustalo', 'muscle'])
def test_msa_programs_agree_with_minimap2(program: str, tmp_path: Path) -> None:
    """After the codon alignment, the reports are those of the PAF file of minimap2"""
    rows: dict[str, str] = {}
    for record in aligner_sets.load('msa_programs.json.xz')[program].split('>')[1:]:
        name, row = record.split('\n', 1)
        rows[name] = row.replace('\n', '')
    # the rows begin at the first base of protease and end with RT
    assert rows['ref'].replace('-', '').upper() == REFERENCE[2252:4229]
    ends = {name: ('-' * 2252, '-' * (len(REFERENCE) - 4229)) for name in rows}
    ends['ref'] = (REFERENCE[:2252], REFERENCE[4229:])
    (tmp_path / 'in.fa').write_text(''.join(f'>{n}\n{ends[n][0]}{row}{ends[n][1]}\n' for n, row in rows.items()))
    for suffix in ('fasta', 'paf'):
        (tmp_path / suffix).write_bytes(lzma.decompress((common.DATA / f'hiv1_pol.{suffix}.xz').read_bytes()))
    steps = [*aligner_sets.STEPS, 'save-json', 'PR', '2253', '2549', 'RT', '2550', '4229']
    inputs = {
        'msa': ['-f', 'MSA', '-i', str(tmp_path / 'in.fa'), '-r', 'ref'],
        'paf-json': [
            *['-f', 'PAF', '-i', str(tmp_path / 'paf'), '-p', str(tmp_path / 'fasta')],
            *['-r', str(aligner_sets.REFERENCE)],
        ],
    }
    reports: dict[str, dict[str, str]] = {}
    for kind, args in inputs.items():
        cli(['-q', *args, '-o', str(tmp_path / kind), *steps], standalone_mode=False)
        reports[kind] = {record['Name']: record['GeneReports'] for record in json.loads((tmp_path / kind).read_text())}
    assert len(reports['msa']) == len(rows) - 1 == 8
    for name, report in reports['msa'].items():
        assert report == reports['paf-json'][name]


# -----------------------------------------------------------------------
# Several references, and alignments that are not reads of their own
# -----------------------------------------------------------------------

GENE = 'ATGGCTTGGAAACATCCCGATTTCGGATGC'
READ = '{name}\t{flag}\t{ref}\t1\t60\t8M6D16M\t*\t0\t0\tATGGCTTGGCCCGATTTCGGATGC\t*\n'


def run_gene(folder: Path, sam: str, *output_step: str) -> str:
    (folder / 'ref.fa').write_text(f'>gene the reference\n{GENE}\n')
    (folder / 'in.sam').write_text(sam, newline='\n')
    files = ['-i', str(folder / 'in.sam'), '-o', str(folder / 'out'), '-r', str(folder / 'ref.fa')]
    cli(['-q', '-f', 'SAM', *files, 'codon-alignment', '1', '30', *output_step], standalone_mode=False)
    return (folder / 'out').read_text()


@pytest.mark.parametrize('options', [[], ['--compare-reads']])
def test_reads_of_other_references_are_not_changed(tmp_path: Path, options: list[str]) -> None:
    header = '@HD\tVN:1.6\n@SQ\tSN:other\tLN:99\n@SQ\tSN:gene\tLN:30\n'
    other, read = READ.format(name='a', flag=0, ref='other'), READ.format(name='b', flag=0, ref='gene')
    result = run_gene(tmp_path, header + other + read, 'save-sam', *options)
    assert result == header + other + read.replace('8M6D16M', '9M6D15M')
    counts = run_gene(tmp_path, header + other + read, 'save-codfreq', '--gene', 'g:1-30', *options)
    assert 'g,1,1,ATG,1,1\n' in counts


def test_one_reference_can_have_another_name(tmp_path: Path) -> None:
    read = READ.format(name='a', flag=0, ref='x')
    assert '9M6D15M' in run_gene(tmp_path, '@SQ\tSN:x\tLN:30\r\n' + read, 'save-sam')


@pytest.mark.parametrize(
    ('header', 'message'),
    [
        ('@SQ\tSN:a\tLN:30\n@SQ\tSN:b\tLN:30\n', 'has 2 references, and none of them is "gene"'),
        ('@SQ\tSN:a\tLN:31\n', '"a" has 31 bases in the SAM file, but 30 in the FASTA file'),
    ],
)
def test_wrong_reference(tmp_path: Path, header: str, message: str) -> None:
    with pytest.raises(InputError, match=message) as error:
        run_gene(tmp_path, header, 'save-sam')
    assert '-f SAM needs:\n  -i  SAM file (text, not BAM)' in error.value.message


@pytest.mark.parametrize('text', ['>a\nACGT\n', '@name\nACGT\n+\nIIII\n', 'a\t1\t2\n'])
def test_input_that_is_not_sam(tmp_path: Path, text: str) -> None:
    with pytest.raises(InputError, match='The input is not SAM'):
        run_gene(tmp_path, text, 'save-sam')


def test_no_reads(tmp_path: Path) -> None:
    for text in ('', '@SQ\tSN:gene\tLN:30\n'):
        assert run_gene(tmp_path, text, 'save-sam') == text


def test_secondary_and_unmapped_reads_do_not_count(tmp_path: Path) -> None:
    reads = ''.join(READ.format(name='a', flag=flag, ref='gene') for flag in (0, 256, 272, 4, 77))
    assert 'g,1,1,ATG,1,1\n' in run_gene(tmp_path, reads, 'save-codfreq', '--gene', 'g:1-30')
    rows = aligner_sets.reads(run_gene(tmp_path, reads, 'save-sam'))
    assert [row[5] for row in rows] == ['9M6D15M'] * 3 + ['8M6D16M'] * 2


def test_bam_file(tmp_path: Path) -> None:
    (tmp_path / 'reads.bam').write_bytes(gzip.compress(b'BAM\1'))
    (tmp_path / 'ref.fa').write_text(f'>gene\n{GENE}\n')
    files = ['-i', str(tmp_path / 'reads.bam'), '-o', str(tmp_path / 'out.sam'), '-r', str(tmp_path / 'ref.fa')]
    with pytest.raises(InputError, match='The input is not SAM'):
        cli(['-q', '-f', 'SAM', *files, 'codon-alignment', '1', '30', 'save-sam'], standalone_mode=False)
