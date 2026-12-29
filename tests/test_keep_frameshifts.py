"""Short reads with ``save-sam --keep-frameshifts``."""

import lzma
import re
from itertools import groupby
from pathlib import Path

import pytest

from postalign.entry import cli
from tests.regression import common

# codons: ATG AAA GAC AGT ACT AAA TGG AGA AAA CTA GTA GAT
REF = 'ATGAAAGACAGTACTAAATGGAGAAAACTAGTAGAT'
# RT 98 to 109
RT_98 = 'GCAGGGTTAAAAAAGAAAAAATCAGTAACAGTACTG'


def realign(tmp_path: Path, ref: str, seq: str, *options: str) -> tuple[str, str]:
    """Send an alignment through a SAM file and return the new one"""
    ref_bases = ref.replace('-', '')
    assert ref_bases in (REF, RT_98)
    ops = ['I' if r == '-' else 'D' if s == '-' else 'M' for r, s in zip(ref, seq, strict=True)]
    cigar = ''.join(f'{len(list(run))}{op}' for op, run in groupby(ops))
    bases = seq.replace('-', '')
    (tmp_path / 'ref.fa').write_text(f'>ref\n{ref_bases}\n')
    (tmp_path / 'in.sam').write_text(f'r1\t0\tref\t1\t60\t{cigar}\t*\t0\t0\t{bases}\t*\n')
    files = ['-i', str(tmp_path / 'in.sam'), '-o', str(tmp_path / 'out.sam'), '-r', str(tmp_path / 'ref.fa')]
    steps = ['codon-alignment', '--min-gap-distance=15', '1', '36']
    cli(['-f', 'SAM', *files, *steps, 'save-sam', *options], standalone_mode=False)

    fields = (tmp_path / 'out.sam').read_text().rstrip('\n').split('\t')
    assert (fields[3], fields[9]) == ('1', bases)
    new_ref, new_seq, ref_idx, seq_idx = '', '', 0, 0
    for size, op in re.findall(r'(\d+)([MID])', fields[5]):
        n = int(size)
        new_ref += '-' * n if op == 'I' else ref_bases[ref_idx : ref_idx + n]
        new_seq += '-' * n if op == 'D' else bases[seq_idx : seq_idx + n]
        ref_idx += n * (op != 'I')
        seq_idx += n * (op != 'D')
    return new_ref, new_seq


# name, input, result without the option, result with it (reference and read)
CASES = [
    (
        # merging both errors makes AGA CAG TAC TAA from GAC AGT ACT AAA
        'insertion_and_deletion_error',
        ('ATGA-AAGACAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAAGACAGTACT-AATGGAGAAAACTAGTAGAT'),
        ('ATGAAAGACAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAAGACAGTACTAATGGAGAAAACTAGTAGAT'),
        ('ATGA-AAGACAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAAGACAGTACT-AATGGAGAAAACTAGTAGAT'),
    ),
    (
        # three separate errors are not a deleted codon
        'three_deletion_errors',
        ('ATGAAAGACAGTACTAAATGGAGAAAACTAGTAGAT', 'ATG-AAGACA-TACTAAATG-AGAAAACTAGTAGAT'),
        None,
        ('ATGAAAGACAGTACTAAATGGAGAAAACTAGTAGAT', 'ATG-AAGACA-TACTAAATG-AGAAAACTAGTAGAT'),
    ),
    (
        'single_missing_base',
        ('ATGAAAGACAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGACA-TACTAAATGGAGAAAACTAGTAGAT'),
        ('ATGAAAGACAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGACAT-ACTAAATGGAGAAAACTAGTAGAT'),
        ('ATGAAAGACAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGACA-TACTAAATGGAGAAAACTAGTAGAT'),
    ),
    (
        # AGT is deleted
        'deleted_codon_out_of_frame',
        ('ATGAAAGACAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGA---CACTAAATGGAGAAAACTAGTAGAT'),
        ('ATGAAAGACAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGAC---ACTAAATGGAGAAAACTAGTAGAT'),
        ('ATGAAAGACAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGAC---ACTAAATGGAGAAAACTAGTAGAT'),
    ),
    (
        'deleted_codon_split_by_the_aligner',
        ('ATGAAAGACAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGAC-A--CTAAATGGAGAAAACTAGTAGAT'),
        ('ATGAAAGACAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGAC---ACTAAATGGAGAAAACTAGTAGAT'),
        ('ATGAAAGACAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGAC---ACTAAATGGAGAAAACTAGTAGAT'),
    ),
    (
        # S68G and T69N in RT, as minimap2 aligned one of six reads of SRR8280907
        'replaced_codons',
        ('ATGAAAGA---CAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGATGGCA--AC-AAATGGAGAAAACTAGTAGAT'),
        ('ATGAAAGACAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGATGGCAACAAATGGAGAAAACTAGTAGAT'),
        ('ATGAAAGACAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGATGGCAACAAATGGAGAAAACTAGTAGAT'),
    ),
    (
        # the same with a missing base: no codon may look deleted
        'replaced_codons_and_deletion_error',
        ('ATGAAAGA--CAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGAGGCA--AC-AAATGGAGAAAACTAGTAGAT'),
        None,
        ('ATGAAAGA--CAGTACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGAGGCA--AC-AAATGGAGAAAACTAGTAGAT'),
    ),
    (
        # RT 69 insertion of DRR030242, split by three bases that match by chance
        'inserted_codons_split_by_the_aligner',
        ('ATGAAAGACA-----GTA-CTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGACAAATCTGTAGCTAAATGGAGAAAACTAGTAGAT'),
        ('ATGAAAGACAGTACT------AAATGGAGAAAACTAGTAGAT', 'ATGAAAGACAAATCTGTAGCTAAATGGAGAAAACTAGTAGAT'),
        ('ATGAAAGACAGTACT------AAATGGAGAAAACTAGTAGAT', 'ATGAAAGACAAATCTGTAGCTAAATGGAGAAAACTAGTAGAT'),
    ),
    (
        'inserted_codon_near_error',
        ('ATGAAAGACAG---TACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGACAGTTCTACTAAATGGA-AAAACTAGTAGAT'),
        None,
        ('ATGAAAGACAGT---ACTAAATGGAGAAAACTAGTAGAT', 'ATGAAAGACAGTTCTACTAAATGGA-AAAACTAGTAGAT'),
    ),
    (
        # Nanopore reads often miss bases of both runs of A: K102 is not deleted
        'homopolymer_errors',
        (RT_98, 'GCAGGGTT-AAAAAG--AAAATCAGTAACAGTACTG'),
        None,
        (RT_98, 'GCAGGGTT-AAAAAG--AAAATCAGTAACAGTACTG'),
    ),
    (
        # merging both gaps would turn AAA into the stop codon TAA
        'errors_that_would_make_a_stop_codon',
        (REF, 'ATGAAAGACAGT--TAA-TGGAGAAAACTAGTAGAT'),
        (REF, 'ATGAAAGACAGT---TAATGGAGAAAACTAGTAGAT'),
        (REF, 'ATGAAAGACAGT--TAA-TGGAGAAAACTAGTAGAT'),
    ),
    (
        # a stop codon that the read already has stays, and so does the merge
        'real_stop_codon_between_deleted_codons',
        (REF, 'ATGAAA---TGA---AAATGGAGAAAACTAGTAGAT'),
        (REF, 'ATGAAA------TGAAAATGGAGAAAACTAGTAGAT'),
        (REF, 'ATGAAA------TGAAAATGGAGAAAACTAGTAGAT'),
    ),
]


@pytest.mark.parametrize(('before', 'merged', 'kept'), [case[1:] for case in CASES], ids=[case[0] for case in CASES])
def test_crafted_reads(
    tmp_path: Path, before: tuple[str, str], merged: tuple[str, str] | None, kept: tuple[str, str]
) -> None:
    default = realign(tmp_path, *before)
    if merged is None:
        assert default != kept
    else:
        assert default == merged
    assert realign(tmp_path, *before, '--merge-frameshifts') == default
    assert realign(tmp_path, *before, '--keep-frameshifts') == kept


def gap_runs(cigar: str) -> list[int]:
    return [int(size) for size in re.findall(r'(\d+)[ID]', cigar)]


@pytest.mark.parametrize('threads', ['1', '4'])
def test_sra_reads(tmp_path: Path, threads: str) -> None:
    """Only whole codons are created or moved, and every read keeps its bases"""
    text = lzma.decompress((common.DATA / 'reads.sam.xz').read_bytes()).decode()
    (tmp_path / 'in.sam').write_text(text)
    profile = common.PROFILES['hiv1_pol']
    files = ['-i', str(tmp_path / 'in.sam'), '-o', str(tmp_path / 'out.sam')]
    files += ['-r', str(common.DATA / profile['reference'])]
    steps = profile['args'][: profile['args'].index('save-json')]
    cli(['-f', 'SAM', *files, *steps, 'save-sam', '--keep-frameshifts', '--threads', threads], standalone_mode=False)

    old_lines, new_lines = text.splitlines(), (tmp_path / 'out.sam').read_text().splitlines()
    assert len(old_lines) == len(new_lines)
    changed = 0
    for old_line, new_line in zip(old_lines, new_lines, strict=True):
        if old_line == new_line:
            continue
        changed += 1
        old, new = old_line.split('\t'), new_line.split('\t')
        assert old[:3] == new[:3]
        assert old[9:11] == new[9:11]
        assert sum(int(n) for n in re.findall(r'(\d+)[MIS=X]', new[5])) == len(new[9])
        old_shifts = sorted(n for n in gap_runs(old[5]) if n % 3)
        new_shifts = sorted(n for n in gap_runs(new[5]) if n % 3)
        # frameshifts can only disappear, by merging into whole codons
        assert all(new_shifts.count(n) <= old_shifts.count(n) for n in new_shifts)
    assert changed > 100
