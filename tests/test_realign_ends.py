"""Reads that start or end next to an insertion, with ``save-sam --realign-ends``.

The expected alignments are written by hand.
"""

import re
from pathlib import Path

import pytest

from postalign.entry import cli
from tests.regression import read_sets
from tests.test_keep_frameshifts import assert_reads_kept

LEFT = 'ATGGCACGTTTCAAGGATCCTGTTACACTGAGCGACAAAGTCTGGTACGGAATCCGTGCTCAA'  # codons 1 to 21
RIGHT = 'TGTGATCATTTAGGGCCAATGAACTCTAAAGACTATGTTCGACTTCCCGAGTGGAGTACAGTC'
REF = LEFT + RIGHT
POS = len(LEFT)
INS = 'CCAAGT'
WITH = LEFT + INS + RIGHT
WITH_CIGAR = f'{POS}M6I{len(RIGHT)}M'

Read = tuple[int, str, str]  # POS, CIGAR and bases


def realign(tmp_path: Path, reads: list[Read], *options: str) -> list[tuple[int, str]]:
    """Return the new POS and CIGAR of the reads"""
    (tmp_path / 'ref.fa').write_text(f'>ref\n{REF}\n')
    lines = [
        f'{i}\t0\tref\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t*\tNM:i:99' for i, (pos, cigar, seq) in enumerate(reads)
    ]
    (tmp_path / 'in.sam').write_text('@SQ\tSN:ref\tLN:126\n' + '\n'.join(lines) + '\n', newline='\n')
    files = ['-i', str(tmp_path / 'in.sam'), '-o', str(tmp_path / 'out.sam'), '-r', str(tmp_path / 'ref.fa')]
    steps = ['codon-alignment', '--min-gap-distance=15', '1', str(len(REF))]
    options = options or ('--realign-ends',)
    cli(['-f', 'SAM', *files, *steps, 'save-sam', '--keep-frameshifts', *options], standalone_mode=False)
    header, *output = (tmp_path / 'out.sam').read_text().splitlines()
    assert header == '@SQ\tSN:ref\tLN:126'
    assert [line.split('\t')[0] for line in output] == [str(i) for i in range(len(reads))]
    assert [line.split('\t')[9] for line in output] == [seq for _, _, seq in reads]
    results = []
    for line, (pos, cigar, seq) in zip(output, reads, strict=True):
        fields = line.split('\t')
        new = int(fields[3]), fields[5]
        if new != (pos, cigar):
            assert fields[11] == f'NM:i:{edit_distance(*new, seq)}'
        results.append(new)
    return results


def edit_distance(pos: int, cigar: str, seq: str) -> int:
    ref_idx, seq_idx, distance = pos - 1, 0, 0
    for size, op in re.findall(r'(\d+)(\D)', cigar):
        n = int(size)
        if op == 'M':
            distance += sum(a != b for a, b in zip(REF[ref_idx:][:n], seq[seq_idx:][:n], strict=True))
        distance += n * (op in 'ID')
        ref_idx += n * (op in 'MD')
        seq_idx += n * (op in 'MIS')
    return distance


def realign_one(tmp_path: Path, read: Read, others: int = 5) -> tuple[int, str]:
    """Realign a read next to reads that show the insertion"""
    results = realign(tmp_path, [(1, WITH_CIGAR, WITH)] * others + [read])
    assert results[:-1] == [(1, WITH_CIGAR)] * others
    return results[-1]


def test_off_by_default(tmp_path: Path) -> None:
    clipped = (1, f'{POS}M15S', WITH[: POS + 15])
    assert realign(tmp_path, [(1, WITH_CIGAR, WITH), (1, WITH_CIGAR, WITH), clipped], '--threads=1')[-1] == clipped[:2]


def test_clipped_end(tmp_path: Path) -> None:
    assert realign_one(tmp_path, (1, f'{POS}M15S', WITH[: POS + 15])) == (1, f'{POS}M6I9M')


def test_clipped_start(tmp_path: Path) -> None:
    # aligned from the first base after the insertion on
    assert realign_one(tmp_path, (POS + 1, '15S63M', WITH[POS - 9 :])) == (POS - 8, '9M6I63M')


def test_inserted_bases_aligned_as_mismatches(tmp_path: Path) -> None:
    assert realign_one(tmp_path, (1, f'4H{POS + 12}M3H', WITH[: POS + 12])) == (1, f'4H{POS}M6I6M3H')
    assert realign_one(tmp_path, (POS - 11, '4H75M3H', WITH[POS - 6 :])) == (POS - 5, '4H6M6I63M3H')


def test_operations_of_extended_cigars(tmp_path: Path) -> None:
    assert realign_one(tmp_path, (1, f'10=1X{POS - 11}=15S', 'ATGGCACGTTA' + WITH[11 : POS + 15])) == (1, f'{POS}M6I9M')


def test_other_bases_stay_clipped(tmp_path: Path) -> None:
    assert realign_one(tmp_path, (1, f'{POS}M22S', WITH[: POS + 15] + 'CCCCCCC')) == (1, f'{POS}M6I9M7S')
    assert realign_one(tmp_path, (POS + 1, '22S63M', 'AAAAAAA' + WITH[POS - 9 :])) == (POS - 8, '7S9M6I63M')


@pytest.mark.parametrize('size', range(9))
@pytest.mark.parametrize('beyond', [INS + RIGHT, RIGHT])
def test_end_too_short_to_know(tmp_path: Path, size: int, beyond: str) -> None:
    """With and without the insertion, the read does not count for the codon before it"""
    cigar = f'{POS}M{size}S' if size else f'{POS}M'
    assert realign_one(tmp_path, (1, cigar, LEFT + beyond[:size])) == (1, f'{POS - 3}M{size + 3}S')


@pytest.mark.parametrize('size', range(3, 9))
@pytest.mark.parametrize('beyond', [LEFT + INS, LEFT])
def test_start_too_short_to_know(tmp_path: Path, size: int, beyond: str) -> None:
    cigar = f'{size - 3}S66M' if size > 3 else '66M'
    assert realign_one(tmp_path, (POS - 2, cigar, beyond[-size:] + RIGHT)) == (POS + 1, f'{size}S63M')


@pytest.mark.parametrize(
    'read',
    [
        (1, '126M', REF),
        (1, f'{POS + 9}M', REF[: POS + 9]),
        (POS - 8, '72M', REF[POS - 9 :]),
        # mutations next to the insertion
        (1, '126M', LEFT + 'CCA' + RIGHT[3:]),
        (1, '126M', LEFT[:-3] + 'AGT' + RIGHT),
        # a clipped adapter
        (1, f'{POS}M12S', LEFT + 'CTGTCTCTTATA'),
        # other gaps
        (1, f'{POS}M3D60M', LEFT + RIGHT[3:]),
        (1, f'{POS + 2}M1D30M', REF[: POS + 2] + REF[POS + 3 : POS + 33]),
        # not next to the insertion
        (1, '30M', REF[:30]),
        (100, '27M', REF[99:]),
        # cannot be interpreted
        (1, f'{POS}M15N9M', REF[: POS + 9]),
        (1, f'{POS}M15S', LEFT),
        (120, f'{POS}M', LEFT),
        (0, f'{POS}M', LEFT),
    ],
)
def test_unchanged_reads(tmp_path: Path, read: Read) -> None:
    assert realign_one(tmp_path, read) == read[:2]


def test_unmapped_reads_and_short_lines(tmp_path: Path) -> None:
    assert realign_one(tmp_path, (0, '*', 'ACGT')) == (0, '*')


def test_only_common_insertions(tmp_path: Path) -> None:
    clipped = (1, f'{POS}M15S', WITH[: POS + 15])
    full, normal = (1, WITH_CIGAR, WITH), (1, '126M', REF)
    # one read is not enough, and at least 5% of the reads must have it
    assert realign(tmp_path, [full, clipped])[-1] == clipped[:2]
    assert realign(tmp_path, [full] * 5 + [normal] * 95 + [clipped])[-1] == (1, f'{POS}M6I9M')
    assert realign(tmp_path, [full] * 5 + [normal] * 96 + [clipped])[-1] == clipped[:2]
    # reads that end or start at the insertion do not show if they have it
    half = [(1, f'{POS}M', LEFT), (POS + 1, '63M', RIGHT)] * 60
    assert realign(tmp_path, [full] * 5 + [normal] * 95 + half + [clipped])[-1] == (1, f'{POS}M6I9M')


def test_insertions_that_are_not_codons(tmp_path: Path) -> None:
    clipped = (1, f'{POS}M15S', LEFT + 'CCAA' + RIGHT[:11])
    assert realign(tmp_path, [(1, f'{POS}M4I63M', LEFT + 'CCAA' + RIGHT)] * 9 + [clipped])[-1] == clipped[:2]


def test_most_similar_insertion(tmp_path: Path) -> None:
    reads: list[Read] = []
    for inserted, copies in ((INS, 9), ('CCAGAG', 6), ('CCA', 4)):
        reads += [(1, f'{POS}M{len(inserted)}I63M', LEFT + inserted + RIGHT)] * copies
    for inserted, size in ((INS, 6), ('CCAGAG', 6), ('CCA', 3)):
        clipped = (1, f'{POS}M{size + 12}S', LEFT + inserted + RIGHT[:12])
        assert realign(tmp_path, [*reads, clipped])[-1] == (1, f'{POS}M{size}I12M')


@pytest.mark.parametrize('copies', [3, 30])
def test_next_gap_is_aligned_like_in_other_reads(tmp_path: Path, copies: int) -> None:
    """Bases after a second insertion do not match the reference anymore"""
    seq = LEFT + INS + RIGHT[:18] + 'GGCCAC' + RIGHT[18:]
    full = (1, f'{POS}M6I18M6I45M', seq)
    end = (1, f'{POS}M45S', seq[: POS + 45])
    results = realign(tmp_path, [full] * copies + [end])
    assert results == [full[:2]] * copies + [(1, f'{POS}M6I18M6I15M')]

    seq = LEFT[:45] + 'GGCCAC' + LEFT[45:] + INS + RIGHT
    full = (1, '45M6I18M6I63M', seq)
    start = (POS + 1, '45S63M', seq[-108:])
    results = realign(tmp_path, [full] * copies + [start])
    assert results == [full[:2]] * copies + [(31, '15M6I18M6I63M')]


def test_next_deletion(tmp_path: Path) -> None:
    seq = LEFT + INS + RIGHT[:18] + RIGHT[24:]
    full = (1, f'{POS}M6I18M6D39M', seq)
    # 45 bases after the insertion are needed to learn from a read
    assert realign(tmp_path, [full, full, (1, f'{POS}M42S', seq[: POS + 42])])[-1] == (1, f'{POS}M6I18M6D18M')


@pytest.mark.parametrize('platform', read_sets.PLATFORMS)
def test_platform_reads(platform: str) -> None:
    """The bases of all reads stay the same, whatever the number of threads"""
    lines = read_sets.align(platform, '1', '--realign-ends')
    assert_reads_kept(read_sets.load(platform).splitlines(), lines)
    assert read_sets.align(platform, '3', '--realign-ends') == lines
    normal = read_sets.align(platform)
    assert len(lines) == len(normal)
    changed = [(a, b) for a, b in zip(normal, lines, strict=True) if a != b]
    assert bool(changed) == (platform != 'pacbio')
