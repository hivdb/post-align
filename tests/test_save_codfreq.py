"""Codon counts of short reads, with ``save-codfreq``.

The small cases are written by hand. The public read sets are compared with a slow and
simple version that counts the output of ``save-sam``.
"""

import csv
import re
from collections import Counter, defaultdict
from pathlib import Path

import pytest
from click.testing import CliRunner

from postalign.entry import cli
from postalign.models import NAPosition, Sequence
from postalign.processors.codon_alignment import codon_align, parse_gap_placement_score
from postalign.utils.group_by_codons import group_by_codons
from tests.regression import common, read_sets

REF = 'ATGAAAGACAGTACTAAATGGAGAAAACTAGTAGAT'
HEADER = 'gene,position,total,codon,count,total_quality_score'

Read = tuple[int, str, str, str]  # POS, CIGAR, bases and qualities


def save_codfreq(tmp_path: Path, reads: list[Read], *args: str) -> list[str]:
    """Return the lines of the CodFreq file"""
    (tmp_path / 'ref.fa').write_text(f'>ref\n{REF}\n')
    lines = [f'r{i}\t0\tref\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t{q}\n' for i, (pos, cigar, seq, q) in enumerate(reads)]
    (tmp_path / 'in.sam').write_text('@SQ\tSN:ref\tLN:36\n' + ''.join(lines), newline='\n')
    files = ['-i', str(tmp_path / 'in.sam'), '-o', str(tmp_path / 'out.codfreq'), '-r', str(tmp_path / 'ref.fa')]
    cli(['-q', '-f', 'SAM', *files, *args], standalone_mode=False)
    return (tmp_path / 'out.codfreq').read_text().splitlines()


def test_codons_of_a_gene(tmp_path: Path) -> None:
    reads = [
        (1, '9M', 'ATGAAAGAC', 'IIIIIIIII'),
        (1, '9M', 'ATGCAAGAC', 'IIIIIIIII'),
        (2, '8M', 'tgAAAGAC', '*'),  # begins inside the first codon
        (4, '6M', 'aaaGAC', '!!!II+'),
    ]
    assert save_codfreq(tmp_path, reads, 'save-codfreq', '--gene', 'A:1-9', '--gene', 'B:4-6') == [
        HEADER,
        'A,1,2,ATG,2,80',
        'A,2,4,AAA,3,41',  # 40 + 1 without qualities + 0
        'A,2,4,CAA,1,40',
        'A,3,4,GAC,4,111',  # the mean of 40, 40 and 10 is 30
        'B,1,4,AAA,3,41',
        'B,1,4,CAA,1,40',
    ]


def test_gaps_and_clipped_ends(tmp_path: Path) -> None:
    reads = [
        (1, '6M3I3M', 'ATGAAACCCGAC', 'IIIIIIIIIIII'),  # inserted bases belong to the codon before
        (1, '3M3D3M', 'ATGGAC', 'II5III'),  # a deletion has the quality of the base before
        (1, '2S6M3S', 'GGATGAAAGAC', 'IIIIIIIIIII'),
        (1, '2H1I6M2I', 'GATGAAACC', 'IIIIIIIII'),
    ]
    assert save_codfreq(tmp_path, reads, 'save-codfreq', '--gene', 'A:1-9') == [
        HEADER,
        'A,1,4,ATG,4,153',
        'A,2,4,---,1,20',
        'A,2,4,AAA,2,80',
        'A,2,4,AAACCC,1,40',
        'A,3,2,GAC,2,80',
    ]


def test_mean_quality_is_rounded_to_the_even_number(tmp_path: Path) -> None:
    # bases with the qualities 0 and 1: the means are 0.5 (0), 1.5 (2) and 2.5 (2)
    for quals, expected in (('!"!"', 0), ('"#"#', 2), ('#$#$', 2)):
        reads = [(1, '3M1I3M', 'ATGAAAA', f'{quals}III')]
        assert save_codfreq(tmp_path, reads, 'save-codfreq', '--gene', 'A:1-6')[1] == f'A,1,1,ATGA,1,{expected}'


def test_ranges_of_a_gene(tmp_path: Path) -> None:
    """A codon of two exons, and a base that is read twice (ribosomal slippage)"""
    reads = [(1, '36M', REF, '*'), (1, '10M', REF[:10], '*')]
    rows = save_codfreq(tmp_path, reads, 'save-codfreq', '--gene', 'exons:1-4,10-14', '--gene', 'slippage:1-6,6-8')
    assert rows[1:] == [
        'exons,1,2,ATG,2,2',
        'exons,2,1,AAG,1,1',
        'exons,3,1,TAC,1,1',
        'slippage,1,2,ATG,2,2',
        'slippage,2,2,AAA,2,2',
        'slippage,3,2,AGA,2,2',
    ]


def test_unusable_reads_are_not_counted(tmp_path: Path) -> None:
    reads = [
        (0, '*', 'ATG', 'III'),
        (0, '3M', 'ATG', 'III'),
        (1, '9M', 'ATG', 'III'),
        (1, '3M', '*', '*'),
        (1, '3M', 'ATG', 'II'),
    ]
    assert save_codfreq(tmp_path, reads, 'save-codfreq', '--gene', 'A:1-9') == [HEADER]


def test_untranslated_regions(tmp_path: Path) -> None:
    reads = [
        (1, '3M', 'ACG', '*'),
        (1, '3M', 'ATG', '*'),  # a tie: the base of the first read
        (3, '1M2I3M', 'GCCAAA', '*'),
        (3, '1M1I3M', 'GCAAA', '*'),
        (3, '1M1I3M', 'GCAAA', '*'),  # 3 of 5 reads have one inserted base, only 1 has two
        (8, '1M1D1M', 'AA', '*'),
    ]
    args = ['save-codfreq', '--untranslated', "5'UTR:1-10", '--untranslated', 'b:3-3', '--gene', 'A:4-6']
    assert save_codfreq(tmp_path, reads, *args) == [
        '# --- untranslated regions begin ---',
        "# 5'UTR 1..10: ACGCAAANA-A",
        '# b 3..3: GC',
        '# --- untranslated regions end ---',
        HEADER,
        'A,1,3,AAA,3,3',
    ]


def test_gaps_move_to_the_codon(tmp_path: Path) -> None:
    """The reads are codon-aligned before they are counted"""
    reads = [(1, '36M', REF, '*'), (1, '36M', REF, '*'), (1, '8M3D25M', REF[:8] + REF[11:], '*')]
    steps = ['codon-alignment', '1', '36']
    rows = save_codfreq(tmp_path, reads, *steps, 'save-codfreq', '--keep-frameshifts', '--gene', 'A:1-36')
    assert [row for row in rows if '-' in row] == ['A,4,3,---,1,1']


def test_frameshifts_of_the_consensus_are_merged(tmp_path: Path) -> None:
    """Most reads have a deletion and an insertion close to each other"""
    gapped = (1, '10M1D6M1I19M', REF[:10] + REF[11:17] + 'C' + REF[17:], '*')
    steps = ['codon-alignment', '--min-gap-distance=15', '1', '36']
    args = ['save-codfreq', '--keep-frameshifts', '--gene', 'A:1-36']
    rows = save_codfreq(tmp_path, [gapped] * 2, *steps, *args)
    assert len(rows) == 13
    assert not [row for row in rows[1:] if re.search(r'-|[ACGT]{4}', row)]
    # they stay without codon alignment, and in a minority of the reads
    assert 'A,4,2,A-T,2,2' in save_codfreq(tmp_path, [gapped] * 2, *args)
    assert 'A,4,5,A-T,2,2' in save_codfreq(tmp_path, [gapped] * 2 + [(1, '36M', REF, '*')] * 3, *steps, *args)


def test_changed_codons_join_the_same_ones(tmp_path: Path) -> None:
    """The consensus becomes a codon that other reads have already"""
    gapped = (1, '10M1D6M1I19M', REF[:10] + REF[11:17] + 'C' + REF[17:], 'I' * 36)
    steps = ['codon-alignment', '--min-gap-distance=15', '1', '36']
    args = ['save-codfreq', '--keep-frameshifts', '--gene', 'A:1-36']
    merged = save_codfreq(tmp_path, [gapped] * 3, *steps, *args)[4]
    codon = merged.split(',')[3]
    normal = REF[:9] + codon + REF[12:]
    assert save_codfreq(tmp_path, [gapped] * 3 + [(1, '36M', normal, 'I' * 36)], *steps, *args)[4] == (
        f'A,4,4,{codon},4,160'
    )


@pytest.mark.parametrize(
    ('args', 'message'),
    [
        ([], 'needs --gene or --untranslated'),
        (['--gene', '1-9'], 'not in the format'),
        (['--gene', 'A:1'], 'not in the format'),
        (['--gene', 'A,B:1-9'], 'not in the format'),
        (['--gene', 'A:9-1'], 'ends before it starts'),
        (['--untranslated', 'A:0-1'], 'starts before 1'),
        (['--gene', 'A:1-3', '--gene', 'A:4-6'], 'given twice'),
    ],
)
def test_usage_errors(tmp_path: Path, args: list[str], message: str) -> None:
    for name in ('in.sam', 'ref.fa'):
        (tmp_path / name).write_text('')
    files = ['-i', str(tmp_path / 'in.sam'), '-o', str(tmp_path / 'out'), '-r', str(tmp_path / 'ref.fa')]
    result = CliRunner().invoke(cli, ['-f', 'SAM', *files, 'save-codfreq', *args])
    assert result.exit_code == 2
    assert message in re.sub(r'\s+', ' ', result.output)


# -----------------------------------------------------------------------
# Public reads
# -----------------------------------------------------------------------

GENES = {'gag': (790, 2085), 'PR': (2253, 2549), 'RT': (2550, 4229), 'IN': (4230, 5039), 'env': (6309, 8378)}
CodonCounts = dict[int, dict[str, list[int]]]


def count_simply(lines: list[str], start: int, end: int) -> CodonCounts:
    """Position, codon, and the mean quality of each read"""
    counts: CodonCounts = defaultdict(lambda: defaultdict(list))
    for line in lines:
        if line.startswith('@'):
            continue
        fields = line.split('\t')
        pos, idx, seq, quals = int(fields[3]), 0, fields[9], fields[10]
        bases: dict[int, list[tuple[str, int]]] = {}
        for size, op in re.findall(r'(\d+)([MIDS])', fields[5]):
            for _ in range(int(size)):
                quality = 1 if quals == '*' else ord(quals[max(idx - (op == 'D'), 0)]) - 33
                if op in 'MD':
                    bases[pos] = [(seq[idx] if op == 'M' else '-', quality)]
                    pos += 1
                elif bases:
                    bases[pos - 1].append((seq[idx], quality))
                idx += op != 'D'
        if bases:
            del bases[pos - 1][1:]
        for first in range(start, end, 3):
            if all(one in bases for one in range(first, first + 3)):
                codon = [base for one in range(first, first + 3) for base in bases[one]]
                mean = round(sum(quality for _, quality in codon) / len(codon))
                counts[(first - start) // 3 + 1][''.join(na for na, _ in codon)].append(mean)
    return counts


def align_consensus_simply(counts: CodonCounts, ref: str, scores: str) -> None:
    """Codon-align the most frequent codons with the Python version of the algorithm"""
    consensus = {pos: max(codons, key=lambda codon: len(codons[codon])) for pos, codons in counts.items()}
    size = len(ref) // 3
    codons = [consensus.get(pos, '---') for pos in range(1, size + 1)]
    refs = [ref[i * 3 : i * 3 + 3] + '-' * (len(codon) - 3) for i, codon in enumerate(codons)]
    pair = [
        Sequence(
            header='',
            description='',
            seqtext=NAPosition.init_from_bytes(''.join(text).encode()),
            seqid=1,
            seqtype=NAPosition,
            abs_seqstart=0,
            skip_invalid=True,
        )
        for text in (refs, codons)
    ]
    ref_seq, seq = codon_align(
        *pair, 15, 10, parse_gap_placement_score(scores), min(consensus) * 3 - 2, max(consensus) * 3
    )
    for pos, codon in enumerate(group_by_codons(list(ref_seq.seqtext), list(seq.seqtext))[1], start=1):
        text = NAPosition.as_bytes(codon).decode()
        if pos in consensus and text != consensus[pos]:
            counts[pos][text].extend(counts[pos].pop(consensus[pos]))


@pytest.mark.parametrize('threads', ['1', '3'])
@pytest.mark.parametrize('platform', read_sets.PLATFORMS)
def test_public_reads(platform: str, threads: str, tmp_path: Path) -> None:
    reference = common.DATA / 'hiv1.reference.fasta'
    ref = ''.join(reference.read_text().split('\n')[1:])
    (tmp_path / 'in.sam').write_text(read_sets.load(platform))
    files = ['-i', str(tmp_path / 'in.sam'), '-o', str(tmp_path / 'out.csv'), '-r', str(reference)]
    options = ['--keep-frameshifts', '--compare-reads', '--threads', threads]
    genes = [arg for name, (start, end) in GENES.items() for arg in ('--gene', f'{name}:{start}-{end}')]
    cli(['-q', '-f', 'SAM', *files, *read_sets.STEPS, 'save-codfreq', *options, *genes], standalone_mode=False)
    found: dict[str, dict[tuple[int, str], tuple[int, int]]] = defaultdict(dict)
    totals: dict[tuple[str, int], int] = {}
    with open(tmp_path / 'out.csv') as fp:
        for row in csv.DictReader(fp):
            pos = int(row['position'])
            found[row['gene']][pos, row['codon']] = int(row['count']), int(row['total_quality_score'])
            assert totals.setdefault((row['gene'], pos), int(row['total'])) == int(row['total'])

    lines = read_sets.align(platform, '1', '--compare-reads')
    sums: Counter[tuple[str, int]] = Counter()
    for name, (start, end) in GENES.items():
        counts = count_simply(lines, start, end)
        if counts:
            scores = {
                'RT': '207/3ins:20,207/6ins:30,207/9ins:40,207/12ins:50',
                'IN': '765/6ins:20',
            }.get(name, '')
            align_consensus_simply(counts, ref[start - 1 : end], scores)
        expected = {
            (pos, codon): (len(quals), sum(quals)) for pos, codons in counts.items() for codon, quals in codons.items()
        }
        assert found[name] == expected
        assert list(found[name]) == sorted(expected)
        for (pos, _), (num, _) in expected.items():
            sums[name, pos] += num
    assert totals == sums
    assert len(totals) > 50


# most reads have an inserted base after position 8, and a deleted one at position 12
SHIFTED = REF[:8] + 'C' + REF[8:11] + REF[12:]
SHIFTED_READS: list[Read] = [(1, '8M1I3M1D24M', SHIFTED, '*')] * 2 + [(1, '36M', REF, '*')]


@pytest.mark.parametrize(
    'steps',
    [
        ['codon-alignment', '1', '36'],
        ['codon-alignment', '--gap-placement-score', '6ins:20,7/3del:20,16del:5', '1', '36'],
        ['codon-alignment', '1', '15', 'codon-alignment', '16', '36'],
        ['codon-alignment', '--window-size=2', '1', '9', 'codon-alignment', '10', '36'],
        ['codon-alignment', '--min-gap-distance=1', '1', '36', 'codon-alignment', '1', '36'],
    ],
)
def test_ranges_that_meet_are_like_one(tmp_path: Path, steps: list[str]) -> None:
    """The place where a gene is split into ranges makes no difference"""
    reads: list[Read] = [*SHIFTED_READS, (4, '6M3D9M', REF[3:9] + REF[12:21], '*')]
    args = ['save-codfreq', '--keep-frameshifts', '--gene']
    expected = save_codfreq(tmp_path, reads, *steps, *args, 'A:1-36')
    assert expected != save_codfreq(tmp_path, reads, *args, 'A:1-36')
    for cut in range(1, 36):
        if '--window-size=2' in steps and cut in (10, 11):
            continue  # the second step begins in a codon of both ranges, and leaves it out
        rows = save_codfreq(tmp_path, reads, *steps, *args, f'A:1-{cut},{cut + 1}-36')
        assert rows == expected, cut


def test_steps_without_a_covered_codon_do_nothing(tmp_path: Path) -> None:
    args = ['save-codfreq', '--keep-frameshifts', '--gene', 'A:2-22']
    middle: list[Read] = [(8, '4M1I2M1D3M', REF[7:11] + 'C' + REF[11:13] + REF[14:17], '*')]
    for steps in (
        ['codon-alignment', '1', '4'],  # less than a codon of the gene
        ['codon-alignment', '2', '7'],  # before the read
        ['codon-alignment', '17', '22'],  # after the read
        ['codon-alignment', '23', '36'],  # after the gene
    ):
        rows = save_codfreq(tmp_path, middle, *steps, *args)
        assert len(rows) > 2
        assert rows == save_codfreq(tmp_path, middle, *args)
