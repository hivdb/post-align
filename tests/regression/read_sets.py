"""Public SRA reads of five sequencing platforms, aligned with ``--keep-frameshifts``,
without and with ``--compare-reads``.

The released version of Sierra has no such options, so the expected results are
those of the code that introduced them.  After an intended change, rewrite them and review
what is different::

    uv run python -m tests.regression.read_sets
"""

import lzma
import tempfile
from pathlib import Path

from postalign.entry import cli
from tests.regression import common

# options by kind of expected results
KINDS: dict[str, list[str]] = {'expected': [], 'compared': ['--compare-reads']}
PLATFORMS = ['illumina', 'ion_torrent', 'ls454', 'pacbio', 'nanopore']

# ranges and options of codfreq
STEPS = [
    *['codon-alignment', '--min-gap-distance=15', '790', '2085'],  # gag
    *['codon-alignment', '--min-gap-distance=15', '2253', '2549'],  # PR
    *['codon-alignment', '--min-gap-distance=15'],  # RT
    *['--gap-placement-score=2756/3ins:20,2756/6ins:30,2756/9ins:40,2756/12ins:50', '2550', '4229'],
    *['codon-alignment', '--min-gap-distance=15', '--gap-placement-score=4994/6ins:20', '4230', '5039'],  # IN
    *['codon-alignment', '--min-gap-distance=15', '6309', '8378'],  # env
    *['codon-alignment', '--min-gap-distance=15', '8797', '9414'],  # nef
]


def load(platform: str) -> str:
    return lzma.decompress((common.DATA / f'reads_{platform}.sam.xz').read_bytes()).decode()


def load_expected(platform: str, kind: str = 'expected') -> list[str]:
    return lzma.decompress(_expected_path(platform, kind).read_bytes()).decode().splitlines()


def align(platform: str, threads: str = '1', *options: str) -> list[str]:
    """Return the lines of the new SAM file"""
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / 'in.sam').write_text(load(platform))
        files = ['-i', f'{tmp}/in.sam', '-o', f'{tmp}/out.sam', '-r', str(common.DATA / 'hiv1.reference.fasta')]
        cli(
            ['-f', 'SAM', *files, *STEPS, 'save-sam', '--keep-frameshifts', '--threads', threads, *options],
            standalone_mode=False,
        )
        return (Path(tmp) / 'out.sam').read_text().splitlines()


def summarize(lines: list[str]) -> list[str]:
    """Name, position, CIGAR and tags of each read"""
    rows = [line.split('\t') for line in lines if not line.startswith('@')]
    return ['\t'.join([row[0], row[3], row[5], *row[11:]]) for row in rows]


def _expected_path(platform: str, kind: str) -> Path:
    return common.DATA / f'reads_{platform}.{kind}.tsv.xz'


if __name__ == '__main__':
    for name in PLATFORMS:
        for one, extra in KINDS.items():
            text = '\n'.join(summarize(align(name, '1', *extra))) + '\n'
            _expected_path(name, one).write_bytes(lzma.compress(text.encode()))
