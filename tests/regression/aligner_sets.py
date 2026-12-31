"""Public SRA reads aligned by different programs, for ``-f SAM``, and sequences aligned
by programs for multiple sequence alignment, for ``-f MSA``.

``aligners.json.xz`` has the output of each program for the same reads: Illumina reads of
DRR030225, and Nanopore reads (``reads_nanopore.sam.xz``) for the programs that align long
reads.  The commands are in ``COMMANDS``.  After an intended change, rewrite the
expected results and review what is different::

    uv run python -m tests.regression.aligner_sets
"""

import json
import lzma
import tempfile
from pathlib import Path

from postalign.entry import cli
from tests.regression import common

COMMANDS: dict[str, str] = {
    'bowtie2': 'bowtie2 -x ref -1 1.fq -2 2.fq',
    'bowtie2_local': 'bowtie2 --local --rdg 15,3 --rfg 15,3 --xeq -x ref -U 1.fq,2.fq',
    'bowtie2_all': 'bowtie2 --local -k 3 -x ref -U 1.fq,2.fq',
    'bwa': 'bwa mem ref.fa 1.fq 2.fq',
    'hisat2': 'hisat2 -x ref -U 1.fq,2.fq',
    'bbmap': 'bbmap.sh ref=ref.fa in=1.fq in2=2.fq sam=1.4',
    'minimap2': 'minimap2 -a ref.fa 1.fq 2.fq',
    'nanopore_minimap2': 'minimap2 -ax map-ont --eqx ref.fa reads.fq',
    'nanopore_ngmlr': 'ngmlr -r ref.fa -q reads.fq -x ont',
    'nanopore_winnowmap': 'winnowmap -ax map-ont ref.fa reads.fq',
    'nanopore_lra': 'lra align -ONT ref.fa reads.fq -p s',
    'nanopore_last': 'lastal -Q1 ref reads.fq | maf-convert -d sam',
}
KINDS: dict[str, list[str]] = {
    'merged': [],
    'reads': ['--keep-frameshifts'],
    'compared': ['--keep-frameshifts', '--compare-reads'],
}
STEPS = [
    *['codon-alignment', '--min-gap-distance=15', '2253', '2549'],  # PR
    *['codon-alignment', '--min-gap-distance=15', '2550', '4229'],  # RT
]
REFERENCE = common.DATA / 'hiv1.reference.fasta'


def load(name: str = 'aligners.json.xz') -> dict[str, str]:
    data: dict[str, str] = json.loads(lzma.decompress((common.DATA / name).read_bytes()))
    return data


def run(sam: str, *output_step: str) -> str:
    """Return the new file."""
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / 'in.sam').write_text(sam, newline='\n')
        files = ['-i', f'{tmp}/in.sam', '-o', f'{tmp}/out', '-r', str(REFERENCE)]
        cli(['-q', '-f', 'SAM', *files, *STEPS, *output_step], standalone_mode=False)
        return (Path(tmp) / 'out').read_text()


def reads(sam: str) -> list[list[str]]:
    return [line.split('\t') for line in sam.splitlines() if not line.startswith('@')]


def summarize(sam: str) -> str:
    """Name, flag, position, CIGAR and edit distance of each read"""
    rows = [[*row[:2], row[3], row[5], *(tag for tag in row[11:] if tag.startswith('NM:'))] for row in reads(sam)]
    return '\n'.join('\t'.join(row) for row in rows)


if __name__ == '__main__':
    expected = {
        f'{name}-{kind}': summarize(run(sam, 'save-sam', *options))
        for name, sam in load().items()
        for kind, options in KINDS.items()
    }
    (common.DATA / 'aligners.expected.json.xz').write_bytes(lzma.compress(json.dumps(expected, indent=1).encode()))
