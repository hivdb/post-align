"""Examples of sequences that were joined in a wrong way, made from HIV-1 pol sequences.

Run ``uv run python -m tests.regression.misassembled`` with minimap2 on the PATH to store what
minimap2 gives for them, which the tests use instead of minimap2.
"""

import json
import lzma
import subprocess
import tempfile
from pathlib import Path

from postalign.parsers.misassembly import COMPLEMENT, MINIMAP2_OPTS

from . import common

STORED = common.DATA / 'misassembled.json.xz'
REFERENCE = common.DATA / common.PROFILES['hiv1_pol']['reference']
OPTIONS = '-k 6 -w 3 --score-N 0 --secondary no --no-long-join'
# parts as (start, end, reverse complement), as fractions of the sequence, in the order of the example
KINDS: dict[str, list[tuple[float, float, bool]]] = {
    'intact': [(0, 1, False)],
    'whole reversed': [(0, 1, True)],
    'end reversed': [(0, 0.6, False), (0.6, 1, True)],
    'begin reversed': [(0, 0.3, True), (0.3, 1, False)],
    'middle reversed': [(0, 0.3, False), (0.3, 0.6, True), (0.6, 1, False)],
    'two reversed': [(0, 0.25, True), (0.25, 0.75, False), (0.75, 1, True)],
    'wrong order': [(0.5, 1, False), (0, 0.5, False)],
    'wrong order, reversed': [(0.5, 1, True), (0, 0.5, False)],
}


def turn(text: str) -> str:
    return text.translate(COMPLEMENT)[::-1]


def make_examples() -> list[tuple[str, str, str, list[tuple[int, int, bool]]]]:
    """Kind, original sequence, example, and the parts that must be found, from base 1"""
    fasta = lzma.decompress((common.DATA / 'hiv1_pol.fasta.xz').read_bytes()).decode()
    originals = [''.join(record.split('\n')[1:]).upper() for record in fasta.split('>')[1:]]
    originals = [text for text in originals if len(text) >= 1000 and set(text) <= set('ACGTRYMWSK')][::12][:5]
    examples = []
    for original in originals:
        for kind, fractions in KINDS.items():
            example = ''
            found = []
            for start, end, reverse in fractions:
                part = original[round(start * len(original)) : round(end * len(original))]
                found.append((start, (len(example) + 1, len(example) + len(part), reverse)))
                example += turn(part) if reverse else part
            examples.append((kind, original, example, [part for _, part in sorted(found)]))
        # N's stand for a gap between two fragments
        middle = len(original) // 2
        example = original[:middle] + 'N' * 30 + turn(original[middle:])
        parts = [(1, middle + 30, False), (middle + 31, len(example), True)]
        examples.append(('joined with N', original, example, parts))
    return examples


def run_minimap2(options: list[str], text: str) -> str:
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / 'query.fa'
        path.write_text(text)
        command = ['minimap2', *options, '-c', str(REFERENCE), str(path)]
        return subprocess.run(command, check=True, capture_output=True, text=True).stdout


class Recorder:
    """Stands in for ``minimap2.run`` and keeps what the real one gives"""

    def __init__(self) -> None:
        self.results: list[str] = []

    def __call__(self, command: list[str], refpath: Path, seqpath: Path) -> str:
        self.results.append(run_minimap2(command[1:], seqpath.read_text()))
        return self.results[-1]


def make_fasta(sequences: list[str]) -> str:
    return ''.join(f'>seq{idx}\n{text}\n' for idx, text in enumerate(sequences, 1))


def main() -> None:
    from postalign.parsers import minimap2

    recorder = Recorder()
    minimap2.run = recorder
    examples = make_examples()
    for sequences in ([example for _, _, example, _ in examples], [original for _, original, _, _ in examples]):
        common.run_misassembled(make_fasta(sequences), REFERENCE, OPTIONS)
    STORED.write_bytes(lzma.compress(json.dumps(recorder.results).encode()))
    print(f'{len(examples)} examples, minimap2 options {MINIMAP2_OPTS}')


if __name__ == '__main__':
    main()
