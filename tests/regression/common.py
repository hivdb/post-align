"""Helpers of the regression tests.

Also imported by ``generate.py`` under the released version, so this module
may only use what both versions offer.
"""

import hashlib
import json
import lzma
import tempfile
from pathlib import Path

from postalign.entry import cli
from postalign.models.na_position import NAPosition
from postalign.models.sequence import Sequence
from postalign.processors.codon_alignment import parse_gap_placement_score

try:
    from .pipeline_cases import INPUTS, STEPS
except ImportError:  # run by generate.py
    from pipeline_cases import INPUTS, STEPS

DATA = Path(__file__).parent / 'data'

# production command lines of the Sierra services, by sequence set
PROFILES = json.loads((DATA / 'profiles.json').read_text())


def make_sequence(text: str, seqid: int) -> Sequence:
    return Sequence(
        header=f'seq{seqid}',
        description='',
        seqtext=NAPosition.init_from_bytes(text.encode('ASCII')),
        seqid=seqid,
        seqtype=NAPosition,
        abs_seqstart=0,
        skip_invalid=True,
    )


def crafted_to_dict(case):
    return {
        'ref': case.ref,
        'seq': case.seq,
        'ref_start': case.ref_start,
        'ref_end': case.ref_end or sum(na != '-' for na in case.ref),
        'min_gap_distance': case.min_gap_distance,
        'window_size': case.window_size,
        'scores': case.scores,
    }


def align_case(codon_align, case):
    """Return the aligned reference and the aligned sequence"""
    refseq, seq = codon_align(
        make_sequence(case['ref'], 1),
        make_sequence(case['seq'], 2),
        case['min_gap_distance'],
        case['window_size'],
        parse_gap_placement_score(case['scores']),
        case['ref_start'],
        case['ref_end'],
    )
    return [refseq.seqtext_as_str, seq.seqtext_as_str]


def load_random_cases():
    with lzma.open(DATA / 'random.json.xz', 'rt') as fp:
        return json.load(fp)


def run_sequences(name):
    """Run the production command on a set; return [(accession, digest)]"""
    profile = PROFILES[name]
    with tempfile.TemporaryDirectory() as tmp:
        paths = {}
        for suffix in ('fasta', 'paf'):
            paths[suffix] = Path(tmp) / suffix
            paths[suffix].write_bytes(lzma.decompress((DATA / f'{name}.{suffix}.xz').read_bytes()))
        output = Path(tmp) / 'output.json'
        files = ['-i', str(paths['paf']), '-p', str(paths['fasta']), '-o', str(output)]
        reference = str(DATA / profile['reference'])
        cli(['-f', 'PAF', *files, '-r', reference, *profile['args']], standalone_mode=False)
        return digest_records(output.read_text())


def digest_records(text):
    """Return [(accession, digest)] of a save-json output"""
    # split the text instead of parsing it: formatting must not change either
    records = text[2:-3].split('\n  },\n')
    names = [json.loads(record + ('' if record.endswith('  }') else '}'))['Name'] for record in records]
    return [
        (name, hashlib.sha256(record.rstrip(' }\n').encode()).hexdigest()[:16])
        for name, record in zip(names, records, strict=True)
    ]


def run_pipeline(case):
    """Run one of ``pipeline_cases``; return the output"""
    name, steps = case.split('-')
    source = INPUTS[name]
    with tempfile.TemporaryDirectory() as tmp:
        paths = {key: Path(tmp) / key for key in ('input', 'sequences', 'reference')}
        for key, path in paths.items():
            path.write_text(source.get(key, ''))
        output = Path(tmp) / 'output'
        args = ['-f', source['format'], '-i', str(paths['input']), '-r', str(paths['reference']), '-o', str(output)]
        if source['format'] == 'PAF':
            args += ['-p', str(paths['sequences'])]
        cli([*args, *STEPS[steps]], standalone_mode=False)
        return output.read_text()


def run_misassembled(fasta: str, reference: Path, minimap2_opts: str) -> list[dict]:
    """The command of Sierra for HIV-1 with ``--fix-misassembly``"""
    with tempfile.TemporaryDirectory() as folder:
        source, target = Path(folder) / 'input.fa', Path(folder) / 'output.json'
        source.write_text(fasta)
        files = ['-i', str(source), '-r', str(reference), '-o', str(target)]
        options = ['-f', 'MINIMAP2', '--minimap2-opts', minimap2_opts, '--fix-misassembly']
        genes = ['save-json', 'PR', '2253', '2549', 'RT', '2550', '4229', 'IN', '4230', '5093']
        cli(
            [*files, *options, 'codon-alignment', '--min-gap-distance=15', '2088', '5096', *genes],
            standalone_mode=False,
        )
        return json.loads(target.read_text())
