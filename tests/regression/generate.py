"""Regenerate the expected results from a released version of post-align.

The expected results must come from the version running in production, never
from the code under test.  Install that version in its own environment::

    python3.11 -m venv /tmp/release
    /tmp/release/bin/pip install 'setuptools<70' wheel cython==0.29.35 click==8.1.3 \\
        more-itertools==9.1.0 orjson==3.9.1 pafpy==0.2.0
    /tmp/release/bin/pip install --no-build-isolation \\
        https://github.com/hivdb/post-align/archive/8e2ee118261987208c17add6cef5c1270e325a4c.zip
    /tmp/release/bin/python tests/regression/generate.py

This rewrites the expected results in ``data`` and keeps the inputs.  It takes
minutes; name sets to limit it, for example ``generate.py crafted hiv1_pol``.
"""

import json
import lzma
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

import common
import pipeline_cases
from crafted_cases import CASES

from postalign.processors.codon_alignment import codon_align


def main(selected: list) -> None:
    if not selected or 'crafted' in selected:
        crafted = {case.name: common.align_case(codon_align, common.crafted_to_dict(case)) for case in CASES}
        (common.DATA / 'crafted.json').write_text(json.dumps(crafted, indent=1) + '\n')

    if not selected or 'pipeline' in selected:
        outputs = {case: common.run_pipeline(case) for case in pipeline_cases.CASES}
        with lzma.open(common.DATA / 'pipeline.json.xz', 'wt') as fp:
            json.dump(outputs, fp, indent=1)

    if not selected or 'random' in selected:
        cases = common.load_random_cases()
        for case in cases:
            case['expected'] = common.align_case(codon_align, case)
        with lzma.open(common.DATA / 'random.json.xz', 'wt') as fp:
            json.dump(cases, fp)

    for name in common.PROFILES:
        if selected and name not in selected:
            continue
        digests = common.run_sequences(name)
        rows = ''.join(f'{accession}\t{digest}\n' for accession, digest in digests)
        (common.DATA / f'{name}.expected.tsv').write_text(rows)


if __name__ == '__main__':
    main(sys.argv[1:])
