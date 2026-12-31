"""Fail if the Rust tests cover too few branches, which cargo-llvm-cov has no option for.

Usage: check_branches.py SUMMARY_JSON MINIMUM
"""

import json
import sys
from pathlib import Path


def main(path: str, minimum: str) -> None:
    branches = json.loads(Path(path).read_text())['data'][0]['totals']['branches']
    print(f'Rust branches: {branches["covered"]} of {branches["count"]}, {branches["percent"]:.2f}%')
    if not branches['count'] or branches['percent'] < float(minimum):
        sys.exit(f'Below the minimum of {minimum}%')


if __name__ == '__main__':
    main(*sys.argv[1:])
