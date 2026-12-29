#! /usr/bin/env python
# -*- coding: UTF-8 -*-

# This file exists only for Cython extension builds.
# All metadata and config is in pyproject.toml.
# Run `make build-ext` (or `python setup.py build_ext --inplace`)
# to compile Cython extensions.

import sys

import setuptools

ext_modules = []

if 'build_ext' in sys.argv:
    from Cython.Build import cythonize  # type: ignore
    from setuptools.extension import Extension

    # postalign.utils.iupac is left out on purpose: compiled by Cython 3, it
    # changes some scores of ambiguous nucleotides.
    extensions = [
        # --- shared utilities ---
        Extension(
            name='postalign.utils.cigar',
            sources=['postalign/utils/cigar.py']
        ),
        Extension(
            name='postalign.utils.group_by_codons',
            sources=['postalign/utils/group_by_codons.py']
        ),
        Extension(
            name='postalign.utils.codonutils',
            sources=['postalign/utils/codonutils.py']
        ),
        Extension(
            name='postalign.utils.blosum62',
            sources=['postalign/utils/blosum62.py']
        ),
        # --- codon alignment: Python/Cython backend ---
        Extension(
            name='postalign.processors.codon_alignment',
            sources=['postalign/processors/codon_alignment.py']
        ),
    ]
    ext_modules = cythonize(
        extensions,
        compiler_directives={
            'language_level': '3',
            'profile': False,
            'linetrace': False,
            'cdivision': True,
        }
    )

if __name__ == '__main__':
    setuptools.setup(ext_modules=ext_modules)
