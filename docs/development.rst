Development
===========

Setup
-----

Install `uv <https://docs.astral.sh/uv/>`_, which also installs Python, and a
`Rust toolchain <https://rustup.rs/>`_. Then run:

.. code-block:: bash

   make install-dev

This also compiles the Rust module. ``uv run`` compiles it again after a change in ``rust_ext``. To
use the command line from the repository, run ``uv run python -m postalign.entry``.

=====================  ==========================================================
``make test``          Run the tests
``make coverage``      Measure the coverage of lines and branches, at least 90%
``make lint``          Check the code with ruff and mypy
``make format``        Format the code
``make build-rust``    Compile the Rust module
``make docs``          Build this documentation in ``docs/_build/html``
``make clean``         Remove built files
=====================  ==========================================================

How it works
------------

The command line is a chain of processors (:mod:`postalign.processor`). A parser yields pairs of
the reference and a sequence, each processor changes the pairs, and the last one writes them. A new
command is a function that returns such a processor, see :mod:`postalign.processors.trim_by_ref`.

Reads take another way: with ``-f SAM``, Python only collects the options, and Rust reads, aligns
and writes the file.

The codon alignment exists twice, in Rust and as a readable reference in Python
(:mod:`postalign.processors.codon_alignment`). Both must give the same results, so change both.

Tests
-----

``tests/test_regression.py``
   Compares both versions of the codon alignment with results of release 0.1.0: public GenBank
   sequences (HIV-1, HIV-2, HBV, SARS-CoV-2, Ebola virus), handmade edge cases, random cases and public
   SRA reads. Add an edge case to ``tests/regression/crafted_cases.py``, and follow
   ``tests/regression/generate.py``.
``tests/test_aligners.py``
   Reads aligned by 11 settings of 9 aligners, PAF files, and MSA files of three programs. See
   ``tests/regression/aligner_sets.py`` for how they were made.
``tests/test_keep_frameshifts.py``, ``tests/test_compare_reads.py``, ``tests/test_save_codfreq.py``
   Reads of several sequencing platforms, and handmade cases.
``tests/parsers/test_misassembly.py``
   HIV-1 sequences that were joined in a wrong way on purpose. ``tests/regression/misassembled.py``
   makes them and stores the output of minimap2.
``tests/test_hypothesis.py``
   Properties that hold for any sequence.

Make expected results only with a released version, never with the code under test.

Documentation
-------------

It is written in reStructuredText, in ``docs``, and docstrings use its field lists (``:param x:``).
``make docs`` fails if a link or a docstring is broken. GitHub Actions publishes it after each merge.

Release
-------

#. Change ``VERSION`` in ``postalign/version.py``, describe the changes in ``CHANGELOG.md``, and merge
   both.
#. Create a release on GitHub with a new tag for that commit, such as ``v0.3.1``.

GitHub Actions then builds the packages, runs the tests with each of them, and publishes them on
PyPI (``.github/workflows/release.yml``).
