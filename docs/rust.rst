Rust module
===========

``postalign_rs`` does the work that has to be fast. It is part of the package; its types are declared
in ``stubs/postalign_rs/__init__.pyi``.

Files
-----

All are in ``rust_ext/src``:

``core.rs``
   The codon alignment, without any Python types. It is used for complete sequences and reads.
``scoring.rs``
   Tables for IUPAC codes and BLOSUM62, and the scores of codons.
``position.rs``
   Nucleotides and lists of them.
``reads.rs``
   Reads the records of a SAM file, aligns them in parallel, and writes them in the same order.
``gaps.rs``, ``haplotypes.rs``
   ``--compare-reads``: common gaps, and the sequences that the sample contains.
``counting.rs``
   ``save-codfreq``: codons of genes, and consensus sequences of untranslated regions.
``report.rs``
   The gene reports of ``save-json``.
``lib.rs``
   The functions that Python can call.

The first lines of ``haplotypes.rs`` explain the method of ``--compare-reads``. For all comments as
web pages, run ``cargo doc --document-private-items --open`` in ``rust_ext``.

Rounding
--------

The release 0.1.0 rounded scores to single precision and added them in double precision. With ambiguous
bases this decides some ties, so Rust and Python still round at the same places (``f32``, and
:func:`~postalign.processors.codon_alignment.to_single`).

Functions and classes
---------------------

.. automodule:: postalign_rs
