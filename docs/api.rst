Python API
==========

A program can use the parts of the command line directly. This prints a codon-aligned pair:

.. literalinclude:: examples/align_pair.py
   :language: python

The rules of a pipeline are in :mod:`postalign.processor`.

Sequences
---------

.. automodule:: postalign.models.sequence

.. automodule:: postalign.models.modifier

.. automodule:: postalign.models.position_flag

.. automodule:: postalign.models.message

Parsers
-------

.. automodule:: postalign.parsers.fasta

.. automodule:: postalign.parsers.msa

.. automodule:: postalign.parsers.paf

.. automodule:: postalign.parsers.minimap2

.. automodule:: postalign.parsers.misassembly

Processors
----------

.. automodule:: postalign.processor

.. automodule:: postalign.processors.codon_alignment_rust

.. automodule:: postalign.processors.codon_alignment

.. automodule:: postalign.processors.trim_by_ref

.. automodule:: postalign.processors.save_fasta

.. automodule:: postalign.processors.save_json

.. automodule:: postalign.processors.save_sam

.. automodule:: postalign.processors.save_codfreq

Tools
-----

.. automodule:: postalign.utils.cigar

.. automodule:: postalign.utils.codonutils

.. automodule:: postalign.utils.group_by_codons

.. automodule:: postalign.utils.blosum62

.. automodule:: postalign.utils.iupac
