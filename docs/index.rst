post-align
==========

post-align refines alignments of coding sequences. An aligner sees nucleotides, so it often
places a gap in the middle of a codon, where it looks like several mutations. post-align moves
such gaps to the codons where the amino acids fit best.

It is made for HIV drug resistance testing, but works with any virus or gene that has a
reference sequence. It takes

- complete sequences, such as Sanger or consensus sequences, aligned or not,
- short and long reads of next-generation sequencing (NGS), aligned by any program,

and writes FASTA, SAM, a JSON report of mutations, or a table of codons.

.. code-block:: bash

   pip install post-align
   postalign -f MINIMAP2 -i sequences.fasta -r reference.fasta -o report.json \
     codon-alignment 2253 2549 \
     save-json PR 2253 2549

.. toctree::
   :maxdepth: 2
   :caption: User guide

   installation
   usage
   inputs
   reads
   codon_alignment
   cli

.. toctree::
   :maxdepth: 2
   :caption: Developer guide

   api
   rust
   development
   Changelog <https://github.com/hivdb/post-align/blob/master/CHANGELOG.md>
