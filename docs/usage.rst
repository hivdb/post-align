Usage
=====

A command line has two parts: options that say what to read, and a chain of commands.

.. code-block:: text

   postalign -f FORMAT -i INPUT -r REFERENCE -o OUTPUT  COMMAND [ARGS]...  COMMAND [ARGS]...

``-i -`` reads from the standard input, and ``-o -`` writes to the standard output.
:doc:`inputs` describes the formats, and :doc:`cli` all options.

Each command works on the result of the one before. The last one writes the output:

.. list-table::
   :header-rows: 1
   :widths: 22 58 20

   * - Command
     - What it does
     - Formats
   * - ``codon-alignment``
     - Moves gaps to codons, see :doc:`codon_alignment`
     - all
   * - ``trim-by-ref``
     - Removes what is before and after the reference
     - all but SAM
   * - ``save-fasta``
     - Writes the alignment
     - all but SAM
   * - ``save-json``
     - Writes the mutations of each gene
     - all but SAM
   * - ``save-sam``
     - Writes the reads, see :doc:`reads`
     - SAM
   * - ``save-codfreq``
     - Writes the number of reads with each codon, see :doc:`reads`
     - SAM

Positions count from 1, and are those of the reference without gaps. A range includes its last
position.

An example
----------

``pol.msa`` has a deletion that is out of frame, and an insertion:

.. literalinclude:: examples/pol.msa
   :language: text

.. code-block:: bash

   postalign -f MSA -i pol.msa -r reference -o pol.fasta \
     codon-alignment 1 36 \
     save-fasta --pairwise --no-modifiers

The deletion is now that of codon 5, ``CTT``:

.. literalinclude:: examples/pol.fasta
   :language: text

Several genes
-------------

The reading frame of ``codon-alignment`` begins at its first position. Use it once for each gene:

.. code-block:: bash

   postalign -f MINIMAP2 -i sequences.fasta -r hxb2.fasta -o report.json \
     codon-alignment 2253 2549 \
     codon-alignment 2550 4229 \
     codon-alignment 4230 5096 \
     save-json PR 2253 2549 RT 2550 4229 IN 4230 5096

FASTA output
------------

- By default the reference is written once, at the begin. This is right as long as all pairs have
  the same columns. After ``codon-alignment``, or if the input is not an MSA, a sequence can have
  insertions that the others do not have, so use ``--pairwise``.
- The names contain the history of the sequence, such as ``MOD::1:codonalign(1,36)``.
  ``--no-modifiers`` leaves it out.
- With the format ``MINIMAP2``, the names are the numbers of the sequences in the input.

.. _json-output:

JSON output
-----------

``save-json`` takes the name of each gene, followed by the first and last position of its ranges.
A gene can have several, such as ``tat 5831 6045 8379 8469``. The output is a list with an object for
each sequence:

``Name``
   The header line of the sequence.
``Modifiers``
   The steps that changed it, see :mod:`postalign.models.modifier`.
``GeneReports``
   For each gene, ``Error`` if the sequence does not cover it, and otherwise a ``Report``:

   ``FirstAA``, ``LastAA``
      The first and last codon that the sequence covers.
   ``AlignedSites``
      For each codon, its number (``PosAA``), the positions of its nucleotides in the sequence
      (``PosNAs``, ``null`` for a gap), and the number of nucleotides (``LengthNA``).
   ``Mutations``
      Codons with other amino acids than the reference, and insertions.
   ``FrameShifts``
      Insertions and deletions that are not whole codons.
``Messages``
   Warnings, for example about parts that were aligned twice. If ``--fix-misassembly`` repaired the
   sequence, one message has ``parts``: all parts in their new order, each with ``start`` and ``end``
   in the original sequence (from 1, gaps not counted), and ``reverse`` if it was replaced by its
   reverse complement.
