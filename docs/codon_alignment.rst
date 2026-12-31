Codon alignment
===============

An aligner of nucleotides does not know the reading frame. Often a gap fits at several places
equally well, and the aligner picks one, for example in the middle of a codon:

.. code-block:: text

   aligner                          post-align
   CCT CAG ATC ACT CTT TGG CAA      CCT CAG ATC ACT CTT TGG CAA
   CCT CAG ATC AC- --T TGG CAA      CCT CAG ATC ACT --- TGG CAA

Both have the same bases, but the first one looks like two damaged codons, and the second one like
the deletion of one codon. ``codon-alignment`` moves each gap to the place where nucleotides and
amino acids fit best. It never changes, adds or removes a base.

Steps
-----

#. **Range.** Take the part between the first and last position given, beginning at a codon.
#. **Gather gaps.** Gaps that are closer than ``--min-gap-distance`` nucleotides become one gap in
   the center of them. If both sequences have gaps there, they cancel out: an inserted and a
   deleted base leave no gap.
#. **Codons.** Group the columns by the codons of the reference.
#. **Place gaps.** For each gap, look at ``--window-size`` codons to both sides, try every codon
   there, and keep the place with the highest score.
#. **Finish.** If a codon is still incomplete, its gaps go to its end.

For sequencing reads with ``--keep-frameshifts``, only gaps of whole codons are gathered and moved.
See :doc:`reads`.

Score
-----

The score of a place is the sum of

- minus the length of the gap, or 0 if it is at the begin or end of the sequence,
- for each pair of nucleotides, 1 if they are the same, less if an ambiguous (IUPAC) code
  only includes the other one, and a negative number for a mismatch,
- for each pair of codons, the BLOSUM62 score of the amino acids, or the average if they are
  ambiguous,
- 1 if the gap is between two codons,
- the bonus of ``--gap-placement-score``, if there is one for this place.

If places have the same score, a place between two codons wins, then the original one, then the
leftmost.

Options
-------

``--min-gap-distance`` (30)
   A larger value merges more gaps, and hides frameshifts that cancel out. HIVDB uses 15 for reads.

``--window-size`` (10)
   How far a gap can move, in codons.

``--gap-placement-score``
   Tells where gaps are known to be, as ``POSITION[/SIZE](ins|del):SCORE``. The position is one of the
   whole reference. ``ins`` is an insertion after that position, and ``del`` a deletion that begins
   there. Without a size, the score is for all sizes.

   For example, ``2041/12del:10`` prefers a deletion of four codons at position 2041, and
   ``204ins:-5`` avoids insertions after position 204. Separate several by commas.

``--backend`` (``rust``)
   ``python`` runs the readable reference of the algorithm. It gives the same results, more slowly,
   and only works on complete sequences.

:doc:`cli` lists all options.

Origin
------

The method follows the codon-align tool of the
`LANL HIV Sequence Database <https://www.hiv.lanl.gov/>`_.
