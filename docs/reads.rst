NGS reads
=========

The same codon alignment runs on every read of a SAM file. Reads, gaps and
options are handled by the same Rust code as complete sequences:

.. code-block:: bash

   samtools view -h sample.bam | \
     postalign -f SAM -i - -o - -r reference.fasta \
       codon-alignment --min-gap-distance=15 790 2085 \
       save-sam --keep-frameshifts --compare-reads --threads 4 | \
     samtools sort -o sample.codonaligned.bam

- Add ``--keep-frameshifts`` to ``save-sam`` for sequencing reads. Without it, reads
  follow the rules for complete sequences, which merge nearby gaps: an inserted
  and a deleted base (two sequencing errors) cancel out, and the codons between
  them look mutated. With it, only whole codons are merged and moved, and other
  gaps stay where the aligner placed them.
  In Nanopore reads, still doubt deleted codons at low frequency: some of the
  aligner's 3-base deletions are errors.
- Add ``--compare-reads`` to align the reads of a sample consistently. An aligner
  sees one read at a time: the same insertion or deletion can be at different
  codons in different reads, and close to the end of a read it is clipped or looks
  like mismatches. With this option, post-align finds the sequences that the sample
  contains (haplotypes) around insertions and deletions that at least 5% of the
  reads have, and gives every read the alignment of the haplotype that it fits
  best, plus its own errors. A frameshift that most reads have stays one, at the
  same place in all of them; solve it from their consensus.
  Reads that end there no longer cover the codons in which the haplotypes that they
  fit differ.
  Only alignments are corrected, not reads: a read that differs from the haplotype
  in more than 15% of the bases stays as it is, and so do all reads if more than a
  quarter of them do.
  This needs all reads, which wait in a compressed temporary file (in ``TMPDIR``).
- ``POS``, ``CIGAR`` and ``NM`` are updated. ``MD``, ``cs`` and ``cg`` are dropped from
  changed reads, because they no longer apply.
- ``PNEXT``, ``TLEN`` and tags about other alignments (``MC``, ``SA``, ``XA``) are not updated; for
  mates, run ``samtools fixmate`` if you need them.
- Spliced (``N``) and padded (``P``) reads are copied unchanged, and without
  ``--compare-reads`` also reads without insertion or deletion.
- ``POS`` can change, so sort the output again before indexing.
- Only alignments to the reference sequence given with ``-r`` are aligned.

:doc:`inputs` lists the aligners that were tested, and options for them.

Counting codons
---------------

``save-codfreq`` takes the place of ``save-sam`` if you want a table of codons, in the
CodFreq format that HIVDB reads:

.. code-block:: bash

   samtools view -h sample.bam | \
     postalign -f SAM -i - -o sample.codfreq -r reference.fasta \
       codon-alignment --min-gap-distance=15 2253 2549 \
       save-codfreq --keep-frameshifts --compare-reads \
         --gene PR:2253-2549 --untranslated pre-gag:1-789

.. code-block:: text

   # --- untranslated regions begin ---
   # pre-gag 1..789: TGGAAGGGCTAATTTACTCC...
   # --- untranslated regions end ---
   gene,position,total,codon,count,total_quality_score
   PR,1,1234,CCT,1230,44280

- ``--gene NAME:START-END`` can be given more than once, and can have several ranges, such
  as ``tat:5831-6046,8380-8466``. A read counts for the codons that it covers completely.
  A codon includes the bases inserted after it, and ``-`` for each deleted base.
- ``total_quality_score`` is the sum of the mean qualities of the codon in each read.
- The ``codon-alignment`` steps align the reads, and then also the most frequent codons of
  each gene: a frameshift that most reads have is merged with others nearby, as in a
  complete sequence.
- If genes overlap in different reading frames, run the command once for each of them.
- ``--untranslated NAME:START-END`` writes a consensus sequence: ``N`` where no read is
  aligned, ``-`` for a deletion, and insertions that more than half of the reads have.
