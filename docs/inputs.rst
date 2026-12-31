Input formats
=============

.. list-table::
   :header-rows: 1
   :widths: 16 44 40

   * - ``-f``
     - ``-i``
     - ``-r``
   * - ``MINIMAP2``
     - FASTA file, not aligned
     - FASTA file
   * - ``PAF``
     - PAF file; the sequences are given with ``-p``
     - FASTA file
   * - ``MSA``
     - FASTA file, aligned
     - Name of the reference row, or a FASTA file with that name
   * - ``SAM``
     - SAM file of reads
     - FASTA file

If the FASTA file of the reference has several sequences, the first one is the reference.
Alignments to the reverse strand are not used in ``MINIMAP2`` and ``PAF``.

MINIMAP2
--------

post-align runs minimap2 itself. ``--minimap2-opts`` adds options, for example
``--minimap2-opts '-x asm20'``.

PAF
---

.. code-block:: bash

   minimap2 -c reference.fasta sequences.fasta > sequences.paf
   postalign -f PAF -i sequences.paf -p sequences.fasta -r reference.fasta -o sequences.json \
     codon-alignment 2253 2549 save-json PR 2253 2549

- Each line needs the tag ``cg`` with the CIGAR, so use the option ``-c`` of minimap2 or winnowmap.
  ``--eqx`` is fine. ``paftools.js sam2paf`` makes a PAF file of any SAM file.
- The names in the PAF file are those of the sequences, up to the first space. If none of them
  is, they can also be the numbers of the sequences in the file.
- Several sequences can have the same name, as long as the PAF file is in the order in which the
  aligner wrote it. post-align then finds the lines of each sequence by its length, the number of
  matches and the order. If a sorted file does not allow that, there is an error message.
- If the PAF file has alignments to several references, only those to the reference count.

MSA
---

Any program that writes aligned FASTA works; MAFFT, Clustal Omega and MUSCLE were tested:

.. code-block:: bash

   cat reference.fasta sequences.fasta | mafft --auto - > aligned.fasta
   postalign -f MSA -i aligned.fasta -r HXB2 -o sequences.json \
     codon-alignment 2253 2549 save-json PR 2253 2549

- Gaps are ``-`` or ``.``, and letters can be lowercase.
- All rows must have the same number of columns. Other characters than nucleotides, such as ``*`` or
  ``?``, do not count as columns, so replace them by ``N`` or ``-`` first.

SAM
---

See :doc:`reads`. BAM files must be converted, with ``samtools view -h``.

The output of these programs was tested: minimap2, bowtie2 (end-to-end, ``--local`` and
``-k``), BWA-MEM, bwa-mem2, HISAT2 and BBMap for Illumina reads; minimap2, NGMLR, winnowmap, lra and
LAST (``maf-convert sam``) for Nanopore reads.

- The CIGAR can have ``M``, or ``=`` and ``X``. Changed reads get ``M``.
- If the file has several references (``@SQ``), one of them must have the name of the reference.
  Reads of the others are copied by ``save-sam``, and left out by ``save-codfreq``.
- Unmapped reads are copied and not counted. Secondary alignments, as of ``bowtie2 -k``, are aligned
  but not counted, because they are the same read again. Supplementary alignments are counted.
- Spliced reads (``N``), as of HISAT2, are not changed. ``save-codfreq`` counts the skipped part as a
  deletion, so turn splicing off (``hisat2 --no-spliced-alignment``).

Programs differ in how many mismatches they accept before they open a gap. If gaps are cheap, a few
mismatches next to each other become an insertion and a deletion, that is, a frameshift. For
bowtie2, ``--local --rdg 15,3 --rfg 15,3`` avoids this:

.. code-block:: bash

   bowtie2-build reference.fasta reference
   bowtie2 --local --rdg 15,3 --rfg 15,3 -x reference -1 reads_1.fastq -2 reads_2.fastq | \
     postalign -f SAM -i - -o - -r reference.fasta \
       codon-alignment --min-gap-distance=15 2253 2549 \
       save-sam --keep-frameshifts --compare-reads | \
     samtools sort -o reads.bam
