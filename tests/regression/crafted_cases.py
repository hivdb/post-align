"""Hand-made alignments that exercise one property of codon alignment each.

``ref`` and ``seq`` are gapped the way an aligner could report them.  Expected
results are in ``data/crafted.json``, produced by the released version (see
``generate.py``).  They record what the release does, which is not always what
one would wish for: see ``starts_and_ends_inside_gene``.
"""

from typing import NamedTuple


class Case(NamedTuple):
    name: str
    ref: str
    seq: str
    ref_start: int = 1
    ref_end: int = 0  # 0: end of the reference
    min_gap_distance: int = 30
    window_size: int = 10
    scores: str = ''


# M  A  W  K  H  P  D  F  G  C
GENE = 'ATGGCTTGGAAACATCCCGATTTCGGATGC'

CASES: list[Case] = [
    # --- nothing to do -----------------------------------------------------
    Case('no_gap', GENE, GENE),
    Case('substitutions_only', GENE, 'ATGGCTTGGAGACATCCCGACTTCGGATGC'),
    Case('deletion_already_on_codon', GENE, 'ATGGCTTGG---CATCCCGATTTCGGATGC'),
    # --- deletions out of frame ----------------------------------------------
    Case('codon_deletion_shifted_by_1', GENE, 'ATGGCTTG---GCATCCCGATTTCGGATGC'),
    Case('codon_deletion_shifted_by_2', GENE, 'ATGGCTT---GGCATCCCGATTTCGGATGC'),
    Case('codon_deletion_split_1_2', GENE, 'ATGGCTTGG-A--ATCCCGATTTCGGATGC'),
    Case('two_codon_deletion_shifted', GENE, 'ATGGCTTG------GCCCGATTTCGGATGC'),
    Case('long_deletion', GENE, 'ATGGCTTG---------------CGGATGC'),
    # --- frameshifts ----------------------------------------------------------
    Case('deletion_of_1', GENE, 'ATGGCTTGGA-ACATCCCGATTTCGGATGC'),
    Case('deletion_of_2', GENE, 'ATGGCTTGG--ACATCCCGATTTCGGATGC'),
    Case('deletion_of_4', GENE, 'ATGGCTTGG----ATCCCGATTTCGGATGC'),
    Case('deletion_of_5', GENE, 'ATGGCTTGG-----TCCCGATTTCGGATGC'),
    Case('insertion_of_1', 'ATGGCTTGGAAA-CATCCCGATTTCGGATGC', 'ATGGCTTGGAAAACATCCCGATTTCGGATGC'),
    Case('insertion_of_2', 'ATGGCTTGGAAA--CATCCCGATTTCGGATGC', 'ATGGCTTGGAAAAACATCCCGATTTCGGATGC'),
    Case('insertion_of_4', 'ATGGCTTGGAAA----CATCCCGATTTCGGATGC', 'ATGGCTTGGAAAGGGACATCCCGATTTCGGATGC'),
    # --- insertions -----------------------------------------------------------
    Case('codon_insertion_on_codon', 'ATGGCTTGGAAA---CATCCCGATTTCGGATGC', 'ATGGCTTGGAAAGGGCATCCCGATTTCGGATGC'),
    Case('codon_insertion_shifted_by_1', 'ATGGCTTGGAAAC---ATCCCGATTTCGGATGC', 'ATGGCTTGGAAACGGCATCCCGATTTCGGATGC'),
    Case('codon_insertion_shifted_by_2', 'ATGGCTTGGAA---ACATCCCGATTTCGGATGC', 'ATGGCTTGGAAGGGACATCCCGATTTCGGATGC'),
    Case('duplicated_codon', 'ATGGCTTGGAAA---CATCCCGATTTCGGATGC', 'ATGGCTTGGAAAAAACATCCCGATTTCGGATGC'),
    # --- repeats, where several placements score the same -----------------------
    Case('deletion_in_homopolymer', 'ATGAAAAAAAAAAAATGC', 'ATGAAAA---AAAAATGC'),
    Case('deletion_in_codon_repeat', 'ATGCAGCAGCAGCAGTGC', 'ATGCAGCA---GCAGTGC'),
    Case('insertion_in_codon_repeat', 'ATGCAGCAGCA---GTGC', 'ATGCAGCAGCAGCAGTGC'),
    Case('insertion_in_shifted_repeat', 'ATGAGCAGCAG---CTGC', 'ATGAGCAGCAGCAGCTGC'),
    # --- several gaps -----------------------------------------------------------
    Case('compensating_gaps_cancel', 'ATGGCTTGGAAACATCC-CGATTTC', 'ATGGCT-GGAAACATCCACGATTTC'),
    Case('insertion_beside_deletion', 'ATGGCTTGG---AAACATCCCGATTTC', 'ATGGCTTGGGGG---CATCCCGATTTC'),
    Case('longer_insertion_than_deletion', 'ATGGCTTGG------AAACATCCCGATTTC', 'ATGGCTTGGGGGGGG---CATCCCGATTTC'),
    Case('distant_gaps_merge', GENE, 'ATG-CTTGGAAACATCC--ATTTCGGATGC'),
    Case('distant_gaps_stay_apart', GENE, 'ATG-CTTGGAAACATCC--ATTTCGGATGC', min_gap_distance=5),
    Case('gap_distance_at_limit', GENE, 'ATG-CTTGG-AACATCCCGATTTCGGATGC', min_gap_distance=6),
    Case('gap_distance_below_limit', GENE, 'ATG-CTTGG-AACATCCCGATTTCGGATGC', min_gap_distance=5),
    Case(
        'insertion_then_deletion_apart',
        'ATGG---CTTGGAAACATCCCGATTTC',
        'ATGGGGGCTTGGAAACATC---ATTTC',
        min_gap_distance=5,
    ),
    # --- sequence ends ------------------------------------------------------------
    Case('starts_and_ends_inside_gene', GENE, '-----TTGGAAACATCCCGATTTC------'),
    Case('deletion_near_start', GENE, 'ATG---TGGAAACATCCCGATTTCGGATGC'),
    Case('single_base_before_deletion', GENE, 'A---CTTGGAAACATCCCGATTTCGGATGC'),
    Case('deletion_near_end', GENE, 'ATGGCTTGGAAACATCCCGATTTCG---GC'),
    Case('repeat_at_start_drops_deletion', 'CAGCAGCAGATGGCTTGG', 'CAGCA---GATGGCTTGG'),
    Case('insertion_before_first_codon', '---' + GENE, 'CCC' + GENE),
    Case('insertion_after_last_codon', GENE + '---', GENE + 'CCC'),
    Case('insertion_in_incomplete_last_codon', 'ATGGCTTGGA---A', 'ATGGCTTGGACCCA'),
    Case('all_deleted', GENE, '-' * 30),
    # --- region and reading frame -----------------------------------------------------
    Case('region_in_second_frame', 'C' + GENE, 'CATGGCTTG---GCATCCCGATTTCGGATGC', ref_start=2),
    Case('region_in_third_frame', 'CC' + GENE, 'CCATGGCTTG---GCATCCCGATTTCGGATGC', ref_start=3),
    Case('gap_outside_region', GENE, 'ATGGCTTG---GCATCCCGATTTCGGATGC', ref_start=16),
    Case('gap_across_region_start', GENE, 'ATGGCTTG---GCATCCCGATTTCGGATGC', ref_start=10),
    Case('gap_across_region_end', GENE, 'ATGGCTTG---GCATCCCGATTTCGGATGC', ref_end=9),
    Case('sequence_starts_inside_codon', GENE, '-TGGCTTG---GCATCCCGATTTCGGATGC'),
    # --- parameters -----------------------------------------------------------------------
    Case('window_of_0_codons', GENE, 'ATGGCTTG---GCATCCCGATTTCGGATGC', window_size=0),
    Case('window_of_1_codon', GENE, 'ATGGCTTG------GCCCGATTTCGGATGC', window_size=1),
    Case('deletion_bonus_for_any_size', GENE, 'ATGGCTTG---GCATCCCGATTTCGGATGC', scores='16del:30'),
    Case('deletion_bonus_for_this_size', GENE, 'ATGGCTTG---GCATCCCGATTTCGGATGC', scores='16/3del:30,13/6del:50'),
    Case('deletion_bonus_for_other_size', GENE, 'ATGGCTTG---GCATCCCGATTTCGGATGC', scores='16/6del:30'),
    Case('exact_size_beats_any_size', GENE, 'ATGGCTTG---GCATCCCGATTTCGGATGC', scores='16del:30,16/3del:-30'),
    Case('insertion_bonus', 'ATGGCTTGGAAAC---ATCCCGATTTC', 'ATGGCTTGGAAACGGCATCCCGATTTC', scores='15/3ins:30'),
    Case('insertion_penalty', 'ATGGCTTGGAAAC---ATCCCGATTTC', 'ATGGCTTGGAAACGGCATCCCGATTTC', scores='12ins:-20'),
    # --- ambiguous nucleotides ---------------------------------------------------------------
    Case('mixture_beside_deletion', GENE, 'ATGGCTTR---GCATCCCGATTTCGGATGC'),
    Case('n_beside_deletion', GENE, 'ATGGCTNN---NNNCCCGATTTCGGATGC-'),
    Case('n_run_with_deletion', GENE, 'ATGNNNNN---NNNNNNGATTTCGGATGC-'),
    Case('mixture_beside_insertion', 'ATGGCTTGGAAAC---ATCCCGATTTC', 'ATGGCTTGGAAACGRCAYCCCGATTTC'),
    Case(
        # equal in exact arithmetic; single precision decides
        'mixtures_with_rounding_tie',
        'GACACAA------CAA------AT',
        'WAWACVAAWACVACAACVACAAAT',
        ref_end=12,
        min_gap_distance=1,
    ),
    # --- biology -----------------------------------------------------------------------------
    Case('stop_codon_beside_deletion', 'ATGGCTTGGTAACATCCCGATTTC', 'ATGGCTTG---GCATCCCGATTTC'),
    Case(
        # reference codons 63-74 of HIV-1 RT with a two-codon insertion after 69
        'hiv1_rt_69_insertion',
        'AAAAAGAAAGACAGTACT------AAATGGAGAAAATTAGTA',
        'AAAAAGAAAGACAGTTCTAGCTCTAAATGGAGAAAATTAGTA',
    ),
]
