"""Complete command lines on small inputs, for all input formats of sequences.

Also imported by ``generate.py`` under the released version, see ``common``.
"""

# HXB2 (K03455) 2253-2372, the first 40 codons of protease
REFERENCE = (
    'CCTCAGGTCACTCTTTGGCAACGACCCCTCGTCACAATAAAGATAGGGGGGCAACTAAAG'
    'GAAGCTCTATTAGATACAGGAGCAGATGATACAGTATTAGAAGAAATGAGTTTGCCAGGA'
)
R = REFERENCE

INPUTS = {}

MSA_ROWS = [
    ('ref first codons', R[:30] + '---' + R[30:]),
    ('same as the reference', R[:30] + '---' + R[30:]),
    ('insertion', R[:30] + 'GGA' + R[30:]),
    ('deletion', R[:40] + '---' + R[43:63].lower() + R[63:] + '...'),
    ('partial', '-' * 33 + R[30:90] + '.' * 30),
    ('ambiguous', 'RYN' + R[3:30] + '---' + R[30:100] + 'WSMKBDHV' + R[108:]),
    ('frameshifts', R[:20] + '-' + R[21:30] + 'A--' + R[30:70] + '--' + R[72:]),
]
INPUTS['msa'] = {
    'format': 'MSA',
    'reference': '>ref\n',
    'input': '# comment\n' + ''.join(f'>{name}\n{row[:70]}\n{row[70:]}\n' for name, row in MSA_ROWS),
}
# a reference with gaps at both ends, which trim-by-ref removes
INPUTS['msa_overhang'] = {
    'format': 'MSA',
    'reference': '>ref\n',
    'input': f'>query1 before the reference\nACGTAC{R[:57]}---{R[60:]}ACG\n>ref\n------{R}---\n'
    f'>query2\n---TAC{R[:12]}ACC{R[15:]}A--\n>query3 no overhang\n------{R}---\n',
}

# (name, sequence, PAF records as (ref start, ref end, seq start, seq end, CIGAR), strand)
PAF_ROWS = [
    ('identical', R, [(0, 120, 0, 120, '120M')], '+'),
    ('deletion', R[:40] + R[43:], [(0, 120, 0, 117, '40M3D77M')], '+'),
    ('skipped', R[:40] + R[43:], [(0, 120, 0, 117, '40M3N77M')], '+'),
    ('insertion', R[:31] + 'GGAGGA' + R[31:], [(0, 120, 0, 126, '31M6I89M')], '+'),
    ('partial with ends', 'TTTTT' + R[30:90] + 'GG', [(30, 90, 5, 65, '60M')], '+'),
    ('ambiguous', R[:50] + 'NRY' + R[53:], [(0, 120, 0, 120, '120M')], '+'),
    ('not aligned', 'ACGT' * 10, [], '+'),
    ('reverse strand', R[::-1], [(0, 120, 0, 120, '120M')], '-'),
    ('same size between', R[:45] + 'T' * 12 + R[57:], [(0, 45, 0, 45, '45M'), (57, 120, 57, 120, '63M')], '+'),
    ('longer between', R[:45] + 'T' * 17 + R[57:], [(0, 45, 0, 45, '45M'), (57, 120, 62, 125, '63M')], '+'),
    ('shorter between', R[:45] + 'T' * 7 + R[57:], [(0, 45, 0, 45, '45M'), (57, 120, 52, 115, '63M')], '+'),
    ('nothing between', R[:45] + R[57:], [(0, 45, 0, 45, '45M'), (57, 120, 45, 108, '63M')], '+'),
    ('switched parts', R[60:] + R[:60], [(60, 120, 0, 60, '60M'), (0, 60, 60, 120, '60M')], '+'),
    ('switched with ends', R[60:] + 'ACA' + R[:50], [(60, 120, 0, 60, '60M'), (0, 50, 63, 113, '50M')], '+'),
    ('reference overlap', R[:70] + R[60:], [(0, 70, 0, 70, '40M2I30M'), (60, 120, 70, 130, '60M')], '+'),
    ('repeated reference', R[60:90] + R, [(60, 90, 0, 30, '30M'), (0, 120, 30, 150, '120M')], '+'),
    ('repeated sequence', R, [(0, 60, 0, 60, '60M'), (60, 120, 0, 60, '60M')], '+'),
]
INPUTS['paf'] = {
    'format': 'PAF',
    'reference': f'>ref the reference\n{R[:60]}\n{R[60:]}\n>unused second sequence\nACGT\n',
    'sequences': ''.join(f'>{i} {name}\n{seq}\n' for i, (name, seq, _, _) in enumerate(PAF_ROWS, 1)),
    'input': '\n'.join(
        f'{i}\t{len(seq)}\t{seq_start}\t{seq_end}\t{strand}\tref\t{len(R)}\t{ref_start}\t{ref_end}\t'
        f'{ref_end - ref_start}\t{ref_end - ref_start}\t60\tcg:Z:{cigar}'
        for i, (_, seq, records, strand) in enumerate(PAF_ROWS, 1)
        for ref_start, ref_end, seq_start, seq_end, cigar in records
    )
    + '\n\n',
}

GENES = ['first', '1', '60', 'second', '61', '120', 'joined', '4', '33', '64', '93']
ALIGN = ['codon-alignment', '--min-gap-distance=15', '1', '120']
STEPS = {
    'fasta': ['save-fasta'],
    'fasta_plain': ['save-fasta', '--no-modifiers'],
    'fasta_pairwise': ['save-fasta', '--pairwise'],
    'fasta_order': ['save-fasta', '--preserve-order', '--no-modifiers'],
    'json': ['save-json', *GENES],
    'trim': ['trim-by-ref', 'save-fasta', '--pairwise'],
    'trim_twice': ['trim-by-ref', 'trim-by-ref', 'save-fasta', '--pairwise'],
    'codon_fasta': [*ALIGN, 'save-fasta', '--pairwise'],
    'codon_json': [*ALIGN, 'save-json', *GENES],
    'codon_whole_reference': ['codon-alignment', '1', '0', 'save-fasta', '--pairwise'],
    'two_genes': [
        *['codon-alignment', '--window-size', '3', '1', '60'],
        *['codon-alignment', '--gap-placement-score', '70/3del:20,31/6ins:10', '61', '120'],
        *['save-json', *GENES],
    ],
    'everything': ['trim-by-ref', *ALIGN, 'trim-by-ref', 'save-json', *GENES],
}

CASES = [f'{name}-{steps}' for name in INPUTS for steps in STEPS]
