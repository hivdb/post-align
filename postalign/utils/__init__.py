"""Helpers for codons, scores and CIGAR texts."""

from .group_by_codons import (
    find_codon_trim_slice,
    group_by_codons,
    group_by_gene_codons,
)

__all__ = ['find_codon_trim_slice', 'group_by_codons', 'group_by_gene_codons']
