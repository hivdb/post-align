from postalign.models import NAPosition, NAPositionList
from postalign.utils.group_by_codons import find_codon_trim_slice, group_by_codons, group_by_gene_codons


def texts(codons: list[list[NAPosition]]) -> list[str]:
    return [NAPosition.as_str(codon) for codon in codons]


def test_insertions_belong_to_the_codon_before() -> None:
    ref, seq = (NAPosition.init_from_bytes(text) for text in (b'--ATG---GC', b'CCATGAAAG-'))
    refcodons, seqcodons = group_by_codons(ref, seq)
    assert texts(refcodons) == ['ATG---', 'GC']
    assert texts(seqcodons) == ['ATGAAA', 'G-']


def test_find_codon_trim_slice() -> None:
    codons = [NAPosition.init_from_bytes(text) for text in (b'---', b'ATG', b'---', b'GCT', b'---', b'---')]
    assert find_codon_trim_slice(codons) == slice(1, 4)
    assert find_codon_trim_slice(codons[1:4]) == slice(0, 3)


def test_group_by_gene_codons_joins_ranges() -> None:
    ref, seq = (NAPositionList.from_bytes(text) for text in (b'ATGGCTTGGAAA', b'ATG---TGCAAG'))
    genes = [('one', [(1, 6)]), ('two', [(1, 3), (7, 12)])]
    results = group_by_gene_codons(ref, seq, genes)
    assert [(name, texts(refs), texts(seqs)) for name, refs, seqs in results] == [
        ('one', ['ATG', 'GCT'], ['ATG', '---']),
        ('two', ['ATG', 'TGG', 'AAA'], ['ATG', 'TGC', 'AAG']),
    ]
