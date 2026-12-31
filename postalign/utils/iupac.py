"""Scores of nucleotide pairs, with ambiguous nucleotides."""

IUPAC: dict[int, set[int]] = {
    ord(b'A'): set(b'A'),
    ord(b'C'): set(b'C'),
    ord(b'G'): set(b'G'),
    ord(b'T'): set(b'T'),
    ord(b'W'): set(b'AT'),
    ord(b'S'): set(b'CG'),
    ord(b'M'): set(b'AC'),
    ord(b'K'): set(b'GT'),
    ord(b'R'): set(b'AG'),
    ord(b'Y'): set(b'CT'),
    ord(b'B'): set(b'CGT'),
    ord(b'D'): set(b'AGT'),
    ord(b'H'): set(b'ACT'),
    ord(b'V'): set(b'ACG'),
    ord(b'N'): set(b'ACGT'),
    ord(b'-'): set(b'-'),
}


def iupac_score(na_a: int, na_b: int, del_as: int = ord(b'-')) -> float:
    """Compare two nucleotides.

    :param na_a: a nucleotide
    :param na_b: the other nucleotide
    :param del_as: notation of a gap
    :returns: 1 if they are the same, 0 for two gaps, and otherwise the negative share of the
        possible bases that only one of them has
    """
    if na_a == na_b == del_as:
        # both are in-frame deletions, no penalty applied
        return 0
    elif na_a == na_b:
        return 1
    else:
        expand_a: set[int] = IUPAC[na_a]
        expand_b: set[int] = IUPAC[na_b]
        return -len(expand_a ^ expand_b) / len(expand_a | expand_b)
