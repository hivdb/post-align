//! Nucleotide and codon scoring shared by every codon-alignment caller.
//!
//! Two implementations of the same score live here:
//!
//! * [`codon_score_clean`]: an integer table lookup for codons made only of
//!   A/C/G/T, or that are an in-frame deletion.  This covers nearly all codons.
//! * [`iupac_score`] and [`blosum62_score`]: the general `f64` functions, which
//!   also accept ambiguous nucleotides, partial codons and frameshifts.

pub const GAP: u8 = b'-';

#[inline(always)]
pub fn is_gap(b: u8) -> bool {
    b == b'-' || b == b'.'
}

/// Base code: 0-3 for A/C/G/T, `CODE_GAP` for a gap, `CODE_OTHER` otherwise.
pub const CODE_GAP: u8 = 4;
pub const CODE_OTHER: u8 = 5;

const fn build_base_code() -> [u8; 256] {
    let mut t = [CODE_OTHER; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b'U' as usize] = 3;
    t[b'-' as usize] = CODE_GAP;
    t[b'.' as usize] = CODE_GAP;
    t
}
pub static BASE_CODE: [u8; 256] = build_base_code();

/// Bit mask over A=1, C=2, G=4, T=8 and gap=16. Unknown letters act as N.
const fn iupac_bits(na: u8) -> u8 {
    match na {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' | b'U' => 8,
        b'W' => 9,
        b'S' => 6,
        b'M' => 3,
        b'K' => 12,
        b'R' => 5,
        b'Y' => 10,
        b'B' => 14,
        b'D' => 13,
        b'H' => 11,
        b'V' => 7,
        b'-' | b'.' => 16,
        _ => 15,
    }
}

/// 1 for a match, 0 for two gaps, otherwise minus the Jaccard distance.
#[inline]
pub fn iupac_score(a: u8, b: u8) -> f64 {
    let (x, y) = (iupac_bits(a), iupac_bits(b));
    if x == y {
        return if x == 16 { 0.0 } else { 1.0 };
    }
    -((x ^ y).count_ones() as f64) / ((x | y).count_ones() as f64)
}

const AA_ORDER: &[u8; 21] = b"ACDEFGHIKLMNPQRSTVWY*";
const STOP: u8 = 20;
/// Amino-acid codes for a frameshift codon and an in-frame deletion.
const AA_FS: u8 = 21;
const AA_DEL: u8 = 22;

/// BLOSUM62 in `AA_ORDER`. Stop codons score 0 against everything.
#[rustfmt::skip]
const BLOSUM62: [[i8; 20]; 20] = [
    [ 4, 0,-2,-1,-2, 0,-2,-1,-1,-1,-1,-2,-1,-1,-1, 1, 0, 0,-3,-2],
    [ 0, 9,-3,-4,-2,-3,-3,-1,-3,-1,-1,-3,-3,-3,-3,-1,-1,-1,-2,-2],
    [-2,-3, 6, 2,-3,-1,-1,-3,-1,-4,-3, 1,-1, 0,-2, 0,-1,-3,-4,-3],
    [-1,-4, 2, 5,-3,-2, 0,-3, 1,-3,-2, 0,-1, 2, 0, 0,-1,-2,-3,-2],
    [-2,-2,-3,-3, 6,-3,-1, 0,-3, 0, 0,-3,-4,-3,-3,-2,-2,-1, 1, 3],
    [ 0,-3,-1,-2,-3, 6,-2,-4,-2,-4,-3, 0,-2,-2,-2, 0,-2,-3,-2,-3],
    [-2,-3,-1, 0,-1,-2, 8,-3,-1,-3,-2, 1,-2, 0, 0,-1,-2,-3,-2, 2],
    [-1,-1,-3,-3, 0,-4,-3, 4,-3, 2, 1,-3,-3,-3,-3,-2,-1, 3,-3,-1],
    [-1,-3,-1, 1,-3,-2,-1,-3, 5,-2,-1, 0,-1, 1, 2, 0,-1,-2,-3,-2],
    [-1,-1,-4,-3, 0,-4,-3, 2,-2, 4, 2,-3,-3,-2,-2,-2,-1, 1,-2,-1],
    [-1,-1,-3,-2, 0,-3,-2, 1,-1, 2, 5,-2,-2, 0,-1,-1,-1, 1,-1,-1],
    [-2,-3, 1, 0,-3, 0, 1,-3, 0,-3,-2, 6,-2, 0, 0, 1, 0,-3,-4,-2],
    [-1,-3,-1,-1,-4,-2,-2,-3,-1,-3,-2,-2, 7,-1,-2,-1,-1,-2,-4,-3],
    [-1,-3, 0, 2,-3,-2, 0,-3, 1,-2, 0, 0,-1, 5, 1, 0,-1,-2,-2,-1],
    [-1,-3,-2, 0,-3,-2, 0,-3, 2,-2,-1, 0,-2, 1, 5,-1,-1,-3,-3,-2],
    [ 1,-1, 0, 0,-2, 0,-1,-2, 0,-2,-1, 1,-1, 0,-1, 4, 1,-2,-3,-2],
    [ 0,-1,-1,-1,-2,-2,-2,-1,-1,-1,-1, 0,-1,-1,-1, 1, 5, 0,-2,-2],
    [ 0,-1,-3,-2,-1,-3,-3, 3,-2, 1, 1,-3,-2,-2,-3,-2, 0, 4,-3,-1],
    [-3,-2,-4,-3, 1,-2,-2,-3,-3,-2,-1,-4,-4,-2,-3,-3,-2,-3,11, 2],
    [-2,-2,-3,-2, 3,-3, 2,-1,-2,-1,-1,-2,-3,-1,-2,-2,-2,-1, 2, 7],
];

const fn aa_pair_score(a: u8, b: u8) -> i32 {
    if a == AA_DEL && b == AA_DEL {
        0
    } else if a >= AA_FS || b >= AA_FS {
        -1
    } else if a == STOP || b == STOP {
        0
    } else {
        BLOSUM62[a as usize][b as usize] as i32
    }
}

/// Standard genetic code; index is base1*16 + base2*4 + base3 with ACGT = 0-3.
const GENETIC_CODE: &[u8; 64] =
    b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";

const fn build_codon_aa() -> [u8; 65] {
    let mut t = [AA_DEL; 65];
    let mut i = 0;
    while i < 64 {
        let mut j = 0;
        while AA_ORDER[j] != GENETIC_CODE[i] {
            j += 1;
        }
        t[i] = j as u8;
        i += 1;
    }
    t
}
static CODON_AA: [u8; 65] = build_codon_aa();

/// Codon code of an in-frame deletion (`---`).
pub const CODON_DEL: u8 = 64;
/// Codon code of anything a table lookup cannot score.
pub const CODON_MIXED: u8 = 255;

/// Encode up to three base codes as a codon code.
#[inline(always)]
pub fn encode_codon(c: &[u8]) -> u8 {
    if c.len() < 3 {
        return CODON_MIXED;
    }
    if c[0] | c[1] | c[2] < 4 {
        c[0] * 16 + c[1] * 4 + c[2]
    } else if c[0] == CODE_GAP && c[1] == CODE_GAP && c[2] == CODE_GAP {
        CODON_DEL
    } else {
        CODON_MIXED
    }
}

const fn build_codon_pair_score() -> [i8; 65 * 65] {
    let aa = build_codon_aa();
    let mut t = [0i8; 65 * 65];
    let mut a = 0;
    while a < 65 {
        let mut b = 0;
        while b < 65 {
            let nas = if a == 64 && b == 64 {
                0
            } else if a == 64 || b == 64 {
                -3
            } else {
                let same = (a / 16 == b / 16) as i32
                    + (a / 4 % 4 == b / 4 % 4) as i32
                    + (a % 4 == b % 4) as i32;
                2 * same - 3
            };
            t[a * 65 + b] = (nas + aa_pair_score(aa[a], aa[b])) as i8;
            b += 1;
        }
        a += 1;
    }
    t
}
static CODON_PAIR_SCORE: [i8; 65 * 65] = build_codon_pair_score();

/// Nucleotide plus amino-acid score of two codon codes, neither `CODON_MIXED`.
#[inline(always)]
pub fn codon_score_clean(a: u8, b: u8) -> i32 {
    CODON_PAIR_SCORE[a as usize * 65 + b as usize] as i32
}

/// Same score for base codes 0-4 of any shape (partial codon, frameshift).
#[inline]
pub fn codon_score_codes(a: &[u8], b: &[u8]) -> i32 {
    let (ca, cb) = (encode_codon(a), encode_codon(b));
    if ca != CODON_MIXED && cb != CODON_MIXED {
        return codon_score_clean(ca, cb);
    }
    // at least one side is a frameshift: the amino-acid part is always -1
    let nas: i32 = a
        .iter()
        .zip(b)
        .map(|(&x, &y)| match (x == y, x) {
            (true, CODE_GAP) => 0,
            (true, _) => 1,
            _ => -1,
        })
        .sum();
    nas - 1
}

/// Set of amino acids a codon may encode, as a bit mask over amino-acid codes.
pub fn translate(codon: &[u8]) -> u32 {
    if codon.len() == 3 && codon.iter().all(|&b| is_gap(b)) {
        return 1 << AA_DEL;
    }
    if codon.len() < 3 || codon.iter().any(|&b| is_gap(b)) {
        return 1 << AA_FS;
    }
    let bits = [iupac_bits(codon[0]), iupac_bits(codon[1]), iupac_bits(codon[2])];
    let mut mask = 0;
    for i in (0..64usize).filter(|i| {
        bits[0] >> (i / 16) & 1 == 1 && bits[1] >> (i / 4 % 4) & 1 == 1 && bits[2] >> (i % 4) & 1 == 1
    }) {
        mask |= 1 << CODON_AA[i];
    }
    mask
}

/// Letters of the amino acids a codon may encode, in ASCII order.
pub fn amino_acids(codon: &[u8; 3]) -> Vec<u8> {
    let mask = translate(codon);
    let mut letters: Vec<u8> =
        (0..=AA_DEL).filter(|aa| mask >> aa & 1 == 1).map(|aa| b"ACDEFGHIKLMNPQRSTVWY*X-"[aa as usize]).collect();
    letters.sort_unstable();
    letters
}

/// Mean BLOSUM62 score over all pairs of two amino-acid sets.
pub fn blosum62_score(a: u32, b: u32) -> f64 {
    let (mut total, mut n) = (0, 0);
    for x in (0..=AA_DEL).filter(|x| a >> x & 1 == 1) {
        for y in (0..=AA_DEL).filter(|y| b >> y & 1 == 1) {
            total += aa_pair_score(x, y);
            n += 1;
        }
    }
    if n == 0 {
        0.0
    } else {
        total as f64 / n as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_agrees_with_general_functions() {
        let alphabet = b"ACGT-";
        let codon = |i: usize| [alphabet[i / 25], alphabet[i / 5 % 5], alphabet[i % 5]];
        for i in 0..125 {
            for j in 0..125 {
                let (a, b) = (codon(i), codon(j));
                let slow: f64 = a.iter().zip(&b).map(|(&x, &y)| iupac_score(x, y)).sum::<f64>()
                    + blosum62_score(translate(&a), translate(&b));
                let code = |c: [u8; 3]| c.map(|x| BASE_CODE[x as usize]);
                assert_eq!(slow, codon_score_codes(&code(a), &code(b)) as f64, "{a:?} {b:?}");
            }
        }
    }

    #[test]
    fn fully_ambiguous_codon_keeps_every_amino_acid() {
        assert_eq!(translate(b"NNN").count_ones(), 21);
    }
}
