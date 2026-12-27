#![forbid(unsafe_code)]

//! Exact [Leibniz sums](https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#ref-26)
//! for determinants and Cramer quotients through order five.

use super::scaled_product::{ProductMagnitude, ScaledProduct};
use crate::rounding::{add_word, round_binary_magnitude};

// Each product is a multiple of 2^-5370 and smaller than 2^5120 in
// magnitude. Even 120 terms of one sign sum to less than 2^5127.
const BASE: i64 = -5 * 1074;
pub(crate) const WORDS: usize = (5 * (1074 + 1024) + 7_usize).div_ceil(64);
type Sum = [u64; WORDS];

/// A signed integer in units of 2^-5370, including for smaller orders.
/// Only the low `used` words belong to the difference after cancellation.
pub(crate) struct SignedDet {
    words: Sum,
    used: usize,
    negative: bool,
}

impl SignedDet {
    pub(crate) const fn is_zero(&self) -> bool {
        self.used == 0
    }

    pub(crate) const fn is_negative(&self) -> bool {
        self.negative
    }

    pub(crate) const fn magnitude(&self) -> &[u64] {
        self.words.split_at(self.used).0
    }
}

#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "five finite factors give shifts in 0..=10485 and offsets in 0..64"
)]
const fn accumulate(sum: &mut Sum, product: &ScaledProduct<5>, used: usize, exponent: i64) {
    let shift = (exponent - BASE) as usize;
    let offset = (shift % 64) as u32;
    let mut i = 0;
    while i < used {
        let index = shift / 64 + i;
        let word = product.words[i];
        add_word(sum, index, word << offset);
        add_word(sum, index + 1, word.unbounded_shr(64 - offset));
        i += 1;
    }
}

/// Subtract before rounding. Equal high words need not be copied as zeros.
const fn difference(positive: &mut Sum, negative: &mut Sum) -> SignedDet {
    let mut end = WORDS;
    while end > 0 && positive[end - 1] == negative[end - 1] {
        end -= 1;
    }
    let negate = end != 0 && positive[end - 1] < negative[end - 1];
    let (larger, smaller) = if negate {
        (negative, positive)
    } else {
        (positive, negative)
    };
    let mut borrow = false;
    let mut i = 0;
    while i < end {
        let (delta, first) = larger[i].overflowing_sub(smaller[i]);
        let (word, second) = delta.overflowing_sub(borrow as u64);
        larger[i] = word;
        borrow = first || second;
        i += 1;
    }
    while end > 0 && larger[end - 1] == 0 {
        end -= 1;
    }
    SignedDet {
        words: *larger,
        used: end,
        negative: negate,
    }
}

/// For a finite 5×5 matrix, return `None` only on final rounding overflow.
#[cold]
pub(super) const fn rounded_det5<const D: usize>(rows: &[[f64; D]; D]) -> Option<f64> {
    let det = replay(rows, 5);
    match round_binary_magnitude(det.magnitude(), BASE) {
        Some(value) => Some(if det.negative { -value } else { value }),
        None => None,
    }
}

/// Exact determinant of the leading square minor, 1 ≤ order ≤ min(D, 5).
/// Callers supply finite matrix entries, possibly with one finite RHS column.
pub(crate) const fn replay<const D: usize>(rows: &[[f64; D]; D], order: usize) -> SignedDet {
    let mut positive = [0; WORDS];
    let mut negative = [0; WORDS];
    let permutations = [1, 1, 2, 6, 24, 120][order];
    let mut code = 0;
    while code < permutations {
        // Successively select each column from those still available.
        // The mixed-radix digits enumerate all permutations exactly once.
        let mut columns = [0, 1, 2, 3, 4];
        let mut digits = code;
        let mut odd = false;
        let mut last = order - 1;
        while last > 0 {
            let j = digits % (last + 1);
            digits /= last + 1;
            columns.swap(last, j);
            odd ^= last != j;
            last -= 1;
        }
        let mut product = ScaledProduct::<5>::new(odd);
        let mut i = 0;
        while i < order {
            product.multiply(rows[i][columns[i]]);
            if matches!(product.magnitude, ProductMagnitude::Zero) {
                break;
            }
            i += 1;
        }
        match product.magnitude {
            ProductMagnitude::NonZero { used, exponent } => {
                let sum = if product.negative {
                    &mut negative
                } else {
                    &mut positive
                };
                accumulate(sum, &product, used, exponent);
            }
            ProductMagnitude::NonFinite => unreachable!(),
            ProductMagnitude::Zero => {}
        }
        code += 1;
    }
    difference(&mut positive, &mut negative)
}
