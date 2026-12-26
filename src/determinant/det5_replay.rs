#![forbid(unsafe_code)]

//! Exact replay of the order-five Leibniz expansion on the binary64 grid.

use super::scaled_product::{ProductMagnitude, ScaledProduct};
use crate::rounding::{add_word, round_binary_magnitude};

// Each product is a multiple of 2^-5370 and smaller than 2^5120 in
// magnitude. Even 120 terms of one sign sum to less than 2^5127.
const BASE: i64 = -5 * 1074;
const WORDS: usize = (5 * (1074 + 1024) + 7_usize).div_ceil(64);
type Sum = [u64; WORDS];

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

/// Round the difference once, preserving the sign of an underflowed result.
const fn difference(positive: &mut Sum, negative: &mut Sum) -> Option<f64> {
    let mut end = WORDS;
    while end > 0 && positive[end - 1] == negative[end - 1] {
        end -= 1;
    }
    if end == 0 {
        return Some(0.0);
    }
    let negate = positive[end - 1] < negative[end - 1];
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
    match round_binary_magnitude(larger.split_at(end).0, BASE) {
        Some(value) => Some(if negate { -value } else { value }),
        None => None,
    }
}

/// For a finite 5×5 matrix, return `None` only on final rounding overflow.
#[cold]
pub(super) const fn rounded_det5<const D: usize>(rows: &[[f64; D]; D]) -> Option<f64> {
    let mut positive = [0; WORDS];
    let mut negative = [0; WORDS];
    let mut code = 0;
    while code < 120 {
        // Successively select each column from those still available.
        // The mixed-radix digits enumerate all 5! permutations exactly once.
        let mut columns = [0, 1, 2, 3, 4];
        let mut digits = code;
        let mut odd = false;
        let mut last = 4;
        while last > 0 {
            let j = digits % (last + 1);
            digits /= last + 1;
            columns.swap(last, j);
            odd ^= last != j;
            last -= 1;
        }
        let mut product = ScaledProduct::<5>::new(odd);
        let mut i = 0;
        while i < 5 {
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
            ProductMagnitude::NonFinite => return None,
            ProductMagnitude::Zero => {}
        }
        code += 1;
    }
    difference(&mut positive, &mut negative)
}
