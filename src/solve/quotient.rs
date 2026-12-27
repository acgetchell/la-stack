#![forbid(unsafe_code)]

//! Round exact determinant ratios to nearest, ties to even
//! \[[9](https://github.com/acgetchell/la-stack/blob/main/REFERENCES.md#ref-9)\].
//! See the [enclosure and storage bounds](https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#correctly-rounded-direct-solves).

use crate::determinant::{REPLAY_WORDS, SignedDet};
use crate::rounding::{decompose_magnitude, round_binary_magnitude};

/// Nonzero little-endian magnitude without high zero words.
struct Magnitude<'a>(&'a [u64]);

impl Magnitude<'_> {
    #[expect(clippy::cast_possible_wrap, reason = "at most 165 words")]
    const fn width(&self) -> i64 {
        self.0.len() as i64 * 64 - self.0[self.0.len() - 1].leading_zeros() as i64
    }

    /// Read from the most significant bit down, padding the tail with zeros.
    const fn block(&self, depth: usize) -> u64 {
        if depth >= self.0.len() {
            return 0;
        }
        let top = self.0.len() - 1;
        let i = top - depth;
        let low = if i == 0 { 0 } else { self.0[i - 1] };
        self.0[i].funnel_shl(low, self.0[top].leading_zeros())
    }

    /// Whether N/D rounds to the upper neighbor, including at the overflow
    /// boundary. An exact midpoint rounds up only when `lower` is odd.
    #[expect(
        clippy::cast_possible_truncation,
        reason = "split each u128 product into two words"
    )]
    const fn rounds_to_upper(&self, denominator: &Self, lower: f64) -> bool {
        let (m, e) = decompose_magnitude(lower);
        // 10,497 bits plus at most 54 bits for 2m+1 fit in 165 words.
        let mut product = [0_u64; REPLAY_WORDS];
        let mut carry = 0_u128;
        let mut used = 0;
        while used < denominator.0.len() {
            let value = denominator.0[used] as u128 * (2 * m + 1) + carry;
            product[used] = value as u64;
            carry = value >> 64;
            used += 1;
        }
        if carry != 0 {
            product[used] = carry as u64;
            used += 1;
        }
        let other = Magnitude(product.split_at(used).0);
        // Compare binary exponents first to avoid materializing shifts.
        let width = other.width() + e - 1;
        if self.width() != width {
            return self.width() > width;
        }
        let mut depth = 0;
        while depth < self.0.len() || depth < used {
            let left = self.block(depth);
            let right = other.block(depth);
            if left != right {
                return left > right;
            }
            depth += 1;
        }
        // An exact tie goes to the even neighbor.
        lower.to_bits() & 1 != 0
    }

    #[expect(
        clippy::cast_possible_truncation,
        reason = "normalized quotient is below 2^63"
    )]
    const fn rounded_ratio(&self, denominator: &Self) -> Option<f64> {
        let exponent = self.width() - denominator.width() - 62;
        let q = (((self.block(0) as u128) << 62) / denominator.block(0) as u128) as u64;
        // Restoring discarded tails and undoing truncation changes q by
        // less than two. The interval can cross only one rounding boundary.
        let Some(lower) = round_binary_magnitude(&[q - 2], exponent) else {
            return None;
        };
        let upper = round_binary_magnitude(&[q + 2], exponent);
        if let Some(value) = upper
            && value.to_bits() == lower.to_bits()
        {
            return Some(lower);
        }
        if self.rounds_to_upper(denominator, lower) {
            upper
        } else {
            Some(lower)
        }
    }
}

impl SignedDet {
    /// The caller has already ruled out an exactly zero denominator.
    pub(super) const fn rounded_quotient(&self, denominator: &Self) -> Option<f64> {
        if self.is_zero() {
            return Some(0.0);
        }
        let numerator = Magnitude(self.magnitude());
        let divisor = Magnitude(denominator.magnitude());
        match numerator.rounded_ratio(&divisor) {
            Some(value) if self.is_negative() != denominator.is_negative() => Some(-value),
            result => result,
        }
    }
}
