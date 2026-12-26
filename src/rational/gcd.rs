#![forbid(unsafe_code)]

//! Exact integer GCDs for rational arithmetic. Batch Euclidean
//! steps on leading words (Lehmer, REFERENCES.md \[24\]) and remove common
//! powers of two (Stein, REFERENCES.md \[23\]).

use num_bigint::{BigInt, BigUint};
use num_integer::Integer;
use num_traits::{One, ToPrimitive, Zero};

/// Stack budget per magnitude. Larger values use the same arithmetic on slices.
const WORDS: usize = 64;

/// For uneven operands a remainder bounds the width of the GCD inputs.
#[inline]
pub(super) fn integer_gcd(a: &BigInt, b: &BigInt) -> BigInt {
    let (a, b) = (a.magnitude(), b.magnitude());
    let (small, large) = if a.bits() <= b.bits() { (a, b) } else { (b, a) };
    if small.is_one() {
        return BigInt::ONE;
    }
    if let Some(word) = small.to_u64() {
        if let Some(other) = large.to_u64() {
            return BigInt::from(word.gcd(&other));
        }
        if word == 0 {
            return BigInt::from(large.clone());
        }
        return word_gcd(word, large.iter_u64_digits());
    }
    if large.bits() - small.bits() >= u64::from(u64::BITS) {
        reduce(&(large % small), small)
    } else {
        reduce(large, small)
    }
}

/// Reduce the larger operand modulo a nonzero word without allocating.
/// Each partial remainder fits one word, so appending a digit fits in u128.
fn word_gcd(divisor: u64, digits: impl DoubleEndedIterator<Item = u64>) -> BigInt {
    let divisor = u128::from(divisor);
    let remainder = digits.rev().fold(0_u128, |rem, word| {
        ((rem << 64) | u128::from(word)) % divisor
    });
    BigInt::from(divisor.gcd(&remainder))
}

fn reduce(lhs: &BigUint, rhs: &BigUint) -> BigInt {
    let len = lhs.iter_u64_digits().len().max(rhs.iter_u64_digits().len());
    // The active bit widths below must fit usize, even on 32-bit targets.
    if len > usize::MAX / 64 || lhs.is_zero() || rhs.is_zero() {
        return BigInt::from(lhs.gcd(rhs));
    }
    let mut stack;
    let mut heap;
    let storage = if len <= WORDS {
        stack = [0_u64; WORDS * 2];
        &mut stack[..2 * len]
    } else {
        heap = vec![0_u64; 2 * len];
        &mut heap[..]
    };
    let (x, y) = storage.split_at_mut(len);
    for (dst, src) in x.iter_mut().zip(lhs.iter_u64_digits()) {
        *dst = src;
    }
    for (dst, src) in y.iter_mut().zip(rhs.iter_u64_digits()) {
        *dst = src;
    }
    let twos = lhs.trailing_zeros().min(rhs.trailing_zeros()).unwrap_or(0);
    let mut len = len;
    loop {
        let nx = strip_twos(&mut x[..len]);
        let ny = strip_twos(&mut y[..len]);
        len = nx.max(ny);
        if len == 1 {
            return BigInt::from(x[0].gcd(&y[0])) << twos;
        }
        if nx == 0 || ny == 0 {
            let other = if nx == 0 { y } else { x };
            return from_words(&other[..len]) << twos;
        }
        if nx == 1 || ny == 1 {
            let (small, large) = if nx == 1 { (x[0], y) } else { (y[0], x) };
            return word_gcd(small, large[..len].iter().copied()) << twos;
        }
        let width_x = 64 * nx - x[nx - 1].leading_zeros() as usize;
        let width_y = 64 * ny - y[ny - 1].leading_zeros() as usize;
        if width_x.abs_diff(width_y) >= 32 {
            // Both magnitudes are odd. Aligning the shorter one a bit
            // below the longer preserves the GCD and leaves the larger
            // operand first in the next Euclidean subtraction.
            let smaller = if width_x < width_y {
                &mut x[..len]
            } else {
                &mut y[..len]
            };
            shift_left(smaller, width_x.abs_diff(width_y) - 1);
        }
        // The two aligned widths differ by at most 31, so both windows
        // have at least 33 significant bits and the batch makes progress.
        let top = len - 1;
        let shift = (x[top] | y[top]).leading_zeros();
        let u = x[top].funnel_shl(x[top - 1], shift);
        let v = y[top].funnel_shl(y[top - 1], shift);
        apply(reduction_matrix(u, v), &mut x[..len], &mut y[..len]);
    }
}

/// Collect the remaining odd factor when one operand cancels completely.
fn from_words(words: &[u64]) -> BigInt {
    if words.len() > WORDS {
        let bytes: Vec<_> = words.iter().copied().flat_map(u64::to_le_bytes).collect();
        return BigInt::from(BigUint::from_bytes_le(&bytes));
    }
    let mut bytes = [[0_u8; 8]; WORDS];
    for (dst, word) in bytes.iter_mut().zip(words) {
        *dst = word.to_le_bytes();
    }
    BigInt::from(BigUint::from_bytes_le(bytes[..words.len()].as_flattened()))
}

/// The shifted magnitude is known to fit within the active words.
fn shift_left(words: &mut [u64], bits: usize) {
    let offset = bits / 64;
    #[expect(
        clippy::cast_possible_truncation,
        reason = "the bit offset within a word is at most 63"
    )]
    let shift = (bits % 64) as u32;
    let end = words.len() - offset;
    words.copy_within(..end, offset);
    words[..offset].fill(0);
    let mut low = 0;
    for word in &mut words[offset..] {
        let high = *word;
        *word = high.funnel_shl(low, shift);
        low = high;
    }
}

/// Leave the odd part at the low end of the slice and return its word count.
fn strip_twos(words: &mut [u64]) -> usize {
    let Some(start) = words.iter().position(|&w| w != 0) else {
        return 0;
    };
    let shift = words[start].trailing_zeros();
    if start > 0 {
        words.copy_within(start.., 0);
        let end = words.len() - start;
        words[end..].fill(0);
    }
    let mut len = words.len();
    while words[len - 1] == 0 {
        len -= 1;
    }
    if shift > 0 {
        let mut high = 0_u64;
        for word in words[..len].iter_mut().rev() {
            let low = *word;
            *word = high.funnel_shr(low, shift);
            high = low;
        }
        if words[len - 1] == 0 {
            len -= 1;
        }
    }
    len
}

/// Unsigned coefficients represent rows (a, −b) and (−c, d). Subtracting
/// multiples of one row from the other preserves determinant one. The
/// inverse has nonnegative entries. Since the unchanged window is at
/// least 2^32, its new coefficients in the inverse stay below 2^32.
const fn reduction_matrix(mut first: u64, mut second: u64) -> [u64; 4] {
    let (mut a, mut b, mut c, mut d) = (1, 0, 0, 1);
    // A zero initial quotient leaves the first row unchanged. After
    // that, the larger operand alternates with every remainder.
    while second >= (1_u64 << 32) {
        let quotient = first / second;
        first %= second;
        a += quotient * c;
        b += quotient * d;
        if first < (1_u64 << 32) {
            break;
        }
        let quotient = second / first;
        second %= first;
        c += quotient * a;
        d += quotient * b;
    }
    [a, b, c, d]
}

/// Apply both rows to all digits. Each coefficient is below 2^32, so the
/// signed products and propagated carries fit in `i128`. An overestimated
/// quotient may give a negative remainder, whose magnitude has the same GCD.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "extract the low word of a signed intermediate"
)]
fn apply([a, b, c, d]: [u64; 4], left: &mut [u64], right: &mut [u64]) {
    let mut carry_x = 0_i128;
    let mut carry_y = 0_i128;
    for (l, r) in left.iter_mut().zip(right.iter_mut()) {
        let (old_x, old_y) = (i128::from(*l), i128::from(*r));
        let new_x = i128::from(a) * old_x - i128::from(b) * old_y + carry_x;
        let new_y = i128::from(d) * old_y - i128::from(c) * old_x + carry_y;
        *l = new_x as u64;
        *r = new_y as u64;
        carry_x = new_x >> 64;
        carry_y = new_y >> 64;
    }
    for (words, carry) in [(left, carry_x), (right, carry_y)] {
        debug_assert!(matches!(carry, -1 | 0));
        if carry < 0 {
            let mut borrow = false;
            for digit in words {
                (*digit, borrow) = 0_u64.borrowing_sub(*digit, borrow);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    #[test]
    fn stack_limit_equal_heads_and_negative_remainders() {
        for bits in [65_u32, 127, 128, 129, 255, 256, 257, 4095, 4096, 4097, 8192] {
            let high = BigInt::ONE << (bits - 1);
            let left = &high + 1_u8;
            // Equal leading words can give a negative first difference.
            let right = &high + 3_u8;
            assert_eq!(integer_gcd(&left, &right), BigInt::ONE);
            assert_eq!(integer_gcd(&right, &left), BigInt::ONE);
            assert_eq!(integer_gcd(&left, &left), left);
            assert_eq!(integer_gcd(&high, &BigInt::ZERO), high);
        }
    }

    #[test]
    fn word_divisor_uses_all_digits_and_preserves_even_factors() {
        let high = (BigInt::ONE << 8192_u32) + (BigInt::ONE << 64_u32) + 1_u8;
        for word in [2_u64, 30, u64::MAX - 1, u64::MAX] {
            let divisor = BigInt::from(word);
            let multiple = &high * &divisor;
            assert_eq!(integer_gcd(&multiple, &divisor), divisor);
            assert_eq!(integer_gcd(&divisor, &(-multiple + 1_u8)), BigInt::ONE);
        }
    }

    #[test]
    fn large_common_factor_and_word_aligned_shifts() {
        let common = ((BigInt::ONE << 211_u32) + 37_u8) << 128_u32;
        for shift in [0_u32, 1, 31, 32, 63, 64, 65, 192, 2048] {
            let a = -(&common * 3_u8);
            let b = (&common * 5_u8) << shift;
            assert_eq!(integer_gcd(&a, &b), common);
            assert_eq!(integer_gcd(&b, &a), common);
        }
    }

    proptest! {
        #[test]
        fn integer_gcd_matches_arbitrary_precision(
            lhs in proptest::collection::vec(any::<u64>(), 1..=66),
            rhs in proptest::collection::vec(any::<u64>(), 1..=66),
            odd in 1_u64..=u64::MAX,
            shift in 0_u32..=150,
        ) {
            let integer = |words: Vec<u64>| {
                let bytes = words.into_iter().flat_map(u64::to_le_bytes).collect::<Vec<_>>();
                BigInt::from(BigUint::from_bytes_le(&bytes))
            };
            let common = BigInt::from(odd | 1) << shift;
            let left = integer(lhs) * &common;
            let right = -integer(rhs) * common;
            let expected = left.gcd(&right);
            prop_assert_eq!(integer_gcd(&left, &right), expected);
        }
    }
}
