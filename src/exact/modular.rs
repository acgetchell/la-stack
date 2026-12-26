#![forbid(unsafe_code)]

//! Recover small solutions to wide integer systems. A single modular
//! solve proposes a rational vector (Wang's reconstruction, REFERENCES.md
//! \[25\]). Only an exact residual check can accept that vector.

use std::array::from_fn;

use num_bigint::{BigInt, Sign};
use num_integer::Integer;
use num_rational::BigRational;

// Two residues fit in a signed 62-bit product.
const MODULUS: i64 = (1 << 31) - 1;
const LIMIT: i64 = (MODULUS / 2).isqrt();

fn residue(value: &BigInt) -> i64 {
    // Modulo p = 2^31 - 1, a 64-bit digit advances the prefix by
    // a factor of four. Fold at bit 31 twice, delaying canonicalization.
    // If r <= p + 15 then x < 2^35 and the next r is again <= p + 15.
    const MASK: u64 = MODULUS.cast_unsigned();
    let folded = value.iter_u64_digits().rev().fold(0_u64, |r, digit| {
        let x = 4 * r + (digit & MASK) + (digit >> 31);
        (x & MASK) + (x >> 31)
    });
    let r = (folded % MASK).cast_signed();
    if value.sign() == Sign::Minus { -r } else { r }
}

/// Every successful pivot has an inverse, proving full rank modulo
/// the modulus and hence over the rationals. Failure proves nothing
/// about exact singularity, which remains the Bareiss solver's decision.
fn solve_residues<const D: usize>(mut a: [[i64; D]; D], mut b: [i64; D]) -> Option<[i64; D]> {
    for k in 0..D {
        let pivot = (k..D).find(|&i| a[i][k] != 0)?;
        a.swap(k, pivot);
        b.swap(k, pivot);
        let inverse = a[k][k].extended_gcd(&MODULUS);
        if inverse.gcd != 1 {
            return None;
        }
        for entry in &mut a[k][k + 1..] {
            *entry = *entry * inverse.x % MODULUS;
        }
        b[k] = b[k] * inverse.x % MODULUS;
        for i in k + 1..D {
            let factor = a[i][k];
            for j in k + 1..D {
                a[i][j] = (a[i][j] - factor * a[k][j]) % MODULUS;
            }
            b[i] = (b[i] - factor * b[k]) % MODULUS;
        }
    }
    for i in (0..D).rev() {
        for j in i + 1..D {
            b[i] = (b[i] - a[i][j] * b[j]) % MODULUS;
        }
    }
    Some(b)
}

/// Euclidean remainders satisfy r = t * value modulo MODULUS.
/// The coefficient magnitudes grow monotonically to at most MODULUS.
fn reconstruct(value: i64) -> Option<(i64, i64)> {
    let (mut previous, mut r) = (MODULUS, value.rem_euclid(MODULUS));
    let (mut coefficient, mut t) = (0, 1_i64);
    while r > LIMIT {
        let q = previous / r;
        (previous, r) = (r, previous % r);
        (coefficient, t) = (t, coefficient - q * t);
    }
    if t == 0 || t.abs() > LIMIT || r.gcd(&t) != 1 {
        return None;
    }
    Some((r * t.signum(), t.abs()))
}

/// If a nonzero solution is reconstructible, its largest component has
/// magnitude at least `1 / LIMIT`. At that index the diagonal magnitude cannot
/// exceed the sum of the off-diagonal magnitudes plus `LIMIT * |rhs[i]|`.
/// Bound the D terms by powers of two without forming any large integers.
fn excludes_bounded_solution<const D: usize>(rows: &[[BigInt; D]; D], rhs: &[BigInt; D]) -> bool {
    let extra = u64::from(D.saturating_sub(1).bit_width());
    let bound_bits = u64::from(LIMIT.cast_unsigned().bit_width());
    rhs.iter().any(|b| b.sign() != Sign::NoSign)
        && rows.iter().enumerate().all(|(i, row)| {
            let bits = row[i].bits();
            bits > rhs[i].bits() + bound_bits + extra
                && row
                    .iter()
                    .enumerate()
                    .all(|(j, v)| i == j || bits > v.bits() + extra)
        })
}

/// A zero integer residual over a shared positive denominator proves
/// the proposed components solve the unmodified system.
pub(super) fn solve<const D: usize>(
    rows: &[[BigInt; D]; D],
    rhs: &[BigInt; D],
) -> Option<[BigRational; D]> {
    if excludes_bounded_solution(rows, rhs) {
        return None;
    }
    let values = solve_residues::<D>(
        from_fn(|i| from_fn(|j| residue(&rows[i][j]))),
        from_fn(|i| residue(&rhs[i])),
    )?;
    let mut fractions = [(0, 1); D];
    let mut scale = 1_i64;
    for (fraction, value) in fractions.iter_mut().zip(values) {
        *fraction = reconstruct(value)?;
        let d = fraction.1;
        scale = scale.checked_mul(d / scale.gcd(&d))?;
    }
    let numerators = fractions.map(|(n, d)| i128::from(n) * i128::from(scale / d));
    for (row, b) in rows.iter().zip(rhs) {
        let lhs: BigInt = row.iter().zip(&numerators).map(|(a, &n)| a * n).sum();
        if lhs != b * scale {
            return None;
        }
    }
    Some(fractions.map(|(n, d)| BigRational::new_raw(n.into(), d.into())))
}

#[cfg(test)]
mod tests {
    use proptest::prelude::*;

    use super::*;

    #[test]
    fn dominant_rows_can_exclude_a_nonzero_bounded_solution() {
        let high = BigInt::ONE << 160_u32;
        let mut rows = [[high.clone(), BigInt::ONE], [BigInt::ONE, -&high]];
        let rhs = [BigInt::ONE, BigInt::ZERO];
        assert!(excludes_bounded_solution(&rows, &rhs));
        assert!(!excludes_bounded_solution(
            &rows,
            &[BigInt::ZERO, BigInt::ZERO]
        ));
        assert!(!excludes_bounded_solution(
            &rows,
            &[&high >> 14_u32, BigInt::ZERO]
        ));
        rows[1][0] = high;
        assert!(!excludes_bounded_solution(&rows, &rhs));
    }

    #[test]
    fn row_swap_and_negative_pivot_recover_canonical_components() {
        let rows = [[3 * MODULUS, 2], [-3, 4]].map(|row| row.map(BigInt::from));
        let rhs = [1 - MODULUS, 3].map(BigInt::from);
        let solution = solve(&rows, &rhs).unwrap();
        assert_eq!(
            solution.map(BigRational::into_raw),
            [((-1).into(), 3.into()), (1.into(), 2.into())]
        );
    }

    #[test]
    fn reject_rank_loss_alias_and_out_of_range_components() {
        assert_eq!(solve(&[[MODULUS.into()]], &[BigInt::ZERO]), None);
        // This looks like the solution 1 modulo the prime.
        assert_eq!(solve(&[[BigInt::ONE]], &[(MODULUS + 1).into()]), None);
        assert_eq!(reconstruct(32_768), None);
        assert_eq!(reconstruct(-32_767), Some((-32_767, 1)));
    }

    #[test]
    fn reject_overflow_of_the_verification_denominator() {
        // Pairwise coprime powers of 2, 3, 5, 7 and 11.
        let d = [16_384, 19_683, 15_625, 16_807, 14_641];
        let rows = from_fn(|i| from_fn(|j| if i == j { d[i].into() } else { BigInt::ZERO }));
        assert_eq!(solve(&rows, &[const { BigInt::ONE }; 5]), None);
    }

    proptest! {
        #[test]
        fn signed_residue_matches_bigint_remainder(
            digits in proptest::collection::vec(any::<u64>(), 0..=128),
        ) {
            let value = digits.into_iter().fold(BigInt::ZERO, |a, digit| (a << 64_u32) + digit);
            for n in [&value, &(-&value)] {
                prop_assert_eq!(BigInt::from(residue(n)), n % MODULUS);
            }
        }

        #[test]
        fn bounded_fractions_round_trip(n in -32_767_i64..=32_767, d in 1_i64..=32_767) {
            let [x] = solve(&[[d.into()]], &[n.into()]).unwrap();
            prop_assert_eq!(x.into_raw(), BigRational::new(n.into(), d.into()).into_raw());
        }
    }
}
