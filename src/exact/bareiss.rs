#![forbid(unsafe_code)]

//! Fraction-free elimination shared by integer determinants and solves (REFERENCES.md \[7\]).

use core::hint::cold_path;
use core::mem::take;
use num_bigint::BigInt;

/// Outcome of a Bareiss forward-elimination pass.
#[derive(Debug)]
pub(super) enum BareissResult {
    /// Elimination completed; `odd_swaps` records the parity of row
    /// swaps (relevant for determinants; solves discard it).
    Upper { odd_swaps: bool },
    /// Column `pivot_col` has no non-zero pivot at or below its diagonal.
    Singular { pivot_col: usize },
}

/// Run Bareiss fraction-free forward elimination on the `D×D` integer
/// matrix `a`, optionally augmented with a length-`D` RHS vector.
///
/// When `rhs` is `Some`, row swaps and the inner-loop Bareiss update are
/// mirrored on the RHS (treating it as column `D+1` of an augmented
/// system). On [`BareissResult::Upper`], `a` is upper triangular with non-zero
/// diagonal entries; for D>0, the last pivot lives in `a[D-1][D-1]`.
/// [`BareissResult::Singular`] may leave `a` and `rhs` partially eliminated.
/// Callers own these scratch arrays and discard them on failure; no rollback
/// is performed.
///
/// First-non-zero pivoting is used: since all arithmetic is exact, any
/// non-zero pivot is valid — no tolerance is required.
/// Wide solves specialize the exact division step. The constant lets
/// compact systems and determinants omit the extra checks in the inner loop.
/// The exact quotient is unchanged when the divisor has full zero words.
pub(super) fn bareiss_forward_eliminate<const D: usize, const WIDE: bool>(
    a: &mut [[BigInt; D]; D],
    mut rhs: Option<&mut [BigInt; D]>,
) -> BareissResult {
    let zero = BigInt::ZERO;
    let mut odd_swaps = false;

    for k in 0..D {
        // First-non-zero pivot search.
        if a[k][k] == zero {
            let Some(pivot_row) = ((k + 1)..D).find(|&row| a[row][k] != zero) else {
                cold_path();
                return BareissResult::Singular { pivot_col: k };
            };
            a.swap(k, pivot_row);
            if let Some(r) = &mut rhs {
                r.swap(k, pivot_row);
            }
            odd_swaps.toggle();
        }

        // The final pivot is nonzero and has no rows below it.
        if k + 1 == D {
            break;
        }

        // Pivot searches only swap rows at or below k. The completed rows
        // retain both pivots while we update the disjoint trailing rows.
        let (upper, below) = a.split_at_mut(k + 1);
        let pivot_row = &upper[k];
        let pivot = &pivot_row[k];
        let divisor = k
            .checked_sub(1)
            .map(|i| &upper[i][i])
            .filter(|p| **p != BigInt::ONE);
        // Retain the original signed pivot for all subsequent back-substitution.
        for (i, row) in (k + 1..D).zip(below) {
            // Leave zero in the eliminated cell and retain its multiplier
            // for the entire row, including the optional augmented column.
            let multiplier = take(&mut row[k]);
            let update = |value: &BigInt, above: &BigInt| {
                let numerator = pivot * value - &multiplier * above;
                // The initial implicit divisor and later unit pivots need
                // no division. A negative pivot still carries its sign.
                match divisor {
                    Some(d) if WIDE => divide_wide(numerator, d),
                    Some(divisor) => numerator / divisor,
                    None => numerator,
                }
            };
            for j in (k + 1)..D {
                row[j] = update(&row[j], &pivot_row[j]);
            }
            if let Some(r) = &mut rhs {
                r[i] = update(&r[i], &r[k]);
            }
        }
    }

    // Post-conditions (debug builds only): `a` is upper triangular with
    // non-zero pivots.  These catch future regressions in the inner-loop
    // update or pivot-search logic without runtime cost in release.
    #[cfg(debug_assertions)]
    for (k, row) in a.iter().enumerate() {
        assert_ne!(row[k], zero, "pivot at ({k}, {k}) must be non-zero");
        for (i, lower_row) in a.iter().enumerate().skip(k + 1) {
            assert_eq!(
                lower_row[k], zero,
                "sub-diagonal at ({i}, {k}) must be zero"
            );
        }
    }

    BareissResult::Upper { odd_swaps }
}

/// Bareiss divisibility guarantees that every trailing zero in the
/// previous pivot is also present in the numerator.
fn divide_wide(numerator: BigInt, divisor: &BigInt) -> BigInt {
    if let Some(shift) = divisor.trailing_zeros()
        && shift >= u64::from(u64::BITS)
    {
        (numerator >> shift) / (divisor >> shift)
    } else {
        numerator / divisor
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::det_big_int;

    #[test]
    fn bareiss_cancels_signed_pivot_powers_in_matrix_and_rhs() {
        for shift in [63_u32, 64, 65, 970] {
            let mut a = [[-3, 1, -3], [1, 4, 5], [3, 2, 9]].map(|row| row.map(BigInt::from));
            a[0][0] <<= shift;
            let mut rhs = [7, -2, 13].map(BigInt::from);
            let det = det_big_int(a.clone());
            let mut replaced = a.clone();
            for (row, b) in replaced.iter_mut().zip(&rhs) {
                row[2].clone_from(b);
            }
            let numerator = det_big_int(replaced);
            // D=3 det_big_int uses a direct cofactor expansion.
            assert!(matches!(
                bareiss_forward_eliminate::<_, true>(&mut a, Some(&mut rhs)),
                BareissResult::Upper { odd_swaps: false }
            ));
            assert_eq!(a[2][2], det);
            assert_eq!(rhs[2], numerator);
        }
    }
}
