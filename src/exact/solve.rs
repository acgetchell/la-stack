#![forbid(unsafe_code)]

//! Exact solutions of integer-scaled linear systems.
//!
//! [`Matrix::solve_exact`] cancels common odd factors and powers of two
//! in each equation. A separate binary exponent keeps the scaled RHS
//! integral. The shared integer solver uses Cramer's rule for D=2 and
//! can recover small solutions for wide inputs by verified modular
//! reconstruction \[25\]. Its general fallback uses fraction-free Bareiss
//! elimination \[7\] and integer back-substitution \[11\]. The solution
//! scale is restored exactly, cancelling only powers of two.
//! The returned [`RationalVector`] supports strict and rounded conversion
//! through [`crate::ExactF64Conversion`] without repeating elimination.

use super::bareiss::{BareissResult, bareiss_forward_eliminate};
use super::decomposition::{
    Decomposed, ScaleExponent, build_big_int_vector, cancel_row_content, component_to_big_int,
    decompose_proven_finite_f64,
};
use super::determinant::det2_big_int;
use super::modular;
use crate::rational::reduced_fraction;
use crate::{LaError, Matrix, RationalVector, Vector};
use core::hint::cold_path;
use core::mem::take;
use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use std::array::from_fn;

/// Solve `A x = b` exactly after matrix and RHS finiteness has been proven.
///
/// Public [`Matrix`] / [`Vector`] values are finite by construction before
/// reaching this helper, so decomposition can proceed without rediscovering
/// stored NaN/∞ entries.
///
/// # Errors
/// Returns [`LaError::Singular`] if the matrix is exactly singular.
fn solve_exact_finite<const D: usize>(
    m: &Matrix<D>,
    b: &Vector<D>,
) -> Result<[BigRational; D], LaError> {
    let mut rhs = b.as_array().map(decompose_proven_finite_f64);
    let mut scales = [ScaleExponent::ZERO; D];
    let a = from_fn(|i| {
        let mut entries = m.as_rows()[i].map(decompose_proven_finite_f64);
        cancel_row_content(&mut entries, &mut rhs[i]);
        let row = Decomposed::from_vector_components(entries);
        let scale = ScaleExponent::for_decomposed(&row);
        scales[i] = scale;
        build_big_int_vector(row.components(), scale)
    });
    // After dividing each equation by its row scale, factor out a
    // single power of two from the RHS so every entry is integral.
    // Finite component exponents are in [-1074, 1023].
    let exponent = rhs
        .iter()
        .zip(scales)
        .filter_map(|(value, scale)| Some(value.exponent()? - scale.get()))
        .min()
        .unwrap_or(0);
    // Keeping a positive shift of at most one word costs little. With
    // wide coefficients it also preserves small solutions for modular
    // reconstruction, including an RHS equal to a matrix column.
    let exponent = if exponent > 0 && (exponent <= 64 || wide_coefficients(&a)) {
        0
    } else {
        exponent
    };
    let rhs = from_fn(|i| component_to_big_int(rhs[i], scales[i].for_rhs(exponent)));
    let solution = solve_big_int(a, rhs)?;
    if exponent == 0 {
        return Ok(solution);
    }
    Ok(solution.map(|x| scale_solution(x, exponent)))
}

/// Multiply a reduced fraction by 2^exponent, cancelling only factors
/// of two on the opposite side before shifting the remaining magnitude.
fn scale_solution(value: BigRational, exponent: i32) -> BigRational {
    let (mut n, mut d) = value.into_raw();
    if n == BigInt::ZERO {
        return BigRational::ZERO;
    }
    let (grow, shrink) = if exponent > 0 {
        (&mut n, &mut d)
    } else {
        (&mut d, &mut n)
    };
    let shift = u64::from(exponent.unsigned_abs());
    let cancel = shift.min(shrink.trailing_zeros().unwrap_or(0));
    *shrink >>= cancel;
    *grow <<= shift - cancel;
    BigRational::new_raw(n, d)
}

/// Cramer's rule for two equations. When the determinant vanishes,
/// the first missing pivot is zero exactly when the first column is zero.
fn solve_pair<const D: usize>(
    a: &[[BigInt; D]; D],
    rhs: &[BigInt; D],
) -> Result<[BigRational; D], LaError> {
    let det = det2_big_int(a);
    if det == BigInt::ZERO {
        let first_pivot = a[0][0] != BigInt::ZERO || a[1][0] != BigInt::ZERO;
        return Err(LaError::singular_exact(usize::from(first_pivot)));
    }
    let mut x = [const { BigRational::ZERO }; D];
    // A repeated column makes one Cramer determinant zero and the
    // other equal to det. The rank check above is still required.
    for j in 0..2 {
        if a[0][j] == rhs[0] && a[1][j] == rhs[1] {
            x[j] = BigRational::ONE;
            return Ok(x);
        }
    }
    x[0] = reduced_fraction(&rhs[0] * &a[1][1] - &a[0][1] * &rhs[1], det.clone());
    x[1] = reduced_fraction(&a[0][0] * &rhs[1] - &rhs[0] * &a[1][0], det);
    Ok(x)
}

/// Coefficients larger than two words can make elimination expensive.
fn wide_coefficients<const D: usize>(a: &[[BigInt; D]; D]) -> bool {
    a.iter().flatten().any(|v| v.iter_u64_digits().len() > 2)
}

/// Solve either exact input domain after clearing row scales. An
/// unsuccessful modular trial leaves both integer arrays intact.
///
/// # Errors
/// Returns [`LaError::Singular`] with exact-singularity metadata and the first
/// pivot column that contains no non-zero entry.
pub(crate) fn solve_big_int<const D: usize>(
    mut a: [[BigInt; D]; D],
    mut rhs: [BigInt; D],
) -> Result<[BigRational; D], LaError> {
    if D == 2 {
        return solve_pair(&a, &rhs);
    }
    let result = if wide_coefficients(&a) {
        if let Some(solution) = modular::solve(&a, &rhs) {
            return Ok(solution);
        }
        bareiss_forward_eliminate::<D, true>(&mut a, Some(&mut rhs))
    } else {
        bareiss_forward_eliminate::<D, false>(&mut a, Some(&mut rhs))
    };
    if let BareissResult::Singular { pivot_col } = result {
        cold_path();
        return Err(LaError::singular_exact(pivot_col));
    }
    Ok(back_substitute(a, rhs))
}

/// The signed final Bareiss pivot equals the determinant up to row
/// permutation. The adjugate identity makes it a valid denominator for
/// every unknown. If reducing the last component saves at least half
/// the bits, start instead with that smaller positive denominator. For
/// each remaining row, reducing the residual over its pivot to p/t
/// extends the denominator and existing numerators by the same factor t.
/// Both choices are exact. The width test controls intermediate sizes only.
fn back_substitute<const D: usize>(
    mut a: [[BigInt; D]; D],
    mut rhs: [BigInt; D],
) -> [BigRational; D] {
    let Some(last) = D.checked_sub(1) else {
        return [const { BigRational::ZERO }; D];
    };
    let pivot = &a[last][last];
    let mut tail = reduced_fraction(rhs[last].clone(), pivot.clone());
    let fixed = tail.denom().bits() > pivot.bits() / 2;
    let mut denominator = if fixed {
        take(&mut a[last][last])
    } else {
        rhs[last].clone_from(tail.numer());
        tail.denom().clone()
    };
    for i in (0..last).rev() {
        let mut sum = take(&mut rhs[i]);
        if denominator != BigInt::ONE {
            sum *= &denominator;
        }
        for j in (i + 1)..D {
            sum -= &a[i][j] * &rhs[j];
        }
        if fixed {
            debug_assert!(sum.is_multiple_of(&a[i][i]));
            rhs[i] = sum / &a[i][i];
            continue;
        }
        let (numerator, factor) = reduced_fraction(sum, take(&mut a[i][i])).into_raw();
        if factor != BigInt::ONE {
            denominator *= &factor;
            for solved in &mut rhs[i + 1..] {
                *solved *= &factor;
            }
        }
        rhs[i] = numerator;
    }

    from_fn(|i| {
        if i == last {
            take(&mut tail)
        } else {
            reduced_fraction(take(&mut rhs[i]), denominator.clone())
        }
    })
}

impl<const D: usize> Matrix<D> {
    /// Solve `A x = b` exactly for the stored entries and return a [`RationalVector`].
    ///
    /// Requires the `exact` Cargo feature.
    ///
    /// Each stored `f64` is lifted to a rational without loss. The solve cannot
    /// recover precision lost before matrix or vector construction.
    ///
    /// To obtain a [`Vector`], call [`crate::ExactF64Conversion::try_to_f64`] on the
    /// solution for strict conversion or [`crate::ExactF64Conversion::to_rounded_f64`]
    /// for nearest-even rounding. Both borrow the same solution and report
    /// [`LaError::Unrepresentable`] with the first failing component index.
    ///
    /// # When to use
    ///
    /// Use this when you need a solution exact for the stored inputs — for
    /// example, circumcenter computation over stored coordinates for
    /// near-degenerate simplices where f64 arithmetic may produce wildly wrong
    /// results.
    ///
    /// # Algorithm
    ///
    /// Each equation is scaled using the exact binary exponents and odd
    /// mantissas of its stored entries. For two equations the solver uses
    /// Cramer's rule. For wide integer systems a modular solve can recover
    /// small fractions after proving full rank and verifying every equation
    /// exactly. Otherwise fraction-free Bareiss elimination and integer
    /// back-substitution recover the solution. Any separate power of two
    /// factored out of the right-hand side is restored exactly. Conditioning
    /// can affect integer sizes but introduces no rounding.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// // A x = b  where A = [[1,2],[3,4]], b = [5, 11]  →  x = [1, 2]
    /// let a = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]])?;
    /// let b = Vector::<2>::try_new([5.0, 11.0])?;
    /// let x = a.solve_exact(b)?;
    /// assert_eq!(x.as_array()[0], BigRational::from_integer(1.into()));
    /// assert_eq!(x.as_array()[1], BigRational::from_integer(2.into()));
    /// assert_eq!(x.try_to_f64()?.into_array(), [1.0, 2.0]);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// When the solution needs rounding, reuse the same exact result.
    ///
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let a = Matrix::try_from_rows([[3.0]])?;
    /// let b = Vector::try_new([1.0])?;
    /// let x = a.solve_exact(b)?;
    /// core::assert_matches!(
    ///     x.try_to_f64(),
    ///     Err(LaError::Unrepresentable {
    ///         index: Some(0),
    ///         reason: UnrepresentableReason::RequiresRounding,
    ///         ..
    ///     })
    /// );
    /// assert_eq!(x.to_rounded_f64()?.into_array(), [1.0 / 3.0]);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::Singular`] if the matrix is exactly singular.
    #[inline]
    pub fn solve_exact(&self, b: Vector<D>) -> Result<RationalVector<D>, LaError> {
        solve_exact_finite(self, &b).map(RationalVector::from_canonical_array)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::test_support::{assert_unrepresentable, f64_to_big_rational, hilbert};
    use crate::{
        DEFAULT_SINGULAR_TOL, ExactF64Conversion, SingularityReason, UnrepresentableReason,
    };
    use core::assert_matches;
    use pastey::paste;

    // -----------------------------------------------------------------------
    // solve_exact: macro-generated per-dimension tests (D=2..5)
    // -----------------------------------------------------------------------

    /// Take exactly D entries from the signed, mixed-scale fixture.
    fn arbitrary_rhs<const D: usize>() -> Vector<D> {
        let values = [1.0, -2.5, 3.0, 0.25, -4.0];
        Vector::new(
            *values
                .first_chunk::<D>()
                .expect("fixture covers D through 5"),
        )
    }

    macro_rules! gen_solve_exact_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<solve_exact_identity_paths_ $d d>]() {
                    let a = Matrix::<$d>::identity();
                    let b = arbitrary_rhs::<$d>();
                    let exact = a.solve_exact(b).unwrap();
                    let strict_f64 = exact.try_to_f64().unwrap().into_array();

                    for i in 0..$d {
                        assert_eq!(exact.as_array()[i], f64_to_big_rational(b.as_array()[i]));
                        assert_eq!(strict_f64[i].to_bits(), b.as_array()[i].to_bits());
                    }
                }

                #[test]
                fn [<solve_exact_singular_ $d d>]() {
                    // Zero matrix is singular.
                    let a = Matrix::<$d>::zero();
                    let b = arbitrary_rhs::<$d>();
                    assert_matches!(
                        a.solve_exact(b),
                        Err(LaError::Singular {
                            pivot_col: 0,
                            reason: SingularityReason::Exact,
                            ..
                        })
                    );
                }
            }
        };
    }

    gen_solve_exact_tests!(2);
    gen_solve_exact_tests!(3);
    gen_solve_exact_tests!(4);
    gen_solve_exact_tests!(5);

    /// Manufacture integer systems with fractional solutions, zero components,
    /// signed row scales, and large common factors. Column denominators cancel
    /// analytically in A*x, independently of the elimination implementation.
    fn check_integer_solve_canonical_components<const D: usize>() {
        let denominators = [2, 3, 5, 7, 11, 13, 17, 19];
        let numerators: [BigInt; D] = from_fn(|col| {
            let value = BigInt::from(col);
            if col.is_multiple_of(2) { value } else { -value }
        });
        let expected: [BigRational; D] =
            from_fn(|col| BigRational::new(numerators[col].clone(), denominators[col].into()));
        for bits in [0, 137] {
            let row_scales: [BigInt; D] = from_fn(|row| {
                let magnitude = if bits == 0 {
                    BigInt::from(1)
                } else {
                    (BigInt::from(1) << (bits + 17 * row)) + 1
                };
                if row.is_multiple_of(2) {
                    -magnitude
                } else {
                    magnitude
                }
            });
            // D*I + ones is nonsingular for D>0; row scaling and column
            // scaling by nonzero integers preserve invertibility.
            let coefficients: [[BigInt; D]; D] =
                from_fn(|row| from_fn(|col| BigInt::from(if row == col { D + 1 } else { 1 })));
            let mut rows: [[BigInt; D]; D] = from_fn(|row| {
                from_fn(|col| &row_scales[row] * &coefficients[row][col] * denominators[col])
            });
            let mut rhs: [BigInt; D] = from_fn(|row| {
                &row_scales[row]
                    * coefficients[row]
                        .iter()
                        .zip(&numerators)
                        .map(|(a, n)| a * n)
                        .sum::<BigInt>()
            });
            for _ in 0..D.max(1) {
                let actual = solve_big_int(rows.clone(), rhs.clone()).unwrap();
                for (actual, expected) in actual.iter().zip(&expected) {
                    assert_eq!(actual.numer(), expected.numer());
                    assert_eq!(actual.denom(), expected.denom());
                }
                rows.rotate_left(usize::from(D > 0));
                rhs.rotate_left(usize::from(D > 0));
            }
        }
    }

    macro_rules! gen_integer_solve_canonical_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<integer_solve_canonical_components_ $d d>]() {
                    check_integer_solve_canonical_components::<$d>();
                }
            }
        };
    }

    gen_integer_solve_canonical_tests!(0);
    gen_integer_solve_canonical_tests!(1);
    gen_integer_solve_canonical_tests!(2);
    gen_integer_solve_canonical_tests!(3);
    gen_integer_solve_canonical_tests!(4);
    gen_integer_solve_canonical_tests!(5);
    gen_integer_solve_canonical_tests!(6);
    gen_integer_solve_canonical_tests!(7);
    gen_integer_solve_canonical_tests!(8);

    /// A = D I + J is strictly diagonally dominant. The small integer products
    /// and sums are exact in binary64 for the target vectors below.
    fn integer_system<const D: usize>(target: [f64; D]) -> (Matrix<D>, Vector<D>) {
        let diagonal = f64::from(u32::try_from(D).unwrap()) + 1.0;
        let rows = from_fn(|r| from_fn(|c| if r == c { diagonal } else { 1.0 }));
        let rhs = rows.map(|row| {
            row.into_iter()
                .zip(target)
                .fold(0.0, |sum, (a, x)| a.mul_add(x, sum))
        });
        (Matrix::try_from_rows(rows).unwrap(), Vector::new(rhs))
    }

    /// Compare a representable exact solution with [`Lu::solve`](crate::Lu::solve).
    macro_rules! gen_exact_solution_agrees_with_lu {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<exact_solution_agrees_with_lu_ $d d>]() {
                    let target = from_fn::<_, $d, _>(|i| [1.0, -2.0, 3.0, -4.0, 5.0][i]);
                    let (a, b) = integer_system(target);
                    let exact = a.solve_exact(b).unwrap().try_to_f64().unwrap().into_array();
                    let lu_sol = a.lu(DEFAULT_SINGULAR_TOL).unwrap()
                        .solve(b).unwrap().into_array();
                    for i in 0..$d {
                        assert_eq!(exact[i].to_bits(), target[i].to_bits());
                        let eps = lu_sol[i].abs().mul_add(1e-12, 1e-12);
                        assert!((exact[i] - lu_sol[i]).abs() <= eps);
                    }
                }
            }
        };
    }

    gen_exact_solution_agrees_with_lu!(2);
    gen_exact_solution_agrees_with_lu!(3);
    gen_exact_solution_agrees_with_lu!(4);
    gen_exact_solution_agrees_with_lu!(5);

    /// Solve A x = A x₀ and compare the exact rational components with x₀.
    macro_rules! gen_solve_exact_roundtrip_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<solve_exact_roundtrip_ $d d>]() {
                    let target = from_fn::<_, $d, _>(|i| f64::from(u32::try_from(i + 1).unwrap()));
                    let (a, b) = integer_system(target);
                    let x = a.solve_exact(b).unwrap();
                    assert_eq!(x.as_array(), &target.map(f64_to_big_rational));
                }
            }
        };
    }

    gen_solve_exact_roundtrip_tests!(2);
    gen_solve_exact_roundtrip_tests!(3);
    gen_solve_exact_roundtrip_tests!(4);
    gen_solve_exact_roundtrip_tests!(5);

    // -----------------------------------------------------------------------
    // solve_exact: dimension-specific tests
    // -----------------------------------------------------------------------

    #[test]
    fn solve_exact_d0_returns_empty() {
        let a = Matrix::<0>::zero();
        let b = Vector::<0>::zero();
        let x = a.solve_exact(b).unwrap();
        assert_eq!(x.as_array().as_slice(), []);
    }

    #[test]
    fn solve_exact_known_2x2() {
        // [[1,2],[3,4]] x = [5, 11] → x = [1, 2]
        let a = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]]).unwrap();
        let b = Vector::<2>::new([5.0, 11.0]);
        let x = a.solve_exact(b).unwrap();
        assert_eq!(x.as_array()[0], BigRational::from_integer(BigInt::from(1)));
        assert_eq!(x.as_array()[1], BigRational::from_integer(BigInt::from(2)));
    }

    #[test]
    fn solve_exact_pivoting_needed() {
        // First column has zero on diagonal → pivot swap required.
        let a = Matrix::<3>::try_from_rows([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
            .unwrap();
        let b = Vector::<3>::new([2.0, 3.0, 4.0]);
        let x = a.solve_exact(b).unwrap();
        // x = [3, 2, 4]
        assert_eq!(x.as_array()[0], f64_to_big_rational(3.0));
        assert_eq!(x.as_array()[1], f64_to_big_rational(2.0));
        assert_eq!(x.as_array()[2], f64_to_big_rational(4.0));
    }

    #[test]
    fn solve_exact_fractional_result() {
        // [[2, 1], [1, 3]] x = [1, 1] → x = [2/5, 1/5]
        let a = Matrix::<2>::try_from_rows([[2.0, 1.0], [1.0, 3.0]]).unwrap();
        let b = Vector::<2>::new([1.0, 1.0]);
        let x = a.solve_exact(b).unwrap();
        assert_eq!(
            x.as_array()[0],
            BigRational::new(BigInt::from(2), BigInt::from(5))
        );
        assert_eq!(
            x.as_array()[1],
            BigRational::new(BigInt::from(1), BigInt::from(5))
        );
    }

    #[test]
    fn solve_exact_singular_duplicate_rows() {
        let a = Matrix::<3>::try_from_rows([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [1.0, 2.0, 3.0]])
            .unwrap();
        let b = Vector::<3>::new([1.0, 2.0, 3.0]);
        assert_matches!(
            a.solve_exact(b),
            Err(LaError::Singular {
                reason: SingularityReason::Exact,
                ..
            })
        );
    }

    #[test]
    fn solve_exact_5x5_permutation() {
        // Permutation matrix (swap rows 0↔1): P x = b → x = P^T b.
        let a = Matrix::<5>::try_from_rows([
            [0.0, 1.0, 0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 1.0],
        ])
        .unwrap();
        let b = Vector::<5>::new([10.0, 20.0, 30.0, 40.0, 50.0]);
        let x = a.solve_exact(b).unwrap();
        assert_eq!(x.as_array()[0], f64_to_big_rational(20.0));
        assert_eq!(x.as_array()[1], f64_to_big_rational(10.0));
        assert_eq!(x.as_array()[2], f64_to_big_rational(30.0));
        assert_eq!(x.as_array()[3], f64_to_big_rational(40.0));
        assert_eq!(x.as_array()[4], f64_to_big_rational(50.0));
    }

    /// Entries near `f64::MAX / 2` are finite but their product would
    /// overflow to ±∞ in pure f64 arithmetic.  The `BigInt` augmented-system
    /// path computes the correct solution without any overflow.  The D×D
    /// case uses a diagonal matrix with `big` on every diagonal and a RHS
    /// of `[big, …, big, 0]`, giving the known solution `[1, …, 1, 0]`.
    macro_rules! gen_solve_exact_large_finite_entries_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<solve_exact_large_finite_entries_ $d d>]() {
                    let big = f64::MAX / 2.0;
                    assert!(big.is_finite());
                    // D×D diagonal matrix with `big` on the diagonal.
                    let mut rows = [[0.0f64; $d]; $d];
                    for i in 0..$d {
                        rows[i][i] = big;
                    }
                    let a = Matrix::<$d>::try_from_rows(rows).unwrap();
                    // RHS = [big, …, big, 0] → x = [1, …, 1, 0].
                    let mut b_arr = [big; $d];
                    b_arr[$d - 1] = 0.0;
                    let b = Vector::<$d>::new(b_arr);
                    let x = a.solve_exact(b).unwrap();
                    for i in 0..($d - 1) {
                        assert_eq!(x.as_array()[i], BigRational::from_integer(BigInt::from(1)));
                    }
                    assert_eq!(x.as_array()[$d - 1], BigRational::from_integer(BigInt::from(0)));
                }
            }
        };
    }

    gen_solve_exact_large_finite_entries_tests!(2);
    gen_solve_exact_large_finite_entries_tests!(3);
    gen_solve_exact_large_finite_entries_tests!(4);
    gen_solve_exact_large_finite_entries_tests!(5);

    /// Matrix and RHS entries span many orders of magnitude (from
    /// `f64::MIN_POSITIVE` up through `1e100`). This exercises each
    /// collection's independently derived minimum exponent: even the largest
    /// within-collection shift remains a representable `BigInt`. The D×D case
    /// alternates `huge`/`tiny` along the diagonal with a matching RHS, giving
    /// `x = [1, …, 1]`.
    macro_rules! gen_solve_exact_mixed_magnitude_entries_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<solve_exact_mixed_magnitude_entries_ $d d>]() {
                    let tiny = f64::MIN_POSITIVE; // 2^-1022, smallest normal
                    let huge = 1.0e100_f64;
                    // Alternate huge/tiny along the diagonal.
                    let mut rows = [[0.0f64; $d]; $d];
                    let mut b_arr = [0.0f64; $d];
                    for i in 0..$d {
                        let val = if i % 2 == 0 { huge } else { tiny };
                        rows[i][i] = val;
                        b_arr[i] = val;
                    }
                    let a = Matrix::<$d>::try_from_rows(rows).unwrap();
                    let b = Vector::<$d>::new(b_arr);
                    let x = a.solve_exact(b).unwrap();
                    for i in 0..$d {
                        assert_eq!(x.as_array()[i], BigRational::from_integer(BigInt::from(1)));
                    }
                }
            }
        };
    }

    gen_solve_exact_mixed_magnitude_entries_tests!(2);
    gen_solve_exact_mixed_magnitude_entries_tests!(3);
    gen_solve_exact_mixed_magnitude_entries_tests!(4);
    gen_solve_exact_mixed_magnitude_entries_tests!(5);

    #[test]
    fn solve_exact_wide_pivots_require_exact_rank_and_residual() {
        let high = 2.0_f64.powi(500);
        let prime = f64::from(i32::MAX);
        let solve = |a: f64, b: f64, rhs: f64| {
            Matrix::try_from_rows([[a, b, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -5.0]])
                .unwrap()
                .solve_exact(Vector::new([rhs, -0.0, 1.0]))
        };
        // A small non-dyadic solution, a lost modular pivot, and an
        // alias of 1 modulo the prime that fails the exact residual.
        for (a, b, rhs, first) in [
            (3.0 * high, 1.0, high, BigRational::new(1.into(), 3.into())),
            (prime * high, 1.0, prime * high, BigRational::ONE),
            (1.0, high, prime + 1.0, f64_to_big_rational(prime + 1.0)),
        ] {
            let actual = solve(a, b, rhs).unwrap().into_array();
            let expected = [
                first,
                BigRational::ZERO,
                BigRational::new((-1).into(), 5.into()),
            ];
            assert_eq!(
                actual.map(BigRational::into_raw),
                expected.map(BigRational::into_raw)
            );
        }
        let singular =
            Matrix::try_from_rows([[high, 1.0, 0.0], [high, 1.0, 0.0], [0.0, 0.0, 1.0]]).unwrap();
        assert_eq!(
            singular.solve_exact(Vector::zero()),
            Err(LaError::singular_exact(1))
        );
    }

    #[test]
    fn solve_exact_restores_independent_matrix_and_rhs_scales() {
        let large = 2.0_f64.powi(500);
        let tiny = 2.0_f64.powi(-1000);

        let large_matrix = Matrix::<2>::try_from_rows([[large, 0.0], [0.0, large]]).unwrap();
        let tiny_rhs = Vector::<2>::new([tiny, -2.0 * tiny]);
        let small_solution = large_matrix.solve_exact(tiny_rhs).unwrap();
        assert_eq!(
            small_solution.as_array()[0],
            BigRational::new(BigInt::from(1_u8), BigInt::from(1_u8) << 1500_u32)
        );
        assert_eq!(
            small_solution.as_array()[1],
            BigRational::new(BigInt::from(-1_i8), BigInt::from(1_u8) << 1499_u32)
        );

        let tiny_matrix = Matrix::<1>::try_from_rows([[tiny]]).unwrap();
        let large_rhs = Vector::<1>::new([large]);
        let large_solution = tiny_matrix.solve_exact(large_rhs).unwrap();
        assert_eq!(
            large_solution.as_array()[0],
            BigRational::from_integer(BigInt::from(1_u8) << 1500_u32)
        );
    }

    /// Subnormal RHS entries must survive the decomposition and
    /// back-substitution paths unchanged.  The D×D case uses the identity
    /// matrix and RHS `[1·tiny, 2·tiny, …, D·tiny]`; each entry remains a
    /// valid subnormal f64 (integer multiples of `2^-1074` fit in the
    /// 52-bit subnormal mantissa for the small integers used here).
    macro_rules! gen_solve_exact_subnormal_rhs_tests {
        ($d:literal) => {
            paste! {
                #[test]
                #[expect(
                    clippy::cast_precision_loss,
                    reason = "indices are at most five and exactly representable as f64"
                )]
                fn [<solve_exact_subnormal_rhs_ $d d>]() {
                    let tiny = 5e-324_f64; // smallest positive subnormal
                    assert!(tiny.is_subnormal());
                    let a = Matrix::<$d>::identity();
                    // b[i] = (i+1) · tiny — each entry remains a valid subnormal.
                    let mut b_arr = [0.0f64; $d];
                    for i in 0..$d {
                        b_arr[i] = (i + 1) as f64 * tiny;
                        assert!(b_arr[i].is_subnormal());
                    }
                    let b = Vector::<$d>::new(b_arr);
                    let x = a.solve_exact(b).unwrap();
                    for i in 0..$d {
                        assert_eq!(x.as_array()[i], f64_to_big_rational((i + 1) as f64 * tiny));
                    }
                }
            }
        };
    }

    gen_solve_exact_subnormal_rhs_tests!(2);
    gen_solve_exact_subnormal_rhs_tests!(3);
    gen_solve_exact_subnormal_rhs_tests!(4);
    gen_solve_exact_subnormal_rhs_tests!(5);

    /// Pivoting path with a zero top-left entry forces a row swap in the
    /// `BigInt` forward-elimination loop and propagates it to the RHS.
    /// Combined with a fractional solution, this exercises the
    /// common-denominator back-substitution after integer forward elimination.
    ///
    /// The 2×2 block `[[0, 1], [2, 1]]` with rhs `[3, 4]` (→ `x = [1/2, 3]`)
    /// is embedded into the top-left of a D×D identity matrix.  Remaining
    /// rows contribute pass-through equalities `x[i] = b[i]`, so the same
    /// fractional solution appears at indices 0 and 1 regardless of D.
    macro_rules! gen_solve_exact_pivot_swap_fractional_tests {
        ($d:literal) => {
            paste! {
                #[test]
                #[expect(
                    clippy::cast_precision_loss,
                    reason = "indices and test offsets are small integers exactly representable as f64"
                )]
                fn [<solve_exact_pivot_swap_with_fractional_result_ $d d>]() {
                    // Top-left 2×2: A = [[0, 1], [2, 1]].  After swap:
                    // [[2, 1], [0, 1]], rhs = [4, 3] → x[1] = 3, x[0] = 1/2.
                    let mut rows = [[0.0f64; $d]; $d];
                    rows[0][1] = 1.0;
                    rows[1][0] = 2.0;
                    rows[1][1] = 1.0;
                    // Identity padding for the remaining rows.
                    for (i, row) in rows.iter_mut().enumerate().skip(2) {
                        row[i] = 1.0;
                    }
                    let a = Matrix::<$d>::try_from_rows(rows).unwrap();
                    // b = [3, 4, 12, 13, …]; padded entries are arbitrary
                    // finite integers so the identity block gives x[i] = b[i].
                    let mut b_arr = [0.0f64; $d];
                    b_arr[0] = 3.0;
                    b_arr[1] = 4.0;
                    for (i, value) in b_arr.iter_mut().enumerate().skip(2) {
                        *value = (i + 10) as f64;
                    }
                    let b = Vector::<$d>::new(b_arr);
                    let x = a.solve_exact(b).unwrap();
                    assert_eq!(x.as_array()[0], BigRational::new(BigInt::from(1), BigInt::from(2)));
                    assert_eq!(x.as_array()[1], BigRational::from_integer(BigInt::from(3)));
                    for (i, value) in x.as_array().iter().enumerate().skip(2) {
                        assert_eq!(value, &f64_to_big_rational((i + 10) as f64));
                    }
                }
            }
        };
    }

    gen_solve_exact_pivot_swap_fractional_tests!(2);
    gen_solve_exact_pivot_swap_fractional_tests!(3);
    gen_solve_exact_pivot_swap_fractional_tests!(4);
    gen_solve_exact_pivot_swap_fractional_tests!(5);

    /// Mid-elimination pivot swap: the 3×3 block
    /// `[[1, 2, 3], [0, 0, 4], [0, 5, 6]]` has a non-zero pivot at k=0 but
    /// a zero pivot at k=1, so the swap happens *during* forward
    /// elimination rather than at the start.  With rhs `[6, 7, 8]` the
    /// exact solution is `[7/4, -1/2, 7/4]`.  For D > 3 the block is
    /// embedded into the top-left of a D×D identity matrix so the same
    /// fractional solution appears in `x[0..3]` and `x[i] = b[i]` for
    /// `i >= 3`.
    macro_rules! gen_solve_exact_mid_pivot_swap_tests {
        ($d:literal) => {
            paste! {
                #[test]
                #[expect(
                    clippy::cast_precision_loss,
                    reason = "indices and test offsets are small integers exactly representable as f64"
                )]
                fn [<solve_exact_mid_pivot_swap_ $d d>]() {
                    let mut rows = [[0.0f64; $d]; $d];
                    rows[0][0] = 1.0; rows[0][1] = 2.0; rows[0][2] = 3.0;
                    // rows[1][0..2] are zero; rows[1][2] = 4.
                    rows[1][2] = 4.0;
                    rows[2][1] = 5.0; rows[2][2] = 6.0;
                    // Identity padding for the remaining rows.
                    for (i, row) in rows.iter_mut().enumerate().skip(3) {
                        row[i] = 1.0;
                    }
                    let a = Matrix::<$d>::try_from_rows(rows).unwrap();
                    let mut b_arr = [0.0f64; $d];
                    b_arr[0] = 6.0;
                    b_arr[1] = 7.0;
                    b_arr[2] = 8.0;
                    for (i, value) in b_arr.iter_mut().enumerate().skip(3) {
                        *value = (i + 10) as f64;
                    }
                    let b = Vector::<$d>::new(b_arr);
                    let x = a.solve_exact(b).unwrap();
                    // x[0..3] = [7/4, -1/2, 7/4].
                    assert_eq!(x.as_array()[0], BigRational::new(BigInt::from(7), BigInt::from(4)));
                    assert_eq!(x.as_array()[1], BigRational::new(BigInt::from(-1), BigInt::from(2)));
                    assert_eq!(x.as_array()[2], BigRational::new(BigInt::from(7), BigInt::from(4)));
                    for (i, value) in x.as_array().iter().enumerate().skip(3) {
                        assert_eq!(value, &f64_to_big_rational((i + 10) as f64));
                    }
                }
            }
        };
    }

    gen_solve_exact_mid_pivot_swap_tests!(3);
    gen_solve_exact_mid_pivot_swap_tests!(4);
    gen_solve_exact_mid_pivot_swap_tests!(5);

    /// Rank-deficient singular: the last column is identically zero and the
    /// leading `(D-1)×(D-1)` block is full rank, so every intermediate
    /// pivot is non-zero and the singularity surfaces only at the final
    /// column.  The matrix is identity in the top-left `(D-1)×(D-1)` with
    /// a row of ones as the last row (and an all-zero last column), so the
    /// rank is exactly `D-1`.  `solve_exact` must return
    /// exact singularity at `pivot_col = D - 1`.
    macro_rules! gen_solve_exact_singular_rank_deficient_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<solve_exact_singular_rank_deficient_ $d d>]() {
                    let mut rows = [[0.0f64; $d]; $d];
                    for i in 0..($d - 1) {
                        rows[i][i] = 1.0;
                        rows[$d - 1][i] = 1.0;
                    }
                    // Last column is left all-zero → rank exactly D-1.
                    let a = Matrix::<$d>::try_from_rows(rows).unwrap();
                    let b = Vector::<$d>::new([1.0; $d]);
                    assert_matches!(
                        a.solve_exact(b),
                        Err(LaError::Singular {
                            pivot_col,
                            reason: SingularityReason::Exact,
                            ..
                        }) if pivot_col == $d - 1
                    );
                }
            }
        };
    }

    gen_solve_exact_singular_rank_deficient_tests!(2);
    gen_solve_exact_singular_rank_deficient_tests!(3);
    gen_solve_exact_singular_rank_deficient_tests!(4);
    gen_solve_exact_singular_rank_deficient_tests!(5);

    /// Zero RHS with a non-singular matrix.  Every Bareiss update reads
    /// `rhs[k]` and `rhs[i]`, both initialised to zero; every update
    /// produces zero; back-substitution therefore yields `x = 0`
    /// regardless of the matrix entries.  This exercises the
    /// common-denominator back-substitution against an all-zero `rhs`.
    macro_rules! gen_solve_exact_zero_rhs_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<solve_exact_zero_rhs_ $d d>]() {
                    // A = D*I + J (diagonally dominant, invertible).
                    let mut rows = [[1.0f64; $d]; $d];
                    for i in 0..$d {
                        rows[i][i] = f64::from($d) + 1.0;
                    }
                    let a = Matrix::<$d>::try_from_rows(rows).unwrap();
                    let b = Vector::<$d>::zero();
                    let x = a.solve_exact(b).unwrap();
                    for xi in x.as_array() {
                        assert_eq!(*xi, BigRational::from_integer(BigInt::from(0)));
                    }
                }
            }
        };
    }

    gen_solve_exact_zero_rhs_tests!(2);
    gen_solve_exact_zero_rhs_tests!(3);
    gen_solve_exact_zero_rhs_tests!(4);
    gen_solve_exact_zero_rhs_tests!(5);

    // -----------------------------------------------------------------------
    // Adversarial-input coverage mirroring `benches/exact.rs`
    // -----------------------------------------------------------------------
    //
    // These tests pin the behaviour of the extreme-input benchmark groups
    // (`exact_near_singular_3x3`, `exact_large_entries_3x3`,
    // `exact_hilbert_{4x4,5x5}`) so a regression would be caught even
    // when benchmarks are not running.

    /// Multiply `A · x` entirely in `BigRational`, using `f64_to_big_rational`
    /// to lift each matrix entry.  Used by residual assertions for inputs
    /// whose exact solution has no closed form we can easily type out.
    fn big_rational_matvec<const D: usize>(
        a: &Matrix<D>,
        x: &[BigRational; D],
    ) -> [BigRational; D] {
        from_fn(|i| {
            let mut sum = BigRational::from_integer(BigInt::from(0));
            for (aij, xj) in a.as_rows()[i].iter().zip(x.iter()) {
                sum += f64_to_big_rational(*aij) * xj;
            }
            sum
        })
    }

    /// Near-singular 3×3 solve (matches the `exact_near_singular_3x3`
    /// bench).  With `A = [[1+2^-50, 2, 3], [4, 5, 6], [7, 8, 9]]` and
    /// `x0 = [1, 1, 1]`, `A · x0 = [6 + 2^-50, 15, 24]`; every component is
    /// exactly representable in `f64` (`6` has ulp `2^-50` at its exponent).
    /// `solve_exact` must recover `x0` exactly — the fractional denominator
    /// introduced by `det(A) = -3 × 2^-50` cancels cleanly against the
    /// augmented RHS.
    #[test]
    fn solve_exact_near_singular_3x3_integer_x0() {
        let perturbation = f64::from_bits(0x3CD0_0000_0000_0000); // 2^-50
        let a = Matrix::<3>::try_from_rows([
            [1.0 + perturbation, 2.0, 3.0],
            [4.0, 5.0, 6.0],
            [7.0, 8.0, 9.0],
        ])
        .unwrap();
        let b = Vector::<3>::new([6.0 + perturbation, 15.0, 24.0]);
        let x = a.solve_exact(b).unwrap();
        let one = BigRational::from_integer(BigInt::from(1));
        assert_eq!(x.as_array()[0], one);
        assert_eq!(x.as_array()[1], one);
        assert_eq!(x.as_array()[2], one);
    }

    /// Large-entry 3×3 solve (matches the `exact_large_entries_3x3`
    /// bench).  `A = big · I + (1 - I)` with `big = f64::MAX / 2` and
    /// `b = [big, 1, 1] = A · [1, 0, 0]`.  The `BigInt` augmented system
    /// sees entries of ~1023 bits on the diagonal and unit entries
    /// elsewhere; Bareiss elimination still produces the exact integer
    /// solution `[1, 0, 0]`.
    #[test]
    fn solve_exact_large_entries_3x3_unit_vector() {
        let big = f64::MAX / 2.0;
        assert!(big.is_finite());
        let a = Matrix::<3>::try_from_rows([[big, 1.0, 1.0], [1.0, big, 1.0], [1.0, 1.0, big]])
            .unwrap();
        let b = Vector::<3>::new([big, 1.0, 1.0]);
        let x = a.solve_exact(b).unwrap();
        let zero = BigRational::from_integer(BigInt::from(0));
        let one = BigRational::from_integer(BigInt::from(1));
        assert_eq!(x.as_array()[0], one);
        assert_eq!(x.as_array()[1], zero);
        assert_eq!(x.as_array()[2], zero);
    }

    /// `solve_exact` on a Hilbert matrix must produce a solution whose
    /// residual `A · x - b` is *exactly* zero in `BigRational` arithmetic.
    /// Hilbert entries (`1/3`, `1/5`, `1/6`, `1/7`, …) are non-terminating
    /// in binary, so this is a stronger test than the
    /// `gen_solve_exact_roundtrip_tests` construction (which requires the
    /// RHS to be representable as an exact `f64` product).
    macro_rules! gen_solve_exact_hilbert_residual_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<solve_exact_hilbert_residual_ $d d>]() {
                    let h = hilbert::<$d>();
                    // Use a non-trivial RHS with both positive and negative
                    // entries to avoid accidental structural cancellation.
                    let mut b_arr = [0.0f64; $d];
                    for i in 0usize..$d {
                        let sign = if i.is_multiple_of(2) { 1.0 } else { -1.0 };
                        b_arr[i] = sign * f64::from(u32::try_from(i + 1).unwrap());
                    }
                    let b = Vector::<$d>::new(b_arr);
                    let x = h.solve_exact(b).unwrap();
                    let ax = big_rational_matvec(&h, x.as_array());
                    for i in 0..$d {
                        assert_eq!(ax[i], f64_to_big_rational(b_arr[i]));
                    }
                }
            }
        };
    }

    gen_solve_exact_hilbert_residual_tests!(2);
    gen_solve_exact_hilbert_residual_tests!(3);
    gen_solve_exact_hilbert_residual_tests!(4);
    gen_solve_exact_hilbert_residual_tests!(5);

    // -----------------------------------------------------------------------
    // Strict and rounded conversion of exact solutions
    // -----------------------------------------------------------------------

    #[test]
    fn exact_solution_known_2x2() {
        let a = Matrix::<2>::try_from_rows([[1.0, 2.0], [3.0, 4.0]]).unwrap();
        let b = Vector::<2>::new([5.0, 11.0]);
        let solution = a.solve_exact(b).unwrap();
        assert_eq!(solution.try_to_f64().unwrap().into_array(), [1.0, 2.0]);
    }

    #[test]
    fn exact_solution_overflow_rejects_both_conversions() {
        let big = f64::MAX / 2.0;
        let a = Matrix::<2>::try_from_rows([[1.0 / big, 0.0], [0.0, 1.0 / big]]).unwrap();
        let b = Vector::<2>::new([big, big]);
        let solution = a.solve_exact(b).unwrap();
        for result in [solution.try_to_f64(), solution.to_rounded_f64()] {
            assert_unrepresentable(&result, Some(0), UnrepresentableReason::NotFinite);
        }
    }

    #[test]
    fn exact_solution_huge_non_dyadic_component_returns_not_finite() {
        let a = Matrix::<1>::try_from_rows([[3.0 * f64::MIN_POSITIVE]]).unwrap();
        let b = Vector::<1>::new([f64::MAX]);
        let solution = a.solve_exact(b).unwrap();
        for result in [solution.try_to_f64(), solution.to_rounded_f64()] {
            assert_unrepresentable(&result, Some(0), UnrepresentableReason::NotFinite);
        }
    }

    #[test]
    fn exact_solution_underflow_requires_rounding_to_zero() {
        let tiny = f64::from_bits(1);
        let a = Matrix::<1>::try_from_rows([[2.0]]).unwrap();
        let b = Vector::<1>::new([tiny]);
        let solution = a.solve_exact(b).unwrap();
        assert_unrepresentable(
            &solution.try_to_f64(),
            Some(0),
            UnrepresentableReason::RequiresRounding,
        );
        assert_eq!(
            solution.to_rounded_f64().unwrap().as_array()[0].to_bits(),
            0
        );
    }

    #[test]
    fn exact_solution_accepts_smallest_subnormal_result() {
        let tiny = f64::from_bits(1);
        let a = Matrix::<1>::identity();
        let b = Vector::<1>::new([tiny]);
        let solution = a.solve_exact(b).unwrap();
        assert_eq!(
            solution.try_to_f64().unwrap().as_array()[0].to_bits(),
            tiny.to_bits()
        );
    }

    // -----------------------------------------------------------------------
    // exact solve boundary tests
    // -----------------------------------------------------------------------

    #[test]
    fn bareiss_solve_d1() {
        let a = Matrix::<1>::try_from_rows([[2.0]]).unwrap();
        let b = Vector::<1>::new([6.0]);
        let x = a.solve_exact(b).unwrap();
        assert_eq!(x.as_array()[0], f64_to_big_rational(3.0));
    }

    #[test]
    fn bareiss_solve_singular_column_all_zero() {
        let a = Matrix::<3>::try_from_rows([[1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
            .unwrap();
        let b = Vector::<3>::new([1.0, 2.0, 3.0]);
        assert_matches!(
            a.solve_exact(b),
            Err(LaError::Singular {
                pivot_col: 1,
                reason: SingularityReason::Exact,
                ..
            })
        );
    }
}
