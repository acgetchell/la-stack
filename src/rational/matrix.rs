#![forbid(unsafe_code)]

//! Exact matrix construction, row scaling, determinants and triangular substitution.

use super::RationalVector;
use super::fraction::{ratio_with_windows, reduced_fraction, try_canonicalize_rational, word_lcm};
use super::gcd::integer_gcd;
use crate::exact::{det_big_int, solve_big_int};
use crate::{DeterminantSign, LaError, NonFiniteLocation};
use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, ToPrimitive, Zero};
use std::array::from_fn;
use std::borrow::Cow;
use std::mem::take;

/// Exact rational square matrix with compile-time dimension `D`.
///
/// Requires the `exact` Cargo feature.
///
/// Construction validates that every denominator is non-zero and canonicalizes
/// every entry to lowest terms with a positive denominator. The private storage
/// then carries those invariants, so determinant and solve methods do not repeat
/// input validation. Use this type when converting to [`crate::Matrix`] would
/// lose information before solving the system.
///
/// # Examples
/// Use [`Self::solve`] with an exact coefficient of one third.
///
/// ```
/// use la_stack::prelude::*;
///
/// # fn main() -> Result<(), LaError> {
/// let third = BigRational::new(1.into(), 3.into());
/// let a = RationalMatrix::try_from_rows([[third]])?;
/// let b = RationalVector::try_new([BigRational::from_integer(1.into())])?;
/// let x = a.solve(&b)?;
/// assert_eq!(x.get(0), Some(&BigRational::from_integer(3.into())));
/// # Ok(())
/// # }
/// ```
///
/// # Construction
///
/// Direct field construction is intentionally unavailable:
///
/// ```compile_fail
/// use la_stack::{BigRational, RationalMatrix};
///
/// let _ = RationalMatrix::<1> {
///     rows: [[BigRational::from_integer(1.into())]],
/// };
/// ```
#[derive(Clone, Debug, Eq, PartialEq)]
#[must_use]
pub struct RationalMatrix<const D: usize> {
    rows: [[BigRational; D]; D],
}

/// Source row for each nonzero pivot, paired with the substitution direction
/// established by the first (upper) or last (lower) nonzero in every row.
enum TriangularOrder<const D: usize> {
    Upper([usize; D]),
    Lower([usize; D]),
}

impl<const D: usize> RationalMatrix<D> {
    /// Try to create an exact matrix from row-major rational storage.
    ///
    /// Raw, non-reduced [`BigRational::new_raw`] values and negative
    /// denominators are accepted, interpreted as their mathematical quotient,
    /// and stored canonically. A raw zero denominator is not a rational value
    /// and is rejected at this construction boundary.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let matrix = RationalMatrix::<2>::try_from_rows([
    ///     [
    ///         BigRational::new(1.into(), 3.into()),
    ///         BigRational::from_integer(2.into()),
    ///     ],
    ///     [
    ///         BigRational::from_integer(1.into()),
    ///         BigRational::new(5.into(), 2.into()),
    ///     ],
    /// ])?;
    /// assert_eq!(
    ///     matrix.det(),
    ///     BigRational::new((-7).into(), 6.into())
    /// );
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::NonFinite`] at the first matrix cell whose raw
    /// rational denominator is zero.
    pub fn try_from_rows(mut rows: [[BigRational; D]; D]) -> Result<Self, LaError> {
        for (row, entries) in rows.iter_mut().enumerate() {
            for (col, value) in entries.iter_mut().enumerate() {
                *value = try_canonicalize_rational(
                    take(value),
                    NonFiniteLocation::MatrixCell { row, col },
                )?;
            }
        }
        Ok(Self { rows })
    }

    /// Try to create an exact matrix by evaluating a function at every cell.
    ///
    /// The function is evaluated once per cell in row-major order.
    /// All cells are generated before validation and canonicalization, as
    /// in [`try_from_rows`](Self::try_from_rows).
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let diagonal = RationalMatrix::<3>::try_from_fn(|row, col| {
    ///     BigRational::from_integer(u8::from(row == col).into())
    /// })?;
    /// assert_eq!(diagonal.det_sign(), DeterminantSign::Positive);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::NonFinite`] at the first generated cell whose raw
    /// rational denominator is zero.
    pub fn try_from_fn(
        mut make_entry: impl FnMut(usize, usize) -> BigRational,
    ) -> Result<Self, LaError> {
        let rows = from_fn(|row| from_fn(|col| make_entry(row, col)));
        Self::try_from_rows(rows)
    }

    /// Return the all-zero exact matrix.
    #[inline]
    pub const fn zero() -> Self {
        Self {
            rows: const { [RationalVector::<D>::ZERO_ENTRIES; D] },
        }
    }

    /// Borrow the row-major exact storage.
    #[must_use]
    pub const fn as_rows(&self) -> &[[BigRational; D]; D] {
        &self.rows
    }

    /// Consume the matrix and return its row-major exact storage.
    #[must_use]
    pub fn into_rows(self) -> [[BigRational; D]; D] {
        self.rows
    }

    /// Borrow one entry, returning `None` for an out-of-bounds index.
    ///
    /// A live entry prevents mutation through [`Self::set`]. Use
    /// `matrix.get(row, col).cloned()` to keep an independent copy of one entry.
    ///
    /// # Examples
    /// ```compile_fail,E0502
    /// use la_stack::{BigRational, RationalMatrix};
    ///
    /// let mut matrix = RationalMatrix::<1>::zero();
    /// let entry = matrix.get(0, 0);
    /// assert!(matrix.set(0, 0, BigRational::ONE).is_ok());
    /// assert_eq!(entry, Some(&BigRational::ZERO));
    /// ```
    #[must_use]
    pub fn get(&self, row: usize, col: usize) -> Option<&BigRational> {
        self.rows.get(row)?.get(col)
    }

    /// Replace one entry and reduce it to lowest terms with a positive denominator.
    ///
    /// As with [`try_from_rows`](Self::try_from_rows), non-reduced values and
    /// negative denominators are accepted and canonicalized. Rejected indices
    /// or denominators leave the matrix unchanged.
    ///
    /// # Examples
    /// ```
    /// use core::assert_matches;
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let mut matrix = RationalMatrix::<2>::zero();
    /// matrix.set(0, 1, BigRational::new_raw((-2).into(), (-4).into()))?;
    /// let half = BigRational::new(1.into(), 2.into());
    /// assert_eq!(matrix.get(0, 1), Some(&half));
    ///
    /// let before = matrix.clone();
    /// assert_matches!(
    ///     matrix.set(0, 1, BigRational::new_raw(1.into(), 0.into())),
    ///     Err(LaError::NonFinite {
    ///         location: NonFiniteLocation::MatrixCell { row: 0, col: 1, .. },
    ///         origin: NonFiniteOrigin::Input,
    ///         ..
    ///     })
    /// );
    /// assert_eq!(matrix, before);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::IndexOutOfBounds`] when `(row, col)` lies outside the
    /// matrix, or [`LaError::NonFinite`] when `value` has a raw zero
    /// denominator.
    #[inline]
    pub fn set(&mut self, row: usize, col: usize, value: BigRational) -> Result<(), LaError> {
        if row >= D || col >= D {
            return Err(LaError::index_out_of_bounds(row, col, D));
        }
        self.rows[row][col] =
            try_canonicalize_rational(value, NonFiniteLocation::MatrixCell { row, col })?;
        Ok(())
    }

    /// Return the exact [`DeterminantSign`] of the rational matrix.
    ///
    /// Multiplying each row by a positive common denominator preserves the
    /// sign, so the integer determinant suffices. For D = 0, the empty product
    /// is one and the sign is [`DeterminantSign::Positive`].
    /// Use [`Self::det`] when you also need the rational value.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let mut matrix = RationalMatrix::<2>::zero();
    /// assert_eq!(matrix.det_sign(), DeterminantSign::Zero);
    /// matrix.set(0, 1, BigRational::new(1.into(), 3.into()))?;
    /// matrix.set(1, 0, BigRational::new(1.into(), 2.into()))?;
    /// // The exact determinant is -1/6, so its sign is negative.
    /// assert_eq!(matrix.det_sign(), DeterminantSign::Negative);
    /// # Ok(())
    /// # }
    /// ```
    pub fn det_sign(&self) -> DeterminantSign {
        let (integer_rows, _) = self.integer_rows();
        DeterminantSign::from_integer_sign(det_big_int(integer_rows).sign())
    }

    /// Return the exact determinant.
    ///
    /// Denominators are cleared independently per row. If row `i` uses
    /// positive scale `sᵢ`, the integer determinant is divided by `∏ᵢ sᵢ`.
    /// For D=0, this returns the empty-product determinant `1`.
    /// Use [`det_sign`](Self::det_sign) when only the sign is needed, or
    /// [`ExactF64Conversion`](crate::ExactF64Conversion) to convert this result
    /// under an explicit strict or rounded binary64 contract.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let mut matrix = RationalMatrix::<2>::zero();
    /// matrix.set(0, 0, BigRational::new(1.into(), 3.into()))?;
    /// matrix.set(1, 1, BigRational::from_integer(2.into()))?;
    /// let determinant = matrix.det();
    /// assert_eq!(determinant, BigRational::new(2.into(), 3.into()));
    /// // Conversion rounds only after the exact determinant has been computed.
    /// assert_eq!(determinant.to_rounded_f64()?, 2.0 / 3.0);
    /// # Ok(())
    /// # }
    /// ```
    #[must_use]
    pub fn det(&self) -> BigRational {
        let (integer_rows, row_scales) = self.integer_rows();
        let determinant_denominator = row_scales.iter().product();
        reduced_fraction(det_big_int(integer_rows), determinant_denominator)
    }

    /// Solve `A x = b` exactly.
    ///
    /// Upper/lower triangular systems, including row permutations, use direct
    /// exact substitution after `O(D²)` structure recognition. General systems
    /// scale each augmented row `[A[row, :], rhs[row]]` to integers, cancelling
    /// shared factors when possible. Two equations use Cramer's rule.
    /// For larger systems with wide coefficients, a modular solve can
    /// recover a small solution. Acceptance requires both full rank modulo the
    /// prime and a zero residual in [`BigInt`] arithmetic. Otherwise the solver
    /// uses fraction-free Bareiss elimination and integer back-substitution
    /// over a shared denominator. No binary64 conversion is performed.
    /// For D=0, the empty matrix and vector have the unique empty solution.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let zero = BigRational::from_integer(0.into());
    /// let one = BigRational::from_integer(1.into());
    /// let matrix = RationalMatrix::<2>::try_from_rows([
    ///     [BigRational::new(1.into(), 2.into()), zero.clone()],
    ///     [zero, BigRational::new(1.into(), 3.into())],
    /// ])?;
    /// let rhs = RationalVector::try_new([one.clone(), one])?;
    ///
    /// let solution = matrix.solve(&rhs)?.try_to_f64()?.into_array();
    /// assert_eq!(solution, [2.0, 3.0]);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::Singular`] with [`crate::SingularityReason::Exact`]
    /// when no nonzero pivot remains in a column during exact elimination.
    pub fn solve(&self, rhs: &RationalVector<D>) -> Result<RationalVector<D>, LaError> {
        if let Some(order) = self.triangular_order() {
            return Ok(self.solve_triangular(rhs, &order));
        }
        self.solve_general(rhs)
    }

    /// Keep the integer workspace separate from triangular substitution.
    fn solve_general(&self, rhs: &RationalVector<D>) -> Result<RationalVector<D>, LaError> {
        let mut integer_rhs = [const { BigInt::ZERO }; D];
        let integer_rows = from_fn(|i| {
            let row = &self.rows[i];
            let value = &rhs.as_array()[i];
            if let Some((entries, b)) = compact_row(row, value) {
                integer_rhs[i] = b;
                return entries;
            }
            // A much wider RHS denominator can already contain most of
            // the row's factors. Otherwise combine repeated entries first.
            let rhs_bits = value.denom().bits();
            let scale = if row
                .iter()
                .all(|v| rhs_bits.saturating_sub(v.denom().bits()) >= 64)
            {
                row.iter().fold(value.denom().clone(), |acc, v| {
                    least_common_multiple(acc, v.denom())
                })
            } else {
                common_denominator(row.iter().chain(core::iter::once(value)))
            };
            integer_rhs[i] = integer_at_scale(value, &scale);
            from_fn(|j| integer_at_scale(&row[j], &scale))
        });
        solve_big_int(integer_rows, integer_rhs).map(RationalVector::from_canonical_array)
    }

    /// A distinct first (upper) or last (lower) non-zero column in every row
    /// proves a row permutation to a triangular matrix with non-zero diagonal.
    ///
    /// D distinct indices in 0..D cover every column; no matrix copy is needed.
    /// Dense inputs reject at the second repeated edge column.
    fn triangular_order(&self) -> Option<TriangularOrder<D>> {
        self.order_by_pivot(|row| row.iter().position(|entry| !entry.is_zero()))
            .map(TriangularOrder::Upper)
            .or_else(|| {
                self.order_by_pivot(|row| row.iter().rposition(|entry| !entry.is_zero()))
                    .map(TriangularOrder::Lower)
            })
    }

    fn order_by_pivot(
        &self,
        pivot: impl Fn(&[BigRational; D]) -> Option<usize>,
    ) -> Option<[usize; D]> {
        let mut order = [0; D];
        let mut occupied = [false; D];
        for (row, entries) in self.rows.iter().enumerate() {
            let column = pivot(entries)?;
            if occupied[column] {
                return None;
            }
            occupied[column] = true;
            order[column] = row;
        }
        Some(order)
    }

    /// Substitute only after every pivot has been proven non-zero.
    ///
    /// Accumulate each residual as an integer numerator and positive denominator,
    /// using cross products instead of reducing every multiply and subtraction.
    /// Reduce once after dividing by the proven non-zero pivot; stored solution
    /// components are always canonical.
    fn solve_triangular(
        &self,
        rhs: &RationalVector<D>,
        order: &TriangularOrder<D>,
    ) -> RationalVector<D> {
        let mut solution = RationalVector::<D>::ZERO_ENTRIES;
        for step in 0..D {
            let (row, column, known) = match order {
                TriangularOrder::Upper(rows) => {
                    let column = D - 1 - step;
                    (rows[column], column, column + 1..D)
                }
                TriangularOrder::Lower(rows) => (rows[step], step, 0..step),
            };
            // A row with no contributing terms can divide the borrowed
            // right-hand side by the pivot without copying either component.
            let mut numerator = Cow::Borrowed(rhs.as_array()[row].numer());
            let mut denominator = Cow::Borrowed(rhs.as_array()[row].denom());
            for (coefficient, component) in
                self.rows[row][known.clone()].iter().zip(&solution[known])
            {
                if coefficient.is_zero() || component.is_zero() {
                    continue;
                }
                let product_numerator = coefficient.numer() * component.numer();
                let product_denominator = coefficient.denom() * component.denom();
                if *denominator == product_denominator {
                    *numerator.to_mut() -= product_numerator;
                } else if let (Some(q), Some(d)) =
                    (denominator.to_u64(), product_denominator.to_u64())
                    && q.is_multiple_of(d)
                {
                    // The residual already has a suitable denominator.
                    *numerator.to_mut() -= product_numerator * (q / d);
                } else {
                    numerator = Cow::Owned(
                        numerator.as_ref() * &product_denominator
                            - product_numerator * denominator.as_ref(),
                    );
                    denominator = Cow::Owned(denominator.as_ref() * product_denominator);
                }
            }
            let pivot = &self.rows[row][column];
            solution[column] = reduced_fraction(
                numerator.as_ref() * pivot.denom(),
                denominator.as_ref() * pivot.numer(),
            );
        }
        RationalVector::from_canonical_array(solution)
    }

    /// Clear matrix denominators with one positive common denominator per row.
    fn integer_rows(&self) -> ([[BigInt; D]; D], [BigInt; D]) {
        let row_scales: [BigInt; D] = from_fn(|row| common_denominator(self.rows[row].iter()));
        let integer_rows =
            from_fn(|row| from_fn(|col| integer_at_scale(&self.rows[row][col], &row_scales[row])));
        (integer_rows, row_scales)
    }
}

/// Divide an augmented row by the magnitude of a nonzero coefficient
/// before clearing denominators. Only use this representation when the
/// ratios and their common denominator are verified to fit in words.
fn compact_row<const D: usize>(
    row: &[BigRational; D],
    rhs: &BigRational,
) -> Option<([BigInt; D], BigInt)> {
    let base = row.iter().find(|v| !v.is_zero())?;
    if base.numer().bits().max(base.denom().bits()) <= u64::from(u64::BITS) {
        return None;
    }
    let component_ratio = |a: &BigInt, b: &BigInt, try_short| {
        if a.magnitude() == b.magnitude() {
            Some((1, 1))
        } else if a.bits().abs_diff(b.bits()) >= u64::from(u64::BITS) {
            None
        } else {
            ratio_with_windows(a, b, try_short)
        }
    };
    let mut scale = 1_u64;
    let mut ratio = |value: &BigRational, try_short| {
        if value.is_zero() {
            return Some((0, 1));
        }
        let (a, b) = component_ratio(value.numer(), base.numer(), try_short)?;
        let (c, d) = component_ratio(base.denom(), value.denom(), try_short)?;
        let numerator = a.checked_mul(c)?;
        let denominator = b.checked_mul(d)?;
        scale = word_lcm(scale, denominator)?;
        Some((numerator, denominator))
    };
    // Only speculate on smaller ratios after the RHS passes the full check.
    let right = ratio(rhs, false)?;
    let mut ratios = [(0, 1); D];
    for (entry, value) in ratios.iter_mut().zip(row) {
        *entry = ratio(value, true)?;
    }
    let integer = |value: &BigRational, (n, q): (u64, u64)| {
        let magnitude = u128::from(n) * u128::from(scale / q);
        BigInt::from_biguint(value.numer().sign(), magnitude.into())
    };
    Some((
        from_fn(|j| integer(&row[j], ratios[j])),
        integer(rhs, right),
    ))
}

/// Promote the running LCM only when a denominator or product exceeds a word.
fn common_denominator<'a>(mut values: impl Iterator<Item = &'a BigRational>) -> BigInt {
    let mut scale = 1_u64;
    while let Some(value) = values.next() {
        if let Some(next) = value.denom().to_u64().and_then(|d| word_lcm(scale, d)) {
            scale = next;
        } else {
            let wide = least_common_multiple(scale.into(), value.denom());
            return values.fold(wide, |acc, v| least_common_multiple(acc, v.denom()));
        }
    }
    scale.into()
}

/// Convert a canonical rational to an integer using a positive divisible scale.
///
/// Matrix and vector construction already prove that the denominator is positive.
fn integer_at_scale(value: &BigRational, scale: &BigInt) -> BigInt {
    // An equal scale leaves the numerator unchanged, even for wide inputs.
    if value.denom() == scale {
        return value.numer().clone();
    }
    if value.is_integer() {
        return value.numer() * scale;
    }
    // When the scale fits in one word, its positive divisor does too.
    // Multiply the arbitrary-precision numerator by the exact quotient.
    if let Some(scale) = scale.to_u64()
        && let Some(divisor) = value.denom().to_u64().and_then(core::num::NonZeroU64::new)
    {
        return value.numer() * (scale / divisor);
    }
    value.numer() * (scale / value.denom())
}

/// Return the positive least common multiple of two positive integers.
///
/// The positive scale clears both denominators without changing the sign
/// of the determinant. Divide out any common factor before multiplying.
fn least_common_multiple(lhs: BigInt, rhs: &BigInt) -> BigInt {
    // Integer entries and repeated denominators leave the current scale unchanged.
    if rhs.is_one() || lhs == *rhs {
        return lhs;
    }
    // The first non-integer entry establishes the scale without a GCD.
    if lhs.is_one() {
        return rhs.clone();
    }
    // The LCM of two u64 values fits in u128 even when they are coprime.
    // Use the primitive implementation to avoid allocating BigInt workspace.
    if let (Some(a), Some(b)) = (lhs.to_u64(), rhs.to_u64()) {
        return BigInt::from(u128::from(a).lcm(&u128::from(b)));
    }
    let common = integer_gcd(&lhs, rhs);
    if common.is_one() {
        lhs * rhs
    } else if common == *rhs {
        lhs
    } else if common == lhs {
        rhs.clone()
    } else if lhs.bits() <= rhs.bits() {
        (lhs / common) * rhs
    } else {
        lhs * (rhs / common)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rational::fraction::ratio;
    use crate::{NonFiniteOrigin, SingularityReason};
    use pastey::paste;

    #[test]
    fn compact_augmented_row_uses_one_positive_scale() {
        let factor = BigRational::new((BigInt::ONE << 257_u32) + 1, (BigInt::ONE << 511_u32) - 1);
        let row = [BigRational::ZERO, -&factor, &factor * ratio(5, 6)];
        let rhs = -&factor * ratio(3, 10);
        assert_eq!(
            compact_row(&row, &rhs),
            Some(([0, -30, 25].map(BigInt::from), (-9).into()))
        );
        assert_eq!(compact_row(&row, &(&rhs + ratio(1, 9))), None);
        assert_eq!(compact_row(&[BigRational::ZERO], &rhs), None);
    }

    #[test]
    fn compact_row_rejects_a_late_scale_overflow() {
        let factor = BigRational::from_integer(BigInt::ONE << 512_u32);
        let row = [
            factor.clone(),
            &factor / BigInt::from(1_i64 << 33),
            &factor / BigInt::from((1_i64 << 33) - 1),
        ];
        assert_eq!(compact_row(&row, &BigRational::ZERO), None);
    }

    #[test]
    fn const_zero_constructors_store_canonical_entries() {
        const MATRIX: RationalMatrix<2> = RationalMatrix::zero();
        const VECTOR: RationalVector<2> = RationalVector::zero();
        for entry in MATRIX.as_rows().iter().flatten().chain(VECTOR.as_array()) {
            assert_eq!(entry.numer(), &BigInt::ZERO);
            assert_eq!(entry.denom(), &BigInt::ONE);
        }
    }

    #[test]
    fn row_scale_crosses_primitive_widths_without_truncation() {
        // These three consecutive integers are pairwise coprime because
        // the outer two are odd. The first LCM needs 128 bits, the next 192.
        let a = BigInt::from(u64::MAX);
        let b = &a - 1_u8;
        let c = &a - 2_u8;
        let row = [&a, &b, &c].map(|d| BigRational::new(BigInt::ONE, d.clone()));
        assert_eq!(common_denominator(row.iter()), &a * &b * &c);
        let ab = least_common_multiple(a.clone(), &b);
        assert_eq!(ab, a * b);
        let abc = least_common_multiple(ab.clone(), &c);
        assert_eq!(abc, &ab * &c);
        assert_eq!(least_common_multiple(c, &ab), abc);
    }

    #[test]
    fn wide_row_scales_remove_common_factors_in_either_order() {
        for bits in [255_u32, 4096, 8192] {
            let common = (BigInt::ONE << bits) + 1_u8;
            let left = &common * 3_u8;
            let right = &common * 17_u8;
            let expected = &common * 51_u8;
            assert_eq!(least_common_multiple(left.clone(), &right), expected);
            assert_eq!(least_common_multiple(right, &left), expected);
            assert_eq!(least_common_multiple(common, &left), left);
        }
    }

    #[test]
    fn row_clearing_scales_a_wide_numerator_without_narrowing() {
        let numerator = -(BigInt::ONE << 192_u32);
        let ratio = BigRational::new(numerator.clone(), 3.into());
        for factor in [
            BigInt::ONE,
            BigInt::from(u64::MAX / 3),
            BigInt::ONE << 65_u32,
        ] {
            let scale = &factor * ratio.denom();
            assert_eq!(integer_at_scale(&ratio, &scale), &numerator * factor);
        }
    }

    #[test]
    fn exact_input_preserves_non_binary64_coefficients() {
        let matrix = RationalMatrix::<2>::try_from_rows([
            [ratio(1, 3), ratio(1, 10)],
            [ratio(2, 7), ratio(3, 11)],
        ])
        .unwrap();

        assert_eq!(matrix.det(), ratio(24, 385));
        assert_eq!(matrix.det_sign(), DeterminantSign::Positive);
    }

    #[test]
    fn determinant_handles_pivoting_and_singularity() {
        let pivoting = RationalMatrix::<3>::try_from_rows([
            [ratio(0, 1), ratio(1, 2), ratio(0, 1)],
            [ratio(2, 3), ratio(0, 1), ratio(0, 1)],
            [ratio(0, 1), ratio(0, 1), ratio(3, 5)],
        ])
        .unwrap();
        assert_eq!(pivoting.det(), ratio(-1, 5));
        assert_eq!(pivoting.det_sign(), DeterminantSign::Negative);

        let singular = RationalMatrix::<3>::try_from_rows([
            [ratio(1, 2), ratio(1, 3), ratio(1, 5)],
            [ratio(1, 1), ratio(2, 3), ratio(2, 5)],
            [ratio(0, 1), ratio(1, 1), ratio(1, 1)],
        ])
        .unwrap();
        assert_eq!(singular.det(), ratio(0, 1));
        assert_eq!(singular.det_sign(), DeterminantSign::Zero);
    }

    #[test]
    fn row_clearing_accepts_raw_signs_factors_and_dyadic_exponents() {
        let matrix = RationalMatrix::<2>::try_from_rows([
            [
                BigRational::new_raw(BigInt::from(6), BigInt::from(-8)),
                BigRational::new_raw(BigInt::from(3), BigInt::from(1_u8) << 80_u32),
            ],
            [
                BigRational::new_raw(BigInt::from(-10), BigInt::from(-20)),
                BigRational::new_raw(BigInt::from(14), BigInt::from(21)),
            ],
        ])
        .unwrap();

        let expected =
            ratio(-1, 2) - BigRational::new(BigInt::from(3), BigInt::from(1_u8) << 81_u32);
        assert_eq!(matrix.det(), expected);
        assert_eq!(matrix.det_sign(), DeterminantSign::Negative);
        assert_eq!(matrix.as_rows()[0][0], ratio(-3, 4));
        assert_eq!(matrix.as_rows()[1][0], ratio(1, 2));
        assert_eq!(matrix.as_rows()[1][1], ratio(2, 3));
        assert_eq!(
            matrix.into_rows()[0][1],
            BigRational::new(BigInt::from(3), BigInt::from(1_u8) << 80_u32)
        );
    }

    #[test]
    fn unit_factors_still_require_a_positive_denominator() {
        for (n, d, expected) in [
            (1, 3, ratio(1, 3)),
            (-1, 3, ratio(-1, 3)),
            (1, -3, ratio(-1, 3)),
            (-1, -3, ratio(1, 3)),
            (3, -1, ratio(-3, 1)),
            (3, 1, ratio(3, 1)),
        ] {
            let raw = BigRational::new_raw(n.into(), d.into());
            let [value] = RationalVector::try_new([raw]).unwrap().into_array();
            assert_eq!(value.into_raw(), expected.into_raw());
        }
    }

    #[test]
    fn construction_and_set_store_equal_quotients_identically() {
        let huge_factor = BigInt::from(1_u8) << 256_u32;
        let raw = RationalMatrix::<2>::try_from_rows([
            [
                BigRational::new_raw(huge_factor.clone(), &huge_factor * 2_u8),
                BigRational::new_raw(BigInt::from(0), -&huge_factor),
            ],
            [ratio(0, 1), ratio(1, 1)],
        ])
        .unwrap();
        let canonical = RationalMatrix::<2>::try_from_rows([
            [ratio(1, 2), ratio(0, 1)],
            [ratio(0, 1), ratio(1, 1)],
        ])
        .unwrap();

        assert_eq!(raw, canonical);
        assert_eq!(raw.as_rows()[0][1].denom(), &BigInt::from(1));

        let mut updated = RationalMatrix::<2>::zero();
        updated
            .set(
                0,
                0,
                BigRational::new_raw(&huge_factor * 3_u8, -&huge_factor * 6_u8),
            )
            .unwrap();
        assert_eq!(updated.get(0, 0), Some(&ratio(-1, 2)));
    }

    #[test]
    fn exact_solve_scales_matrix_and_rhs_together() {
        let matrix = RationalMatrix::<3>::try_from_rows([
            [ratio(0, 1), ratio(1, 3), ratio(1, 5)],
            [ratio(2, 7), ratio(1, 11), ratio(0, 1)],
            [ratio(1, 13), ratio(0, 1), ratio(3, 2)],
        ])
        .unwrap();
        let expected = [ratio(2, 3), ratio(-4, 5), ratio(7, 9)];
        let rhs = RationalVector::try_from_fn(|row| {
            matrix.as_rows()[row]
                .iter()
                .zip(expected.iter())
                .map(|(coefficient, solution)| coefficient * solution)
                .sum()
        })
        .unwrap();

        assert_eq!(matrix.solve(&rhs).unwrap().into_array(), expected);
    }

    #[test]
    fn exact_solve_accepts_signed_unreduced_matrix_and_rhs_values() {
        let matrix = RationalMatrix::<2>::try_from_rows([
            [
                BigRational::new_raw(BigInt::from(10), BigInt::from(20)),
                BigRational::new_raw(BigInt::from(-5), BigInt::from(-15)),
            ],
            [
                BigRational::new_raw(BigInt::from(-6), BigInt::from(-15)),
                BigRational::new_raw(BigInt::from(9), BigInt::from(21)),
            ],
        ])
        .unwrap();
        let rhs = RationalVector::try_new([
            BigRational::new_raw(BigInt::from(0), BigInt::from(-99)),
            BigRational::new_raw(BigInt::from(34), BigInt::from(-70)),
        ])
        .unwrap();

        let solution = matrix.solve(&rhs).unwrap();
        assert_eq!(solution.as_array(), &[ratio(2, 1), ratio(-3, 1)]);
        assert_eq!(
            &matrix.as_rows()[0][0] * &solution.as_array()[0]
                + &matrix.as_rows()[0][1] * &solution.as_array()[1],
            rhs.as_array()[0]
        );
        assert_eq!(
            &matrix.as_rows()[1][0] * &solution.as_array()[0]
                + &matrix.as_rows()[1][1] * &solution.as_array()[1],
            rhs.as_array()[1]
        );
    }

    #[test]
    fn singular_solve_preserves_exact_pivot_metadata() {
        let matrix = RationalMatrix::<2>::try_from_rows([
            [ratio(1, 2), ratio(1, 3)],
            [ratio(1, 1), ratio(2, 3)],
        ])
        .unwrap();
        let rhs = RationalVector::<2>::zero();

        assert!(matches!(
            matrix.solve(&rhs),
            Err(LaError::Singular {
                pivot_col: 1,
                reason: SingularityReason::Exact,
                ..
            })
        ));
    }

    #[test]
    fn triangular_residual_reuses_a_multiple_of_the_product_denominator() {
        // The first residual is -1/12 - 1/6 = -3/12 before dividing by 2.
        let matrix = RationalMatrix::try_from_rows([
            [ratio(2, 1), ratio(1, 3)],
            [BigRational::ZERO, ratio(-5, 1)],
        ])
        .unwrap();
        let rhs = RationalVector::try_new([ratio(-1, 12), ratio(-5, 2)]).unwrap();
        assert_eq!(
            matrix
                .solve(&rhs)
                .unwrap()
                .into_array()
                .map(BigRational::into_raw),
            [((-1).into(), 8.into()), (1.into(), 2.into())]
        );
    }

    #[test]
    fn triangular_order_uses_the_matching_edge_and_rejects_repeated_pivots() {
        let matrix = |rows: [[i64; 3]; 3]| {
            RationalMatrix::try_from_rows(rows.map(|row| row.map(|v| ratio(v, 1)))).unwrap()
        };
        let upper = matrix([[0, 0, 2], [1, 3, 0], [0, 4, 5]]);
        let lower = matrix([[1, 3, 0], [0, 4, 5], [2, 0, 0]]);
        let dense = matrix([[1, 1, 1], [1, 2, 1], [1, 1, 2]]);
        assert!(matches!(
            upper.triangular_order(),
            Some(TriangularOrder::Upper([1, 2, 0]))
        ));
        assert!(matches!(
            lower.triangular_order(),
            Some(TriangularOrder::Lower([2, 0, 1]))
        ));
        assert!(dense.triangular_order().is_none());
    }

    #[test]
    fn generated_quotients_reject_the_first_invalid_location_after_generation() {
        let mut visited = Vec::new();
        let matrix = RationalMatrix::<2>::try_from_fn(|row, col| {
            visited.push((row, col));
            if row == 0 && col == 0 {
                BigRational::new_raw(2.into(), (-4).into())
            } else {
                BigRational::new_raw(0.into(), 0.into())
            }
        });
        assert_eq!(visited, [(0, 0), (0, 1), (1, 0), (1, 1)]);
        assert_eq!(matrix, Err(LaError::non_finite_input_matrix(0, 1)));

        let mut indices = Vec::new();
        let vector = RationalVector::<3>::try_from_fn(|index| {
            indices.push(index);
            if index == 0 {
                BigRational::ONE
            } else {
                BigRational::new_raw(0.into(), 0.into())
            }
        });
        assert_eq!(indices, [0, 1, 2]);
        assert_eq!(vector, Err(LaError::non_finite_input_vector(1)));
    }

    #[test]
    fn constructors_reject_raw_zero_denominators_with_locations() {
        let matrix_error = RationalMatrix::<1>::try_from_rows([[BigRational::new_raw(
            BigInt::from(1),
            BigInt::from(0),
        )]])
        .unwrap_err();
        assert!(matches!(
            matrix_error,
            LaError::NonFinite {
                location: NonFiniteLocation::MatrixCell { row: 0, col: 0, .. },
                origin: NonFiniteOrigin::Input,
                ..
            }
        ));

        let vector_error =
            RationalVector::<1>::try_new([BigRational::new_raw(BigInt::from(1), BigInt::from(0))])
                .unwrap_err();
        assert!(matches!(
            vector_error,
            LaError::NonFinite {
                location: NonFiniteLocation::VectorEntry { index: 0, .. },
                origin: NonFiniteOrigin::Input,
                ..
            }
        ));
    }

    macro_rules! gen_rejected_set_is_failure_atomic_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<rejected_set_is_failure_atomic_ $d d>]() {
                    let mut matrix = RationalMatrix::<$d>::try_from_fn(|row, col| {
                        BigRational::from_integer(BigInt::from(row * $d + col + 1))
                    })
                    .unwrap();
                    let original = matrix.clone();

                    let vector = RationalVector::try_new(matrix.as_rows()[0].clone()).unwrap();
                    assert_eq!(vector.get(1), Some(&ratio(2, 1)));
                    assert_eq!(vector.get($d), None);
                    assert_eq!(matrix.get(0, 1), vector.get(1));
                    for (row, col) in [($d, 0), (0, $d)] {
                        assert_eq!(matrix.get(row, col), None);
                        assert_eq!(
                            matrix.set(row, col, ratio(1, 2)),
                            Err(LaError::IndexOutOfBounds { row, col, dim: $d }),
                        );
                        assert_eq!(matrix, original);
                    }

                    let zero_denominator =
                        BigRational::new_raw(BigInt::from(1), BigInt::from(0));
                    assert!(matches!(
                        matrix.set(0, 1, zero_denominator),
                        Err(LaError::NonFinite {
                            location: NonFiniteLocation::MatrixCell { row: 0, col: 1, .. },
                            origin: NonFiniteOrigin::Input,
                            ..
                        })
                    ));
                    assert_eq!(matrix, original);
                }
            }
        };
    }

    gen_rejected_set_is_failure_atomic_tests!(2);
    gen_rejected_set_is_failure_atomic_tests!(3);
    gen_rejected_set_is_failure_atomic_tests!(4);
    gen_rejected_set_is_failure_atomic_tests!(5);

    #[test]
    fn zero_dimension_uses_empty_determinant_and_unique_solve() {
        let matrix = RationalMatrix::<0>::zero();
        assert_eq!(matrix.det(), ratio(1, 1));
        assert_eq!(matrix.det_sign(), DeterminantSign::Positive);
        assert_eq!(
            matrix.solve(&RationalVector::zero()).unwrap().into_array(),
            []
        );
    }

    macro_rules! gen_pivoting_tests {
        ($d:literal) => {
            paste! {
                #[test]
                fn [<pivoting_determinant_and_solve_ $d d>]() {
                    let matrix = RationalMatrix::<$d>::try_from_fn(|row, col| {
                        let is_permutation_entry = (row == 0 && col == 1)
                            || (row == 1 && col == 0)
                            || (row >= 2 && row == col);
                        BigRational::from_integer(BigInt::from(u8::from(is_permutation_entry)))
                    })
                    .unwrap();
                    let expected = from_fn(|index| {
                        BigRational::new(BigInt::from(1), BigInt::from(index + 2))
                    });
                    let rhs = RationalVector::try_from_fn(|row| {
                        matrix.as_rows()[row]
                            .iter()
                            .zip(expected.iter())
                            .map(|(coefficient, component)| coefficient * component)
                            .sum()
                    })
                    .unwrap();

                    assert_eq!(matrix.det_sign(), DeterminantSign::Negative);
                    assert_eq!(matrix.det(), ratio(-1, 1));
                    assert_eq!(matrix.solve(&rhs).unwrap().into_array(), expected);
                }
            }
        };
    }

    gen_pivoting_tests!(2);
    gen_pivoting_tests!(3);
    gen_pivoting_tests!(4);
    gen_pivoting_tests!(5);
    gen_pivoting_tests!(6);
    gen_pivoting_tests!(7);
    gen_pivoting_tests!(8);
}
