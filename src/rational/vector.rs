#![forbid(unsafe_code)]

//! Exact vectors and dot products over canonical and raw rational inputs.

use super::fraction::{
    add_reduced, reduced_fraction, scaled_width, try_canonicalize_rational, word_lcm, word_ratio,
};
use crate::{LaError, NonFiniteLocation, NonFiniteOrigin, Operand};
use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{ToPrimitive, Zero};
use std::array::from_fn;
use std::borrow::Cow;
use std::mem::take;

/// Exact rational vector with compile-time dimension `D`.
///
/// Requires the `exact` Cargo feature.
///
/// Construction validates that every denominator is non-zero and canonicalizes
/// every entry to lowest terms with a positive denominator. Solutions returned
/// by [`crate::RationalMatrix::solve`] and [`crate::Matrix::solve_exact`] also use this
/// type, making any later conversion to [`Vector`](crate::Vector) explicit through
/// [`ExactF64Conversion`](crate::ExactF64Conversion).
/// Use [`try_to_f64`](crate::ExactF64Conversion::try_to_f64) when every component
/// must remain exact, or [`to_rounded_f64`](crate::ExactF64Conversion::to_rounded_f64)
/// to opt into round-to-nearest, ties-to-even. Both conversions reject results
/// that cannot be rounded to finite binary64 values.
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
///
/// # fn main() -> Result<(), LaError> {
/// let x = RationalVector::try_new([BigRational::new(1.into(), 3.into())])?;
/// assert!(x.try_to_f64().is_err_and(|err| err.requires_rounding()));
/// assert_eq!(x.to_rounded_f64()?.into_array(), [1.0 / 3.0]);
/// # Ok(())
/// # }
/// ```
///
/// Raw entries must pass through [`Self::try_new`] or [`Self::try_from_fn`].
///
/// ```compile_fail,E0451
/// use la_stack::{BigRational, RationalVector};
///
/// let invalid = BigRational::new_raw(1.into(), 0.into());
/// let _ = RationalVector::<1> { data: [invalid] };
/// ```
#[derive(Clone, Debug, Eq, PartialEq)]
#[must_use]
pub struct RationalVector<const D: usize> {
    data: [BigRational; D],
}

impl<const D: usize> RationalVector<D> {
    /// Precompute the full array for vectors, matrix rows and triangular solves.
    pub(super) const ZERO_ENTRIES: [BigRational; D] = [BigRational::ZERO; D];

    /// Wrap values produced by `BigRational` arithmetic, which preserves the
    /// canonical representation established at public input boundaries.
    pub(crate) const fn from_canonical_array(data: [BigRational; D]) -> Self {
        Self { data }
    }

    /// Try to create an exact vector from rational storage.
    ///
    /// Raw, non-reduced values and negative denominators are accepted and
    /// stored canonically. A raw zero denominator is rejected.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let rhs = RationalVector::<2>::try_new([
    ///     BigRational::new(1.into(), 2.into()),
    ///     BigRational::from_integer(3.into()),
    /// ])?;
    /// assert_eq!(rhs.try_to_f64()?.into_array(), [0.5, 3.0]);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::NonFinite`] at the first vector entry whose raw
    /// rational denominator is zero.
    pub fn try_new(mut data: [BigRational; D]) -> Result<Self, LaError> {
        for (index, value) in data.iter_mut().enumerate() {
            *value =
                try_canonicalize_rational(take(value), NonFiniteLocation::VectorEntry { index })?;
        }
        Ok(Self { data })
    }

    /// Try to create an exact vector by evaluating a function at every index.
    ///
    /// The function is evaluated once per entry in increasing index order.
    /// All entries are generated before validation and canonicalization, as
    /// in [`try_new`](Self::try_new).
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let numerators = [1, 2, 3];
    /// let rhs = RationalVector::<3>::try_from_fn(|index| {
    ///     BigRational::new(numerators[index].into(), 2.into())
    /// })?;
    /// assert_eq!(rhs.try_to_f64()?.into_array(), [0.5, 1.0, 1.5]);
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns [`LaError::NonFinite`] at the first generated entry whose raw
    /// rational denominator is zero.
    pub fn try_from_fn(make_entry: impl FnMut(usize) -> BigRational) -> Result<Self, LaError> {
        Self::try_new(from_fn(make_entry))
    }

    /// Return the all-zero exact vector.
    #[inline]
    pub const fn zero() -> Self {
        Self {
            data: Self::ZERO_ENTRIES,
        }
    }

    /// Borrow the exact backing array.
    #[must_use]
    pub const fn as_array(&self) -> &[BigRational; D] {
        &self.data
    }

    /// Return the exact dot product `Σ self[i] × rhs[i]`.
    ///
    /// Requires the `exact` feature. Both operands are borrowed, with equal
    /// dimensions guaranteed by the type. No operand vector is cloned and no
    /// binary64 intermediate is used. Arbitrary-precision multiplication and
    /// addition allocate as needed; the result is in lowest terms with a positive
    /// denominator. `D = 0` returns canonical zero. There is no dimension cap.
    /// For runtime-length operands, use the checked [`rational_dot`] adapter.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    /// # fn main() -> Result<(), LaError> {
    /// let left = RationalVector::try_new([
    ///     BigRational::new(1.into(), 3.into()),
    ///     BigRational::new((-2).into(), 5.into()),
    /// ])?;
    /// let right = RationalVector::try_new([
    ///     BigRational::from_integer(6.into()),
    ///     BigRational::from_integer(5.into()),
    /// ])?;
    /// assert_eq!(left.dot(&right), BigRational::from_integer(0.into()));
    /// # Ok(())
    /// # }
    /// ```
    #[must_use]
    pub fn dot(&self, rhs: &Self) -> BigRational {
        sum_of_products(&self.data, &rhs.data)
    }

    /// Consume the vector and return its exact backing array.
    #[must_use]
    pub fn into_array(self) -> [BigRational; D] {
        self.data
    }

    /// Borrow one entry, returning `None` for an out-of-bounds index.
    #[must_use]
    pub fn get(&self, index: usize) -> Option<&BigRational> {
        self.data.get(index)
    }
}

/// Compute an exact dot product of borrowed, runtime-length rational slices.
///
/// This `exact`-feature adapter has no length limit, including LP objective
/// vectors longer than the square-matrix dispatch limit. It checks lengths
/// before inspecting coefficients, then validates all left denominators followed
/// by all right denominators. Raw unreduced and negative-denominator values are
/// accepted as mathematical quotients. The sum can factor out constant
/// denominators or clear shared factors across a group of terms. Remaining
/// products are reduced individually before accumulation.
/// The result is in lowest terms with a positive denominator.
/// Two empty slices return canonical zero.
///
/// No input vector or operand is cloned, and no binary64 intermediate is used.
/// Integer products, rational reduction, and accumulation allocate as needed.
/// Prepared fixed-size inputs should use [`RationalVector::dot`], which reuses
/// their canonical representation without repeating input validation.
///
/// # Errors
/// Returns [`LaError::DimensionMismatch`] for unequal lengths, or
/// [`LaError::NonFinite`] with input origin and a
/// [`NonFiniteLocation::VectorOperandEntry`] for the first zero denominator.
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
/// # fn main() -> Result<(), LaError> {
/// let objective = vec![BigRational::new(1.into(), 3.into()); 22];
/// let solution = vec![BigRational::from_integer(3.into()); 22];
/// assert_eq!(rational_dot(&objective, &solution)?, BigRational::from_integer(22.into()));
/// # Ok(())
/// # }
/// ```
pub fn rational_dot(left: &[BigRational], right: &[BigRational]) -> Result<BigRational, LaError> {
    if left.len() != right.len() {
        return Err(LaError::DimensionMismatch {
            left: left.len(),
            right: right.len(),
        });
    }
    for (values, operand) in [(left, Operand::Left), (right, Operand::Right)] {
        for (index, value) in values.iter().enumerate() {
            if value.denom().is_zero() {
                return Err(LaError::NonFinite {
                    location: NonFiniteLocation::VectorOperandEntry { operand, index },
                    origin: NonFiniteOrigin::Input,
                });
            }
        }
    }
    Ok(sum_of_products(left, right))
}

/// Both callers establish equal lengths and nonzero denominators. The slice
/// adapter can supply unreduced fractions with either denominator sign.
fn sum_of_products(left: &[BigRational], right: &[BigRational]) -> BigRational {
    let pairs = left.iter().zip(right);
    if pairs.clone().all(|(a, b)| a.is_integer() && b.is_integer()) {
        return BigRational::from_integer(numerator_sum(pairs));
    }
    // If each operand has a constant denominator, factor both out of the
    // dot product. The integer sum then needs just one reduction.
    if let Some((x, y)) = pairs.clone().next()
        && pairs
            .clone()
            .skip(1)
            .all(|(a, b)| a.denom() == x.denom() && b.denom() == y.denom())
    {
        let numerator = numerator_sum(pairs);
        if numerator.is_zero() {
            return BigRational::ZERO;
        }
        return reduced_fraction(numerator, x.denom() * y.denom());
    }
    let mut sum = BigRational::ZERO;
    let mut terms = pairs.filter(|(x, y)| !x.is_zero() && !y.is_zero());
    // A failed probe leaves the terms untouched. Stop probing there so
    // unrelated fractions pay for at most one unsuccessful group.
    while let Some(partial) = scaled_dot_prefix(&mut terms) {
        sum = add_reduced(sum, partial);
    }
    // A slice of BigRational has at most isize::MAX elements, and each
    // reciprocal pair contributes just +1 or -1 to this count.
    let mut units = 0_isize;
    for (left, right) in terms {
        if reciprocal_magnitudes(left, right) {
            // Reciprocal magnitudes give a unit even for unreduced raw quotients.
            let same_sign = (left.numer().sign() == left.denom().sign())
                == (right.numer().sign() == right.denom().sign());
            units += if same_sign { 1 } else { -1 };
            continue;
        }
        let product = reduced_fraction(left.numer() * right.numer(), left.denom() * right.denom());
        sum = add_reduced(sum, product);
    }
    if units != 0 {
        sum = add_reduced(sum, BigRational::from_integer(units.into()));
    }
    sum
}

fn reciprocal_magnitudes(left: &BigRational, right: &BigRational) -> bool {
    left.numer().magnitude() == right.denom().magnitude()
        && right.numer().magnitude() == left.denom().magnitude()
}

/// Factor wide denominators out of an initial run of products if both
/// sets of denominators can be cleared with single-word multipliers.
fn scaled_dot_prefix<'a>(
    terms: &mut (impl Iterator<Item = (&'a BigRational, &'a BigRational)> + Clone),
) -> Option<BigRational> {
    let mut pairs = terms.clone();
    let (x, y) = pairs.next()?;
    if x.denom().bits().max(y.denom().bits()) <= u64::from(u64::BITS) || reciprocal_magnitudes(x, y)
    {
        return None;
    }
    let mut lhs = DotScale::new(x.denom());
    let mut rhs = DotScale::new(y.denom());
    let mut count = 1;
    // If only the left scale grows, it is still an exact multiple of
    // every accepted left denominator. Only consume complete pairs.
    for (a, b) in pairs {
        if !lhs.include(a.denom()) || !rhs.include(b.denom()) {
            break;
        }
        count += 1;
    }
    if count == 1 {
        return None;
    }
    let lhs = lhs.value();
    let rhs = rhs.value();
    let numerator = terms
        .take(count)
        .map(|(a, b)| {
            let product = a.numer() * b.numer();
            let product = rescale(product, &lhs, a.denom());
            rescale(product, &rhs, b.denom())
        })
        .sum();
    Some(reduced_fraction(numerator, lhs.as_ref() * rhs.as_ref()))
}

fn rescale(product: BigInt, scale: &BigInt, denom: &BigInt) -> BigInt {
    if denom == scale {
        product
    } else {
        product * (scale / denom)
    }
}

/// A signed common multiple kept as a borrowed denominator times one word.
/// Materialize it only after both sides accept at least two products.
struct DotScale<'a> {
    base: &'a BigInt,
    factor: u64,
    min_bits: u64,
}

impl<'a> DotScale<'a> {
    fn new(denom: &'a BigInt) -> Self {
        Self {
            base: denom,
            factor: 1,
            min_bits: denom.bits(),
        }
    }

    fn value(&self) -> Cow<'a, BigInt> {
        if self.factor == 1 {
            Cow::Borrowed(self.base)
        } else {
            Cow::Owned(self.base * self.factor)
        }
    }

    fn include(&mut self, denom: &'a BigInt) -> bool {
        if denom.magnitude() == self.base.magnitude() {
            return true;
        }
        let min_bits = self.min_bits.min(denom.bits());
        if self.base.bits().max(denom.bits()) - min_bits >= u64::from(u64::BITS) {
            return false;
        }
        let Some((_, multiple)) = word_ratio(self.base, denom) else {
            return false;
        };
        let Some(next) = word_lcm(self.factor, multiple) else {
            return false;
        };
        let width = scaled_width(self.base, next);
        if width - min_bits >= u64::from(u64::BITS) {
            return false;
        }
        // A divisor of equal width is the entire scale in magnitude.
        // Borrow it with its original sign instead of multiplying the base.
        if width == denom.bits() {
            self.base = denom;
            self.factor = 1;
        } else {
            self.factor = next;
        }
        self.min_bits = min_bits;
        true
    }
}

/// Sum numerator products with both denominators factored out. Each `i64`
/// product fits in `i128`. A wider input or partial sum requires `BigInt`.
fn numerator_sum<'a>(
    pairs: impl Iterator<Item = (&'a BigRational, &'a BigRational)> + Clone,
) -> BigInt {
    let terms = pairs.filter(|(x, y)| !x.is_zero() && !y.is_zero());
    if let Some(total) = terms.clone().try_fold(0_i128, |total, (x, y)| {
        let a = i128::from(x.numer().to_i64()?);
        let b = i128::from(y.numer().to_i64()?);
        total.checked_add(a * b)
    }) {
        return total.into();
    }
    terms.map(|(x, y)| x.numer() * y.numer()).sum()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rational::fraction::ratio;
    use crate::{ExactF64Conversion, UnrepresentableReason};

    #[test]
    fn dot_scale_bounds_multipliers_and_preserves_the_last_valid_scale() {
        let base = ((BigInt::ONE << 128_u32) + 1_u8) << 72_u32;
        let mut scale = DotScale::new(&base);
        let limit = &base << 63_u32;
        let negative_limit = -&limit;
        assert!(scale.include(&negative_limit));
        assert_eq!(
            rescale(BigInt::ONE, &scale.value(), &base),
            -(BigInt::ONE << 63_u32)
        );
        let over_limit = &limit << 1_u32;
        assert!(!scale.include(&over_limit));
        assert_eq!(rescale(-BigInt::ONE, &scale.value(), &limit), BigInt::ONE);

        // Similar widths alone do not establish a large common divisor.
        let mut scale = DotScale::new(&base);
        let unrelated = &base + 1_u8;
        assert!(!scale.include(&unrelated));
        assert_eq!(scale.value().as_ref(), &base);
    }

    #[test]
    fn rational_vector_conversion_is_explicit() {
        let vector = RationalVector::<2>::try_new([ratio(1, 2), ratio(1, 3)]).unwrap();
        assert!(matches!(
            vector.try_to_f64(),
            Err(LaError::Unrepresentable {
                index: Some(1),
                reason: UnrepresentableReason::RequiresRounding,
                ..
            })
        ));
        let rounded = vector.to_rounded_f64().unwrap().into_array();
        assert_eq!(rounded[0].to_bits(), 0.5_f64.to_bits());
        assert_eq!(rounded[1].to_bits(), (1.0_f64 / 3.0).to_bits());
    }
}
