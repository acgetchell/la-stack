#![forbid(unsafe_code)]

//! Determinant estimates, absolute error bounds and sign certification.

/// The sign of the exact determinant of the stored entries.
///
/// With default features, [`DeterminantWithErrorBound::certified_nonzero_sign`]
/// can prove [`Self::Positive`] or [`Self::Negative`]. An inconclusive filter
/// returns `None`. [`Self::Zero`] means the determinant is exactly zero.
#[cfg_attr(
    feature = "exact",
    doc = "With `exact`, [`Matrix::det_sign_exact`](crate::Matrix::det_sign_exact) and [`crate::RationalMatrix::det_sign`] also resolve exact zero."
)]
#[cfg_attr(
    not(feature = "exact"),
    doc = "Enable `exact` to resolve exact zero with `Matrix::det_sign_exact` or `RationalMatrix::det_sign`."
)]
///
/// # Examples
/// ```
/// use la_stack::prelude::*;
///
/// # fn main() -> Result<(), LaError> {
/// let sign = Matrix::<2>::identity().det_direct_with_errbound()?
///     .and_then(DeterminantWithErrorBound::certified_nonzero_sign);
/// assert_eq!(sign, Some(DeterminantSign::Positive));
/// assert_eq!(sign.map(DeterminantSign::as_i8), Some(1));
/// # Ok(())
/// # }
/// ```
#[must_use]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum DeterminantSign {
    /// The determinant is strictly negative.
    Negative,
    /// The determinant is exactly zero.
    Zero,
    /// The determinant is strictly positive.
    Positive,
}

impl DeterminantSign {
    /// Return the conventional numeric sign −1, 0, or +1.
    #[inline]
    #[must_use]
    pub const fn as_i8(self) -> i8 {
        match self {
            Self::Negative => -1,
            Self::Zero => 0,
            Self::Positive => 1,
        }
    }
}

/// A closed-form determinant and its certified absolute error bound.
///
/// Values of this type are produced by
/// [`Matrix::det_direct_with_errbound`](crate::Matrix::det_direct_with_errbound).
/// The estimate and bound refer to the same evaluation. A bound is unavailable
/// when gradual underflow invalidates the D = 2–4 analysis or when the matrix
/// dimension exceeds the closed-form D ≤ 5 scope.
///
/// # Examples
/// Inspect the estimate and its matching bound, or use
/// [`Self::certified_nonzero_sign`] to test the sign directly.
///
/// ```
/// use la_stack::prelude::*;
///
/// # fn main() -> Result<(), LaError> {
/// let a = Matrix::try_from_rows([[2.0, 1.0], [1.0, 2.0]])?;
/// let estimate = a.det_direct_with_errbound()?;
/// assert_eq!(estimate.map(DeterminantWithErrorBound::determinant), Some(3.0));
/// assert!(estimate.is_some_and(|d| d.absolute_error_bound() < 1e-12));
/// # Ok(())
/// # }
/// ```
#[must_use]
#[non_exhaustive]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DeterminantWithErrorBound {
    pub(super) determinant: f64,
    pub(super) absolute_error_bound: f64,
}

impl DeterminantWithErrorBound {
    /// Return the closed-form determinant approximation.
    #[inline]
    #[must_use]
    pub const fn determinant(self) -> f64 {
        self.determinant
    }

    /// Return the certified absolute error bound.
    ///
    /// The exact determinant lies in
    /// `[determinant - bound, determinant + bound]` in real arithmetic.
    /// Computing those endpoints with ordinary `f64` subtraction/addition may
    /// round inward or overflow; use outward-rounded arithmetic when a
    /// floating-point enclosure is required.
    #[inline]
    #[must_use]
    pub const fn absolute_error_bound(self) -> f64 {
        self.absolute_error_bound
    }

    /// Return the determinant's sign if its estimated magnitude exceeds the bound.
    ///
    /// The comparison uses the [estimate](Self::determinant) and its
    /// [absolute error bound](Self::absolute_error_bound) without recomputing
    /// either value. It returns [`DeterminantSign::Positive`] when
    /// `estimate > bound` and [`DeterminantSign::Negative`] when `estimate < -bound`.
    ///
    /// Returns `None` when `|estimate| ≤ bound`, including equality and a zero
    /// estimate with a zero bound. This leaves the sign undecided even for
    /// some nonsingular matrices. The filter never returns [`DeterminantSign::Zero`].
    /// See the [adaptive guide](crate::guide::adaptive) for exact fallback.
    ///
    /// # Examples
    /// ```
    /// use la_stack::prelude::*;
    ///
    /// # fn main() -> Result<(), LaError> {
    /// let swap = Matrix::try_from_rows([[0.0, 1.0], [1.0, 0.0]])?;
    /// let estimate = swap.det_direct_with_errbound()?;
    /// let sign = estimate.and_then(DeterminantWithErrorBound::certified_nonzero_sign);
    /// assert_eq!(sign, Some(DeterminantSign::Negative));
    ///
    /// // The determinant is positive (one unit in the last place at 1.0),
    /// // but the bound is too wide to establish its sign.
    /// let near = Matrix::try_from_rows([[1.0, 1.0], [1.0, 1.0 + f64::EPSILON]])?;
    /// let estimate = near.det_direct_with_errbound()?;
    /// assert!(estimate.is_some_and(|d| d.certified_nonzero_sign().is_none()));
    ///
    /// let singular = Matrix::try_from_rows([[1.0, 2.0], [1.0, 2.0]])?;
    /// let estimate = singular.det_direct_with_errbound()?;
    /// assert!(estimate.is_some_and(|d| d.certified_nonzero_sign().is_none()));
    /// # Ok(())
    /// # }
    /// ```
    #[inline]
    #[must_use]
    pub const fn certified_nonzero_sign(self) -> Option<DeterminantSign> {
        if self.determinant > self.absolute_error_bound {
            Some(DeterminantSign::Positive)
        } else if self.determinant < -self.absolute_error_bound {
            Some(DeterminantSign::Negative)
        } else {
            None
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{DeterminantSign, DeterminantWithErrorBound};

    #[test]
    fn certified_nonzero_sign_requires_strict_separation() {
        // Test the comparison itself at both endpoints and their nearest neighbors.
        for (determinant, expected) in [
            (1.0_f64.next_up(), Some(DeterminantSign::Positive)),
            (1.0, None),
            (1.0_f64.next_down(), None),
            (-1.0_f64.next_down(), None),
            (-1.0, None),
            (-1.0_f64.next_up(), Some(DeterminantSign::Negative)),
        ] {
            let estimate = DeterminantWithErrorBound {
                determinant,
                absolute_error_bound: 1.0,
            };
            assert_eq!(estimate.certified_nonzero_sign(), expected);
        }
    }
}
