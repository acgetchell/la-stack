#![forbid(unsafe_code)]

//! Canonical conversion fixtures shared by the exact benchmark and allocation tests.

use core::array::from_fn;

use la_stack::{
    BigInt, BigRational, ExactF64Conversion, LaError, RationalVector, UnrepresentableReason,
};

use crate::bench_utils::OrAbort;

/// Canonical conversion workloads, including expected strict rejections.
#[derive(Clone, Copy, Debug)]
pub(crate) enum ConversionKind {
    /// Every component is exactly one half.
    Dyadic,
    /// A final one-third component needs rounding.
    NonDyadic,
    /// A final ratio has wide numerator and denominator storage.
    Wide256,
    /// A final ratio has still wider numerator and denominator storage.
    Wide1024,
    /// The final component is the smallest positive binary64 subnormal.
    MinSubnormal,
    /// A negative half-subnormal rounds to negative zero.
    NegativeUnderflow,
    /// An integer just below the overflow midpoint rounds to `f64::MAX`.
    BelowOverflow,
    /// The exact overflow midpoint has no finite rounded result.
    OverflowMidpoint,
}

impl ConversionKind {
    /// Every diagnostic family, in stable order.
    pub(crate) const ALL: [Self; 8] = [
        Self::Dyadic,
        Self::NonDyadic,
        Self::Wide256,
        Self::Wide1024,
        Self::MinSubnormal,
        Self::NegativeUnderflow,
        Self::BelowOverflow,
        Self::OverflowMidpoint,
    ];

    /// Stable group label.
    #[must_use]
    pub(crate) const fn name(self) -> &'static str {
        match self {
            Self::Dyadic => "dyadic",
            Self::NonDyadic => "non_dyadic",
            Self::Wide256 => "wide256",
            Self::Wide1024 => "wide1024",
            Self::MinSubnormal => "min_subnormal",
            Self::NegativeUnderflow => "negative_underflow",
            Self::BelowOverflow => "below_overflow",
            Self::OverflowMidpoint => "overflow_midpoint",
        }
    }
}

type ConversionBits = Result<u64, UnrepresentableReason>;

/// A final component and independently known strict/rounded binary64 outcomes.
fn conversion_component(kind: ConversionKind) -> (BigRational, ConversionBits, ConversionBits) {
    let half = 0.5_f64.to_bits();
    let requires_rounding = Err(UnrepresentableReason::RequiresRounding);
    let not_finite = Err(UnrepresentableReason::NotFinite);
    match kind {
        ConversionKind::Dyadic => (BigRational::new(1.into(), 2.into()), Ok(half), Ok(half)),
        ConversionKind::NonDyadic => (
            BigRational::new(1.into(), 3.into()),
            requires_rounding,
            Ok(0x3fd5_5555_5555_5555),
        ),
        ConversionKind::Wide256 | ConversionKind::Wide1024 => {
            let bits = if matches!(kind, ConversionKind::Wide256) {
                256_u32
            } else {
                1024
            };
            (
                BigRational::new(
                    (BigInt::from(1_u8) << bits) + BigInt::from(1_u8),
                    (BigInt::from(1_u8) << (bits + 1)) - BigInt::from(1_u8),
                ),
                requires_rounding,
                Ok(half),
            )
        }
        ConversionKind::MinSubnormal => (
            BigRational::new(1.into(), BigInt::from(1_u8) << 1074_u32),
            Ok(1),
            Ok(1),
        ),
        ConversionKind::NegativeUnderflow => (
            BigRational::new((-1).into(), BigInt::from(1_u8) << 1075_u32),
            requires_rounding,
            Ok(1_u64 << 63),
        ),
        ConversionKind::BelowOverflow | ConversionKind::OverflowMidpoint => {
            // f64::MAX + half its final ULP = 2^1024 - 2^970.
            let midpoint = (BigInt::from(1_u8) << 1024_u32) - (BigInt::from(1_u8) << 970_u32);
            if matches!(kind, ConversionKind::BelowOverflow) {
                (
                    BigRational::from_integer(midpoint - 1_u8),
                    requires_rounding,
                    Ok(f64::MAX.to_bits()),
                )
            } else {
                (BigRational::from_integer(midpoint), not_finite, not_finite)
            }
        }
    }
}

/// Construct canonical values and verify strict/rounded bits and typed errors.
///
/// # Panics
/// Panics for an empty vector or a mismatch with the expected typed result.
pub(crate) fn canonical_conversion_input<const D: usize>(
    kind: ConversionKind,
) -> RationalVector<D> {
    assert!(D > 0);
    let mut data = from_fn(|_| BigRational::new(1.into(), 2.into()));
    let (component, strict, rounded) = conversion_component(kind);
    data[D - 1] = component;
    let expected = |outcome: ConversionBits| {
        outcome
            .map(|bits| {
                let mut values = [0.5_f64.to_bits(); D];
                values[D - 1] = bits;
                values
            })
            .map_err(|reason| LaError::unrepresentable(Some(D - 1), reason))
    };
    let vector = RationalVector::try_new(data).or_abort("canonical conversion input");
    assert_eq!(
        vector
            .try_to_f64()
            .map(|v| v.into_array().map(f64::to_bits)),
        expected(strict),
        "strict canonical conversion for {}, D={D}",
        kind.name()
    );
    assert_eq!(
        vector
            .as_array()
            .try_to_f64()
            .map(|v| v.into_array().map(f64::to_bits)),
        expected(strict)
    );
    assert_eq!(
        vector
            .to_rounded_f64()
            .map(|v| v.into_array().map(f64::to_bits)),
        expected(rounded)
    );
    assert_eq!(
        vector
            .as_array()
            .to_rounded_f64()
            .map(|v| v.into_array().map(f64::to_bits)),
        expected(rounded)
    );
    vector
}
