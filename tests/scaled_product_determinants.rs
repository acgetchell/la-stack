#![forbid(unsafe_code)]

//! Regression coverage for range-scaled factor and triangular determinants.

use la_stack::{ArithmeticOperation, DEFAULT_SINGULAR_TOL, LaError, Matrix, Tolerance};

const SUBNORMAL_ROUNDING_LEFT: f64 = f64::from_bits(0x3cb2_e219_27ac_435a);
const SUBNORMAL_ROUNDING_RIGHT: f64 = f64::from_bits(0x0014_55e5_f80b_50eb);
const TWO_NEG_800: f64 = f64::from_bits(223_u64 << 52);
const TWO_POS_800: f64 = f64::from_bits(1823_u64 << 52);
const LEAST_SUBNORMAL_BITS: u64 = 1;

const JUST_ABOVE_HALF_SUBNORMAL: [f64; 3] = [
    f64::from_bits(0x3c93_3333_3333_3333),
    1.5,
    f64::from_bits(0x0011_c71c_71c7_1c72),
];
const JUST_BELOW_OVERFLOW: [f64; 3] = [
    f64::from_bits(0x5ff3_3333_3333_3333),
    1.3,
    f64::from_bits(0x5fe4_8348_3483_4834),
];
const ABOVE_OVERFLOW: [f64; 3] = [
    f64::from_bits(0x5ff1_9999_9999_999a),
    1.9,
    f64::from_bits(0x5fde_9f3c_04e6_470b),
];

/// Build a finite diagonal matrix from the supplied entries.
fn diagonal_matrix<const D: usize>(diagonal: [f64; D]) -> Result<Matrix<D>, LaError> {
    let mut rows = [[0.0; D]; D];
    for (index, value) in diagonal.into_iter().enumerate() {
        rows[index][index] = value;
    }
    Matrix::try_from_rows(rows)
}

fn assert_factor_bits<const D: usize>(matrix: &Matrix<D>, expected: u64) -> Result<(), LaError> {
    let zero_tolerance = Tolerance::try_new(0.0)?;
    assert_eq!(matrix.lu(zero_tolerance)?.det()?.to_bits(), expected);
    assert_eq!(matrix.ldlt(zero_tolerance)?.det()?.to_bits(), expected);
    Ok(())
}

#[test]
fn factor_determinants_reject_product_overflow() -> Result<(), LaError> {
    let matrix = diagonal_matrix([1.0e100; 5])?;
    let expected = Err(LaError::non_finite_computation_step(
        ArithmeticOperation::Determinant,
        4,
    ));
    assert_eq!(matrix.lu(DEFAULT_SINGULAR_TOL)?.det(), expected);
    assert_eq!(matrix.ldlt(DEFAULT_SINGULAR_TOL)?.det(), expected);
    Ok(())
}

#[test]
fn extreme_diagonals_balance_in_either_order() -> Result<(), LaError> {
    for (first, last) in [(TWO_NEG_800, TWO_POS_800), (TWO_POS_800, TWO_NEG_800)] {
        let small = diagonal_matrix([first, first, last, last])?;
        assert_factor_bits(&small, 1.0_f64.to_bits())?;

        let large = diagonal_matrix([first, first, last, last, 1.0, 1.0])?;
        assert_factor_bits(&large, 1.0_f64.to_bits())?;
        // At D=6 Matrix::det also takes the LU fallback.
        assert_eq!(large.det(), Ok(1.0));
    }
    Ok(())
}

#[test]
fn tiny_determinants_preserve_the_sign_of_zero() -> Result<(), LaError> {
    let positive = diagonal_matrix([TWO_NEG_800, TWO_NEG_800])?;
    assert_factor_bits(&positive, 0.0_f64.to_bits())?;

    // A negative diagonal lies outside the positive-definite LDLT domain.
    let negative = diagonal_matrix([-TWO_NEG_800, TWO_NEG_800])?;
    let det = negative.lu(Tolerance::try_new(0.0)?)?.det()?;
    assert_eq!(det.to_bits(), (-0.0_f64).to_bits());
    Ok(())
}

#[test]
fn factor_determinants_round_final_subnormal_once_even_after_range_loss() -> Result<(), LaError> {
    let expected = SUBNORMAL_ROUNDING_LEFT * SUBNORMAL_ROUNDING_RIGHT;
    assert_eq!(expected.to_bits(), LEAST_SUBNORMAL_BITS);

    let direct = diagonal_matrix([SUBNORMAL_ROUNDING_LEFT, SUBNORMAL_ROUNDING_RIGHT])?;
    assert_factor_bits(&direct, LEAST_SUBNORMAL_BITS)?;

    let balanced = diagonal_matrix([
        TWO_NEG_800,
        TWO_NEG_800,
        TWO_POS_800,
        TWO_POS_800,
        SUBNORMAL_ROUNDING_LEFT,
        SUBNORMAL_ROUNDING_RIGHT,
    ])?;
    assert_factor_bits(&balanced, LEAST_SUBNORMAL_BITS)
}

#[test]
fn trailing_binary_scales_preserve_the_last_significand_product() -> Result<(), LaError> {
    // With u = 2^-53, (1 + 2u)(1 - u) = 1 + u - 2u² lies strictly
    // between 1 and the midpoint to its successor. Rounding it first
    // would create a false tie at half the least subnormal.
    let left = f64::from_bits(0x3c90_0000_0000_0001); // (1 + 2u) 2^-54
    let right = f64::from_bits(0x001f_ffff_ffff_ffff); // (1 - u) 2^-1021
    let tiny = f64::from_bits(LEAST_SUBNORMAL_BITS);
    assert_eq!((left * right).to_bits(), tiny.to_bits());

    assert_factor_bits(&diagonal_matrix([left, right])?, tiny.to_bits())?;
    assert_factor_bits(&diagonal_matrix([left, right, 1.0])?, tiny.to_bits())?;
    assert_factor_bits(&diagonal_matrix([left, right, 2.0, 0.5])?, tiny.to_bits())?;

    // Transfer 1074 exponent bits from the final factor to the second.
    // The exact product stays just above 2^-1075 in both arrangements.
    for (second, last) in [(right, 1.0), (f64::from_bits(0x433f_ffff_ffff_ffff), tiny)] {
        let matrix = diagonal_matrix([left, second, 1.0, 1.0, last])?;
        assert_factor_bits(&matrix, tiny.to_bits())?;
        assert_eq!(matrix.det()?.to_bits(), tiny.to_bits());
        let negative = diagonal_matrix([left, second, 1.0, 1.0, -last])?;
        assert_eq!(negative.det()?.to_bits(), (-tiny).to_bits());
    }
    // The opposite rounding direction occurs just below 1.5 subnormals.
    let padded = diagonal_matrix([SUBNORMAL_ROUNDING_LEFT, SUBNORMAL_ROUNDING_RIGHT, 1.0])?;
    assert_factor_bits(&padded, LEAST_SUBNORMAL_BITS)
}

#[test]
fn a_rounded_prefix_must_not_change_the_zero_boundary() -> Result<(), LaError> {
    // The exact product is just above 2^-1075, but rounding the first
    // two factors before the last multiplication puts it below the tie.
    assert_factor_bits(
        &diagonal_matrix(JUST_ABOVE_HALF_SUBNORMAL)?,
        LEAST_SUBNORMAL_BITS,
    )
}

#[test]
fn a_rounded_prefix_must_not_create_overflow() -> Result<(), LaError> {
    assert_factor_bits(&diagonal_matrix(JUST_BELOW_OVERFLOW)?, f64::MAX.to_bits())
}

#[test]
fn a_rounded_prefix_must_not_hide_overflow() -> Result<(), LaError> {
    let matrix = diagonal_matrix(ABOVE_OVERFLOW)?;
    let expected = Err(LaError::non_finite_computation_step(
        ArithmeticOperation::Determinant,
        2,
    ));
    assert_eq!(matrix.lu(DEFAULT_SINGULAR_TOL)?.det(), expected);
    assert_eq!(matrix.ldlt(DEFAULT_SINGULAR_TOL)?.det(), expected);
    Ok(())
}

#[test]
fn overflow_midpoint_rounds_out_of_range() -> Result<(), LaError> {
    // (2^27 - 1)(2^27 + 1) 2^970 = 2^1024 - 2^970, exactly halfway
    // between f64::MAX and the next power of two.
    let scale = f64::from_bits(1993_u64 << 52);
    let matrix = diagonal_matrix([134_217_727.0, 134_217_729.0, scale])?;
    let expected = Err(LaError::non_finite_computation_step(
        ArithmeticOperation::Determinant,
        2,
    ));
    assert_eq!(matrix.lu(DEFAULT_SINGULAR_TOL)?.det(), expected);
    assert_eq!(matrix.ldlt(DEFAULT_SINGULAR_TOL)?.det(), expected);
    Ok(())
}

#[test]
fn direct_triangular_products_preserve_range_in_either_order() -> Result<(), LaError> {
    for (first, last) in [(TWO_NEG_800, TWO_POS_800), (TWO_POS_800, TWO_NEG_800)] {
        // The trailing 2×2 minor alone exceeds the normal exponent range.
        let matrices = [
            [[first, 3.0, 2.0], [0.0, last, -2.0], [0.0, 0.0, last]],
            [[first, 0.0, 0.0], [3.0, last, 0.0], [2.0, -2.0, last]],
        ];
        for rows in matrices {
            let matrix = Matrix::try_from_rows(rows)?;
            assert_eq!(matrix.det_direct(), Ok(Some(last)));
            assert_eq!(matrix.det(), Ok(last));
            let pair = matrix.det_direct_with_errbound()?.expect("normal product");
            assert_eq!(pair.determinant().to_bits(), last.to_bits());
            assert_eq!(
                pair.absolute_error_bound().to_bits(),
                (la_stack::ERR_COEFF_3 * last).to_bits()
            );
        }
        let matrix = diagonal_matrix([first, first, last, last])?;
        assert_eq!(matrix.det_direct(), Ok(Some(1.0)));
        assert_eq!(matrix.det(), Ok(1.0));
        let pair = matrix.det_direct_with_errbound()?.expect("unit product");
        assert_eq!(pair.determinant().to_bits(), 1.0_f64.to_bits());
        assert_eq!(
            pair.absolute_error_bound().to_bits(),
            la_stack::ERR_COEFF_4.to_bits()
        );
    }
    Ok(())
}

#[test]
fn triangular_bound_covers_rounding_when_a_cofactor_underflows() -> Result<(), LaError> {
    let small = TWO_NEG_800.next_up();
    let matrix = diagonal_matrix([TWO_POS_800, small, small])?;
    // Expanding by the first row would round the only contributing minor to zero.
    assert_eq!((small * small).to_bits(), 0);
    // The exact product is 2^-800 (1 + 2^-51 + 2^-104).
    let pair = matrix
        .det_direct_with_errbound()?
        .expect("normal diagonal product");
    assert_eq!(pair.determinant().to_bits(), small.next_up().to_bits());
    assert!(pair.absolute_error_bound() >= 2.0_f64.powi(-904));
    assert_eq!(matrix.det_direct()?, Some(pair.determinant()));
    Ok(())
}

#[test]
fn structural_zero_after_overflow_has_an_exact_zero_certificate() -> Result<(), LaError> {
    let matrix = diagonal_matrix([f64::MAX, f64::MAX, 0.0])?;
    assert_eq!(matrix.det_direct(), Ok(Some(0.0)));
    let pair = matrix
        .det_direct_with_errbound()?
        .expect("zero diagonal entry");
    assert_eq!(pair.determinant().to_bits(), 0);
    assert_eq!(pair.absolute_error_bound().to_bits(), 0);
    Ok(())
}

#[test]
fn direct_triangular_range_errors_keep_scalar_origins() -> Result<(), LaError> {
    let [a, b, c] = ABOVE_OVERFLOW;
    let matrix = diagonal_matrix([c, b, a])?;
    assert_eq!(
        matrix.det_direct(),
        Err(LaError::non_finite_computation_scalar(
            ArithmeticOperation::Determinant
        ))
    );
    assert_eq!(
        matrix.det_direct_with_errbound(),
        Err(LaError::non_finite_computation_scalar(
            ArithmeticOperation::DeterminantErrorBound
        ))
    );
    let [a, b, c] = JUST_ABOVE_HALF_SUBNORMAL;
    let matrix = diagonal_matrix([c, b, a])?;
    assert_eq!(matrix.det_direct(), Ok(Some(f64::from_bits(1))));
    assert_eq!(matrix.det_direct_with_errbound(), Ok(None));
    Ok(())
}

#[cfg(feature = "exact")]
#[test]
fn range_replay_matches_rational_products() -> Result<(), LaError> {
    use la_stack::{BigRational, FromPrimitive, ToPrimitive};

    fn check<const D: usize>(diagonal: [f64; D]) -> Result<(), LaError> {
        let exact = diagonal.iter().fold(BigRational::ONE, |acc, &value| {
            acc * BigRational::from_f64(value).expect("finite diagonal")
        });
        let expected = exact
            .to_f64()
            .filter(|x| x.is_finite())
            .map(f64::to_bits)
            .ok_or_else(|| {
                LaError::non_finite_computation_step(ArithmeticOperation::Determinant, D - 1)
            });
        let matrix = diagonal_matrix(diagonal)?;
        let tolerance = Tolerance::try_new(0.0)?;
        assert_eq!(matrix.lu(tolerance)?.det().map(f64::to_bits), expected);
        assert_eq!(matrix.ldlt(tolerance)?.det().map(f64::to_bits), expected);
        let direct_expected = expected
            .map_err(|_| LaError::non_finite_computation_scalar(ArithmeticOperation::Determinant));
        if D <= 5 {
            assert_eq!(
                matrix.det_direct().map(|value| value.map(f64::to_bits)),
                direct_expected.map(Some),
            );
        }
        if D == 5 {
            assert_eq!(
                matrix
                    .det_direct_with_errbound()
                    .map(|pair| pair.map(|p| p.determinant().to_bits())),
                direct_expected.map(Some),
            );
        }
        let runtime_expected = if D <= 4 { direct_expected } else { expected };
        assert_eq!(matrix.det().map(f64::to_bits), runtime_expected);
        Ok(())
    }

    for mut factors in [
        JUST_ABOVE_HALF_SUBNORMAL,
        JUST_BELOW_OVERFLOW,
        ABOVE_OVERFLOW,
    ] {
        for _ in 0..3 {
            let [a, b, c] = factors;
            check([a, b, c])?;
            check([c, b, a])?;
            check([a, 1.0, b, c])?;
            check([c, b, 1.0, a])?;
            check([a, b, c, 1.0, 1.0])?;
            check([c, b, a, 1.0, 1.0])?;
            factors.rotate_left(1);
        }
    }

    // The first pivot forces replay. Vary the integer width and the final
    // grid independently to move the rounding bit across word boundaries.
    for bit in 0..52 {
        let variable = f64::from_bits(1.0_f64.to_bits() | (1_u64 << bit));
        for scale in [
            f64::from_bits(1_u64 << 47),
            f64::MIN_POSITIVE,
            1.0,
            TWO_POS_800,
        ] {
            check([f64::from_bits(1), f64::MAX, variable, 1.1, 1.3, 1.9, scale])?;
        }
    }
    Ok(())
}
