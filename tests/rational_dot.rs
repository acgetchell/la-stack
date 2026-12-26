//! Exact identities and shape contracts for fixed and runtime rational products.

#![forbid(unsafe_code)]
#![cfg(feature = "exact")]

use core::assert_matches;

use pastey::paste;

use la_stack::prelude::*;

fn ratio(n: i64, d: i64) -> BigRational {
    BigRational::new(n.into(), d.into())
}

fn reciprocal_identity<const D: usize>() {
    let left = RationalVector::<D>::try_from_fn(|i| {
        BigRational::new(BigInt::from(i + 1), BigInt::from(2 * i + 3))
    })
    .unwrap();
    let right = RationalVector::<D>::try_from_fn(|i| {
        BigRational::new(BigInt::from(2 * i + 3), BigInt::from(i + 1))
    })
    .unwrap();
    let expected = BigRational::from_integer(BigInt::from(D));
    assert_eq!(left.dot(&right), expected);
    assert_eq!(
        rational_dot(left.as_array(), right.as_array()).unwrap(),
        expected
    );
}

macro_rules! dimensions {
    ($($d:literal),+ $(,)?) => { $(paste! {
        #[test]
        fn [<reciprocal_identity_ $d>]() { reciprocal_identity::<$d>(); }
    })+ };
}

// Basis sizes 2–8, original objectives 2(D+1), and Phase I sizes 3D+4,
// including Delaunay's six-dimensional 8-row / 14- and 22-variable programs.
dimensions!(0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 13, 14, 16, 19, 22, 64);

#[test]
fn cancellation_negative_and_non_dyadic_coefficients() {
    let left = RationalVector::try_new([ratio(1, 3), ratio(-2, 5), ratio(7, 11)]).unwrap();
    let right = RationalVector::try_new([ratio(3, 7), ratio(5, 14), ratio(-11, 13)]).unwrap();
    // 1/7 - 1/7 - 7/13.
    assert_eq!(left.dot(&right), ratio(-7, 13));
    assert_eq!(
        rational_dot(left.as_array(), right.as_array()).unwrap(),
        ratio(-7, 13)
    );
}

#[test]
fn large_coefficients_cancel_without_a_binary64_intermediate() {
    let huge = (BigInt::from(1) << 4096usize) + 1;
    let denominator = (BigInt::from(1) << 8192usize) + 3;
    let a = BigRational::new(huge, denominator);
    let b = a.recip();
    let left = RationalVector::try_new([a.clone(), -a, ratio(1, 3)]).unwrap();
    let right = RationalVector::try_new([b.clone(), b, ratio(1, 7)]).unwrap();
    assert_eq!(left.dot(&right), ratio(1, 21));
    assert_eq!(
        rational_dot(left.as_array(), right.as_array()).unwrap(),
        ratio(1, 21)
    );
}

#[test]
fn runtime_adapter_accepts_raw_quotients_and_preserves_inputs() {
    let left = [
        BigRational::new_raw(2.into(), (-6).into()),
        BigRational::new_raw(0.into(), (-7).into()),
    ];
    let right = [BigRational::new_raw((-9).into(), 3.into()), ratio(3, 11)];
    let result = rational_dot(&left, &right).unwrap();
    assert_eq!(result.numer(), &BigInt::from(1));
    assert_eq!(result.denom(), &BigInt::from(1));
    assert_eq!(left[0].numer(), &BigInt::from(2));
    assert_eq!(left[0].denom(), &BigInt::from(-6));
    let zero = rational_dot(&left[1..], &right[1..]).unwrap();
    assert_eq!(zero.numer(), &BigInt::from(0));
    assert_eq!(zero.denom(), &BigInt::from(1));
}

#[test]
fn integer_products_preserve_wide_values_and_raw_denominator_signs() {
    let wide = (BigInt::ONE << 256_u32) + 1_u8;
    let left = [
        BigRational::new_raw(wide.clone(), (-1).into()),
        BigRational::from_integer(wide.clone()),
    ];
    let right = [BigRational::new_raw(3.into(), (-1).into()), ratio(-2, 1)];
    let raw = rational_dot(&left, &right).unwrap();
    assert_eq!(raw.into_raw(), (wide.clone(), BigInt::ONE));
    let left = RationalVector::try_new(left).unwrap();
    let right = RationalVector::try_new(right).unwrap();
    let prepared = left.dot(&right);
    assert_eq!(
        rational_dot(left.as_array(), right.as_array()).unwrap(),
        prepared
    );
    assert_eq!(prepared.into_raw(), (wide, BigInt::ONE));
}

#[test]
fn mixed_products_preserve_canonical_form_across_cancellation() {
    let raw = |(n, d): (i64, i64)| BigRational::new_raw(n.into(), d.into());
    let left = [(4, -6), (-4, -2), (2, 3), (2, -4), (3, 2), (5, 3)].map(raw);
    let right = [(-3, 2), (-6, 4), (3, 1), (2, -3), (-2, 9), (4, -6)].map(raw);
    let sums = [(1, 1), (-2, 1), (0, 1), (1, 3), (0, 1), (-10, 9)];
    for (i, (n, d)) in sums.into_iter().enumerate() {
        let result = rational_dot(&left[..=i], &right[..=i]).unwrap();
        assert_eq!(result.into_raw(), (n.into(), d.into()));
    }
    let prepared_left = RationalVector::try_new(left).unwrap();
    let prepared_right = RationalVector::try_new(right).unwrap();
    let result = prepared_left.dot(&prepared_right);
    assert_eq!(result.into_raw(), ((-10).into(), 9.into()));
}

#[test]
fn constant_denominator_sum_exceeds_i128_before_cancellation() {
    // Each of the first two products is 2^126. Their sum exceeds i128::MAX,
    // even though the final numerator fits after the third term.
    let left = [i64::MIN, i64::MIN, i64::MIN].map(|n| ratio(n, 3));
    let right = [i64::MIN, i64::MIN, i64::MAX].map(|n| ratio(n, 5));
    let first_two = rational_dot(&left[..2], &right[..2]).unwrap();
    assert_eq!(first_two.into_raw(), (BigInt::ONE << 127_u32, 15.into()));
    let numerator = (BigInt::ONE << 126_u32) + (BigInt::ONE << 63_u32);
    let expected = BigRational::new(numerator, 15.into()).into_raw();
    assert_eq!(rational_dot(&left, &right).unwrap().into_raw(), expected);
    let left = RationalVector::try_new(left).unwrap();
    let right = RationalVector::try_new(right).unwrap();
    assert_eq!(left.dot(&right).into_raw(), expected);
}

#[test]
fn common_denominators_preserve_sign_and_reduce_the_integer_sum() {
    let wide = (BigInt::ONE << 1024_u32) + 1_u8;
    let left = [2, -4, 6].map(|n| BigRational::new_raw(n.into(), &wide * -2_i32));
    let right = [3, 6, 9].map(|n| BigRational::new_raw(n.into(), 21.into()));
    // (6 - 24 + 54) / (-42 * wide) = -6 / (7 * wide).
    let expected = (BigInt::from(-6), &wide * 7_u8);
    assert_eq!(rational_dot(&left, &right).unwrap().into_raw(), expected);
    let left = RationalVector::try_new(left).unwrap();
    let right = RationalVector::try_new(right).unwrap();
    assert_eq!(left.dot(&right).into_raw(), expected);
}

#[test]
fn wide_shared_factors_reduce_partially_then_cancel_exactly() {
    // 1/(33k) + 2/(55k) = 11/(165k) = 1/(15k).
    let k = (BigInt::ONE << 1024_u32) + 1_u8;
    let left = [
        BigRational::new_raw((-2).into(), &k * -66_i32),
        BigRational::new_raw(6.into(), &k * 165_u32),
        BigRational::new((-1).into(), &k * 15_u8),
    ];
    let right = [ratio(1, 1), ratio(1, 1), ratio(1, 1)];
    let partial = rational_dot(&left[..2], &right[..2]).unwrap();
    assert_eq!(partial.into_raw(), (BigInt::ONE, &k * 15_u8));
    let zero = (BigInt::ZERO, BigInt::ONE);
    assert_eq!(rational_dot(&left, &right).unwrap().into_raw(), zero);
    let left = RationalVector::try_new(left).unwrap();
    let right = RationalVector::try_new(right).unwrap();
    assert_eq!(left.dot(&right).into_raw(), zero);
}

#[test]
fn wide_factors_with_small_unrelated_right_denominators() {
    let base = BigInt::ONE << 1024_u32;
    let factor = &base * 5_u8 + 1_u8;
    let left = RationalVector::<8>::try_from_fn(|i| {
        BigRational::new(&base + (2 * i + 3), &factor * (2 * i + 3))
    })
    .unwrap();
    let right = RationalVector::<8>::try_from_fn(|i| {
        let n = &base * 3_u8 + (4 * i + 1);
        BigRational::new(if i % 2 == 1 { -n } else { n }, (4 * i + 5).into())
    })
    .unwrap();
    let expected: BigRational = left
        .as_array()
        .iter()
        .zip(right.as_array())
        .map(|(x, y)| x * y)
        .sum();
    let expected = expected.into_raw();
    assert_eq!(left.dot(&right).into_raw(), expected);
    let checked = rational_dot(left.as_array(), right.as_array()).unwrap();
    assert_eq!(checked.into_raw(), expected);
}

#[test]
fn wide_dot_keeps_the_first_term_outside_the_word_scale() {
    let k = BigInt::ONE << 65_u32;
    let middle = 1_u64 << 32;
    let p = middle + 1;
    // The three factors 3, p and q are pairwise coprime. For the smaller
    // q, p*q fits a word but the common scale is 64 bits wider than 3k.
    // For the larger q, p*q itself overflows a word.
    for q in [middle - 3, middle + 3] {
        let left = [3, p, q].map(|d| BigRational::new(BigInt::ONE, &k * d));
        let right = [const { BigRational::ONE }; 3];
        // 1/(3k) + 1/(pk) + 1/(qk) = (pq + 3(p+q))/(3pqk).
        let pq = BigInt::from(p) * q;
        let expected = BigRational::new(&pq + 3 * (p + q), &k * 3_u8 * pq).into_raw();
        assert_eq!(rational_dot(&left, &right).unwrap().into_raw(), expected);
        let left = RationalVector::try_new(left).unwrap();
        let right = RationalVector::try_new(right).unwrap();
        assert_eq!(left.dot(&right).into_raw(), expected);
    }
}

#[test]
fn incompatible_right_denominator_starts_a_new_group_without_losing_a_term() {
    let k = (BigInt::ONE << 256_u32) + 1_u8;
    let left = [
        BigRational::new_raw((-2).into(), &k * -6_i32),
        BigRational::ZERO,
        BigRational::new(1.into(), &k * 5_u8),
        BigRational::new(1.into(), &k * 7_u8),
        BigRational::new((-1).into(), &k * 7_u8),
        ratio(2, 3),
    ];
    let right = [
        ratio(1, 11),
        ratio(1, 17),
        ratio(1, 13),
        BigRational::new(1.into(), &k * 9_u8),
        BigRational::new(1.into(), &k * 9_u8),
        ratio(-3, 2),
    ];
    // 1/(33k) + 1/(65k) = 98/(2145k). The second group cancels,
    // then a reciprocal contributes -1 through the ordinary sum.
    let denominator = &k * 2145_u32;
    let expected = (BigInt::from(98) - &denominator, denominator);
    assert_eq!(rational_dot(&left, &right).unwrap().into_raw(), expected);
    let left = RationalVector::try_new(left).unwrap();
    let right = RationalVector::try_new(right).unwrap();
    assert_eq!(left.dot(&right).into_raw(), expected);
}

#[test]
fn reciprocal_signs_include_both_raw_denominators() {
    let wide = ((BigInt::ONE << 512_u32) + 1_u8) * 3_u8;
    let left = [
        BigRational::new_raw(-&wide, (-9).into()),
        BigRational::new_raw(wide.clone(), (-9).into()),
        ratio(1, 7),
        BigRational::new_raw(wide.clone(), 9.into()),
    ];
    let right = [
        BigRational::new_raw((-9).into(), wide.clone()),
        BigRational::new_raw(9.into(), -&wide),
        ratio(2, 3),
        BigRational::new_raw(9.into(), -wide),
    ];
    // -1 + 1 + 2/21 - 1.
    let expected = (BigInt::from(-19), BigInt::from(21));
    assert_eq!(rational_dot(&left, &right).unwrap().into_raw(), expected);
    let left = RationalVector::try_new(left).unwrap();
    let right = RationalVector::try_new(right).unwrap();
    assert_eq!(left.dot(&right).into_raw(), expected);
}

#[test]
fn shape_is_checked_before_denominators_in_both_directions() {
    let invalid = [BigRational::new_raw(1.into(), 0.into())];
    for (left, right) in [(invalid.as_slice(), &[][..]), (&[][..], invalid.as_slice())] {
        assert_matches!(rational_dot(left, right),
            Err(LaError::DimensionMismatch { left: l, right: r, .. })
                if l == left.len() && r == right.len());
    }
}

#[test]
fn denominator_errors_retain_operand_and_index_even_for_zero_products() {
    let valid = [ratio(0, 1), ratio(0, 1)];
    let invalid = [ratio(0, 1), BigRational::new_raw(0.into(), 0.into())];
    let both_invalid = [invalid[1].clone(), invalid[1].clone()];
    for (left, right, expected_operand, expected_index) in [
        (&invalid, &valid, Operand::Left, 1),
        (&valid, &invalid, Operand::Right, 1),
        (&invalid, &invalid, Operand::Left, 1),
        // The entire left operand is validated before any right coordinate.
        (&invalid, &both_invalid, Operand::Left, 1),
        (&both_invalid, &valid, Operand::Left, 0),
        (&valid, &both_invalid, Operand::Right, 0),
    ] {
        assert_matches!(rational_dot(left, right), Err(LaError::NonFinite {
            origin: NonFiniteOrigin::Input,
            location: NonFiniteLocation::VectorOperandEntry { operand, index, .. }, ..
        }) if operand == expected_operand && index == expected_index);
    }
}
