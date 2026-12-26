#![forbid(unsafe_code)]

//! Borrowed coordinate reductions and spherical caller contracts.

use core::assert_matches;
use core::f64::consts::{FRAC_1_SQRT_2, SQRT_2};
use std::hint::black_box;

use allocation_counter::measure;
use la_stack::prelude::*;

#[test]
fn diagonal_direction_and_radius_ratio_survive_both_range_limits() {
    let tiny = f64::from_bits(1);
    let overflow = LaError::non_finite_computation_scalar(ArithmeticOperation::VectorNorm);
    for (radius, expected_length) in [(tiny, Ok(tiny)), (f64::MAX, Err(overflow))] {
        let coords = [radius, radius];
        let factors: NormFactors = norm_factors(&coords).unwrap().unwrap();
        assert_eq!(factors.scale(), radius);

        // The unit diagonal has two equal components whose squares sum to one.
        for x in coords {
            let unit = (x / factors.scale()) / factors.scaled_norm();
            assert!((unit - FRAC_1_SQRT_2).abs() <= f64::EPSILON);
        }
        let ratio = (factors.scale() / radius) * factors.scaled_norm();
        assert!((ratio - SQRT_2).abs() <= f64::EPSILON);

        // Forming the length first would round away the ratio or overflow.
        assert_eq!(Vector::try_new(coords).unwrap().norm(), expected_length);
    }
}

#[test]
fn signed_three_four_five_direction_and_distinct_radius() {
    for step in [f64::from_bits(1), 1.0, 2.0_f64.powi(1021)] {
        let coords = [3.0 * step, -4.0 * step, -0.0];
        let factors = norm_factors(&coords).unwrap().unwrap();
        assert_eq!(factors.scale(), 4.0 * step);
        assert_eq!(factors.scaled_norm(), 1.25);
        let unit = coords.map(|x| (x / factors.scale()) / factors.scaled_norm());
        assert_eq!(unit, [0.6, -0.8, 0.0]);
        let radius = 2.0 * step;
        assert_eq!((factors.scale() / radius) * factors.scaled_norm(), 2.5);
        let length = factors.scale() * factors.scaled_norm();
        assert_eq!(length, 5.0 * step);
        assert_eq!(Vector::try_new(coords).unwrap().norm(), Ok(length));
    }
}

#[test]
fn mixed_scales_retain_the_dominant_coordinates_in_either_order() {
    let tiny = f64::from_bits(1);
    let mut coords = [tiny, -0.0, 1.0, -f64::MAX, f64::MAX];
    for _ in 0..2 {
        let factors = norm_factors(&coords).unwrap().unwrap();
        assert_eq!(factors.scale(), f64::MAX);
        assert_eq!(factors.scaled_norm(), SQRT_2);
        coords.reverse();
    }
    let axis = norm_factors(&[-tiny]).unwrap().unwrap();
    assert_eq!((axis.scale(), axis.scaled_norm()), (tiny, 1.0));
}

#[test]
fn zero_length_has_no_factors() {
    for coords in [&[][..], &[0.0], &[-0.0], &[0.0, -0.0, 0.0]] {
        assert_eq!(norm_factors(coords), Ok(None));
    }
}

#[test]
fn first_nonfinite_coordinate_has_input_provenance() {
    for invalid in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for index in 0..4 {
            let mut coords = [-0.0, f64::MAX, 1.0, f64::NAN];
            coords[index] = invalid;
            assert_matches!(
                norm_factors(&coords),
                Err(LaError::NonFinite {
                    origin: NonFiniteOrigin::Input,
                    location: NonFiniteLocation::VectorEntry { index: found, .. },
                    ..
                }) if found == index
            );
        }
    }
}

#[test]
fn borrowed_slice_beyond_matrix_dispatch_uses_no_heap() {
    let mut coords = [0.0; MAX_STACK_MATRIX_DISPATCH_DIM + 2];
    coords[0] = 3.0;
    coords[MAX_STACK_MATRIX_DISPATCH_DIM + 1] = -4.0;
    let counts = measure(|| {
        let factors = norm_factors(black_box(coords.as_slice())).unwrap().unwrap();
        assert_eq!(factors.scale(), 4.0);
        assert_eq!(factors.scaled_norm(), 1.25);
    });
    assert_eq!(counts.count_total, 0);
}
