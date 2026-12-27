#![forbid(unsafe_code)]

//! Const evaluation, rounding boundaries and error contracts for Cramer solves.

use std::hint::black_box;

use la_stack::prelude::*;
use pastey::paste;

const fn solve<const D: usize>(
    rows: [[f64; D]; D],
    rhs: [f64; D],
) -> Result<Option<Vector<D>>, LaError> {
    let a = match Matrix::try_from_rows(rows) {
        Ok(value) => value,
        Err(error) => return Err(error),
    };
    match Vector::try_new(rhs) {
        Ok(b) => a.solve_direct(b),
        Err(error) => Err(error),
    }
}

fn bits<const D: usize>(x: Vector<D>) -> [u64; D] {
    x.into_array().map(f64::to_bits)
}

fn checked<const D: usize>(rows: [[f64; D]; D], rhs: [f64; D]) -> Result<[u64; D], LaError> {
    let a = Matrix::try_from_rows(rows).unwrap();
    let b = Vector::try_new(rhs).unwrap();
    let actual = black_box(a)
        .solve_direct(black_box(b))
        .map(|x| bits(x.unwrap()));
    #[cfg(feature = "exact")]
    assert_eq!(
        actual,
        a.solve_exact(b).and_then(|x| x.to_rounded_f64()).map(bits)
    );
    actual
}

#[test]
fn dimension_boundaries_and_failures_are_const() {
    const EMPTY: Result<Option<Vector<0>>, LaError> = solve([], []);
    const ONE: Result<Option<Vector<1>>, LaError> = solve([[-3.0]], [1.0]);
    const LARGE: Result<Option<Vector<6>>, LaError> = solve([[0.0; 6]; 6], [0.0; 6]);
    const SINGULAR: Result<Option<Vector<3>>, LaError> = solve(
        [[0.0, 0.0, 1.0], [1.0, 2.0, 0.0], [2.0, 4.0, 1.0]],
        [1.0; 3],
    );
    const OVERFLOW: Result<Option<Vector<2>>, LaError> =
        solve([[1.0, 0.0], [0.0, 0.5]], [1.0, f64::MAX]);
    assert_eq!(EMPTY, Ok(Some(Vector::zero())));
    assert_eq!(bits(ONE.unwrap().unwrap()), [(-1.0_f64 / 3.0).to_bits()]);
    assert_eq!(LARGE, Ok(None));
    assert_eq!(SINGULAR, Err(LaError::singular_exact(1)));
    assert_eq!(
        OVERFLOW,
        Err(LaError::unrepresentable(
            Some(1),
            UnrepresentableReason::NotFinite
        ))
    );
}

#[test]
fn nontrivial_five_by_five_is_const() {
    const ROWS: [[f64; 5]; 5] = [
        [0.0, 2.0, -1.0, 1.0, 3.0],
        [4.0, -1.0, 2.0, 0.0, 1.0],
        [1.0, 3.0, 5.0, -2.0, 0.0],
        [2.0, 0.0, -1.0, 4.0, 1.0],
        [-1.0, 2.0, 0.0, 1.0, 6.0],
    ];
    const RHS: [f64; 5] = [20.0, 13.0, 14.0, 20.0, 37.0];
    const X: Result<Option<Vector<5>>, LaError> = solve(ROWS, RHS);
    let expected = [1.0, 2.0, 3.0, 4.0, 5.0].map(f64::to_bits);
    assert_eq!(bits(X.unwrap().unwrap()), expected);
    assert_eq!(checked(ROWS, RHS), Ok(expected));
}

#[test]
fn rounding_the_denominator_first_changes_the_answer() {
    let s = 2.0_f64.powi(52) + 3.0;
    assert_eq!((s / (3.0 * s)).to_bits(), 0x3fd5_5555_5555_5556);
    assert_eq!(
        checked([[3.0, 0.0], [0.0, s]], [1.0, 0.0]),
        Ok([0x3fd5_5555_5555_5555, 0])
    );
}

#[test]
fn determinant_range_does_not_limit_the_solution() {
    for s in [
        2.0_f64.powi(210),
        2.0_f64.powi(-220),
        f64::MAX,
        f64::from_bits(1),
    ] {
        let mut rows = [[0.0; 5]; 5];
        for (i, row) in rows.iter_mut().enumerate() {
            row[i] = s;
        }
        assert_eq!(checked(rows, [s; 5]), Ok([1.0_f64.to_bits(); 5]));
    }
}

#[test]
fn cancellation_across_a_word_boundary_preserves_the_solution() {
    // On the 2^-5370 determinant grid, 64 starts a new 64-bit word.
    // Subtracting its predecessor borrows across that boundary, leaving 2^-47.
    let scale = 64.0_f64;
    let rows = [[scale, scale.next_down()], [1.0, 1.0]];
    let rhs = [scale.next_up(), 1.0];
    assert_eq!(checked(rows, rhs), Ok([3.0, -2.0].map(f64::to_bits)));
}

#[test]
fn midpoint_comparison_across_a_power_of_two() {
    // x[0] = (1 - t) / (1 - 2^-53 + t). At t = 0 the numerator is 1
    // and the denominator times the midpoint 1 + 2^-53 is 1 - 2^-106.
    // At t = 2^-80 the two quantities switch sides of 1.
    let one = 1.0_f64;
    for (t, expected) in [(0.0, one.next_up()), (2.0_f64.powi(-80), one)] {
        let rows = [[one.next_down(), -t], [one, one]];
        assert_eq!(
            checked(rows, [one, -one]),
            Ok([expected, -2.0].map(f64::to_bits))
        );
    }
}

#[test]
fn low_denominator_bit_breaks_a_rounding_tie() {
    let one = 1.0_f64;
    let rhs = [one.next_up(), one];
    // The numerator 1 + 3·2^-53 is exactly halfway between neighbors.
    // Dividing by 1 + 2^-133 moves it just below the tie.
    for (entry, expected) in [
        (0.0, one.next_up().next_up()),
        (2.0_f64.powi(-80), one.next_up()),
    ] {
        let rows = [[one, -f64::EPSILON / 2.0], [entry, one]];
        assert_eq!(checked(rows, rhs), Ok([expected.to_bits(), one.to_bits()]));
    }
}

#[test]
fn tiny_perturbation_decides_a_midpoint_with_a_large_denominator() {
    let scale = 2.0_f64.powi(1023);
    let mut rows = [[0.0; 5]; 5];
    for (i, row) in rows.iter_mut().enumerate() {
        row[i] = scale;
    }
    rows[0][1] = -scale;
    rows[0][4] = -scale;
    // det(A) = 2^5115. The low bit of b[4] moves x[0] by 2^-2097
    // around 1 + 2^-53, even though x[4] itself rounds to signed zero.
    let tiny = f64::from_bits(1);
    let one = 1.0_f64;
    for (last, first, zero) in [
        (-tiny, one, -0.0_f64),
        (0.0, one, 0.0),
        (tiny, one.next_up(), 0.0),
    ] {
        let x = checked(rows, [scale, 2.0_f64.powi(970), 0.0, 0.0, last]).unwrap();
        assert_eq!(x[0], first.to_bits());
        assert_eq!(x[4], zero.to_bits());
    }
}

fn verify_dimension<const D: usize>() {
    let identity = Matrix::<D>::identity().into_rows();
    let mut rows = identity;
    let mut rhs = [0.0; D];
    rows[0][1] = 1.0;
    rows[1][0] = 1.0;
    rows[1][1] = 1.0_f64.next_up();
    rhs[0] = 1.0;
    rhs[1] = 1.0;
    let mut expected = [0; D];
    expected[0] = 1.0_f64.to_bits();
    for _ in 0..D {
        assert_eq!(checked(rows, rhs), Ok(expected));
        rows.rotate_left(1);
        rhs.rotate_left(1);
    }
    for pivot in 0..D {
        rows = identity;
        for row in &mut rows {
            row[pivot] = if pivot == 0 { 0.0 } else { row[0] };
        }
        rows.reverse();
        assert_eq!(checked(rows, rhs), Err(LaError::singular_exact(pivot)));
    }

    // A unit triangular system gives x[0] = rhs[0] + rhs[1] exactly.
    rows = identity;
    rows[0][1] = -1.0;
    let one = 1.0_f64;
    let half = f64::EPSILON / 2.0;
    let overflow_half = 2.0_f64.powi(970);
    for (first, second, rounded) in [
        (one, half.next_down(), one),
        (one, half, one),
        (one, half.next_up(), one.next_up()),
        (one.next_up(), half, one.next_up().next_up()),
        (f64::MAX, overflow_half.next_down(), f64::MAX),
    ] {
        rhs[0] = first;
        rhs[1] = second;
        assert_eq!(checked(rows, rhs).unwrap()[0], rounded.to_bits());
    }
    rhs[1] = overflow_half;
    assert_eq!(
        checked(rows, rhs),
        Err(LaError::unrepresentable(
            Some(0),
            UnrepresentableReason::NotFinite
        ))
    );

    rows = identity;
    rows[0][0] = -2.0;
    for (input, rounded) in [
        (0, 0),
        (1, (-0.0_f64).to_bits()),
        (3, (-f64::from_bits(2)).to_bits()),
    ] {
        rhs[0] = f64::from_bits(input);
        assert_eq!(checked(rows, rhs).unwrap()[0], rounded);
    }
}

macro_rules! direct_tests {
    ($d:literal) => {
        paste! {
            #[test]
            fn [<direct_solve_ $d d>]() {
                const X: Result<Option<Vector<$d>>, LaError> =
                    solve(Matrix::<$d>::identity().into_rows(), [1.0; $d]);
                assert_eq!(bits(X.unwrap().unwrap()), [1.0_f64.to_bits(); $d]);
                verify_dimension::<$d>();
            }
        }
    };
}

direct_tests!(2);
direct_tests!(3);
direct_tests!(4);
direct_tests!(5);

#[test]
fn runtime_success_and_failure_do_not_allocate() {
    let identity = Matrix::<5>::identity();
    let mut tiny = identity;
    tiny.set(3, 3, f64::from_bits(1)).unwrap();
    let mut deficient = identity;
    deficient.set(4, 4, 0.0).unwrap();
    let b = Vector::try_new([1.0; 5]).unwrap();
    for (a, expected) in [
        (identity, Ok(Some(b))),
        (deficient, Err(LaError::singular_exact(4))),
        (
            tiny,
            Err(LaError::unrepresentable(
                Some(3),
                UnrepresentableReason::NotFinite,
            )),
        ),
    ] {
        let counts = allocation_counter::measure(|| {
            assert_eq!(black_box(black_box(a).solve_direct(black_box(b))), expected);
        });
        assert_eq!(counts.count_total, 0);
    }
}

fn check_dispatch<const D: usize>() {
    let zero = Tolerance::try_new(0.0).unwrap();
    let b = Vector::try_new([1.0; D]).unwrap();
    let mut a = Matrix::<D>::identity();
    if D != 0 {
        a.set(0, 0, 1.0e-18).unwrap();
    }
    let expected = a.lu(zero).unwrap().solve(b).unwrap();
    assert_eq!(bits(a.solve(b).unwrap()), bits(expected));
    if D == 0 {
        assert_eq!(a.solve_direct(b), Ok(Some(b)));
        return;
    }
    a.set(0, 0, 0.0).unwrap();
    assert_eq!(
        a.solve(b),
        Err(LaError::singular_numerical(
            0,
            FactorizationKind::Lu,
            0.0,
            0.0
        ))
    );
    a.set(0, 0, f64::from_bits(1)).unwrap();
    assert_eq!(
        a.solve(b),
        Err(LaError::non_finite_computation_step(
            ArithmeticOperation::LuSolve,
            0
        ))
    );
    if D <= 5 {
        assert_eq!(
            a.solve_direct(b),
            Err(LaError::unrepresentable(
                Some(0),
                UnrepresentableReason::NotFinite
            ))
        );
    } else {
        assert_eq!(a.solve_direct(b), Ok(None));
    }
}

#[test]
fn runtime_solve_preserves_a_zero_lu_pivot_on_an_invertible_matrix() {
    // The stored determinant is -2^-54. The rounded LU multiplier equals
    // the bottom-right entry, so elimination cancels the second pivot.
    let rows = [[3.0, 1.0], [1.0, 1.0 / 3.0]];
    let rhs = [3.0, 1.0];
    let a = Matrix::try_from_rows(rows).unwrap();
    let b = Vector::try_new(rhs).unwrap();
    assert_eq!(
        a.solve(b),
        Err(LaError::singular_numerical(
            1,
            FactorizationKind::Lu,
            0.0,
            0.0
        ))
    );
    assert_eq!(checked(rows, rhs), Ok([1.0_f64.to_bits(), 0]));
}

#[test]
fn runtime_solve_preserves_zero_tolerance_lu_across_direct_boundary() {
    check_dispatch::<0>();
    check_dispatch::<1>();
    check_dispatch::<2>();
    check_dispatch::<3>();
    check_dispatch::<4>();
    check_dispatch::<5>();
    check_dispatch::<6>();
}
