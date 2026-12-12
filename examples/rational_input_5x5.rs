#![forbid(unsafe_code)]

//! Solve a rational 5×5 system and evaluate an exact linear objective.
//!
//! [`RationalMatrix::solve`] preserves a perturbation lost in the singular
//! binary64 system. Evaluate the objective with [`RationalVector::dot`] or
//! [`rational_dot`] for borrowed slices.
//!
//! Run `cargo run --locked --features exact --example rational_input_5x5`.

use la_stack::prelude::*;

fn main() -> Result<(), LaError> {
    let epsilon = BigRational::new(1.into(), (1_u64 << 60).into());
    let matrix = RationalMatrix::<5>::try_from_fn(|row, col| match (row, col) {
        (1, 1) => BigRational::ONE + &epsilon,
        (0, 1) | (1, 0) => BigRational::ONE,
        _ if row == col => BigRational::ONE,
        _ => BigRational::ZERO,
    })?;
    let rhs = RationalVector::try_new([
        BigRational::ZERO,
        -&epsilon,
        BigRational::from_integer(2.into()),
        BigRational::from_integer(3.into()),
        BigRational::from_integer(4.into()),
    ])?;

    let exact_solution = matrix.solve(&rhs)?;
    // Use matrix.det_sign() instead when only the sign is needed.
    let determinant = matrix.det();
    assert_eq!(determinant, epsilon);
    assert!(determinant.is_positive());
    assert_eq!(
        exact_solution.as_array(),
        &[1, -1, 2, 3, 4].map(|value| BigRational::from_integer(value.into())),
    );
    println!("exact determinant: {determinant}");
    println!("exact solution: {:?}", exact_solution.as_array());

    let objective = RationalVector::try_new([
        BigRational::new(1.into(), 3.into()),
        BigRational::new(1.into(), 2.into()),
        BigRational::ZERO,
        BigRational::ZERO,
        BigRational::new(1.into(), 4.into()),
    ])?;
    // For the known solution [1, -1, 2, 3, 4], the objective is 1/3 - 1/2 + 1.
    let expected = BigRational::new(5.into(), 6.into());
    let value = objective.dot(&exact_solution);
    assert_eq!(value, expected);

    // Borrowed slices support runtime lengths and check shape and denominators.
    let weights = objective.as_array().as_slice();
    let values = exact_solution.as_array().as_slice();
    assert_eq!(rational_dot(weights, values)?, expected);
    assert!(matches!(
        rational_dot(weights, &values[..4]),
        Err(LaError::DimensionMismatch {
            left: 5,
            right: 4,
            ..
        })
    ));
    println!("exact objective: {value}");

    let epsilon_f64 = epsilon.try_to_f64()?;
    assert_eq!((1.0 + epsilon_f64).to_bits(), 1.0_f64.to_bits());
    let f64_matrix = Matrix::<5>::try_from_rows([
        [1.0, 1.0, 0.0, 0.0, 0.0],
        [1.0, 1.0 + epsilon_f64, 0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 1.0],
    ])?;
    // The second pivot vanishes before substitution can begin.
    let factorization = f64_matrix.lu(DEFAULT_SINGULAR_TOL);
    assert_eq!(
        factorization,
        Err(LaError::singular_numerical(
            1,
            FactorizationKind::Lu,
            0.0,
            DEFAULT_SINGULAR_TOL.get(),
        )),
    );

    println!("1.0 + 2^-60 supplied as f64: {}", 1.0 + epsilon_f64);
    println!("LU from f64 inputs: {factorization:?}");

    Ok(())
}
