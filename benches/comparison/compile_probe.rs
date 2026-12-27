#![forbid(unsafe_code)]

//! Standalone rustc input for the paired compilation benchmark.

mod known_system;
use known_system::System;

const D: usize = match usize::from_str_radix(env!("SOLVE_DIM"), 10) {
    Ok(d @ 2..=5) => d,
    _ => panic!("expected dimension 2 through 5"),
};

// Remove the solve expression entirely from the control. A cfg! condition
// can still trigger evaluation of a constant in the untaken branch.
#[cfg(feature = "bench")]
const ANSWER: [f64; D] = System::<D>::SOLUTION;
#[cfg(literal)]
const ANSWER: [f64; D] = System::<D>::INPUT.literal;

const _: () = {
    let input = System::<D>::INPUT;
    let mut i = 0;
    while i < D {
        assert!(ANSWER[i].to_bits() == input.literal[i].to_bits());
        let mut sum = 0.0;
        let mut j = 0;
        while j < D {
            sum = input.matrix.as_rows()[i][j].mul_add(ANSWER[j], sum);
            j += 1;
        }
        assert!(sum == input.rhs.as_array()[i]);
        i += 1;
    }
};

/// Materialize the result in the optimized consumer object.
#[inline(never)]
pub fn solution() -> [f64; D] {
    ANSWER
}
