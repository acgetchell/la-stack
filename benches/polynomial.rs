#![forbid(unsafe_code)]

//! Sparse polynomial construction and determinants for coincident lifted points.

use std::collections::BTreeMap;
use std::hint::black_box;

use criterion::Criterion;

use la_stack::{BigRational, SparsePolynomial, polynomial_determinant};

#[path = "common/bench_utils.rs"]
mod bench_utils;
#[path = "common/polynomial.rs"]
mod polynomial;

use bench_utils::OrAbort;
use polynomial::{BUDGET, coincident_lifted};

fn register_construction(criterion: &mut Criterion) {
    // The linear terms cancel and the cubic coefficient is 1/2 + 1/6.
    let terms = [
        (3, BigRational::new_raw(2.into(), 4.into())),
        (1, BigRational::ONE),
        (3, BigRational::new_raw(1.into(), 6.into())),
        (1, -BigRational::ONE),
    ];
    let construct = || {
        SparsePolynomial::try_from_terms(black_box(&terms).iter().cloned())
            .or_abort("valid rational coefficients")
    };
    let expected = BTreeMap::from([(3, BigRational::new(2.into(), 3.into()))]);
    assert_eq!(construct().terms(), &expected);
    let mut group = criterion.benchmark_group("polynomial");
    group.bench_function("from_terms", |bencher| bencher.iter(construct));
    group.finish();
}

fn register<const N: usize>(criterion: &mut Criterion) {
    let input = coincident_lifted::<N>();
    let mut group = criterion.benchmark_group(format!("polynomial/coincident_lifted/order{N}"));
    group.bench_function("determinant", |bencher| {
        bencher.iter(|| {
            let determinant = polynomial_determinant(black_box(input.matrix()), black_box(BUDGET))
                .or_abort("validated fixture fits the consumer budget");
            black_box(determinant.leading_term());
            black_box(determinant)
        });
    });
    group.finish();
}

fn main() {
    let mut criterion = Criterion::default().configure_from_args();
    register_construction(&mut criterion);
    register::<4>(&mut criterion);
    register::<5>(&mut criterion);
    register::<6>(&mut criterion);
    register::<7>(&mut criterion);
    register::<8>(&mut criterion);
    criterion.final_summary();
}
