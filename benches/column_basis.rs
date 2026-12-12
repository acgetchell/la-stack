#![forbid(unsafe_code)]

//! Rectangular column selection with independently known ranks and pivot sets.

use std::{array::from_fn, hint::black_box};

use criterion::Criterion;

use la_stack::{Tolerance, column_basis};

#[path = "common/bench_utils.rs"]
mod bench_utils;
use bench_utils::OrAbort;

enum Pattern {
    LeadingIdentity(f64),
    RankOne,
    NearDependent,
}

fn register<const R: usize, const C: usize>(c: &mut Criterion) {
    let pivots = from_fn::<_, R, _>(|i| i);
    for (name, pattern) in [
        ("full_rank", Pattern::LeadingIdentity(1.0)),
        ("rank_one", Pattern::RankOne),
        ("near_dependent", Pattern::NearDependent),
        ("small", Pattern::LeadingIdentity(2.0_f64.powi(-900))),
        ("large", Pattern::LeadingIdentity(2.0_f64.powi(900))),
    ] {
        // Each construction gives its rank independently of floating elimination.
        let (rows, scale, rank) = match pattern {
            Pattern::LeadingIdentity(scale) => {
                let rows =
                    from_fn(|r| from_fn(|col| if r == col || col >= R { scale } else { 0.0 }));
                (rows, scale, R.min(C))
            }
            Pattern::RankOne => ([[1.0; C]; R], 1.0, 1),
            Pattern::NearDependent => {
                let diagonal = 1.0 + 2.0_f64.powi(-30);
                let rows = from_fn(|r| from_fn(|col| if r == col { diagonal } else { 1.0 }));
                (rows, 1.0, R.min(C))
            }
        };
        let tol = Tolerance::try_new(scale * 1e-12).or_abort("basis tolerance");
        assert_eq!(
            column_basis(&rows, tol)
                .or_abort("basis validation")
                .columns(),
            &pivots[..rank]
        );
        c.bench_function(&format!("column_basis/{R}x{C}/{name}"), |b| {
            b.iter(|| {
                black_box(column_basis(black_box(&rows), black_box(tol)).or_abort("column basis"))
            });
        });
    }
}

fn affine<const R: usize, const C: usize>(c: &mut Criterion) {
    let rows: [[f64; C]; R] =
        from_fn(|r| from_fn(|col| f64::from(col == C - 1 || (r > 0 && col == r - 1))));
    let expected = from_fn::<_, R, _>(|i| if i + 1 == R { C - 1 } else { i });
    let tol = Tolerance::try_new(1e-12).or_abort("affine tolerance");
    assert_eq!(
        column_basis(&rows, tol)
            .or_abort("affine validation")
            .columns(),
        expected
    );
    c.bench_function(&format!("column_basis/{R}x{C}/shared_face"), |b| {
        b.iter(|| {
            black_box(column_basis(black_box(&rows), black_box(tol)).or_abort("affine basis"))
        });
    });
}

fn main() {
    let mut c = Criterion::default().configure_from_args();
    register::<2, 2>(&mut c);
    register::<3, 3>(&mut c);
    register::<4, 4>(&mut c);
    register::<5, 5>(&mut c);
    register::<5, 2>(&mut c);
    register::<4, 6>(&mut c);
    register::<5, 8>(&mut c);
    register::<6, 10>(&mut c);
    register::<7, 12>(&mut c);
    register::<8, 14>(&mut c);
    affine::<2, 3>(&mut c);
    affine::<3, 4>(&mut c);
    affine::<4, 5>(&mut c);
    affine::<5, 6>(&mut c);
    affine::<6, 7>(&mut c);
    c.final_summary();
}
