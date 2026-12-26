//! Allocation evidence for preserving canonical rational conversion proofs.

#![cfg(all(feature = "bench", feature = "exact"))]
#![forbid(unsafe_code)]

use std::hint::black_box;

use allocation_counter::{AllocationInfo, measure};
use pastey::paste;

use la_stack::ExactF64Conversion;

#[path = "../benches/common/bench_utils.rs"]
mod bench_utils;
#[path = "../benches/common/canonical_conversion.rs"]
mod canonical_conversion;

use canonical_conversion::{ConversionKind, canonical_conversion_input};

fn record<const D: usize>(kind: ConversionKind, operation: &str, run: impl Fn()) -> AllocationInfo {
    let counts = measure(&run);
    assert_eq!(counts.count_current, 0);
    assert_eq!(counts.bytes_current, 0);
    for _ in 0..2 {
        assert_eq!(measure(&run), counts);
    }
    println!(
        "conversion_allocation,{},{D},{operation},{},{}",
        kind.name(),
        counts.count_total,
        counts.bytes_total
    );
    counts
}

fn conversion_allocations<const D: usize>() {
    for kind in ConversionKind::ALL {
        let input = canonical_conversion_input::<D>(kind);
        let strict = record::<D>(kind, "canonical", || {
            let _ = black_box(black_box(&input).try_to_f64());
        });
        // All non-dyadic fixtures are below the highest binade.
        assert_eq!(strict.count_total, 0);
        let raw = record::<D>(kind, "raw", || {
            let _ = black_box(black_box(input.as_array()).try_to_f64());
        });
        // Here each non-dyadic denominator is odd and exceeds the numerator
        // in magnitude, so even raw inputs need no division or copies.
        assert_eq!(raw.count_total, 0);
        let rounded = record::<D>(kind, "rounded", || {
            let _ = black_box(black_box(&input).to_rounded_f64());
        });
        // The wide non-dyadic fixtures lie well inside one rounding interval.
        assert_eq!(rounded.count_total, 0);
    }
}

macro_rules! gen_conversion_allocation_tests {
    ($d:literal) => {
        paste! {
            #[test]
            fn [<canonical_conversion_allocations_ $d d>]() {
                conversion_allocations::<$d>();
            }
        }
    };
}

gen_conversion_allocation_tests!(2);
gen_conversion_allocation_tests!(3);
gen_conversion_allocation_tests!(4);
gen_conversion_allocation_tests!(5);
