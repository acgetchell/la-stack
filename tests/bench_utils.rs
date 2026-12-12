#![forbid(unsafe_code)]

//! Check the benchmark failure messages once across all fixture suites.

#[path = "../benches/common/bench_utils.rs"]
mod bench_utils;
use bench_utils::OrAbort;

#[test]
fn returns_result_and_option_values() {
    assert_eq!(Ok::<_, &str>(7).or_abort("successful result"), 7);
    assert_eq!(Some(11).or_abort("present option"), 11);
}

#[test]
#[should_panic(expected = "fallible setup failed: fixture error")]
fn result_error_preserves_context_and_error() {
    Err::<(), _>("fixture error").or_abort("fallible setup");
}

#[test]
#[should_panic(expected = "optional setup returned no result")]
fn missing_option_preserves_context() {
    None::<()>.or_abort("optional setup");
}
