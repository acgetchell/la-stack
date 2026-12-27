# Captured native commands run in the measured checkout with its phase environment.
# Pass "list" to discover Criterion IDs or "test" to exercise cases without timing.

# Standalone gates use the same build layout as the measurement driver.
export CARGO_TARGET_DIR := env("CARGO_TARGET_DIR", "target/build")
export CARGO_BUILD_BUILD_DIR := env("CARGO_BUILD_BUILD_DIR", CARGO_TARGET_DIR / "intermediates")

# Cargo runs benches from each package root, including benches/comparison.
# Resolve the shared output tree before those working directories change.
export CRITERION_HOME := absolute_path(env("CRITERION_HOME", "target/criterion"))

# Compare native targets on the measured host regardless of a caller's target override.
host_target := `rustc --print host-tuple`

# Keep every prepared angle and solve. Sample adapter costs on contrasting
# inputs and exercise conversion boundaries at two representative dimensions.
angle_cases := '/prepared_vector$|^angle_d[3-6]/(dense|subnormal)/(borrowed_slice|construct_then_angle)$'
exact_cases := '^(canonical_conversion_(.*_d[35]|(dyadic|non_dyadic)_d[24])/|exact_(d[2-5]|random_corpus_d[2-5]|near_singular_3x3|large_entries_3x3|hilbert_[45]x[45])/|rational_input_.*d[2-8]/(det_sign_row_cleared_bareiss|det_row_cleared_bareiss|solve_row_cleared_bareiss)$)'
solve_cases := '/prepared$|^rational_solve/(diagonal|dense)/(dyadic|rational)_d[248]/(construct|adapter)$'

# A standalone gate has no preceding benchmark discovery to build the release library.
[private]
_gate-release features="bench,exact": && _readme-input-check
    cargo build --locked --release --lib --target {{ host_target }} --features {{ quote(features) }}

# Discovery and integration gates must both compile without the generated README.
[private]
[script("uv", "run", "--locked", "--no-sync", "python", "-I")]
_readme-input-check:
    import json
    import re
    import subprocess
    from pathlib import Path

    # Cargo resolves build directory templates and platform-specific cache paths.
    metadata = subprocess.check_output(["cargo", "metadata", "--locked", "--no-deps", "--format-version", "1"])
    root = Path(json.loads(metadata)["build_directory"]).resolve(strict=True)
    profiles = set()
    files = sorted(root.rglob("la_stack-*.d"))
    if not files:
        raise SystemExit("missing la-stack compiler dependency files")
    for path in files:
        if not re.fullmatch(r"la_stack-[0-9a-f]+\.d", path.name):
            raise SystemExit(f"unexpected la-stack dependency filename: {path}")
        if path.is_symlink() or path.resolve(strict=True) != path:
            raise SystemExit(f"aliased compiler dependency file: {path}")
        data = path.read_bytes().lower().replace(b"\\", b"/")
        if b"src/lib.rs" not in data:
            raise SystemExit(f"missing library input in compiler dependency file: {path}")
        if b"readme.md" in data:
            raise SystemExit("benchmark compilation reads README.md; include it only during rustdoc")
        profiles.update(set(path.relative_to(root).parts) & {"debug", "release"})
    if profiles != {"debug", "release"}:
        raise SystemExit("missing benchmark-discovery or correctness-gate compiler dependencies")

column-basis mode="measure": (native "column_basis" "" "bench" mode)

common-public-default mode="measure" sample="": (native "vs_linalg" '^d[0-9]+/la_stack_' "bench" mode sample) (default-operations mode sample)

common-public-exact mode="measure" sample="": (native "exact" exact_cases "bench,exact" mode sample) (native "rational_solve" solve_cases "bench,exact" mode sample) (native "public_api" '^public_exact_' "bench,exact" mode sample)

# One-shot solves share a suite with the two peer libraries.
core-default mode="measure": (native "vs_linalg" '^d[0-9]+/la_stack_(det.*|dot|inf_norm.*|ldlt.*|lu|lu_pivoting|lu_ill_conditioned|norm2.*|solve_from_.*)$' "bench" mode) (default-operations mode)

default-operations mode="measure" sample="": (native "angle" angle_cases "bench" mode sample) (native "gram" '/la_stack$' "bench" mode sample) (native "interval" "" "bench" mode sample) (native "linear_form" "" "bench" mode sample) (native "public_api" "" "bench" mode sample)

gate: && _gate-release
    cargo test --locked --target {{ host_target }} --workspace --features bench,exact --test vs_linalg_inputs --test exact_bench_config

gate-column-basis: && (_gate-release "bench")
    cargo test --locked --target {{ host_target }} --features bench --test column_basis

gate-interval-solve: && _gate-release
    cargo test --locked --target {{ host_target }} --features bench,exact --test interval_solve

# The eight peer metrics also run against v0.6.0, before D=5 determinant bounds.
gate-peers: && (_gate-release "bench")
    cargo test --locked --target {{ host_target }} -p la-stack-comparison --features peers --test vs_linalg_inputs

gate-polynomial: && _gate-release
    cargo test --locked --target {{ host_target }} --features bench,exact --test polynomial_bench_inputs

gate-rational-dot: && _gate-release
    cargo test --locked --target {{ host_target }} --features bench,exact --test rational_dot

interval-solve mode="measure": (native "interval_solve" "" "bench" mode)

la-stack mode="measure" sample="": (public-default mode sample) (public-exact mode sample)

solve mode="measure": (native "vs_linalg" '^d(2|3|4|5|8|16|32|64)/(la_stack_solve|(nalgebra|faer)_lu_solve)$' "bench" mode)

# Shared native argument construction keeps discovery and measurement identical.
native suite filter features mode="measure" sample="":
    #!/usr/bin/env bash
    set -euo pipefail
    args=(--noplot)
    case {{ quote(mode) }} in
        list) args+=(--list) ;;
        test) args+=(--test) ;;
        measure) ;;
        *) echo "unknown acquisition mode" >&2; exit 2 ;;
    esac
    if [[ -n {{ quote(sample) }} ]]; then args+=(--save-baseline {{ quote(sample) }}); fi
    package=la-stack
    if [[ {{ quote(suite) }} == vs_linalg ]]; then package=la-stack-comparison; fi
    cargo bench --locked --target {{ host_target }} -p "$package" --features {{ quote(features) }} --bench {{ quote(suite) }} -- {{ quote(filter) }} "${args[@]}"

# Eight comparable operations, each on the same three libraries and eight dimensions.
peer-metrics mode="measure": (native "vs_linalg" '^d(2|3|4|5|8|16|32|64)/((la_stack|nalgebra|faer)_(det_from_lu|det_via_lu|inf_norm|lu|lu_solve|solve_from_lu)|(la_stack|nalgebra)_dot|faer_dot_native|(la_stack|faer)_norm2_sq|nalgebra_norm_squared)$' "peers" mode)

polynomial mode="measure": (native "polynomial" "" "bench,exact" mode)

public-default mode="measure" sample="": (common-public-default mode sample) (native "column_basis" "" "bench" mode sample) (native "interval_solve" "" "bench" mode sample)

public-exact mode="measure" sample="": (common-public-exact mode sample) (native "polynomial" "" "bench,exact" mode sample) (native "rational_dot" "" "bench,exact" mode sample)

rational-dot mode="measure": (native "rational_dot" "" "bench,exact" mode)
