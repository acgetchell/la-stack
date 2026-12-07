#!/usr/bin/env bash
set -euo pipefail

# Run from the repository root after building and checking both compilers.
study="$PWD/target/compiler-study-347"
cd "$study/input"
for session in 1 2; do
	compilers=(1.99.1 1.100.0)
	if [[ "$session" == 2 ]]; then compilers=(1.100.0 1.99.1); fi
	for compiler in "${compilers[@]}"; do
		export CRITERION_HOME="$study/results/session-$session/$compiler"
		mkdir -p "$CRITERION_HOME"
		for suite in vs_linalg exact linear_form; do
			case "$suite" in
			vs_linalg) filter='^d4/la_stack_(det|lu_solve|ldlt_solve)$' ;;
			exact) filter='^(exact_d4/(det_direct_with_errbound|det_sign_exact)|exact_near_singular_3x3/(det_sign_exact|solve_exact))$' ;;
			linear_form) filter='^linear_form_d4_prepared/cancellation/difference$' ;;
			esac
			binary=$(jq --slurp --exit-status --raw-output --arg suite "$suite" '[.[] | select(.reason == "compiler-artifact" and .target.name == $suite and .executable != null) | .executable] | select(length == 1) | first' "$study/build-$compiler.json")
			[[ "$binary" == "$study/build-$compiler/"* ]]
			"$binary" --list "$filter" >"$CRITERION_HOME/$suite.list"
			"$binary" --test "$filter" >"$CRITERION_HOME/$suite.preflight" 2>&1
			"$binary" --bench "$filter" --noplot --sample-size 100 --warm-up-time 3 --measurement-time 5 --nresamples 100000 >"$CRITERION_HOME/$suite.log" 2>&1
		done
	done
done
