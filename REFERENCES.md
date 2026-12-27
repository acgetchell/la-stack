# References and citations

## Contents

- [How to cite this library](#how-to-cite-this-library)
- [AI-Assisted Development Tools](#ai-assisted-development-tools)
- [Linear algebra algorithms](#linear-algebra-algorithms)
  - [Absolute error bound for closed-form determinants](#absolute-error-bound-for-closed-form-determinants)
  - [Certified fixed-vector reductions](#certified-fixed-vector-reductions)
  - [Correctly rounded direct solves](#correctly-rounded-direct-solves)
  - [Exact determinant sign](#exact-determinant-sign-adaptive-precision-integer-arithmetic)
  - [Exact linear system solve](#exact-linear-system-solve-hybrid-bareiss--bigrational)
  - [Exact rational inputs](#exact-rational-inputs-and-row-denominator-clearing)
  - [Exact sparse polynomial determinants](#exact-sparse-polynomial-determinants)
  - [Exact-to-binary64 conversion](#exact-to-binary64-conversion)
  - [f64 → integer decomposition](#f64--integer-decomposition-decompose_proven_finite_f64)
  - [Gram matrices and geometric measures](#gram-matrices-and-geometric-measures)
  - [Interval arithmetic, division, and reciprocals](#interval-arithmetic-division-and-reciprocals)
  - [Interval linear solves](#interval-linear-solves)
  - [LDLᵀ factorization](#ldlt-factorization)
  - [LU decomposition](#lu-decomposition-gaussian-elimination-with-partial-pivoting)
  - [Outward-rounded interval determinant sign](#outward-rounded-interval-determinant-sign)
  - [Rectangular column selection](#rectangular-column-selection)
  - [Scaled determinant products](#scaled-determinant-products)
  - [Scaled Euclidean vector norm](#scaled-euclidean-vector-norm)
  - [Unsigned vector angles](#unsigned-vector-angles)
- [References](#references)

## How to cite this library

If you use this library in your research or project, please cite it using the information in
[CITATION.cff](CITATION.cff). This file contains structured citation metadata that can be
processed by GitHub and other platforms.

Tagged releases are archived on Zenodo under the all-versions concept DOI
[10.5281/zenodo.18158926](https://doi.org/10.5281/zenodo.18158926).

## AI-Assisted Development Tools

- Anthropic. "Claude." <https://www.anthropic.com/claude>.
- CodeRabbit AI, Inc. "CodeRabbit." <https://coderabbit.ai/>.
- KiloCode. "KiloCode AI Engineering Assistant." <https://kilocode.ai/>.
- OpenAI. "ChatGPT." <https://openai.com/chatgpt>.
- OpenAI. "Codex." <https://openai.com/codex/>.
- Warp Dev, Inc. "WARP." <https://www.warp.dev/>.

All AI-generated output was reviewed and/or edited by the maintainer.
No generated content was used without human oversight.

## Linear algebra algorithms

### Absolute error bound for closed-form determinants

`Matrix::det_direct_with_errbound()` pairs the closed-form estimate with a
conservative Shewchuk-style absolute error bound \[[8]\]. For dimensions 2–4,
the analysis assumes every rounded intermediate is normal or an exact
structural zero. The returned bound is the rounded product
`fl(ERR_COEFF_D · p_hat)`, where `p_hat` is the computed approximation to
`p(|A|) = perm(|A|)`, the absolute Leibniz sum. The dimension-specific constants
`ERR_COEFF_2`, `ERR_COEFF_3`, and `ERR_COEFF_4` cover rounding in the determinant,
the permanent, and the final multiplication.
The [coefficient derivation](docs/mathematical_basis.md#derivation-of-the-returned-determinant-bound)
counts the longest rounding paths in both dense and sparse evaluation trees and
proves the returned binary64 bound using the arithmetic model in \[[9], [10], [11]\].
The method returns `Ok(None)` when gradual underflow could violate the relative-error model.
With default features, `certified_nonzero_sign()` on the pair proves a sign
when the estimate's magnitude exceeds the bound.

At order five, both direct APIs, `det_sign_exact()` and `Matrix::det()` share a
[shared-minor expansion](src/determinant/det5.rs). Its
[absolute error analysis](docs/mathematical_basis.md#guarded-order-five-determinants)
applies the binary64 model \[[9], [10], [11]\] with an additive allowance for
gradual underflow. The direct APIs sum the signed products exactly and
round once when the expansion cannot certify a sign. For `Matrix::det()`,
the expansion must clear a stricter relative accuracy threshold before
it can replace pivoted LU.

### Certified fixed-vector reductions

`Vector::dot_with_errbound()` and `Vector::dot_difference_with_errbound()` use
deterministic left-to-right binary64 FMA reductions. When their rounded
intermediates stay normal or are exact zeros, the standard
`gamma_n = n·u / (1 - n·u)` model, with `u = 2^-53`, `n = D` for the dot
product, and `n = 2D` for the affine difference, bounds the absolute forward error by
`gamma_n Σ |a_i b_i|` \[[9], [10], [11]\]. The magnitude sum and final bound are
rounded upward, while magnitude-ordered `FastTwoSum` supplies outward endpoints
\[[17]\]. Gradual underflow or proof-only range exhaustion makes the filter
unavailable rather than turning an inconclusive result into equality. The affine form evaluates alternating
`axis_i × left_i` and `-axis_i × right_i` FMAs, so its certificate covers the
original coordinates rather than an already-rounded difference vector.

### Correctly rounded direct solves

[`Matrix::solve_direct()`](src/solve/direct.rs) applies Cramer's rule \[[26]\].
When `det(A) ≠ 0`, it replaces each column of `A` in turn with `b` and
divides the resulting determinant by `det(A)` to obtain that component. The
[Leibniz expansion](src/determinant/replay.rs) sums signed products exactly
for the stored binary64 inputs. Only the [quotient](src/solve/quotient.rs)
rounds to binary64, with ties to even \[[9], [10]\].

The [derivation](docs/mathematical_basis.md#correctly-rounded-direct-solves)
explains the fixed storage bound, exact midpoint comparison and search for
the first dependent column when `det(A) = 0`.

### Exact determinant sign (adaptive-precision integer arithmetic)

For D ≤ 5, `det_sign_exact()` first applies the Shewchuk-style error-bound
filter \[[8]\] described above. When that test cannot certify a sign or D ≥ 6,
exact `BigInt` arithmetic resolves it. Each `f64` entry is decomposed
into `mantissa × 2^exponent`. Each row uses its own minimum nonzero exponent `e_i`
to form an integer row. The determinant is `det_int × 2^(Σ e_i)`, so its
sign follows from `det_int` alone.
Zero rows use exponent zero. Dimensions 0–4 use direct integer determinant
expansions; D ≥ 5 uses integer-only Bareiss elimination \[[7]\]. Neither
path constructs `BigRational` values or performs GCD normalization.
See the [row decomposition](src/exact/decomposition.rs),
[determinant kernel](src/exact/determinant.rs), and
[shared elimination](src/exact/bareiss.rs).

### Exact linear system solve (hybrid Bareiss / BigRational)

`Matrix::solve_exact()` shares the determinant path's IEEE 754 decomposition
\[[9]\]. It cancels common odd factors across each augmented row, scales the
matrix rows independently and restores the exact power of two factored out
of the right-hand side. The [binary64 derivation][binary64-inputs]
shows why this preserves the solution.

Both input domains share the [integer solver][integer-solves].
It uses Cramer's rule for two equations \[[26]\] and can recover small solutions
of wider systems by Wang's rational reconstruction \[[25]\] with full-rank and
exact residual checks. The general fallback uses fraction-free Bareiss
elimination \[[7]\] and integer back-substitution \[[11]\]. The adjugate identity
\[[12]\] permits a common denominator equal to the signed final pivot. When
much of that pivot cancels, the denominator grows only as needed.
The returned `RationalVector` supports [strict and rounded conversion](#exact-to-binary64-conversion)
without repeating elimination.

### Exact rational inputs and row denominator clearing

`RationalMatrix` and `RationalVector` accept exact rational coefficients and
canonicalize each quotient to lowest terms with a positive denominator. For row
`i`, a positive denominator LCM `s_i` makes `A_int[i, :] = s_i A[i, :]` integral.
For positive operands, `lcm(a, b) = a × (b / gcd(a, b))`. Row clearing keeps
the running LCM in a checked `u64` while it fits. The product of two word-sized
operands fits in [`u128`](https://docs.rs/num-integer/0.1.47/src/num_integer/lib.rs.html#873).
For larger operands, row clearing uses the same
[integer GCD][wide-reduction]
as fraction reduction, combining removal of powers of two \[[23]\] with
Lehmer's method of accumulating Euclidean steps in a two-by-two matrix \[[24]\].

Determinant multilinearity gives `det(A_int) = (Π s_i) det(A)` \[[12]\]: the
positive scales preserve sign, and determinant values divide by their product.
General solves scale each augmented row, including the RHS, by one positive
factor, then use the [shared integer solver][integer-solves].
Triangular systems, including row permutations, instead use direct rational
forward/back-substitution \[[11], [12]\]. Distinct first or last non-zero columns
prove the triangular ordering and non-zero pivots before division.
See the [rational-input construction](docs/mathematical_basis.md#exact-arithmetic-over-rational-inputs).

`RationalVector::dot` and `rational_dot` evaluate the defining inner product
`Σ x_i y_i` over exact rationals \[[12]\], reducing products and sums to canonical
quotients. The slice adapter validates shape and denominators before reduction.

### Exact sparse polynomial determinants

`polynomial_determinant` reorganizes the Leibniz determinant identity \[[12]\]
over the commutative ring of univariate rational polynomials. Its column-subset
recurrence is adapted from Delaunay's
[`polynomial_determinant_leading_sign`][delaunay-polynomial],
with canonical inputs, caller-selected budgets, typed failures and a complete
polynomial result. The [local recurrence proof](docs/mathematical_basis.md#exact-sparse-polynomial-determinants)
defines the permutation sign and cancellation invariant. This is a division-free
exact expansion, not an approximate determinant or a general symbolic algebra
system; perturbation encoding and geometric sign interpretation remain downstream.

[delaunay-polynomial]: https://github.com/acgetchell/delaunay/blob/3fa8a9907101c523574a0d17991a1f652b5419dc/src/geometry/sos.rs

### Exact-to-binary64 conversion

Strict conversion accepts only dyadic rationals whose reduced significand and
exponent fit binary64 exactly. Rounded conversion uses round-to-nearest,
ties-to-even, including subnormal values and signed underflow to zero \[[9], [10]\].
Strict conversion of a raw quotient tests divisibility by the odd part of
its denominator. The integer-and-exponent determinant path reads retained,
guard, and sticky bits directly from `BigInt`. Wide rational rounding uses
leading words and exact midpoint comparisons, with `num-rational`'s
`ToPrimitive::to_f64` as a fallback. Both paths reject rounding overflow.
`RequiresRounding` means a strict conversion failed but finite rounded output
is available; `NotFinite` means rounding cannot produce finite output.
See the [representability and rounding criteria](docs/mathematical_basis.md#exact-to-binary64-conversion).

### f64 → integer decomposition (`decompose_proven_finite_f64`)

Both the determinant and solve paths convert their finite-by-construction entries via
`decompose_proven_finite_f64`, which extracts the IEEE 754 binary64 sign, unbiased exponent,
and significand \[[9]\]. For nonzero `x`, it strips trailing zeros from the
significand so `|x| = m · 2^e` with `m` odd; signed zeros use a separate zero
component. The determinant path shifts each mantissa left by `exp − e_min`
using the minimum exponent of its row, then uses direct expansions for D ≤ 4
or Bareiss elimination for D ≥ 5. The solve path cancels common odd factors
in each augmented row and scales the matrix and right-hand side as described
in the [binary64 derivation][binary64-inputs] before calling the
[shared integer solver][integer-solves]. Tests verify
non-finite input rejection at the `Matrix` and `Vector` constructors. The test-only
`f64_to_big_rational` helper uses `BigRational::from_f64` as an independent oracle for
the production decomposition. See Goldberg \[[10]\] for background on floating-point
representation and conversion.

### Gram matrices and geometric measures

A Gram matrix collects pairwise inner products: `G[i,j] = v_i · v_j`.
Writing the vectors as rows of `V` gives `G = V Vᵀ`. Its diagonal contains
squared lengths; off-diagonal entries describe angles through
`v_i · v_j = ||v_i|| ||v_j|| cos(θ)` for nonzero vectors.

In exact real arithmetic, `G` is positive semidefinite and is positive definite
exactly when the vectors are linearly independent. For `M ≤ N`, `det(G)` is
the squared M-dimensional volume spanned by the vectors. For simplex edge
vectors from a common vertex, the simplex volume is `sqrt(det(G)) / M!` \[[16]\].
This applies to triangles embedded in 3D and to higher-dimensional facets.

`gram_matrix` computes rounded binary64 entries with exact mirrored symmetry;
it does not certify rank, positive definiteness, or volume accuracy. See \[[9], [10], [11], [12]\]
for floating-point and conditioning background.

### Interval arithmetic, division, and reciprocals

`Interval` uses IEEE-754 round-to-nearest binary64 operations plus adjacent
representable values to enclose exact-real addition, subtraction,
multiplication, and square results \[[9], [10], [11]\]. Addition and subtraction
use Dekker's magnitude-ordered `FastTwoSum` residual \[[21]\]. Boldo, Graillat, and
Muller prove in Theorem 5.1 \[[17]\] that this ordering prevents internal
overflow when the rounded sum is finite, including opposite-sign inputs
at the maximum finite magnitude. Multiplication uses `TwoProductFMA` \[[18]\]
when its residual is representable, with an exact integer-significand comparison
for the underflow-sensitive range. The
[threshold proof](docs/mathematical_basis.md#scalar-arithmetic-and-finite-bounds)
explains that dispatch, including gradual underflow to zero.
Results whose exact range cannot fit
between finite binary64 endpoints return a typed range failure rather than
storing infinity. Moore, Kearfott, and Cloud \[[20]\], Chapters 2 and 4, describe
interval operations and their inclusion properties. For the broader standardized
interval arithmetic model, see \[[14]\]; this crate does not claim IEEE 1788
conformance.

`Interval::try_div()` and `Interval::try_recip()` require a zero-free divisor.
Division encloses the endpoint quotients directly; reciprocal uses the same
kernel with numerator one. The exact comparison of `|x|` with `|q| |y|` uses
the binary64 representation \[[9]\] to select an outward endpoint without a
floating residual or a representable reciprocal intermediate. This integer
comparison is the crate's implementation of outward rounding, not an application
of `TwoProductFMA` to division. The local
[division and reciprocal argument](docs/mathematical_basis.md#division-and-reciprocals)
documents endpoint selection, subnormal results, and finite-range failures.

### Interval linear solves

`IntervalMatrix::solve()` applies interval Gaussian elimination and back
substitution with a common row-pivot sequence for all admitted systems.
Moore, Kearfott, and Cloud \[[20]\] describe interval inclusion arithmetic and
linear systems with uncertain data. The local
[enclosure proof](docs/mathematical_basis.md#interval-linear-solves) states the
finite-endpoint contract, zero-free pivot condition, and conditioning limits.
Its scalar operations use the
[interval arithmetic and division primitives](#interval-arithmetic-division-and-reciprocals)
described above.

<a name="ldlt-factorization"></a>

### LDLᵀ factorization (exactly symmetric positive-definite inputs)

The no-pivot LDLT implementation targets `A = L D Lᵀ` for exactly symmetric
positive-definite inputs \[[4], [5], [11], [12]\]. Successful construction requires every
computed diagonal pivot to be positive and greater than the caller's tolerance.
Computed zero and tolerance-small positive pivots are therefore part of the
typed diagnostic domain, not returned in a usable factorization. Because the
pivots are computed in binary64, a successful factorization is not an exact
certificate that the represented matrix is positive definite.

For pivoted variants used for symmetric *indefinite* matrices, see \[[6], [11], [12]\].

### LU decomposition (Gaussian elimination with partial pivoting)

The LU implementation targets `P A = L U` and uses partial pivoting: each step
selects the remaining entry of largest magnitude in the active column. Partial
pivoting is a practical stability strategy, not an unconditional accuracy
guarantee; worst-case growth and average-case behavior are distinct concerns.

See \[[1], [2], [3], [11], [12]\] for stability analysis, finite-precision behavior, and standard
algorithmic background.

### Outward-rounded interval determinant sign

`IntervalMatrix::det()` evaluates the Leibniz expansion with a division-free
column-subset dynamic program. It uses `max(2, 2^D)` inline interval states and
`D × 2^(D-1)` coefficient products for positive D through D=7. A determinant interval strictly
separated from zero certifies its sign; `[0, 0]` certifies zero; every other
overlap is explicitly inconclusive. The determinant identity is standard
linear algebra \[[12]\]; the interval evaluation and subset-DP
organization are implemented specifically for this crate's small
fixed-dimension scope.
The [scalar interval primitives](#interval-arithmetic-division-and-reciprocals)
provide outward rounding at each step; the
[determinant enclosure argument](docs/mathematical_basis.md#determinant-enclosures-and-sign-evidence)
explains the workspace, inclusion, and sign-classification contracts.

### Rectangular column selection

`column_basis` applies Gaussian elimination with partial row pivoting
\[[11], [12]\], scanning columns in input order and skipping pivots at or below
the caller's absolute tolerance. This supplies a deterministic provisional
selection, not a rank-revealing factorization or exact independence certificate.
Floating-point growth, conditioning, and underflow limit numerical decisions
\[[9], [10], [11]\]. See the
[rectangular contract](docs/mathematical_basis.md#rectangular-column-selection)
for scaling, ordering, and exact-certification boundaries.

### Scaled determinant products

The triangular closed forms, `Lu::det` and `Ldlt::det` multiply diagonal
entries directly away from the binary64 range limits. Near either limit the
crate uses the binary64 encoding and round-to-nearest, ties-to-even rule
\[[9], [10]\] to round the exact product of the stored diagonal entries once.
The replay policy, integer accumulator, and handling of LU permutation parity
are crate-specific. See the
[scaled-product description](docs/mathematical_basis.md#scaled-determinant-products)
for the derivation and remaining sources of error.

### Scaled Euclidean vector norm

`Vector::norm` maintains a scale and a sum of squares relative to that scale,
avoiding raw coordinate squares that would overflow or underflow. This follows
the running-maximum recurrence in LAPACK's `DLASSQ` \[[22]\]. Blue \[[15]\]
describes a related algorithm with three accumulators. The implementation retains
a deterministic coordinate order and documents its binary64 rounding contract;
it does not generally claim a certified error bound or correct rounding. A
fixed-size integer sum of exact binary64 squares handles the upper range, using
the representation and nearest-even rounding model in \[[9], [10]\] to distinguish
finite results from overflow. The same accumulator supports
[matrix infinity norms and scaled symmetry tolerances](docs/mathematical_basis.md#matrix-infinity-norm-and-symmetry-tolerance)
by summing nonnegative products.

`norm_factors` uses the [same scaling identity](docs/mathematical_basis.md#scaled-euclidean-vector-norm)
in two passes over a borrowed slice, finding the maximum before accumulating
scaled squares. It leaves the final rescaling to the caller.

### Unsigned vector angles

Kahan's §12, "Mangled Angles," pp. 46–48 \[[19]\] motivates avoiding `acos`
and discusses cross-product and norm-weighted alternatives. `VectorAngle::angle`
and `Vector::angle` use an exterior-product norm with `atan2`, independently
scaled by powers of two. Minor evaluation uses FMA product residuals \[[18]\]
and a magnitude-ordered subtraction residual \[[17]\]. The
[derivation](docs/mathematical_basis.md#unsigned-vector-angles) explains the
identity, range analysis, choice over normalized half-angle evaluation, and
rounded limitations. Binary64 scaling follows \[[9], [10]\].

## References

Reference numbers are stable citation keys used throughout the code and documentation.
Each entry has a permanent anchor such as `#ref-8` for direct links.
The bibliography retains its thematic order; algorithm headings above are
alphabetized for navigation without renumbering citations.

1. <a name="ref-1"></a> Trefethen, Lloyd N., and Robert S. Schreiber. "Average-case stability of Gaussian elimination."
   *SIAM Journal on Matrix Analysis and Applications* 11.3 (1990): 335–360.
   [DOI](https://doi.org/10.1137/0611023) ·
   [PDF](https://people.maths.ox.ac.uk/trefethen/publication/PDF/1990_44.pdf)
2. <a name="ref-2"></a> Businger, P. A. "Monitoring the Numerical Stability of Gaussian Elimination."
   *Numerische Mathematik* 16.4 (1971): 360–361.
   [DOI](https://doi.org/10.1007/BF02165006) · [Full text](https://eudml.org/doc/132040)
3. <a name="ref-3"></a> Huang, Han, and K. Tikhomirov. "Average-case analysis of the Gaussian elimination with partial pivoting."
   *Probability Theory and Related Fields* 189 (2024): 501–567.
   [DOI](https://doi.org/10.1007/s00440-024-01276-2) ·
   [Open-access article](https://link.springer.com/article/10.1007/s00440-024-01276-2) ·
   [arXiv:2206.01726](https://arxiv.org/abs/2206.01726)
4. <a name="ref-4"></a> Cholesky, André-Louis. "Sur la résolution numérique des systèmes d'équations linéaires."
   *Bulletin de la Sabix* 39 (2005): 81–95. Manuscript dated 2 December 1910.
   [DOI](https://doi.org/10.4000/sabix.529)
5. <a name="ref-5"></a> Brezinski, Claude. "La méthode de Cholesky."
   *Revue d'histoire des mathématiques* 11.2 (2005): 205–238.
   [DOI](https://doi.org/10.24033/rhm.30) ·
   [Full text](https://www.numdam.org/articles/10.24033/rhm.30/)
6. <a name="ref-6"></a> Bunch, James R., Linda Kaufman, and Beresford N. Parlett. "Decomposition of a Symmetric Matrix."
   *Numerische Mathematik* 27 (1976): 95–109.
   [DOI](https://doi.org/10.1007/BF01399088) · [Full text](https://eudml.org/doc/132435)
7. <a name="ref-7"></a> Bareiss, Erwin H. "Sylvester's Identity and Multistep Integer-Preserving Gaussian
   Elimination." *Mathematics of Computation* 22.103 (1968): 565–578.
   [DOI](https://doi.org/10.1090/S0025-5718-1968-0226829-0) ·
   [PDF](https://www.ams.org/journals/mcom/1968-22-103/S0025-5718-1968-0226829-0/S0025-5718-1968-0226829-0.pdf)
8. <a name="ref-8"></a> Shewchuk, Jonathan Richard. "Adaptive Precision Floating-Point Arithmetic and Fast
   Robust Geometric Predicates." *Discrete & Computational Geometry* 18.3 (1997): 305–363.
   [DOI](https://doi.org/10.1007/PL00009321) ·
   [PDF](https://people.eecs.berkeley.edu/~jrs/papers/robustr.pdf)
   Also: Technical Report CMU-CS-96-140, Carnegie Mellon University, May 1996.
9. <a name="ref-9"></a> IEEE Computer Society. "IEEE Standard for Floating-Point Arithmetic." *IEEE Std 754-2019*
   (Revision of IEEE 754-2008), 2019.
   [DOI](https://doi.org/10.1109/IEEESTD.2019.8766229)
   Section 3.4 defines the binary interchange encoding. Section 3.6, Table 3.5 gives
   the binary64 parameters of 1 sign bit, 11 exponent bits (bias 1023), and 52 trailing
   significand bits. Subnormals have biased exponent 0 and an implicit leading 0.
10. <a name="ref-10"></a> Goldberg, David. "What Every Computer Scientist Should Know About Floating-Point
    Arithmetic." *ACM Computing Surveys* 23.1 (1991): 5–48.
    [DOI](https://doi.org/10.1145/103162.103163) ·
    [Authorized HTML reprint](https://docs.oracle.com/cd/E19957-01/806-3568/ncg_goldberg.html)
    Comprehensive survey of floating-point representation, rounding, and conversion.
11. <a name="ref-11"></a> Higham, Nicholas J. *Accuracy and Stability of Numerical Algorithms*. 2nd ed.
    Society for Industrial and Applied Mathematics, 2002.
    [DOI](https://doi.org/10.1137/1.9780898718027)
12. <a name="ref-12"></a> Golub, Gene H., and Charles F. Van Loan. *Matrix Computations*. 4th ed.
    Johns Hopkins University Press, 2013.
    [DOI](https://doi.org/10.56021/9781421407944) ·
    [Publisher record](https://www.press.jhu.edu/books/title/10678/matrix-computations)
13. <a name="ref-13"></a> Kalibera, Tomas, and Richard Jones. "Rigorous Benchmarking in Reasonable Time."
    *Proceedings of the 2013 International Symposium on Memory Management* (ISMM '13),
    2013: 63–74. [DOI](https://doi.org/10.1145/2464157.2464160)
14. <a name="ref-14"></a> IEEE Computer Society. "IEEE Standard for Interval Arithmetic."
    *IEEE Std 1788-2015*, 2015: 1–97.
    [DOI](https://doi.org/10.1109/IEEESTD.2015.7140721) ·
    [IEEE record](https://standards.ieee.org/ieee/1788/4431/)
15. <a name="ref-15"></a> Blue, James L. "A Portable Fortran Program to Find the Euclidean Norm of a Vector."
    *ACM Transactions on Mathematical Software* 4.1 (1978): 15–23.
    [DOI](https://doi.org/10.1145/355769.355771)
16. <a name="ref-16"></a> Kock, Anders. "Square-densities, and volume forms." Notes, December 10, 2020.
    Introduction and §1.2 (Gram's formula).
    [Author's PDF](https://math.au.dk/~kock/heron4.pdf)
17. <a name="ref-17"></a> Boldo, Sylvie, Stef Graillat, and Jean-Michel Muller.
    "On the Robustness of the 2Sum and Fast2Sum Algorithms."
    *ACM Transactions on Mathematical Software* 44.1 (2017), Article 4: 1–14.
    Algorithms 1–2 and Theorems 5.1, 6.2 (magnitude ordering and overflow).
    [DOI](https://doi.org/10.1145/3054947) ·
    [Authors' PDF](https://perso.lip6.fr/Stef.Graillat/papers/a4-boldo.pdf)
18. <a name="ref-18"></a> Ogita, Takeshi, Siegfried M. Rump, and Shin'ichi Oishi.
    "Accurate Sum and Dot Product." *SIAM Journal on Scientific Computing*
    26.6 (2005): 1955–1988. Algorithm 3.5 (`TwoProductFMA`).
    [DOI](https://doi.org/10.1137/030601818) ·
    [Authors' PDF](https://www.tuhh.de/ti3/paper/rump/OgRuOi05.pdf)
19. <a name="ref-19"></a> Kahan, William. "How Futile are Mindless Assessments of Roundoff in
    Floating-Point Computation?" January 11, 2006. §12, "Mangled Angles,"
    pp. 46–48.
    [Author's PDF](https://people.eecs.berkeley.edu/~wkahan/Mindless.pdf)
20. <a name="ref-20"></a> Moore, Ramon E., R. Baker Kearfott, and Michael J. Cloud.
    *Introduction to Interval Analysis*. SIAM, 2009. Chapters 2, "The Interval Number System,"
    4, "Further Properties of Interval Arithmetic," and 7, "Interval Matrices."
    [DOI](https://doi.org/10.1137/1.9780898717716) ·
    [Chapter record](https://epubs.siam.org/doi/10.1137/1.9780898717716.ch7)
21. <a name="ref-21"></a> Dekker, T. J. “A floating-point technique for extending the available precision.”
    *Numerische Mathematik* 18 (1971), 224–242. [DOI](https://doi.org/10.1007/BF01397083)
22. <a name="ref-22"></a> LAPACK. `DLASSQ`, version 3.8.0. Scaled sum of squares with a running maximum.
    [Reference implementation](https://github.com/Reference-LAPACK/lapack/blob/v3.8.0/SRC/dlassq.f#L138-L146)
23. <a name="ref-23"></a> Stein, J. "Computational problems associated with Racah algebra."
    *Journal of Computational Physics* 1.3 (1967), 397–405.
    [DOI](<https://doi.org/10.1016/0021-9991(67)90047-2>)
24. <a name="ref-24"></a> GNU MP 6.3.0. [Lehmer’s Algorithm](https://gmplib.org/manual/Lehmer_0027s-Algorithm).
    Algorithmic background on quotient estimation and matrix updates.
25. <a name="ref-25"></a> Monagan, Michael. "Maximal Quotient Rational Reconstruction:
    An Almost Optimal Algorithm for Rational Reconstruction." *ISSAC* (2004).
    [Algorithm RR, p. 3](https://www.cecm.sfu.ca/CAG/papers/MQRR.pdf#page=3)
    describes Wang's bounded rational reconstruction.
26. <a name="ref-26"></a> Cramer, Gabriel. *Introduction à l'analyse des lignes courbes algébriques*.
    Genève, chez les Frères Cramer & Cl. Philibert, 1750.
    [Appendice, no. I, pp. 657–658](https://www.e-rara.ch/download/pdf/1666252.pdf#page=3) ·
    [DOI](https://doi.org/10.3931/e-rara-4048).
    Cramer derives the signs of the products from permutation parity and
    forms each numerator by replacing one column with the right-hand side.

[1]: #ref-1
[2]: #ref-2
[3]: #ref-3
[4]: #ref-4
[5]: #ref-5
[6]: #ref-6
[7]: #ref-7
[8]: #ref-8
[9]: #ref-9
[10]: #ref-10
[11]: #ref-11
[12]: #ref-12
[14]: #ref-14
[15]: #ref-15
[16]: #ref-16
[17]: #ref-17
[18]: #ref-18
[19]: #ref-19
[20]: #ref-20
[21]: #ref-21
[22]: #ref-22
[23]: #ref-23
[24]: #ref-24
[25]: #ref-25
[26]: #ref-26
[binary64-inputs]: https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#exact-arithmetic-over-binary64-inputs
[integer-solves]: https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#exact-integer-solves
[wide-reduction]: https://github.com/acgetchell/la-stack/blob/main/docs/mathematical_basis.md#exact-reduction-of-wide-rationals
