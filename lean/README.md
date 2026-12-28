# Lean 4 verification of the paper

This folder contains proofs of most results of `paper/main.tex`, among them all theorems of the introduction, in the language of the
proof assistant Lean 4 (version 4.37.1) with its library Mathlib (v4.37.1); see "What is not covered" below for the rest. Lean checks
every step of a proof mechanically. What has to be read by a human are only the statements of the theorems and the definitions on which
they depend, not the proofs. For the theorems of the introduction, Propositions 4.1 and 8.5, Lemma 2.3 and Theorem 7.4 the statements
alone are enough: the file `NRConjecture/Literal.lean` states them with the notions of Mathlib only, without any definition made for
this project.

The proofs contain no `sorry` (Lean's word for a gap), no additional axioms and no `native_decide`. They were written by an AI system
(Claude) on 27 and 28 December 2026. No human expert has compared the statements with the paper.

Lean proofs of the conjecture itself (H = 0) had been published before by other people: by V. Hornung
(<https://github.com/muhuuh/nikolov-rafailov-lean>) and by the AFTD project (<https://github.com/rainwangphy/aftd-platform>). The files
here were written without using theirs, and they also cover most of the further results of the paper (see "What is not covered").

## The main theorems

Theorem 1.1 of the paper, first statement (for `H = 0` this is the conjecture of Nikolov and Rafailov; the theorem is not new: for
all H ≥ 0 and all real exponents it was proved before by T. Khandhawit and N. Nikolov, see the main `README.md`). On the left: the
sum Σ_j (H + |z − x_j|²)^{n−1} is constant on the circle |z| = 1. On the right: the x_j are the vertices of a regular n-gon with centre 0
and radius r > 0, in some order σ.

```lean
theorem theorem_1_1 {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : 0 ≤ H) {x : Fin n → ℂ} (hx : x ≠ 0) :
    (∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c) ↔
      ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
        x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I)
```

Theorem 1.4, the exact range of the shifts, for every n ≥ 3 and every real H:

```lean
theorem theorem_1_4 {n : ℕ} (hn : 3 ≤ n) (H : ℝ) :
    (∀ x : Fin n → ℂ, x ≠ 0 → ((∃ c : ℝ, ∀ z : ℂ, ‖z‖ = 1 → ∑ j, (H + ‖z - x j‖ ^ 2) ^ (n - 1) = c) ↔
      ∃ (r t : ℝ) (σ : Equiv.Perm (Fin n)), 0 < r ∧ ∀ j,
        x j = (r : ℂ) * Complex.exp (((t + 2 * Real.pi * ((σ j : ℕ) : ℝ) / n : ℝ) : ℂ) * Complex.I))) ↔ -1 ≤ H
```

Both are in the file `Literal`. `Fin n → ℂ` is ℂⁿ, `‖·‖` is the modulus of a complex number, and nothing else has to be looked up.

## What is covered

All names are in the namespace `NR`. The numbers are those of the paper of 28 December 2026.

**The statements in terms of Mathlib only** (file `Literal`, names `NR.Literal.…`):

| Paper | Lean theorem |
|---|---|
| Theorem 1.1 (every n ≥ 2, every H ≥ 0, repeated points allowed; real exponents p > n−1) | `theorem_1_1`, `theorem_1_1_real_exponent` |
| Theorem 1.2 | `theorem_1_2`, `theorem_1_2_strict` |
| Theorem 1.3(i), for every real H: the system F of Fourier coefficients satisfies F(ux)_k = u^k F(x)_k for \|u\| = 1 (so it is a section of O(1) ⊕ … ⊕ O(n−1)), and its zeros are the solutions | `theorem_1_3_i_section`, `theorem_1_3_i_zeros` |
| Theorem 1.3(i) and, for H ≥ −1, Theorem 1.5(i): modulo rotation there are exactly (n−1)! solutions on every sphere | `theorem_1_5_i_number` |
| the same: the zeros are the regular n-gons, and every zero is nondegenerate of index +1 | `theorem_1_5_i_nondegenerate` (determinant on every complex complement of the kernel), `theorem_1_5_i_index` (determinant on the orthogonal complement, as in the paper) |
| Theorem 1.3(ii) and, for H ≥ −1, Theorem 1.5(i): stability | `theorem_1_5_i_stability` |
| Theorem 1.3(iii) | `theorem_1_3_iii` |
| Theorem 1.4 | `theorem_1_4` |
| Theorem 1.5(ii); last sentence of Theorem 1.5 | `theorem_1_5_ii`; `theorem_1_5_last` |
| Theorem 1.6 | `theorem_1_6_i`, `theorem_1_6_ii` |
| Proposition 4.1 (the polynomials Q_j are nonnegative) | `proposition_4_1` |
| Proposition 8.5 | `proposition_8_5_i`, `proposition_8_5_ii` |
| Lemma 2.1 (last sentence), Lemma 2.3, Theorem 7.4 | `lemma_2_1_positive`, `lemma_2_3`, `theorem_7_4` |

**The statements as they are used in the proofs.** The file `AsStated` contains some of the auxiliary results once more in the wording
of the paper, with its own definitions (for example the functions g_{m,k} as sums of trinomial coefficients and their logarithmic
derivatives with the usual derivative); their names begin with `NR.AsStated`.

| Paper | Lean theorem | File |
|---|---|---|
| Theorem 1.1, first statement | `constOnCircle_iff`; the conjecture in its original form: `nikolov_rafailov`, `nikolov_rafailov_shifted`; for an arbitrary circle: `const_on_circle_iff`, `nikolov_rafailov_circle` | `Main`, `Circle` |
| Theorem 1.1, second statement (real exponents p > n−1) | `not_const_of_real_exponent`; for integers p ≥ n also `not_const_of_exponent_ge` | `RealExponent`, `Exponent` |
| Regular n-gons: the n different n-th roots of a number a ≠ 0, or x_j = r·e^{i(t + 2πσ(j)/n)} | `isRegularPolygon_iff_exists` | `Count` |
| Theorem 1.2 | `AsStated.theorem_1_2`, `AsStated.theorem_1_2_strict`; `cosine_sum_nonneg`, `cosine_sum_pos`, `cosine_sum_eq_exp` (the two ways of writing the sum) | `AsStated`, `Cosine` |
| Theorem 1.3(i): solutions = zeros of the system E_1, …, E_{n−1} | `potential_expansion`, `constOnCircle_iff_E`, `sys_rotate` (behaviour under rotation) | `System` |
| Theorems 1.3(i) and 1.5(i), Lemma 8.1: every zero is nondegenerate of index +1 | `nondegenerate`, `nondegenerate_E` (kernel of the derivative, sign of the determinant on every complex complement of the kernel; every H ≥ −1) | `Nondegenerate` |
| Theorem 1.3(i): there are (n−1)! zeros | `card_solutions` | `Count` |
| Theorem 1.3(ii), stability for H ≥ 0 | `stability` | `Stability` |
| Theorem 1.3(iii), H > −η_n | `exists_negative_shift` | `Stability` |
| Theorem 1.4, every n ≥ 3 and every real H: true if and only if H ≥ −1 | `shift_range`; "if": `constOnCircle_iff_of_ge_neg_one`; "only if" (Proposition 9.2(i)): `shift_ge_of_forall`, `exists_irregular_of_lt_neg_one`; for n ≤ 10 from Proposition 8.5(i): `constOnCircle_iff_of_le_ten`, `shift_range_of_le_ten` | `ShiftAll`, `Shift`, `Degree`, `Negative` |
| Theorem 1.5(i), number of zeros, and the last sentence of the theorem | `shift_card_iff`; "only if" alone: `shift_ge_of_card`; for n ≤ 10: `shift_card_iff_of_le_ten` | `ShiftAll`, `Shift` |
| Theorem 1.5(i), stability for H ≥ −1 | `stability_of_ge_neg_one` | `StabilityNeg` |
| Theorem 1.5(ii) | `shift_exists_irregular`, `shift_infinite_of_even` | `Shift` |
| Theorem 1.6(i) | `regular_of_monotone` | `SmallN` |
| Theorem 1.6(ii) | `exists_irregular_zero` | `Limits` |
| Proposition 3.1 (pair test), Lemma 8.6 (refined pair test) | `regular_of_pair_test`, `regular_of_refined_pair_test` | `Criterion` |
| Proposition 4.1, up to the positive factor j!²/n | `kernel_sum_nonneg` | `Kernel` |
| Theorem 7.1 (the kernel is at least F_n(θ), real p ≥ n−1) | `AsStated.theorem_7_1`; `rexp_kernel` | `AsStated`, `RealExponent` |
| Theorem 7.4 (real exponents p ≥ n−1, H > −1, nonnegative summands) | `realExponent_iff`; for integers p also `exponent_isRegularPolygon_iff` | `RealExponent`, `Exponent` |
| Lemma 7.5 (the cone of sequences) | `AsStated.lemma_7_5_i_const`, `…_i_cone`, `…_i_closed`, `…_i_restrict`, `…_ii`, `…_iii`, `…_iv`; `AsStated.cone_iff` (the recursive description), `AsStated.K_iff` (the same cone as `Cone`) | `AsStated`, `Cone`, `Kernel` |
| Lemma 7.6 (equation, recursion, the logarithmic derivatives lie in the cone) | `AsStated.g_coefficient`, `AsStated.lemma_7_6_ode`, `…_recursion`, `…_top`, `…_cone`; `cone_logDeriv` | `AsStated`, `Monotone` |
| Remark 7.7 (the same for real p) | `AsStated.remark_7_7`; `rexp_cone` | `AsStated`, `RealExponent` |
| Lemma 8.7 (comparison of chords) | `chord` | `Chord` |
| Proposition 8.5(i), n ≤ 10 | `regular_of_bounded_degree` | `Degree` |
| Proposition 8.5(ii), n ≥ 45 | `exists_irregular_zero_of_bounded_degree` | `Examples` |
| Lemma 9.3 (approximation of the logarithmic derivatives) | `AsStated.lemma_9_3`; `bet_sub_kap_le`, `bet_of_two_le` | `AsStated`, `Bet` |
| Corollary 9.4 | `AsStated.corollary_9_4`; `kneg_abs_le` | `AsStated`, `KernelNeg` |
| Proposition 9.7 (cosine sums of products) | `AsStated.proposition_9_7`; `fsum_prod_nonneg` | `AsStated`, `Product`, `PosDef` |
| Theorem 9.1 (positivity of the pair kernel, n ≥ 9) | `AsStated.theorem_9_1`; `kernel_pos` | `AsStated`, `KernelNeg`, `Slack` |
| Lemma 9.9 (the limit systems) | `AsStated.lemma_9_9_zeros`, `AsStated.lemma_9_9_kernel`; `stabneg_regular_of_zero` | `AsStated`, `StabilityNeg` |

These are all 96 theorems that are listed in `Axioms.lean`. Some lemmas of the paper that are used on the way are proved as
well, but are not listed there: Lemma 2.2 (`rexp_fourierR`, file `RealExponent`), Proposition 8.2
(`stab_regular_of_zero`, file `Stability`) and, in a slightly different form, Lemma 8.3 (`stab_local_regular`, same file). The argument
of Proposition 9.2(ii) occurs only for n ≥ 9, inside the proof of Theorem 1.4 (file `ShiftAll`).

## The definitions of the project

The theorems of the first table use none of them in their statements. (The auxiliary theorems of the file `Literal` do; they connect the
formulas of the first table with the other files.) The theorems of the second table use the following definitions.

For the theorems of the introduction (15 definitions, about 40 lines):

- `potential`, `ConstOnCircle`, `IsRegularPolygon`, `Conjecture`, `ShiftedConjecture` (file `Defs`): the sum, "constant on the unit
  circle", "the n different n-th roots of a number a ≠ 0", and the conjecture for one n, for H = 0 and for all H ≥ 0;
- `coef`, `sys`, `Gk`, `E` (`System`): the coefficients in the expansion of (A + a + b)^m, the systems Σ_j x_j^k g_k(|x_j|²), the
  polynomials G_k of the problem, and the functions E_k(x; H) = Σ_j x_j^k G_k(|x_j|²); the meaning of `E` is the theorem
  `potential_expansion`;
- `sysMap` (`Nondegenerate`): the map x ↦ (E_1, …, E_{n−1}), for every such system;
- `Sol`, `rotSetoid` (`Count`): the solutions of norm ρ, and two solutions being equivalent if a rotation takes one to the other;
- `enorm2` (`Stability`): the Euclidean norm on ℂⁿ (Mathlib's norm on `Fin n → ℂ` is the maximum norm);
- `potentialR` (`RealExponent`), `potentialExp` (`Exponent`): the sum with a real exponent and with an integer exponent p.

For Proposition 3.1, Theorem 7.4, Lemmas 8.6 and 8.7, in addition:

- `dir` (`Radial`): x/|x|, and 0 for x = 0; `pairV`, `pairVstar` (`Criterion`): the kernels V and V*;
- `fourierR` (`RealExponent`): 2π times the Fourier coefficients of the sum with a real exponent;
- `exponentE` (`Exponent`), `cc`, `G` (`Radial`), only for integers p: the Fourier coefficients up to the sign (−1)^k, the number
  (H + 1 + r²)/r, and the coefficient of v^k in (C + v + 1/v)^m;
- `expSum` (`Chord`): the sum Σ_j A_j e^{λ_j t}.

For the other results of Sections 4, 7 and 9:

- in `AsStated`: `P`, `K`, `g`, `beta`, `h`, `kappa`, `Psi`, with the meaning that they have in the paper, and `fejer` (`Criterion`);
- in the versions that the proofs use: `Cone` (`Cone`), `nodeProd` (`Kernel`), `wt` (`PairTest`), `rexpG` (`RealExponent`), `zz`,
  `kap`, `bet`, `fsum`, `kk` (`Approx`), `stabnegC`, `stabnegG` (`StabilityNeg`), and `G` again.

## What is not covered

- The vector bundle and its Euler number as objects. Lean proves what they are used for: the behaviour under rotation, the zeros, their
  number (n−1)!, nondegeneracy and the sign of the determinant.
- The hypergeometric series (6) in Lemma 2.1. The files work with the integrals (5) and their recursions.
- Section 5 of the paper: the expansion in squares of Gegenbauer polynomials and the lower bound of Proposition 5.4.
- Section 6 (Lemma 6.1 and Proposition 6.2). The formal proofs use the discrete form of Section 7.1 instead.
- Lemma 7.2, Lemmas 9.5 and 9.6, and most of the remarks.
- Proposition 9.2(ii) as a separate statement; its argument occurs only for n ≥ 9, inside the proof of Theorem 1.4 (`ShiftAll`).

## How the formal proofs differ from the paper

- **Theorem 1.1.** For this theorem the files do not follow the first proof of the paper (Theorem 1.2 and Sections 5 and 6); they
  contain the shorter proof that is given in Section 7.1: the recursion in the exponent (`Radial`, `Monotone`), the cone of sequences
  whose divided differences with respect to the nodes k² alternate in sign (`Cone`), a minimum principle for cosine polynomials
  (`Kernel`), the pair test and Newton's identities (`PairTest`, `PowerSums`, `Main`). For real exponents the files follow Remark 7.7
  (`RealExponent`). Theorem 1.2 is proved as in Section 4 (`Cosine`), with Proposition 4.1 from the minimum principle (`Kernel`).
- **Theorem 1.6(i).** The files keep the reduction to weights and the first observation of the paper (lengths). The triangles for n = 3
  and the discussion of the angles for n = 4 are replaced by polynomial inequalities between the real and imaginary parts of the
  equations (`SmallN`).
- **Theorem 1.6(ii).** The files use other points than the paper, and for 5 ≤ n ≤ 13 a small computation with rational numbers.
- **Theorem 9.1.** The files follow Sections 9.2–9.4. Only the step from the derivative of ω to the positivity of the cosine sums is
  different: the paper uses the Fourier transform and Poisson summation, the file `PosDef` the minimum principle on a fine lattice and
  an average over the rotations by multiples of 2π/q. For n ≤ 8 Theorem 1.4 comes from Proposition 8.5(i), as in the paper.
- **Proposition 8.5.** The computations have another form than in the paper. Part (i): other numbers v_k and other intervals for cos θ
  (2 for n = 9, 16 for n = 10); the polynomial inequalities have certificates in the Bernstein form with rational coefficients, which
  were found by a program and which Lean checks with ordinary tactics (`ring`, `norm_num`, `positivity`, `linarith`). Part (ii): the
  74 vectors are those of the paper, multiplied by 2^20 and slightly changed: all coordinates except the repeated number a are replaced
  by nearby integers or Gaussian integers (difference less than 2.5), and the equation S_{m,0} = 0 determines a instead of one of the
  moduli r_j; the kernel of Lean itself evaluates the conditions with integers (`decide +kernel`, as for Theorem 1.6(ii) with n ≤ 13).
  No result of compiled code is trusted in either part.

## How to check it

With [elan](https://github.com/leanprover/elan) installed (the first command downloads the compiled Mathlib, several gigabytes):

```bash
cd lean && lake exe cache get
```

```bash
cd lean && lake build
```

```bash
cd lean && lake env lean Axioms.lean
```

`lake build` checks all files (about 3 minutes on a small laptop, once Mathlib is there). The last command prints the axioms used by
each of the 96 theorems listed in `Axioms.lean`; every line has to show only `propext`, `Classical.choice` and `Quot.sound`, the
three standard axioms of Lean.

Checks made on 28 December 2026: a complete build of all 48 files in one run, from an empty build folder, without warnings (7301
jobs, 3 minutes; Mathlib itself was downloaded in compiled form); the axioms of all 96 theorems; a second, independent checker
(`nanoda`, which comes with this version of Lean) accepted the exported proofs of all 96 theorems (53,127 declarations). As a test
of the tests, a false axiom, a proof with a gap and a proof that had been altered after the export were all rejected. That the
statements of the first table contain no definition of the project was checked by a program that lists all definitions on which a
statement depends. Two AI runs compared the 19 statements that the first table had at that time with the paper, symbol by symbol,
and derived the wording of the paper from them in Lean files of their own (`referee/V1-literal-1.md`, `referee/V2-literal-2.md`).
The three statements added afterwards (`theorem_1_3_i_section`, `theorem_1_3_i_zeros`, `theorem_1_5_i_index`) and the extended
`lemma_2_1_positive` were compared with the paper by a third run, by reading only (`referee/V3-notes.md`).

The Lean files in this folder are available under the Apache License 2.0 (`LICENSE` in the main folder), the licence of Lean and
Mathlib.
