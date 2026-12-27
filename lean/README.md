# Lean 4 verification of the paper

This folder contains proofs of the results of `paper/main.tex` in the language of the proof assistant Lean 4 (version 4.37.1) with
its library Mathlib (v4.37.1). Lean checks every step of a proof mechanically. What has to be read by a human are only the
definitions (`NRConjecture/Defs.lean`, about 40 lines) and the statements of the theorems, not the proofs.

The proofs contain no `sorry` (Lean's word for a gap), no additional axioms and no `native_decide`. They were written by an AI system
(Claude) on 27 and 28 December 2026. No human expert has compared the statements with the paper.

Lean proofs of the conjecture itself (H = 0) had been published before by other people: by V. Hornung
(<https://github.com/muhuuh/nikolov-rafailov-lean>) and by the AFTD project (<https://github.com/rainwangphy/aftd-platform>). The files
here were written without using theirs; they follow the proof in the paper (in a shorter form, see below) and also cover the further
results.

## The main theorem

```lean
noncomputable def potential (n : ℕ) (H : ℝ) (x : Fin n → ℂ) (z : ℂ) : ℝ :=
  ∑ j, (H + Complex.normSq (z - x j)) ^ (n - 1)

def ConstOnCircle (n : ℕ) (H : ℝ) (x : Fin n → ℂ) : Prop :=
  ∃ c : ℝ, ∀ z : ℂ, Complex.normSq z = 1 → potential n H x z = c

def IsRegularPolygon {n : ℕ} (x : Fin n → ℂ) : Prop :=
  Function.Injective x ∧ ∃ a : ℂ, a ≠ 0 ∧ ∀ j, x j ^ n = a

theorem constOnCircle_iff {n : ℕ} (hn : 2 ≤ n) {H : ℝ} (hH : 0 ≤ H) {x : Fin n → ℂ} (hx : x ≠ 0) :
    ConstOnCircle n H x ↔ IsRegularPolygon x
```

`Complex.normSq w` is |w|². `IsRegularPolygon x` says that the x_j are the n different n-th roots of one complex number a ≠ 0, that is,
the vertices of a regular n-gon centred at 0; `isRegularPolygon_iff_exists` proves that this is the same as x_j = r·e^{i(t + 2πσ(j)/n)}
with r > 0 and a permutation σ.

## What is covered

All names are in the namespace `NR`.

| Paper | Lean theorem | File |
|---|---|---|
| Theorem 1.1, first statement (every n ≥ 2, every H ≥ 0, repeated points allowed) | `constOnCircle_iff`; the conjecture in its original form: `nikolov_rafailov`, `nikolov_rafailov_shifted`; for an arbitrary circle: `const_on_circle_iff`, `nikolov_rafailov_circle` | `Main`, `Circle` |
| Theorem 1.1, second statement, for integer exponents p ≥ n | `not_const_of_exponent_ge` | `Exponent` |
| Theorem 1.2 | `cosine_sum_nonneg`, `cosine_sum_pos` (strict form), `cosine_sum_eq_exp` (the two ways of writing the sum) | `Cosine` |
| Theorem 1.3(i): solutions = zeros of the section | `potential_expansion`, `constOnCircle_iff_E`, `sys_rotate` (behaviour under rotation) | `System` |
| Theorem 1.3(i): every zero is nondegenerate of index +1 | `nondegenerate`, `nondegenerate_E` (kernel of the derivative, sign of the determinant in every chart; every H ≥ −1) | `Nondegenerate` |
| Theorem 1.3(i): there are (n−1)! zeros | `card_solutions` | `Count` |
| Theorem 1.3(ii), stability | `stability` | `Stability` |
| Theorem 1.3(iii), H > −η_n | `exists_negative_shift` | `Stability` |
| Theorem 1.4: false for H < −1, every n ≥ 3 | `exists_irregular_of_lt_neg_one`, `shift_ge_of_forall` | `Negative`, `Shift` |
| Theorem 1.4 for 3 ≤ n ≤ 10: true if and only if H ≥ −1 | `constOnCircle_iff_of_le_ten`, `shift_range_of_le_ten` | `Degree`, `Shift` |
| Theorem 1.5(ii), every n ≥ 3 | `shift_exists_irregular`, `shift_infinite_of_even` | `Shift` |
| Theorem 1.5, the number of zeros and the last sentence, for 3 ≤ n ≤ 10 | `shift_card_iff_of_le_ten`; "only if" for every n ≥ 3: `shift_ge_of_card` | `Shift` |
| Theorem 1.6(i) | `regular_of_monotone` | `SmallN` |
| Theorem 1.6(ii) | `exists_irregular_zero` | `Limits` |
| Proposition 3.1 (pair test), Lemma 8.6 (refined pair test) | `regular_of_pair_test`, `regular_of_refined_pair_test` | `Criterion` |
| Theorem 7.4 for integer exponents p ≥ n−1 | `exponent_isRegularPolygon_iff` | `Exponent` |
| Lemma 8.7 (comparison of chords) | `chord` | `Chord` |
| Proposition 8.5(i), n ≤ 10 | `regular_of_bounded_degree` | `Degree` |
| Proposition 8.5(ii), n ≥ 45 | `exists_irregular_zero_of_bounded_degree` | `Examples` |

## What is not covered

- Theorem 1.4 for n ≥ 11 in the range −1 ≤ H ≤ −η_n, and with it Theorem 9.1, Lemmas 9.3–9.13 and Proposition 9.9; for these n the
  count in Theorem 1.5 and, for every n, the stability estimate for −1 ≤ H < 0 (Lemma 9.15).
- Non-integer real exponents p (Theorem 1.1, second statement, and Theorem 7.4).
- The vector bundle and its Euler number as objects. Lean proves what they are used for: the zeros, their number (n−1)!, the behaviour
  under rotation, nondegeneracy and the sign of the determinant.
- The second proof in Section 5 of the paper (squares of Gegenbauer polynomials) and some remarks.

## A shorter proof of the main theorem

The files do not translate Sections 4–7 of the paper word for word. Instead of the differential equation in k they use the recursion
in the exponent, which makes the proof shorter:

1. `Radial`: the Fourier coefficients of (C + 2cos t)^m are polynomials G_{m,k}(C) with G_{m+1,k} expressed by G_{m,k} and G_{m−1,k}.
2. `Cone`: the cone of sequences φ(0), …, φ(m) whose divided differences with respect to the nodes k² alternate in sign. It is closed
   under sums, products and under the operation φ ↦ (a − k²)/(b − c·φ) that the recursion needs.
3. `Monotone`: by induction on m the logarithmic derivatives of G_{m,k} are in this cone, hence so are the logarithms of the quotients
   G_{m,k}(C)/G_{m,k}(D) for C ≥ D ≥ 2.
4. `Kernel`: the sums that belong to the extreme rays of the cone are nonnegative, by a minimum principle for cosine polynomials.
5. `PairTest`, `Main`: the pair test and Newton's identities.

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

`lake build` checks all files (about two minutes after Mathlib is there). The last command prints the axioms used by each main theorem;
every line has to show only `propext`, `Classical.choice` and `Quot.sound`.

Checks made on 28 December 2026: a complete build without warnings (7279 jobs); the axioms of all 34 theorems in the table; a second,
independent checker (`nanoda`, which comes with this version of Lean) accepted the exported proofs of all 34 theorems (50,707
declarations). As a test of the tests, a false axiom, a proof with a gap and a proof that had been altered after the export were all
rejected.
