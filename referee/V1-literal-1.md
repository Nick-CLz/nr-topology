# V1-literal-1

(Report returned by the reader; saved by the coordinator; only local paths were shortened. It describes the file `Literal` as it was before the corrections. All points have been adopted since: the comments were corrected, `theorem_1_3_i_section`, `theorem_1_3_i_zeros` and `theorem_1_5_i_index` were added, and Lemma 2.1 now covers all p > 0. So a test file that uses `lemma_2_1_positive` with the hypothesis p ≥ 1 needs a small change. The output files (.out) of the tests are not kept in the repository.)

**Verdict:** faithful, wording should be improved

# Theorems 1.1 to 1.5: comparison of `lean/NRConjecture/Literal.lean` with the paper

## What was read

- The eleven statements `theorem_1_1` to `theorem_1_5_last` in `lean/NRConjecture/Literal.lean`, with their comments and the header of the file.
- `lean/scratch/paper/main_new.tex`: the introduction, Sections 2, 3, 8 and 9.5, Remarks 10.4 and 10.6.
- The parts of `lean/README.md` that describe this file.

The proofs were not read; Lean has checked them. The question was only whether the statements say what the paper says.

## How it was compared

Each statement was read against the paper token by token, first in the source and then in the form in which Lean stores it, with all parentheses and coercions. Then the wording of the paper was derived from the Lean statements in eight test files (`code/referee/V1-literal-1_*`, T01 to T08). A numerical script tested the sign and coefficient conventions independently.

## Result

All eleven statements are faithful. No hypothesis is contradictory, and no value of an undefined expression plays a role: the natural number subtractions are exact, the bases of real powers are nonnegative, the denominators are positive, and the distance is taken to a nonempty set. The statements contain no definition of the project and depend only on the three standard axioms of Lean.

| Paper | Lean | Relation |
|---|---|---|
| 1.1 | `theorem_1_1`, `theorem_1_1_real_exponent` | equivalent |
| 1.2 | `theorem_1_2`, `theorem_1_2_strict` | equivalent |
| 1.3(i), 1.5(i) | `theorem_1_5_i_number`, `theorem_1_5_i_nondegenerate` | everything except bundle, section property and Euler number |
| 1.3(ii), 1.5(i) | `theorem_1_5_i_stability` | equivalent; one constant for all H ≥ −1 |
| 1.3(iii) | `theorem_1_3_iii` | equivalent |
| 1.4 | `theorem_1_4` | equivalent |
| 1.5(ii), last sentence | `theorem_1_5_ii`, `theorem_1_5_last` | equivalent, for solutions instead of zeros of the section |

## The questions asked in particular

**Exactly (n−1)! solutions modulo rotation?** Yes. For every number N, the formula with N in place of (n−1)! holds if and only if the set of classes of solutions of norm ρ modulo rotation is finite with N elements (T04).

**Index +1 as in the paper?** Yes. The paper takes the determinant of the derivative on the orthogonal complement of ℂx, with respect to real bases e₁, ie₁, … that belong to complex bases. T05 and T06 derive exactly this from the Lean statement. The Lean statement speaks of every complex complement. This is the same condition: a positive determinant on one complement implies it on all others, because two complements differ by a complex linear isomorphism along the kernel (T08).

**The sign (−1)^k.** With the sign, F is the system E₁, …, E₍ₙ₋₁₎ of the paper. Without it the same theorem holds (T05), since a complex linear isomorphism has a positive real determinant.

**The stability estimate.** Exponents and norms agree. The constant depends on n only and is chosen before H and x. A constant that is zero or negative cannot occur: T07 proves that every constant for which the estimate holds is positive.

## What should be improved

1. The header lists Theorem 1.3(i) without a restriction. The file does not contain the vector bundle, the Euler number, or the rule F(ux)_k = u^k F(x)_k for |u| = 1, which makes F a section. The paper and `lean/README.md` say that bundle and Euler number are not formalized; this file should say it too. The rule could be added as a statement; it follows in a few lines from a lemma of the project (T06).
2. Theorem 1.5(ii) and the last sentence of Theorem 1.5 speak of zeros of the section, the Lean statements of solutions. The equivalence is stated in the file for H ≥ −1 only, but it is needed for H < −1. It is true for every real H (T06) and could be stated without a hypothesis on H.
3. The first sentence of the header says that no theorem of the file uses a definition of the project in its statement. This is true of the theorems in the table, but not of nine auxiliary theorems.

## Not checked

- The correctness of the arguments in the paper.
- The other theorems of the file (1.6, 4.1, 7.4, 8.5 and the lemmas).
- That the intrinsic derivative of the section is the restriction of the derivative to the complement, and that the Euler number is (n−1)!. These are standard facts used in the paper, and they are not formalized.
- The two additions suggested in points 1 and 2 were proved with lemmas of the project, not from the statements of `Literal` alone.
- The numerical script uses floating-point numbers and random samples; it is a test of conventions, not a proof.

## Statement by statement

| Lean (`NR.Literal`) | Paper | Relation | Comment |
|---|---|---|---|
| `theorem_1_1` | 1.1, first statement | equivalent | Same hypotheses (n >= 2, H >= 0, x != 0) and both directions. n - 1 is a natural subtraction with n >= 2, so it is exact. 'Constant on \|z\| = 1' is: there is a real c with value c for all \|z\| = 1. The formula x_j = r exp(i(t + 2 pi sigma(j)/n)), r > 0, sigma a permutation, was proved in Lean to be equivalent to the paper's words: the x_j are pairwise different and the set of the x_j is the vertex set of a regular n-gon with centre 0 and radius r > 0; for n = 2 it is x_2 = -x_1 != 0. Nothing is missing or extra. |
| `theorem_1_1_real_exponent` | 1.1, second statement | equivalent | p is real with p > n - 1 (subtraction in the reals); H >= 0 and x != 0 as in the paper. The bases H + \|z - x_j\|^2 are nonnegative and p > 0, so Real.rpow has its usual meaning. |
| `theorem_1_2` | 1.2, inequality (2) | equivalent | phi is a function on R, but the hypotheses concern only [0, m^2] (continuity) and (0, m^2) (derivatives, signs). iteratedDeriv at an interior point depends only on phi near that point. The version with phi defined only on [0, m^2] and a chain of derivatives phi = d_0, d_1, ..., d_m was derived from it in Lean. All j = 0, ..., m are included. The conclusion 'the complex sum equals a real number s >= 0' is the meaning of >= 0 in (2). The hypotheses can be satisfied (phi = 1). |
| `theorem_1_2_strict` | 1.2, last sentence | equivalent | As before, with the additional hypothesis (-1)^m phi^(m) > 0 on (0, m^2) and the conclusion s > 0 for every theta. The hypotheses can be satisfied (phi(y) = exp(-y), checked in Lean). |
| `theorem_1_5_i_number` | 1.3(i) and 1.5(i), the number of zeros | covers a part | It says exactly that there are (n-1)! solutions of norm rho modulo rotation. Proved in Lean for all n, H, rho, N: the formula with N in place of (n-1)! holds if and only if the set of classes {ux : \|u\| = 1} of solutions of norm rho is finite with N elements. The norm is the Euclidean one. H >= -1 contains the case H >= 0 of Theorem 1.3; n = 2 is included (the paper assumes n >= 3 in Theorem 1.5). That the classes are those of the labelled regular n-gons follows with theorem_1_5_i_nondegenerate (derived in Lean). Missing: the bundle, and that (n-1)! is its Euler number. |
| `theorem_1_5_i_nondegenerate` | 1.3(i) and 1.5(i), the zeros and their index | covers a part | F(x)_i is exactly E_{i+1}(x;H) of the paper. The hypothesis hF defines F uniquely and can always be satisfied. Contained: zeros x != 0 of F = solutions = regular n-gons; the kernel of the real derivative is the complex line Cx; det(L o psi) > 0 for every injective complex linear psi with x not in its range. From this the definition of the paper was derived in Lean: positive determinant on the orthogonal complement of Cx (and on every other complex complement) with respect to the real bases e_1, ie_1, ... that belong to arbitrary complex bases of both spaces, and bijectivity. Missing: F(ux)_k = u^k F(x)_k for \|u\| = 1, which makes F a section of O(1)+...+O(n-1); the bundle; the Euler number; the identification of the intrinsic derivative with the restriction of dE. |
| `theorem_1_5_i_stability` | 1.3(ii) and 1.5(i), stability | equivalent | Same estimate: \|E_k\|^2 is the squared modulus of the coefficient of e^{-ikt} (the sign (-1)^k disappears), the exponents 2k and 2(n-1-k) agree and the subtraction is exact for 1 <= k <= n-1. The denominators are positive, the set of regular n-gons is not empty, so infDist is the true Euclidean distance. C depends on n only and is chosen before H and x. One constant serves all H >= -1, so Theorem 1.3(ii) is included; n = 2 is included as well. 'exists C : R' instead of C > 0 is no loss: every admissible C is positive (proved in Lean). |
| `theorem_1_3_iii` | 1.3(iii) | equivalent | eta > 0 depends on n only; the first statement of Theorem 1.1 (both directions, all x != 0) for all H > -eta, n >= 2. |
| `theorem_1_4` | 1.4 | equivalent | n >= 3, H any real number; the parentheses are right: (for all x != 0: constant if and only if regular n-gon) if and only if H >= -1. |
| `theorem_1_5_ii` | 1.5(ii) | equivalent | n >= 3, H < -1, rho^2 = n(-1-H). The extra hypothesis rho > 0 only fixes the sign of rho and is implicit in 'the sphere \|x\| = rho'. For even n the formula 'no finite set contains one of every class' was proved in Lean to be equivalent to 'the set of classes is infinite'. Difference in wording: the paper speaks of zeros of the section given by E_1, ..., E_{n-1}, the Lean text of solutions (constant sum). The two agree for every real H (paper, Section 8; proved in T06), but the file states this for H >= -1 only. |
| `theorem_1_5_last` | 1.5, last sentence | equivalent | n >= 3, H any real number; for every rho > 0 there are exactly (n-1)! classes if and only if H >= -1. As in 1.5(ii), 'zeros of the section' is replaced by 'solutions', and the Euler number appears only as the number (n-1)!. |

## Points raised

1. **misleading** — lean/NRConjecture/Literal.lean, title and table of the header, row 'Theorem 1.3(i), and Theorem 1.5(i) for H >= -1'

   *Problem.* The header presents Theorem 1.3(i) as stated by theorem_1_5_i_number and theorem_1_5_i_nondegenerate, without a restriction. Three parts of Theorem 1.3(i) are in no statement of the file: that the system defines a section of O(1)+...+O(n-1), that is F(ux)_k = u^k F(x)_k for |u| = 1; the bundle itself; and that (n-1)! is its Euler number. The abstract and Remark 10.6(b) of the paper and lean/README.md say that bundle and Euler number were not formalized, but this file, which is presented as the only one that has to be read, does not.

   *Correction.* Add to the header: 'The vector bundle and its Euler number are not formalized. Of Theorem 1.3(i) the file contains the number of solutions, their description as zeros of F and as regular n-gons, and the index +1, expressed by the determinant.' Better still, also state the section property, for example 'for all u with |u| = 1, all y and i: F (u • y) i = u ^ (i + 1) * F y i'. It follows in a few lines from NR.sys_rotate (code/referee/V1-literal-1_T06_section.lean, theorem equivariance).

2. **minor** — lean/NRConjecture/Literal.lean, theorem_1_5_ii and theorem_1_5_last

   *Problem.* The paper speaks of the zeros of the section given by E_1, ..., E_{n-1} on the sphere, for H < -1 and for arbitrary real H. The Lean statements speak of the solutions, for which the sum is constant. The equivalence of the two is stated in the file only for H >= -1 (first part of theorem_1_5_i_nondegenerate), so for H < -1 the link to the wording of the paper is missing, and the comments do not mention it.

   *Correction.* State the equivalence 'F x = 0 if and only if the sum is constant on |z| = 1' as a separate theorem without a hypothesis on H (proved in code/referee/V1-literal-1_T06_section.lean, theorem zeros_iff, from constOnCircle_iff_E and E_eq_integral), or say in the two comments that for every real H the zeros of the section are the solutions (Section 8 of the paper).

3. **minor** — lean/NRConjecture/Literal.lean, first sentence of the header

   *Problem.* 'The statements of the theorems in this file use no definition of this project' is not true of all theorems in the file. Nine auxiliary theorems use definitions of the project in their statements: const_iff, enorm2_eq, mk_eq_iff, card_iff, E_eq_integral, nodeProd_eq_choose, integral_sub_cos, two_le_cc, f0_eq. The last four are not in 'the first part of the file', which the header describes as the translation.

   *Correction.* Write: 'The statements of the theorems listed in the table use no definition of this project; the auxiliary theorems (const_iff, card_iff, E_eq_integral, nodeProd_eq_choose, f0_eq and others) connect them with the definitions of the other files.'

## Tests

All files are in code/referee/V1-literal-1_*, each with its output (.out). The final runs show no error and no sorry; the derived theorems use only propext, Classical.choice and Quot.sound.
- T01_types.lean: elaborated types of the eleven theorems with all parentheses and coercions; no constant declared in NRConjecture.* occurs in them; each theorem depends on the three standard axioms only.
- T02_thm11.lean: the formula for 'regular n-gon' is equivalent to 'pairwise different points whose set is the vertex set of a regular n-gon with centre 0 and positive radius'; n = 2; Theorem 1.1 with the words of the paper on both sides; a counterexample exists for every H < -1 (from theorem_1_4).
- T03_thm12.lean: Theorem 1.2 for phi defined on [0, m^2] only, with a chain of derivatives instead of iteratedDeriv, both parts; the hypotheses can be satisfied (exp(-y), and the constant 1).
- T04_number.lean: 'a set S with exactly one element of every class and N elements' is equivalent to 'the set of classes is finite with N elements'; hence (n-1)! classes, also of the labelled regular n-gons; last sentence of Theorem 1.5; for Theorem 1.5(ii), 'no finite set suffices' is equivalent to 'infinitely many classes'; example n = 4, H = -2, rho = 2.
- T05_index.lean: positive determinant with respect to the real bases belonging to arbitrary complex bases, on every complex complement; bijectivity; the same for F without the sign (-1)^k.
- T06_section.lean: the same on the orthogonal complement, with the Euclidean norm; a complex basis of it with n-1 elements exists; zeros exist for every H >= -1. With lemmas of the project: F(ux)_k = u^k F(x)_k; zeros of F = solutions for every real H; Theorem 1.5(ii) for zeros of F.
- T07_stability.lean: the set of regular n-gons is not empty; the denominators are positive; every admissible C is positive; the integral is the coefficient of e^{-ikt} of any trigonometric polynomial; the estimate in the words of the paper with C > 0.
- T08_complements.lean: a positive determinant on one complex complement implies it on every one (linear algebra only); list of the auxiliary theorems that use definitions of the project; list of the Mathlib constants in three statements.
- num_conventions.py (floating point): the integral formula agrees with the formula for E_k in Section 8 for n = 2..7 (relative difference about 1e-15); 150 random regular n-gons, n = 2..6, H >= -1: all determinants positive, with and without (-1)^k; the quotient of the two sides of the stability estimate (without C) stayed below 3.2 for n = 2..5 over random x and H with very different sizes.
