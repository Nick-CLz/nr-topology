# V2-literal-2

(Report returned by the reader; saved by the coordinator; only local paths were shortened. It describes the file `Literal` as it was before the corrections. All points have been adopted since: the comments were corrected, `theorem_1_3_i_section`, `theorem_1_3_i_zeros` and `theorem_1_5_i_index` were added, and Lemma 2.1 now covers all p > 0. So a test file that uses `lemma_2_1_positive` with the hypothesis p ≥ 1 needs a small change. The output files (.out) of the tests are not kept in the repository.)

**Verdict:** faithful, wording should be improved

# Comparison of eight statements of `lean/NRConjecture/Literal.lean` with the paper

**Scope.** Theorem 1.6(i), (ii), Propositions 4.1, 8.5(i), (ii), Lemmas 2.1 and 2.3, Theorem 7.4; in addition the new README (`lean/scratch/paper/README_new.md`) and Remark 10.6 of the paper. Versions (first digits of SHA-256): `Literal.lean` 1d56476a46c5, `lean/scratch/paper/main_new.tex` 3c72fb265903, `README_new.md` 358dc3657d69. The paper's source was changed while I was reading; I read the eight statements, their definitions and Remark 10.6 again afterwards.

**Method.** Each statement was read symbol by symbol: types, coercions, subtraction of natural numbers, powers, quantifiers, default values. Then the wording of the paper was written in Lean independently and derived from the theorem of the file. The tests are in `code/referee/V2-literal-2_*`; all pass.

**Result.** All eight statements are faithful.

| Lean | Paper | Relation |
|---|---|---|
| `theorem_1_6_i` | Theorem 1.6(i) | stronger: neither C¹ nor g_k(0) ≥ 0 is required |
| `theorem_1_6_ii` | Theorem 1.6(ii) | equivalent |
| `proposition_4_1` | Proposition 4.1 | equivalent |
| `proposition_8_5_i`, `proposition_8_5_ii` | Proposition 8.5 | equivalent |
| `lemma_2_1_positive` | Lemma 2.1 | a part: the last sentence, for p ≥ 1 |
| `lemma_2_3` | Lemma 2.3 | equivalent |
| `theorem_7_4` | Theorem 7.4 | equivalent |

Points examined with special care:

- *The functions g_k in Theorem 1.6.* Lean assumes only positivity on (0,∞) and monotonicity on [0,∞). A coordinate 0 contributes nothing because k ≥ 1.
- *Proposition 4.1.* The sum runs over all integers with |k| ≤ m−j; no subtraction is truncated.
- *Lemma 2.1.* The series (6) and the case 0 < p < 1 (only k = 0) are not in the file. The missing case is proved in `T4_lemmas2.lean`.
- *Lemma 2.3.* "Admissible" is written out as H + (1−r)² ≥ 0 with r > 0. That f₀ is given by the integral for all real r makes no difference.
- *Theorem 7.4.* The integral with e^{−ikt} is the usual coefficient of order k, up to the factor 1/(2π). Order −k gives the conjugate number, so the sign does not matter. The base of the real power is nonnegative by hypothesis.

A program confirmed that the 19 theorems in the table of `Literal.lean` use only notions of Mathlib, Lean's core and the library Batteries in their statements. All 93 theorems of `Axioms.lean` depend only on the three standard axioms.

**The accompanying texts.** The following claims were compared with the files and are right:

- the numbers of the statements and the names and files in the tables;
- the list of definitions (15 for the introduction, about 40 lines);
- the two quoted theorems;
- the described deviations: the shorter proof of Theorem 1.1, other points for Theorem 1.6(ii), the lattice argument in place of Poisson summation, and other numbers v_k with 2 and 16 intervals for n = 9 and n = 10;
- the 74 vectors, which differ from those of the paper by less than 2.5 after multiplication by 2^20.

**Proposed corrections** (all minor):

1. "The statements of the theorems in this file use no definition of this project" is true for the table, but not for nine auxiliary theorems of `Literal.lean`.
2. The comments above `proposition_8_5_i` and `theorem_7_4` omit hypotheses (nonzero polynomials with nonnegative coefficients; x ≠ 0).
3. "What is not covered" should mention Lemma 2.1 for 0 < p < 1.
4. The first sentence of the README should say "most results".
5. Remark 10.6 does not say whether Lemmas 2.2, 8.1, 8.3 and Propositions 8.2, 9.2 were formalized.
6. The newest log of the second checker that I found covers 74 theorems and is older than the present `Literal.lean`. The run should be repeated for all 93 before the texts are published.

**Not checked.**

- The proofs themselves; I relied on Lean and did not rebuild the project.
- The other eleven theorems of `Literal.lean`; I compared them only with their short descriptions in the README and in Remark 10.6.
- The second README table beyond names, files and the rows that concern the eight statements.
- The statements about earlier proofs by other people, the tests with false proofs, and the build time.
- Mathlib's own definition of Fourier coefficients, which is not compiled here; the explicit integral was used instead.
- `paper/main.tex`, which was still an older version; all numbers above refer to `main_new.tex`.

## Statement by statement

| Lean (`NR.Literal`) | Paper | Relation | Comment |
|---|---|---|---|
| `theorem_1_6_i` | 1.6(i) | stronger than the paper | n >= 2, n <= 4 and x != 0 as in the paper. g has type Nat -> Real -> Real, but only the values g_k(y) with 1 <= k <= n-1 and y >= 0 are used: positive on (0,oo) and MonotoneOn [0,oo). Two assumptions of the paper are not required: that g_k is C^1, and that g_k(0) >= 0 (a coordinate 0 contributes 0 because k >= 1). Conclusion: all n-1 equations hold if and only if x is a regular n-gon (radius r > 0, centre 0, some order); both directions, as in 'are exactly the regular n-gons'. The comment in the file says correctly that differentiability is not needed. The literal form of the paper (C^1 functions from [0,oo) to [0,oo), indexed by 1..n-1) was derived in T2 (paper_1_6_i). Not vacuous, e.g. g_k = 1. |
| `theorem_1_6_ii` | 1.6(ii) | equivalent | n >= 5. Existence of polynomials g_k (1 <= k <= n-1) with nonnegative coefficients and g_k(0) > 0, and of x with pairwise different coordinates which satisfies all n-1 equations and is not a regular n-gon: exactly the assertion of the paper. The theorem does not say separately that x != 0 and that these polynomials belong to the class of Theorem 1.6 (nondecreasing, C^1, positive on (0,oo)); both follow and were derived in T2 (poly_class, paper_1_6_ii). |
| `proposition_4_1` | 4.1 | equivalent | n >= 2, m = n-1, 0 <= j <= m, theta real, as in the paper. The sum runs over the integers k with -(m-j) <= k <= m-j. The subtractions m-j and m-\|k\| are subtractions of natural numbers, but j <= m and \|k\| <= m-j <= m exclude truncation. The factors n-\|k\|, C(m-\|k\|,j), C(m+\|k\|,j) and e^{ik theta} are those of the paper. 'Q_j >= 0' is expressed as: the complex sum is equal to a real number q >= 0. T3 derives Re >= 0 and Im = 0 for the sum written with \|k\| <= m-j, and evaluates n=3, j=1 (12+12cos theta) and j=m (Q_m = n). |
| `proposition_8_5_i` | 8.5(i) | equivalent | 2 <= n <= 10 (n >= 2 is the general convention of the paper); for 1 <= k <= n-1 the polynomials g_k are nonzero, have nonnegative coefficients and natDegree <= n-1-k; x != 0. The natural subtraction n-1-k does not truncate because k <= n-1, and natDegree in place of degree makes no difference because g_k != 0 (T2, paper_8_5_i, with degree). Conclusion: the full equivalence. The comment above the theorem omits the hypotheses 'nonzero' and 'nonnegative coefficients', see the problems. |
| `proposition_8_5_ii` | 8.5(ii) | equivalent | n >= 45; polynomials with nonnegative coefficients, g_k(0) > 0 (so they are nonzero) and natDegree <= n-1-k for 1 <= k <= n-1; x != 0 satisfies all equations and is not a regular n-gon. The addition 'even with g_k(0) > 0 for all k' of the paper is included. Checked in T2 (paper_8_5_ii). |
| `lemma_2_1_positive` | 2.1 | covers a part | Only the last sentence of the lemma, and only for p >= 1 (the paper has p > 0). h is given by the hypothesis hh, which is the integral (5) with the factor (-1)^k/(2 pi); this is a harmless definition by hypothesis. k is a natural number with k <= p, that is 0 <= k <= p. Conclusion: h is continuous and positive on all of R, which is more than [0,oo). Missing: the series (6), and the case 0 < p < 1, where only k = 0 occurs. The base 2cosh y - 2cos psi is nonnegative, so the real power has its usual meaning. The comment in the file ('second half, for p >= 1') is right. T4 proves the missing case (missing_case) and so the sentence for all p > 0 (paper_2_1_second). |
| `lemma_2_3` | 2.3 | equivalent | p >= 1, H > -1, 0 < s < r, H+(1-r)^2 >= 0 and H+(1-s)^2 >= 0: r and s are elements of the set A of admissible positive numbers, as in the paper. f_0 is given by a hypothesis as the integral in (8) with k = 0, for all real r, while the paper defines it on A as r^p h_0(Y(r)). T4 shows that this makes no difference (paper_2_3: the formula is assumed on A only; paper_2_3': f_0(r) = r^p h_0(Y(r))). Both inequalities of the lemma are in the conclusion; -2*p is a real exponent of a positive base. T4 also confirms that \|x\| is admissible if and only if H+\|z-x\|^2 >= 0 for all \|z\| = 1. |
| `theorem_7_4` | 7.4 | equivalent | n >= 2, real p >= n-1, H > -1, x != 0 and H+\|z-x_j\|^2 >= 0 for \|z\| = 1, as in the paper. The Fourier coefficients of the orders k = 1..n-1 are written as integrals over [0,2 pi] with e^{-ikt}, without the factor 1/(2 pi), which does not matter for their vanishing. The sign is the usual one: T5 shows that e^{iqt} has the coefficient 1 for k = q and 0 otherwise. The other convention would give the same theorem, because the coefficient of order -k is the complex conjugate. The real power has a nonnegative base by the hypothesis hadm, which is automatic for H >= 0; the integrand is continuous, so no default value of an integral occurs. Conclusion: the full equivalence. Not vacuous for H < 0 either (H = -1/4, a regular n-gon of radius 1/2). |

## Points raised

1. **minor** — lean/NRConjecture/Literal.lean, header, lines 15-16 and 36-37; lean/scratch/paper/README_new.md, first sentence of 'The definitions of the project' (line 104) and last sentence of the file (lines 185-186)

   *Problem.* The sentence 'The statements of the theorems in this file use no definition of this project' is not true as written. It is true for the 19 theorems of the table (checked by a program). But nine auxiliary theorems of the same file have project definitions in their statements: const_iff (ConstOnCircle), enorm2_eq (enorm2), mk_eq_iff (ConstOnCircle, Sol, rotSetoid), card_iff (Sol, rotSetoid), E_eq_integral (E), nodeProd_eq_choose (nodeProd), integral_sub_cos (rexpG), two_le_cc (cc), f0_eq (cc, rexpG). The last four do not stand in 'the first part of the file', which the header describes as the translation. The README makes the same claim: 'The theorems in Literal use none of them' and 'the statements in Literal contain no definition of the project'.

   *Correction.* Header: 'The statements of the theorems in the following table use no definition of this project. The other theorems of this file are auxiliary; they translate between these formulas and the definitions of the other files.' README: 'The theorems of the first table use none of them', and 'That the statements of the theorems in the first table contain no definition of the project was checked by a program ...'.

2. **minor** — lean/NRConjecture/Literal.lean, comments above proposition_8_5_i (lines 567-568) and theorem_7_4 (lines 553-554)

   *Problem.* Read alone, both comments claim more than the theorems. The comment on Proposition 8.5(i) does not say that the g_k are nonzero polynomials with nonnegative coefficients (hypotheses h0 and hc). Without nonnegative coefficients the sentence is false: for n = 3, g_1 = 1 - y, g_2 = 1 the point x = (1, e^{pi i/3}, e^{2 pi i/3}) is a zero and not a regular triangle (proved in T8_comment.lean). The comment on Theorem 7.4 does not say x != 0; for x = 0 all these coefficients vanish. The theorems themselves contain the hypotheses.

   *Correction.* Proposition 8.5(i): 'if the g_k are nonzero polynomials with nonnegative coefficients and deg g_k <= n-1-k, and n <= 10, then the zeros x != 0 of the system are the regular n-gons'. Theorem 7.4: insert 'x != 0' in the first sentence.

3. **minor** — lean/scratch/paper/README_new.md, section 'What is not covered', line 135

   *Problem.* For Lemma 2.1 only the hypergeometric series (6) is listed. The last sentence of the lemma is not covered for 0 < p < 1 either (then only k = 0 occurs), because lemma_2_1_positive assumes p >= 1. The table of the README and Remark 10.6 do say 'p >= 1', but the list of what is missing does not mention it.

   *Correction.* Add 'and the last sentence of Lemma 2.1 for 0 < p < 1'. Or extend lemma_2_1_positive to all p > 0; a proof of the missing case of about 20 lines is in code/referee/V2-literal-2_T4_lemmas2.lean (missing_case).

4. **minor** — lean/scratch/paper/README_new.md, first sentence (line 3)

   *Problem.* 'This folder contains proofs of the results of paper/main.tex' claims all results. According to the same file, Sections 5 and 6, Lemmas 7.2, 9.5 and 9.6, the series (6) and most of the remarks are not covered.

   *Correction.* 'This folder contains proofs of most results of paper/main.tex (see "What is not covered") ...', in agreement with the first sentence of Remark 10.6.

5. **minor** — paper, Remark 10.6 (rem:lean), the lists of formalized and of not formalized statements; README_new.md for Proposition 9.2

   *Problem.* Lemmas 2.2, 8.1 and 8.3 and Propositions 8.2 and 9.2 occur in neither list, so a reader cannot see whether they were formalized. The files contain counterparts of the first four (rexp_fourierR, nondegenerate, stab_local_regular, stab_regular_of_zero) and of Proposition 9.2(i) (exists_irregular_of_lt_neg_one). I found no theorem that states Proposition 9.2(ii) in its general form (positivity of the kernel implies the statement, n >= 3); for n >= 9 the argument is inside the proof of Theorem 1.4 (ShiftAll). The README names the first four but not Proposition 9.2.

   *Correction.* Add one sentence to the remark, for example: 'Lemmas 2.2, 8.1 and 8.3, Proposition 8.2 and part (i) of Proposition 9.2 are contained in the files as well; the argument of part (ii) occurs there only for n >= 9, inside the proof of Theorem 1.4.' Add Proposition 9.2 to the README in the same way.

6. **minor** — paper, Remark 10.6, last paragraph ('The proofs were accepted also by a second checker'); README_new.md, lines 182-184; lean/README.md, lines 183-184

   *Problem.* The newest log of the second checker that I found (lean/scratch/logs/nanoda_final.log, 28 December, 02:35) reports 74 theorems and 52998 declarations. It is older than the present Literal.lean (03:03), and the list in Axioms.lean now has 93 theorems, 19 of them from Literal; so these 19 are apparently not included in the log. lean/README.md already says 'all 93 theorems (NDECL declarations)', with the placeholder unfilled. When I read the files, the claim was therefore supported by a log for 74 of the 93 theorems only.

   *Correction.* Run the second checker for all 93 names before the texts are published and insert the number of declarations; otherwise state the number 74.

## Tests

All test files are in code/referee/V2-literal-2_* and were checked with lean/scratch/chk_final.sh. In their final form all pass without errors; errors in first versions were mistakes in the test code, not in the project. T1_check.lean: a program lists all constants in the 19 statements of the table of Literal.lean: none is defined in the project (only Mathlib, Lean core and Batteries); nine auxiliary theorems of the file do use project definitions; statements printed with all coercions; axioms of the eight theorems. T2_limits_degree.lean: the wording of the paper for Theorem 1.6(i), (ii) and Proposition 8.5(i), (ii) derived from the theorems, with functions [0,oo) -> [0,oo) of class C^1 and with degree in place of natDegree; polynomials with nonnegative coefficients lie in the class; the statement of 1.6(i) holds for all systems exactly for n <= 4; example g_k = 1, n = 4. T3_prop41.lean: Proposition 4.1 with a sum over |k| <= m-j; two explicit values. T4_lemmas2.lean: last sentence of Lemma 2.1 for all p > 0, including the case 0 < p < 1 that is missing in the file; Lemma 2.3 with f_0 given only on the admissible set and with f_0(r) = r^p h_0(Y(r)); meaning of 'admissible'. T5_theorem74.lean: Theorem 7.4 with (1/2 pi) times the integral and integer orders 1..n-1; sign convention; order -k; continuity of the integrand; hypotheses satisfiable for H = -1/4. T6_deps.lean: project definitions behind the statements of all 93 theorems listed in Axioms.lean; the result agrees with the README section on definitions. T7_axioms.lean: all 93 theorems depend only on propext, Classical.choice and Quot.sound. T8_comment.lean: Proposition 8.5(i) is false without 'nonnegative coefficients' (n = 3), and Theorem 7.4 is false for x = 0; this concerns two comments, not the theorems. In addition vectors.py (Python): the 74 vectors in ExamplesData.lean have the same orders and the same structure as those in code/degree_examples.json; after multiplication by 2^20 the largest distance of a coordinate other than a is 2.397, so 'less than 2.5' is right.
