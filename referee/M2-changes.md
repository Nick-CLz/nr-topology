# M2-changes: referee report on the changed passages

Object: the new version of paper/main.tex (1742 lines), compared with the version that the earlier referees read, and the list of all 137 changed passages. Line numbers refer to the new version.

**Verdict: correct with minor fixes.** I found no false theorem, no gap in a proof, and no passage in which something was lost that a later proof needs. There are ten minor points (Section 8). Two are left-overs that must be removed before the text is published (a placeholder in line 1702, a check part that is not in the repository yet), five are wordings that say too much or too little, and three are optional.

## 1. Method

- I read the list from beginning to end and every changed passage in its context in the new version. The abstract, Section 1 and Section 10 were read completely.
- Every new or changed formula was derived again by hand. Five scripts (Section 9) test formulas and numbers; they do not replace the derivations.
- To separate layout from content, I compared old and new text after removing layout commands (alignments, spaces, sizes of brackets):
  - 23 changes are layout only: 28, 32, 33, 34, 36, 37, 38, 40, 41, 50, 74, 105, 106, 107, 109, 110, 111, 112, 116, 118, 124, 127, 130.
  - 26 changes are, up to layout, the renaming v -> Delta of the number m^2 - nu: 75, 76, 77, 79, 80, 82-85, 87-95, 97-104. Nothing of the old notation is left (script 1).
  - 88 changes have new content.

## 2. The changes one by one

| Changes | Subject | Result |
|---|---|---|
| 1, 2 | date; "Let n >= 2" | right |
| 3 | abstract | right except issue 3 |
| 4-6, 18, 23, 24, 26, 27, 30, 31, 35, 52 | history and credits | agree with the credit report R13 and with the text of Khandhawit and Nikolov, whose theorem and Lemma 3 I read |
| 7 | circle of radius R: H becomes H/R^2 and H >= -1 becomes H >= -R^2 | right |
| 8 | heading of Theorem 1.1 | issue 5 |
| 9 | comment on Theorem 1.1 | deduction right; the conclusion of the last sentence was lost, issue 2 |
| 10, 25 | Theorem 1.2 and the lemmas of [AFTD] | the deduction by the mean value theorem for divided differences is right |
| 11-14 | Theorem 1.3 and comment | right; the count "all indices +1 implies that all zeros are regular n-gons" is right |
| 15, 16 | comment on Theorem 1.4 | right, ranges of n consistent |
| 17 | new Theorem 1.6 (`thm:limits`) and comment | right (Section 3 below); optional sharpening, issue 10 |
| 19, 20, 22 | outline | right |
| 21 | outline of the topology and of Section 9 | right; two meanings of g_k, issue 6 |
| 29 | Lemma `lem:f0`, Chebyshev's inequality | f_0' = (p/pi) int omega (r - cos psi), omega nondecreasing in -cos psi: right |
| 39, 42, 44-49 | Sections 5 to 7 | right. Legendre's equation in t = coth y; -chi(y;-lambda) is the Weyl function and its imaginary part divided by pi is (s+p^2) rho_y(s); 1/(s+k^2) are the Fourier coefficients of pi cosh(sqrt(s)(pi-theta))/(sqrt(s) sinh(pi sqrt(s))) |
| 43, 51, 53-58, 60, 62, 63, 65, 66 | small changes in Sections 7 to 9 | right; the ranges of k that were moved (55, 56) or added (61) are complete |
| 59 | new Section 8.4 | right (Section 3 below); half-sentence missing, issue 9 |
| 61, 67 | kernel; the case n <= 5 by hand | right (Section 4) |
| 64 | the two families of solutions | convexity argument right; range of the computation, issue 4 |
| 68-71 | Toeplitz condition | right; T(2) = J/(2m-1) + (1/m - 1/(2m-1)) I |
| 72, 73 | range 6 <= n <= 29; start of the part n >= 30 | right |
| 75-104 | Lemmas `lem:exponent` and `lem:bobe` with Delta | all identities confirmed by computer algebra; the reworded Steps 3 and 7 (86, 96) are right |
| 108, 113-115, 117 | small changes in Section 9 | right; the list of reused letters (115) is complete |
| 119 | weights c_k and Fejer's extremal property | right |
| 120 | integers 1 <= p < n-1 | right: a regular (p+1)-gon with n-p-1 zeros is a solution; the 2p equations are independent at a regular n-gon; 2n-2p > 2 |
| 121, 122 | explicit identity; Remark `rem:topform` | identity, orders and count right; reference for the converse incomplete, issue 8 |
| 123, 125 | Remark `rem:computer` | agrees with the program and its log; issue 7 |
| 126, 128, 129 | production note | placeholder, issue 1; the rest agrees with the reports R01 to R13 (all "correct" or "correct with minor fixes") |
| 131-137 | bibliography | consistent with the text; all 24 entries are cited |

## 3. Section 8.4 (Theorem `thm:limits` and three remarks)

I derived everything in this section completely, the case n = 4 three times.

**Beginning of the section.** For t in [0,1] the functions (1-t) g_k + t are again positive and nondecreasing, so the determinant at a regular n-gon does not vanish along the deformation; for t = 1 the derivative is complex linear. So the index is +1. Script 4: positive determinant in 600 of 600 random cases (2 <= n <= 8, H >= -1, random labelling). Control: for n = 4, H = -2, R^2 = 3/4 the index is -1, as the factor a^2 - b^2 for k = n/2 predicts.

**Part (ii).**
- Criterion: p_j a^{-2(N-l+1)} = a^{2(l-j)-1}, so r_l^{2p_j} tends to 1 for l <= j and to 0 for l > j, also for j = N and l = 1. Coefficients c_j(k) > 0 exist as soon as both signs occur, and g_k(0) = c_N(k) > 0.
- Odd n >= 5 and even n >= 8: closed forms of T_l(k), the symmetry k -> n-k, the first member of the progression beyond pi (including kappa = pi/2 for even n), the cancellation of the first order in epsilon, and Q = 2 sin^2(pi/n) cos(pi/n) cos(2pi/n)(3 + 2cos(2pi/n)) for odd n. All right.
- n = 6: all ten entries of the table are right.
- Script 2: both signs for every k for 5 <= n <= 40 with epsilon = 1/(100 n^2), smallest margin 0.0634 epsilon^2. Explicit polynomial systems with an irregular zero for n = 5, 6, 7, 8, 9, 12 with 120 digits: |E_k| at most 1.3e-110 relative to the largest coefficient; 3, 4, 4, 5, 5, 7 different moduli.

**Part (i).** The reduction to nonzero coordinates, n = 2, the triangle argument for n = 3 (the arcs are shorter than pi because no arc vanishes) and the cases (a) to (e) for n = 4 are complete: the normal form covers every position, the cases cover 0 <= alpha <= 90 and -90 < delta <= 90 (degrees), and all end points and strict inequalities are right. Script 2: a local search over directions and weights found 63 zeros for n = 3 and 60 for n = 4, all regular up to 1e-8; the same search for n = 5 found 11 irregular zeros among 21.

**Remark `rem:twomoduli`.** tr M_Z^2 >= n^2 |Z|, sigma >= n|Z|(n-|Z|) >= n|Z||Z'| and tr(M_Z M_Z') < 0 are right, and the strict inequality needs only q_k > 1 and sigma > 0. For one modulus see issue 9.

**Remark `rem:degree`.** The two monotonicity conditions give |L_k| <= (m-k) tau, and `eq:smallV` uses nothing else, so the statement for n <= 5 is right. For n = 6 and g = 1, 1+u^3, 1, 1+u, 1 the kernel at theta = pi, rs = 1 is -0.0276, -0.184, -0.0145 for tau = 0.1, 0.3, 0.5. This confirms that the kernel can be negative.

**Remark `rem:three`.** grad Phi = Y, the Hessian is -(rho^2 n_j + kappa), and all critical points are nondegenerate extrema. For H < -1: the product ab = -1 + 2X^{-1} with X = rho^2/(-1-H), which gives (16 - 4 sqrt 2)/7 <= X <= (16 + 4 sqrt 2)/7, that is, 1.4776 to 3.0938. For ab = 1/3 the second solution is a^2 = 1/6, b^2 = 2/3. The value X = 3 of Theorem `thm:topneg`(ii) lies inside. All right.

## 4. Section 9

- `eq:smallV`: coefficients 1/3 (n = 3); 2/3, 1/9 (n = 4); 9/10, 3/10, 1/20 (n = 5). For n = 5 the bracket is at least 1/20 if cos 2 theta >= 0, and larger than 13/20 - 9/(10 sqrt 2) = 0.0136 otherwise. The true minima are 0.0500 and 0.3636. For n = 6 the same bound fails (minimum -0.2267), so the argument really ends at n = 5. 300000 random L_k with |L_k| <= (m-k) tau for each n = 2, ..., 5 satisfy both inequalities and V > 0.
- Line 1105: a convex function of nu with the value 0 at m^2 and 1 at (m-1)^2 is at least m^2/(2m-1) at 0. The values beta_k(2) = (m^2-k^2)/(2m-1) are right.
- `lem:exponent`, `lem:bobe`: all identities and expansions were confirmed symbolically (Riccati equation, `eq:eta`, `eq:varpi`, Steps 4 to 9, `eq:rb2`, `eq:eps`, `eq:epsv`, `eq:f3`, `eq:bexp`), and the inequalities at 160 random points with 110 digits.
- Toeplitz part: I did not repeat the exact certificate. I compared the text with the program (part `shifts`: 3 <= n <= 29, bounds in multiples of 2^{-60}, row-sum bound including the rounding, fraction-free elimination) and with its log (8 to 373 intervals, 373 for n = 29). It was repeated independently in R03 and R11 for 3 <= n <= 29, and with determinants in R10 for 3 <= n <= 17, as line 1691 says. My grid of eigenvalues agrees: smallest value 8.63e-5 for n <= 29 (n = 29, C = 0.750), and -6.84e-4 for n = 30, C = 0.745.
- Section 9.6: `eq:EPsi`, the inverse of the chart (error 3.7e-15) and f_k/w = c^{(m-k)/2} g_k(C(r)) for beta = 1 are right.
- Remark `rem:threshold` (not changed, read because Remark `rem:computer` refers to it): the left-hand side is exactly (m-13)/(6(m+1)), and sigma = 1/2 is admissible exactly for m >= 4.

## 5. Section 10

- The identity in the third remark (line 1668) holds for 400 random x, 2 <= n <= 7, H >= 0, also with zero coordinates (relative error 2.3e-15). Near a regular 5-gon the left-hand side has order 2.01, and E_k and the inner sums have order 1.00 and 1.02.
- For 3 <= n <= 8 and 1 <= p < n-1 the regular (p+1)-gon with zeros is a solution, and the rank of the 2p equations at a regular n-gon is 2p.

## 6. Ranges of n

By hand for n <= 5 and n >= 30, computer for 6 <= n <= 29: stated in this way or compatibly with it in the abstract (lines 44, 45), the comment on Theorem 1.4 (141), the outline (199, 201, 206), Section 9 (1106, 1130, 1133, 1155, 1160), Remark `rem:threshold` (1580, 1582) and Remark `rem:computer` (1679, 1681, 1691). The production note (1697 to 1702) mentions only n >= 30 and is compatible. The only imprecise place is line 1105 (issue 4). The ranges n <= 4 and n >= 5 of Theorem 1.6 are consistent everywhere (46, 165, 166, 170, 989, 990, 1675, 1690).

## 7. Claims of the abstract, Section 1 and Section 10

| Claim | Support | Result |
|---|---|---|
| another proof, no priority; most general result by Khandhawit and Nikolov (H >= 0, real exponent) | [KN], Theorem 1 | right |
| cosine sums for phi continuous and completely monotone up to order n-1 | `thm:cosine` | right, continuity now included |
| (n-1)! nondegenerate zeros, Euler number (n-1)! for every H >= 0 and every norm | `thm:topology`(i) | right |
| stability uniform in H >= 0, constant not explicit | `thm:topology`(ii) | right |
| exact range H >= -1 for n >= 3; topological description for these H | `thm:negshift`, `thm:topneg`(i) | right |
| computation only for 6 <= n <= 29 | `sec:toeplitz` | right |
| n <= 4: only regular n-gons; n >= 5: further solutions | `thm:limits` | right with the hypothesis "nonzero", issue 3 |
| real p >= n-1, coefficients of orders 1 to n-1, H > -1 | `thm:fourier` | right, but the conclusion is not stated, issue 2 |
| E_k = sum x_j^k g_k(abs(x_j)^2), degree at most n-1-k, g_k(0) > 0 if H > -1 | first formula of Section 8.2 | right: g_k(0) = binom(n-1,k)(1+H)^{n-1-k} |
| part (i) of Theorem 1.6 gives an elementary proof for n <= 4 and H >= -1 | hypotheses hold, also for H = -1 | right |
| proofs of Theorems 1.1, 1.2, 1.3, 1.6 do not depend on computation | read | right |
| H < -1: further zeros, infinitely many for even n | `thm:topneg`(ii), `prop:negative`(i) | right, also numerically for 3 <= n <= 9 |

## 8. Issues (all minor)

1. **Line 1702, production note.** "when it tried to prove Theorem~\ref{thm:main} by topological means alone, @@LCOUNT@@." The placeholder is not replaced. Fix: "... by topological means alone; it was then examined by [number] further runs."
2. **Lines 88-89, Section 1.2.** "for real $p\ge n-1$ it suffices to assume that the Fourier coefficients of orders $1,\dots,n-1$ of the function in question vanish". The sentence does not say what this suffices for. For p > n-1 Theorem 1.1 says only "not constant", so the reader cannot supply the conclusion (x is a regular n-gon, Theorem `thm:fourier`). The old version stated it. Fix: "for real $p\ge n-1$ the point $x$ is a regular $n$-gon as soon as the Fourier coefficients of orders $1,\dots,n-1$ of the function in question vanish; and $H$ may be negative, ..."
3. **Line 46, abstract.** "with polynomials $g_k$ with nonnegative coefficients. For $n\le4$ every such system has only the regular $n$-gons as solutions". Read literally this is false: the zero polynomial has nonnegative coefficients, and for n = 2, g_1 = 0 every x is a solution. Theorem 1.6 requires positive functions. Fix: "with nonzero polynomials $g_k$ with nonnegative coefficients."
4. **Line 1105, Section 9.1.** "The first one, in Section~\ref{sec:toeplitz}, works for $n\le29$ and uses a computation". For n <= 5 that section uses no computation. Fix: "works for $n\le29$ and uses a computation if $n\ge6$".
5. **Line 78, heading of Theorem 1.1.** "for $n\ge3$ distinct points also~\cite{Sniper}" credits the whole theorem. The second statement concerns real p > n-1, and by line 213 (and by R13) these notes treat integer exponents only. Fix: "for integer exponents and $n\ge3$ distinct points also~\cite{Sniper}".
6. **Lines 156-170 and 198, Section 1.** The symbol g_k has two meanings within the introduction: functions of |x_j|^2 (Theorem 1.6) and the coefficient polynomials g_k(C) (outline). They are different polynomials: for n = 3, k = 1 they are 2(1+H+u) and 2C. Fix in line 198, after "$(C+w+w^{-1})^{n-1}$": "(these $g_k$ are not the functions of Theorem~\ref{thm:limits})".
7. **Lines 1681 and 1690, Remark `rem:computer`.** "All programs accompany the paper", and the tests of Theorem 1.6 described in line 1690. When I checked, code/check_proof.py had no part for Theorem 1.6 and there was no log of it. The part must be added together with the text. I can confirm the content: script 2 obtains the same results independently.
8. **Line 1674, Remark `rem:topform`.** "For $H\ge-1$ the converse is true by Lemma~\ref{lem:nondeg}". The converse needs index +1, but the lemma gives only the kernel of the differential, that is, nondegeneracy. The index is determined at the beginning of Section 8.4 and in the proof of Theorem `thm:topneg`(i). Fix: "For $H\ge-1$ the converse is true, because the regular $n$-gons are nondegenerate zeros of index $+1$ (see the beginning of Section~\ref{sec:limits}), and the condition is satisfied by Theorem~\ref{thm:topneg}."
9. **Line 985, Remark `rem:twomoduli` (optional).** "so $|Z|\ge n$, and $x$ is a regular $n$-gon". A reason is missing. Fix: "so $|Z|\ge n$, all coordinates have the same modulus, and by Newton's identities $x$ is a regular $n$-gon."
10. **Lines 170 and 990 (optional, not an error).** "for $n\ge6$ we do not know" (whether part (ii) remains true for deg g_k <= n-1-k). For n = 60 it does remain true. The referee run L6 found a configuration of 60 points; script 5 checks it independently of that run's program, with rational radii, rational points of the circle and interval arithmetic with 400 bits. The numbers sum |x_j|^{2l} x_j^k, 0 <= l <= n-1-k, have both signs for k = 1, ..., 58 on a whole interval of one radius (smallest extreme value 5.1e-3, for k = 3), and the equation for k = 59 has a solution in this interval by a change of sign. Hence there are positive coefficients. Replacing every x_j by its d-th roots, and g_k by g_k(u^d) for the index dk, gives the same for n = 60d. Possible text: "for $n=60$ and its multiples it remains true; for the other $n\ge6$ we do not know."

Not counted as issues: Delta denotes the Laplacian in Section 5, an angle in the proof for n = 4 and m^2 - nu in Section 9.3 (three separate sections, each time defined). 15 labels are never used (`eq:Mexp`, `eq:Q`, `eq:T`, `eq:Y`, `eq:calV`, `eq:first`, `eq:slack`, `lem:inversion`, `rem:threshold` and six section labels); this is harmless.

## 9. References and scripts

References (script 1): 124 labels, 109 different references, 24 cited keys, 24 entries. No reference without a label, no label defined twice, no citation without an entry, no entry that is never cited. For 281 phrases such as "Lemma \ref" the word agrees with the kind of the labelled object. I looked up the objects of all references in changed passages; apart from issue 8 they are the right ones. Environments, braces, displays and dollars are balanced.

Scripts in code/referee, one core, fixed seeds, all tests passed:

| Script | Content | Time |
|---|---|---|
| `M2-changes_1_refs.py NEW.tex [OLD.tex]` | references, left-overs, places with ranges of n | 1 s |
| `M2-changes_2_limits.py` | Theorem 1.6 and Remarks `rem:twomoduli`, `rem:degree`, `rem:three` | 24 to 37 s |
| `M2-changes_3_section9.py` | Section 9: symbolic identities, `eq:smallV`, grid for T(C) | 5 to 8 s |
| `M2-changes_4_remarks.py` | Sections 1, 7, 9.6 and 10: identities, ranks, index at regular n-gons | 1 s |
| `M2-changes_5_degree_bound_n60.py` | the example for n = 60 (issue 10) | 7 s |

## 10. What I did not check

- The exact certificate for 6 <= n <= 29 was not run again by me (see Section 4).
- Web pages, Lean sources and papers other than [KN] were not opened; credits were compared with the report R13 only.
- The statements of the production note about the course of the work, apart from the verdicts of R01 to R13, cannot be checked from the text.
- Unchanged proofs were read only as far as the changed passages use them.
- The searches for zeros and the random tests support the hand proofs; they prove nothing by themselves.
