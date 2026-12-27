# Report L4-falsifier: attempts to refute Theorem `thm:limits` and Remark `rem:three` by computation

Object: `paper/draft-limits.tex`. From `paper/main.tex` I used the introduction and Section 8 only. The notes, the other reports, logs and scripts were not read.

**Verdict: correct with minor fixes.** No counterexample to part (i), no failure of the construction in part (ii), no conflict with the statement on the indices, no error in the remark. Three small points of wording are listed in Section 7; none of them touches a proof.

Scripts: `code/referee/L4-falsifier_*.py` (one core, fixed seeds, each below one minute).

| script | content | time |
|---|---|---|
| `_1_angles` | relaxed problem for n = 3, 4: criterion, many starts, exhaustive subdivision | 32-43 s |
| `_2_newton` | random and targeted systems, Newton, n = 3, 4 (controls n = 5, 6, 7); index of the regular n-gons | 47 s |
| `_3_index` | explicit systems for n = 5, 6, zeros from many starts, indices, paths of zeros | 32 s |
| `_3b_highprec` | the zeros and determinants of `_3_index` with 60 digits | 0.2 s |
| `_4_remark` | Remark `rem:three` | 5 s |
| `_5_construction` | the proof of (ii) carried out literally for n = 5,...,24; displayed formulas; first sentences of Part A | 3 s |
| `_6_cases` | each intermediate claim of the case n = 4 against the exact criterion | 10 s |
| `_7_degrees` | exploration of the question that the draft leaves open (degree bound n-1-k) | 21 s |

## 1. Part (i), relaxed problem: angles and weights

Number the points so that the moduli increase and put V_i(k) = sum_{j>=i} z_j^k. Weights 0 < w_1 <= ... <= w_n with sum_j w_j z_j^k = 0 exist if and only if 0 = sum c_i V_i(k) with c_1 > 0 and c_i >= 0. By Farkas they do not exist if and only if some direction l satisfies l.V_1 > 0 and l.V_i >= 0 for i >= 2. This is weaker than what the theorem assumes (the weights for different k need not come from functions g_k), so a proof that only squares survive is stronger than what is needed.

* **Criterion.** 1000 random cases (n = 3,...,6) agree with linear programming, 102 of them feasible.
* **Many starts.** Margin = max_k max_l min_i l.V_i(k); a negative value would be a counterexample. Starts: random, near regular polygons, near configurations with coinciding or opposite points.
  * n = 3 (600 starts) and n = 4 (2100 starts): the smallest margin is 0 up to rounding, never negative.
  * For n = 4 the value 0 is reached only at the squares and at (z_1, z_2, z_3, z_4) = (i, i, -1, 1) and its conjugate. At distance at least 0.3, 0.1, 0.03, 0.01 rad (maximum norm) from these eight configurations the smallest margins are 1.6e-1, 2.8e-2, 3.2e-3, 3.8e-4. The margin grows like the square of the distance.
  * Positive control: the same search finds negative margins for n = 5 (40 of 800 starts, best -1.3e-2) and n = 6 (101 of 600 starts, best -2.4e-3), as part (ii) predicts.
* **Exhaustive subdivision.** The torus of angles (theta_n = 0) is divided into boxes; a box is discarded if one direction l works for one k on the whole box, with a safety margin of 1e-9 against rounding.
  * Near the regular polygons (radius 0.4 rad) I use the coordinates theta_j = arg zeta_j + r u_j, max|u_j| = 1, and divide those V_i that vanish at r = 0 by r. All boxes, including those with r = 0, get a certificate: 128 boxes for the 2 triangles, 2544 boxes for the 6 squares.
  * Near (i, i, -1, 1) write z_1 = ie^{ia}, z_2 = ie^{ib}, z_3 = -e^{ic}, z_4 = 1 with |a|, |b| < 30 degrees, |c| <= 60 degrees. If c <= 0, then l = i excludes k = 1; if c > 0, then l = -i excludes k = 3 (exact, one line each).
  * The rest of the torus: 280 boxes for n = 3 and 5184 boxes for n = 4, none without certificate.

  So for n = 3 and n = 4 only the angles of the regular polygons are possible. This is an independent confirmation of the main step of (i); it uses floating-point numbers with a safety margin and is not a formal proof.
  * Controls: with one of the three equations omitted, 0.5 to 2 percent of the torus survives, with strictly feasible centres. 66174 random certified boxes contain no feasible sample point. At 240000 random points near the squares the margin is at least 1.67 r^2.
* **Borderline configuration.** At (i, i, -1, 1) the equations for k = 1 and k = 3 have solutions with w_1 = w_2 = 0, and the equation for k = 2 has the solution with equal weights. So the condition w_1 > 0 cannot be dropped in the statement about the angles. The draft uses it at this point, in case (a), where the real part of the equation for k = 1 gives z_1 = -z_2.

For the angles of a square the equation k = 1 gives equal moduli of opposite points and k = 2 then gives equal moduli. I checked this by hand for all three orders of the points.

## 2. Part (i), the statement itself

Every start has its own system with random nondecreasing C^1 functions g_k (sums of powers up to 12; sums of logistic steps of width 0.003 to 0.3; powers up to 80; mixtures), and a damped Newton iteration runs on the sphere.

* n = 3: 36000 systems, 25036 zeros found. n = 4: 36000 systems, 20208 zeros found. All are regular polygons (defect below 2e-11).
* Targeted systems: x is prescribed with angles of small margin, and the g_k are steps between the moduli of x whose heights minimise |E_k(x)|. n = 3: 2929 zeros, n = 4: 2429 zeros, all regular.
* Positive control: the same targeted procedure for n = 5 gives 598 zeros, 4 of them not regular.
* How strong is this test? 27000 purely random systems for n = 5, 6, 7 gave 11643 zeros, all regular, although other zeros exist for special systems. So the random test alone is weak; the test of Section 1 is the decisive one.
* The regular n-gons are nondegenerate zeros of index +1 in 24000 random systems (n = 3,...,6), as the first paragraph of the new section says.

## 3. Part (ii) and the indices

**The construction.** For n = 5,...,24 I carried out the proof literally: sets, perturbation, radii r_l and exponents p_j with an integer a, positive c_j(k). The closed formulas for T_l(k), the signs for 2 <= k <= n-2, the expansions -eps^2 Q and +-(n-1)^2 eps^2 Q, Q > 0, and |E_k(x)| = 0 (relative 3e-61) are confirmed. The ten displayed values for n = 6 and the formula for Q are identities (sympy).

**Explicit systems.** g_k(tau) = sum_i c_i(k) tau^{p_i}, all c_i(k) > 0 (the values are printed by the script).

* n = 5: exponents 0, 170, 3000; x* = (e^{+-i 41.7}, e^{-0.00045 +- i 105}, -e^{-0.0086}) (angles in degrees). From 12000 random starts on the sphere |x| = |x*|, two classes of zeros are found besides the regular pentagons:

  | angles | 10^5 log of the moduli | index | labelled classes modulo rotation |
  |---|---|---|---|
  | +-41.7, +-105, 180 (this is x*) | 0, 0, -45, -45, -860 | +1 | 120 |
  | +-41.21, +-105.20, 180 | -11.24, -11.24, -66.24, -66.24, -794.01 | -1 | 120 |

  Sum of the indices: 0. The 24 regular pentagons have index +1, total 24 = 4!. The path of zeros of (1-t)g_k + t C_k that starts in x* turns back at t = 0.0196 and ends at t = 0 in the second class, with the opposite index.
* n = 6 (24000 starts): exponents 0, 530, 200000; x* has the angles +-92.7, +-44.6, 0, 0 and the log moduli 0, 0, -7.2e-6, -7.2e-6, -0.0055, -0.0059. Two further classes again: x* with index -1 (720 labelled classes) and one with the angles +-92.697, +-44.599, +-0.218 and index +1 (720). Sum 0; the 120 regular hexagons have index +1. Here the paths of both classes meet at t = 8.2e-5 in a configuration with x_5 = x_6, where two zeros of index -1 and two of index +1 cancel.
* Six more random systems for n = 5: each has two further classes with indices +1 and -1, 120 labelled classes each, sum 0.
* The zeros and the signs of the determinants for n = 5 and n = 6 were confirmed with 60 digits.

The numbers agree with the statement "if there are finitely many further zeros, their indices add up to 0". Newton's method cannot prove that all zeros were found, but the sum 0 is what a complete list must give.

## 4. Remark `rem:three`

* E_2 = sum x_j^2, E_1 = 2 sum x_j(s+|x_j|^2) (Fourier coefficients, error 6e-14); parametrisation by orthonormal frames, |x_j|^2 = rho^2(1-n_j^2)/2, |E_1/2| = (rho/sqrt 2)|Y-(Y.n)n|, grad Phi = Y, and the Hessian form are confirmed (error at most 6e-8, by finite differences).
* H >= -1: for 42 pairs (H, rho), including H = -1, 5833 zeros were found, all equilateral; Phi has exactly the two critical points +-(1,1,1)/sqrt 3, with definite Hessian.
* H < -1: with q = rho^2/(-1-H) the interval is [1.477592, 3.093836]. For 67 values of q in [0.05, 6], including q = end point +- 0.001, zeros which are not equilateral were found exactly for q in the interval. The range [-1/(2 sqrt 2), 1/(2 sqrt 2)] of ab and both end points are confirmed symbolically.
* The closed interval is right: at both end points n = (1/2, 1/2, +-1/sqrt 2) gives a zero which is not equilateral (residual 6e-16).
* "Each of them also with a != b": the only value to check is ab = 1/3 (q = 3/2). There two of the four solutions (a, b) have a = b, and the other two give 6 critical points besides +-(1,1,1)/sqrt 3, as claimed. For the other values of q inside the interval there are 12, and the indices of all 14 critical points add up to 2.

## 5. Check of the text by hand

I re-derived every formula and went through every case. In particular:

* **Reduction in (i).** The induction over the number q of nonzero coordinates uses the equations 1,...,q-1 and then the equation q, which is available because q <= n-1.
* **n = 3.** The arcs 2A_j are positive with sum 360 degrees, so the three points z_j^2 are distinct; hence a positive combination equal to 0 excludes arcs >= 180 degrees.
* **n = 4, "Lengths" and "Directions".** Both observations are correct, including w = w', cos k delta = 0 and |cos k delta| = 1/2.
* **n = 4, cases.** (a) alpha = 90, (b) and (c) alpha <= 45, (d) and (e) 45 < alpha < 90 cover everything. The strict and weak inequalities and the congruences modulo 180 or 360 degrees are right, also for alpha = 0, alpha = 45, delta = 0, delta = 90, eta = 0 and w_1 = w_2.
* `_6_cases` tests each intermediate claim of (c), (d), (e) and both observations against the exact criterion of Section 1 at 2 million random points per case (the hypothesis of a claim holds at 1500 to 2 million of them): no violation.
* **Criterion in (ii).** p_j a^{-2(N-l+1)} = a^{2(l-j)-1}, so r_l^{2p_j} tends to 1 for l <= j and to 0 for l > j. The case j = N (p_N = 0) and l = 1 (r_1 = 1) are covered.
* **Odd n and even n >= 8.** The arguments with the arithmetic progressions are correct, including the exclusion of 2 pi for k = n/2.
* **Indices.** (1-t)g_k + t satisfies the hypotheses of Lemma `lem:nondeg` for 0 <= t <= 1, so the determinant does not change its sign.
* **Part A.** For n = 2,...,8 and five values of H >= -1, g_k has degree n-1-k and nonnegative coefficients, and g_k(0) > 0 for H > -1.

## 6. Additional information on the open question (exploration, not a check)

The draft says that it is not known whether (ii) holds with deg g_k <= n-1-k. I searched among the configurations that are symmetric under complex conjugation, for n = 5,...,9, and found no example. The best scale-free margin stays between -0.20 and -0.27, that is, clearly away from 0. For n = 5 with one common bound P for all degrees, examples near the configuration of the draft appear only for P of about 800 to 1000. This is weak evidence that (ii) fails under the degree bound. It proves nothing, and the sentence of the draft is accurate as it stands.

## 7. Issues (all minor)

1. **Part A, "For every system of this form with nondecreasing functions g_k that are positive on (0, infinity), the regular n-gons are nondegenerate zeros".** Nondegeneracy needs differentiable functions; Theorem `thm:limits` and Lemma `lem:nondeg` assume C^1. For g_1(tau) = 1 + max(0, tau-1) the map E_1 is not differentiable at the regular n-gons with |x_j| = 1. Replace "nondecreasing functions g_k" by "nondecreasing C^1 functions g_k".
2. **Remark `rem:three`, "Thus all critical points are nondegenerate of index +1".** For critical points "index" usually means the Morse index, and index 1 would be a saddle; the Morse indices here are 0 and 2. Suggested: "Thus all critical points are nondegenerate extrema, so that the gradient field of Phi|_{S^2} has index +1 at each of them, and by the theorem of Poincare and Hopf ...".
3. **Proof of (ii), "because its coordinates have different moduli".** The two points of a conjugate pair have the same modulus. Suggested: "because its coordinates do not all have the same modulus".
