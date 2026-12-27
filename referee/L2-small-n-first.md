# L2-small-n-first: proof of Theorem `thm:limits`(i), from the beginning up to case (d) for n = 4

Object: `paper/draft-limits.tex` (whole file read), with the introduction and Section 8 of `paper/main.tex`.
Scripts: `code/referee/L2-small-n-first_1` to `_6` (fixed seeds, one core, each below one minute).

**Verdict: correct.** I re-derived every step and found no error and no gap. All end points, strict inequalities and congruences are right as printed. Section 4 lists four half-sentences that could be added; the proof is complete without them. Case (e) was not part of my task and I did not check its text, but the exhaustive test in Section 3 covers its parameter region too.

Angles are in radians for n = 3 and in degrees for n = 4, as in the text.

## 1. Line-by-line check

**Reduction to nonzero coordinates.** Zero coordinates contribute 0^k g_k(0) = 0 because k >= 1. For q = 1 the equation k = 1 fails, since g_1 > 0 on (0,oo). For 2 <= q < n the equations k = 1..q-1 are among the given ones and involve only g_1..g_{q-1}, so the statement for q applies. This is an induction in the order n = 2, 3, 4 and not circular. The q-th powers of a regular q-gon are equal and its moduli are equal, so E_q(x) = q x_1^q g_q(|x_1|^2) is not 0, and q <= n-1 makes E_q one of the equations. Correct.

**Weights.** r -> r^k g_k(r^2) is strictly increasing on (0,oo): for r < s we have r^k g_k(r^2) <= r^k g_k(s^2) < s^k g_k(s^2), as g_k(s^2) > 0. This gives the order, positivity, and "w_i(k) = w_j(k) only if |x_i| = |x_j|". It is the only place where the monotonicity of the g_k enters (their positivity is also used in the reduction); after it only the order and positivity of the weights are used, separately for each k.

**n = 2.** w_1 z_1 = -w_2 z_2 gives equal weights and z_2 = -z_1. Correct.

**n = 3.**
- Degenerate triangle: all z_j are +-z_1, so the z_j^2 are equal and the sum for k = 2 is z_1^2 times a positive number. Excluded.
- Larger side, larger opposite angle: A_1 <= A_2 <= A_3.
- Sides laid head to tail in the order 1, 2, 3: the vertex between sides 1 and 2 is opposite to side 3, so the turning angle there is pi - A_3, and cyclically. For the other orientation pass to conj(x), which is also a zero because the g_k are real.
- Squaring gives z_2^2 = z_1^2 e^{-2iA_3}, z_3^2 = z_2^2 e^{-2iA_1}, z_1^2 = z_3^2 e^{-2iA_2}. The arcs are positive with sum 2 pi, so the points are distinct and the arc 2A_j is the one between the two other points.
- An arc longer than pi puts all points in an open half-plane. An arc equal to pi leaves the third point strictly on one side of the diameter. Both contradict positive weights, so all arcs are < pi (strict).
- The positive solution is unique up to a factor, and det(z_2^2, z_3^2) = -sin 2A_1 etc., all of the same sign. So w_j(2) is proportional to sin 2A_j.
- pi - 2A_j > 0 with sum pi; sides proportional to w_j(2); hence pi - 2A_1 <= pi - 2A_2 <= pi - 2A_3. Together with the first order all A_j are equal, so the w_j(1), and then the |x_j|, are equal. Correct.

**n = 4, "square implies regular 4-gon".** For k = 1 with vertices u, iu, -u, -iu the equation is (w_a - w_c) + i(w_b - w_d) = 0, so opposite moduli agree. For k = 2 it is w_a + w_c = w_b + w_d, and since w_a = w_c, w_b = w_d also for k = 2, all moduli agree. Correct (checked for all 24 labellings).

**Normal form.** z_3/z_4 = e^{2i alpha} with 2 alpha in (-180, 180]; if alpha < 0 pass to conj(x) first; so alpha in [0, 90]. Then rotate. z_1/z_2 = e^{2i delta} with delta in (-90, 90], and e^{i Delta} = -z_2 e^{i delta}. So every quadruple has this form, including coincident and antipodal points. Conjugation keeps the weights and changes (alpha, delta, Delta) to (-alpha, -delta, -Delta); for delta = 90 one reads -90 as 90 and adds 180 to Delta. Nothing is lost.

**Signs.** sum_j w_j z_j^k = P_k + (-1)^k e^{ik Delta} R_k, so P_k = (-1)^{k-1} e^{ik Delta} R_k. Correct.

**Lengths.** |P_k|^2 = (w_4-w_3)^2 + 4 w_3 w_4 cos^2(k alpha) >= 4 w_3^2 cos^2(k alpha). With c = |cos k delta|: 2 w_2 c - [(w_2-w_1) + 2 w_1 c] = (w_2-w_1)(2c-1) and w_2 - [(w_2-w_1) + 2 w_1 c] = w_1(1-2c). So the two cases c >= 1/2 and c < 1/2 are as stated, and the strict sign in the second one uses w_1 > 0. The strict inequality "< 1/2" matters in (d) for alpha' = 30, where |cos 2 alpha| = 1/2 exactly; it is available. The observation is even sharp: ordered weights with |P_k| = |R_k| exist if and only if the claim holds.

**Directions.** Since cos psi != 0, c is unique and |psi - c| < 90. 2w' cos psi = 2w' cos(psi - c) e^{-ic} is a positive multiple of e^{-ic}, and (w-w') >= 0. Two directions less than 90 apart cannot cancel. sigma != psi for psi != c because the coefficient of e^{-ic} is positive (equivalently Im(X e^{i psi}) = w' sin 2 psi != 0 for the number X). "Between" includes the end points, as the text uses it.

**(a) alpha = 90.** |w_2 z_2^2 + w_1 z_1^2| <= w_1 + w_2 <= w_3 + w_4 forces z_1^2 = z_2^2 = 1 (both weights are positive), and the real part for k = 1 forces z_1 = -z_2. Correct.

**(b) alpha = |delta| = 45.** w_3^2 + w_4^2 = w_1^2 + w_2^2 with w_1 <= w_3, w_2 <= w_4 gives w_1 = w_3, w_2 = w_4, so all are equal; P_1 = R_1 = sqrt(2) w. Both signs of delta give a square. Correct.

**(c) alpha <= 45, not alpha = |delta| = 45.**
- cos alpha >= 1/sqrt 2 > 1/2, so the first alternative holds; cos delta >= 0 on (-90, 90]; hence |delta| <= alpha, and |delta| < 45 because equality is excluded.
- k = 1: -sigma = Delta - tau mod 360. k = 2: |2 delta| < 90, so R_2 != 0. For alpha = 45 the second observation does not apply (cos 2 alpha = 0), but P_2 = -i(w_4-w_3) != 0 has the argument -90 = -2 alpha, as claimed.
- P_2 = -e^{2i Delta} R_2 gives 2 Delta = tau' - sigma' + 180 mod 360; inserting Delta gives the printed congruence mod 360.
- 2 sigma and sigma' are in [0, 2 alpha]; 2 tau and tau' are between 0 and 2 delta. The sum has modulus <= 2 alpha + 2|delta| < 180. Contradiction. Correct, also for alpha = 0.

**(d) 45 < alpha < 90, |delta| <= 45.**
- cos 2 alpha = -cos 2 alpha', cos 3 alpha = -sin 3 alpha'.
- alpha' <= 30: cos 2 alpha' >= 1/2, cos 2 delta >= 0, so |delta| <= alpha' <= 30. alpha' in (30, 45): 3 alpha' in (90, 135), so sin 3 alpha' > 1/sqrt 2 strictly; on [0, 135] the condition |cos| > 1/sqrt 2 means < 45. So |delta| < 15 there.
- k = 1: psi = alpha, c = 0, sigma in [0, alpha). k = 2: psi = 2 alpha in (90, 180), c = 180, so the argument is -180 + 2 rho with 2 rho in [0, 2 alpha'); and psi = 2 delta, |2 delta| <= 60, c = 0. From P_2 = -e^{2i Delta} R_2: 2 Delta = 2 rho + 2 tau' mod 360, so Delta = rho + tau' mod 180.
- (tau - tau') - (sigma + rho) > -30 - (alpha + alpha') = -120 (strict because of the half-open intervals), and <= 30. The only multiple of 180 there is 0.
- With Delta = tau - sigma = rho + tau' we get tau' <= Delta <= tau, so Delta is between 0 and delta. Hence |3 Delta| <= 90 and |3(Delta - delta)| <= 90, and both terms of Re e^{3i Delta} R_3 are >= 0.
- Re P_3 = (w_3+w_4) cos 3 alpha = -(w_3+w_4) sin 3 alpha' < 0, since 3 alpha' is in (0, 135). For k = 3 the sign in P_3 = e^{3i Delta} R_3 is +. Contradiction. Correct. (Re e^{3i Delta} R_3 = 0 does occur for data that satisfy the equations k = 1, 2: alpha = 60, delta = 30, Delta = 0 with the weights (1, 1, sqrt 3, sqrt 3) for k = 1 and (1, 1, 1, 1) for k = 2. So the strict sign of Re P_3 is needed; it is there.)

**Case distinction.** alpha <= 45 is (b) or (c), alpha = 90 is (a), 45 < alpha < 90 is (d) or (e). Complete.

## 2. Numerical tests

"Admissible for k": ordered positive weights solving the k-th equation exist. Script 4 samples from the complete cone of such weights (extreme rays), with alpha, delta, Delta drawn without using any claim of the text.

| script | tested | result |
|---|---|---|
| 1 | 24 identities (signs for k = 1, 2, 3; lengths; directions; (a)-(d); n = 3) with sympy | all exact; 2 of 2 wrong identities rejected |
| 2 | weights: 467,850 neighbouring pairs, 92,109 of them on flat pieces of g_k | 0 violations of strict monotonicity |
| 2 | reduction: 20,000 regular q-gons with n-q zeros | abs(E_q) = q R^q g_q(R^2) up to rounding, never 0 |
| 2 | n = 3: 49,883 random triangles (21,474 acute) | angles, arcs, sin 2A_j: errors <= 3e-13; order always reversed |
| 2 | normal form: 200,000 quadruples, 5,478 with delta = 90 | always found, error 1e-15 |
| 3 | lengths: 659,304 data with abs(P) = abs(R) | 0 violations; equivalence confirmed on 160,801 grid points |
| 3 | directions: 4,000,000 data | 0 violations |
| 4 | (c): 58,527 data for k = 1; 194,469 for k = 2 (20,174 with alpha = 45); 376,548 pairs | 0 violations of each claim |
| 4 | (d): 263,334 data admissible for k = 1 and k = 2; 179,098 and 8,465 for the two parts of abs(delta) <= 30 | 0 violations of each claim |
| 6 | actual systems, random nondecreasing g_k (also steep and of degree 40): about 3,900 / 21,800 / 22,200 zeros for n = 2 / 3 / 4 | all regular |
| 6 | the systems E_k(.;H), n = 3, 4, H = -1, -9/10, 0, 6: 3,398 zeros | all regular |

The tests are not vacuous. The samples reach the bounds (|delta|/alpha up to 0.995 in (c), |delta|/alpha' up to 0.997 and 3|delta| up to 44.2 in (d)), and the slightly stronger false claims |delta| <= 0.98 alpha and |delta| <= 0.98 alpha' are rejected. Controls behave as they must: positive decreasing g_k and the systems with H < -1 give non-regular zeros, and for n = 5 the directions of part (ii) admit ordered positive weights for all k = 1, ..., 4.

A first version of script 4 reported violations in (c) for alpha = 45, k = 2. They were an artefact of my sampler: z_3^2 + z_4^2 = 0 was evaluated as 4e-16, which created solutions with w_1/w_4, w_2/w_4 < 4e-9 and |P_2| < 6e-9. With the exact value 0 there are none.

## 3. Independent check of the final statement for n = 3 and n = 4 (script 5)

This does not use the case distinction of the text. By Abel summation the k-th equation has no ordered positive solution if the partial sums T_i = z_n^k + z_{n-1}^k + ... (i terms) satisfy Re(conj(u) T_i) >= 0 for all i and > 0 for i = n, for some direction u. For each cell of the parameter box I test, with rigorous bounds for the variation of T_i on the cell, whether one u works for the whole cell; other cells are subdivided.

- n = 3: only the 8 cells touching the two equilateral triangles remain at every level (cell width down to 0.0073).
- n = 4, all alpha in [0, 90], delta in [-90, 90], Delta mod 360: from level 2 on 38 cells remain at each level; at the end (cell width 0.0073) their centres are within 0.019 of the squares.
- Region of (c) with the equations k = 1, 2 only: only cells at the squares alpha = |delta| = 45 remain, as in the text.
- Region of (d) with k = 1, 2, 3: only 4 cells, at the same squares. The equations k = 1, 2 alone have many solutions in this region (263,334 were sampled in script 4), so the use of k = 3 in (d) is necessary.

Near the squares I computed the first-order conditions for admissibility by hand (they are listed in the script and agree with the numbers); in each case they force the perturbation to vanish, so the squares are isolated. In addition about 1.2 million random points at distances 1 to 1e-5 from the squares gave no solution.

The certificate was compared with the direct enumeration of the solution cone at 1,000,000 points: never in contradiction. So part (i) is confirmed for n = 3 and n = 4 as a whole, including the region of case (e). This is a numerical confirmation, not a second proof: rounding errors are not controlled, and the first-order argument does not say how large the neighbourhood of a square is in which it applies.

## 4. Optional additions (all statements concerned are true and verified)

1. After "$w_i(k)=w_j(k)$ only if $|x_i|=|x_j|$": add ", because $r\mapsto r^kg_k(r^2)$ is strictly increasing on $(0,\infty)$". This is the only place where the monotonicity of the $g_k$ is used.
2. The complex conjugations for n = 3 and n = 4 use that $\bar x$ is again a zero with the same weights. A half-sentence before "For $n=2$": "We may replace $x$ by $e^{i\vartheta}x$ or $\bar x$; these are also zeros of $\mathcal E$, because the $g_k$ are real, and they have the same weights."
3. In (c), "also if $\alpha=45^\circ$": the second observation does not apply there. Add "(then $P_2=-i(w_4-w_3)$)".
4. In (d), "and then $\Delta$ lies between $0$ and $\delta$": add the reason, "then $\tau'\le\Delta\le\tau$, so $\Delta$ lies between $0$ and $\delta$".
