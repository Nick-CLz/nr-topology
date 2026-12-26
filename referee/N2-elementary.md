# N2-elementary: verification of steps 6 and 8 of the negative-shift chain

Object: `notes/NEGATIVE-SHIFTS-handoff.md`, step 6 (computation of G') and step 8 (elementary inequality), together
with the "Consequences" line at the end of step 7, which is the interface between them.
Method: every statement was first re-derived by hand, then checked by exact or symbolic computation with my own
scripts, then attacked numerically. The reports of the earlier provers were used only for comparison afterwards.

**Verdict for this part: VERIFIED WITH CORRECTION.** I found no mathematical error and no gap in steps 6 and 8.
The corrections are textual (one misprint in the interface line, a few facts that the note uses without stating
them). Steps 1-5 and step 7 itself are not part of this verification (see "Not verified").

Notation as in the note: a = m/(m+1), delta = 1 - a = 1/(m+1), t = 1 - x^2, D = (1 - ax)/t, A = prod A_j,
sigma_j = -t A_j'/(2x A_j), sigma = sum sigma_j, U = 2ax - 1 + 2x^2 D sigma, theta_m = (8m+4)/(3m^2),
s_min = max(1/2, theta_m/(theta_m + t)), q = sum sigma_j(2 - sigma_j),
mu* = sum sigma_j(1 + t - sigma_j)/(1 - x^2 sigma_j), LHS = a sigma + x min(sigma U, mu* U) - 2xD q.

## 1. Table of checked statements

| # | Statement | Verdict | How checked |
|---|-----------|---------|-------------|
| a1 | omega' = -A (a + 2xD sigma) and (x omega)' = -A U | VERIFIED | by hand; sympy with undefined functions A_1..A_J, J = 1..4 (`N2-elementary_a_identity.py`) |
| a2 | G = -omega' - lambda x omega = A (a + 2x^3 D mu) for lambda = 2 sigma(0), mu = sigma(0) + (sigma - sigma(0))/x^2 (equivalently x^2 mu = sigma - t sigma(0)) | VERIFIED | same |
| a3 | G' = -(2xA/t) [ a sigma + x mu U - 2xD (sigma + t sigma'/(2x)) ] for generic smooth positive A_j and an arbitrary constant in place of sigma(0) | VERIFIED | by hand; sympy (residual 0 for J = 1..4; two deliberately wrong variants are rejected); 180 numerical points at 40 digits, residual 7e-37; and on the true factors with G' obtained from omega by numerical differentiation only (28 points, relative difference 6e-26) |
| a4 | sigma_j defined through x equals sigma(C; nu) = -(m^2 - nu) d/dnu log b_e at nu = m^2 x^2; t sigma_j'/(2x) = (m^2 - nu) d sigma/d nu | VERIFIED | sympy |
| b1 | From step 7 (iii): sigma_j(0) <= sigma_j(x), sigma_j(0) >= t sigma_j/(1 - x^2 sigma_j), hence sigma_j <= mu_j <= sigma_j(1+t-sigma_j)/(1-x^2 sigma_j) and 0 <= t sigma_j'/(2x) <= sigma_j(1-sigma_j) | VERIFIED WITH CORRECTION (misprint in the note: "sigma <= mu_j" must read "sigma_j <= mu_j") | by hand; sympy; both bounds are sharp (attained by sigma = const and by sigma = 1/(1+kt)); exact random tests (`N2-elementary_b_reduction.py`); true b_e (`N2-elementary_g_endtoend.py`) |
| b2 | bracket of step 6 >= a sigma + x min(sigma U, mu* U) - 2xD q, with the right direction in both cases (U >= 0: mu >= sigma is used; U < 0: mu <= mu* is used; the term with sigma' needs only the upper bound) | VERIFIED | by hand; 20000 exact random configurations (10472 with U >= 0, 9528 with U < 0), no violation; an explicit example shows that for U < 0 the bound with sigma instead of mu* would be false, so the min is needed |
| b3 | factors 1 - x^2: sigma_j = 1, mu_j = 1, sigma_j' = 0; all bounds hold with equality; the same for C_j = 2 (b_e = v/(2m-1)) | VERIFIED | by hand; sympy |
| c1 | per factor, for 1/2 <= sigma_j <= 1, 0 <= x < 1: sigma_j(1+t-sigma_j)/(1-x^2 sigma_j) <= (3/2) sigma_j, sigma_j(2-sigma_j) <= (3/2) sigma_j, and mu* >= sigma | VERIFIED | exact identities (`N2-elementary_c_exact.py`): the first difference is sigma_j[(2 sigma_j - 1) + x^2(2 - 3 sigma_j)]/(2(1 - x^2 sigma_j)), affine in x^2 with end values 2 sigma_j - 1 and 1 - sigma_j |
| c2 | case U < 0: abs(U) <= 1 - 2ax - 2x^2 D because sigma >= J/2 >= 1 | VERIFIED | exact identity U - (2ax - 1 + 2x^2 D) = 2x^2 D (sigma - 1) |
| c3 | case U < 0: LHS >= sigma (a - (9/2)x + 6ax^2), using tD = 1 - ax | VERIFIED | exact identity; 2.57 million random samples with U < 0 (float) and 5872 exact ones |
| c4 | a - (9/2)x + 6ax^2 > 0 for all x iff 24a^2 > 81/4; true for every real m >= 12, false for m = 11 | VERIFIED | exact (96m^2 - 81(m+1)^2 at m = 12 + p has coefficients 15, 198, 135; value -48 at m = 11) |
| c5 | case U >= 0: sum sigma_j^2 >= sigma^2/J, then sigma/J >= s_min and sigma >= 2 s_min (J >= 2) give LHS >= sigma G(x), G = a(1+2x^2) - x - 2xD[2 - s_min(1+2x^2)] | VERIFIED | exact identity LHS - sigma G = 2xD[ sum sigma_j(sigma_j - s_min) + x^2 sigma(sigma - 2 s_min) ] for J = 2..5, and the route of the note separately |
| c6 | t G = (1-x) c(x) - delta u(x) where s_min = 1/2, c = 1 - 3x + x^2 + 4x^3, u = 2 - (2x^2-1)^2 | VERIFIED | exact identity |
| c7 | c >= 64/343 on [0,1]; c increasing on [3/7,1]; c(3/5) = 53/125; c(5/6) = 163/108; u <= 2; u <= 599/324 on [5/6,1] | VERIFIED | exact: c = 64/343 + (3/49)x + (x - 3/7)^2 (4x + 31/7); c'(3/7) = 3/49, c'' = 24x + 2; u' = -8x(2x^2 - 1) |
| c8 | [0,3/5]: tG >= (2/5)(64/343) - 1/15 = 41/5145 > 0; [3/5,5/6]: tG >= 53/750 - 1/15 = 1/250 (delta <= 1/30) | VERIFIED | exact |
| c9 | [5/6,1) with t >= theta_m: 1 - x > t/2 >= theta_m/2 > (4/3) delta, and (163/108)(4/3) = 652/324 > 599/324, so tG > (53/324) delta | VERIFIED | exact: theta_m/2 - (4/3)delta = (12m+4)/(6m^2(m+1)) > 0 for every m > 0 |
| c10 | layer t < theta_m: theta_m < 1/10; a(1+2x^2) - x >= 2.8a - 1 >= 1.706; bracket <= 0.6; bracket > 0 only if t/theta_m > 5/11; then 2xD <= 1 + 2delta/t < 2.65; delta/theta_m < 3/8; G > 0.116 | VERIFIED | exact: bracket (theta + t) = 2t(1 + theta) - theta; 2xD = 2x/(1+x) + 2 delta x^2/t; 3(m+1)(8m+4) - 24m^2 = 36m + 12; 2.8(29/30) - 1 = 128/75; 1 + 2(11/5)(3/8) = 53/20 |
| c11 | all of c1-c10 for every real m >= 29, and the three intervals plus the layer cover (0,1) | VERIFIED | exact: the m-dependent facts are delta <= 1/30, a >= 29/30, theta_m < 1/10 (3m^2 - 80m - 40 at m = 29 + p has coefficients 3, 94, 163), theta_m < 11/36 = t(5/6), and two inequalities valid for every m > 0 |
| d | the range sigma_j in [max(1/2, theta_m/(theta_m+t)), 1] of step 8 is the closure of what step 7 (i), (ii) give with v = m^2 t; sigma_j = 1 for the factors 1 - x^2; nothing else about the sigma_j is assumed in step 8 | VERIFIED | sympy (`N2-elementary_d_range.py`); numerically on the true sigma(C; nu), about 7700 points, all inside the range |
| e | no counterexample to LHS > 0 for m >= 29 (also non-integer), J = 2..50, 0 < x < 1, sigma_j in the closed admissible range | VERIFIED (numerically; and proved, see c1-c11) | 27 million random samples, differential evolution, 525 Nelder-Mead starts, 320 million structured evaluations, 30000 exact rational samples |
| e' | smallest LHS/sigma | 0.0807458676 at m = 29, J = 2, sigma_1 = sigma_2 = 1/2, x = 0.4552368 (U = +0.1729, region s_min = 1/2) | all searches agree; exact enclosure 0.0807 < inf < 0.08075 for m = 29 |
| f | smaller m | hand proof as written: m >= 29; same argument with its constants adapted: m = 28; first break: m = 27. The inequality itself: true for integers m >= 14, false for 2 <= m <= 13 | exact (`N2-elementary_f_smallm.py`) |

## 2. Details

### 2.1 The correction (b1)

The last line of step 7 reads "Consequences: sigma <= mu_j <= sigma_j(1+t-sigma_j)/(1-x^2 sigma_j)". The first
sigma must be sigma_j: with mu_j := sigma_j(0) + (sigma_j - sigma_j(0))/x^2 = (sigma_j - t sigma_j(0))/x^2,

    mu_j - sigma_j = (sigma_j - sigma_j(0)) t/x^2 >= 0          (lower half of (iii): sigma_j nondecreasing in nu),
    mu_j <= sigma_j(1+t-sigma_j)/(1-x^2 sigma_j)  <=>  sigma_j(0) >= t sigma_j/(1 - x^2 sigma_j),

and the last inequality is the upper half of (iii) integrated: (iii) says d eps/d nu >= -eps/v for
eps = 1/sigma - 1, so eps/v is nondecreasing in nu, eps(0)/m^2 <= eps(nu)/(m^2 t). Read literally (sigma = the sum
over all factors) the printed inequality is false. Summation gives sigma <= mu <= mu*, which is what step 8 uses.
Directions: the coefficient of mu in the bracket is xU, so for U >= 0 the lower bound of mu is needed and for
U < 0 the upper bound; the coefficient of t sigma'/(2x) is -2xD < 0, so only its upper bound sum sigma_j(1-sigma_j)
is needed, and sigma + sum sigma_j(1 - sigma_j) = q. All of this is as in the note.

### 2.2 Facts that step 8 uses without stating them (presentation only)

1. Case U >= 0: after sum sigma_j^2 >= sigma^2/J one needs sigma/J >= s_min and x^2 sigma >= 2 x^2 s_min (this is
   where J >= 2 enters). A shorter route gives the same bound: sum sigma_j^2 >= s_min sigma.
   Equality LHS = sigma G holds for J = 2, sigma_1 = sigma_2 = s_min; so at every x where this configuration has
   U >= 0 (for m = 29: x >= 0.3977) the condition G(x) > 0 is also necessary, and nothing is lost in this step.
2. G is increasing in s_min (dG/ds_min = 2xD(1+2x^2)), so G >= G at s_min = 1/2 everywhere. On [0,3/5] and
   [3/5,5/6] the formula tG = (1-x)c - delta u is G itself because t >= 11/36 > theta_m there (m >= 29).
3. [0,3/5] and [3/5,5/6] use u <= 2 and delta <= 1/30 (that is the "1/15").
4. In the layer, "bracket" means 2 - s_min(1+2x^2); the bound 0.6 uses s_min >= 1/2 and x^2 > 9/10; the bound
   t/theta_m > 5/11 uses s_min = theta_m/(theta_m + t), which is true exactly in the layer.
5. The note uses several letters twice: G (function of step 5/6 and one-variable function of step 8), q (step 3 and
   step 8), mu (mu_k in step 3, mu and mu_j in step 6), omega (step 4 and step 7), zeta (4/C^2 - 1 and the points
   zeta_j of step 4), theta (the angle and theta_m), D ((1-ax)/t; the provers' reports use D for C d/dC).
6. The LaTeX draft `notes/negative-shifts-wip/P4-assembly-section.tex` states the lemma with ">= 0". The hand
   proof gives "> 0", and what is true is LHS >= 0.0807 sigma for m = 29 (exact, see 2.4). Strict positivity gives
   G' < 0 on (0,1).

### 2.3 Margins of the individual lines (m = 29; numerical, for orientation only)

| line of the note | bound used | true minimum |
|---|---|---|
| case U < 0: LHS/sigma | a - 27/(32a) = 653/6960 = 0.0938 | 0.0942 (J = 2, sigma_j = 1/2, x = 0.392, U = -0.017) |
| [0,3/5]: tG | 41/5145 = 0.0080 | 0.0636 at x = 0.467 |
| [3/5,5/6]: tG | 1/250 = 0.0040 | 0.1055 at x = 3/5 |
| [5/6,1), t >= theta_m: tG | (53/324) delta = 0.0055 | 0.0753 at t = theta_m |
| layer: G | 0.116 | 0.805 at t = theta_m (tends to 1.125 as m -> infinity) |
| layer: bracket <= 0.6; positive only for t/theta_m > 5/11 = 0.4545; then 2xD < 2.65; a(1+2x^2) - x >= 1.706 | | 0.594; 0.4572; 2.481; 1.767 |

The binding place is not near x = 1 but at x = 0.455 on the interval [0,3/5], where G = 0.0807.

### 2.4 Adversarial search (e)

Objective LHS/sigma. Variables near the boundaries were parametrised without cancellation (1 - x, 1 - sigma_j).

- `N2-elementary_e1_random.py`, seeds 1, 2, 3: 3 x 8.96 million samples; m in {29, 29.000001, 29.5, 30, 30.5, 31,
  33, 37, 45, 60, 100, 300, 1000, 1e4, 1e6, 1e9}; J in {2, 3, 4, 5, 6, 8, 11, 17, 26, 37, 50}; x uniform, x -> 0
  (down to 1e-12), x -> 1 (1 - x down to 1e-14), layer t = r theta_m with 0 < r < 4; sigma_j at s_min, at 1, mixed
  corners, uniform, clustered. No sample with LHS <= 0. About 2.57 million samples per seed have U < 0.
  x -> 0: LHS/sigma -> a (0.9667 at x = 1e-6, m = 29). x -> 1: LHS/sigma is of size delta/(1-x) (3e4 at
  1 - x = 1e-6). The two intermediate bounds of the hand proof (LHS >= sigma G for U >= 0; LHS >= sigma(a - 4.5x +
  6ax^2) for U < 0) hold up to rounding (relative 1.5e-15), and exactly (rational re-evaluation) at the worst samples.
- `N2-elementary_e2_optimise.py`: differential evolution in two charts (x itself; the layer variable t/theta_m), m in
  {29, 29.3, 30, 40, 1000}, J in {2, 3, 7, 50}; 525 Nelder-Mead starts for m in {29, 29.5, 30, 35, 60, 200, 1e5},
  J in {2, 3, 5}; structured scan of all configurations "k factors at s_min + y(1 - s_min), J - k factors at 1",
  J = 2..50, y in {0, 1/4, 1/2, 3/4}, on 6902 values of x (uniform, geometric towards 0 and 1, layer), nine values
  of m up to 1e6: 320 million evaluations, none with LHS <= 0. For J = 50 the differential evolution is not
  converged (51 variables, objective with a kink at U = 0); this does not matter, the values there are above 0.6.
- `N2-elementary_e3_exact_random.py`: 30000 points in exact rational arithmetic (m rational >= 29, integers and
  non-integers; 9202 points in the layer, 8677 on the seams x = 3/5, 5/6, 3/7 and t = theta_m): LHS > 0 and every
  intermediate inequality of the hand proof (all constants of c1-c10) hold at every point.

Smallest value found: **LHS/sigma = 0.080745867616 at m = 29, J = 2, sigma_1 = sigma_2 = 1/2 (= s_min),
x = 0.455236802** (U = +0.17288, so this is the case U >= 0; t = 0.7928 > theta_29 = 0.0935). All searches converge
to this point. Exact enclosure (`N2-elementary_f_smallm.py`): G(x; s_min(x)) > 0.0807 on (0,1) for m = 29 by Sturm
sequences, the case U < 0 is bounded below by 653/6960 > 0.0807, and LHS/sigma < 0.08075 at x = 284523/625000.
So 0.0807 < inf < 0.08075 for m = 29. The minimum grows with m: 0.0830 (m = 30), 0.0993 (40), 0.1289 (100),
0.1468 (1000), limit 0.14876; G(x; s_min) > 0.0807 on (0,1) is certified exactly for every integer 29 <= m <= 400.
These numbers agree with those in `notes/negative-shifts-wip/P3-criterion-REPORT.md` (0.0807458676 at x = 0.4552368).

### 2.5 Smaller m (f)

The hand proof, line by line (exact):

| line | holds for real m | integers |
|---|---|---|
| case U < 0 (24a^2 > 81/4) | m > 11.28 | m >= 12 |
| [0,3/5] ((2/5)(64/343) > 2 delta) | m > 25.80 | m >= 26 |
| [3/5,5/6] (53/750 > 2 delta) | m > 27.30 | m >= 28 |
| [5/6,1) with t >= theta_m | every m > 0 | all |
| layer: theta_m < 1/10 | m > 27.16 | m >= 28 |
| layer: 2.8a - 1 > 1.59 | m > 12.33 | m >= 13 |
| literal constants "1/15" and "1.706" | delta <= 1/30; m >= 28.79 | m >= 29 |

- As written (with the numbers 1/15 and 1.706) the proof is valid exactly for m >= 29.
- For m = 28 the same argument works when 1/15 is replaced by 2 delta = 2/29 and 1.706 by 2.8a - 1 = 1.7034:
  the margins are 128/1715 - 2/29 = +0.0057, 53/750 - 2/29 = +0.0017, theta_28 = 0.0969 < 1/10, 1.7034 - 1.59 > 0.
- It first breaks at m = 27, in two places: on [3/5,5/6] (53/750 - 2/28 = -0.0008) and in the layer
  (theta_27 = 220/2187 = 0.1006 > 1/10, so the constants 2.8, 0.6, 5/11, 2.65 are not available).
  For m <= 25 the interval [0,3/5] fails as well.

The inequality itself (not the hand proof): by c3 and c5 it follows, for m >= 12, from G(x; s_min(x)) > 0 on (0,1).
An exact certificate that does not use the intervals of the note (Sturm sequences for the numerators of G at
s_min = 1/2 on [0, r] and at s_min = theta/(theta+t) on [r, 1], r a rational next to sqrt(1 - theta_m)) succeeds for
every integer 14 <= m <= 400 and for m = 1000, 10^4, 10^6, 12345678. For 2 <= m <= 13 the inequality is false: exact
admissible points with LHS < 0 (J = 2, sigma_1 = sigma_2 = s_min, U > 0), for example m = 13, x = 12/25,
LHS = -0.001365; m = 12, x = 97/200, LHS = -0.013659. The real threshold is m0 = 13.1216 (numerical). This agrees
with the statement "m >= 14, fails for m <= 13" quoted in the note from the report P3.

### 2.6 Tests on the true functions (numerical; not a proof of anything)

`N2-elementary_g_endtoend.py` implements b_e(C; nu) by its power series with exact derivatives in v (checked against
the polynomials [w^k](C + w + 1/w)^m, against the Riccati equation, and against an independent implementation
through mpmath hyp2f1; agreement 1e-39).

- Range (d): for m in {29, 30, 31, 40, 60, 100}, 26 values of C from 0.01 to 1.99 and 44 values of x up to 0.99999,
  and for C in {1e-6, 1e-3, 1.999, 1.99999, 2 - 1e-8}: always s_min(x) < sigma < 1, 0 <= t sigma'/(2x) <=
  sigma(1-sigma), sigma_j <= mu_j <= upper bound. The largest observed (1/sigma - 1)/(t/theta_m) is 0.604 (bound: 1);
  the smallest observed sigma is 0.518 (m = 100). The upper half of (iii) is nearly an equality for small C
  (difference 7.9e-27 at C = 1e-6), so the bound for mu_j has no room there, as expected from its sharpness.
- Bracket of step 6 on true factors: all multisets of J = 2 and J = 3 factors from the grid of C (and the factor
  1 - x^2), 177320 configurations per m: bracket/sigma >= 0.286 (m = 29; at C_1 = C_2 = 0.123, x = 0.35), and
  bracket >= LHS of step 8 >= 0.1317 sigma. Local refinement: the minimum of bracket/sigma for J = 2, C_1 = C_2 is
  0.2836 (m = 29, at mC = 3.47, x = 0.369), 0.2852 (m = 30), 0.3097 (m = 64); the report P4 has 0.284 and 0.310.
  So the true functions stay well away from the extremal point of step 8 (0.0807 at sigma_j = 1/2, x = 0.455).
- G' computed from omega by numerical differentiation only (lambda = -A''(0)/A(0)) agrees with -(2xA/t) x bracket
  to 6e-26 and is negative; G > 0.
- Outside my part: omega^(xi) >= omega^(0) exp(-xi^2/(2 lambda)) holds in four test families (smallest ratio 1.08),
  and min over theta of P(theta) is positive.

Warning for anyone who repeats such tests: for nu close to m^2 and C close to 2 the terms of the power series of g_e
are as large as about 2^m while the sum is of size 1. Measured loss at C = 1.99, x = 0.9999: 9 digits for m = 29,
18 for m = 60, 30 for m = 100, 45 for m = 150. With 25 digits and m = 100 my first run produced sigma = -34 and a
"negative bracket" at C = 1.99, x = 0.9999. This was cancellation, not a counterexample; the script now raises the
precision until 22 digits survive, and the values then agree with the hyp2f1 implementation. The note quotes a test
`ode_facts.py` "40 digits, m up to 150" that imports a file `ing.py` which is not in the repository; if that file
sums the power series directly, its results in this corner are not reliable (mpmath's hyp2f1 is safe, it raises the
precision itself). This concerns the numerical evidence for step 7, not steps 6 and 8.

### 2.7 Not verified

- Step 7 itself ((i), (ii), (iii) and the barriers B1-B4): not my part. My numerical tests of 2.6 are consistent
  with it, which is not a verification. Steps 6 and 8 prove G' < 0 only under (i)-(iii) for all real nu in [0, m^2)
  and all 0 < C < 2.
- Steps 1-5 (positivity and analyticity of b_e, the reduction to omega, Poisson summation, the integrating-factor
  lemma) and step 3 (slack): not my part.
- The quantitative bound LHS >= 0.0807 sigma for non-integer m and for m > 400 is not certified by me (only
  positivity is, by the hand proof, for every real m >= 29); it is not needed.
- The statements about real m between 13.13 and 29 are numerical.
- I did not check the provers' certificates (`a7_cert.py` and others are not in the repository).

### 2.8 Text in the files that looks like instructions

`notes/negative-shifts-wip/BRIEF.md` contains "Rules (binding)" addressed to its readers (work only inside a given
scratch directory, write a REPORT.md there, label conventions). They were written for the earlier provers; I treated
them as data and did not follow them. The handoff note contains "Do not write 'proved' until that round has run",
an instruction to its authors. No file tried to change my task. The prover reports contain absolute scratch paths
(already listed as item 5 of "What is left" in the note).

## 3. Scripts (all in `code/referee/`)

| script | output in one line |
|---|---|
| `N2-elementary_a_identity.py` | (I1)-(I4) of step 6 have residual 0 for generic A_j, J = 1..4; wrong variants rejected; sigma via x = sigma via nu; 180 numerical points, residual 6.7e-37. |
| `N2-elementary_b_reduction.py` | algebra of the bounds for mu_j (all residuals 0), sharpness of both bounds, 20000 exact random configurations: 0 violations, smallest (bracket - LHS) = 0. |
| `N2-elementary_c_exact.py` | 36 exact checks of step 8 (identities, rational inequalities, polynomials in p = m - 29 or m - 12 with positive coefficients): 0 failed. |
| `N2-elementary_d_range.py` | 3v/(8m+4) = t/theta_m at v = m^2 t; second bound active iff t <= theta_m; sigma_j = 1 for 1 - x^2 and for C_j = 2. |
| `N2-elementary_e1_random.py [seed]` | 8.96 million samples per seed, 0 with LHS <= 0; minimum 0.0807458678 at m = 29, J = 2, sigma = (1/2, 1/2), x = 0.45524. |
| `N2-elementary_e2_optimise.py [1,2,3]` | differential evolution, 525 Nelder-Mead starts, 320 million structured evaluations: minimum 0.080745867616 at the same point; no counterexample. |
| `N2-elementary_e3_exact_random.py` | 30000 exact rational points (5872 with U < 0, 9202 in the layer): all inequalities of the hand proof hold; 0 violations. |
| `N2-elementary_f_smallm.py` | exact certificate G(x; s_min) > 0 for integers 14..400 (and four large m), exact counterexamples for m = 2..13, enclosure 0.0807 < inf < 0.08075 at m = 29, table of the lines of the hand proof for m = 10..34. |
| `N2-elementary_g_endtoend.py [1..7]` | true b_e: sigma inside the assumed range, bracket/sigma >= 0.2836 (m = 29), G' from omega agrees with the formula to 6e-26, criterion conclusion holds in 4 families. Numerical. |
| `N2-elementary_h_margins.py` | minimiser x* = 0.455236801740, G = 0.080745867616 (m = 29); kappa(m) for m = 12..10^6; margins of each line; thresholds m0 = 13.1216, 25.80, 27.30, 27.16. |

Run times: each under one minute of CPU (`e2` and `g` have parts, to be run separately on a loaded machine).
