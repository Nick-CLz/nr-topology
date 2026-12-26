# N5-falsify: end-to-end numerical attempt to falsify TARGET T and its intermediate statements

Object: `notes/NEGATIVE-SHIFTS-handoff.md` (chain of 8 steps for TARGET T: V(C_1,C_2,theta) > 0 for m = n-1 >= 29,
C_1 > C_2 > 0 and all theta). Result of this part: **no counterexample and no violated intermediate statement was found.**
One statement of the chain is wrong as printed, by a misprint (row f3); the other remarks concern the presentation.

Reading of the verdicts. This part is mainly numerical. "VERIFIED (numerical; not a proof)" means: the finite
computation described in the last column was carried out and gave no violation. It is evidence for the general
statement, it does not prove it. "VERIFIED (exact)" means an exact computation, "VERIFIED (by hand)" a complete
re-derivation by me, written out in the details. The hand derivations of steps 1, 2, 3, 5, 6, 7, 8 and of the
reduction in step 4 were not part of the assignment; I made them in order to know what exactly the numerical tests
have to test, and I report them because they turned out complete. They are the work of one reader in one pass and
do not replace the verifiers assigned to these steps. Two statements are taken from the paper, and I did not examine
their proofs there:
Remark rem:second (step 4, factors with zeta_j > 2) and Proposition prop:criterion (the reduction to TARGET T).
The first was tested as a statement (row c2); the second was not.

## Table of checked statements

| # | Statement | Verdict | How it was checked |
|---|-----------|---------|--------------------|
| 0 | The objects are implemented correctly: g_k = [w^k](C+w+1/w)^m; g_k(2) = binom(2m,m+k), beta_k(2) = (m^2-k^2)/(2m-1); the differential equation of step 1 holds for g_k; the power series of the even solution g_e | VERIFIED (exact) | `N5-falsify_selftest.py`: exact rational arithmetic; V from exact coefficients against V from the definition (60 digits, deviation 3e-60); g_e against mpmath's 2F1 (1.7e-60), against g_k/g_k(0) for m-k even (1.7e-152), against Gauss's value at C = 2 (5e-60) |
| a1 | TARGET T for m = 29, 30, 31, 44, 45, 60, 100: V > 0 | VERIFIED (numerical; not a proof) | 500 490 pairs in 9 families, exact integer coefficients, 16m+1 angles plus the zeros of F_n and the midpoints, local refinement, Nelder-Mead; no nonpositive value; smallest V/(cosh(m tau)-1) for C_2 < 2 is 0.74515 (m = 29) |
| a2 | The same for m = 14, 15, 16, 20, 21, 25, 28 | VERIFIED (numerical; not a proof) | 910 065 pairs; no nonpositive value; smallest V/(cosh(m tau)-1) for C_2 < 2 is 0.73880 (m = 14) |
| a3 | Limit tau -> 0: Q(C,theta) = m^2 + 2 sum c_k beta_k(C)^2 cos(k theta) > 0 (necessary for T at the zeros of F_n) | VERIFIED (numerical; not a proof) | 480 to 1480 values of C in [1e-4, 1e4] for every m from 2 to 120 and m = 150, 200, 300, 500, 1000; exact beta_k; min over C < 2 of Q/m^2 at the zeros is 0.74546 (m = 29), increases with m, tends to 3/4 |
| b0 | Step 1: with C = 2 cos(phi), g = sin(phi)^m psi the equation becomes psi'' = (m(m+1)/sin(phi)^2 - nu) psi; g_e, g_o > 0 on (0,2) for nu < m(m+1) | VERIFIED (by hand; the identity also by computer algebra) | `N5-falsify_h_step7_symbolic.py`, item C1; convexity of psi where psi > 0 (details below) |
| b1 | Step 2: V - F_n - M - S = 2 sum_{0<k<m, m-k odd} c_k (cosh L_k - cosh Lambda_k)(1 + cos k theta) | VERIFIED (by hand); numerically to 7e-120 | re-derived; `N5-falsify_b_MS.py` at three angles per pair |
| b2 | Step 2: 0 <= Lambda_k <= L_k | VERIFIED (by hand, from row b6); numerically | 23 509 pairs with C_2 < 2 (10 values of m); L_k - Lambda_k > 0 wherever it exceeds the resolution of the series; next to C = 2 the sign cannot be seen numerically and rests on row b6 |
| b3 | M(theta) >= 0 | VERIFIED (numerical; not a proof) | the same pairs; min_theta M/M(0) between 0.556/m^2 (m = 14) and 0.594/m^2 (m = 100); 0.575/m^2 for m = 29 |
| b4 | Step 3: S > 0 for m >= 7, with the explicit lower bound | VERIFIED (by hand, given rows b5, b6 and the monotonicity of beta_k, row b7); numerically | every line of step 3 re-derived, the two brackets reduce to m^2 - 7m + 1 > 0 and 2m^2 - 4m - 3 > 0; numerically min S/(cosh(m tau) - cosh Lambda_0) = 0.9812 (m = 29) and S/(explicit bound) >= 2.16 |
| b5 | Step 3(a) at nu = k^2, m-k odd: 0 < beta_k - b_e(.;k^2) < 1 on (0,2) | VERIFIED (by hand, see row b6); numerically | exact differences from the 512-bit series, C <= 1.99, 12 values of m; also the integrated form L_k - Lambda_k <= q |
| b6 | b_o - b_e = C (1 - C^2/4)^(m-1/2)/(g_e g_o) (Wronskian), and g_e(.;nu) >= 1 on [0,2) for nu < m^2; hence 0 < b_o - b_e < 1 at nu = k^2, m-k odd | VERIFIED (by hand); numerically | Abel's formula; first-zero argument from (R) (details below); `N5-falsify_g_wronskian.py`, 10 values of m: identity to 1e-119 at 56 to 400 points with C <= 1.9; g_e > 1 at all 1449 to 3312 points of a grid in (0,2] that includes C = 2 - 1e-9 |
| b7 | Step 3(b): beta_k is nondecreasing in C > 0; with beta_k(2) = mu_k this gives beta_k <= mu_k on (0,2] and beta_k >= mu_k on [2, infinity); beta_k <= m-k | VERIFIED (by hand); exact computation for m = 14, 28, 29, 30, 31, 44, 45, 60, 100 | g_k has nonnegative coefficients, so C beta_k' is the variance of the exponent under the weights gamma_{k,l} C^(m-2l-k); `N5-falsify_j_monotone.py`: exact on 251 values of C, and an exact Sturm count shows that g_k(C) = gamma C^e prod (C^2 + a_i) with a_i > 0 for every k |
| c | Step 4: M_J(theta; zeta) >= 0 for J = 2, 4, 6, entries below, at and above 2 | VERIFIED (numerical; not a proof) | 108 000 random tuples per m (9 kinds; J = 2, 4, 6 and 3, 5, 8), 12 values of m, deterministic scans, 50-digit recomputation; J = 10, 20, 50 with 60 digits |
| c2 | Step 4, the ingredient taken from the paper: for C > 2 the numbers beta_k(C)/(m^2-k^2), 0 <= k < m, are Fourier coefficients of a positive measure, that is, the Toeplitz matrix [beta_abs(i-j)(C)/(m^2-(i-j)^2)] of order m is positive semidefinite | VERIFIED (numerical; not a proof; exact for 6 values of C when m <= 30) | `N5-falsify_i_toeplitz.py`: m = 28, 29, 30, 45, 60, 100, 21 values of C from 2.00001 to 1e4: all pivots positive (400 to 1200 digits; the smallest is 2.5e-141 gamma_0 for m = 29); exact minors for C = 5/2, 3, 5, 10, 100, 1e4 |
| d1 | Step 5 for the actual functions omega: omega^(xi) > 0 on [0, 400] | VERIFIED (numerical; not a proof) | 6650 tuples per m (m = 14, 20, 29, 30, 31, 45, 100), xi = 0, 0.05, ..., 400, composite Gauss-Legendre (8 x 40 nodes, cross-checked) |
| d2 | Step 5: exp(xi^2/(2 lambda)) omega^(xi) is nondecreasing on [0, 400], lambda = 2 sigma(0) | VERIFIED (numerical; not a proof) | the same tuples: 1 + lambda omega^'(xi)/(xi omega^(xi)) >= 0.31 (J <= 8), 0.5557 for J = 2, m = 29 |
| d3 | Step 5, the lemma itself (G nonincreasing and G(1) >= 0 imply the lower bound) | VERIFIED (by hand) | integration by parts with omega(1) = 0 and the second mean value theorem; the hypothesis was tested on the tuples (G decreasing from node to node, G >= 0) |
| e1 | n = 3, 4, 5, 6 and H = -1, -0.9, -0.5, -0.1: no solution of E_1 = ... = E_{n-1} = 0 other than regular n-gons | VERIFIED (numerical; not a proof) | 10 400 Levenberg-Marquardt runs per H (8 kinds of starts, 2 seeds); every converged run is a polygon (defect <= 5.1e-12 in double precision); no candidate at all |
| e2 | H = -1.2: the configurations of Proposition prop:negative(i) are solutions and are not polygons; the code finds non-polygonal solutions | VERIFIED (50 and 100 digits) | residual and Fourier coefficients from the definition below 1e-50; 761 non-polygonal solutions found from 1088 random starts, each with residual below 1e-20 at 50 digits and polished again with 100 digits |
| f1 | Step 6: G' = -(2xA/t)[a sigma + x mu U - 2xD(sigma + t sigma'/(2x))] | VERIFIED (by hand); numerically | re-derived term by term; central differences, relative deviation at most 2.3e-9 |
| f2 | Step 7: (i) 1/2 < sigma < 1, (ii) eps < 3v/(8m+4), (iii) 0 <= d sigma/d nu <= sigma(1-sigma)/v, B1 to B4, Riccati equation (R) | VERIFIED (by hand, with computer algebra for the identities and the expansions at C -> 0); numerically | the first-zero arguments re-derived one by one (details below); `N5-falsify_h_step7_symbolic.py` (sympy, all identities pass); 824 points (C, nu) per m (m = 13, 14, 29, 30, 45; 524 for m = 100) with 60 digits, no violation |
| f3 | Step 7, consequences: sigma_j <= mu_j <= sigma_j(1+t-sigma_j)/(1-x^2 sigma_j), 0 <= t sigma_j'/(2x) <= sigma_j(1-sigma_j) | VERIFIED WITH CORRECTION (by hand, from (iii)); numerically | the handoff prints "sigma <= mu_j", which is a misprint for "sigma_j <= mu_j" (as printed it is false for J >= 2); the corrected statement is the one that step 8 uses; 24 values of zeta, 105 values of x, 60 digits |
| f4 | Step 8: a sigma + x min(sigma U, mu* U) - 2xDq > 0 for m >= 29 | VERIFIED (by hand); numerically for m = 29, 30, 45, 100 | hand proof checked line by line; grid: min of LHS/sigma is 0.0807 (m = 29, J = 2, sigma_1 = sigma_2 = 1/2, x = 0.455); for m = 13 the minimum is -0.0014, for m = 14 it is +0.0092, as stated in the handoff |

Not checked in this part: see "What I could not verify" below.

Text addressed to a reader in the files that I read: the handoff ends with a to-do list for its authors ("What is
left": write the section, scrub paths, "Commit, push", resume stopped workflows), and `notes/negative-shifts-wip/BRIEF.md`
contains working rules for the provers' team. Both are addressed to other people. I treated them as data and did
none of it. No file contained text that looks like an instruction addressed to the verifier.

## Details

### 0. Tools

All scripts are my own; the provers' scripts were not used. The kernel is evaluated from exact integers: for
C = p/q the numbers q^(m-k) g_k(p/q) are obtained from the three-term recurrence
(m+k+1) g_{k+1} + C k g_k - (m-k+1) g_{k-1} = 0 (which I derived from w P'(w)(C+w+1/w) = m(w-1/w)P(w), P = (C+w+1/w)^m, and
compared with the closed coefficients gamma_{k,l}: exact agreement). cosh L_k - 1 is formed from the exact integer
difference g_k(C_1) g_k(C_2)^(-1) - 1, so that tiny tau causes no cancellation. The even solution is summed as
g_e(C;nu) = sum_s T_s, T_s = z^s prod_{i<s}((m-2i)^2 - nu)/(2s)!, z = C^2/4, in fixed point integer arithmetic
(384 to 1024 bits, with an explicit truncation bound in every call), with the first two derivatives in nu.

### a. TARGET T (rows a1, a2, a3)

Families of pairs: random (C_2 in [1e-5, 20], tau in [1e-4, 6]); C of size 1/m; C of size 1/sqrt(m); around
C = 0.745; C_2 < 2 < C_1; tiny tau (1e-9 to 1e-3); large tau (6 to 40); near 2; above 2. Angles: 16m+1 points on
[0, pi], the zeros 2 pi j/n of F_n and the midpoints, then three nested local grids at the two lowest minima.
Records were recomputed with 60 digits from exact rational coefficients (relative agreement 3e-14 or better) and used
as starting points of a Nelder-Mead minimisation in (log C_2, log tau, theta). In all 15 runs the line
"pairs with a nonpositive double precision value" shows 0.

As tau -> 0 the kernel tends to F_n(theta), which vanishes at 2 pi j/n. So min V and min V/cosh(m tau) are small
for a trivial reason, and the informative quantity is R = V/(cosh(m tau) - 1). Classes: I: C_1 <= 2; II: C_2 < 2 < C_1;
III: C_2 >= 2 (the case already proved in the paper; kept as a control).

| m | pairs | min R, class I (sampled pairs) | min R, class II (after Nelder-Mead) | min R, class III (sampled pairs -> Nelder-Mead, ends at the cap C = 1e4) | smallest V = smallest V/cosh(m tau), classes I / II / III |
|---|---|---|---|---|---|
| 14 | 182466 | 0.740181 | 0.738800 | 0.1634 -> 0.1057 | 7.9e-17 / 3.8e-10 / 1.8e-17 |
| 15 | 136775 | 0.740792 | 0.739606 | 0.1599 -> 0.0978 | 9.0e-17 / 3.7e-10 / 2.2e-17 |
| 16 | 144135 | 0.741491 | 0.740453 | 0.1584 -> 0.0926 | 1.0e-16 / 5.5e-10 / 2.4e-17 |
| 20 | 105626 | 0.743317 | 0.742644 | 0.1554 -> 0.0742 | 1.6e-16 / 7.3e-10 / 4.4e-17 |
| 21 | 114808 | 0.743610 | 0.743014 | 0.1550 -> 0.0703 | 1.75e-16 / 8.2e-10 / 3.7e-17 |
| 25 | 115398 | 0.744724 | 0.744276 | 0.1555 -> 0.0592 | 2.5e-16 / 1.6e-9 / 5.5e-17 |
| 28 | 110857 | 0.745310 | 0.744974 | 0.1567 -> 0.0531 | 3.0e-16 / 1.3e-9 / 7.8e-17 |
| 29 | 93289 (two seeds) | 0.745482 | 0.745154 | 0.1572 -> 0.0511 | 3.2e-16 / 2.4e-9 / 9.1e-17 |
| 30 | 56867 | 0.745677 | 0.745344 | 0.1581 -> 0.0496 | 3.7e-16 / 1.4e-9 / 1.0e-16 |
| 31 | 78080 | 0.745783 | 0.745500 | 0.1581 -> 0.0479 | 3.7e-16 / 1.7e-9 / 8.2e-17 |
| 44 | 78012 | 0.747088 | 0.746932 | 0.1627 -> 0.0339 | 7.6e-16 / 3.4e-9 / 2.2e-16 |
| 45 | 90727 | 0.747146 | 0.747002 | 0.1631 -> 0.0331 | 7.7e-16 / 5.3e-9 / 2.1e-16 |
| 60 | 65437 | 0.747878 | 0.747795 | 0.1664 -> 0.0249 | 1.4e-15 / 5.6e-9 / 4.9e-16 |
| 100 | 38078 | 0.748830 | 0.748706 | 0.1693 -> 0.0150 | 4.4e-15 / 1.9e-8 / 1.1e-15 |

Where the minima are:

- Smallest V and smallest V/cosh(m tau) for the required values of m: V = 8.2e-17 at m = 31, C_1 = 18.4543082381,
  C_2 = 18.4543082196 (tau = 1.0e-9), theta = pi (class III). With C_2 < 2: V = 3.18e-16 at m = 29, C_1 = 1.91632596418,
  C_2 = 1.91632596226 (tau = 1.0e-9), theta = pi. Over all runs: V = 1.8e-17 at m = 14, C = 19.979, tau = 1.06e-9,
  theta = 14 pi/15. All these values are (tau^2/2) Q(C, theta_j) with the smallest tau that was generated (the two
  minima coincide because cosh(m tau) = 1 to 15 digits there); they say nothing beyond row a3.
- Smallest R with C_2 < 2: at C_2 -> 2 from below, C_1 slightly above 2 and theta the zero of F_n nearest to pi:
  m = 29: R = 0.745154 at C_1 = 2.00966, C_2 = 1.9999999 (the cap of the search), tau = 0.0048, theta = pi;
  m = 30: R = 0.745344 at C_1 = 2.00902, theta = 3.04025; m = 100: R = 0.748706 at C_1 = 2.0008, theta = 3.11049.
- Class I: the infimum is the limit tau -> 0, C -> 2 of row a3 (0.745460 for m = 29); the sampled pairs come close to
  it (0.745482), and the Nelder-Mead run started there leaves class I (C_1 = 2.0000025).
- Near C = 0.745, where the Toeplitz criterion of the paper fails for n = 30, the kernel has a large margin:
  R >= 0.8943 on the 10 365 pairs of that family (m = 29), and Q/m^2 = 0.925 at C = 0.745.
- Large tau: R >= 0.99999 for m >= 28 (0.9995 for m = 14). Both C of size 1/m (C_2 between 0.01/m and 40/m):
  R >= 0.83 for m >= 29, attained at the upper end of that family (C about 1.4 for m = 29); for m = 14 the family
  reaches beyond 2 and its minimum is 0.64.
- The families "random", "1/sqrt(m)", "tiny tau", "near 2" and "above 2" reach into class III and have their minima
  there (0.157, 0.367, 0.157, 0.720, 0.252 for m = 29); R decreases as C grows.

Row a3 (`N5-falsify_a_tau0.py`): with q(C,theta) = Q/m^2, the minimum over C < 2 of min_j q(C, 2 pi j/n) is
0.8333 (m = 2, at C -> 0), 0.6844 (m = 3, the smallest value over all m), 0.7121 (4), 0.7165 (5), 0.7392 (13),
0.74017 (14), 0.74530 (28), 0.74546052 (29), 0.74563024 (30), 0.74577 (31), 0.74706 (44), 0.74713 (45), 0.74787 (60),
0.74873141 (100), 0.74987 (1000). For m >= 3 it increases with m and is attained at the upper end C = 1.9999999 of
the scan; the profile in C is decreasing (m = 29: 0.9988 at C = 0.01, 0.925 at 0.745, 0.813 at 1.5, 0.7455 at 2).
On a separate grid of angles (not only the zeros) the minimum is smaller by at most 1.4e-6 for m >= 29, by 4.8e-6
for m = 14, and it is 0.7096 for m = 4 and 0.6667 for m = 2. For C >= 2 (control) the minimum is at the upper end
C = 1e4 of the scan: 0.0511 (m = 29), 0.0150 (100), 0.0015 (1000), positive.

### b. M and S separately (rows b1 to b6)

Lambda_k was computed as in step 2: for m-k odd, Lambda_k = log g_e(min(C_1,2); k^2)/g_e(C_2; k^2) + log g_k(C_1)/g_k(2)
(the second term only if C_1 > 2), with the EVEN solution for nu = k^2; for m-k even Lambda_k = L_k. For odd m the
index k = 0 belongs to the odd class, so Lambda_0 < L_0 there. Only pairs with C_2 < 2 were used (9 families,
two seeds). Arithmetic: exact g_k, 640-bit series truncated below 2^-200 (2^-130 for m < 29), 400-bit hyperbolic functions.
All 20 runs end with "violations: 0".

| m | pairs | min_theta M/M(0) (times m^2) | min S/(cosh(m tau) - cosh Lambda_0) | min S/(cosh(m tau) - 1) [1 - m^2/(2m-1)^2] | min S/(bound of step 3) |
|---|---|---|---|---|---|
| 14 | 2376 | 2.8371e-3 (0.556) | 0.95803 | 0.72973 [0.73114] | 2.59 |
| 20 | 4600 | 1.4189e-3 (0.568) | 0.97074 | 0.73639 [0.73702] | 2.48 |
| 28 | 3965 | 7.3466e-4 (0.576) | 0.97915 | 0.74050 [0.74083] | 2.41 |
| 29 | 2102 | 6.8385e-4 (0.575) | 0.98120 | 0.74088 [0.74115] | 2.16 |
| 30 | 1704 | 6.4163e-4 (0.578) | 0.98055 | 0.74119 [0.74145] | 2.39 |
| 31 | 2355 | 6.0012e-4 (0.577) | 0.98235 | 0.74146 [0.74174] | 2.16 |
| 44 | 2085 | 3.0189e-4 (0.585) | 0.98676 | 0.74410 [0.74422] | 2.35 |
| 45 | 2108 | 2.8844e-4 (0.584) | 0.98761 | 0.74424 [0.74435] | 2.19 |
| 60 | 1475 | 1.6353e-4 (0.589) | 0.99030 | 0.74572 [0.74578] | 2.32 |
| 100 | 739 | 5.9352e-5 (0.594) | 0.99418 | 0.74746 [0.74748] | 2.29 |

- min M/M(0) is attained for small tau at C about 6.5/m and theta = the zero of F_n nearest to pi (m = 29: C = 0.227,
  tau = 1.8e-3, theta = pi). It equals the minimum of M_2 in part c, as it must.
- min S/(cosh(m tau) - cosh Lambda_0) is attained for tiny tau at C about 1.6/m (m = 29: C = 0.0558).
- min S/(cosh(m tau) - 1) is attained for pairs that straddle 2 (m = 29: C_1 = 2.00675, C_2 = 1.99989). It is below
  1 - m^2/(2m-1)^2 for every m; see Remark 1.
- Further inequalities of step 3, all without violation: L_k - Lambda_k <= q; L_k <= B_k (with equality for k = m-1,
  where beta_{m-1} = 1 = mu_{m-1} identically; computed difference 6e-121 tau); Lambda_0 <= B;
  (cosh L_k - cosh Lambda_k)/(q sinh B_k) <= 0.500000 (claimed <= 1); Sig2 <= m^2(2m+3)/(12(m+1)); the two brackets
  are 144.39 and 156.46 for m = 29.
- Resolution of row b2. Near C = 2 the true difference L_k - Lambda_k is of the order (1 - C^2/4)^(m-1/2) q, far below
  the truncation error of the series. The script therefore counts a value as resolved only if it exceeds eight times
  the truncation bound (5e-60 for m >= 29, 5.9e-39 for m < 29). For m = 29: 29 877 values were resolved and all
  were positive (smallest (L_k - Lambda_k)/q = 5.2e-58); 1653 values were not resolved (computed values of size at
  most 1e-68, of both signs). For m = 14, 20, 28: 683, 2846, 5335 unresolved values, of size at most 3e-46.
  These are not violations; the sign is not decided by this computation. It is decided by row b6.
- A superseded version of this test, which I mention for completeness: my first version compared L_k - Lambda_k with
  the fixed threshold -1e-60, which is below the truncation error 2^-130 used for m < 29. It reported 55, 413 and 610
  "violations" for m = 14, 20, 28 (computed values between -1e-54 and -1e-45, all next to C = 2). These were
  artefacts of the truncation. All numbers in this report are from runs with the corrected test (both seeds rerun).
- Row b5: d = beta_k - b_e(.;k^2) for m-k odd, formed exactly. m = 29: 1602 values with C <= 1.99 above the resolution
  2^-190, all in (0,1); min d = 7.4e-58 (at C = 1.99; the size (1 - C^2/4)^(m-1/2) predicted by the Wronskian),
  min (1 - d) = 1.425e-7 at C = 1e-4, k = m-1, which agrees with the expansion d = 1 - (2m^2 + 2m - 1 - 2 nu) z/3 + ...
  that I derived independently ((2m-1) z = 57 * 2.5e-9). The other 11 values of m: likewise, 0 values outside (0,1).
- Row b6, by hand. (1) Abel's formula for the equation of step 1 gives g_e g_o' - g_e' g_o = (1 - C^2/4)^(m-1/2)
  (W'/W = (2m-1)C/(C^2-4); the constant is fixed at C = 0), hence d = b_o - b_e = C (1 - C^2/4)^(m-1/2)/(g_e g_o).
  (2) For nu < m^2 one has g_e >= 1 on [0,2): as long as g_e > 0, b = b_e solves (R); b = v z + ... > 0 near 0, and at
  a first zero of b the equation (R) would give zeta * dot b = v > 0, which is impossible; so b > 0, g_e is increasing,
  g_e >= g_e(0) = 1, and g_e cannot reach 0. (3) For nu = k^2, m-k odd, g_o = g_k/g_k'(0) has positive coefficients.
  So d > 0 there. (4) d < 1: d = 1 - (2m^2 + 2m - 1 - 2 nu) z/3 + ... < 1 near 0 (first order term confirmed by computer
  algebra), and zeta * dot d = -d[zeta(b_o + b_e) + 2m - 1 - zeta] equals -(2 zeta b_e + 2m - 1) < 0 at d = 1.
  This is the argument of the handoff for d < 1; the handoff does not spell out d > 0 and g_e > 0 in step 3
  (step 1 quotes the Wronskian and a Liouville form instead), see Remark 4.
  (5) The handoff states 3(a) for all nu <= m^2, not only for nu = k^2. This is also correct: b_o solves (R) as well,
  b_o = 1 + O(z) near 0, and at a zero of b_o the equation gives zeta * dot b_o = v > 0; so for nu < m^2, b_o > 0 as
  long as g_o > 0, g_o is increasing and has no zero in (0,2). For nu = m^2: g_e = 1 and g_o' = (1 - C^2/4)^(m-1/2) > 0.
  The coefficient 2m^2 + 2m - 1 - 2 nu in (4) is positive for nu <= m^2. Only nu = k^2 with m-k odd is used in the chain.
- Row b6, numerically (`N5-falsify_g_wronskian.py`): the identity holds to 1e-119 (the working precision) for
  m <= 45, to 2e-108 for m = 60 and 2e-56 for m = 100 (there d is as small as 5e-157 and the error is that of the
  truncated series), at all points with C <= 1.9 where d can be formed by subtraction;
  g_e(C;k^2) > 1 at every point of the grid C = 2j/N (N = 200, 100 or 50) and C = 2 - 10^-e, e = 2, ..., 7 and 9, for
  all k with m-k odd; g_e(2;k^2) agrees with Gauss's value to 1e-54. The size of d from the formula at C = 2 - 1e-9
  is 6e-273 to 3e-258 for m = 29, far below anything a subtraction could resolve.

Row b0. With C = 2 cos(phi), 0 < phi <= pi/2, and g = sin(phi)^m psi the equation of step 1 becomes
psi'' = (m(m+1)/sin(phi)^2 - nu) psi (re-derived by hand and confirmed by computer algebra). For nu < m(m+1) the
coefficient is positive. For g_e: psi(pi/2) = 1 and psi'(pi/2) = 0; for g_o: psi(pi/2) = 0 and psi'(pi/2) = -2. In
both cases psi is positive for phi slightly below pi/2, and as long as psi > 0 it is convex, so its derivative in the
direction of decreasing phi does not decrease and psi stays positive on (0, pi/2). So the statement of step 1 is
correct. The chain uses it only for nu <= m^2, where row b6 gives a second, independent argument.

Row b7. Step 3(b) says that beta_k is nondecreasing because g_k is a polynomial with nonnegative coefficients. This
is a complete argument: with the weights w_l = gamma_{k,l} C^(m-2l-k) >= 0, beta_k is the mean of the exponent
m-2l-k and C beta_k' is its variance, which is nonnegative; the mean is at most the largest exponent m-k.
beta_k(2) = (m^2-k^2)/(2m-1) follows from g_k(2) = binom(2m, m+k) and the differential equation, and is confirmed
exactly in the self test. Independent exact computation (`N5-falsify_j_monotone.py`, m = 14, 28, 29, 30, 31, 44, 45,
60, 100): g_k(C) = C^e h_k(C^2) with e = 0 or 1 and deg h_k = floor((m-k)/2); the number of distinct positive roots of
h_k(-s), counted exactly with a Sturm sequence, equals the degree for every k (the count was tested on polynomials
with complex and with double roots). So h_k(s) = gamma_{k,0} prod (s + a_i) with a_i > 0 and
beta_k(C) = e + sum_i 2C^2/(C^2 + a_i) is increasing. In addition, on 251 rational values of C from 1e-4 to 1e4
(refined around 2): beta_k(C_i) <= beta_k(C_{i+1}), C beta_k' >= 0 from the closed coefficients,
sign(beta_k - mu_k) = sign(C - 2) and 0 <= beta_k <= m-k, all exact and without exception.

Hand checks of step 3 (given 3(a), 3(b)): B + lam q = m tau; cosh L_k - cosh Lambda_k <= (L_k - Lambda_k) sinh L_k <= q sinh B_k;
sinh B_k <= (B_k/B) sinh B; cosh(B + d) - cosh B >= (sinh B/B)(B d + d^2/2); lam B + lam^2 q/2 = q (m^2 - mu_0^2)/2 + p m (m - mu_0);
m^2 - mu_0^2 = m^2 (3m-1)(m-1)/(2m-1)^2; with Sig1 <= Sig2 (because mu_k <= m-k) the first bracket is positive if
m^2 - 7m + 1 > 0 and the second if 2m^2 - 4m - 3 > 0; Sig2 = (1/n) sum_{j odd, j < m} j(j+1) <= m^2(2m+3)/(12 n) by
Hermite-Hadamard. Step 3(a): zeta * dot d = -d[zeta(2 b_e + d) + 2m - 1 - zeta], which is -(2 zeta b_e + 2m-1) < 0 at d = 1. All correct.

### c. M_J (row c)

Pool per m: 112 values of zeta below 2 (110 for m = 8, 72 for m >= 60; fixed values 1e-4, ..., 0.745, ..., 1.999999,
u/m, u/sqrt(m), and random ones), the value 2, and 40 values above 2 (2.00001 to 1000). Here zeta_j denotes the
point C at which the factor is taken, as in step 4 of the handoff. tb_k = b_e(.;k^2) below 2 (384-bit series,
cross-checked against the exact beta_k for m-k even: deviation 0) and the exact beta_k from 2 on. 9 kinds of tuples
(all below; all above; mixed; with entries equal to 2; all equal; clustered; one below, rest above; one above, rest
below; extreme entries), 3000 tuples per kind for each of J = 2, 4, 6 and 1000 for each of J = 3, 5, 8.
Deterministic scans: all entries equal (100 values in (0,6], J = 2, 4, 6) and all pairs from about 100 values
(4753 to 5050 pairs, J = 2). The smallest values were refined in theta and recomputed with 50 digits.
All 12 runs end with "nonpositive values found in all tests: 0".

min over tuples of min_theta M_J/M_J(0), in units of 1/m^2 in brackets:

| m | J = 2 | J = 4 | J = 6 |
|---|---|---|---|
| 8 | 8.2456e-3 [0.528] | 9.787e-3 [0.626] | 1.0999e-2 [0.704] |
| 13 | 3.2379e-3 [0.547] | 3.7976e-3 [0.642] | 4.2883e-3 [0.725] |
| 14 | 2.8371e-3 [0.556] | 3.3144e-3 [0.650] | 3.6980e-3 [0.725] |
| 20 | 1.4189e-3 [0.568] | 1.6488e-3 [0.660] | 1.8349e-3 [0.734] |
| 28 | 7.3466e-4 [0.576] | 8.4982e-4 [0.666] | 9.4420e-4 [0.740] |
| 29 | 6.8386e-4 [0.575] | 7.9218e-4 [0.666] | 8.8104e-4 [0.741] |
| 30 | 6.4163e-4 [0.577] | 7.4152e-4 [0.667] | 8.2360e-4 [0.741] |
| 31 | 6.0013e-4 [0.577] | 6.9451e-4 [0.667] | 7.7191e-4 [0.742] |
| 44 | 3.0189e-4 [0.584] | 3.4737e-4 [0.673] | 3.8521e-4 [0.746] |
| 45 | 2.8844e-4 [0.584] | 3.3217e-4 [0.673] | 3.6838e-4 [0.746] |
| 60 | 1.6353e-4 [0.589] | 1.8761e-4 [0.675] | 2.0783e-4 [0.748] |
| 100 | 5.9352e-5 [0.594] | 6.7847e-5 [0.678] | 7.5061e-5 [0.751] |

The minimum is always attained for (nearly) equal entries of size about 6.5/m to 9/m at theta = pi or at the zero of
F_n nearest to pi (m = 29, 50 digits: 0.000683898 at zeta = (0.2196, 0.2196), theta = pi). Tuples with entries at or
above 2 give larger values (m = 29, J = 2: 7.289e-4 with one entry 2; 7.71e-4 with all entries above 2). J = 3, 5, 8
(not needed by the chain) and J = 10, 20, 50 (60 digits; all entries 0.2241, 0.745, 1.9, 0.05, and two mixed tuples)
are positive as well, and the minimum grows with J (m = 29: 1.03e-3 to 1.26e-3 for J = 10, 1.33e-3 to 1.68e-3 for
J = 20, 1.95e-3 to 2.54e-3 for J = 50). So J = 2 is the worst case and its margin is 0.575/m^2 relative to M_2(0),
which is the natural size (F_n(pi)/F_n(0) is 0 or 1/n^2). The values for m = 29, 30, 45 agree with those of the team
report P4 to three digits (where the fourth digit differs, mine are smaller: 2.8844e-4 against 2.885e-4 for m = 45).

Row c2 (`N5-falsify_i_toeplitz.py`). For a factor with zeta_j = C > 2 step 4 quotes Remark rem:second of the paper.
What the convolution argument needs is a positive measure whose Fourier coefficients of orders |k| < m are
gamma_k = beta_k(C)/(m^2 - k^2) (the order m does not matter, because the factor m^2 - k^2 vanishes there). By the
theorem of Caratheodory and Toeplitz this is equivalent to the Toeplitz matrix [gamma_|i-j|] of order m being positive
semidefinite. With the exact rational beta_k: for m = 28, 29, 30, 45, 60, 100 and 21 values of C between 2.00001 and
1e4 all pivots of the elimination are positive (computed with 400 to 1200 digits, because the smallest pivot is of the
order (C-2)^(m-1): 2.5e-141 gamma_0 for m = 29 and C = 2.00001, 1.3e-496 gamma_0 for m = 100); for m <= 30 and
C = 5/2, 3, 5, 10, 100, 1e4 all leading principal minors were also computed exactly and are positive. At C = 2 all
gamma_k equal 1/(2m-1) (rank one). Two controls: (1) the matrix T(C) of the paper (1/m on the diagonal) at C = 0.745 is
positive definite for m = 28 and has a negative eigenvalue for m = 29 (-0.0198/m) and for m = 30, 45, 60, 100, in
agreement with Subsection 9.1 of the paper (criterion verified up to n = 29, failure at C = 0.745 for n = 30);
(2) for C < 2 neither beta_k(C)/(m^2-k^2) nor
b_e(C;k^2)/(m^2-k^2) gives a positive semidefinite matrix (smallest eigenvalue -2.69 gamma_0 at C = 0.745, m = 29), so
the convolution argument cannot be used below 2; the handoff does not use it there (it keeps these factors in omega).

### d. The Fourier transform statement of step 5 (rows d1 to d3)

omega(x) = (1 - a x) prod_j A_j(x), A_j(x) = b_e(zeta_j; m^2 x^2)/b_e(zeta_j; 0) or 1 - x^2, lambda = 2 sum_j sigma_j(0).
Pool: 80 values of zeta below 2 (1e-4 to 1.999999, u/m, u/sqrt(m), 50 random). Tuples: J = 2, 4, 6 (and 3, 8),
1330 per J: 400 random, 400 with all entries below 2, 80 with equal entries, 150 with one entry below 2, 150
clustered, 150 extreme; the pure polynomial (1 - a x)(1 - x^2)^J as a control. omega^ and its derivative by composite
Gauss-Legendre quadrature (8 panels of 40 nodes; against 5 panels of 64 nodes the difference is 2.7e-15 omega^(0)),
at xi = 0, 0.05, ..., 400. All 7 runs end with "violations: 0".

| m | J | min omega^(xi)/omega^(0) | min xi^2 omega^(xi)/a (xi >= 10) | min rho(xi) | min of G/G(0) at the nodes | G decreasing from node to node |
|---|---|---|---|---|---|---|
| 29 | 2 | 1.4542e-5 | 0.7267 | 0.5557 | 3.1e-5 | yes |
| 29 | 4 | 1.6648e-5 | 0.8796 | 0.4306 | 3.0e-12 | yes |
| 29 | 6 | 1.8494e-5 | 1.0001 | 0.3598 | 2.2e-19 | yes |
| 30 | 2 / 4 / 6 | 1.4562e-5 / 1.6663e-5 / 1.8507e-5 | 0.7263 / 0.8795 / 0.9993 | 0.5561 / 0.4310 / 0.3601 | positive | yes |
| 31 | 2 / 4 / 6 | 1.4578e-5 / 1.6678e-5 / 1.8520e-5 | 0.7262 / 0.8791 / 0.9991 | 0.5566 / 0.4314 / 0.3604 | positive | yes |
| 45 | 2 / 4 / 6 | 1.4733e-5 / 1.6811e-5 / 1.8639e-5 | 0.7259 / 0.8788 / 0.9964 | 0.5607 / 0.4346 / 0.3632 | positive | yes |
| 100 | 2 / 4 / 6 | 1.4911e-5 / 1.6972e-5 / 1.8782e-5 | 0.7229 / 0.8778 / 0.9930 | 0.5657 / 0.4387 / 0.3666 | positive | yes |
| 14 | 2 / 4 / 6 | 1.3954e-5 / 1.6129e-5 / 1.8003e-5 | 0.7232 / 0.8806 / 1.0001 | 0.5404 / 0.4188 / 0.3500 | positive | yes |
| 20 | 2 / 4 / 6 | 1.4291e-5 / 1.6445e-5 / 1.8311e-5 | 0.7261 / 0.8802 / 1.0001 | 0.5493 / 0.4256 / 0.3556 | positive | yes |

Here rho(xi) = 1 + lambda omega^'(xi)/(xi omega^(xi)); the function exp(xi^2/(2 lambda)) omega^(xi) is nondecreasing if
and only if rho >= 0. The smallest rho occurs near xi = 6 for the tuples closest to the polynomial case
(entries 1 - x^2 and zeta -> 2; the polynomial control has the same value to four digits), and it decreases with J
(0.4826 for J = 3, 0.3127 for J = 8, m = 29). The smallest omega^(xi)/omega^(0) is the value at xi = 400, where
omega^(xi) is about a omega(0)/xi^2 (the corner of omega at x = 0). The lower bound
omega^(xi) >= omega^(0) exp(-xi^2/(2 lambda)) held at all points. The numbers 0.7267, 0.8796 for m = 29 are close to
those of the team report P4 (0.7266, 0.8792).

Hand check of the lemma: with omega(1) = 0, xi omega^(xi) = -int omega' sin(xi x) dx = int G sin(xi x) dx - lambda (omega^)'(xi),
so (omega^)' + (xi/lambda) omega^ = (1/lambda) int_0^1 G sin(xi x) dx, and this is >= 0 for a nonnegative nonincreasing G by
the second mean value theorem. The hypothesis G(1) >= 0 holds: omega(1) = 0, and omega'(1) = 0 for J >= 2 (each A_j
vanishes at x = 1), so G(1) = 0; for J = 1, G(1) = -omega'(1) > 0. omega^(0) > 0 because omega > 0 on [0,1), which
uses b_e > 0 for nu < m^2. Poisson summation applies because omega, extended evenly and by zero, is continuous and
piecewise C^1 with omega^(xi) = O(xi^-2); the normalisation P(theta) = 2m sum_l omega^(m(theta + 2 pi l)) is correct.
I did not test the Poisson formula numerically; part c tests its conclusion.

### e. Solutions of the system (rows e1, e2)

System: E_k(x) = sum_j x_j^k P_k(|x_j|^2), P_k(s) = sum_l gamma_{k,l} s^l (H+1+s)^(m-2l-k), k = 1..n-1, on the
normalised residuals rho_k = E_k/N_k (|rho_k| <= 1). Double precision Levenberg-Marquardt from 8 kinds of starts
(random radii in [0.05, 20]; narrow; radii near 1, that is in the zone | |x| - 1 | < sqrt(-H) not covered by Theorem
thm:fourier; one or two points near 0; two nearly coincident points; antipodal pairs; polygons with negated vertices;
two scales), then 50 digits. A point counts as a solution only if max |rho_k| < 1e-20; solutions are checked against
the definition (Fourier coefficients of theta -> sum_j (H + |e^{i theta} - x_j|^2)^(n-1), by a discrete Fourier transform
with 50 digits), independently of the formula for E_k. Polygon test: elementary symmetric polynomials e_1..e_{n-1},
normalised by max |x_j|^k.

Runs per (n, H), both seeds together: converged to a polygon / not converged / non-polygonal:

| n | starts | H = -1 | H = -0.9 | H = -0.5 | H = -0.1 |
|---|---|---|---|---|---|
| 3 | 3200 | 1738 / 1462 / 0 | 3129 / 71 / 0 | 3131 / 69 / 0 | 3146 / 54 / 0 |
| 4 | 3200 | 2855 / 345 / 0 | 3065 / 135 / 0 | 3126 / 74 / 0 | 3107 / 93 / 0 |
| 5 | 2400 | 1246 / 1154 / 0 | 2355 / 45 / 0 | 2370 / 30 / 0 | 2359 / 41 / 0 |
| 6 | 1600 | 1133 / 467 / 0 | 1537 / 63 / 0 | 1550 / 50 / 0 | 1548 / 52 / 0 |

- Every run with residual below 1e-9 was a polygon: largest polygon defect 5.1e-12, largest residual 2.2e-12 (double
  precision; the threshold for "polygon" is 1e-7); the samples polished with 50 digits (among them the runs with the
  largest defect) have residual at most 1.8e-47, defect at most 2.6e-47, and Fourier coefficients from the definition
  at most 4.6e-45. The radii of the polygons found range from below 1e-20 (H = -1) to about 16. (The system also has
  the trivial solution x = 0, which the theorem excludes; residual and polygon defect are normalised by the size of
  the configuration, so a run that shrinks towards 0 is counted only if its shape is a regular n-gon.)
- The runs that did not converge ended at points with |rho| >= 0.05 (>= 0.15 except in one run); there was no run
  with a residual between 1e-9 and 0.05, so no slowly converging candidate was discarded.
  For H = -1 many runs fail (about half for odd n). A search of this kind cannot exclude solutions with a small basin
  of attraction. For n <= 29 the statement is proved in the paper by other means (Proposition prop:negative(ii)).
- H = -1.2 (R = sqrt(-1-H) = 0.4472): the configurations of Proposition prop:negative(i) (n even: n/2 pairs +-x on
  |x| = R with random directions; n odd: regular n-gon of radius R with one vertex, and also with two vertices,
  negated; 24 configurations) have residual below 1e-50 and Fourier coefficients from the definition below 6e-51,
  and polygon defect between 0.05 and 2. From random starts the solver found non-polygonal solutions in 113 + 116
  (n = 3), 109 + 92 (n = 4), 134 + 131 (n = 5), 31 + 35 (n = 6) runs of 160 + 160 (64 + 64 for n = 6), 761 in total; each has
  residual below 1e-20 with 50 digits and was polished again with 100 digits (the six printed per run: residual and
  Fourier coefficients from the definition between 1e-102 and 2e-92). For n = 6 a further 14 + 8 candidates did not
  reach 1e-20 (slow convergence where the Jacobian is singular) and are not counted. For even n, 13 + 9 (n = 4) and
  3 + 5 (n = 6) of the solutions are exactly of the described type. For odd n none is: there the Jacobian at a described
  configuration has full rank 2n-2, the solution set is locally a surface, and the described configurations form only
  a curve in it (rotations). Started at relative distance 1e-3 from a described configuration, the solver converged to
  a non-polygonal solution at distance at most 1.2e-3 from it, off the circle |x| = R for odd n (by up to 3.7e-4) and
  on it for even n. So for H < -1 there are many more non-polygonal solutions than the explicit ones; this is compatible
  with the Proposition, which only claims existence.

### f. Additional tests of steps 6, 7, 8 (rows f1 to f4)

These were not requested explicitly; they test intermediate statements of the chain at m = 29 and nearby.

Step 6, by hand: omega' = -A(a + 2xD sigma), G = A(a + 2xD sigma - lambda x(1 - a x)),
G' = -(2xA/t){ sigma[a + 2xD sigma - lambda x(1 - ax)] - (t/2x)[(2xD sigma)' - lambda(1 - 2ax)] }, D' = (2x - a - a x^2)/t^2,
and with lambda = 2 sigma(0), x mu = sigma/x - sigma(0) t/x the bracket equals a sigma + x mu U - 2xD(sigma + t sigma'/(2x)):
the difference of the two expressions is sigma[a + (a x^2 - a)/t] = 0. The identity is correct.

Step 7, numerical (60 digits, b_e and its first two nu-derivatives from the differentiated series; points: 10 x 18
extreme values of (C, nu) with C from 1e-4 to 1.999999 and nu/m^2 from 1e-12 to 1 - 2e-6, values v = m^2 - nu of size
0.01 to 5m, and 500 random points, 200 for m = 100). Here zeta = 4/C^2 - 1, as in steps 1 and 7 of the handoff.

| m | min sigma - 1/2 | max of eps/(3v/(8m+4)) | v sigma_nu/(sigma(1-sigma)): min; 1 - max | max b/sqrt(v/zeta) (B1) | 1 - max b(zeta+c0)/v (B2) | min (v - zeta b^2 - m b)/v (B3) | max eps/(b sqrt(zeta/v)) (B4) |
|---|---|---|---|---|---|---|---|
| 13 | 0.0897 | 0.606 | 0.191; 1.1e-13 | 0.858 | 2.8e-13 | 0.120 | 0.843 |
| 14 | 0.0849 | 0.607 | 0.182; 1.3e-13 | 0.865 | 3.3e-13 | 0.115 | 0.848 |
| 29 | 0.0487 | 0.492 | 0.105; 5.6e-13 | 0.921 | 1.4e-12 | 0.0710 | 0.912 |
| 30 | 0.0474 | 0.483 | 0.107; 6.0e-13 | 0.923 | 1.5e-12 | 0.0700 | 0.914 |
| 45 | 0.0341 | 0.581 | 0.073; 1.1e-12 | 0.944 | 3.4e-12 | 0.0524 | 0.936 |
| 100 | 0.0177 | 0.522 | 0.038; 5.2e-13 | 0.969 | 8.3e-12 | 0.0278 | 0.966 |

No violation; the Riccati equation (R) holds with relative residual 4e-25. Two of the inequalities are sharp in a
limit, and the numbers above only reproduce the expansions there:

- B2 is sharp to first order at C -> 0: from b = v z[1 - z(2(m-1) + v)/3 + ...] one gets b(zeta + c0)/v = 1 - z v/3 + O(z^2),
  and c0 = (2m+1)/3 is exactly the constant for which the term of order z cancels. The observed 1.4e-12 is z v/3 at
  z = 2.5e-9, v = 0.00168.
- The upper bound in (iii) is sharp at C -> 0 as well: sigma = 1 - v z/3 + ..., and the ratio is 1 - O(z v).
- The lower bound 1/2 in (i) is approached as m grows (0.0487 above it for m = 29, 0.0177 for m = 100).

Step 7 by hand. Each statement is a first-zero argument: a function f of C on (0,2), for fixed v in (0, m^2], is
positive near C = 0 and satisfies zeta * dot f > 0 wherever f = 0, so it has no zero. I re-derived every one of them,
and `N5-falsify_h_step7_symbolic.py` confirms the identities (b, db/dv, d^2b/dv^2 as free symbols, only (R) and its
v-derivatives used) and the expansions (from the power series of g_e, symbolic in m and v):

- (R) itself, from the differential equation; b > 0 and eta = db/dv > 0 (at eta = 0: zeta * dot eta = 1), so eps is defined.
- zeta * dot eps = (1 + eps)(zeta b - v eps/b); eps = v z/3 + ... > 0, and at eps = 0 the right side is zeta b > 0: eps > 0.
- B1: at b = sqrt(v/zeta), zeta * dot(sqrt(v/zeta) - b) = 2m sqrt(v/zeta) > 0; near 0, zeta b^2/v = v z + ... < 1.
- B2: at b = v/(zeta + c0), zeta * dot(v/(zeta + c0) - b) = v[zeta v + c0(4m-4)/3]/(zeta + c0)^2 > 0;
  near 0, 1 - b(zeta + c0)/v = v z/3 + ... > 0.
- B3: h = v - zeta b^2 - m b. At h = 0, zeta * dot h = m b(2 zeta b - zeta + m - 1), and h = 0 with B2 gives
  zeta b > zeta - (m-1)/3, so the bracket exceeds zeta + (m-1)/3 > 0; near 0, h/v = 1 - (m + v) z + ... > 0.
- B4: at eps = omega (= b sqrt(zeta/v)), zeta * dot(omega - eps) = 2 sqrt(zeta/v)(v - zeta b^2 - m b) > 0 by B3; near 0,
  omega^2 = v z + ... and eps^2 = v^2 z^2/9 + ....
- (i): eps > 0 as above; at eps = 1, zeta * dot eps = (2/b)(zeta b^2 - v) < 0 by B1. (ii): at eps = 3v/(8m+4) = v/(4 c0),
  zeta * dot eps < 0 because zeta b^2 < zeta v^2/(zeta + c0)^2 <= v^2/(4 c0) by B2.
- (iii), lower bound: eps_v = d eps/dv satisfies zeta * dot eps_v + coef eps_v = (omega^2 - eps^2)/b > 0 by B4, and
  eps_v = z/3 + ... > 0 near 0. Upper bound: w = eps/v - eps_v satisfies zeta * dot w + coef w = 2 eps^2/b > 0. Here the first
  order terms cancel, and the expansion to second order is needed: eps = v z/3 - v(8m + 2v - 5) z^2/45 + ..., hence
  w = (2v/45) z^2 + ... > 0 near 0.

All of this is correct. The proof uses, for each fixed v, only the leading terms listed, and analyticity of g_e in
(C, nu) to differentiate the expansions in v. Also confirmed: b_e <= v/(2m-1) fails for v < 2m-1 (ratio up to 1.215
for m = 29, 1.278 for m = 45), as the handoff says; for v = 2m-1 one has b_o = 1 identically, so b_e = 1 - d and the
ratio is 1 - d (computed: 1 within the truncation error).

Consequences (row f3). Correction: the last line of step 7 reads "sigma <= mu_j <= ...". With sigma = sum_j sigma_j
this is false for J >= 2 (for two equal entries sigma = 2 sigma_j, while mu_j <= (3/2) sigma_j). It is a misprint for
sigma_j <= mu_j; summed over j this gives sigma <= mu <= mu*, which is what step 8 uses. By hand:
(iii) gives logit sigma(x) - logit sigma(0) <= -log t, hence
sigma(0) >= t sigma/(1 - x^2 sigma) and mu_j = (sigma_j - t sigma_j(0))/x^2 <= sigma_j(1 + t - sigma_j)/(1 - x^2 sigma_j);
mu_j - sigma_j = t(sigma_j - sigma_j(0))/x^2 >= 0; and t sigma_j'/(2x) = v d sigma/d nu. Numerically (60 digits, because mu_j
loses all digits in double precision for small x): smallest margins 5e-10, 3e-15, 5e-10, 6e-19, 9e-4 for m = 29, all positive.

The quantity that step 8 bounds, Psi = a sigma + x mu U - 2xD(sigma + t sigma'/(2x)), for the actual functions
(9288 tuples, 9216 for m = 100; J = 2, 4, 6): min Psi/sigma = 0.2836, 0.3723, 0.4298 (m = 29), attained for equal
entries zeta = 3.5/m; 0.2852 (m = 30), 0.3006 (45), 0.3178 (100) for J = 2. The lower bound of step 8, evaluated at the
true sigma_j, is 0.1314 sigma (m = 29, J = 2), and Psi >= this bound in all cases. The values 0.2836, 0.2852, 0.3006
agree with the team report P4.

Step 8 (row f4). Grid: 2101 values of x in (0, 1 - 1e-9), sigma_j in [max(1/2, theta_m/(theta_m + t)), 1]; J = 2 on a 41 x 41
grid, J = 3, 4, 5, 6, 8, 12, 40 at the corners, at equal entries and at 400 random points. Minimum of LHS/sigma:

| m | J = 2 | J = 4 | J = 6 | where (J = 2) |
|---|---|---|---|---|
| 13 | -0.00137 | 0.1192 | 0.1962 | sigma = (1/2, 1/2), x = 0.481 |
| 14 | 0.00919 | 0.1276 | 0.2036 | sigma = (1/2, 1/2), x = 0.477 |
| 29 | 0.08075 | 0.1851 | 0.2549 | sigma = (1/2, 1/2), x = 0.455 |
| 30 | 0.08299 | 0.1870 | 0.2565 | sigma = (1/2, 1/2), x = 0.455 |
| 45 | 0.10477 | 0.2049 | 0.2726 | sigma = (1/2, 1/2), x = 0.448 |
| 100 | 0.12889 | 0.2248 | 0.2906 | sigma = (1/2, 1/2), x = 0.441 |

The minimum is at J = 2 with both entries at the lower end and equals the minimum of the function G of the hand
proof; it grows with J (0.58 for J = 40, m = 29). The sign change between m = 13 and m = 14 reproduces the
statement of the handoff ("the criterion fails for m <= 13"). For m = 13 the actual functions still satisfy Psi > 0
(min Psi/sigma = 0.228), so it is the criterion and not the statement M_J >= 0 that fails there (part c: M_J > 0 for
m = 8, 13).

Hand proof of step 8, checked line by line: mu*_j <= (3/2) sigma_j and q_j <= (3/2) sigma_j on [1/2, 1]; case U < 0:
LHS >= sigma(a - (9/2)x + 6a x^2), positive iff 24 a^2 > 81/4, that is m >= 12; case U >= 0: LHS >= sigma G
(from sum sigma_j^2 >= s_min sigma and sigma >= 2 s_min, or as in the handoff);
t G = (1-x)c - delta u with c = 1 - 3x + x^2 + 4x^3 (minimum 0.2127 >= 64/343), u = 1 + 4x^2 - 4x^4 <= 2;
[0, 3/5]: (2/5)(64/343) - 1/15 > 0; [3/5, 5/6]: 53/750 - 1/15 = 1/250; [5/6, 1): u <= 599/324, c >= 163/108,
1 - x > t/2 >= theta_m/2 > (4/3) delta; t < theta_m: theta_m < 1/10 needs m >= 28, 2.8a - 1 >= 1.706 needs m >= 29, the
bracket is positive only if t/theta_m > 1/(2(1 + theta_m)) > 5/11, 2xD <= 1 + 2 delta/t < 2.65, G > 1.706 - 1.59. All correct.
The use of delta <= 1/30 in the first two intervals also needs m >= 29.

## Remarks (none of them affects the chain)

1. 1 - m^2/(2m-1)^2 is not a lower bound of S/(cosh(m tau) - 1). For pairs that straddle 2 the ratio is smaller:
   0.74088 against 0.74115 (m = 29), 0.72973 against 0.73114 (m = 14). In the limit C_2 -> 2 the ratio is
   (cosh(m tau) - cosh L_0)/(cosh(m tau) - 1) with C_1 = 2 e^tau, whose minimum over tau is 0.740839 at tau = 0.0048 (m = 29),
   0.729724 (m = 14), 0.741163 (m = 30), 0.747456 (m = 100) (`N5-falsify_g_wronskian.py`, part 3). The team reports P2 and
   P4 give 0.7409 and 0.7410 for the observed minimum, which is consistent, but the summary table of P4 states
   ">= 0.741" and describes 0.74115 as the value that is approached. If a number is quoted in the paper it should be
   the proved constant or "0.74", not this expression.
2. The remark of Subsection 9.1 of the paper that the kernel exceeds (1/2)(cosh(m tau) - 1) when one of the two values
   is smaller than 2 is confirmed (>= 0.7388 for 14 <= m <= 100, >= 0.7451 for m >= 29, on the samples; in the limit
   tau -> 0 at least 0.684 for all m from 3 to 1000). It does not extend to C_2 >= 2: there V/(cosh(m tau) - 1) is as
   small as 0.157 at C = 20 and 0.051 at C = 1e4 (m = 29), and about 1.5/m at C = 1e4 for large m. A lower bound of this
   form must therefore not be stated for all pairs.
3. Every tested intermediate statement of steps 2 to 7 also held for the values m < 29 that I tried (m = 8, 13, 14, 20, 28).
   Only the elementary inequality of step 8 depends on m in the tested range, with the sign change between 13 and 14;
   its hand proof needs m >= 29.
4. Sharp places of the argument, where a numerical test cannot see more than the leading terms: B2 and the upper
   bound of (iii) as C -> 0 (margins of relative size z v/3 and O(z v)); the bound 1/2 for sigma as m -> infinity;
   beta_k - b_e as C -> 2 (size (1 - C^2/4)^(m-1/2)). A written proof of step 7 has to quote the expansions to the
   order that decides: for B2 the series of b up to z^2 (then 1 - b(zeta + c0)/v = v z/3 + ...), for the upper bound of
   (iii) the series of eps up to z^2, that is b up to z^3 (then eps/v - d eps/dv = (2v/45) z^2 + ...; the terms of order z
   cancel). A written proof of step 3(a) should say that b_o - b_e > 0 comes from the Wronskian identity together with
   g_e > 0 and g_o > 0 (the argument given in the handoff at d = 1 only yields d < 1); for nu < m^2 the elementary
   argument of row b6 gives g_e >= 1 without the Liouville form.
5. Misprint and notation in the handoff. Step 7, last line: "sigma <= mu_j" should read "sigma_j <= mu_j" (row f3;
   this is the only statement of the chain that is wrong as printed). Several letters are used twice: zeta is 4/C^2 - 1 in steps 1 and 7 and the point of evaluation zeta_j in step 4; omega is
   b sqrt(zeta/v) in step 7 and the function omega(x) in steps 4 to 6; q is a length in step 3 and
   sum sigma_j(2 - sigma_j) in step 8; G is -omega' - lambda x omega in step 5 and another function in step 8; mu_k of
   step 3 and mu, mu_j of step 6 are different objects. In step 4, A_j is written without the normalisation
   A_j(0) = 1 (harmless). These should be separated in the paper.

## What I could not verify

- The numerical rows (a, c, d, e and the numerical halves of b and f) are finite tests. They cover TARGET T only for
  the listed values of m; for m > 100 at finite tau nothing was computed (only the limit tau -> 0 was scanned up to
  m = 1000). The statement for all m >= 29 rests on the chain, not on these tests.
- Step 4: the proof of Remark rem:second of the paper (the representation behind it) and Theorem thm:cosine were not
  examined. I checked that the pointwise form used in step 4 follows from the representation written in that Remark,
  and tested the resulting statement for 21 values of C > 2 and six values of m (row c2). The Poisson summation
  formula was not tested numerically.
- The reduction of the theorem for -1 <= H < 0 to TARGET T (Proposition prop:criterion): not examined, except for the
  inequality |dlog C/dlog r| <= 1 (correct) and the end-to-end search of part e with n <= 6.
- Part e cannot exclude solutions with a very small basin of attraction, and it says nothing about n >= 7.

## Scripts

All in `code/referee/`. The random sequences are fixed by the seed; the scripts `a_search` and `b_MS` work through
them until a time budget is used up, so the number of pairs depends on the machine. Running times are for one process
on a loaded machine. Logs are not stored in the repository.

| Script | Command | Output in one line |
|---|---|---|
| `N5-falsify_lib.py` | (library) | exact g_k, beta_k, the recurrence in k, kernel coefficients from exact integers, fixed point series for g_e with nu-derivatives |
| `N5-falsify_selftest.py` | `python3 N5-falsify_selftest.py` (2 s) | nine checks, ALL PASS (largest deviations 3e-60, 1.7e-60, 1.7e-152, 5e-60, 7e-30, 4.6e-13) |
| `N5-falsify_a_search.py` | `python3 N5-falsify_a_search.py m 2 45` for m = 14, 15, 16, 20, 21, 25, 28, 29, 30, 31, 44, 45, 60, 100, and `29 1 45` (33 s each) | 38 000 to 182 000 pairs per m; "pairs with a nonpositive double precision value: 0"; min V/(cosh(m tau)-1) with C_2 < 2: 0.7388 (m = 14) to 0.7487 (m = 100) |
| `N5-falsify_a_tau0.py` | `python3 N5-falsify_a_tau0.py 29 30 31 44 45 60 100` (3 s); once with m = 2..120, 150, 200, 300, 500, 1000 (83 s in one call: split the list) | min over C < 2 of Q/m^2 at the zeros of F_n: 0.74546052 (29), 0.74563024 (30), 0.74873141 (100); positive for all m |
| `N5-falsify_b_MS.py` | `python3 N5-falsify_b_MS.py m s 42` for m = 14, 20, 28, 29, 30, 31, 44, 45, 60, 100 and s = 1, 2 (36 s each) | "violations: 0"; m = 29: min M/M(0) = 6.8385e-4, min S/(cosh(m tau) - cosh Lambda_0) = 0.98120, min S/bound = 2.16 |
| `N5-falsify_c_MJ.py` | `python3 N5-falsify_c_MJ.py m 1 50` for m = 8, 13, 14, 20, 28, 29, 30, 31, 44, 45, 60, 100 (1 to 7 s each; needs m >= 8) | "nonpositive values found in all tests: 0"; m = 29: minima 6.8386e-4, 7.9218e-4, 8.8104e-4 for J = 2, 4, 6; b_o - b_e in (0,1) |
| `N5-falsify_d_fourier.py` | `python3 N5-falsify_d_fourier.py m 1 55` for m = 14, 20, 29, 30, 31, 45, 100 (6 to 13 s each) | "violations: 0" on 6650 tuples; m = 29: min rho = 0.5557, 0.4306, 0.3598 for J = 2, 4, 6 |
| `N5-falsify_e_solutions.py` | `python3 N5-falsify_e_solutions.py n H starts seed`, n = 3..6, H = -1, -0.9, -0.5, -0.1 with 1600, 1600, 1200, 800 starts, H = -1.2 with 160 (64 for n = 6), seeds 1 and 2 (1 to 21 s each) | H >= -1: "no non-polygonal solution found" in all 32 runs; H = -1.2: 761 non-polygonal solutions, the explicit configurations confirmed with 50 digits |
| `N5-falsify_f_steps678.py` | `python3 N5-falsify_f_steps678.py m 1 all` for m = 13, 14, 29, 30, 45, 100 (3 to 12 s each) | step 7: "violations: 0"; step 8: min LHS/sigma = 0.08075 (m = 29), 0.00919 (m = 14), -0.00137 (m = 13) |
| `N5-falsify_g_wronskian.py` | `python3 N5-falsify_g_wronskian.py 14 20 28 29 30 31 44 45 60 100` (11 s) | Wronskian identity to 1e-119; g_e > 0 at all grid points; limit C_2 -> 2 of S/(cosh(m tau)-1): minimum 0.740839 (m = 29) against 0.741151 |
| `N5-falsify_h_step7_symbolic.py` | `python3 N5-falsify_h_step7_symbolic.py` (3 s) | sympy: the eight identities behind B1 to B4 and (i) to (iii), the expansions at C -> 0, and the Liouville form of step 1; ALL PASS; w = (2v/45) z^2 + ... |
| `N5-falsify_i_toeplitz.py` | `python3 N5-falsify_i_toeplitz.py m`, one call each for m = 28, 29, 30 (22 to 36 s), 45, 60 (2 to 8 s), 100 (80 s) | "positive definite for 21 of the 21 values C > 2" for every m; the matrix T(0.745) of the paper: positive definite for m = 28, not for m >= 29 |
| `N5-falsify_j_monotone.py` | `python3 N5-falsify_j_monotone.py 14 28 29 30 31 44 45 60` (4 s) and `100` (6 s) | "violations 0" in all tests; "all roots of h_k real, simple and negative (exact Sturm count) for every k with m-k >= 2: True" |

Environment: Python 3.12, mpmath 1.3.0 (pure Python backend), sympy 1.12, numpy 1.26, scipy 1.12, one thread.
