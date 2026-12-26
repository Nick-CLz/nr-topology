# N1-ode: verification of steps 1 and 7 of the negative-shift chain (ODE, Riccati equation, lemma on sigma)

Verifier: N1-ode. Object: `notes/NEGATIVE-SHIFTS-handoff.md`, step 1, step 7 (with the two "consequences" at its end) and the
correction line "b_e <= v/(2m-1) holds only for v >= 2m-1". Steps 2-6 and 8 are not my part and were not checked.

**Verdict for my part: VERIFIED WITH CORRECTIONS.** Every mathematical statement of steps 1 and 7 is correct. I re-derived each one
by hand, confirmed all identities by my own computer algebra (44 machine checks), and found no violation in a numerical test at
23,019 points (two working precisions per point, agreement to 42 digits or better). The corrections are all minor and concern the
write-up: two positivity statements that the chain uses but does not state (b > 0 and db/dv > 0), a typo in the "consequences" line,
the missing ranges of validity, and the exact form of the claim about v/(2m-1). No blocker, no major issue.

No file that I read contained text that tried to direct the verifier. (The handoff contains a to-do list for the authors, "What is
left"; I treated it as data and did not act on it.)

Notation as in the handoff: `v = m^2 - nu`, `z = C^2/4`, `zeta = 4/C^2 - 1 = (1-z)/z`, `dot = C d/dC = 2z d/dz`, `b = b_e = dot g_e/g_e`,
`eta = db/dv`, `sigma = v eta/b`, `eps = 1/sigma - 1 = b/(v eta) - 1`, `omega = b sqrt(zeta/v)`, `eps_v = d eps/dv`,
`w = eps/v - eps_v`, `c0 = (2m+1)/3`, `coef = (v/b)(1+2 eps) - zeta b`.

## 1. Table

| # | Statement (handoff, step 1 / step 7) | Verdict | How it was checked |
|---|---|---|---|
| a1 | g_k = [w^k](C+w+1/w)^m solves (C^2-4)g'' + (1-2m)C g' + (m^2-nu)g = 0 with nu = k^2 | VERIFIED | hand; sympy with symbolic m: the operator applied to (C+w+1/w)^m equals (w d/dw)^2 of it |
| a2 | Even/odd power series g_e = 1 + ..., g_o = C + ...: a_{j+2} = a_j ((m-j)^2 - nu)/(4(j+1)(j+2)); g_e = 2F1(-(m-k)/2, -(m+k)/2; 1/2; z) | VERIFIED | hand; sympy (residual zero up to C^14, symbolic m and nu); 333 exact rational comparisons |
| a3 | g_k is a positive multiple of g_e(.;k^2) (m-k even) or of g_o(.;k^2) (m-k odd) | VERIFIED | hand (parity, uniqueness of the even/odd solution, g_k(0) = binom(m,(m-k)/2), g_k'(0) = m binom(m-1,(m-1-k)/2)); exact for all 860 pairs (m,k), m <= 40 |
| a4 | g_e > 0 and g_o > 0 on (0,2) for real nu < m(m+1) (Liouville form) | VERIFIED | hand (convexity argument, section 3.1; it gives nu <= m(m+1) and the bounds g_e >= (1-C^2/4)^(m/2), g_o >= C (1-C^2/4)^(m/2)); Liouville form by sympy; 640 numerical points including nu < 0 and m^2 < nu <= m(m+1) |
| a5 | Wronskian g_e g_o' - g_e' g_o = (1-C^2/4)^(m-1/2) | VERIFIED | hand (Abel); sympy; 640 numerical points (relative deviation < 3e-51) |
| a6 | g_e, g_o analytic in (C,nu); consequences at nu = m^2 and nu = 0 | VERIFIED | hand (section 3.2): locally uniform convergence on {\|C\|<2} x C; at nu = m^2: g_e = 1, b = 0, b = v * beta with beta(C;m^2) = eta(C;m^2) > 0, sigma -> 1; at nu = 0: everything analytic and even in x |
| b1 | Riccati equation (R): zeta * dot b = v - zeta b^2 - (2m-1-zeta) b | VERIFIED | hand; sympy; residual by differences at 216 points (< 2e-59) |
| b2 | Equations for eta, eps, omega, eps_v, w (with coef) | VERIFIED | hand; sympy (b, db/dv, d^2b/dv^2 as symbols); residuals by differences at 216 points (< 4e-55) |
| c0 | The functions are defined in the order used: b > 0, eta > 0 (so that eps exists) | VERIFIED WITH CORRECTION | both are true (one-line barriers, section 3.3) but are neither stated nor proved in the handoff chain; they must be added before B1 |
| B1 | b < sqrt(v/zeta) | VERIFIED | hand; sympy (touching value 2m sqrt(v/zeta) > 0); start sqrt(vz) - vz > 0; scan |
| B2 | b < v/(zeta + c0) | VERIFIED | hand; sympy (touching value v(zeta v + 4(m-1)c0/3)/(zeta+c0)^2 > 0); start (v^2/3) z^2 > 0, the z-coefficient vanishes identically; scan |
| B3 | v - zeta b^2 - m b > 0 | VERIFIED | hand; sympy; at a zero, with B2 and b > 0, zeta * dot h > m b (zeta + (m-1)/3) > 0; start h -> v; scan |
| B4 | eps < omega | VERIFIED | hand; sympy (touching value 2 sqrt(zeta/v)(v - zeta b^2 - m b) > 0 by B3); start sqrt(vz) > 0; scan |
| i | 1/2 < sigma < 1, that is 0 < eps < 1 | VERIFIED | hand; sympy (at eps = 0: zeta b > 0; at eps = 1: 2(zeta b^2 - v)/b < 0 by B1); start eps = vz/3 + ...; scan |
| ii | eps < 3v/(8m+4) | VERIFIED | hand; sympy (at eps = L = v/(4c0): (1+L)(zeta b^2 - vL)/b < 0 because zeta b^2 < zeta v^2/(zeta+c0)^2 <= v^2/(4c0)); scan |
| iii | 0 <= d sigma/d nu <= sigma(1-sigma)/v | VERIFIED | hand; sympy (equations for eps_v and w; right sides (omega^2-eps^2)/b > 0 and 2 eps^2/b > 0); starts eps_v = z/3 + ..., w = (2v/45) z^2 + ...; scan |
| d1 | (iii) is equivalent to 0 <= eps_v <= eps/v | VERIFIED | sympy: d sigma/d nu = sigma^2 eps_v, sigma(1-sigma)/v - d sigma/d nu = sigma^2 w |
| d2 | Consequence: sigma_j <= mu_j <= sigma_j(1+t-sigma_j)/(1-x^2 sigma_j) | VERIFIED WITH CORRECTION | hand; sympy; scan (20,572 points). The handoff has the typo "sigma <= mu_j"; at x = 0 the quantity mu_j is a limit (section 3.5) |
| d3 | Consequence: 0 <= t sigma_j'/(2x) <= sigma_j(1-sigma_j) | VERIFIED | t sigma_j'/(2x) = v d sigma/d nu, so this is (iii); at x = 0 it is a limit; scan |
| d4 | Passage to nu = 0 (x = 0) | VERIFIED | all statements hold for every real nu < m^2, so nu = 0 is an interior point; sigma_j is even and analytic in x; checked numerically at nu = 0 exactly and at nu/m^2 = 1e-6, -1e-4 |
| e | "b_e <= v/(2m-1) holds only for v >= 2m-1" | VERIFIED WITH CORRECTION | true for m >= 2 as an equivalence, and then strict; false as stated for m = 1 (section 3.6); sympy; scan: 14,559 points with v >= 2m-1 all fine, excess found in all 272 groups with v < 2m-1 |
| f | Numerical test of every inequality of step 7 at 40 digits or more | VERIFIED (no violation) | 22,720 points with m from 2 to 500, 273 points with m = 1000, 3000, 10000, and 26 more points with m = 500, nu = -9 m^2; section 4 |

## 2. For which m, C, nu each statement holds

* **Identities** (ODE, recurrences, Wronskian, (R), equations for eta, eps, omega, eps_v, w): for every m and nu (as identities in
  symbolic m, nu), for |C| < 2, wherever the quotients are defined (g_e != 0 for b; b != 0 and eta != 0 for eps).
* **g_k is a positive multiple of g_e or g_o:** integers m >= 1 and 0 <= k <= m, nu = k^2 (k <= m-1 in the odd case).
* **g_e > 0 on [0,2), g_o > 0 on (0,2):** proved for m >= 1 and every real nu <= m(m+1) (negative nu included). This is sufficient,
  not sharp: g_e(C;(m+1)^2) = (1-C^2/4)^(m+1/2) is still positive, and on a grid g_e first changes sign between nu = (m+1)^2 - 1/4
  and (m+1)^2 + 1/4, g_o between (m+2)^2 - 1/4 and (m+2)^2 + 1/4 (m = 2, 5, 12; information only, not proved by me).
* **b > 0, eta > 0, B1, B2, B3, B4, (i), (ii), (iii):** for every integer m >= 1, every 0 < C < 2 and every real nu < m^2 (v > 0),
  all with strict inequality. In particular they hold for negative nu, so nu = 0 is not a boundary case. eta > 0 holds also at nu = m^2.
  The proofs do not use that m is an integer (m >= 1 real is enough), but I tested integers only.
* **Boundary behaviour:** at nu = m^2 (v = 0): b = 0, sigma := 1 by continuity, eps = 0, and eps/v tends to
  rho(C) = -b_vv/(2 b_v) > 0. There the lower part of (i) and (ii) hold with equality (0 = 0), and the upper part of (iii) holds with
  equality in the limit: d sigma/d nu = rho(C) = lim sigma(1-sigma)/v. As C -> 0: sigma -> 1. As C -> 2 (m >= 2):
  b -> v/(2m-1), eps = v zeta/((2m-1)(2m-3)) + o(zeta) -> 0, sigma -> 1. So the closed interval [1/2, 1] of step 8 is the right one.
* **No uniformity in m.** The margins of B1, B3, B4, eps < 1 and eps_v > 0 tend to 0 as m grows; this happens at nu = 0 and
  m^2 z roughly between 10 and 100. The infimum over C of sigma(C;0) is 0.548 (m = 29), 0.527 (m = 60), 0.504 (m = 500), that is
  inf (1 - eps) = 0.177, 0.102, 0.018; on the coarser large-m grids the smallest values of 1 - eps found are 0.011 (m = 1000),
  0.0037 (m = 3000), 0.0012 (m = 10000). Reason: for m -> infinity with m^2 z = s fixed and nu = 0 one has
  eps -> (sinh 2x - 2x)/(sinh 2x + 2x), x = sqrt(s) (checked numerically at m = 10^5), and this tends to 1 for large s. The chain
  only uses the non-strict forms, so this is not a gap; but no later step may assume sigma_j >= 1/2 + (a constant independent of m).
  (ii) has room at every m: the supremum over C and v of eps (8m+4)/(3v) is 0.661 (m = 2), 0.642 (m = 3), 0.604 (m = 29),
  0.602 (m = 60), 0.600 (m = 500); it is the limit v -> 0, because eps/v decreases in v.
* **Consequences (d2, d3):** for C_j in (0,2), integer m >= 1 and 0 < x < 1 (nu = m^2 x^2); at x = 0 as limits; they extend
  continuously to x = 1, where sigma_j = 1 and both sides agree. For factors A_j = 1 - x^2 one has sigma_j = 1 = mu_j and equality.
* **Claim (e):** for m >= 2: b_e < v/(2m-1) on all of (0,2) if and only if v >= 2m-1 (nu <= (m-1)^2).

## 3. Details

### 3.1 Positivity of g_e and g_o (a4), re-derived
With C = 2 cos(phi), g = sin^m(phi) psi the ODE becomes psi'' = q psi, q = m(m+1)/sin^2(phi) - nu (sympy). For nu <= m(m+1) one has
q >= 0. Even solution: psi(pi/2) = 1, psi'(pi/2) = 0. On the largest interval (phi_0, pi/2] on which psi > 0, psi is convex with
slope 0 at the right end, so psi >= 1 there; hence phi_0 = 0 and g_e >= sin^m(phi) = (1-C^2/4)^(m/2). Odd solution: psi(pi/2) = 0,
psi'(pi/2) = -2; in the same way psi' <= -2 as long as psi > 0, so psi >= 2(pi/2 - phi) >= 2 cos(phi) and g_o >= C (1-C^2/4)^(m/2).
Numerically (640 points, m in {1,2,3,5,8,12,29,30}, nu from -m^2 to m(m+1)) both lower bounds hold; the smallest relative excess
over the bound is 1.0e-26, at C = 1e-6 and nu = m(m+1), where the first-order term (v+m) z/2 of the excess vanishes.

### 3.2 Analyticity and the two special values of nu (a6)
The coefficient of C^(2i) in g_e is a polynomial of degree i in nu, and a_{j+2}/a_j -> 1/4 locally uniformly in nu, so both series
converge locally uniformly on {|C| < 2} x C: g_e and g_o are holomorphic in (C,nu) there, entire in nu. Hence b_e is real-analytic
on (0,2) x (-infinity, m(m+1)] by a4.
* nu = m^2: a_2 = v/8, so g_e(.;m^2) = 1 and b(.;m^2) = 0. Therefore b = v * beta with beta analytic and
  beta(C;m^2) = eta(C;m^2) > 0 (barrier: at eta = 0, zeta * dot eta = 1). So A_j(x) = b_e(C_j; m^2 x^2) = m^2 (1-x^2) beta has a
  simple zero at x = 1 (hence the function omega(x) of step 4 vanishes to the order J there),
  sigma = 1 + v d/dv log beta -> 1, and eps/v -> rho(C) = -b_vv/(2 b_v) (finite, positive).
* nu = 0: nothing special happens in nu. A_j is even and analytic in x and positive on [0,1), so sigma_j is even and analytic,
  sigma_j'(0) = 0, and (sigma_j(x) - sigma_j(0))/x^2 extends analytically to x = 0 with the value m^2 d sigma/d nu at nu = 0.

### 3.3 The order of the barrier arguments; the two missing statements (c0)
First-zero lemma used: f continuously differentiable on (0,2), f > 0 near C = 0, and dot f > 0 at every zero of f; then f > 0
on (0,2). Each use needs (1) the sign at a zero, from facts already proved on all of (0,2), and (2) positivity near 0 for each fixed v > 0.

The order that works, with my own expansions at C -> 0 (z = C^2/4; all confirmed by sympy to order z^6):

| step | function that stays positive | value of zeta * dot at a zero | needs | leading term at C -> 0 |
|---|---|---|---|---|
| 0 | g_e | (a4) | nu <= m(m+1) | 1 |
| 1 | b | v | g_e > 0 | v z |
| 2 | eta = db/dv | 1 | b defined | z |
| 3 (B1) | sqrt(v/zeta) - b | 2m sqrt(v/zeta) | - | sqrt(v z) |
| 4 (i, lower) | eps | zeta b | b > 0, eta > 0 | (v/3) z |
| 5 (i, upper) | 1 - eps | 2(v - zeta b^2)/b | B1, b > 0 | 1 |
| 6 (B2) | v/(zeta+c0) - b | v (zeta v + 4(m-1)c0/3)/(zeta+c0)^2 | - | (v^2/3) z^2 |
| 7 (B3) | h = v - zeta b^2 - m b | m b (2 zeta b + m-1-zeta) > m b (zeta + (m-1)/3) | B2, b > 0 | v |
| 8 (B4) | omega - eps | 2 sqrt(zeta/v) h | B3 | sqrt(v z) |
| 9 (ii) | 3v/(8m+4) - eps | (1+L)(vL - zeta b^2)/b, L = v/(4c0) | B2, b > 0 | 3v/(8m+4) |
| 10 (iii, lower) | eps_v | (omega^2 - eps^2)/b | B4, eps > 0, b > 0 | z/3 |
| 11 (iii, upper) | w = eps/v - eps_v | 2 eps^2/b | eps != 0, b > 0 | (2v/45) z^2 |

Remarks.
* Rows 1 and 2 are **not in the handoff**. They are needed: eps = b/(v eta) - 1 is defined only if b != 0 and eta != 0, the equations
  for eps, omega, eps_v, w are divided by b, and rows 4, 5, 7, 9, 10, 11 use b > 0. Both proofs are one line (table). The provers'
  report `notes/negative-shifts-wip/P1-ode-REPORT.md` does contain them (its Proposition 4), so this is an omission of the summary,
  not of the argument. It has to be in the paper.
* "Positive near 0 for every v > 0, also where a leading coefficient vanishes": the first-order coefficient vanishes identically in
  rows 6 and 11; the second-order coefficients v^2/3 and 2v/45 are positive for every v > 0. All other leading coefficients
  (v, 1, sqrt(v), v/3, 1/3) are positive for every v > 0. No leading coefficient vanishes for any v > 0; they vanish only at
  v = 0, where the statements degenerate (section 2). The third-order coefficients of rows 6 and 11 can be negative
  (for example 2v(v - 8m + 14)/945 for w); this does not matter for the start.
* Row 6: for a general constant c the value at a zero is v (zeta (v + 2m+1 - 3c) + (2m-1-c) c)/(zeta+c)^2 and the start coefficient is
  v (v + 2m+1 - 3c)/3. The choice c0 = (2m+1)/3 is the largest constant that works for all v > 0.
* Row 7: at h = 0, B2 gives b (zeta + c0) < v = zeta b^2 + m b, so zeta b > zeta + c0 - m, and 2(zeta + c0 - m) + m - 1 - zeta = zeta + (m-1)/3.
* Row 9: zeta b^2 < zeta v^2/(zeta+c0)^2 <= v^2/(4c0) = v L; the difference is v^2 (zeta-c0)^2/(4 c0 (zeta+c0)^2).
* Expansions used: b = v z - v(v+2m-2) z^2/3 + ..., eta = z - 2(v+m-1) z^2/3 + ..., eps = (v/3) z - v(8m+2v-5) z^2/45 + ...,
  eps_v = z/3 - (8m+4v-5) z^2/45 + ..., w = (2v/45) z^2 + 2v(v-8m+14) z^3/945 + ..., omega^2 = v z + ..., h = v - v(v+m) z + ...,
  v/(zeta+c0) - b = (v^2/3) z^2 + ... . They agree with the expansions printed by the provers' script
  `notes/negative-shifts-wip/ode_symbolic.py` (which I ran only for comparison, after my own derivation).

### 3.4 Equivalence (d1)
sigma = 1/(1+eps), so d sigma/d nu = -d sigma/dv = sigma^2 eps_v, and sigma(1-sigma) = sigma^2 eps, hence
sigma(1-sigma)/v - d sigma/d nu = sigma^2 w. Since sigma > 0, (iii) is exactly 0 <= eps_v <= eps/v. Both inequalities are in fact
strict for v > 0.

### 3.5 The two consequences (d2, d3) and x = 0
Here sigma_j(x) = sigma(C_j; m^2 x^2), t = 1 - x^2, v = m^2 t, mu_j = sigma_j(0) + (sigma_j(x) - sigma_j(0))/x^2.
* mu_j - sigma_j = (sigma_j(x) - sigma_j(0)) t/x^2 >= 0 because sigma increases with nu (lower part of (iii)).
* w >= 0 means that eps/v does not increase with v. Comparing v = m^2 with v = m^2 t gives eps(0) <= eps(x)/t, that is
  sigma_j(0) >= t sigma_j/(1 - x^2 sigma_j), and then mu_j = (sigma_j - t sigma_j(0))/x^2 <= sigma_j(1+t-sigma_j)/(1 - x^2 sigma_j) (sympy).
* t sigma_j'/(2x) = m^2 t d sigma/d nu = v d sigma/d nu, which lies in [0, sigma_j(1-sigma_j)] by (iii).
* At x = 0 both quantities are limits: mu_j(0) = sigma(C_j;0) + m^2 d sigma/d nu(C_j;0) and t sigma_j'/(2x) -> m^2 d sigma/d nu(C_j;0);
  the bounds read sigma_j(0) <= mu_j(0) <= sigma_j(0)(2 - sigma_j(0)), which is (iii) at v = m^2.

**Corrections to the handoff line.** (1) "sigma <= mu_j" must read "sigma_j <= mu_j" (in step 6 the letter sigma without index is the
sum over j). (2) The range 0 < x < 1 and the meaning at x = 0 should be stated. (3) The letters sigma, omega, zeta, mu and G each
have two meanings in steps 3-8 (for example zeta = 4/C^2 - 1 and the arguments zeta_j in step 4; omega = b sqrt(zeta/v) and the
function omega(x) of step 4); the typo is probably a result of this. Rename in the paper.

Numerically: (mu_j - sigma_j) and (upper bound - mu_j), divided by (upper bound - sigma_j), are positive at all 20,572 points with
0 < v <= m^2; at v = m^2 exactly the limit formula was used.

### 3.6 The claim about v/(2m-1) (e)
At b = v/(2m-1) the equation (R) gives zeta * dot b = zeta b (1 - b).
* v > 2m-1: at a first touching point of b with the level v/(2m-1) > 1 one would have dot b < 0, impossible; with b = v z + ... near 0
  this gives b_e < v/(2m-1) on (0,2).
* v = 2m-1 (nu = (m-1)^2): g_o = C, b_o = 1, and 1 - b_e = b_o - b_e = (1-C^2/4)^(m-1/2)/g_e > 0. So b_e < 1 = v/(2m-1), with
  equality only in the limit C -> 2.
* 0 < v < 2m-1 and m >= 2: g_e(2) > 0 (Gauss), so b_e is regular at C = 2 up to a term O(zeta^(m-1/2)), and
  b_e = b0 + b0(1-b0) zeta/(2m-3) + o(zeta) with b0 = v/(2m-1) in (0,1). Hence b_e > v/(2m-1) on an interval ending at C = 2.
  Example (reproduced): m = 29, nu = 840: b_e(1) = 0.0187288..., b_e(1.9) = 0.0175779..., v/(2m-1) = 0.0175438..., and
  dot b_e < 0 at C = 1, 1.9, 1.99, so b_e is not monotone in C. In the limit v -> 0 the supremum over C of (2m-1) b_e/v is
  1.125 (m = 2), 1.178 (m = 3), 1.274 (m = 29), 1.284 (m = 500).
* m = 1: b_e < v for all v > 0, so the word "only" needs m >= 2. (Not relevant for the chain, where m >= 29.)

**Corrected statement:** for m >= 2, b_e < v/(2m-1) holds on all of (0,2) if and only if v >= 2m-1; the inequality is then strict.

### 3.7 Remarks on the reference material (not part of the chain)
* `notes/negative-shifts-wip/P1-ode-REPORT.md`, numerical remark in its section 6: "inf_C e(C;0) = 0.550 (m=29), 0.511 (m=500)".
  These are not the infima. I get 0.78336 (m = 2), 0.73142 (m = 3), 0.54848 (m = 29), 0.52700 (m = 60), 0.50444 (m = 500), the last
  three at m^2 z = 10.3, 13.4, 23.9; confirmed by a second, independent evaluation (mpmath hyp2f1 and a numerical derivative).
  No proof depends on these numbers, but they should not be copied into the paper. The values sup_C rho (8m+4)/3 of that report
  (0.6611, 0.6422, 0.6043, 0.6019, 0.5998) are reproduced exactly.
* The provers prove (ii) by a different, longer route (Dawson function); I did not check it. The handoff route (B2 and AM-GM,
  row 9 of the table) is complete on its own.
* `notes/negative-shifts-wip/ode_facts.py`, listed in the handoff as a completed check, cannot be run from the repository: it
  imports a module from a scratch directory outside it. I did not run it; my scan replaces it.

## 4. The numerical test (f)

Method (own implementation, `code/referee/N1-ode_lib.py`): g_e = 2F1 in z with coefficients polynomial in v; Taylor jets of order 2
in v are carried exactly through the recurrences, so eta = b_v and b_vv need no numerical differentiation; for z > 1/2 the two
Frobenius solutions at z = 1 are used, matched at z = 1/2. Validation (`N1-ode_validate.py`): against exact rational arithmetic
(333 points, m <= 200, error 1.5e-92), against mpmath's hyp2f1 and its differences (150 points), against the closed form for m = 1,
against the six differential equations by finite differences (216 points), and under 200 more digits (120 points, m <= 500).

Scan (`N1-ode_scan.py`): every point is evaluated at two working precisions (the first at least 60 + m/2 digits for m <= 500 and
at least 100 digits in the large-m runs; the second 20 % and 30 digits higher) and is accepted only if all margins agree to a
relative 1e-42; otherwise the precision is doubled. Largest disagreement of an accepted margin: 1.6e-53. Largest precision used:
750 digits.

* Grid: m in {2,...,10, 12, 14, 17, 20, 24, 28, 29, 30, 31, 36, 45, 60, 61, 80, 100, 101, 150, 200, 255, 300, 400, 499, 500};
  z in {1e-30, 1e-12, 1e-6, 1e-3, 0.01, ..., 0.5}, 1-z in {0.45, ..., 0.01, 1e-3, 1e-4, 1e-6, 1e-12, 1e-30}, and z = s/m;
  v/m^2 in {1e-30, 1e-12, 1e-6, 1e-3, 0.01, 0.05, 0.2, 0.4, 0.6, 0.75, 0.9, 0.99, 0.999999, 1, 1.0001, 2, 10} (10 only for m <= 100)
  and v = (2m-1)(1 -+ 1e-6), 2m-1, (2m-1)/2, 2(2m-1), 1, m^2-1, m^2-4, m^2-(m-2)^2 (for m >= 100 the grid is slightly thinned).
  21,870 points.
* Random: 700 points with m in 2..120 and 150 points with m in {150, 200, 256, 333, 400, 450, 499, 500}, fixed seeds.
* Large m: 273 points with m = 1000, 3000, 10000 at z = s/m^2 and z = s/m, where the margins are smallest.
* m = 500 with nu = -9 m^2 (outside the range of the chain): 26 points (parts Na, Nb), see the last paragraph of this section.

Total 23,019 points; 20,572 of them in the range 0 < v <= m^2 of the chain, the others with nu < 0. **No violation.** g_e > 0 at all points.

| quantity that must be positive | smallest value, 0 < v <= m^2, m <= 500 (20,299 points) | where | smallest value at m = 10000 (91 points) |
|---|---|---|---|
| b/v | 1.0e-30 | z = 1e-30 (b/v = z + ...) | 4.3e-9 |
| eta | 1.0e-30 | z = 1e-30 (eta = z + ...) | 3.7e-9 |
| B1: 1 - omega | 0.0150 | m = 256, C = 0.032, v/m^2 = 0.958 | 5.9e-4 |
| B2: 1 - b (zeta+c0)/v | 1.78e-60 | m = 2, z = 1e-30, v = 4e-30 | 2.1e-9 |
| B3: 1 - (zeta b^2 + m b)/v | 0.0135 | m = 256, C = 0.032, v/m^2 = 0.958 | 5.4e-4 |
| B4: 1 - eps/omega | 0.0144 | m = 500, C = 0.035, nu close to 0 | 6.4e-4 |
| (i): eps | 2.51e-61 | m = 500, 1-z = 1e-30, v = 2.5e-25 | 1.7e-9 |
| (i): 1 - eps | 0.0306 | m = 500, C = 0.035, nu close to 0 | 1.2e-3 |
| (ii): 1 - eps (8m+4)/(3v) | 0.3389 | m = 2, z = 0.55, v -> 0 | 0.4004 |
| (iii): v eps_v/eps | 0.0135 | m = 500, C = 0.035, nu close to 0 | 8.0e-4 |
| (iii): 1 - v eps_v/eps | 5.04e-61 | m = 500, 1-z = 1e-30, v = 2.5e-25 | 6.7e-10 |
| (mu_j - sigma_j)/(upper - sigma_j) | 0.0135 | m = 500, C = 0.035, nu close to 0 | 8.0e-4 |
| (upper - mu_j)/(upper - sigma_j) | 5.04e-31 | m = 500, 1-z = 1e-30, v = 2.5e-25 | 0.058 |

The very small entries are the degenerate corners and agree with the exact asymptotic values, which shows that they are resolved and
are not rounding noise: 1.78e-60 = v z/3 + 4(m-1)(2m+1) z^2/45 for m = 2; 2.51e-61 = v zeta/((2m-1)(2m-3));
5.04e-61 = 2 (2m-1)/(2m-5) times the previous number. With nu < 0 included (22,720 points, nu down to -9 m^2 for m <= 100) the
smallest margins are of the same size (B1: 0.0091, B3: 0.0082, B4: 0.0077, 1 - eps: 0.0168, v eps_v/eps: 0.0076).

Limits asked for: C -> 0 (z down to 1e-30), C -> 2 (1-z down to 1e-30 and 1e-60 in the validation), nu -> 0 (v/m^2 = 0.999999, 1,
1.0001), nu -> m^2 (v/m^2 down to 1e-30), m = 29, 30, 31, large m (up to 500 on the full grid, up to 10000 in the critical regime),
both parities (29/30/31, 60/61, 100/101, 499/500).

A false alarm of my own, for the record: the first version of the scan compared two precisions only at a subset of the points and
reported violations at m = 500, v = 10 m^2 (nu = -9 m^2, outside the range of the chain). This was cancellation in my Frobenius
basis at z = 1 for negative nu (the two terms are about 1e973 while their sum is about 1e471), not a counterexample. The final
script compares two precisions at every point. Its parts `Na` and `Nb` run exactly these points again (m = 500, nu = -9 m^2,
26 values of C, 2200 to 2670 digits, the two precisions agree to more than 1000 digits): all margins are positive, the smallest
are B4: 0.0074, (iii) lower: 0.0073, B3: 0.0075, B1: 0.0076.

## 5. Not verified

* Steps 2-6 and 8 (not my part). I only checked that the consequences of step 7 have the form in which steps 6 and 8 use them.
* Non-integer m (the proofs do not use integrality; no numerical test).
* m > 500 away from the critical regime (m = 1000, 3000, 10000 were tested only at 273 points with small z). The proofs cover all m >= 1.
* The provers' alternative proof of (ii) and their "sharp form" of it; the provers' script `ode_facts.py`.
* The exact thresholds for positivity of g_e and g_o beyond nu = m(m+1) (grid information only).
* Analyticity (a6) rests on a hand argument (locally uniform convergence); it is not a machine check.

## 6. Scripts (all in `code/referee/`; each run takes about one minute, between 25 s and 2 minutes on the shared machine)

| script | what it does | output |
|---|---|---|
| `N1-ode_symbolic.py` | sympy: ODE from the generating function, recurrences, exact identification of g_k (m <= 40), Liouville form, Wronskian, (R), the five derived equations, all values at touching points, expansions at C -> 0 (order z^6) and at C -> 2, algebra of the consequences | 44 checks, `ALL PASS` (about 15 s) |
| `N1-ode_lib.py` | library: b_e, db/dv, d^2b/dv^2 at arbitrary precision (jets in v; series at z = 0 and at z = 1) | no output |
| `N1-ode_validate.py` | validation of the library (exact rationals, mpmath hyp2f1, m = 1 closed form, residuals of the six equations, precision stability, C -> 2) | 14 checks, `ALL PASS`; largest error against exact rationals 1.5e-92 |
| `N1-ode_scan.py PART` | the inequalities of step 7, the two consequences and claim (e). PART = 1a, 1b, ..., 13a, 13b (grid), R1, R2 (random), L1, L2, L3 (m = 1000, 3000, 10000), Na, Nb (m = 500, nu = -9 m^2) | 33 runs, each `NO VIOLATION`; 23,019 points in total |
| `N1-ode_extra.py A` | g_e, g_o against the Liouville lower bounds for nu <= m(m+1) (640 points), Wronskian, 0 < b_o - b_e < 1 (448 points) | `ALL PASS`; Wronskian deviation 2.4e-51 |
| `N1-ode_extra.py B` | nu = m^2: sup_C rho (8m+4)/3; inf_C sigma(C;0); claim (e): the example m = 29, nu = 840, the excess for v -> 0, the case m = 1 | `ALL PASS`; 0.661/0.642/0.604/0.602/0.600; 0.783/0.731/0.548/0.527/0.504 |
| `N1-ode_extra.py C` | information: sign change of g_e, g_o beyond nu = m(m+1) | `ALL PASS`; g_e changes sign between (m+1)^2 -+ 1/4, g_o between (m+2)^2 -+ 1/4 |

The scan logs were written to a scratch directory outside the repository; all runs are deterministic (fixed grids and seeds) and
are reproduced by the commands above. The parts L1-L3, Na and Nb were added to the scan script after the grid and random runs;
these additions do not touch the other parts, and to confirm this the parts 5a, 5b and R1 were run again with the final script
and gave output identical to the earlier logs.
