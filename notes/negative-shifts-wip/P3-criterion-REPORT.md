# REPORT P3-criterion: the Fourier criterion, links (A4), (A5), (A7) of the brief

Author: team member P3. Directory: `<scratch>/shiftwf/P3-criterion/`.
Notation of the brief throughout: m >= 2, n = m+1, a = m/(m+1), and additionally

    delta := 1 - a = 1/(m+1),   t := 1 - x^2,   D := (1 - a x)/t = 1/(1+x) + delta x/t  > 0     (0 < x < 1).

Labels (one per claim, as in the brief): PROVED = complete written argument. EXACT = rests on exact rational arithmetic or rigorous interval
arithmetic done by a named script. Several theorems below have a complete written proof EXCEPT for finitely many explicitly listed exact
computations (positivity of explicit rational polynomials on explicit intervals, evaluation of explicit rational numbers); these are labelled
EXACT, with the words "proof + certificate". NUMERICAL = floating point, never a proof.

No file I read contained instructions directed at me. Nothing outside my directory was written; the repository was not touched.

## 0. Results at a glance

| id | statement | label | where |
|----|-----------|-------|-------|
| R1 | Lemma IF (A4) holds as stated in the brief. Hypotheses actually used: f in C^2[0,1], f(1) = 0, c > 0. Nothing is needed at x = 0; g(1) = -(1-a)F'(1) >= 0 is automatic. | PROVED | Sec. 1 |
| R2 | Identity (A5), for an arbitrary constant c with p := (E - c t/2)/x^2; for c = 2E(0) it is the identity of the brief. | PROVED (by hand; also checked with sympy on generic functions, `a5_identity.py`) | Sec. 2.1 |
| R3 | (N3) implies t e_j/(1 - x^2 e_j) <= e_j(0) <= e_j, e_j <= p_j <= e_j(1+t-e_j)/(1-x^2 e_j), 0 <= eps_j <= e_j(1-e_j); hence Psi >= PSI_min. | PROVED (the implication; (N3) itself is not my task) | Sec. 2.2 |
| R4 | Reduction of (A7): for all J >= 2 and e_j in [emin(x),1], PSI_min >= E Phi(x, emin(x)), where Phi := PSI_min/E at J = 2, e_1 = e_2; equality at J = 2, e_1 = e_2 = emin(x). So (A7) for a given m is EQUIVALENT to a one-variable inequality. | PROVED | Sec. 3.1 |
| R5 | **Theorem A: (A7) is true for every m >= 29, strictly: PSI_min >= 0.0807 E >= 0.0807 for all J >= 2, 0 < x < 1, e_j in [emin(x),1].** Sharp up to 5e-5: for m = 29 the infimum of PSI_min/E lies in [0.0807, 0.08075) (exact); to 10 digits it is 0.0807458676 (numerical), at J = 2, e = (1/2,1/2), x = 0.4552368. | EXACT (proof + certificate: `a7_cert.py` (C1),(C2); independent interval check `a7_iv.py`; hand-checkable certificate in Appendix A) | Sec. 3 |
| R6 | Theorem A': (A7) holds for every m >= 14 (PSI_min >= 0.009 E) and is FALSE for every 2 <= m <= 13 (explicit admissible rational points, J = 2). The smallest m is 14. | EXACT (proof + certificate `a7_cert.py` (C1)-(C3)) | Sec. 3.5, 3.6, 4.2 |
| R7 | kappa(m) := inf PSI_min/E is strictly increasing for m >= 14 and tends to kappa_inf, 0.14876 < kappa_inf < 0.148763; kappa_inf - 40/(m+1) <= kappa(m) < kappa_inf. | EXACT (proof + certificate `a7_cert.py` (C6),(C8)) | Sec. 3.6 |
| R8 | **Theorem D (room in (N2), sharp): with emin = max(1/2, 1/(1 + gamma m t)), the inequality holds for ALL integers m >= 29 if and only if gamma <= gamma^(1)(29) = 1.3550792912846...** (the brief needs gamma_m = 3m/(8m+4) < 0.375). For each single integer m >= 14 the largest admissible gamma is exactly gamma^(1)(m) = 1/(m(1-x0(m)^2)), x0(m) the zero in (0,1) of a - 4x + 4a x^2 + 3x^3 - 4a x^4. | EXACT (proof + certificate `gamma_sharp.py`) | Sec. 4.1 |
| R9a | gamma^(1)(m) = 3/2 - 49/(12m) + O(m^-2). | PROVED | Sec. 4.1, Theorem D(c) |
| R9b | gamma^(1)(m) is strictly increasing for 14 <= m <= 300, and > 10/7 for m >= 301. | EXACT (`gamma_sharp.py`) | Sec. 4.1, Theorem D(b) |
| R9c | gamma^(1)(m) is increasing also for m > 300 (not needed). | NUMERICAL (`room.py`, m <= 10^5, 9 digits) | Sec. 4.1 |
| R10 | Theorems B, C (rational special cases gamma = 5/4 and gamma = 271/200 with explicit positive margins), independent certificates. | EXACT (`a7_cert.py`, `gamma_cert.py`) | Sec. 4.1 |
| R11 | For J >= 3 the bound e_j >= 1/2 alone suffices ((N2) not needed): PSI_min >= 0.139 E for m >= 29, >= 0.011 E for m >= 9; false for m = 8. | EXACT (proof + certificate `a7_cert.py` (C4)) | Sec. 4.3 |
| R12a | c >= 2E(0) is necessary for g' <= 0 near 0; for c = 2E(0) + d the criterion changes by -d (t/(2x)) K. | PROVED | Sec. 1.3(b), 4.4 |
| R12b | For m = 29 the worst case of (A7) lies where K > 0, so no other c gives a better constant; the failures for m <= 13 persist for every c. | EXACT (`a7_cert.py` (C3),(C9)) | Sec. 4.4 |
| R13 | End-to-end test of (A4), (A5), (A7) on the true functions bN (m = 29, six configurations, 30 digits). | NUMERICAL (`chain_check.py`) | Sec. 5.3 |
| R14 | Room in (N1), (N3) (J = 2, m = 29): e >= 0.415 instead of 1/2 would do; eps_j <= 1.248 e_j(1-e_j) would do. | NUMERICAL (`room_extra.py`, grids, 4 digits) | Sec. 4.5 |

Answers to the task in one paragraph. (i) Lemma IF: proved. (ii) Identity and ranges: proved. (iii) (A7) is true for m >= 29 with the
strict lower bound 0.0807 E; nothing has to be repaired. (iv) Room: the constant 3/8 in (N2) can be replaced by any gamma <= 1.35507929
(sharp, exact); the smallest m with the stated emin is 14 (sharp, exact).

Remarks on the numerical statements of the brief: its thresholds "m >= 15 (J = 2), m >= 10 (J = 3)" are not sharp; the exact thresholds are
14 and 9 (the list of m in `crit.py` does not contain 9, 13, 14). The limit value "0.149" is 0.148762.

Not covered here (they are hypotheses of my statements and tasks of other members): (N0)-(N3), Poisson summation (A3) (only a remark in
Sec. 1.3(c)), the bookkeeping (A1), (A2). Within the links (A4), (A5), (A7) I know of no gap.

---------------------------------------------------------------------------------------------------------------------------------------

## 1. Lemma IF (link A4)

### 1.1 Statement

Let 0 <= a < 1 and c > 0. Let F in C^2([0,1]) with F > 0 on [0,1) and F(1) = 0. Put

    f(x) := (1 - a x) F(x),     fhat(s) := int_0^1 f(x) cos(s x) dx  (s real),     g(x) := -f'(x) - c x f(x)   (0 <= x <= 1).

Then g is in C^1([0,1]) and:

 (i)   for every real s:   int_0^1 g(x) sin(s x) dx = s fhat(s) + c fhat'(s);
 (ii)  g(1) = -(1-a) F'(1) >= 0;
 (iii) if g is nonincreasing on (0,1) (equivalently g' <= 0 on (0,1)), then g >= g(1) >= 0 on [0,1] and
       int_0^1 g(x) sin(s x) dx >= 0 for every s > 0;
 (iv)  under the hypothesis of (iii): s -> exp(s^2/(2c)) fhat(s) is nondecreasing on [0, infinity), and
       fhat(s) >= fhat(0) exp(-s^2/(2c)) > 0 for every real s.
       If moreover g' < 0 on (0,1), the inequalities in (iii) and (iv) are strict for s > 0 (resp. s != 0).

### 1.2 Proof   (PROVED)

(i) f is C^1 on [0,1] and f(1) = (1-a) F(1) = 0. Integration by parts:

    int_0^1 f'(x) sin(sx) dx = [f(x) sin(sx)]_0^1 - s int_0^1 f(x) cos(sx) dx = f(1) sin(s) - 0 - s fhat(s) = - s fhat(s).

The boundary term at x = 0 vanishes because sin(0) = 0 (no hypothesis on f(0) is needed); the one at x = 1 vanishes because f(1) = 0
(this IS needed: otherwise the term f(1) sin s of indefinite sign remains). The integrand f(x) cos(sx) is smooth in s and continuous in x
on a compact interval, so fhat is smooth and fhat'(s) = - int_0^1 x f(x) sin(sx) dx (differentiation under the integral). Hence

    int_0^1 g sin(sx) dx = - int_0^1 f' sin(sx) dx - c int_0^1 x f sin(sx) dx = s fhat(s) + c fhat'(s).

(ii) f' = -a F + (1 - a x) F', so f'(1) = -a F(1) + (1-a) F'(1) = (1-a) F'(1) and g(1) = -f'(1) - c f(1) = -(1-a) F'(1).
F'(1) = lim_{x -> 1-} (F(1) - F(x))/(1 - x) = - lim F(x)/(1-x) <= 0 because F > 0 on [0,1). So g(1) >= 0.

(iii) g is continuous on [0,1] and nonincreasing on (0,1), hence nonincreasing on [0,1], so g(x) >= g(1) >= 0. Fix s > 0 and put
G(x) := int_0^x sin(su) du = (1 - cos(sx))/s. Then G >= 0, G(0) = 0, G' = sin(sx), and since g is C^1,

    int_0^1 g(x) sin(sx) dx = [g G]_0^1 - int_0^1 g'(x) G(x) dx = g(1) G(1) + int_0^1 (-g'(x)) G(x) dx >= 0,

because g(1) >= 0, G >= 0 and -g' >= 0. (This is where "nonnegative and nonincreasing" enters: the primitive of the sine is nonnegative.
For a merely monotone bounded g the same follows from the Riemann-Stieltjes form g(1-)G(1) + int_0^1 G d(-g), or from Bonnet's second mean
value theorem: the integral equals g(0+) (1 - cos(s xi))/s for some xi in [0,1].)
If g' < 0 on (0,1), the last integral is > 0, because G > 0 except at isolated points.

(iv) Let h(s) := exp(s^2/(2c)) fhat(s). By (i) and (iii), for s > 0

    h'(s) = exp(s^2/(2c)) ( (s/c) fhat(s) + fhat'(s) ) = (1/c) exp(s^2/(2c)) ( s fhat(s) + c fhat'(s) ) >= 0,

so h(s) >= h(0) = fhat(0) = int_0^1 f dx > 0 (f > 0 on [0,1), as 1 - a x > 0 and F > 0). fhat is even, so the bound holds for all real s. QED

### 1.3 Remarks

(a) Role of the hypotheses. "F > 0 on [0,1), F(1) = 0" is used only for f(1) = 0, g(1) >= 0 and fhat(0) > 0. In the application
F = prod_j F_j is a smooth function of nu = m^2 x^2 on [0, m^2] (this is (N0)), hence a smooth even function of x, so f in C^2[0,1] holds;
g(0) = -f'(0) = a F(0) > 0 (because F'(0) = 0); for J >= 2 at least two factors vanish at x = 1, so F'(1) = 0 and g(1) = 0.

(b) The constant c is forced from below (PROVED). In the application F'(0) = 0 and F'/F = -2xE/t, hence F''(0) = -2E(0) F(0),
f''(0) = F''(0) - 2aF'(0) = -2E(0)F(0), and with g' = -f'' - c (xf)':

    g'(0) = -f''(0) - c f(0) = (2E(0) - c) F(0).

So g' <= 0 near 0 requires c >= 2E(0): the choice c = 2E(0) of the brief is the smallest admissible one, and then g'(0) = 0.
(See Sec. 4.4 for why a larger c does not help.)

(c) Decay, relevant for (A3) (PROVED; (A3) itself is not my link). Two integrations by parts give, for f in C^2[0,1] with f(1) = 0,

    fhat(s) = ( f'(1) cos s - f'(0) - int_0^1 f''(x) cos(sx) dx ) / s^2,   so  |fhat(s)| <= ( |f'(0)| + |f'(1)| + int_0^1 |f''| ) / s^2.

So phi(y) := f(|y|/m) for |y| <= m, phi := 0 otherwise, is continuous with compact support (f(1) = 0; there is a corner at y = 0 since
f'(0) = -aF(0) != 0, which is why the decay is not better than s^-2), and its Fourier transform int phi(y) e^{-i xi y} dy = 2m fhat(m xi)
is O(xi^-2). These are the hypotheses of the classical Poisson summation formula (phi continuous, phi and its transform O((1+|.|)^(-1-eps))),
which gives sum_k f(|k|/m) e^{ik theta} = 2m sum_l fhat(m(theta + 2 pi l)) with absolute convergence, i.e. (A3).

---------------------------------------------------------------------------------------------------------------------------------------

## 2. The identity (A5) and the ranges of p_j, eps_j

### 2.1 The identity   (PROVED by hand; machine check: `a5_identity.py`)

Setting. F > 0 on (0,1), F in C^2. Define E by (log F)' = -2xE/t, i.e. E(x) := -t F'(x)/(2x F(x)). If F = prod_j F_j and
e_j := -t F_j'/(2x F_j), then E = sum_j e_j. (If F_j(x) = G_j(m^2 x^2) and e_j := -(m^2 - nu) d/dnu log G_j at nu = m^2 x^2, then
d/dx log F_j = 2 m^2 x G_j'/G_j = -2 m^2 x e_j/(m^2 - nu) = -2x e_j/t: the two definitions agree; for G_j = 1 - nu/m^2, e_j = 1.)
Let f := (1-ax)F, K := 2ax - 1 + 2x^2 D E, and for a constant c

    p := (E - c t/2)/x^2      (equivalently  c = 2(E - x^2 p)/t),        eps := t E'(x)/(2x) = sum_j eps_j,  eps_j := t e_j'/(2x).

**Claim.** On (0,1):

    (xf)'/F = -K,
    (t/(2x)) ( f''/F - c K ) = a E + x p K - 2 x D (E + eps),
    g' = -f'' - c (xf)' = -F ( f''/F - cK ) = -(2x/t) F [ a E + x p K - 2xD(E + eps) ]          for g := -f' - c x f.

For c = 2E(0) (E continuous at 0): p = (E - tE(0))/x^2 = E(0) + (E - E(0))/x^2 = sum_j [ e_j(0) + (e_j(x) - e_j(0))/x^2 ], the p of the brief.
In particular, for 0 < x < 1:  g'(x) <= 0  <=>  f'' + c(xf)' >= 0  <=>  f''/F - cK >= 0  <=>  Psi := aE + xpK - 2xD(E + eps) >= 0.

**Proof.** (1) f'/F = -a + (1-ax)F'/F = -a - 2x(1-ax)E/t = -a - 2xDE =: u.
(2) (xf)'/F = (1-ax) + x u = 1 - 2ax - 2x^2 DE = -K.
(3) D' = -a/t + 2x(1-ax)/t^2 = -a/t + 2xD/t. So

    u' = -2DE - 2xD'E - 2xDE' = -2DE + 2axE/t - 4x^2 DE/t - 2xDE'.

(4) f' = F u gives f''/F = u' + u F'/F = u' + (a + 2xDE)(2xE/t), hence

    f''/F = 4axE/t + 4x^2 D E^2/t - 4x^2 DE/t - 2DE - 2xDE'.

(5) Multiply by t/(2x), and use tD = 1 - ax (so tDE/x = E/x - aE):

    (t/(2x)) f''/F = 2aE + 2xDE^2 - 2xDE - (E/x - aE) - tDE' = 3aE + 2xDE^2 - 2xDE - E/x - tDE'.

(6) (t/(2x)) c K = (E - x^2 p) K / x = EK/x - xpK, and EK/x = 2aE - E/x + 2xDE^2. Subtracting:

    (t/(2x)) (f''/F - cK) = 3aE + 2xDE^2 - 2xDE - E/x - tDE' - 2aE + E/x - 2xDE^2 + xpK = aE + xpK - 2xDE - tDE'
                          = aE + xpK - 2xD (E + tE'/(2x)).                                                              QED

`a5_identity.py` re-derives all of this with sympy for (1) one generic function F(x) and a symbolic c, (2) J = 3 generic factors
F_1, F_2, F_3 with symbols e_j(0) and c = 2 sum e_j(0), (3) the definition of e_j through nu. Output: every difference simplifies to 0
(`a5_identity.log`). It also confirms the remark of the brief: for all e_j = 1 (p = E, eps = 0) one gets
(aE + xEK - 2xDE)/J = a - 3x + 4ax^2 + 2(J-1)x^3 D.

### 2.2 The ranges   (PROVED, given (N0), (N1), (N3))

Hypotheses on one factor: e = e_j is C^1 on [0,1) as a function of x, 0 < e <= 1, and

    (N3x)    0 <= e'(x) <= 2x e(x)(1 - e(x))/t        (0 < x < 1).

This is (N3) in the variable x: with eps(nu) := -(m^2-nu) d/dnu log G_j and e(x) = eps(m^2 x^2) we have e'(x) = 2 m^2 x eps'(nu), and
(N3) says 0 <= eps' <= eps(1-eps)/v with v = m^2 - nu = m^2 t; multiply by 2 m^2 x. (Smoothness on [0,1), in particular continuity at x = 0,
comes from (N0).) For the factors 1 - x^2: e = 1, e' = 0.

**Claim.** For 0 < x < 1:

    (a)  0 <= eps_j <= e_j (1 - e_j);
    (b)  t e_j/(1 - x^2 e_j) <= e_j(0) <= e_j(x);
    (c)  e_j <= p_j <= e_j (1 + t - e_j)/(1 - x^2 e_j),     p_j := e_j(0) + (e_j(x) - e_j(0))/x^2 = (e_j(x) - t e_j(0))/x^2.

**Proof.** (a) is (N3x) multiplied by t/(2x) > 0. (b) e' >= 0 gives e(0) <= e(x). For the lower bound consider
R(x) := (1 - e(x))/(t e(x)) on [0,1) (e > 0). A direct computation (also checked in `a5_identity.py`, (4a)) gives

    R'(x) = ( 2x e(1-e) - t e' ) / (t e)^2  >= 0     by (N3x).

So R(x) >= R(0) = (1 - e(0))/e(0), i.e. 1/e(0) <= 1 + (1-e)/(te) = (1 - x^2 e)/(t e), i.e. e(0) >= t e/(1 - x^2 e).
(No division by 1 - e occurs, so the case e = 1 needs no separate treatment.)
(c) p_j = (e_j - t e_j(0))/x^2 is decreasing in e_j(0). With e_j(0) <= e_j: p_j >= (e_j - t e_j)/x^2 = e_j. With e_j(0) >= t e_j/(1-x^2 e_j):

    p_j <= ( e_j - t^2 e_j/(1 - x^2 e_j) )/x^2 = e_j (1 - x^2 e_j - t^2)/(x^2 (1 - x^2 e_j)) = e_j (1 + t - e_j)/(1 - x^2 e_j),

since 1 - t^2 - x^2 e_j = x^2 (2 - x^2) - x^2 e_j = x^2 (1 + t - e_j). QED

**Consequence (PROVED).** Summing: E <= p <= Pmax := sum e_j(1+t-e_j)/(1-x^2 e_j) and E <= E + eps <= Q := sum e_j(2-e_j).
Since x > 0, D > 0 and p -> pK is affine (its minimum over [E, Pmax] is at an end point),

    Psi = aE + xpK - 2xD(E + eps) >= aE + x min(EK, Pmax K) - 2xDQ = PSI_min(x; e_1..e_J).

Together with (N1), (N2) (e_j in [emin(x), 1]) this is exactly the reduction of "g' <= 0" to (A7).

---------------------------------------------------------------------------------------------------------------------------------------

## 3. The inequality (A7)

### 3.0 Statement

For 0 < x < 1, J >= 2 and e = (e_1..e_J) in (0,1]^J:

    E = sum e_j,  Q = sum e_j(2-e_j),  Pmax = sum e_j(1+t-e_j)/(1-x^2 e_j),  K = 2ax - 1 + 2x^2 D E,
    PSI_min(x; e) = a E + x min(EK, Pmax K) - 2 x D Q,
    t_m := (8m+4)/(3m^2),     emin(x) := max( 1/2, 1/(1 + 3m^2 t/(8m+4)) ) = max( 1/2, t_m/(t_m + t) ).

**Theorem A.** Let m >= 29 (real). For all J >= 2, all 0 < x < 1 and all e_j in [emin(x), 1]:

    PSI_min(x; e_1..e_J) >= 0.0807 * E >= 0.0807 * J/2 > 0.

**Theorem A'.** Let m >= 14 (real). Under the same conditions PSI_min >= 0.009 * E > 0. For every integer 2 <= m <= 13 the inequality
PSI_min >= 0 is false.

Label of both: EXACT (proof in 3.1-3.5 + the exact computations (C1), (C2), (C3) of `a7_cert.py`). Sharpness: Sec. 3.6.

### 3.1 Reduction to J = 2, e_1 = e_2 = emin(x)   (PROVED)

For e in (0,1] and real J >= 1 put

    rho(e) := (1 + t - e)/(1 - x^2 e),      K_J(e) := 2ax - 1 + 2x^2 D J e,
    Phi_J(x, e) := a - 2xD(2 - e) + x min( K_J(e), rho(e) K_J(e) ).

Facts: rho(e) - 1 = t(1-e)/(1 - x^2 e) >= 0, so rho >= 1; rho'(e) = -t^2/(1-x^2 e)^2 < 0.

**Lemma 3.1 (equalisation).** Let e in (0,1]^J and ebar := E/J. Then PSI_min(x; e) >= J ebar Phi_J(x, ebar) = PSI_min(x; ebar,..,ebar).

Proof. q(e) := e(2-e) and phi(e) := e(1+t-e)/(1-x^2 e) = e rho(e) are concave on [0,1]: q'' = -2, and with u := 1 - x^2 e > 0,
phi = (1 + t^2 - u - t^2/u)/x^4, so phi'' = -2t^2/u^3 < 0. Also phi(e) >= e, hence Pmax >= E > 0. K depends on e only through E.
Case K >= 0: min(EK, Pmax K) = EK, and by Jensen Q = sum q(e_j) <= J q(ebar), so
PSI_min = aE + xEK - 2xDQ >= aE + xEK - 2xD J q(ebar) = J ebar [ a + xK - 2xD(2-ebar) ] = J ebar Phi_J(x, ebar)   (K = K_J(ebar) >= 0).
Case K < 0: min(EK, Pmax K) = Pmax K, and by Jensen Pmax <= J phi(ebar), Q <= J q(ebar); as xK < 0 and -2xD < 0,
PSI_min >= aE + xK J phi(ebar) - 2xD J q(ebar) = J ebar [ a + x rho(ebar) K - 2xD(2-ebar) ] = J ebar Phi_J(x, ebar). In both cases there is
equality when all e_j are equal. QED

(In words: for fixed E both Q and Pmax are largest for equal e_j, and both enter PSI_min with a nonpositive coefficient.)

**Lemma 3.2 (monotonicity in J and e).** For fixed x, Phi_J(x,e) is nondecreasing in J and strictly increasing in e in (0,1].

Proof. For rho >= 1 let mu(K, rho) := min(K, rho K), i.e. K for K >= 0 and rho K for K < 0. It is nondecreasing in K, and nonincreasing in
rho (constant for K >= 0, decreasing for K < 0). K_J(e) is increasing in J and in e (D > 0), and rho(e) is decreasing in e. Hence, for
e < e': mu(K_J(e), rho(e)) <= mu(K_J(e'), rho(e)) <= mu(K_J(e'), rho(e')), and -2xD(2-e) < -2xD(2-e'). Monotonicity in J: only K_J
depends on J. QED

**Corollary 3.3.** Write Phi := Phi_2 (so Phi(x,e) = PSI_min(x; e, e)/(2e)). Let lo(x) in (0,1] be any lower bound. For J >= 2 and
e_j in [lo(x),1] (then ebar is in [lo(x),1]):

    PSI_min(x; e_1..e_J) >= E Phi_J(x, ebar) >= E Phi(x, ebar) >= E Phi(x, lo(x)),

with equality throughout for J = 2, e_1 = e_2 = lo(x). Consequently, for a given m and lo = emin,

    (A7) holds for all J >= 2 and all admissible e   <=>   Phi(x, emin(x)) >= 0 for all 0 < x < 1,

and the infimum of PSI_min/E over the whole admissible domain equals kappa(m) := inf_{0<x<1} Phi(x, emin(x); m).

This settles J -> infinity (monotonicity) and removes all parameters except x and m. Sanity tests of 3.1-3.3 (tests, not proofs): exact
rational arithmetic at 6000 random points, 1326 of them with K < 0 (`a7_cert.py`, (C7)); float64 at 100000 random points (`a7_tests.py`, T1, T2).

### 3.2 The two branches, formulas at e = 1/2, monotonicity in m   (PROVED)

Since x > 0, Phi = min(Phi^+, Phi^-) pointwise, where (J = 2, K = 2ax - 1 + 4x^2 D e)

    Phi^+(x,e) := a - 2xD(2-e) + xK = a(1 + 2x^2) - x + 2xD [ e(1 + 2x^2) - 2 ],
    Phi^-(x,e) := a - 2xD(2-e) + x rho(e) K = Phi^+(x,e) + x (rho(e) - 1) K.

Phi = Phi^+ where K >= 0, Phi = Phi^- where K < 0, and Phi >= kappa <=> (Phi^+ >= kappa and Phi^- >= kappa). At e = 1/2
(rho = (1+2t)/(1+t), K = 2ax - 1 + 2x^2 D), all identities checked symbolically in `a7_algebra.py`:

    Phi^+(x,1/2) = a - 3x + 4ax^2 - x(1-ax)/t = a(1 + 4x^2) - 3x - x/(1+x) - delta x^2/t,
    N^+(x) := t Phi^+(x,1/2) = a - 4x + 4a x^2 + 3x^3 - 4a x^4,
    N^-(x) := t(1+t) Phi^-(x,1/2) = 2a - 9x + 9a x^2 + 14x^3 - 18a x^4 - 6x^5 + 8a x^6.

**Lemma 3.4 (monotonicity in m at e = 1/2).** For fixed 0 <= x < 1, Phi^+(x,1/2) and Phi^-(x,1/2) are affine and strictly decreasing
functions of delta = 1/(m+1). Hence Phi(x,1/2; m) >= Phi(x,1/2; m0) for m >= m0 and every x.

Proof. a = 1 - delta, D = 1/(1+x) + delta x/t, K = 2ax - 1 + 2x^2 D are affine in delta; rho does not depend on delta.

    d Phi^+(x,1/2)/d delta = -(1 + 4x^2) - x^2/t < 0,
    d Phi^-(x,1/2)/d delta = -1 - 2 rho x^2 - (x^2/t)(3 - 2 rho x^2) < 0     (rho = 1 + t/(1+t) <= 3/2 and x^2 < 1, so 2 rho x^2 < 3).  QED

(For e > 2/3 this monotonicity fails near x = 1, where the coefficient e(1+2x^2) - 2 of D in Phi^+ becomes positive; this is why the layer
near x = 1, where emin > 1/2, is treated separately.)

### 3.3 The neighbourhood of x = 1   (PROVED)

To cover Theorems A, A', B at once, let theta > 0 and e_theta(x) := max(1/2, theta/(theta + t)) (the stated emin is theta = t_m; the
family of (iv) is theta = 1/(gamma m)). Region I: t >= theta (e_theta = 1/2). Region II: t < theta (e_theta = theta/(theta+t) > 1/2).
Put r := delta/theta.

**Lemma 3.5 (region II, the boundary layer).** Assume theta <= 1/2 and 4a^2(1 - theta) >= 1. Then for every x with t < theta:

    Phi(x, e_theta(x)) >= 3a - 1 - (3/2) theta - (1 + 2r)(1 + 2 theta)/2.

Proof. In region II, x^2 > 1 - theta, so 4a^2x^2 > 1, 2ax > 1, K > 0 and Phi = Phi^+. Put s := t/theta in (0,1), so e = 1/(1+s), and

    Phi^+ = A + 2xD B,     A := a(1+2x^2) - x,     B := e(1+2x^2) - 2 = e(3 - 2t) - 2 = (1 - 2s - 2t)/(1+s).

(1) A = a(3 - 2t) - sqrt(1-t) >= a(3-2t) - 1 + t/2 = 3a - 1 - (2a - 1/2) t >= 3a - 1 - (3/2) theta      (sqrt(1-t) <= 1 - t/2, 1/4 <= a <= 1, t < theta).
(2) If B >= 0, then Phi^+ >= A and we are done. Let B < 0, i.e. 2s + 2t > 1. With t = theta s and c := 1 + theta:
    |B| = (2cs - 1)/(1+s) > 0, and 2xD = 2x/(1+x) + 2 delta x^2/t <= 1 + 2 delta/t = 1 + 2r/s    (x < 1). So

    2xD|B| <= W(s) := (1 + 2r/s)(2cs - 1)/(1+s) = (s + 2r)(2cs - 1)/(s(1+s)).

(3) W is increasing on (0,1]: W'(s) = [ (2c + 1 - 4rc) s^2 + 4rs + 2r ] / (s(1+s))^2, and the bracket P(s) is positive on [0,1]: if
    2c+1-4rc >= 0 all its terms are >= 0 and P(0) = 2r > 0; otherwise P is concave with P(0) = 2r > 0 and
    P(1) = 2c + 1 + 2r(3 - 2c) > 0 (c <= 3/2). Hence W(s) <= W(1) = (1+2r)(2c-1)/2 = (1+2r)(1+2 theta)/2.
(4) Phi^+ = A - 2xD|B| >= 3a - 1 - (3/2) theta - (1+2r)(1+2 theta)/2. QED

So the growth of D ~ delta/t in the layer t ~ 1/m is harmless: it is multiplied by B, which is positive for t < theta/(2(1+theta)) and
bounded on the rest of the layer, where delta/t <= 2(1+theta) r is bounded.

**Lemma 3.6 (region I near x = 1).** Let 0 < X < 1 with 2aX >= 1. For X <= x < 1 with t >= theta:

    Phi(x, 1/2) = Phi^+(x,1/2) >= a(1 + 4x^2) - 3x - x/(1+x) - r x^2.

Proof. K = 2ax - 1 + 2x^2 D >= 2aX - 1 >= 0, so Phi = Phi^+; and delta x^2/t <= delta x^2/theta = r x^2. QED

### 3.4 The compact part   (EXACT)

**Lemma 3.7 (EXACT: `a7_cert.py` (C1), (C6); `gamma_cert.py`; independently `a7_iv.py`).** For 0 <= x <= 24/25:

    a = 29/30:   Phi^+(x,1/2) > 807/10000  and  Phi^-(x,1/2) > 807/10000,
    a = 14/15:   Phi^+(x,1/2) > 9/1000     and  Phi^-(x,1/2) > 9/1000,
    a = 1:       Phi^+(x,1/2) > 0.14876    and  Phi^-(x,1/2) > 0.14876,

and for a = 60/61 and 0 <= x <= 49/50: Phi^+(x,1/2) > 1/10 and Phi^-(x,1/2) > 1/10 (used only in Sec. 4.1).

What is computed: with kappa0 the constant on the right, the polynomials N^+(x) - kappa0 (1-x^2) (degree 4) and
N^-(x) - kappa0 (1-x^2)(2-x^2) (degree 6), with rational coefficients, are shown to be > 0 on the closed interval, each in three independent
exact ways: (i) Sturm sequence in exact rational arithmetic (own implementation; positive end values, zero roots inside), (ii) sympy's
exact real-root count, (iii) a Bernstein certificate (a subdivision of the interval into rational pieces on each of which all Bernstein
coefficients are positive). The polynomials are built by polynomial arithmetic from the definition of PSI_min and compared with the
definition at 4000 random rational points ((C0)). `a7_iv.py` certifies the first two lines (with 0.08 and 0.009 in place of the constants)
directly from the definition of PSI_min(x; 1/2, 1/2), including the min, by interval arithmetic with adaptive bisection on [0, 0.9601]
(mpmath.iv, 80 bits; 619 resp. 1355 boxes). A certificate for a = 29/30 that can be checked by hand is in Appendix A.

The point x = 0 is included: N^+(0) = a, N^-(0) = 2a, i.e. Phi^+ and Phi^- tend to a as x -> 0.

### 3.5 Proof of Theorems A and A'

**Proposition 3.8 (master statement; PROVED).** Let m0 >= 2, a0 := m0/(m0+1), gbar > 0, 0 < X < 1, kappa0 > 0, and let m -> theta(m) > 0 be
nonincreasing on [m0, infinity) with delta/theta(m) <= gbar for m >= m0; theta0 := theta(m0). Assume

    (H1)  Phi^+(x,1/2; m0) > kappa0 and Phi^-(x,1/2; m0) > kappa0 for 0 <= x <= X;
    (H2)  2 a0 X >= 1;
    (H3)  (8a0 - 2gbar) X - 3 - 1/(1+X)^2 > 0   and   qX := a0(1 + 4X^2) - 3X - X/(1+X) - gbar X^2 > 0;
    (H4)  theta0 <= 1/2   and   4 a0^2 (1 - theta0) >= 1;
    (H5)  beta := 3a0 - 1 - (3/2) theta0 - (1 + 2gbar)(1 + 2 theta0)/2 > 0.

Then for every real m >= m0 and every 0 < x < 1:   Phi(x, e_{theta(m)}(x); m) >= min(kappa0, qX, beta) > 0.

Proof. Let m >= m0; then a >= a0, theta := theta(m) <= theta0, r = delta/theta <= gbar.
Region II (t < theta): theta <= 1/2 and 4a^2(1-theta) >= 4a0^2(1-theta0) >= 1, so Lemma 3.5 gives
Phi >= 3a - 1 - (3/2)theta - (1+2r)(1+2theta)/2 >= beta (the bound is increasing in a and decreasing in theta and r).
Region I (t >= theta, e = 1/2), x <= X: Phi(x,1/2; m) >= Phi(x,1/2; m0) > kappa0 by Lemma 3.4 and (H1).
Region I, x >= X: 2aX >= 1, so by Lemma 3.6, Phi >= a(1+4x^2) - 3x - x/(1+x) - r x^2 >= q(x) := a0(1+4x^2) - 3x - x/(1+x) - gbar x^2.
By (H3), 8a0 - 2gbar > 0 and q'(x) = (8a0 - 2gbar)x - 3 - 1/(1+x)^2 >= (8a0 - 2gbar)X - 3 - 1/(1+X)^2 > 0 on [X,1], so q(x) >= q(X) = qX. QED

**Proof of Theorem A.** theta(m) = t_m = 8/(3m) + 4/(3m^2) is decreasing, and delta/t_m = 3m^2/((m+1)(8m+4)) = 3/8 - 3(3m+1)/(2(m+1)(8m+4)) < 3/8.
Take m0 = 29, gbar = 3/8, X = 24/25, kappa0 = 807/10000. (H1) is Lemma 3.7. The remaining hypotheses are explicit rational numbers
(evaluated exactly in `a7_cert.py` (C2)): 2a0X = 1.856; (8a0 - 2gbar)X - 3 - (1+X)^-2 = 3.4437; qX = 748589/918750 = 0.814791;
theta0 = 236/2523 = 0.093539; 4a0^2(1-theta0) = 3.3881; beta = 72763/100920 = 0.720997. So Phi(x, emin(x); m) >= 0.0807 for all m >= 29,
and Corollary 3.3 gives PSI_min >= 0.0807 E. Finally E >= J emin >= J/2. QED

**Proof of Theorem A' (positive part).** Same with m0 = 14, kappa0 = 9/1000: 2a0X = 1.792; 3.1877; qX = 302534/459375 = 0.658577;
theta0 = 29/147 = 0.197279; 4a0^2(1-theta0) = 2.7970; beta = 1669/5880 = 0.283844. QED   (The negative part is in 3.6.)

Where the four limits of the task are handled: x -> 0: the certificate interval is closed at 0 (Phi -> a); x -> 1: Lemma 3.5 (the layer
t < t_m, uniform bound beta) and Lemma 3.6 (t >= t_m); J -> infinity: Lemma 3.2; m -> infinity: Lemma 3.4 on [0,X] and the explicit
monotone bounds of Lemmas 3.5, 3.6. The "remaining compact region" is x in [0, 24/25] for the single value m = m0, e_1 = e_2 = 1/2, J = 2.

### 3.6 Sharpness, failure for m <= 13, the limit m -> infinity

**Sharp constants (EXACT upper bounds, NUMERICAL digits).** kappa(29) <= Phi(569/1250, 1/2; 29) = 0.08074587 < 0.08075, and kappa(29) >= 0.0807
(Theorem A). To 10 digits kappa(29) = 0.0807458676 at x = 0.4552368 (K > 0 there). Likewise 0.009 <= kappa(14) < 0.0092;
kappa(14) = 0.0091857876 at x = 0.4774445.

**Failure for 2 <= m <= 13 (EXACT, `a7_cert.py` (C3)).** PSI_min(x; e, e) < 0 at the admissible point e = emin(x), J = 2:

      m:        2        3        4        5        6        7        8        9       10       11       12       13
      x:      13/25   53/100   27/50   57/100   27/50   53/100   51/100    1/2      1/2    49/100   12/25    12/25
      PSI_min: -0.4971  -0.3730  -0.3089  -0.2369  -0.1725  -0.1271  -0.0931  -1/15   -1/22   -0.0282  -0.0136  -821/601250

(for m >= 5 these points have emin = 1/2; exact fractions are in `a7_cert.log`; K > 0 at each of these points). m = 13 fails by 0.0014 only.

**Proposition 3.9 (EXACT: proof + `a7_cert.py` (C6), (C8)).** Let kappa_inf := min over [0, 24/25] of Phi(x,1/2) at a = 1. Then
0.14876 < kappa_inf < 0.148763, and for every real m >= 14:

    kappa(m) = min_{0 <= x <= 24/25} Phi(x,1/2; m),     kappa is strictly increasing in m,     kappa_inf - 40/(m+1) <= kappa(m) < kappa_inf.

Proof. Enclosure of kappa_inf: Lemma 3.7 (a = 1) and Phi(1089/2500, 1/2; a = 1) = 0.148762302 < 0.148763. Write
ktilde(m) := min_{[0,24/25]} Phi(.,1/2; m) (the function is continuous on [0,24/25]). By Lemma 3.4, ktilde is strictly increasing in m
(if x' is a minimiser for m' > m, then ktilde(m') = Phi(x',1/2;m') > Phi(x',1/2;m) >= ktilde(m)), and ktilde(m) < kappa_inf (take a
minimiser of the a = 1 function). In particular ktilde(m) < 0.148763. Let m >= 14. By the proof of Proposition 3.8 with m0 = 14,
Phi(x, emin(x); m) >= min(qX, beta) > 0.28 on region II and on {t >= t_m, x >= 24/25}; so kappa(m) is the minimum of Phi(.,1/2;m) over
{x <= 24/25, t >= t_m}, a set that contains x = 1089/2500, hence kappa(m) < 0.148763. The remaining points {x <= 24/25, t < t_m} lie in
[89/100, 24/25] ((89/100)^2 <= 1 - t_14 <= 1 - t_m), where Phi(x,1/2;m) >= Phi(x,1/2;14) > 0.148763 by Lemma 3.4 and the exact check (C8).
Hence kappa(m) = ktilde(m). Finally, on [0, 24/25] the slopes of Lemma 3.4 satisfy |d Phi^+/d delta| <= 5 + x^2/t <= 16.8 and
|d Phi^-/d delta| <= 4 + 3x^2/t <= 39.3 (x^2/t <= 576/49), so Phi(x,1/2;m) >= Phi(x,1/2; a=1) - 40 delta. QED

NUMERICAL values (`room.py`): kappa(m) = 0.0092 (14), 0.0506 (20), 0.0807 (29), 0.0993 (40), 0.1289 (100), 0.1468 (1000);
kappa_inf = 0.1487622917, attained at the root x = 0.4356477 of 8x^3 + 13x^2 + 2x - 4, where Phi^+(x,1/2)|_{a=1} = (1 - 3x + x^2 + 4x^3)/(1+x).

Remark (boundary layer profile, not used). For s = t/t_m fixed and m -> infinity, Phi -> 2 + (4s+3)(1-2s)/(4s(1+s)) >= 9/8 for s <= 1 and
Phi -> 3/2 - 3/(8s) for s >= 1. NUMERICAL: the minimum over region II is 0.80 for m = 29 and tends to 1.125 (`a7_tests.py`, T4).

---------------------------------------------------------------------------------------------------------------------------------------

## 4. How much room there is

### 4.1 The constant gamma in emin = max(1/2, 1/(1 + gamma m t))

Write emin_gamma(x) := max(1/2, 1/(1 + gamma m t)) = e_theta(x) with theta = 1/(gamma m), and (A7)_gamma for the statement
"PSI_min >= 0 for all J >= 2, 0 < x < 1, e_j in [emin_gamma(x), 1]" (for a given m). The stated emin is gamma = gamma_m := 3m/(8m+4) < 3/8.
By Corollary 3.3, (A7)_gamma <=> Phi(x, emin_gamma(x); m) >= 0 for all x. Since Phi is increasing in e (Lemma 3.2) and emin_gamma decreases
when gamma increases, (A7)_gamma implies (A7)_gamma' for every gamma' < gamma. Here r = delta/theta = gamma a < gamma.

**Theorem B (EXACT: proof + `a7_cert.py`).** For every real m >= 29, (A7)_gamma holds with gamma = 5/4: PSI_min >= 0.0083 E > 0.
Proof. Proposition 3.8 with m0 = 29, theta(m) = 1/(gamma m), gbar = 5/4, X = 24/25, kappa0 = 807/10000; (H1) is Lemma 3.7; the other
hypotheses: 2a0X = 1.856; (8a0 - 2gbar)X - 3 - (1+X)^-2 = 1.7637; qX = 7709/918750 = 0.008391; theta0 = 4/145;
4a0^2(1-theta0) = 3.6347; beta = 7/580 = 0.012069. QED
(The true minimum for gamma = 5/4, m = 29 is still 0.0807, at x = 0.455; the small constants come from the crude bounds near x = 1.)

**The zero x0(m) (PROVED).** For a in [14/15, 1) the quartic N^+(x) = a - 4x + 4a x^2 + 3x^3 - 4a x^4 = t Phi^+(x,1/2) is strictly
decreasing on [24/25, 1] (N^+'(x) = -4 + 8ax + 9x^2 - 16a x^3 <= -4 + 8 + 9 - 16 (14/15)(24/25)^3 = -0.2121), N^+(24/25) >= 0.0172 > 0
(affine in a, value at a = 14/15) and N^+(1) = a - 1 < 0. So N^+ has exactly one zero x0(m) in [24/25, 1), N^+ > 0 on [24/25, x0) and
N^+ < 0 on (x0, 1]. (By Lemma 3.7 and Lemma 3.4, N^+ > 0 on [0, 24/25] for m >= 14, so x0 is the only zero in (0,1).) Put

    theta*(m) := 1 - x0(m)^2,        gamma^(1)(m) := 1/(m theta*(m)).

**Proposition 4.1 (upper bound; PROVED).** Let m >= 14. If gamma > gamma^(1)(m), then (A7)_gamma is false for this m.
Proof. theta = 1/(gamma m) < theta*, so there are x in (x0, 1) with t >= theta. There emin_gamma = 1/2, the point e = (1/2,1/2) is admissible,
and PSI_min(x; 1/2, 1/2) = Phi(x,1/2) <= Phi^+(x,1/2) = N^+(x)/t < 0. QED
Explicit exact violations for m = 29 (`a7_cert.py` (C5)): gamma = 1.3551 at x = 0.987194495; gamma = 1.36 at x = 0.98722; gamma = 3/2 at x = 0.988.

**Theorem D (sharp constant; EXACT: proof + `gamma_sharp.py`).**
(a) For every integer m >= 14 (and every real m >= 301): (A7)_gamma holds for this m if and only if gamma <= gamma^(1)(m).
    For gamma = gamma^(1)(m) there is equality PSI_min = 0 at x = x0(m), J = 2, e = (1/2, 1/2); for gamma < gamma^(1)(m), PSI_min > 0.
(b) gamma^(1)(m) is strictly increasing for 14 <= m <= 300, and gamma^(1)(m) > 10/7 for m >= 301. Consequently

        (A7)_gamma holds for all integers m >= 29   <=>   gamma <= gamma^(1)(29),      1.3550792912846 <= gamma^(1)(29) <= 1.3550792912847,

    where x0(29) = 0.987194488817284... is the zero in (0,1) of 29/30 - 4x + (58/15)x^2 + 3x^3 - (58/15)x^4.
(c) (PROVED) gamma^(1)(m) = 3/2 - 49/(12m) + O(m^-2) as m -> infinity.

Proof. (a) "only if" is Proposition 4.1. For "if" it suffices, by monotonicity in gamma, to take gamma = gamma^(1)(m), i.e. theta = theta*.
Region I is then (0, x0], region II is (x0, 1). We need Phi(x, e_theta*(x); m) >= 0 on both.
Linear form in theta (checked symbolically, `a7_algebra.py` (4.1a,b)): for e = theta/(theta + t),

    t (theta + t) Phi^+(x, e) = P0(x) + theta P1(x),    P0 := A t^2 - 4x(1-ax) t,   P1 := A t + 2x(1-ax)(2x^2 - 1),   A := a(1+2x^2) - x,
    P0(y) + (1 - y^2) P1(y) = 2 (1 - y^2) N^+(y)        (the junction t = theta, where e = 1/2).

Let R(x) := P0(x) + theta* P1(x). By the second identity R(x0) = 2 theta* N^+(x0) = 0. The following six facts imply the claim:
  (1) N^+ has exactly one zero x0 in (0,1) and N^+ > 0 on [0, x0);
  (2) an enclosure lo <= x0 <= hi;
  (3) N^- > 0 on [0, hi]   [with (1): Phi(x,1/2) = min(N^+/t, N^-/(t(1+t))) >= 0 on region I, with equality only at x0];
  (4) 2 a lo >= 1           [so K > 0 on region II and Phi = Phi^+ = R/(t(theta*+t)) there];
  (5) R(x0) = 0             [the identity above];
  (6) P0' + theta P1' > 0 on [lo, 1] for theta = 1 - hi^2 and for theta = 1 - lo^2
                            [the expression is affine in theta and theta* lies between the two values, so R' > 0 on [x0, 1], hence R > 0 on (x0, 1]].
For each integer 14 <= m <= 300, `gamma_sharp.py` (Part 1) certifies (1)-(6) in exact rational arithmetic with hi - lo = 10^-15
((1) by Sturm and by sympy's root count, (3) and (6) by Sturm + sympy + Bernstein as in Lemma 3.7).
For real m >= 301, i.e. 0 < delta <= 1/302 (Part 4 of the script): substitute x = 1 - delta xi, a = 1 - delta, theta = delta tau. Then

    N^+(x)/delta = n1(xi, delta) := 3 xi - 1 - delta(11 xi^2 + 8 xi) + delta^2 (13 xi^3 + 20 xi^2) - delta^3 (4 xi^4 + 16 xi^3) + 4 delta^4 xi^4,
    (P0' + theta P1')(x)/delta = G1(xi, delta, tau),   a polynomial with G1(xi, 0, tau) = 8 - 6 tau.

A polynomial in nonnegative variables is bounded below on a box by taking the lower ends in the monomials with positive coefficient and
the upper ends in those with negative coefficient ("box bound"). The script evaluates these bounds exactly:
(U1) n1(1/3, delta) = delta n2(delta) with n2 <= -3.87 < 0, and n1(7/20, delta) >= 0.036 > 0 on [0, 1/302]; since N^+ is decreasing on
[24/25, 1] this gives 1 - (7/20) delta < x0 < 1 - delta/3, i.e. xi0 := (1 - x0)/delta in (1/3, 7/20); (U2) tau* := theta*/delta =
2 xi0 - delta xi0^2 lies in [tau_a, tau_b] := [2/3 - (1/302)(7/20)^2, 7/10]; (U3) G1 >= 3.98 for tau = tau_a and G1 >= 3.78 for tau = tau_b
on the box 0 <= xi <= 7/20, 0 <= delta <= 1/302; as G1 is affine in tau, R' = delta G1(xi, delta, tau*) > 0 on [1 - (7/20) delta, 1],
which contains [x0, 1]: this is (6). (1) was shown above; (4): 2ax >= 2 (14/15)(24/25) > 1 for x >= 24/25; (3): on [0, 24/25],
Phi^-(x,1/2;m) > 0 by Lemma 3.7 (a = 14/15) and Lemma 3.4; on [24/25, x0], K >= 0, so Phi = Phi^+ = N^+/t >= 0.
Strictness for gamma < gamma^(1)(m): on region I of gamma we have x < x0 and Phi(x,1/2) > 0; on region II of gamma, emin_gamma(x) is
strictly larger than e_theta*(x) and Phi is strictly increasing in e.
(b) The enclosures of Part 1 are compared exactly (gamma^(1)(m)_upper < gamma^(1)(m+1)_lower for 14 <= m < 300). For m >= 301:
gamma^(1)(m) = (m+1)/(m tau*) > 1/tau_b = 10/7 = 1.4286 > gamma^(1)(29). So inf over integers m >= 29 of gamma^(1)(m) is gamma^(1)(29), attained
at m = 29, and (a) gives the equivalence.
(c) N^+ is a polynomial in (x, delta) with N^+ = 0, dN^+/dx = -3, dN^+/d delta = -1 at (x, delta) = (1, 0). By the implicit function
theorem there is a unique analytic branch of zeros x(delta) near 1; it lies in [24/25, 1) for small delta > 0, hence it is x0. Inserting
y = 1 - x = delta/3 + (35/27) delta^2 + O(delta^3) (the coefficients are verified in `a7_algebra.py` (4.1d)) gives theta* = 2y - y^2 =
(2/3) delta + (67/27) delta^2 + O(delta^3), m theta* = 2/3 + (49/27) delta + O(delta^2) (m = 1/delta - 1), and
gamma^(1) = 3/2 - (49/12) delta + O(delta^2) = 3/2 - 49/(12m) + O(m^-2) ((4.1e)). QED

Checks of Theorem D by other means. Part 2 of `gamma_sharp.py` (EXACT) re-proves (A7)_gamma for gamma = 13551/10000 > gamma^(1)(29) and all
real m >= 60 through Proposition 3.8 (m0 = 60, X = 49/50, kappa0 = 1/10: qX = 0.025842, beta = 0.031638), i.e. by the cruder argument of
Theorems A, B, without the per-m certificates. `gamma_num.py` (NUMERICAL, mpmath 40 digits, own evaluation of PSI_min/E): for
m = 14, 29, 59, 300, 301, 1000, 10^4, 10^6 the minimum over fine grids of Phi(x, emin_gamma(x); m) is +1.0e-8 ... +1.5e-8 for
gamma = gamma^(1)(m)(1 - 10^-8) and -1.0e-8 ... -1.5e-8 for gamma = gamma^(1)(m)(1 + 10^-8). `room.py` (NUMERICAL): bisection in gamma on grids
reproduces gamma^(1)(m) for 14 <= m <= 10^5 within the grid resolution 2e-5; gamma^(1)(m) = 1.1873 (m = 14), 1.3551 (29), 1.3958 (40),
1.4589 (100), 1.4959 (1000); m(3/2 - gamma^(1)(m)) -> 4.0833 = 49/12. That gamma^(1)(m) is increasing also for m > 300 is NUMERICAL only
(not needed for (b)).

**Theorem C (special case with an independent certificate; EXACT, `gamma_cert.py`).** For gamma = 271/200 = 1.355 and every integer m >= 29,
PSI_min > 0. This follows from Theorem D; `gamma_cert.py` proves it independently: for 29 <= m <= 59 one exact certificate per m (region I:
N^+, N^- > 0 on [0, xr]; region II: 2 a xl >= 1 and P0 + theta P1 > 0 on [xl, 1]; xl <= sqrt(1-theta) <= xr, xr - xl = 10^-12), and for
m >= 60 Proposition 3.8 with m0 = 60, gbar = 271/200, X = 49/50, kappa0 = 1/10 (qX = 0.025938, beta = 0.031736). For m = 29 the margins
are tiny (N^+(xr) = 1.9e-6), as they must be.

**Meaning for (N2) (immediate consequences of Theorem D, same label EXACT; the last item is a heuristic remark).** With v = m^2 t:
 * any bound 1/e - 1 <= gamma v/m with gamma <= 1.35507 suffices for all integers m >= 29. The brief asks for gamma_m < 3/8, and its observed worst
   ratio 0.652 corresponds to gamma about 0.24: the room is a factor 3.6 (5.5 against the observed value).
 * (N2) is only used for t < 1/(gamma m), i.e. v < m/gamma = 0.738 m (elsewhere emin = 1/2 is (N1)).
 * a linear bound is enough: if e >= max(1/2, 1 - 0.677 v/m), then e >= emin_gamma with gamma = 1.354
   (for u = v/m <= 1/gamma: (1 - (gamma/2) u)(1 + gamma u) - 1 = (gamma/2) u (1 - gamma u) >= 0).
 * the limit 3/2 is explained by the layer profile: for s = gamma m t fixed and m -> infinity, Phi -> 3/2 - gamma/s for s >= 1 and
   2 + (s + 2 gamma)(1 - 2s)/(s(1+s)) for s <= 1; at gamma = 3/2 the latter equals 3(1-s)/(s(1+s)) >= 0.

### 4.2 The smallest m

(EXACT: Theorem A' + the table of 3.6.) With the stated emin, (A7) holds for all J >= 2 exactly for m >= 14. The worst case is always J = 2
(Lemma 3.2). In terms of Theorem D: the stated gamma_m = 3m/(8m+4) is far below gamma^(1)(m) for m >= 14 (gamma^(1)(14) = 1.187), so for
m >= 14 the binding point is not near x = 1 but at x = 0.46 ... 0.48, e = (1/2,1/2), in region I, where (N2) does not act. For m = 13 the
failing point x = 12/25 has t = 0.77, far outside the layer t < t_13 = 0.21; (N2) would reach it only with gamma < 0.1, while the best
constant observed in the brief is about 0.24. So the threshold m = 14 is governed by the bound e >= 1/2 of (N1) and by the ranges derived
from (N3) (Sec. 4.5), not by (N2).

### 4.3 J >= 3 does not need (N2)

**Proposition 4.3 (EXACT: proof + `a7_cert.py` (C4)).** Let J >= 3 and e_j in [1/2, 1] (no other restriction). Then PSI_min >= 0.139 E for
m >= 29 and PSI_min >= 0.011 E for m >= 9. For m = 8 it is false (J = 3, e = (1/2,1/2,1/2), x = 9/20: PSI_min = -1/60).
Proof. By Lemma 3.1, Lemma 3.2 and Corollary 3.3 with lo = 1/2 and J >= 3: PSI_min >= E Phi_3(x,1/2), and Phi_3 = min(Phi_3^+, Phi_3^-) with
(K_3 = 2ax - 1 + 3x^2 D, rho = (1+2t)/(1+t), 1 - rho x^2 = 2t^2/(1+t))

    Phi_3^+(x,1/2) = a - 3xD + x K_3 = a - x + 2ax^2 - 3x t D = a - 4x + 5ax^2 = 5a(x - 2/(5a))^2 + a - 4/(5a),
    Phi_3^-(x,1/2) = a - 3xD + x rho K_3 = a + x rho (2ax - 1) - 3xD(1 - rho x^2),     (1+t) Phi_3^- = 2a - 9x + 11a x^2 + 8x^3 - 10a x^4.

(The factor t D = 1 - ax has no singularity at x = 1: for J = 3 the pole of D cancels at e = 1/2.) Both are decreasing in delta:
d Phi_3^+/d delta = -(1+5x^2), d Phi_3^-/d delta = -1 - 2 rho x^2 - (3x^2/t)(1 - rho x^2) < 0. So it suffices to take m = m0, and `a7_cert.py` (C4)
certifies Phi_3^+(x,1/2) and Phi_3^-(x,1/2) > 11/1000 on [0,1] for m0 = 9 and > 139/1000 for m0 = 29 (a - 4/(5a) = 1/90 resp. 121/870 = 0.139080). QED

Consequences. Only even J occur in (A1) (J = 2i), so (N2) is needed for the single term J = 2 (the term Lambda_k^2/2 of cosh), and there only
in the layer t < 0.738/m. With e >= 1/2 alone the case J = 2 fails for every m (PSI_min -> -infinity as x -> 1), as the brief says.
NUMERICAL (`room.py`, grids): thresholds in m for other J with emin = 1/2: J = 4: m >= 7; J = 5, 6: m >= 5; J = 8: m >= 4.

### 4.4 The constant c cannot be improved

(PROVED) By 1.3(b), c >= c0 := 2E(0) is necessary. For c = c0 + d the identity of 2.1 gives p_c = p_{c0} - d t/(2x^2), hence

    Psi_c = Psi_{c0} - d (t/(2x)) K,      and the lower bound becomes      PSI_min - d (t/(2x)) K.

So d > 0 lowers the criterion wherever K > 0 and raises it only where K < 0.
(EXACT, `a7_cert.py` (C9), (C3)) For m = 29, J = 2, e = (1/2,1/2): K > 0 on [2/5, 1) and Phi = Phi^- > 9/100 on the set where K <= 0. Since
kappa(29) < 0.08075, every minimiser of Phi(x, emin(x); 29) lies where K > 0, so for every d > 0 the worst-case constant is strictly smaller
than kappa(29). For 2 <= m <= 13, K > 0 at the failing points listed in 3.6, so the lower bound stays negative there for every c >= c0:
the failure of the criterion (A7) for m <= 13 cannot be repaired by changing c (this says nothing about the sign of fhat itself for those m).
None of this is needed for m >= 29, where nothing has to be repaired.

### 4.5 Room in (N1) and (N3)   (NUMERICAL, `room_extra.py`, float64 grids of 4e5 points, 4 digits)

The reduction lemmas stay valid if the lower bound 1/2 is replaced by any elow (Corollary 3.3 is stated for a general lower bound), and if Q
is replaced by Q_lam := E + lam sum e_j(1-e_j) (concave in each e_j; Phi_J changes by -2xD(lam-1)(1-e), still increasing in e). For J = 2:
 * (N1): with emin = max(elow, t_m/(t_m+t)) the inequality still holds for elow >= 0.415 (m = 29), 0.394 (m = 40), 0.359 (m = 100), 0.334 (m -> infinity).
 * (N3): with eps_j <= lam e_j(1-e_j) (range of p_j unchanged) it holds for lam <= 1.248 (m = 29), 1.309 (40), 1.410 (100), 1.480 (infinity).
 * the upper end Pmax of the range of p is used only where K < 0 (x < 0.398 for m = 29, where Phi >= 0.094); the lower end p >= E
   (i.e. e_j nondecreasing) is used where K > 0.

---------------------------------------------------------------------------------------------------------------------------------------

## 5. What the chain gets

### 5.1 Assembled statement   (conditional on (N0)-(N3); the implication is EXACT in the sense of Sec. 0: proof + certificates of Theorem A / D)

Let m >= 29, J >= 2, and let F = prod_{j=1}^J F_j on [0,1], each F_j either 1 - x^2 or bN(C_j; m^2 x^2) with 0 < C_j < 2. Assume (N0), (N1),
(N3) for the factors bN and, if J = 2, (N2) in the weak form 1/e - 1 <= 1.355 v/m (the form of the brief, 3v/(8m+4), is stronger).
Let f = (1-ax)F, E = sum e_j, c = 2E(0), g = -f' - c x f. Then for 0 < x < 1

    g'(x) = -(2x/t) F(x) Psi(x) < 0,        g(1) = 0,        and with the (N2) of the brief:  Psi >= PSI_min >= 0.0807 E,

and by Lemma IF

    fhat(s) = int_0^1 f(x) cos(sx) dx >= fhat(0) exp(-s^2/(4E(0))) >= fhat(0) exp(-s^2/(2J)) > 0     for all real s   (J/2 <= E(0) <= J),

with strict inequality for s != 0.
Proof. Sec. 2.1 (identity), Sec. 2.2 (Psi >= PSI_min, using (N1), (N3)), Theorem A resp. Theorem D/C and Proposition 4.3 (PSI_min > 0),
Lemma IF with F in C^2[0,1], F > 0 on [0,1), F(1) = 0 (from (N0) and bN(C; m^2) = 0); F'(1) = 0 because at least two factors vanish at x = 1. QED

### 5.2 What exactly is used from (N0)-(N3)

(N0): each F_j is smooth on [0,1] as a function of x (smooth in nu on [0, m^2]), positive on [0,1), F_j(1) = 0.
(N1): 1/2 <= e_j <= 1 on [0,1) (including x = 0).
(N2): only for J = 2, only for t < 0.738/m, and only in the form e >= 1/(1 + gamma m t) with some gamma <= 1.355.
(N3): in the form (N3x) of Sec. 2.2 on (0,1): the upper bound gives eps_j <= e_j(1-e_j) and the upper end of p_j; the lower bound e_j' >= 0
gives eps_j >= 0 and p_j >= e_j.

### 5.3 Numerical end-to-end check   (NUMERICAL, `chain_check.py`, mpmath 30 digits)

m = 29; factor lists C = (0.745, 0.745), (0.3, 1.9), (1-x^2, 1.2), (1-x^2, 1-x^2), (0.05, 1.0), (0.1, 0.9, 1.5, 1.99); 42 points x in
(0,1) including 0.005 and 0.999. Left side of (A5) (f'' by numerical differentiation of f) and right side (from e_j, e_j', e_j(0)) agree
to relative 1e-28. At all points: 1/2 <= e_j <= 1, e_j >= emin(x), 0 <= eps_j <= e_j(1-e_j), e_j <= p_j <= e_j(1+t-e_j)/(1-x^2 e_j),
Psi >= PSI_min, and PSI_min/E >= 0.235 (the bound 0.0807 is attained only for e_j = 1/2, which true factors do not reach simultaneously).
Lemma IF: for F = (1-x^2)^2 (c = 4, s <= 20) and F = bN(0.745;.)^2 (c = 2.6844, s <= 12): s fhat + c fhat' >= 0, exp(s^2/(2c)) fhat(s) is
nondecreasing, and int g sin(sx) dx = s fhat + c fhat' to working precision. This tests (N1)-(N3) only at these points and proves nothing.

---------------------------------------------------------------------------------------------------------------------------------------

## 6. Files (all in this directory; logs are the saved outputs)

| file | kind | content | CPU time |
|------|------|---------|----------|
| `REPORT.md` | | this report | |
| `a5_identity.py`, `.log` | exact symbolic (sympy) | identity (A5) for generic functions and arbitrary c; algebra of the ranges (Sec. 2) | 2 s |
| `a7_algebra.py`, `.log` | exact symbolic (sympy) | every algebraic identity used in Sec. 3 and 4 (37 checks) | 2 s |
| `a7_cert.py`, `.log` | EXACT (Fractions) | (C0)-(C9): Lemma 3.7, hypotheses (H2)-(H5) for Theorems A, A', B, failures for m <= 13, J >= 3, x0(29), kappa_inf, Proposition 3.9, Sec. 4.4; (C7) is an exact random test of the reduction | 4 s |
| `a7_iv.py`, `.log` | EXACT (mpmath.iv) | independent interval-arithmetic check of Lemma 3.7 (m = 29, 14) from the definition of PSI_min | 1 s |
| `a7_bernstein_print.py`, `bernstein_certificate_m29.txt` | EXACT | hand-checkable Bernstein certificate (Appendix A), exact fractions | 1 s |
| `gamma_sharp.py`, `.log` | EXACT (Fractions; sympy only to expand polynomials) | Theorem D: the sharp gamma for every integer m >= 14, and for all m >= 29 together | 6 s |
| `gamma_cert.py`, `.log` | EXACT (Fractions) | Theorem C (gamma = 271/200, all m >= 29), independent of `gamma_sharp.py` | 2 s |
| `gamma_num.py`, `.log` | NUMERICAL (mpmath 40 digits) | independent check of Theorem D at eight values of m | 6 s |
| `a7_tests.py`, `.log` | NUMERICAL (float64) | tests of Lemmas 3.1, 3.2, 3.4, of the region bounds, of the final statements (T1-T7) | 15 s |
| `room.py`, `.log` | NUMERICAL | kappa(m), gamma*(m) vs gamma^(1)(m), thresholds in m for J = 2..8 | 7 s |
| `room_extra.py`, `.log` | NUMERICAL | room in (N1), (N3); the branch K < 0 | 3 s |
| `chain_check.py`, `.log` | NUMERICAL (mpmath 30 digits) | end-to-end check on the true functions bN (Sec. 5.3) | 8 s |

Run: `python3 <script>` in this directory (`gamma_sharp.py`, `gamma_cert.py`, `a7_bernstein_print.py` import `a7_cert.py`). Every exact
script ends with a SUMMARY line that is "ALL ... PASSED / CERTIFIED" only if every single check passed. Wall-clock times on the shared
machine were up to 4 times the CPU times; all runs finished within a minute.

---------------------------------------------------------------------------------------------------------------------------------------

## Appendix A. A certificate for Lemma 3.7 (a = 29/30, kappa0 = 807/10000) that can be checked by hand

For a polynomial N of degree n and an interval [u, w] put y = (x-u)/(w-u). If N(x) = sum_{i=0}^n b_i C(n,i) y^i (1-y)^(n-i) with all
b_i > 0, then N > 0 on [u, w]. The coefficients b_i are rational; decimals below, exact fractions in `bernstein_certificate_m29.txt`
(the identity is re-verified there exactly at random rational points).

N^+(x) - kappa0 (1-x^2) = 26579/30000 - 4x + (118421/30000) x^2 + 3x^3 - (58/15) x^4   (= t (Phi^+(x,1/2) - kappa0)):

    [0, 6/25]        b = (0.885967, 0.645967, 0.443861, 0.290019, 0.181978)
    [6/25, 9/25]     b = (0.181978, 0.127958, 0.0853883, 0.0539615, 0.0325682)
    [9/25, 21/50]    b = (0.0325682, 0.0218716, 0.0136834, 0.00786483, 0.00422723)
    [21/50, 9/20]    b = (0.00422723, 0.00240844, 0.00113487, 0.000382942, 0.000125917)
    [9/20, 183/400]  b = (0.000125917, 0.0000616604, 0.0000283357, 0.0000255249, 0.0000527982)
    [183/400, 93/200] b = (0.0000527982, 0.0000800714, 0.000137429, 0.00022444, 0.000340663)
    [93/200, 12/25]  b = (0.000340663, 0.00057311, 0.000922405, 0.00138501, 0.00195719)
    [12/25, 24/25]   b = (0.00195719, 0.0202671, 0.150785, 0.271196, 0.0539278)

N^-(x) - kappa0 (1-x^2)(2-x^2) = 26579/15000 - 9x + (89421/10000) x^2 + 14x^3 - (174807/10000) x^4 - 6x^5 + (116/15) x^6   (= t(1+t)(Phi^-(x,1/2) - kappa0)):

    [0, 6/25]        b = (1.77193, 1.41193, 1.08627, 0.804623, 0.5728, 0.391949, 0.259238)
    [6/25, 12/25]    b = (0.259238, 0.126526, 0.0419535, 0.00268633, 0.00191005, 0.0295106, 0.0742337)
    [12/25, 24/25]   b = (0.0742337, 0.16368, 0.321617, 0.458011, 0.464589, 0.283938, 0.073195)

(The small coefficients near x = 0.455 reflect the sharpness of kappa0 = 0.0807 against kappa(29) = 0.0807459.)
