# R06-products — Section 9.5 (`sec:products`) without the proof of Lemma `lem:elementary`

Object: `paper/main.tex`, lines 1198–1360 (Lemma `lem:poisson`, Lemma `lem:if`, Lemma `lem:computation`,
statement of Lemma `lem:elementary`, proof of Proposition `prop:products` with `eq:Gprime` and `eq:ranges`,
Remark `rem:threshold`), and the lines after the statement of the proposition (`eq:Mexp`, lines 1189–1192).

## Verdict

**Correct, with two minor fixes of wording.** No fatal issue and no gap.

Every step of Lemmas `lem:poisson`, `lem:if`, `lem:computation` and of the proof of Proposition `prop:products`
was re-derived by hand and found correct. The hypotheses of Lemma `lem:elementary` are exactly what the proof of
the proposition supplies. The identity `eq:computation` was confirmed by computer algebra for J = 1, 2, 3, and
`eq:ranges`, G' < 0 and M_J >= 0 were confirmed numerically with my own code for n = 30, 31, 40 and J = 2, 3, 5,
with entries of zeta below 2, equal to 2 and above 2.

The proof of the proposition takes the following as inputs, which I did **not** re-prove (they belong to other
parts of the paper): Lemma `lem:KC`, Lemma `lem:even`(i),(iii), Lemma `lem:exponent`(i)–(iv), Theorem `thm:cosine`
(only for the tuples with all zeta_j >= 2), and Lemma `lem:elementary`.

Legend: PROVED = re-derived by hand; EXACT = exact arithmetic or computer algebra; NUMERICAL = floating point,
digits and ranges stated. Below, w^ stands for the cosine transform of omega.

## 1. Lemma `lem:poisson` (lines 1201–1216) — PROVED, NUMERICAL

* Two integrations by parts: `xi w^(xi) = [omega sin(xi x)]_0^1 - int omega' sin(xi x)`; the boundary term vanishes
  at x = 0 because sin 0 = 0 and at x = 1 because omega(1) = 0. The second one gives
  `xi^2 w^(xi) = omega'(1) cos xi - omega'(0) - int_0^1 omega'' cos(xi x) dx` (line 1210), so
  `|xi^2 w^| <= |omega'(1)| + |omega'(0)| + int |omega''|`. PROVED. (For omega = 1 - x this reads 1 - cos xi.
  NUMERICAL: the bound holds on 0.5 <= xi <= 400 for four test functions.)
* Regularity that is needed: Omega(x) = omega(|x|) (zero outside [-1,1]) must be continuous and integrable with
  integrable transform. Continuity at |x| = 1 is exactly omega(1) = 0; the corners of Omega at x = 0 (if
  omega'(0) != 0) and at |x| = 1 (if omega'(1) != 0) only limit the decay to xi^-2, which is integrable. So
  **C^2[0,1] with omega(1) = 0 is enough**; neither omega'(1) = 0 nor omega'(0) = 0 is needed for this lemma.
  (In the application omega'(0) = -a A(0) != 0, so the decay is exactly of order xi^-2.)
* Convergence: for |theta| <= T and |l| > T/pi we have |m(theta + 2 pi l)| >= m pi |l|, so on every bounded set of
  theta the terms are dominated by const/l^2: the series converges absolutely, and uniformly on bounded sets of
  theta; in particular uniformly on [0, 2 pi], which is what the term-by-term integration in line 1213 needs. It
  does not converge uniformly on all of R (see issue 2; this is a matter of wording only). PROVED.
* Factor: (1/2pi) int_R 2 w^(m s) e^{-iks} ds = (1/m) (1/2pi) int_R Omega^(xi) e^{-i xi k/m} d xi = (1/m) Omega(-k/m)
  by Fourier inversion (valid at every point because Omega is continuous). Hence the left side of `eq:poisson`
  equals m R = 2m sum_l w^(m(theta + 2 pi l)). PROVED. Independent check of the factor 2m: for omega = 1 - x,
  w^ = (1 - cos xi)/xi^2 and sum_l (theta + 2 pi l)^-2 = 1/(4 sin^2(theta/2)) give the Fejér kernel
  (1/m)(sin(m theta/2)/sin(theta/2))^2, which is the left side.
* Terms k = ±m: they are omega(1) = 0 on the left and (1/m) Omega(±1) = 0 on the right; consistent. If
  omega(1) != 0 the statement is false as written (the series is then only conditionally convergent and its
  symmetric sum has half weights at k = ±m); NUMERICAL control with omega = 1 - x^2/2, m = 5, theta = 1: left side
  -0.935598, symmetric sum -1.077430 = left side with half weights. So the hypothesis is used and is sharp.
* NUMERICAL (30 digits, `R06-products_poisson.py`): both sides of `eq:poisson` agree to <= 3.2e-30 for
  omega = 1-x, (1-x)(1+x/2), (1-ax)(1-x^2)^2, (1-x)cos 3x, m in {1, 2, 5, 29}, theta in {0, 0.3, 1, pi, 2.5, 6}.

## 2. Lemma `lem:if` (lines 1218–1235) — PROVED, NUMERICAL

* `w^'(xi) = -int x omega sin(xi x)` and (one integration by parts, boundary terms as above; only omega(1) = 0 is
  used) `xi w^ = -int omega' sin(xi x)`; hence `xi w^ + lambda w^' = int_0^1 G(x) sin(xi x) dx`. PROVED.
* Where the hypotheses enter: "G nonincreasing on [0,1]" together with "G(1) >= 0" gives G >= 0 on [0,1], and
  "G(1) >= 0" makes the extension by 0 nonincreasing across x = 1 (a downward jump). The extended function is
  nonincreasing on [0, oo) with compact support, so for xi > 0, after u = xi x and pairing [2 pi j, 2 pi j + pi]
  with its translate by pi (sin(u + pi) = -sin u), every bracket `G(u/xi) - G((u+pi)/xi)` is >= 0 while sin u >= 0:
  the sine integral is >= 0. PROVED.
* `d/dxi [e^{xi^2/(2 lambda)} w^] = lambda^-1 e^{xi^2/(2 lambda)} (xi w^ + lambda w^')` >= 0 for xi >= 0 (it is 0
  at xi = 0). Hence the lower bound for xi >= 0, and for all real xi because w^ is even. PROVED.
  (C^1[0,1] would suffice for this lemma.)
* NUMERICAL (`R06-products_if.py`, 30 digits, closed-form transforms): for omega = (1-ax)(1-x^2)^J, a = 29/30,
  lambda = 2J, J = 2, 3, 5: G' has no zero in (0,1) (exact root count), G(1) = 0; the identity holds to 1e-39
  (50 digits); xi (xi w^ + lambda w^') >= 0.0297 on (0, 300]; e^{xi^2/(2 lambda)} w^ is nondecreasing on [0, 50];
  the lower bound holds on [0, 400]. Control a = 0: for omega = (1-x^2)^2, lambda = 4, G = 4x^3(1-x^2) is not
  monotone and min w^ = -0.0219 < 0, so the monotonicity hypothesis cannot be dropped.

## 3. Lemma `lem:computation`, identity `eq:computation` (lines 1237–1258) — PROVED, EXACT

* By hand: A'/A = -2x sigma/t; omega' = -A(a + 2xD sigma); (x omega)' = -A U; D' = (2xD - a)/t;
  (t/2x) omega''/A = 2a sigma + 2xD sigma^2 - tD sigma/x - 2xD sigma - tD sigma'. The left side of
  `eq:computation` is -omega'' + 2 sigma^0 A U = -(2xA/t) * (t/2x)(omega''/A - 2 sigma^0 U), and the difference to
  the bracket is `a sigma + 2xD sigma^2 - tD sigma/x - sigma U/x - sigma^0 U (t/x + x - 1/x)`, where
  t/x + x - 1/x = 0 and (sigma/x)(ax + 2x^2 D sigma - tD - U) = 0 because tD = 1 - ax. All displayed
  intermediate formulas of the proof are correct.
* EXACT (`R06-products_computation.py`, sympy; A_j, A_j', A_j'' replaced by independent symbols, a and sigma^0
  generic): the difference of the two sides of `eq:computation` cancels to 0 for J = 1, 2, 3; also the four
  intermediate formulas, and the form `eq:Gprime` with sigma^0 = sum sigma_j(0), mu = sum mu_j, sum d_j. A negative
  control (mu replaced by sigma) is nonzero. Since only A = prod A_j and sigma = sum sigma_j enter, the case J = 1
  already implies the identity for every J.

## 4. Statement of Lemma `lem:elementary` against what the proof provides (lines 1260–1273 / 1339–1348)

Taken as given. The match is exact:

| lemma requires | proof of the proposition provides |
|---|---|
| m >= 29, a = m/(m+1) | n >= 30, a = m/n (line 876) |
| J >= 2 | J >= 2 (line 1315); indices with zeta_j >= 2 are counted, with sigma_j = 1 |
| 0 < x < 1, t = 1 - x^2 | applied pointwise for each x in (0,1) |
| max{1/2, th_m/(th_m+t)} <= sigma_j <= 1, th_m = (8m+4)/(3m^2) | first part of `eq:ranges`: from `lem:exponent`(ii) and (iii), since 3(m^2-nu)/(8m+4) = t/th_m for nu = m^2x^2; sigma_j = 1 if zeta_j >= 2 |
| sigma, D, U | the same expressions as in `lem:computation` |
| mu* = sum sigma_j(1+t-sigma_j)/(1-x^2 sigma_j) | sum over j of the upper bounds for mu_j in `eq:ranges` |
| q = sum sigma_j(2-sigma_j) | sigma + sum d_j <= sum [sigma_j + sigma_j(1-sigma_j)] |

The conclusion `a sigma + x min(sigma U, mu* U) - 2xD q > 0` is what is needed: mu lies in [sigma, mu*], so mu U
lies between sigma U and mu* U whatever the sign of U (U is negative near x = 0, where U -> -1, and positive near
x = 1), and x > 0, D > 0. PROVED.
(Outside my task, NUMERICAL sanity check of the statement, `R06-products_elementary_stmt.py`: the minimum of the
left side over the admissible set is 0.0808 / 0.0830 / 0.0981 for m = 29 / 30 / 39 with J = 2, attained at
sigma_1 = sigma_2 = 1/2, x ~ 0.45; larger for J = 3, 5 and for m = 50, 100, 1000, 10^5.)

## 5. Proof of Proposition `prop:products` (lines 1314–1354)

**Step 1 (PROVED).** For |k| <= m and x = |k|/m: c_|k| = 1 - ax; for zeta_j < 2,
tilde beta_|k|(zeta_j) = b_e(zeta_j; k^2) = A_j(x), also at |k| = m where both are 0; for zeta_j = 2,
beta_|k|(2) = (m^2-k^2)/(2m-1) = m^2 A_j(x)/(2m-1); for zeta_j > 2, beta_|k| = m^2 A_j(x) K^_zeta_j(k)
(`lem:KC`). This is the displayed product formula with m^(2N)/(2m-1)^|I_=|. The convolution normalized by 1/(2 pi)
has the multiplier property with the normalization of K^ used in `lem:KC`, and preserves nonnegativity. If I_< is
empty, Pi_zeta is m^(-2J) times the cosine sum of phi(nu) = (m^2-nu)^J, and (-1)^i phi^(i) =
J!/(J-i)! (m^2-nu)^(J-i) >= 0 (zero for i > J), so `thm:cosine` applies. EXACT: beta_k(2) = (m^2-k^2)/(2m-1) for
m = 29, 30, 39. NUMERICAL: b_e(C; k^2) tends to this value as C -> 2- (relative deviation 2.5e-4 at C = 1.999 and
2.5e-5 at C = 1.9999), so the three index sets fit together continuously.

**Regularity of omega on the closed interval (PROVED).** b_e(C; nu) = C d_C log g_e is defined and real analytic for
0 < C < 2 and real nu < m(m+1) (lines 1003–1007; `lem:even`(i),(iii)), and b_e(C; m^2) = 0 because g_e(.; m^2) = 1.
With nu = m^2 x^2 this is the range x^2 < 1 + 1/m, a neighbourhood of [0,1] that contains x = 1 in its interior; the
function is even in x, so nothing happens at x = 0. Hence each A_j is analytic near [0,1] with A_j(1) = 0, omega is
C^infinity on [0,1], and omega has a zero of order >= J >= 2 at x = 1: omega(1) = omega'(1) = 0. Positivity on [0,1)
is `lem:exponent`(i) (nu in [0, m^2)) and 1 - ax > 0. So `lem:poisson`, `lem:if` and `lem:computation` apply.
NUMERICAL: b_e(1.3; nu), d_nu b_e, d_nu^2 b_e at nu = m^2 agree with two-sided difference quotients (m = 29).

**sigma_j, lambda, sigma^0 (PROVED).** A_j' = 2m^2 x d_nu b_e gives sigma_j = -(m^2-nu) d_nu log b_e =
sigma(zeta_j; m^2x^2); for A_j = 1 - x^2, sigma_j = 1. These extend continuously to x = 0 (`lem:exponent` holds for
all real nu < m^2, including nu = 0). With the constant sigma^0 = sum sigma_j(0), `lem:computation` gives
`eq:Gprime` for G = -omega' - 2 sigma^0 x omega, i.e. lambda = 2 sigma^0; mu = sigma^0 + (sigma - sigma^0)/x^2 =
sum mu_j and t sigma'/(2x) = sum d_j. lambda >= J > 0 because sigma_j(0) > 1/2 or = 1.

**The three claims `eq:ranges` (PROVED from `lem:exponent`(ii)–(iv); NUMERICAL).**
* zeta_j >= 2: sigma_j = mu_j = 1, d_j = 0, upper bound t/(1-x^2) = 1; all three hold (with equality where needed).
* first claim: (ii) gives 1/2 < sigma_j < 1; (iii) gives 1/sigma_j - 1 < t/th_m, i.e. sigma_j > th_m/(th_m+t).
* third claim: d_j = t sigma_j'/(2x) = (m^2-nu) d_nu sigma, and (iv) gives 0 < d_j < sigma_j(1-sigma_j).
* second claim: (iv) gives sigma increasing in nu, so mu_j - sigma_j = (sigma_j - sigma_j(0)) t/x^2 >= 0. With
  eps = 1/sigma - 1, (iv) gives d_nu eps > -eps/(m^2-nu), so eps/(m^2-nu) is increasing; comparing nu = 0 and
  nu = m^2x^2: 1/sigma_j(0) - 1 <= (1/t)(1/sigma_j - 1), i.e. sigma_j(0) >= t sigma_j/(1 - x^2 sigma_j); inserted into
  mu_j = (sigma_j - t sigma_j(0))/x^2 with 1 - t^2 = x^2(1+t) this is the stated upper bound. All signs checked.
* NUMERICAL (`R06-products_ranges.py`, about 30 digits, series of `lem:even`(i) in fixed-point integer arithmetic;
  m = 29, 30, 39; 27 values of zeta in [0.01, 1.995] times 43 values of x in [0.001, 0.999999] plus 160 random
  points, 1321 points for each m): no violation. Smallest sigma_j found: 0.5497 / 0.5481 / 0.5387. Smallest
  normalized margins (m = 29 / 30 / 39): sigma_j - 1/2: 0.050 / 0.048 / 0.039;
  (sigma_j - th/(th+t))/(1 - th/(th+t)): 0.397 / 0.399 / 0.400; (1-sigma_j)/t: 1.3e-3;
  (mu_j - sigma_j)/(ub - sigma_j): 0.103 / 0.101 / 0.082; (ub - mu_j)/(ub - sigma_j): 2.8e-3 / 2.9e-3 / 2.8e-3
  (ub is the upper bound for mu_j); d_j/(sigma_j(1-sigma_j)): 0.103 / 0.101 / 0.083;
  1 - d_j/(sigma_j(1-sigma_j)): 5.6e-9 / 5.8e-9 / 5.6e-9, attained at x = 0.999999, where both sides of the
  inequality tend to 0. This small value is as it should be: with f_3 = (2v/45) z^2 + ... and eps = (v/3) z + ...
  from Step 9 of the proof of `lem:exponent` (v = m^2 - nu, z = zeta^2/4) one gets
  1 - d_j/(sigma_j(1-sigma_j)) = v f_3/eps = (2/15) v z + ..., which is 5.607e-9 for m = 29, zeta = 1/100,
  x = 0.999999; computed: 5.6073e-9. The chain-rule identities for sigma_j and d_j were also confirmed by
  difference quotients in x (2e-16).

**Bracket, sign of G', G(1), conclusion (PROVED; NUMERICAL).** Summation of `eq:ranges` gives sigma <= mu <= mu*
and sigma + sum d_j <= q; with x > 0, D > 0 and section 4 the bracket of `eq:Gprime` is positive, so
G' = -(2xA/t)[...] < 0 on (0,1) (x, A, t > 0 there); G is continuous on [0,1], hence decreasing;
G(1) = -omega'(1) - lambda omega(1) = 0, so the hypothesis G(1) >= 0 of `lem:if` holds; w^(0) = int omega > 0.
`lem:if` gives w^(xi) >= w^(0) e^{-xi^2/(2 lambda)} > 0 for all real xi and `lem:poisson` gives
Pi_zeta(theta) > 0 for all theta. Together with Step 1 this covers every tuple (I_< empty: `thm:cosine`; I_<
nonempty: Step 2), every J >= 2 and every theta. The behaviour at the ends is consistent: the bracket tends to
a sigma^0 > 0 as x -> 0, and as x -> 1 it behaves like 2D (J^2 - J) -> +oo, which shows again where J >= 2
enters (for J = 1 this leading term vanishes).
* NUMERICAL (`R06-products_Gprime.py`, doubles, validated against the 30-digit code; m = 29, 30, 39; 157 points x in
  [0.005, 0.999]; entries of zeta from 32 values below 2 and the symbol ">= 2"; all 561 multisets for J = 2, all
  6545 for J = 3, 15267 tuples for J = 5): (a) G' computed directly from A_j, A_j', A_j'' by the product rule agrees
  with `eq:Gprime` to 2e-13 (relative); (b) the bracket is positive, minimum over all tuples and x:
  0.367 / 0.372 / 0.364 for J = 2, 0.626 / 0.632 / 0.631 for J = 3, 1.218 / 1.225 / 1.249 for J = 5
  (attained for all zeta_j equal, about 0.1–0.2, x about 0.3–0.4); (c) the numbers sigma_j(x) satisfy the
  hypotheses of `lem:elementary`, and the bracket is >= the lemma's expression (with equality, up to rounding
  3e-16, when all zeta_j >= 2), whose minimum is 0.147 / 0.148 / 0.150 (J = 2); (d) G itself (first
  derivatives only) is strictly decreasing along the grid, G(0) = aA(0) > 0, G -> 0 at 1.
* NUMERICAL (`R06-products_if.py`, doubles, Gauss–Legendre with 4000 nodes; m = 29, tuples (0.2, 0.2),
  (0.5, 1.5, 3.0), (1.9, 0.1, 1.0, 2.0, 7.0), lambda = 2.2007 / 4.9515 / 8.7572): w^ > 0 and
  w^ >= w^(0)e^{-xi^2/(2 lambda)} on [0, 400]; int G sin(xi x) dx > 0 on (0, 400]; e^{xi^2/(2 lambda)} w^
  nondecreasing on [0, 50]; `eq:poisson` for this omega to 4e-11 (relative to Pi_zeta(0)).

**M_J >= 0 directly (NUMERICAL, `R06-products_MJ.py`, doubles; nothing from Section 9.5 is used).** m = 29, 30, 39;
entries of zeta from 15 values in (0, 2) and 9 values in [2, 200]; J = 2 (all 300 multisets), J = 3 (all 2600),
J = 5 (about 2070 tuples); the trigonometric polynomial is evaluated on 2001 points of [0, pi] with local refinement
at every grid minimum. Minimum over theta and tuples of M_J(theta)/M_J(0):

| | all zeta_j < 2 | mixed | all zeta_j >= 2 |
|---|---|---|---|
| n = 30, J = 2 / 3 / 5 | 6.8e-4 / 7.4e-4 / 8.4e-4 | 7.3e-4 / 7.8e-4 / 8.7e-4 | 7.7e-4 / 8.6e-4 / 1.0e-3 |
| n = 31, J = 2 / 3 / 5 | 6.4e-4 / 6.9e-4 / 7.8e-4 | 6.8e-4 / 7.3e-4 / 8.2e-4 | 7.2e-4 / 8.0e-4 / 9.3e-4 |
| n = 40, J = 2 / 3 / 5 | 3.8e-4 / 4.1e-4 / 4.7e-4 | 4.1e-4 / 4.4e-4 / 4.9e-4 | 4.3e-4 / 4.8e-4 / 5.6e-4 |

All positive. The size is what the xi^-2 tail of w^ predicts, Pi_zeta(pi)/Pi_zeta(0) ~ aA(0)/(4m^2 int omega),
e.g. 7.72e-4 for omega = (1-ax)(1-x^2)^2, m = 29 (computed 7.71e-4). Also M(theta) of `eq:Mdef` is >= 0 for
11 pairs (C_1, C_2) on both sides of 2 (minimum of M/M(0): 7.3e-4, 6.9e-4, 4.1e-4).

**`eq:Mexp` (lines 1189–1192) — PROVED.** Lambda_k = int tilde beta_k(e^s) ds over [log C_2, log C_1], so Lambda_k^(2i)
is the integral of the product over the cube; the tilde beta_k are bounded and piecewise continuous (line 1116), the
series of cosh converges absolutely; only even J = 2i >= 2 occur, so M >= 0 follows from M_J >= 0.

## 6. Remark `rem:threshold` (lines 1356–1360)

* "false for m = 13 (J = 2, sigma_1 = sigma_2 = 1/2, x = 12/25)": EXACT, the left side equals -821/601250 < 0, and the
  point satisfies all hypotheses except m >= 29 (th_13/(th_13+t) = 0.217 < 1/2, U = 0.223 > 0).
* "in our experiments it held for 14 <= m <= 28": NUMERICAL, my scan (J = 2..6) gives minima 0.0092 (m = 14) up to
  0.0783 (m = 28), all positive; negative only for m = 13.
* "if at least one zeta_j is smaller than 2, then M_J > 0, and Pi_zeta(theta) >= 2m w^(0) sum_l exp(...) with
  J <= lambda <= 2J": PROVED (Pi_zeta is continuous, periodic and positive, the kernels of `lem:KC` are positive;
  1/2 < sigma_j(0) <= 1).
* The inference "so the method does not reach small n" is the subject of issue 1.

## Issues

**1. minor (wording) — Remark `rem:threshold`, line 1357.**
Quoted: "The inequality of Lemma `lem:elementary` is false for $m=13$ (take $J=2$, $\sigma_1=\sigma_2=\frac12$ and
$x=\frac{12}{25}$), and in our experiments it held for $14\le m\le28$; so the method does not reach small $n$, and
some other argument, such as that of Section `sec:toeplitz`, is needed there."
Why the "so" does not follow: Lemma `lem:elementary` is only a sufficient condition, obtained by replacing the true
numbers sigma_j(x), mu_j, d_j by the worst case that `eq:ranges` allows. Its failure at sigma_1 = sigma_2 = 1/2 says
nothing about G' < 0 for the functions b_e themselves, because the value 1/2 is not attained: for m = 13 the true
sigma_j are >= 0.590 on my sample. NUMERICAL (`R06-products_small_m.py`; bracket of `eq:Gprime` for the true
functions, all multisets from 36 values of zeta below 2 and ">= 2", 124 points x, J = 2, 3; located minima
recomputed with 30 digits): the bracket is positive for every tested m with 4 <= m <= 28
(minimum +0.060 for m = 4, +0.127 for m = 5, +0.294 for m = 13, +0.349 for m = 28, each for J = 2), and it is
negative only for m = 2 (−0.243 at zeta = (1.2, 1.2), x = 0.433; also for J = 3) and m = 3 (−0.047 at
zeta = (0.95, 0.95), x = 0.417; positive for J = 3). So what the example shows is that *this lemma* does not reach
small n; whether the method (Poisson summation and the integrating factor with lambda = 2 sigma^0) does is a
different question. (It does break down for n = 3, 4, where G is not monotone, and the paper's Lemma `lem:slack` is
stated for n >= 8.) This is a remark and affects no proof.
Suggested replacement for the clause after the semicolon:
"so Lemma~\ref{lem:elementary}, which uses only the bounds \eqref{eq:ranges}, does not reach small $n$, and for
$n\le29$ we use the argument of Section~\ref{sec:toeplitz}."

**2. minor (precision of wording) — Lemma `lem:poisson`, lines 1206 and 1211.**
Quoted (line 1206): "where the series on the right converges absolutely and uniformly", after "$(\theta\in\RR)$";
and (line 1211): "the series $R(\theta)=2\sum_{l\in\ZZ}\widehat\omega(m(\theta+2\pi l))$ converges absolutely and
uniformly to a continuous $2\pi$-periodic function".
Read literally (uniformly in theta in R) this is false for every omega != 0: the l-th term at
theta = -2 pi l equals w^(0) for every l (for omega = 1 - x it is 1/2), so the terms do not tend to 0 uniformly on
R and the partial sums are not uniformly Cauchy there. What is true, and all that the proof uses (continuity of R
and term-by-term integration over [0, 2 pi]), is uniform convergence on bounded sets of theta. No consequence for
any result.
Suggested replacement: line 1206 "where the series on the right converges absolutely, and uniformly on bounded
sets of $\theta$."; line 1211 "converges absolutely, and uniformly on bounded sets, to a continuous
$2\pi$-periodic function".

No other issue. Optional remark on notation (no action required): in lines 1331 and 1343–1348 the letter sigma
denotes both the function sigma(C; nu) of Lemma `lem:exponent` ("$\sigma(\zeta_j;\cdot\,)$ is increasing") and the
sum sigma = sum_j sigma_j of Lemma `lem:computation` ("$\sigma\le\mu\le\mu^*$"); the meaning is always clear from the
arguments.

## Scripts (all in `code/referee/`, each under one minute, paths relative to the script)

| script | content | result | time |
|---|---|---|---|
| `R06-products_computation.py` | EXACT: `eq:computation`, intermediate formulas, `eq:Gprime`, J = 1, 2, 3 | all 0 | 1 s |
| `R06-products_lib.py` | b_e, d_nu b_e, d_nu^2 b_e: 30-digit series (`be_mp`) and double-precision Euler-transformed series (`be_fast`); beta_k | library | – |
| `R06-products_be_check.py` | validation of the library: against exact beta_k (m-k even, 2e-31), mpmath hyp2f1 (5e-61), Riccati equation `eq:riccati` (1e-18), doubles against 30 digits (b 1e-12, sigma 1e-12, d_j 1e-9), limits C -> 0, C -> 2, smoothness at nu = m^2 | all OK | 1 s |
| `R06-products_ranges.py` | NUMERICAL: `eq:ranges`, m = 29, 30, 39 | no violation | 11 s |
| `R06-products_Gprime.py` | NUMERICAL: `eq:Gprime` against direct differentiation, G' < 0, hypotheses of `lem:elementary`, monotonicity of G; J = 2, 3, 5 | all OK | 7 s |
| `R06-products_MJ.py` | NUMERICAL: M_J >= 0, Pi_zeta > 0, M >= 0 by direct summation; J = 2, 3, 5 | all OK | 12 s |
| `R06-products_poisson.py` | NUMERICAL (30 digits): `lem:poisson` on explicit functions, control with omega(1) != 0 | all OK | 5 s |
| `R06-products_if.py` | NUMERICAL: `lem:if` on explicit functions and for the omega of the proof | all OK | 22 s |
| `R06-products_elementary_stmt.py` | EXACT: counterexample m = 13; NUMERICAL: statement of `lem:elementary`, m = 13..28 and m >= 29 | all OK | 4 s |
| `R06-products_small_m.py` | NUMERICAL: bracket of `eq:Gprime` for the true functions, m = 2..28 (issue 1) | as described | 5 s |

After my opinion was formed I read the part `shiftproducts` of `code/check_proof.py` and ran it: it passes (10 s),
and its numbers agree with mine (smallest value of the lemma's expression divided by sigma: 0.0809 at m = 29,
x = 0.45, J = 2; mine: 0.0808 at x = 0.455, where sigma = 1). The description of these tests in Remark
`rem:computer` (computer algebra for `lem:computation`; `lem:elementary` at about 15000 rational points;
`eq:ranges`, G' < 0, M_J >= 0 with 40 or more digits) is accurate; the symbolic test of `eq:computation` there is
for J = 2, which suffices by the remark at the end of section 3.

## What I could not verify

* The inputs listed under "Verdict": Lemma `lem:KC` (existence and positivity of the kernels K_C), Lemma `lem:even`,
  Lemma `lem:exponent`(i)–(iv), Theorem `thm:cosine`, and the proof of Lemma `lem:elementary`. They were only tested
  through their consequences (`eq:ranges` at 1321 points for each of m = 29, 30, 39; the lemma's statement on a grid;
  M_J >= 0 for mixed tuples).
* The numerical confirmations are finite samples (zeta in [0.01, 1.995], x in [0.001, 0.999999], n = 30, 31, 40);
  they are not proofs for all zeta, x and n >= 30. The margins are comfortable except where both sides of an
  inequality of `eq:ranges` tend to 0 (x -> 1, zeta -> 0 or 2), and there the 30-digit values follow the expansions.
  The values of M_J are in double precision on a grid with local refinement, not certified enclosures.
* The attribution in line 1199 ("this is the argument by which Khandhawit and Nikolov prove Lemma 3 of [KN]") was
  not compared with the source, which I did not consult.
* In Remark `rem:threshold`, "the other steps for all n" was not examined beyond the steps of Section 9.5 themselves,
  which do not depend on n; the statement for small m in issue 1 rests on a finite sample (m <= 28, J = 2, 3).
