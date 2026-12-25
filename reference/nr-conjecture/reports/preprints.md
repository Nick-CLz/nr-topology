# The two December 2026 preprints: what they prove, how, and why they stop

Author: preprint-reading agent, 24 Dec 2026. Labels follow the README honesty rules.
"PAPER" = statement taken from a preprint (neither is peer reviewed; I did not re-verify their computer certificates).

## 0. What I could and could not read (read this first)

- **Shmalo** (Zenodo 10.5281/zenodo.24787840). The Zenodo page and PDF were NOT reachable from the shell (proxy 403).
  I read the complete LaTeX source `paper/main.tex` (735 lines) from the cloned repo
  github.com/yspennstate/circle-distance-power-sums. I assume it is the same text as the Zenodo PDF; not verified.
  I did not read the five Python scripts line by line and did not run them (instructions: do not run repo code).
- **Khandhawit** (arXiv:2612.15239). Shell access to arxiv.org was blocked. I read it only through WebFetch on the HTML
  version, which returns a *model-written technical paraphrase*, not the raw text. Statements, formulas and proofs of
  Sections 1-4, 6, 7 came back in detail and are mutually consistent and consistent with Shmalo and with my numerics.
  NOT read / unreliable: Section 5 details (certification lemmas 5.3-5.7: only a summary), Appendix C (the fetcher
  reported a garbled middle paragraph in C.4; the n = 32769 argument below is a reconstruction), the witness vectors
  (they live in the author's archive, Zenodo 10.5281/zenodo.25012929, which I did not open), the exact wording of any
  remark. Theorem numbering is as reported by the fetcher.
- **No gap found in the README**, but two corrections/sharpenings to its literature summary:
  (i) Shmalo's all-n theorem is stronger than "all points in the closed disc of radius sqrt(R^2+H)": the hypothesis is
  only `|x_j| * b <= R^2 + H` for every non-outermost point (b = max norm), so the outermost points may be anywhere.
  (ii) README says coincident-point solutions "appeared to exist for n = 4, 5". This CONTRADICTS the preprints: their
  arguments never use distinctness except to get max radius > 0, so for n <= 18 (any H >= 0) and n <= 606 (H = 0) every
  solution *multiset* with max radius > 0 is a regular n-gon with distinct vertices (see 4.2). Those numerical
  coincident "solutions" are almost certainly spurious (or have all points at 0).

## Notation dictionary (ours <-> theirs)

Ours (README): unit circle, m = n-1, t = |x|^2, E_k = sum_j x_j^k G_k(|x_j|^2).
- Shmalo: circle radius R, A = R^2 + H, `A_k(r)` = coefficient of w^k in (A + r^2 + R r (w + 1/w))^m.
  With R = 1: **A_k(r) = r^k G_k(r^2)** (same multinomial sum), A_0(r) = G_0(r^2). Moments M_k = sum_j A_k(r_j) e^{ik theta_j} = E_k.
- Khandhawit (H = 0, R = 1): `f_k(r) = r^k p_k(r^2)` = A_k(r) at H = 0; `g_k(r) = r^{-m} f_k(r)`, with g_k(r) = g_k(1/r)
  (palindromic p_k; this is our "inversion" remark).
- Fejer kernel F_n(th) = 1 + 2 sum_{k=1}^{m} (1 - k/n) cos k th = (1 - cos n th)/(n (1 - cos th)) >= 0, F_n(0) = n,
  zeros exactly at th = 2 pi l/n, l != 0 mod n.

## 1. Exact statements

### 1.1 Shmalo (H >= 0, any R > 0; b := max_j |x_j| > 0, A := R^2 + H, P(y) = sum_j (H + |y - x_j|^2)^{n-1})

- **Thm 1.1 (main).** n >= 2, R > 0, H >= 0, x_1..x_n distinct in R^2, P constant on |y| = R. Suppose either
  (a) n <= 18, or (b) every point with |x_j| < b satisfies |x_j| b <= R^2 + H. Then the x_j are the vertices of a regular
  n-gon centred at 0. [(b): analytic proof. (a): (b) + computer-assisted exact-rational inequality Thm 6.1.]
- **Thm 1.2 (stability).** Same setting, P not nec. constant, delta = max P - min P on the circle, n <= 18 or (b).
  c_0 = min{1/128, 1 - A^m/A_0(b)} (first case) or 1 - A^m/A_0(b) (second); S = (delta/c_0) sum_k (1 - k/n)/A_k(b);
  E = max_k (delta/(2 A_k(b)) + (2m - k) S). Then sum_j (1 - |x_j|/b) <= S; if E < 1/(1 + 2m^2) there is a bijection
  sigma to the vertices of a regular n-gon of circumradius b with |x_j - sigma(j)| <= b (S + 2mE/n).
- **Prop 1.3 (obstruction).** For every n >= 19 there are R > 0, H >= 0, 0 < a < b, theta with W_b(a, theta) < 0.
  (Proved with R = 1, H = 0, b -> infinity.) Explicitly "produces no configuration with a constant sum".
- **Lemma 2.1.** A_k(r) > 0 for r > 0; A_0 strictly increasing; A_k polynomial in r, nonneg. coefficients, degree 2m - k;
  (r/b)^{2m-k} <= A_k(r)/A_k(b) <= 1 for 0 <= r <= b.
- **Lemma 2.2.** P constant on the circle iff M_k = 0, k = 1..m; polygons satisfy this; in general |M_k| <= delta/2.
- **Def 3.1.** W_b(a, th) = 1 + sum_{k=1}^m c_k (A_k(a)/A_k(b)) cos k th, c_k = 2(1 - k/n). W_b(b, .) = F_n, W_b(0, .) = 1.
- **Prop 3.2 (outermost-point test).** If M_1 = .. = M_m = 0 and x_1 = b > 0 then sum_j W_b(r_j, theta_j) = n. If
  W_b(r_j, theta_j) > 0 for every j with r_j < b, the points form a regular n-gon centred at 0.
- **Lemma 4.1.** With rho(r) in [0,1] defined by rho/(1 + rho^2) = R r/(A + r^2): for 0 <= a < b, rho(a) <= rho(b) iff ab <= A.
- **Lemma 4.2.** L(D^m) = 0 for D = |z + e|^2, |e| = 1, where L V = (1 - |z|^2) Lap V + 4m z.grad V - 4 m^2 V.
- **Lemma 4.3.** B_k(s) cos k th and B_k(s) sin k th are polynomials annihilated by L (B_k = coefficient of w^k in
  (1 + s^2 + s(w + 1/w))^m, i.e. our f_k at H = 0).
- **Lemma 4.4 (max principle).** 0 < s_0 <= 1, V in C^2 on |z| <= s_0, L V = 0 inside, V >= 0 on |z| = s_0 => V >= 0 inside.
- **Prop 4.5.** 0 <= a < b, ab <= A => W_b(a, th) >= 1 - A_0(a)/A_0(b) >= (1 - A^m/A_0(b))(1 - a^2/b^2) > 0.
- **Lemma 5.1-5.3, Prop 5.4 (exterior reduction, ab > A).** x = a/b, s(r) = (A + r^2)/(R r) >= 2, eta = s(a)/s(b), z = s(b)^{-2}:
  0 < x < eta < 1, 0 < z <= 1/4, A_k(a)/A_k(b) = x^m g_k(eta, z), W_b = 1 + x^m L(th, eta, z), and
  1 + eta^m L > 0 => W_b > 0. D_k monotone in eta and z (used for box enclosures).
- **Thm 6.1 (certified).** 2 <= n <= 18: for all th, eta in [0,1), z in [0,1/4]: 1 + eta^m L(th, eta, z) > (1 - eta^m)/128.
  Proof: adaptive subdivision, exact integer/rational arithmetic, two independent programs (3261 / 1737 boxes at n = 18).
  Note (eta, z) are treated as independent although they are not for real points; H and R have disappeared, which is why
  the result covers all H >= 0 at once.

### 1.2 Khandhawit (H = 0 only; f_W(z) = sum_j |z - w_j|^{2n-2}; (*) : sum_j f_k(r_j) e^{ik theta_j} = 0, k = 1..n-1)

- **Thm 1.1.** 3 <= n <= 606, W = n distinct points of C, f_W constant on a circle Gamma of positive radius => W is the
  vertex set of a regular n-gon centred at the centre of Gamma. [Props 5.8 + 4.2 + 3.1; computer-assisted.]
- **Thm 1.2 (testing disk).** n >= 3, W = n distinct points in the closed disk bounded by Gamma, f_W constant on Gamma =>
  regular n-gon centred at the centre of Gamma. [Analytic; Thm 7.1.]
- **Prop 2.1.** f_W constant on the unit circle iff sum_j w_j^k p_k(|w_j|^2) = 0, 1 <= k <= n-1,
  p_k(x) = sum_{j=0}^{n-1-k} C(n-1, j) C(n-1, j+k) x^j. (Identical to README E_k at H = 0.)
- **Prop 3.1.** Every solution of (*) with a common positive radius is a regular n-gon centred at 0 (Fejer kernel).
- **Lemma 3.2 (directed test).** K(r, R, th) := 1 + 2 sum_k (1 - k/n) (f_k(r)/f_k(R)) cos k th. Every solution satisfies
  sum_{j != i} K(r_j, r_i, theta_j - theta_i) = 0 for each i with r_i > 0. If K(r, R, th) > 0 for all 0 <= r < R and all th,
  then all radii equal the outer radius R. (K = Shmalo's W_b at H = 0.)
- **Prop 3.3 (paired identity).** V(r, s, th) := s^{2m} K(r, s, th) + r^{2m} K(s, r, th) (V(0, s, .) = s^{2m}). Every solution of
  (*) satisfies sum_{i<j} V(r_i, r_j, theta_i - theta_j) = 0, and for r, s > 0
  V/(2 (rs)^m) = cosh(m log(r/s)) + 2 sum_{k=1}^{m} (1 - k/n) cosh(log(g_k(r)/g_k(s))) cos k th.
- **Prop 3.4 (paired scalar criterion).** If V(r, s, th) > 0 for all 0 < r < s and all th, every solution of (*) with max
  radius > 0 has all radii equal (hence is a polygon).
- **Section 4 objects.** T(r, s) = Toep(1, f_1(r)/f_1(s), ..., f_m(r)/f_m(s)); K = (1/n) z_th^* T z_th with
  z_th = (1, e^{i th}, ..., e^{i m th}); M(r, s) = (s^{2m} T(r, s) + r^{2m} T(s, r))/(2 (rs)^m), V/(2(rs)^m) = (1/n) z_th^* M z_th.
  Generator: h_k(y) = g_k(e^y), b_k = h_k'/h_k, B_m(y) = Toep(m, b_1(y), ..., b_m(y)).
  Explicitly b_k(y) = -(m - k) + 2x p_k'(x)/p_k(x), x = e^{2y}; b_k(0) = 0, b_k(inf) = m - k.
- **Lemma 4.1.** r != s positive, [a, b] with endpoints |log r|, |log s|. If B_m(y) > 0 (PD) on [a, b] then M(r, s) is PD.
- **Prop 4.2 (coefficient criterion).** With v = e^{2y} - 1, Q = prod_k q_k, q_k(v) = p_k(1 + v), D = (n-1)(n-2)/2:
  (1/m) B_m(y) = sum_{l=0}^{D} (Q_l v^l / Q(v)) A_l, a convex combination of fixed Toeplitz matrices A_l (A_0 = I).
  If A_l is PSD for 1 <= l <= D then all radii of any solution are equal.
- **Prop 5.8 (certified).** A_l is PD for 3 <= n <= 606 and all 0 <= l <= D (36,908,024 matrices; Arb ball arithmetic,
  Gram-residual eigenvalue bounds at "anchors" + interval tests between them).
- **Thm 6.1 (first failure).** The least n at which some A_l fails to be PSD is 607; the least n at which B_{n-1}(y) fails
  to be PSD for some y >= 0 is also 607. At n = 607: A_88240 (of D = 183,315) has a negative eigenvalue, Rayleigh
  quotient <= about -3.7e-4 on an explicit integer vector; B_606(y) has a negative eigenvalue at e^{-2y} = 221/730.
- **Thm 7.1.** 0 < R <= 1, h(th) = sum_{|k|<=m} c_k e^{ik th} >= 0 =>
  c_0 + sum_{k != 0} c_k (f_|k|(r)/f_|k|(R)) e^{ik th} >= c_0 (1 - p_0(r^2)/p_0(R^2)) for 0 <= r <= R.
- **Table of thresholds (PAPER).** directed matrix T: holds 3..8, fails for all n >= 9; directed scalar K: holds 3..18,
  fails for all n >= 19; coefficient matrices A_l and generator B: hold 3..606, fail at 607; paired matrix M: holds
  3..606, shown indefinite at n = 32769 (first failure somewhere in 607..32769, unresolved);
  **paired scalar V > 0: holds 3..606, OPEN for n >= 607**; rigidity: open for n >= 607.

## 2. The in-disk mechanism in our notation (PROVED in the papers; I re-derived each step below)

Setting: H >= 0, unit circle (R = 1), A = 1 + H. Solution: E_k = sum_j A_k(r_j) e^{ik theta_j} = 0, k = 1..m.

**Step 1 (Fejer test at an outermost point).** Let x_1 = b = max r_j, theta_1 = 0. Multiply Re E_k by 2(1 - k/n)/A_k(b)
and sum over k: sum_j W_b(r_j, theta_j) = n, W_b(a, th) = 1 + 2 sum_k (1 - k/n) (A_k(a)/A_k(b)) cos k th.
The j = 1 term is F_n(0) = n, so **sum_{j>=2} W_b(r_j, theta_j) = 0**. Points on the outer circle contribute
F_n(theta_j) >= 0. So if W_b(a, .) > 0 for every a < b that actually occurs, all points are on |x| = b at angles
2 pi l/n, l != 0; running the same test from each point shows the n points are distinct n-gon vertices.

**Step 2 (reduce to H = 0 by rescaling).** A + r^2 + r(w + 1/w) = alpha (1 + rho^2 + rho (w + 1/w)) with
rho(r) in [0,1], rho/(1 + rho^2) = r/(A + r^2), alpha = (A + r^2)/(1 + rho^2). Hence A_k(r) = alpha(r)^m B_k(rho(r)),
B_k = H = 0 coefficient (= f_k). At H = 0: rho = min(r, 1/r), alpha = max(1, r^2): this is exactly the README inversion remark.

**Step 3 (the PDE).** For |xi| = 1 and d = |z - xi|^2: |grad d|^2 = 4d, Lap d = 4, so Lap d^m = 4 m^2 d^{m-1},
z.grad d^m = m d^{m-1} (d + |z|^2 - 1). Therefore
  **L u := (1 - |z|^2) Lap u + 4m z.grad u - 4 m^2 u annihilates u = |z - xi|^{2m} for every xi on the unit circle.**
L is rotation invariant, so every angular Fourier mode B_k(s) e^{ik th} of the kernel is also annihilated.
(This is the fact that z -> |z - xi|^{2m} is, up to a conformal weight, a hyperbolic-Laplacian eigenfunction on the unit
disc: L is a weighted hyperbolic operator, elliptic exactly where |z| < 1.)

**Step 4 (minimum principle).** U(s e^{i th}) := B_0(s)/B_0(s_0) + 2 sum_k (1 - k/n) (B_k(s)/B_k(s_0)) cos k th, s_0 = rho(b) <= 1.
L U = 0, U = F_n >= 0 on |z| = s_0. If min U < 0 it is at an interior z_0, where grad U = 0, Lap U >= 0, so
L U(z_0) = (1 - |z_0|^2) Lap U(z_0) - 4 m^2 U(z_0) > 0. Contradiction. So U >= 0 on |z| <= s_0.

**Step 5.** If rho(a) <= rho(b) (iff ab <= A): W_b(a, th) = 1 - A_0(a)/A_0(b) + (alpha(a)/alpha(b))^m U(rho(a) e^{i th})
>= 1 - A_0(a)/A_0(b) > 0 since A_0 is strictly increasing. Done.

**Exactly which property of "interior" is used, and why it fails outside:**
1. The sign of the principal coefficient (1 - |z|^2) > 0 at the minimum point. For |z_0| > 1 the term
   (1 - |z_0|^2) Lap U(z_0) is <= 0 and the inequality L U(z_0) > 0 is lost: L is degenerate on |z| = 1 and has the wrong
   sign outside. The zeroth-order term -4m^2 has the good sign everywhere; the obstruction is only the principal part.
2. After Step 2 every point sits at rho in [0,1], so 1 is never a problem for the *domain*. What fails for an exterior
   pair is the **ordering**: the comparison point must lie inside the disc |z| <= rho(b) on whose boundary U = F_n >= 0 is
   known. When ab > A we have rho(a) > rho(b): the inner point a is, after inversion, *closer to the testing circle*
   than the outermost point b, so it lies outside the region controlled by the boundary data. Continuing U from
   |z| = s_0 outward to larger s is the ill-posed direction (the modes B_k(s)/B_k(s_0) grow like (s/s_0)^k), and the
   Fejer boundary data, which has zeros, does not stay nonnegative: this is precisely the n >= 19 failure.
3. So the true condition is not "inside the disk" but "the test point (outermost in r) is also the point nearest the
   circle in |log r| (H = 0), or in rho (H > 0)". Khandhawit's Thm 1.2 is the special case b <= 1.

**Derived remark (mine; short argument, PROVED modulo the papers' lemmas, please double-check).** Test instead at the
point i with the *largest rho* (nearest the circle). Then U >= 0 holds at ALL other points, and the identity becomes
  n alpha_i^m + sum_{j != i} alpha_j^m U_j = sum_j alpha_j^m B_0(rho_j)/B_0(rho_i) <= sum_j alpha_j^m,
i.e. **(n - 1) alpha_i^m <= sum_{j != i} alpha_j^m** with alpha = max(1, r^2) at H = 0. This holds for every solution and
every n. It is not a contradiction (points far outside carry large weights), but it is an unconditional a priori
constraint: the point nearest the circle cannot have the largest weight unless the configuration is a polygon.

## 3. The Fejer / positivity mechanism and what breaks

### 3.1 What inequality is needed
- Directed (Shmalo all H; Khandhawit Lemma 3.2): **K(a, b, th) = W_b(a, th) > 0 for all 0 <= a < b, all th.**
- Paired (Khandhawit): **V(r, s, th) > 0 for all 0 < r < s, all th**, where V symmetrises the directed test over the two
  points with the forced weights s^{2m}, r^{2m}. Sufficient chain actually certified:
  A_l PSD for all l  =>  B_m(y) PD for all y  =>  M(r, s) PD for r != s  =>  V > 0  =>  equal radii  =>  polygon.
  Each arrow loses information; only the last scalar inequality is needed.

### 3.2 What turns negative at n = 19 (directed test) — PAPER, proof re-read in full
Large-radius limit, H = 0: with a = x b, b -> infinity, A_k(xb)/A_k(b) -> x^{2m-k}, so
W_b -> Lambda(x, th) = 1 + 2 sum_k (1 - k/n) x^{2m-k} cos k th. At the first Fejer zero th* = 2 pi/n, Lambda(1, th*) = 0 and
  d/dx Lambda(1, th*) = -2m + 1/sin^2(pi/n).
This is > 0 iff roughly n^2/pi^2 > 2(n - 1), i.e. **n >= 19** (n = 18: -0.84; n = 19: +0.91). So Lambda < 0 for x slightly
below 1. Explicit: R = 1, H = 0, b = 1000, a = 999, cos th = 0.945817: W = -4.157e-4 (exact arithmetic, PAPER).
Khandhawit's example: R = 1000 (outer), r/R = 0.9985, cos th = 0.9463, K < -3/5000.
My float scan (NUMERICAL EVIDENCE, code/paired_test_scan.py) reproduces this: min K > 0 for n <= 18, min K = -1.7e-4 at
n = 19, and the failure deepens fast (-0.13 at n = 30, -0.77 at n = 60, -13.7 at n = 607), always at th ~ +-2 pi/n,
a/b = 1 - O(1/n..1e-2), large radius.
Interpretation: the bad single point is a point *just inside the outer circle, one polygon step away from the test
point, with everything far outside the testing circle*. The first-order loss is a competition between the radial decay
rate 2m - k of mode k and the curvature of the Fejer zero, ~ n^2/pi^2.
The directed *matrix* T already fails at n = 9 (large-R limit, eigenvalue 4m(1 - cos(pi/n)) - 2 < 0 on a sine vector).

### 3.3 What turns negative at n = 607 (paired test) — PAPER (via paraphrase), not independently verified
NOT the needed inequality V > 0. What fails is the *sufficient matrix criterion*:
- the Toeplitz coefficient matrix A_88240 (middle of the range 0..183,315) has a negative eigenvalue (~ -3.7e-4 on a
  unit vector), and
- the generator B_606(y) = Toep(m, b_1(y), ..., b_m(y)) has a negative eigenvalue at e^{-2y} = 221/730, i.e. radius
  e^y ~ 1.82 (or 0.55 by inversion) relative to the testing circle — a *moderate* radius, not the large-radius limit.
The witness vectors are generic integer vectors, not Fejer vectors z_th; the paper stresses that a negative matrix
direction "need not be an angular vector". At n = 32769 even M(r, s) is indefinite (r = 2, s = 2(1 + 1e-12), block
vector with entries -2, 3, -3, 2 summing to zero), again not on a z_th.
B is the infinitesimal version of M: M(e^{a + eps}, e^a) = J + (eps^2/2) B(a)^{o2} + ..., (Hadamard square), so the
paired test near r = s is governed by the scalar
  **Q(a, th) = (1/n) z_th^* B(a)^{o2} z_th = m^2 + 2 sum_k (1 - k/n) b_k(a)^2 cos k th**
at the Fejer zeros th = 2 pi l/n (elsewhere F_n > 0 dominates).

### 3.4 Method failure or hint of a counterexample? (my assessment + NUMERICAL EVIDENCE)
- n = 19: **method only**, said explicitly in both papers. A single badly placed point is not excluded by one test, but
  nothing says n points can realise it. Also the bad point is a near-polygon configuration at large radius, and L2 of
  the README (infinitesimal rigidity) already excludes genuine solutions near polygons.
- n = 607: **method only, and a weaker statement than at 19**: the scalar inequality that the argument needs has not
  been shown to fail anywhere. My float scans (NOT proofs):
  * n = 607 and n = 1000, r = e^{a + eps}, s = e^a, a in [0, 12], eps in [1e-4, 3], 16n angles:
    min V/(2(rs)^m) > 0 throughout; the minimum *relative* margin V/(2(rs)^m (cosh(m eps) - 1)) is 0.00247 (n = 607) and
    0.00150 (n = 1000), attained at the largest a, smallest eps, th = pi (l = n/2).
  * Large-radius limit V_inf(tau, th) = cosh(m tau) + 2 sum_k (1 - k/n) cosh((m - k) tau) cos k th: for n = 4, 19, 100, 607,
    608, 1000, 4000, 20000 the minimum relative margin is ~ 1.5/n, at tau -> 0, th = pi.
  * Closed form at tau -> 0, th = 2 pi l/n: Q_inf = m^2 + 2 sum_k (1 - k/n)(m - k)^2 cos(2 pi k l/n); min over l is at
    l = n/2 and equals 1.5 n - 2 for even n (n = 4: 4; 60: 88; 606: 907; 1000: 1498; 10^5: 149998). Positive, growing
    linearly, but relative margin Q_inf/m^2 -> 0.
  So the **extremal bad case of the paired test is: two points at almost the same, very large (or by inversion very
  small) radius, diametrically opposite (th ~ pi)**, with margin O(1/n) relative to the leading term — thin but positive
  for every n tested up to 2e4 (limit) / 1e3 (full range). Contrast with the directed test whose bad case is th ~ 2 pi/n.
  I found no sign that V > 0 fails. (Caveat: the full-range scan stops at n = 1000; grid, not interval arithmetic;
  mixed case r > 1 > s was not scanned — there the diagonal term is larger, Lemma 4.1.)
- Where a counterexample would have to live, if one exists (all n-independent facts PAPER, inference mine):
  it must have at least two distinct radii; its outermost point b must have another point a < b with a b > 1 + H
  (so b > sqrt(1 + H): **something strictly outside the testing circle, and a second point outside the inverted circle
  of radius (1+H)/b**); n >= 607 at H = 0 (n >= 19 for H > 0); for the outermost point some other point must sit where
  K < 0, which for large radius means within O(1/n) relative radius and near angle +-2 pi/n of it. So candidate bad
  configurations are perturbed polygons far outside the circle, or two concentric near-polygonal shells. Both papers'
  numerics and the README numerics give no positive evidence that such a solution exists.

## 4. Remarks in the papers

### 4.1 Approaches for all n
- Shmalo: none proposed. States only that the outermost-point test "cannot by itself reach nineteen or more points".
- Khandhawit (as paraphrased): poses as THE open question whether V(r, s, th) > 0 for all n >= 3, 0 < r < s, all th, which
  would give the full conjecture by Props 3.4 + 3.1; notes matrix failure does not settle it; leaves the first failure
  of M (between 607 and 32769) unresolved; no numerical scan of V beyond 606 reported; no asymptotic (n -> infinity)
  statement; says the pair weights s^{2m}, r^{2m} are forced; does not study test kernels other than Fejer's.
- Neither paper mentions: infinitesimal rigidity (README L2), the H -> infinity limit (README L1), continuation in H,
  the Lorentz/wave-harmonic form, or the polynomial identity. **L1, L2 appear to be new relative to both preprints**
  (to the extent I could read Khandhawit). Shmalo's stability theorem is a quantitative cousin of L2 but only for
  n <= 18 or under condition (b).

### 4.2 Coincident points
- Khandhawit Section 2 (paraphrase): "the arguments apply to lists with repetitions as long as R > 0" (R = max radius).
- Shmalo uses distinctness only for b > 0 and for the final "the n - 1 angles are distinct" step.
- Consequence (my deduction, PROVED given the papers' positivity results): let x_1..x_n be a multiset solution with
  b > 0. The test at an outermost point forces every other point to have r_j = b and F_n(theta_j - theta_1) = 0, hence
  theta_j != theta_1; applying this at every point, all points are distinct. So **there are no coincident-point
  solutions other than "all points at 0"** when n <= 18 (all H >= 0), when n <= 606 (H = 0), or for any n under condition
  (b). In particular not for n = 4, 5. Collisions therefore cannot occur along an H-continuation path for n <= 18.

### 4.3 Shifted version H > 0
- Shmalo treats all H >= 0 uniformly: the disc case via the rescaling (rho, alpha) (condition a b <= R^2 + H gets *weaker*
  as H grows — for H >= b^2 - R^2 it is automatic); the exterior case via variables (eta, z) in [0,1) x [0,1/4] that no
  longer contain H. The n >= 19 failure is exhibited at H = 0.
- Khandhawit: H = 0 only; cites Bosuwan (n = 3) and Shmalo (n <= 18, all H). **So for H > 0 the best result is n <= 18;
  19 <= n <= 606 with H > 0 is open** unless the paired argument is redone with A_k(r) in place of f_k(r) (the inversion
  symmetry g_k(r) = g_k(1/r) becomes r <-> A/r, weights (r^2/A)^m; looks routine but is not done).
- Observation (mine, from Shmalo's condition (b)): for fixed configuration size b, the conjecture holds outright once
  H >= b^2 - 1. Combined with an a priori bound on b this is exactly README step (3); it makes "large finite H" in L1
  rigorous *given* a bound on b.

## 5. Assessment: three most promising ways beyond 606

1. **Prove the paired scalar inequality V > 0 directly (not through matrices).** Reasons: it is the only thing the
   argument needs; it is a 3-parameter (r, s, th) inequality per n; every matrix-level failure found so far is on
   non-angular vectors; my scans show it holding at n = 607, 1000 with the minimum in an identifiable corner
   (r/s -> 1, radius -> infinity, th = pi) where the limit is the explicit function V_inf with second-order coefficient
   Q_inf >= 1.5n - 2. Concrete programme: (i) prove V_inf > 0 for all n in closed form (geometric sums; cosh((m-k)tau) is
   a sum of two exponentials in k); (ii) prove Q(a, 2 pi l/n) > 0 for all a (monotonicity in a towards the limit is
   suggested by the scan: 0.070 at a = 4 down to 0.0025 at a = 12 for n = 607); (iii) handle the region away from
   r = s, where F_n + cosh(m Delta) - 1 dominates. Risk: margin is only O(1/n) relative, so crude bounds will not do,
   and V > 0 might still fail at some n > 1000 at moderate radius (the generator fails at radius ~1.8) — a scan for
   n in 607..5000 at moderate a with a fine eps grid is the cheap first step and could also *refute* this route.
2. **Use more than one test: combine the max-principle region with the Fejer region, and other nonnegative kernels.**
   The max principle (Thm 7.1 / Lemma 4.4) holds for ANY nonnegative trigonometric polynomial h of degree <= m as
   boundary data, not just F_n; and any such h gives an identity sum_j (...) = const. The Fejer kernel is needed only
   for its zeros at the polygon angles. The failure at n >= 19 is produced by one specific kernel at one specific point
   (th ~ 2 pi/n, a/b ~ 1). So: (a) for each bad pair (a, th) choose a different nonnegative h with zeros at 2 pi l/n —
   e.g. F_n times a nonnegative low-degree factor is not available at degree <= m, but h = |q(e^{i th})|^2 with q of
   degree <= m vanishing on a subset of the roots plus the remaining-zero bookkeeping, or Jackson/de la Vallee-Poussin
   type weights for the *radial* decision (all radii equal) followed by Fejer for the angles; this is an LP/SDP over
   the cone of nonnegative trigonometric polynomials (Fejer-Riesz), for which duality either produces a certificate or
   an explicit obstruction measure telling us where a counterexample must concentrate; (b) use the unconditional
   inequality (n - 1) alpha_i^m <= sum_{j != i} alpha_j^m of Section 2 together with the tests at several points.
   Reason: the two-step structure "first force equal radii, then angles" does not need zeros in step one, and the
   present papers never optimise the kernel.
3. **Homotopy in H anchored by Shmalo's condition (b) and README L1/L2.** Reasons: for H >= b^2 - 1 the conjecture is a
   theorem for every n (condition (b) is automatic), so the "start at H = infinity" step is rigorous given an a priori
   bound b <= C(n) (README step 3); collisions are excluded wherever a positivity test holds (4.2); L2 gives that the
   polygon branch is nondegenerate for all H, so any counterexample branch must be born at a fold away from the polygon
   family and can never touch it. What remains is README step (5), excluding folds — hard, but the papers give a new
   tool for it: any hypothetical non-polygon solution has an outermost point b and another point with a b > 1 + H and
   K(a, b, theta) < 0, which localises it (Section 3.4). Proving an a priori bound of the form b^2 <= 1 + H + c for
   solutions (e.g. from the alpha-weight inequality) would close the argument for all H above an explicit threshold
   and is the most tractable sub-goal.
   (Lower priority alternatives: an asymptotic n -> infinity proof of V > 0 plus a finite computation in between; a
   proof-assistant formalisation of the 606 certificate does not extend the range.)

## Code written for this report (float checks only, not proofs)
- `code/paired_test_scan.py` — scans min of K, of V/(2(rs)^m), and of Q(a, 2 pi l/n) over a grid (validated: reproduces
  first K-failure at n = 19 at th ~ 2 pi/n, large radius).
- `code/paired_limit_scan.py` — large-radius limit V_inf.
- `code/q_infinity.py` — Q_inf(n, l).
