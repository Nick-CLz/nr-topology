# N4-assembly: steps 4 and 5, the use of earlier results of the paper, and the reduction to TARGET T

Status: FINAL (one verification pass, 26-27 December 2026).

Object of the review: `notes/NEGATIVE-SHIFTS-handoff.md`, steps 4 and 5 of the chain, the results of
`paper/main.tex` that these steps use, and the reduction of the theorem (n >= 30, -1 <= H < 0) to TARGET T.
Reference material, used but not trusted: `notes/negative-shifts-wip/` (in particular `P4-assembly-section.tex`,
which contains the full statements that the handoff abbreviates) and `paper/main.tex`.

**Verdict for this part: VERIFIED WITH CORRECTIONS.** I found no error and no gap of substance in steps 4 and 5 and
in the reduction to TARGET T. Every correction concerns wording: hypotheses that the handoff leaves out, and lines
that Remark 7.2 of the paper leaves out. One input of step 5 in the application, "G is nonincreasing", is supplied
by steps 6-8; it is not part of this review and is marked NOT VERIFIED here (it was only tested numerically).
No counterexample was found in the attempts to break the statements (Section 2.6).

Notation as in the handoff: m = n-1, a = m/n, c_k = 1 - k/n, g_k(C) = [w^k](C + w + 1/w)^m, beta_k = C g_k'/g_k,
g_e, g_o = even/odd solution of (C^2-4) g'' + (1-2m) C g' + (m^2-nu) g = 0, b_e, b_o = C d/dC log,
tb_k = b_e(.;k^2) on (0,2) and = beta_k on [2,inf), Lambda_k = int tb_k dC/C over [C_2, C_1],
M_J(theta; zeta) = sum over k = -m..m of c_k prod_j tb_k(zeta_j) e^{ik theta} (c and tb taken at abs k).
From the paper (p = m): u(y;kappa) = e^{(m-kappa)y} 2F1(-m, kappa-m; kappa+1; e^{-2y}), psi = u/sinh^m y,
b(y;nu) = d/dy log u(y; sqrt nu), chi = m coth y - b. In the tables "abs" replaces the absolute value bars.
Script names are abbreviated: `b1` stands for `code/referee/N4-assembly_b1_stieltjes.py`, and so on (list in Section 3).

## 1. Table of the checked statements

### (a) Step 4: expansion of M

| # | Statement | Verdict | How it was checked |
|---|-----------|---------|--------------------|
| a1 | M(theta) = sum over i >= 1 of 1/(2i)! times the integral of M_{2i}(theta; e^{s_1},...,e^{s_{2i}}) over the cube [log C_2, log C_1]^{2i}. Only even J occur. The terms k = +-m vanish (tb_m = 0), although c_m = 1/n is not 0 | VERIFIED | By hand: cosh x - 1 = sum x^{2i}/(2i)!; Lambda_k^J is the integral of prod_j tb_k(e^{s_j}) over the cube (Fubini for a bounded Borel function on a bounded cube); the sum over k is finite. Numerically (m = 29, (C_2, C_1) = (1.3, 2.9)): the series over even J against M(theta), relative deviation 1.2e-39 (`d1`, part 5) |
| a2 | tb_k is a bounded Borel function on (0,inf): 0 <= tb_k <= beta_k <= m-k; it is continuous on (0,2) and on [2,inf) (in fact also at C = 2) | VERIFIED | By hand. m-k even: b_e(.;k^2) = beta_k. m-k odd: 0 < b_e < b_o = beta_k, because b_o - b_e = C (1-C^2/4)^(m-1/2)/(g_e g_o) > 0 (Wronskian, re-derived) with g_e, g_o > 0 on (0,2) for nu < m(m+1) (re-derived from the Liouville form by convexity), and b_e > 0 for nu < m^2 (row e3). Left limit at 2: b_e -> (m^2-nu)/(2m-1) (exponents 0 and m+1/2 at the singular point, and g_e >= (1-C^2/4)^(m/2) excludes the pure second solution). Exact and numerical: `d1`, parts 1, 2 (m = 29, 30, all k, 11 values of C in [1e-6, 1.999999]) |
| a3 | Tuples with an entry equal to 2 form a null set of the cube; they are nevertheless covered, because beta_k(2) = (m^2-k^2)/(2m-1) (scalar factor 1/(2m-1)) | VERIFIED | By hand; exact for m <= 60 (`c1`, part 2); the coefficient identity of row d1 was tested with entries equal to 2 |

### (b) The statement taken from Remark 7.2 (rem:second), p = m, pointwise in y

| # | Statement | Verdict | How it was checked |
|---|-----------|---------|--------------------|
| b1 | The equations of Lemma 6.1 (lem:ode) (i), (ii) and the asymptotic relation (eq:psiinf), with its y-derivative, for complex kappa with Re kappa > -1 | VERIFIED WITH CORRECTION | The lemma is stated for kappa >= 0 only, and the Remark uses it for complex kappa. The proof of (i) is an identity between rational functions of kappa and holds verbatim; for p = m the asymptotics are read off from a finite sum. sympy, m = 1..5, symbolic kappa (`b2`, part 1). See 2.1 (S1) |
| b2 | Energy identity; psi(y;kappa) != 0 for Re kappa > 0; chi(y;.) is analytic in C minus (-inf,0], and Im chi > 0 for Im nu > 0 | VERIFIED | By hand (2.1, lines 2, 3). 0 violations of Im chi > 0 at 1800 random points (`b1`, part 1) |
| b3 | Boundary values on the cut: the Wronskian of psi(.; i sqrt s) and its conjugate is the constant 2 i sqrt(s) 4^m; psi(y; i sqrt s) != 0; Im chi(y; -s+i0) = 4^m sqrt(s)/abs(psi(y; i sqrt s))^2 > 0 | VERIFIED | By hand (2.1, line 4). Numerically at 320 digits, m in {1,2,3,7,29,30}, y in {0.02, 0.3, 1, 2.5}: relative deviation 1.3e-199 (`b1`, part 1) |
| b4 | Growth: 0 < chi(y;nu) <= sqrt(nu + m(m+1)/sinh^2 y) for nu > 0; hence the Herglotz representation has no linear term | VERIFIED WITH CORRECTION | The bound: by hand, and 0 violations at 1800 points. "Hence no linear term" is correct, but it needs one sentence which the Remark does not contain: the measure is carried by (-inf,0]. See 2.1 (S2) |
| b5 | No point mass at 0; the density on (-inf,0) is Im chi(-s+i0)/pi; the formula chi(y;nu) = chi(y;0) + (nu/pi) int_0^inf 4^m sqrt(s) abs(psi)^-2 ds/(s(s+nu)); convergence of the integrals | VERIFIED WITH CORRECTION | By hand; the statements (S3), (S4) of 2.1 are used but not written in the Remark. The chi-formula numerically: part of the 288 comparisons of row b6 |
| b6 | For every y > 0 and every nu >= 0: b(y;nu) = (m^2-nu) int_0^inf rho_y(s)/(s+nu) ds with rho_y(s) = 4^m sqrt(s)/(pi (s+m^2) abs(psi(y; i sqrt s))^2) > 0 | VERIFIED | Follows from b1-b5 and b(y;nu) = chi(y;m^2) - chi(y;nu) (u(y;m) = 1). Numerically at 45 digits plus adapted guard digits: m in {1,2,3,7,29,30}, y in {0.02, 0.3, 1, 2.5}, nu in {0, 0.37, 1, 4, (m-1)^2, m^2-0.001, m^2, (m+1)^2, 5m^2, m^2/3}: 288 comparisons, max relative deviation 3.9e-58 (`b1`, parts 1-3) |

### (c) From b to the Fourier coefficients

| # | Statement | Verdict | How it was checked |
|---|-----------|---------|--------------------|
| c1 | For p = m: h_k(y) = g_k(2 cosh y), and beta_k(C) = coth(y) b(y;k^2) for C = 2 cosh y, y > 0 | VERIFIED | By hand (w = -e^{i psi} in the definition of h_k; d/dy = 2 sinh(y) d/dC; u(.;k) is a positive multiple of h_k). Exact for m <= 12; numerically 2.2e-58 for m in {2,3,7,29,30} (`c1`, parts 1, 3) |
| c2 | The numbers 1/(s+k^2), k in Z, are the Fourier coefficients of the positive function w_s(theta) = pi cosh(sqrt s (pi - theta))/(sqrt s sinh(pi sqrt s)), 0 <= theta <= 2 pi | VERIFIED | By hand; numerically 1.1e-37 (`c1`, part 4) |
| c3 | For C > 2 the function K_C = coth(y) int_0^inf rho_y(s) w_s ds is positive and integrable, and its Fourier coefficients are coth(y) int rho_y(s) ds/(s+k^2) for all k in Z. Hence the numbers beta_k(C)/(m^2-k^2), abs k < m, are Fourier coefficients of one positive integrable function | VERIFIED | By hand: by Tonelli the mean of K_C is coth(y) int rho_y ds/s = beta_0(C)/m^2 < inf, then Fubini. Direct double integration (Fubini not used): m = 3, y = 0.7 and m = 5, y = 0.25, all 0 <= k < m, relative deviation <= 1.4e-19 (`c2`). A consequence tested for m in {3,7,29,30}, y in {0.02, 0.3, 1.2}: the Toeplitz matrices of order 3m of the sequence coth(y) int rho_y/(s+k^2) are positive definite (all LDL pivots positive and stable under 150 more digits); the same test rejects the known non-example C = 0.745, m = 29 (`c1`, part 5) |
| c4 | Value at C = 2: beta_k(2) = (m^2-k^2)/(2m-1) | VERIFIED | By hand: g_k(2) = binom(2m, m+k), g_k'(2) = m binom(2m-2, m-1+k). Exact for m <= 60 (`c1`, part 2) |

### (d) Step 4: reduction of M_J >= 0 to P >= 0

| # | Statement | Verdict | How it was checked |
|---|-----------|---------|--------------------|
| d1 | For abs k <= m: c_k prod_j tb_k(zeta_j) = m^(2N) (2m-1)^(-N_2) omega(abs(k)/m) prod over zeta_j > 2 of K^_{zeta_j}(k), where N = number of entries >= 2, N_2 = number of entries equal to 2. Hence M_J(.;zeta) is a positive multiple of P_zeta * K * ... * K (normalized convolutions), and M_J >= 0 follows from P_zeta >= 0 | VERIFIED | By hand: both sides vanish for k = +-m (omega(1) = 0, tb_m = 0); a trigonometric polynomial P >= 0 convolved with a nonnegative integrable K is the nonnegative trigonometric polynomial with the coefficients P^(k) K^(k). Numerically for random tuples with entries < 2, = 2, > 2 and m in {5, 29, 30}: relative deviation 2.3e-50 (`d1`, part 3) |
| d2 | All zeta_j >= 2: P_zeta = m^(-2J) sum c_k (m^2-k^2)^J e^{ik theta} >= 0 by Theorem 1.2 (thm:cosine) for phi(nu) = (m^2-nu)^J; the hypotheses (eq:cm) of the theorem hold | VERIFIED | Hypotheses: by hand, (-1)^j phi^(j) = J(J-1)...(J-j+1)(m^2-nu)^(J-j) >= 0; symbolic check (`d1`, part 4). Theorem 1.2 itself (Sections 4, 5 of the paper) was not re-proved in this review; exact nonnegativity (Sturm sequences) in 78 cases: m = 2..12 with J = 1..6, and m = 29, 30 with J in {1,2,3,4,6,10}. For m >= 3 the statement also follows from step 5 itself with lambda = 2J, without Theorem 1.2 (Section 2.4, `e4`) |

### (e) Step 5

| # | Statement | Verdict | How it was checked |
|---|-----------|---------|--------------------|
| e1 | Poisson summation: if omega in C^2[0,1] is real and omega(1) = 0, then omega^(xi) = int_0^1 omega(x) cos(xi x) dx = O(xi^-2), and sum over k = -m..m of omega(abs(k)/m) e^{ik theta} = 2m sum over l in Z of omega^(m(theta + 2 pi l)) | VERIFIED | By hand; the proof of Lemma lem:poisson in the draft section is correct (xi^2 omega^ = omega'(1) cos xi - omega'(0) - int omega'' cos(xi x) dx; the series is a continuous periodic function whose k-th Fourier coefficient is Omega(k/m)/m by Fourier inversion; uniqueness). The corner of the even extension at 0 only limits the decay to xi^-2; omega(1) = 0 is needed for continuity. Numerically 1.1e-40 for three test functions (corner at 0 only; corners at 0 and 1; generic) and m in {1,2,5,29,30}; if omega(1) != 0 the formula fails by exactly -omega(1) cos(m theta) (`e1`) |
| e2 | Integrating-factor lemma | VERIFIED WITH CORRECTION | Correct with the hypotheses: omega in C^1[0,1] real (C^2 in the draft), omega(1) = 0, lambda > 0, G = -omega' - lambda x omega nonincreasing on [0,1], G(1) >= 0. Then e^{xi^2/(2 lambda)} omega^(xi) is nondecreasing on [0,inf), so omega^(xi) >= omega^(0) e^{-xi^2/(2 lambda)} for all real xi; "> 0" needs omega^(0) > 0. The handoff states only the last two hypotheses; without omega(1) = 0 the statement is false (Section 2.2). Identity xi omega^ + lambda (omega^)' = int_0^1 G sin(xi x) dx: 2.8e-27; an example shows that G(1) >= 0 is needed (`e1`) |
| e3 | In the application: omega is real analytic in a neighbourhood of [0,1] (including x = 1); omega(1) = omega'(1) = 0 for J >= 2, so G(1) = 0; omega > 0 on [0,1), so omega^(0) > 0; lambda = 2 sigma(0) > 0 | VERIFIED | By hand: g_e(C;nu) >= (1-C^2/4)^(m/2) > 0 for real nu <= m(m+1), so b_e is analytic for nu < m(m+1), an interval which contains [0, m^2]; b_e(.;m^2) = 0 because g_e(.;m^2) = 1; d b_e/d nu < 0 for all nu < m(m+1) (Wronskian in nu, Section 2.3), hence b_e > 0 and sigma > 0 for nu < m^2. This gives lambda > 0 without step 7 (step 7(i) gives lambda >= J). Checks: `b2`, parts 2-4; `e2` (H1, H2, H3) |
| e4 | In the application G is nonincreasing on [0,1] (tuples with at least one entry < 2) | NOT VERIFIED (not part of this review) | This is the content of steps 6-8. Checked here only: the identity of step 6 for arbitrary functions A_j (symbolic, `e5`); numerically for m = 29, 30 on 245 tuples: the bracket of step 6 divided by sigma is >= 0.2838 (m = 29) and >= 0.2854 (m = 30), and omega^(xi) >= omega^(0) e^{-xi^2/(2 lambda)} on (0, 80] (`e2`, H4, H5) |

### (f) Reduction of the theorem to TARGET T

| # | Statement | Verdict | How it was checked |
|---|-----------|---------|--------------------|
| f1 | For the integer exponent m, every real H and all x in C^n: the coefficient of e^{-ik vartheta} of sum_j (H + abs(e^{i vartheta} - x_j)^2)^m is (-1)^k sum_j f_k(r_j) e^{ik theta_j} with f_k(r) = sum_l gamma_{k,l} r^(2l+k) (H+1+r^2)^(m-2l-k); the function is a real trigonometric polynomial of degree <= m, so it is constant if and only if these coefficients vanish for 1 <= k <= m | VERIFIED | By hand (multinomial theorem). Lemma 2.2 of the paper is stated for admissible radii; for integer exponents the computation does not need admissibility (the draft section says so). Exact for m = 2..5, H in {-3, -1, -1/2, 0, 2}, including a point at the origin (`f1`, part 1) |
| f2 | For H >= -1: f_k > 0 on (0,inf), f_k(0) = 0 for k >= 1, f_k(r)/r^m = g_k(C(r)) with C(r) = (H+1+r^2)/r; for H = -1: C(r) = r | VERIFIED | By hand; exact for m <= 12 (`f1`, part 2) |
| f3 | d log C/d log r = (r^2-H-1)/(r^2+H+1), of absolute value <= 1 exactly when H >= -1; hence tau <= l | VERIFIED | By hand; exact in 286 pairs; for H = -2 an example with tau > l (`f1`, part 3) |
| f4 | Kernel of Proposition 3.1 (prop:criterion) with w(r) = r^m: V(r,s,theta) = [cosh(m l) - cosh(m tau)] + Vcal(C(r), C(s), theta) if C(r) != C(s), and V = cosh(m l) - 1 + F_n(theta) > 0 if C(r) = C(s), r != s | VERIFIED | By hand (L_m = 0 because g_m = 1). Exact, coefficient by coefficient, for 286 pairs with m up to 30 and H in a list including -1, of which 30 pairs have C(r) = C(s), r != s (`f1`, part 3) |
| f5 | Proposition 3.1: the proof was re-derived (sum of K equals n; pairing identity; points at the origin contribute 1; n' = n is forced; equal radii give F_n) and the proposition applies with A = (0,inf), w = r^m | VERIFIED | By hand; the pairing identity and the summed identity are exact for 96 configurations of arbitrary points, with points at the origin and equal radii (`f1`, part 4) |
| f6 | TARGET T implies: for n >= 30 and every H >= -1 the sum is constant on the unit circle if and only if x is a regular n-gon (x != 0). For H = -1 the whole range C in (0,inf) of T is used; for H > -1 only C >= 2 sqrt(H+1) | VERIFIED | By hand; regular n-gons (n = 3, 4, 6) give constant sums for H in {-1, -1/3, 0}, a perturbed one does not (`f1`, part 5). TARGET T itself is conditional on steps 1-3 and 6-8, which are not part of this review |
| g | Numbers of the cited results: Theorem 1.1 = thm:main, Theorem 1.2 = thm:cosine, Proposition 3.1 = prop:criterion, Remark 7.2 = rem:second, Proposition 9.3 = prop:negative | VERIFIED | Counted from the counters in the source of `paper/main.tex` (theorem, lemma, proposition, remark share one counter per section); the paper was not compiled |

## 2. Details for everything that is not plainly VERIFIED

### 2.1 Remark 7.2 as a proof of the pointwise formula (rows b1-b6)

The Remark integrates over y before it states the result, but each line before that integration is a statement for a
fixed y > 0; so the pointwise formula is what the Remark proves. I checked the lines in order (p = m; for p = m all
functions are finite sums: u = e^{(m-kappa)y} sum_{l=0}^m a_l(kappa) e^{-2ly}, a_l = (-m)_l (kappa-m)_l/((kappa+1)_l l!)).

1. "u and psi are analytic in kappa for Re kappa > -1": true; the a_l are rational in kappa with poles at -1, ..., -l only.
2. Energy identity for Re kappa > 0: it needs the equation psi'' = (kappa^2 + m(m+1)/sinh^2 y) psi and the relations
   psi = 2^m e^{-kappa y}(1 + O(e^{-2y})), psi' = 2^m e^{-kappa y}(-kappa + O(e^{-2y})) for complex kappa: statement (S1)
   below. With them, integration by parts on (y,inf) gives the displayed identity. Correct.
3. "So psi(y) != 0, and chi(y;.) is analytic in C minus (-inf,0] and maps the upper half-plane into itself": if
   psi(y) = 0, the imaginary part of the identity gives Im(nu) int abs(psi)^2 = 0, and for real nu (then nu > 0, because
   Re kappa > 0) the real part gives that a sum of nonnegative integrals vanishes; in both cases psi = 0 on (y,inf),
   against the asymptotics. Further Im chi = Im(nu) int_y^inf abs(psi)^2 dv / abs(psi(y))^2. Correct.
4. Boundary values: psi(y;kappa) is continuous on Re kappa >= 0. For kappa = iw, w = sqrt(s) > 0, the functions
   psi(.;iw) and its conjugate psi(.;-iw) solve the same real equation, so their Wronskian psi psibar' - psi' psibar is
   constant; by the asymptotics it equals 2iw 4^m; it also equals -2i Im(psi' psibar). Hence psi(y;iw) != 0 and
   Im chi(y;-s+i0) = Im(-psi' psibar)/abs(psi)^2 = 4^m sqrt(s)/abs(psi(y; i sqrt s))^2. The point -s+i0 corresponds to
   kappa -> i sqrt(s) from Re kappa > 0. Correct.
5. Growth for nu > 0: psi > 0, psi'' > 0, psi -> 0, so psi' < 0, and with q(v) = nu + m(m+1)/sinh^2 v (decreasing):
   psi'(y)^2 = -2 int_y^inf psi' psi'' dv = -2 int q psi psi' dv <= q(y) psi(y)^2. So 0 < chi <= sqrt(q(y)). Correct.
6. "Therefore the Herglotz representation has no linear term": correct, but it uses (S2) below without saying so.
7. "As chi(y;.) is continuous at 0, it can be written in the form ...": correct; it uses (S3) and (S4) below.
8. b(y;nu) = chi(y;m^2) - chi(y;nu): true because u(y;m) = 1 (a_l(m) = 0 for l >= 1), so b(y;m^2) = 0. With
   m^2/(s(s+m^2)) - nu/(s(s+nu)) = (m^2-nu)/((s+m^2)(s+nu)) this is the formula of row b6. It holds for all nu in
   C minus (-inf,0], in particular for all nu >= 0, including nu = 0 (int rho_y ds/s = b(y;0)/m^2) and nu > m^2.
   Convergence: rho_y(s) = O(sqrt s) as s -> 0, and rho_y(s) ~ 1/(pi sqrt s) as s -> inf, because
   abs(psi(y; i sqrt s))^2 -> 4^m (a_l(kappa) -> (-m)_l/l!, so u e^{(kappa-m)y} -> (1-e^{-2y})^m).

The proof has no gap of substance. The following four statements are used but not written; each has a short proof,
and I suggest adding them (or a reference) if the Remark is cited for the pointwise formula.

- (S1) The equations of Lemma 6.1 (i), (ii) and the relation (eq:psiinf), together with the corresponding relation
  psi' = 2^p e^{-kappa y}(-kappa + O(e^{-2y})) for the derivative, hold for all complex kappa with Re kappa > -1, locally
  uniformly. (Lemma 6.1 says "Let kappa >= 0". Its proof of (i) is the identity
  l(l+kappa) a_l = (p-l+1)(p-kappa-l+1) a_{l-1}, valid for complex kappa. The positivity statement of (ii) is for
  real kappa only; for complex kappa it is replaced by line 3.)
- (S2) The measure mu in chi(nu) = alpha + beta nu + int (1/(t-nu) - t/(1+t^2)) d mu(t) is carried by (-inf,0], because
  chi is analytic and real on (0,inf). Therefore, for real nu >= 1, the integrand divided by nu is bounded in absolute
  value by 2/(1+t^2) and tends to 0 as nu -> +inf; by dominated convergence beta = lim chi(nu)/nu along the positive
  real axis, and the bound of line 5 gives beta = 0. (For a general Nevanlinna function beta is a limit along the
  imaginary axis; growth on the real axis suffices here only because of the support of mu.)
- (S3) On (-inf,0) the measure has the continuous density Im chi(-s+i0)/pi. This is the Stieltjes inversion formula,
  applicable because Im chi(t+i eps) -> Im chi(t+i0) locally uniformly on (-inf,0) (psi(y;kappa) is continuous and
  different from 0 on the closed half-plane Re kappa >= 0, by lines 3, 4 and psi(y;0) > 0).
- (S4) mu has no point mass at 0, and int_0^1 Im chi(-s+i0) ds/s < inf: chi(y;nu) = -psi'(y; sqrt nu)/psi(y; sqrt nu) is
  bounded near nu = 0 because psi(y;0) > 0 (Lemma 6.1(ii) for kappa = 0), so mu({0}) = lim eps Im chi(i eps) = 0; and
  Im chi(-s+i0) = O(sqrt s). Then chi(0) = alpha - int (1/s - s/(1+s^2)) d mu, and subtraction gives the displayed
  formula. The convergence at infinity is part of the Herglotz representation (int d mu/(1+t^2) < inf).

### 2.2 The integrating-factor lemma (row e2)

The handoff states: "if G = -omega' - lambda x omega is nonincreasing and G(1) >= 0 then
omega^(xi) >= omega^(0) exp(-xi^2/(2 lambda)) > 0". As a statement this is incomplete. The proof uses
xi omega^(xi) = omega(1) sin(xi) - int_0^1 omega' sin(xi x) dx, so that
xi omega^ + lambda (omega^)' = omega(1) sin(xi) + int_0^1 G(x) sin(xi x) dx; the term omega(1) sin(xi) has no sign.

Counterexample without omega(1) = 0: omega = 1 - x/2, lambda = 1. Then G = (1-x)^2/2 is nonincreasing on [0,1] and
G(1) = 0, but omega^(3 pi/2) = -0.0835875 < 0 (closed form sin(xi)/(2 xi) + (1-cos xi)/(2 xi^2); `e1`, last line).

Complete statement (as in Lemma lem:if of the draft section, which is correct): omega in C^1[0,1] real with
omega(1) = 0, lambda > 0, G nonincreasing on [0,1], G(1) >= 0. Then G >= 0, the extension of G by 0 is nonincreasing on
[0,inf), int_0^1 G sin(xi x) dx >= 0 for xi > 0, and d/dxi [e^{xi^2/(2 lambda)} omega^] >= 0. The strict inequality
"> 0" needs omega^(0) = int_0^1 omega > 0. In the application all these hypotheses hold (row e3), given row e4.
The Poisson statement likewise needs omega(1) = 0 and omega in C^2[0,1] (row e1); the handoff does not state them.

### 2.3 What step 5 delivers, and what it depends on (rows e3, e4, d2, f6)

- Row e4 is the only input of steps 4, 5 that I did not verify as a proof: "G nonincreasing" is passed on to the
  identity of step 6 (verified symbolically here) and to steps 7, 8 (other verifiers). Given this input, steps 4 and 5
  yield P_zeta > 0 for every tuple with an entry < 2, hence M_J >= 0 for all J >= 2 and M >= 0.
- lambda > 0 does not depend on step 7. With C = 2 cos(phi), Psi(phi) = g_e(2 cos phi; nu)/sin^m(phi) satisfies
  Psi'' = (m(m+1)/sin^2(phi) - nu) Psi, Psi(pi/2) = 1, Psi'(pi/2) = 0 (checked symbolically). For nu <= m(m+1) convexity
  gives Psi >= 1, that is g_e >= (1-C^2/4)^(m/2). With W = Psi d_nu Psi' - Psi' d_nu Psi one has W' = -Psi^2 and
  W(pi/2) = 0, so W(phi) = int_phi^{pi/2} Psi^2 > 0 for phi < pi/2, and from b_e = -cot(phi)(Psi'/Psi + m cot(phi)):
  d b_e/d nu = -cot(phi) W/Psi^2 < 0 for 0 < C < 2 and nu < m(m+1). Since b_e(.;m^2) = 0, this gives b_e > 0 and
  sigma = -(m^2-nu) d_nu log b_e > 0 for nu < m^2. Numerically (`b2`, part 3): identity to 6.8e-43, sign at 120 points.
- Row d2 uses Theorem 1.2 of the paper, which rests on Proposition 4.1 (Sections 4, 5); I did not re-prove it. For
  m >= 3 it is not needed, see 2.4.
- Row f6: TARGET T is conditional on steps 1-3 and 6-8. My verdict covers the implication "T implies the theorem"
  and, inside the proof of T, the implication "steps 1-3, 6-8 imply M >= 0 via steps 4, 5".

### 2.4 The case "all zeta_j >= 2" without Theorem 1.2 (remark, not a correction)

For omega = (1-ax)(1-x^2)^J all sigma_j = 1, lambda = 2J, and the identity of step 6 becomes
G' = -(2x (1-x^2)^(J-1)) J [a - 3x + 4a x^2 + 2(J-1) x^3 D], D = (1-ax)/(1-x^2) > 0 (symbolic check for J = 1..6).
The quadratic a - 3x + 4a x^2 is nonnegative for all x exactly when a >= 3/4, that is m >= 3. Also G(1) = 2(1-a) > 0
for J = 1 and G(1) = 0 for J >= 2. So for m >= 3 and every J >= 1 the lemmas of step 5 give
sum c_k (m^2-k^2)^J e^{ik theta} > 0 directly. This agrees with the exact computation: among the 78 cases tested
only (m, J) = (2, 1) has a zero. For m = 2, J = 1 the function G is not monotone and the lower bound fails
(`e4`), which also shows that the numerical tests of step 5 are able to fail.

### 2.5 Wording and notation in the handoff (minor)

- "zeta" is used for 4/C^2 - 1 (header of the chain, steps 1, 7) and for the entries zeta_j of the tuples in step 4,
  which are values of C. One of the two should be renamed.
- Step 4, "beta_k(C)/(m^2-k^2) are Fourier coefficients of a positive function": this is for abs k < m, the function
  is positive and integrable, but not bounded (its coefficients behave like coth(y)/abs(k) for large k, so it is
  unbounded near theta = 0), and the same function serves all k. The reduction also uses that both sides vanish at
  k = +-m. The form of Lemma lem:stieltjes of the draft, beta_k(C) = (m^2-k^2) K^_C(k) for abs k <= m, is the right one.
- The "Target" paragraph of the handoff does not mention the pairs r != s with C(r) = C(s) (tau = 0), which are not
  covered by T; they are harmless (row f4) and are treated in the proof of Proposition 9.3 and in the draft section.
- Step 5 omits the hypotheses omega(1) = 0, lambda > 0, omega^(0) > 0 (2.2).

### 2.6 Attempts to break the statements (no counterexample found)

`e3` evaluates M_J, P_zeta and the kernel of TARGET T directly (double precision, fine grid in theta), with a pool of
28 values of C from 1e-6 to 1e4 including 1.9999, 2, 2.0001.

- m = 29: min over theta and tuples of M_J(theta)/M_J(0), J in {2,3,4,6,10,40}, classes "all < 2", "all >= 2",
  "mixed", each with and without an entry equal to 2: overall minimum 6.85e-4 (= 0.576/m^2), attained for J = 2 at the
  tuple (7.5/m, 7.5/m), theta = pi. m = 30: 6.42e-4 (0.578/m^2) at (0.25, 0.25). m = 100: 5.94e-5 (0.594/m^2).
- TARGET T on 500 pairs: V > 0 throughout; min V/cosh(m tau) = 3.6e-6 (m = 29), 3.8e-6 (m = 30), 4.3e-5 (m = 100),
  attained at a pair of nearly equal C, where V is close to the Fejer kernel; min of (V - F_n)/(cosh(m tau) - 1)
  = 0.064, 0.063, 0.047 (at large C, where it tends to 0 as it must).
- Outside the claimed range, for information (pool restricted to C <= 1.9): m = 2, 3, 5, 8, 13 give the minima
  8.6e-2, 3.9e-2, 1.9e-2, 8.2e-3, 3.2e-3 of M_J/M_J(0), and V > 0.

These are experiments, not proofs.

### 2.7 Text that looks like instructions

None of the files I read contains text addressed to a verifier. `notes/negative-shifts-wip/BRIEF.md` contains a
section "Rules (binding)" addressed to the earlier prover agents (where to work, what not to change); I treated it
as data and did not act on it. The files in `notes/negative-shifts-wip/` contain absolute scratch paths, as the
handoff already notes (item 5 of "What is left").

## 3. Scripts

All in `code/referee/`. Each was run in its final form; every one ends with "ALL OK" or "PASS". Run times on this
machine are given in brackets.

- `N4-assembly_lib.py`: common functions (g_k, beta_k exactly; u, psi, b, rho_y for C >= 2; series for g_e, g_o with
  nu-jets; b_e, sigma, omega with derivatives). No output.
- `N4-assembly_b1_stieltjes.py 1|2|3` [12 s, 32 s, 30 s]: Wronskian and Im chi on the cut 1.3e-199; Im chi > 0 and the
  growth bound, 0 violations in 1800 points each; the Stieltjes formula for b and the formula for chi, 288 comparisons
  (m = 1, 2, 3, 7 / 29 / 30), max relative deviation 3.9e-58. PASS.
- `N4-assembly_b2_ode.py` [68 s]: Lemma 6.1 (i), (ii) and u(y;m) = 1 for symbolic kappa, m = 1..5; Liouville form and
  z-form of the equation in C for symbolic m, nu; d b_e/d nu < 0 at 120 points and the Wronskian identity to 6.8e-43;
  sigma(C;0) in (1/2, 1] for m in {29, 30, 100, 1000, 10000} (minimum of sigma - 1/2 on the grid: 0.049, 0.048, 0.018,
  0.0025, 0.00032). ALL OK.
- `N4-assembly_c1_fouriercoeff.py` [23 s]: h_k = g_k(2 cosh y) exact; beta_k(2) exact for m <= 60;
  beta_k = coth(y) b(y;k^2) to 2.2e-58; Fourier coefficients of w_s to 1.1e-37; Toeplitz matrices of order 3m positive
  definite for m in {3,7,29,30} (smallest pivot 2.3e-98 for m = 29, y = 0.02, stable), negative control rejected. ALL OK.
- `N4-assembly_c2_kernel_direct.py 1|2` [56 s, 61 s]: K_C > 0 and its Fourier coefficients by double integration
  equal beta_k/(m^2-k^2), m = 3 (y = 0.7) and m = 5 (y = 0.25), relative deviation <= 1.4e-19. ALL OK.
- `N4-assembly_d1_reduction.py` [61 s]: g_k is a positive multiple of g_e or g_o (exact, m <= 14); Wronskian;
  0 < b_e <= beta_k <= m-k for m = 29, 30; left limit at C = 2; coefficient identity of the reduction 2.3e-50;
  sum c_k (m^2-k^2)^J e^{ik theta} >= 0 exactly in 78 cases (only (m,J) = (2,1) has a zero); expansion of M over even J
  to 1.2e-39. ALL OK.
- `N4-assembly_e1_poisson.py` [20 s]: Poisson formula with the constant 2m to 1.1e-40; failure by -omega(1) cos(m theta)
  if omega(1) != 0; integrating-factor identity to 2.8e-27; G(1) >= 0 is needed; counterexample to the lemma without
  omega(1) = 0 (omega^(3 pi/2) = -0.0836). ALL OK.
- `N4-assembly_e2_application.py 29|30` [9 s each]: g_e >= (1-C^2/4)^(m/2); A_j(1) = 0; sigma(C;0) in [0.549, 0.99993]
  (m = 29), [0.547, 0.99993] (m = 30); bracket of step 6 divided by sigma >= 0.2838 / 0.2854 on 245 tuples;
  omega^(xi) - omega^(0) e^{-xi^2/(2 lambda)} >= 2.7e-4 omega^(0) on (0, 80]; omega(1) = omega'(1) = 0 for J >= 2; with
  3 lambda in place of lambda the monotonicity of G fails. ALL OK.
- `N4-assembly_e3_break.py m` [25 s for m = 29, 30; 76 s for m = 100]: the experiments of Section 2.6. ALL OK.
- `N4-assembly_e4_polynomial_case.py` [15 s]: the identity of Section 2.4 (J = 1..6, symbolic a); G nonincreasing and
  both lower bounds hold for m in {3, 4, 29, 30}, J in {1, 2, 3, 6}; they fail for m = 2, J = 1. ALL OK (m >= 3).
- `N4-assembly_e5_step6_identity.py` [3 s]: the identity of step 6 and (x omega)' = -A U, omega' = -A(a + 2xD sigma) for
  arbitrary functions A_j, J = 1, 2, 3, symbolic a and sigma^0. ALL OK.
- `N4-assembly_f1_reduction_exact.py` [3 s]: Fourier coefficients for integer exponent and real H (exact); f_k/r^m =
  g_k(C(r)); kernel identity in 286 pairs, 30 of them with C(r) = C(s), r != s; identity behind Proposition 3.1 in 96
  configurations; regular n-gons. ALL OK.

In the repository nothing outside `code/referee/N4-assembly_*` and this report was created or changed; nothing was committed.
