# Referee report F4-topology

**Object:** `paper/main.tex`, Section 8 "The topology of the solution set" (lines 698-795), together with the
statement of Theorem 1.3 (lines 113-133) and the remark on the constants `C_n`, `eta_n` in Section 9
(lines 858-865).  Read independently; `notes/`, `referee/` and the older drafts were not opened.
`code/check_proof.py` was looked at only after the opinion below had been formed (see the end).

**Verdict: correct, with minor fixes.**  I found no wrong statement in Section 8.  Every step was re-derived
by hand; the identities were confirmed in exact arithmetic and the qualitative claims were tested
numerically.  Two points of exposition should be repaired (M1, M2), three are cosmetic (T1-T3).

Notation of the report: `m = n-1`, `Q = [0,1]^2`, `S` the unit sphere of `C^n`, `R_n` the set of labelled
regular n-gons, `ell = |log(r/s)|`.  Status words: **PROVED** = re-derived by hand, **EXACT** = exact
rational/symbolic computation, **NUMERICAL** = floating point, digits and ranges stated.

---

## 1. Line by line

### 1.1 Lemma 8.1 (nondegeneracy) - PROVED, and confirmed numerically

* Equivariance `E_k(e^{i t} x) = e^{ikt} E_k(x)` and permutation invariance transport both the zero and the
  kernel, so the reduction to `x*_j = R w^j` is legitimate (kernel at `e^{it} P x*` is `e^{it} P` applied to
  the kernel at `x*`).
* Derivative of one summand with `dx_j = x_j xi_j`:
  `d[x_j^k g_k(|x_j|^2)] = x_j^k [ (k g_k + tau g_k') xi_j + tau g_k' conj(xi_j) ]`, `tau = |x_j|^2`.
  This is the paper's `a_k xi_j + b_k conj(xi_j)`, and `a_k > b_k >= 0` because `k g_k > 0`.
* `sum_j w^{jk} xi_j = n xi^_{-k}` and `sum_j w^{jk} conj(xi_j) = n conj(xi^_k)`: the displayed formula is right.
* From the equations `k` and `n-k`: `a_k |xi^_{n-k}| = b_k |xi^_k|`, `a_{n-k} |xi^_k| = b_{n-k} |xi^_{n-k}|`.
  If one of the two moduli vanishes so does the other (as `a_k, a_{n-k} > 0`); if neither vanishes the product
  gives `a_k a_{n-k} = b_k b_{n-k}`, a contradiction.  The self-paired case `2k = n` is covered
  (`a_k > b_k`).  Hence `xi_j = xi^_0` and the kernel is `C x*`; the converse inclusion holds because
  `zeta x*` is a regular n-gon for every `zeta != 0`.
* NUMERICAL (40 digits, `F4-topology_det.py`): for n = 2..10 and 33 parameter points each (4 corners and
  the 4 edges of Q, interior points, points 1e-9 from the corners, and alpha in (1, 1e6]):
  `|A a*| + |B conj(a*)| <= 6e-40 |(A,B)|` (so `C a*` is in the kernel), the restriction to `(C a*)^perp`
  has `sigma_min > 0`, analytic derivative against central differences agrees to 5e-21.
  The hypothesis `a_k > b_k >= 0` holds on a 41 x 41 grid of Q and for alpha up to 1e3, n <= 15
  (smallest value of `(a_k-b_k)/a_k` is 1/14 = k/m at beta = 0, k = 1, n = 15, as the formulas predict).

### 1.2 The family Phi and the identity between E_k and Phi_k - PROVED and EXACT

* First display of 8.2: the coefficient of `z^{-k}` in `(H+1+x xbar - x/z - xbar z)^m` is
  `(-1)^k x^k sum_l gamma_{k,l} (x xbar)^l (H+1+x xbar)^{m-2l-k}` with
  `gamma_{k,l} = m!/(l!(l+k)!(m-2l-k)!)` (multinomial theorem with exponents `(m-2l-k, l+k, l)`).
  EXACT (sympy, polynomial identity in `x, xbar, H`): n = 2..10, all k, no mismatch.
* (8.3): with `D = 1+H+||x||^2` one has `beta D = 1+H`, `(1-beta) D = ||x||^2`, `alpha beta = 1/D`, hence
  `alpha beta (1-beta) |a_j|^2 = |x_j|^2 / D^2` and `D (beta + (1-beta)|a_j|^2) = H+1+|x_j|^2`; therefore
  each summand of `||x||^k D^{m-k} Phi_k` equals the corresponding summand of `E_k`.  PROVED.
  EXACT (sympy, rational functions of `rho, H, u, ubar`): n = 2..10, all k, no mismatch.
* NUMERICAL (400 digits): `E_k` computed *independently* as `(-1)^k` times the coefficient of
  `e^{-ik theta}` (discrete Fourier transform with 2m+3 nodes of the function on the circle) against
  `||x||^k D^{m-k} Phi_k(a; alpha, beta)`: 2205 coefficients, n = 2..10,
  H in {-0.9, -0.3, 0, 1e-8, 1, 1e4, 1e10}, ||x|| in {1e-8, 1e-3, 0.3, 1, 7, 1e3, 1e8}, points at the
  centre included; largest relative discrepancy 4.9e-236.  (400 digits are needed only because the
  transform cancels up to 162 digits; the identity itself is exact.)
* The chart (8.2) is a bijection of `(C^n \ {0}) x (-1, inf)` onto `S x (0, inf) x (0,1)`
  (inverse: `H = 1/alpha - 1`, `||x||^2 = (1+H)(1-beta)/beta`), and `H >= 0` corresponds to
  `(0,1] x (0,1)`.  PROVED.

### 1.3 "The closed square only adds the systems treated in the proposition" - PROVED and EXACT

`Q \ ((0,1] x (0,1)) = {beta = 1} u {beta = 0} u {alpha = 0, 0 < beta < 1}`.  On all three pieces
`alpha beta (1-beta) = 0`, so only `l = 0` survives:

| piece | Phi_k | treated by |
|---|---|---|
| `beta = 1` (all alpha) | `C(m,k) sum_j a_j^k` | Newton's identities |
| `beta = 0` (all alpha) | `C(m,k) sum_j a_j^k |a_j|^{2(m-k)}` | Proposition 3.1 + Theorem 1.2 |
| `alpha = 0, 0<beta<1` | `C(m,k) sum_j a_j^k (beta+(1-beta)|a_j|^2)^{m-k}` | Proposition 3.1 + Theorem 1.2 |

EXACT (sympy): the three specialisations of the summand of (8.1), n = 2..10, all k.  So the case
distinction in the proof of Proposition 8.2 is complete.

### 1.4 Proposition 8.2, the use of Theorem 1.2 - PROVED (given Theorems 1.1, 1.2)

* Interior `0 < alpha <= 1`, `0 < beta < 1`: by (8.3), `Phi(a) = 0` iff `E_k(x;H) = 0` for `1 <= k <= m`
  with `H = 1/alpha - 1 >= 0`, iff the trigonometric polynomial is constant; Theorem 1.1 applies
  (it allows points at the origin).  Fine.
* `beta = 1`: Newton's identities `k e_k = sum_{i=1}^k (-1)^{i-1} e_{k-i} p_i` give `e_1 = ... = e_{n-1} = 0`,
  so `prod (z-a_j) = z^n - c` with `c = p_n/n`, and `c = 0` would give `a = 0`.  The `a_j` are the n distinct
  n-th roots of `c`: a regular n-gon (for n = 2: `a_2 = -a_1 != 0`).  PROVED; recursion checked EXACT for
  n = 2..12.
* Remaining pieces.  I re-derived Proposition 3.1 in full (the identity
  `w(r)^2 K(s,r,.) + w(s)^2 K(r,s,.) = 2 w(r) w(s) V(r,s,.)`, the count of the terms `j = i` and
  `r_j = 0`), so it may be applied with `f_k(r) = r^k (beta+(1-beta) r^2)^{m-k}`, `w(r) = r^m`,
  `A = (0, inf)`: `f_k > 0` on A because `beta < 1`, and `f_k(0) = 0` for `k >= 1`.
  - `f_k/w = (beta/r + (1-beta) r)^{m-k} = e^{(m-k) eta(r)}`, `L_k = (m-k)(eta(r)-eta(s))`, and the
    formula for V follows.  NUMERICAL: V from definition (3.1) against the formula, 5593 random triples
    (n in {2..12, 16, 24, 30}, beta in [0,1), r != s in [1e-2, 1e2]), agreement 3e-13.
  - **Is `tau <= |log(r/s)|` right?**  Yes: `r eta'(r) = ((1-beta) r - beta/r)/((1-beta) r + beta/r)` has
    modulus `<= 1`, hence `tau = |int_s^r eta'| <= ell`.  Equality holds for all r, s iff `beta = 0`;
    for `0 < beta < 1` the inequality is strict for `r != s`.  NUMERICAL: `(tau-ell)/ell <= 3.6e-10`
    (rounding), and `min (ell-tau)/ell = 6.9e-6 > 0` for 1000 random cases with `0.01 <= beta <= 0.99`.
  - **What happens for `eta(r) = eta(s)`?**  For `0 < beta < 1` the function eta is not monotone (minimum
    at `r^2 = beta/(1-beta)`), and `eta(r) = eta(s)` with `r != s` happens exactly for
    `r s = beta/(1-beta)` (NUMERICAL: tau = 9e-16 there).  Then `L == 0`, Theorem 1.2 gives nothing, and
    the paper correctly argues separately: `V = cosh(m ell) - 1 + F_n(theta) > 0` as `r != s`, `m >= 1`.
  - **Is L completely monotone?**  `L(nu) = (m - sqrt(nu)) tau`: `L >= 0` on `[0,m^2]`, `L > 0` on
    `(0,m^2)`, and `(-1)^j L^{(j)}(nu) = tau c_j nu^{1/2-j}` with `c_j > 0` for `j >= 1`
    (`c_1 = 1/2`, `c_{j+1} = c_j (j - 1/2)`).  PROVED; EXACT (sympy) for j = 1..12.  L is continuous on
    `[0,m^2]` and smooth on `(0,m^2)`, which is what Theorem 1.2 requires.
  - **Are the inequalities strict where strictness is used?**  `phi = cosh L - 1`: by Faa di Bruno
    `(-1)^j phi^{(j)}` is a sum of products of `cosh^{(i)}(L) in {sinh L, cosh L}` and of
    `(-1)^i L^{(i)}`; on `(0,m^2)` all factors are `> 0` because `L > 0` there.  So
    `(-1)^j phi^{(j)} > 0` on `(0,m^2)` for all `j >= 0`, in particular for `j = m`, which is the
    hypothesis of the last statement of Theorem 1.2.  PROVED.  Strictness is really needed only for
    `beta = 0`: there `tau = ell`, the bracket `cosh(m ell) - cosh(m tau)` vanishes and
    `V = F_n + W_ell`, where `W_tau(theta) := sum_{|k|<=m} c_|k| phi(k^2) e^{ik theta}` and `F_n` has
    zeros.  For `0 < beta < 1` the bracket is already positive.
  - The decomposition `V = [cosh(m ell) - cosh(m tau)] + F_n + W_tau` is an identity (checked by hand).
  - Tests of the conclusion `W_tau > 0` (`F4-topology_square.py`):
    EXACT: Newton coefficients `a_j = (-1)^j phi[nu_0..nu_j]` at the nodes `(m-i)^2` with
    `phi(nu_i) = cosh(i tau) - 1`, `e^tau in {1001/1000, 101/100, 11/10, 3/2, 2, 5, 100}`,
    n = 2..30, 40, 50, 60 (224 cases): `a_0 = 0`, `a_1, ..., a_m > 0`; decomposition (4.2) coefficient by
    coefficient for n <= 30.
    EXACT (Sturm sequences): `W_tau` as a polynomial in `cos theta` has no zero in `[-1,1]` and is positive,
    n = 2..16, `e^tau in {101/100, 11/10, 3/2, 2, 5}` (75 cases).
    NUMERICAL (double): `min_theta W_tau >= m!^2 a_m` (the bound behind the strict statement) for n <= 12;
    `mu_n := min_{tau in [1e-3,20], theta} W_tau/(cosh(m tau)-1)` equals 1, 0.667, 0.444, 0.35, 0.28,
    0.204, 0.161, 0.105, 0.078, 0.051, 0.038 for n = 2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 40;
    `min V/(cosh(m ell)-1) = 0.051 > 0` over the 5593 triples.
* Remark (not an error): for `beta = 1` the same kernel argument works too (`f_k = r^k`, `tau = ell`);
  the paper's use of Newton's identities there is simply shorter.

### 1.5 (8.4) and Lemma 8.3 (local estimate) - PROVED

* For `alpha >= 0`, `beta in [0,1]` the `g_k` are polynomials in tau with nonnegative coefficients and
  `g_k(tau) >= C(m,k) (beta+(1-beta)tau)^{m-k} > 0` for `tau > 0` (also for `beta in {0,1}` and for
  `k = m`).  So Lemma 8.1 applies and (8.4) holds, for all `alpha >= 0` (this is needed in (iii)).
* Lemma 8.3: Phi is a polynomial in `a, abar, alpha, beta`, so `d_v Phi` is continuous; `Phi(zeta a*) = 0`;
  if `|A_0 v| >= 4c ||v||` on Pi at the base point then in a neighbourhood (convex in v)
  `|Phi(zeta a* + v)| = |int_0^1 d_v Phi(zeta a* + s v)[v] ds| >= 2c ||v||`.  For `||a|| = 1`:
  `||a - (zeta/|zeta|) a*|| <= ||v|| + | |zeta| - 1 | <= 2 ||v||`.  Hence `|Phi| >= c dist(a, R_n n S)`.
  The segment `zeta a* + s v` leaves S, which is harmless because Phi is defined on `C^n`.
* NUMERICAL: moving from `a*` along the weakest singular direction of the restricted differential, the
  quotient `dist/|Phi|` converges to `1/sigma_min` (e.g. n = 6, beta = 0: 14.92, 21.19, 21.295, 21.2963,
  21.2964 for steps 1e-1 ... 1e-5; limit 21.2964).

### 1.6 Proof of (ii): compactness and scaling - PROVED

* Contradiction argument: `dist(a_l, R_n n S) <= 2`, so `|Phi(a_l; alpha_l, beta_l)| < 2/l -> 0`, the limit
  is a zero with parameters in the closed square, Proposition 8.2 makes it a regular n-gon, and Lemma 8.3
  at the limit point contradicts `dist > l |Phi|` for `l > 1/c`.  Correct.
* Scaling of the final formula: `R_n` is a cone, so
  `dist(x, R_n) = ||x|| dist(a, R_n) <= ||x|| dist(a, R_n n S)`, and by (8.3)
  `|Phi(a;alpha,beta)|^2 = sum_k |E_k|^2 / (||x||^{2k} (1+H+||x||^2)^{2(m-k)})`.  This is exactly the
  right-hand side of Theorem 1.3(ii); `H >= 0` corresponds to `(alpha,beta) in (0,1] x (0,1)`, a subset
  of Q.  Correct.
* n = 2: `E_1 = x_1 + x_2`, `dist(x, R_2) = |x_1+x_2|/sqrt 2`, so the estimate holds with `C_2 = 1/sqrt 2`
  (sharp).

### 1.7 Proof of (iii) - PROVED, one sentence missing (M1)

* `N` is closed: a limit of points of N is a zero; if its first component were a regular n-gon, Lemma 8.3
  (valid for every `alpha* >= 0`) would force the nearby zeros to be regular n-gons.  So N is compact,
  `alpha > 1` on N by Proposition 8.2, hence `alpha >= 1 + eps` on N (or N is empty).
  `1/(1+H) < 1+eps` and `<= 2` mean `H > -eta_n` with `eta_n = min(eps/(1+eps), 1/2)`.  Correct.
  Both directions of the "first statement of Theorem 1.1" are covered (regular n-gons are zeros of Phi
  for all parameters).
* The argument uses `E_k(x;H)` and "constant iff `E_1 = ... = E_m = 0`" for `-1 < H < 0` and for **all**
  x, including non-admissible ones.  See M1.

### 1.8 Proof of (i): bundle, count, intrinsic derivative, orientation, Euler number - PROVED

* Functions on S with `sigma(e^{it} a) = e^{ikt} sigma(a)` are the sections of `S x_{S^1} C_k`; homogeneous
  polynomials of degree k are of this kind, so this is `O(k)` with `c_1 = k h` (not its dual).
  `Phi_k(e^{it}a) = e^{ikt} Phi_k(a)` since `|a_j|` is invariant.  Rank `m = dim_C CP^{n-1}`.
* Correspondence: for `H >= 0`, `rho > 0` put `alpha = 1/(1+H)`, `beta = (1+H)/(1+H+rho^2)`; solutions of
  norm rho are `rho a` with `a in S`, `Phi(a) = 0`; modulo rotation these are the zeros of the section.
  `rho^2 = (1+H)(1-beta)/beta` is right.
* Count: unit regular n-gons are `e^{i phi} w^{s(j)}/sqrt n`; two labellings give the same class iff they
  differ by a cyclic shift, so there are `n!/n = (n-1)!` classes (mirror images are different classes;
  n = 3 gives 2).  EXACT enumeration not needed; the zero search below finds exactly 2, 6, 24, 120 classes
  for n = 3, 4, 5, 6.
* Intrinsic derivative: with a local section `iota` of the Hopf map through `a*`, the section is
  represented by `Phi o iota`, and at a zero `d(Phi o iota) = dPhi o d iota`; since `dPhi(a*)[i a*] = 0`
  this equals `dPhi|_Pi o (d pi|_Pi)^{-1}` with `Pi = (C a*)^perp`.  The identifications
  `Pi ~ T_[a*] CP^{n-1}` and fibre `~ C^m` are complex linear, and changing the representative `a*`
  changes them by complex linear maps, so the sign of the real determinant is well defined.  Correct.
* Orientation: the determinant is continuous and nonzero on the connected set Q by (8.4), and positive for
  `beta = 1`, where `Phi_k = C(m,k) sum a_j^k` is holomorphic.  Correct.
  **Independent confirmation (PROVED):** the formula in the proof of Lemma 8.1 gives the determinant in
  closed form.  In the orthonormal basis `W_{jl} = a*_j w^{jl}` (`l = 1..m`) of Pi the differential is
  `c -> ( n R^k (a_k c_{n-k} + b_k conj(c_k)) )_k`; it splits into blocks `{k, n-k}`, and the real
  determinant is
  `prod_{k=1}^m (n R^k)^2 * prod_{k<n-k} (a_k a_{n-k} - b_k b_{n-k})^2 * prod_{2k=n} (a_k^2 - b_k^2) > 0`.
  So the index is +1 directly, for every system of the form of Lemma 8.1 (no homotopy needed).
  Hand check n = 3: 64/3 at beta = 0 and 48 at beta = 1.
  NUMERICAL (40 digits): the determinant in a *random* unitary basis of Pi agrees with this closed form
  to 3e-39 (relative) in all 297 cases (n = 2..10, 33 parameter points each), is positive in all of them,
  and `B = d Phi / d abar` vanishes identically for beta = 1.
* Euler number: sum of the indices `= (n-1)!`; `c_m(O(1)+...+O(m)) = m! h^m` and `<h^m, [CP^m]> = 1`.
  Consistent (also with Bezout for `beta = 1`: hypersurfaces of degrees 1, ..., m meet in m! points).

---

## 2. Issues

### M1 (minor) - `E_k(x;H)` for `H < 0` and non-admissible x is used but not defined

> "In this section $p=m=n-1$. We write $E_k(x;H)$ for the sums \eqref{eq:Ek}."  (l. 702)
>
> "By \eqref{eq:chart} and \eqref{eq:EPhi} the first statement of Theorem~\ref{thm:main} holds whenever
> $\frac1{1+H}<1+\epsilon$ and $\frac1{1+H}\le2$"  (l. 783)

The sums (2.6) are built from `f_k`, which (2.5) defines only for `r in A` ("$(r\in\mathcal A)$"), and
Lemma 2.2 assumes "admissible $r_j\ge0$".  Part (iii) is a statement about all `x != 0` for
`-eta_n < H < 0`, i.e. also about points with `| |x_j| - 1 | < sqrt(-H)`, for which Section 2 gives no
meaning to `E_k`, and it needs the equivalence "constant on the circle iff `E_1 = ... = E_m = 0`" there.
Both facts are true, because for `p = m` the integrand in (2.5) is a polynomial (EXACT check of the
coefficient formula as a polynomial identity in `x, xbar, H`, n <= 10; 400-digit check at H = -0.9 and
-0.3 with arbitrary radii), but the text does not say so.  One sentence closes the gap.

Suggested text, after the first display of Section 8.2:

> Since $p=m$ is an integer, the integral in \eqref{eq:fk} is a polynomial in $r$ and $H$; we use it to
> define $f_k(r)$, and with it $E_k(x;H)$, for all $r\ge0$ and all real $H$. The proof of
> Lemma~\ref{lem:fourier} then applies without the condition of admissibility: for every $x\in\CC^n$ and
> every real $H$ the number $(-1)^kE_k(x;H)$ is the coefficient of $e^{-ik\vartheta}$ of the trigonometric
> polynomial $\sum_j(H+|e^{i\vartheta}-x_j|^2)^m$, which has degree at most $m$ and is therefore constant if
> and only if $E_1(x;H)=\dots=E_m(x;H)=0$.

### M2 (minor, wording; Section 9, l. 859) - "an explicit estimate"

> "An explicit estimate, which however is not uniform in $H$ and $\|x\|$, is contained in the proof of
> Proposition~\ref{prop:criterion}"

What follows is an *identity* (I re-derived it from the proof of Proposition 3.1, and it holds to 1e-50 in
84 random configurations, n = 2..8, with 0, 1 or 2 points at the centre).  It bounds a nonnegative defect
functional by the `E_k`, but it is not an estimate of `dist(x, R_n)`: no lower bound of the left-hand side
by the distance is given, so it is not a counterpart of Theorem 1.3(ii).  Suggested text:

> An explicit identity of this kind, which however does not by itself bound $\dist(x,\mathcal R_n)$, is
> contained in the proof of Proposition~\ref{prop:criterion}: ... The left-hand side is nonnegative, and it
> vanishes only if $x$ is a regular $n$-gon; a lower bound for it in terms of $\dist(x,\mathcal R_n)$
> would make the constant in Theorem~\ref{thm:topology}(ii) explicit.

### T1 (cosmetic) - clashes of notation in Section 8

> "Otherwise there are $a_l\in S$ and $(\alpha_l,\beta_l)\in\mathcal Q$"  (l. 777)

`a_l` is a sequence of points of S, while `a_j` are the coordinates of one point and `l` is the summation
index of (8.1).  Also `a_k, b_k` (real numbers) and `tau = R^2` in Lemma 8.1 collide with the point `a` and
with `tau = |eta(r)-eta(s)|` in Proposition 8.2.  Suggestion: `a^{(i)}, (alpha_i, beta_i)` for the
sequence; `A_k, B_k` and `t = R^2` in Lemma 8.1.

### T2 (cosmetic) - order of the argument in Proposition 8.2

> "For all $(\alpha,\beta)\in\mathcal Q$ the system has the form of Lemma~\ref{lem:nondeg}"  (l. 743)

The verification (formula for `g_k`, positivity) comes only after the proof, in the first paragraph of
Section 8.3.  Move that paragraph (up to (8.4)) in front of Proposition 8.2, or add "(see the beginning of
Section 8.3)".

### T3 (cosmetic, l. 130) - "no solutions beyond those forced by topology"

> "Part (i) says that the equations have no solutions beyond those forced by topology."

The Euler number forces `(n-1)!` zeros only when zeros are counted with their indices; a section with
degenerate zeros can have fewer.  More precise: "... the number of solutions equals the Euler number: all
zeros have index +1, so there are no pairs of zeros of opposite index."

No other defects were found.  ("By the binomial theorem" before (8.1) is the multinomial theorem; this
needs no change.)

---

## 3. Numerical tests requested

All scripts are in `code/referee/`, need no input, write nothing, and use one core.

### 3.1 Identity `E_k` versus `Phi_k`  (`F4-topology_identity.py`, 26 s)
See 1.2: EXACT for n <= 10 (symbolic), NUMERICAL to 4.9e-236 with `E_k` from an independent DFT.

### 3.2 Sign of the determinant  (`F4-topology_det.py`, 20 s)
Positive in all 297 cases, n = 2..10 (corners, edges, interior of Q, alpha up to 1e6); equal to the closed
form of 1.8 to 39 digits.  NUMERICAL, 40 digits.

### 3.3 Zeros of the sections  (`F4-topology_zeros.py`; n = 3, 4: 30 s; n = 5, 6, 7 separately)
Levenberg-Marquardt from random starts for `Phi(a) = 0`, `||a|| = 1` (NUMERICAL, double precision).

| n | parameter points | starts per point | zeros found | non-regular zeros | classes found | min det |
|---|---|---|---|---|---|---|
| 3 | 18 (13 in Q, 5 with alpha in (1,100]) | 600 | 10800 | 0 | 2/2 at every point | > 0 |
| 4 | 18 | 800 | 14400 | 0 | 6/6 at every point | > 0 |
| 5 | 18 | 1500 | 22384 | 0 | 24/24 at every point | > 0 |
| 6 | 7 | 1500 | 9165 | 0 | 120/120 (89/120 at beta = 0) | > 0 |
| 7 | 7 | 1500 | 9060 | 0 | 620-643 of 720 (58 at beta = 0) | > 0 |

Runs that do not reach a zero occur only on the edge `beta = 0` (n >= 5); they stop in local minima with
`|Phi| > 0` (0.042, 0.0056, 0.00057 for n = 5, 6, 7), see 3.4.  Positive control: for `H = -2`
(`alpha = -1`, `beta = -1/(n-1)`; identity (8.3) is algebraic and holds there) the example of
Proposition 9.3(i) is a zero (`|Phi| <= 3e-16`), and the same search finds non-regular zeros in 527 of 600
(n = 3), 1395 of 1500 (n = 5), 1477 of 1498 (n = 7) runs.  So the search does detect non-regular zeros
when they exist, and finds none on Q or for `1 < alpha <= 100`.

### 3.4 Stability estimate  (`F4-topology_stability.py`; n = 2..6: 40 s; n = 7, 8 separately)
Quotients `q_S = dist(a, R_n n S)/|Phi|` (claim in the proof) and `q = dist(a, R_n)/|Phi|`
(`= dist(x,R_n)` divided by the right-hand side of (ii) without `C_n`).  NUMERICAL, double precision.
Samples: random points of S (Gaussian and heavy-tailed radii, points at the centre), near-degenerate
configurations (clusters and coincident points, regular (n-1)-gon plus centre, unions of regular d-gons
with different radii, points on a line or on one circle, one dominant point, one displaced vertex),
perturbed regular n-gons (sizes 1e-1 ... 1e-6); parameters uniform in Q, on the edges, at the corners and
log-uniformly within 1e-14 of the edges (so `H -> inf`, `||x||^2/(1+H) -> 0` and `-> inf` are included);
then hill climbing from the best samples and from local minima of `|Phi|` found by Levenberg-Marquardt.

| n | samples | largest `q_S` found | `q` there | where | `max_Q 1/sigma_min` (local constant) |
|---|---|---|---|---|---|
| 2 | 150000 | 1.0000 | 0.7071 | - | 0.7071 |
| 3 | 150000 | 1.2562 | 1.105 | beta = 0, dist 0.95 | 0.6124 |
| 4 | 150000 | 4.0902 | 3.634 | beta = 0, dist 0.92 | 1.0574 |
| 5 | 100000 | 17.197 | 15.96 | beta = 0, dist 0.74 | 3.6337 |
| 6 | 50000 | 113.6 | 107.5 | beta = 0, dist 0.65 | 21.296 |
| 7 | 15000 | 935.3 | 900.2 | beta = 0, dist 0.54 | 176.59 |
| 8 | 3000 | 10279 | 9963 | beta = 0, dist 0.49 | 1891.6 |

Answers to the questions asked:

* **Is the quotient bounded?**  In every sample, yes; no sample with `Phi = 0` away from the regular n-gons
  occurred.  The values of the table are lower bounds for any admissible `C_n` (hill climbing is not a
  proof of the supremum; for n >= 6 the runs scatter, the best ones agree to 3 digits between independent
  runs for n <= 6).
* **H large (`alpha -> 0`), |x| small (`beta -> 1`):** harmless; the quotient stays below the local
  constant of the corresponding edge (e.g. n = 6: `1/sigma_min = 2.94` at `beta = 1` against 21.3 at
  `beta = 0`).
* **|x| large (`beta -> 0`):** this is where all large values occur.  At `beta = 0` the function `|Phi|`
  has nonzero local minima far from the regular n-gons.  Example (n = 5, independent 40-digit evaluation
  in the original variables): for `a` with moduli (0.4897, 0.4441, 0.4348, 0.4334, 0.4314) and arguments
  2 pi (0, -0.3339, -0.1709, 0.1747, -0.1706), normalised, `x = 1e4 a`, `H = 0`:
  `dist(x, R_5) / RHS = 15.96`; the same shape gives 15.92 at `||x|| = 100`, 0.46 at `||x|| = 1` and 0.15
  at `||x|| = 1e-3`.  At this configuration the components `k = 2, 3, 4` of Phi almost vanish
  (3%, 0.2%, 2% of their natural size) and only `Phi_1` does not: the weight
  `||x||^2 (1+H+||x||^2)^{2(m-1)}` of `E_1` is the largest one when `||x||^2 >> 1+H`.
* **Near degenerate configurations:** bounded; clusters give larger quotients than generic points
  (e.g. n = 6: 26.8 against 14.6) but far below the maxima of the table.
* **Near the regular n-gons:** the quotient stays between its two local bounds for all perturbation sizes
  1e-1 ... 1e-6 (e.g. n = 5: between 0.085 and 2.99; limit of the worst direction 3.634).
* **Original variables** (60 digits, statement of (ii) evaluated literally, `E_k` from the polynomial
  formula): six shapes (random, perturbed polygon, two coincident points, a point at the centre) times
  30 pairs `(H, ||x||)` with H in {0, 1e-6, 1, 1e3, 1e6, 1e12}, ||x|| in {1e-6, 1e-3, 1, 1e3, 1e6}:
  LHS/RHS in [0.7071, 0.7071] (n = 2), [0.280, 0.694] (n = 3), [0.161, 1.302] (n = 4),
  [0.104, 1.268] (n = 5).  The ratio stays in a bounded interval over 24 orders of magnitude of the
  parameters, so the powers of `||x||` and of `1+H+||x||^2` in (ii) are the right ones.

Consequence for the paper (a remark, not a correction): any explicit `C_n` must deal with the far field at
`||x||^2 >> 1+H`, not only with the linearisation at the polygons, and it grows fast
(`C_n >= 1.10, 3.63, 15.9, 107, 900, 9.9e3` for n = 3, ..., 8; exactly `C_2 = 1/sqrt 2`).

---

## 4. Is anything claimed that is not proved, or not the paper's own?

* Theorem 1.3 is proved as stated, given Theorem 1.1 (interior of Q) and the strict form of Theorem 1.2
  (edge `beta = 0`; the edge `alpha = 0` needs only the non-strict form).  The statement "The proofs of the
  three theorems above do not depend on computation" is accurate for Theorem 1.3.
* The constants are not claimed to be explicit ("its constant is not explicit", l. 130); correct.
* Abstract: "modulo rotation and scaling the solutions are the (n-1)! nondegenerate zeros of a section" -
  accurate (the section depends on the norm through beta, its zero set does not).
* Section 1.4 says of Theorem 1.3 "We have not found the following in the literature ... This is not a
  claim that they are new."  I did not check the literature (in particular the comparison with Shmalo's
  stability theorem in l. 130).

## 5. Not verified

* The proofs of Theorem 1.1 and of Theorem 1.2 (Proposition 4.1, `Q_j >= 0`) themselves; they are used as
  black boxes.  For the function `phi` that occurs in Proposition 8.2 the conclusion of Theorem 1.2 was
  tested independently (EXACT for n <= 16 at five rational values of `e^tau`, NUMERICAL for n <= 40).
* Standard facts of differential topology were used as known: sum of the indices of the zeros of a section
  equals the Euler number; `c_m` of a sum of line bundles; `c_1(O(k)) = k h`.
* The suprema in the table of 3.4 are lower bounds found by search, not certified maxima.
* Literature and priority (Shmalo's stability estimate, novelty of Theorem 1.3).

## 6. Comparison with `code/check_proof.py` (read afterwards)

Its part `topology` checks (8.3) for 5 values of H and n <= 8, positivity of the determinant at 11
parameter points for n <= 7 (finite differences), the limit kernels at sample points, and the number of
classes.  It agrees with the paper and with my results.  It contains no test of the stability quotient and
no search for zeros; those are new here.

## 7. Scripts

| script | content | status | time |
|---|---|---|---|
| `code/referee/F4-topology_identity.py` | (8.1)-(8.3), boundary specialisations, Newton's identities, DFT check, identity of the remark in Section 9 | EXACT + 400/50 digits | 26 s |
| `code/referee/F4-topology_det.py` | kernel, injectivity, sign of the determinant, closed form | 40 digits | 20 s |
| `code/referee/F4-topology_square.py` | boundary systems: `tau <= ell`, complete monotonicity, strictness, `W_tau > 0` | EXACT (rationals, Sturm) + double | 8 s |
| `code/referee/F4-topology_zeros.py [n ...]` | search for zeros, count, index, positive control | double | 20-50 s per call |
| `code/referee/F4-topology_stability.py [n ...]` | stability quotient, local constant, original variables | double + 60 digits | 40 s (n = 2..6) |

Python 3.12, numpy 1.26.4, sympy 1.12, mpmath 1.3.0.  All checks of the scripts pass.
