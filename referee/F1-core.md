# Referee report F1-core

**Object.** `paper/main.tex` (914 lines, md5 `2eed5ebf80ae9af545c0394d3d587922`; unchanged between the first reading and the end of the review).

**Assignment.** Sections 1 to 4 and Section 7, line by line: statements of the main theorems, the Fourier system, the lemma on `f_0`, the paired Fejér test, the reduction of Theorem 1.2 to the polynomials `Q_j`, the proof of the main theorem. Sections 5 and 6 are taken as black boxes; I checked that what Sections 2, 4 and 7 use is exactly what is stated there.

**Independence.** I read only `paper/main.tex`. I did not read `notes/`, `referee/` or older drafts. I looked at `code/check_proof.py` only after all conclusions below had been reached (it agrees with them and is not used here).

**Numbering.** Theorem numbers as in the compiled paper (Theorem 1.1 = `thm:main`, 1.2 = `thm:cosine`, 1.3 = `thm:topology`, Lemma 2.1 = `lem:hk`, 2.2 = `lem:fourier`, 2.3 = `lem:f0`, Proposition 3.1 = `prop:criterion`, 4.1 = `prop:Q`, Theorem 5.1 = `thm:squares`, Proposition 5.4 = `prop:elementary`, Lemma 6.1 = `lem:ode`, Proposition 6.2 = `prop:monotone`, Theorem 7.1 = `thm:kernel`, Remark 7.2 = `rem:second`, Theorem 7.3 = `thm:fourier`). Equations are numbered consecutively: (1) `eq:cm`, (2) `eq:cosine`, (3) `eq:Qintro`, (4) `eq:fejer`, (5) `eq:hk`, (6) `eq:hkseries`, (7) `eq:Y`, (8) `eq:fk`, (9) `eq:Ek`, (10) `eq:V`, (11) `eq:Q`, (12) `eq:decomp`, (14) `eq:QT`, (28) `eq:u`, (29) `eq:psiinf`, (32) `eq:core`, (33) `eq:toshow`.

**Labels.** PROVED = re-derived by hand. EXACT = exact rational or symbolic computation. NUMERICAL = floating point with the stated number of digits and ranges.

---

## 1. Verdict

**Correct, with minor fixes.** I found no error and no gap in Sections 1 to 4 and 7. Given Proposition 4.1 (from Section 5) and Lemma 6.1, Proposition 6.2 (from Section 6) exactly as stated, the proofs of Theorem 1.2, Theorem 7.1, Theorem 7.3 and Theorem 1.1 are complete, including real exponents `p >= n-1`, shifts `-1 < H < 0` with admissible radii, `y = 0`, `H = 0`, `|x_j| = 1`, the boundary radii `1-h`, `1+h`, points at the origin, repeated points and `n = 2`.

Six small points should be repaired (Section 6 below): one imprecise sentence in the abstract (false as written for `n = 2`), one imprecise sentence in the outline, three places where a statement is used slightly outside the range in which it was stated (all true in the wider range), and one missing half-sentence of justification in Lemma 2.3. None of them affects a theorem.

Nothing in these sections claims more than is proved. Theorem 1.1 is attributed to Khandhawit and Nikolov and no priority is claimed; Proposition 3.1 and Proposition 4.1 are attributed to earlier work. I could not check the attributions themselves (see Section 8).

---

## 2. Summary table

| Item | Status | How |
|---|---|---|
| Deduction of Theorem 1.1 from the quoted theorem of [KN] (Section 1.2) | PROVED (logic only) | omit points at 0; one summand is not constant since `p > 0`, `H >= 0`; then `n-1 <= n'-1` forces `n' = n` |
| Bernstein remark after Theorem 1.2 | PROVED | `phi(m^2 - t)` is absolutely monotone on `(0, m^2)`; end point by monotone convergence and continuity |
| (4) Fejér kernel, value `n` at 0, zeros | PROVED, EXACT | `sum (n-|k|) z^(k+m) = (1+...+z^m)^2`, `2 <= n < 60` |
| (6) series for `h_k`, all real `p > 0`, all `k >= 0` | PROVED, NUMERICAL | 30 digits, `p` in {0.3, 1, 1.5, 2, 2.75, 4, 6.2}, `0 <= k <= 8`, `y` in {0.05, 0.4, 1, 2.5}: max rel. err. 7.7e-25 |
| `h_k(0) = Gamma(2p+1)/(Gamma(p+k+1) Gamma(p-k+1))`, all `k >= 0` | PROVED, NUMERICAL | from (6), continuity and Gauss's theorem (`c-a-b = 2p+1 > 0`); max rel. err. 2.9e-28 |
| integer `p = m`: finite sum for `h_k`; closed form of `f_k` | EXACT | `1 <= m <= 8`, symbolic |
| (7), (8): `Y`, `f_k = r^p h_k(Y(r))`, admissibility | PROVED, NUMERICAL | incl. `r = 1` (`H = 0`), `r = 1-h, 1+h` (`H = -h^2`): 2.1e-29 |
| Lemma 2.2 (sign `(-1)^k`, coefficient of `e^{-ik t}`) | PROVED, NUMERICAL | 5 configurations with all edge cases: 4.7e-20 |
| Lemma 2.3 | PROVED, NUMERICAL | see Section 3.2 |
| Proposition 3.1 | PROVED, EXACT | kernel identity symbolic (`m <= 5`); summed identity in rational arithmetic (6 configurations) |
| Section 4: Newton reduction, (12), strictness | PROVED, EXACT | (12) as an identity in the values `phi(k^2)`, `2 <= n <= 14` |
| (14) `Q_j = (j+1) T_{m-j}^{j+1}`, `Q_0 = n F_n`, `Q_m = n` | PROVED, EXACT | `2 <= n <= 30` |
| Proposition 4.1 (`Q_j >= 0`) | black box; EXACT spot check | Sturm/square-free test `2 <= n <= 10`; exact values at 101 rational points `2 <= n <= 26` |
| Theorem 1.2 | PROVED given Prop. 4.1; EXACT/NUMERICAL tests | extreme rays `(c-nu)_+^{m-1}` exactly, `2 <= n <= 12`, 1782 values of `c`; 90 smooth test functions, 320 digits |
| Theorem 7.1 | PROVED given Prop. 6.2 and Thm 1.2; EXACT (`p = m`), NUMERICAL (real `p`) | see Section 3.5 |
| Remark 7.2 | PROVED step by step; NUMERICAL | all displayed formulas incl. the constant `4^p`, 20 digits |
| Theorem 7.3 | PROVED given Thm 7.1, Lemma 2.3, Prop. 3.1; NUMERICAL | `V > 0` on 1512 pairs of admissible radii, 91 angles |
| Proof of Theorem 1.1 | PROVED given Lemma 6.1(ii); NUMERICAL | `n`-th Fourier coefficient of regular `n`-gons, 9 cases: 2.6e-21 |

---

## 3. Line-by-line notes

### 3.1 Section 1

* **Abstract and Section 1.1.** Consistent with the body, except for the last sentence of the abstract (Issue 1).
* **Theorem 1.1.** Statement consistent with what is proved in Section 7: `n >= 2`, `H >= 0`, `x != 0`, points not assumed distinct; second statement for real `p > n-1`. For `p > n-1` and `H >= 0` every base `H + |z - x_j|^2` is `>= 0`, so the power is defined.
* **"The theorem follows from the theorem of Khandhawit and Nikolov quoted above".** PROVED, as logic: after omitting the `n - n'` points at the origin, `n' >= 1` points remain; `n' = 1` is impossible because one summand `(H + |z - x_1|^2)^p`, `x_1 != 0`, `p > 0`, is strictly monotone in `|z - x_1|`, which is not constant on the circle; for `n' >= 2` the quoted theorem gives `p <= n'-1 <= n-1`, so `p = n-1` forces `n' = n` and a regular `n`-gon, and `p > n-1` is impossible. I did not check that [KN] states the theorem as quoted.
* **Theorem 1.2.** Statement precise: continuity on the closed interval, `m` derivatives on the open interval, signs for `j = 0, ..., m`. The three remarks after it are correct: `phi = 1` gives `F_n`; `phi = e^{-t nu}` gives a convolution of `F_n` with the positive heat kernel; `(m^2 - nu)^j` satisfies (1).
  The Bernstein remark is correct (PROVED): `t -> phi(m^2 - t)` is absolutely monotone on `(0, m^2)`, hence equal to `sum C_i t^i` with `C_i >= 0` on `[0, m^2)`, and at `t = m^2` by monotone convergence and continuity of `phi` at `0`.
  The theorem is sharp: for `n = 3` and the admissible function `phi = 4 - nu`, the sum in (2) is `4 + 4 cos(theta)`, which vanishes at `theta = pi` (EXACT).
* **Theorem 1.3 (statement only).** Internally consistent with (9), (36): the weights in (ii) are those of (36); `(n-1)!` is the number of labelled regular `n`-gons modulo rotation and equals the top Chern number of `O(1) + ... + O(n-1)`. The restriction "If `n >= 3`" in the paragraph after the theorem is necessary and present there (compare Issue 1). The proofs (Section 8) are outside my assignment.
* **Section 1.3.** The kernel `V` agrees with (10) for `w = r^p`. Display (3) agrees with (11). `C_i^{(j/2+1)}` agrees with `mu = (lambda+1)/2`, `lambda = j+1` of Section 5. One imprecision: Issue 2.
* **Notation, (4).** PROVED and EXACT: `n F_n(theta) = |1 + z + ... + z^m|^2` at `z = e^{i theta}`.

### 3.2 Section 2

* **(5) at `y = 0`.** The base is `4 sin^2(psi/2) >= 0` and `p > 0`, so the integrand is continuous on `[0, infinity) x [0, 2 pi]`. Continuity of `h_k` on `[0, infinity)` follows, as claimed.
* **Lemma 2.1, (6).** PROVED. `2 cosh y - 2 cos psi = q^{-1} |1 - q e^{i psi}|^2`, the two binomial series converge absolutely for `q < 1` (any real `p`), the principal branches multiply to `|1 - q e^{i psi}|^{2p}`; the coefficient of `e^{ik psi}` is as displayed, and `(-p)_{k+l} = (-p)_k (k-p)_l`, `(k+l)! = k! (k+1)_l`. The sign `(-1)^k (-p)_k = p(p-1)...(p-k+1) > 0` holds exactly for `k < p+1`, in particular for `0 <= k <= p`.
* **`h_k(0)`.** PROVED for every integer `k >= 0`: by continuity of `h_k` at `0`, Abel's theorem and Gauss's theorem (`c - a - b = 2p + 1 > 0`), `h_k(0) = ((-1)^k (-p)_k / k!) * Gamma(k+1) Gamma(2p+1) / (Gamma(k+1+p) Gamma(p+1))`, and `(-1)^k (-p)_k = Gamma(p+1)/Gamma(p-k+1)`. NUMERICAL confirmation against the integral at `y = 0`, also for `k > p`. See Issue 4 for the range in which the paper states it.
* **Positivity of `h_k` on `(0, infinity)`.** Referred to Lemma 6.1; no circularity, since Section 6 uses from Lemma 2.1 only formula (6) and the sign of the constant. See Issue 3 for `0 < p < 1`.
* **Integer `p`.** EXACT (`1 <= m <= 8`).
* **Admissibility, (7), (8).** PROVED. `0` is always admissible (`H > -1`). `(H+1+r^2)/(2r) - 1 = (H + (1-r)^2)/(2r)`. `r^p (2 cosh Y - 2 cos psi)^p = (H + 1 + r^2 - 2r cos psi)^p` with base `>= H + (1-r)^2 >= 0`. At `r = 1 -+ h` (`H = -h^2`) and at `r = 1` (`H = 0`): `Y = 0` and `f_k = r^p h_k(0) > 0` for `0 <= k <= p`.
* **Lemma 2.2.** PROVED. The coefficient of `e^{-ik t}` of `G(t - theta_j)`, `G` even, is `e^{ik theta_j} (1/2 pi) int G cos(k psi) = (-1)^k f_k(r_j) e^{ik theta_j}`. A point at the origin contributes the constant `(H+1)^p`, in agreement with `f_k(0) = 0`.
* **Lemma 2.3.** PROVED; every step is correct.
  * *Derivative.* `f_0'(r) = (p/pi) int omega (r - cos psi)`. In the interior of `A` with `H < 0` or `H > 0` the base is positive. For `H = 0` the interior contains `r = 1`, where the base vanishes at `psi = 0`; the formula still holds because `t -> t^p` is `C^1` on `[0, infinity)` for `p >= 1`, so the `r`-derivative of the integrand is jointly continuous (for `p = 1`, `omega = 1`). The paper does not say this (Issue 5). NUMERICAL: formula against a fourth-order difference quotient at `H = 0`, `r = 1`, `p` in {1, 1.2, 1.5, 3, 4.3} and at interior points for `H = -0.25`, `H = 0.5`: max rel. diff. 2.1e-16.
  * *Chebyshev.* `omega = Omega(-cos psi)` with `Omega` nondecreasing (because `r > 0`, `p >= 1`), and `-cos psi` is the identity function of the same variable; the two are similarly ordered, so `int omega (-cos) >= (1/2 pi) int omega int (-cos) = 0`. Then `f_0'(r) >= (p/pi) r int omega > 0`. Correct use. NUMERICAL: `>= 0` on all grids.
  * *Boundary radii.* The paper differentiates only in the interior. That `f_0` is strictly increasing on the closed parts `(0, 1-h]`, `[1+h, infinity)` needs the continuity of `f_0` on `A`, which follows from `f_0 = r^p h_0(Y(r))` and Lemma 2.1; this is left implicit (Issue 5). For information: the one-sided derivative at `1 -+ h` is also given by the formula (NUMERICAL, 5e-8), but this is not needed.
  * *Step across the gap.* `f_0(1+h) = (1+h)^p h_0(0) > (1-h)^p h_0(0) = f_0(1-h)`, correct since `h_0(0) > 0`, `h > 0`. NUMERICAL for `h` in {0.01, 0.2, 0.5, 0.9, 0.999}.
  * *Inversion.* `r* = (1+H)/r > 0`; `(H+1+r*^2)/(2r*) = (H+1+r^2)/(2r)`, so `r*` is admissible iff `r` is, `Y(r*) = Y(r)`, and `r -> r*` is a decreasing involution of `A` (for `H = -h^2` it exchanges `1-h` and `1+h`). `r^{-2p} f_0(r) = r^{-p} h_0(Y(r)) = (1+H)^{-p} f_0(r*)`. EXACT for integer `p <= 6` (symbolic in `r`, `H`), NUMERICAL otherwise (3e-31).
  * *Monotonicity.* NUMERICAL (20 digits): `f_0` increasing and `r^{-2p} f_0` decreasing on grids of 22 to 25 admissible radii for `H` in {0, 0.5, 3, -0.04, -0.25, -0.64, -0.9801}, `p` in {1, 1.01, 1.5, 2, 2.5, 4.3, 9.7}; `|L_0| < p log(r/s)` for all pairs; smallest value of `1 - |L_0|/(p log(r/s))` is 7.5e-6 (both radii small, where `f_0` is nearly constant), so the inequality is strict but can be tight.

### 3.3 Section 3

* **Proposition 3.1.** PROVED. For `i` in `J`: `sum_j K(r_j, r_i, theta_j - theta_i) = n + sum_k (2 c_k / f_k(r_i)) Re(e^{-ik theta_i} E_k) = n`; the term `j = i` is `F_n(0) = n`; each `j` outside `J` contributes `1` because `f_k(0) = 0`. Hence the sum over `j` in `J`, `j != i`, is `-(n - n')`.
  The kernel identity `w(r)^2 K(s,r,.) + w(s)^2 K(r,s,.) = 2 w(r) w(s) V(r,s,.)` holds because `e^{L_k} = f_k(r) w(s) / (f_k(s) w(r))` (EXACT, symbolic, `m <= 5`). `V` is even in `theta` and symmetric in `(r, s)`, so the sum over unordered pairs is well defined.
  Sign argument: left side `>= 0` (for `r_i = r_j` the term is `F_n >= 0`), right side `<= 0`, and `sum_{i in J} w(r_i)^2 > 0`; so `n' = n` and all terms vanish. For `n' = 1 < n` the left side is empty and the right side is negative, which is consistent. Repeated points are excluded by `F_n(0) = n > 0`. `n` distinct angles in `theta_1 + (2 pi/n) Z` modulo `2 pi` are all `n` vertices.
  EXACT: the summed identity with a general right-hand side (the identity of Remark 9.4, with the weight `w`) in rational arithmetic for 6 configurations with `p = n-1`, `n` in {2, ..., 6}, `H` in {0, 2/3, 5, -1/4, -9/25}, with points at the origin, repeated points and both boundary radii. NUMERICAL for non-integer `p` (2.6e-26).

### 3.4 Section 4

* **Newton's formula.** PROVED. `prod_{i<j} (nu - nu_i) = (-1)^j prod_{i<j} (nu_i - nu)`; the nodes are distinct; `k^2 = nu_{m-k}` is a node for `0 <= k <= m`.
* **Mean value theorem at the end point 0.** PROVED. `g = phi - P_j` (`P_j` the interpolation polynomial at `nu_0, ..., nu_j`) is continuous on `[nu_j, nu_0]`, has `j+1` zeros there, and is `j` times differentiable on `(nu_j, nu_0)`. Rolle gives `j` zeros of `g'` in the open interval; from there on all zeros lie in the open interval, where `g', ..., g^{(j-1)}` are differentiable. So `g^{(j)}(xi) = 0` with `nu_j < xi < nu_0`, i.e. `phi[nu_0..nu_j] = phi^{(j)}(xi)/j!`. For `j = m` the left end point is `0`; only continuity at `0` is used. This matters: in the application `L(nu)` behaves like `c sqrt(nu)` at `0` and is not differentiable there.
* **`a_0 = phi(m^2) >= 0`.** By continuity from `phi >= 0` on `(0, m^2)`. Correct.
* **Product.** `prod_{i<j} ((m-i)^2 - k^2) = j!^2 C(m-k, j) C(m+k, j)`, zero for integers `k > m-j`. EXACT for `m <= 40`.
* **(12).** PROVED and EXACT (as an identity that is linear in the values `phi(k^2)`, `2 <= n <= 14`). For `n = 2` it reads `phi(0) + phi(1) cos(theta) = phi(1)(1 + cos theta) + (phi(0) - phi(1))`.
* **Strictness.** `a_m > 0` and the term `j = m` equals `(1/n) m!^2 a_m Q_m = m!^2 a_m`; all other terms are `>= 0`. Correct. NUMERICAL: on all strict test functions `min_theta >= m!^2 a_m`, with equality for `n = 2`.
* **Tests of Theorem 1.2.** EXACT: for the extreme rays `(c - nu)_+^{m-1}`, `0 < c <= m^2` (uniform limits of the admissible functions `int (t - nu)_+^{m-1} rho(t) dt`, `rho >= 0` continuous), all `a_j >= 0` and the cosine sum is `>= 0` at `cos(theta) = i/40`; `2 <= n <= 12`, 1782 values of `c`. NUMERICAL (320 digits for the divided differences, 40 digits for the sums, 721 angles): 9 or 10 test functions for each `2 <= n <= 10`, among them `(m - sqrt(nu))^m`, `exp(-sqrt(nu))` and `cosh(0.8 (m - sqrt(nu))) - 1`, which are not differentiable at `0`.
  For information (not claimed in the paper): monotonicity of order `m-1` only is not enough for `n = 3` (step function: sum `= -1/3` at `theta = pi`) and `n = 4` (`(4 - nu)_+`: sum `= -1/2`).

### 3.5 Section 7

* **Theorem 7.1.** PROVED, given Proposition 6.2 and Theorem 1.2.
  * `L_k` is defined: `h_k > 0` on `[0, infinity)` for `0 <= k <= m <= p` (Lemma 2.1).
  * *Reduction to `y_1 > y_2 > 0`.* The left side of (33) is even under the exchange (`L_k -> -L_k`), vanishes for `y_1 = y_2`, and is continuous in `y_2` on `[0, infinity)` because `h_k` is continuous and positive there. So `y_1 > y_2 >= 0` by symmetry and `y_2 > 0` by continuity. Correct. The case `y_1 = y_2 = 0` is the trivial one.
  * `L(k^2) = L_k` because `u(.; k)` is a positive multiple of `h_k` for integers `0 <= k <= p`.
  * `L >= 0` on `[0, m^2]` uses `b >= 0` for `nu <= p^2` (Proposition 6.2(ii)) and `m <= p`, `y_1 > y_2`. `(-1)^j L^{(j)} > 0` on `(0, m^2)` uses Proposition 6.2(i) and differentiation under the integral over the compact interval `[y_2, y_1]` in `(0, infinity)`, where `b` is real analytic.
  * *Faà di Bruno.* `(-1)^j phi^{(j)} = sum_pi cosh^{(|pi|)}(L) prod_B (-1)^{|B|} L^{(|B|)}`; `cosh^{(i)}(L)` is `cosh L` or `sinh L`, both `>= 0` because `L >= 0`. This is where `L >= 0`, hence `p >= m`, is needed. `phi` is continuous on `[0, m^2]` and smooth on `(0, m^2)`; Theorem 1.2 applies.
  * EXACT (`p = m`, rational `e^{y}` in {1, 101/100, 3/2, 2, 7/2, 10, 1000}, all ordered pairs, `2 <= n <= 36`, 1715 cases; `e^y = 1` is `y = 0`): `a_0 >= 0`, `a_1, ..., a_m > 0` if `y_1 != y_2`, all `a_j = 0` if `y_1 = y_2`. With `Q_j >= 0` this is (32); for `n <= 10` the whole chain is exact.
  * NUMERICAL (320 digits; `2 <= n <= 8`; `p` in {`m`, `m+0.001`, `m+0.5`, `m+1`, `2m+0.3`, `3m+0.7`}; all pairs from `y` in {0, 0.1, 0.4, 1, 2.5}; 420 cases): `h_k > 0`, `a_0 >= 0`, `a_j > 0`; `L >= 0` at the nodes and `(-1)^j L[nu_0..nu_j] > 0`; direct evaluation of (33) on 181 angles at 40 digits is `>= m!^2 a_m > 0`; smallest value of `min_theta / (cosh L_0 - 1)` is 0.0159. The same sign pattern for `L` at 11 random node sets `kappa^2 < p^2`, non-integer `kappa`, order up to 7.
  * For information: the hypothesis `p >= m` cannot be dropped in (32). NUMERICAL: for `n = 2`, `p = 0.5`, `(y_1, y_2) = (0.1, 0)` the left side of (33) is negative (`-2.2 (cosh L_0 - 1)` at `theta = pi`), and for `n = 4`, `p = 2.5` it is `-0.024 (cosh L_0 - 1)`. This agrees with Remark 9.2.
* **Remark 7.2.** PROVED step by step.
  * Energy identity: integrate `psi'' conj(psi)` by parts on `(y, infinity)`; the boundary term at infinity vanishes for `Re kappa > 0`.
  * `psi(y) != 0` and `Im chi = Im(nu) int |psi|^2 / |psi(y)|^2 > 0` for `Im nu > 0`.
  * Wronskian of `psi(.; i sigma)` and its conjugate: `psi conj(psi)' - psi' conj(psi) = 2 i sigma 4^p`, hence `Im(-psi' conj(psi)) = sigma 4^p`.
  * `psi'^2 = -2 int psi' psi'' <= q(y) psi^2` because `q(v) = nu + p(p+1)/sinh^2 v` is decreasing and `-psi psi' > 0`.
  * No linear term: the measure of the Herglotz function `chi(y; .)` is carried by `(-infinity, 0]`, so `chi(nu)/nu` tends to the linear coefficient also along the positive axis; `chi = O(sqrt(nu))` gives `0`. No point mass at `0` because `chi` is bounded near `0`.
  * `b = chi(p^2) - chi(nu)` and `p^2/(s+p^2) - nu/(s+nu) = s(p^2-nu)/((s+p^2)(s+nu))` give `L = (p^2 - nu) G(nu)`.
  * `g` is nonnegative and integrable (mean value `G(0) = L(0)/p^2`); it is not bounded (logarithmic singularity at `theta = 0`), so "integrable" is the right word.
  * `(p^2 - nu)^{2i}` satisfies (1) on `(0, m^2)` for `p >= m`.
  NUMERICAL (20 digits, `(p, y)` in {(2.5, 0.7), (3, 0.4), (1.2, 1.3)}): equation for `psi` with complex `kappa` (2e-21), energy identity for complex `nu` (3e-21), boundary value of `Im chi` and the Wronskian constant (2e-10, limited by the offset `1e-12` from the cut), the bound on `chi`, the representation of `chi` at `nu` in {0.5, 2.3, `p^2`, `1+3i`} (1e-21), the formula for `b` (4e-21), the Fourier coefficients `1/(s + k^2)` (4e-20). One presentational point: Issue 6.
* **Theorem 7.3.** PROVED, given Theorem 7.1, Lemma 2.3, Proposition 3.1.
  * "If": invariance under `t -> t + 2 pi/n`.
  * "Only if": the radii are admissible by hypothesis (and `0` is admissible), Lemma 2.2 applies for `1 <= k <= m <= p`, the `f_k` are positive on `A` for these `k`, `f_k(0) = 0`.
  * With `w = r^p`: `(1/2)(w(r)/w(s) + w(s)/w(r)) = cosh(p log(r/s))`, `f_k/w = h_k(Y)`, so `L_k` of (10) is `L_k` of Theorem 7.1 with `y_1 = Y(r)`, `y_2 = Y(s)`. From (32): `2 sum_{k>=1} c_k cosh(L_k) cos(k theta) >= F_n(theta) - cosh(L_0)`. Hence `V >= cosh(p log(r/s)) - cosh(L_0) + F_n(theta)`.
  * *The case `Y(r) = Y(s)`, `r != s`* (that is, `s = (1+H)/r`, for instance the pair `1-h`, `1+h`): Theorem 7.1 is stated for all `y_1, y_2 >= 0`, including equal ones, where all `L_k = 0` and (32) is an equality. Then `V = cosh(p log(r/s)) - 1 + F_n > 0`. Covered.
  * Lemma 2.3 (needs `p >= 1`, true since `p >= n-1 >= 1`): for `r > s`, `f_0(r) > f_0(s)` gives `L_0 > -p log(r/s)` and `r^{-2p} f_0(r) < s^{-2p} f_0(s)` gives `L_0 < p log(r/s)`. So `cosh(L_0) < cosh(p log(r/s))` and `V > 0` strictly.
  * NUMERICAL (30 digits): `H` in {0, 1, -0.04, -0.25, -0.81}, `n` in {2, 3, 4, 6}, `p` in {`m`, `m+0.5`, `2m+0.3`}, 7 or 8 admissible radii each (boundary radii, `r = 1` for `H = 0`, pairs `r, r*`), 1512 pairs, 91 angles: `V - [cosh(p log(r/s)) - cosh L_0 + F_n] >= 0`; all `L_k = 0` on the 216 pairs with `Y(r) = Y(s)`; `cosh(p log(r/s)) - cosh L_0 > 0`; `V > 0` with smallest `V / cosh(p log(r/s))` equal to 0.0055.
  * NUMERICAL end-to-end test that does not use the proof (double precision, `H = 0.3`): Gauss-Newton search for zeros of `(E_1, ..., E_{n-1})` from random starting points; `n = 3`, `p = 2.5`: 120 zeros from 120 starts, all regular triangles; `n = 4`, `p = 3.5`: 119 zeros from 120 starts, all squares. Weak evidence only.
* **Proof of Theorem 1.1.** PROVED, given Lemma 6.1(ii).
  * `p = m`: trigonometric polynomial of degree at most `m`, real; constant iff the coefficients of orders `1, ..., m` vanish.
  * `p > n-1`: Theorem 7.3 applies (`H >= 0`, `p >= n-1`). For a regular `n`-gon `e^{in theta_j} = e^{in theta_1}`, so the coefficient of `e^{-in t}` is `(-1)^n n r^p h_n(Y(r)) e^{in theta_1}`. For `Y(r) > 0`: `h_n = ((-1)^n (-p)_n / n!) u(.; n)`, `u > 0` by Lemma 6.1(ii) with `kappa = n` (stated for all `kappa >= 0`, also `kappa > p`), and `(-p)_n != 0` iff `p` is not in {0, ..., n-1}. For `Y(r) = 0` (iff `H = 0`, `r = 1`, as `H >= 0`): `h_n(0) > 0` since `p - n + 1 > 0`. See Issue 4 for the reference.
  * NUMERICAL (20 digits, 9 cases incl. `n-1 < p < n`, integer `p = n`, `Y(r) = 0`, and `H < 0` with a boundary radius): coefficients `1, ..., n-1` vanish, the `n`-th equals the formula (2.6e-21 relative to the mean value), it is `!= 0` for `p > n-1` and `= 0` for `p = n-1`.

---

## 4. Interface with Sections 5 and 6

What Sections 2, 4, 7 use, and where it is stated:

1. **Proposition 4.1** (`Q_j >= 0`, `n >= 2`, `0 <= j <= m`). Supplied by Theorem 5.1 (`N >= 1`, `lambda >= 1`) through (14): `j = 0` is `lambda = 1`, `N = m` (the case "clear" by the Fejér identity; the proof of Theorem 5.1 itself assumes `lambda > 1`); `1 <= j <= m-1` is `lambda = j+1 >= 2`, `N = m-j >= 1`; `j = m` would be `N = 0`, which Theorem 5.1 excludes, and is treated separately by `Q_m = n`. Alternatively Proposition 5.4 (`lambda > 1`, `N >= 1`) for `1 <= j < m`, with `Q_0 = n F_n` and `Q_m = n`. The ranges fit exactly. (14) itself: PROVED and EXACT.
2. **Lemma 6.1(ii)**: `u(y; kappa) > 0` for `y > 0`, `kappa >= 0`. Used at `kappa = k`, `0 <= k <= p` (positivity of `h_k`, Lemma 2.1) and at `kappa = n` (proof of Theorem 1.1). Section 6 assumes `p >= 1`; Lemma 2.1 is stated for `p > 0` (Issue 3).
3. **(28) and the sentence after it**: `u(.; k)` is a positive multiple of `h_k` for integers `0 <= k <= p`; `u` is real analytic in `(y, kappa)`, also near `kappa = 0`; `u(y; p) = 1`. Used for `L(k^2) = L_k`, for the continuity of `L` on `[0, m^2]` and its smoothness on `(0, m^2]`.
4. **Proposition 6.2(i)** for all `j >= 1`, `y > 0`, `nu > 0`, and **(ii)** (`b(y; p^2) = 0`, `b > 0` for `0 <= nu < p^2`). Used for `(-1)^j L^{(j)} > 0` on `(0, m^2)` and `L >= 0` on `[0, m^2]`. Exactly as stated.
5. **Remark 7.2** uses the equation of Lemma 6.1(ii) and the relation (29) for complex `kappa` (Issue 6).

Nothing else from Sections 5 and 6 is used in Sections 1 to 4 and 7.

---

## 5. Edge cases requested

| Case | Where it enters | Result |
|---|---|---|
| non-integer `p` | (6); `h_k(0)`; sign of `(-p)_k`; Lemma 2.3 (`p >= 1`); Theorem 7.1 | all formulas and signs correct; convergence of the binomial series for `q < 1`; at `y = 0` the paper uses the integral, not the series |
| `y = 0` | `h_k(0) > 0`; continuity of `h_k`; reduction in Theorem 7.1 | correct |
| `H = 0`, `|x_j| = 1` | `r = 1` lies in `A`, `Y = 0`, the summand vanishes at one point; derivative of `f_0` at `r = 1` | correct (Issue 5: justification missing) |
| `H = -h^2`, `r = 1 -+ h` | `Y = 0`; `f_k = r^p h_k(0)`; step across the gap; the pair `(1-h, 1+h)` has equal `Y` | correct |
| points at the origin | `0` admissible; constant contribution; `f_k(0) = 0`; `n' = n` in Proposition 3.1 | correct |
| repeated points | term `F_n(0) = n > 0` in Proposition 3.1 | excluded, correct |
| `n = 2` | `m = 1`; (12) is `phi(0) + phi(1) cos(theta)`; Theorem 7.3 is the statement that `f_1` is strictly increasing on `A` | correct |
| `Y(r) = Y(s)`, `r != s` | Theorem 7.1 with `y_1 = y_2` (equality) | correct |
| `p > n-1`, no configuration | `n`-th Fourier coefficient, both cases `Y(r) > 0`, `Y(r) = 0` | correct (Issue 4: reference) |

---

## 6. Issues

All are minor. No statement of a theorem, lemma or proposition in Sections 1 to 4 and 7 is wrong.

**Issue 1 (minor). Abstract, last sentence.**
> "And we consider negative shifts: the statement is false for every $H<-1$, and it is true for all $H\ge-1$ if $n\le29$."

As written this is false for `n = 2`: `sum_{j=1,2} (H + |z - x_j|^2) = 2H + 2 + |x_1|^2 + |x_2|^2 - 2 Re(conj(z)(x_1 + x_2))` on `|z| = 1` is constant iff `x_1 + x_2 = 0`, for every real `H` (for example `H = -5`). The restriction `n >= 3` is stated correctly in Section 1.2 ("If $n\ge3$, the statement is false for every $H<-1$") and in Proposition 9.3.
*Fix:* "And we consider negative shifts: for $n\ge3$ the statement is false for every $H<-1$, and it is true for all $H\ge-1$ if $n\le29$."

**Issue 2 (typo level). Section 1.3, outline.**
> "From this we deduce in Section 6 that $L_k=L(k^2)$ with a function $L\geq0$ whose derivatives alternate in sign."

With `L_k = log((f_k(r)/r^p)/(f_k(s)/s^p))` as displayed just before, `L >= 0` holds only if `Y(r) >= Y(s)`. Example: `H = 0`, `r = 1`, `s = 2`: `Y(r) = 0 < Y(s) = log 2`, and `L_k = log(h_k(0)/h_k(log 2)) < 0` for `k < p`. Harmless because `V` is symmetric in `r, s`, and the proof of Theorem 7.1 makes the reduction explicitly.
*Fix:* "From this we deduce in Section~\ref{sec:monotone} that, after interchanging $r$ and $s$ if necessary, $L_k=L(k^2)$ with a function $L\geq0$ whose derivatives alternate in sign."

**Issue 3 (minor). Lemma 2.1 for `0 < p < 1`.**
> Section 2: "Let $p>0$ be real." Proof of Lemma 2.1: "Positivity of $h_k$ on $(0,\infty)$ is part of Lemma 6.1 below". Section 6: "Let $p\ge1$ be real."

For `0 < p < 1` the lemma referred to is not stated. The assertion of Lemma 2.1 remains true: then only `k = 0` satisfies `0 <= k <= p`, and `h_0 > 0` is evident from (5). Nothing later uses `p < 1`.
*Fix:* "Positivity of $h_k$ on $(0,\infty)$ is part of Lemma~\ref{lem:ode} below if $p\ge1$; for $0<p<1$ only $k=0$ occurs, and $h_0>0$ is evident from \eqref{eq:hk}."

**Issue 4 (minor). The value `h_n(0)` in the proof of Theorem 1.1.**
> Proof of Theorem 1.1: "If $Y(r)=0$, then $H=0$, $r=1$, and $h_n(0)=\Gamma(2p+1)/(\Gamma(p+n+1)\Gamma(p-n+1))\ne0$ since $p-n+1>0$."
> Proof of Lemma 2.1: "Let $0\le k\le p$. Then ... $h_k(0)=\Gamma(2p+1)/\bigl(\Gamma(p+k+1)\Gamma(p-k+1)\bigr)>0$ by the classical integral ..."

For `n-1 < p < n` the index `k = n` is larger than `p`, outside the range in which the formula was stated. The formula is true for every integer `k >= 0` (PROVED above from (6), continuity and Gauss's theorem; NUMERICAL to 28 digits for `0 <= k <= 8`, also `k > p`), so only the statement of its range has to be widened.
*Fix (proof of Lemma 2.1):* "For every integer $k\ge0$ we have $h_k(0)=\Gamma(2p+1)/\bigl(\Gamma(p+k+1)\Gamma(p-k+1)\bigr)$, with $1/\Gamma=0$ at the poles, by the classical integral for $\int_0^{2\pi}(2-2\cos\psi)^p\cos k\psi\,d\psi$ (or by letting $y\to0$ in \eqref{eq:hkseries} and Gauss's summation theorem); this is positive for $0\le k\le p$." In the proof of Theorem 1.1 add "by the formula in the proof of Lemma~\ref{lem:hk}".

**Issue 5 (minor). Lemma 2.3: two justifications left out.**
> "In the interior of $\mathcal A$ we have $f_0'(r)=\frac p\pi\int_0^{2\pi}\omega(\psi)\,(r-\cos\psi)\,d\psi$" and "$f_0$ is strictly increasing on both parts".

(a) For `H = 0` the interior of `A` contains `r = 1`, where the base `1 + r^2 - 2r cos(psi)` vanishes at `psi = 0`. Differentiation under the integral sign is legitimate there because `p >= 1` (the function `t -> t^p` is `C^1` on `[0, infinity)`); this is a second place where `p >= 1` is used. (b) The two parts `(0, 1-h]` and `[1+h, infinity)` contain the boundary radii, where `f_0' > 0` was not shown; the claim needs the continuity of `f_0` on `A`. Both are true and routine; the lemma is correct.
*Fix:* "In the interior of $\mathcal A$ we may differentiate under the integral sign, because $t\mapsto t^p$ is continuously differentiable on $[0,\infty)$ for $p\ge1$:" and "... and $f_0$, which is continuous on $\mathcal A$, is strictly increasing on both parts;".

**Issue 6 (minor). Remark 7.2 uses Section 6 for complex `kappa`.**
> "Multiplying the equation for $\psi=\psi(\cdot\,;\kappa)$ by $\bar\psi$ ..." and "by \eqref{eq:psiinf} the Wronskian of $\psi(\cdot\,;i\sqrt s)$ and its conjugate is the constant $2i\sqrt s\,4^p$".

Lemma 6.1 and (29) are stated for real `kappa >= 0`. The remark uses the equation for `Re kappa > 0` and (29), together with its derivative in `y`, at `kappa = i sqrt(s)`. Both extensions are immediate (the coefficient computation in the proof of Lemma 6.1(i) is valid for complex `kappa`, and `psi = 2^p e^{-kappa y} (1 - e^{-2y})^{-p} F(e^{-2y})`), and I confirmed them numerically, but they are not what Section 6 states.
*Fix:* after "The functions $u$ and $\psi$ are analytic in $\kappa$ for $\operatorname{Re}\kappa>-1$." add "The equations of Lemma~\ref{lem:ode} and the relation \eqref{eq:psiinf}, also after differentiation in $y$, hold for these $\kappa$, with the same proofs."

---

## 7. Scripts

All in `code/referee/`, self-contained (no file input, no paths), Python 3 with `sympy`, `mpmath`, `numpy`. Each prints `PASS`/`FAIL` lines and ends with `ALL PASS`; exit code 0 on success. CPU times measured on the shared machine.

| Script | Content | CPU time |
|---|---|---|
| `F1-core_fourier.py` | Section 2: (6), `h_k(0)`, integer `p`, `f_k`, inversion, Lemma 2.2 | 27 s |
| `F1-core_f0.py` | Lemma 2.3: derivative formula, Chebyshev, monotonicity, gap, `|L_0| < p log(r/s)` | 22 s |
| `F1-core_criterion.py` | Proposition 3.1: kernel identity, summed identity, Fejér kernel | 1 s |
| `F1-core_newton.py` | Section 4: product identity, (12), (14), `Q_j >= 0` spot check, tests of Theorem 1.2, extreme rays | 14 s |
| `F1-core_kernel_exact.py` | Theorem 7.1 for `p = m` in exact arithmetic | 15 s |
| `F1-core_kernel.py` | Theorem 7.1 for real `p >= m`, 320 digits; failure for `p < m` (information) | 26 s |
| `F1-core_main.py` | Theorem 7.3 (`V > 0`, negative `H`), proof of Theorem 1.1, end-to-end search | 22 s |
| `F1-core_remark.py` | Remark 7.2 | 7 s |

Final run: all eight scripts end with `ALL PASS` (55 `PASS` lines, no `FAIL`).

Three intermediate failures occurred while the scripts were written; all were faults of the scripts, not of the paper, and are repaired: a slightly negative base (rounding `1e-20`) raised to a non-integer power at the boundary radii; a quadrature with insufficient relative accuracy for `f_0(0.001)`, `p = 9.7`; and an angle `2 pi - 1e-16` compared with `0` in the regularity test of the end-to-end search.

---

## 8. Not verified

* The literature: that [KN] contains the theorem as quoted, that Lemma 3 of [KN] is the inequality (2) for the powers `(m^2 - nu)^j`, that Proposition 3.1 is due to Shmalo and Khandhawit in the forms described, that the system `E_k = 0` is that of [BR] and [Bosuwan], and all statements of Section 1.4 about [AFTD], [Hornung], [Ledger], [Hartman76], [Hartman79]. I read no source.
* Sections 5 and 6 (black boxes): Theorem 5.1, Proposition 5.4, Lemma 6.1, Proposition 6.2. I only spot-checked their consequences that enter my sections (`Q_j >= 0` exactly for `n <= 10` and at rational points for `n <= 26`; signs of the divided differences of `L` numerically).
* Sections 8 and 9: the proofs of Theorem 1.3 and of Proposition 9.3. For Theorem 1.3 I checked only that the statement is consistent with (9) and (36).
* Theorem 7.1 and Theorem 7.3 for real `p` are confirmed numerically only on the finite grids listed above; their validity for all parameters rests on the proofs, which I checked, and on Sections 5 and 6.
* The compiled PDF and HTML were used only to confirm the numbering.
