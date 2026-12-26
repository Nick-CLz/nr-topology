# A6-falsify: attempt to break the statements of `notes/PROOF-all-n.md`

Role: counterexample hunter. Every statement was attacked with my own code, written from the definitions; no project
script is imported or copied. Labels: **PROVED** = I derived it by hand, **EXACT** = exact rational / integer / modular
arithmetic, **NUMERICAL** = floating point, with digits and ranges given. Numerics are never called a proof.

## 1. Verdict

**No statement could be broken, and I found no error.** The margin in (1) is thin but clean: the quantity that has to be >= 0,
divided by `cosh L_0 - 1`, never went below `0.9792/(2n)`. Its minimum is about `1/(2n)`, so it tends to 0 with n, and it is reached only
in the limit `y_1, y_2 -> 0`.

| statement | result | strongest support I have |
|---|---|---|
| (1) `V_0 >= F_n + cosh(mD) - cosh(L_0)` | survives | full chain without the general argument for `kappa_i >= 0` for all `n <= 100` (PROVED + EXACT, section 6.3); 7.15 million rigorous point tests |
| (2) alternating signs of `d^j/dnu^j log(u(y_1)/u(y_2))` | survives | PROVED by a second, different argument (section 6.1) |
| (3) `T_N >= 0`, sum of squares, `kappa_i >= 0` | survives | EXACT for 2308 random `(lambda,N)`, `N <= 40`; algebra re-derived by hand (section 6.2) |
| (4) controls | every type of control detects failure; the single cases that did not fail are listed | section 4 |
| (5) the conjecture, `n = 3..7` | no non-polygonal solution | NUMERICAL, 2 000 000 starts (section 5) |

**Disclosure.** I was asked to read only the theorem and the statements. The file viewer showed the whole file, so I also saw the
arguments. The tests of (1)-(5) use only definitions; section 3.4 deliberately tests the displayed intermediate identities.

## 2. Statement (1)

Notation: `G = V_0 - F_n - cosh(mD) + cosh(L_0) = sum_{|k|<=m} c_|k| (cosh L_|k| - 1) e^{ik theta}` and `R = G/(cosh L_0 - 1)`.
(1) says `R >= 0`. I use `cosh L_k - 1 = (h_k(y_1)-h_k(y_2))^2 / (2 h_k(y_1) h_k(y_2))` (no logarithm, no cancellation in `k`) and
`(m-k+1) h_{k-1} = (m+k+1) h_{k+1} + 2k cosh(y) h_k`, `h_m = 1` (all terms positive, hence stable). The recurrence was checked exactly
against the expanded power `(X + w + 1/w)^m`.

**2.1 EXACT point tests, n = 2..40** (`A6-falsify_ineq_exact.py`). `e^{y_1}, e^{y_2}` rational, so `cosh L_k` is rational;
`cos(k theta)` is rounded and the rounding error is bounded and subtracted. 7 154 634 samples, 49 361 pairs. Structured pairs:
`y_2` in {0, 1e-9, 1e-4, .02, ..., log n, log 1.5n, 2 log n}, `D` from 1e-10 to log 50; plus random pairs. Angles: a grid, the zeros
`2 pi l/n` of `F_n` and points very close to them, `pi` and points close to it.
Not certified positive: **0**. `L_0 < mD` violated: **0**. Smallest `2n R` = 0.979200 (n = 6).

**2.2 NUMERICAL optimisation, n = 2..40, 420 bits** (`A6-falsify_ineq_opt.py`). Nelder-Mead in `(log y_2, log D)`, global minimum
over theta at each step, four boxes. 41 036 outer evaluations, negative minima: **0**. The minimiser is always the corner
`y_2 -> 0, D -> 0`, where `L_k/L_0 -> 1 - k^2/m^2` and

    R -> R_corner(theta) = sum_{|k|<=m} c_|k| (1 - k^2/m^2)^2 e^{ik theta},   min R_corner about 1/(2n).

| n | 3 | 4 | 5 | 6 | 7 | 8 | 10 | 20 | 40 | 100 | 1000 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `2n min R_corner` | 1.5 | 0.97975 | 1.10446 | 0.97920 | 1.05025 | 0.98626 | 0.99070 | 0.99754 | 0.99938 | 0.9999 | 1.0000 |

With `y_2` near `log n` the minimum of `2n R` is >= 1.0009; with `y_2 >= 1.5 log n` it is about 3; with `D >= 0.3` it is slightly
above the corner value. The value 0.0125 quoted in the file for n <= 40 agrees with `R_corner` at n = 40 (0.012492).

**2.3 NUMERICAL, large n** (`A6-falsify_ineq_large.py`). Weights with 60 digits, theta by FFT with an a-priori error bound,
the minimum, `theta = pi` and the worst zero of `F_n` recomputed with 60 digits; then a float64 scan with local search.

| n | 60-digit pairs | grid values | error bound | min `2n R` | scanned pairs | min `2n R` for `y_2 >= log n` |
|---|---|---|---|---|---|---|
| 100 | 2112 | 1 691 712 | 9.0e-13 | 0.999900 | 26 900 | 1.5526 |
| 300 | 1112 | 2 669 912 | 3.1e-12 | 0.999989 | 9 100 | 1.5368 |
| 607 | 612 | 2 972 484 | 6.8e-12 | 1.000003 | 5 988 | 1.5329 |
| 1000 | 412 | 3 296 412 | 1.2e-11 | 0.999999 | 3 020 | 1.5314 |
| 3000 | 262 | 6 288 262 | 3.9e-11 | 1.000000 | 1 320 | 1.5298 |

Values below the error bound: **0**. `L_0 < mD` violated: **0**. The same with fewer pairs for n = 41, 50, 64, 81, 99, 150, 200, 450,
2000 and 10000 (40 pairs): no violation.

**2.4 All theta at once** (`A6-falsify_alltheta.py`). A grid can miss a narrow dip. For 2130 sampled pairs (16 values of n from 2 to 40,
and n = 60, 100, 200, 300, 607, 1000, 3000) the inequality is certified for **every** theta: `R >= 1` for `|theta| <= pi/(2m)`, and elsewhere
`4 sin^2(theta/2) R` is a trigonometric polynomial of degree n, controlled between grid points by the Ehlich-Zeller and Bernstein
inequalities, with floating-point error bounds subtracted. Not certified: **0**.

## 3. Statements (2), (3) and the bridge between them

**3.1 Statement (2)** (`A6-falsify_cm.py`, `A6-falsify_hankel.py`).
* Series in nu, 1500-5760 bits: m = 1,2,3,4,5,7,10,15,20,29,39,60 (orders 0..40) and m = 99 (orders 0..30), 14 values of `nu/m^2` from
  1e-10 to 1, 25 values of y from 0 to 15: 175 416 signs decided, all positive, 0 undecided.
* EXACT: rational `kappa`, rational `e^{-2y}`, m = 1..12, orders up to 21: 6076 signs, all positive.
* Orders up to 200 (m = 2, 12) and 120 (m = 1, 5): no violation. A complex singularity of the logarithm nearer than nu = 0 would show here.
* Sharper test: by section 6.1 the Taylor coefficients form a Hausdorff moment sequence. 546 Hankel determinants up to 7x7
  (26 cases): all positive, each confirmed at two precisions.

Warning for other testers: the true values are `O(y^{2j})`. At 400, 800 and 1600 bits I saw negative signs for m = 39; they were rounding
noise and vanished at 3200 bits. The script now reports such cases as undecided and raises the precision.

**3.2 Statement (3)** (`A6-falsify_sos_exact.py`), all EXACT.
* 2308 pairs `(lambda,N)`, N = 1..40, `lambda` = 1, `1 + 1e-7 ...`, integers, random fractions, up to 1e6; 40 338 coefficients. The identity is
  compared at N+1 points (this proves it for that pair); `kappa_N > 0`, `kappa_{N-1} = 0`, `kappa_i >= 0`, and `> 0` for
  `lambda > 1, i <= N-2`; step (d) and the positivity of every term of `Psi`. Failures: **0**.
* The identity at random `(lambda, x)` modulo two large primes for N = 1..120 and 130, 140, ..., 300: 276 tests, 0 failures.
* `kappa_i` recomputed by elimination, without the stated formula, for N <= 14: 595 coefficients, 0 differences.

**3.3 Bridge** (`A6-falsify_newton.py`). EXACT for n = 2..40: 16 065 coefficients `a_j` (j >= 1), all `> 0`; Newton interpolation,
`Q_j = (j+1) T_N` and the reassembled formula for `V_0` hold exactly. With 2500 digits for n = 40, 60, 100, 150, 200, 300: 12 630 positive,
0 negative, 4 undecided (all at n = 300).

**3.4 Displayed identities of Steps 1 and 3** (`A6-falsify_identities.py`): recurrence, ODE, the two sums of (a), the telescoping, `A_0`, `A_s`,
Clausen, inversion, (c), (d). 10 388 exact tests, 0 failures.

**3.5 End to end** (`A6-falsify_shifted.py`). The symmetrised pair kernel `V_H(r,s,theta)`, built from the original radial functions
`f_k` without `h_k` and without the transfer theorem, at rational `r, s, H >= 0, cos(theta)`: 10 140 EXACT values, n = 3..24, including `r = 1/s`,
`r` close to `s`, angles at the zeros of `F_n`. All `> 0`; smallest `V_H/(cosh(m log(r/s)) - 1)` = 0.085.

## 4. Controls: do the tests have power?

| control (`A6-falsify_controls.py`) | outcome |
|---|---|
| A. directed kernel, not symmetrised | no failure for n = 5, 10, 15, 17, 18; fails for n = 19 (-4.1e-4), 20, 25, 40 (-0.36). The paper quotes the same threshold: the directed test works for n <= 18 and fails for n >= 19 |
| B. (1) outside its domain, `X_2 = 2 cosh y_2 < 2` | fails from X_2 = 1.650 (n=3), 1.225 (5), 0.985 (7), 0.490 (10), 0.400 (20), 0.265 (40); no failure seen for n = 4, 6, 8 |
| C. `h_k -> h_k (cosh y)^{-eps(-1)^k}` | (1) breaks for eps >= 0.0354 (n=5), 0.0134 (10), 0.0044 (20), 0.0015 (40), 0.0005 (100). The opposite sign of eps gave no failure |
| D. `lambda = 1 - delta`, delta = 1e-2, 1e-6, 1e-9 | EXACT: `T_N < 0` at a sampled point and N-1 negative `kappa_i` for N = 2, 3, 5, 10, 20, 40. So `lambda >= 1` is sharp. For N = 1 nothing fails (`T_1` is proportional to 1 + cos theta) |
| E. one coefficient of u times `1 +- 1e-2, 1e-4, 1e-8` | wrong signs in (2) from order 2-9 on, in 16 of 18 cases (exceptions: m = 5 with -1e-4 and -1e-8). `d/dkappa` instead of `d/d(kappa^2)`: fails at order 2 |
| Hankel test with a coefficient times `1 + 1e-6` | 18 negative determinants |

## 5. The conjecture itself

`A6-falsify_conjecture.py`. Unknowns `x_1..x_n`; residual `rho_k = E_k(x) / (sum_j f_k(|x_j|)^2)^{1/2}`, which is scale-free, so `x -> 0` is not a
fake zero. `d` = relative distance of x to the best regular n-gon (0..1). `eta` = the same expression built from power sums; it vanishes
exactly at the regular n-gons, so minimising `|rho|/eta` removes them. Batched Levenberg-Marquardt, analytic Jacobian. For each of the
25 pairs, n = 3..7 and H = 0, 0.01, 0.3, 1, 5: 5 seeds, 40 000 plain and 40 000 deflated starts.

**Non-polygonal zeros: 0 of 1 000 000 plain starts** (828 032 end at regular n-gons, 125 910 at local minima with `|rho| > 0`, 46 058 stop
unfinished). **Zeros of `|rho|/eta`: 0 of 1 000 000 deflated starts.** Smallest residuals away from polygons, over all H and seeds:

| n | smallest nonzero local minimum of `\|rho\|` (at d) | smallest `\|rho\|/eta` | smallest `\|rho\|` at d = 0.05 | d = 0.10 | d = 0.30 |
|---|---|---|---|---|---|
| 3 | 0.9282 (0.90) | 0.8289 | 0.0865 | 0.1727 | 0.5006 |
| 4 | 0.9114 (0.72) | 0.7138 | 0.0999 | 0.1993 | 0.5791 |
| 5 | 0.9004 (0.57) | 0.6329 | 0.1117 | 0.2228 | 0.6432 |
| 6 | 0.8933 (0.46) | 0.5724 | 0.1224 | 0.2439 | 0.6920 |
| 7 | 0.8884 (0.37) | 0.5236 | 0.1322 | 0.2636 | 0.7218 |

Between the five values of H these numbers differ by at most 2 units in the last digit, except at d = 0.30 (by up to 0.006, n = 3).
Near the polygons the smallest `|rho|/d` is close to `sqrt(n)`: the zero is clean and there is no nearly flat direction.

* Unfinished runs. All 9360 of seed 1 were continued for 4000 iterations: 178 reach polygons, 0 non-polygonal zeros, the rest stay at
  `|rho| >= 0.8934`. In the 7 logs with the smallest unfinished values, the 40 best runs were continued for 20 000 iterations: the
  best run of each ends at a regular polygon. Some deflated runs drift to infinity at constant `|rho|/eta`; they are not converged minima.
* Positive control, H = -2, where the conjecture is false: 1000 starts give 414, 538, 442, 516 and 538 non-polygonal zeros for n = 3, 4, 5, 6, 7.
* Continuation from H = -1.5 upwards (`A6-falsify_negH.py`, n = 3..8). Non-polygonal solutions were followed up to H = -1.0000001 (n = 3, 4),
  -1.0000005 (5), -1.0010 (6), -1.0021 (7) and -1.025 (8, fewer starts); they shrink to x = 0 where the tracking gets close to -1.
  Fresh random searches at seven or eight values of H from -0.98 (n = 8: -0.925) to 0 find none.
* Large n with `C_k` symmetry (`A6-falsify_symmetric.py`): n = pk between 12 and 1000, p = 3..6, H = 0, 0.01, 0.3, 1: 37 100 starts,
  0 non-polygonal zeros, smallest other `|rho|` 0.827. With an artificial non-monotone factor in `f_k` the same code finds
  non-polygonal zeros in 776 of 1000 (n = 15), 766 of 1000 (n = 100) and 327 of 400 (n = 300) starts.

## 6. What I can prove

### 6.1 Statement (2), a second proof (PROVED)

It replaces the induction over j in Step 1 and gives more. Let `psi_nu = u/sinh^m`, `nu = kappa^2 > 0`,
`q(v) = m(m+1)/sinh^2 v >= 0`. I re-derived `psi'' = (nu + q) psi` from the coefficients: the coefficient condition is
`[(kappa+2b)^2 - kappa^2] a_b = [(2m-kappa-2b+2)^2 - kappa^2] a_{b-1}`, which is the stated recurrence.

1. Fix y > 0. `H_y = -d^2/dv^2 + q` on `L^2(y,oo)` with Dirichlet condition at y is self-adjoint and >= 0. `psi_nu` decays like
   `e^{-kappa v}`. If `psi_nu(y) = 0`, then `psi_nu` would be an eigenfunction with eigenvalue `-nu < 0`: impossible. So `psi_nu > 0` on `(0,oo)`.
2. Let `f_nu = psi_nu/psi_nu(y)`. For mu, nu > 0, `f_nu - f_mu` is in the domain and `(H_y + nu)(f_nu - f_mu) = (mu - nu) f_mu`, so
   `f_nu = (H_y + mu)(H_y + nu)^{-1} f_mu`.
3. Let `Q = -psi'/psi`. Green's identity gives `Q(y;nu) - Q(y;mu) = (nu - mu) int_y^oo f_nu f_mu`. Hence, with the spectral measure `sigma_mu`
   of `f_mu` (positive, on `[0,oo)`, not zero),
   `d_nu Q = ||f_nu||^2 = int (s+mu)^2/(s+nu)^2 dsigma_mu(s)` (by 2, `f_mu -> f_nu` in `L^2` as mu -> nu).
4. `b = u'/u = m coth y - Q`, so `(-1)^j d_nu^j b = j! int (s+mu)^2/(s+nu)^{j+1} dsigma_mu(s) > 0` for all j >= 1 and all nu > 0. Also `u(.;m) = 1` gives
   `b(y;m^2) = 0`, so b > 0 on `(0,m^2)`.
5. `log(u(y_1)/u(y_2)) = int_{y_2}^{y_1} b dy` for `y_2 > 0`. For `y_2 = 0` let `y_2 -> 0`; `u(0;kappa) = (m+1)_m/(kappa+1)_m > 0`. QED

All signs are strict, for `y_1 > y_2 >= 0`. The derivative `-L'` is an integral of `(s+nu)^{-2}` against a positive measure; section 3.1 tests this structure.

### 6.2 Hand check of the rest (PROVED, using Clausen, Whipple and the quadratic transformation as known theorems)

* Step 2: the product formula, the mean value form of `a_j`, the signs under composition with `cosh z - 1`, the formula for `V_0`, `L_0 < mD`, and
  `(n-k) binom(m-k,j) binom(m+k,j) = (j+1) binom(n-k,j+1) binom(m+k,j)`.
* Step 3(a): both sums, the telescoping including the boundary terms, `A_0`, and `A_{s+1}/A_s` from
  `(lambda+s) A_s = s N(N+lambda) B_s`, `B_{s+1} = A_s - s^2 B_s`, `B_s = sum_k g p_s`.
* Step 3(b): the file states the inversion without proof. A proof: its coefficient equals `(-1)^i binom(s,i) (gamma+2i)/(gamma+i)_{s+1}`. With `i = r+p`,
  `S = s-r`, `G = gamma+2r`, orthogonality reduces to `sum_p t_p = 0` for `S >= 1`, `t_p = (-1)^p binom(S,p) (G+2p)/(G+p)_{S+1}`, and
  `t_p = U_{p+1} - U_p` with `U_p = (-1)^{p-1} binom(S-1,p-1)/(G+p)_S`, `U_0 = U_{S+1} = 0`.
* Step 3(c): `kappa_i` from (a) and (b); both 4F3 are balanced; Whipple with the stated a, d has the stated prefactor.
* Step 3(d): parameters, prefactor, and the sign of every factor for `s <= M-2`.
* Pair criterion and transfer theorem of the paper, as used in the last line of the theorem.

### 6.3 Finite certificate for n <= 100 (PROVED + EXACT)

`A6-falsify_cert_small.py`: for all 4950 pairs `(j,N)` with `j >= 1, N >= 0, j + N <= 99` the identity `Q_j = (j+1) sum kappa_i S_i` (`S_i` = the i-th square)
is checked exactly at N+1 points with `Q_j` taken from its definition, and all 166 551 rational `kappa_i` are >= 0. Failures: **0**. Together with
6.1 and Step 2 this proves the theorem for every n <= 100 without the general formulas of Step 3.

## 7. Remarks on the text (minor; no statement changes)

1. Step 1, "Differentiate the last formula j times": this differentiates under `int_y^oo`. Add one line: `psi(v;nu)/psi(y;nu)` is a finite sum of exponentials
   times `(1-e^{-2v})^{-m}`, so its nu-derivatives are `O((1+v)^j e^{-kappa v})`, locally uniformly in nu > 0. Or use 6.1, which needs no induction.
2. Step 3(d) at `lambda = 1`: in Whipple's formula the term s = M is 0/0, because `(2-M)_M = 0` and `((3-lambda)/2-M)_M = 0`. The displayed result (sum up to
   M-2) is right by continuity from `lambda > 1`. Say so. The theorem itself uses only `lambda = j+1 >= 2`.
3. Optional: the inequality is always strict, `V_0 > F_n + cosh(mD) - cosh(L_0)`, because `a_m > 0` and `Q_m = n`.

## 8. False alarms of my own code (all resolved)

Rounding noise in (2) for m = 39 (section 3.1); a Jacobian mismatch at configurations with tied angles, only in the fixed-distance mode, where the
distance is not differentiable; search runs stopped too early in curved valleys, which looked like small nonzero residuals; a normalised `Q_j` of -192 at
n = 40, which was an integer overflow in a scratch script (exact minimum: 0, attained by `Q_{m-1}`, proportional to `1 + cos theta`, at `theta = pi`).

## 9. Not verified

* Numerical parts are samples. For n > 100 the theorem rests on the general argument of Step 3, which I checked by hand and tested, not on a certificate.
* The search in section 5 cannot exclude solutions; it covers n = 3..7 without symmetry, larger n only with `C_k` symmetry.
* Clausen's formula, the quadratic transformation and Whipple's transformation were used as known (tested exactly, not re-proved).
* Not looked at: the parts of the paper on real exponents, negative shifts and topology.

## 10. How to repeat

Python 3 with numpy and mpmath, scripts in `code/referee/`, each call below about a minute or less on a free core.

    A6-falsify_ineq_exact.py 2 20 7 1500      (also 21 28 7 1000 | 29 34 7 800 | 35 40 7 700)
    A6-falsify_ineq_opt.py 2 14 6             (other ranges up to 40 in parts)
    A6-falsify_ineq_large.py 607 both         (n = 100, 300, 1000; for 3000 use hp and scan separately)
    A6-falsify_alltheta.py 3,5,10,40,100,607 40 1
    A6-falsify_cm.py series 1,2,3,4,5,7,10    | exact 1 9 40 2 | high 2,12 201
    A6-falsify_hankel.py 7 20 1
    A6-falsify_sos_exact.py exact 1 20 80 11  | mod 1 120 1 | indep
    A6-falsify_newton.py exact 2 20 60 1      | hp 40,60,100,150 25 1
    A6-falsify_identities.py 60 1
    A6-falsify_shifted.py 3 14 120 1
    A6-falsify_cert_small.py 100 PART 24      (PART = 0..23; or 61 PART 8)
    A6-falsify_controls.py all                (or one of A B C D E)
    A6-falsify_conjecture.py run 5 0,1 2000 1 | control 5 -2 1000 7 | follow 5 0 8000 1 4000 | selftest
    A6-falsify_negH.py 5 -1.5 800 2
    A6-falsify_symmetric.py 4 25 0 2000 2     (append `fake` for the positive control)
