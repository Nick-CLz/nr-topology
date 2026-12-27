# R04-ode: Section 9.3 (`sec:evensol`) -- the equation in the variable C, Lemmas `lem:even`, `lem:exponent`, `lem:bobe`

Object: `paper/main.tex`, lines 964-1105 (file of 1497 lines). Also read: l.584-603 (`lem:ode`), l.869-882 (standing
assumptions, definitions of g_k, gamma_{k,l}, beta_k), l.1107-1116 and l.1330-1349 (where the three lemmas are used).
`code/check_proof.py` was opened only after my own opinion was formed (Section 3.5).

Labels: **PROVED** = re-derived by hand; **EXACT** = computer algebra (sympy) or exact rational arithmetic;
**NUMERICAL** = floating point, digits and ranges stated.

## Verdict

**Correct, with two minor (wording) fixes.** Every statement of Section 9.3 is true in the full range in which it is
claimed, and every step of the proofs is justified by what is written. No fatal issue, no gap, no misprint in any formula.
The nine steps of the proof of `lem:exponent` use only earlier steps (no circularity). All strict inequalities are strict
as claimed. In 178 294 point evaluations with two independent programs (150 digits, m = 2..60 and 61, 80, 100, 150)
no assertion of the three lemmas, and no auxiliary inequality of the proofs, is violated.

## 1. What is claimed, for which m and nu, and whether the proof covers it

m is the integer m = n-1 >= 2 fixed at l.876 ("In this section p=m=n-1 and n>=3"); Section 9.3 does not restate it.

| statement | claimed for | covered by the proof? |
|---|---|---|
| `eq:odeC` and the substitution C = 2cosh y (l.966-969) | nu complex | yes (identity of equations; `lem:ode`(i) is only quoted for the form of the equation) |
| `lem:even`(i): the two series, convergence, analyticity, g_e(.;m^2)=1 | \|C\|<2, nu complex | yes; valid for any m |
| `lem:even`(ii): g_k = positive multiple of g_e(.;k^2) or g_o(.;k^2) | integers 0<=k<=m | yes; the only place in the section where m must be an integer |
| `lem:even`(iii): g_e >= (1-C^2/4)^(m/2), g_o > 0 | real nu < m(m+1) | yes, for all such nu, including nu -> -infinity and m^2 <= nu < m(m+1) |
| `lem:even`(iv): Wronskian | \|C\|<2, all nu | yes |
| b_e, b_o, `eq:riccati`, `eq:bexp` | 0<C<2, real nu < m(m+1); expansions for fixed nu, z -> 0 | yes |
| `lem:exponent`(i)-(iv) | 0<C<2, real nu < m^2 (v = m^2-nu > 0) | yes, for every v > 0; the proof works verbatim for every real m >= 1 |
| `lem:bobe` | 0<C<2, real nu <= m^2 | yes, including nu = m^2 |

The special cases that were asked for:

* **m = 2.** The size of m enters only through: Step 3 (2m/rho > 0), Step 4 (c_0(4m-4)/3 >= 0, i.e. m >= 1),
  Step 7 (rho + (m-1)/3 > 0, i.e. m >= 1) and `lem:bobe` (2m-1 > 0 and 2v+2m-1 > 0). Nothing degenerates at m = 2. PROVED; NUMERICAL (m = 2 is in every grid).
* **nu negative and large.** No upper bound on v is used anywhere. Every leading coefficient at z = 0 is positive for all v > 0 (table in 2.4).
  The neighbourhood of 0 on which the comparison function is positive shrinks as v -> infinity, but (P) is applied for fixed nu. PROVED; NUMERICAL down to nu = -500 m^2.
* **(m-1)^2 < nu < m^2.** Nothing changes at nu = (m-1)^2. The only coefficient that changes sign there is the one of b_o in `eq:bexp`, ((m-1)^2-nu)/3,
  and `lem:bobe` uses it only in the combination 1-d = (2v+2m-1)z/3 + O(z^2), which is positive for all v >= 0. PROVED; NUMERICAL.
* **nu close to m^2.** As v -> 0+ the leading terms v z, v^2 z^2/3, v z/3, 2v z^2/45 tend to 0 but stay positive for each v > 0, which is all that (P) needs.
  (For f_1 the next term is 4v(m-1)(2m+1) z^3/45 > 0, EXACT; so nothing goes wrong even uniformly in v.) NUMERICAL down to v = m^2 * 1e-30.
* **m^2 <= nu < m(m+1) in `lem:even`(iii).** The factor m(m+1)/sin^2(phi) - nu >= m(m+1) - nu > 0 on all of (0,pi); the convexity argument does not care about the sign of m^2-nu. PROVED.
  The bound m(m+1) is sharp for the first inequality: g_e - (1-z)^(m/2) = (m^2+m-nu) z/2 + O(z^2) (EXACT), so it fails for small C as soon as nu > m(m+1)
  (NUMERICAL: m = 2, 30, 60, C = 0.001: holds at nu = m(m+1) - 0.01 and at nu = m(m+1), fails at nu = m(m+1) + 0.01).
  This range is needed later: l.1330 uses that b_e is analytic in nu in a neighbourhood of nu = m^2.

## 2. Line-by-line check

EXACT checks are in `code/referee/R04-ode_1_symbolic.py` (63 identities, all pass, 20 s). In that script b, eta = d_v b and d_v^2 b are independent symbols whose
dot-derivatives are defined by `eq:riccati` and its v-derivatives, so that every identity of the proof becomes a rational identity in (rho, b, eta, eta_2, v, m).

### 2.1 `eq:odeC`, l.965-970 (PROVED, EXACT)
With C = 2cosh y: g_yy = (C^2-4)g'' + C g', -2m coth(y) g_y = -2mC g'; so u'' - 2m coth(y)u' + (m^2-nu)u = 0 is `eq:odeC`. Correct.

### 2.2 `lem:even`, l.972-1001
* (i) PROVED, EXACT. Coefficient of C^j: j(j-1)q_j - 4(j+1)(j+2)q_{j+2} + (1-2m)j q_j + (m^2-nu)q_j, and j(j-1)+(1-2m)j+m^2 = (m-j)^2. The two series follow
  (q_{2s} = prod/(4^s (2s)!), q_{2s+1} = prod/(4^s (2s+1)!)). Quotient of consecutive terms z((m-par-2s)^2-nu)/((2s+1+par)(2s+2+par)) -> z uniformly for bounded nu; so the series
  of polynomials in (C,nu) converge locally uniformly on {\|C\|<2} x C, also after differentiation in C. For nu = m^2 the factor i = 0 vanishes. Also checked that the series satisfies
  `eq:odeC` without using the recurrence (NUMERICAL, C-derivatives by differences, residual <= 3e-71).
* (ii) PROVED, EXACT. For j = m-2l-k: (m-j)^2-k^2 = 4l(l+k); gamma_{k,l-1}/gamma_{k,l} = l(l+k)/((j+1)(j+2)); for l = 0 both sides vanish (q_{j+2} = 0 and (m-j)^2 = k^2); for the other j both
  q_j and q_{j+2} vanish. Factors g_k(0) = gamma_{k,(m-k)/2}, g_k'(0) = gamma_{k,(m-k-1)/2}. EXACT for m = 2..12 and all k: g_k = [w^k](C+w+1/w)^m, g_k solves `eq:odeC`, and g_k equals the
  stated multiple of the series. NUMERICAL: beta_k = C g_k'/g_k (exact rationals) against b_e(.;k^2) resp. b_o(.;k^2) from both engines, m in {2,3,4,5,8,13,29,30,60}, all k, 680 comparisons, largest difference 2.4e-150 (this is the sentence at l.1007).
* (iii) PROVED, EXACT (the equation Psi'' = (m(m+1)/sin^2 - nu) Psi). Precise argument for g_e: Psi(pi/2) = 1, Psi'(pi/2) = 0; let phi* be the supremum of the phi in [pi/2, pi) with Psi > 0 on [pi/2, phi).
  On [pi/2, phi*) Psi'' > 0, so Psi' >= 0 and Psi >= 1; if phi* < pi, continuity gives Psi(phi*) >= 1, contradicting Psi(phi*) = 0. Symmetry gives Psi >= 1 on (0,pi), which is g_e(2cos phi) >= sin^m(phi).
  For g_o: Psi_1(0) = 0, Psi_1'(0) = 2 g_o'(0) = 2, and in the same way Psi_1' >= 2, Psi_1(s) >= 2s > 0, i.e. g_o(2 sin s) >= 2s cos^m(s). The inequality for g_e is non-strict as claimed (equality exactly at C = 0).
* (iv) PROVED, EXACT. W' = g_e g_o'' - g_o g_e'' = (2m-1)C W/(C^2-4), W(0) = 1, and (1-C^2/4)^(m-1/2) solves this.

### 2.3 b_e, b_o, `eq:riccati`, `eq:bexp`, principle (P), l.1003-1021
* b_e, b_o are defined where g_e, g_o > 0, i.e. by (iii) for 0<C<2, nu < m(m+1): correct. b_e(C;m^2) = 0: correct.
* `eq:riccati`: g'' = g(b-dot + b^2 - b)/C^2 and (C^2-4)/C^2 = -rho give rho b-dot = v - rho b^2 - (2m-1-rho) b. PROVED, EXACT; NUMERICAL (residual <= 3e-71).
* `eq:bexp`: log g_e = vz/2 - v(v+2m-2)z^2/12 + ..., so b_e = 2z d_z log g_e = vz - v(v+2m-2)z^2/3 + O(z^3); g_o/C = 1 + ((m-1)^2-nu)z/6 + ..., so b_o = 1 + ((m-1)^2-nu)z/3 + O(z^2). PROVED, EXACT.
  (For the record, next coefficients: b_e has z^3-coefficient v(2v^2+6mv-5v+4m^2-12m+8)/15.) b_e/z = v * (analytic, value 1 at z = 0), which justifies the remark at l.1064 that eps is analytic near z = 0.
* (P), l.1021: correct. If f had a zero, the zero set is closed in (0,2) and avoids a neighbourhood of 0, so there is a smallest zero C_0; f > 0 on (0,C_0) gives f'(C_0) <= 0, hence f-dot(C_0) <= 0.
  **Nothing is needed at C -> 2**, and the paper uses nothing there. The hypothesis "positive near 0" is where the expansions at z = 0 enter.

### 2.4 `lem:exponent`, l.1023-1093: the nine steps (all PROVED and EXACT)

Each step applies (P), for fixed nu < m^2, to the function f below. "At a zero" is the value of rho * f-dot at a zero of f (rho > 0).

| step | f | f as z -> 0 (sign for ALL v > 0) | rho f-dot at a zero of f | why positive | earlier steps used |
|---|---|---|---|---|---|
| 1 | b | v z + O(z^2) > 0 | v | v > 0 | none |
| 2 | eta = d_v b | z + O(z^2) > 0 | 1 (from `eq:eta`) | - | none |
| 3 | 1 - varpi, varpi = b sqrt(rho/v) | 1 - sqrt(vz)(1+O(z)) -> 1 | 2m (from `eq:varpi`) | m > 0 | 1 (only to pass from varpi < 1 to rho b^2 < v) |
| 4 | f_1 = v/(rho+c_0) - b | v^2 z^2/3 + O(z^3) > 0 | v[rho v + c_0(4m-4)/3]/(rho+c_0)^2 | v, rho > 0, m >= 1 | none (1 for `eq:rb2`) |
| 5 | eps and 1 - eps, eps = b/(v eta) - 1 | eps = v z/3 + O(z^2): both > 0 | rho b, resp. 2(v - rho b^2)/b | Step 1, resp. Steps 3 and 1 | 1, 2 (definition), 3 |
| 6 | eps_0 - eps, eps_0 = 3v/(8m+4) | -> eps_0 > 0 | (1+eps_0)(v eps_0 - rho b^2)/b | `eq:rb2` (Step 4), Step 1 | 1, 4; `eq:eps` |
| 7 | f_2 = v - rho b^2 - m b | -> v > 0 | m b (2 rho b + m - 1 - rho) > m b (rho + (m-1)/3) | (i): b(rho+c_0) < v = rho b^2 + m b, b > 0 | 1, 4 |
| 8 | varpi - eps | sqrt(vz)(1+o(1)) > 0 | 2 sqrt(rho/v) f_2 | Step 7 | 7 (and 1, 2 for the definitions) |
| 9a | eps_v = d_v eps | z/3 + O(z^2) > 0 | (varpi^2 - eps^2)/b (from `eq:epsv`) | 0 < eps < varpi, b > 0 | 1, 5, 8 |
| 9b | f_3 = eps/v - eps_v | (2v/45) z^2 + O(z^3) > 0 | 2 eps^2/b (from `eq:f3`) | eps != 0, b > 0 | 1, 5 |

Details that were re-derived:

* `eq:eta` = d_v of `eq:riccati` at fixed C (rho does not depend on v). `eq:varpi`: rho varpi-dot = sqrt(rho/v)[rho b-dot - (rho+1) b] = sqrt(rho/v)[v - rho b^2 - 2m b], and both forms agree.
* Step 4: v/(rho+c_0) = vz/(1-(1-c_0)z); f_1 = v z^2 [(1-c_0) + (v+2m-2)/3] + O(z^3) = v^2 z^2/3 + O(z^3) because 3(1-c_0) + 2m - 2 = 0. At a zero the three displayed expressions at l.1052-1053 agree
  (the coefficient of rho is v + 2m + 1 - 3c_0 = v, and 2m - 1 - c_0 = (4m-4)/3). `eq:rb2`: b(rho+c_0) < v and b > 0 give rho b^2 < v b - c_0 b^2 <= v^2/(4c_0) = 3v^2/(8m+4).
* `eq:eps`: rho d/dlogC log(1+eps) = rho b-dot/b - rho eta-dot/eta = v/b + rho b - 1/eta = rho b - v eps/b. Expansion: b/(v eta) = [1-(v+2m-2)z/3]/[1-(2v+2m-2)z/3] + O(z^2) = 1 + vz/3 + O(z^2).
  sigma = v eta/b, eps = 1/sigma - 1, so 0 < eps < 1 is 1/2 < sigma < 1.
* Step 7: at a zero rho b-dot = -(m-1-rho) b and rho f_2-dot = 2 rho(rho+1) b^2 + (2 rho b + m)(m-1-rho) b = m b(2 rho b + m - 1 - rho); rho + 2c_0 - m - 1 = rho + (m-1)/3.
* Step 8: with eps = varpi and b = varpi sqrt(v/rho): rho b = varpi sqrt(rho v), v eps/b = sqrt(rho v), which gives the display at l.1076; and 2 sqrt(rho v)(1-varpi^2) - 2m varpi = 2 sqrt(rho/v)(v - rho b^2 - m b).
* `eq:epsv`: d_v of `eq:eps` with eta = b/(v(1+eps)): (1+eps)(rho eta - eps/b + v eps eta/b^2) = rho b/v - eps^2/b = (varpi^2 - eps^2)/b, and the coefficient of eps_v is -(v(1+2 eps)/b - rho b) = -N.
  `eq:f3`: rho f_3-dot + N f_3 = (1+eps)(rho b/v - eps/b) - (varpi^2-eps^2)/b + (eps/v) N = 2 eps^2/b.
* Step 9, leading term: f_3 = c_2 z^2 + O(z^3) because the z-coefficient of eps is linear in v; rho f_3-dot = 2(1-z) d_z f_3 = 4c_2 z + ..., N = 1/z + O(1), 2 eps^2/b = (2v/9) z + ..., so 5c_2 = 2v/9.
  Second derivation (EXACT, by direct expansion): eps = vz/3 - v(2v+8m-5) z^2/45 + ..., hence eps/v - d_v eps = (2v/45) z^2 + O(z^3). Same result.
* Conclusion l.1092: d_nu sigma = -d_v (1+eps)^(-1) = sigma^2 eps_v, and sigma^2 eps/v = sigma(1-sigma)/v. So Step 9 is (iv). (i) = Steps 1, 3, 4; (ii) = Steps 2, 5; (iii) = Step 6.

**No circularity.** Dependency graph: 1, 2, 4 use nothing; 3 <- 1; 5 <- 1, 2, 3; 6 <- 1, 4, 5; 7 <- 1, 4; 8 <- 1, 2, 7; 9 <- 1, 5, 8. Every step uses only steps with a smaller number.
The positivity b > 0 of Step 1 is used tacitly in Steps 3-9 (divisions by b, multiplication of inequalities by b); this is harmless.

**Regularity.** "All functions below are real analytic in (C,nu)" (l.1034) is justified in the order of the steps: varpi needs v > 0; eps needs b > 0 and eta > 0 (Steps 1, 2); N and the right-hand sides need b > 0.

**Strict / non-strict.** All assertions of `lem:exponent` are strict and are proved strict ((P) gives strict positivity). None of the strict bounds can be replaced by a uniform constant: see 3.3.

**At C -> 2 (not needed; my own computation, EXACT for the expansion and NUMERICAL).** For m >= 2: b -> v/(2m-1) (this is beta_k(2) of l.1152 for nu = k^2), eta -> 1/(2m-1), varpi -> 0, f_1 -> 4v(m-1)/((2m+1)(2m-1)) > 0,
f_2 -> v(m-1)/(2m-1) > 0, eps = rho v/((2m-1)(2m-3)) + o(rho) -> 0+, eps_v -> 0+, f_3 -> 0+, d -> 0+. So sigma -> 1 and the two sides of the upper bound in (iv) become equal in the limit C -> 2;
the inequalities remain strict on the open interval (NUMERICAL at C = 2 - 1e-4 and 2 - 1e-6).

**Two second derivations (my own), as a control.** (a) Step 2 without (P): with P = (4-C^2)^(1/2-m), w = (4-C^2)^(-m-1/2), `eq:odeC` is (P g')' = v w g, hence (P(g d_v g' - g' d_v g))' = w g^2 and
eta = C * int_0^C w g_e^2 dt / (P(C) g_e(C)^2) > 0 (EXACT for the identity; NUMERICAL by quadrature, relative difference 2e-40 at five points).
(b) sigma > 1/2 without `eq:eps`: omega = d_v varpi = sqrt(rho/v)(2 v eta - b)/(2v) satisfies rho omega-dot + (2 sqrt(rho v) varpi + 2m) omega = sqrt(rho/v)(1 - varpi^2)/2 > 0 (Step 3), and omega ~ sqrt(z/v)/2 near 0; so omega > 0 by (P), i.e. sigma > 1/2 (EXACT for the two identities).

### 2.5 `lem:bobe`, l.1095-1105 (PROVED, EXACT)
* d = C(g_o'/g_o - g_e'/g_e) = C W/(g_e g_o) = C(1-C^2/4)^(m-1/2)/(g_e g_o) > 0 by `lem:even`(iv),(iii); valid for nu < m(m+1), in particular nu <= m^2.
* Difference of the two Riccati equations: rho d-dot = -d[rho(b_o+b_e) + 2m-1-rho] = -d[rho(2b_e+d) + 2m-1-rho].
* d = 1 + ((m-1)^2-nu)z/3 - vz + O(z^2) = 1 - (2v+2m-1)z/3 + O(z^2); for v >= 0 the coefficient is >= (2m-1)/3 > 0.
* Where d = 1: rho d/dlogC (1-d) = 2 rho b_e + 2m - 1 > 0 since b_e >= 0. Comparison function 1-d, positive near 0, (P).
* **nu = m^2**: b_e = 0, d = b_o, v = 0; the expansion is 1 - (2m-1)z/3 + O(z^2) and the derivative at d = 1 is (2m-1)/rho > 0. Covered. (In the application `eq:tildebeta`, l.1114, m-k is odd, so nu = k^2 <= (m-1)^2 and the case nu = m^2 is not even needed.)

### 2.6 Use of the three lemmas later in the paper (hypotheses only)
l.1112-1114 uses `lem:exponent`(i) and `lem:bobe` at nu = k^2 <= m^2; l.1330-1349 uses `lem:even`, `lem:exponent`(i)-(iv) at nu = m^2 x^2 in [0, m^2). In each place exactly what is stated in Section 9.3 is used.

## 3. Numerical tests (NUMERICAL)

### 3.1 Programs (own code)
`code/referee/R04-ode_lib.py` evaluates everything in two independent ways, working precision 150 digits:

* **Engine A**: the series of `lem:even`(i) in fixed-point integer arithmetic (900 fractional bits, summed until a bound for the tail is below 2^-240), with the dependence on nu carried as a truncated Taylor polynomial, so that d_nu and d_nu^2 are exact derivatives of the truncated series (no numerical differentiation).
* **Engine B**: mpmath `hyp2f1` with g_e = 2F1((k-m)/2, (-k-m)/2; 1/2; z), g_o = C 2F1((k-m+1)/2, (-k-m+1)/2; 3/2; z), k = sqrt(nu) (imaginary for nu < 0), and central differences in nu with step 1e-30.

`code/referee/R04-ode_2_crosscheck.py` (9 s, all pass): (a) A against B at 118 random and extreme points: relative difference <= 1.5e-54 in every quantity of the three lemmas (3.8e-45 for the auxiliary difference f_3, which has heavy cancellation);
(b) both against exact rational beta_k (680 comparisons, 2.4e-150); (c) b_e -> v/(2m-1) at C = 2 - 1e-10; (d) d = b_o - b_e by direct subtraction at 700 digits where d is as small as 3.7e-300; (e) residuals of `eq:odeC` and `eq:riccati` <= 3e-71.

### 3.2 Grids (all: 0 violations)
* **Main grid**, `R04-ode_3_grid.py`: every m = 2,...,60; 27 values of C: 0.001, 0.003, 0.01, 0.03, 0.1, 0.2, ..., 1.9, 1.95, 1.98, 1.99, 1.999; 28 values of nu from -5m^2 to m^2(1-1e-8)
  (-5, -3, -2, -1, -1/2 times m^2, -m, -1, -0.01, 0, 0.01, 1, m, m^2/4, m^2/2, 3m^2/4, (m-2)^2+1/2, (m-1)^2-1/2, (m-1)^2, (m-1)^2+0.01, three points between (m-1)^2 and m^2, m^2-1, m^2-0.1, m^2(1-1e-2), (1-1e-4), (1-1e-6), (1-1e-8))
  for `lem:exponent`; in addition nu = m^2 for `lem:bobe`, and nu = m^2, m^2+m/4, m^2+m/2, m^2+0.9m, m(m+1)(1-1e-8) for `lem:even`(iii). Engine B: 52 353 points. Engine A: all m with C <= 1.99, and C = 1.999 for m = 2, 29, 30, 59, 60: 50 573 points; extremes identical to those of B.
* **Squares**, nu = k^2, 0 <= k <= m (the values that enter `eq:tildebeta`), m = 2..60, C in {0.001, 0.1, 0.5, 1, 1.5, 1.9, 1.99, 1.999}: 15 104 points (engine B).
* **Dense scan in C**, `R04-ode_5_dense.py`: m in {2,3,4,5,6,7,8,10,13,20,29,30,45,60}; 144 values of C (101 log-spaced from 0.001 to 1.999, 0.05, 0.10, ..., 1.95, and 1.99, 1.995, 1.9995, 1.9999); the 28 values of nu (engine B); beyond the requested range also nu = -50m^2, -500m^2 (engine A, C <= 1.99): 59 216 points.
* m = 61, 80, 100, 150 on the 8 values of C: 1 048 points (engine B).
* `R04-ode_6_endpoints.py`: C = 1e-5 (every comparison function divided by its claimed leading term: all quotients within 1.4e-3 of 1 for m in {2,3,10,60} and nu from -5m^2 to m^2(1-1e-8));
  C = 2 - 1e-4, 2 - 1e-6; v = m^2 * 1e-20 and m^2 * 1e-30 for m in {2,3,4,10,30,60} and all 27 values of C (324 points, 0 violations).

Tested at every point with v > 0: (i) b > 0, b < v/(rho+c_0), rho b^2 < v; (ii) d_nu b < 0, 1/2 < sigma < 1; (iii); (iv) both bounds; and the auxiliary claims `eq:rb2`, f_1 > 0, f_2 > 0, eps < varpi, f_3 > 0.
At every point with nu <= m^2: 0 < d < 1. At every point with nu < m(m+1): g_e >= (1-C^2/4)^(m/2), g_o > 0, g_o(2 sin s) >= 2s cos^m s, and the Wronskian identity.

### 3.3 Extreme values of the ratio of the two sides
Range: m = 2..60, C in [0.001, 1.9999], nu in [-5m^2, m^2(1-1e-8)] (for `lem:even`(iii): nu up to m(m+1)(1-1e-8); for `lem:bobe`: nu up to m^2). "far" = value at nu = -500 m^2.

| inequality | ratio R (claim) | extreme found | at (m, nu, C) | behaviour |
|---|---|---|---|---|
| `lem:even`(iii), g_e | g_e/(1-C^2/4)^(m/2) >= 1 | min 1 + 3.9e-14 | 2, 6(1-1e-8), 0.001 | -> 1 as C -> 0: R - 1 = (m^2+m-nu)z/2 + O(z^2) |
| `lem:even`(iii), g_o | g_o/C > 0 | min 0.0336 | 60, 3660(1-1e-8), 1.999 | |
| proof of (iii) | g_o/(2s cos^m s) >= 1, C = 2 sin s | min 1 + 2.1e-14 | 2, 6(1-1e-8), 0.001 | -> 1 as C -> 0 |
| `lem:even`(iv) | relative error of the identity | <= 2.9e-150 (B), 6.8e-72 (A) | | |
| (i) b > 0 | b/(v z) > 0 | min 0.00809 | 60, -5m^2, 1.85 | max 1 - 1.7e-7 (C -> 0) |
| (i) b < v/(rho+c_0) | b(rho+c_0)/v < 1 | max 1 - 3.1e-14; min 0.0810 | 2, 4(1-1e-8), 0.001 | sup = 1, only as C -> 0: 1 - R = vz/3 + 4(m-1)(2m+1)z^2/45 + ... |
| (i) rho b^2 < v | rho b^2/v < 1 | max 0.97999 | 60, -5m^2, 0.05 | -> 1 as nu -> -infinity (far: 0.99961) |
| (ii) d_nu b < 0 | -d_nu b/z > 0 | min 0.00621 | 60, -5m^2, 1.55 | max 1 - 1.7e-7 (C -> 0) |
| (ii) sigma > 1/2 | sigma | min 0.50593 | 60, -5m^2, 0.0654 | -> 1/2 as nu -> -infinity (far: 0.50011) |
| (ii) sigma < 1 | sigma | max 1 - 3.3e-15 | 2, 4(1-1e-8), 0.001 | -> 1 as C -> 0, as C -> 2 and as nu -> m^2 |
| (iii) | (1/sigma - 1)(8m+4)/(3(m^2-nu)) < 1 | max 0.66098 | 2, 4(1-1e-8), 1.475 | sup over nu is the limit nu -> m^2 (eps/v decreases in v by (iv)); margin >= 34% |
| (iv) lower | (m^2-nu) d_nu sigma/(sigma(1-sigma)) > 0 | min 0.01274 | 60, -5m^2, 0.082 | -> 0 as nu -> -infinity (far: 0.00024) |
| (iv) upper | the same ratio < 1 | max 1 - 1.3e-15 | 2, 4(1-1e-8), 0.001 | sup = 1: 1 - R = (2/15) v z (1+o(1)) as vz -> 0 (1 - R = 1.3e-37 at v = 4e-30, C = 0.001); also -> 1 as C -> 2 |
| `lem:bobe`, d > 0 | d = b_o - b_e | min 9.9e-360 | 60, -5m^2, 1.9999 | -> 0 as C -> 2, like (1-C^2/4)^(m-1/2) |
| `lem:bobe`, d < 1 | d | max 1 - 2.5e-7 | 2, m^2, 0.001 | -> 1 as C -> 0: 1 - d = (2v+2m-1)z/3 + ... |
| `eq:rb2` | rho b^2 (8m+4)/(3v^2) < 1 | max 0.89668 | 2, 4(1-1e-8), 1.15 | sup over nu is the limit nu -> m^2 |
| Step 7 | (rho b^2 + m b)/v < 1 | max 0.99037 | 60, -5m^2, 0.056 | far: 0.99981 |
| Step 8 | eps/varpi < 1 | max 0.98859 | 60, -5m^2, 0.0705 | far: 0.99978 |

By m (dense scan; nu-range as above):

| m | min sigma | max ratio of (iii) | max ratio of `eq:rb2` | max rho b^2/v | min ratio of (iv) |
|---|---|---|---|---|---|
| 2 | 0.5980 | 0.6610 | 0.8967 | 0.7183 | 0.2056 |
| 3 | 0.5716 | 0.6422 | 0.8603 | 0.7854 | 0.1515 |
| 4 | 0.5571 | 0.6322 | 0.8413 | 0.8252 | 0.1215 |
| 5 | 0.5477 | 0.6256 | 0.8278 | 0.8513 | 0.1016 |
| 10 | 0.5271 | 0.6131 | 0.8043 | 0.9125 | 0.0582 |
| 20 | 0.5152 | 0.6058 | 0.7931 | 0.9497 | 0.0327 |
| 30 | 0.5108 | 0.6039 | 0.7874 | 0.9641 | 0.0231 |
| 45 | 0.5076 | 0.6022 | 0.7860 | 0.9744 | 0.0164 |
| 60 | 0.5059 | 0.6014 | 0.7848 | 0.9800 | 0.0127 |

Reading: (iii) and `eq:rb2` have a margin bounded away from 1 for all m; the bounds sigma > 1/2, rho b^2 < v, eps < varpi, f_2 > 0 and the lower bound of (iv) are approached as nu -> -infinity;
b < v/(rho+c_0), sigma < 1, the upper bound of (iv) and d < 1 are approached as C -> 0, and d > 0, sigma < 1, (iv) as C -> 2. In every case the approach agrees with the exact leading terms, so the small margins are not numerical artefacts.

### 3.5 The paper's own programs
After the above: `python3 code/check_proof.py shiftode` (98 s) and `shiftexact` (13 s) run and pass. What Remark `rem:computer` (l.1451-1452) says about Section 9.3 is accurate (identities and leading terms by computer algebra; the inequalities with 60 or more digits for m in {1,2,3,4,6,9,13,20,29,30,45,70}, i.e. n <= 71).
The value "max eps/eps0 = 0.697728" printed by that program is attained at m = 1, which is outside Section 9 (n >= 3); my engine B reproduces it (0.69772849 at z = 0.7, nu = 0.999999). For m >= 2 the maximum is 0.661.

## 4. Issues

No fatal issue, no gap, no typo. Two minor points of wording:

1. **minor (wording), `lem:exponent` proof, l.1034**: "We recall that $\dot\rho=-2(\rho+1)$." The relation has not been stated before (it occurs for the first time here; rho is defined at l.1009). It is correct (C d/dC (4/C^2 - 1) = -8/C^2).
   Fix: "Note that $\dot\rho=-2(\rho+1)$."
2. **minor (routine justification), `lem:exponent` proof, Step 3, l.1048**: "So $\varpi<1$ by \textup{(P)}, that is, $\rho\,b^2<v$." The inequality rho b^2 < v is |varpi| < 1; the lower bound varpi > 0 is Step 1 (b > 0), which is not mentioned.
   Fix: "So $\varpi<1$ by \textup{(P)}; as $\varpi>0$ by Step~1, this is $\rho\,b^2<v$."

Remarks that need no change: (a) the range of m in Section 9.3 is inherited from l.876 (in Subsection 9.1); (b) the proof of `lem:exponent` and `lem:bobe` never uses that m is an integer, nor m >= 2 (m >= 1 real suffices).

## 5. What I could not verify

* The numerical tests are evaluations at points (150 digits, two programs), not interval arithmetic; between grid points the statements rest on the hand proof, which I re-derived completely.
* Engine A at C = 1.999 was run only for m in {2, 29, 30, 59, 60} (for the other m: C <= 1.99 with A, C <= 1.999 with B). The range nu < -5m^2 was tested only at nu = -50m^2 and -500m^2, for 14 values of m and C <= 1.99.
* `lem:ode`(i) itself (Section 7) was not re-proved here; l.969 only uses the form of its equation, which I checked.
* The later uses of the three lemmas (Sections 9.4, 9.5) were checked only as to their hypotheses, not the arguments there.
* Whether the differential inequalities of `lem:exponent` are new (l.1459 attributes them to the paper's own work) was not checked against the literature; no literature was available to me.

## 6. Scripts (all in `code/referee/`, paths relative to the repository)

* `R04-ode_lib.py` -- the two engines and the derived quantities.
* `R04-ode_1_symbolic.py` -- EXACT, 63 checks (20 s).
* `R04-ode_2_crosscheck.py` -- validation of the engines (9 s).
* `R04-ode_3_grid.py ENGINE MMIN MMAX [CSET]` -- grid test; `R04-ode_4_merge.py FILES` -- merges the outputs into the table of extremes.
* `R04-ode_5_dense.py M [M]` -- dense scan in C.
* `R04-ode_6_endpoints.py` -- C -> 0, C -> 2, nu -> m^2, sharpness of nu < m(m+1), integral formula for eta (3 s).
