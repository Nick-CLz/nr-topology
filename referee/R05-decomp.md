# R05-decomp — Section 9.4 (`sec:decomp`) of `paper/main.tex`

Object: lines 1107–1196 (interpolated exponents, `eq:tildebeta`, `eq:LamL`, `eq:Mdef`, `eq:slack`,
Lemma `lem:decomp`, Lemma `lem:slack`, statement of Proposition `prop:products`, `eq:Mexp`, proof of
Theorem `thm:kernelneg` for n >= 30).

## Verdict

**correct_with_minor_fixes.** Every statement of the section is true and every proof step is valid as
written. I found no fatal issue and no gap. Two minor points (one incomplete reference, one sentence that
suggests a discontinuity which does not exist) are listed below; neither affects any argument.

The results of the section are conditional on results proved elsewhere and not refereed here: Lemmas
`lem:even`, `lem:exponent`(i), `lem:bobe`, `lem:KC` and the first statement of Proposition `prop:products`.
Given these, the proof of Theorem `thm:kernelneg` for n >= 30 is complete, with strict inequality for
every theta.

Legend: PROVED = re-derived by hand; EXACT = exact rational arithmetic or computer algebra;
NUMERICAL = floating point, digits and ranges stated.

## 1. Interpolated exponents and `eq:tildebeta` (lines 1108–1116)

PROVED. With the identification stated at line 1007 (beta_k = b_e(.;k^2) on (0,2) if m-k is even,
= b_o(.;k^2) if m-k is odd):

* m-k even: tilde beta_k = beta_k on (0,2) by that identification, on [2,oo) by definition.
* m-k odd (then k <= m-1, nu = k^2 < m^2): beta_k - tilde beta_k = b_o - b_e in (0,1) on (0,2) by
  Lemma `lem:bobe`. I re-derived the two ingredients of that lemma that enter here: the Riccati equation
  `eq:riccati` (from g' = bg/C, g'' = g(b. + b^2 - b)/C^2 and (C^2-4)/C^2 = -rho), the difference equation
  rho d. = -d[rho(2b_e+d)+2m-1-rho], and d = C W/(g_e g_o) with W = (1-C^2/4)^(m-1/2).
* 0 <= tilde beta_k <= beta_k <= m-k on (0,oo): b_e > 0 for nu < m^2 (Lemma `lem:exponent`(i)), b_e(.;m^2) = 0,
  the first two claims, and 0 <= beta_k <= m-k from line 881.
* k = m: tilde beta_m = b_e(.;m^2) = 0 = beta_m (g_e(.;m^2) = 1, g_m = 1). Note that Lemma `lem:exponent`(i)
  does not cover nu = m^2; the fact needed is "b_e(C;m^2) = 0" of line 1007 (see minor issue 1).
* k = 0: no special role in `eq:tildebeta`. For m even, tilde beta_0 = beta_0; for m odd, beta_0 = b_o(.;0)
  and 0 < beta_0 - tilde beta_0 < 1 on (0,2).

**There is no jump at C = 2.** PROVED in two ways. (a) For m-k odd, Lemma `lem:even`(iii),(iv) give
0 < beta_k - tilde beta_k = C(1-C^2/4)^(m-1/2)/(g_e g_o) <= C(1-C^2/4)^((m-1)/2)/g_o -> 0 as C -> 2-, because
g_o(.;k^2) is a positive multiple of the polynomial g_k and m >= 2. (b) g_e(C;nu) = 2F1(-(m-kappa)/2,
-(m+kappa)/2; 1/2; C^2/4), kappa = sqrt(nu); by Gauss's summation theorem (c-a-b = m+1/2, and m-1/2 for the
derivative) b_e(2-;nu) = (m^2-nu)/(2m-1) for 0 <= nu <= m^2, which for nu = k^2 is beta_k(2) of Lemma
`lem:KC`. So tilde beta_k is continuous on (0,oo); by (a) its difference to the rational function beta_k is
O((2-C)^((m-1)/2)) as C -> 2-. The sentence of line 1116 ("continuous on (0,2) and on [2,oo)") is true and
is all that is used; it only says less than is true (minor issue 2). The only place where beta_k and
tilde beta_k differ by an amount of order 1 is C -> 0 (beta_k -> 1, tilde beta_k -> 0 for m-k odd).

NUMERICAL (`R05-decomp_tildebeta.py`, 60 digits, own code): n = 3..60, all k = 0..m, 18 values of C from
1e-4 to 1.999999, 32886 triples (n,k,C).
* g_e from the series of Lemma `lem:even`(i) against the 2F1 form: 656 cases, relative difference <= 2.2e-47;
  b_e against an independent integration of `eq:riccati` (scipy Radau): <= 8e-13.
* g_k is the coefficient of w^k in (C+w+1/w)^m: EXACT for m = 2..9 (52 polynomials).
* m-k even: |beta_k - tilde beta_k| below the tolerance 1e-45 in all cases (about 1e-60 in the rows printed).
* m-k odd: d = beta_k - tilde beta_k agrees with C(1-C^2/4)^(m-1/2)/(g_e g_o) to better than 1e-45 in all cases
  (about 1e-59 in the rows printed), and 0 < d < 1 in all cases in which d > 1e-45 (largest value 0.99999999
  at C = 1e-4). For large m, d is astronomically small away from C = 0 (e.g. 3.4e-382 for m = 59, k = 20,
  C = 1.999999; confirmed positive with 700 digits).
* tilde beta_k(2-10^-j) - beta_k(2) for j = 1,2,4,8,16,30 tends to 0 linearly (e.g. m = 29, k = 10:
  -0.293, -0.0285, -2.8e-4, -2.8e-8, -2.8e-16, -2.8e-30); b_e(2-1e-30;nu) = (m^2-nu)/(2m-1) to 20 digits
  also for non-square nu.

## 2. `eq:LamL` (lines 1118–1125), three positions of C_1 > C_2

PROVED by integrating `eq:tildebeta` against dC/C:
* C_1 <= 2 (both below): Lambda_k = log(g_e(C_1;k^2)/g_e(C_2;k^2)); L_k - Lambda_k = int d dC/C, which is 0 for
  m-k even and lies in (0,tau) for m-k odd.
* C_2 >= 2 (both above): tilde beta_k = beta_k on the whole interval, Lambda_k = L_k for all k.
* C_2 < 2 < C_1: Lambda_k = int_{C_2}^2 b_e dC/C + int_2^{C_1} beta_k dC/C; L_k - Lambda_k in (0,tau_1),
  tau_1 = log(2/C_2), for m-k odd. The value of tilde beta_k at the single point C = 2 is irrelevant.
* Lambda_m = L_m = 0; 0 <= Lambda_k <= L_k <= (m-k) tau. The remark of line 1131 (m odd, C_2 < 2: Lambda_0 < L_0,
  and L_0 does not occur in V) is correct.

NUMERICAL (`R05-decomp_kernel.py`, 50 digits): all claims of `eq:LamL` for n = 3..60 and 400 pairs per n
(see section 7). The strict inequalities 0 < L_k - Lambda_k < tau_1 were confirmed wherever 50 digits resolve
the difference, and with 460 digits for n = 31, 60 and four pairs close to 2 (180 cases, smallest
difference 3.0e-393 > 0). The closed form of Lambda_k agrees with a direct quadrature of tilde beta_k(e^s)
across s = log 2 to 4e-30 (`R05-decomp_Mexp.py`, 30 digits).

## 3. Lemma `lem:decomp` (lines 1133–1143)

PROVED, term by term. F_n + M = sum_{|k|<=m} c_|k| cosh(Lambda_|k|) e^{ik theta}
= cosh Lambda_0 + 2 sum_{k=1}^m c_k cosh(Lambda_k) cos k theta (c_0 = 1). Hence
V - F_n - M = [cosh(m tau) - cosh Lambda_0] + 2 sum_{k=1}^m c_k (cosh L_k - cosh Lambda_k) cos k theta.
The terms with m-k even, including k = m, vanish by `eq:LamL`. The k = 0 term is cosh(m tau) - cosh Lambda_0
for either parity of m and is put into S as it stands; L_0 never appears, so for odd m the fact that
Lambda_0 < L_0 costs nothing (it makes S larger). Subtracting S leaves
2 sum' c_k (cosh L_k - cosh Lambda_k)(1 + cos k theta): each cosine is bounded below by -1, with the positive
coefficient c_k (cosh L_k - cosh Lambda_k) >= 0 (L_k >= Lambda_k >= 0). Sign and parity conventions are right;
sum' runs over 0 < k < m, m-k odd. Remark: for odd n all k in sum' are odd, so the lemma is an equality at
theta = pi.

NUMERICAL: V, F_n (closed form), M, S computed independently from the definitions; the identity holds with
relative error <= 4.2e-50 at 7 values of theta, and min_theta (V-F_n-M-S)/V(0) >= -1e-15 (double precision
FFT, 4096 points), for all 23200 (n, pair), n = 3..60.

## 4. Lemma `lem:slack` (lines 1145–1178)

PROVED, link by link.
* tau_1 = 0: C_2 >= 2, S = cosh(m tau) - cosh L_0 > 0 since 0 <= L_0 < m tau (beta_0 < m for m >= 2).
* tau_1 > 0: betabar_k = beta_k(2) = (m^2-k^2)/(2m-1) (re-derived: g_k(2) = binom(2m,m+k),
  g_k'(2) = m binom(2m-2,m-1+k); EXACT in integers for m = 2..200, all k);
  h = (m - betabar_0) tau_1 = m(m-1)/(2m-1) tau_1; L_k <= B_k <= B (monotonicity of beta_k,
  beta_k <= m-k); B > 0 and B_k > 0 for k < m; B + h = m tau; Lambda_0 <= L_0 <= B for both parities of m.
* cosh L_k - cosh Lambda_k <= (L_k-Lambda_k) sinh L_k <= tau_1 sinh B_k <= tau_1 (B_k/B) sinh B: mean value
  theorem, 0 <= L_k - Lambda_k <= tau_1, monotonicity of sinh and of sinh(s)/s.
* cosh(m tau) - cosh Lambda_0 >= cosh(B+h) - cosh B >= (sinh B/B) h (B + h/2).
* h(B+h/2) - 2 tau_1 sum' c_k B_k = tau_1 [tau_1((m^2-betabar_0^2)/2 - 2 Sigma_1) + tau_2 (m(m-betabar_0) - 2 Sigma_2)]
  (EXACT, symbolic).
* betabar_k <= m-k iff k <= m-1, so Sigma_1 <= Sigma_2 (equality exactly for m = 2, 3).
* c_k = (j+1)/n with j = m-k; Hermite–Hadamard for f(t) = t(t+1): (1/2) int_{j-1}^{j+1} f = f(j) + 1/3; the
  intervals [j-1,j+1], j odd <= m-1, do not overlap and lie in [0,m] (they cover [0,m] for even m and
  [0,m-1] for odd m; f >= 0), so Sigma_2 <= m^2(2m+3)/(12n).

EXACT (`R05-decomp_sums.py`; Fractions for every m = 2..2000, and sympy for symbolic m):

| quantity | value | holds for |
|---|---|---|
| Sigma_2, m even | m(m+2)(2m-1)/(12n) | all m |
| Sigma_2, m odd | (m-1)(2m-3)/12 | all m |
| m^2(2m+3)/(12n) - Sigma_2 | m/(6n) (m even), (6m^2+2m-3)/(12n) (m odd) | > 0, all m |
| Sigma_1, m even | m(m+2)(5m^2-2m+2)/(24n(2m-1)) | all m |
| Sigma_1, m odd | (m-1)(5m^2-4m-3)/(24(2m-1)) | all m |
| (m^2-betabar_0^2)/2 | m^2(3m-1)(m-1)/(2(2m-1)^2) | identity |
| m^2(m-1)/(2m-1) - m^2(2m+3)/(6n) | m^2(2m^2-4m-3)/(6n(2m-1)) | identity; > 0 iff m >= 3 |
| m^2(3m-1)(m-1)/(2(2m-1)^2) - m^2(2m+3)/(6n) | m^3(m^2-7m+1)/(6n(2m-1)^2) | identity; > 0 iff m >= 7 |

So "both are positive for m >= 7" (line 1177) is exactly right for the bounds used (the right-hand side of
the display of line 1175 is -0.2125 at m = 6 and +0.0423 at m = 7), and the lemma is proved for n >= 8 as
stated, in all three positions of C_1, C_2 (tau_2 = 0 if C_1 <= 2; tau_1 = 0 if C_2 >= 2).
Side remark, not needed: with the exact sums the two brackets are
m(8m^4-17m^3-6m^2-4m+4)/(12n(2m-1)^2), m(m-2)(2m^2+1)/(6n(2m-1)) (m even) and
(m-1)(8m^3+7m^2+2m-3)/(12(2m-1)^2), (m-1)(2m^2+8m-3)/(6(2m-1)) (m odd); they are both positive exactly for
m >= 3, so the same proof would give n >= 4. For n = 3 they are -2/9 and 0.

NUMERICAL: every link above tested for all pairs with tau_1 > 0 (no failure); S > 0 in all 23200 cases
n = 3..60, including n = 3..7, for which the lemma claims nothing; S/LB >= 1.53 (n = 4) and >= 1.89 for n >= 8,
where LB is the lower bound of the proof evaluated with the exact sums. For C_2 >= 2 and C -> oo the ratio
S/(cosh(m tau)-1) tends to 0 (L_0 -> m tau), but S stays positive.

## 5. `eq:Mexp` and the second statement of Proposition `prop:products` (lines 1180–1192)

PROVED.
* Expansion: cosh x - 1 = sum_{i>=1} x^{2i}/(2i)!; no term of degree 0 or 1, hence only J = 2i >= 2 occurs
  (odd J is not needed). Coefficients 1/(2i)! > 0.
* Product of integrals: Lambda_k = int_{log C_2}^{log C_1} tilde beta_k(e^s) ds (substitution C = e^s, dC/C = ds),
  and Lambda_k^J = int over the cube of prod_j tilde beta_k(e^{s_j}) by Fubini; the integrand is bounded and
  continuous. The same k in all factors, as in the definition of M_J. Measure: Lebesgue measure ds on
  [log C_2, log C_1]^{2i}.
* Exchange: for fixed i the sum over |k| <= m is finite, so it commutes with the integral; the only infinite
  sum is over i and stands outside the integral. It converges absolutely:
  |i-th term| <= (2m+1)(m tau)^{2i}/(2i)!. No limit theorem is needed.
* Range of zeta_j = e^{s_j}: [C_2, C_1]. Values zeta_j >= 2 occur as soon as C_1 >= 2 (on a set of positive
  measure if C_1 > 2), together with values < 2 if C_2 < 2. The proposition is stated for all
  zeta in (0,oo)^J and its proof treats the three kinds of indices (I_<, I_=, I_>): for zeta_j = 2 the factor is
  m^2(1-x^2)/(2m-1), for zeta_j > 2 it is (m^2-k^2) times a Fourier coefficient of the positive kernel of
  Lemma `lem:KC`, and I checked the coefficient identity of Step 1 (line 1322) by hand. So the mixed cube is
  covered.
* Hence M >= 0 for n >= 30 as a convergent sum of integrals of nonnegative functions.

NUMERICAL (`R05-decomp_Mexp.py`): six triples (n, C_1, C_2) in all three positions; cube integrals for
J = 2, 3 by a tensor Gauss rule, with M_J evaluated from its definition at each node, against
sum_k c_k Lambda_k^J e^{ik theta}: relative error <= 3.2e-15; partial sums of `eq:Mexp` against `eq:Mdef`:
relative error <= 7e-31 (30 digits), with the bound above on every term.

## 6. Proof of Theorem `thm:kernelneg` for n >= 30 (lines 1194–1196)

PROVED (given Proposition `prop:products`): V >= F_n + M + S by Lemma `lem:decomp` (all n >= 3); F_n >= 0;
M >= 0 for n >= 30; S > 0 for n >= 8. Hence V >= S > 0 for every theta and all C_1 > C_2 > 0; the strict
inequality comes from S alone and does not depend on theta. The case C_2 >= 2 is included (then M >= 0 by
the case I_< empty of the proposition, i.e. Theorem `thm:cosine`).

## 7. Numerical experiments with my own code (n = 3..60)

`R05-decomp_kernel.py` (50 digits; L_k from the polynomials g_k, Lambda_k from g_e): for each n = 3..60,
400 pairs: 300 from a grid of 25 values of C (136 with C_1 <= 2, 128 with C_2 < 2 < C_1, 36 with C_2 >= 2),
24 + 60 random pairs (C_2 in [0.002, 2], tau in [1e-3, 5] resp. C_1 up to 50), and 16 extreme pairs
(C from 1e-8 to 1e6, tau from 5e-10 to 27.6). Result: no failure of `eq:LamL`, of Lemma `lem:decomp`, of any link
of Lemma `lem:slack`, of S > 0, of M >= 0 or of V > 0. For the pairs with tiny tau the minimum of V over theta
(about 1e-18 V(0)) was decided with 50 digits.

`R05-decomp_Mscan.py` (potentials with 40 digits, minima over theta in double precision on 4096 points;
all coefficients are nonnegative and normalised, rounding about 1e-13): for each n = 3..60, 1431 pairs for
M, 1485 pairs (zeta_1, zeta_2) for M_2 (including zeta's on both sides of 2), 560 triples for M_3 and
2380 quadruples for M_4. **No negative value for any n, in particular none for 3 <= n <= 29**, where the
paper claims nothing. Smallest value of min_theta M(theta)/M(0) over the pairs:

| n | 3 | 8 | 13 | 20 | 29 | 30 | 45 | 60 |
|---|---|---|---|---|---|---|---|---|
| min M/M(0) | 8.7e-2 | 1.04e-2 | 3.8e-3 | 1.56e-3 | 7.4e-4 | 6.9e-4 | 3.0e-4 | 1.70e-4 |

It behaves like 0.6/n^2 to 0.8/n^2 with no visible change at n = 30, is attained for C_1 close to C_2 (the
J = 2 term on the diagonal) at C between 0.1 and 1.5, and at theta = pi or near it. This agrees with the paper's
Remark `rem:threshold` that the number 30 comes from Lemma `lem:elementary` alone.

## Issues

1. **minor** — line 1112, "By Lemma~\ref{lem:exponent}(i) and Lemma~\ref{lem:bobe}," (introducing `eq:tildebeta`).
   The reference is incomplete: (a) "tilde beta_k = beta_k if m-k is even" and the application of Lemma
   `lem:bobe` to beta_k - tilde beta_k both need the identification of beta_k with b_e(.;k^2) resp. b_o(.;k^2)
   (Lemma `lem:even`(ii), stated at line 1007); (b) for k = m Lemma `lem:exponent`(i) does not apply (it
   assumes nu < m^2), one uses b_e(.;m^2) = 0 (line 1007); (c) "beta_k <= m-k" is from line 881. All three
   facts are in the paper, so nothing is wrong; only the pointers are missing.
   Suggested text: `By Lemma~\ref{lem:even}(ii) (in the form stated after the definition of $b_{\mathrm e}$ and $b_{\mathrm o}$), Lemma~\ref{lem:exponent}(i), Lemma~\ref{lem:bobe}, $b_{\mathrm e}(\cdot\,;m^2)=0$ and $0\le\beta_k\le m-k$,`

2. **minor** — line 1116, "The functions $\tilde\beta_k$ are bounded, and continuous on $(0,2)$ and on $[2,\infty)$."
   True, but the wording suggests that tilde beta_k may jump at C = 2. It does not (section 1 above): tilde beta_k is
   continuous on (0,oo). Nothing in the proofs depends on this. Optional replacement:
   `The functions $\tilde\beta_k$ are bounded and continuous on $(0,\infty)$: this is clear on $(0,2)$ and on $[2,\infty)$, and if $m-k$ is odd, then by Lemma~\ref{lem:even}(iii) and (iv) $0<\beta_k-\tilde\beta_k=C\,(1-C^2/4)^{m-1/2}/(g_{\mathrm e}\,g_{\mathrm o})\le C\,(1-C^2/4)^{(m-1)/2}/g_{\mathrm o}$ on $(0,2)$, which tends to $0$ as $C\to2$, because $g_{\mathrm o}(\cdot\,;k^2)$ is a positive multiple of the polynomial $g_k$.`

No typo found in lines 1107–1196.

## Not verified

* The proofs of Lemmas `lem:even`, `lem:exponent`, `lem:bobe`, `lem:KC` and of the first statement of
  Proposition `prop:products` (Section `sec:products`), on which this section rests. I only re-derived the
  pieces quoted in section 1 and tested consequences numerically (`eq:tildebeta`; M_J >= 0 for J = 2, 3, 4 on grids).
* M >= 0 for n >= 30 is therefore established here only conditionally; numerically it was tested for n <= 60.
* The minima over theta are numerical (4096 grid points plus Newton refinement), not certified enclosures.
* Where beta_k - tilde beta_k is below 1e-45, its sign was checked only through the exact Wronskian formula and
  in one case with 700 digits; L_k - Lambda_k > 0 in such cases only for the 180 cases run with 460 digits.
* `code/check_proof.py` was read after the above was finished (its block for Lemma `lem:slack` and its
  function `shiftkernel` test the same statements; I did not run it).

## Scripts (all in `code/referee/`, each run under one minute)

* `R05-decomp_lib.py` — common functions (g_k, beta_k, g_e by series and by 2F1, potentials).
* `R05-decomp_sums.py` — exact sums and brackets of Lemma `lem:slack`, m = 2..2000, beta_k(2) for m <= 200, and
  symbolic identities (12 s).
* `R05-decomp_tildebeta.py [NMIN NMAX]` — `eq:tildebeta`, behaviour at C = 2 and C = 0 (9 s for 3..60).
* `R05-decomp_kernel.py NMIN NMAX [grid|random|random2|extreme] [NPAIRS] [SEED]` — `eq:LamL`, Lemma `lem:decomp`,
  Lemma `lem:slack`, M >= 0, V > 0. Runs used: `3 22 grid`, `23 38 grid`, `39 50 grid`, `51 60 grid`,
  `3 60 random 24 1`, `3 34 random2 60 2`, `35 60 random2 60 3`, `3 60 extreme` (13–35 s each).
* `R05-decomp_Mscan.py NMIN NMAX` — sign of M, M_2, M_3, M_4. Runs used: `3 20`, `21 42`, `43 60` (5–13 s each).
* `R05-decomp_Mexp.py` — quadrature checks of `eq:Mexp` (3 s).
