# S3-compact-chart — second-pass referee report on Section 7 (`sec:compact`), rewritten form

Scope: Lemma `lem:nondeg`, Lemma `lem:local` (new notation M, t, Psi, W), and all of Section 7.2: `eq:Ffamily`,
`eq:Epoly`, homogeneity, `eq:normalise`, the chart `eq:Phifamily` on the closed square Q = [0,1]^2, `eq:PhiF`,
`eq:normalise2` with the homeomorphism, the three sides and four corners, the admissibility of the radial
profiles on Q, Theorem `thm:compact` with its proof, and the remark after it (`paper/main.tex`, lines 489–626,
file of 1137 lines as read on 2026-12-26; the file did not change during my work). I formed my view before
opening `referee/R3-nondeg-compact.md`; I consulted it afterwards only to avoid re-reporting settled points.

No error found in `notes/BRIEF.md` as far as it concerns this part (the formula for Phi_k and the description of
the three sides in the "Changes" block agree with the paper and are correct).

## Verdict

**No error and no gap found.** Every statement of Section 7 in its rewritten form is correct as stated, and the
proofs are complete. I list one `minor` and one `typo` item; both are presentation-level and neither touches a
statement. Overall: **correct (with two cosmetic fixes)**.

Status of the individual claims (labels of the brief):

- Lemma `lem:nondeg` — PROVED (the written proof is complete; every line re-derived). In addition
  MACHINE-CHECKED in exact arithmetic for the chart: the rank of the complexified Jacobian of Phi(.;eps,s) at the
  polygon is exactly 2n−2 over Q(zeta_n) at 1176 parameter points (n = 2..7; a 7×7 rational grid of Q that
  contains all four sides and corners; four radii).
- Lemma `lem:local` — PROVED (correct use of the implicit function theorem; W is an open neighbourhood).
- `eq:Epoly`, homogeneity, `eq:normalise`, `eq:PhiF`, `eq:normalise2`, the homeomorphism and its inverse, the
  three side systems, the four corners, the admissibility of the profiles on all of Q — PROVED (short
  computations, redone by hand for general n) and MACHINE-CHECKED exactly (sympy) for n = 2..7; checked
  numerically against `code/nrcore.py` for n ≤ 19 (float), and against the integral definition `eq:fk` for
  n ≤ 7 with 220-digit arithmetic.
- Theorem `thm:compact` — PROVED, **conditional on** Theorem `thm:A` (side s = 0) and Theorem `thm:B` (side
  eps = 0, 0 < s < 1), which are outside my part. I read their proofs (with `prop:criterion`, `lem:convex`,
  `lem:Vinf`) and saw nothing wrong, but I did not referee them. The side s = 1 (Newton's identities), the
  compactness of the non-polygon set, and the passage to the constants are complete on the page.
- "No non-polygonal zero on or near the three sides" — NUMERICAL EVIDENCE only (float multi-start search,
  n = 3..8, with a positive control).

Answers to the specific questions of the assignment:

| Question | Answer |
|---|---|
| `eq:Epoly` E_k(x;H) = F_k(x;1,H+1) | correct: f_k(r_j) e^{ik theta_j} = x_j^k sum_b gamma_{k,b} abs(x_j)^{2b} (H+1+abs(x_j)^2)^{m−2b−k}, also when x_j = 0 |
| homogeneity, `eq:normalise` | correct: exponent k + 4b + 2(m−2b−k) = 2m−k; with lambda = norm(x): E_k(x;H) = norm(x)^{2m−k} F_k(a; eps·delta, delta), eps·delta = 1/norm(x)^2 |
| `eq:PhiF` | correct: s(1−s) = delta/(1+delta)^2, s+(1−s)t = (delta+t)/(1+delta); power of (1+delta) is −2b − (m−2b−k) = −(m−k) |
| `eq:normalise2` | correct: E_k(x;H) = norm(x)^{2m−k} (1+delta)^{m−k} Phi_k(a;eps,s) with a positive factor, s = delta/(1+delta) = (1+H)/(1+H+norm(x)^2) |
| homeomorphism onto S^{2n−1} × (0,1] × (0,1), inverse | correct: H = 1/eps − 1, norm(x)^2 = (1+H)(1−s)/s = (1−s)/(eps s) |
| side s = 0 (all eps, so both corners (0,0), (1,0)) | Phi_k = C(m,k) sum_j a_j^k abs(a_j)^{2(m−k)}: correct (only b = 0 survives) |
| side eps = 0 | Phi_k = C(m,k) sum_j a_j^k (s+(1−s)abs(a_j)^2)^{m−k} = C(m,k)(1−s)^{m−k} · [S_alpha]_k with alpha = s/(1−s) > 0 for 0 < s < 1: correct |
| side s = 1 (all eps, so both corners (0,1), (1,1)) | Phi_k = C(m,k) sum_j a_j^k: correct |
| are the hypotheses of `lem:nondeg` satisfied for every (eps,s) in Q, also where a profile degenerates? | **yes**, see check 8 below: g_k has nonnegative coefficients in t (so g_k' ≥ 0) and g_k(t) ≥ C(m,k) min(1,t)^{m−k} > 0 for t > 0. Degenerate cases: s = 1 gives the constant profile C(m,k) (g_k' = 0 is allowed, the lemma needs only g_k' ≥ 0); s = 0 gives C(m,k) t^{m−k}, which vanishes only at t = 0, outside the domain (0,∞); k = m gives g_m = 1 for all parameters |
| Z closed | yes: zero set of a polynomial map on the compact set S^{2n−1} × Q |
| P open in Z at every point of the closed square | yes. Phi is a polynomial on C^n × R^2 (an open parameter set), it vanishes at 0 and on all regular n-gons for ALL real (eps,s), and the kernel hypothesis is needed only at the base point (eps*,s*) in Q, where `lem:nondeg` applies. So `lem:local` applies verbatim on the sides and at the corners |
| N compact and disjoint from the three sides | yes: N = Z \ P is closed in the compact Z; {s=0} ∪ {eps=0, 0<s<1} ∪ {s=1} covers the whole of the three sides, and the corners (0,0), (0,1) of the side eps = 0 lie on s = 0 and s = 1 |
| constants, direction of the inequalities | correct: eps ≥ eps_n ⇔ H ≤ 1/eps_n − 1; norm(x)/sqrt(1+H) = sqrt((1−s)/s) is strictly decreasing in s, so s ≤ s'' gives the lower bound c_n = ((1−s'')/s'')^{1/2} and s ≥ s' gives the upper bound C_n = ((1−s')/s')^{1/2}; c_n ≤ C_n |
| is the side eps = 1 (H = 0) claimed to be free of non-polygonal zeros? | **no** (correctly): the image of N is placed in (0,1] × (0,1), and only the sides s = 0, eps = 0, s = 1 are excluded |
| does the statement match the proof? | yes: non-strict inequalities (the image of N is compact), strict "H > H_n" in the last sentence, n ≥ 2 (for n = 2 the system is x_1 + x_2 = 0 and N is empty; then any constants work) |
| remark after the theorem | correct: N is compact without any rigidity input; s < 1 on N needs only Newton, s > 0 on N only Theorem A, eps > 0 on N needs Theorem B on the open side and Theorem A / Newton at its two end points |

## Issues

None is fatal, none is a gap.

**1. Lemma `lem:local`, lines 525–532 — minor (mildest kind; already mentioned inside issue 1 of R3, still silent).**
Quoted: "Let $T\subset\CC^n$ be a real subspace complementary to $\CC x^*$; it has real dimension $2n-2=2m$."
This uses x* ≠ 0, which is not among the hypotheses as written. Nothing is wrong: x* ≠ 0 is forced by the
hypothesis "the kernel of d_xF(x*,mu*) is C x*", because a real-linear map R^{2n} → R^{2m}, m = n−1, has a kernel
of dimension at least 2. A reader has to supply this.
Correction: in the statement write "let $x^*\in U\setminus\{0\}$", or start the proof with "Note that $x^*\ne0$,
since a real-linear map $\RR^{2n}\to\RR^{2n-2}$ is not injective."

**2. Notation overloads introduced by the rewrite — typo.**
(a) The letter t. Line 509: "put $t=R^2$, $a_k=k\,g_k(t)+t\,g_k'(t)$"; lines 533–537: "The map
$(\lambda,t)\mapsto\lambda x^*+t$ … $\Psi(\lambda,t,\mu)=F(\lambda x^*+t,\mu)$ … exactly one solution $t\in B$. Since
$t=0$ is a solution"; lines 565 and 586: "$s+(1-s)t=(\delta+t)/(1+\delta)$", "polynomials in $t$". So within Section 7
t is a positive number, then a vector of T ⊂ C^n, then a positive number again, and the proof of `thm:compact`
(lines 604–606) invokes both lemmas in one sentence. (The earlier draft had tau here; R3 objected to tau because
of tau = log(r/s), and the replacement created this clash.)
Correction: call the transversal variable v (free in Section 7): "$(\lambda,v)\mapsto\lambda x^*+v$",
"$\Psi(\lambda,v,\mu)=F(\lambda x^*+v,\mu)$", "$d_v\Psi(1,0,\mu^*)$", "exactly one solution $v\in B$. Since $v=0$ is a
solution", "$W=\{(\lambda x^*+v,\mu):(\lambda,\mu)\in A,\ v\in B\}$".
(b) The letter s. Line 560: "we put $s=\delta/(1+\delta)$" (and s throughout Sections 7.2 and 9), against the second
radius of the pair kernel: `eq:V` line 262, `def:PC` line 316 ("for all $1\le s<r$"), proof of `thm:B` line 441
("$s=\sqrt\alpha e^v$"), `thm:transfer` line 455, `cor:pairsfar` line 727, the introduction line 141 ("when
$1\le s<r$ and $s^2<X_n$"), and $s_1(k)$ in `lem:zeros`. No ambiguity arises, because the pair kernel does not
occur in Section 7; but `thm:compact` invokes Theorem B "with $\alpha=s/(1-s)$" while the proof of Theorem B uses s
for a radius. Optional: rename the chart coordinate, or add half a sentence at line 560 ("not to be confused
with the radius s of Section 3").

Optional remarks (not issues; no action required):

- (a) *The margin in `lem:nondeg` is explicit and uniform on Q.* With a_k = k g_k + b_k, b_k = t g_k':
  D_k := a_k a_{n−k} − b_k b_{n−k} = k(n−k) g_k g_{n−k} + k g_k b_{n−k} + (n−k) g_{n−k} b_k ≥ k(n−k) g_k g_{n−k}
  ≥ k(n−k) C(m,k) C(m,n−k) (s+(1−s)t)^{n−2} ≥ k(n−k) C(m,k) C(m,n−k) min(1,t)^{n−2} > 0 for all (eps,s) in Q, t > 0.
  (Exact certificate for n = 2..7: with u := 1−s, both D_k − k(n−k) g_k g_{n−k} and
  g_k g_{n−k} − C(m,k)C(m,n−k)(s+ut)^{n−2} have nonnegative integer coefficients as polynomials in (eps,s,u,t).)
  On the side s = 0: D_k = C(m,k)C(m,n−k) t^{n−2} [m^2 − (m−k)(k−1)] (checked symbolically for n ≤ 9). Numerically the scale-free quantity
  sigma_min/sigma_max of the row-normalised Jacobian at the polygon is ≥ 0.39 on a 41×41 grid of Q for n ≤ 9,
  with the minimum on the side s = 0. The same bound holds for every eps ≥ 0 (i.e. H > −1); it is the condition
  0 ≤ s ≤ 1 that matters.
- (b) *The restriction to the closed square is essential, and the proof respects it.* Outside Q both inputs
  fail: for n = 3, eps arbitrary, s = −2 one has g_1(1/3) = −2 < 0, a_1 = 0 and D_1 = 0 (the polygon is
  degenerate: rank 2 instead of 4), and for s = −1 the point (1, i, 0)/sqrt(2) is a non-polygonal zero on the
  unit sphere. This is harmless: `lem:local` needs the kernel hypothesis only at the base point (eps*,s*) in Q,
  while its neighbourhood W lives in C^n × R^2; the text does exactly this ("for all real parameters" is
  claimed only for the vanishing on polygons, which is true for all real (eps,s)).
- (c) *n = 3.* Phi does not depend on eps (Phi_1 = 2 sum a_j (s+(1−s)abs(a_j)^2), Phi_2 = sum a_j^2), in
  agreement with the remark after `thm:structure` that the system is S_{H+1}; so N is empty for n = 3 by
  Theorem B alone. For n = 4 only Phi_1 depends on eps. In general Phi_m and Phi_{m−1} never involve eps.
- (d) Lines 582–583, "is $\Salpha$ with $\alpha=s/(1-s)$, up to the factors $(1-s)^{m-k}$": also up to the
  factors C(m,k) shown in the display; "up to the positive factors $\binom mk(1-s)^{m-k}$" would be exact.
- (e) Remark after the theorem, "(Theorem B and the two corners)": correct; a reader may not see at once that
  "the two corners" means Theorem A at (0,0) and Newton's identities at (0,1), so that the bound H ≤ H_n uses all
  three rigidity statements whereas each of the other two bounds uses one. One could say so.

## Checks run

### By hand (general n)

1. `eq:fk` → `eq:Epoly`: multinomial coefficient of w^k in (H+1+r^2+r(w+1/w))^m; summand of F_k(x;1,H+1).
2. Homogeneity (degree count), `eq:normalise` (lambda = norm(x), kappa = 1/norm(x)^2 = eps·delta).
3. `eq:PhiF` (power of 1+delta), `eq:normalise2`, range of the chart, inverse map, continuity both ways.
4. The three sides for all values of the other parameter; the four corners; alpha = s/(1−s) and the factor
   (1−s)^{m−k}; the convention 0^0 = 1 is the polynomial reading and is consistent with the displays.
5. Consistency with the limits described in Section 5 (lines 357–363 and 428–432): delta → 0 with eps ≤ 1 gives
   F(a;0,0) = C(m,k)·S_inf; H → ∞ in units of sqrt(1+H) gives S_1, i.e. S_alpha with alpha = delta = 1/norm(y)^2
   for a = y/norm(y).
6. `lem:nondeg`: reduction to x*_j = R w^j (the kernel transforms to C x* under relabelling and rotation);
   E_k(x*) = 0; the differential d(x^k g(x xbar)) = x^k[(k g + t g') xdot/x + t g' conj(xdot/x)]; the DFT
   identities sum_j w^{jk} xi_j = n xihat_{−k}, sum_j w^{jk} conj(xi_j) = n conj(xihat_k); n−k in {1..m};
   a_k − b_k = k g_k > 0, b_k ≥ 0, hence a_k a_{n−k} > b_k b_{n−k} (strict); k = n/2 (the two equations
   coincide, the argument gives (a_k^2 − b_k^2) abs(xihat_k)^2 = 0); k = m (g_m = 1, b_m = 0); n = 2; the
   converse inclusion; rank 2n−2.
7. `lem:local`: Psi is C^1 on an open set; Psi(1,0,mu*) = 0; d_tPsi(1,0,mu*) = d_xF|_T injective between spaces
   of real dimension 2m; uniqueness in A × B; t = 0 is a zero for every (lambda,mu) in A (this is where complex
   lambda is needed, and the hypothesis is now stated for complex lambda); W is the image of an open set under
   a linear isomorphism. Use in the theorem: U = C^n, M = R^2 (open), F = Phi polynomial; Phi(lambda a*;eps,s) =
   lambda^k g_k(abs(lambda)^2/n) sum_j (a*_j)^k = 0 for all real (eps,s) and all lambda in C (including 0);
   zeros in W on the unit sphere are lambda a* with abs(lambda) = 1, i.e. regular n-gons.
8. Profiles on Q: g_k(t) = sum_b gamma_{k,b} eps^b [s(1−s)]^b t^b (s+(1−s)t)^{m−2b−k}; all coefficients in t are
   ≥ 0 for 0 ≤ eps, 0 ≤ s ≤ 1; the b = 0 term is C(m,k)(s+(1−s)t)^{m−k} and s+(1−s)t is a convex combination
   of 1 and t, hence ≥ min(1,t) > 0. Checked separately at s = 0, s = 1, eps = 0, the four corners, k = m.
9. `thm:compact`: Z closed; P = {regular n-gons in S^{2n−1}} × Q closed (finitely many circles); P open in Z;
   N compact; the three sides: Theorem A needs n ≥ 2 and a ≠ 0 (true on the sphere; multisets and zero points
   are covered by `prop:criterion`), Theorem B needs alpha > 0 (true for 0 < s < 1), Newton's identities in
   characteristic 0 give e_1 = … = e_{n−1} = 0, so prod (z − a_j) = z^n − w with w ≠ 0; a compact subset of
   (0,1] × (0,1) lies in [eps_n,1] × [s',s'']; translation by `eq:normalise2`; the case N = ∅; n = 2.
10. Cross-references to this section elsewhere (lines 114, 363, 835–837, 921–922, 977–978) are consistent with
    what is proved here.

### Scripts (all in `code/referee/`, paths computed from `__file__`; all exit with status 0)

| Script | What it tests | Result | Precision |
|---|---|---|---|
| `S3-compact-chart_symbolic.py` (2 s) | n = 2..7, a and conj(a) as independent symbols: [fk] coefficient of w^{±k} in (H+1+r^2+r(w+1/w))^m; [fourier] Laurent coefficient of z^{−k} (resp. z^{k}) of (H+(z−x)(1/z−X))^m equals (−1)^k F_k(x;1,H+1) (resp. its conjugate), i.e. `lem:fourier` + `eq:Epoly`; [hom]; [norm] `eq:normalise`; [PhiF]; [norm2] `eq:normalise2` as E_k = rho^{2m−k}(1+delta)^{m−k} Phi_k, also for the full n-point sums n = 3, 4; [sides] the three side systems, the S_alpha form, the four corners; [profile] nonnegative coefficients of g_k and of g_k − C(m,k)(s+ut)^{m−k} in (eps,s,u,t); [wirt] dPhi_k/da = a^{k−1}(k g_k + t g_k'), dPhi_k/dA = a^{k+1} g_k'; [Dk] the certificate of remark (a); [extra] the closed form of D_k on s = 0 (n = 2..9) and the two n = 3 examples outside Q of remark (b) | all pass | exact (polynomial / rational identities) |
| `S3-compact-chart_numeric.py` (9 s), N1 | E_k from `nrcore.log_f_direct` versus F_k(x;1,H+1), norm^{2m−k} F_k(a;eps·delta,delta), norm^{2m−k}(1+delta)^{m−k} Phi_k(a;eps,s); `nrcore.E_residuals` versus Phi_k / sum_j abs(a_j)^k g_k; 1050 random cases, n in {3,4,5,6,7,10,19}, H in {0, 0.3, 5, 100, 1e4}, Gaussian configurations scaled by 0.05, 0.5, 1, 3, 40 | max errors 5.1e−14, 4.9e−14, 4.6e−14, 2.0e−14 (relative to sum_j f_k(abs(x_j))) | float64 |
| same, N2 | coefficient of e^{−ik phi} of f_x on the unit circle = (−1)^k E_k | 1.0e−15 relative to max f_x (float FFT); 6.8e−46 (exact N-point DFT) | float64; mpmath 50 digits |
| same, N3 | E_k from the integral in `eq:fk` (trapezoid rule, exact for trigonometric polynomials) versus the three expressions; 200 cases, n = 3..7, H in {0, 0.37, 25, 1e8}, including a point at the origin, a repeated point, equal radii, all but one point at the origin, norms 1e−6 and 1e6 | max relative error 4.3e−139 | mpmath 220 digits |
| same, N4 | round trip (x,H) → (a,eps,s) → (x,H), ranges eps in (0,1], s in (0,1), norm(x)/sqrt(1+H) = sqrt((1−s)/s), monotonicity in s | 1.6e−42; strictly decreasing | mpmath 50 digits; float for the monotonicity |
| same, N5 | regular n-gons (any radius, rotation, labelling), n = 2..9, are zeros of Phi(.;eps,s) for random real (eps,s) in [−3,3]^2; Phi(0;eps,s) = 0 | residual ≤ 3.8e−13; exactly 0 | float64 |
| `S3-compact-chart_nondeg.py` (32 s), D1 | exact rank over Q(zeta_n) of the complexified Jacobian [[dPhi/da, dPhi/dA],[conj, conj]] at a*_j = R zeta^j, derivatives from sympy differentiation of `eq:Phifamily` (not from the formula of the proof); n = 2..7, (eps,s) in {0,1/7,1/3,1/2,2/3,6/7,1}^2, R^2 in {1/n, 1/100, 1, 7}; (a*,0) and (0,conj a*) in the kernel | rank = 2n−2 and kernel vectors confirmed at 1176/1176 points | exact |
| same, D2 | the displayed formula dE_k(x*)[xdot] = n R^k (a_k xihat_{−k} + b_k conj(xihat_k)) against a central difference of Phi; 84 cases (corners, sides, interior; n = 2..8); a_k > b_k ≥ 0 | max deviation 2.1e−39 (the finite-difference error level) | mpmath 60 digits |
| same, D3 | SVD of the real Jacobian at a polygon on the unit sphere with random rotation and labelling, 41×41 grid of Q with boundary, n = 2..9: kernel = span(a*, i a*), 2n−2 nonzero singular values | abs(J a*), abs(J i a*) ≤ 2.7e−15 and null-space defect ≤ 6.4e−14; smallest transversal singular value > 0 everywhere; row-normalised sigma_min/sigma_max ≥ 0.393 (minimum on s = 0) | float64 |
| same, D4 | `lem:nondeg` for 480 random non-polynomial profile systems (constant, c+d t^p, e^{ct}, c+log(1+t), c+atan t; n = 2..9); necessity: g_1 = t^{−1/2}, n = 2; Phi at n = 3, s = −2 | rank 2n−2 always (sigma_min/sigma_max ≥ 0.028); the two negative examples have larger kernels, as predicted by D_k = 0 | float64 |
| same, D5 | `lem:local` in action: least squares from 480 random starts near (a*,mu*), mu* at corners / sides / interior, parameter moved by up to 0.02 also outside Q, n = 3..6 | 479 zeros, all on C a* (relative distance ≤ 4.2e−10) | float64, evidence only |
| `S3-compact-chart_sides.py` (80 s) | multi-start Levenberg–Marquardt on the unit sphere (norm and phase gauge fixed; random and structured starts: clusters, points near 0, two concentric polygons, widely spread radii) for Phi(.;eps,s) = 0 at: side s = 0 (eps = 0, 1/2, 1), side eps = 0 (seven values of s), side s = 1 (eps = 0, 1/2, 1), eleven interior points close to the sides and at distance 1e−6 from the corners, and for n ≤ 7 eleven further points including eps = 1; n = 3..8; classification by power sums | 16164 converged zeros, **every one a regular n-gon**; 4 starts not converged; all (n−1)! labelled classes found for n = 3, 4, 5. Positive control (n = 3, s = −1, outside Q): the exact non-polygonal zero (1,i,0)/sqrt(2) has residual 0, and the same search returns about 70 non-polygonal zeros out of 96 starts, so the classifier does flag such zeros when they exist | float64, evidence only |

Notes on my own tests, for transparency. (i) The first version of N2, N3, N4 reported large "errors"; all three
were artefacts of the tests, not of the paper: a float FFT compared at the scale of E_m instead of the scale of
f_x; a 50-digit quadrature of `eq:fk` at r ≈ 1e−6, H = 1e8, where the integral loses about k·log10((H+1+r^2)/r) ≈ 84
digits by cancellation (at 220 digits the error is 4e−139, as this count predicts); and 1 − s computed in
float64 for s within 1e−11 of 1. I changed the normalisation or the precision, stated in the script headers,
and nothing else. (ii) `S3-compact-chart_sides.py` needs about 80 s of CPU. Two of its four runs showed 16–17
minutes of wall-clock time while accumulating only 76–89 s of CPU (about 8 %): the process was evidently
suspended for some 15 minutes (a pause of the session or of the shared machine; I could not attribute it to the
script, and the other two runs took 63 s and 80 s). Runs of the same version of the script print the same
table; the count of the positive control varies by one between runs (69 or 70).

## What I could not verify

1. **Theorem `thm:A` and Theorem `thm:B`** (with `prop:criterion`, `lem:convex`, `lem:Vinf`). `thm:compact` is
   conditional on them on the sides s = 0 and eps = 0. I read the proofs and ran the float zero search on the
   sides (n ≤ 8), and found nothing wrong, but they belong to other referees and I did not test them
   adversarially beyond that.
2. **The constants H_n, c_n, C_n.** They come from a compactness argument, so there is nothing to compute and the
   theorem itself cannot be tested numerically. The zero searches only show that the chart behaves as described
   at the sampled parameters; for n ≤ 7 the paper itself (and for n ≤ 18 the literature) asserts that N is empty.
3. **General n by machine.** The exact checks cover n = 2..7 (rank: finitely many rational parameter points);
   the float checks n ≤ 19. For general n and all parameters the statements rest on the written proofs, which I
   checked by hand.
4. **Quoted standard results**: the implicit function theorem and Newton's identities were used as stated, not
   re-proved.
5. **Section 9.** I checked only that its references to this section (the chart, `eq:normalise2`, the sets Z and
   N, the kernel statement for every mu in Q) match what is proved here, not its own arguments.
6. No TeX engine is installed; I read the LaTeX source and did not see the compiled paper.
