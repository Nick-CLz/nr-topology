# R3-nondeg-compact — referee report on Section 7 (`sec:compact`)

Scope: Lemma `lem:nondeg`, Lemma `lem:local`, the family `eq:Ffamily`, homogeneity and `eq:normalise`, the chart
`G_k` at delta = infinity, the three boundary systems, admissibility of the profiles on the closed rectangle,
Theorem `thm:compact` with its proof, and the remark after it (paper/main.tex, lines 442–561).
Line numbers refer to `paper/main.tex` as read on 2026-12-25.

## Verdict

**No error and no gap found.** After re-deriving every step by hand and testing each identity numerically,
symbolically and (for the rank statement) in exact arithmetic, I find that every statement of Section 7 is
correct as stated and that the proofs are complete. What remains are five wording-level points (four `minor`,
one `typo`), none of which affects any statement. Verdict: **correct, with minor fixes**.

What is established (labels in the sense of the brief):

- Lemma `lem:nondeg` — PROVED (proof in the paper is complete); additionally MACHINE-CHECKED in exact arithmetic
  over Q(omega) for n = 2..9 at 36 admissible rational data sets per n, and checked with 40-digit arithmetic for
  random non-polynomial admissible profiles.
- Lemma `lem:local` — PROVED (correct application of the implicit function theorem; `W` is a neighbourhood).
- `eq:Ffamily`, homogeneity, `eq:normalise`, the homeomorphism, the identity
  `G_k(a;eps,eta) = eta^(m-k) F_k(a;eps/eta,1/eta)`, the three boundary systems, admissibility of the profiles —
  PROVED (two-line computations, redone by hand for general n) and MACHINE-CHECKED symbolically for n = 2..9.
- Theorem `thm:compact` — PROVED, *conditional on* Theorem `thm:A`, Theorem `thm:B`, Proposition `prop:criterion`
  and Lemma `lem:convex`, which belong to other referees. I re-derived those four proofs by hand as a reader
  and found no error, but I did not referee them in depth (see "What I could not verify").
- The remark after the theorem — correct (all three sentences).

What is not established by this section (and is not claimed): any value or bound for `c_n`, `C_n`
(the proof is non-effective), and of course the emptiness of the exceptional set.

Answers to the specific questions of the assignment:

| Question | Answer |
|---|---|
| differential in `lem:nondeg` | correct: `d(x^k g(x xbar)) = x^k[(k g + t g') dx/x + t g' conj(dx/x)]` |
| DFT bookkeeping, index −k versus n−k | correct: `sum_j w^{jk} xi_j = n xihat_{-k} = n xihat_{n-k}`, `sum_j w^{jk} conj(xi_j) = n conj(xihat_k)`; equation k couples `xihat_k` with `xihat_{n-k}`, and both k and n−k lie in 1..m |
| case k = n/2 | covered: the two equations coincide and the argument gives `(a_k^2 − b_k^2) abs(xihat_k)^2 = 0`, `a_k > b_k >= 0` |
| kernel = C x* | correct (both inclusions) |
| is the IFT applied correctly, is W a neighbourhood | yes; `W = {(lambda x* + tau, mu) : (lambda,mu) in A, tau in B}` is the image of an open set under a linear isomorphism |
| `E_k(x) = F_k(x;1,H+1)` | correct (float against `nrcore`, exact symbolic for n <= 9) |
| homogeneity, `eq:normalise`, homeomorphism | correct |
| `G_k(a;eps,eta) = eta^(m-k) F_k(a;eps/eta,1/eta)` | correct: the power of eta is `(m−k) − b − (m−2b−k) = b` |
| three boundary systems | correct (`gamma_{k,0} = binom(m,k)`; only b = 0 survives) |
| profiles admissible on the whole closed rectangle | yes: nonnegative coefficients (so `g_k' >= 0`), and the b = 0 term `binom(m,k)(delta+t)^(m−k)`, resp. `binom(m,k)(1+eta t)^(m−k)`, is positive for t > 0 also when delta = 0 |
| Z closed in S^{2n−1} × Q | yes: relatively closed in each of the two open charts `{delta < inf}`, `{delta > 0}`; on the overlap the two descriptions agree because `eta^(m−k) > 0` |
| P open in Z at every point (sides, corners, delta = inf) | yes; the family is polynomial in `(eps,delta)` resp. `(eps,eta)`, so it extends across every side and corner, and polygons are zeros for all real parameters |
| N avoids the three sides and the four corners | yes: (0,0) and (1,0) lie on `{delta=0}` (S_inf, Theorem A); (0,inf) and (1,inf) lie on `{delta=inf}` (Newton); `{eps=0, 0<delta<inf}` is S_delta (Theorem B, alpha = delta > 0) |
| translation to (x,H), constants | correct: `H_n = 1/eps_n − 1`, `c_n = (delta_n'')^(−1/2)`, `C_n = (delta_n')^(−1/2)` |
| remark after the theorem | correct; the lower bound needs only closedness of Z near delta = inf, Newton's identities and `lem:nondeg`+`lem:local` for the constant profiles `binom(m,k)` |

## Issues

None is fatal and none is a gap.

**1. Lemma `lem:local`, statement and last line of proof (lines 477–491) — minor.**
Quoted: "Assume that $F(\lambda x^*,\mu)=0$ whenever $\mu\in\Lambda$ and $\lambda x^*\in U$".
The variable `lambda` is not quantified. The proof needs the hypothesis for *complex* `lambda` near 1: the
implicit function theorem is applied on a neighbourhood `A` of `(1, mu*)` in `C × Lambda`, and "since tau = 0 is a
solution" is used for every `(lambda, mu)` in `A`. With real `lambda` only, the lemma would be false in general
(the zero set through `x*` would be a surface tangent to `C x*` but need not be `C x*`). Also the neighbourhood
`W` of the conclusion is never written down, and `x* != 0` is used silently (it is forced by the kernel
hypothesis, since a real-linear map R^{2n} -> R^{2n−2} is not injective).
Correction: "Assume that $F(\lambda x^*,\mu)=0$ for all $\mu\in\Lambda$ and all $\lambda\in\C$ with
$\lambda x^*\in U$", and end the proof with: "Hence
$W=\{(\lambda x^*+\tau,\mu):(\lambda,\mu)\in A,\ \tau\in B\}$, which is open because
$(\lambda,\tau,\mu)\mapsto(\lambda x^*+\tau,\mu)$ is a linear isomorphism, has the required property."

**2. Domain of `G` versus its use in the proof of `thm:compact` (line 508 versus lines 543–544) — minor.**
Quoted: "For $\eta\ge0$ put $G_k(a;\eps,\eta)=\dots$" and later "If $\delta^*=\infty$ we argue in the same way
with $G(x;\eps,\eta)$".
Lemma `lem:local` requires an *open* parameter set containing `(eps*, eta*) = (eps*, 0)`; with `G` defined only for
`eta >= 0` (and `eps` in [0,1]) it does not literally apply. For `F` the paper says explicitly "defined for all
real parameters and vanishes on all regular n-gons for all real parameters"; for `G` this is left to "in the
same way". Nothing is wrong (the same polynomial formula defines `G` for all real `(eps, eta)`, and
`sum_j w^{jk} = 0` kills every polygon whatever the profile), but the sentence should say it.
Correction: line 508 "For real $\eps,\eta$ put …"; lines 543–544 "If $\delta^*=\infty$ we apply
Lemma `lem:local` to $(x,(\eps,\eta))\mapsto G(x;\eps,\eta)$ at $(a^*,(\eps^*,0))$, which is again a polynomial
defined for all real parameters and vanishing on all regular $n$-gons; the kernel hypothesis is
Lemma `lem:nondeg` for the constant profiles $g_k=\binom mk$."

**3. Cross-reference to this section from Section 5 (lines 337–342) — minor.**
Quoted: "If a sequence of solutions escapes to infinity, then after division by the largest modulus it
converges to a solution of the homogeneous system … (see Section `sec:compact`)".
Section 7 does not contain this statement in this form: (a) it normalises by the Euclidean norm `||x||`, not by
the largest modulus; (b) convergence holds only along subsequences; (c) if the shift is allowed to vary, the
correct condition is `||x||^2/(1+H) -> infinity` (i.e. `delta -> 0`), not `||x|| -> infinity`: for
`||x|| -> infinity` with `||x||^2/(1+H)` bounded the limit system is S_delta or the power sums, as Section 7 itself
shows. Correction: "If solutions $x^{(i)}$ with shifts $H_i$ satisfy $\|x^{(i)}\|^2/(1+H_i)\to\infty$, then every
limit point of $x^{(i)}/\|x^{(i)}\|$ is a solution of $\Sinf$ on the unit sphere; this is the continuity of the
polynomial family `eq:Ffamily` at $\delta=0$ (Section `sec:compact`)." (Motivational sentence; nothing depends on it.)

**4. Line 446, "The next lemma extends the computation of the linearisation at a polygon…" — minor.**
No computation of a linearisation appears earlier in the paper, and no source is cited, so "extends the
computation" has no referent. Correction: either cite the source of the computation for the system `eq:Ek`, or
write "The next lemma computes the linearisation at a polygon for arbitrary systems of the same shape; …".

**5. Notation clashes introduced in Section 7 — typo.**
`F_k(a;kappa,delta)` (line 496) and the generic `F` of `lem:local` (line 478) against the Fejér kernel `F_n`
(line 226); `N = Z \ P` (line 539) against `N = {i : r_i > 0}` (line 265) and the degree `N = m−k` (line 585);
the rectangle `Q` (line 535) against `Q = (1−e^{−2D})/X` (line 616); the parameter `delta`, `delta_n'`, `delta_n''`
against `delta_k` (line 612); `tau in T` (line 485) against `tau = log(r/s)` (line 355); `Lambda` (line 478) against
`Lambda_k` (line 253). No ambiguity actually arises (the family index satisfies k <= m = n−1, so `F_k` is never
`F_n`), but a reader meets `F_k`, `F_n`, `N`, `Q`, `delta` with two meanings within a few pages.
Suggested: rename the family to `\Phi_k` or `\mathcal F_k` (and `G_k` to `\Gamma_k`/`\mathcal G_k`), the
exceptional set to `\mathcal N`, the rectangle to `\mathcal Q`.

Optional remarks (not issues; no action required):

- (a) *The proof of `lem:nondeg` gives the sign of the determinant for free.* In the complex coordinates
  `xihat_1..xihat_m` on `{xihat_0 = 0} = (C x*)^perp`, the real determinant of `dE(x*)` equals
  `prod_{k=1}^m (n R^k)^2 · prod_{1<=k<n/2} (a_k a_{n−k} − b_k b_{n−k})^2 · (a_{n/2}^2 − b_{n/2}^2)` (last factor only
  for even n), which is positive. (Each pair block splits into the two real 2×2 matrices
  `[[±b_k, a_k],[a_{n−k}, ±b_{n−k}]]`, both of determinant `b_k b_{n−k} − a_k a_{n−k}`.) Checked numerically to
  relative error 1e−12 with sign +1 in all trials. This gives index +1 in Theorem `thm:index`(ii) directly,
  without the continuity argument in `mu`.
- (b) *The hypothesis `g_k' >= 0` cannot simply be dropped.* For `g_k(t) = t^(−k(n−k)/n)` (positive, decreasing) one
  gets `a_k a_{n−k} = b_k b_{n−k}` for every k and the rank drops to n−1 (confirmed with 40 digits for this profile,
  and exactly for the affine profile `1 − (k(n−k)/n)(t−1)`, which has the same 1-jet at the radius-1 polygon); for
  n = 2 this is `E_1 = x_1/|x_1| + x_2/|x_2|`, whose zeros `x_2 = −c x_1`, c > 0, accumulate at the polygons. The
  lemma is true exactly when `a_k a_{n−k} != b_k b_{n−k}` for all k.
- (c) *n = 3.* For n = 3 the family does not depend on kappa (`F_1 = 2 sum a_j (delta + |a_j|^2)`,
  `F_2 = sum a_j^2`), i.e. the shifted system is literally S_alpha with alpha = H+1; so NR(3,H) for all H >= 0 is
  Theorem `thm:B`, and N is empty for n = 3. In general the equations k = m and k = m−1 never involve kappa.
- (d) *Uniformity.* On the side delta = 0 the scale-free margin `1 − b_k b_{n−k}/(a_k a_{n−k})` equals
  `1 − (m−k)(k−1)/m^2 >= 3/4`; on a 34 × 67 grid of the closed rectangle (float) the minimum over Q was attained
  there for every n tested (n <= 40). The proof does not need this.
- (e) Line 469–473: a half-sentence "(for k = n/2 the two equations coincide)" would save the reader a check.
- (f) Lines 536–538: the closedness of Z is argued only "near delta = infinity"; one clause "and for
  delta < infinity it is the zero set of the continuous map `F(a; eps delta, delta)`" would make it complete on the
  page (the overlap is covered by the identity of line 512).

## Checks run

### By hand (general n)

1. `lem:nondeg`: reduction to `x*_j = R w^j` (the kernel transforms as `C x*` under relabelling and rotation);
   `E_k(x*) = R^k g_k(R^2) sum_j w^{jk} = 0` for 1 <= k <= m; the differential; the DFT identities; `a_k − b_k =
   k g_k > 0`, `b_k >= 0`, hence `a_k a_{n−k} > b_k a_{n−k} >= b_k b_{n−k}` (strict); the conclusion
   `xihat_l = 0` for l != 0; the converse inclusion; rank 2n−2 = 2m (surjectivity); n = 2 (single equation
   k = 1 = n/2); k = m.
2. `lem:local`: hypotheses of the IFT (`Phi(1,0,mu*) = 0`, `d_tau Phi` invertible because `ker ∩ T = 0` and
   `dim_R T = 2m = dim_R C^m`); uniqueness in `A × B`; `tau = 0` is a zero for all `(lambda,mu)` in `A`; `W` open.
3. `eq:Ffamily`: `f_k(r) e^{ik theta} = x^k sum_b gamma_{k,b} |x|^{2b} (H+1+|x|^2)^(m−2b−k)`, so `E = F(·;1,H+1)`,
   also when some `x_j = 0`; degree count `k + 4b + 2(m−2b−k) = 2m−k` for the homogeneity; `eq:normalise` with
   `lambda = ||x||`, `kappa = 1/||x||^2 = eps·delta`; inverse map `(a,eps,delta) -> (a/sqrt(eps delta), 1/eps − 1)`.
4. `G_k`: exponent of eta; `F(a;0,0)`, `F(a;0,delta)`, `G(a;eps,0)`; the whole side delta = 0 carries the same
   system `F(a;0,0)` for every eps.
5. `thm:compact`: Z closed (two charts, overlap); P open at interior points, on each of the four sides
   (including eps = 1) and at the four corners; N closed hence compact; N misses the three added sides and
   all four corners; hypotheses of the quoted results on the sides (Theorem A: n >= 2, `a != 0`, multisets
   allowed; Theorem B: `alpha = delta > 0`; Newton: characteristic 0, `w != 0` since `a != 0`); the case N empty;
   the constants; n = 2 (system `x_1 + x_2 = 0`, N empty).
6. The four corners against direct asymptotics of `f_k`: (1,0): H = 0, ||x|| -> inf; (0,0): H -> inf,
   ||x||/sqrt(H) -> inf; (1,inf): H = 0, ||x|| -> 0; (0,inf): H -> inf, ||x||/sqrt(H) -> 0 — in each case the
   leading term of `f_k` is the one the paper states.
7. The proofs of `thm:A`, `thm:B`, `prop:criterion`, `lem:convex` were re-derived as a reader (not as their
   referee); no error found.

### Scripts (all in `code/referee/`, paths computed from `__file__`; all exit with status 0)

| Script | What it tests | Result | Precision |
|---|---|---|---|
| `R3-nondeg-compact_jacobian.py` (5 s) | n = 2..9, 8–14 trials each, random admissible profiles (constant, `c0+c1 t^p`, `c t^p`, `c e^{at}`, `c+atan`, `c+log`, polynomials >= 0, C^1-not-C^2 kinks, also with `g'(R^2) = 0`), random radius, rotation and labelling. Real Jacobian built (A) from the paper's formula and (B) by central differences of E itself. Checks: `E(x*) = 0`; A = B; full row rank 2n−2; `J x* = J i x* = 0`; the DFT matrix entrywise against `n R^k e^{ik phi}(a_k xihat_{n−k} + b_k conj(xihat_k))`; the determinant formula of remark (a). Negative control `g_k = t^(−k(n−k)/n)`. Stress test: admissible `g_k = exp(alpha(t−t*))` with `alpha t*` up to 1e9 (so `b_k/a_k -> 1`). | all pass: `max abs(A−B) / max abs(J) <= 2.1e−13` (the largest values come from the kink profiles, where central differences are only first-order accurate); `sigma_min/sigma_max >= 0.19` (rows normalised); kernel residual `<= 6e−14`; DFT matrix rel. err `<= 1.1e−13`; det rel. err `<= 1.1e−12`, sign always +; negative control rank = n−1 exactly as the block formula predicts; stress test: rank stays 2n−2, `sigma_min/sigma_max` about 1/4 of the predicted margin `1 − A^2/((k+A)(n−k+A))` down to 7.5e−10 | mpmath, 40 digits (high-precision float, not interval) |
| `R3-nondeg-compact_family.py` (3 s), part S | n = 2..9, sympy, `a` and `abar` independent symbols: (S1) coefficient of `z^{−k}` of `(H+1+x xbar − xbar z − x/z)^m` equals `(−1)^k` × summand of `F_k(x;1,H+1)`; (S2) homogeneity; (S3) `G_k = eta^(m−k) F_k(·;eps/eta,1/eta)`; (S4) the three boundary systems; (S5) nonnegative coefficients of both profile families and their b = 0 parts | all True | exact (polynomial identities) |
| same, part N | 462 random configurations, n = 2..12, H in [0, 1000]: `E_k` from `nrcore.log_f_direct`, from `nrcore.log_h`+`Ymap`, `nrcore.E_residuals`, versus my implementation of `F_k(x;1,H+1)`; DFT of `f_x` on the circle; `eq:normalise`; round trip of the homeomorphism; G-chart identity; `G -> binom(m,k) p_k` as eta -> 0; configurations with zero points | max rel. errors 1.3e−14, 1.8e−14, 1.2e−14 (nrcore); 2.4e−31 (DFT); 3.4e−15; 2.9e−16; 4.0e−15; O(eta); 2.9e−15 | float64, except the DFT check (mpmath, 50 digits; in float64 that test is ill-conditioned for large H — an artefact of the test, not of the paper) |
| `R3-nondeg-compact_rectangle.py` (32 s), part X | n = 2..9: exact rank of the complexified Jacobian `[[A,B],[conj B, conj A]]` over Q(omega) = Q[z]/Phi_n at `x_j = R w^j`, with A, B from sympy differentiation of the polynomial summand; 18 parameter points of the F-chart (eps in {0,1/3,1}, delta in {0,1/50,1/5,1,4,50}: corners, sides, interior), 12 of the G-chart (eps in {0,1/2,1}, eta in {0,1/100,1/7,1}), 6 random rational admissible polynomial profiles (R in {1/2,1,3/2}); negative control | rank = 2n−2 and `A x* = 0`, `B conj(x*) = 0` in 36/36 cases for every n; negative control rank = n−1 | exact (rational arithmetic) |
| same, part R | margin `min_k (1 − b_k b_{n−k}/(a_k a_{n−k}))` at the unit-sphere polygon on a 34 × 67 grid of the closed rectangle (both charts, including all sides and corners), n = 2..12, 16, 20, 30, 40; SVD of the row-normalised Jacobian for n = 2..9 at the four corners and four other points | margin >= 0.7627 (minimum on the side delta = 0, equal to `1 − (m−k)(k−1)/m^2`); `sigma_min/sigma_max >= 0.39` | float64 |
| same, part Z | random-start Levenberg–Marquardt search for zeros of the compactified system on the unit sphere (norm and phase gauge fixed), n = 3, 4, 5; 18 parameter points: the three added sides, the four corners, points at distance 1e−7 from each corner (resp. delta = 1e7), six interior points. Positive control outside the paper's range: delta = −1/2 (i.e. H+1 < 0), where the family has the explicit non-polygonal zero `(1, i, 0)/sqrt(2)` for n = 3 (equivalently x = (1, i, 0), H = −2, f_x = 5 on the unit circle) | 720/718/536 converged zeros, every one a regular n-gon; positive control: 73 of 80 converged zeros (n = 3, 4) are non-polygonal, so the search and the classifier do detect such zeros when they exist | float64, evidence only |
| `R3-nondeg-compact_sides.py` (17 s) | (V) closed forms of the pair kernels of S_inf and S_alpha against definition `eq:V`; `V_inf >= D_1 > 0` and `V_alpha > 0` on grids, n = 2..12; (J) direct SVD at the polygon for n = 12, 16, 24, 32, 48 at nine points of Q; (Z2) zero search on sides and corners only, n = 6, 7 | closed forms agree to 4e−15; `min V_inf/D_1 >= 1.000000`; `V_alpha > 0`; `sigma_min/sigma_max >= 0.34`; 96 and 92 converged zeros, all regular n-gons | float64 |

Two bugs occurred in my own test code while writing these scripts (an ill-conditioned float64 DFT comparison and
an uninitialised minimum); both were in the tests, are fixed, and are mentioned only for transparency.

## What I could not verify

1. **Theorem `thm:A`, Theorem `thm:B`, Proposition `prop:criterion`, Lemma `lem:convex`.** Theorem `thm:compact`
   is conditional on them (sides delta = 0 and eps = 0). I re-derived their proofs by hand and ran float checks
   (part V; zero searches on the sides for n <= 7), and found nothing wrong, but they are assigned to other
   referees and I did not test them adversarially.
2. **The constants.** `H_n`, `c_n`, `C_n` come from a compactness argument; there is nothing to compute, so the
   theorem itself cannot be tested numerically. The zero searches (n <= 5 in the interior, n <= 7 on the sides)
   only show that the compactified family behaves as described and that no non-polygonal zero was found at the
   sampled parameters; they are float evidence, not proof, and for these n the conjecture is anyway asserted in
   the literature.
3. **General n by machine.** The symbolic identities were machine-checked for n = 2..9 and the exact rank for
   n = 2..9 at finitely many rational parameter values. For general n and for all parameters the statements rest
   on the written proofs, which I checked by hand; the float checks for n up to 48 are consistent.
4. **Literature claims** quoted elsewhere in the paper (not used in Section 7) were not checked.
5. I did not examine how Section 9 uses `lem:nondeg` beyond the consistency remark (a) above.
