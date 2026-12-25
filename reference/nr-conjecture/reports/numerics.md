# Numerics: the full solution set, coincident points, the H-homotopy, index candidates, weighted variants

Author: numerics agent, 24 Dec 2026. Code: `code/nrlib.py` (library), `multistart.py`, `multiset.py`, `limits.py`,
`folds.py`, `index.py`, `weights.py`, `weights2.py`, `negH.py`, `verify_mp.py`, `dk.py`, `t0.py`.
Labels follow the README: PROVED / MACHINE-CHECKED / NUMERICAL EVIDENCE / CONJECTURED / FAILED.

## 0. Gaps or errors in the brief (read first)

1. **The "coincident-point solutions for n = 4, 5" in the brief do not exist** (NUMERICAL EVIDENCE, section 2). They were
   artefacts of a residual test that was not scale-aware. With the normalised residual below, the best a
   coincident configuration achieves is max_k |rho_k| >= 0.19 for every multiplicity pattern, n = 4..8.
2. **L1 is a statement at the wrong scale for the continuation.** As H -> infinity the power-sum system is the limit only for
   bounded x. At the natural scale x = sqrt(H) xi the limit is a different system (PROVED, one-line expansion, section 3.1):
   `Sigma_1:  sum_j xi_j^k (1 + |xi_j|^2)^(m-k) = 0,  k = 1..m`,
   and for |x| >> sqrt(1+H) it is the scale-invariant `Sigma_0: sum_j xi_j^k |xi_j|^(2(m-k)) = 0`. A continuation
   argument starting "at H = infinity" has to start from Sigma_1 (and control Sigma_0), not from the power sums alone.
   Numerically both have only polygon solutions (section 3.1), but that is not proved here.
3. Nothing found contradicts the equations in the brief: E_k was checked against an FFT of f on the circle to 1e-12
   relative for n = 4, 6, 8, H = 0 and 0.7 (`t0.py`), and the analytic Jacobian against finite differences to 1e-10.

## 1. Solver and the scale-aware residual

`rho_k = E_k / S_k`, `S_k = sum_j |x_j|^k G_k(|x_j|^2)`, so |rho_k| <= 1 and rho_k = 0 iff E_k = 0. This removes the
growth of the coefficients with n and with |x|, and makes "escape to infinity" and "collapse to 0" visible as what they
are (residual stays O(1)). Least squares (scipy TRF, exact Jacobian of rho) from 8 families of starts: log-uniform radii
in [0.05, 20], all outside (radii in [1.02, 10]), all inside, mixed inside/outside, near the circle, clustered
(2-3 points within 1e-4..1e-1 of each other), strongly perturbed polygons, Gaussian. A run counts as a solution only if
max_k |rho_k| < 1e-9; selected solutions were then polished in mpmath at 60 digits (`verify_mp.py`).

## 2. Solutions at H = 0, n = 4..8 (NUMERICAL EVIDENCE)

| n | starts | converged (res < 1e-9) | of which regular n-gon | non-polygon, distinct points | coincident points | stalled (res > 0.2) |
|---|---|---|---|---|---|---|
| 4 | 4000 | 4000 | 4000 | 0 | 0 | 0 |
| 5 | 3000 | 2990 | 2990 | 0 | 0 | 10 |
| 6 | 2400 | 2373 | 2373 | 0 | 0 | 27 |
| 7 | 1600 | 1565 | 1565 | 0 | 0 | 35 |
| 8 | 1200 | 1156 | 1156 | 0 | 0 | 33 (+11 numerical overflows) |

- Every converged run is a regular n-gon centred at 0. Radii found range from 0.14 to 8e4; about 80% of the polygons
  found lie outside the unit circle (e.g. n = 4: 3311 of 3999 with r > 1), so the region not covered by the published
  proofs was sampled heavily. Runs first classified "escape" (|x| > 1e3) were all large polygons.
- 25 solutions (5 per n, smallest/median/largest radius) polished to 60 digits: scale-aware residual <= 2e-58, direct
  non-constancy of f on 64 points of the circle <= 2e-58, deviation from a regular polygon <= 5e-58.
- Every stalled run sits at infinity (|x| up to 1e10) with residual in a small discrete set of values
  (0.264, 0.327, 0.453, 0.612, 0.638, 0.753, ...): these are non-zero critical points of the residual of the
  scale-invariant system Sigma_0, not solutions. The smallest stalled residual seen for any n is 0.22.
- No run stalled at a finite configuration with small residual: in the sampled region the residual has no
  spurious local minima other than at infinity (for n = 4, none at all in 4000 runs).

**No counterexample candidate was found.**

### 2.1 Coincident points (multisets)

`multiset.py`: for every partition mu of n with fewer than n parts (all 3 + 5 + 9 + 13 + 20 patterns for n = 4..8; 300
starts per pattern for n <= 6, 120 for n = 7, 60 for n = 8), least squares on the overdetermined weighted system
`sum_i mu_i y_i^k G_k = 0`. Result: **no zero of the residual for any pattern** (NUMERICAL EVIDENCE). Minimum residual:

| pattern | n=4 | n=5 | n=6 | n=7 | n=8 |
|---|---|---|---|---|---|
| one double point (2,1,...,1) | 0.418 | 0.320 | 0.258 | 0.216 | 0.186 |
| two distinct points (a,b) | 0.798 | 0.873 | 0.917 | 0.938 | 0.953 |
| all other patterns with >= 3 distinct points | (none) | >= 0.624 | >= 0.383 | >= 0.240 | >= 0.231 |

The same minima occur at H = 1 for n = 4, 5 (identical minima 0.418 / 0.320 for the double point).
For the double-point pattern the minimising configurations are at infinity (n = 4: radii ~6e4 in ratio 1 : 1.172 : 1.172,
angles 0, ±0.4504 pi) — again a critical point of the scale-invariant system. So the coincident stratum is separated
from the solution set by a residual gap, which decreases slowly with n (0.42, 0.32, 0.26, 0.22, 0.19).

Structure/dimension. Since no coincident solutions exist in the sample, there is no structure to describe. What can be
said (PROVED, elementary):
- (a) Two-point multisets never solve the system for n >= 3: E_1 = 0 forces y_1/y_2 < 0, then E_2 = 0 is impossible
  because all G_k > 0 (and a point at 0 contributes nothing).
- (b) Dimension count: a multiset with p distinct points has 2p - 1 real unknowns mod rotation against 2n - 2 real
  equations, so every coincident stratum is overdetermined by at least 1. Inside the class of configurations symmetric
  about a line, a real double point gives a square system (n - 1 unknowns, n - 1 equations).
- (c) If a mirror-symmetric solution with one real double point a = a existed and its (n-1) x (n-1) symmetric Jacobian
  were non-singular, the implicit function theorem (the two columns for the double point coincide, the kernel is
  e_1 - e_2) would give a curve of solutions with a split into two distinct real points a ± eps: a non-polygon solution
  with distinct points. So, for n <= 606 (where the conjecture is known from the preprints), such a double-point solution
  cannot exist non-degenerately. This is the precise sense in which coincident solutions and counterexamples are linked.

## 3. The H-homotopy, n = 4, 5, 6 (NUMERICAL EVIDENCE)

`multistart.py` at H = 100, 10, 3, 1, 0.3, 0.1, 0.01 (800 starts each; half of the starts rescaled by sqrt(1+H);
500 starts for n = 6, H = 0.01, which had to be rerun after the sweep hit its time limit):

- n = 4: all 5600 runs converged: 5595 polygons, plus 5 with |x| > 1e3 (at H = 0 every such run was checked to be a
  large polygon; in the sweep these 5 were not checked individually).
- n = 5: every converged run is a polygon; 1-2 stalls per H value, all at infinity with residual 0.327 or 0.638.
- n = 6: every converged run is a polygon; 3-7 stalls per H value, at infinity, residual >= 0.264.
- No non-polygon branch with distinct points at any sampled H; no coincident solutions at any sampled H; nothing with
  small residual at large radius (nothing "coming in from infinity"): the smallest residual of any run at infinity is
  0.26, independent of H (the same critical values as at H = 0, as expected since Sigma_0 does not depend on H).

### 3.1 Limiting systems (the two ends of the homotopy)

Expansion (PROVED): with t = H tau, `G_k = C(m,k) H^(m-k) (1+tau)^(m-k) (1 + O(1/H))`, hence E_k -> Sigma_1 at scale
sqrt(H). Reformulation (PROVED): with u_j = xi_j/(1+|xi_j|^2) (half the horizontal coordinate of the stereographic image
of xi_j) and W_j = (1+|xi_j|^2)^m, Sigma_1 says the weighted power sums sum W_j u_j^k vanish for k = 1..n-1. By the
Vandermonde determinant this forces the u_j to be pairwise distinct and non-zero, and
`u_j P'(u_j) (1+|xi_j|^2)^m = c` for all j, where P(z) = prod (z - u_i). (Note u is 2-to-1: xi and 1/conj(xi) have the
same u, so distinct points can have equal u; the Vandermonde argument excludes that.)
Whether this forces a polygon is not proved here. Numerically (`limits.py`): 

| system | n=4 | n=5 | n=6 | n=8 |
|---|---|---|---|---|
| Sigma_1 (c=1) | 597/600 polygon, 3 stalled (res >= 0.57) | 382/400, stalls >= 0.26 | 361/400 (+139/160), stalls >= 0.23 | 209/250, rest stalled |
| Sigma_0 (c=0) | 396/400 polygon, stalls >= 0.39 | 380/400, stalls >= 0.26 | 343/400 (+133/160), stalls >= 0.22 | 173/250, rest stalled |

All converged runs are polygons. (For n = 8 the smallest stalled residual was not recorded.)

### 3.2 Fold / birth detector

A new solution component appearing as H decreases must pass through a solution where the x-Jacobian loses rank
(rank < 2n-2). `folds.py` solves the augmented system `rho(x,H) = 0, (J_x diag|x|)^T u = 0, |u| = 1` in (x, H, u)
by least squares (columns scaled by |x_j| so that the trivial 1/r decay of the Jacobian at infinity is not mistaken
for a singularity — the first version had that bug and drifted to r ~ 1e8 along the polygon family).

- H >= 0 enforced (H = h^2): n = 4 (150 starts), n = 5 (100 starts), n = 6 (110 starts): 0 singular solutions.
  The best non-converged runs collapse to x -> 0 with residual 0.16-0.19.
- Validation that the detector can find singular solutions when they exist: with H free and started in [-30, 0],
  n = 4, 120 starts gave 85 singular solutions, all with H < -2.3: 11 polygons on the degenerate locus H = -(1+r^2)
  (where A = H+1+t = 0), 57 non-polygon configurations with distinct points, 17 with coincident points or a point at 0.
- `dk.py`: the determinants D_k of L2 have no zero for H in (-(1+t), 2] at r = 0.5, 1, 2, n = 4, 5, 6: the polygon
  branch stays non-degenerate even for negative H down to the locus A = 0.

So: no fold births for H >= 0 in the sample; the method is not blind, since it does find them for H < -1.

## 4. Index / Lyapunov candidates (NUMERICAL EVIDENCE; sampled, not exhaustive)

`index.py`: d(x) = det of the 2n x 2n matrix [J_rho ; rotation tangent ; radial direction] with rows normalised
(d in [-1,1]); sigma = smallest/largest singular value of J_rho. d is invariant under relabelling and reflection.

- On polygons d has one sign for all radii 0.05..300 (sign (-1)^n in my row ordering), |d| between 0.26 and 1, and
  sigma between 0.2 and 0.57 (n = 4, 5, 6; H = 0 and 1): uniformly non-degenerate, consistent with L2.
- d is **not** of constant sign on configuration space: 17-25% of random configurations have the opposite sign
  (n = 4: 17%, n = 5, H = 1: 21%, n = 6: 25%), and |d| gets as small as 1e-23..1e-56 at residual > 0.3.
- Binned by residual along truncated solves: for max|rho| <= 0.3 the sign always equals the polygon sign
  (n = 4: 249 points, n = 5 at H = 1: 150, n = 6: 102) and for max|rho| <= 0.1, |d| >= 0.24, sigma >= 0.30.
  The smallest residual at which the opposite sign occurred was 0.67 (n = 4), 0.64 (n = 5), 0.40 (n = 6).
- Honest reading: this is what one sees if all near-solutions are near polygons; it does not by itself give an index
  argument, because the sign does change on the non-solution region and an index argument needs control there.
- The scale-aware residual itself behaves like a Lyapunov function in the sample: least squares from 12 200 starts
  (H = 0) never stopped at a finite non-solution; the only other critical values are at infinity (>= 0.22). A proof that
  rho has no finite non-polygon critical point with distinct points would imply the conjecture; I have no such proof.
- A second candidate invariant, from section 5: the number of solutions with x_1 = s prescribed is (n-1)! for every
  positive weight vector tried. That is the behaviour of a topological degree, and suggests proving the conjecture as
  "degree = (n-1)!, each polygon counts +1" in the larger weighted family, where the solutions are non-degenerate.

## 5. Weakening / strengthening the hypothesis

1. **Positive weights, n points** (`weights.py`, `weights2.py`; NUMERICAL EVIDENCE). For sum_j w_j |z - x_j|^(2m) with
   fixed w_j > 0 the solution set is again 2-dimensional (rotation + one parameter), full-rank Jacobian, and consists of
   non-polygon "weighted polygons" (radius spread up to 84% for weights of ratio ~7). With rotation fixed by x_1 = s > 0:
   n = 4, 100 starts for each of 9 random weight vectors (max/min weight ratio 1.5 to 2672; s = 0.5, 1, 2.5): exactly
   6 = (n-1)! solutions every time, smallest relative singular value >= 0.27. (A first pass with 30 starts found 5 twice
   and 6 seven times; with 100 starts it was 6 in all 9, so the 5s were undersampling, though those two weight vectors
   were not themselves rerun.) n = 5, 40 starts: 18-22 distinct solutions, never more than 24 = (n-1)!.
   So the unweighted conjecture looks like the w = (1,...,1) slice of a rigid weighted statement.
   Fold detector with the weight w_1 as the parameter (n = 4, H = 0, 120 starts, w_1 started in [0.2, 4]): no singular
   solution with w_1 > 0 (one degenerate hit at w_1 = -1 with two points at 0 and a coincident pair; best residual
   for w_1 >= 0 is 0.17). So no folds were seen along weight homotopies either.
2. **Fewer than n points with free positive weights** (n = 4: 3 points, weights free, 120 starts): no solution, best
   non-degenerate residual 0.41. CONJECTURED: no positive combination of at most n-1 terms |z - x_j|^(2(n-1)) is
   constant on the circle. If true this removes the coincident stratum (step 4 of the plan) in one stroke, since a
   multiset is an integer-weighted configuration with fewer points. The n = 5 run of this test did not finish in its
   time limit. Caveat from memory, not checked: Reznick's work on linear dependence among powers of quadratic forms
   has complex dependencies among few m-th powers, so any proof must use positivity/reality.
3. **Exponent one lower is false** (PROVED, trivial): with exponent n-2 and n points, a regular (n-1)-gon together with
   the origin is a non-polygon solution with distinct points. So the exponent m = n-1 is sharp.
4. **H < 0.** For -1 < H < 0 only polygons were found (n = 4: H = -0.25, -0.5, -0.9, -0.99, 60-80 starts each; n = 5:
   H = -0.5, -0.9, 50 starts each) — NUMERICAL EVIDENCE that the statement extends to H > -1.
   **For H < -1 the statement is false** (verified to 50 digits, `negH.py`): e.g. n = 4, H = -3/2, four distinct collinear
   points
   x_1 = -0.74973955960510685890786606711983 - 0.14181557123828624297867912892638 i,
   x_2 =  0.72517414398702050616934299103339 + 0.13716894641510130272066631976074 i,
   x_3 = -0.21513667029890309958591131337532 - 0.040693770792635623502515326859186 i,
   x_4 =  0.36850186766356182516706400810552 + 0.069703275218142053223585427013614 i,
   scale-aware residual 5.6e-47, |max f - min f|/max|f| on the circle 9.5e-45. Also n = 5, H = -1.2 (a non-symmetric
   5-point solution, residual 2.3e-51, listed by `python3 negH.py 5 50 2 -1.2`), and n = 4 at H = -1.02, -1.1, -1.25,
   -2, -3. At H = -1.02, 36 of 80 starts ended on non-polygon solutions; at H = -0.99, none. **This is not a
   counterexample to the conjecture** (which has H >= 0); it shows the threshold is H = -1 (where H + 1 changes sign),
   and that the solver does find non-polygon solutions when they exist.
   (For odd m and H < -1 there is also a trivial family: antipodal pairs on |x|^2 = -(1+H) give f identically 0.)

## 6. What this means for the continuation plan

- Step 3 (a priori bounds): supported. Nothing approaches the solution set from infinity; the system at infinity
  (Sigma_0) has only polygon zeros in the sample, and its other critical values are >= 0.22.
- Step 4 (collisions): supported, and stronger than expected: there are no coincident solutions at all for n = 4..8,
  with a residual gap >= 0.19. The clean route is item 5.2 (no positive-weight solutions with fewer than n points).
- Step 5 (folds): no singular solution with H >= 0 found (n = 4, 6), by a detector that does find them for H < -1.
  The candidate mechanism for a proof is a degree count in the weighted family (items 4 and 5.1), not the sign of d(x)
  on configuration space, which is not constant.
- Caution on scope: everything in sections 2-5 is sampling for n <= 8 (homotopy: n <= 6). The open range is n >= 607,
  far from anything computed here; the residual gaps shrink with n. No statement here is a proof of the conjecture.

## 7. Not done / limitations

- No certified (interval or algebraic) enumeration of all real solutions; "ALL solutions" is multi-start evidence only.
- The machine was shared and heavily loaded; several runs hit their time limits and were stopped: the H-sweep (one entry
  rerun with fewer starts), weights (B) for n = 5, and the first fold-detector runs (rerun with
  fewer starts; those reruns are what is reported). These are reported above as missing, not as negative results.
- Mixed-scale asymptotics (some points at infinity, others finite) were only probed through the log-uniform starts.
