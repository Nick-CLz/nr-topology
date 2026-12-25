# Nikolov–Rafailov conjecture — shared project brief

Read this whole file before doing anything. Write your results to `reports/<your-topic>.md`
and any code to `code/`. Do not edit other agents' report files.

## Honesty rules (binding)
- Never claim something is proved unless you have a complete argument written out, or a
  machine check (Lean compiles with no `sorry`, or exact rational/interval arithmetic).
- Label every claim as one of: PROVED (full argument), MACHINE-CHECKED, NUMERICAL EVIDENCE, CONJECTURED, FAILED.
- A clear negative result ("this approach fails because ...") is a valued outcome. Report it.
- If you find a gap or error in this brief, say so at the top of your report.

## The conjecture
Let n >= 3, m = n-1, and x_1..x_n distinct points of C. Suppose
  f(z) = sum_j |z - x_j|^(2m)  is constant on the unit circle |z| = 1.
Conjecture (Nikolov–Rafailov 2012, arXiv:1211.2975, Conjecture 1): the x_j are the vertices of a
regular n-gon centred at 0.
Shifted version (Bosuwan): same with sum_j (H + |z - x_j|^2)^m, H >= 0 (testing circle at height sqrt(H)).

## Status of the literature (checked 24 Dec 2026)
- Bosuwan–Ruengrot, ScienceAsia 43 (2017) 267–274: Fourier characterization; equal-radius case; partial n=4 and prime n.
- Y. Shmalo, Zenodo 10.5281/zenodo.24787840 (3 Dec 2026, preprint): n <= 18 (with H >= 0); all n if all points in the
  closed disc of radius sqrt(R^2+H) (maximum principle). Their positivity test fails for n >= 19.
  Code: github.com/yspennstate/circle-distance-power-sums
- T. Khandhawit, arXiv:2612.15239 (10 Dec 2026, preprint): 3 <= n <= 606 via two Fejér tests per pair of points and a
  certified matrix positivity criterion; all n if points in the closed testing disk (minimum principle).
  Criteria first fail at n = 607. OPEN: n >= 607 with some points outside the disk.
Neither preprint is peer reviewed. Goal of this project: the conjecture for ALL n, or the strongest honest partial result.

## Equations (verified numerically to 57 digits against a second formula)
On |z|=1: |z-x|^2 + H = A - conj(x) z - x/z with A = H + 1 + t, t = |x|^2. Expanding the m-th power, the
Fourier coefficient conditions are, for k = 1..m:
  E_k := sum_j x_j^k G_k(|x_j|^2) = 0,
  G_k(t) = sum_{b=0}^{floor((m-k)/2)} m!/((b+k)! b! (m-2b-k)!) t^b (H+1+t)^(m-2b-k).
At H = 0 this equals p_k(t) = sum_b C(m,b+k) C(m,b) t^(m-b-k). Note G_m = 1, all G_k > 0, G_k' >= 0.
Equivalent polynomial identity (H=0): sum_j (z-x_j)^m (1 - conj(x_j) z)^m = c z^m for all z in C.
Counting: 2n real unknowns, 2(n-1) real equations, rotation symmetry; polygons form the expected 2-dim family (radius, rotation).

## What this project has so far
L1 (claimed PROVED, needs careful write-up): as H -> infinity the system degenerates to power sums
   p_1 = ... = p_{n-1} = 0 (leading term of E_k is C(m,k) H^(m-k) sum_j x_j^k), whose solutions are exactly
   regular n-gons centred at 0 (Newton identities: prod (z - x_j) = z^n - a) or all points at 0.
   CAUTION: this is a statement about the limiting system, not yet about large finite H.
L2 (claimed PROVED, formula machine-checked numerically for n = 3..12): infinitesimal rigidity for all n, r > 0, H >= 0.
   At x_j = r w^j (w = e^{2 pi i/n}), perturb x_j -> x_j (1 + eps_j), eps_j = sum_l e_l w^{jl}. Then
   dE_k = n r^k [ a_k e_{-k} + b_k conj(e_k) ],  a_k = k G_k + t G_k',  b_k = t G_k'  (t = r^2).
   Pairing equations k and n-k gives 2x2 blocks with determinant
   D_k = a_k a_{n-k} - b_k b_{n-k} = k(n-k) G_k G_{n-k} + k t G_k G_{n-k}' + (n-k) t G_{n-k} G_k' > 0.
   So the Jacobian has corank exactly 2 (radius + rotation): no other solution family meets the polygon family.
   Unknown whether L2 is already in the two preprints.
Numerics (NUMERICAL EVIDENCE): n = 3..6, H = 0, hundreds of random starts: every solution with distinct points and
   bounded radius is a regular polygon. Solutions with coincident points appeared to exist for n = 4, 5 (not yet verified).
   Earlier loose runs produced spurious "solutions" escaping to infinity or collapsing to 0: always check scale-aware residuals.

## Useful structure
- Inversion: a point x with |x| > 1 behaves like 1/conj(x) with weight |x|^(2m) (H = 0).
- Lorentz form: v_j = (1 + |x_j|^2, 2 x_j) in R^{1,2} is future timelike/null with Minkowski norm |1 - |x_j|^2|, and
  |z - x_j|^2 = <v_j, n(z)> for the null vector n(z) = (1, z). The condition is equivalent to:
  sum_j h(v_j) = c h(e_0) for every homogeneous degree-m polynomial h with box h = 0 (wave-harmonic), dim 2m+1.
  Also equivalent: m-th powers of the m+2 binary quadratic forms q_j(s,t) = (s - x_j t)(conj(x_j) s - t) and st are
  linearly dependent in a prescribed way.
- Continuation plan in H from infinity to 0: need (3) a priori bounds (no escape to infinity), (4) control of collisions
  (coincident points), (5) exclude solution pairs born at folds — needs an index/positivity argument. (5) is the crux.

## Environment
Linux container, Python 3 with numpy/scipy/sympy/mpmath (pip install --break-system-packages for more).
Network: package registries and GitHub only from the shell; use WebFetch/WebSearch tools for papers
(arxiv.org/abs/2612.15239, arxiv.org/pdf/2612.15239, zenodo.org/records/24787840). Existing scripts are in code/.

## Corrections after referee pass (24 Dec 2026) — see reports/L1-L2-note.md
- L2 is PROVED for all n >= 3, r > 0, H >= 0 (exact check n = 3..8): full row rank 2n-2, kernel = radius + rotation.
- L1 holds only on bounded sets: for each n there is c_0(n) > 0 with: max|x_j| <= c_0 sqrt(1+H) implies all-zero or regular n-gon.
  On the natural scale x = sqrt(1+H) y the large-H limit system is sum_j y_j^k (1+|y_j|^2)^(m-k) = 0, NOT the power sums. Unclassified.
- The r -> infinity end of the polygon family is not controlled. An a priori bound is the missing piece.
- Shmalo Thm 1.1(b) hypothesis is weaker than "all points in the disc": |x_j| * max_i |x_i| <= R^2 + H for every non-outermost point.
  Shmalo Thm 1.3 is a quantitative stability theorem (n <= 18 or under that hypothesis).
