# New proof ideas (all n, points outside the disk)

Labels as in README: PROVED / MACHINE-CHECKED / NUMERICAL EVIDENCE / CONJECTURED / FAILED.
No gap found in the README brief. **No proof of the conjecture for all n was found.** What follows is a short list
of true lemmas, one new reduction (the "limit system at infinity"), and dead ends.
Code: `code/newideas_sinf.py`, `code/newideas_sinf_solve.py`, `code/newideas_checks.py`.
Notation: H = 0 unless stated, m = n-1, t_j = |x_j|^2, E_k = sum_j x_j^k p_k(t_j), p_k(t) = sum_b C(m,b)C(m,b+k) t^b
(palindromic, degree m-k; same as the README's p_k).

## 1. Main result: no partial escape to infinity, and the limit system S_inf (direction C)

**Definition (S_inf).** Points a_1..a_n in C satisfy S_inf if  sum_j a_j^k |a_j|^(2(m-k)) = 0 for k = 1..m.

**Lemma 1 (blow-up lemma). PROVED.** Fix H >= 0. Let x^(i) be solutions (distinct points) with
L_i = max_j |x^(i)_j| -> infinity. Then, along a subsequence, a^(i) = x^(i)/L_i converges to a limit a* such that
(i) a* satisfies S_inf, (ii) all a*_j are nonzero, (iii) all a*_j are distinct.
In words: if one point escapes to infinity then all n points escape, at the same rate, and stay separated at that scale.
There is no solution sequence with some points bounded and others escaping.

Proof. G_k(L^2 s)/L^(2(m-k)) is a polynomial in L^(-2) with constant term C(m,k) s^(m-k), so it converges to
C(m,k) s^(m-k) uniformly for s in [0,1]. Dividing E_k = 0 by L^(2m-k) and passing to a convergent subsequence
(|a_j| <= 1) gives (i). At least one |a*_j| = 1. Let b_1..b_q be the distinct nonzero values among the a*_j, with
multiplicities mu_i >= 1. Since a^k |a|^(2(m-k)) = |a|^(2m) (1/conj(a))^k, (i) reads
sum_i mu_i |b_i|^(2m) z_i^k = 0 (k = 1..m), with z_i = 1/conj(b_i) distinct and nonzero. If q <= m, the equations
k = 1..q form a system with matrix diag(z_i) times a Vandermonde matrix, which is invertible, forcing
mu_i |b_i|^(2m) = 0: contradiction. So q >= m+1 = n, hence q = n: all limits are nonzero and distinct. QED.
(Numerical check of the scaling limit, n = 3..8: relative deviation ~1e-7 at L = 1e4.)

**Lemma 2 (equivalent forms of S_inf, distinct nonzero points). PROVED; identities MACHINE-CHECKED symbolically n = 3..7.**
With Q(z) = prod (z - a_j), the following are equivalent:
 (a) S_inf;
 (b) sum_j conj(a_j)^m (z - a_j)^m is constant in z (a Waring-type relation among m-th powers of linear forms);
 (c) conj(a_j)^m Q'(a_j) = mu for all j (same mu; then mu = sum_j |a_j|^(2m));
 (d) z^m / Q(z) = (1/mu) sum_j |a_j|^(2m) / (z - a_j): the origin is an m-fold (totally degenerate) equilibrium
     point of the logarithmic potential of charges |a_j|^(2m) at a_j;
 (e) **z^m is the monic orthogonal polynomial of degree m for the uniform counting measure on {a_1..a_n}**,
     i.e. sum_j a_j^p conj(a_j)^m = 0 for p = 0..m-1 (the monomial z^m is orthogonal to all lower-degree polynomials
     in l^2 of the n points); equivalently sum_j |g(a_j)|^2 >= sum_j |a_j|^(2m) for every monic g of degree m;
 (f) with f(z) = sum_j |z - a_j|^(2m): all pure derivatives d^k f/dz^k (0) vanish, k = 1..m.
Proof sketch: (a)<=>(b)<=>(e)<=>(f) by reading off coefficients (coefficient of z^k in (b) is
C(m,k)(-1)^(m-k) sum_j a_j^(m-k) conj(a_j)^m). (b)<=>(c): the n+1 forms (z-a_j)^m and 1 span an (m+1)-dimensional
space with a single relation, sum_j (z-a_j)^m / Q'(a_j) = (-1)^m (Lagrange). (c)<=>(d): partial fractions.
Regular n-gons centred at 0 satisfy S_inf (Q = z^n - a).

**S_inf rigidity conjecture. CONJECTURED.** Distinct nonzero points satisfying S_inf form a regular n-gon centred at 0.
 - NUMERICAL EVIDENCE: n = 3..8, random starts with gauge a_1 = 1: 214, 120, 94, 82, 57, 21 converged runs, all
   regular polygons, no other distinct solution (`newideas_sinf_solve.py`).
 - n = 3: SKETCH ONLY, not claimed proved (three unit vectors with weights r^3, and their squares with weights r^2,
   must both balance; this reduces to comparing g(alpha) = cos(alpha) sin(alpha)^(1/3) at two angles, and one
   inequality there was checked only at sample points).
 - Equal moduli case: PROVED (then S_inf is p_1 = ... = p_m = 0).
 - Single-source Fejér test for S_inf: normalise the smallest-modulus node z_1 = 1/a_1 = 1 and use
   g(z) = 2/(m(m+1)) sum_{k=1}^m (m+1-k) z^k. S_inf follows for a given n if
   I(n): Re g(z) + |z|^(2m)/m >= 0 on |z| >= 1 with equality only at the nontrivial n-th roots of unity.
   PROVED: the radial derivative at z = e^(2 pi i/n) is 2 - 1/(m sin^2(pi/n)), so I(n) FAILS for every n >= 19
   (m sin^2(pi/n) < 1/2) — the same threshold as Shmalo's test and Khandhawit's directed test K.
   NUMERICAL EVIDENCE (grid, not certified): I(n) holds for n = 3..18, fails for n = 19..22.
   So S_inf is "the same difficulty at infinity": it inherits the obstruction, in a much cleaner system.
 - Link to the literature: if S_inf had a nondegenerate non-polygon solution, the implicit function theorem would
   give a counterexample to the conjecture with far-away points. So if Khandhawit's preprint is correct, S_inf has no
   nondegenerate non-polygon solution for n <= 606. (PROVED implication; premise is an unrefereed preprint.)

**Lemma 3 (rigidity at infinity). PROVED modulo README L2; MACHINE-CHECKED numerically n = 3..12.**
The Jacobian of S_inf at a regular polygon has corank exactly 2 (complex scaling). This is the r -> infinity limit of
L2: a_k -> m G_k, b_k -> (m-k) G_k, D_k -> G_k G_(n-k) (m^2 - (m-k)(k-1)) > 0.

**Theorem 4 (conditional a priori bound = step 3 of the continuation plan). PROVED conditional on S_inf rigidity for that n.**
If S_inf rigidity holds for n, then for every H_0 there is R = R(n, H_0) such that every solution with distinct points
and 0 <= H <= H_0 is either a regular polygon or has all |x_j| <= R.
Proof. In variables a = x/L, eps = 1/L^2 the system is polynomial in (a, conj a, eps, H eps) and reduces to S_inf at
eps = 0. By Lemma 3 and the implicit function theorem (uniform over the compact circle of normalised polygons), there
is a neighbourhood of the polygons and eps_0 > 0 such that for eps < eps_0 the only solutions in it are the 2-parameter
polygon family. A sequence of non-polygon solutions with L -> infinity would converge (Lemma 1) to a distinct nonzero
S_inf solution, i.e. a polygon by hypothesis, and so eventually lie in that neighbourhood: contradiction. QED.
The bound is not effective. By the numerics above it is supported for n = 3..8; by I(n) it would follow for n <= 18
once I(n) is certified.
Not covered: H -> infinity jointly with L -> infinity. With alpha = (H+1)/L^2 fixed the limit system is
S_alpha: sum_j a_j^k (alpha + |a_j|^2)^(m-k) = 0, i.e. sum_j (alpha + |a_j|^2 - conj(a_j) z)^m constant in z;
it interpolates between power sums (alpha = infinity, README L1) and S_inf (alpha = 0). Lemma 1's Vandermonde step
does not go through for alpha > 0 (the nodes conj(a)/(alpha+|a|^2) can coincide). OPEN.

**Why this is the most promising lead.** The hard case (points far outside) is now a self-contained statement about
a finite planar point set: "if z^(n-1) is an orthogonal polynomial for the counting measure on n points, the points
are a regular n-gon." It has more symmetry than the original (full complex scaling), no binomial polynomials p_k,
and connects to normal Hessenberg matrices / Krylov subspaces (T = diag(a_j) normal, T^m 1 orthogonal to
span{1, T1, .., T^(m-1) 1}) and to electrostatic equilibrium. I could not prove it for general n.

## 2. Direction B: Lorentzian / hyperbolic form

**Lemma 5. PROVED (from the README Lorentz form + zonal harmonics); NUMERICALLY CHECKED n = 3..7 on polygons inside and outside.**
If no x_j lies on the unit circle, put rho_j = |1 - t_j| and y_j = x_j (inside) or 1/conj(x_j) (outside), viewed in
the Poincaré disk. The condition is equivalent to: for every u in the hyperbolic plane,
  sum_j rho_j^m P_m(cosh d(u, y_j)) = c P_m(cosh d(u, 0)),   P_m = Legendre polynomial.
(h_u(v) = |v|^m P_m(<v,u>/|v|) is a wave-harmonic polynomial of degree m.) Fourier components in the angle of u give
E_k back: (1-t)^m P_m^k((1+t)/(1-t)) = ((m+k)!/m!) t^(k/2) p_k(t) (NUMERICAL: constant ratio equal to (m+k)!/m! for
m = 2,4,6, k = 1,2,m, at t = 0.2, 0.5, 0.9; not proved here, presumably the Jacobi form in Khandhawit Lemma 5.1). Consequence (one scalar identity):
  sum_{i,j} rho_i^m rho_j^m P_m(cosh d(y_i, y_j)) = c^2.
**Dead end (design-type rigidity). PROVED obstruction.** A Delsarte/linear-programming argument needs a positive
definite kernel. The invariant kernel P_m(<u,v>) on the hyperboloid has signature (1 + 2 floor(m/2), 2 ceil(m/2))
(weight-k components carry sign (-1)^k; numerically confirmed m = 2..7), because the spin-m representation of SO(1,2)
is not unitary. Also the condition is in one degree m only (a weighted "harmonic index m" design with a negative
centre mass), so there is no tower of degrees to exploit. No rigidity theorem of design type applies as is.

## 3. Direction E: inversion to a weighted in-disk problem

In y-variables all points are in the closed disk with weights w_j = 1 (inside) or |x_j|^(2m) (outside).
**Lemma 6. PROVED conditional on Khandhawit's Theorem 7.1 (kernel positivity by the minimum principle; not verified by me).**
Let j* be a point closest to the circle in the sense that |y_j| is maximal. Then
  n p_0(t_{j*}) <= sum_j p_0(t_j),   with equality iff the configuration is a regular polygon.
(The minimum-principle identity is linear in the weights; the extremal point contributes n w p_0, all others >= 0.)
Corollary: this reproves the in-disk theorem (if j* is inside, some point must be outside) but says nothing when
j* is an outside point: the inequality is then automatically true.
**Why it stalls. FAILED as a route to all n.** After inversion the largest weights sit at the smallest |y|, but the
maximum-principle kernel is only controlled inward from the test radius. Testing from the point of largest weight
outward is exactly the directed test, which fails from n = 19 (derivative computation above). Any single-source
argument dies here; one needs a genuinely multi-point inequality.

## 4. Direction A: polynomial identity, Waring, apolarity

 - PROVED / MACHINE-CHECKED (n = 3..7 on polygons): F(x_i) = c x_i^m reads
   sum_{j != i} [(x_i - x_j)(1 - conj(x_j) x_i)]^m = c x_i^m, and the i-th term vanishes to order m at x_i and at
   1/conj(x_i). This is only a restatement (F - c z^m + q_i^m = sum_{j != i} q_j^m), no new equation.
 - PROVED: the m+2 ternary forms l_j^m, X^m are linearly independent unless all x_j lie on one line through 0, and
   that case has no solutions (E_m or E_(m-1) is then a sum of positive terms). So T = sum l_j^m - c X^m is a nonzero
   multiple Q·R of the conic, deg R = m-2.
 - FAILED: Sylvester/Kruskal-type uniqueness of the decomposition of T cannot force the configuration, because T is
   not given: R depends on the configuration (it already varies along the polygon family). The real question is which
   elements of the ideal (Q) in degree m have rank <= m+2 with one summand at the pole; I found no handle. The
   Wronskian of the m+2 powers did not factor usefully.
 - The S_inf form (b) is the binary (one variable less) version of this Waring statement and is where the
   Waring viewpoint is actually clean: the relation among (z-a_j)^m and 1 is unique, giving (c) directly.

## 5. Direction D: variational / index structure

FAILED so far. The system is the zero set of the variance of f on the circle (a minimum, not a nondegenerate critical
equation), so no Morse index. For S_inf, form (e) is a least-squares optimality condition (z^m minimises
sum |g(a_j)|^2 over monic g), but it is convex in g, hence equivalent to the equations and gives no sign. The maps
involved are not holomorphic, so local degrees can have both signs and a degree count does not give uniqueness without
an extra positivity input. The only sign information I have is at polygons (L2 and Lemma 3: D_k > 0).

## 6. Suggested next steps
1. Attack S_inf rigidity for all n (statement (e)); try multi-point tests there first, since it is the cleanest model
   of the n >= 607 obstruction. Certify I(n) for n <= 18 with interval arithmetic to make Theorem 4 unconditional there.
2. Check whether Khandhawit's paired test, specialised to S_inf, still fails at n = 607 (his Section 3.2 / App. C.5
   take R -> infinity limits of the tests, but the paper does not contain the limit system or Lemma 1).
3. Extend Lemma 1 to the joint regime H -> infinity (system S_alpha).
4. Formalise Lemma 1 in Lean: it is elementary (uniform polynomial limit + Vandermonde).
