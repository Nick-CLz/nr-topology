# Referee note on L1 and L2: the Fourier system, rigidity at the polygon, and the large-H / small-scale regime

Code for every MACHINE-CHECKED item: `code/l1l2_check.py` (sympy, exact arithmetic, about 1 minute).
Labels follow the README: PROVED, MACHINE-CHECKED, NUMERICAL EVIDENCE, CONJECTURED, FAILED.
One extra label is used for things I only read: LITERATURE (stated in an unrefereed preprint, not re-proved here).

## 0. Errors, gaps and corrections to the brief

1. **L1 is only a statement about bounded configurations (gap, matters for the continuation plan).**
   "The leading term of E_k is C(m,k) H^(m-k) sum_j x_j^k" is true only when |x_j|^2 = o(H). On the natural
   scale x = sqrt(1+H) y the limit of the system as H -> infinity is NOT the power-sum system; it is
   `S_inf: sum_j y_j^k (1 + |y_j|^2)^(m-k) = 0, k = 1..m` (Section 3.4, MACHINE-CHECKED). So "start the
   continuation at H = infinity where everything is a polygon" is justified only inside a ball
   |x_j| <= c sqrt(1+H) with small c. Outside it, the H = infinity problem is itself unsolved here.
2. **The literature summary understates Shmalo's result.** Theorem 1.1(b) of the Shmalo preprint (read from the
   paper source in the author's GitHub repo) does not need all points in the disc of radius sqrt(R^2+H). The
   hypothesis is: every point with |x_j| < b satisfies |x_j| b <= R^2 + H, where b = max_j |x_j|. This is weaker.
   The open region for n >= 19 is therefore: some non-outermost point with |x_j| b > R^2 + H.
3. **The brief omits that Shmalo has a quantitative stability theorem (Theorem 1.3)**, valid for n <= 18 or under
   the hypothesis in item 2. It overlaps with L2 (Section 4). The brief's "unknown whether L2 is in the preprints"
   is answered there: L2 is not stated in either, but part of it follows from Shmalo's Theorem 1.3.
4. **L1 for large finite H in a bounded set is already implied by item 2** (for distinct points, with the explicit
   threshold H >= M^2 - 1). My independent proof (Theorem 3.3) is non-effective; what it adds is that it does not
   assume the points are distinct, and it does not depend on an unrefereed preprint.
5. **"No other solution family meets the polygon family" (L2) needs a qualifier.** It is correct at every polygon
   of radius r in (0, infinity). It says nothing at the two ends of the family. The end r -> 0 is closed in this
   note (Theorem 3.3). The end r -> infinity is NOT covered (Section 2.4).
6. **"Corank exactly 2" is loose wording.** The real Jacobian is a (2n-2) x 2n matrix. The correct statement is:
   it has full row rank 2n-2, and its kernel is exactly the 2-dimensional tangent space of the polygon family.
7. Minor, not errors. (i) The H = 0 formula p_k(t) = sum_b C(m,b+k) C(m,b) t^(m-b-k) needs the range
   b = 0..m-k; it equals the more natural sum_b C(m,b+k) C(m,b) t^b because the coefficients are palindromic
   (MACHINE-CHECKED). (ii) "G_k' >= 0" can be sharpened: G_k' > 0 for k <= m-1 and G_m' = 0. (iii) All of L2 holds
   for H > -1, not only H >= 0. (iv) The system is symmetric in the x_j, so "the polygon" means any ordering of
   its vertices.

No error was found in the formulas for E_k, G_k, dE_k, a_k, b_k or D_k.

## 1. The Fourier equations

Notation: n >= 3, m = n-1, H >= 0, x_1..x_n in C (not assumed distinct unless said), t_j = |x_j|^2,
f(z) = sum_j (H + |z - x_j|^2)^m.

**Proposition 1.1 (PROVED; MACHINE-CHECKED symbolically for n = 3..7).** f is constant on |z| = 1 if and only if
E_k = 0 for k = 1..m, where

    E_k = sum_j x_j^k G_k(t_j),
    G_k(t) = sum_{b=0}^{floor((m-k)/2)}  m! / ((b+k)! b! (m-2b-k)!) * t^b (H+1+t)^(m-2b-k).

Proof. On |z| = 1 we have conj(z) = 1/z, so H + |z-x|^2 = A - conj(x) z - x/z with A = H+1+t. Expand the m-th
power by the multinomial theorem. A term with b factors -conj(x) z, c factors -x/z and m-b-c factors A contributes
to z^(b-c). The coefficient of z^(-k), k >= 0, collects c = b+k:

    sum_b m!/(b! (b+k)! (m-2b-k)!) (-1)^(2b+k) conj(x)^b x^(b+k) A^(m-2b-k) = (-1)^k x^k G_k(t).

So the coefficient of z^(-k) in f is (-1)^k E_k. Since f is real on the circle, the coefficient of z^k is the
complex conjugate. f is a trigonometric polynomial of degree <= m, so it is constant iff E_k = 0 for k = 1..m. QED

**Facts 1.2 (PROVED; MACHINE-CHECKED).**
- G_m = 1.
- G_k is a polynomial in t and u = H+1 with nonnegative coefficients, and its b = 0 term is C(m,k) (u+t)^(m-k).
  Hence for t >= 0, H >= 0: G_k >= C(m,k) > 0, G_k' >= 0, and G_k' > 0 when k <= m-1.
- At H = 0: A - conj(x) z - x/z = (1 - conj(x) z)(1 - x/z), so G_k(t) = sum_b C(m,b) C(m,b+k) t^b, and
  z^m f(z) = sum_j (z - x_j)^m (1 - conj(x_j) z)^m. The identity "= c z^m for all z in C" follows.

## 2. L2: rigidity at the regular polygon

Let w = exp(2 pi i/n), r > 0, t = r^2, and x_j = r w^j, j = 0..n-1. This is a solution: |x_j| is constant, so
E_k = r^k G_k(t) sum_j w^(jk) = 0 for 1 <= k <= n-1.

### 2.1 The perturbation computation (PROVED; MACHINE-CHECKED exactly for n = 3..8)

Since x_j != 0, the map eps -> (x_j (1 + eps_j))_j is a real-linear isomorphism of C^n, so we may use
eps = (eps_0..eps_{n-1}) as coordinates for the perturbation. To first order

    d(x_j^k) = k x_j^k eps_j,      d(t_j) = t (eps_j + conj(eps_j)),

so

    dE_k = r^k sum_j w^(jk) [ (k G_k + t G_k') eps_j + t G_k' conj(eps_j) ].

Write eps_j = sum_{l=0}^{n-1} e_l w^(jl) (discrete Fourier transform, a linear isomorphism of C^n). Then
sum_j w^(jk) eps_j = n e_{-k} and sum_j w^(jk) conj(eps_j) = n conj(e_k), indices mod n. Therefore

    dE_k = n r^k [ a_k e_{-k} + b_k conj(e_k) ],   a_k = k G_k + t G_k',   b_k = t G_k',   k = 1..n-1.      (2.1)

This agrees with the brief.

### 2.2 Decoupling and the determinant (PROVED)

The unknown e_0 does not appear in (2.1). For k in 1..n-1 put k' = n-k. Equation k involves e_{k'} and conj(e_k);
the conjugate of equation k' involves conj(e_k) and e_{k'}:

    dE_k           / (n r^k)   =  a_k  e_{k'}  +  b_k  conj(e_k)
    conj(dE_{k'})  / (n r^k')  =  b_{k'} e_{k'} +  a_{k'} conj(e_k)

(a, b are real). So the linearised system splits into independent blocks, one for each unordered pair {k, n-k}.

- Case k != n-k. Two complex equations in the two complex unknowns (e_{k'}, conj(e_k)), complex-linear, with matrix
  [[a_k, b_k], [b_{k'}, a_{k'}]] and determinant D_k = a_k a_{k'} - b_k b_{k'}.
- Case k = n/2 (n even). One complex equation a e + b conj(e) = 0 in the one complex unknown e = e_{n/2}. As a real
  2x2 system in (Re e, Im e) it is diag(a+b, a-b), with determinant a^2 - b^2. This is again D_k with k' = k.

Positivity: by Facts 1.2, a_k - b_k = k G_k > 0 and b_k >= 0, so a_k > b_k >= 0 for every k = 1..n-1. Hence
a_k a_{k'} > b_k b_{k'}, i.e. D_k > 0. Expanding,

    D_k = k(n-k) G_k G_{n-k} + k t G_k G_{n-k}' + (n-k) t G_{n-k} G_k'  > 0,

which is the brief's formula (identity MACHINE-CHECKED symbolically in (t, H) for n = 3..12, together with the fact
that D_k has only positive coefficients as a polynomial in t and u = H+1).

**Theorem 2.1 (L2; PROVED for all n >= 3, r > 0, H >= 0).** Let J be the real Jacobian of
(Re E_1, Im E_1, .., Re E_m, Im E_m) with respect to (Re x_j, Im x_j) at x_j = r w^j, a (2n-2) x 2n matrix. Then
rank J = 2n-2, and ker J = { eps_j = e_0 for all j, e_0 in C }, of real dimension 2. Re e_0 is the change of
radius and Im e_0 the rotation. The same holds at every reordering of the vertices and every rotation of the
polygon.

Proof. By 2.2 all blocks are invertible, so dE = 0 forces e_l = 0 for l = 1..n-1 and leaves e_0 free. Rank-nullity
gives rank 2n-2. Reorderings and rotations are symmetries of the system. QED

**Machine check (MACHINE-CHECKED).** For n = 3..8 and (r, H) in {(1/3, 0), (1, 0), (5/2, 0), (7/5, 4/5), (3, 5),
(1/10, 100)}, `code/l1l2_check.py` computes, in exact arithmetic in the field Q(w): the full Wirtinger Jacobian
(derivatives of E_k and conj(E_k) in x_j and conj(x_j), whose complex rank equals the real rank of J); its rank,
which is 2n-2 in all 36 cases; the entries of the Jacobian in the Fourier basis, which equal (2.1) exactly,
including the zero entries; and D_k > 0 with both formulas for D_k agreeing. The older `code/rig.py` did the same
with finite differences at 60 digits; the new check has no numerical differentiation.

### 2.3 What the implicit function theorem gives (PROVED)

**Lemma 2.2.** Let F: R^N x R^p -> R^(N-2) be C^1, let Pi be an embedded 2-dimensional C^1 submanifold of R^N and
L an open subset of R^p with F = 0 on Pi x L. If D_u F(u*, lam*) is surjective at a point of Pi x L, there is a
neighbourhood U of (u*, lam*) with F^{-1}(0) ∩ U = (Pi x L) ∩ U.

Proof. DF is surjective at the point, so near it Z = F^{-1}(0) is an embedded C^1 submanifold of dimension 2+p.
Pi x L is a (2+p)-dimensional submanifold contained in Z. The inclusion Pi x L -> Z is an injective C^1 immersion
between manifolds of equal dimension, so by the inverse function theorem it is open. Hence Pi x L contains a
neighbourhood of the point in Z. QED

**Corollary 2.3 (local uniqueness).** Fix n >= 3, r_0 > 0, H_0 >= 0 and a regular n-gon P_0 of radius r_0 centred
at 0, with its vertices in any order. There is eps > 0 such that: if |H - H_0| < eps, H >= 0, and x in C^n
satisfies |x_j - (P_0)_j| < eps and E_k(x; H) = 0 for all k, then x is a regular n-gon centred at 0.
(Apply Lemma 2.2 with F = E, lam = H, Pi = {zeta * P_0 : zeta in C \ {0}}, using Theorem 2.1.)

Equivalently: for each H the set of polygon solutions is relatively open in the full solution set, and the set of
non-polygon solutions is closed in C^n \ {0}. A sequence of non-polygon solutions cannot converge to a regular
polygon of positive finite radius, for fixed H or for H converging to a finite limit.

**What it does NOT give.**
- No global statement. Solutions far from every polygon are untouched.
- No quantitative size for eps. The eps depends on (n, r_0, H_0) and the argument gives no lower bound; in
  particular nothing uniform as r_0 -> 0, r_0 -> infinity, H_0 -> infinity or n -> infinity. (The end r_0 -> 0 is
  handled separately in Theorem 3.3.)
- Nothing about solutions with coincident points, and nothing at the degenerate solution x = 0, where the Jacobian
  has rank at most 2 (only E_1 has a nonzero differential).
- It does not exclude a branch of non-polygon solutions that stays away from the polygon family. So it does not
  address step (5) of the continuation plan (fold births away from the polygon family); it only says such folds
  cannot be attached to the polygon branch.

### 2.4 The end r -> infinity (FAILED / open)

For fixed H and |x| -> infinity, G_k(t) ~ C(m,k) t^(m-k), so the rescaled limit system is
sum_j |y_j|^(2m) (1/conj(y_j))^k = 0, k = 1..m: a power-sum system in v_j = 1/conj(y_j) with weights |v_j|^(-2m).
The weights depend on the unknowns, so Newton's identities do not apply and I have no classification of its
solutions. I therefore cannot exclude, by this method, a family of non-polygon solutions escaping to infinity
alongside the polygon family.

## 3. L1: the limit system, and large finite H

### 3.1 The limit system (PROVED)

**Lemma 3.1.** If y in C^n and p_k(y) = sum_j y_j^k = 0 for k = 1..n-1, then y = 0 or the y_j are the n vertices
of a regular n-gon centred at 0 (in some order; in particular they are distinct).

Proof. Newton's identities k e_k = sum_{i=1}^k (-1)^(i-1) e_{k-i} p_i give e_1 = .. = e_{n-1} = 0 by induction, so
prod_j (z - y_j) = z^n - a with a = (-1)^(n+1) e_n. If a = 0 all y_j = 0; otherwise the y_j are the n distinct n-th
roots of a. QED

This is the limiting statement L1 of the brief, and it is correct. Note that the only solution of the limit system
with coincident points is y = 0.

### 3.2 Rescaling (PROVED; polynomial identities MACHINE-CHECKED for n = 3..9)

Put s = 1/(1+H) in (0, 1] and x_j = sqrt(1+H) y_j, tau_j = |y_j|^2. Then G_k(t) = (1+H)^(m-k) gamma_k(tau, s) with

    gamma_k(tau, s) = sum_b  m!/((b+k)! b! (m-2b-k)!) * s^b tau^b (1+tau)^(m-2b-k),

a polynomial in (tau, s), and

    gamma_k(0, s) = C(m,k) for every s,        gamma_k(tau, 0) = C(m,k) (1+tau)^(m-k).                  (3.1)

So E_k(x) = 0 for all k iff Phi_k(y, s) := sum_j y_j^k gamma_k(|y_j|^2, s) = 0 for all k. For y != 0 write
y = d z with d = max_j |y_j| > 0 and max_j |z_j| = 1, and define

    Psi_k(z, d, s) = sum_j z_j^k gamma_k(d^2 |z_j|^2, s) = d^(-k) Phi_k(d z, s).

Psi is a polynomial map R^(2n) x R x R -> R^(2n-2), and by (3.1)

    Psi_k(z, 0, s) = C(m,k) p_k(z)   for every s.                                                        (3.2)

**Lemma 3.2.** Let z* be a regular n-gon of radius rho > 0 centred at 0 (any ordering), and s in R. Then
(i) Psi(z, d, s') = 0 for every polygon z in Pi = {zeta z* : zeta in C \ {0}} and all (d, s');
(ii) D_z Psi(z*, 0, s) is surjective.

Proof. (i) |z_j| is constant on a polygon, so Psi_k = gamma_k * p_k(z) = 0. (ii) By (3.2), Psi(., 0, s) is the
holomorphic map z -> (C(m,k) p_k(z))_k, with complex Jacobian (C(m,k) k z_j^(k-1)), k = 1..n-1, j = 1..n. Its
first n-1 columns form a Vandermonde matrix in distinct nodes times an invertible diagonal matrix, so the complex
rank is n-1 and the real differential is onto C^(n-1) = R^(2n-2). QED

### 3.3 The theorem for large finite H (PROVED, non-effective)

**Theorem 3.3.** For every n >= 3 there is c_0 = c_0(n) > 0 such that for every H >= 0: if x in C^n (points NOT
assumed distinct) satisfies E_k(x) = 0 for k = 1..n-1 and max_j |x_j| <= c_0 sqrt(1+H), then either x = 0 or
x_1..x_n are the vertices of a regular n-gon centred at 0.

Proof. Suppose not. Then there are H_i >= 0 and solutions x^(i) != 0 that are not regular polygons, with
d_i := max_j |x^(i)_j| / sqrt(1+H_i) -> 0. Put s_i = 1/(1+H_i) in (0,1] and z^(i) = x^(i) / (d_i sqrt(1+H_i)), so
max_j |z^(i)_j| = 1 and Psi(z^(i), d_i, s_i) = 0. By compactness pass to a subsequence with z^(i) -> z*,
max_j |z*_j| = 1, and s_i -> s* in [0,1]. By continuity and (3.2), C(m,k) p_k(z*) = Psi_k(z*, 0, s*) = 0 for all
k. Since z* != 0, Lemma 3.1 says z* is a regular n-gon of radius 1. By Lemma 3.2 the hypotheses of Lemma 2.2 hold
at (z*, 0, s*) with F = Psi, lam = (d, s), L = R^2. So every zero of Psi close enough to (z*, 0, s*) has its
z-component in Pi. For large i this makes z^(i), hence x^(i), a regular n-gon centred at 0. Contradiction. QED

Checks on the proof: Psi is polynomial, hence C^1 on a full neighbourhood of (z*, 0, s*) including d <= 0 and
s <= 0 and s = 0, which Lemma 2.2 needs. The case s* = 0 (H_i -> infinity) and the case s* > 0 are treated alike
because (3.2) holds for every s. The degenerate point x = 0 is handled by the blow-up x = d sqrt(1+H) z: the
normalisation max |z_j| = 1 keeps the limit away from 0. Coincident points need no separate treatment, because
the limit z* has distinct entries and the conclusion comes from Lemma 2.2, not from a property of x^(i).

**Corollary 3.4 (large finite H on bounded sets; this is "L1 for finite H").** For n >= 3 and M > 0 let
H_0(n, M) = M^2 / c_0(n)^2 - 1. If H > H_0, every solution with max |x_j| <= M is x = 0 or a regular n-gon centred
at 0. In particular there are no solutions with coincident points in that ball other than x = 0.

**Corollary 3.5 (nothing bifurcates from the origin).** For every H >= 0, every solution with
max |x_j| <= c_0(n) is x = 0 or a regular n-gon. So the degenerate end r -> 0 of the polygon family carries no
other branch, uniformly in H.

**Limits of the result.**
- c_0(n) is not effective: the proof is by contradiction and compactness and gives no number.
- LITERATURE comparison: for DISTINCT points, Shmalo's Theorem 1.1(b) gives the same conclusion with the explicit
  constant c_0 = 1 (all |x_j| <= sqrt(1+H) implies his hypothesis), and more. So for distinct points Theorem 3.3 is
  weaker than a result already in an (unrefereed) preprint. What Theorem 3.3 adds: a short self-contained proof,
  and the case of coincident points. I did not check whether Shmalo's proof of (b) also works for multisets.

### 3.4 Exactly where L1 breaks (PROVED computation; classification FAILED / open)

Theorem 3.3 cannot be pushed to arbitrary c by the same argument. With d fixed and s -> 0, (3.1) gives the limit

    S_inf:   sum_j y_j^k (1 + |y_j|^2)^(m-k) = 0,   k = 1..m,

not the power-sum system. Dividing by the weights, S_inf reads sum_j c_j u_j^k = 0 with
u_j = y_j / (1 + |y_j|^2) and c_j = (1 + |y_j|^2)^m. The weights depend on the unknowns, and the map y -> u is
two-to-one (y and 1/conj(y) have the same u), so Newton's identities give nothing. The compactness argument works
iff the limit system has only polygon solutions and they are nondegenerate; for S_inf on |y_j| <= c with c not
small I can prove neither. Therefore:

- FAILED: a proof that for large H ALL solutions with distinct points (no bound on |x_j|, or a bound growing like
  sqrt(H) with a large constant) are polygons.
- The a priori bound needed by the continuation plan is precisely "no solutions with max |x_j| >= c sqrt(1+H)",
  and at H = infinity that question is the classification of solutions of S_inf. By LITERATURE it is settled for
  n <= 18 and, for every n, in the region |y_j| * max_i |y_i| <= 1 for all non-outermost j. It is open otherwise.

## 4. Is L2, or a stability statement, already in the preprints?

**Khandhawit, arXiv:2612.15239** (read through a WebFetch summary of the PDF, not line by line). LITERATURE:
no Jacobian, linearisation, implicit-function or local-uniqueness statement; no stability theorem; H = 0 only. Its
Theorem 1.1 (3 <= n <= 606) implies local uniqueness at polygons for those n at H = 0 as a trivial consequence of
global uniqueness, but not the rank statement of Theorem 2.1.

**Shmalo, Zenodo 24787840.** The Zenodo record page was read; the PDF on Zenodo could not be fetched (the fetch
service's shared rate limit for that site, twice). I read instead `paper/main.tex` in the author's repository
github.com/yspennstate/circle-distance-power-sums, which the record cites; I did not verify that it is identical
to the Zenodo PDF. LITERATURE:
- Theorem 1.3 is a quantitative stability theorem: with delta = max - min of the sum on the circle, the points are
  within an explicit O(delta) of a regular n-gon of circumradius b = max |x_j|, provided n <= 18 or every
  non-outermost point satisfies |x_j| b <= R^2 + H, and an explicit smallness condition on delta holds.
- Its proof is by a positivity test at an outermost point and a discrete Fourier counting argument. It contains no
  Jacobian, no linearisation at the polygon, and no formula like (2.1) or D_k. No statement about H -> infinity.
  All its theorems assume distinct points.

**Relation to L2 (PROVED implication, given the LITERATURE statement).** A stability bound that is linear in delta
implies Theorem 2.1 wherever it applies: if the Jacobian had a kernel vector v transverse to the polygon family,
the configuration x + eps v would have delta = O(eps^2) but distance of order eps from every regular polygon,
contradicting a bound dist <= C delta. Shmalo's hypothesis holds on a neighbourhood of the polygon of radius r when
n <= 18, or when r^2 < R^2 + H. So:
- Theorem 2.1 is implied by Shmalo's Theorem 1.3 for n <= 18 (all r, H) and for all n when r^2 < 1 + H.
- Theorem 2.1 is not contained in either preprint, as far as I can tell, for n >= 19 and r^2 >= 1 + H. The explicit
  formulas (2.1) and D_k appear in neither.
- For n >= 607, H = 0 and r > 1, Corollary 2.3 (local uniqueness near large polygons) is, to my knowledge of these
  two preprints only, not in the literature. I did not search beyond the two preprints.

## 5. Summary table

| Claim | Status |
|---|---|
| Fourier system E_k, G_k (Prop. 1.1, Facts 1.2) | PROVED; MACHINE-CHECKED n = 3..7 |
| Linearisation formula (2.1) | PROVED; MACHINE-CHECKED exactly, n = 3..8, six (r, H) |
| D_k > 0, including the self-paired case k = n/2 | PROVED |
| Jacobian rank 2n-2, kernel = radius + rotation (Thm 2.1) | PROVED all n; MACHINE-CHECKED n = 3..8 |
| Local uniqueness of polygons, locally uniform in H (Cor. 2.3) | PROVED |
| Limit system has only polygons or 0 (Lemma 3.1) | PROVED |
| Solutions with max |x_j| <= c_0(n) sqrt(1+H) are polygons or 0, coincident points allowed (Thm 3.3) | PROVED, constant non-effective |
| Large finite H on bounded sets (Cor. 3.4); no bifurcation from 0 (Cor. 3.5) | PROVED, non-effective |
| Same with explicit constant c_0 = 1, distinct points | LITERATURE (Shmalo 1.1(b)), not re-verified |
| Large H with no bound on |x_j|, or bound C sqrt(H) with large C | FAILED: limit system is S_inf, unclassified |
| No non-polygon family escaping to infinity with the polygon family (r -> infinity) | FAILED / open |
| L2 already in the preprints | Partly: implied by Shmalo 1.3 for n <= 18 or r^2 < 1+H; otherwise not found |
