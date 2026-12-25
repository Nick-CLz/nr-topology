# R8-topology-second — second referee report on the topological parts (Section 7: `lem:local`, `thm:compact`; Section 9: `thm:index`, `thm:structure`)

Referee ID: R8-topology-second. Object: `paper/main.tex` (939 lines). I did not read any other referee report or
any other referee's script. All line numbers refer to `paper/main.tex`. I found no error in `notes/BRIEF.md`
sections 0-2 that bears on my part.

## Verdict

**No fatal error and no genuine gap found in the assigned part.** After checking every step of the proofs of
`lem:local`, `thm:compact`, `thm:index` and `thm:structure` (and, because they are used, re-deriving by hand
`lem:nondeg`, `lem:convex`, `prop:criterion`, `thm:A`, `thm:B`), I believe all four statements are correct as
stated, for every n >= 2, **conditionally on `thm:A`, `thm:B` (used on the sides of the rectangle) and, for the
bound n^3/2 in `thm:structure`(ii) only, on `thm:explicitH`** — these are refereed by others; my hand check of
A and B found nothing wrong but was a single reading plus float evidence for n = 3, 4, 5, 6.

What needs fixing is exposition, not mathematics: (1) the word "degenerate" is used for two inequivalent
conditions; (2) the final equivalence is right only in the multiset form and hides the fact that every solution
with a repeated point is automatically degenerate; (3) the closing sentence "born and die" claims more than
`thm:structure`(iii) proves; (4) the index of a non-isolated zero set is used without definition or reference;
(5)-(8) conventions and wording. Details under Issues.

### Point-by-point answers to the questions put to this referee

**(1) Parameter space, charts, Z, "P open in Z".**
- Q = [0,1] x [0,inf] is meant with [0,inf] the one-point compactification of [0,inf) (chart eta = 1/delta near
  delta = inf). This is never said, but it is the only reading under which "the compact space S x Q" (l. 538)
  makes sense. With it: Z ∩ {delta < inf} is the zero set of the polynomial (a,eps,delta) -> F(a; eps delta, delta),
  Z ∩ {delta > 0} is the zero set of (a,eps,eta) -> G(a; eps, eta) (eta = 1/delta), and on the overlap
  F_k(a; eps delta, delta) = delta^(m-k) G_k(a; eps, 1/delta) (verified exactly, script 1). So Z is well defined;
  it is closed in each of two open sets covering S x Q, hence closed, hence compact. Correct.
- "P is open in Z" is proved at **every** point of the closed rectangle, including the four corners and the
  sides: for delta* < inf the map (x,(eps,delta)) -> F(x; eps delta, delta) is a polynomial on C^n x R^2, so
  `lem:local` applies with Lambda = R^2 (open) even when (eps*,delta*) is on the boundary of Q; it vanishes on
  lambda x* for all real parameters because F_k(lambda x*) = lambda^k R^k e^{ik phi} g_k(|lambda|^2 R^2) sum_j omega^{k pi(j)} = 0
  whatever the sign of g_k; the kernel hypothesis is needed only at mu* and there `lem:nondeg` applies because
  on the closed rectangle the profiles have nonnegative coefficients and a positive b = 0 term (exact check,
  script 1 item 5). For delta* = inf the same with G and (eps, eta) in R^2, profiles = constants C(m,k).
  I re-derived `lem:nondeg` by hand, including k = n/2 for even n (the pair {k, n-k} degenerates to one equation
  a_k xi^_k + b_k conj(xi^_k) = 0, and a_k > b_k >= 0 gives xi^_k = 0), and checked it numerically for n = 2..9
  on a grid of Q containing all sides and corners (script 2).
- `lem:local` itself is correct (standard implicit function theorem; see Issue 7 for wording).

**(2) Does `thm:compact` follow, with constants independent of H?** Yes. N = Z \ P is closed in the compact Z;
N misses {delta = 0} (S_inf for every eps, since kappa = eps delta = 0: `thm:A`), {eps = 0, 0 < delta < inf}
(S_delta: `thm:B` with alpha = delta), and {delta = inf} (power sums; Newton). The corner (0,0) is covered by
`thm:A`, the corner (0,inf) by Newton. So the image of N in Q is a compact subset of (0,1] x (0,inf); the
constants eps_n, delta_n', delta_n'' depend on n only, and `eq:normalise` (checked exactly and in floats, script 1)
translates them into H <= H_n, c_n sqrt(1+H) <= ||x|| <= C_n sqrt(1+H). The homeomorphism claim after
`eq:normalise` is correct (inverse x = a / sqrt(eps delta), H = 1/eps - 1). Edge cases: n = 2 is vacuous
(E_1 = x_1 + x_2); configurations with zero or repeated entries are covered because Z is defined on all of S and
`thm:A`, `thm:B` are multiset statements. Finer bookkeeping than the remark at l. 557-561: the lower bound on ||x||
uses neither A nor B (correct as stated); the upper bound uses only `thm:A` (side delta = 0); only H <= H_n uses
`thm:B`.

Edge case n = 3 (an observation, not an error): for m = 2 the sum over b in `eq:Ffamily` has only the term b = 0,
so F does not depend on kappa: F_1 = 2 sum_j a_j (delta + |a_j|^2), F_2 = sum_j a_j^2. Thus the shifted system for
n = 3 **is** the system S_alpha with alpha = 1 + H, and `thm:B` alone gives NR(3,H) for every H >= 0 (indeed for
H > -1) without any computation; X_3 is empty and Section 9 is vacuous for n = 3. The first case in which the
rectangle is genuinely two-dimensional is n = 4 (kappa enters F_1 only). The paper could say this.

**(3) The bundle, orientations, the index.**
- The description of sections (sigma(e^{i theta} a) = e^{ik theta} sigma(a)) pins down L_k = (S x C)/((a,v) ~
  (e^{i theta} a, e^{ik theta} v)), which is O(k), the k-th power of the hyperplane bundle: c_1(L_k) = k h, so
  c_m(L_1 + ... + L_m) = m! h^m and the Euler number is (n-1)! for the complex orientations. This independent
  computation agrees with the paper's count of zeros of the power-sum section. (See Issue 5 for the convention.)
- Index of a compact open subset K of the zero set of a continuous section: standard, but the paper neither
  defines it nor gives a reference (Issue 4). With the usual definition (perturb to a transverse section inside a
  neighbourhood U with closure(U) ∩ zeros = K and count with signs) all the properties quoted at l. 733-737 hold:
  additivity, value sign det(intrinsic derivative) at a nondegenerate zero of a section that is differentiable
  there, total = Euler number, homotopy invariance. The paper's proof of (i) and (ii) is convention-proof: the
  Euler number is obtained by counting the zeros of one section with the same sign convention that is used for
  the others.
- Rescaling the summands L_k by positive constants preserves zeros, nondegeneracy and indices: at a nondegenerate
  zero the determinant is multiplied by prod_k c_k^2 > 0; for a general compact open K use the homotopy
  t -> diag(c_k^t) sigma, whose zero set is constant.
- Continuity on Q "in the sense needed": the proof of (ii) only needs that, for a fixed polygon a*, the sign of
  the determinant of the restriction of the differential to (C a*)^perp is locally constant on Q. This holds:
  the determinant is continuous on {delta < inf} (from F) and on {delta > 0} (from G) and the two differ by the
  factor prod_k delta^(2(m-k)) > 0 on the overlap. (iii) needs no continuity in mu at all. A single globally
  continuous (indeed polynomial) family exists and would make all of this immediate, see Issue 6.

**(4) Index +1 at polygon classes; ind(N_mu) = 0.** Both correct. I also obtained (ii) directly, without the
connectedness argument: for a unit polygon a*_j = n^(-1/2) e^{i phi} omega^{pi(j)} the vectors
v_l = (a*_j omega^{l pi(j)})_j, l = 1..m, are a unitary basis of (C a*)^perp, and by the formula in `lem:nondeg`
the intrinsic derivative is u -> (n^(1-k/2) e^{ik phi} (a_k u_{n-k} + b_k conj(u_k)))_k, whose real determinant is

    prod_{k=1}^m n^(2-k)  *  prod_{k < n-k} (a_k a_{n-k} - b_k b_{n-k})^2  *  [n even: a_{n/2}^2 - b_{n/2}^2]   > 0,
    a_k = k g_k(t) + t g_k'(t),  b_k = t g_k'(t),  t = 1/n.

Script 2 confirms this formula to relative error <= 3.3e-14 in 27,846 (labelling, mu) cases, n = 2..9.
What ind(N_mu) = 0 **does** imply: if all non-polygonal zeros at (H, rho) are nondegenerate zeros of sigma_mu they
are finite in number, as many of index +1 as of index -1; and (remark after the theorem, correct, checked
numerically on test sections) they cannot be a single orbit of the group generated by permutations and
conjugation. What it **does not** imply: (a) N_mu = empty; (b) anything about the number of solutions when
degenerate zeros are present — and every solution with a repeated point is a degenerate zero of sigma_mu
(Issue 2); (c) anything beyond `thm:compact`: since N is compact in S x (0,1] x (0,inf) and the normalised family
of Issue 6 is continuous on Q, homotopy invariance alone gives ind(sigma_mu, N_mu) = 0 for every mu (move mu to
a side, where N_mu is empty), and even ind(sigma_mu, C_mu) = 0 for every connected component C of N. On the
regular part the statement is the tautology that a closed curve crosses a sphere algebraically zero times: at a
solution x with rank d_xE = 2n-2 the 2-plane ker d_xE = span(v, ix) has a canonical orientation, and the index of
[x/|x|] in the norm slice equals the sign of d|x|^2(v) along the canonically oriented solution curve (my
derivation; confirmed on 92 zeros of both signs of generic equivariant maps, script 6). The points where this
sign is undefined are exactly those of `thm:structure`(iv).

**(5) `thm:structure`.**
- X_n is compact as a subset of C^n x [0,inf): it is the image of the compact set N (contained in
  S x (0,1] x (0,inf)) under the inverse of the homeomorphism `eq:normalise`. Note that this uses the multiset
  convention; the subset of configurations with distinct points need not be closed.
- Semialgebraic as defined: yes. E(x;H) = F(x;1,H+1) is a polynomial in Re x, Im x, H (exact check, script 1),
  and {x != 0, x not a regular n-gon} = {sum_k |p_k(x)|^2 > 0} by Newton's identities.
- (ii) correct (projection of a compact semialgebraic set).
- (iii): "rank_R d_xE = 2n-2" is the same as "d_xE onto C^m" (real dimension 2m = 2n-2), which is exactly what
  the implicit function theorem needs in order to continue the solution to H' > H*; so the condition is the right
  one and the proof is complete (E is polynomial in H, so H' > H* is allowed, also when H* = 0). Since ix always
  lies in ker d_xE at a solution (d_xE[ix] = (ik E_k)_k, script 5), "degenerate" means dim ker >= 3.
- (iv): correctly stated and proved. If the rank of x -> (E, |x|^2) is 2n-1 then d_xE is onto, the solutions with
  shift H near x form a 2-dimensional surface (2n - (2n-2)) containing the rotation orbit of x, and d|x|^2 does
  not vanish on its tangent plane ker d_xE = span(ix, v) (it vanishes on ix, so the statement is d|x|^2(v) != 0);
  hence the norm takes larger and smaller values on non-polygonal solutions near x. The rotation orbit is
  accounted for: 2n-1 is the maximal possible rank of (E, |x|^2) at a solution. The statement also holds for
  local extrema.
- Final equivalence: correct in both directions **for the strong (multiset) form** `conj:NR`. "If": no degenerate
  solution and H_n-set nonempty would contradict (iii) at H* = max (which exists by compactness). "Only if":
  trivial (no non-polygonal solution at all). It is not an equivalence for the original conjecture with distinct
  points, see Issue 2.
- Hypotheses used but not stated: (a) E(x;H) is the polynomial map F(x;1,H+1) on C^n x R (the polar form `eq:Ek`
  hides differentiability at x_j = 0 and the extension to H > H*); (b) the topology of [0,inf]; (c) in
  `lem:local`, x* != 0 and m = n-1; (d) in `thm:index`, smoothness of the sections and the standard properties of
  the index; (e) the final statement of `thm:structure` is formulated for n >= 2 while `conj:NR` is stated for
  n >= 3 (for n = 2 both sides are trivially true); (f) (ii) depends on `thm:explicitH`, (i) on `thm:A`, `thm:B`.

## Issues

1. **Two inequivalent notions of "degenerate".** Location: `thm:index` l. 747-749 and the remark l. 778-779;
   `thm:structure` (iii), (iv) and last sentence, l. 797-803; introduction item (7), l. 117-120; closing paragraph
   l. 826-830. Severity: **minor**.
   Quoted: "if they are all nondegenerate as zeros of $\sigma_\mu$" versus "is degenerate:
   $\operatorname{rank}_\R d_xE(x;H^*)<2n-2$".
   Why it matters: at a solution x (shift H, norm rho, mu = mu(H,rho)) one has ix in ker d_xE, and
   rank_R d(E,|.|^2)(x) = 2n - 1 - dim ker(D sigma_mu at [x/rho]) (linear algebra; script 5). Hence
   "nondegenerate zero of sigma_mu" <=> rank d(E,|.|^2) = 2n-1 => rank d_xE = 2n-2, and the converse need not hold:
   it fails exactly at the turning points of the norm along a regular solution curve. So `thm:structure`(iv) says precisely "a norm-extremal non-polygonal solution is a
   degenerate zero of sigma_mu", and the hypothesis "no degenerate non-polygonal solution" of the final statement
   does not supply the hypothesis "all nondegenerate" of `thm:index`. A reader who combines the two theorems will
   go wrong.
   Fix: give the two conditions different names (for instance "H-critical": rank d_xE < 2n-2, and
   "slice-degenerate": rank d(E,|.|^2) < 2n-1), state the implication H-critical => slice-degenerate and the
   displayed rank identity as a lemma, and say in (iv) that it is the slice-degeneracy of `thm:index`.

2. **Scope of the final equivalence; collisions are automatically degenerate.** Location: `thm:structure`, last
   sentence l. 802-803 (also abstract l. 59-60, introduction l. 118-120, open problem 4). Severity: **minor**.
   Quoted: "Conjecture $\NR(n,H)$ holds for all $H\ge0$ if and only if for no $H\ge0$ there is a non-polygonal
   solution $x\ne0$ at which $d_xE(x;H)$ has real rank less than $2n-2$."
   The statement is correct for `conj:NR` (multiset form). Missing information: if x_1 = x_2 then
   d_xE(x;H)[(v,-v,0,...,0)] = 0 for all v in C (E_k is a sum of one-point terms), and these two real directions
   are independent of ix; so **every solution with a repeated point has rank d_xE <= 2n-3** (script 5). Thus
   "degenerate" contains all collision solutions for a reason that has nothing to do with folds, the criterion
   cannot be restricted to configurations with distinct points, and (iii) gives no information on whether the top
   level H* consists of collision solutions. In particular the theorem is not an equivalence for the original
   conjecture with distinct points (only: no degenerate multiset solution => both forms).
   Fix: add a remark stating this; say "in the multiset form" in the abstract and in item (7); state the theorem's
   last sentence for n >= 3 or note that it is trivial for n = 2.

3. **"born and die" is more than (iii) proves.** Location: l. 826-829. Severity: **minor**.
   Quoted: "a family of counterexamples ... must therefore be born and die at degenerate non-polygonal solutions."
   `thm:structure`(iii) concerns only H* = max of the whole set. Nothing is proved at the lower end, and if a
   family reaches H = 0 it is not "born" at a degenerate solution inside H >= 0.
   Corrected statement (same proof as (iii), plus the fact that a compact semialgebraic set has finitely many
   connected components): *for every connected component C of X_n, every point of C at height max_C H is
   degenerate, and so is every point of C at height min_C H provided min_C H > 0.* (If d_xE is onto at
   (x, max_C H), the implicit function theorem gives a continuous curve of solutions (x(s), max_C H + s),
   s in [0,s_0), which stays in X_n by openness and in C by connectedness.)

4. **Index of a non-isolated zero set: no definition, no reference.** Location: l. 733-737. Severity: **minor**.
   Quoted: "Recall that if $\sigma$ is a continuous section ... and $K$ is a compact open subset of its zero set,
   then the index $\operatorname{ind}(\sigma,K)\in\Z$ is defined; ..."
   Everything `thm:index`(iii) asserts for N_mu rests on this sentence. The facts are standard, but a paper whose
   stated purpose is the degree-theoretic framework should define the object. Also "nondegenerate zero" of a
   merely continuous section is meaningless; say that all sections here are restrictions of polynomials.
   Fix: insert the definition: choose an open U containing K with closure(U) ∩ sigma^{-1}(0) = K, a bundle metric,
   and a smooth section sigma' transverse to the zero section with sup_U |sigma' - sigma| < min_{boundary U} |sigma|;
   ind(sigma,K) is the signed number of zeros of sigma' in U (independent of choices by the usual cobordism
   argument; equivalently the evaluation of sigma^*(Thom class) in H^{2m}(U, U \ K)). List the four properties
   used (additivity; normalisation at nondegenerate zeros; total = Euler number; invariance under homotopies with
   no zeros on the boundary of U) with a textbook reference.

5. **Convention for L_k.** Location: l. 717-719. Severity: **typo** (convention).
   Quoted: "the complex line bundle ... associated with the character $e^{i\vartheta}\mapsto e^{ik\vartheta}$; its
   sections are the functions ... with $\sigma(e^{i\vartheta}a)=e^{ik\vartheta}\sigma(a)$".
   With the most common convention for associated bundles (P x_G V = P x V/((pg,v) ~ (p,gv)), sections
   f(pg) = g^{-1} f(p)), the bundle with these sections is associated with the character e^{-ik theta}. The
   description of the sections is what counts and it is unambiguous, but the sign matters: the bundle with the
   opposite sign is O(-k) and has Euler number (-1)^m (n-1)!.
   Fix: write "L_k = (S x C)/((a,v) ~ (e^{i theta}a, e^{ik theta}v)), i.e. L_k = O(k), the k-th power of the
   hyperplane bundle; its sections are ...", and note c_m(L_1 + ... + L_m) = m! h^m as a second proof of (i).

6. **Two charts where one polynomial family suffices; topology of Q.** Location: l. 535-538, 722-729, 758-761.
   Severity: **minor**.
   Quoted: "Near $\delta=\infty$ the set $Z$ is the zero set of the continuous function ... hence $Z$ is closed in
   the compact space $S^{2n-1}\times Q$" and "(of $\sigma_\mu$ for $\delta<\infty$, of $\tilde\sigma_\mu$ for
   $\delta>0$; the two have the same sign where both are defined)".
   Nothing is wrong, but the topology of [0,inf] is not stated, closedness of Z silently uses that the two charts
   are open and cover, and sigma_mu itself is not a continuous family on Q (it blows up as delta -> inf).
   Fix (verified exactly for n = 2..8, script 1 item 7): with s = delta/(1+delta) in [0,1],

       (1+delta)^-(m-k) F_k(a; eps delta, delta)
         = sum_j a_j^k sum_b gamma_{k,b} eps^b [s(1-s)]^b |a_j|^{2b} [s + (1-s)|a_j|^2]^{m-2b-k}  =: sigma^_k(a; eps, s),

   a polynomial in (a, conj a, eps, s). On the compact square (eps,s) in [0,1]^2 its profiles have nonnegative
   coefficients and are positive on t > 0; s = 0 is S_inf, eps = 0 is S_delta up to the factor (1-s)^(m-k), s = 1
   is the power sums. Define Q := [0,1]^2 and Z := zero set of sigma^ on S x Q. Then Z is closed for free,
   `lem:local` is applied once, the determinant argument in (ii) needs no case distinction, and homotopy invariance
   of the index is available on all of Q (giving the strengthening of (iii) mentioned in answer (4)).

7. **Wording of `lem:local`.** Location: l. 477-491. Severity: **minor**.
   Quoted: "is a linear isomorphism $\C\times T\to\C^n$" and "there are neighbourhoods $A$ of $(1,\mu^*)$ and $B$ of
   $0\in T$ such that ...".
   The isomorphism is only real-linear (T is a real subspace). The neighbourhood W of the statement is never
   named: take W = {(lambda x* + tau, mu) : (lambda,mu) in A, tau in B}, after shrinking A so that lambda x* in U
   for (lambda,mu) in A (needed for "tau = 0 is a solution"). The lemma silently uses m = n-1 and x* != 0 (forced
   by the kernel hypothesis). The statement and the argument are correct.

8. **Small points.** Severity: **typo**.
   - l. 788, 797-803: define E(x;H) := F(x;1,H+1) as a polynomial map on C^n x R before differentiating it, and
     say that d_x denotes the real differential.
   - l. 763: p_k(a) = sum_j a_j^k clashes with the polynomials p_k(t) of Section 8 (l. 571). Further clashes that
     a reader of Section 9 meets: L_k (line bundles, l. 717; log-ratios in `eq:VH`), N (Z \ P at l. 539;
     {i : r_i > 0} at l. 265; a degree at l. 585), Q (rectangle at l. 535; a number in `eq:deltabounds`),
     H_n versus \mathcal H_n, epsilon as a parameter versus epsilon_j in `thm:convex`.
   - l. 778-779: add "if there are any".
   - l. 557-561: the remark can be sharpened: the upper bound on ||x|| uses only `thm:A`.
   - l. 808: "which is compact" refers to N; add that compactness is transported by the homeomorphism
     `eq:normalise` (one clause).

I have no issue of severity "fatal" or "gap" to report for this part.

## Checks run

All scripts are in `code/referee/`, compute their paths from `__file__`, and run in well under 3 minutes and 1 GB.
`R8-topology-second_common.py` is the shared helper (family F, G; Wirtinger derivatives; intrinsic derivative in
complex-oriented bases).

| # | Script | What it tests | Result | Arithmetic |
|---|--------|---------------|--------|------------|
| 1 | `R8-topology-second_family_identities.py` (3 s) | n = 2..8, as polynomial identities: coefficient of w^k in (H+1+r^2+r(w+1/w))^m equals the summand of F_k(x;1,H+1); scaling law; G_k = eta^(m-k) F_k(.;eps/eta,1/eta); F_k(.;eps delta,delta) = delta^(m-k) G_k(.;eps,1/delta); the three sides; nonnegative coefficients and positive b = 0 term of the profiles on the closed rectangle; sum_j omega^{jk} = 0 (cyclotomic division); the single polynomial family of Issue 6. Then floats: F(x;1,H+1) against the FFT of f_x on the circle, against `nrcore.E_residuals`, `eq:normalise`, round trip of the homeomorphism (points at the origin and repeated points included). | all OK; float errors <= 4.2e-15 | exact (sympy) + float |
| 2 | `R8-topology-second_polygon_index.py` (20 s) | n = 2..9; 102 parameter points of Q in both charts (eps in {0, 1e-9, 1e-3, .25, .7, 1}; delta in {0, 1e-9, ..., 1e7}; eta in {0, 1e-9, ..., 7}), all (n-1)! labellings for n <= 6, 40 random ones for n = 7, 8, 9: kernel of the differential contains a*, ia*; rank 2n-2; formula of `lem:nondeg`; determinant of the intrinsic derivative > 0 and equal to the closed form of answer (4). | 27,846 cases, no nonpositive determinant; closed form matched to <= 3.3e-14; kernel residual <= 2.2e-15 | float |
| 3 | `R8-topology-second_zero_search.py` (43 s) | Part A: all zeros of sigma_mu on CP^{n-1}: n = 3, 4, 5 at 11 parameter points each (4 interior, the 3 sides, 4 near corners), n = 6 at 3 points (H = 0 interior, side delta = 0, side eps = 0); batched Newton from 300 / 1200 / 5000 / 30000 random starts. Part B: 10 generic sections of the same bundle (random complex weights plus a non-holomorphic equivariant perturbation), n = 3, 4. | A: exactly (n-1)! zeros (2, 6, 24, 120), all polygon classes, all of index +1, in all 36 cases. B: zeros of both signs occur (59 of index +1 and 19 of index -1 in total; one n = 4 section has 19 and 13); signed count = (n-1)! in all 10 cases; two independent batches of starts found the same zero sets | float; completeness of the search not certified |
| 4 | `R8-topology-second_extended_parameters.py` (20 s) | Exploratory: zeros of a -> F(a;kappa,delta) for (kappa,delta) in [0,inf)^2 including kappa > delta (shifts -1 <= H < 0, outside the paper), n = 4 (30 points), n = 5 (6 points); and the claim that conjugation and permutations preserve the index (sections with real, symmetric coefficients; n = 3 case has 8 zeros of index +1 and 6 of index -1). | only the (n-1)! polygon classes found everywhere, also for H < 0; symmetry claim confirmed | float |
| 5 | `R8-topology-second_structure_checks.py` (1 s) | n = 2..8: d_xE[ix] = (ik E_k)_k; d_xE[(v,-v,0,..)] = 0 when x_1 = x_2 and independence of these directions from ix; at polygons rank d_xE = 2n-2, rank d(E, norm^2) = 2n-1, intrinsic derivative invertible; the power-sum test for polygons. | all OK (errors <= 2.3e-15) | float |
| 6 | `R8-topology-second_orientation_check.py` (5 s) | My claim in answer (4): index in the norm slice = sign of d(norm^2) along the canonically oriented solution curve. Polygons of the paper's family (n = 2..6) and 92 zeros (62 of index +1, 30 of index -1) of generic equivariant maps, n = 3, 4. | agreement in every case | float |

By hand (no script): every line of the proofs of `lem:local`, `thm:compact`, `thm:index`, `thm:structure`;
`lem:nondeg` (differential formula, the pairing k <-> n-k, the case k = n/2); the Abel summation in `lem:convex`;
the directed and pair identities of `prop:criterion` including zero entries and n' = 1; the second differences
D_m = (2/n)(cosh tau - 1), D_n = 1/n and the case n = 2 in `thm:A`; the identity V = [cosh m(u-v) - cosh m sigma]
+ V_inf(sigma, .) in `thm:B`; c_m(O(1) + ... + O(m)) = m! h^m; the per-component version of (iii) (Issue 3); the
orientation computation behind script 6; invariance of the index under conjugation (both orientations change by
(-1)^m).

## What I could not verify

- `thm:A` and `thm:B` are assigned to other referees. I re-derived their proofs once by hand and found no error,
  and the zero searches on the sides delta = 0 and eps = 0 (n = 3, 4, 5, 6, float) found only polygons, but I did
  not referee them in depth. `thm:compact`, and through it `thm:structure`(i)-(iii) and the final equivalence, are
  conditional on them. `thm:explicitH` (used only for "contained in [0, n^3/2)" in `thm:structure`(ii)) was not
  checked by me at all.
- The standard theorems that are quoted without proof (implicit function theorem, Tarski-Seidenberg, the index of
  a compact open zero set with its four properties, Newton's identities) are relied upon; scripts 3, 4, 6 are
  consistent with the index theory in every example but prove nothing.
- No non-polygonal solution of the actual system is known, and my float searches (n = 3, 4, 5, 6; for n = 4, 5
  also with -1 <= H < 0) found none. Therefore `thm:index`(iii) and `thm:structure`(iii), (iv) could not be
  exercised on a non-vacuous instance of the paper's own family; the non-vacuous numerical tests are on perturbed
  sections of the same bundle. If the conjecture is true these statements are vacuous.
- Multi-start Newton searches cannot certify that no zero was missed; all numerical checks except script 1 are
  float64 only (no interval arithmetic). The positivity of the polygon determinant does not depend on floats: it
  follows from the closed form and a_k > b_k >= 0.
- Textbook references for Issue 4 and the bibliographic entries of the paper were not checked (no web access in
  this task).
