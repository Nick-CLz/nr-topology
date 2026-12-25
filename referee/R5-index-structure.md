# R5-index-structure — referee report on Section 9 (`sec:degree`)

Scope: the bundle set-up, the sections `sigma_mu` and `sigma~_mu`, the count of polygon classes, the recalled
index facts, Theorem `thm:index` (i)–(iii) with proof, the remark on symmetries, the sets `X_n`, `H_n` and
Theorem `thm:structure` (i)–(iv) with proof, and the closing paragraph (paper/main.tex, lines 712–830).
Line numbers refer to `paper/main.tex` as read on 2026-12-25 (939 lines). All scripts are in `code/referee/`
with the prefix `R5-index-structure_`.

## Verdict

**No fatal error and no gap found. Verdict: correct, with minor fixes.**

After re-deriving every step by hand and testing the statements numerically (50-digit arithmetic), symbolically
(exact) and by independent zero counts, I find that Theorem `thm:index` and Theorem `thm:structure` are correct
as stated and that their proofs are complete, given the results of the earlier sections that they quote.
What I found are two imprecise sentences outside the theorems (issues 1 and 2), three places where a standard
fact is used without definition or reference (issues 3–5), and wording/notation points (issues 6–9).

Status of the individual statements (labels of the brief):

| Statement | Status |
|---|---|
| `L_k` is `O(k)`; complex orientations | PROVED (hand check); the paper does not say `O(k)` explicitly (issue 4) |
| `sigma_mu = diag(delta^(m-k)) sigma~_mu`, zeros / nondegeneracy / indices unchanged | PROVED; identity MACHINE-CHECKED (exact, n ≤ 7) |
| (n−1)! polygon classes | PROVED (`(S^1 × S_n)/Z_n` has n!/n components); enumerated n ≤ 7 |
| `thm:index` (i) Euler number (n−1)! | PROVED, two ways: the paper's zero count, and `c_m(O(1)+…+O(m)) = m! h^m` |
| `thm:index` (ii) index +1 for every mu in Q | PROVED, two ways: the paper's continuity argument, and a closed formula for the determinant (below); MACHINE-CHECKED exactly for n = 3, 4 (symbolic in kappa, delta) and with 50 digits for n ≤ 8 (6210 determinants, all positive) |
| `thm:index` (iii) and "in particular" | PROVED (additivity), given the standard index theory |
| remark: permutations and conjugation preserve the index | PROVED (hand check); NUMERICAL EVIDENCE with zeros of both signs, m even and m odd |
| `thm:structure` (i) | PROVED conditional on Theorem `thm:compact` |
| `thm:structure` (ii) | PROVED conditional on `thm:compact`; the bound `n^3/2` conditional on `thm:explicitH` |
| `thm:structure` (iii), (iv), final equivalence | PROVED (implicit function theorem; uses only compactness of `H_n` from (i)/(ii)) |

Answers to the specific questions of the assignment:

| Question | Answer |
|---|---|
| Is `L_k` (sections `sigma(e^{it}a) = e^{ikt} sigma(a)`) the bundle `O(k)`? | Yes. With `L_k = (S × C)/((a,v) ~ (lambda a, lambda^k v))` the map `[a,v] -> (the element of ((C a)^*)^{⊗k} sending a^{⊗k} to v)` is a well-defined complex-linear isomorphism onto `O(k)`; homogeneous polynomials of degree k are sections. `c_1(L_k) = k h`. |
| Orientation conventions | Consistent. `d pi : (C a)^perp -> T_[a] CP^{n-1}` is complex linear, the fibre is identified with C^m by `[a*,v] -> v`; holomorphic nondegenerate zeros get index +1 and `e(L) = c_m(L)`. Confirmed in an honest holomorphic chart and frame (script `det_polygon`, part 2). |
| Rescaled section near delta = infinity | Correct: `F_k(a;eps delta,delta) = delta^(m-k) G_k(a;eps,1/delta)`; real determinants differ by the factor `delta^(m(m-1)) > 0` (checked to 7e-50). |
| Intrinsic derivative = differential restricted to `(C a*)^perp` | Correct (the section vanishes at a*, the slice `v -> (a*+v)/|a*+v|` has differential the identity on `(C a*)^perp`). |
| Continuity / non-vanishing of the determinant over Q | Correct. The two charts `{delta < inf}` (sigma) and `{delta > 0}` (sigma~) cover Q, the sign agrees on the overlap, `lem:nondeg` applies on the whole closed rectangle (profiles with nonnegative coefficients, b = 0 term positive). |
| Holomorphic case gives +1 | Correct: real determinant of a complex-linear isomorphism is `|det_C|^2`. |
| Zeros of the power-sum section | Exactly the (n−1)! polygon classes (Newton's identities in characteristic 0; Bezout number 1·2···(n−1) = (n−1)! confirms that each is simple). |
| Cross-check with `c_m(O(1)+…+O(m))` | `prod_{k=1}^m (1 + k h)` has top coefficient m!; agrees. |
| Does complex conjugation preserve the index? | Yes: it is anti-holomorphic on the base (orientation sign (−1)^m) and anti-linear on each of the m line summands (sign (−1)^m); the bundle map `[a,v] -> [conj a, conj v]` is well defined and commutes with the section because all coefficients are real. |
| Compactness, semialgebraicity, positive distance | Correct (given `thm:compact`). |
| Tarski–Seidenberg | Correctly applied; a compact semialgebraic subset of R is a finite union of points and compact intervals. |
| IFT steps in (iii), (iv) | Correct; "x' ≠ 0 and x' not a regular n-gon" is the open condition `sum_k |p_k(x')|^2 > 0`. |
| Final equivalence | Correct (the nontrivial direction uses only (iii) at `H* = max H_n`, which exists by compactness). |

## Issues

None is fatal and none is a gap. Severities: issues 1–5 `minor`, issues 6–9 `typo`.

**1. Remark after `thm:index`, lines 778–779 — minor.**
Quoted: "Consequently, if all non-polygonal solutions of a given norm and shift are nondegenerate, they cannot form a
single orbit of the symmetry group generated by rotations, permutations and conjugation."
Why it is imprecise. "Nondegenerate" is not defined here, and the paper uses the word "degenerate" in
`thm:structure` (iii) for a *different* condition (`rank_R d_xE < 2n−2`). The argument (all points of one orbit have
the same index ±1, so the total index is not 0) needs nondegeneracy *as zeros of `sigma_mu`*. For `x = rho a`,
`|a| = 1`, homogeneity gives `d_xE_k(x;H) = rho^(2m−k−1) d_aF_k(a; eps delta, delta)` (checked numerically, script
`dependencies` (d)), so

    [a] nondegenerate zero of sigma_mu  <=>  d_xE(x;H) restricted to (C x)^perp is injective
                                        <=>  rank_R (E(.;H), |.|^2) = 2n−1 at x      (the condition of thm:structure (iv))
                                         =>  rank_R d_xE(x;H) = 2n−2,                  and not conversely.

(Proof of the second equivalence: `ker d(E,|.|^2) = ker d_xE ∩ {Re<v,x> = 0}` always contains `ix`, and it equals
`R ix` iff `ker d_xE ∩ (C x)^perp = 0`.) If only `rank d_xE = 2n−2` is assumed, the zero of `sigma_mu` may be
degenerate with local index 0. This is what happens at an isolated solution of extremal norm: by `thm:structure`
(iv) it is a degenerate zero of `sigma_mu`, and its local index is 0 by homotopy invariance of the index, because
there is no non-polygonal zero at slightly larger (for a minimiser: smaller) norm; nothing in the hypotheses
prevents `d_xE` from having rank 2n−2 there. A single orbit of
such points is compatible with `thm:index` (iii). The sentence also needs "if there are any".
Corrected statement: "Consequently, if for some shift and norm the set of non-polygonal solutions is nonempty and
all of them are nondegenerate as zeros of `sigma_mu` (equivalently, `(E(·;H), ‖·‖^2)` has real rank 2n−1 at each of
them), then they do not form a single orbit of the group generated by rotations, permutations and conjugation."
It would help to state the displayed chain of equivalences once, since both notions are used in Section 9.

**2. Closing paragraph, lines 826–829 — minor.**
Quoted: "a family of counterexamples cannot escape to infinity or to the origin, cannot collide with the polygons,
cannot survive for large shifts, and must therefore be born and die at degenerate non-polygonal solutions."
Why it is imprecise. `thm:structure` (iii) proves degeneracy only at `H* = max H_n` ("die"). Nothing is proved about
"birth": a family that is present at H = 0 may simply leave the admissible range through H = 0 (the equations make
sense for H > −1), with no degenerate point in H ≥ 0. Since H = 0 is the original conjecture, the caveat matters.
What the proof of (iii) actually gives (same argument, applied to a connected component):
"Let C be a connected component of `X_n`. Every point of C with `H = max_C H` is degenerate, and every point of C
with `H = min_C H` is degenerate provided `min_C H > 0`." Proof: if `d_xE` is onto at `(x,H_0) in C`, the zero set
of E near `(x,H_0)` is a 3-manifold projecting submersively to the H-axis; its points with H ≥ 0 near `(x,H_0)` lie
in `X_n` (open conditions), form a connected set containing `(x,H_0)`, hence lie in C, and include points with
H > H_0 (and with H < H_0 if H_0 > 0).
Corrected sentence: "… and must therefore die, as H increases, at degenerate non-polygonal solutions; it is born
at such solutions unless it is already present at H = 0."

**3. Recalled index facts, lines 733–737 — minor.**
Quoted: "Recall that if σ is a continuous section … and K is a compact open subset of its zero set, then the index
ind(σ,K) ∈ Z is defined; it is additive over disjoint unions, it equals ±1 at a nondegenerate zero (the sign of the
determinant of the intrinsic derivative), and the index of the whole zero set is the Euler number of the bundle."
The facts are standard and correct, but (a) no reference is given; (b) "intrinsic derivative" and "nondegenerate
zero" are not defined, and for a merely continuous section they presuppose differentiability at the zero;
(c) the sign convention (determinant of `D sigma(p): T_pM -> E_p` with respect to the two orientations) should be
stated, because the whole content of `thm:index` (ii) is a sign.
Fix: add one sentence of definitions and a reference. All sections in the paper are real polynomial, so one may
also simply define `ind(sigma,K)` as the signed number of zeros, in a small neighbourhood of K, of a section
transverse to the zero section and C^0-close to sigma, and quote the Poincaré–Hopf theorem for sections
(e.g. the treatment of the Euler class and zeros of sections in Bott–Tu, *Differential Forms in Algebraic
Topology*, §11; the exact item to cite is for the author to check).

**4. Bundle set-up, lines 716–720, and `thm:index` (i) — minor.**
Quoted: "let L_k = S ×_{S^1} C be the complex line bundle over CP^{n−1} associated with the character
e^{iϑ} ↦ e^{ikϑ}; its sections are the functions σ: S → C with σ(e^{iϑ}a) = e^{ikϑ}σ(a)."
The description by sections fixes the bundle, and it is `O(k)` (see the table above). But the phrase "associated
with the character" is convention dependent: with the equally common convention `[a·λ, v] = [a, χ(λ)v]` the stated
equivariance of sections belongs to the character `e^{−ikϑ}`, and the bundle "associated with e^{ikϑ}" would be
`O(−k)`, whose direct sum has Euler number (−1)^m m!. Because a sign is the point of the theorem, the paper should
say explicitly "`L_k ≅ O(k)`, the k-th power of the hyperplane bundle (`L_k = (S × C)/((a,v) ~ (λa, λ^k v))`)".
This also gives a one-line independent proof of (i), which the paper should mention as a cross-check:
`e(L) = c_m(O(1) ⊕ … ⊕ O(m)) = prod_k (k h) = m! h^m`, and `<h^m, [CP^m]> = 1`.

**5. Proof of `thm:index`, lines 755–758 — minor.**
Quoted: "the intrinsic derivative of σ_μ at the class of a*, which is the restriction of that differential to the
complex orthogonal complement (C a*)^⊥ ≅ T_{[a*]}CP^{n−1}".
Correct, but the two facts that make the *sign* meaningful are left implicit: the identification
`(C a*)^perp ≅ T_[a*]CP^{n−1}` (the differential of the Hopf projection) is complex linear, and the fibre of `L` over
`[a*]` is identified with C^m complex-linearly by `[a*,v] -> v`. One sentence suffices. (I verified the resulting
sign independently in the affine chart `z_i = a_i/a_n` with the holomorphic frames `a_n^k` of `O(k)`: the chart
determinant equals the paper's determinant times the explicit positive factor
`prod_k N^(2(k−1)) · |det_C(zeta -> P(zeta,0))|^2`, to relative accuracy 1.3e-33.)

**6. Lines 725–726 — typo (wording).**
Quoted: "the zeros of σ_μ are the S^1-orbits of solutions of (Ek) with shift H = ε^{−1} − 1 and norm ‖x‖ = sqrt((1+H)/δ)".
Zeros of `sigma_mu` are points of CP^{n−1} (or S^1-orbits in the unit sphere); the solutions have norm
`sqrt((1+H)/delta) ≠ 1` in general. Say "correspond, under `x = ‖x‖ a`, to the S^1-orbits of solutions …". It is
also worth saying that zeros are *labelled* configurations, so one unlabelled solution with trivial symmetry gives
n! zeros.

**7. Notation clashes — typo.**
`L_k` is the line bundle (line 717) and `log(h_k(Y_H(r))/h_k(Y_H(s)))` in (eq:VH) and `thm:convex`;
`p_k(a) = sum_j a_j^k` (line 763) and the polynomial `p_k(t)` of Section 8 (line 571);
`Q` is the rectangle and `Q = (1−e^{−2D})/X` in (eq:deltabounds); `N` (`N_mu`, the set `N` of `thm:compact`) and the
index set `N` of `prop:criterion` and the degree `N` of `lem:zeros`; `delta` and `delta_k`; `S` (sphere) and
`S_j(theta)`; `sigma` (section) and `sigma = log(cosh u/cosh v)` in `thm:B`; `P` and `P_rho`; `mathcal H_n` (a set)
and `H_n` (a number) differ only by the font. Rename at least `L_k` and `p_k` in Section 9.

**8. Introduction, lines 127–128 — typo.**
Quoted: "Items (4), (6) and (7) are the topological part; they use (1) and (2) as the description of the boundary
of the parameter space." Item (6) (`thm:index`) does not use (1) or (2) at all: its proof uses only `lem:nondeg`,
Newton's identities and additivity of the index. (Only (4) and (7) use the rigidity of the limits.)

**9. `thm:structure`, range of n — typo.**
The theorem is stated for n ≥ 2, the conjecture for n ≥ 3. For n = 2 the system is `x_1 + x_2 = 0` and `X_2` is
empty; for n = 3 the system (eq:Ek) is *exactly* `S_alpha` with `alpha = H+1` (`f_1 = 2r(H+1+r^2)`, `f_2 = r^2`, no
`b ≥ 1` terms), so `X_3` is empty by Theorem `thm:B` alone. A half-sentence would avoid the impression that (iii),
(iv) have content for n ≤ 3.

### Remarks that are not errors (optional strengthening)

(a) *Closed formula for the determinant in `thm:index` (ii).* In the notation of `lem:nondeg`
(`t = R^2 = 1/n`, `a_k = k g_k + t g_k'`, `b_k = t g_k'`), the vectors `w_l = (a*_j omega^{jl})_j`, l = 1..m, form a
unitary basis of `(C a*)^perp`, and in the coordinates `xi^_l` the differential is
`E_k = n R^k (a_k xi^_{n−k} + b_k conj(xi^_k))`. The real map splits into blocks `{k, n−k}`; a block with `k ≠ n−k`
has real determinant `(nR^k)^2 (nR^{n−k})^2 (a_k a_{n−k} − b_k b_{n−k})^2`, the block `k = n/2` has
`(nR^k)^2 (a_k^2 − b_k^2)`. Hence, in the complex orientations,

    det D sigma([a*]) = prod_{k=1}^m (n R^k)^2 · prod_{1 ≤ k < n/2} (a_k a_{n−k} − b_k b_{n−k})^2 · [a_{n/2}^2 − b_{n/2}^2]_{n even}  >  0.

This proves (ii) directly, without the deformation to the holomorphic section, for every system of the form of
`lem:nondeg`; for odd n the determinant is a square, so the index is +1 whenever the polygon is nondegenerate,
whatever the signs of `g_k'`. Checked: exact for n = 3 (`det = 16(3 delta + 2)^2/3`) and n = 4 (symbolic in
kappa, delta), and to 2e-49 relative for n ≤ 8 on the whole grid. A second independent consistency check: at
delta = 0 the zero set consists of exactly (n−1)! nondegenerate zeros (Theorem `thm:A`, `lem:nondeg`), each of index
±1, and their sum must be (n−1)!; this forces all indices to be +1.

(b) *`thm:index` does not need eps ≤ 1.* The proof uses only kappa = eps·delta ≥ 0 and delta ≥ 0, so (i)–(iii) hold
on the whole closed quadrant, i.e. also for shifts −1 ≤ H < 0. (Float search, script `negH_zeros`: for n = 4, 5 only
polygon classes were found there as well.)

(c) *Component-wise form of `thm:structure` (iii)*: see issue 2.

## Checks run

All scripts compute paths from `__file__`, write no files, and run in under 2 minutes of CPU each.

| Script | What it tests | Result | Arithmetic |
|---|---|---|---|
| `R5-index-structure_det_polygon.py` part (0) | my implementation of `F_k`, `G_k` against the definition: Fourier coefficients of `sum_j (H+|e^{i phi}−x_j|^2)^m` equal `(−1)^k E_k`; (eq:normalise); `F = delta^(m−k) G`; rotation, conjugation, permutation equivariance. 40 random configurations, n in {2,…,9}, including a point at 0 and a repeated point | max defects 4.6e-51, 5.2e-50, 1.4e-50, 2.9e-50 | mpmath 50 digits (not interval) |
| same, part (1) | determinant of the intrinsic derivative at polygon classes in the complex orientations: n = 2..8; all (n−1)! classes for n ≤ 5, 4 classes each for n = 6, 7, 8; (eps, delta) in {0, 1e-9, 1e-3, 0.1, 0.5, 1} × {0, 1e-30, 1e-12, 1e-6, 1e-3, 0.1, 1, 10, 1e3, 1e6, 1e12, 1e30} for `sigma_mu`, and eta = 1/delta in {0 (delta = infinity), 1e-30, …, 1e12} for `sigma~_mu`; Jacobian from Wirtinger derivatives and, independently, from 50-digit central differences | 6210 determinants, **all > 0**; agreement with the closed formula ≤ 2.3e-49 (relative); Wirtinger vs finite differences ≤ 1.3e-32; `det sigma / det sigma~ = delta^(m(m−1))` to 6.7e-50; `dF[a*] = dF[i a*] = 0` to 3e-50 | mpmath 50 digits |
| same, part (1b) | smallest singular value of the intrinsic derivative over 11 × 26 × 2 grid points of the closed rectangle (`sigma` for delta ≤ 1, `sigma~` for delta ≥ 1) | n = 3: 1.63, n = 4: 0.946, n = 5: 0.275, n = 6: 0.047 (all attained at eps = delta = 0): uniformly nondegenerate | mpmath 50 digits |
| same, part (2) | the determinant in the affine chart `z_i = a_i/a_n` with holomorphic frames `a_n^k` of `O(k)`; n = 2..5, up to 6 classes, 8 parameter points incl. delta = 0, 1e-6, 1e6, delta = infinity | all positive; equals the predicted positive multiple of the determinant of part (1) to 1.3e-33 | mpmath 50 digits, finite differences |
| `R5-index-structure_symbolic.py` (1) | homogeneity of `F_k`; `G_k = eta^(m−k) F_k(a;eps/eta,1/eta)`; the three boundary systems; equivariance; n = 2..7 | all identities hold | exact (sympy) |
| same (2) | block determinants `(a a' − b b')^2`, `a^2 − b^2`; `det_R(z -> Az + B conj z) = det[[A,B],[conj B, conj A]]` | hold | exact |
| same (3), (3b) | `q_k = a_k a_{n−k} − b_k b_{n−k} = k(n−k) g_k g_{n−k} + k t g_k g_{n−k}' + (n−k) t g_{n−k} g_k'` has only positive coefficients in (kappa, delta, t) resp. (eps, eta, t), n = 2..9; exact rational evaluation on 6 × 12 × 2 parameter points, n = 2..12 | all positive, `a_k > b_k ≥ 0` | exact (sympy, Fractions) |
| same (4) | full determinant for n = 3, 4 with exact roots of unity and symbolic kappa, delta | equals the closed formula; polynomial with positive coefficients (3 resp. 15 terms); n = 3: `16(3 delta+2)^2/3` | exact |
| same (5)–(7) | `[h^m] prod (1+kh) = m!` (m ≤ 12); Newton's identities as polynomial identities (n ≤ 6); Bezout number = (n−1)! | hold | exact |
| `R5-index-structure_zero_count.py` (e) | number of labelled regular n-gons modulo S^1, n = 2..7 | 1, 2, 6, 24, 120, 720 | float (rounded keys) |
| same (a) | n = 2 toy section `a_1 + a_2 + c a_1^2 conj(a_2)` of `O(1)`: zeros by multi-start Newton and, independently, by winding numbers on a 1500² grid in two chart splittings; 8 values of c | signed count 1 in all cases; for c = 2, 3, 4.5, 8, 2+3i there are 3 zeros with indices +1, +1, −1; conjugation preserves the index (m = 1 odd) | float64 |
| same (b) | zeros of the paper's `sigma_mu` on CP^{n−1}, n = 3, 4 (9 values of mu incl. delta = 0, eps = 0, delta = infinity, H = 0 with delta = 0.05, 1, n, 30) and n = 5 (3 values); 500–1500 random starts plus the polygon seeds | only the (n−1)! polygon classes found, all of index +1; signed count (n−1)! in all 21 cases | float64, multi-start (completeness not guaranteed) |
| `R5-index-structure_zero_count_perturbed.py` (c) | weighted sections `sum_j w_j a_j^k g_k(|a_j|^2)` (same bundle, no polygon zeros), n = 3, 4, 2 weight vectors × 3 parameter points | signed count (n−1)! in all 12 cases; conjugate zeros have equal index | float64 |
| same (d) | non-holomorphic perturbations `c sum_j v_kj a_j^{k+1} conj(a_{j+1})`, n = 3 (c = 1, 12, 40) and n = 4 (c = 15, 40) | zeros of index −1 appear (e.g. n = 3, c = 40: 6 of index +1 and 4 of index −1; n = 4, c = 40: 21 and 15); signed count 2 resp. 6 in all cases; conjugate zeros have equal index (m = 2 even and m = 3 odd) | float64 |
| `R5-index-structure_negH_zeros.py` | zeros of `F(a;kappa,delta)` for kappa > delta (−1 ≤ H < 0), n = 4 (9 points), n = 5 (4 points) | only polygon classes, index +1 | float64 |
| `R5-index-structure_dependencies.py` | spot checks of quoted results: `V_inf ≥ D_1 > 0` (thm:A); pair kernel of `S_alpha` > 0 on 3000 samples (thm:B); all second differences ≥ 0 at `e^{2y_2} = 2n^3`, n = 3..20, 25, 30, 40 (thm:convex); `d_xE = diag(rho^(2m−k−1)) d_aF` (3.7e-26); n = 3 system equals `S_{H+1}`; `E_k` against `code/nrcore.py` (1.3e-14) | all as expected | mpmath 40 digits; last item float64 |

The float-only checks are numerical evidence; in particular a multi-start Newton search cannot certify that all
zeros were found. The rarest zero was hit at least 8 times in every run of part (b), and at least 11 times in
parts (c), (d); the runs are deterministic (fixed seeds).

## What I could not verify

1. The general local index theory quoted at lines 733–737 (index of a compact open subset of the zero set of a
   continuous section, additivity, total index = Euler number). I regard it as standard and did not re-derive it;
   I checked its consequences only in examples (signed counts above, including zeros of index −1). The paper gives
   no reference (issue 3).
2. Theorem `thm:explicitH` and Theorem `thm:convex`, on which the inclusion of the set `mathcal H_n` in
   `[0, n^3/2)` in `thm:structure` (ii) rests. I only spot-checked the conclusion of `thm:convex` on the boundary `e^{2y_2} = 2n^3` for n ≤ 40.
3. Theorems `thm:A`, `thm:B`, Proposition `prop:criterion`, Lemma `lem:local` and Theorem `thm:compact`, on which
   `thm:structure` (i) rests. I re-read these proofs as a reader and found no error, and spot-checked `thm:A` and
   `thm:B` numerically, but I did not referee them in depth (they belong to other referees).
4. `thm:structure` (iii), (iv) cannot be tested on examples: no non-polygonal solution is known (and none was
   found here for n ≤ 5, also for −1 ≤ H < 0). Their proofs are short and I checked them by hand.
5. Whether `X_n` is empty, i.e. the conjecture itself. Nothing in Section 9 claims it.
