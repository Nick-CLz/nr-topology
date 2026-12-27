# R08-topneg — Theorem 1.5 (`thm:topneg`), the paragraph after it, Section 9.6 (`sec:topneg`)

Object: `paper/main.tex`, lines 142–153 (statement and the paragraph after it) and 1362–1420 (chart `eq:Psi`, `eq:EPsi`,
Lemma `lem:square2`, proof of the theorem, closing remark). Section 8 (lines 768–866) was read and re-derived as far as it
is used. Theorems `thm:main`, `thm:negshift` (and `thm:kernelneg`, `thm:cosine`) were taken as given, as instructed.

## Verdict

**Correct, with minor fixes (wording only).** I found no false statement and no gap in Theorem `thm:topneg`, in the
paragraph after it, in Lemma `lem:square2` or in the two proofs. Every step was re-derived by hand; the identities were in
addition confirmed in exact arithmetic or with 40–80 digits by my own programs. The five issues listed below are one
imprecise sentence, one routine justification that is not written out, one clash of notation, one inexact
cross-reference and one omission in a list; none of them affects a statement or a proof. Nothing is claimed
that is not proved; the dependence on computation (through `thm:kernelneg`, for 5 ≤ n ≤ 29) is stated correctly in
line 183 and in the abstract.

Legend: **PROVED** = re-derived by hand; **EXACT** = computer algebra or exact integer/rational arithmetic;
**NUMERICAL** = floating point, digits and ranges given. Scripts are `code/referee/R08-topneg_1…6_*.py`
(each prints `ALL PASS`; run times 3–13 s, one process, no files read or written).

## What was checked, and how

### 1. The chart and identity `eq:EPsi` (lines 1367–1381)

* **The formula for E_k** (line 793): E_k = Σ_j x_j^k Σ_l γ_{k,l} ∣x_j∣^{2l}(H+1+∣x_j∣²)^{m−2l−k} is (−1)^k times the
  coefficient of e^{−ikϑ} of Σ_j (H+∣e^{iϑ}−x_j∣²)^m, for every real H and every x. PROVED (trinomial expansion).
  EXACT: sympy, n = 3,4,5, with x_j and conj x_j as independent symbols (script 1, A).
* **Bijection and inverse.** `(x,H) ↦ (a,β,s)` maps (C^n∖{0})×[−1,∞) bijectively onto S×[0,1)×(0,1), with inverse
  D=(1−β)/c, ‖x‖²=(1−β)²/c, 1+H=β(1−β)/c, c=s/(1−s). PROVED: 1−β=‖x‖²/D gives c=(1−β)/D; conversely the three formulas
  define ρ>0 and H ≥ −1 with 1+H+ρ²=(1−β)/c, and the chart returns (β,c). EXACT (script 1, B, B′; script 2, part I).
* **`eq:EPsi` for every k.** PROVED from H+1+∣x_j∣²=D(β+(1−β)∣a_j∣²) (which uses ‖x‖²=(1−β)D) and
  c^l=(1+c)^{l_k}s^l(1−s)^{l_k−l}. The parity of m−k plays no role: l_k is only the upper limit of l, and the last identity
  holds for 0 ≤ l ≤ l_k. EXACT: sympy identity of rational functions with N=Σ_j x_j conj(x_j), n = 3,4,5, all k, with a
  negative control (the exponent l_k+1 is rejected) (script 1, C). EXACT at Gaussian-rational points for
  n = 6,…,13, 16, 21, 30, 40, all k, H ≥ −1 including H = −1, 3078 cases; the two sides are computed independently (the
  left side by multiplying out the Laurent polynomial, without the coefficients γ_{k,l}) (script 2, part I).
* **Relation to the chart of Section 8.** c=αβ(1−β) for H > −1; Φ_k(a;α,β)=(1+c)^{l_k}Ψ_k(a;β,s); Ψ(a;β,0)=Φ(a;0,β).
  PROVED; EXACT (script 1, D–D‴).
* **H = −1.** β=0 ⇔ H=−1; `eq:EPsi` at H=−1 (D=‖x‖², c=1/‖x‖²). PROVED; EXACT (script 1, E‴; script 2).
* **Limit systems.** The points with s=1, and those with β=1 and s>0, are limits H → −1, ‖x‖ → 0. PROVED
  (‖x‖²=(1−β)²/c ≤ 1/c, 1+H=β(1−β)/c). For the corner (β,s)=(1,0) see issue 1.

### 2. Lemma `lem:square2` (lines 1383–1404)

* **Form of Lemma `lem:nondeg` on the whole closed square.** PROVED: for (β,s) ∈ [0,1]² the function
  g_k(τ)=Σ_l γ_{k,l}s^l(1−s)^{l_k−l}τ^l(β+(1−β)τ)^{m−2l−k} is a polynomial with nonnegative coefficients (so g_k′ ≥ 0),
  and g_k(τ) > 0 for τ > 0: the term l=0 is γ_{k,0}(1−s)^{l_k}(β+(1−β)τ)^{m−k} > 0 if s < 1 (also for β=0 and β=1), and for
  s = 1 the only term is γ_{k,l_k}τ^{l_k}(β+(1−β)τ)^{0 or 1} > 0. I re-derived Lemma `lem:nondeg` (a_k=kg_k+τg_k′ > b_k=τg_k′ ≥ 0;
  dE_k = nR^k(a_k ξ̂_{−k}+b_k conj ξ̂_k); the pair k, n−k forces ξ̂_k=ξ̂_{n−k}=0). NUMERICAL (script 4, 40 digits,
  central differences with h=1e−12): the differential formula, n = 3..7, error 3e−23; on a 6×6 grid of [0,1]² including the
  four corners and all edges (3×3 for n = 7,8,9): Ψ(a*)=0 to 1e−39, dΨ[a*]=dΨ[i a*]=0 to 2e−28, the restriction to (C a*)^⊥ is
  invertible (smallest singular value from 1.6 for n=3 down to 4e−5 for n=9) with positive determinant.
* **The four cases cover [0,1]².** PROVED: s=0; s=1; 0<s<1 with β<1; 0<s<1 with β=1.
* **Case 0<s<1, β<1.** PROVED: by the bijection, x=ρa with ρ²=(1−β)²/c has chart (a,β,s) for H=β(1−β)/c−1 ≥ −1, and by
  `eq:EPsi` E(x;H)=0 (the factor ‖x‖^kD^{m−k}(1+c)^{l_k} is positive). β=0 is H=−1, which Theorem `thm:negshift` covers
  (n ≥ 3; for n ≥ 3 that theorem alone suffices, `thm:main` is not needed).
* **Case s=0.** PROVED: Ψ(a;β,0)=Φ(a;0,β), and (0,β) ∈ 𝒬 for every β ∈ [0,1]. I re-read the proof of Proposition
  `prop:square` for α=0: β=1 by Newton's identities; 0 ≤ β < 1 by Proposition `prop:criterion` with f_k=r^k(β+(1−β)r²)^{m−k},
  w=r^m, τ ≤ ℓ, and the strict form of `thm:cosine` for L(ν)=(m−√ν)τ. The application is correct.
  NUMERICAL sanity (script 3, c): min V/(cosh mℓ−1) = 0.132 > 0 on a grid, n = 2..12.
* **Case 0<s<1, β=1.** PROVED: Ψ_k=(1−s)^{l_k}Σ_j a_j^kΣ_lγ_{k,l}c^l|a_j|^{2l}; hypotheses of `prop:criterion`: 𝒜=(0,∞),
  f_k(r)=r^kΣ_lγ_{k,l}c^lr^{2l} > 0 on 𝒜, f_k(0)=0 (k ≥ 1), w=r^m > 0, points a_j=0 are admitted by the proposition and
  a ≠ 0 on S, and the factor (1−s)^{l_k} > 0 may be dropped. With C=1/(√c r): g_k(C)=c^{−(m−k)/2}r^{−(m−k)}Σ_lγ_{k,l}c^lr^{2l},
  so f_k/w=c^{(m−k)/2}g_k(C(r)); the constants cancel in L_k, ½(w(r)/w(r′)+w(r′)/w(r))=cosh(m log(r/r′))=cosh(mτ) with
  τ=log(C_1/C_2), hence V(r,r′,θ)=𝒱(C_1,C_2,θ), and C(r) runs through (0,∞). EXACT for n=3,4,5 (script 1, E, E′);
  NUMERICAL, 50 digits, n = 3..12, 20, 31, 144 random (c,r,r′,θ) with c ∈ [1e−3,1e3]: |V−𝒱| ≤ 6e−50 relative, g_k computed
  independently as coefficient of w^k in (C+w+1/w)^m (script 3, a). Sanity for the quoted `thm:kernelneg` (double precision): 𝒱 > 0
  on a grid of 241 values of C ∈ [1e−3,1e3] × 721 values of θ for n = 3..12, and on a coarser grid (121 values of C, pairs
  with τ = 1e−3, 1e−2, 3e−2 added, 1441 values of θ) for n = 16, 24, 29, 30, 31, 40; the smallest value of
  (𝒱−F_n)/(cosh mτ−1) found is 0.67 for n=3 and 0.047 for n=40.
* **Case s=1.** PROVED: only l=l_k survives; m−2l_k−k is 0 or 1 according to the parity of m−k; f_k=r^m resp.
  r^{m−1}(β+(1−β)r²) are positive on (0,∞) for every β ∈ [0,1] and vanish at 0 (m ≥ 2); L_k=0 resp. ±(η(r)−η(r′));
  |rη′(r)| ≤ 1 for every β ∈ [0,1] (β=1 included), so τ ≤ ℓ; the indices with m−k odd are k=m−1,m−3,…, exactly ⌊m/2⌋ of
  them; with F_n ≥ 0, 0<c_k ≤ 1: V ≥ cosh(mℓ)−1−m(cosh τ−1) ≥ cosh(mℓ)−1−m(cosh ℓ−1) ≥ (m²−m)(cosh ℓ−1) > 0 for ℓ>0,
  m ≥ 2, since cosh(mℓ)−1=Σ_{i≥1}(mℓ)^{2i}/(2i)! ≥ m²(cosh ℓ−1). EXACT for the form of Ψ_k at s=1, n=3,4,5 (script 1, E″);
  NUMERICAL, 50 digits, n = 3..31, 576 random cases: closed form of V to 8e−50, all inequalities hold; on a grid
  (n = 3..12, 11 values of β, 25×25 radii, 721 θ) min V/((m²−m)(cosh ℓ−1)) = 1.35 ≥ 1 (script 3, b).
* NUMERICAL evidence for the lemma itself (script 5, double precision, not a proof): Levenberg–Marquardt search for zeros
  of Ψ(·;β,s) on S at 17 points of the closed square (4 corners, 4 edge midpoints, points at distance 1e−6 from the edges
  β=1 and s=1, interior points), n = 3,4,5: 1419 zeros found, all regular n-gons (distance ≤ 3e−8). Positive control: the
  same search for E(·;−2) on ρ²=n finds non-regular zeros for n = 3,4,5.

### 3. Proof of Theorem `thm:topneg` (lines 1406–1418) and the remark in line 1420

* **Zeros of σ_{H,ρ}, H ≥ −1.** PROVED from what is quoted: constant ⇔ E=0 for every real H (line 795), `thm:negshift`,
  and the count n!/n=(n−1)!. Regular n-gons are zeros for every real H: PROVED (E_k(x*)=R^kG_k(R²)Σ_jω^{jk}=0);
  NUMERICAL, 80 digits, also for H<−1 (script 2, part II).
* **Nondegeneracy, in particular H=−1.** PROVED: G_k(τ)=Σ_lγ_{k,l}τ^l(H+1+τ)^{m−2l−k} has nonnegative coefficients for
  H+1 ≥ 0 and G_k(τ) ≥ γ_{k,0}(H+1+τ)^{m−k} > 0 for τ>0; for H=−1, G_k(τ)=Σ_lγ_{k,l}τ^{m−k−l}. So `lem:nondeg` applies.
* **Sign of the determinant.** PROVED: d_xE(x*;H) is a polynomial in H, so the determinant of its restriction to the fixed
  space (C x*)^⊥ is continuous on [−1,∞); it has no zero by the previous point; for H ≥ 0 the section is
  diag(ρ^kD^{m−k})·σ_{α,β} after the scaling x=ρa, which multiplies the determinant by a positive number; the convention
  (real determinant with respect to the complex orientations of (C x*)^⊥ and C^m) is the one of the proof of
  `thm:topology`(i). Second derivation, independent of the homotopy: in the coordinates ξ̂_1,…,ξ̂_m of `lem:nondeg` the map
  splits into blocks (ξ̂_{n−k},ξ̂_k) ↦ (a_kξ̂_{n−k}+b_k conj ξ̂_k, a_{n−k}ξ̂_k+b_{n−k} conj ξ̂_{n−k}); the real determinant of
  ζ ↦ Aζ+B conj ζ is det[[A,B],[conj B,conj A]], and with respect to an orthonormal complex basis of (C x*)^⊥ I get
  det = n^m R^{m(m−1)} · Π_{k<n/2}(a_ka_{n−k}−b_kb_{n−k})² · (a_{n/2}²−b_{n/2}² if n is even),
  which is positive whenever a_k>b_k ≥ 0. NUMERICAL (script 4): finite-difference determinants agree with this formula to
  1e−19 for n = 3..9; positive for H ∈ {−1, −1+1e−6, −0.9, −0.5, 0, 1, 50}, three norms, n = 3..8, and on the grid
  H = −1, −0.95, …, 10 for n = 3..12; positive on the closed square for Ψ.
* **Compactness.** PROVED: Ψ is a polynomial in (a, conj a, β, s), hence C^1 on C^n×[0,1]² including edges and corners. The
  proof of `lem:local` uses exactly: joint continuity of d_aΦ; Φ(ζa*;·)=0 for ζ ≠ 0 and all parameters near the base point;
  injectivity of d_aΦ(a*) on (C a*)^⊥ at the base point. All three hold for Ψ by `lem:square2`. The contradiction argument of
  `thm:topology`(ii) then goes through on the compact set S×[0,1]² (dist ≤ 2 forces Ψ(a^{(i)})→0). The constant C_n′ depends on
  n only, because every (x,H) with x ≠ 0, H ≥ −1 has its chart in S×[0,1)×(0,1).
* **Final estimate.** PROVED: |Ψ_k|=|E_k|‖x‖^{−k}D^{k−m}(1+c)^{−l_k} ≤ |E_k|‖x‖^{−k}D^{k−m} and dist(x,𝓡_n) ≤ ‖x‖dist(a,𝓡_n∩S)
  give literally the inequality of `thm:topology`(ii) (D=1+H+‖x‖², m−k=n−1−k). The remark in line 1420 (division of the
  k-th term by (1+c)^{2l_k}) is correct. NUMERICAL (script 5, Monte Carlo, lower estimates of C_n′ only):
  sup dist/|Ψ| ≈ 1.25 (n=3), 3.5 (n=4), 7.4 (n=5), largest at the old corner (β,s)=(0,0), bounded near the new edges;
  the estimate in the variables (x,H) for H=−1, −1+1e−9, −1+1e−3, −0.5 and ‖x‖=1e−3…1e3 gives 1.25, 3.6, 8.6.
* **Part (ii).** PROVED: |x_j|=R=√(−1−H) gives H+|z−x_j|²=−2Re(z conj x_j) and ‖x‖²=nR²=ρ²; n even: pairs ±x cancel in an
  odd power; n odd: an even power does not see x_1 ↦ −x_1; neither configuration is a regular n-gon. NUMERICAL, 60 digits,
  n = 3..8, H = −1.01, −2, −37.5 (script 6). "If and only if H ≥ −1": for H ≥ −1 by (i); for H<−1 the (n−1)! classes of
  regular n-gons of norm ρ plus at least one more class. Correct.

### 4. The paragraph after the theorem (line 153)

Correct. The section is not holomorphic for n ≥ 3 (E_k contains |x_j|² for k<m), so the Euler number only gives the signed
count. Illustration (script 6, information only): for n=3, H=−2, ρ²=3 a random search finds 14 classes of zeros. The 2
regular ones have index +1 each (formula in 3: a_1a_2−b_1b_2=4 ≠ 0), and the Euler number is 2; so the further zeros (12
classes were found), if they are isolated, have indices adding up to 0, which is the situation the paragraph describes.
For n=4, H=−2 the regular 4-gons with R²=0.75 have index −1 (a_2=0.75<b_2=2.25; script 4, item 4): for H<−1 the
description also fails at radii other than the one in (ii). Neither fact is claimed in the paper; both are consistent
with it.

### 5. The paper's own program

After forming the opinion above I ran `python3 code/check_proof.py shifttopology` (30 s, all checks passed). It contains
what Remark `rem:computer` (line 1453) says: `eq:EPsi`, determinant signs for 3 ≤ n ≤ 7, the two kernels, and a zero
search for n ≤ 5.

## Issues

1. **minor (wording), lines 1380–1381.** "while the points with $\beta=1$ or $s=1$ belong to the limit $H\to-1$,
   $\|x\|\to0$." Read literally this includes the corner (β,s)=(1,0), for which it is not true: the pairs
   (x,H)=(a/j,0), j=1,2,…, have β=1/(1+j^{−2})→1 and c=j^{−2}/(1+j^{−2})²→0, hence s→0, with H=0 fixed. The sentence is
   true for s=1 and for β=1, s>0 (then ‖x‖²=(1−β)²/c→0 and 1+H=β(1−β)/c→0). The corner is already covered by "s=0", so
   nothing in the proof is affected.
   Fix: "while the points with $s=1$, and those with $\beta=1$ and $s>0$, belong to the limit $H\to-1$, $\|x\|\to0$."
2. **minor (routine justification), line 1417.** "For even $n$ they form a family which depends on the arguments of the
   $n/2$ pairs." The theorem asserts infinitely many zeros of a section over CP^{n−1}, that is, modulo rotation; the
   sentence does not say why the family is infinite modulo rotation. Fix: add "; as $n\ge4$ there are at least two pairs,
   and the quotient of a point of the first pair by a point of the second is invariant under rotation and can be any
   number of modulus $1$, so the family contains infinitely many zeros modulo rotation."
3. **typo, line 1376.** "into the formula for $E_k$ at the beginning of Section~\ref{sec:topology}". The formula is the
   first sentence of the second subsection of Section 8 (line 793, "A compact family of systems"); Section 8 begins with
   Lemma `lem:nondeg`. Fix: "into the formula for $E_k$ that precedes \eqref{eq:Phi}".
4. **minor (notation), line 1414.** "$|\Psi(a;\beta,s)|\ge c\,\dist(a,\mathcal R_n\cap S)$ with some $c>0$." In Section 9.6
   the letter c is the chart variable ‖x‖²/D²=s/(1−s) (lines 1373, 1375, 1391, 1395; it enters line 1415 through
   `eq:EPsi` and reappears in line 1420). Fix: "$|\Psi(a;\beta,s)|\ge\varepsilon\,\dist(a,\mathcal R_n\cap S)$ with some
   $\varepsilon>0$".
5. **typo, line 70.** "it leads to further results: Theorem~\ref{thm:cosine}, Theorem~\ref{thm:topology} and
   Theorem~\ref{thm:negshift}." Theorem `thm:topneg` is missing from this list (it is listed in line 201).
   Fix: "…, Theorem~\ref{thm:topology}, Theorem~\ref{thm:negshift} and Theorem~\ref{thm:topneg}."

Suggestions (not issues):

* The sign of the determinant in the proof of (i), and in the proof of `thm:topology`(i), follows directly from the block
  formula in 3 above, without the homotopy to β=1 and without the continuity in H.
* Line 150, "So the number of zeros of this section is equal to the Euler number $(n-1)!$ of the bundle for every
  $\rho>0$ if and only if $H\ge-1$." The statement is correct; "this section" refers back to (ii), where H<−1 and ρ has one
  value. A self-contained wording would be: "So, for real $H$, the section given by $E_1(\cdot\,;H),\dots,E_{n-1}(\cdot\,;H)$
  on the sphere $\|x\|=\rho$ has exactly $(n-1)!$ zeros for every $\rho>0$ if and only if $H\ge-1$."

## Not verified

* Theorems `thm:main`, `thm:negshift`, `thm:kernelneg` and `thm:cosine` were taken as given. The count of zeros in (i), the
  estimate, and the cases "0<s<1, β<1", "β=1" and "s=0" of Lemma `lem:square2` rest on them; for 5 ≤ n ≤ 29 therefore on the
  computation of Section 9.2. Independent of them are: the nondegeneracy and index statement, the case s=1, and part (ii).
* The standard facts from topology (c_m of O(1)⊕…⊕O(n−1) equals (n−1)! times the generator; Euler number = sum of the
  indices of a section with nondegenerate zeros; the intrinsic derivative) were not re-proved, only checked for
  consistency (the holomorphic system β=1 has (n−1)! simple zeros).
* The zero search and the values of sup dist/|Ψ| are floating-point evidence for n ≤ 5 only; they prove nothing and give
  only lower estimates of C_n′. No explicit value of C_n′ follows from the paper or from this report.
* I did not compile the LaTeX source; the labels referred to in Section 9.6 all exist.
* Whether Theorem `thm:topneg` is new was not examined; the paper does not claim it (line 201).

## Scripts

Run from the repository root with `python3 code/referee/<name>`:

| script | content | kind | time |
|---|---|---|---|
| `R08-topneg_1_EPsi_symbolic.py` | formula for E_k, chart and inverse, `eq:EPsi`, `eq:EPhi`, the specialisations β=1, s=1, s=0, H=−1; n = 3,4,5 | EXACT (sympy) | 3 s |
| `R08-topneg_2_EPsi_larger_n.py` | `eq:EPsi`, chart and inverse at Gaussian-rational points, n = 6..40; regular n-gons are zeros (80 digits) | EXACT / NUMERICAL | 9 s |
| `R08-topneg_3_kernels.py` | the kernels for β=1 (equal to 𝒱) and s=1 (closed form and bounds); sanity grids for 𝒱 and for the edge s=0 | NUMERICAL (50 digits; grids in double precision) | 5 s |
| `R08-topneg_4_nondeg_index.py` | Lemma `lem:nondeg`, kernel C a*, sign of the determinant on [0,1]² and for H ≥ −1, closed form of the determinant | NUMERICAL (40 digits) | 8 s |
| `R08-topneg_5_zeros_stability.py` | zero search for Ψ on S, positive control for H<−1, Monte-Carlo values of dist/∣Ψ∣ | NUMERICAL (double precision), evidence only | 13 s |
| `R08-topneg_6_part_ii.py` | part (ii): the further zeros for H<−1, their norm, infinitely many classes for even n | NUMERICAL (60 digits) | 7 s |
