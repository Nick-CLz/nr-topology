# R1-prelim-pair — referee report on Sections 2, 3, 4 of `paper/main.tex`

Assigned part: `sec:prelim` (Fourier system, functions h_k, reduction to H = 0, Fejér kernel),
`sec:pair` (radial systems, pair criterion, PC(n)), `sec:convex` (cosine sums with convex coefficients).
Line numbers refer to `paper/main.tex` as read on 2026-12-25 (939 lines). The LaTeX was read as source
(no LaTeX installation). I found no error in `notes/BRIEF.md` sections 0–2 as far as they concern this part
(the brief's "pair identity … = 0" tacitly assumes that all points are nonzero; the paper's form
`eq:pairidentity`, with right-hand side −(n−n')Σφ_m², is the precise one).

## Verdict

**Correct with minor fixes. No fatal error and no gap in any numbered statement of Sections 2–4.**

I re-derived every displayed identity and every proof step by hand and then checked it by machine
(exact symbolic/rational checks where possible, 50–200 digit mpmath otherwise; see "Checks run").
Statement by statement:

| item | result |
|---|---|
| `eq:fk` (integral = multinomial sum; f_k>0, f_k(0)=0, f_m=r^m) | correct |
| `lem:fourier`, including the sign (−1)^k and the "iff" | correct |
| `eq:hk` and the listed properties of h_k (even, positive, increasing, h_k(0)=C(2m,m−k), asymptotics, h_m=1) | correct |
| `lem:reduction`: f_k(r)=r^m h_k(Y_H(r)); Y_0=\|log r\|; minimum of Y_H; `eq:Ylip` and its strictness for H>0 | correct |
| Fejér kernel: closed form, F_n(0)=n, zero set, extremal property | correct (the extremal property is quoted without proof or reference — Issue 2) |
| `def:system`, `eq:Vcosh` | correct |
| `prop:criterion`: `eq:directed`, `eq:pairidentity`, points at the origin, repeated points, final step | correct |
| `rem:forced` | correct |
| `eq:VH` | correct |
| `def:PC` and the paragraph after it | the inequality V_0(r,s,θ) ≥ V_0(e^{\|log r\|},e^{\|log s\|},θ) is correct, also when log r and log s have opposite signs; the inference "so PC(n) implies (pairpos)" omits the case s = 1/r (Issue 1, minor; the complete argument is in the proof of `thm:transfer`) |
| `lem:convex` (`eq:abel`, coefficient bookkeeping, lower bound D_1) | correct |

The issues below are one omitted (trivial) case in an unnumbered paragraph, one classical fact quoted
without proof or reference, and wording/notation. None of them affects a later result.

## Issues

**1. (minor) Lines 302–304, paragraph after `def:PC`.**
Quoted: "V_0(r,s,θ) ≥ V_0(e^{|log r|},e^{|log s|},θ), with equality if log r and log s have the same sign;
so PC(n) implies (pairpos) for φ=f at H=0".
The inequality is right: both sides have the same L_k (because Y_0(e^{|log r|}) = |log r|), so by `eq:VH`

    V_0(r,s,θ) − V_0(e^{|log r|}, e^{|log s|}, θ) = cosh(m(log r − log s)) − cosh(m(|log r| − |log s|)) ≥ 0,

by the reverse triangle inequality; it is 0 iff (log r)(log s) ≥ 0, and when the signs are opposite it equals
cosh(m(|log r|+|log s|)) − cosh(m(|log r|−|log s|)) = 2 sinh(m|log r|) sinh(m|log s|) > 0 (checked, P6a).
So the displayed inequality is correct in all cases. What is missing is the case |log r| = |log s| with r ≠ s, i.e. s = 1/r ≠ 1.
There the comparison point is on the diagonal, V_0(ρ,ρ,θ) = F_n(θ), which vanishes at the Fejér zeros,
and PC(n) (stated for s < r) says nothing; "≥" then only gives V_0 ≥ 0, not > 0 (P6b exhibits this:
n = 3, r = 1.3, θ = 2π/3: comparison value 0, V_0(r,1/r,θ) = 0.603…). The sentence also uses silently
the symmetry V_0(r,s,θ) = V_0(s,r,θ), since PC(n) is formulated only for s < r.
*Fix:* replace "so PC(n) implies …" by: "Hence, if |log r| ≠ |log s|, PC(n) and the symmetry
V_0(r,s,θ)=V_0(s,r,θ) give V_0(r,s,θ) > 0. If |log r| = |log s| and r ≠ s, then s = 1/r ≠ 1, all L_k vanish
and V_0(r,s,θ) = cosh(2m log r) − 1 + F_n(θ) > 0. So PC(n) implies (pairpos) …" — or simply refer forward
to Theorem `thm:transfer` with H = 0, whose proof treats exactly this case (as does `cor:pairsfar`).
Nothing downstream depends on the paragraph as written.

**2. (minor) Lines 229–230 (used in `rem:forced`, lines 285–287).**
Quoted: "Recall also that F_n is extremal: if T is a nonnegative trigonometric polynomial of degree at most
n−1 with mean value 1, then T(0) ≤ n, with equality only for T=F_n."
True, but stated without proof or reference, and the equality case is what `rem:forced` needs.
*Fix:* add a reference (it is Fejér's classical inequality; I did not look one up) or this two-line proof:
for degree ≤ n−1 the n-point rule is exact, (1/n) Σ_{l=0}^{n−1} T(2πl/n) = 1, hence
T(0) = n − Σ_{l=1}^{n−1} T(2πl/n) ≤ n. Equality forces T(2πl/n) = 0 for 1 ≤ l ≤ n−1; these are minima of
T ≥ 0, hence double zeros, so z^{n−1}T is a polynomial of degree ≤ 2n−2 divisible by
((z^n−1)/(z−1))^2, i.e. T = c·F_n, and c = 1 by the mean value. (Alternative: Fejér–Riesz T = |P|^2 and
Cauchy–Schwarz.) Checked numerically (F3i–F3iii).

**3. (minor, wording) Lines 219–221.**
Quoted: "the radial functions of the shifted problem are those of the unshifted problem evaluated at a
'mapped radius' e^{Y_H(r)} ≥ 1, up to the factor r^m."
The factor is not r^m: with ρ = e^{Y_H(r)} one has f_k^{(H)}(r) = (r/ρ)^m f_k^{(0)}(ρ).
*Fix:* "… f_k^{(H)}(r)/r^m = f_k^{(0)}(ρ)/ρ^m with ρ = e^{Y_H(r)} ≥ 1; the factor (r/ρ)^m does not depend
on k." (This k-independent factor is exactly what produces the bracket in `eq:transfer`.) It may also help
to record Y_H(r) = Y_H((H+1)/r), which explains the case Y_H(r) = Y_H(s), r ≠ s, in the proof of `thm:transfer`.

**4. (minor) Lines 150–151, 172, 242–243: θ_j is undefined when x_j = 0.**
"write x_j = r_j e^{iθ_j} with r_j = |x_j| ≥ 0" and then E_k, "solution of φ", K_φ(r_j,r_i,θ_j−θ_i) use θ_j.
*Fix:* add "(θ_j arbitrary if r_j = 0; nothing depends on this choice, because f_k(0) = φ_k(0) = 0 for
k ≥ 1 and K_φ(0,R,θ) ≡ 1)". Equivalently E_k(x) = Σ_j x_j^k G_k(|x_j|^2) is a polynomial in x, x̄ — a form
that is used later anyway (`eq:Ffamily`).

**5. (minor) After `eq:Vcosh` (lines 250–254): the symmetries of V_φ are used but never stated.**
V_φ(r,s,θ) = V_φ(s,r,θ) = V_φ(r,s,−θ) (immediate from `eq:Vcosh`, since swapping r and s changes the sign of
every Λ_k). This is needed whenever PC(n), stated for s < r, is applied to an unordered pair (paragraph
after `def:PC`; proof of `thm:transfer`, case Y_H(r) < Y_H(s)).
*Fix:* add the sentence "V_φ is symmetric in (r,s) and even in θ" after `eq:Vcosh`.

**6. (typo) Line 317, `eq:abel`.**
`S_j(\theta)=\sum_{|i|<j}(j-|i|)e^{ii\theta}`: the summation index i collides with the imaginary unit
(the source really reads `e^{ii\theta}`). *Fix:* `\sum_{|l|<j}(j-|l|)e^{il\theta}`. Also, the closed forms
(sin(jθ/2)/sin(θ/2))^2 here and (1/n)(sin(nθ/2)/sin(θ/2))^2 at line 226 are to be read by continuity at
θ ∈ 2πZ (values j^2 and n); one word ("for θ ∉ 2πZ") suffices.

**7. (typo/cosmetic) Notation introduced in Sections 2–4 that is re-used later with another meaning.**
D_j (second differences, `lem:convex`) vs D = y_1 − y_2 (`thm:convex` in `sec:explicit`, and `sec:open`);
L_k (`eq:VH`) vs the line bundles L_k (`sec:degree`); F_n (Fejér kernel) vs F_k(a;κ,δ) (`eq:Ffamily`);
N (index set in the proof of `prop:criterion`) vs N (non-polygonal set in `thm:compact`) vs N = m−k
(`lem:zeros`); `\varphi` is the angle of z in `lem:fourier` and a function in the proof of `thm:A`.
No mathematical consequence.

### Things I checked specifically and found correct (no change needed)

* **Sign (−1)^k in `lem:fourier`.** (A + 2r cos ψ)^m = Σ_{|k|≤m} f_{|k|}(r) e^{ikψ}; putting ψ = φ − θ_j + π gives
  (A − 2r cos(φ−θ_j))^m = Σ_k (−1)^k f_{|k|}(r_j) e^{ik(φ−θ_j)}; the coefficient of e^{−ikφ} is (−1)^k f_k(r_j)e^{ikθ_j}.
  Exact check: the coefficient of z^{−k} in (H+1+x x̄ − x̄ z − x/z)^m is (−1)^k x^k G_k(x x̄) for m ≤ 8 (B1).
* **`eq:Ylip` and strictness.** (dY/du)^2 = (H+1)sinh^2u / ((H+1)sinh^2u + H) < 1 for every u when H > 0
  (Y_H is smooth because cosh Y_H ≥ √(H+1) > 1), so |Y_H(r) − Y_H(s)| < |log r − log s| for r ≠ s. For H = 0
  equality holds exactly when log r and log s do not have opposite signs. The strictness is not uniform
  (the ratio tends to 1 as u → ±∞ or H → 0), which the paper does not claim.
* **`eq:directed`, `eq:pairidentity`.** For an arbitrary configuration (not necessarily a solution) and
  arbitrary positive radial data, with E_k = Σ_{j∈N} φ_k(r_j)e^{ikθ_j} and
  res_i = Σ_k (2c_k/φ_k(r_i)) Re(e^{−ikθ_i}E_k):
  Σ_{j=1}^n K_φ(r_j,r_i,θ_j−θ_i) = n + res_i; the term j = i is F_n(0) = n and each point at the origin
  contributes K_φ(0,r_i,·) = 1, so Σ_{j∈N, j≠i} K_φ = −(n−n') + res_i; multiplying by φ_m(r_i)^2, summing over
  i ∈ N and pairing (i,j) with (j,i) (K_φ even in θ) gives
  Σ_{{i,j}⊂N} 2φ_m(r_i)φ_m(r_j)V_φ(r_i,r_j,θ_i−θ_j) = Σ_{i∈N} φ_m(r_i)^2 (−(n−n') + res_i).
  With res_i = 0 these are `eq:directed` and `eq:pairidentity`, including the factor 2 and the argument order
  of V_φ. Verified as exact rational-function identities for n ≤ 5 (P2x), at 50 digits on 180 random
  configurations (P2), and on genuine non-polygonal solutions of ad hoc radial systems (P3).
* **Points at the origin / repeated points.** Zero points enter only through K_φ(0,R,·) = 1, i.e. through the
  right-hand side −(n−n')Σφ_m^2; n' = 1 gives an empty left-hand side and a negative right-hand side, so it is
  excluded too. A repeated nonzero point gives the pair term 2φ_m(r)^2 F_n(0) = 2nφ_m(r)^2 > 0 and is excluded by
  "every pair term vanishes". Both mechanisms are visible in the constructed examples (P3).
* **Final step of `prop:criterion`.** θ_j − θ_1 = 2πl_j/n with l_1 = 0 and l_i ≢ l_j (mod n) for i ≠ j: n pairwise
  distinct residues mod n are all residues, so the points are all n vertices R e^{iθ_1}ω^l (brute force n ≤ 7, P7).
* **`rem:forced`.** With multipliers γ_k and weights λ_i > 0 the identity is
  Σ_{pairs}[λ_i K^γ(r_j,r_i,·) + λ_j K^γ(r_i,r_j,·)] = Σ_{i∈N} λ_i (n' − T_γ(0)) on solutions, T_γ = 1 + 2Σγ_k cos kθ
  (P4). The argument needs T_γ ≥ 0 and T_γ(0) ≥ n, hence T_γ = F_n by Issue 2; the weights are free, and
  λ = φ_m^2 is (up to a constant) the only choice making the k = m coefficient equal to c_m. Correct.
* **`lem:convex`.** Coefficient of e^{ikθ} (k ≥ 0) in Σ_j D_j S_j is Σ_{j>k}(j−k)D_j; the coefficient of d_i in
  it is 1 (i = k), 2−2 (i = k+1), (i+1−k) − 2(i−k) + (i−1−k) = 0 (i ≥ k+2) and no d_i with i < k occurs. Exact
  for symbolic d_0..d_N, N ≤ 12 (L1), and for 300 random rational sequences (L2). The hypothesis "D_j ≥ 0 for
  all j ≥ 1" includes the last indices (D_{N+1} = d_N for a sequence ending at d_N), which the later
  applications do check (D_m, D_n).
* **Edge cases.** n = 2 (m = 1: f_1 = r, V = cosh Λ_1 + cos θ, F_2 = 1 + cos θ), n = 3, k = m (f_m = r^m, h_m = 1,
  L_m = 0), r = s, r = 1 with H = 0 (Y = 0, where Y_0 is not differentiable), r = √(H+1), s = (H+1)/r, x_j = 0,
  x_i = x_j, even n: all covered by the scripts; nothing breaks.

## Checks run

All scripts are in `code/referee/`, compute their paths from `__file__`, read and write no files, and exit
with status 0 only if every check passes. "EXACT" = sympy polynomial/rational identities or Python
`Fraction`s; "MP" = mpmath at the stated number of digits (high precision, **not** interval arithmetic);
"float" = double precision, evidence only. All checks passed.

| script (runtime) | what it tested | result | kind |
|---|---|---|---|
| `R1-prelim-pair_fourier.py` (7 s) | (A1) `eq:fk` = coefficient of w^{±k} in (A + r(w+1/w))^m, m ≤ 9, symbolic A, r | pass | EXACT |
| | (A2,A3) integral in `eq:fk` vs closed form, m ≤ 20, incl. r = 0, r = 1, H = 0; f_k > 0, f_k(0) = 0, f_m = r^m | pass (rel. err ≤ 4e-130) | MP 200 |
| | (B1) coefficient of z^{∓k} of (H+\|z−x\|^2)^m on \|z\|=1 is (−1)^k x^k G_k(\|x\|^2) resp. its conjugate, m ≤ 8, symbolic x, x̄, H | pass | EXACT |
| | (B2) Fourier coefficients of f_x vs (−1)^k E_k(x) with f_k from the integral definition; n ∈ {2,3,4,5,8,13}; zeros and repeated points | pass (≤ 4e-121) | MP 120 |
| | (B3) regular n-gons give E_k = 0 | pass | MP |
| | (C1) `eq:hk` = coefficient of w^k in (q+1/q+w+1/w)^m; evenness; h_k(0) = C(2m,m−k); h_m = 1; top coefficient C(m,k); positivity of coefficients; m ≤ 10 | pass | EXACT |
| | (D1) Σ_b m!/(b!(b+k)!(m−2b−k)!)(2cosh y)^{m−2b−k} = h_k(y), m ≤ 10 (this is `lem:reduction`) | pass | EXACT |
| | (D2) f_k(r) = r^m h_k(Y_H(r)) for m ∈ {1,2,5,9,30}, random H ∈ [0,10^4], r ∈ [e^{-9},e^{9}], plus (H,r) = (0,1), r = √(H+1) | pass (≤ 4e-59) | MP 60 |
| | (D3) cross-check with `code/nrcore.log_f_direct` | pass (1e-14) | float |
| | (E1–E3) Y_0 = \|log r\|; Y_H ≥ arccosh√(H+1) with equality only at √(H+1) (sampled); formula for dY_H/du | pass | MP 60 |
| | (E4,E5) `eq:Ylip`: 20000 random pairs with H > 0 (incl. close pairs and near-mirror pairs): strict in every case, smallest 1 − ratio = 5.8e-17 > 0; H = 0: equality iff same sign | pass | MP 60 |
| `R1-prelim-pair_fejer.py` (1.5 s) | (F1,F2) closed form of F_n (n ≤ 12 exact; n ≤ 200 at random angles), F_n(0) = n, zero set | pass | EXACT + MP |
| | (F3i) T = \|P\|^2, deg P ≤ n−1: T(0)/mean ≤ n | pass | float |
| | (F3ii,iii) LP: maximise T(0) over real trigonometric polynomials (cos and sin terms) of degree ≤ n−1, mean 1, ≥ 0 on a grid; optimum = n (n = 2..11), optimiser → F_n as the grid is refined | pass | float |
| `R1-prelim-pair_pair.py` (12 s) | (P1) `eq:Vcosh` vs `eq:V`; symmetry in (r,s); V(r,r,·) = K(R,R,·) = F_n | pass (4e-50) | MP 50 |
| | (P2) `eq:directed`, `eq:pairidentity` in residual form, 180 random configurations with zeros, repeated points, equal radii, n ∈ {2,3,4,5,6,9} | pass (7e-49) | MP 50 |
| | (P2x) the same identities and `eq:Vcosh` as exact rational identities (symbolic radial data and angles), n = 2..5, with points at the origin | pass | EXACT |
| | (P3) genuine non-polygonal solutions of ad hoc radial systems (radial data found by LP): n = 4 (n' = 4), n = 5 (one zero), n = 6 (two zeros), n = 5 (repeated point), n = 6 (repeated point + zero), n = 5 and 7 (two points on one circle): both identities hold as printed, right-hand side −(n−n')Σφ_m^2, negative pair terms occur only for r_i ≠ r_j | pass (1e-14) | float |
| | (P4) `rem:forced`: general γ_k, λ_i | pass (4e-50) | MP 50 |
| | (P5) `eq:VH`: V_f from `eq:V` + `eq:fk` vs the cosh formula with h_k(Y_H); n ≤ 25; incl. r = s, r = 1, s = (H+1)/r | pass (2e-60) | MP 60 |
| | (P6a) difference identity of Issue 1 from the definitions only; ≥ 0; = 0 iff same sign; > 0 for opposite signs | pass | MP 60 |
| | (P6b) s = 1/r: comparison value F_n(2πl/n) = 0, V_0(r,1/r,·) = cosh(2m log r) − 1 + F_n | pass | MP 60 |
| | (P7) final combinatorial step, n ≤ 7 | pass | EXACT |
| | (P8) NR system at regular polygons: E_k = 0 and all pair terms vanish | pass | MP 50 |
| `R1-prelim-pair_abel.py` (3 s) | (L1) `eq:abel` coefficientwise for symbolic d_0..d_N, N ≤ 12 | pass | EXACT |
| | (L2) 300 random rational finitely supported sequences + the literal bookkeeping of the proof | pass | EXACT |
| | (L3) S_j: sum form = \|1+…+z^{j−1}\|^2 (j ≤ 12), = (sin(jθ/2)/sin(θ/2))^2, S_j(0) = j^2 | pass | EXACT + MP |
| | (L4) `eq:abel` at random angles, θ → 0, θ = 0, θ = π; 200 random sequences | pass (4e-51) | MP 50 |
| | (L5) lower bound D_1 on 300 random convex sequences; counterexample when one D_j < 0 | pass | MP 50 |
| | (L6) index conventions for the sequence of `thm:A` (D_m, D_n, D_j = 0 for j > n, n = 2 included) | pass | MP 50 |
| `R1-prelim-pair_consistency.py` (10 s) | (C1) the directed kernel of the limit system changes sign between n = 18 and n = 19, d/dx Λ(1,2π/n) = −2m + 1/sin^2(π/n) — agrees with the literature summary in the project archive | pass | float |
| | (C2) PC(n) on a grid for n = 2..12 (min V_0/(cosh mD − 1) = 1.0, 0.833, 0.444, …, 0.132); nrcore evaluation vs definitions | pass | float (+MP spot checks) |
| | (C3) attempt to break `prop:criterion` + `lem:fourier` end to end: 480 random-start least-squares solutions of the NR system (n = 3,4,5; H = 0, 1.3; scale-free residual < 1e-9; starts with a point near 0 or two coincident points included): all are regular n-gons | pass | float |

Side observation from (P3) (not needed by the paper): no radial system has a solution with exactly one or
two nonzero points when n ≥ 3, nor with exactly three when n ≥ 4 (the conditions for k = 1, 2 force all
three angular gaps into (π/2, π), and then the directions e^{3iθ_j} cannot balance); a 200000-sample search
agrees. So the smallest genuine example with a point at the origin has n = 5, n' = 4.

Two failures occurred while developing the scripts and were errors of my harness, not of the paper:
a 40-digit comparison of the integral in `eq:fk` when f_k(r) is 50 orders of magnitude smaller than the
integrand (fixed by working at 200 digits), and a solver test that accepted tiny configurations as
"solutions" because the residual was not scale-free (fixed by dividing E_k by Σ_j f_k(r_j)).

## What I could not verify

* **Attributions and literature claims** (lines 236–238, 304–306): that the directed identity is Shmalo's
  and the paired identity Khandhawit's, that PC(n) "has been certified for 3 ≤ n ≤ 606", and that the matrix
  condition fails at n = 607. No web access; I only compared with the unverified paraphrase in
  `reference/nr-conjecture/reports/preprints.md`, with which the paper is consistent, with one caveat:
  that summary says Khandhawit works at H = 0 only and that Shmalo's identity is stated at an outermost
  point. If so, "for the functions (fk)" at line 237 over-attributes the paired form (and the directed
  form at an arbitrary base point) for H > 0; "(paired form, for H = 0)" would be safer. To decide this I
  would need the two preprints. (The same summary reports that Khandhawit calls the pair weights "forced";
  `rem:forced` says they are not. The paper's statement is the mathematically correct one, check P4.)
* **Reference [Zygmund, Ch. V]** (line 330): from memory the convex-coefficient theorem is in vol. I,
  Ch. V, §1; not checked against the book.
* **General m.** The exact machine checks cover m ≤ 8–12 (and numerical ones m ≤ 30); for general m the
  statements rest on my hand re-derivation of the (short) proofs, which I found complete.
* **PC(n) itself** is not a claim of Sections 2–4; I only ran a float grid for n ≤ 12 (C2).
* mpmath checks are high precision but not interval arithmetic; the LP and solver experiments are float.
* The compiled appearance of the formulas (no LaTeX available).
