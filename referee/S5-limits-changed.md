# S5-limits-changed — second-pass referee report on Sections 2–6 of `paper/main.tex` as revised

Scope: `sec:prelim`, `sec:pair`, `sec:convex`, `sec:limits`, `sec:transfer` (lines 159–486 of `paper/main.tex`,
1137 lines, file dated Dec 25 21:24; unchanged while I worked). The LaTeX was read as source (no TeX engine).
I formed my own view of every statement first (hand derivation, then machine checks) and only afterwards read
`referee/R1-prelim-pair.md` and `referee/R2-limits-transfer.md`, to avoid re-reporting points that the current text
has visibly settled. Labels follow rule 1 of `notes/BRIEF.md`: PROVED (complete written argument, re-derived by me),
MACHINE-CHECKED (exact rational/symbolic computation), NUMERICAL EVIDENCE (high-precision or float, as stated).

I found no error in `notes/BRIEF.md` sections 0–2 or in its two "Corrections"/"Changes" blocks as far as they
concern this part.

## Verdict

**Correct with minor fixes. I found no fatal error and no gap in Sections 2–6 as revised.** Every numbered
statement (`lem:fourier`, `lem:reduction`, `prop:criterion`, `lem:convex`, `lem:Vinf`, `thm:A`, `thm:B`,
`thm:transfer`, `cor:606`) and every displayed identity of these sections is correct as stated, and the proofs
are complete, with one trivially repairable omission (Issue 1: the case τ = 0 in the proof of `lem:Vinf`). The
remaining points are two imprecisions of wording in side remarks (Issue 2: a wrong reason given for a true
statement; Issue 3: an object used outside the range in which it was defined) and one point of attribution that I
cannot check (Issue 4). This is the outcome "no error found after checking X, Y, Z"; the list of what was checked
follows.

Statement by statement (all PROVED by re-derivation unless marked; machine checks are listed in "Checks run"):

| item | what I checked | result |
|---|---|---|
| `eq:fk`, `lem:fourier` | multinomial coefficient extraction; sign (−1)^k and the side (e^{−ikφ}) of the coefficient; k = 0 term; points at 0; repeated points; the "iff" | correct |
| `eq:hk`, listed properties of h_k | factorisation w^{-1}(w+e^y)(w+e^{-y}); evenness; h_k(0) = C(2m,m−k) (Vandermonde); palindromic coefficients ⇒ strictly increasing on [0,∞) for k < m; asymptotics; h_m = 1 | correct |
| `lem:reduction`, `eq:Ylip` | f_k = r^m h_k(Y_H); Y_0 = \|log r\|; minimum at r = √(H+1) only; (dY/du)^2 = (H+1)sinh^2u/((H+1)sinh^2u+H) < 1 for H > 0, Y_H smooth for H > 0 (sinh Y_H ≥ √H > 0), so strictness follows by integration; H = 0: 1-Lipschitz, equality iff (log r)(log s) ≥ 0 | correct; "strict if H > 0 and r ≠ s" is right and is not claimed to be uniform (it is not) |
| Fejér kernel, extremal property (new parenthetical proof) | n-point rule exact in degree ≤ n−1; equality ⇒ n−1 double zeros ⇒ T = F_n | correct |
| `def:system` (θ_j arbitrary when r_j = 0) | every occurrence of θ_j with r_j = 0 is multiplied by φ_k(0) = 0 (k ≥ 1) or sits in K_φ(0,R,·) ≡ 1 | correct; the *reason given in Section 2* is imprecise (Issue 2) |
| `eq:Vcosh`, symmetry of V_φ in (r,s), evenness in θ | direct | correct |
| `prop:criterion`, `eq:directed`, `eq:pairidentity` | derivation with n' < n, n' = 1 (empty left side, negative right side), repeated points (pair term 2nφ_m^2 > 0), equal radii, final counting step; n = 2 | correct |
| `rem:forced` | uses the extremal property | correct |
| `eq:VH`, `def:PC`, paragraph after it | s = 1 allowed in `def:PC` (needed for r = 1 at H = 0); V_0(r,s,θ) − V_0(e^{\|log r\|},e^{\|log s\|},θ) = cosh(m log(r/s)) − cosh(m(\|log r\|−\|log s\|)) ≥ 0; case s = 1/r: V_0 = cosh(2m log r) − 1 + F_n > 0 | correct, the case s = 1/r is now treated |
| `lem:convex`, `eq:abel` (index l; reading at θ ∈ 2πZ) | coefficient bookkeeping (1; 2−2; (i+1−k)−2(i−k)+(i−1−k)); S_j(0) = j^2; S_1 ≡ 1 | correct |
| `lem:Vinf` (new) | g'' formula; g'' > 0 on [0,m] (at t = m it equals τ^2/n > 0); Δ_j > 0 for 1 ≤ j ≤ m−1 needs only [j−1,j+1] ⊂ [0,m]; Δ_m = (2/n)(cosh τ−1) (d_{m−1} = (2/n)cosh τ, d_m = 1/n, d_{m+1} = d_n = 0); Δ_n = 1/n; Δ_j = 0 (j > n); n = 2 (m−1 = 0, Δ_1 = Δ_m = cosh τ − 1, Δ_2 = 1/2); n = 3 (only j = 1; Δ_1 = (2/3)(3c+1)(c−1)); "g not convex on [m,n]" (g''(n) = −(2τ/n)sinh τ < 0) | correct; proof omits τ = 0 (Issue 1) |
| `thm:A` (short proof) | φ_k = r^{2m−k} is a radial system (2m−k ≥ m ≥ 1); `eq:pairpos` from `lem:Vinf`; nothing is lost with respect to the longer proof: points at the origin and repeated points are handled inside `prop:criterion` | correct |
| orthogonal-polynomial reformulation, μ_a | a^k\|a\|^{2(m−k)} = a^m conj(a)^{m−k} for every configuration; "monic OP of degree n−1" only for distinct points; "Equivalently" in `thm:A` is a genuine equivalence (multisets, not all zero) | correct |
| `rem:poisson` | A_k closed form; finite Fourier inversion on Z/2m; `eq:Vinfpoisson`; "no common zero" argument incl. n = 2; circulant eigenvalues; principal submatrix (indices 0..m are distinct mod 2m because m ≥ 1; for n = 2 the Toeplitz matrix is the whole circulant) | correct (wording for τ < 0: Issue 3) |
| `thm:B` | φ_k = r^m(2√α cosh u)^{m−k}; decomposition; \|σ\| < \|u−v\|; σ = 0 with u ≠ v (v = −u) | correct |
| `thm:transfer` | `eq:transfer`; bracket ≥ 0, > 0 for H > 0 and r ≠ s; Y_H(r) = Y_H(s) with r ≠ s (rs = H+1): first term F_n ≥ 0, bracket cosh(m log(r/s)) − 1 > 0 | correct |
| `rem:nonstrict` (new) | see below | correct |
| `cor:606` | conditional statement; what is imported: Issue 4 | correct as a conditional statement |

On the three questions asked explicitly in the task:

* *`thm:A`: is anything lost in the short proof?* No. The only ingredients are (i) `eq:pairpos` for
  φ_k = r^{2m−k}, which is `lem:Vinf` (V_∞ ≥ Δ_1 > 0 for τ ≠ 0, both signs of τ), and (ii) `prop:criterion`, whose
  proof contains the case n' < n and the repeated points.
* *`rem:nonstrict`.* The claim is right. For H > 0 and r ≠ s, `eq:transfer` gives
  V_H(r,s,θ) = V_0(R,S,θ) + bracket with R = e^{Y_H(r)}, S = e^{Y_H(s)} ≥ √(H+1)+√H (indeed e^{arccosh x} = x+√(x^2−1)
  is increasing and cosh Y_H ≥ √(H+1)), the first term is ≥ 0 by the hypothesis, and the bracket is > 0 by the strict
  form of `eq:Ylip`. So strictness comes entirely from the bracket. Equal mapped radii (R = S, i.e. rs = H+1) are
  covered: the hypothesis is stated for all R,S, and for R = S it holds automatically (V_0(R,R,·) = F_n ≥ 0). The range
  of the mapped radius is exactly [√(H+1)+√H, ∞), so the hypothesis is not stronger than what is used.
* *`cor:606`: what exactly is assumed.* Exactly `def:PC` for 3 ≤ n ≤ 606, see Issue 4.

## Issues

No issue is fatal and none is a gap in the sense of a missing argument that a reader could not supply in one line.

**1. `lem:Vinf`, proof, line 384 — minor.**
Quoted: "The last statement is the definition of $F_n$, and both sides of the inequality are even in $\tau$; so let $\tau>0$."
Why: the inequality V_∞(τ,θ) ≥ Δ_1(τ) is asserted "for all real τ", but this reduction covers only τ ≠ 0. At τ = 0
it reads F_n(θ) ≥ Δ_1(0), which needs F_n ≥ 0 and Δ_1(0) = 1 − 2c_1 + c_2 = 0; neither is mentioned. (The statement
itself is true at τ = 0, and the application in `thm:B`, where σ = 0 occurs for v = −u, is covered by the last
sentence of the lemma.)
Fix: after "so let τ>0" insert: "(for $\tau=0$ the inequality reads $F_n\ge0=\Delta_1(0)$, since $1-2c_1+c_2=0$)".
Alternatively observe that the computation below holds verbatim for τ = 0 with "≥" in place of ">".

**2. `sec:prelim`, line 164 — typo (wrong reason for a true statement).**
Quoted: "(if $r_j=0$ the angle $\theta_j$ is arbitrary; nothing depends on it, because all radial functions below vanish at $0$)".
Why: not all of them do: f_0(0) = (H+1)^m ≠ 0, and f_0 is defined in `eq:fk` (0 ≤ k ≤ m) and used in the proof of
`lem:fourier` (term k = 0). What is true is that every radial function *that multiplies an angular factor*
vanishes at 0: f_k(0) = 0 and φ_k(0) = 0 for k ≥ 1, and K_φ(0,R,·) ≡ 1; the term k = 0 carries no angle.
Fix: "... nothing depends on it, because $f_k(0)=0$ and $\phi_k(0)=0$ for $k\ge1$".

**3. `rem:poisson`, lines 410 and 422–424 — typo.**
Quoted: "For $\tau>0$ let $\rho=e^{-\tau}$ ..." and later "for $\tau\ne0$ the Toeplitz matrix
$\bigl(\cosh((m-|i-j|)\tau)\bigr)_{i,j=0}^m$ is positive definite, being a principal submatrix of the circulant
$\bigl(\sinh(m\tau)A_{i-j}\bigr)_{i,j\in\ZZ/2m}$, whose eigenvalues $\sinh(m\tau)P_\rho(\pi p/m)$ are positive."
Why: ρ, A_k and the circulant are defined only for τ > 0 (for τ < 0 one has ρ > 1 and the series defining A_k and
P_ρ diverge). The conclusion for τ < 0 is true because the Toeplitz matrix depends only on |τ|. (If P_ρ is read as
the rational function (1−ρ^2)/(1−2ρ cos ψ+ρ^2), then sinh(mτ)P_{e^{−τ}} is even in τ, so the eigenvalue formula and
`eq:Vinfpoisson` remain true for τ < 0; only A_k is out of range. This is why the severity is "typo".)
Fix: "... for $\tau\ne0$ the Toeplitz matrix ... is positive definite: it depends only on $|\tau|$, and for $\tau>0$
it is a principal submatrix of the circulant ...".
(Both new arguments of this remark are otherwise complete: "no common zero" needs only the two translates p = 0, 1,
which exist because 2m ≥ 2; the indices 0, …, m are distinct modulo 2m because m ≥ 1.)

**4. `cor:606` (lines 479–486) and the last sentence of Section 3 (lines 323–325) — minor (attribution; the source
cannot be checked by me, no web access).**
Quoted: "Assume that $\PC(n)$ holds for $3\le n\le606$; this is announced in the preprint \cite{Khandhawit}, which we
have not verified."
What is assumed, exactly: `def:PC`, i.e. the *strict* scalar inequality V_0(r,s,θ) > 0 for *all* 1 ≤ s < r (s = 1
included, r → ∞ included) and all θ, for the kernel `eq:VH` (Fejér coefficients c_k = 1 − k/n, pair weights
r^{2m}, s^{2m}). Nothing else from the preprint enters: not its main theorem, not distinctness of the points
(the conclusion of `cor:606` for configurations with repeated points or points at 0 comes from `prop:criterion`),
and for H > 0 not even strictness (by `rem:nonstrict`, V_0 ≥ 0 for R,S ≥ √(H+1)+√H suffices).
Why it is worth a line: the paper says that the preprint certifies "a sufficient matrix condition", but does not say
which statement of the preprint yields the scalar inequality in the form of `def:PC` (strict, full range, same
normalisation), so a reader cannot match hypothesis and source. The archive note
`reference/nr-conjecture/reports/preprints.md` (read as data; it states that the preprint was read only through a
machine paraphrase) describes the same kernel and a chain "matrices A_l positive definite ⇒ generator positive
definite ⇒ M(r,s) positive definite for r ≠ s ⇒ V > 0 for all 0 < r < s"; if that is accurate, the hypothesis of
`cor:606` is what the preprint claims. I could not verify this.
Fix: cite the precise statement(s) of the preprint from which V_0 > 0 on 1 ≤ s < r follows, and add to `cor:606`:
"(for $H>0$, by Remark~\ref{rem:nonstrict}, only $V_0\ge0$ for $R,S\ge\sqrt{H+1}+\sqrt H$ is needed)". The
corollary is a correct conditional statement as it stands.

### Suggestions that are not errors

* `rem:nonstrict`: add "(for $R=S$ the hypothesis holds automatically, because $V_0(R,R,\cdot)=F_n\ge0$)", so that the
  reader sees that equal mapped radii need no assumption. The remark is not referred to later; `cor:606` is the
  natural place to use it (Issue 4).
* `lem:Vinf`: an explicit form of the lower bound, MACHINE-CHECKED symbolically in n and τ (script
  `..._criterion_example.py`, X3): Δ_1(τ) = 2cosh((m−1)τ)(cosh τ − 1) + (2/n)(cosh((m−1)τ) − cosh((m−2)τ)), hence
  Δ_1(τ) ≥ 2(cosh τ − 1) for n ≥ 3 and Δ_1(τ) = cosh τ − 1 for n = 2. This gives Δ_1 > 0 without convexity and a
  bound for V_∞ that is uniform in n. Also, all Taylor coefficients of Δ_1 of positive order are positive: the
  coefficient of τ^{2i}/(2i)! is the second difference at t = 1 of the function (1−t/n)(m−t)^{2i}, which for i ≥ 1
  is strictly convex on [0,m) (for n = 2 the coefficient equals 1); the first 80 were also checked in exact integer
  arithmetic (script `..._vinf.py`, V3).
* Sharpness of `lem:Vinf` (information only): the bound V_∞ ≥ Δ_1 is attained for n = 2 (at θ = π), so there "≥"
  cannot be replaced by ">" (V_∞(τ,π) = Δ_1(τ) = cosh τ − 1). For n ≥ 3, V_∞(τ,π) and Δ_1(τ) are both
  (e^{mτ}/2)(1 − 2c_1e^{−τ} + O(e^{−2τ})) as τ → ∞, so V_∞(τ,π)/Δ_1(τ) → 1 and no constant larger than 1 can be
  put in front of Δ_1. Numerically (60 digits, n = 3, 4, 7, 19, 100): min_θ V_∞/Δ_1 = 1.0012–1.0024 at τ = 3 and
  1.000003–1.000006 at τ = 6; at τ = 1/2 it is 1.22, 1.11, 1.41, 1.50, 1.56 respectively.
* `rem:poisson`: since Σ_{p} F_n(θ+πp/m) = 2m and P_ρ ≥ P_ρ(π) = tanh(τ/2), `eq:Vinfpoisson` gives
  V_∞(τ,θ) ≥ sinh(m|τ|)tanh(|τ|/2), and the same number bounds the smallest eigenvalue of the Toeplitz matrix from
  below (PROVED by these two lines; confirmed numerically, Q4). Optional.
* Line 239: the closed form of F_n is to be read as its limit n at θ ∈ 2πZ; the corresponding reading is now given
  for S_j after `eq:abel` (note F_n = S_n/n).

## Checks run

All scripts are in `code/referee/`, have the prefix `S5-limits-changed_`, compute paths from `__file__`, write
nothing to disk and end with `RESULT: ALL CHECKS PASSED` (final versions; 275 individual checks in all: 79 + 51 +
66 + 24 + 12 + 43, no FAIL). The times given are CPU times of the final runs; they depend on the load of the shared
machine (for `..._prelim.py` I measured about 35 s, 83 s and 140 s on three occasions), and wall-clock times were
at times much longer because the machine was suspended or busy. Values of n: {2,3,4,7,19,100} unless stated. Three of the scripts first reported failures that turned out to be defects of my own tests
(insufficient working precision for n = 100 in a quadrature test; arccosh near 1 evaluated with too few digits;
a convergence-rate test applied where the limit is exact, n = 2, 3); they were corrected, the corrections are
commented in the scripts, and none of them concerned the paper.

| script (CPU time) | what it tested | result | arithmetic |
|---|---|---|---|
| `..._prelim.py` (35–140 s) E1–E4 | `eq:fk` sum = coefficient of w^k in (H+1+r^2+r(w+1/w))^m; `eq:hk` likewise and evenness; `lem:reduction` f_k(r) = r^m h_k(Y_H(r)) at 7 rational (r, e^{Y}) with H ≥ 0 (incl. H = 0, r = 1); h_k(0) = C(2m,m−k); palindromic coefficients; h_m = 1; f_m = r^m; f_k(0) = 0 (k ≥ 1); f_0(0) = (H+1)^m | all true | EXACT (Fraction) |
| M1 | integral representations in `eq:fk`, `eq:hk` (N-point rule, N = 2m+3; adaptive quadrature for n = 3, 4) | rel. err ≤ 4e-195 (n = 100) | mpmath, 60+2m digits |
| M2 | `lem:fourier`: Fourier coefficients of f_x at e^{−ikφ} and e^{+ikφ} equal (−1)^k E_k and its conjugate; configurations with a point at 0 and a repeated point; H ∈ {0, 0.37, 12}; regular n-gons solve `eq:Ek` | scaled err ≤ 5e-40 | mpmath 40 digits |
| M3 | `eq:Ylip` on 24000 pairs (nearly equal radii, rs ≈ H+1, r ≈ √(H+1); H ∈ {0, 1e-12, 1e-3, 0.5, 3, 1000}); sinh^2 Y = (H+1)sinh^2u + H; Y_0 = \|log r\|; minimum | H = 0: max ratio − 1 = 2e-134 (equality case); H > 0: ratio ≤ sup\|dY/du\| < 1 in every case, closest to 1: 1 − 1.2e-17 | mpmath 150 digits |
| M4, M5 | Fejér closed form, zeros, F_n(0) = n; extremal property T(0) ≤ n on random \|p\|^2 (float); h_k increasing, asymptotics | all true | mpmath 40 digits; extremal test FLOAT |
| `..._pair.py` (80–87 s) P1 | `eq:Vcosh` = definition `eq:V` for random positive radial data; V(r,s,θ) = V(s,r,θ) = V(r,s,−θ); K(R,R,·) = F_n; K(0,R,·) = 1; V(r,r,·) = F_n | err ≤ 1.1e-50 | mpmath 50 digits |
| P2 | `eq:directed` and `eq:pairidentity` in non-solution form (identity with the residuals E_k on the right) for NR(H = 0, 2.5), S_∞, S_α; points at the origin with arbitrary angles (n' = n−2, n−1, n; n' = 1 for n = 2, 3), repeated points, equal radii; n = 100 with all points nonzero | defect ≤ 3e-47 | mpmath 50 digits |
| P3, P4 | `eq:VH` (definition with multinomial f_k vs formula through h_k(Y_H)); paragraph after `def:PC`: difference = cosh(m log(r/s)) − cosh(m(\|log r\|−\|log s\|)) ≥ 0, = 0 for same-sign logs; V_0(r,1/r,θ) = cosh(2m log r) − 1 + F_n(θ); inversion symmetry | err ≤ 9e-50 | mpmath 50 digits |
| P5, P6 | arbitrary positive weights (`rem:forced`); regular n-gon: all pair terms vanish | defect ≤ 5e-48 | mpmath 50 digits |
| `..._vinf.py` (11–14 s) C1, C2 | `eq:abel` for 200 random finitely supported rational sequences (all Fourier coefficients); evaluation with the closed form of S_j incl. θ = 0, 2π, −4π (value j^2), π, 1e-30; S_j sum = closed form | exact: all equal; mp err ≤ 1.3e-58 | EXACT (Fraction) + mpmath 60 digits |
| V1 | proof of `lem:Vinf`: Δ_j > 0 (1 ≤ j ≤ m−1), Δ_m = (2/n)(cosh τ−1), Δ_n = 1/n, Δ_{n+1} = 0, d_0−2d_1+d_2 = Δ_1(τ); V_∞ = Σ Δ_j S_j ≥ Δ_1 on grids containing all Fejér zeros; τ ∈ {1e-12, …, 10}; V_∞(0,·) = F_n, Δ_1(0) = 0 | all true; rel. err ≤ 1.6e-58 | mpmath 60 digits (point evaluations, not interval arithmetic) |
| V2, V3 | g'' formula (symbolic); g'' > 0 on [0,m], g''(n) < 0; Taylor coefficients of Δ_1 positive (first 80) | all true | sympy; mpmath; EXACT integers |
| V4 | scan of V_∞/Δ_1 over 90 values of τ and 8n–16n angles | min ratio 1.000000 (n = 2), 1.0012–1.0024 (n ≥ 3, at the largest τ); never < 1 | FLOAT64, minimiser re-evaluated in mpmath |
| Q1, Q2 | P_ρ closed form; cosh((m−\|k\|)τ) = sinh(mτ)A_k with A_k summed directly; A_k = (1/2m)Σ_p P_ρ(πp/m)e^{iπpk/m}; `eq:Vinfpoisson` at random (τ,θ), all summands ≥ 0 | rel. err ≤ 2.8e-62 (Q1; ≤ 1.1e-74 for n ≥ 19), ≤ 7.5e-58 (Q2) | mpmath 60+2n digits (Q1) / 60 digits (Q2) |
| Q3 | consecutive translates: exact criterion 2m \| n (true only for n = 2, where the shifted point is not a zero), for n ∈ {2,…,10,12,19,30,100,606,607}; min_l F_n(2πl/n ± π/m) > 0 | min = 2 (n=2), 0.179, 0.201, 0.133, 0.0522, 0.0100 (n = 3,4,7,19,100) | EXACT criterion + mpmath |
| Q4 | Toeplitz matrix = principal submatrix (indices 0..m) of the circulant; circulant eigenvectors and eigenvalues sinh(mτ)P_ρ(πp/m) > 0; Cholesky of the Toeplitz matrix; λ_min ≥ sinh(mτ)tanh(τ/2) (equality for n = 2); V_∞ = (1/n) z^*Tz | all true (τ ∈ {0.02, 0.4, 2}; n = 100: τ = 0.4) | mpmath 60 digits; λ_min FLOAT64 |
| `..._thmB_transfer.py` (5–6 s) B1, B2 | `thm:B`: φ_k = r^m(2√α cosh u)^{m−k}; V_φ (definition) = bracket + V_∞(σ,θ); \|σ\| < \|u−v\|; v = −u; V_φ ≥ bracket + Δ_1(σ) > 0, incl. Fejér zeros and nearly equal radii | rel. err ≤ 1.9e-59; no violation | mpmath 60 digits |
| B3, B4 | the two scaling limits of f_k (rates 1/L^2 and 1/H; exact for n = 2, and the S_α limit exact for n = 3); orthogonal-polynomial reformulation (identity for configurations with zero and repeated points; monic OP = z^m on a polygon, not on a perturbed one; n ≤ 19) | as stated | mpmath 60–174 digits |
| T1–T3 | `eq:transfer` with V_H from the definition (multinomial f_k), H ∈ {0, 1e-9, 0.3, 7, 2000}; sign of the bracket (stable evaluation); H = 0: bracket = 0 iff same-sign logs; rs = H+1: first term = F_n, bracket = cosh(m log(r/s)) − 1; range of the mapped radius | rel. err ≤ 1.2e-59; all true | mpmath 60 digits |
| `..._criterion_example.py` (1 s) X1 | consistency of `prop:criterion`: for n = 4 and the radial system φ_1 = r, φ_2 = r/(1+r^2), φ_3 = r^3 (not monotone), the rhombus (r, i/r, −r, −i/r) is a non-polygonal solution; `eq:pairidentity` holds with all six pair terms equal to 0, and V_φ(r,1/r,π/2) = 0 with r ≠ 1/r, so `eq:pairpos` fails, as it must | confirmed | EXACT (sympy) |
| X2–X4 | `eq:Vinf` from `eq:V`; closed form of Δ_1; n = 2, 3 formulas | confirmed | EXACT (Fraction, sympy) |
| `..._falsify.py` (76–87 s) F1–F3 | attempts to find non-polygonal zeros: S_∞ on the unit sphere (n = 2..7), S_1 on spheres of radius 0.05–20 (n = 2..7), shifted system (n = 3..6, H ∈ {0, 0.5, 5}); least squares from 120–240 random starts each, incl. starts with a point near 0 and with nearly coincident points | about 2640 converged zeros per run (three runs: 2649, 2645, 2643; the counts differ by a few from run to run although the seed is fixed; I did not track down the source, presumably last-digit differences at the convergence threshold 1e-11), every one a regular n-gon | FLOAT64 (evidence only) |
| F4 | grid minimisation of V_φ/(cosh m(u−v) − 1) for S_α and of V_H/(cosh(m log(r/s)) − 1) | S_α: 1.00, 0.83, 0.45, 0.25, 0.084, 0.016 for n = 2,3,4,7,19,100, all > 0; NR, n ≤ 7: > 0 | FLOAT64 (evidence only) |

## What I could not verify

* The preprints \cite{Khandhawit} and \cite{Shmalo} (no web access): that PC(n) for 3 ≤ n ≤ 606 is established there
  in the form of `def:PC` (strict, 1 ≤ s < r with s = 1 included, all θ, same kernel normalisation); that the
  matrix condition fails at n = 607; the attributions in the first sentence of Section 3 and after `lem:reduction`;
  the statement "Previously the shifted conjecture had been announced for n ≤ 18". `cor:606` is conditional on the
  first of these (Issue 4).
* The reference \cite[Ch.~V]{Zygmund} for the classical theorem on convex coefficients (not looked up); the paper
  proves the finite form it uses, so nothing depends on it.
* Compilation of the LaTeX source (no TeX engine). I only checked, by script, that braces, environments and
  `\bigl`/`\bigr` pairs balance in lines 159–487 and that no `\ref`, `\eqref` or `\cite` in the file is undefined.
* The inequality V_∞ ≥ Δ_1 was checked numerically by 60-digit point evaluations on grids, not by interval
  arithmetic; this does not matter for the verdict because the proof of `lem:Vinf` is elementary and I re-derived
  every line of it (the positivity of Δ_1 was in addition confirmed through the closed form given in the suggestions,
  which was verified symbolically, and by an exact check of its first 80 Taylor coefficients).
* The searches F1–F4 are floating-point and not exhaustive; "no non-polygonal zero found" is NUMERICAL EVIDENCE.
  For n = 19 and n = 100 the positivity of V_H at moderate radii is the open hypothesis PC(n) and is not a claim of
  Sections 2–6; my scan values there (all positive) are evidence only.
* Statements outside my part that use Sections 2–6 (`thm:compact`, `thm:explicitH`, `cor:annulus`, `prop:small`) were
  read only to check that they quote `thm:A`, `thm:B`, `lem:Vinf`, `eq:transfer` and `prop:criterion` in the form in
  which these are stated; they do.
