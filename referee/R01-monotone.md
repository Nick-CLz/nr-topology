# R01-monotone — Section 6 (`sec:monotone`) for real p ≥ 1, and its use in Sections 7 and 4

Object: `paper/main.tex` (1497 lines; Section 6 = lines 584–653, proof of `thm:kernel` = lines 666–678,
proof of `thm:cosine` = lines 335–354). Scripts: `code/referee/R01-monotone_*.py` (list at the end).

## Verdict

**Correct, with one minor wording fix (l. 607).** Lemma `lem:ode`, Proposition `prop:monotone` (both parts, with the stated strict
inequalities and exactly the stated ranges) and the testable statements of Remark `rem:hartman` hold
for every real p ≥ 1. The first proof of Theorem `thm:kernel` and the reduction in Section 4 use
exactly what Section 6 proves; in particular the three delicate points — real (non-integer) κ = √ν
between the integers, non-differentiability at ν = 0, and the endpoint y = 0 — are handled correctly
in the text. No fatal issue, no gap. The single issue (Section 4 below) is a matter of wording and does
not affect any statement.

Legend: **PROVED** = re-derived by hand; **EXACT** = computer algebra / exact rational arithmetic;
**NUMERICAL** = high-precision floating point (digits and ranges given).

## 1. What was checked, part by part

### 1.1 Definition and analyticity of u (l. 587–591, 617–621)
* PROVED. The coefficients α_l(κ) = (−p)_l(κ−p)_l/((κ+1)_l l!) are rational in κ with poles only at
  κ ∈ {−1,−2,…}; since |(κ−p+j)/(κ+1+j)| ≤ 1+(p+1)/|κ+1+j|, the series Σ α_l w^l converges locally
  uniformly on {|w|<1} × {Re κ > −1}. So u is holomorphic in (y,κ) near (0,∞) × (−1,∞): "real analytic
  in (y,κ), also for κ in a neighbourhood of 0" (l. 591) is right. With u > 0 (Lemma `lem:ode`(ii)) this
  gives l. 621: b, χ real analytic on (0,∞)×(0,∞), continuous on (0,∞)×[0,∞).
* PROVED / EXACT. "u(·;k) is a positive multiple of h_k for integers 0 ≤ k ≤ p" (l. 591): the factor is
  k!/(p(p−1)⋯(p−k+1)) > 0 by (eq:hkseries). EXACT for integer p = m ≤ 6 against the finite sum after
  Lemma `lem:hk`; NUMERICAL (30 digits) for non-integer p against quadrature of (eq:hk), including
  h_k(0) (script 5g). The Gamma formula for h_k(0) follows from Gauss' theorem (c−a−b = 2p+1 > 0)
  and continuity (PROVED).

### 1.2 Lemma `lem:ode`(i): the recurrence (l. 602–607)
* PROVED and EXACT. After multiplication by 2 sinh y = e^y − e^{−y} all exponents are ρ_l+1; the
  coefficient of e^{(ρ_l+1)y} is α_l[(ρ_l−p)²−κ²] − α_{l−1}[(ρ_{l−1}+p)²−κ²]; (ρ_l−p)²−κ² = 4l(l+κ),
  (ρ_{l−1}+p)²−κ² = 4(p−l+1)(p−κ−l+1); the Pochhammer ratio gives
  l(l+κ)α_l = (p−l+1)(p−κ−l+1)α_{l−1}. All four identities confirmed symbolically in (p,κ,l), and the
  vanishing of the coefficient with the actual Pochhammer coefficients for l = 0..12 (script 1, A1–A6).
  Term-by-term differentiation is legitimate (power series in e^{−2y}, |e^{−2y}| < 1).
  Valid for every real p and every κ > −1 (not only κ ≥ 0).
* NUMERICAL: residual of the equation for the summed series < 3·10⁻³⁸ relative (40 digits, real p, κ).

### 1.3 Lemma `lem:ode`(ii): ψ-equation, (eq:psiinf), positivity (l. 609–614)
* PROVED and EXACT: u-equation = sinh^p(y)·[ψ″ − (κ² + p(p+1)/sinh²y)ψ] (script 1, B).
* PROVED: ψ = 2^p e^{−κy} Φ(w;κ), Φ = (1−w)^{−p} F(w;κ), w = e^{−2y}, Φ holomorphic near w = 0 with
  Φ(0;κ) = 1; hence (eq:psiinf), with O-constant locally uniform in κ ≥ 0. EXACT: the next term is
  p(p+1)/(κ+1)·e^{−2y} (from the series and, independently, from the ψ-equation). NUMERICAL (40 digits,
  p ∈ [1,17.3], κ ∈ [0,50], y ∈ {4,8,16}): confirmed.
* PROVED: positivity argument. The zero set is closed in (0,∞) and bounded above, so a largest zero y₀
  exists; on (y₀,∞) ψ > 0 and ψ″ = qψ > 0 because q = κ² + p(p+1)/sinh²y > 0 (this is where real κ and
  p(p+1) ≥ 0 are used); a point with ψ′(y₁) > 0 exists by the mean value theorem; convexity gives
  ψ(y) ≥ ψ(y₁)+ψ′(y₁)(y−y₁) → ∞, contradicting boundedness (κ ≥ 0, including κ = 0 where ψ → 2^p).
  Covers all real κ ≥ 0, integer or not, and all real p ≥ 1 (indeed p > 0).
* NUMERICAL (25 digits): F = ₂F₁(−p,κ−p;κ+1;e^{−2y}) ≥ min(F(w=0), F(w=1)) > 0 on 1212 grid points,
  p ∈ [1,24.5], κ ∈ [0,60], y ∈ [0.01,12].

### 1.4 Proposition `prop:monotone`(i): Wronskian identity and its sign (l. 631–636)
* PROVED twice. (a) As in the paper: with q = ν + p(p+1)/sinh²y, ∂_νψ″ = ψ + q∂_νψ, so
  W′ = ψ∂_νψ″ − ψ″∂_νψ = ψ². (b) Independently from the Riccati equation χ′ = χ² − q:
  ∂_νχ′ = 2χ∂_νχ − 1 and (ψ²)′ = −2χψ², hence (ψ²∂_νχ)′ = −ψ²; as ψ²∂_νχ → 0, ψ²∂_νχ = ∫_y^∞ψ² > 0.
  Both give (eq:Qnu) with the sign stated: W < 0, ∂_νχ > 0. EXACT: W′ = ψ², ∂_νχ = −W/ψ², and the
  Riccati equation, symbolically for a generic solution family (script 1, D1–D3).
* PROVED: decay. From ψ = 2^p e^{−κy}Φ: ψ′ = 2^p e^{−κy}(−κ+O(w)), ∂_κψ = 2^p e^{−κy}(−y+O(yw)),
  ∂_κψ′ = 2^p e^{−κy}(κy−1+O(yw)), locally uniformly in κ; with ∂_ν = (2κ)^{−1}∂_κ all four quantities are
  O((1+y)e^{−κy}), so W → 0 for ν > 0, and in fact W = −4^p e^{−2κy}/(2κ)·(1+o(1)), in agreement with
  −∫_y^∞ψ². This is exactly the place where ν > 0 is needed (for ν = 0 the integral diverges).
* NUMERICAL (18-digit arithmetic, 5 parameter sets, real p): W = −∫_y^∞ψ² to 3·10⁻¹⁷ relative; ∂_νχ from my
  jets = ∫_y^∞(ψ(v)/ψ(y))²dv to 10⁻¹⁸ relative; large-y limit ∂_νχ → 1/(2√ν) consistent.

### 1.5 The induction with Faà di Bruno's formula (l. 637–642)
* PROVED. (eq:Qj) for 1..j at all points (η,ν), η ∈ (y,v), gives
  (−1)^i∂_ν^iG(v;ν) = 2∫_y^v (−1)^{i−1}∂_ν^iχ(η;ν)dη > 0 for v > y (interchange of ∂_ν^i and ∫_y^v is
  trivial: compact interval, analytic integrand). Faà di Bruno: ∂^j e^G = e^G Σ_π Π_{B∈π} ∂^{|B|}G over
  set partitions; Σ|B| = j gives the sign (−1)^j for every term. Hence (−1)^j∂_ν^{j+1}χ > 0, which is
  (eq:Qj) for j+1. The induction is over all (y,ν) simultaneously, as it must be.
* EXACT: for j = 1..10, (−1)^j e^{−G}∂^j e^G is a polynomial with positive coefficients in
  g_i = (−1)^iG^{(i)}, every monomial of weight j, p(j) monomials, coefficient sum = Bell number
  (script 1, E1).
* NUMERICAL: the next two steps of the induction verified as integral identities,
  ∂_ν²χ = ∫e^G∂_νG and ∂_ν³χ = ∫e^G[(∂_νG)²+∂_ν²G], against the jets (to 2·10⁻¹⁸ relative, 5 parameter sets), with
  ∂_νG < 0 < ∂_ν²G for v > y (script 5, d2–d4).

### 1.6 Differentiation under the integral sign (l. 643–644)
* PROVED. ∂_κ^i[ψ(v;κ)²] = 4^p e^{−2κv} Σ_a C(i,a)(−2v)^a ∂_κ^{i−a}(Φ²), and the κ-derivatives of Φ are
  bounded for 0 ≤ w ≤ e^{−2y} and κ in a compact subset of (0,∞); so |∂_κ^i ψ(v;κ)²| ≤ C(1+v)^i e^{−2κv}
  for v ≥ y, uniformly for κ in compacts of (0,∞). Division by ψ(y;√ν)² and the chain rule for κ = √ν
  keep such bounds; dominated convergence applies. The paper's one-line justification is sufficient.

### 1.7 Proposition `prop:monotone`(ii) and b(y;p²) = 0 (l. 646)
* PROVED / EXACT: (κ−p)_l = 0 for l ≥ 1 at κ = p, so u(y;p) = 1 and b(y;p²) = 0 for every real p.
  b(y;·) is strictly decreasing on (0,∞) by (i), j = 1, and continuous on [0,∞), hence strictly
  decreasing on [0,∞); so b > 0 on [0,p²) (and b < 0 for ν > p²).
* EXACT (integer p ≤ 13) and NUMERICAL (real p): sign of b on both sides of p² at every tested point.

### 1.8 Continuity at ν = 0; why (i) is stated for ν > 0 only
* PROVED. χ(y;ν) = X(√ν) with X analytic in κ near 0, and X′(0) = lim 2κ∫_y^∞(ψ(v;κ)/ψ(y;κ))²dv
  = 4^p/ψ(y;0)² > 0. So χ(y;ν) = χ(y;0) + (4^p/ψ(y;0)²)√ν + O(ν): b and χ are continuous at ν = 0 but
  **not differentiable** there (∂_νb → −∞). The paper says exactly this much ("continuous on
  (0,∞)×[0,∞)", l. 621; "L is continuous on [0,m²] and smooth on (0,m²]", l. 675), and Theorem
  `thm:cosine` asks for derivatives on the open interval only — which is what makes the application legal.
* NUMERICAL (40 digits): c = X′(0) equals 4^p/ψ(y;0)² to 20 digits; for p = 1, c = tanh²y (closed form
  b = (1−ν)t/(1+t√ν), t = tanh y, EXACT); remainder O(ν^{3/2}) after the κ² term (script 5e).

### 1.9 Ranges and strictness: what each statement covers

| statement | p | κ or ν | y | strict? | remark |
|---|---|---|---|---|---|
| `lem:ode`(i) | real (any) | κ > −1 (also complex, Re κ > −1) | y > 0 | identity | stated for κ ≥ 0 |
| `lem:ode`(ii) equation | real | as (i) | y > 0 | identity | |
| `lem:ode`(ii) ψ > 0, u > 0 | p ≥ 1 (true for p > 0) | real κ ≥ 0 | y > 0 | strict | fails to be meaningful at y = 0 (ψ → ∞), u(0+;κ) = F(1) > 0 |
| (eq:psiinf) | real | locally uniform in κ ≥ 0 | y → ∞ | — | differentiable in y, κ |
| `prop:monotone`(i) | p ≥ 1 | ν > 0 (not ν = 0) | y > 0 | strict, all j ≥ 1 | as y → 0+ all derivatives → 0, so no strictness at y = 0 |
| `prop:monotone`(ii) | p ≥ 1 | b = 0 at ν = p²; b > 0 on 0 ≤ ν < p² | y > 0 | strict | b(0+;ν) = 0 for all ν (Gauss) |

Nothing in Sections 6–7 uses a statement outside these ranges (checked at every citation of
`lem:ode`, `prop:monotone`, (eq:u), (eq:psiinf): lines 235, 675, 691, 706, 763; also l. 969: the
substitution C = 2cosh y does turn (eq:odeC) into the equation of `lem:ode`(i) with p = m, κ² = ν — PROVED).

### 1.10 Remark `rem:hartman` (l. 650–652)
* PROVED: sign conventions. With x = ψ, λ = ν: −∂_λ(x′/x) = ∂_νχ, and "completely monotone" is (eq:Qj) with ≥.
  ∂q/∂λ = 1 is completely monotone; q > 0 on (0,∞) so the equation is disconjugate; ψ is the principal
  solution at ∞ (∫^∞ψ^{−2} = ∞ for κ ≥ 0).
* EXACT + NUMERICAL: t = coth y turns the ψ-equation into (1−t²)·[associated Legendre operator of degree p
  and order κ] (script 1, G); ψ(y;κ) = 2^pΓ(κ+1)P_p^{−κ}(coth y) to 30 digits (script 7a).
* NUMERICAL: the integrated form, (−1)^j∂_ν^j[ψ(y₁;√ν)/ψ(y₂;√ν)] > 0 for y₁ > y₂, j = 0..10, 35 cases (7c).
* NUMERICAL: last sentence. |χ − p√(κ₀²+sinh^{−2}y)| ≤ 0.59 on the tested grid (p ∈ {10,40,160},
  κ₀ ∈ {0,0.1,0.5,2,5}, 14 values of y ∈ [0.05,20]; p up to 640 for κ₀ ∈ {0,0.5,1,2}, y ∈ {0.3,1,3});
  the relative deviation at fixed (κ₀,y) decreases like 1/p; it is exact for κ₀ = 1. So "close to" is
  correct in the sense χ = p√(κ₀²+sinh^{−2}y) + O(1). (For κ₀ = 0 and y large compared with log p the
  relative error is not small — e.g. 0.52 at p = 10, y = 3 — but both sides are then small.)
* NOT verified: what Hartman's theorems say (see Section 5 below).

## 2. Use of Section 6 in Section 7 (first proof of `thm:kernel`, l. 666–678) and in Section 4 (l. 335–354)

PROVED, step by step:
1. Reduction to y₁ > y₂ > 0 (l. 671): symmetry (cosh even), vanishing for y₁ = y₂, and continuity in
   y₂ ∈ [0,∞) — the last needs h_k continuous and positive on [0,∞) for 0 ≤ k ≤ m ≤ p (Lemma `lem:hk`,
   which for y > 0 rests on `lem:ode`(ii) with κ = k, and at y = 0 on the Gamma formula). Section 6 is
   never used at y = 0; the endpoint is reached by continuity only. Correct.
2. L(ν) = ∫_{y₂}^{y₁} b dy = log(u(y₁;√ν)/u(y₂;√ν)) is defined for all real ν ∈ [0,m²] because u > 0 for
   all real κ ≥ 0 (`lem:ode`(ii) for non-integer κ is essential here), and L(k²) = L_k because
   k ≤ m ≤ p (l. 591).
3. L ≥ 0 on [0,m²]: uses `prop:monotone`(ii) on [0,p²) and b(y;p²) = 0, and m² ≤ p². Apart from item 2
   (L_k is defined and equals L(k²)), this is the only use of p ≥ m in the proof, and only the non-strict
   inequality is needed.
4. (−1)^jL^{(j)} > 0 on (0,m²): uses `prop:monotone`(i) for y ∈ [y₂,y₁] ⊂ (0,∞), ν ∈ (0,m²), 1 ≤ j ≤ m
   (differentiation under ∫_{y₂}^{y₁}: compact, analytic). Only ≥ is needed.
5. φ = cosh L − 1: (−1)^jφ^{(j)} is a positive combination of products of cosh^{(i)}(L) ∈ {sinh L, cosh L} ≥ 0
   and (−1)^iL^{(i)} ≥ 0 (EXACT for j ≤ 10, script 1 E2). So φ is continuous on [0,m²], smooth on (0,m²),
   and satisfies (eq:cm) for all j — exactly the hypotheses of Theorem `thm:cosine` (which asks for m
   derivatives on the open interval and continuity on the closed one; no derivative at ν = 0).
6. Section 4: Newton's formula at the nodes ν_i = (m−i)², a₀ = φ(m²) ≥ 0 by continuity,
   a_j = (−1)^jφ^{(j)}(ξ_j)/j! with ξ_j ∈ (ν_j,ν₀) ⊂ (0,m²) by the mean value theorem for divided differences
   (Rolle j times; needs only continuity on [ν_j,ν₀] and j derivatives inside — satisfied although φ is
   not differentiable at ν_m = 0), Π_{i<j}((m−i)²−k²) = j!²C(m−k,j)C(m+k,j), and (eq:decomp). All PROVED;
   (eq:decomp) EXACT coefficient by coefficient (script 6, part 1).
   Proposition `prop:Q` itself (Section 5) is outside this task.

Remarks (no action needed). (a) The proof gives more than is claimed: since L > 0 on (0,m²),
(−1)^mφ^{(m)} ≥ sinh(L)(−1)^mL^{(m)} > 0, so by the last sentence of `thm:cosine` (eq:toshow) is strict for
y₁ ≠ y₂, y₁,y₂ > 0. (b) The hypothesis p ≥ n−1 cannot simply be dropped: for n = 3, p = 1.1, y₁ = 0.2,
y₂ = 0 all h_k (k ≤ 2) are positive, L = (0.0202, 0.0032, −0.0392), and the left side of (eq:toshow) is
negative at θ ≈ π/2 (minimum = −0.425 × value at θ = 0); also n = 4 with the same y₁, y₂: p = 2.5 (−0.008)
and p = 2.05 (−0.187); for p = n−1 the minimum is positive. NUMERICAL, 30 digits, h_k by quadrature of
(eq:hk) (script 6, part 3; recomputed once more with separately written code). This agrees with the
remark at l. 1432 ("…without which cosh L−1 need not satisfy (eq:cm)").

## 3. Sign tests of the ν-derivatives (own code)

Method (own implementation, `R01-monotone_lib.py`): the Gauss series of (eq:u) is summed with truncated
power series in δ = κ−κ₀ (exactly with `Fraction`s when the series terminates; otherwise in fixed-point
integer arithmetic), then b = (p−κ) − 2wF_w/F and composition with κ = √(ν₀+ε) give the Taylor
coefficients t_j = ∂_ν^jb/j! at ν₀.

| script | type | range | result |
|---|---|---|---|
| 2 | EXACT | integer p ∈ {1..8,10,13}; w = e^{−2y} ∈ {10⁻¹²,…,1−10⁻⁹} (y from 13.8 down to 5·10⁻¹⁰); κ₀ ∈ {1/50,…,40} (12 rationals, integer and not, below and above p); orders 1..14; 1200 points | (−1)^jt_j > 0 and the sign of b: 0 violations; b(y;p²) = 0 exactly; p = 1 agrees exactly with the closed form |
| 3a | NUMERICAL, ≥ 60 digits + cancellation allowance, each point at two precisions | 17 values of p ∈ [1,80.5] (9 non-integer), y ∈ {0.2,…,40}, 14 values of ν₀ from 0.001 to max(4p², 2500), below, at and above p²; orders 1..14; 1904 points | 0 violations; two precisions agree to 5·10⁻⁵⁷ relative |
| 3b | same | 10 values of p ∈ [1,20.5], y ∈ {0.02,0.05}, 6 values of ν₀; 120 points | 0 violations (8·10⁻⁵⁸) |
| 3c | same | y = 0.005 (8 points, p ≤ 20) and y = 0.001 (3 points, p ∈ {1.5,4.25,9.5}) | 0 violations (3·10⁻⁶²); smallest abs(t_j) = 7·10⁻⁹⁸ |
| 3d | same | 1200 pseudo-random points, p ∈ [1,40], y ∈ [0.02,30], ν₀ ∈ [10⁻³,10⁴] | 0 violations (9·10⁻⁵⁵) |
| 3e | same | orders 1..30, 54 points (p ∈ {1,1.5,2.5,4,7.3,12}, y ∈ {0.1,1,6}, ν₀ ∈ {0.3,4,p²}) | 0 violations (2·10⁻⁷⁹) |
| 4 | NUMERICAL cross-check by a different method | 50 points; t_0..t_12 by Cauchy's formula on the circle of radius ν₀/2 around ν₀, with `mpmath.hyp2f1` | agreement with the jets to 1.1·10⁻³⁸ relative or better (typically 10⁻⁵⁰); signs confirmed |
| 2 (end) | validation | fixed-point jets against exact jets, 8 points, orders 0..14 | max relative deviation 6·10⁻¹¹⁸ |
| 6 part 2 | NUMERICAL, 320 digits | divided differences at the nodes k²: n ≤ 41, p ≥ n−1 integer and non-integer (15 pairs (n,p)), 7–9 pairs (y₁,y₂) incl. y₂ = 0; 125 cases | (−1)^jL[ν₀..ν_j] > 0, a_j > 0 (j ≥ 1), a₀ ≥ 0, (eq:decomp), (eq:toshow) ≥ 0 on a θ-grid: 0 violations; smallest divided difference = 5·10⁶² × rounding bound |
| 6 part 1 | EXACT | p = m; n ∈ {2,3,4,5,6,8,12,20,30,45}; 9 rational pairs (e^{y₁},e^{y₂}), 6 of them with y₂ = 0; 90 cases | a₀ = 0, a_j > 0, Newton's formula: 0 violations |
| 7d | NUMERICAL (jets) | L > 0, (−1)^jL^{(j)} > 0, (−1)^j(cosh L−1)^{(j)} > 0 at ν₀ ∈ (0,p²), j ≤ 14, 60 cases | 0 violations |

For information (outside the range of the paper): (i) and (ii) also hold numerically for 0 < p < 1
(script 3, part f: 125 points, orders 1..14, 0 violations), as the proof suggests (only p(p+1) ≥ 0 is used).

## 4. Issues

1. **minor (wording) — proof of Lemma `lem:ode`(i), l. 607.** "…and this vanishes because
   $\alpha_l/\alpha_{l-1}=\frac{(-p+l-1)(\kappa-p+l-1)}{(\kappa+l)\,l}$ by \eqref{eq:u}."
   When the series terminates one has α_{l−1} = 0 and the quotient is 0/0: for integer p and l ≥ p+2
   (the main case p = m of the paper; e.g. p = 1, κ = 0, l = 3), and for κ = p−i, i ∈ {0,1,2,…}, and
   l ≥ i+2 (e.g. κ = p, l = 2, the case used in the proof of `prop:monotone`(ii)). What is meant, and what
   holds for all l ≥ 1 and all parameters, is the recurrence itself; the displayed identity of l. 604–605
   is correct, so the mathematics is unaffected. Suggested text: "…and this vanishes because
   $l(l+\kappa)\,\alpha_l=(p-l+1)(p-\kappa-l+1)\,\alpha_{l-1}$ by \eqref{eq:u}."

No other issue. (Not an issue: the last sentence of Remark `rem:hartman` is qualitative ("close to") and is
used nowhere else in the paper. On the grid of Section 1.10 the difference
χ − p√(κ₀²+sinh^{−2}y) stays below 0.6 in absolute value; this is NUMERICAL only — I did not prove a
uniform O(1) bound, so I do not propose to replace the sentence by a quantitative one.)

## 5. What I could NOT verify

* The content of the cited theorems: [Hartman79, Theorem 3.1], [Hartman76, Theorem 1.1 and p. 272],
  [HartmanWatson]. I only confirmed (a) that the statement attributed to them is true for the equation
  at hand, with the signs as written, and (b) the bibliographic data of [Hartman79] (EuDML record
  https://eudml.org/doc/163265: Math. Ann. 241 (1979), 257–282) and of [Hartman76] (Numdam record
  https://www.numdam.org/item/ASNSP_1976_4_3_2_267_0: vol. 3 (1976), no. 2, 267–287) by a web lookup.
  The hypotheses under which Hartman states his theorems were not read.
* Proposition `prop:Q` (Section 5), on which Theorem `thm:cosine` rests; Lemma `lem:stieltjes`,
  Remark `rem:second`, Lemma `lem:f0` and the rest of Section 7 beyond the first proof of `thm:kernel`
  (not part of this task; only the lines citing Section 6 were checked).
* The sign statements are proved for all parameters; the computer tests cover the finite ranges listed
  in Section 3 only (p ≤ 80.5; y ∈ [0.001,40] in floating point, down to 5·10⁻¹⁰ exactly for integer
  p ≤ 13; orders ≤ 14, ≤ 30 at 54 points).

## 6. Scripts (all in `code/referee/`, each run < 1 min; paths computed from `__file__`)

* `R01-monotone_lib.py` — jets, exact / fixed-point / mpmath back ends, divided differences.
* `R01-monotone_1_identities.py` — EXACT, 19 symbolic checks (2 s): ALL PASS.
* `R01-monotone_2_exact_signs.py` — EXACT signs, integer p (18 s): PASS.
* `R01-monotone_3_signs_real_p.py a|b|c|d|e|f` — NUMERICAL signs, real p (19 s, 14 s, 31 s, 44 s, 5 s, 3 s): PASS.
* `R01-monotone_4_cauchy.py` — cross-check by Cauchy integrals (12 s): PASS.
* `R01-monotone_5_wronskian.py` — asymptotics, ODE residuals, W, (eq:Qnu), second and third
  derivative formulas, ν → 0, positivity, h_k by quadrature (31 s): PASS.
* `R01-monotone_6_nodes.py` — Newton coefficients at the nodes, exact and 320 digits; the kernel;
  the example with p < n−1 (36 s): PASS.
* `R01-monotone_7_hartman_remark.py` — Legendre function, large-p approximation, quotients,
  L and cosh L − 1 (2 s): PASS.

Process note: `code/check_proof.py` was read (functions `newton`, `monotone`, `kernel`) only after the
above opinion was formed, and not run; its ranges are consistent with Remark `rem:computer`. While
checking after an interruption that my files were intact I ran one read-only `git status` by mistake;
nothing was changed by it and no other git command was used. The web was used only for the
bibliographic data of the two Hartman papers; an attempt to read the 1976 paper from its Numdam PDF
returned no text (scanned pages), and the fetch tool kept a cached copy of that PDF in its own session
folder outside the repository — it was not opened or used. Nothing was installed.
