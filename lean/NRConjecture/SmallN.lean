module

public import NRConjecture.System

@[expose] public section

/-!
# Monotonicity suffices for `n ≤ 4` (Theorem 1.6(i) of the paper)

Let `x ≠ 0` be a zero of the system.  Zero coordinates are excluded by induction on `n` (`smallN_regular`).  So let
`x_j = r_j z_j` with `|z_j| = 1` and `0 < r_1 ≤ … ≤ r_n`.  The weights `w_j(k) = r_j^k g_k(r_j^2)` are positive and
nondecreasing in `j`, and `w_i(k) = w_j(k)` only if `r_i = r_j`.  The heart of the proof is `smallN_weights`:

*If positive nondecreasing weights satisfy `∑_j w_j(k) z_j^k = 0` for `1 ≤ k ≤ n - 1`, then for at least one `k` all `n`
weights `w_1(k), …, w_n(k)` are equal.*

Hence all `r_j` are equal, the power sums `p_1, …, p_{n-1}` of the `x_j` vanish, and `x` is a regular `n`-gon.

For `n = 4` we write `z_4 = m ē`, `z_3 = m e`, `z_2 = -m u f̄`, `z_1 = -m u f` with `e = C + iS`, `f = P + iQ`,
`u = U + iV`, `m` of modulus `1`, and `C, S, P ≥ 0`.  With `a = w_4 + w_3`, `b = w_4 - w_3`, `c = w_2 + w_1`,
`d = w_2 - w_1` the `k`-th equation is `a Re(e^k) - i b Im(e^k) = (-1)^(k-1) u^k (c Re(f^k) - i d Im(f^k))`.

* *Lengths* (`SmallNEq.length_four`).  Either `b = d = 0` and `a = c`, so that the four weights are equal, or
  `Re(e^k)^2 < max(Re(f^k)^2, 1/4)`.
* *Regions* (`smallN_region`).  The inequalities for `k = 1, 2, 3` leave three possibilities for `X = C^2`, `Y = P^2`:
  `1/2 ≤ X < Y`, or `0 < X < 1/2` and `Y > 3/4`, or `0 ≤ Y < X < 1/16`.
* *Directions.*  In each of the three cases the signs of the real and imaginary parts of the equations contradict each
  other (`smallN_case1`, `smallN_case2`, `smallN_case3`).

For `n = 3` the same steps with `z_3 = m`, that is `e = 1` and `b = 0`, lead to the first case only; `n = 2` is trivial.
The first step is the "first observation" of the paper.  The other steps replace its discussion of the angles of `e`, `f`
and `u`.

The proof uses only that the functions `r ↦ r^k g_k(r^2)` are positive and strictly increasing on `(0, ∞)`; this version is
`smallN_regular_of_strictMono`.  The consequence for the potential, for all shifts `H ≥ -1`, is `smallN_constOnCircle_iff`.
-/

open Finset ComplexConjugate

namespace NR

variable {a b c d C S P Q U V a₁ b₁ c₁ d₁ a₂ b₂ c₂ d₂ a₃ b₃ c₃ d₃ : ℝ}

/-! ### Part A. The equations in real coordinates -/

/-- `0 ≤ b < a` and `0 ≤ d < c`.  This holds for `a = w₄ + w₃`, `b = w₄ - w₃`, `c = w₂ + w₁`, `d = w₂ - w₁` if
`0 < w₁ ≤ w₂` and `0 < w₃ ≤ w₄`. -/
structure SmallNPos (a b c d : ℝ) : Prop where
  hb : 0 ≤ b
  hba : b < a
  hd : 0 ≤ d
  hdc : d < c

/-- The equation `a C - i b S = (U + iV) (c P - i d Q)`. -/
structure SmallNEq (a b c d C S P Q U V : ℝ) : Prop where
  re : a * C = c * (P * U) + d * (Q * V)
  im : b * S = d * (Q * U) - c * (P * V)

/-- The same equation with `e^2, f^2, -u^2` in place of `e = C + iS`, `f = P + iQ`, `u = U + iV`. -/
abbrev SmallNEq2 (a b c d C S P Q U V : ℝ) : Prop :=
  SmallNEq a b c d (C ^ 2 - S ^ 2) (2 * C * S) (P ^ 2 - Q ^ 2) (2 * P * Q) (-(U ^ 2 - V ^ 2)) (-(2 * U * V))

/-- The same equation with `e^3, f^3, u^3` in place of `e = C + iS`, `f = P + iQ`, `u = U + iV`. -/
abbrev SmallNEq3 (a b c d C S P Q U V : ℝ) : Prop :=
  SmallNEq a b c d (C * (C ^ 2 - 3 * S ^ 2)) (S * (3 * C ^ 2 - S ^ 2)) (P * (P ^ 2 - 3 * Q ^ 2))
    (Q * (3 * P ^ 2 - Q ^ 2)) (U * (U ^ 2 - 3 * V ^ 2)) (V * (3 * U ^ 2 - V ^ 2))

/-- `a > 0`. -/
theorem SmallNPos.a_pos (w : SmallNPos a b c d) : 0 < a := w.hb.trans_lt w.hba

/-- `c > 0`. -/
theorem SmallNPos.c_pos (w : SmallNPos a b c d) : 0 < c := w.hd.trans_lt w.hdc

/-! ### Part B. Lengths -/

/-- The squares of the absolute values of the two sides. -/
theorem SmallNEq.length (e : SmallNEq a b c d C S P Q U V) (hCS : C ^ 2 + S ^ 2 = 1) (hPQ : P ^ 2 + Q ^ 2 = 1)
    (hUV : U ^ 2 + V ^ 2 = 1) : a ^ 2 * C ^ 2 + b ^ 2 * (1 - C ^ 2) = c ^ 2 * P ^ 2 + d ^ 2 * (1 - P ^ 2) := by
  have h : (a * C) ^ 2 + (b * S) ^ 2 = ((c * P) ^ 2 + (d * Q) ^ 2) * (U ^ 2 + V ^ 2) := by
    rw [e.re, e.im]; ring
  rw [hUV] at h
  linear_combination h - b ^ 2 * hCS + d ^ 2 * hPQ

/-- **Lengths, `n = 4`.**  The hypothesis `b + c + d ≤ a` means `w₂ ≤ w₃`.  Either the four weights are equal or
`C^2 < max(P^2, 1/4)`. -/
theorem SmallNEq.length_four (e : SmallNEq a b c d C S P Q U V) (w : SmallNPos a b c d) (ha : b + c + d ≤ a)
    (hCS : C ^ 2 + S ^ 2 = 1) (hPQ : P ^ 2 + Q ^ 2 = 1) (hUV : U ^ 2 + V ^ 2 = 1) :
    (b = 0 ∧ d = 0 ∧ a = c) ∨ C ^ 2 < P ^ 2 ∨ C ^ 2 < 1 / 4 := by
  have h := e.length hCS hPQ hUV
  obtain ⟨hb, -, hd, hdc⟩ := w
  by_contra hcon
  push Not at hcon
  obtain ⟨h0, hXY, hX4⟩ := hcon
  have hc : 0 < c := by linarith
  -- `2 d (c + d) C² + b² ≤ d²`
  have h1 : (b + c + d) ^ 2 * C ^ 2 ≤ a ^ 2 * C ^ 2 :=
    mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (by linarith) ha 2) (sq_nonneg C)
  have h2 : (c ^ 2 - d ^ 2) * P ^ 2 ≤ (c ^ 2 - d ^ 2) * C ^ 2 := mul_le_mul_of_nonneg_left hXY (by nlinarith)
  have h3 : 0 ≤ b * (c + d) * C ^ 2 := by positivity
  have h4 : 2 * d * (c + d) * C ^ 2 + b ^ 2 ≤ d ^ 2 := by nlinarith
  have h5 : 2 * d * (c + d) * (1 / 4) ≤ 2 * d * (c + d) * C ^ 2 := mul_le_mul_of_nonneg_left hX4 (by positivity)
  have hd0 : d = 0 := by
    by_contra hd0
    have := mul_pos (lt_of_le_of_ne hd (Ne.symm hd0)) (sub_pos.2 hdc)
    linarith [sq_nonneg b]
  subst hd0
  have hb0 : b = 0 := pow_eq_zero_iff two_ne_zero |>.1 (le_antisymm (by linarith) (sq_nonneg b))
  subst hb0
  refine h0 rfl rfl (le_antisymm ?_ (by linarith))
  have h6 : a ^ 2 * C ^ 2 ≤ c ^ 2 * C ^ 2 := by linarith
  exact le_of_sq_le_sq (le_of_mul_le_mul_right h6 (by linarith)) hc.le

/-- **Lengths, `n = 3`.**  Here `a = w₃`, `c = w₂ + w₁`, `d = w₂ - w₁` and `c + d ≤ 2 a` means `w₂ ≤ w₃`.  Either the
three weights are equal or `P^2 > 1/4`. -/
theorem SmallNEq.length_three (e : SmallNEq a 0 c d 1 0 P Q U V) (hd : 0 ≤ d) (hdc : d < c) (ha : c + d ≤ 2 * a)
    (hPQ : P ^ 2 + Q ^ 2 = 1) (hUV : U ^ 2 + V ^ 2 = 1) : (d = 0 ∧ c = 2 * a) ∨ 1 / 4 < P ^ 2 := by
  have h := e.length (by norm_num) hPQ hUV
  by_contra hcon
  push Not at hcon
  obtain ⟨h0, hY⟩ := hcon
  have h1 : (c + d) ^ 2 ≤ (2 * a) ^ 2 := pow_le_pow_left₀ (by linarith) ha 2
  have h2 : (c ^ 2 - d ^ 2) * P ^ 2 ≤ (c ^ 2 - d ^ 2) * (1 / 4) := mul_le_mul_of_nonneg_left hY (by nlinarith)
  have hd0 : d = 0 := by
    by_contra hd0
    have := mul_pos (lt_of_le_of_ne hd (Ne.symm hd0)) (sub_pos.2 hdc)
    linarith
  subst hd0
  refine h0 rfl (le_antisymm (by linarith) (le_of_sq_le_sq (by linarith) hdc.le))

/-- **Regions.**  What the lengths say about `X = C^2 = cos^2 α` and `Y = P^2 = cos^2 δ` if `X < 1/2`; note that
`cos^2 2α = (2X - 1)^2` and `cos^2 3α = X (4X - 3)^2`. -/
theorem smallN_region {X Y : ℝ} (hX0 : 0 ≤ X) (hX : X < 1 / 2) (hY0 : 0 ≤ Y) (hY : Y ≤ 1)
    (h1 : X < Y ∨ X < 1 / 4) (h2 : (2 * X - 1) ^ 2 < (2 * Y - 1) ^ 2 ∨ (2 * X - 1) ^ 2 < 1 / 4)
    (h3 : X * (4 * X - 3) ^ 2 < Y * (4 * Y - 3) ^ 2 ∨ X * (4 * X - 3) ^ 2 < 1 / 4) :
    0 < X ∧ (3 / 4 < Y ∨ (Y < X ∧ X < 1 / 16)) := by
  have hpos : 0 < X := by
    rcases hX0.eq_or_lt with h | h
    · subst h
      exfalso
      rcases h2 with h2 | h2 <;> nlinarith
    · exact h
  refine ⟨hpos, ?_⟩
  by_contra hcon
  push Not at hcon
  obtain ⟨hY4, hYX⟩ := hcon
  have key : Y * (4 * Y - 3) ^ 2 - X * (4 * X - 3) ^ 2 =
      (Y - X) * (16 * X ^ 2 + 16 * X * Y + 16 * Y ^ 2 - 24 * X - 24 * Y + 9) := by ring
  rcases le_or_gt (1 / 4) X with hX4 | hX4
  · -- `1/4 ≤ X < Y ≤ 3/4`: the function `t (4t - 3)^2` is decreasing on `[1/4, 3/4]`
    have hXY : X < Y := h1.resolve_right (by linarith)
    have h4 : 16 * X ^ 2 + 16 * X * Y + 16 * Y ^ 2 - 24 * X - 24 * Y + 9 ≤ 0 := by
      nlinarith [mul_nonneg (sub_nonneg.2 hXY.le) (sub_nonneg.2 hY4),
        mul_nonneg (sub_nonneg.2 hX4) (sub_nonneg.2 hY4)]
    have h5 : 1 / 4 ≤ X * (4 * X - 3) ^ 2 := by nlinarith
    rcases h3 with h3 | h3
    · nlinarith [mul_nonneg (sub_nonneg.2 hXY.le) (neg_nonneg.2 h4)]
    · linarith
  · -- `Y < X < 1/4`: the function `t (4t - 3)^2` is increasing on `[0, 1/4]`
    have h4 : (2 * X - 1) ^ 2 < (2 * Y - 1) ^ 2 := h2.resolve_right (by nlinarith)
    have h5 : Y < X := by
      by_contra h6
      push Not at h6
      nlinarith
    have hX16 := hYX h5
    have h6 : 0 ≤ 16 * X ^ 2 + 16 * X * Y + 16 * Y ^ 2 - 24 * X - 24 * Y + 9 := by
      nlinarith [mul_nonneg hpos.le hY0]
    rcases h3 with h3 | h3
    · nlinarith [mul_nonneg (sub_nonneg.2 h5.le) h6]
    · nlinarith

/-! ### Part C. Directions -/

/-- **Case 1:** `C^2 ≥ 1/2` and `P^2 > 1/2`.  We write the equations with `k = 1, 2` as `A₁ = u R₁` and `A₂ = -u^2 R₂`, where
`A₁ = a₁ C - i b₁ S`, `R₁ = c₁ P - i d₁ Q` and so on.  They give `A₂ conj(A₁)^2 = -R₂ conj(R₁)^2`; but the real part of
`A₂ conj(A₁)^2` is nonnegative and the real part of `R₂ conj(R₁)^2` is positive. -/
theorem smallN_case1 (hCS : C ^ 2 + S ^ 2 = 1) (hPQ : P ^ 2 + Q ^ 2 = 1) (hUV : U ^ 2 + V ^ 2 = 1)
    (w₁ : SmallNPos a₁ b₁ c₁ d₁) (w₂ : SmallNPos a₂ b₂ c₂ d₂) (e₁ : SmallNEq a₁ b₁ c₁ d₁ C S P Q U V)
    (e₂ : SmallNEq2 a₂ b₂ c₂ d₂ C S P Q U V) (hC : 1 / 2 ≤ C ^ 2) (hP : 1 / 2 < P ^ 2) : False := by
  have key : a₂ * (C ^ 2 - S ^ 2) * ((a₁ * C) ^ 2 - (b₁ * S) ^ 2) + 2 * (b₂ * (2 * C * S)) * (a₁ * C) * (b₁ * S) +
      (c₂ * (P ^ 2 - Q ^ 2) * ((c₁ * P) ^ 2 - (d₁ * Q) ^ 2) + 2 * (d₂ * (2 * P * Q)) * (c₁ * P) * (d₁ * Q)) = 0 := by
    rw [e₂.re, e₂.im, e₁.re, e₁.im]
    linear_combination (-(c₂ * (P ^ 2 - Q ^ 2) * ((c₁ * P) ^ 2 - (d₁ * Q) ^ 2) +
      2 * (d₂ * (2 * P * Q)) * (c₁ * P) * (d₁ * Q))) * (U ^ 2 + V ^ 2 + 1) * hUV
  have ha₁ := w₁.a_pos
  have hc₁ := w₁.c_pos
  obtain ⟨hb₁, hba₁, hd₁, hdc₁⟩ := w₁
  have h1 : (b₁ * S) ^ 2 ≤ (a₁ * C) ^ 2 := by
    rw [mul_pow, mul_pow]
    exact mul_le_mul (pow_le_pow_left₀ hb₁ hba₁.le 2) (by linarith) (sq_nonneg _) (sq_nonneg _)
  have h2 : (d₁ * Q) ^ 2 < (c₁ * P) ^ 2 := by
    rw [mul_pow, mul_pow]
    exact mul_lt_mul'' (pow_lt_pow_left₀ hdc₁ hd₁ two_ne_zero) (by linarith) (sq_nonneg _) (sq_nonneg _)
  have h3 : 0 ≤ a₂ * (C ^ 2 - S ^ 2) * ((a₁ * C) ^ 2 - (b₁ * S) ^ 2) :=
    mul_nonneg (mul_nonneg w₂.a_pos.le (by linarith)) (by linarith)
  have h4 : 0 < c₂ * (P ^ 2 - Q ^ 2) * ((c₁ * P) ^ 2 - (d₁ * Q) ^ 2) :=
    mul_pos (mul_pos w₂.c_pos (by linarith)) (by linarith)
  have h5 : 0 ≤ (b₂ * a₁ * b₁) * (S ^ 2 * C ^ 2) :=
    mul_nonneg (mul_nonneg (mul_nonneg w₂.hb ha₁.le) hb₁) (by positivity)
  have h6 : 0 ≤ (d₂ * c₁ * d₁) * (Q ^ 2 * P ^ 2) :=
    mul_nonneg (mul_nonneg (mul_nonneg w₂.hd hc₁.le) hd₁) (by positivity)
  linarith

/-- Division by `c P - i d Q` gives the direction of `U + iV`. -/
theorem SmallNEq.solve (e : SmallNEq a b c d C S P Q U V) :
    ((c * P) ^ 2 + (d * Q) ^ 2) * U = a * C * (c * P) + b * S * (d * Q) ∧
      ((c * P) ^ 2 + (d * Q) ^ 2) * V = a * C * (d * Q) - b * S * (c * P) := by
  rw [e.re, e.im]
  constructor <;> ring

/-- If the real part `a C` of the left-hand side is not `0`, then `c P - i d Q` is not `0`. -/
theorem SmallNEq.denom_pos (e : SmallNEq a b c d C S P Q U V) (h : a * C ≠ 0) : 0 < (c * P) ^ 2 + (d * Q) ^ 2 := by
  refine lt_of_le_of_ne (by positivity) fun h0 => h ?_
  have h1 : c * P = 0 := pow_eq_zero_iff two_ne_zero |>.1 (by linarith [sq_nonneg (c * P), sq_nonneg (d * Q)])
  have h2 : d * Q = 0 := pow_eq_zero_iff two_ne_zero |>.1 (by linarith [sq_nonneg (c * P), sq_nonneg (d * Q)])
  rw [e.re]
  linear_combination U * h1 + V * h2

/-- If `C^2 < S^2` and `Q^2 < P^2`, then the equations with `k = 1, 2` show that the direction of `u = U + iV` lies between
those of `1` and `f = P + iQ`. -/
theorem smallN_between (hC0 : 0 < C) (hS0 : 0 < S) (hP0 : 0 < P) (hCS : C ^ 2 < S ^ 2) (hQP : Q ^ 2 < P ^ 2)
    (w₁ : SmallNPos a₁ b₁ c₁ d₁) (w₂ : SmallNPos a₂ b₂ c₂ d₂) (e₁ : SmallNEq a₁ b₁ c₁ d₁ C S P Q U V)
    (e₂ : SmallNEq2 a₂ b₂ c₂ d₂ C S P Q U V) : 0 < U ∧ 0 ≤ Q * V ∧ (P * V) ^ 2 ≤ (Q * U) ^ 2 := by
  have ha₁ : 0 < a₁ * C := mul_pos w₁.a_pos hC0
  have hb₁ : 0 ≤ b₁ * S := mul_nonneg w₁.hb hS0.le
  have ha₂ : 0 < a₂ * (S ^ 2 - C ^ 2) := mul_pos w₂.a_pos (sub_pos.2 hCS)
  have hb₂ : 0 ≤ b₂ * (2 * C * S) := mul_nonneg w₂.hb (by positivity)
  have hc₁ : 0 < c₁ * P := mul_pos w₁.c_pos hP0
  have hc₂ : 0 < c₂ * (P ^ 2 - Q ^ 2) := mul_pos w₂.c_pos (sub_pos.2 hQP)
  have n₁ := e₁.denom_pos ha₁.ne'
  have n₂ := e₂.denom_pos (by intro h; linarith)
  obtain ⟨r₁, i₁⟩ := e₁.solve
  obtain ⟨r₂, i₂⟩ := e₂.solve
  rcases le_or_gt 0 Q with hQ | hQ
  · -- `Q ≥ 0`: then `U > 0`, `U V ≥ 0` and `P V ≤ Q U`
    have hU : 0 < U := by
      have h1 := mul_pos ha₁ hc₁
      have h2 := mul_nonneg hb₁ (mul_nonneg w₁.hd hQ)
      exact (mul_pos_iff_of_pos_left n₁).1 (by linarith)
    have hV : 0 ≤ V := by
      have h1 := mul_nonneg ha₂.le (mul_nonneg w₂.hd (mul_nonneg (mul_nonneg zero_le_two hP0.le) hQ))
      have h2 := mul_nonneg hb₂ hc₂.le
      have h3 : 0 ≤ 2 * U * V := (mul_nonneg_iff_of_pos_left n₂).1 (by linarith)
      exact (mul_nonneg_iff_of_pos_left (by linarith)).1 h3
    refine ⟨hU, mul_nonneg hQ hV, pow_le_pow_left₀ (mul_nonneg hP0.le hV) ?_ 2⟩
    have h1 : ((c₁ * P) ^ 2 + (d₁ * Q) ^ 2) * (Q * U - P * V) =
        a₁ * C * (P * Q * (c₁ - d₁)) + b₁ * S * (d₁ * Q ^ 2 + c₁ * P ^ 2) := by linear_combination Q * r₁ - P * i₁
    have h2 := mul_nonneg ha₁.le (mul_nonneg (mul_nonneg hP0.le hQ) (sub_nonneg.2 w₁.hdc.le))
    have h3 := mul_nonneg hb₁ (add_nonneg (mul_nonneg w₁.hd (sq_nonneg Q)) (mul_nonneg w₁.c_pos.le (sq_nonneg P)))
    linarith [(mul_nonneg_iff_of_pos_left n₁).1 (h1 ▸ add_nonneg h2 h3)]
  · -- `Q < 0`: then `V ≤ 0`, `U^2 > V^2`, `U > V`, and `(P U + Q V) (P V - Q U) ≥ 0`
    have hV : V ≤ 0 := by
      by_contra hV
      push Not at hV
      have h1 := mul_nonpos_of_nonneg_of_nonpos ha₁.le (mul_nonpos_of_nonneg_of_nonpos w₁.hd hQ.le)
      have h2 := mul_nonneg hb₁ hc₁.le
      linarith [mul_pos n₁ hV]
    have h1 : 0 < U ^ 2 - V ^ 2 := by
      have h1 := mul_pos ha₂ hc₂
      have h2 := mul_nonneg hb₂ (mul_nonneg w₂.hd (mul_nonneg (mul_nonneg zero_le_two hP0.le) (neg_nonneg.2 hQ.le)))
      exact (mul_pos_iff_of_pos_left n₂).1 (by linarith)
    have h2 : 0 < U - V := by
      have h3 : -(d₁ * Q) ≤ c₁ * P := by
        rw [← mul_neg]
        exact mul_le_mul w₁.hdc.le (by nlinarith) (by linarith) w₁.c_pos.le
      have h4 := mul_pos ha₁ (add_pos_of_pos_of_nonneg hc₁ (mul_nonneg w₁.hd (neg_nonneg.2 hQ.le)))
      have h5 := mul_nonneg hb₁ (by linarith : 0 ≤ c₁ * P + d₁ * Q)
      exact (mul_pos_iff_of_pos_left n₁).1 (by linarith)
    have h3 : 0 < U + V := (mul_pos_iff_of_pos_left h2).1 (by linarith)
    have hU : 0 < U := by linarith
    have hQV : 0 ≤ Q * V := mul_nonneg_of_nonpos_of_nonpos hQ.le hV
    refine ⟨hU, hQV, ?_⟩
    have h4 : ((c₂ * (P ^ 2 - Q ^ 2)) ^ 2 + (d₂ * (2 * P * Q)) ^ 2) * (2 * (P * U + Q * V) * (P * V - Q * U)) =
        a₂ * (S ^ 2 - C ^ 2) * (2 * P * -Q * (P ^ 2 - Q ^ 2) * (c₂ - d₂)) +
          b₂ * (2 * C * S) * (c₂ * (P ^ 2 - Q ^ 2) ^ 2 + d₂ * (2 * P * Q) ^ 2) := by
      linear_combination (2 * P * Q) * r₂ - (P ^ 2 - Q ^ 2) * i₂
    have h5 := mul_nonneg ha₂.le (mul_nonneg (mul_nonneg (mul_nonneg (mul_nonneg zero_le_two hP0.le) (neg_nonneg.2 hQ.le))
      (sub_nonneg.2 hQP.le)) (sub_nonneg.2 w₂.hdc.le))
    have h6 := mul_nonneg hb₂ (add_nonneg (mul_nonneg w₂.c_pos.le (sq_nonneg (P ^ 2 - Q ^ 2)))
      (mul_nonneg w₂.hd (sq_nonneg (2 * P * Q))))
    have h7 := (mul_nonneg_iff_of_pos_left n₂).1 (h4 ▸ add_nonneg h5 h6)
    have h8 : 0 ≤ P * V - Q * U :=
      (mul_nonneg_iff_of_pos_left (mul_pos two_pos (add_pos_of_pos_of_nonneg (mul_pos hP0 hU) hQV))).1 h7
    have h9 := pow_le_pow_left₀ (mul_nonneg hP0.le (neg_nonneg.2 hV)) (by linarith : P * -V ≤ -Q * U) 2
    linarith

/-- **Case 2:** `0 < C^2 < 1/2` and `P^2 > 3/4`.  Since `u` lies between `1` and `f`, and `|arg f| < 30°`, the real part of
the right-hand side of the equation with `k = 3` is nonnegative, but that of the left-hand side is negative. -/
theorem smallN_case2 (hCS : C ^ 2 + S ^ 2 = 1) (hPQ : P ^ 2 + Q ^ 2 = 1) (hC0 : 0 < C) (hS0 : 0 < S) (hP0 : 0 < P)
    (w₁ : SmallNPos a₁ b₁ c₁ d₁) (w₂ : SmallNPos a₂ b₂ c₂ d₂) (w₃ : SmallNPos a₃ b₃ c₃ d₃)
    (e₁ : SmallNEq a₁ b₁ c₁ d₁ C S P Q U V) (e₂ : SmallNEq2 a₂ b₂ c₂ d₂ C S P Q U V)
    (e₃ : SmallNEq3 a₃ b₃ c₃ d₃ C S P Q U V) (hC : C ^ 2 < 1 / 2) (hP : 3 / 4 < P ^ 2) : False := by
  have hQ : Q ^ 2 < 1 / 4 := by linarith
  obtain ⟨hU, hQV, h1⟩ := smallN_between hC0 hS0 hP0 (by linarith) (by linarith) w₁ w₂ e₁ e₂
  rw [mul_pow, mul_pow] at h1
  have h2 : 3 * V ^ 2 ≤ U ^ 2 := by
    have h3 : 3 / 4 * V ^ 2 ≤ P ^ 2 * V ^ 2 := mul_le_mul_of_nonneg_right hP.le (sq_nonneg V)
    have h4 : Q ^ 2 * U ^ 2 ≤ 1 / 4 * U ^ 2 := mul_le_mul_of_nonneg_right hQ.le (sq_nonneg U)
    linarith
  have h3 : a₃ * (C * (C ^ 2 - 3 * S ^ 2)) < 0 :=
    mul_neg_of_pos_of_neg w₃.a_pos (mul_neg_of_pos_of_neg hC0 (by linarith))
  have h4 : 0 ≤ c₃ * (P * (P ^ 2 - 3 * Q ^ 2) * (U * (U ^ 2 - 3 * V ^ 2))) :=
    mul_nonneg w₃.c_pos.le (mul_nonneg (mul_nonneg hP0.le (by linarith)) (mul_nonneg hU.le (by linarith)))
  have h5 : 0 ≤ d₃ * (Q * V * ((3 * P ^ 2 - Q ^ 2) * (3 * U ^ 2 - V ^ 2))) :=
    mul_nonneg w₃.hd (mul_nonneg hQV (mul_nonneg (by linarith) (by linarith [sq_nonneg V])))
  linarith [e₃.re]

/-- **Case 3:** `P^2 < C^2 < 1/16`.  The equation with `k = 2` gives `U^2 < 1/4`; so the signs of the real and imaginary
parts of `e^3`, `f^3`, `u^3` are known, and the equations with `k = 1` and `k = 3` contradict each other. -/
theorem smallN_case3 (hCS : C ^ 2 + S ^ 2 = 1) (hPQ : P ^ 2 + Q ^ 2 = 1) (hUV : U ^ 2 + V ^ 2 = 1) (hC0 : 0 < C)
    (hS0 : 0 < S) (hP0 : 0 ≤ P) (w₁ : SmallNPos a₁ b₁ c₁ d₁) (w₂ : SmallNPos a₂ b₂ c₂ d₂)
    (w₃ : SmallNPos a₃ b₃ c₃ d₃) (ha₂ : b₂ + c₂ + d₂ ≤ a₂)
    (e₁ : SmallNEq a₁ b₁ c₁ d₁ C S P Q U V) (e₂ : SmallNEq2 a₂ b₂ c₂ d₂ C S P Q U V)
    (e₃ : SmallNEq3 a₃ b₃ c₃ d₃ C S P Q U V) (hC : C ^ 2 < 1 / 16) (hP : P ^ 2 < C ^ 2) : False := by
  have hU : U ^ 2 < 1 / 4 := by
    -- `(7/8) (c₂ + d₂) ≤ -a₂ cos 2α ≤ c₂ (Q² - P²) (V² - U²) + d₂ / 2`
    have h1 : (2 * P * Q) * (2 * U * V) ≤ 1 / 2 := by
      have h2 : (2 * P * Q) ^ 2 ≤ 1 / 4 := by nlinarith [sq_nonneg P, sq_nonneg Q]
      have h3 : (2 * U * V) ^ 2 ≤ 1 := by nlinarith [sq_nonneg (U ^ 2 - V ^ 2)]
      nlinarith [sq_nonneg (2 * P * Q - (2 * U * V) / 2)]
    have h4 : d₂ * ((2 * P * Q) * (2 * U * V)) ≤ d₂ * (1 / 2) := mul_le_mul_of_nonneg_left h1 w₂.hd
    have h5 : (c₂ + d₂) * (7 / 8) ≤ a₂ * (S ^ 2 - C ^ 2) :=
      mul_le_mul (by linarith [w₂.hb]) (by linarith) (by norm_num) w₂.a_pos.le
    have h6 : c₂ * (7 / 8) ≤ c₂ * ((Q ^ 2 - P ^ 2) * (V ^ 2 - U ^ 2)) := by linarith [e₂.re, w₂.hd]
    have h7 := le_of_mul_le_mul_left h6 w₂.c_pos
    have h8 : 0 ≤ V ^ 2 - U ^ 2 := by
      by_contra h
      push Not at h
      have : (Q ^ 2 - P ^ 2) * (V ^ 2 - U ^ 2) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos (by linarith) h.le
      linarith
    have h9 : (Q ^ 2 - P ^ 2) * (V ^ 2 - U ^ 2) ≤ 1 * (V ^ 2 - U ^ 2) :=
      mul_le_mul_of_nonneg_right (by linarith [sq_nonneg P]) h8
    linarith
  have ha₁ : 0 < a₁ * C := mul_pos w₁.a_pos hC0
  have hb₁ : 0 ≤ b₁ * S := mul_nonneg w₁.hb hS0.le
  have ha₃ : a₃ * (C * (C ^ 2 - 3 * S ^ 2)) < 0 :=
    mul_neg_of_pos_of_neg w₃.a_pos (mul_neg_of_pos_of_neg hC0 (by linarith))
  have hb₃ : b₃ * (S * (3 * C ^ 2 - S ^ 2)) ≤ 0 :=
    mul_nonpos_of_nonneg_of_nonpos w₃.hb (mul_neg_of_pos_of_neg hS0 (by linarith)).le
  have hc₁ : 0 ≤ c₁ * P := mul_nonneg w₁.c_pos.le hP0
  have hc₃ : c₃ * (P * (P ^ 2 - 3 * Q ^ 2)) ≤ 0 :=
    mul_nonpos_of_nonneg_of_nonpos w₃.c_pos.le (mul_nonpos_of_nonneg_of_nonpos hP0 (by linarith))
  have n₁ := e₁.denom_pos ha₁.ne'
  have n₃ := e₃.denom_pos ha₃.ne
  obtain ⟨r₁, i₁⟩ := e₁.solve
  obtain ⟨r₃, i₃⟩ := e₃.solve
  rcases le_or_gt 0 Q with hQ | hQ
  · -- `Q ≥ 0`: then `U = 0`, `P = 0`, `V > 0`, and the real part of the third equation fails
    have hd₃ : d₃ * (Q * (3 * P ^ 2 - Q ^ 2)) ≤ 0 :=
      mul_nonpos_of_nonneg_of_nonpos w₃.hd (mul_nonpos_of_nonneg_of_nonpos hQ (by linarith))
    have h1 := mul_nonneg ha₁.le hc₁
    have h2 := mul_nonneg hb₁ (mul_nonneg w₁.hd hQ)
    have h3 : 0 ≤ U := (mul_nonneg_iff_of_pos_left n₁).1 (by linarith)
    have h4 : 0 ≤ U * (U ^ 2 - 3 * V ^ 2) := (mul_nonneg_iff_of_pos_left n₃).1
      (r₃ ▸ add_nonneg (mul_nonneg_of_nonpos_of_nonpos ha₃.le hc₃) (mul_nonneg_of_nonpos_of_nonpos hb₃ hd₃))
    have h5 : U = 0 := by
      by_contra h
      have := mul_neg_of_pos_of_neg (lt_of_le_of_ne h3 (Ne.symm h)) (by linarith : U ^ 2 - 3 * V ^ 2 < 0)
      linarith
    subst h5
    have h6 : P = 0 := by
      have h6 : a₁ * C * (c₁ * P) = 0 := by linarith
      exact (mul_eq_zero.1 ((mul_eq_zero.1 h6).resolve_left ha₁.ne')).resolve_left w₁.c_pos.ne'
    subst h6
    have h7 := e₁.re
    have h8 : 0 < V := by
      by_contra hV
      push Not at hV
      have := mul_nonpos_of_nonneg_of_nonpos w₁.hd (mul_nonpos_of_nonneg_of_nonpos hQ hV)
      linarith
    have h9 := e₃.re
    have h10 := mul_nonneg w₃.hd (mul_nonneg (pow_nonneg hQ 3) (pow_nonneg h8.le 3))
    linarith
  · -- `Q < 0`: then `V = 0`
    have hd₃ : 0 ≤ d₃ * (Q * (3 * P ^ 2 - Q ^ 2)) :=
      mul_nonneg w₃.hd (mul_nonneg_of_nonpos_of_nonpos hQ.le (by linarith))
    have h1 : V ≤ 0 := by
      by_contra hV
      push Not at hV
      have h1 := mul_nonpos_of_nonneg_of_nonpos ha₁.le (mul_nonpos_of_nonneg_of_nonpos w₁.hd hQ.le)
      linarith [mul_nonneg hb₁ hc₁, mul_pos n₁ hV]
    have h2 : 0 ≤ V := by
      by_contra hV
      push Not at hV
      have h2 := mul_nonpos_of_nonpos_of_nonneg ha₃.le hd₃
      linarith [mul_nonneg_of_nonpos_of_nonpos hb₃ hc₃,
        mul_pos n₃ (mul_pos_of_neg_of_neg hV (by linarith : 3 * U ^ 2 - V ^ 2 < 0))]
    obtain rfl : V = 0 := le_antisymm h1 h2
    linarith

/-! ### Part D. Weights: the cases `n = 2, 3, 4` -/

/-- `n = 4` in real coordinates, with `S ≥ 0`. -/
theorem smallN_real_four_aux (hCS : C ^ 2 + S ^ 2 = 1) (hPQ : P ^ 2 + Q ^ 2 = 1) (hUV : U ^ 2 + V ^ 2 = 1)
    (hC0 : 0 ≤ C) (hS0 : 0 ≤ S) (hP0 : 0 ≤ P)
    (w₁ : SmallNPos a₁ b₁ c₁ d₁) (w₂ : SmallNPos a₂ b₂ c₂ d₂) (w₃ : SmallNPos a₃ b₃ c₃ d₃)
    (ha₁ : b₁ + c₁ + d₁ ≤ a₁) (ha₂ : b₂ + c₂ + d₂ ≤ a₂) (ha₃ : b₃ + c₃ + d₃ ≤ a₃)
    (e₁ : SmallNEq a₁ b₁ c₁ d₁ C S P Q U V) (e₂ : SmallNEq2 a₂ b₂ c₂ d₂ C S P Q U V)
    (e₃ : SmallNEq3 a₃ b₃ c₃ d₃ C S P Q U V) :
    (b₁ = 0 ∧ d₁ = 0 ∧ a₁ = c₁) ∨ (b₂ = 0 ∧ d₂ = 0 ∧ a₂ = c₂) ∨ (b₃ = 0 ∧ d₃ = 0 ∧ a₃ = c₃) := by
  have hS : S ^ 2 = 1 - C ^ 2 := by linarith
  have hQ : Q ^ 2 = 1 - P ^ 2 := by linarith
  -- `|e²| = |e³| = 1`, and the squares of the real parts of `e²` and `e³`
  have n2 : ∀ {x y : ℝ}, x ^ 2 + y ^ 2 = 1 → (x ^ 2 - y ^ 2) ^ 2 + (2 * x * y) ^ 2 = 1 := fun {x y} h => by
    linear_combination (x ^ 2 + y ^ 2 + 1) * h
  have n3 : ∀ {x y : ℝ}, x ^ 2 + y ^ 2 = 1 → (x * (x ^ 2 - 3 * y ^ 2)) ^ 2 + (y * (3 * x ^ 2 - y ^ 2)) ^ 2 = 1 :=
    fun {x y} h => by linear_combination ((x ^ 2 + y ^ 2) ^ 2 + (x ^ 2 + y ^ 2) + 1) * h
  have r2 : ∀ {x y : ℝ}, y ^ 2 = 1 - x ^ 2 → (x ^ 2 - y ^ 2) ^ 2 = (2 * x ^ 2 - 1) ^ 2 := fun {x y} h => by
    rw [h]; ring
  have r3 : ∀ {x y : ℝ}, y ^ 2 = 1 - x ^ 2 → (x * (x ^ 2 - 3 * y ^ 2)) ^ 2 = x ^ 2 * (4 * x ^ 2 - 3) ^ 2 :=
    fun {x y} h => by rw [h]; ring
  rcases e₁.length_four w₁ ha₁ hCS hPQ hUV with h1 | h1
  · exact Or.inl h1
  rcases e₂.length_four w₂ ha₂ (n2 hCS) (n2 hPQ) (by linear_combination n2 hUV) with h2 | h2
  · exact Or.inr (Or.inl h2)
  rcases e₃.length_four w₃ ha₃ (n3 hCS) (n3 hPQ) (n3 hUV) with h3 | h3
  · exact Or.inr (Or.inr h3)
  exfalso
  rcases le_or_gt (1 / 2) (C ^ 2) with hC | hC
  · exact smallN_case1 hCS hPQ hUV w₁ w₂ e₁ e₂ hC (by rcases h1 with h1 | h1 <;> linarith)
  · rw [r2 hS, r2 hQ] at h2
    rw [r3 hS, r3 hQ] at h3
    obtain ⟨h4, h5⟩ := smallN_region (sq_nonneg C) hC (sq_nonneg P) (by linarith [sq_nonneg Q]) h1 h2 h3
    have hC1 : 0 < C := lt_of_le_of_ne hC0 (by rintro rfl; simp at h4)
    have hS1 : 0 < S := lt_of_le_of_ne hS0 (by rintro rfl; linarith)
    rcases h5 with h5 | ⟨h5, h6⟩
    · have hP1 : 0 < P := lt_of_le_of_ne hP0 (by rintro rfl; norm_num at h5)
      exact smallN_case2 hCS hPQ hC1 hS1 hP1 w₁ w₂ w₃ e₁ e₂ e₃ hC h5
    · exact smallN_case3 hCS hPQ hUV hC1 hS1 hP0 w₁ w₂ w₃ ha₂ e₁ e₂ e₃ h6 h5

/-- `n = 4` in real coordinates: for one of the three equations the four weights are equal. -/
theorem smallN_real_four (hCS : C ^ 2 + S ^ 2 = 1) (hPQ : P ^ 2 + Q ^ 2 = 1) (hUV : U ^ 2 + V ^ 2 = 1)
    (hC0 : 0 ≤ C) (hP0 : 0 ≤ P)
    (w₁ : SmallNPos a₁ b₁ c₁ d₁) (w₂ : SmallNPos a₂ b₂ c₂ d₂) (w₃ : SmallNPos a₃ b₃ c₃ d₃)
    (ha₁ : b₁ + c₁ + d₁ ≤ a₁) (ha₂ : b₂ + c₂ + d₂ ≤ a₂) (ha₃ : b₃ + c₃ + d₃ ≤ a₃)
    (e₁ : SmallNEq a₁ b₁ c₁ d₁ C S P Q U V) (e₂ : SmallNEq2 a₂ b₂ c₂ d₂ C S P Q U V)
    (e₃ : SmallNEq3 a₃ b₃ c₃ d₃ C S P Q U V) :
    (b₁ = 0 ∧ d₁ = 0 ∧ a₁ = c₁) ∨ (b₂ = 0 ∧ d₂ = 0 ∧ a₂ = c₂) ∨ (b₃ = 0 ∧ d₃ = 0 ∧ a₃ = c₃) := by
  rcases le_or_gt 0 S with hS | hS
  · exact smallN_real_four_aux hCS hPQ hUV hC0 hS hP0 w₁ w₂ w₃ ha₁ ha₂ ha₃ e₁ e₂ e₃
  · -- complex conjugation
    exact smallN_real_four_aux (C := C) (S := -S) (P := P) (Q := -Q) (U := U) (V := -V)
      (by linarith) (by linarith) (by linarith) hC0 (by linarith) hP0 w₁ w₂ w₃ ha₁ ha₂ ha₃
      ⟨by linarith [e₁.re], by linarith [e₁.im]⟩ ⟨by linarith [e₂.re], by linarith [e₂.im]⟩
      ⟨by linarith [e₃.re], by linarith [e₃.im]⟩

/-- `n = 3` in real coordinates: for one of the two equations the three weights are equal. -/
theorem smallN_real_three (hPQ : P ^ 2 + Q ^ 2 = 1) (hUV : U ^ 2 + V ^ 2 = 1) (hd₁ : 0 ≤ d₁) (hdc₁ : d₁ < c₁)
    (ha₁ : c₁ + d₁ ≤ 2 * a₁) (hd₂ : 0 ≤ d₂) (hdc₂ : d₂ < c₂) (ha₂ : c₂ + d₂ ≤ 2 * a₂)
    (e₁ : SmallNEq a₁ 0 c₁ d₁ 1 0 P Q U V) (e₂ : SmallNEq2 a₂ 0 c₂ d₂ 1 0 P Q U V) :
    (d₁ = 0 ∧ c₁ = 2 * a₁) ∨ (d₂ = 0 ∧ c₂ = 2 * a₂) := by
  rcases e₁.length_three hd₁ hdc₁ ha₁ hPQ hUV with h1 | h1
  · exact Or.inl h1
  have e₂' : SmallNEq a₂ 0 c₂ d₂ 1 0 (P ^ 2 - Q ^ 2) (2 * P * Q) (-(U ^ 2 - V ^ 2)) (-(2 * U * V)) :=
    ⟨by linarith [e₂.re], by linarith [e₂.im]⟩
  rcases e₂'.length_three hd₂ hdc₂ ha₂ (by linear_combination (P ^ 2 + Q ^ 2 + 1) * hPQ)
    (by linear_combination (U ^ 2 + V ^ 2 + 1) * hUV) with h2 | h2
  · exact Or.inr h2
  exfalso
  exact smallN_case1 (by norm_num) hPQ hUV ⟨le_rfl, by linarith, hd₁, hdc₁⟩ ⟨le_rfl, by linarith, hd₂, hdc₂⟩ e₁ e₂
    (by norm_num) (by nlinarith)

/-- Two numbers of modulus `1` can be written as `m e` and `m ē` with `|m| = |e| = 1` and `Re e ≥ 0`. -/
theorem smallN_pair {z w : ℂ} (hz : Complex.normSq z = 1) (hw : Complex.normSq w = 1) :
    ∃ m e : ℂ, Complex.normSq m = 1 ∧ Complex.normSq e = 1 ∧ 0 ≤ e.re ∧ z = m * e ∧ w = m * conj e := by
  have hzw : z * w ≠ 0 := by
    intro h
    have h1 := congrArg Complex.normSq h
    rw [map_mul, hz, hw, map_zero] at h1
    norm_num at h1
  obtain ⟨m, hm⟩ : ∃ m : ℂ, m ^ 2 = z * w :=
    ⟨Complex.exp (Complex.log (z * w) / 2), by
      rw [← Complex.exp_natCast_mul, Nat.cast_ofNat, mul_div_cancel₀ _ two_ne_zero, Complex.exp_log hzw]⟩
  have hm1 : Complex.normSq m = 1 := by
    have h : Complex.normSq m ^ 2 = 1 := by rw [← map_pow, hm, map_mul, hz, hw, one_mul]
    exact (pow_eq_one_iff_of_nonneg (Complex.normSq_nonneg m) two_ne_zero).1 h
  have hm2 : m * conj m = 1 := by rw [Complex.mul_conj, hm1, Complex.ofReal_one]
  have hz2 : z * conj z = 1 := by rw [Complex.mul_conj, hz, Complex.ofReal_one]
  have he : Complex.normSq (conj m * z) = 1 := by rw [map_mul, Complex.normSq_conj, hm1, hz, one_mul]
  have h1 : z = m * (conj m * z) := by linear_combination (-z) * hm2
  have h2 : w = m * conj (conj m * z) := by
    rw [map_mul, Complex.conj_conj]
    linear_combination (-conj z) * hm - w * hz2
  rcases le_or_gt 0 (conj m * z).re with h | h
  · exact ⟨m, conj m * z, hm1, he, h, h1, h2⟩
  · refine ⟨-m, -(conj m * z), by rw [Complex.normSq_neg, hm1], by rw [Complex.normSq_neg, he], ?_, ?_, ?_⟩
    · rw [Complex.neg_re]; linarith
    · rw [neg_mul_neg]; exact h1
    · rw [map_neg, neg_mul_neg]; exact h2

/-- The case `n = 4` of `smallN_weights`. -/
theorem smallN_weights_four {z : Fin 4 → ℂ} (hz : ∀ j, Complex.normSq (z j) = 1) {W : ℕ → Fin 4 → ℝ}
    (hW0 : ∀ k, 1 ≤ k → k ≤ 3 → 0 < W k 0)
    (hW : ∀ k, 1 ≤ k → k ≤ 3 → W k 0 ≤ W k 1 ∧ W k 1 ≤ W k 2 ∧ W k 2 ≤ W k 3)
    (h : ∀ k, 1 ≤ k → k ≤ 3 → ∑ j, (W k j : ℂ) * z j ^ k = 0) : ∃ k, 1 ≤ k ∧ k ≤ 3 ∧ W k 0 = W k 3 := by
  obtain ⟨m, e, hm, he, he0, h2, h3⟩ := smallN_pair (hz 2) (hz 3)
  obtain ⟨m', f, hm', hf, hf0, h0, h1⟩ := smallN_pair (hz 0) (hz 1)
  -- `m' = -m u`
  obtain ⟨u, hu⟩ : ∃ u, u = -(conj m * m') := ⟨_, rfl⟩
  have hu1 : Complex.normSq u = 1 := by
    rw [hu, Complex.normSq_neg, map_mul, Complex.normSq_conj, hm, hm', one_mul]
  have hm2 : m * conj m = 1 := by rw [Complex.mul_conj, hm, Complex.ofReal_one]
  have hmu : m' = -(m * u) := by rw [hu]; linear_combination (-m') * hm2
  have hm0 : m ≠ 0 := by rintro rfl; simp at hm
  have key : ∀ k, 1 ≤ k → k ≤ 3 → (W k 3 : ℂ) * conj e ^ k + W k 2 * e ^ k +
      (-u) ^ k * (W k 1 * conj f ^ k + W k 0 * f ^ k) = 0 := by
    intro k hk1 hk3
    have h4 := h k hk1 hk3
    rw [Fin.sum_univ_four, h0, h1, h2, h3, hmu] at h4
    have h5 : m ^ k * ((W k 3 : ℂ) * conj e ^ k + W k 2 * e ^ k +
        (-u) ^ k * (W k 1 * conj f ^ k + W k 0 * f ^ k)) = 0 := by
      rw [← h4, mul_pow, mul_pow, mul_pow, mul_pow, show -(m * u) = m * -u by ring, mul_pow]
      ring
    exact (mul_eq_zero.1 h5).resolve_left (pow_ne_zero k hm0)
  -- real and imaginary parts
  have k1 := key 1 le_rfl (by norm_num)
  have k2 := key 2 (by norm_num) (by norm_num)
  have k3 := key 3 (by norm_num) le_rfl
  rw [Complex.ext_iff] at k1 k2 k3
  simp only [pow_succ, pow_zero, one_mul, Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im,
    Complex.ofReal_re, Complex.ofReal_im, Complex.conj_re, Complex.conj_im, Complex.neg_re, Complex.neg_im,
    Complex.zero_re, Complex.zero_im] at k1 k2 k3
  rw [Complex.normSq_apply] at he hf hu1
  have hw : ∀ k, 1 ≤ k → k ≤ 3 →
      SmallNPos (W k 3 + W k 2) (W k 3 - W k 2) (W k 1 + W k 0) (W k 1 - W k 0) ∧
      W k 3 - W k 2 + (W k 1 + W k 0) + (W k 1 - W k 0) ≤ W k 3 + W k 2 := by
    intro k hk1 hk3
    have h4 := hW0 k hk1 hk3
    obtain ⟨h5, h6, h7⟩ := hW k hk1 hk3
    exact ⟨⟨by linarith, by linarith, by linarith, by linarith⟩, by linarith⟩
  obtain ⟨w₁, ha₁⟩ := hw 1 le_rfl (by norm_num)
  obtain ⟨w₂, ha₂⟩ := hw 2 (by norm_num) (by norm_num)
  obtain ⟨w₃, ha₃⟩ := hw 3 (by norm_num) le_rfl
  rcases smallN_real_four (C := e.re) (S := e.im) (P := f.re) (Q := f.im) (U := u.re) (V := u.im)
    (by linarith) (by linarith) (by linarith) he0 hf0 w₁ w₂ w₃ ha₁ ha₂ ha₃
    ⟨by linear_combination k1.1, by linear_combination -k1.2⟩
    ⟨by linear_combination k2.1, by linear_combination -k2.2⟩
    ⟨by linear_combination k3.1, by linear_combination -k3.2⟩ with h4 | h4 | h4
  · exact ⟨1, le_rfl, by norm_num, by linarith [h4.1, h4.2.1, h4.2.2]⟩
  · exact ⟨2, by norm_num, by norm_num, by linarith [h4.1, h4.2.1, h4.2.2]⟩
  · exact ⟨3, by norm_num, le_rfl, by linarith [h4.1, h4.2.1, h4.2.2]⟩

/-- The case `n = 3` of `smallN_weights`. -/
theorem smallN_weights_three {z : Fin 3 → ℂ} (hz : ∀ j, Complex.normSq (z j) = 1) {W : ℕ → Fin 3 → ℝ}
    (hW0 : ∀ k, 1 ≤ k → k ≤ 2 → 0 < W k 0) (hW : ∀ k, 1 ≤ k → k ≤ 2 → W k 0 ≤ W k 1 ∧ W k 1 ≤ W k 2)
    (h : ∀ k, 1 ≤ k → k ≤ 2 → ∑ j, (W k j : ℂ) * z j ^ k = 0) : ∃ k, 1 ≤ k ∧ k ≤ 2 ∧ W k 0 = W k 2 := by
  obtain ⟨m', f, hm', hf, hf0, h0, h1⟩ := smallN_pair (hz 0) (hz 1)
  obtain ⟨m, h2⟩ : ∃ m, m = z 2 := ⟨_, rfl⟩
  have hm : Complex.normSq m = 1 := by rw [h2, hz]
  -- `m' = -m u`
  obtain ⟨u, hu⟩ : ∃ u, u = -(conj m * m') := ⟨_, rfl⟩
  have hu1 : Complex.normSq u = 1 := by
    rw [hu, Complex.normSq_neg, map_mul, Complex.normSq_conj, hm, hm', one_mul]
  have hm2 : m * conj m = 1 := by rw [Complex.mul_conj, hm, Complex.ofReal_one]
  have hmu : m' = -(m * u) := by rw [hu]; linear_combination (-m') * hm2
  have hm0 : m ≠ 0 := by rintro rfl; simp at hm
  have key : ∀ k, 1 ≤ k → k ≤ 2 → (W k 2 : ℂ) + (-u) ^ k * (W k 1 * conj f ^ k + W k 0 * f ^ k) = 0 := by
    intro k hk1 hk3
    have h4 := h k hk1 hk3
    rw [Fin.sum_univ_three, h0, h1, ← h2, hmu] at h4
    have h5 : m ^ k * ((W k 2 : ℂ) + (-u) ^ k * (W k 1 * conj f ^ k + W k 0 * f ^ k)) = 0 := by
      rw [← h4, mul_pow, mul_pow, show -(m * u) = m * -u by ring, mul_pow]
      ring
    exact (mul_eq_zero.1 h5).resolve_left (pow_ne_zero k hm0)
  -- real and imaginary parts
  have k1 := key 1 le_rfl (by norm_num)
  have k2 := key 2 (by norm_num) le_rfl
  rw [Complex.ext_iff] at k1 k2
  simp only [pow_succ, pow_zero, one_mul, Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im,
    Complex.ofReal_re, Complex.ofReal_im, Complex.conj_re, Complex.conj_im, Complex.neg_re, Complex.neg_im,
    Complex.zero_re, Complex.zero_im] at k1 k2
  rw [Complex.normSq_apply] at hf hu1
  obtain ⟨p1, p2⟩ := hW 1 le_rfl (by norm_num)
  obtain ⟨q1, q2⟩ := hW 2 (by norm_num) le_rfl
  have p0 := hW0 1 le_rfl (by norm_num)
  have q0 := hW0 2 (by norm_num) le_rfl
  rcases smallN_real_three (P := f.re) (Q := f.im) (U := u.re) (V := u.im) (a₁ := W 1 2) (c₁ := W 1 1 + W 1 0)
    (d₁ := W 1 1 - W 1 0) (a₂ := W 2 2) (c₂ := W 2 1 + W 2 0) (d₂ := W 2 1 - W 2 0)
    (by linarith) (by linarith) (by linarith) (by linarith) (by linarith) (by linarith) (by linarith) (by linarith)
    ⟨by linear_combination k1.1, by linear_combination -k1.2⟩
    ⟨by linear_combination k2.1, by linear_combination -k2.2⟩ with h4 | h4
  · exact ⟨1, le_rfl, by norm_num, by linarith [h4.1, h4.2]⟩
  · exact ⟨2, by norm_num, le_rfl, by linarith [h4.1, h4.2]⟩

/-- The case `n = 2` of `smallN_weights`. -/
theorem smallN_weights_two {z : Fin 2 → ℂ} (hz : ∀ j, Complex.normSq (z j) = 1) {W : Fin 2 → ℝ}
    (hW0 : 0 < W 0) (hW : W 0 ≤ W 1) (h : ∑ j, (W j : ℂ) * z j ^ 1 = 0) : W 0 = W 1 := by
  rw [Fin.sum_univ_two, pow_one, pow_one] at h
  have h1 := congrArg Complex.normSq (eq_neg_of_add_eq_zero_left h)
  rw [Complex.normSq_neg, map_mul, map_mul, hz, hz, Complex.normSq_ofReal, Complex.normSq_ofReal, mul_one, mul_one,
    mul_self_inj_of_nonneg hW0.le (hW0.le.trans hW)] at h1
  exact h1

/-- **The core of Theorem 1.6(i).**  Let `2 ≤ n ≤ 4`, let `z_1, …, z_n` be of modulus `1`, and for `1 ≤ k ≤ n - 1` let
`W_k(1) ≤ … ≤ W_k(n)` be positive weights with `∑_j W_k(j) z_j^k = 0`.  Then for at least one `k` the weights
`W_k(1), …, W_k(n)` are all equal. -/
theorem smallN_weights {n : ℕ} (hn : 2 ≤ n) (hn4 : n ≤ 4) {z : Fin n → ℂ} (hz : ∀ j, Complex.normSq (z j) = 1)
    {W : ℕ → Fin n → ℝ} (hW0 : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ j, 0 < W k j)
    (hW : ∀ k, 1 ≤ k → k ≤ n - 1 → Monotone (W k))
    (h : ∀ k, 1 ≤ k → k ≤ n - 1 → ∑ j, (W k j : ℂ) * z j ^ k = 0) :
    ∃ k, 1 ≤ k ∧ k ≤ n - 1 ∧ ∀ i j, W k i = W k j := by
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  -- it is enough that the smallest and the largest weight are equal
  suffices H : ∃ k, 1 ≤ k ∧ k ≤ m + 1 - 1 ∧ W k 0 = W k (Fin.last m) by
    obtain ⟨k, hk1, hk2, hk⟩ := H
    have h1 : ∀ i, W k i = W k 0 := fun i =>
      le_antisymm (((hW k hk1 hk2) (Fin.le_last i)).trans hk.ge) ((hW k hk1 hk2) (Fin.zero_le i))
    exact ⟨k, hk1, hk2, fun i j => by rw [h1 i, h1 j]⟩
  obtain rfl | rfl | rfl : m = 1 ∨ m = 2 ∨ m = 3 := by omega
  · exact ⟨1, le_rfl, le_rfl, smallN_weights_two hz (hW0 1 le_rfl le_rfl 0) (hW 1 le_rfl le_rfl (by decide))
      (h 1 le_rfl le_rfl)⟩
  · exact smallN_weights_three hz (fun k h1 h2 => hW0 k h1 h2 0)
      (fun k h1 h2 => ⟨hW k h1 h2 (by decide), hW k h1 h2 (by decide)⟩) h
  · exact smallN_weights_four hz (fun k h1 h2 => hW0 k h1 h2 0)
      (fun k h1 h2 => ⟨hW k h1 h2 (by decide), hW k h1 h2 (by decide), hW k h1 h2 (by decide)⟩) h

/-! ### Part E. From the points to the weights -/

/-- A finite family of real numbers can be sorted. -/
theorem smallN_exists_sorted {n : ℕ} (f : Fin n → ℝ) : ∃ σ : Equiv.Perm (Fin n), Monotone (f ∘ σ) := by
  classical
  -- sort the pairs `(f i, i)` lexicographically
  let F : Fin n → ℝ ×ₗ Fin n := fun i => toLex (f i, i)
  have hF : Function.Injective F := fun i j h => (Prod.ext_iff.1 (toLex.injective h)).2
  have hcard : (univ.image F).card = n := by
    rw [Finset.card_image_of_injective _ hF, Finset.card_univ, Fintype.card_fin]
  let e := (univ.image F).orderIsoOfFin hcard
  have hex : ∀ i, ∃ j, F j = (e i : ℝ ×ₗ Fin n) := fun i => by
    obtain ⟨j, -, hj⟩ := Finset.mem_image.1 (e i).2
    exact ⟨j, hj⟩
  choose σ hσ using hex
  have hinj : Function.Injective σ := fun i j h => by
    apply e.injective
    apply Subtype.ext
    rw [← hσ, ← hσ, h]
  refine ⟨Equiv.ofBijective σ (Finite.injective_iff_bijective.1 hinj), fun i j hij => ?_⟩
  have h1 : F (σ i) ≤ F (σ j) := by
    rw [hσ, hσ]
    exact e.monotone hij
  exact Prod.Lex.monotone_fst _ _ h1

/-- If `g` is positive and nondecreasing on `(0, ∞)`, then `r ↦ r^k g(r^2)` is strictly increasing on `(0, ∞)`, `k ≥ 1`. -/
theorem smallN_strictMonoOn {g : ℝ → ℝ} {k : ℕ} (hk : 1 ≤ k) (hpos : ∀ y, 0 < y → 0 < g y)
    (hmono : MonotoneOn g (Set.Ioi 0)) : StrictMonoOn (fun r => r ^ k * g (r ^ 2)) (Set.Ioi 0) := by
  intro r hr s hs hrs
  have hr0 : 0 < r := hr
  have hs0 : 0 < s := hs
  have h1 : g (r ^ 2) ≤ g (s ^ 2) :=
    hmono (Set.mem_Ioi.2 (by positivity)) (Set.mem_Ioi.2 (by positivity)) (pow_le_pow_left₀ hr0.le hrs.le 2)
  exact mul_lt_mul (pow_lt_pow_left₀ hrs hr0.le (by omega)) h1 (hpos _ (by positivity)) (by positivity)

/-- A zero of the system whose coordinates are `≠ 0` and have equal moduli is a regular polygon (every `n ≥ 2`). -/
theorem smallN_regular_of_norm_eq {n : ℕ} (hn : 2 ≤ n) {g : ℕ → ℝ → ℝ}
    (hpos : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ y, 0 < y → 0 < g k y) {x : Fin n → ℂ} (hx : ∀ j, x j ≠ 0)
    (hnorm : ∀ i j, ‖x i‖ = ‖x j‖) (h : ∀ k, 1 ≤ k → k ≤ n - 1 → sys g k x = 0) : IsRegularPolygon x := by
  let i0 : Fin n := ⟨0, by omega⟩
  have hp : ∀ k, 0 < k → k < n → ∑ j, x j ^ k = 0 := by
    intro k hk0 hkn
    have h1 := h k hk0 (by omega)
    have h2 : ∀ j, Complex.normSq (x j) = Complex.normSq (x i0) := fun j => by
      rw [Complex.normSq_eq_norm_sq, Complex.normSq_eq_norm_sq, hnorm j i0]
    simp only [sys, h2] at h1
    rw [← Finset.sum_mul] at h1
    refine (mul_eq_zero.1 h1).resolve_right (Complex.ofReal_ne_zero.2 (hpos k hk0 (by omega) _ ?_).ne')
    exact Complex.normSq_pos.2 (hx i0)
  exact isRegularPolygon_of_psum_eq_zero hn x (injective_of_psum_eq_zero (by omega) x ⟨i0, hx i0⟩ hp) hp

/-- Theorem 1.6(i) for zeros without zero coordinates. -/
theorem smallN_regular_of_ne_zero {n : ℕ} (hn : 2 ≤ n) (hn4 : n ≤ 4) {g : ℕ → ℝ → ℝ}
    (hpos : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ y, 0 < y → 0 < g k y)
    (hmono : ∀ k, 1 ≤ k → k ≤ n - 1 → StrictMonoOn (fun r => r ^ k * g k (r ^ 2)) (Set.Ioi 0)) {x : Fin n → ℂ}
    (hx : ∀ j, x j ≠ 0) (h : ∀ k, 1 ≤ k → k ≤ n - 1 → sys g k x = 0) : IsRegularPolygon x := by
  refine smallN_regular_of_norm_eq hn hpos hx ?_ h
  -- number the points by their moduli
  obtain ⟨σ, hσ⟩ := smallN_exists_sorted fun j => ‖x j‖
  have hr : ∀ j, 0 < ‖x (σ j)‖ := fun j => norm_pos_iff.2 (hx _)
  have hlt : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ i j, ‖x (σ i)‖ < ‖x (σ j)‖ →
      ‖x (σ i)‖ ^ k * g k (‖x (σ i)‖ ^ 2) < ‖x (σ j)‖ ^ k * g k (‖x (σ j)‖ ^ 2) := fun k hk1 hk2 i j hij =>
    hmono k hk1 hk2 (hr i) (hr j) hij
  have key : ∃ k, 1 ≤ k ∧ k ≤ n - 1 ∧ ∀ i j,
      ‖x (σ i)‖ ^ k * g k (‖x (σ i)‖ ^ 2) = ‖x (σ j)‖ ^ k * g k (‖x (σ j)‖ ^ 2) := by
    refine smallN_weights hn hn4 (z := fun j => dir (x (σ j)))
      (W := fun k j => ‖x (σ j)‖ ^ k * g k (‖x (σ j)‖ ^ 2)) (fun j => ?_) (fun k hk1 hk2 j => ?_)
      (fun k hk1 hk2 i j hij => ?_) (fun k hk1 hk2 => ?_)
    · have h1 := dir_mul_conj (hx (σ j))
      rw [Complex.mul_conj] at h1
      exact_mod_cast h1
    · exact mul_pos (pow_pos (hr j) k) (hpos k hk1 hk2 _ (pow_pos (hr j) 2))
    · rcases (hσ hij).eq_or_lt with h1 | h1
      · have h2 : ‖x (σ i)‖ = ‖x (σ j)‖ := h1
        show ‖x (σ i)‖ ^ k * g k (‖x (σ i)‖ ^ 2) ≤ ‖x (σ j)‖ ^ k * g k (‖x (σ j)‖ ^ 2)
        rw [h2]
      · exact (hlt k hk1 hk2 i j h1).le
    · rw [← h k hk1 hk2, sys, ← Equiv.sum_comp σ fun j => x j ^ k * ((g k (Complex.normSq (x j)) : ℝ) : ℂ)]
      refine Finset.sum_congr rfl fun j _ => ?_
      have h1 := norm_mul_dir (x (σ j))
      conv_rhs => rw [← h1, mul_pow, h1, Complex.normSq_eq_norm_sq]
      push_cast
      ring
  obtain ⟨k, hk1, hk2, hk⟩ := key
  -- equal weights belong to equal moduli
  have h1 : ∀ i j, ‖x (σ i)‖ = ‖x (σ j)‖ := fun i j => by
    rcases lt_trichotomy ‖x (σ i)‖ ‖x (σ j)‖ with h1 | h1 | h1
    · exact absurd (hk i j) (hlt k hk1 hk2 i j h1).ne
    · exact h1
    · exact absurd (hk j i) (hlt k hk1 hk2 j i h1).ne
  intro i j
  have h2 := h1 (σ.symm i) (σ.symm j)
  rwa [σ.apply_symm_apply, σ.apply_symm_apply] at h2

/-! ### Part F. The theorem -/

/-- All vertices of a regular polygon have the same squared modulus `R > 0`. -/
theorem smallN_radius {n : ℕ} (hn : 1 ≤ n) {x : Fin n → ℂ} (hx : IsRegularPolygon x) :
    ∃ R : ℝ, 0 < R ∧ ∀ j, Complex.normSq (x j) = R := by
  obtain ⟨-, a, ha, hxa⟩ := hx
  refine ⟨Complex.normSq (x ⟨0, hn⟩), Complex.normSq_pos.2 fun h => ha ?_, fun j => ?_⟩
  · rw [← hxa ⟨0, hn⟩, h, zero_pow (by omega)]
  · have h1 : Complex.normSq (x j) ^ n = Complex.normSq (x ⟨0, hn⟩) ^ n := by
      rw [← map_pow, ← map_pow, hxa, hxa]
    exact (pow_left_inj₀ (Complex.normSq_nonneg _) (Complex.normSq_nonneg _) (by omega)).1 h1

/-- The difficult direction of Theorem 1.6(i), by induction on `n` from `n = 1` (where there is no equation).  If a coordinate
of a zero `x ≠ 0` is `0`, then the other `n - 1` coordinates form a regular `(n-1)`-gon by induction, and the equation with
`k = n - 1` fails. -/
theorem smallN_regular {n : ℕ} (hn : 1 ≤ n) : n ≤ 4 → ∀ {g : ℕ → ℝ → ℝ},
    (∀ k, 1 ≤ k → k ≤ n - 1 → ∀ y, 0 < y → 0 < g k y) →
    (∀ k, 1 ≤ k → k ≤ n - 1 → StrictMonoOn (fun r => r ^ k * g k (r ^ 2)) (Set.Ioi 0)) →
    ∀ {x : Fin n → ℂ}, x ≠ 0 → (∀ k, 1 ≤ k → k ≤ n - 1 → sys g k x = 0) → IsRegularPolygon x := by
  induction n, hn using Nat.le_induction with
  | base =>
    intro _ g _ _ x hx _
    refine ⟨Function.injective_of_subsingleton x, x 0, fun h => hx ?_, fun j => ?_⟩
    · ext j; rw [Subsingleton.elim j 0, h]; rfl
    · rw [Subsingleton.elim j 0, pow_one]
  | succ n hn ih =>
    intro hn4 g hpos hmono x hx h
    by_cases h0 : ∃ i, x i = 0
    · exfalso
      obtain ⟨i, hi⟩ := h0
      -- remove the zero coordinate
      have h1 : ∀ k, 1 ≤ k → k ≤ n → sys g k (fun j => x (i.succAbove j)) = 0 := by
        intro k hk1 hk2
        rw [← h k hk1 (by omega), sys, sys, Fin.sum_univ_succAbove _ i, hi, zero_pow (by omega), zero_mul, zero_add]
      have h2 : IsRegularPolygon fun j => x (i.succAbove j) := by
        refine ih (by omega) (fun k hk1 hk2 => hpos k hk1 (by omega)) (fun k hk1 hk2 => hmono k hk1 (by omega)) ?_
          fun k hk1 hk2 => h1 k hk1 (by omega)
        intro h3
        refine hx (funext fun j => ?_)
        rcases Fin.eq_self_or_eq_succAbove i j with rfl | ⟨l, rfl⟩
        · exact hi
        · exact congrFun h3 l
      -- the remaining coordinates have equal `n`-th powers, and the `n`-th equation fails
      obtain ⟨R, hR, hxR⟩ := smallN_radius hn h2
      obtain ⟨-, a, ha, hxa⟩ := h2
      have h3 := h1 n hn le_rfl
      simp only [sys, hxR, hxa, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at h3
      have h4 := hpos n hn (by omega) R hR
      have h5 : (n : ℂ) ≠ 0 := Nat.cast_ne_zero.2 (by omega)
      exact mul_ne_zero h5 (mul_ne_zero ha (Complex.ofReal_ne_zero.2 h4.ne')) h3
    · push Not at h0
      exact smallN_regular_of_ne_zero (by omega) hn4 hpos hmono h0 h

/-- Regular `n`-gons are zeros of all these systems (every `n`, no monotonicity needed). -/
theorem smallN_sys_eq_zero {n : ℕ} {x : Fin n → ℂ} (hx : IsRegularPolygon x) (g : ℕ → ℝ → ℝ) {k : ℕ} (hk1 : 1 ≤ k)
    (hk2 : k ≤ n - 1) : sys g k x = 0 := by
  obtain ⟨R, -, hR⟩ := smallN_radius (by omega) hx
  simp only [sys, hR]
  rw [← Finset.sum_mul, hx.psum_eq_zero (by omega) (by omega), zero_mul]

/-- Theorem 1.6(i) under the weaker hypothesis that the functions `r ↦ r^k g_k(r^2)` are positive and strictly increasing on
`(0, ∞)`; see the remark after the proof in the paper. -/
theorem smallN_regular_of_strictMono {n : ℕ} (hn : 2 ≤ n) (hn4 : n ≤ 4) {g : ℕ → ℝ → ℝ}
    (hpos : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ y, 0 < y → 0 < g k y)
    (hmono : ∀ k, 1 ≤ k → k ≤ n - 1 → StrictMonoOn (fun r => r ^ k * g k (r ^ 2)) (Set.Ioi 0)) {x : Fin n → ℂ}
    (hx : x ≠ 0) : (∀ k, 1 ≤ k → k ≤ n - 1 → sys g k x = 0) ↔ IsRegularPolygon x :=
  ⟨smallN_regular (by omega) hn4 hpos hmono hx, fun h _ hk1 hk2 => smallN_sys_eq_zero h g hk1 hk2⟩

/-- **Theorem 1.6(i).**  Let `2 ≤ n ≤ 4` and let `g_1, …, g_{n-1}` be positive and nondecreasing on `(0, ∞)`.  Then the zeros
`x ≠ 0` of the system `∑_j x_j^k g_k(|x_j|^2) = 0`, `1 ≤ k ≤ n - 1`, are exactly the regular `n`-gons. -/
theorem regular_of_monotone {n : ℕ} (hn : 2 ≤ n) (hn4 : n ≤ 4) {g : ℕ → ℝ → ℝ}
    (hpos : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ y, 0 < y → 0 < g k y)
    (hmono : ∀ k, 1 ≤ k → k ≤ n - 1 → MonotoneOn (g k) (Set.Ioi 0)) {x : Fin n → ℂ} (hx : x ≠ 0) :
    (∀ k, 1 ≤ k → k ≤ n - 1 → sys g k x = 0) ↔ IsRegularPolygon x := by
  exact smallN_regular_of_strictMono hn hn4 hpos
    (fun k hk1 hk2 => smallN_strictMonoOn hk1 (hpos k hk1 hk2) (hmono k hk1 hk2)) hx

/-- **The remark after Theorem 1.6.**  For `2 ≤ n ≤ 4` the theorem contains the first statement of Theorem 1.1 and its
extension to all shifts `H ≥ -1`: the functions `G_k` of the system `E_k(x; H) = 0` are polynomials with nonnegative
coefficients. -/
theorem smallN_constOnCircle_iff {n : ℕ} (hn : 2 ≤ n) (hn4 : n ≤ 4) {H : ℝ} (hH : -1 ≤ H) {x : Fin n → ℂ}
    (hx : x ≠ 0) : ConstOnCircle n H x ↔ IsRegularPolygon x := by
  refine (constOnCircle_iff_E n H x).trans
    (regular_of_monotone hn hn4 (fun k _ hk y hy => Gk_pos hH hk hy) (fun k _ hk r hr s _ hrs => ?_) hx)
  obtain ⟨P, hP, -, -, he⟩ := exists_polynomial_Gk hH hk
  show Gk n H k r ≤ Gk n H k s
  rw [← he, ← he, Polynomial.eval_eq_sum_range, Polynomial.eval_eq_sum_range]
  exact Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (le_of_lt hr) hrs i) (hP i)

end NR
