module

public import NRConjecture.Radial
public import NRConjecture.Cone
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv

@[expose] public section

/-!
# Quotients of the radial polynomials: their logarithms lie in the cone

The point is a three-term recursion in the exponent `m`, in which `k^2` appears as a spectral parameter:
`((m+1)^2 - k^2) G_{m+1,k} = (m+1) ((2m+1) C G_{m,k} - m (C^2-4) G_{m-1,k})`.
-/

open Finset

namespace NR

/-- M4. -/
theorem hasDerivAt_G (m : ℕ) : ∀ (k : ℕ) (C : ℝ),
    HasDerivAt (fun s => G m k s) ((m : ℝ) * G (m - 1) k C) C := by
  induction m with
  | zero =>
    intro k C
    rw [Nat.cast_zero, zero_mul]
    cases k with
    | zero => exact hasDerivAt_const C (1 : ℝ)
    | succ k => exact hasDerivAt_const C (0 : ℝ)
  | succ m ih =>
    intro k C
    cases k with
    | zero =>
      have h := ((hasDerivAt_id C).mul (ih 0 C)).add ((ih 1 C).const_mul 2)
      refine h.congr_deriv ?_
      cases m with
      | zero => simp
      | succ p =>
        simp only [Nat.add_sub_cancel, id]
        rw [G_succ_zero p]
        push_cast
        ring
    | succ k =>
      have h := (((hasDerivAt_id C).mul (ih (k + 1) C)).add (ih k C)).add (ih (k + 2) C)
      refine h.congr_deriv ?_
      cases m with
      | zero => simp
      | succ p =>
        simp only [Nat.add_sub_cancel, id]
        rw [G_succ_succ p k]
        push_cast
        ring

/-- M5. -/
theorem G_k_mul (C : ℝ) (m : ℕ) : ∀ k : ℕ,
    ((k : ℝ) + 1) * G (m + 1) (k + 1) C = ((m : ℝ) + 1) * (G m k C - G m (k + 2) C) := by
  induction m with
  | zero =>
    intro k
    cases k with
    | zero => rw [G_succ_succ, G_zero_succ, G_zero_zero, G_zero_succ]; push_cast; ring
    | succ k => rw [G_succ_succ, G_zero_succ, G_zero_succ, G_zero_succ]; ring
  | succ m ih =>
    intro k
    cases k with
    | zero =>
      have h0 := ih 0
      have h1 := ih 1
      have d0 := G_succ_zero m C
      have d1 := G_succ_succ m 0 C
      have d2 := G_succ_succ m 1 C
      have e1 := G_succ_succ (m + 1) 0 C
      push_cast at h0 h1 ⊢
      simp only [Nat.reduceAdd, zero_add] at h0 h1 d0 d1 d2 e1 ⊢
      linear_combination e1 + C * h0 + h1 - ((m : ℝ) + 1) * d0 + ((m : ℝ) + 1) * d2
    | succ k =>
      have h0 := ih k
      have h1 := ih (k + 1)
      have h2 := ih (k + 2)
      have d1 := G_succ_succ m k C
      have d3 := G_succ_succ m (k + 2) C
      have e1 := G_succ_succ (m + 1) (k + 1) C
      push_cast at h0 h1 h2 ⊢
      linear_combination ((k : ℝ) + 2) * e1 + C * h1 + h0 + h2 - ((m : ℝ) + 1) * d1 +
        ((m : ℝ) + 1) * d3

/-- M6. -/
theorem G_plus (C : ℝ) (m : ℕ) : ∀ k : ℕ,
    ((m : ℝ) + 1 - k) * G (m + 1) k C = ((m : ℝ) + 1) * (C * G m k C + 2 * G m (k + 1) C) := by
  intro k
  cases k with
  | zero => rw [G_succ_zero]; push_cast; ring
  | succ k =>
    have h := G_k_mul C m k
    have d := G_succ_succ m k C
    push_cast
    linear_combination ((m : ℝ) + 1) * d - h

/-- M6. -/
theorem G_minus (C : ℝ) (m k : ℕ) :
    ((m : ℝ) + 2 + k) * G (m + 1) (k + 1) C =
      ((m : ℝ) + 1) * (C * G m (k + 1) C + 2 * G m k C) := by
  have h := G_k_mul C m k
  have d := G_succ_succ m k C
  linear_combination ((m : ℝ) + 1) * d + h

/-- M7.  Three-term recursion in the exponent, with the node `k^2` as spectral parameter. -/
theorem G_three_term (C : ℝ) (m k : ℕ) :
    (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) * G (m + 1) k C =
      ((m : ℝ) + 1) * ((2 * (m : ℝ) + 1) * C * G m k C -
        (m : ℝ) * (C ^ 2 - 4) * G (m - 1) k C) := by
  cases m with
  | zero =>
    cases k with
    | zero => rw [G_succ_zero, G_zero_zero, G_zero_succ]; push_cast; ring
    | succ k =>
      cases k with
      | zero => rw [G_zero_succ]; push_cast; ring
      | succ k => rw [G_succ_succ, G_zero_succ, G_zero_succ, G_zero_succ]; push_cast; ring
  | succ m =>
    rw [Nat.add_sub_cancel]
    cases k with
    | zero =>
      have h1 := G_minus C m 0
      have d0 := G_succ_zero (m + 1) C
      have d1 := G_succ_zero m C
      push_cast at h1 ⊢
      linear_combination ((m : ℝ) + 2) ^ 2 * d0 + 2 * ((m : ℝ) + 2) * h1 -
        ((m : ℝ) + 2) * ((m : ℝ) + 1) * C * d1
    | succ k =>
      have h1 := G_minus C (m + 1) k
      have h2 := G_plus C m k
      have h3 := G_minus C m k
      push_cast at h1 ⊢
      linear_combination ((m : ℝ) + 1 - k) * h1 + 2 * ((m : ℝ) + 2) * h2 -
        ((m : ℝ) + 2) * C * h3

/-- M8.  The logarithmic derivatives `m G (m-1) k / G m k` lie in the cone. -/
theorem cone_logDeriv {C : ℝ} (hC : 2 ≤ C) (m : ℕ) :
    Cone m (fun k => (m : ℝ) * G (m - 1) k C / G m k C) := by
  have hC0 : 0 < C := by linarith
  induction m with
  | zero => exact (Cone.const 0 le_rfl).congr fun k _ => by rw [Nat.cast_zero, zero_mul, zero_div]
  | succ m ih =>
    have hb : 0 ≤ C ^ 2 - 4 := by nlinarith
    have hm : (0 : ℝ) < (m : ℝ) + 1 := by positivity
    -- the denominators
    have key : ∀ k : ℕ, k ≤ m → ((2 * (m : ℝ) + 1) * C -
        (C ^ 2 - 4) * ((m : ℝ) * G (m - 1) k C / G m k C)) * (((m : ℝ) + 1) * G m k C) =
        (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) * G (m + 1) k C := by
      intro k hk
      have hG : G m k C ≠ 0 := (G_pos hC0 m k hk).ne'
      rw [G_three_term C m k]
      field_simp
    have hN : ∀ k : ℕ, k ≤ m → 0 < ((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2 := by
      intro k hk
      have h1 : (k : ℝ) ≤ m := by exact_mod_cast hk
      have h2 : (0 : ℝ) ≤ k := Nat.cast_nonneg k
      nlinarith
    have hpos : ∀ k : ℕ, k ≤ m → 0 < (2 * (m : ℝ) + 1) * C -
        (C ^ 2 - 4) * ((m : ℝ) * G (m - 1) k C / G m k C) := by
      intro k hk
      have h1 : 0 < ((m : ℝ) + 1) * G m k C := mul_pos hm (G_pos hC0 m k hk)
      have h2 : 0 < (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) * G (m + 1) k C :=
        mul_pos (hN k hk) (G_pos hC0 (m + 1) k (by omega))
      rw [← key k hk] at h2
      exact (mul_pos_iff_of_pos_right h1).1 h2
    refine ((ih.inv_sub hb hpos).raise).congr fun k hkm => ?_
    rw [Nat.add_sub_cancel]
    rcases Nat.lt_or_ge m k with h | h
    · obtain rfl : k = m + 1 := by omega
      rw [G_eq_zero C m (m + 1) (by omega)]
      push_cast
      ring
    · have h1 := (G_pos hC0 (m + 1) k (by omega)).ne'
      have h2 := mul_inv_cancel₀ (hpos k h).ne'
      rw [div_eq_iff h1]
      push_cast
      linear_combination ((2 * (m : ℝ) + 1) * C -
        (C ^ 2 - 4) * ((m : ℝ) * G (m - 1) k C / G m k C))⁻¹ * key k h -
        ((m : ℝ) + 1) * G m k C * h2

/-- M9.  **Step (3).** -/
theorem cone_log_sub (m : ℕ) {C D : ℝ} (hD : 2 ≤ D) (hDC : D ≤ C) :
    Cone m (fun k => Real.log (G m k C) - Real.log (G m k D)) := by
  refine cone_of_deriv hDC m (fun t k => Real.log (G m k t))
    (fun t k => (m : ℝ) * G (m - 1) k t / G m k t) ?_ ?_
  · intro t ht k hk
    have ht0 : 0 < t := by have := ht.1; linarith
    exact (hasDerivAt_G m k t).log (G_pos ht0 m k hk).ne'
  · intro t ht
    exact cone_logDeriv (hD.trans ht.1) m

end NR
