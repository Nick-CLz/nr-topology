module

public import NRConjecture.Kernel
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Series
public import Mathlib.Analysis.Calculus.Deriv.MeanValue
public import Mathlib.Algebra.BigOperators.Field

@[expose] public section

/-!
# The cone of sequences with alternating divided differences

`Cone m φ` means that the divided differences of `φ` at the nodes `m^2, (m-1)^2, …, 0` alternate in sign.
The cone is closed under sums, products, `x ↦ 1/(a - b x)` and integration; for its elements the Fejér type
cosine sums are nonnegative.
-/

open Finset

namespace NR

/-! ### Part C. The cone of sequences with alternating divided differences at the nodes `k^2` -/

/-- `Cone m φ`: the divided differences of `φ` at the nodes `m^2, (m-1)^2, …, (m-j)^2` have the
sign `(-1)^j`, `0 ≤ j ≤ m`; in recursive form, without division. -/
def Cone : ℕ → (ℕ → ℝ) → Prop
  | 0, φ => 0 ≤ φ 0
  | m + 1, φ => ∃ (c : ℝ) (ψ : ℕ → ℝ), 0 ≤ c ∧ Cone m ψ ∧
      ∀ k : ℕ, k ≤ m + 1 → φ k = c + (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) * ψ k

/-- C1. -/
theorem Cone.congr {m : ℕ} {φ χ : ℕ → ℝ} (h : Cone m φ) (e : ∀ k : ℕ, k ≤ m → χ k = φ k) :
    Cone m χ := by
  cases m with
  | zero =>
    have h' : 0 ≤ φ 0 := h
    show 0 ≤ χ 0
    rw [e 0 le_rfl]
    exact h'
  | succ m =>
    obtain ⟨c, ψ, hc, hψ, hk⟩ := h
    exact ⟨c, ψ, hc, hψ, fun k hkm => (e k hkm).trans (hk k hkm)⟩

/-- C2. -/
theorem Cone.const (m : ℕ) : ∀ {c : ℝ}, 0 ≤ c → Cone m (fun _ => c) := by
  induction m with
  | zero => exact fun hc => hc
  | succ m ih => exact fun {c} hc => ⟨c, fun _ => 0, hc, ih le_rfl, fun k _ => by ring⟩

/-- C3. -/
theorem Cone.add {m : ℕ} : ∀ {φ χ : ℕ → ℝ}, Cone m φ → Cone m χ →
    Cone m (fun k => φ k + χ k) := by
  induction m with
  | zero =>
    intro φ χ h1 h2
    exact add_nonneg (show 0 ≤ φ 0 from h1) (show 0 ≤ χ 0 from h2)
  | succ m ih =>
    intro φ χ h1 h2
    obtain ⟨c, ψ, hc, hψ, hk⟩ := h1
    obtain ⟨d, η, hd, hη, hl⟩ := h2
    refine ⟨c + d, fun k => ψ k + η k, add_nonneg hc hd, ih hψ hη, fun k hkm => ?_⟩
    show φ k + χ k = c + d + (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) * (ψ k + η k)
    rw [hk k hkm, hl k hkm]
    ring

/-- C4. -/
theorem Cone.smul {m : ℕ} {a : ℝ} (ha : 0 ≤ a) : ∀ {φ : ℕ → ℝ}, Cone m φ →
    Cone m (fun k => a * φ k) := by
  induction m with
  | zero =>
    intro φ h
    exact mul_nonneg ha (show 0 ≤ φ 0 from h)
  | succ m ih =>
    intro φ h
    obtain ⟨c, ψ, hc, hψ, hk⟩ := h
    refine ⟨a * c, fun k => a * ψ k, mul_nonneg ha hc, ih hψ, fun k hkm => ?_⟩
    show a * φ k = a * c + (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) * (a * ψ k)
    rw [hk k hkm]
    ring

/-- C5.  Multiplication by the next node factor raises the level. -/
theorem Cone.raise {m : ℕ} {φ : ℕ → ℝ} (h : Cone m φ) :
    Cone (m + 1) (fun k => (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) * φ k) :=
  ⟨0, φ, le_rfl, h, fun _ _ => (zero_add _).symm⟩

/-- C6.  Omitting the top node. -/
theorem Cone.restrict {m : ℕ} : ∀ {φ : ℕ → ℝ}, Cone (m + 1) φ → Cone m φ := by
  induction m with
  | zero =>
    intro φ h
    obtain ⟨c, ψ, hc, hψ, hk⟩ := h
    have h0 : φ 0 = c + ψ 0 := by
      rw [hk 0 (Nat.zero_le _)]
      push_cast
      ring
    show 0 ≤ φ 0
    rw [h0]
    exact add_nonneg hc hψ
  | succ m ih =>
    intro φ h
    obtain ⟨c, ψ, hc, hψ, hk⟩ := h
    have h1 := (ih hψ).raise
    have h2 := hψ.smul (show (0 : ℝ) ≤ 2 * (m : ℝ) + 3 by positivity)
    refine (((Cone.const (m + 1) hc).add h2).add h1).congr fun k hkm => ?_
    show φ k = c + (2 * (m : ℝ) + 3) * ψ k + (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) * ψ k
    rw [hk k (by omega)]
    push_cast
    ring

/-- C7.  Products. -/
theorem Cone.mul {m : ℕ} : ∀ {φ χ : ℕ → ℝ}, Cone m φ → Cone m χ →
    Cone m (fun k => φ k * χ k) := by
  induction m with
  | zero =>
    intro φ χ h1 h2
    exact mul_nonneg (show 0 ≤ φ 0 from h1) (show 0 ≤ χ 0 from h2)
  | succ m ih =>
    intro φ χ h1 h2
    have h2' := h2.restrict
    obtain ⟨c, ψ, hc, hψ, hk⟩ := h1
    obtain ⟨d, η, hd, hη, hl⟩ := h2
    refine ⟨c * d, fun k => c * η k + ψ k * χ k, mul_nonneg hc hd,
      (hη.smul hc).add (ih hψ h2'), fun k hkm => ?_⟩
    show φ k * χ k = c * d + (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) * (c * η k + ψ k * χ k)
    rw [hk k hkm]
    linear_combination c * hl k hkm

/-- C8.  Powers. -/
theorem Cone.pow {m : ℕ} {φ : ℕ → ℝ} (h : Cone m φ) (p : ℕ) : Cone m (fun k => φ k ^ p) := by
  induction p with
  | zero => exact (Cone.const m zero_le_one).congr fun k _ => pow_zero _
  | succ p ih => exact (ih.mul h).congr fun k _ => pow_succ _ _

/-- C9. -/
theorem nodeProd_succ_succ (m j k : ℕ) :
    nodeProd (m + 1) (j + 1) k = (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) * nodeProd m j k := by
  unfold nodeProd
  rw [Finset.prod_range_succ', mul_comm]
  congr 1
  · push_cast; ring
  · refine Finset.prod_congr rfl fun i _ => ?_
    push_cast; ring

/-- C10.  A linear functional which is nonnegative on the Newton basis is nonnegative on the
cone. -/
theorem Cone.sum_nonneg {m : ℕ} : ∀ {φ : ℕ → ℝ}, Cone m φ → ∀ κ : ℕ → ℝ,
    (∀ j : ℕ, j ≤ m → 0 ≤ ∑ k ∈ range (m + 1), κ k * nodeProd m j k) →
    0 ≤ ∑ k ∈ range (m + 1), κ k * φ k := by
  induction m with
  | zero =>
    intro φ h κ hκ
    have h0 := hκ 0 le_rfl
    simp only [nodeProd, zero_add, Finset.sum_range_one, Finset.prod_range_zero, mul_one] at h0 ⊢
    exact mul_nonneg h0 h
  | succ m ih =>
    intro φ h κ hκ
    obtain ⟨c, ψ, hc, hψ, hk⟩ := h
    have hN : ((m : ℝ) + 1) ^ 2 - ((m + 1 : ℕ) : ℝ) ^ 2 = 0 := by push_cast; ring
    have key := ih hψ (fun k => κ k * (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2)) (by
      intro j hj
      have h1 := hκ (j + 1) (by omega)
      rw [Finset.sum_range_succ, nodeProd_succ_succ m j (m + 1), hN, zero_mul, mul_zero,
        add_zero] at h1
      refine h1.trans_eq (Finset.sum_congr rfl fun k _ => ?_)
      rw [nodeProd_succ_succ, mul_assoc])
    have h0 : 0 ≤ ∑ k ∈ range (m + 1 + 1), κ k := by
      refine (hκ 0 (Nat.zero_le _)).trans_eq (Finset.sum_congr rfl fun k _ => ?_)
      rw [nodeProd, Finset.prod_range_zero, mul_one]
    have e : ∑ k ∈ range (m + 1 + 1), κ k * φ k = c * ∑ k ∈ range (m + 1 + 1), κ k +
        ∑ k ∈ range (m + 1), κ k * (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) * ψ k := by
      have e1 : ∀ k ∈ range (m + 1 + 1), κ k * φ k =
          c * κ k + κ k * (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) * ψ k := by
        intro k hkm
        rw [hk k (by have := Finset.mem_range.1 hkm; omega)]
        ring
      rw [Finset.sum_congr rfl e1, Finset.sum_add_distrib, ← Finset.mul_sum]
      congr 1
      rw [Finset.sum_range_succ, hN, mul_zero, zero_mul, add_zero]
    rw [e]
    exact add_nonneg (mul_nonneg hc h0) key

/-- C11.  The same for `cosh` of an element of the cone. -/
theorem Cone.cosh_sum_nonneg {m : ℕ} {L : ℕ → ℝ} (h : Cone m L) (κ : ℕ → ℝ)
    (hκ : ∀ j : ℕ, j ≤ m → 0 ≤ ∑ k ∈ range (m + 1), κ k * nodeProd m j k) :
    0 ≤ ∑ k ∈ range (m + 1), κ k * Real.cosh (L k) := by
  have hs : HasSum (fun i : ℕ => ∑ k ∈ range (m + 1),
      κ k * (L k ^ (2 * i) / ((2 * i).factorial : ℝ)))
      (∑ k ∈ range (m + 1), κ k * Real.cosh (L k)) :=
    hasSum_sum fun k _ => (Real.hasSum_cosh (L k)).mul_left (κ k)
  refine hasSum_le (fun i => ?_) hasSum_zero hs
  have h1 := (h.pow (2 * i)).sum_nonneg κ hκ
  have h2 : ∑ k ∈ range (m + 1), κ k * (L k ^ (2 * i) / ((2 * i).factorial : ℝ)) =
      (∑ k ∈ range (m + 1), κ k * L k ^ (2 * i)) / ((2 * i).factorial : ℝ) := by
    rw [Finset.sum_div]
    exact Finset.sum_congr rfl fun k _ => (mul_div_assoc _ _ _).symm
  rw [h2]
  exact div_nonneg h1 (Nat.cast_nonneg _)

/-! ### Closure under reciprocals and integration -/

/-- M1.  Closure under `x ↦ 1 / (a - b x)`. -/
theorem Cone.inv_sub {m : ℕ} {a b : ℝ} (hb : 0 ≤ b) : ∀ {φ : ℕ → ℝ}, Cone m φ →
    (∀ k : ℕ, k ≤ m → 0 < a - b * φ k) → Cone m (fun k => (a - b * φ k)⁻¹) := by
  induction m with
  | zero =>
    intro φ _ hpos
    exact (inv_pos.2 (hpos 0 le_rfl)).le
  | succ m ih =>
    intro φ h hpos
    have h' := ih h.restrict fun k hk => hpos k (by omega)
    obtain ⟨c, ψ, hc, hψ, hk⟩ := h
    have htop : φ (m + 1) = c := by
      rw [hk (m + 1) le_rfl]
      push_cast
      ring
    have hd : 0 < a - b * c := by
      rw [← htop]
      exact hpos (m + 1) le_rfl
    refine ⟨(a - b * c)⁻¹, fun k => b * (a - b * c)⁻¹ * (ψ k * (a - b * φ k)⁻¹),
      (inv_pos.2 hd).le, (hψ.mul h').smul (mul_nonneg hb (inv_pos.2 hd).le), fun k hkm => ?_⟩
    have h1 := (hpos k hkm).ne'
    have h2 := hd.ne'
    show (a - b * φ k)⁻¹ = (a - b * c)⁻¹ + (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) *
      (b * (a - b * c)⁻¹ * (ψ k * (a - b * φ k)⁻¹))
    have h3 : (a - b * φ k) * (a - b * φ k)⁻¹ = 1 := mul_inv_cancel₀ h1
    have h4 : (a - b * c) * (a - b * c)⁻¹ = 1 := mul_inv_cancel₀ h2
    linear_combination (a - b * c)⁻¹ * h3 - (a - b * φ k)⁻¹ * h4 +
      b * (a - b * c)⁻¹ * (a - b * φ k)⁻¹ * hk k hkm

/-- M2.  The cone in terms of the quotients. -/
theorem cone_succ_iff {m : ℕ} {φ : ℕ → ℝ} : Cone (m + 1) φ ↔ 0 ≤ φ (m + 1) ∧
    Cone m (fun k => (φ k - φ (m + 1)) / (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2)) := by
  have hN : ∀ k : ℕ, k ≤ m → ((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2 ≠ 0 := by
    intro k hk
    have h1 : (k : ℝ) ≤ m := by exact_mod_cast hk
    have h2 : (0 : ℝ) ≤ k := Nat.cast_nonneg k
    nlinarith
  constructor
  · rintro ⟨c, ψ, hc, hψ, hk⟩
    have htop : φ (m + 1) = c := by
      rw [hk (m + 1) le_rfl]
      push_cast
      ring
    refine ⟨htop.symm ▸ hc, hψ.congr fun k hkm => ?_⟩
    rw [htop, hk k (by omega), add_sub_cancel_left, mul_div_cancel_left₀ _ (hN k hkm)]
  · rintro ⟨hc, hψ⟩
    refine ⟨φ (m + 1), _, hc, hψ, fun k hkm => ?_⟩
    rcases Nat.lt_or_ge m k with h | h
    · obtain rfl : k = m + 1 := by omega
      push_cast
      ring
    · rw [mul_div_cancel₀ _ (hN k h)]
      ring

/-- M3.  Integration: if the derivatives lie in the cone, so do the increments. -/
theorem cone_of_deriv {a b : ℝ} (hab : a ≤ b) (m : ℕ) : ∀ F F' : ℝ → ℕ → ℝ,
    (∀ t ∈ Set.Icc a b, ∀ k : ℕ, k ≤ m → HasDerivAt (fun s => F s k) (F' t k) t) →
    (∀ t ∈ Set.Icc a b, Cone m (F' t)) → Cone m (fun k => F b k - F a k) := by
  have scalar : ∀ f f' : ℝ → ℝ, (∀ t ∈ Set.Icc a b, HasDerivAt f (f' t) t) →
      (∀ t ∈ Set.Icc a b, 0 ≤ f' t) → 0 ≤ f b - f a := by
    intro f f' hf hf'
    rcases hab.eq_or_lt with h | h
    · rw [h, sub_self]
    · obtain ⟨t, ht, hs⟩ := exists_hasDerivAt_eq_slope f f' h
        (fun t ht => (hf t ht).continuousAt.continuousWithinAt)
        (fun t ht => hf t (Set.Ioo_subset_Icc_self ht))
      have h1 := hf' t (Set.Ioo_subset_Icc_self ht)
      have h2 : 0 < b - a := sub_pos.2 h
      rw [eq_div_iff h2.ne'] at hs
      rw [← hs]
      exact mul_nonneg h1 h2.le
  induction m with
  | zero =>
    intro F F' hF hF'
    exact scalar (fun s => F s 0) (fun t => F' t 0) (fun t ht => hF t ht 0 le_rfl)
      (fun t ht => hF' t ht)
  | succ m ih =>
    intro F F' hF hF'
    rw [cone_succ_iff]
    refine ⟨scalar (fun s => F s (m + 1)) (fun t => F' t (m + 1))
      (fun t ht => hF t ht (m + 1) le_rfl) (fun t ht => (cone_succ_iff.1 (hF' t ht)).1), ?_⟩
    refine (ih (fun t k => (F t k - F t (m + 1)) / (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2))
      (fun t k => (F' t k - F' t (m + 1)) / (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2))
      (fun t ht k hk => ((hF t ht k (by omega)).sub (hF t ht (m + 1) le_rfl)).div_const _)
      (fun t ht => (cone_succ_iff.1 (hF' t ht)).2)).congr fun k _ => ?_
    ring

/-! ### Part N (bridges).  Other descriptions of the cone -/

/-- N1.  Nonnegative Newton coefficients (top node first) give an element of the cone. -/
theorem cone_of_newton {m : ℕ} : ∀ {φ A : ℕ → ℝ}, (∀ j : ℕ, j ≤ m → 0 ≤ A j) →
    (∀ k : ℕ, k ≤ m → φ k = ∑ j ∈ range (m + 1), A j * nodeProd m j k) → Cone m φ := by
  induction m with
  | zero =>
    intro φ A hA h
    have h0 := h 0 le_rfl
    simp only [nodeProd, zero_add, Finset.sum_range_one, Finset.prod_range_zero, mul_one] at h0
    show 0 ≤ φ 0
    rw [h0]
    exact hA 0 le_rfl
  | succ m ih =>
    intro φ A hA h
    refine ⟨A 0, fun k => ∑ j ∈ range (m + 1), A (j + 1) * nodeProd m j k, hA 0 (Nat.zero_le _),
      ih (A := fun j => A (j + 1)) (fun j hj => hA (j + 1) (by omega)) (fun k _ => rfl),
      fun k hk => ?_⟩
    rw [h k hk, Finset.sum_range_succ', add_comm, Finset.mul_sum]
    congr 1
    · rw [nodeProd, Finset.prod_range_zero, mul_one]
    · exact Finset.sum_congr rfl fun j _ => by rw [nodeProd_succ_succ]; ring

/-- N2.  Conversely, every element of the cone has nonnegative Newton coefficients. -/
theorem Cone.exists_newton {m : ℕ} : ∀ {φ : ℕ → ℝ}, Cone m φ → ∃ A : ℕ → ℝ,
    (∀ j : ℕ, 0 ≤ A j) ∧ ∀ k : ℕ, k ≤ m → φ k = ∑ j ∈ range (m + 1), A j * nodeProd m j k := by
  induction m with
  | zero =>
    intro φ h
    refine ⟨fun _ => φ 0, fun _ => h, fun k hk => ?_⟩
    obtain rfl : k = 0 := by omega
    simp only [nodeProd, zero_add, Finset.sum_range_one, Finset.prod_range_zero, mul_one]
  | succ m ih =>
    intro φ h
    obtain ⟨c, ψ, hc, hψ, hk⟩ := h
    obtain ⟨A, hA, hA'⟩ := ih hψ
    refine ⟨fun j => if j = 0 then c else A (j - 1), fun j => ?_, fun k hkm => ?_⟩
    · show 0 ≤ if j = 0 then c else A (j - 1)
      split_ifs
      · exact hc
      · exact hA _
    · have e : ∀ j ∈ range (m + 1), (if j + 1 = 0 then c else A (j + 1 - 1)) *
          nodeProd (m + 1) (j + 1) k =
          (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) * (A j * nodeProd m j k) := by
        intro j _
        rw [ite_eq_right (Nat.succ_ne_zero j), Nat.add_sub_cancel, nodeProd_succ_succ]
        ring
      have e0 : (if (0 : ℕ) = 0 then c else A (0 - 1)) * nodeProd (m + 1) 0 k = c := by
        rw [ite_eq_left rfl, nodeProd, Finset.prod_range_zero, mul_one]
      show φ k = ∑ j ∈ range (m + 1 + 1), (if j = 0 then c else A (j - 1)) * nodeProd (m + 1) j k
      rw [hk k hkm, Finset.sum_range_succ', Finset.sum_congr rfl e, ← Finset.mul_sum, e0, add_comm]
      congr 1
      rcases Nat.lt_or_ge m k with h | h
      · obtain rfl : k = m + 1 := by omega
        push_cast
        ring
      · rw [hA' k h]

/-- N3.  Newton's formula from the top node downwards, for a table `d` of signed divided
differences at the nodes `k^2`: `d l a = (-1)^l φ[a^2, …, (a+l)^2]`. -/
theorem newton_of_table {φ : ℕ → ℝ} {d : ℕ → ℕ → ℝ} (h0 : ∀ a : ℕ, d 0 a = φ a)
    (h1 : ∀ l a : ℕ, d (l + 1) a * (((a : ℝ) + l + 1) ^ 2 - (a : ℝ) ^ 2) = d l a - d l (a + 1))
    (m k : ℕ) (hk : k ≤ m) :
    φ k = ∑ j ∈ range (m + 1), d j (m - j) * nodeProd m j k := by
  have hz : ∀ (m j : ℕ), m < j + k → k ≤ m → nodeProd m j k = 0 := by
    intro m j h1 h2
    unfold nodeProd
    refine Finset.prod_eq_zero (Finset.mem_range.2 (show m - k < j by omega)) ?_
    rw [Nat.cast_sub h2]
    ring
  induction m, hk using Nat.le_induction with
  | base =>
    rw [Finset.sum_range_succ', Finset.sum_eq_zero, zero_add, Nat.sub_zero, h0, nodeProd,
      Finset.prod_range_zero, mul_one]
    intro j _
    rw [hz k (j + 1) (by omega) le_rfl, mul_zero]
  | succ m hkm ih =>
    -- telescoping
    have e : ∀ j ∈ range (m + 1), d j (m + 1 - j) * nodeProd (m + 1) j k -
        d j (m - j) * nodeProd m j k =
        d j (m + 1 - j) * (nodeProd (m + 1) j k - nodeProd m j k) -
        d (j + 1) (m + 1 - (j + 1)) * (nodeProd (m + 1) (j + 1) k - nodeProd m (j + 1) k) := by
      intro j hj
      have hj' : j ≤ m := by have := Finset.mem_range.1 hj; omega
      obtain ⟨a, rfl⟩ : ∃ a, m = a + j := ⟨m - j, by omega⟩
      have e1 : a + j + 1 - j = a + 1 := by omega
      have e2 : a + j + 1 - (j + 1) = a := by omega
      have e4 : nodeProd (a + j) (j + 1) k = nodeProd (a + j) j k * ((a : ℝ) ^ 2 - (k : ℝ) ^ 2) := by
        unfold nodeProd
        rw [Finset.prod_range_succ]
        push_cast
        ring
      rw [e1, e2, Nat.add_sub_cancel, nodeProd_succ_succ, e4]
      push_cast
      linear_combination nodeProd (a + j) j k * h1 j a
    have t := Finset.sum_congr rfl e
    rw [Finset.sum_sub_distrib, Finset.sum_range_sub'
      (fun j => d j (m + 1 - j) * (nodeProd (m + 1) j k - nodeProd m j k)), ← ih,
      hz m (m + 1) (by omega) hkm] at t
    have e0 : nodeProd (m + 1) 0 k = nodeProd m 0 k := by
      unfold nodeProd
      rw [Finset.prod_range_zero, Finset.prod_range_zero]
    rw [e0] at t
    rw [Finset.sum_range_succ]
    linear_combination (-1 : ℝ) * t

/-- N4.  A table of nonnegative signed divided differences gives an element of the cone. -/
theorem cone_of_table {φ : ℕ → ℝ} {d : ℕ → ℕ → ℝ} (h0 : ∀ a : ℕ, d 0 a = φ a)
    (h1 : ∀ l a : ℕ, d (l + 1) a * (((a : ℝ) + l + 1) ^ 2 - (a : ℝ) ^ 2) = d l a - d l (a + 1))
    {m : ℕ} (hd : ∀ l a : ℕ, a + l ≤ m → 0 ≤ d l a) : Cone m φ :=
  cone_of_newton (A := fun j => d j (m - j)) (fun j hj => hd j (m - j) (by omega))
    (fun k hk => newton_of_table h0 h1 m k hk)

/-- N5.  The same for a table that is defined by a recursion with division. -/
theorem cone_of_div_table {φ : ℕ → ℝ} {d : ℕ → ℕ → ℝ} (h0 : ∀ a : ℕ, d 0 a = φ a)
    (h1 : ∀ l a : ℕ, d (l + 1) a =
      (d l a - d l (a + 1)) / (((a : ℝ) + l + 1) ^ 2 - (a : ℝ) ^ 2))
    {m : ℕ} (hd : ∀ l a : ℕ, a + l ≤ m → 0 ≤ d l a) : Cone m φ := by
  refine cone_of_table h0 (fun l a => ?_) hd
  have h : ((a : ℝ) + l + 1) ^ 2 - (a : ℝ) ^ 2 ≠ 0 := by
    have h2 : (0 : ℝ) ≤ a := Nat.cast_nonneg a
    have h3 : (0 : ℝ) ≤ l := Nat.cast_nonneg l
    nlinarith [mul_nonneg h2 h3]
  rw [h1, div_mul_cancel₀ _ h]

end NR
