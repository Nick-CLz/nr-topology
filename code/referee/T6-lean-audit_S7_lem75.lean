import NRConjecture.RealExponent
import NRConjecture.Stability
import NRConjecture.Approx
open Finset Filter Topology

namespace Audit
/-- the Newton basis of the paper -/
noncomputable def P (m j : ℕ) (k : ℕ) : ℝ := ∏ i ∈ range j, (((m : ℝ) - i) ^ 2 - (k : ℝ) ^ 2)

/-- the cone K_m of the paper: nonnegative combinations of the P_{m,j}, 0 ≤ j ≤ m, as functions on {0, …, m} -/
def K (m : ℕ) (φ : ℕ → ℝ) : Prop := ∃ a : ℕ → ℝ, (∀ j ≤ m, 0 ≤ a j) ∧ ∀ k ≤ m, φ k = ∑ j ∈ range (m + 1), a j * P m j k

theorem P_eq (m j k : ℕ) : P m j k = NR.nodeProd m j k := by
  unfold P NR.nodeProd
  rfl

/-- the recursive definition in the Lean files is the definition of the paper -/
theorem K_iff (m : ℕ) (φ : ℕ → ℝ) : K m φ ↔ NR.Cone m φ := by
  constructor
  · rintro ⟨a, ha, h⟩
    exact NR.cone_of_newton ha fun k hk => by rw [h k hk]; exact Finset.sum_congr rfl fun j _ => by rw [P_eq]
  · intro h
    obtain ⟨a, ha, h2⟩ := h.exists_newton
    exact ⟨a, fun j _ => ha j, fun k hk => by rw [h2 k hk]; exact Finset.sum_congr rfl fun j _ => by rw [P_eq]⟩

theorem lem75_i_const (m : ℕ) {a : ℝ} (ha : 0 ≤ a) : K m fun _ => a := (K_iff _ _).2 (NR.Cone.const m ha)
theorem lem75_i_cone {m : ℕ} {φ χ : ℕ → ℝ} (h : K m φ) (h' : K m χ) {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) :
    K m fun k => a * φ k + b * χ k := (K_iff _ _).2 ((((K_iff _ _).1 h).smul ha).add (((K_iff _ _).1 h').smul hb))
theorem lem75_i_closed {m : ℕ} {Φ : ℕ → ℕ → ℝ} {φ : ℕ → ℝ} (h : ∀ i, K m (Φ i)) (hl : ∀ k ≤ m, Tendsto (fun i => Φ i k) atTop (𝓝 (φ k))) :
    K m φ := (K_iff _ _).2 (NR.rexp_cone_of_tendsto (Eventually.of_forall fun i => (K_iff _ _).1 (h i)) hl)
theorem lem75_i_restrict {m : ℕ} (hm : 1 ≤ m) {φ : ℕ → ℝ} (h : K m φ) : K (m - 1) φ := by
  obtain ⟨m, rfl⟩ : ∃ l, m = l + 1 := ⟨m - 1, by omega⟩
  exact (K_iff _ _).2 ((K_iff _ _).1 h).restrict
theorem lem75_ii {m : ℕ} {φ χ : ℕ → ℝ} (h : K m φ) (h' : K m χ) : K m fun k => φ k * χ k :=
  (K_iff _ _).2 (((K_iff _ _).1 h).mul ((K_iff _ _).1 h'))
theorem lem75_iii {m : ℕ} {φ : ℕ → ℝ} (h : K m φ) {a b : ℝ} (hb : 0 ≤ b) (hp : ∀ k ≤ m, 0 < a - b * φ k) :
    K m fun k => 1 / (a - b * φ k) :=
  (K_iff _ _).2 ((((K_iff _ _).1 h).inv_sub hb hp).congr fun k _ => one_div _)
theorem lem75_iv {m : ℕ} {φ : ℕ → ℝ} (h : K m φ) (θ : ℝ) :
    0 ≤ φ 0 + 2 * ∑ k ∈ Icc 1 m, (1 - (k : ℝ) / ((m : ℝ) + 1)) * φ k * Real.cos (k * θ) := by
  have hw : Complex.normSq (Complex.exp (θ * Complex.I)) = 1 := by
    rw [Complex.normSq_eq_norm_sq, Complex.norm_exp_ofReal_mul_I, one_pow]
  have h1 := ((K_iff _ _).1 h).sum_nonneg (NR.wt m (Complex.exp (θ * Complex.I))) fun j hj => NR.kernel_sum_nonneg m j hj hw
  rwa [NR.stab_sum_wt] at h1
/-- formula (cone) of the paper -/
theorem cone_formula {m : ℕ} (φ : ℕ → ℝ) : K (m + 1) φ ↔ ∃ (a : ℝ) (φ₁ : ℕ → ℝ), 0 ≤ a ∧ K m φ₁ ∧
    ∀ k ≤ m + 1, φ k = a + (((m : ℝ) + 1) ^ 2 - (k : ℝ) ^ 2) * φ₁ k := by
  simp only [K_iff]
  rfl
end Audit
#print axioms Audit.lem75_iv
#print axioms Audit.cone_formula
#print axioms Audit.lem75_i_closed
#print axioms Audit.lem75_iii
