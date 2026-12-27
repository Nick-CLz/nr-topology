module

public import NRConjecture.System
public import NRConjecture.ExamplesData

@[expose] public section

/-!
# Systems with polynomials of bounded degree, `n ≥ 45` (Proposition 8.5(ii) of the paper)

The file `ExamplesData.lean` contains 74 vectors `y` whose coordinates are (scaled) Gaussian integers and one real
number `a`, and an exact check of the conditions which they have to satisfy.  Here we prove what the check means, and we
deduce the proposition for every `n ≥ 45`.

* Part A: the table which is computed by the check contains the sums `∑ y^k` and `∑ y^k |y|^(2p)`.
* Part B: if the check succeeds, then there are `a > 0` and polynomials `P_1, …, P_m` with nonnegative coefficients,
  `P_k(0) > 0` and `deg P_k ≤ m - k` such that `∑ y^k P_k(|y|^2) = 0` for `1 ≤ k ≤ m` (`ExamplesGood.exists_vector`).
* Part C: from a vector of order `m` one gets zeros `x` for `n = d m + 1, …, d (m + 1)`; their coordinates are the
  `d`-th roots of the coordinates of `y`, and zeros (`examples_reduction`).  The orders `m = 59, …, 117` and
  `d = 1, 2, 4, 8, …` are sufficient for `n ≥ 60`, and 15 vectors of order `n - 1` settle the cases `45 ≤ n ≤ 59`.

The coordinate `a` occurs at least twice in every vector.  So the coordinates of `x` are not distinct, and hence `x` is
not a regular `n`-gon.
-/

open Finset ComplexConjugate

namespace NR

/-! ### Part A. The meaning of the table in the check -/

theorem examples_walk_cons (s t q p e e' f f' A' B' A B : ℕ) (l : List ExamplesRow) :
    examples_walk s t q (⟨p, e, e', f, f'⟩ :: l) A' B' A B =
      ⟨p, e + A, e' + B, f + A * q ^ p, f' + B * q ^ p⟩ ::
        examples_walk s t q l A B (s * A + t * B + q * B') (s * B + t * A + q * A') := rfl

theorem examples_final_nil (m mu lo k : ℕ) : examples_final m mu lo [] k = Nat.beq k (m + 1) := rfl

theorem examples_final_cons (m mu lo k p e e' f f' : ℕ) (l : List ExamplesRow) :
    examples_final m mu lo (⟨p, e, e', f, f'⟩ :: l) k =
      (examples_rowOk m mu lo k p e e' f f' && examples_final m mu lo l (k + 1)) := rfl

/-- `∑ Re(y^k) |y|^(2p)`, where `y` runs over the list `Y`. -/
noncomputable def examplesSum (Y : List ℂ) (k p : ℕ) : ℝ := (Y.map fun y => (y ^ k).re * Complex.normSq y ^ p).sum

/-- The rows `k, k + 1, …` contain the sums `examplesSum Y k 0 = e - e'` and `examplesSum Y k p = f - f'`. -/
def ExamplesRows (Y : List ℂ) : ℕ → List ExamplesRow → Prop
  | _, [] => True
  | k, r :: l => (r.e : ℝ) - r.e' = examplesSum Y k 0 ∧ (r.f : ℝ) - r.f' = examplesSum Y k r.p ∧
      ExamplesRows Y (k + 1) l

/-- `examples_walk` adds `x_k q^p`, where `x_(k+2) = (s - t) x_(k+1) - q x_k`. -/
theorem examples_walk_rows {Y Y' : List ℂ} {X : ℕ → ℝ} {s t q : ℕ}
    (hX : ∀ k, X (k + 2) = ((s : ℝ) - t) * X (k + 1) - q * X k)
    (hS : ∀ k p, examplesSum Y' k p = examplesSum Y k p + X k * (q : ℝ) ^ p) (l : List ExamplesRow) :
    ∀ k A' B' A B : ℕ, ExamplesRows Y (k + 1) l → (A' : ℝ) - B' = X k → (A : ℝ) - B = X (k + 1) →
      ExamplesRows Y' (k + 1) (examples_walk s t q l A' B' A B) := by
  induction l with
  | nil => intros; trivial
  | cons r l ih =>
    obtain ⟨p, e, e', f, f'⟩ := r
    rintro k A' B' A B ⟨h1, h2, h3⟩ h4 h5
    rw [examples_walk_cons]
    refine ⟨?_, ?_, ih (k + 1) _ _ _ _ h3 h5 ?_⟩
    · rw [hS]; push_cast; dsimp only at h1; linear_combination h1 + h5
    · rw [hS]; push_cast; dsimp only at h2; linear_combination h2 + (q : ℝ) ^ p * h5
    · rw [hX]; push_cast; linear_combination ((s : ℝ) - t) * h5 - q * h4

/-- The sums `∑ y^k |y|^(2p)` are real. -/
def ExamplesReal (Y : List ℂ) : Prop :=
  ∀ k p : ℕ, (Y.map fun y => y ^ k * (Complex.normSq y : ℂ) ^ p).sum = (examplesSum Y k p : ℂ)

/-- `examples_addPair u v` adds the two coordinates `u ± i v`. -/
theorem examples_addPair_rows {Y : List ℂ} {l : List ExamplesRow} (u : ℤ) (v : ℕ) (h : ExamplesRows Y 1 l) :
    ExamplesRows ((u + v * Complex.I : ℂ) :: conj (u + v * Complex.I : ℂ) :: Y) 1 (examples_addPair u v l) := by
  obtain ⟨y, hy⟩ : ∃ y : ℂ, y = u + v * Complex.I := ⟨_, rfl⟩
  have hu : ((u.toNat : ℕ) : ℝ) - ((-u).toNat : ℕ) = u := by exact_mod_cast Int.toNat_sub_toNat_neg u
  have hq : (((u.natAbs * u.natAbs + v * v : ℕ)) : ℝ) = Complex.normSq y := by
    have h1 : ((u.natAbs : ℕ) : ℝ) * (u.natAbs : ℕ) = u * u := by
      rw [Nat.cast_natAbs, Int.cast_abs, abs_mul_abs_self]
    rw [hy, Complex.normSq_apply]; push_cast; rw [h1]; simp
  have hre : y.re = u := by rw [hy]; simp
  have hy2 : y * y = 2 * (u : ℂ) * y - (Complex.normSq y : ℂ) := by
    have h1 : y + conj y = 2 * (u : ℂ) := by rw [Complex.add_conj, hre]; push_cast; ring
    rw [← Complex.mul_conj, ← h1]; ring
  rw [← hy]
  refine examples_walk_rows (X := fun k => 2 * (y ^ k).re) (fun k => ?_) (fun k p => ?_) l 0 _ _ _ _ h ?_ ?_
  · have h1 : y ^ (k + 2) = ((2 * u : ℝ) : ℂ) * y ^ (k + 1) - ((Complex.normSq y : ℝ) : ℂ) * y ^ k := by
      push_cast; linear_combination y ^ k * hy2
    rw [hq, h1, Complex.sub_re, Complex.re_ofReal_mul, Complex.re_ofReal_mul]
    push_cast
    linear_combination (-4 * (y ^ (k + 1)).re) * hu
  · rw [hq]
    simp only [examplesSum, List.map_cons, List.sum_cons, Complex.normSq_conj, ← map_pow, Complex.conj_re]
    ring
  · simp
  · push_cast; rw [pow_one, hre]; linear_combination 2 * hu

/-- `examples_addNeg r` adds the coordinate `-r`. -/
theorem examples_addNeg_rows {Y : List ℂ} {l : List ExamplesRow} (r : ℕ) (h : ExamplesRows Y 1 l) :
    ExamplesRows (((-(r : ℝ) : ℝ) : ℂ) :: Y) 1 (examples_addNeg r l) := by
  refine examples_walk_rows (X := fun k => (-(r : ℝ)) ^ k) (fun k => ?_) (fun k p => ?_) l 0 _ _ _ _ h ?_ ?_
  · push_cast; ring
  · simp only [examplesSum, List.map_cons, List.sum_cons, ← Complex.ofReal_pow, Complex.ofReal_re,
      Complex.normSq_ofReal]
    push_cast
    ring
  · simp
  · push_cast; ring

theorem examples_zero_rows (ps : List ℕ) : ∀ k, ExamplesRows [] k (ps.map fun p => ⟨p, 0, 0, 0, 0⟩) := by
  induction ps with
  | nil => intro k; trivial
  | cons p ps ih => intro k; exact ⟨by simp [examplesSum], by simp [examplesSum], ih (k + 1)⟩

/-- The coordinates different from `a`. -/
noncomputable def examplesCoords (neg : List ℕ) (pairs : List (ℤ × ℕ)) : List ℂ :=
  pairs.foldr (fun z Y => (z.1 + z.2 * Complex.I : ℂ) :: conj (z.1 + z.2 * Complex.I : ℂ) :: Y)
    (neg.foldr (fun (r : ℕ) Y => ((-(r : ℝ) : ℝ) : ℂ) :: Y) [])

/-- The table contains the sums over all coordinates different from `a`. -/
theorem examples_table_rows (neg : List ℕ) (pairs : List (ℤ × ℕ)) (ps : List ℕ) :
    ExamplesRows (examplesCoords neg pairs) 1 (examples_table neg pairs ps) := by
  unfold examplesCoords examples_table
  induction pairs with
  | nil =>
    induction neg with
    | nil => exact examples_zero_rows ps 1
    | cons r neg ih => exact examples_addNeg_rows r ih
  | cons z pairs ih => exact examples_addPair_rows z.1 z.2 ih

/-- The coordinates different from `a` are real or occur in conjugate pairs. -/
theorem examples_coords_real (neg : List ℕ) (pairs : List (ℤ × ℕ)) : ExamplesReal (examplesCoords neg pairs) := by
  unfold examplesCoords
  induction pairs with
  | nil =>
    induction neg with
    | nil => intro k p; simp [examplesSum]
    | cons r neg ih =>
      intro k p
      have h1 := ih k p
      simp only [examplesSum, List.foldr_nil, List.foldr_cons, List.map_cons, List.sum_cons] at h1 ⊢
      rw [h1, ← Complex.ofReal_pow, Complex.ofReal_re]
      push_cast; ring
  | cons z pairs ih =>
    intro k p
    have h1 := ih k p
    simp only [examplesSum, List.foldr_cons, List.map_cons, List.sum_cons] at h1 ⊢
    rw [h1]
    obtain ⟨y, hy⟩ : ∃ y : ℂ, y = z.1 + z.2 * Complex.I := ⟨_, rfl⟩
    rw [← hy, Complex.normSq_conj, ← map_pow, Complex.conj_re]
    have h2 : conj (y ^ k) = 2 * ((y ^ k).re : ℂ) - y ^ k := by
      have := Complex.add_conj (y ^ k); push_cast at this; linear_combination this
    rw [h2]
    push_cast; ring

theorem examples_coords_length (neg : List ℕ) (pairs : List (ℤ × ℕ)) :
    (examplesCoords neg pairs).length = neg.length + 2 * pairs.length := by
  unfold examplesCoords
  induction pairs with
  | nil =>
    induction neg with
    | nil => rfl
    | cons r neg ih => simp only [List.foldr_nil, List.foldr_cons, List.length_cons] at ih ⊢; omega
  | cons z pairs ih => simp only [List.foldr_cons, List.length_cons] at ih ⊢; omega

/-! ### Part B. Existence of the vectors -/

/-- What the check says about the exponent `k`, where `S(k, p)` is the sum over all coordinates different from `a`. -/
def ExamplesCond (S : ℕ → ℕ → ℝ) (m mu lo k : ℕ) : Prop :=
  (k = m ∧ mu * (lo : ℝ) ^ m + S m 0 ≤ 0 ∧ 0 ≤ mu * ((lo : ℝ) + 1) ^ m + S m 0) ∨
  (k ≠ m ∧ ∃ p, k + p ≤ m ∧
    ((0 < mu * (lo : ℝ) ^ k + S k 0 ∧ mu * ((lo : ℝ) + 1) ^ (k + 2 * p) + S k p < 0) ∨
     (mu * ((lo : ℝ) + 1) ^ k + S k 0 < 0 ∧ 0 < mu * (lo : ℝ) ^ (k + 2 * p) + S k p)))

/-- The meaning of the condition on one row. -/
theorem examples_rowOk_cond {S : ℕ → ℕ → ℝ} {m mu lo k p e e' f f' : ℕ}
    (h : examples_rowOk m mu lo k p e e' f f' = true) (h1 : (e : ℝ) - e' = S k 0) (h2 : (f : ℝ) - f' = S k p) :
    ExamplesCond S m mu lo k := by
  by_cases hk : k = m
  · subst hk
    have h3 : e + mu * lo ^ k ≤ e' ∧ e' ≤ e + mu * (lo + 1) ^ k := by
      simpa [examples_rowOk] using h
    have h4 : (e : ℝ) + mu * lo ^ k ≤ e' := by exact_mod_cast h3.1
    have h5 : (e' : ℝ) ≤ e + mu * (lo + 1) ^ k := by exact_mod_cast h3.2
    exact Or.inl ⟨rfl, by linarith, by linarith⟩
  · have h3 : k + p ≤ m ∧ ((e' < e + mu * lo ^ k ∧ f + mu * (lo + 1) ^ (k + p * 2) < f') ∨
        (e + mu * (lo + 1) ^ k < e' ∧ f' < f + mu * lo ^ (k + p * 2))) := by
      simpa [examples_rowOk, hk] using h
    refine Or.inr ⟨hk, p, h3.1, ?_⟩
    rw [mul_comm 2 p]
    rcases h3.2 with ⟨h4, h5⟩ | ⟨h4, h5⟩
    · have h4' : (e' : ℝ) < e + mu * lo ^ k := by exact_mod_cast h4
      have h5' : (f : ℝ) + mu * (lo + 1) ^ (k + p * 2) < f' := by exact_mod_cast h5
      exact Or.inl ⟨by linarith, by linarith⟩
    · have h4' : (e : ℝ) + mu * (lo + 1) ^ k < e' := by exact_mod_cast h4
      have h5' : (f' : ℝ) < f + mu * lo ^ (k + p * 2) := by exact_mod_cast h5
      exact Or.inr ⟨by linarith, by linarith⟩

/-- The meaning of the conditions on all rows. -/
theorem examples_final_cond {Y : List ℂ} {m mu lo : ℕ} (l : List ExamplesRow) : ∀ k,
    examples_final m mu lo l k = true → ExamplesRows Y k l →
    ∀ j, k ≤ j → j ≤ m → ExamplesCond (examplesSum Y) m mu lo j := by
  induction l with
  | nil =>
    intro k h _ j hj hjm
    rw [examples_final_nil, Nat.beq_eq] at h
    omega
  | cons r l ih =>
    obtain ⟨p, e, e', f, f'⟩ := r
    rintro k h ⟨h1, h2, h3⟩ j hj hjm
    rw [examples_final_cons, Bool.and_eq_true] at h
    rcases hj.eq_or_lt with rfl | hj'
    · exact examples_rowOk_cond h.1 h1 h2
    · exact ih (k + 1) h.2 h3 j hj' hjm

/-- If a finite sequence of real numbers has a positive and a negative member, then a combination with positive
coefficients vanishes. -/
theorem examples_exists_pos_comb (M : ℕ) (T : ℕ → ℝ) {i j : ℕ} (hi : i ≤ M) (hj : j ≤ M) (hTi : 0 < T i)
    (hTj : T j < 0) : ∃ c : ℕ → ℝ, (∀ l, 0 < c l) ∧ ∑ l ∈ range (M + 1), c l * T l = 0 := by
  obtain ⟨s, hs⟩ : ∃ s, s = ∑ l ∈ range (M + 1), T l := ⟨_, rfl⟩
  have key : ∀ e, e ≤ M → T e ≠ 0 → 0 ≤ -s / T e →
      ∃ c : ℕ → ℝ, (∀ l, 0 < c l) ∧ ∑ l ∈ range (M + 1), c l * T l = 0 := by
    intro e he hT h0
    refine ⟨fun l => 1 + if l = e then -s / T e else 0, fun l => ?_, ?_⟩
    · dsimp only; split_ifs <;> linarith
    · simp only [add_mul, one_mul, ite_mul, zero_mul, Finset.sum_add_distrib, Finset.sum_ite_eq']
      rw [ite_eq_left (Finset.mem_range.2 (by omega)), ← hs, div_mul_cancel₀ _ hT, add_neg_cancel]
  rcases le_total 0 s with h | h
  · exact key j hj hTj.ne (div_nonneg_of_nonpos (by linarith) hTj.le)
  · exact key i hi hTi.ne' (div_nonneg (by linarith) hTi.le)

theorem examples_sum_comm (Z : List ℂ) (s : Finset ℕ) (f : ℕ → ℂ → ℂ) :
    (Z.map fun y => ∑ l ∈ s, f l y).sum = ∑ l ∈ s, (Z.map (f l)).sum := by
  induction Z with
  | nil => simp
  | cons y Z ih => simp only [List.map_cons, List.sum_cons, ih, Finset.sum_add_distrib]

open Polynomial in
/-- The polynomials `h_k` of the paper: if one of the real numbers `T_p = ∑ y^k |y|^(2p)`, `p ≤ M`, is positive and one
is negative, then `∑ y^k P(|y|^2) = 0` for a polynomial `P` of degree at most `M` with nonnegative coefficients and
`P(0) > 0`. -/
theorem examples_exists_polynomial (Z : List ℂ) (k M : ℕ) (T : ℕ → ℝ) {i j : ℕ} (hi : i ≤ M) (hj : j ≤ M)
    (hTi : 0 < T i) (hTj : T j < 0)
    (hT : ∀ p, (Z.map fun y => y ^ k * (Complex.normSq y : ℂ) ^ p).sum = (T p : ℂ)) :
    ∃ P : ℝ[X], (∀ i, 0 ≤ P.coeff i) ∧ 0 < P.coeff 0 ∧ P.natDegree ≤ M ∧
      (Z.map fun y => y ^ k * ((P.eval (Complex.normSq y) : ℝ) : ℂ)).sum = 0 := by
  obtain ⟨c, hc, hsum⟩ := examples_exists_pos_comb M T hi hj hTi hTj
  have hcoeff : ∀ i, (∑ l ∈ range (M + 1), C (c l) * X ^ l).coeff i = if i ∈ range (M + 1) then c i else 0 := by
    intro i
    simp only [finsetSum_coeff, coeff_C_mul_X_pow, Finset.sum_ite_eq]
  refine ⟨∑ l ∈ range (M + 1), C (c l) * X ^ l, fun i => ?_, ?_, ?_, ?_⟩
  · rw [hcoeff]; split_ifs
    · exact (hc i).le
    · exact le_rfl
  · rw [hcoeff, ite_eq_left (Finset.mem_range.2 (by omega))]; exact hc 0
  · exact natDegree_sum_le_of_forall_le _ _ fun l hl =>
      (natDegree_C_mul_X_pow_le _ _).trans (by have := Finset.mem_range.1 hl; omega)
  · have h1 : ∀ y : ℂ, y ^ k * (((∑ l ∈ range (M + 1), C (c l) * X ^ l).eval (Complex.normSq y) : ℝ) : ℂ) =
        ∑ l ∈ range (M + 1), (c l : ℂ) * (y ^ k * (Complex.normSq y : ℂ) ^ l) := by
      intro y
      simp only [eval_finsetSum, eval_mul, eval_C, eval_pow, eval_X, Complex.ofReal_sum, Complex.ofReal_mul,
        Complex.ofReal_pow, Finset.mul_sum]
      exact Finset.sum_congr rfl fun l _ => by ring
    simp only [h1]
    rw [examples_sum_comm Z _ fun l y => (c l : ℂ) * (y ^ k * (Complex.normSq y : ℂ) ^ l)]
    simp only [List.sum_map_mul_left, hT]
    exact_mod_cast hsum

/-- **The meaning of the check.**  From an example of order `m` with `N` coordinates we get a list `a, a, …` of `N`
complex numbers with `a ≠ 0`, and polynomials `P_1, …, P_m` with nonnegative coefficients, `P_k(0) > 0` and
`deg P_k ≤ m - k`, such that `∑ y^k P_k(|y|^2) = 0`, where `y` runs over the list. -/
theorem ExamplesGood.exists_vector {m N : ℕ} (hm : 1 ≤ m) (h : ExamplesGood m N) :
    ∃ (a : ℂ) (Y : List ℂ), a ≠ 0 ∧ (a :: a :: Y).length = N ∧ ∀ k, 1 ≤ k → k ≤ m →
      ∃ P : Polynomial ℝ, (∀ i, 0 ≤ P.coeff i) ∧ 0 < P.coeff 0 ∧ P.natDegree ≤ m - k ∧
        ((a :: a :: Y).map fun y => y ^ k * ((P.eval (Complex.normSq y) : ℝ) : ℂ)).sum = 0 := by
  obtain ⟨mu, lo, neg, pairs, ps, h⟩ := h
  simp only [examples_check, Bool.and_eq_true, Nat.ble_eq, Nat.beq_eq] at h
  obtain ⟨⟨⟨hmu, hlo⟩, hN⟩, hf⟩ := h
  have hcond := examples_final_cond _ 1 hf (examples_table_rows neg pairs ps)
  have hreal := examples_coords_real neg pairs
  have hlen := examples_coords_length neg pairs
  obtain ⟨Y, hY⟩ : ∃ Y, Y = examplesCoords neg pairs := ⟨_, rfl⟩
  rw [← hY] at hcond hreal hlen
  -- the number `a`
  obtain ⟨a, ⟨ha1, ha2⟩, ha⟩ : ∃ a ∈ Set.Icc (lo : ℝ) (lo + 1), mu * a ^ m + examplesSum Y m 0 = 0 := by
    rcases hcond m hm le_rfl with ⟨-, h1, h2⟩ | ⟨h1, -⟩
    · exact intermediate_value_Icc (f := fun a : ℝ => mu * a ^ m + examplesSum Y m 0) (by linarith)
        (by fun_prop) ⟨h1, h2⟩
    · exact absurd rfl h1
  have hlo' : (1 : ℝ) ≤ lo := by exact_mod_cast hlo
  have ha0 : 0 < a := by linarith
  obtain ⟨mu', rfl⟩ : ∃ mu', mu = mu' + 2 := ⟨mu - 2, by omega⟩
  refine ⟨a, List.replicate mu' (a : ℂ) ++ Y, Complex.ofReal_ne_zero.2 ha0.ne', ?_, fun k hk hkm => ?_⟩
  · simp only [List.length_cons, List.length_append, List.length_replicate, hlen]; omega
  have hZ : (a : ℂ) :: (a : ℂ) :: (List.replicate mu' (a : ℂ) ++ Y) = List.replicate (mu' + 2) (a : ℂ) ++ Y := rfl
  rw [hZ]
  have hT : ∀ p, ((List.replicate (mu' + 2) (a : ℂ) ++ Y).map fun y => y ^ k * (Complex.normSq y : ℂ) ^ p).sum =
      (((mu' + 2 : ℕ) * a ^ (k + 2 * p) + examplesSum Y k p : ℝ) : ℂ) := by
    intro p
    rw [List.map_append, List.sum_append, hreal k p, List.map_replicate, List.sum_replicate, Complex.normSq_ofReal]
    push_cast
    rw [nsmul_eq_mul]
    push_cast
    ring
  have hup : ∀ e : ℕ, a ^ e ≤ ((lo : ℝ) + 1) ^ e := fun e => pow_le_pow_left₀ ha0.le ha2 e
  have hdn : ∀ e : ℕ, (lo : ℝ) ^ e ≤ a ^ e := fun e => pow_le_pow_left₀ (by linarith) ha1 e
  have hmu0 : (0 : ℝ) ≤ (mu' + 2 : ℕ) := Nat.cast_nonneg _
  rcases hcond k hk hkm with ⟨rfl, -, -⟩ | ⟨hkm', p, hp, h1⟩
  · refine ⟨1, fun i => ?_, ?_, ?_, ?_⟩
    · rw [Polynomial.coeff_one]; split_ifs <;> norm_num
    · rw [Polynomial.coeff_one, ite_eq_left rfl]; exact one_pos
    · rw [Polynomial.natDegree_one]; exact Nat.zero_le _
    · have h1 := hT 0
      rw [mul_zero, add_zero, ha] at h1
      simpa using h1
  · rcases h1 with ⟨h1, h2⟩ | ⟨h1, h2⟩
    · refine examples_exists_polynomial _ k (m - k) _ (i := 0) (j := p) (Nat.zero_le _) (by omega) ?_ ?_ hT
      · have := mul_le_mul_of_nonneg_left (hdn k) hmu0
        rw [mul_zero, add_zero]; linarith
      · have := mul_le_mul_of_nonneg_left (hup (k + 2 * p)) hmu0
        linarith
    · refine examples_exists_polynomial _ k (m - k) _ (i := p) (j := 0) (by omega) (Nat.zero_le _) ?_ ?_ hT
      · have := mul_le_mul_of_nonneg_left (hdn (k + 2 * p)) hmu0
        linarith
      · have := mul_le_mul_of_nonneg_left (hup k) hmu0
        rw [mul_zero, add_zero]; linarith

/-! ### Part C. From the vectors to all `n ≥ 45` -/

/-- The assertion of Proposition 8.5(ii) for a given `n`. -/
def ExamplesIrregular (n : ℕ) : Prop := ∃ (g : ℕ → Polynomial ℝ) (x : Fin n → ℂ),
  (∀ k, 1 ≤ k → k ≤ n - 1 → (∀ i, 0 ≤ (g k).coeff i) ∧ 0 < (g k).coeff 0 ∧ (g k).natDegree ≤ n - 1 - k) ∧
  x ≠ 0 ∧ ¬ IsRegularPolygon x ∧ ∀ k, 1 ≤ k → k ≤ n - 1 → sys (fun k y => (g k).eval y) k x = 0

/-- It suffices to find a list of `n` complex numbers, not all `0`, in which one number occurs twice. -/
theorem examples_irregular_of_list {n : ℕ} (Z : List ℂ) (hZ : Z.length = n) (hdup : ¬ Z.Nodup) (h0 : ∃ z ∈ Z, z ≠ 0)
    (g : ℕ → Polynomial ℝ) (hg : ∀ k, 1 ≤ k → k ≤ n - 1 →
      (∀ i, 0 ≤ (g k).coeff i) ∧ 0 < (g k).coeff 0 ∧ (g k).natDegree ≤ n - 1 - k)
    (hs : ∀ k, 1 ≤ k → k ≤ n - 1 →
      (Z.map fun z => z ^ k * (((g k).eval (Complex.normSq z) : ℝ) : ℂ)).sum = 0) : ExamplesIrregular n := by
  subst hZ
  refine ⟨g, fun j => Z[j.val], hg, ?_, ?_, ?_⟩
  · obtain ⟨z, hz, hz0⟩ := h0
    obtain ⟨i, hi, rfl⟩ := List.mem_iff_getElem.1 hz
    exact fun h => hz0 (congrFun h ⟨i, hi⟩)
  · exact fun h => hdup (List.nodup_iff_injective_get.2 h.1)
  · intro k hk hkn
    rw [← hs k hk hkn, sys]
    exact Fin.sum_univ_fun_getElem Z fun z => z ^ k * (((g k).eval (Complex.normSq z) : ℝ) : ℂ)

theorem examples_sum_flatMap (Y : List ℂ) (f : ℂ → List ℂ) (F : ℂ → ℂ) :
    ((Y.flatMap f).map F).sum = (Y.map fun y => ((f y).map F).sum).sum := by
  induction Y with
  | nil => rfl
  | cons y Y ih => simp only [List.flatMap_cons, List.map_append, List.sum_append, List.map_cons, List.sum_cons, ih]

/-- **Reduction to finitely many `n`.**  Let a list of `N` numbers `y` as in `ExamplesGood.exists_vector` be given, and
let `d m + 1 ≤ n ≤ d (m + 1)` and `d N ≤ n`.  The coordinates of `x` are all `d`-th roots of the numbers `y`, and
`n - d N` zeros; `g_k(τ) = P_(k/d)(τ^d)` if `d` divides `k`, and `g_k = 1` otherwise. -/
theorem examples_reduction {m N d n : ℕ} (hd : 0 < d) (hN : d * N ≤ n) (h1 : d * m < n) (h2 : n ≤ d * (m + 1))
    (h : ∃ (a : ℂ) (Y : List ℂ), a ≠ 0 ∧ (a :: a :: Y).length = N ∧ ∀ k, 1 ≤ k → k ≤ m →
      ∃ P : Polynomial ℝ, (∀ i, 0 ≤ P.coeff i) ∧ 0 < P.coeff 0 ∧ P.natDegree ≤ m - k ∧
        ((a :: a :: Y).map fun y => y ^ k * ((P.eval (Complex.normSq y) : ℝ) : ℂ)).sum = 0) :
    ExamplesIrregular n := by
  classical
  obtain ⟨a, Y, ha, hY, h⟩ := h
  choose! P hP0 hP1 hP2 hP3 using h
  obtain ⟨ζ, hζ⟩ : ∃ ζ : ℂ, IsPrimitiveRoot ζ d := ⟨_, Complex.isPrimitiveRoot_exp d hd.ne'⟩
  obtain ⟨ρ, hρ⟩ : ∃ ρ : ℂ → ℂ, ∀ y, ρ y ^ d = y := ⟨_, fun y => Complex.cpow_nat_inv_pow y hd.ne'⟩
  obtain ⟨R, hR⟩ : ∃ R : ℂ → List ℂ, R = fun y => (List.range d).map fun j => ρ y * ζ ^ j := ⟨_, rfl⟩
  have hRa : ρ a ∈ R a := by
    rw [hR]; exact List.mem_map.2 ⟨0, List.mem_range.2 hd, by rw [pow_zero, mul_one]⟩
  have hRlen : ∀ Y : List ℂ, (Y.flatMap R).length = d * Y.length := by
    intro Y
    induction Y with
    | nil => rfl
    | cons y Y ih =>
      rw [List.flatMap_cons, List.length_append, ih, hR, List.length_map, List.length_range, List.length_cons]
      ring
  refine examples_irregular_of_list ((a :: a :: Y).flatMap R ++ List.replicate (n - d * N) 0) ?_ ?_ ?_
    (fun k => if d ∣ k then Polynomial.expand ℝ d (P (k / d)) else 1) ?_ ?_
  · rw [List.length_append, List.length_replicate, hRlen, hY]; omega
  · intro hnd
    rw [List.flatMap_cons, List.flatMap_cons, List.append_assoc, List.nodup_append] at hnd
    exact hnd.2.2 (ρ a) hRa (ρ a) (List.mem_append_left _ (List.mem_append_left _ hRa)) rfl
  · refine ⟨ρ a, List.mem_append_left _ ?_, ?_⟩
    · rw [List.flatMap_cons]; exact List.mem_append_left _ hRa
    · intro h0
      apply ha
      rw [← hρ a, h0, zero_pow hd.ne']
  · intro k hk hkn
    split_ifs with hdk
    · obtain ⟨j, rfl⟩ := hdk
      have hj1 : 1 ≤ j := Nat.pos_of_ne_zero (by rintro rfl; omega)
      have hj2 : j ≤ m := Nat.lt_add_one_iff.1 (Nat.lt_of_mul_lt_mul_left (a := d) (by omega))
      rw [Nat.mul_div_cancel_left j hd]
      refine ⟨fun i => ?_, ?_, ?_⟩
      · rw [Polynomial.coeff_expand hd]; split_ifs
        · exact hP0 j hj1 hj2 _
        · exact le_rfl
      · rw [Polynomial.coeff_expand hd, ite_eq_left (dvd_zero d), Nat.zero_div]; exact hP1 j hj1 hj2
      · rw [Polynomial.natDegree_expand]
        have h3 := Nat.mul_le_mul_right d (hP2 j hj1 hj2)
        rw [Nat.sub_mul, mul_comm m d, mul_comm j d] at h3
        omega
    · refine ⟨fun i => ?_, ?_, ?_⟩
      · rw [Polynomial.coeff_one]; split_ifs <;> norm_num
      · rw [Polynomial.coeff_one, ite_eq_left rfl]; exact one_pos
      · rw [Polynomial.natDegree_one]; exact Nat.zero_le _
  · intro k hk hkn
    rw [List.map_append, List.sum_append, examples_sum_flatMap, List.map_replicate, List.sum_replicate,
      zero_pow (by omega), zero_mul, smul_zero, add_zero]
    have hsum : ∀ (y : ℂ) (F : ℂ → ℂ), ((R y).map F).sum = ∑ j ∈ range d, F (ρ y * ζ ^ j) := by
      intro y F
      rw [hR, List.map_map]; rfl
    split_ifs with hdk
    · obtain ⟨j, rfl⟩ := hdk
      have hj1 : 1 ≤ j := Nat.pos_of_ne_zero (by rintro rfl; omega)
      have hj2 : j ≤ m := Nat.lt_add_one_iff.1 (Nat.lt_of_mul_lt_mul_left (a := d) (by omega))
      rw [Nat.mul_div_cancel_left j hd]
      have h3 : ∀ y : ℂ, ((R y).map fun z => z ^ (d * j) *
          (((Polynomial.expand ℝ d (P j)).eval (Complex.normSq z) : ℝ) : ℂ)).sum =
          d * (y ^ j * (((P j).eval (Complex.normSq y) : ℝ) : ℂ)) := by
        intro y
        rw [hsum, Finset.sum_congr rfl (g := fun _ => y ^ j * (((P j).eval (Complex.normSq y) : ℝ) : ℂ)),
          Finset.sum_const, Finset.card_range, nsmul_eq_mul]
        intro i _
        have h4 : (ρ y * ζ ^ i) ^ d = y := by
          rw [mul_pow, hρ, ← pow_mul, mul_comm i d, pow_mul, hζ.pow_eq_one, one_pow, mul_one]
        rw [Polynomial.expand_eval, ← map_pow, pow_mul, h4]
      simp only [h3]
      rw [List.sum_map_mul_left, hP3 j hj1 hj2, mul_zero]
    · have h3 : ∀ y : ℂ,
          ((R y).map fun z => z ^ k * (((1 : Polynomial ℝ).eval (Complex.normSq z) : ℝ) : ℂ)).sum = 0 := by
        intro y
        rw [hsum]
        simp only [Polynomial.eval_one, Complex.ofReal_one, mul_one, mul_pow, ← pow_mul]
        rw [← Finset.mul_sum, primitiveRoot_pow_sum hζ hdk, mul_zero]
      simp only [h3]
      simp

/-- Every `n ≥ 60` lies between `d m + 1` and `d (m + 1)`, where `59 ≤ m ≤ 117` (and `d` is a power of `2`). -/
theorem examples_cover (n : ℕ) : 60 ≤ n → ∃ d m, 0 < d ∧ 59 ≤ m ∧ m ≤ 117 ∧ d * m < n ∧ n ≤ d * (m + 1) := by
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    intro hn
    rcases le_or_gt n 118 with h | h
    · exact ⟨1, n - 1, by omega, by omega, by omega, by omega, by omega⟩
    · obtain ⟨d, m, h1, h2, h3, h4, h5⟩ := ih ((n + 1) / 2) (by omega) (by omega)
      refine ⟨2 * d, m, by omega, h2, h3, ?_, ?_⟩
      · rw [mul_assoc]; omega
      · rw [mul_assoc]; omega

/-- The 15 examples of order `n - 1` with `n` coordinates. -/
theorem examples_good_pred {n : ℕ} (h1 : 45 ≤ n) (h2 : n ≤ 59) : ExamplesGood (n - 1) n := by
  interval_cases n
  exacts [examples_good_44_45, examples_good_45_46, examples_good_46_47, examples_good_47_48, examples_good_48_49,
    examples_good_49_50, examples_good_50_51, examples_good_51_52, examples_good_52_53, examples_good_53_54,
    examples_good_54_55, examples_good_55_56, examples_good_56_57, examples_good_57_58, examples_good_58_59]

/-- The 59 examples of order `m` with `m` coordinates. -/
theorem examples_good_self {m : ℕ} (h1 : 59 ≤ m) (h2 : m ≤ 117) : ExamplesGood m m := by
  interval_cases m
  exacts [examples_good_59_59, examples_good_60_60, examples_good_61_61, examples_good_62_62, examples_good_63_63,
    examples_good_64_64, examples_good_65_65, examples_good_66_66, examples_good_67_67, examples_good_68_68,
    examples_good_69_69, examples_good_70_70, examples_good_71_71, examples_good_72_72, examples_good_73_73,
    examples_good_74_74, examples_good_75_75, examples_good_76_76, examples_good_77_77, examples_good_78_78,
    examples_good_79_79, examples_good_80_80, examples_good_81_81, examples_good_82_82, examples_good_83_83,
    examples_good_84_84, examples_good_85_85, examples_good_86_86, examples_good_87_87, examples_good_88_88,
    examples_good_89_89, examples_good_90_90, examples_good_91_91, examples_good_92_92, examples_good_93_93,
    examples_good_94_94, examples_good_95_95, examples_good_96_96, examples_good_97_97, examples_good_98_98,
    examples_good_99_99, examples_good_100_100, examples_good_101_101, examples_good_102_102, examples_good_103_103,
    examples_good_104_104, examples_good_105_105, examples_good_106_106, examples_good_107_107,
    examples_good_108_108, examples_good_109_109, examples_good_110_110, examples_good_111_111,
    examples_good_112_112, examples_good_113_113, examples_good_114_114, examples_good_115_115,
    examples_good_116_116, examples_good_117_117]

/-- **Proposition 8.5(ii).**  For every `n ≥ 45` there are polynomials `g_1, …, g_{n-1}` with nonnegative coefficients,
`g_k(0) > 0` and `deg g_k ≤ n - 1 - k`, for which the system `∑_j x_j^k g_k(|x_j|^2) = 0`, `1 ≤ k ≤ n - 1`, has a zero
`x ≠ 0` that is not a regular `n`-gon. -/
theorem exists_irregular_zero_of_bounded_degree {n : ℕ} (hn : 45 ≤ n) : ∃ (g : ℕ → Polynomial ℝ) (x : Fin n → ℂ),
    (∀ k, 1 ≤ k → k ≤ n - 1 → (∀ i, 0 ≤ (g k).coeff i) ∧ 0 < (g k).coeff 0 ∧ (g k).natDegree ≤ n - 1 - k) ∧
    x ≠ 0 ∧ ¬ IsRegularPolygon x ∧
    ∀ k, 1 ≤ k → k ≤ n - 1 → sys (fun k y => (g k).eval y) k x = 0 := by
  rcases le_or_gt n 59 with h | h
  · exact examples_reduction (d := 1) one_pos (by omega) (by omega) (by omega)
      ((examples_good_pred hn h).exists_vector (by omega))
  · obtain ⟨d, m, hd, h1, h2, h3, h4⟩ := examples_cover n h
    exact examples_reduction hd h3.le h3 h4 ((examples_good_self h1 h2).exists_vector (by omega))

/-- If all coordinates of a zero `x ≠ 0` have the same modulus, then `x` is a regular `n`-gon. -/
theorem examples_isRegularPolygon_of_moduli {n : ℕ} (hn : 2 ≤ n) {g : ℕ → ℝ → ℝ}
    (hg : ∀ k, 1 ≤ k → k ≤ n - 1 → ∀ y, 0 ≤ y → 0 < g k y) {x : Fin n → ℂ} (hx : x ≠ 0)
    (hs : ∀ k, 1 ≤ k → k ≤ n - 1 → sys g k x = 0)
    (h : ∀ i j, Complex.normSq (x i) = Complex.normSq (x j)) : IsRegularPolygon x := by
  obtain ⟨i, hi⟩ := Function.ne_iff.1 hx
  have hp : ∀ k, 0 < k → k < n → ∑ j, x j ^ k = 0 := by
    intro k hk hkn
    have h1 := hs k hk (by omega)
    rw [sys, Finset.sum_congr rfl fun j _ => by rw [h j i], ← Finset.sum_mul] at h1
    exact (mul_eq_zero.1 h1).resolve_right
      (Complex.ofReal_ne_zero.2 (hg k hk (by omega) _ (Complex.normSq_nonneg _)).ne')
  exact isRegularPolygon_of_psum_eq_zero hn x (injective_of_psum_eq_zero (by omega) x ⟨i, hi⟩ hp) hp

/-- Supplement to Proposition 8.5(ii): the coordinates of the zero `x` do not all have the same modulus. -/
theorem exists_irregular_zero_of_bounded_degree_moduli {n : ℕ} (hn : 45 ≤ n) :
    ∃ (g : ℕ → Polynomial ℝ) (x : Fin n → ℂ),
    (∀ k, 1 ≤ k → k ≤ n - 1 → (∀ i, 0 ≤ (g k).coeff i) ∧ 0 < (g k).coeff 0 ∧ (g k).natDegree ≤ n - 1 - k) ∧
    (∃ i j, ‖x i‖ ≠ ‖x j‖) ∧ ∀ k, 1 ≤ k → k ≤ n - 1 → sys (fun k y => (g k).eval y) k x = 0 := by
  obtain ⟨g, x, hg, hx, hreg, hs⟩ := exists_irregular_zero_of_bounded_degree hn
  refine ⟨g, x, hg, ?_, hs⟩
  by_contra hcon
  push Not at hcon
  refine hreg (examples_isRegularPolygon_of_moduli (by omega) (fun k hk hkn y hy => ?_) hx hs fun i j => ?_)
  · obtain ⟨h0, h1, -⟩ := hg k hk hkn
    rw [Polynomial.eval_eq_sum_range]
    refine Finset.sum_pos' (fun i _ => mul_nonneg (h0 i) (pow_nonneg hy i)) ⟨0, by simp, ?_⟩
    rw [pow_zero, mul_one]
    exact h1
  · rw [Complex.normSq_eq_norm_sq, Complex.normSq_eq_norm_sq, hcon i j]

end NR
