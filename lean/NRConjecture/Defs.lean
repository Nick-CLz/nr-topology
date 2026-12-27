module

public import NRConjecture.Deps

@[expose] public section

/-!
# Nikolov–Rafailov conjecture: definitions

`Complex.normSq w = |w|^2`, so no analysis (square roots, norms) is needed to state the problem.
-/

open Finset

namespace NR

/-- `potential n H x z = ∑_j (H + |z - x_j|^2)^(n-1)`. -/
noncomputable def potential (n : ℕ) (H : ℝ) (x : Fin n → ℂ) (z : ℂ) : ℝ :=
  ∑ j, (H + Complex.normSq (z - x j)) ^ (n - 1)

/-- The potential is constant on the unit circle `|z|^2 = 1`. -/
def ConstOnCircle (n : ℕ) (H : ℝ) (x : Fin n → ℂ) : Prop :=
  ∃ c : ℝ, ∀ z : ℂ, Complex.normSq z = 1 → potential n H x z = c

/-- `x_1, …, x_n` are the vertices of a regular `n`-gon centred at `0`:
they are `n` distinct `n`-th roots of one nonzero complex number `a`. -/
def IsRegularPolygon {n : ℕ} (x : Fin n → ℂ) : Prop :=
  Function.Injective x ∧ ∃ a : ℂ, a ≠ 0 ∧ ∀ j, x j ^ n = a

/-- Nikolov–Rafailov conjecture for a given `n` (the conjecture is this for all `n ≥ 3`). -/
def Conjecture (n : ℕ) : Prop :=
  ∀ x : Fin n → ℂ, Function.Injective x → ConstOnCircle n 0 x → IsRegularPolygon x

/-- Shifted version (Bosuwan): the same with `(H + |z - x_j|^2)^(n-1)` for every `H ≥ 0`. -/
def ShiftedConjecture (n : ℕ) : Prop :=
  ∀ H : ℝ, 0 ≤ H → ∀ x : Fin n → ℂ, Function.Injective x → ConstOnCircle n H x →
    IsRegularPolygon x

/-- The shifted version contains the original one (`H = 0`). -/
theorem ShiftedConjecture.conjecture {n : ℕ} (h : ShiftedConjecture n) : Conjecture n :=
  fun x hinj hc => h 0 le_rfl x hinj hc

end NR
