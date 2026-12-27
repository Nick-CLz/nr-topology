module

public import NRConjecture.KernelTen1
public import NRConjecture.KernelTen2
public import NRConjecture.KernelTen3
public import NRConjecture.KernelTen4

@[expose] public section

/-!
# `KernelPos 10 v10`

The interval `-1 ≤ cos θ ≤ 1` is divided into 16 parts.
-/

open Finset ComplexConjugate

namespace NR.Finite

theorem kernelPos_ten : KernelPos 10 v10 := by
  refine kernelPos_ten_of fun T c h => ?_
  have l : -1 ≤ c := by have := (h.bd 1).1; rwa [h.h1] at this
  have u : c ≤ 1 := by have := (h.bd 1).2; rwa [h.h1] at this
  rcases le_total c (-93/100) with g1 | g1
  · exact ten_cell1 h l g1
  rcases le_total c (-87/100) with g2 | g2
  · exact ten_cell2 h g1 g2
  rcases le_total c (-4/5) with g3 | g3
  · rcases le_total 0 (T 3) with s | s
    · exact ten_cell3_1 h g2 g3 s
    · exact ten_cell3_2 h g2 g3 s
  rcases le_total c (-73/100) with g4 | g4
  · exact ten_cell4 h g3 g4
  rcases le_total c (-16/25) with g5 | g5
  · rcases le_total 0 (T 2) with s | s
    · exact ten_cell5_1 h g4 g5 s
    · exact ten_cell5_2 h g4 g5 s
  rcases le_total c (-11/20) with g6 | g6
  · exact ten_cell6 h g5 g6
  rcases le_total c (-13/25) with g7 | g7
  · exact ten_cell7 h g6 g7
  rcases le_total c (-47/100) with g8 | g8
  · exact ten_cell8 h g7 g8
  rcases le_total c (-2/5) with g9 | g9
  · exact ten_cell9 h g8 g9
  rcases le_total c (-33/100) with g10 | g10
  · rcases le_total 0 (T 4) with s | s
    · exact ten_cell10_1 h g9 g10 s
    · exact ten_cell10_2 h g9 g10 s
  rcases le_total c (-1/4) with g11 | g11
  · exact ten_cell11 h g10 g11
  rcases le_total c (-3/20) with g12 | g12
  · exact ten_cell12 h g11 g12
  rcases le_total c (-2/25) with g13 | g13
  · exact ten_cell13 h g12 g13
  rcases le_total c (3/20) with g14 | g14
  · rcases le_total 0 (T 1) with s | s <;> rcases le_total 0 (T 3) with s2 | s2
    · exact ten_cell14_1 h g13 g14 s s2
    · exact ten_cell14_2 h g13 g14 s s2
    · exact ten_cell14_3 h g13 g14 s s2
    · exact ten_cell14_4 h g13 g14 s s2
  rcases le_total c (11/50) with g15 | g15
  · exact ten_cell15 h g14 g15
  exact ten_cell16 h g15 u

end NR.Finite
