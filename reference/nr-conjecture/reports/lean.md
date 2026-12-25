# Lean 4 / Mathlib formalization — report

No gap or error found in the README brief. One remark: the brief lists n = 3 only implicitly (inside the
"n <= 18" / "n <= 606" preprint results). It is now MACHINE-CHECKED here, including the shift H >= 0, by an
elementary argument (see section 3d).

## 1. Infrastructure (what worked, what was refused)

Project: `/home/claude/nr-conjecture/lean` (Lake project `NRConjecture`, Lean `v4.37.1`, Mathlib tag `v4.37.1`,
commit 58f6e1ab, pinned in `lake-manifest.json`).

| Step | Result |
|---|---|
| elan installer from raw.githubusercontent.com | OK |
| elan toolchain download (`release.lean-lang.org`) | REFUSED by proxy (403, host not allowed) |
| Lean 4.37.1 release tarball from `github.com/leanprover/lean4/releases` (the official GitHub release of the same toolchain) | OK; unpacked to `/root/lean-dl/lean-4.37.1-linux` and registered with `elan toolchain link` |
| `lake update` via Reservoir (`reservoir.lean-lang.org`) | REFUSED (403). Replaced by a plain `git = "https://github.com/leanprover-community/mathlib4"` requirement — OK |
| `lake exe cache get` (`cache.mathlib.org`) | REFUSED (403). No prebuilt Mathlib. Partial downloads removed (`/root/.cache/mathlib` deleted) |
| Mathlib built from source, only the ~1420 modules actually imported | OK, about 2 hours on 2 cores, 0 errors |

No refused host was worked around; only github.com / raw.githubusercontent.com were used. Lake still makes a
few harmless refused calls to reservoir.lean-lang.org during builds.
Because the full Mathlib is NOT built, only the imports in `NRConjecture/Deps.lean` are available
(Newton identities, Vieta, primitive roots, `Complex` basics, ring/linarith/linear_combination/positivity).
Anything analytic (`Complex.exp`, norms, `IsAlgClosed ℂ`, integrals) would need a further multi-hour build.
The statement was therefore phrased with `Complex.normSq` (= |w|^2), which needs no analysis.

Disk: `.lake` 2.4 GB, toolchain 3.3 GB; 55 GB free. No process left running.

Rebuild / check: `cd /home/claude/nr-conjecture/lean && PATH=$HOME/.elan/bin:$PATH lake build`
(a few seconds now that Mathlib is built). `NRConjecture/Audit.lean` prints the axioms of every theorem.

## 2. Definitions (file `NRConjecture/Defs.lean`)

- `potential n H x z : ℝ := ∑ j, (H + Complex.normSq (z - x j)) ^ (n - 1)` for `x : Fin n → ℂ`.
- `ConstOnCircle n H x := ∃ c, ∀ z, Complex.normSq z = 1 → potential n H x z = c`.
- `IsRegularPolygon x := Function.Injective x ∧ ∃ a ≠ 0, ∀ j, x j ^ n = a`
  (n distinct n-th roots of one nonzero number = vertices of a regular n-gon centred at 0).
- `Conjecture n := ∀ x, Injective x → ConstOnCircle n 0 x → IsRegularPolygon x`.
- `ShiftedConjecture n := ∀ H ≥ 0, ∀ x, Injective x → ConstOnCircle n H x → IsRegularPolygon x`.

## 3. Status of every statement

All items marked MACHINE-CHECKED compile with no `sorry`; `#print axioms` shows only
`propext, Classical.choice, Quot.sound` (checked in `Audit.lean`). A negative test (corrupting one certificate)
was rejected by Lean, so the checks are live.

### a. Statement of the conjecture — compiles WITH `sorry` (file `Open.lean`) — status CONJECTURED
- `NR.nikolov_rafailov (n) (hn : 3 ≤ n) : Conjecture n` — `sorry`.
- `NR.nikolov_rafailov_shifted (n) (hn : 3 ≤ n) : ShiftedConjecture n` — `sorry`.
- `NR.constOnCircle_iff_isRegularPolygon` (the "iff" form) — compiles but depends on the `sorry` above.
- `NR.ShiftedConjecture.conjecture : ShiftedConjecture n → Conjecture n` — MACHINE-CHECKED (trivial).

### b. Converse — MACHINE-CHECKED, all n, all real H (files `PowerSums.lean`, `Converse.lean`)
- `NR.primitiveRoot_pow_sum`: ζ primitive n-th root in any integral domain, n ∤ k ⟹ ∑_{j<n} ζ^(jk) = 0.
- `NR.IsRegularPolygon.psum_eq_zero`: regular n-gon ⟹ ∑_j x_j^k = 0 for 0 < k < n.
- `NR.mid_coeff`: the X^m coefficient of (αX² + AX + β)^m depends only on αβ and A (β ≠ 0).
- `NR.IsRegularPolygon.constOnCircle`: **regular n-gon centred at 0 ⟹ ∑_j (H + |z - x_j|²)^(n-1) is constant
  on |z| = 1**, for every n and every real H.

### c. Lemma L1, algebraic core — MACHINE-CHECKED (file `PowerSums.lean`)
- `NR.prod_X_sub_C_of_psum_eq_zero`: n ≥ 1, p_1 = … = p_{n-1} = 0 ⟹ ∃ a, ∏_j (X - x_j) = X^n - a
  (Mathlib Newton identity `MvPolynomial.mul_esymm_eq_sum` + Vieta).
- `NR.isRegularPolygon_of_psum_eq_zero`: n ≥ 2, distinct points, p_1 = … = p_{n-1} = 0 ⟹ regular n-gon.
- `NR.isRegularPolygon_iff_psum`: for n ≥ 2, regular n-gon ⇔ distinct ∧ p_1 = … = p_{n-1} = 0.
  CAUTION (unchanged from the brief): this is the limiting system H → ∞ only; nothing about large finite H
  is formalized.

### d. Case n = 3 — MACHINE-CHECKED in full, with shift H ≥ 0 (file `N3.lean`)
- `NR.shiftedConjecture_three : ShiftedConjecture 3` and `NR.conjecture_three : Conjecture 3`.
- Proof (elementary, also valid as a human proof; in fact it only uses H > -1):
  1. Evaluating the potential at z = 1, -1, i, -i, (3+4i)/5 gives exactly
     U := ∑ (H+1+|x_j|²) x_j = 0 and V := ∑ x_j² = 0 (`linear_combination` certificates).
  2. With w_j = H+1+|x_j|² > 0, eliminate x_3: (w_3²+w_1²) x_1² + 2 w_1 w_2 x_1 x_2 + (w_3²+w_2²) x_2² = 0,
     a real positive-definite binary form. `NR.quad_key`: this forces (w_3²+w_1²)|x_1|² = (w_3²+w_2²)|x_2|².
  3. That factors as (|x_1|²-|x_2|²)·(positive) = 0, so |x_1| = |x_2| (`NR.pair_modulus_eq`); same for (1,3).
  4. Equal moduli turn U = 0 into ∑ x_j = 0; with V = 0, Lemma L1 gives a regular triangle.
- The polynomial identities were pre-checked in `code/lean_certificates.py` (sympy), then checked by Lean.
- Note for the other researchers: step 2–3 is a "pairwise elimination + positive-definite form" argument.
  It is specific to n = 3 (one elimination leaves two points); no claim is made that it generalizes.

### Uncompiled
Nothing. Every Lean file in the project compiles.

## 4. Not formalized (honest list)
- The conjecture for any n ≥ 4 (CONJECTURED; `sorry`).
- The Fourier-coefficient system E_k / G_k for general n, Lemma L2 (infinitesimal rigidity), the preprint results
  (n ≤ 18, n ≤ 606, points-in-disc cases). None of these is machine-checked here.
- The parametrization x_j = c·ζ^j of a regular polygon by a primitive root (not needed; the definition via
  "n distinct n-th roots of a ≠ 0" was used instead).
