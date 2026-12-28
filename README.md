# nr-topology

Another proof of the Nikolov–Rafailov conjecture for every n, stated also in topological form (the solutions are exactly the
zeros of a section of a vector bundle, and their number is its Euler number), with the exact range of shifts H for which
this holds and an answer to the question how much topology alone can prove, written up as a paper.

> **Read this first: the main theorem is not new.** The conjecture was proved by other people in December 2026, before this
> project: by V. Hornung (public since 9 December, H = 0, with a Lean development), in notes in the repository
> `FlareZ123/sniper` (dated 11 and 12 December, all shifts H ≥ 0; one of the notes allows repeated points, another one shows that
> nonintegral exponents cannot occur; by their own account these two have not been reviewed independently), by the AFTD
> project (15 December, H = 0, Lean), in an unsigned text in the repository `vinnor/proof-ledger` (15 December, H = 0,
> distinct points), and, for all shifts H ≥ 0 and all real exponents, by T. Khandhawit and N. Nikolov (Zenodo, 17 December).
> This project found its proof on 26 December 2026. The material it started from mentioned only two earlier partial
> preprints, and it learned of the complete proofs afterwards, from literature checks made by its own AI referees (of most
> of them later the same day, of the sniper notes on 27 December). **No priority is claimed.** What the paper offers is
> another proof (its main steps are different from those of Khandhawit and Nikolov, but close to those in the AFTD Lean
> files, which this project did not know when it found this proof; a shorter proof, which is even closer to the AFTD files,
> was found on 27 and 28 December, when these texts were known) and some further results, listed below. Sources are in
> `notes/STATUS.md`, section 3.

**Theorem** (Khandhawit and Nikolov; see also the sniper notes; the first statement for H = 0 also Hornung and AFTD, for
distinct points proof-ledger). Let n ≥ 2, H ≥ 0 and let x_1, …, x_n ∈ ℂ, not all zero. Then Σ_j (H + |z − x_j|²)^{n−1} is
constant on |z| = 1 if and only if the x_j are the vertices of a regular n-gon centred at 0. For a real exponent p > n − 1
the sum is never constant. (H = 0 is the conjecture of Nikolov and Rafailov, 2011; H ≥ 0 is Bosuwan's extension, 2020.)

**What the paper adds** (not found in the earlier texts; "not found" is not the same as "new"):

- Theorem 1.2: Σ (1 − |k|/n) φ(k²) e^{ikθ} ≥ 0 for every φ that is continuous on [0, (n−1)²] and completely monotone up to
  order n−1 on (0, (n−1)²). For the powers φ(ν) = ((n−1)² − ν)^i this is a lemma of Khandhawit and Nikolov (for i ≥ 2 also
  in the sniper notes and in proof-ledger), and a discrete form of the statement follows from two lemmas in the AFTD Lean
  files. Only the formulation with finitely many derivatives was not found elsewhere.
- Theorem 5.1 and Proposition 5.4: the polynomials to which Theorem 1.2 reduces are written as sums of squares of Gegenbauer
  polynomials; the additions are an explicit formula for the coefficients (a terminating sum of positive terms, for all real
  parameters λ > 1) and an explicit lower bound for these polynomials, also for λ > 1. (For the integer parameters the
  conjecture needs, the nonnegativity of the polynomials is already in the AFTD Lean files and, as far as we can tell, it is
  proved there with the same squares.)
- Theorem 1.3: the topology of the solution set. For every H ≥ 0 and every value of the norm the solutions, modulo rotation,
  are the (n−1)! nondegenerate zeros of a section of the bundle O(1) ⊕ … ⊕ O(n−1) over CP^{n−1}, all of index +1, and (n−1)!
  is the Euler number of the bundle. (For H = 0, that the regular n-gons are nondegenerate is already in
  `jacksundaynature/lts-stopped-targets`, and it is stated in the sniper notes.) Consequences: a stability estimate for
  every n, uniform in H ≥ 0 (not explicit; Shmalo has explicit constants for n ≤ 18, and for every n under a condition on
  the norms; for H = 0 the sniper notes have an estimate with a square root for points in an annulus).
- Theorem 7.4: only the Fourier coefficients of orders 1, …, n−1 are needed; real exponents p ≥ n−1; negative shifts H > −1
  as long as all summands stay nonnegative on the circle. (For integer exponents the argument of the sniper notes also uses
  only these coefficients, and the hypotheses of one of these notes admit such shifts, although negative shifts are not
  mentioned there. Only the case of real exponents was not found.)
- Theorem 1.4: for n ≥ 3 the statement of the conjecture, with the shift H, holds **if and only if H ≥ −1**. For H < −1
  there are explicit counterexamples. For −1 ≤ H < 0 and n ≤ 8 it is enough that the radial functions are polynomials with
  nonnegative coefficients and bounded degrees (Remark 8.8). For n ≥ 9 the logarithmic derivatives of the radial functions are
  compared with a simple algebraic function, and the positivity of the kernel is deduced from this by Poisson summation and an
  integrating factor, the method by which Khandhawit and Nikolov prove their Lemma 3 (Sections 9.1–9.4). No computation by
  machine is needed.
- Theorem 1.5: the topological form for the full range, for n ≥ 3. For every H ≥ −1 the section has exactly (n−1)! zeros,
  the labelled regular n-gons, each nondegenerate of index +1, and the stability estimate holds with a constant that depends
  only on n. For H < −1 there are radii at which the section has further zeros. So "number of zeros = Euler number at every
  radius" holds exactly for H ≥ −1.
- Theorem 1.6: how much topology alone can prove. Replace the radial functions of the problem by arbitrary nondecreasing C¹
  functions g_k that are positive on (0, ∞), that is, look at the systems Σ_j x_j^k g_k(|x_j|²) = 0, 1 ≤ k ≤ n−1. They have
  the same symmetry, the same bundle and Euler number, and the regular n-gons are nondegenerate zeros of index +1. For n ≤ 4
  the regular n-gons are always the only nonzero solutions. For every n ≥ 5 there are such systems, even with polynomials
  g_k with nonnegative coefficients, that have further solutions. (Related, in the sniper notes: the nonzero coordinates of
  such a further solution have at least three different moduli. For n = 3 and n = 4 elementary proofs of the conjecture
  itself were known.)
- Proposition 8.5: the same question when the degrees of the polynomials are bounded as in the conjecture (deg g_k ≤ n−1−k).
  For n ≤ 10 there are no further solutions (by a refinement of the paired Fejér test, Lemma 8.6; by hand for n ≤ 8, with a
  short exact computation for n = 9 and 10); for every n ≥ 45 there are systems with further solutions (a reduction by hand
  to finitely many explicit vectors, which are verified in exact integer arithmetic). For 11 ≤ n ≤ 44 we do not know.
  (The comparison of chords used in the proof, Lemma 8.7, is a case of Schur's comparison theorem.)

**What "topological form" does and does not mean.** The proof for every n is analytic: it shows that a certain kernel is
positive. The topological statements are derived from it. The conjecture can also be *stated* topologically: it holds on a
sphere ‖x‖ = ρ if all zeros of the section there are nondegenerate of index +1 (Remark 10.4). But for n ≥ 5 it cannot be
*proved* by topology alone, not even together with the monotonicity of the radial functions: the section is not holomorphic,
so topology does not exclude extra zeros whose indices cancel, and by Theorem 1.6 there are, for every n ≥ 5, systems with
the same symmetry, the same bundle and increasing radial functions that have extra zeros. For n ≤ 4 the monotonicity is
enough, and for n = 3 there is also a short proof by the theorem of Poincaré and Hopf (Remark 8.9). Together with the facts that
the g_k are polynomials with nonnegative coefficients and that deg g_k ≤ n−1−k, these properties are enough for n ≤ 10 (by a
refined version of the paired test) and still not enough for n ≥ 45; for 11 ≤ n ≤ 44 we do not know (Proposition 8.5). What
remains OPEN: a proof for all n that uses topology and more special properties of the radial functions, but not the positivity of
the kernel.

**Status.** Complete written argument in `paper/main.tex`. The proofs of Theorems 1.1–1.6 do not use a computer; Proposition 8.5
uses a computation in exact arithmetic for n = 9, n = 10 and n ≥ 45 (the theorems need it for n ≤ 8 only). The proofs were found,
written and checked by an AI system (Claude).

**Checked with Lean.** All theorems of the introduction (1.1–1.6), for every n, real exponents included, and Proposition 8.5 are
proved in the proof assistant Lean 4 (folder `lean/`; every step is checked mechanically, without gaps and without additional
axioms, and a second, independent checker accepts the proofs). The file `lean/NRConjecture/Literal.lean` states these results with
the notions of Lean's library Mathlib only, so that one can compare them with the paper without reading any definition of this
project. Not covered: the vector bundle and its Euler number as objects (their consequences are covered: the zeros, their number
(n−1)!, nondegeneracy, sign), Section 5, Section 6 (a discrete form is covered), three auxiliary lemmas, the hypergeometric series
in Lemma 2.1 and most of the remarks. The exact list is in `lean/README.md`.

Independent AI runs examined the text (details and honest labels in `notes/STATUS.md`): eight on the first write-up, six on the
argument for negative shifts, referee rounds on the paper itself, checkers of Theorem 1.6 and Proposition 8.5, and thirteen on
the shorter proofs, the whole paper, the Lean statements, the notes and the last changes; two of
them (A7 and R13) found the earlier proofs listed above. **No human expert has checked anything here**, neither the paper nor the
statements in the Lean files; the LaTeX file has never been compiled with TeX, and the paper has not been submitted anywhere; it is
available only in this repository. Treat it as an unrefereed manuscript.

## The proof in five lines

1. Fourier series turn the hypothesis into Σ_j f_k(|x_j|) e^{ik arg x_j} = 0 for 1 ≤ k ≤ n−1 (Bosuwan–Ruengrot 2017, Bosuwan
   2020).
2. The paired Fejér test (Khandhawit; in a directed form `mxym/math` and Shmalo; also the starting point of
   Khandhawit–Nikolov): it is enough that one explicit kernel V(r, s, θ) is positive for r ≠ s.
3. For two fixed radii, the logarithm of the quotient of the normalized radial functions is a function of k² whose
   derivatives alternate in sign (a Wronskian argument; a case of theorems of Hartman, 1976 and 1979).
4. For every φ that is continuous on [0, (n−1)²] and completely monotone up to order n−1 inside, the sum Σ (1 − |k|/n) φ(k²)
   e^{ikθ} is ≥ 0. By Newton interpolation at the squares this reduces to the polynomials Σ (n−|k|) C(m−|k|, j) C(m+|k|, j)
   e^{ikθ}, m = n−1 (the same reduction is in the AFTD Lean files).
5. Those polynomials are nonnegative: they are sums of squares of Gegenbauer polynomials with explicit nonnegative
   coefficients (Clausen, Whipple; as far as we can tell, the AFTD Lean files use the same squares), and there is also a
   short elementary proof by an integrating factor, an idea taken from the proof of Lemma 3 of Khandhawit and Nikolov.

For −1 ≤ H < 0 step 3 breaks down (the radial functions belong to two different families of solutions of the differential
equation). For n ≤ 8 a refined paired test is used instead, which needs only that the radial functions are polynomials with
nonnegative coefficients and bounded degrees (Remark 8.8). For n ≥ 9 Section 9 of the paper replaces steps 3–5 by the comparison
and the Fourier-analytic argument described under Theorem 1.4 above.

Section 7.1 of the paper contains a shorter version of steps 3–5, found while the proof was prepared for Lean: divided differences
instead of derivatives (as in the AFTD Lean files), for the exponent n − 1 a recursion in the exponent instead of the differential
equation, and a look at the minimum of the polynomials of step 5.

## Layout

| Path | Content |
|------|---------|
| `paper/main.tex` | the paper (LaTeX, amsart) — reference version |
| `paper/main.pdf`, `paper/main.html` | reading copy, typeset without TeX by `code/make_pdf.sh`; it contains parts of KaTeX, see `paper/THIRD-PARTY-NOTICES.md` |
| `paper/superseded/` | the earlier draft with partial results (before the proof was found); the draft of Theorem 1.6 that round L checked |
| `lean/` | proofs of most of the results in Lean 4; start with `lean/README.md` |
| `code/check_proof.py`, `code/run_all_checks.sh` | checks of the displayed identities (directly or through their consequences) and of the main inequalities of the paper; logs in `logs/check_proof/` |
| `code/degree_examples.json` | the vectors for Proposition 8.5(ii); `code/attempts/degree-bound/` contains the search for them |
| `code/check_latex.py`, `code/render_paper.js`, `code/check_layout.py` | static LaTeX checks; strict parsing of all formulas; search for over-wide formulas and stretched lines in the reading copy |
| `code/discovery/` | scripts from the search for the proof |
| `code/referee/`, `referee/` | scripts and reports of the independent AI referees and verifiers (which round is which: `notes/STATUS.md`, section 6) |
| `notes/NEGATIVE-SHIFTS-handoff.md`, `notes/negative-shifts-wip/` | working notes for the first proof of Theorem 1.4 (superseded by the paper) |
| `notes/STATUS.md` | current state with honest labels, prior work with sources; `notes/PROOF-all-n.md` is the first write-up of the proof |
| other files in `code/` (also `code/attempts/`) and `logs/`, `workflows/`, `notes/BRIEF.md` | history of the project (partly superseded) |
| `reference/` | documents of the earlier project (background data) |

## Reproducing the checks

The Lean proofs (see `lean/README.md` for the installation):

```bash
cd lean && lake build
```

The other checks: Python 3.12 with mpmath, sympy, numpy and scipy. All parts at once (about two minutes, up to seven processes, logs in
`logs/check_proof/`):

```bash
sh code/run_all_checks.sh
```

Single parts take about a minute or less. `short` belongs to Section 7.1, `negative` and the parts from `shiftkappa` to
`shifttopology` to Section 9 (negative shifts and the topological form), `limits` to Theorem 1.6 and the remarks in Section 8.4,
`refined` and `degrees` to the two parts of Proposition 8.5.

```bash
python3 code/check_proof.py squares
```

```bash
python3 code/check_proof.py elementary
```

```bash
python3 code/check_proof.py newton
```

```bash
python3 code/check_proof.py monotone
```

```bash
python3 code/check_proof.py kernel
```

```bash
python3 code/check_proof.py second
```

```bash
python3 code/check_proof.py topology
```

```bash
python3 code/check_proof.py large
```

```bash
python3 code/check_proof.py negative
```

```bash
python3 code/check_proof.py short
```

```bash
python3 code/check_proof.py shiftkappa
```

```bash
python3 code/check_proof.py shiftproducts
```

```bash
python3 code/check_proof.py shiftkernel
```

```bash
python3 code/check_proof.py shifttopology
```

```bash
python3 code/check_proof.py limits
```

```bash
python3 code/check_proof.py refined
```

```bash
python3 code/check_proof.py degrees
```

## Author and licence

Author of the paper: Nitipon Chattrakul. The proofs, the programs and the texts were made by an AI system (Claude, by Anthropic) at
the author's request; the last section of the paper describes how.

- Programs, Lean files and everything that is not named below: Apache License 2.0 (`LICENSE`).
- Texts (`paper/`, `notes/`, `referee/` and the README files): CC BY 4.0 (`paper/LICENSE.md`).
- Not covered by these licences: `reference/` (documents of an earlier project) and the parts of KaTeX in the reading copy, which
  have their own licences (`paper/THIRD-PARTY-NOTICES.md`).
