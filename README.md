# nr-topology

Another proof of the Nikolov–Rafailov conjecture for every n, stated also in topological form (the solutions are exactly the
zeros of a section of a vector bundle, and their number is its Euler number), with the exact range of shifts H for which this
holds, written up as a paper.

> **Read this first: the main theorem is not new.** The conjecture was proved by other people in December 2026, before this
> project: by V. Hornung (Zenodo record dated 10 December, with a Lean development), by the AFTD project (15 December, Lean), in an
> unsigned text in the repository `vinnor/proof-ledger` (15 December), and, in the most general form (all shifts H ≥ 0, all real
> exponents), by T. Khandhawit and N. Nikolov (Zenodo, 17 December). This project found its proof on 26 December 2026. The
> material it started from mentioned only two earlier partial preprints, and it learned of the complete proofs later the same
> day, from a literature check made by one of its own AI referees. **No priority is claimed.** What the paper offers is a
> different proof and some further results, listed below. Sources are in `notes/STATUS.md`, section 3.

**Theorem** (Khandhawit and Nikolov; for H = 0 also Hornung, AFTD, proof-ledger). Let n ≥ 2, H ≥ 0 and let
x_1, …, x_n ∈ ℂ, not all zero. Then Σ_j (H + |z − x_j|²)^{n−1} is constant on |z| = 1 if and only if the x_j are the
vertices of a regular n-gon centred at 0. For a real exponent p > n − 1 the sum is never constant. (H = 0 is the conjecture of
Nikolov and Rafailov, 2011; H ≥ 0 is Bosuwan's extension, 2020.)

**What the paper adds** (not found in the earlier texts; "not found" is not the same as "new"):

- Theorem 1.2: Σ (1 − |k|/n) φ(k²) e^{ikθ} ≥ 0 for every φ that is completely monotone up to order n−1 on (0, (n−1)²).
  For the powers φ(ν) = ((n−1)² − ν)^i this is a lemma of Khandhawit and Nikolov; the general statement, with finitely many
  derivatives, and its proof by Newton interpolation are different.
- Theorem 5.1 and Proposition 5.4: the polynomials to which everything reduces are sums of squares of Gegenbauer polynomials with
  an explicit formula for the coefficients (all real parameters λ ≥ 1), and they satisfy an explicit lower bound. (That these
  polynomials are nonnegative, for the integer parameters the conjecture needs, is already in the AFTD Lean files.)
- Theorem 1.3: the topology of the solution set. Modulo rotation and scaling the solutions are the (n−1)! nondegenerate zeros of a
  section of the bundle O(1) ⊕ … ⊕ O(n−1) over CP^{n−1}, all of index +1, and (n−1)! is the Euler number of the bundle.
  Consequences: a stability estimate for every n, uniform in H ≥ 0 (not explicit; Shmalo has explicit constants for n ≤ 18).
- Theorem 7.4: only the Fourier coefficients of orders 1, …, n−1 are needed; real exponents p ≥ n−1; negative shifts H > −1 as
  long as all summands stay nonnegative on the circle.
- Theorem 1.4: for n ≥ 3 the statement of the conjecture, with the shift H, holds **if and only if H ≥ −1**. For H < −1 there are
  explicit counterexamples. For −1 ≤ H < 0 and n ≤ 29 the proof uses positive definite Toeplitz matrices and, for 5 ≤ n ≤ 29, a
  computation in exact integer arithmetic. For n ≥ 30 it is a written proof without computer (Sections 9.3–9.5): Poisson summation
  and an integrating factor, following the proof of Lemma 3 of Khandhawit and Nikolov, applied to products of interpolated
  logarithmic derivatives, plus differential inequalities in the spectral parameter and one elementary inequality.
- Theorem 1.5: the topological form for the full range. For every H ≥ −1 the section has exactly (n−1)! zeros, the labelled
  regular n-gons, each nondegenerate of index +1, and the stability estimate holds with a constant that depends only on n. For
  H < −1 there are radii at which the section has further zeros. So "number of zeros = Euler number at every radius" holds
  exactly for H ≥ −1.

**What "topological form" does and does not mean.** The proof for every n is analytic: it shows that a certain kernel is
positive. The topological statements are derived from it. The Euler number alone cannot prove the conjecture, because the
section is not holomorphic and topology does not exclude extra zeros whose indices cancel (for H < −1 extra zeros really
occur). A proof by topology alone is not known to us: OPEN.

**Status.** Complete written argument in `paper/main.tex`. The proofs of Theorems 1.1–1.3 do not use a computer, and neither do
those of Theorems 1.4 and 1.5 for n ≤ 4 and n ≥ 30. The proofs were found, written and checked by an AI system (Claude).
Independent AI runs examined them (details and honest labels in `notes/STATUS.md`): eight on the first write-up, six on the
argument for negative shifts, and referee rounds on the paper itself; one of them found the earlier proofs listed above.
**No human expert has checked anything here**, the LaTeX file has never been compiled with TeX, and nothing has been
submitted or published. Treat it as an unrefereed manuscript.

## The proof in five lines

1. Fourier series turn the hypothesis into Σ_j f_k(|x_j|) e^{ik arg x_j} = 0 for 1 ≤ k ≤ n−1 (Bosuwan–Ruengrot 2017, Bosuwan 2020).
2. The paired Fejér test (Shmalo; Khandhawit; also the starting point of Khandhawit–Nikolov): it is enough that one explicit
   kernel V(r, s, θ) is positive for r ≠ s.
3. For two fixed radii, the logarithm of the quotient of the normalized radial functions is a function of k² whose derivatives
   alternate in sign (a Wronskian argument; a case of theorems of Hartman, 1976 and 1979).
4. For every completely monotone φ on (0, (n−1)²) the sum Σ (1 − |k|/n) φ(k²) e^{ikθ} is ≥ 0. By Newton interpolation at
   the squares this reduces to the polynomials Σ (n−|k|) C(m−|k|, j) C(m+|k|, j) e^{ikθ}, m = n−1 (the same reduction is in the
   AFTD Lean files).
5. Those polynomials are nonnegative: they are sums of squares of Gegenbauer polynomials with explicit nonnegative coefficients
   (Clausen, Whipple), and there is also a half-page elementary proof by an integrating factor.

For −1 ≤ H < 0 step 3 breaks down (the radial functions belong to two different solutions of the differential equation), and
Section 9 of the paper replaces steps 3–5 by the arguments described under Theorem 1.4 above.

## Layout

| Path | Content |
|------|---------|
| `paper/main.tex` | the paper (LaTeX, amsart) — reference version |
| `paper/main.pdf`, `paper/main.html` | reading copy, typeset without TeX by `code/make_pdf.sh` |
| `paper/superseded/partial-results.tex` | the earlier draft with partial results (before the proof was found) |
| `code/check_proof.py` | checks of every displayed identity and inequality of the paper; logs in `logs/check_proof/` |
| `code/check_latex.py`, `code/render_paper.js` | static LaTeX checks; strict parsing of all formulas |
| `code/discovery/` | scripts from the search for the proof |
| `code/referee/`, `referee/` | scripts and reports of the independent AI referees and verifiers (which round is which: `notes/STATUS.md`, section 6) |
| `notes/NEGATIVE-SHIFTS-handoff.md`, `notes/negative-shifts-wip/` | working notes for Section 9 (superseded by the paper) |
| `notes/STATUS.md` | current state with honest labels, prior work with sources; `notes/PROOF-all-n.md` is the first write-up of the proof |
| other files in `code/`, `logs/`, `attempts/`, `workflows/`, `notes/BRIEF.md` | history of the project (partly superseded) |
| `reference/` | documents of the earlier project (background data) |

## Reproducing the checks

Python 3.12 with mpmath, sympy, numpy and scipy. Each part takes about a minute or less (`shiftode`: about two minutes).
The last five parts belong to Section 9 (negative shifts and the topological form).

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
python3 code/check_proof.py shifts
```

```bash
python3 code/check_proof.py shiftexact
```

```bash
python3 code/check_proof.py shiftode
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
