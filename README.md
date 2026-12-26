# nr-topology

Another proof of the Nikolov–Rafailov conjecture for every n, together with the topology of its solution set, written up as a paper.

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
  section of a vector bundle with Euler number (n−1)!. Consequences: a stability estimate for every n, uniform in H ≥ 0 (not
  explicit; Shmalo has explicit constants for n ≤ 18), and rigidity for slightly negative H.
- Theorem 7.3: only the Fourier coefficients of orders 1, …, n−1 are needed; real exponents p ≥ n−1; negative shifts H > −1 as
  long as all summands stay nonnegative on the circle.
- Section 9.1: the statement is false for every H < −1 (n ≥ 3), and true for all H ≥ −1 if n ≤ 29 (computer-assisted for
  5 ≤ n ≤ 29, exact integer arithmetic). For n ≥ 30 and −1 ≤ H < 0 it is open; numerics say yes.

**Status.** Complete written argument in `paper/main.tex`; the proofs of Theorems 1.1–1.3 do not use a computer. The proofs were
found, written and checked by an AI system (Claude). Eight independent AI referee runs examined the proof and found no
mathematical error; one of them found the earlier proofs listed above. **No human expert has checked anything here**, and
nothing has been submitted or published. Treat it as an unrefereed manuscript.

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

## Layout

| Path | Content |
|------|---------|
| `paper/main.tex` | the paper (LaTeX, amsart) — reference version |
| `paper/main.pdf`, `paper/main.html` | reading copy, typeset without TeX by `code/make_pdf.sh` |
| `paper/superseded/partial-results.tex` | the earlier draft with partial results (before the proof was found) |
| `code/check_proof.py` | checks of every displayed identity and inequality of the paper; logs in `logs/check_proof/` |
| `code/check_latex.py`, `code/render_paper.js` | static LaTeX checks; strict parsing of all formulas |
| `code/discovery/` | scripts from the search for the proof |
| `code/referee/`, `referee/` | scripts and reports of the independent AI referees |
| `notes/STATUS.md` | current state with honest labels, prior work with sources; `notes/PROOF-all-n.md` is the first write-up of the proof |
| other files in `code/`, `logs/`, `attempts/`, `workflows/`, `notes/BRIEF.md` | history of the project (partly superseded) |
| `reference/` | documents of the earlier project (background data) |

## Reproducing the checks

Python 3.12 with mpmath and sympy. Each part takes about a minute or less.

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
