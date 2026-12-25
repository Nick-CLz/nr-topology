# nr-topology

A topological / continuation approach to the Nikolov–Rafailov conjecture, written up as a paper draft.

**Conjecture.** Let n ≥ 3, H ≥ 0. If x_1, …, x_n ∈ ℂ (not all zero) and Σ_j (H + |z − x_j|²)^{n−1} is constant on
|z| = 1, then the x_j are the vertices of a regular n-gon centred at 0.

**Status: the conjecture is not proved here.** What the draft proves, for every n (see `notes/STATUS.md` for the
label of each claim and for what the independent referees found):

- rigidity of the two scaling limits of the problem (the limit at infinity and the limit of large shift);
- an exact transfer from H = 0 to every H ≥ 0 at the level of the pair kernel;
- compactness of the set of non-polygonal solutions, uniformly in H;
- the conjecture for all H ≥ (3/16)n³, and localisation of any counterexample at H = 0 to configurations with a
  point in the annulus ((3/4)n³)^{-1/2} < |x| < ((3/4)n³)^{1/2};
- for 3 ≤ n ≤ 7, the conjecture for every H ≥ 0 by the same method with an exact computer verification
  (these cases are also covered by results announced in two 2026 preprints);
- an index theorem (the (n−1)! labelled polygons carry the whole Euler number of the problem) and a structure
  theorem (the conjecture for all H, in the form allowing repeated points, is equivalent to the absence of
  *critical* non-polygonal solutions, i.e. solutions at which the differential of the system is not onto).

Open (the crux): positivity of the pair kernel at moderate radii for large n. Numerical evidence only.

## Layout

| Path | Content |
|------|---------|
| `paper/main.tex` | the paper (LaTeX, amsart) |
| `notes/STATUS.md` | current state, honest labels, next steps |
| `notes/BRIEF.md` | shared brief for research sub-agents |
| `code/` | numerics: `nrcore.py` (core, tested by `test_core.py`), experiments `scout_*.py`; checks of the explicit theorem `check_convex.py` (current proof), `check_explicit.py` (first proof); exact certificates `certify_convexity.py` |
| `code/attempts/`, `attempts/` | sub-agent scripts and reports |
| `code/referee/`, `referee/` | referee scripts and reports |
| `logs/` | outputs of checks; digests of interrupted runs |
| `reference/` | documents of the earlier project (background data) |
| `workflows/` | multi-agent orchestration scripts |

## Reproducing the checks

Python 3.12 with numpy, scipy, sympy, mpmath.

```bash
cd code && python3 test_core.py
```

```bash
cd code && python3 check_convex.py
```

```bash
cd code && python3 certify_convexity.py
```

```bash
cd code && python3 scout_regimes.py
```

```bash
cd code && python3 scout_global.py 19 100 606 607 608
```
