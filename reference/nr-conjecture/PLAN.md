# Project plan — Nikolov–Rafailov conjecture for all n

Goal: prove the conjecture for every n >= 3, or the strongest honest partial result. Nothing counts as proved
without a full written argument or a machine check (Lean with no `sorry`, or exact arithmetic).

## Status board (24 Dec 2026, end of round 1)
| Item | State |
|---|---|
| Fourier equations E_k, G_k | PROVED, machine-checked n = 3..7 |
| Converse (regular n-gon gives a constant sum), all n, all real H | MACHINE-CHECKED in Lean |
| Power sums p_1..p_{n-1} = 0 iff regular n-gon | MACHINE-CHECKED in Lean |
| Conjecture for n = 3, with shift H >= 0 | MACHINE-CHECKED in Lean (new elementary proof) |
| L2: rigidity at the polygon, all n, r > 0, H >= 0 | PROVED, exact check n = 3..8 (reports/L1-L2-note.md) |
| L1: small configurations (max|x_j| <= c_0 sqrt(1+H)) are polygons | PROVED, non-effective constant |
| Lemma 1: no partial escape to infinity; limits satisfy S_inf, nonzero and distinct | PROVED (reports/new-ideas.md) |
| Theorem 4: a priori bound on non-polygon solutions | PROVED conditional on S_inf rigidity |
| S_inf rigidity: z^(n-1) orthogonal for the counting measure on n points implies regular n-gon | OPEN; numerical evidence n = 3..8 |
| Why the preprints stop at 18 / 606 | UNDERSTOOD (reports/preprints.md) |
| Paired inequality V > 0 for n >= 607 | OPEN; numerical evidence at n = 607, 1000 |
| Counterexample hunt n = 4..8, 12 200 starts, mostly outside the circle | none found; no coincident-point solutions |
| Statement false for H < -1 | VERIFIED to 50 digits (explicit 4-point example at H = -3/2) |
| Weighted family: (n-1)! solutions per weight vector | NUMERICAL EVIDENCE n = 4, 5 (degree-count lead) |
| Exclusion of fold-born solutions | OPEN (crux) |
| Conjecture for n >= 4 in Lean | `sorry` |

## Workstreams and the loop
Each round: (1) every workstream writes reports/<topic>.md with claims labelled PROVED / MACHINE-CHECKED /
NUMERICAL EVIDENCE / CONJECTURED / FAILED; (2) a referee re-derives every PROVED claim independently;
(3) the brief (README.md) and this board are updated; (4) the next round is aimed at the top open item.

Round 2 targets, in priority order:
1. S_inf rigidity for all n: "if z^(n-1) is the degree n-1 orthogonal polynomial of the counting measure on n points,
   the points are a regular n-gon". Cleanest model of the n >= 607 obstruction. Try multi-point tests there.
2. Specialise Khandhawit's paired test to S_inf; prove V > 0 directly for all n. Scan n = 607..5000, including r > 1 > s.
3. Degree count in the weighted family: degree (n-1)!, each solution counted +1.
4. Optimise the test kernel by LP/SDP over nonnegative trigonometric polynomials of degree <= n-1.
5. Lean: formalise Lemma 1 (elementary), then E_k and L2; extend the n = 3 elimination argument to n = 4 if possible.
6. Joint regime H -> infinity with L -> infinity (system S_alpha).

Lean note: the built Mathlib (.lake, 2.4 GB) is not copied out of the cloud workspace. To rebuild locally:
install elan, then `cd lean && lake exe cache get && lake build`.
