# The question of Proposition 8.5: systems with bounded degrees (27 December 2026)

**Question.** Let m = n−1. For k = 1, …, m let g_k ≠ 0 be a polynomial of degree at most m−k with nonnegative
coefficients. Is every solution x ≠ 0 of Σ_j x_j^k g_k(|x_j|²) = 0 (1 ≤ k ≤ m) a regular n-gon? Equivalently: is there, for every
x ≠ 0 that is not a regular n-gon, a k such that the numbers S_{k,p} = Σ_j x_j^k |x_j|^{2p}, 0 ≤ p ≤ m−k, lie in an open half-plane?

Where the answer is positive, it contains the conjecture and its extension to H ≥ −1 for this n, without the special form of the
polynomials.

**Answer.** **Yes for n ≤ 10** (Proposition 8.5(i): by hand for n ≤ 8, with an exact computation for n = 9 and 10,
`python3 code/check_proof.py refined`). **No for every n ≥ 45** (Proposition 8.5(ii), computer-assisted: vectors in
`code/degree_examples.json`, verified in exact integer arithmetic by `python3 code/check_proof.py degrees`). **OPEN for
11 ≤ n ≤ 44.**

## The positive part (n ≤ 10)

The pair test of Proposition 3.1 with the weight r^m works only for n ≤ 5. Checker L7 of round L found that one may add
Σ_k c_k f_k(r) f_k(s) (u_k(r) − u_k(s))² cos kθ / (w(r) w(s)) to the kernel, with arbitrary functions u_k (Lemma 8.6), and that
functions u_k chosen such that the curve (u_k, w/f_k) has constant speed n−1−k in the hyperbolic half-plane give the result for n ≤ 9
(Lemma 8.7 with v = d). Higher speeds give n = 10. Two scripts show how far this goes (NUMERICAL):

| Script | What it computes | Outcome |
|---|---|---|
| `refined_speeds.py` | the best constant speeds v_k ≥ n−1−k, by sequential linear programming; the margin is the minimum of W/(F_n + cosh mτ − 1) | margin 0.206, 0.125, 0.021 for n = 8, 9, 10; −0.084 for n = 11, −0.185 for n = 12. These are the maxima over all constant speeds: W is concave in the squares of the speeds, and a linear programme gives the same numbers as upper bounds |
| `refined_reach.py` | for one particular system (slopes n−1−k for odd k, 0 for even k), a linear programme over much more general functions u_k | margin 0.114 for n = 10, 0.030 for n = 11, −0.065 for n = 12, −0.238 for n = 14. So this method seems to end at n = 10 or 11 |

## The negative part (n ≥ 45)

How the counterexamples were found: checker L6 of round L found the first one, for n = 60 (24 equal positive coordinates and 18
conjugate pairs), when the experiments below had made the coordinator expect a positive answer. The coordinator then extended it to all
large n by taking d-th roots, and searched for examples for smaller n with `find_vectors.py` (sequential linear programming and
basin hopping, started from the example for n = 60). For n below about 50 the best vectors have a different shape: a cluster of points on a
small arc around angle 0 with modulus about 0.87, then a gap, then conjugate pairs with nearly equal angles.
Best normalised margins below n = 45 (NUMERICAL; a negative number means that no example was found): n = 44: −1.5·10⁻⁴; n = 43: −5.1·10⁻⁴.
The search was stopped there. Checker L7 reached the same threshold with its own program: verified examples for every n = 45, …, 122
(`code/referee/L7-degree-bound_3_certificates.py`, exact integer arithmetic) with the same reduction for larger n, and none for n = 42, 43, 44
(best margins −5·10⁻⁴, −5·10⁻⁴, −2·10⁻⁴ in its normalisation). That is evidence about this family of vectors, not a proof that 45 is the
true threshold. L7 also computed how large the degrees would have to be for smaller n (`referee/L7-degree-bound.md`, Section 4, NUMERICAL):
about 5 times the bound for n = 8 to 12, 2.3 times for n = 20, 1.35 times for n = 30. This speaks for a positive answer for small n.

Sets with an additional rotational symmetry of order d (n = dN; `rotational_symmetry.py`) do not help for n ≤ 44: the conditions are
weaker than those for N points, but N is too small. Best margins of irregular sets in one-minute runs (NUMERICAL): −0.018 for
n = 44 = 2·22, −0.035 for n = 42 = 3·14, −0.049 for n = 44 = 4·11.

```bash
python3 code/attempts/degree-bound/find_vectors.py 44 600
```

## Earlier experiments (before the example for n = 60 and the refined pair test were known)

Everything in this table is NUMERICAL (floating point, local optimisation from random starts). None of the ideas in
this table gives a proof for n ≥ 6 (the one that does, for n ≤ 10, came later, see above), and for n ≥ 45 there can be none. That no solution was found in these runs for n = 6, …, 20 is only weak evidence for a
positive answer for 11 ≤ n ≤ 20: the known examples have a very special shape that random starts would hardly hit.
Usage: see the first lines of each script; every run takes about a minute or less.

| Script | Idea | Outcome |
|---|---|---|
| `pair_weight.py` | pair test of Proposition 3.1 with another weight r^p, p adapted to the system; second-order form for two nearly equal radii | a suitable p exists for n = 3, 4, 5; for every n = 6, …, 15 there are slopes in the allowed range for which no p works. FAILED |
| `pair_sum.py` | with the weight r^m, only the sum over all pairs of points has to be positive, not every pair | n = 6: no negative value in 10,620 minimisations (single pairs can be negative there). n = 7: −0.030, n = 9: −0.337 (one point opposite to a cluster of n−1 points). FAILED for n ≥ 7 |
| `best_point.py` | multiply the k-th equation by c_k z_l^{−k}/f_k(r_l) and use the best point l | no negative value for n = 5 and 7; n = 9: −1.24. FAILED for n = 9 |
| `rule_one_equation.py` | a rule that selects one equation: k with the largest k·\|T_k\| or \|T_k\|/(n−k), T_k = Σ_j r_j^m z_j^k | both rules never failed for random x, but optimisation breaks the first one for n = 6 and the second one for n = 8 (n = 5, 6: not broken). FAILED |
| `symmetric_search.py` | direct search for solutions that are symmetric under complex conjugation | none for n = 6, 7, 8, 10, 14, 20; the best margins at irregular local maxima are −0.13, −0.12, −0.085, −0.061, −0.038, −0.022. For n = 7 none either if the degrees may be larger by 2, 8 or 30 |
| `first_order.py` | wider class (g_k nondecreasing, u^{k−m} g_k(u) nonincreasing), solutions close to a regular n-gon, first-order problem, symmetric under conjugation; a linear programme for every order of the points | no solution for n = 5, …, 13 (all orders) |
