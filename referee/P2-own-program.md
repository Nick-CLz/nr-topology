# Report P2-own-program: the data of Proposition 8.5(ii), verified with a program of my own

Object: Proposition 8.5 (`prop:degree`) in the new version of `paper/main.tex`, its proof of part (ii), the data file `degree_examples.json`, and (at the end) the function `degrees()` of `check_proof.py`.

**Verdict: correct with minor fixes.** All 74 vectors of the data file are admissible of the stated order, the orders suffice for every n >= 45, the printed example is right, and I could refute neither part (i) nor part (ii). `degrees()` tests the same conditions as my program. Five small points of wording and documentation are listed in Section 7; none of them touches the proof.

**Order of work.** Programs 1 to 5 were written from the text of the paper and the field `about` of the data file, and they had given the results for (a) to (e) before I read `degrees()`. Afterwards I wrote program 6, added the modes `controls`, `n ...` and `E n` and the second normalization of the margin (Section 8), and tidied the code; I then ran everything again, with the same results.

Scripts: `code/referee/P2-own-program_*.py` (one core, fixed seeds; the path of the data file, where it is needed, is given on the command line).

| script | content | arithmetic | time |
|---|---|---|---|
| `_1_intervals` | (a) all sums S_{k,p} of all vectors; (b) coverage; mode `controls` | own integer intervals, rounded outwards | 7 s |
| `_2_direct` | (a) again, from the list of the N coordinates; 9 negative controls | complex intervals (`mpmath.iv`, 200 bits) | 14 s |
| `_3_systems` | (c) complete systems; modes `table n`, `dump n`, `n ...`, `controls` | 130 digits | 25 s |
| `_4_printed` | (d) the printed example, typed in from the paper | exact fractions, terms rounded outwards to 10^-50 | 1 s |
| `_5_search_n5` | (e) attempts to refute part (i); modes `A`, `B`, `V`, `E n` | floating point | 20, 40, 5, up to 44 s |
| `_6_variants` | (e) different coordinates; positive coefficients and exact degrees | integer intervals; 130 digits | 33 s |

## 1. The reduction (by hand)

I derived every step of "Reduction to finitely many n" again. All are right.

- One positive and one negative number among S_{k,0},...,S_{k,m-k} give positive c_{k,p} with sum 0: start with any positive numbers and enlarge the coefficient of a term of the opposite sign. For k = m there is one term, S_{m,0} = 0. So h_k has degree exactly m-k and h_k(0) > 0.
- Order N-1, n = N: deg h_k = m-k = n-1-k.
- Order N, n = dN+r, 1 <= r <= d: x has dN+r coordinates. If d does not divide k, the d-th roots of each y_i contribute 0. If k = dk' <= n-1, then n-1 = dN+r-1 < d(N+1), so k' <= N; for x_j^d = y_i we have x_j^k = y_i^{k'} and (|x_j|^2)^d = |y_i|^2; deg g_k = dN-k <= n-1-k because r >= 1.
- For N = 59,...,117 the blocks [dN+1, dN+d] fill [59d+1, 118d]. As 118d+1 = 59(2d)+1, the blocks for d = 1, 2, 4, ... are adjacent and start at 60.

## 2. (a) The 74 vectors

The free radius r_f is the only positive root of S_{m,0} = 0. This is linear in r_f^m with the coefficient (-1)^m 2cos(m psi_f), whose modulus is at least 1.79 in all 74 cases. I enclosed r_f^m in intervals and took integer m-th roots X^m <= A < (X+1)^m, tested between integers.

| quantity | result |
|---|---|
| vectors admissible of the stated order | 74 of 74 |
| (N, order) that occur | (N, N-1) for N = 45,...,59 (15 vectors); (N, N) for N = 59,...,117 (59 vectors); none twice |
| sums S_{k,p}, 1 <= k <= m-1, 0 <= p <= m-k | 259 555, all of them evaluated, none undecided (5 883 values of k) |
| smallest margin min_k min(max_p S_{k,p}, -min_p S_{k,p}) | **4.3156e-4** for N = 45, order 44, k = 3 |
| the same divided by the sum of the moduli of the terms | 2.315e-5 for (59, 59); 2.975e-5 for (45, 44) among the vectors of order N-1 |
| distance of r_f from the approximation in the file | at most 5.0e-11 |
| form of the data | integers; N = c + (0 or 1) + 2 (number of pairs); a, r_0, r_j, t_j > 0; two exactly known moduli differ |

The result is the same with 64, 96, 192 and 512 binary digits. The second program computes S_{k,p} from the N complex coordinates, without cosines and multiplicities, and gives 74 of 74 and the same smallest margin.

*Negative controls.* Both programs refuse changed vectors, for instance (59,58) tested for order 59, (60,60) tested for order 59, (45,44) with a + 0.002 or with a = 1, (80,80) with 1.05 t_1; the second one also a regular 45-gon, a vector with a zero coordinate and one that is not closed under conjugation. The first one still accepts (45,44) with a + 0.0001, as it should with this margin.

## 3. (b) Coverage

With the orders found in Section 2 every n with 45 <= n <= 3000 is reached (complete search over N and d), and none of n = 2,...,44. For all n >= 60 the adjacency of the blocks in Section 1 is the proof; 45 <= n <= 59 is the direct case.

## 4. (c) Complete systems

For each n the program first writes a text that contains only decimal numbers with 100 digits: the n coordinates of x and the coefficients of g_1,...,g_{n-1}. A separate function reads this text. It checks that all coefficients are >= 0, g_k(0) > 0, deg g_k <= n-1-k and g_{n-1} is constant, and evaluates E_k(x) = sum_j x_j^k g_k(|x_j|^2) for k = 1,...,n-1 with |x_j|^2 computed from the coordinates.

| n | (N, d, r) | largest abs(E_k) / sum of moduli | moduli of x | zeros among the x_j |
|---|---|---|---|---|
| 45, 46, 49, 53, 58, 59 | n = N, order n-1 | 5.8e-100 to 1.2e-99 | from between 0.819 and 0.869 up to 1.000 | 0 |
| 60, 61, 88, 117, 118 | (n-1, 1, 1) | 8.8e-100 to 1.9e-99 | 0 to 1 | 1 |
| 119, 120 | (59, 2, 1), (59, 2, 2) | 2.6e-99 | 0 to 1 | 1, 2 |
| 235, 263 (random, seed fixed before) | (117, 2, 1), (65, 4, 3) | 2.5e-99, 4.8e-99 | 0 to 1 | 1, 3 |
| 236, 237, 472, 473, 500 (block ends, d = 8) | (117,2,2), (59,4,1), (117,4,4), (59,8,1), (62,8,4) | 2.5e-99 to 8.2e-99 | 0 to 1 | 2, 1, 4, 1, 4 |

In every case the moduli are not all equal, so x is not a regular n-gon. For d = 1 and for n <= 59 all n-k coefficients of g_k are positive and deg g_k = n-1-k exactly.

*Is the evaluation able to fail?* A relative change of 1e-20 in one coefficient of g_2 or in x_1 raises the residual to between 3.6e-27 and 7.4e-22. A degree that is too large, g_4(0) = 0 and a negative coefficient are refused. The regular n-gon with the same polynomials has residual at most 2.6e-99 and is recognised as regular.

*A system on paper.* S_{k,0} is never 0, so two terms suffice: g_k(tau) = 1 + b_k tau^{q_k}, where S_{k,q_k} has the sign opposite to that of S_{k,0} and b_k = -S_{k,0}/S_{k,q_k} > 0. For the vector that is printed in the paper (n = 59) the complete system is g_58 = 1 and, for k = 1,...,57, the pairs (q_k, b_k), rounded:

1 (12, 0.00109570); 2 (8, 16.1884); 3 (55, 3930.62); 4 (46, 2693.73); 5 (14, 3.70689); 6 (8, 3.64871); 7 (51, 90.8065); 8 (50, 131.590); 9 (20, 602.054); 10 (9, 1.55012); 11 (8, 106.814); 12 (46, 709.043); 13 (36, 303.767); 14 (12, 2.40257); 15 (6, 1.63482); 16 (42, 158.606); 17 (41, 176.867); 18 (19, 20.1177); 19 (6, 0.0979062); 20 (5, 46.5026); 21 (37, 121.791); 22 (29, 179.043); 23 (10, 0.617303); 24 (34, 0.293552); 25 (33, 40.1802); 26 (32, 87.6429); 27 (20, 5.70533); 28 (30, 7.18738); 29 (24, 1.53980); 30 (28, 27.3696); 31 (27, 59.0161); 32 (11, 1.53497); 33 (25, 7.27161); 34 (17, 0.172555); 35 (23, 19.6882); 36 (22, 8.58268); 37 (21, 4.86514); 38 (15, 6.48293); 39 (19, 2.75309); 40 (18, 21.1779); 41 (16, 4.78999); 42 (10, 0.637195); 43 (15, 5.77480); 44 (14, 2.21345); 45 (13, 14.9872); 46 (12, 1.55035); 47 (7, 0.725331); 48 (10, 7.46496); 49 (9, 2.56070); 50 (6, 1.32122); 51 (7, 7.14905); 52 (6, 1.04276); 53 (5, 0.284701); 54 (4, 0.216838); 55 (3, 3.46510); 56 (2, 0.599269); 57 (1, 0.817619).

With 100 digits the largest relative residual of this system is 8.8e-100. The mode `dump n` prints the systems with all digits.

## 5. (d) The printed example, N = 59, m = 58

Numbers typed in from the TeX source; the table in the typeset version has the same digits. They agree with the entry (59, 58) of the data file.

- 23 + 2*18 = 59 coordinates. The vector is admissible of order 58: 1 016 positive and 694 negative sums, none undecided, smallest margin 4.2827e-3 at k = 31.
- r_18 = 0.999916337621; printed 0.99992, which is the correct rounding (difference 3.7e-6). It must be defined by the equation: with r_18 = 0.99992 exactly, S_{58,0} = -4.2e-4.
- Angles: psi_1 = 99.46 and psi_18 = 2.94 degrees, as stated. The steps are 4.76, 5.09, 5.43, 5.60, 5.67, 5.76, 5.74, 5.74, 5.80, 5.85, 5.87, 5.89, 5.90, 5.89, 5.82, 5.84, 5.88. So "nearly equal" fits the last 14 steps; the first three are clearly smaller, and the largest step is 24 percent larger than the smallest (Section 7, point 4).

## 6. (e) Attempts to refute the proposition

**Part (i), by hand.** For polynomials with coefficients >= 0 and degree <= m-k the function g_k is nondecreasing and u^{k-m} g_k(u) is nonincreasing, so -(m-k) tau <= L_k <= (m-k) tau. The weights in (40) for n = 5 are 9/10, 3/10, 1/20; the lower bounds 2/3, 2/9, 1/20 and 13/20 - 9/(10 sqrt 2) = 0.0136 are right. I also derived the identity behind Proposition 3.1 again; it covers coordinates x_j = 0. The value -1043/5184 for n = 6 is right (computed by hand and again with fractions).

**Part (i), by search for n = 5.**

| attempt | runs | result |
|---|---|---|
| A, random polynomials, equations as they stand | 600 | 535 to 537 runs converge (the library solver is not reproducible bit by bit), all to regular pentagons |
| A, residual multiplied by sqrt(1 + 1/D), so that regular pentagons are no zeros any more | 450 | no zero; the deflated residual stays above 0.5 |
| B, unknown x and unknown coefficients together, prescribed spread of log abs(x_j) from 0.01 to 4 | 140 | no zero; the smallest residual is about 0.61 times the spread for small spreads |
| B, positive control: exponents 0, 90, 1400 instead of the degree bound | 40 | 11 irregular zeros (residual below 1e-10, the smallest 1e-14) |
| V, kernel for random functions with abs(L_k) <= (m-k) tau | 20 000 for each n | smallest V/(cosh(m tau) - 1): 1.00, 0.83, 0.33, 0.25 for n = 2, 3, 4, 5, not below the proved bounds 1, 2/3, 2/9, 0.0136; for n = 6 it becomes negative (-0.23), as the paper says |

Attempt B is the strongest one, since it leaves the coefficients free, and the positive control shows that it finds irregular zeros when they exist. As a side remark, the same search for n = 6, 7, 8 (40 runs each) found nothing; this proves nothing, and the sentence "we do not know" for 6 <= n <= 44 stands.

**Part (ii), readings of the statement.**

| question | answer |
|---|---|
| Is x = 0 excluded? | Yes, in the statement; all y_i are different from 0, so x is not 0. |
| Are the g_k nonzero? | Yes: g_k(0) > 0 is required, and the construction gives it for every k, also where d does not divide k (g_k = 1). |
| Is g_{n-1} constant? | Yes, by the degree bound; it is a positive constant in all examples. |
| Do the g_k satisfy the hypotheses of Theorem 1.6? | Yes: C^1, nondecreasing, positive on (0, infinity). |
| May coordinates of x be 0 or coincide? | Yes. Theorem 1.1 is about all nonzero x in C^n, and Section 1 says that the points are not assumed distinct. So the use that the introduction makes of (ii) is correct. |
| Are the coordinates of the examples pairwise different? | **No**: a has the multiplicity c >= 3 in every vector, and for n >= 60 there are r zeros. The proposition does not claim it, but Theorem 1.6(ii) does (point 3). |

*Two things that are true beyond the statement.* (1) If the c equal numbers a are replaced by a, a + 1e-7, ..., and r_f is computed again, all 74 vectors remain admissible (intervals; smallest margin 4.3148e-4). So for 45 <= n <= 118 there are examples with pairwise different coordinates; I did not settle this for all larger n. (2) One can also reach deg g_k = n-1-k with all coefficients positive, as for the G_k with H > -1. For n <= 118 this is the case already. For d >= 2 one adds small multiples of the missing powers and corrects; for k = dN and r >= 2 this needs a small change of r_f, which is possible because S_{N,0} is strictly monotone in r_f and all other conditions are strict. I wrote down such systems for n = 119, 120, 200, 263 (residuals below 1e-98).

## 7. Minor points

1. **`check_proof.py`, docstring of `degrees()`**: "for every n from 50 on". The proposition, the data and the output of the function say 45. Replace 50 by 45.
2. **Remark 10.5 (`rem:computer`)**: "In the second one the signs of the finitely many sums S_{k,p} are determined with integers". The program determines the signs of two sums for every k; the two exponents are chosen in floating point (`ep`, `en`). This suffices, but the computation is part of a proof and should be described as it is. Replacement: "In the second one, for every $k$ with $1\le k\le m-1$, two of the sums $S_{k,0},\dots,S_{k,m-k}$ are selected in floating-point arithmetic, and it is verified with integers that one of them is positive and the other one negative:". (My program has determined all 259 555 signs.)
3. **Proposition 8.5(ii) compared with Theorem 1.6(ii)**: the theorem has "with pairwise different coordinates", the proposition refers to "the systems in Theorem 1.6" and is silent about it. A half-sentence prevents a wrong reading, for instance after "For $6\le n\le44$ we do not know which of the two statements is true.": "In contrast to Theorem~\ref{thm:limits}(ii) we do not claim that the coordinates of $x$ in (ii) are pairwise different; in our examples they are not."
4. **End of the proof of (ii)**: "in nearly equal steps". Replacement: "in steps between $4.7^\circ$ and $5.9^\circ$" (the exact extremes are 4.7645 and 5.8984 degrees).
5. **"they are listed in a file that accompanies the paper"**: the paper never names the file. Replacement: "they are listed in the file \texttt{degree\_examples.json} that accompanies the paper".

## 8. Comparison with `degrees()`

The function passes (35 s) and reports the smallest normalized margins 2.3e-5 (order N) and 2.8e-5 (order N-1). With its normalization (division by sum_i abs(y_i)^{k+2p}) my program 1 gives 2.265e-5 for (59, 59), k = 36, and 2.842e-5 for (45, 44), k = 11.

| condition | `degrees()` | my program |
|---|---|---|
| number of coordinates, m = N or N-1, positive data | tested | tested |
| closed under conjugation | by construction | by construction, and tested on the list of coordinates |
| not all moduli equal | enclosure of r_f does not contain a | two exactly known moduli differ |
| S_{m,0} = 0 | r_f enclosed by bisection between multiples of 1e-45 | r_f enclosed by integer m-th roots, scale 2^-192 |
| signs for 1 <= k <= m-1 | two exponents for each k, chosen in floating point, decided with integers (terms rounded outwards to 1e-60) | all exponents, decided with integers |
| coverage | n = dN+r with d a power of 2, up to n = 20 000 | the same by hand for all n; complete search up to 3 000 |
| systems with explicit polynomials | n = 45, 59, 60, 61, 119, 200, 240; residual 3.4e-45 | 20 values of n; residual below 1e-98 |

The rounding directions in `degrees()` (`rest`, `root`, `total`) are right, also for negative coefficients of r_f. The approximations of r_f in the data file are used there only for a plausibility test. So the two programs test the same conditions, and what `degrees()` tests is sufficient for the proof.
