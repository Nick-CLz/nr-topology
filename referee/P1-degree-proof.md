# P1-degree-proof

This checker returned its report as a structured result and wrote no file. The text below was saved from that result by the coordinator, unchanged except that paths of this computer were removed and the parts were given headings.

**Verdict:** correct with minor fixes

## Summary

Proposition 8.5 is correct, and both proofs are complete up to missing half-sentences. Part (i): I re-derived Proposition 3.1, the bound |L_k| <= (m-k) tau and the estimate (40) for n = 2, 3, 4, 5. The estimate uses only this bound (including its case k = m, L_m = 0), vanishing and repeated coordinates are covered, and the value -1043/5184 for n = 6 is exact. Part (ii): the reduction holds in every case asked about, and the ranges 59d+1..118d for d = 2^i together with 45..59 cover every n >= 45 without a gap. Reading degrees() line by line, I conclude that its success proves that every vector in the file is admissible: all roundings go outwards, and the free radius exists, is unique and is positive. My own program, with a different method, decided the signs of all 259,629 sums S_{k,p} of the 74 vectors, and of the table in the paper, and confirms all conditions. The discrepancies between paper and program are only in descriptions: Remark 10.5 is inexact in two details, a docstring says 50 instead of 45, and the end points 45, 59, 117 are printed but not tested. I wrote no referee/P1-degree-proof.md, because the standing instructions of this agent thread forbid report files; all details are in the fields below.

## Issues

1. **minor** — where: Remark rem:computer (10.5): "In the second one the signs of the finitely many sums $S_{k,p}$ are determined with integers: ... each term of a sum is enclosed between consecutive multiples of $10^{-60}$, and the radius which is defined by $S_{m,0}=0$ is enclosed between two close rational numbers."

   Description: Two details do not describe the program degrees(). (a) It does not determine the signs of all sums. For every k it shows with integers that one sum is positive and one is negative, that is for 11,766 of the 259,629 sums. The two values of p are chosen by a floating-point evaluation, which the remark does not mention. (b) The term of the pair with the free radius is not enclosed between consecutive multiples of 10^-60; its bounds come from the two end points of the enclosure of the radius. The proof is not affected: the two chosen sums are enclosed with integers and all bounds are rounded outwards, so a bad choice could only make an assertion fail.

   Evidence: Read in degrees(): the lists S, w, q are floating point, then total(k, ep)[0] > 0 and total(k, en)[1] < 0 are asserted; total() uses A/W and B/W for the free pair. Measured on the program's own variables (script 4): B - A = 1 for all 74 vectors, so the radius lies between consecutive multiples of 10^-45, and the bounds of the free term are up to 4.5e17 multiples of 10^-60 apart (4.5e-43). The smallest normalised margin is 2.3e-5, so this width is harmless.

   Suggested fix: In the second one integers are used to show that for every $k$ with $1\le k\le m-1$ one of the sums $S_{k,p}$ is positive and one is negative; the two values of $p$ are selected by a floating-point computation, which is not part of the proof. The powers of the rational numbers $a$ and $r_j$ and of the Gaussian rational numbers $e^{i\psi_j}$ are computed exactly, and each term of a sum which contains only these numbers is enclosed between consecutive multiples of $10^{-60}$. The radius which is defined by $S_{m,0}=0$ is enclosed between consecutive multiples of $10^{-45}$, and the terms which contain it are bounded by means of these two numbers, with the rounding outwards.

2. **minor** — where: Section 8.4, proof of Proposition prop:degree(i): "More generally, let $n\le5$ and $m=n-1$, and suppose that ... We show that every zero $x\ne0$ of $\mathcal E$ is a regular $n$-gon" and "then $V(r,s,\theta)>0$ by the estimate \eqref{eq:smallV} below"

   Description: Three half-sentences are missing. (1) The proposition says that the zeros are exactly the regular n-gons, but the proof does not mention that regular n-gons are zeros (Lemma 8.1). (2) It is not said that the polynomials of the proposition belong to the larger class. They do, since u^{k-m} g_k(u) is a sum of terms c_p u^{p-(m-k)} with p <= m-k. The condition g_k(0)>0 is not needed for this, and that is the form in which the abstract states the result for n=5 (nonzero polynomials). (3) The positivity is not (40) itself but the lines after it, where the last bracket is bounded for n=3, 4, 5.

   Evidence: Re-derived by hand: E_k(x*) = R^k g_k(R^2) sum_j omega^{jk} = 0 for 1 <= k <= n-1. The two monotonicity properties are equivalent to |L_k| <= (m-k) tau for all r > s; exact test with 39,951 random cases (script 1c).

   Suggested fix: Regular $n$-gons are zeros by Lemma~\ref{lem:nondeg}. For the converse let, more generally, $n\le5$ and $m=n-1$, and suppose that the functions $g_k\colon(0,\infty)\to(0,\infty)$ are nondecreasing and the functions $u\mapsto u^{k-m}g_k(u)$ are nonincreasing; polynomials $g_k\ne0$ of degree at most $m-k$ with nonnegative coefficients have these properties, also if $g_k(0)=0$. We show ... [unchanged] ... and then $V(r,s,\theta)>0$ by \eqref{eq:smallV} below and the lines after it, which use nothing else (for $n=2$ the sums in \eqref{eq:smallV} are empty).

3. **minor** — where: Proof of (ii), Reduction to finitely many n: "let $1\le r\le d$ and $n=dN+r$, and let the coordinates of $x\in\CC^n$ be all $d$-th roots of the numbers $y_1,\dots,y_N$ and $r$ zeros. Then $x$ is not a regular $n$-gon."

   Description: The roots must be counted with multiplicity. In all 74 vectors the number a occurs at least 3 times, and otherwise x would have fewer than n coordinates. The reason for the last sentence (r >= 1, so a coordinate is 0) is not given; a reader may look for it in the different moduli. Optional: Theorem 1.6(ii) gives a zero with pairwise different coordinates, and here the coordinates are not pairwise different. The proposition does not claim otherwise, but one sentence would prevent a misunderstanding.

   Evidence: The smallest multiplicity c in the file is 3 (N=47). Repeated coordinates are not essential for small n: the sign conditions are strict and the free radius depends continuously on the other data, so the c equal numbers can be separated. Checked exactly for the 19 vectors with N = 1 mod 4, which stay admissible with smallest margin 2.84e-5 (script 2). With d=1 this gives zeros with pairwise different coordinates for 45 <= n <= 118.

   Suggested fix: let $1\le r\le d$ be integers and $n=dN+r$, and let the coordinates of $x\in\CC^n$ be all $d$-th roots of the numbers $y_1,\dots,y_N$, counted with multiplicity if some of the $y_i$ are equal, and $r$ zeros. Since $r\ge1$, one coordinate is $0$, and so $x$ is not a regular $n$-gon.

Optional, after the proof: In contrast to Theorem~\ref{thm:limits}(ii), the coordinates of the zeros constructed here are not pairwise different; for $45\le n\le118$ this can be achieved by a small change of the $c$ equal numbers, because the conditions on the signs are strict inequalities.

4. **minor** — where: Proof of (ii), The vectors: "they are listed in a file that accompanies the paper" and "except for one of the $r_j$ with $j\ge1$, which is defined by the equation $S_{m,0}=0$"

   Description: The proof depends on this file, but its name occurs nowhere in the paper. It is also not said why the equation S_{m,0}=0 defines a radius: it is linear in r_j^m, and the positivity of its solution is one of the conditions that have to be verified. The program does verify it.

   Evidence: A text search of the LaTeX source finds neither degree_examples nor .json. In degrees() the assertion (cf > 0 and h < 0) or (cf < 0 and l > 0) shows that the coefficient of r^m is not zero and that the solution for r^m is positive. My own program confirms exactly one positive solution for all 74 vectors.

   Suggested fix: they are listed in the file \texttt{degree\_examples.json} that accompanies the paper. ... except for one of the $r_j$ with $j\ge1$, which is defined by the equation $S_{m,0}=0$ (this equation is linear in $r_j^{\,m}$, and that its solution is positive is part of the verification);

5. **minor** — where: check_proof.py, docstring of degrees(): "for every n from 50 on"

   Description: This is an old bound. The paper, the data file and the output of the program say 45.

   Evidence: The file contains vectors of order N-1 for N = 45, ..., 59, and the program prints "every n from 45 on is covered".

   Suggested fix: for every n from 45 on.

6. **minor** — where: check_proof.py, degrees(), the line "lo, hi = base[0], base[-1]; assert base == list(range(lo, hi + 1)) and hi + 1 >= 2 * lo and direct == list(range(direct[0], lo + 1))"

   Description: The test shows that the two lists have no gaps and fit together, but it takes their end points from the file. So exit code 0 does not by itself prove the statement for n >= 45; one has to read the printed numbers 45, 59, 117. They are right at present. The script run_all_checks.sh looks only at the exit code.

   Evidence: I executed this part of the program with modified lists (script 4f). Without the vector (N, order) = (45, 44) it still succeeds and reports "every n from 46 on is covered". Without (80,80), (59,59), (59,58), (117,117) or (50,49), and with (80,80) twice, it fails as it should.

   Suggested fix: Add after this line: assert (direct[0], lo, hi) == (45, 59, 117)          # the ranges used in the proof of Proposition 8.5(ii)

7. **minor** — where: Proof of (ii): "the polynomials $h_k(\tau)=\sum_{p=0}^{m-k}c_{k,p}\tau^p$"

   Description: Optional. h_k is the global name of the functions (6), which are used again in Section 9.1 ($g_k(C)=h_k(y)$). In similar cases the paper says so explicitly.

   Evidence: h_k(y) is defined in \eqref{eq:hk} and used in Sections 2, 6, 7 and 9; in this proof h_k and h_{k'} occur five times with the other meaning.

   Suggested fix: Add after "satisfy $\sum_iy_i^{\,k}h_k(|y_i|^2)=0$": "(these $h_k$ are not the functions \eqref{eq:hk})".

## Checks

- PART (i). Proposition 3.1 re-derived: sum_j K(r_j,r_i) = n, and w(r)^2 K(s,r) + w(s)^2 K(r,s) = 2 w(r) w(s) V (exact in 350 random rational cases, n = 2..8). Zero coordinates give the right side -(n-n') sum w^2 and are excluded by the signs; equal coordinates would give F_n(0) = n > 0 and are excluded.
- Hypotheses for f_k(r) = r^k g_k(r^2), w = r^m, A = (0,inf): f_k > 0, f_k(0) = 0, w > 0 hold; V is symmetric in r and s, so r > s suffices.
- |L_k| <= (m-k) tau: exp(L_k) = (r/s)^(k-m) g_k(r^2)/g_k(s^2). g_k nondecreasing gives the lower bound, u^(k-m) g_k(u) nonincreasing gives g_k(r^2)/g_k(s^2) <= (r/s)^(2(m-k)) and the upper bound; for k = m it gives L_m = 0. Exact test: 39,951 cases.
- Estimate (40) uses only: L_m = 0, cosh even, (cosh(x tau)-1)/x^2 nondecreasing in x, F_n >= 0. Coefficients 2 c_k (m-k)^2/m^2: n=2 none; n=3: 1/3; n=4: 2/3, 1/9; n=5: 9/10, 3/10, 1/20.
- Bracket in (40): 1 for n=2, >= 2/3 for n=3, >= 2/9 for n=4; for n=5 >= 1/20 if cos 2theta >= 0 and > 13/20 - 9/(10 sqrt 2) = 0.0136 otherwise ((13/20)^2 > 81/200 checked exactly). True minima over theta: 1, 2/3, 1/3, 1/20.
- Independent of (40): minimum of V/(cosh(m tau)-1) over all |L_k| <= (m-k) tau, on a grid in tau and theta: 1.000, 0.833, 0.333, 0.251 for n = 2, 3, 4, 5, and -0.227 for n = 6. So the method stops exactly at n = 5.
- Example n = 6, exact: exp(L_k) = 16/81, 1, 4/9, 1, 1 and V = 60073/15552 - 34085/7776 + 5/3 - 97/72 = -1043/5184; the degrees 3 and 1 are within the bounds 3 and 1.
- Every regular n-gon is a zero: sum_j omega^(jk) = 0 for 1 <= k <= n-1 (Lemma 8.1); true, but not mentioned in the proof of (i) (issue 2).
- Control of (i): 3,999,257 random conjugation-invariant vectors with S_{n-1,0} = 0 for n = 3, 4, 5, with and without a coordinate 0: none satisfies all sign conditions.
- PART (ii), REDUCTION. S_{k,p} is real because conjugation permutes the summands. Positive c_{k,p} exist: weight 1/(sum of the positive values), 1/|sum of the negative values|, and 1 for zeros; for k = m only p = 0 occurs, S_{m,0} = 0 and c = 1. All coefficients are positive, so the degree is exactly m-k and h_k(0) > 0.
- x is not a regular n-gon: for order N-1 two moduli differ; for order N at least one coordinate is 0 (r >= 1, also for d = 1). All y_i > 0 is impossible because then S_{m,0} > 0. Coinciding roots only have to be counted with multiplicity.
- k not divisible by d: power sum 0, g_k = 1 has degree 0 <= n-1-k. k = d k' <= n-1 = dN+r-1 < d(N+1) gives k' <= N; for k' = N, h_N is a positive constant and S_{N,0} = 0. deg g_k = d(N-k') = n-r-k <= n-1-k; coefficients >= 0, g_k(0) = h_{k'}(0) > 0; x has dN + r = n coordinates.
- Exact test of these identities in Q(i) for d = 1, 2, 4, with repeated y_i and zeros: 949 cases.
- Ranges: 59d+1..118d, and the next one starts at 59(2d)+1 = 118d+1. Every n in 60..300,000 and both end points for d = 2^i, i <= 40, tested; together with n = 45..59 every n >= 45 is covered.
- Full systems written out with 60 digits for n = 45, 46, 52, 58, 59, 60, 61, 118, 119, 120, 236, 237, 240, 472: all n-1 equations hold with relative residual <= 1.2e-59; degrees and positive coefficients checked.
- PART (ii), VECTORS, own program (256-bit fixed point, exact integer m-th root, all p): 74 vectors, order N for N = 59..117 and order N-1 for N = 45..59; 259,629 sums enclosed, 0 undecided signs, both signs for every k <= m-1, one positive solution of S_{m,0} = 0, two different moduli.
- Smallest normalised margins: 2.26e-5 (N=59, m=59), 2.77e-5 (N=104, m=104), 2.84e-5 (N=45, m=44).
- Table in the paper, read from the LaTeX source: equal to the entry (N, order) = (59, 58) of the file and admissible as printed; r_18 = 0.999916337621 (table 0.99992), margin 1.97e-4; psi_j from 99.46 to 2.94 degrees in steps of 4.77 to 5.90 degrees. With one t_j enlarged by 3 percent the verification fails in 18 of 18 cases.
- degrees(), terms: C[j][k] = mu (-1)^k Re (D+iT)^(2k) with denominator (D^2+T^2)^k is the sum over the pair -r e^(+-i psi), tan(psi/2) = T/D, mu = 2; the negative number has T = 0, mu = 1; a has multiplicity c. Signs, multiplicities and parametrisation are correct.
- degrees(), rest(): // is the floor also for negative numerators; l = sum of the floors, h = l + number of terms, so both bounds are outward. Compared with exact fractions in 148 cases, each with terms of both signs.
- degrees(), free radius: S_{m,0} = 0 is linear in r^m; the assertion (cf>0 and h<0) or (cf<0 and l>0) proves exactly one positive solution. root(): A/W <= r < B/W verified exactly for all 74 vectors, B - A = 1. The start value 2W of the bisection is not tested, but r < 2 follows from |A/W - R/D| < 1e-7 and the data (R/D <= 1.0000000002).
- degrees(), total(): lower bound with A and upper bound with B if the coefficient is >= 0, exchanged if it is negative, floor and floor + 1: correct. 6,384 enclosures contain the value computed with 90 digits; largest width 4.6e-43.
- degrees(), ranges: k = 1..m-1 and range(k, 2m-k+1, 2) = {k+2p : 0 <= p <= m-k}, complete; the tests l > 0 and h < 0 are strict. Floating point only selects the two exponents.
- degrees(), moduli: B*D < A0*W or A0*W < A*D proves r < a or r > a, and c > 0 ensures that a occurs: correct.
- degrees(), perturbed data: 5 of 5 vectors rejected for t_3 + 3%, r_3 + 1%, other order, multiplicity + 1, a pair replaced by two points a, and a wrong approximate radius. Not asserted but true in the file: c is an integer, and the negative number is null or a positive integer.
- degrees(), completeness: gaps and duplicates are rejected; the first and last N are only printed (issue 6).
- Program run: degrees passes in 32 s and prints N = 59..117, 45..59 and "every n from 45 on"; limits passes in 10 s. The data file in the code folder is identical to the reviewed one.
- Discrepancies between paper and program, complete list: signs of all sums against two per k; floating-point selection not mentioned; free term not between consecutive multiples of 1e-60; docstring 50 against 45; end points printed, not asserted; file not named in the paper. Everything else in the description agrees.
- Theorem 1.6 enters Proposition 8.5 only through the definition of the systems. I also re-derived both parts of its proof line by line (n = 3; n = 4 cases (a)-(e); odd n, even n >= 8, n = 6) and found no error.
- Example for n = 5 after Theorem 1.6(ii), exact: signs ++-, +--, -+-, --+ for p = 1400, 90, 0. With p <= 4-k only, k = 2, 3, 4 give one sign each, in accordance with Proposition 8.5(i).
- Typeset version, pages 25 and 26: proposition, proofs and table agree with the LaTeX source.
- Scripts in code/referee: P1-degree-proof_1_part_i.py (6 s), _2_vectors.py (20 s), _3_reduction.py (36 s), _4_program.py (50 s); one core, fixed seeds, paths from the command line. No existing file was changed and no report file was written.
- Outside the scope: the frozen STATUS.md still contains the placeholders @@L7@@, @@PLAST@@ and @@PNOTES@@.
