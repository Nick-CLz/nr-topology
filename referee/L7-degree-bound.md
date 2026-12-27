# L7 – Is part (ii) of Theorem thm:limits still true with the bound deg g_k <= n-1-k?

Object: `paper/draft-limits.tex`, last sentence of the paragraph after the proof of part (ii):
"The polynomials which belong to $E_k(\cdot\,;H)$ have degree at most $n-1-k$; we do not know whether part (ii) remains true with this bound on the degrees."

## 0. Result

Let g_1,...,g_{n-1} be nonzero polynomials with nonnegative coefficients and deg g_k <= n-1-k, and E_k(x) = sum_j x_j^k g_k(|x_j|^2).

| n | statement | status |
|---|---|---|
| n <= 9 | every zero x != 0 of E is a regular n-gon | PROVED. n = 5: directly from Proposition prop:criterion of the paper. n = 6, 7: refined test, by hand. n = 8, 9: refined test, last step in exact rational arithmetic |
| 10 <= n <= 44 | – | OPEN. Numerically no counterexample; the best margin at the degree bound is negative and tends to 0 at n = 44/45 |
| n >= 45 | there are such g_k, with g_k(0) > 0, and a zero x != 0 that is not a regular n-gon | PROVED: exact integer certificates for 45 <= n <= 122 and a transfer lemma for all larger n |

So the sentence cannot stay: as a statement "for every n >= 5", part (ii) with the bound on the degrees is false (n = 5,...,9), and as a statement for large n it is true (every n >= 45). The sentence claims nothing false (it only says "we do not know"), so the severity is minor. Replacement text: Section 6.

Notation: m = n-1, c_k = 1-k/n, d_k = m-k, y^- = max(0,-y), F_n = Fejer kernel, r = e^t, f_k(r) = r^k g_k(r^2) = r^m phi_k(t). phi_k is a combination of exponentials e^{jt}, |j| <= d_k, with nonnegative coefficients. For two radii, tau = |t-s|.

Reformulation: with S_{k,p} = sum_j x_j^k |x_j|^{2p}, the point x is a zero of some admissible system iff for every k = 1,...,m the number 0 is a nontrivial nonnegative combination of S_{k,0},...,S_{k,m-k}. For k = m this is the equation sum_j x_j^m = 0.

## 1. The paired Fejer test with the bounds |L_k| <= d_k tau alone works exactly for n <= 5

(script 1) Take w(r) = r^m in Proposition prop:criterion. Then |L_k| <= d_k tau. For a given pair r != s all values in [0, d_k tau] are possible, independently for the different k: g_k = t^{m-k} gives |L_k| = d_k tau, and for r = 1/s the polynomial g_k = 1+t^{m-k} gives L_k = 0. As sinh(y)/y is increasing, cosh(a tau)-1 <= (a/m)^2 (cosh(m tau)-1) for 0 <= a <= m. Hence

V >= F_n(theta) + (cosh m tau - 1)(1 - M_n(theta)/m^2),  M_n(theta) = 2 sum_k c_k d_k^2 (cos k theta)^-.

*n = 5.* M_5/16 = 9/10 (cos t)^- + 3/10 (cos 2t)^- + 1/20 (cos 3t)^-. If cos 2t >= 0 this is <= 19/20. If cos 2t < 0, then |cos t| < 1/sqrt 2, and it is < 0.9865. So V > 0 for r != s, and Proposition prop:criterion gives rigidity for n = 5. (n = 3, 4: M_n/m^2 <= 1/3, 2/3.)

*n >= 6.* The test fails. Let theta_0 = pi (n even) or pi - pi/n (n odd); F_n(theta_0) = 0. Take g_1 = t^{n-2}, and g_k = 1+t^{m-k} for 2 <= k <= m-1, r = 1/s. Then L_k = 0 for k >= 2 and
V = (tau^2/2)(m^2 - 2c_1(m-1)^2 |cos theta_0|) + O(tau^4).
The number R(n) = 2(1-1/n)((n-2)/(n-1))^2 |cos theta_0| increases with n along the even and along the odd numbers, R(6) = 16/15 > 1 and R(7) = 1.0726 > 1. So V < 0 for small tau, for every n >= 6. Example: n = 6, r/s = 11/10, theta = pi, only L_1 != 0: V = -0.00688 (exact rational computation); with L_k = d_k tau for all odd k and r/s = 3/2: V = -0.2012.

## 2. A refined test: rigidity for n <= 9

(script 2)

**Identity.** Let u_1,...,u_m be arbitrary real functions on (0,infinity). If E(x) = 0, then for J = {j : x_j != 0}

sum_{i,j in J} f_k(r_i) f_k(r_j) (u_k(r_i)-u_k(r_j))^2 cos k(theta_i-theta_j) = -2 |sum_{j in J} f_k(r_j) u_k(r_j) e^{ik theta_j}|^2 <= 0,

because the terms with u_k(r_i)^2 and u_k(r_j)^2 contain the factor sum_j f_k(r_j)e^{ik theta_j} = 0. Adding c_k times this to the identity in the proof of Proposition prop:criterion one gets, with w = r^m and n' = |J|,

sum_{ {i,j} in J } 2 w_i w_j V*_{ij} = -(n-n') sum_i w_i^2 - 2 sum_k c_k |sum_j f_k u_k e^{ik theta_j}|^2 <= 0,

V* = cosh(m tau) + sum_{k=1}^m c_k F_k cos k theta,  F_k = phi_k(t)/phi_k(s) + phi_k(s)/phi_k(t) + phi_k(t)phi_k(s)(u_k(t)-u_k(s))^2.

For tau = 0 one has V* = F_n >= 0. So, exactly as in the proposition: if V* > 0 for all t != s and all theta, then x is a regular n-gon.

**Lemma.** Let phi = sum a_j e^{jt} != 0 with a_j >= 0, |j| <= d, and let u be a function with u_t = (d^2 phi^2 - phi_t^2)^{1/2}/phi^2 (index t: derivative). Then for tau = t-s > 0 the number F = phi(t)/phi(s) + phi(s)/phi(t) + phi(t)phi(s)(u(t)-u(s))^2 satisfies
2 + d^2 tau^2 <= F <= 2 cosh(d tau).

*Proof.* If phi is a multiple of e^{dt} or e^{-dt} (in particular if d = 0), then u is constant and F = 2cosh(d tau). Otherwise |phi_t| < d phi. Fix s, write ' for the derivative with respect to sigma = d(t-s), and put a = phi_t/(d phi), b = (1-a^2)^{1/2} > 0, p = phi(t)/phi(s), U = phi(s)(u(t)-u(s)),
X = (p+1/p+pU^2)/2 = F/2, Y = X-1/p. Then X^2 = 1+Y^2+U^2, and p' = ap, U' = b/p give
X' = aY+bU, Y' = aX+bU, U' = b(X-Y).
Hence X' <= (Y^2+U^2)^{1/2} = (X^2-1)^{1/2}, so X <= cosh sigma. Next let kappa = b - a'/b and nu = aU-bY. A short computation gives X'' = X + kappa nu and nu' = -kappa X'. We have a' = phi_tt/(d^2 phi) - a^2, where phi phi_tt >= phi_t^2 (Cauchy–Schwarz) and phi_tt <= d^2 phi; so 0 <= a' <= b^2 and 0 <= kappa <= b <= 1. At sigma = 0: X = 1, X' = 0, nu = 0. As long as X' >= 0, the functions X+nu and X-nu are nondecreasing (their derivatives are (1-kappa)X' and (1+kappa)X'), hence >= 1, and
X'' = (1+kappa)/2 (X+nu) + (1-kappa)/2 (X-nu) >= 1.
So X' >= sigma, X' never becomes negative, and X >= 1+sigma^2/2. (Geometrically: (u,1/phi) is a curve of constant speed d in the hyperbolic upper half-plane with geodesic curvature between 0 and 1, and F = 2cosh(distance).)

**The kernel.** Using the upper bound where cos k theta < 0 and the lower bound where cos k theta >= 0,

V* >= W = F_n(theta) + (tau^2/2) P_1(theta) + sum_{i>=2} tau^{2i}/(2i)! P_i(theta),
P_1 = m^2 + 2 sum c_k d_k^2 cos k theta,  P_i = m^{2i} - 2 sum c_k d_k^{2i} (cos k theta)^-.

P_1 >= 0, because the numbers (1-k/n)(m-k)^2, 0 <= k <= m, continued by 0, are convex (Fejer). P_i/m^{2i} is nondecreasing in i.

*n <= 7, by hand.* 1-P_2/m^4 = 2 sum c_k (d_k/m)^4 (cos k theta)^-. Distinguishing cos 2theta >= 0 and cos 2theta < 0 as above, this is at most 0.7093 for n = 6 and 0.9493 for n = 7. So P_i > 0 for i >= 2 and W > 0 for tau > 0.

*n = 8, 9.* P_2 is negative near theta = pi. The script proves W > 0 for all tau > 0 and all theta (3 <= n <= 9) in exact rational arithmetic: it covers cos theta in [-1,1] by intervals (32 of them, 38 for n = 9), bounds the T_k(cos theta) by linear interpolation with the exact error term, checks P_3, P_4 >= 0, and proves that the polynomial F + P_1 x/2 + P_2 x^2/24 + P_3 x^3/720 + P_4 x^4/40320 with these lower bounds is positive for all x = tau^2 > 0.

Hence **for n <= 9 every zero x != 0 is a regular n-gon.** The proof also covers functions f_k(r)/r^m that are arbitrary positive mixtures of powers r^a, |a| <= n-1-k. In particular it gives Theorem thm:negshift (rigidity for H >= -1) for n <= 7 without computer and without the differential equation.

A floating point grid (2000 values of tau, 7201 of theta) agrees with this: the minimum of W/(cosh m tau-1) is 0.108 for n = 8, 0.0056 for n = 9 and -0.114 for n = 10, in all cases at theta = pi.

*Limits of the method.* For n = 10 the bounds of the lemma are not sufficient: at theta = pi, tau^2 = 0.34, W <= -6.35 (exact). Multiplying the correction terms by other constants does not seem to repair this (a numerical optimisation, which assumed the analogous bounds for F_k, ended at min W/(cosh m tau-1) = -0.012).

*Checks.* Identity with random data, n = 3,...,9: relative defect 4.6e-14. Lemma for 1500 random phi: both inequalities hold up to quadrature errors (-3.7e-16, -3.5e-11). V* for 200 random systems each with n = 5, 7, 9: min V*/(cosh m tau-1) = 0.380, 0.231, 0.035 (0.0069 for n = 9 in a longer run with 3000 systems), and always V* >= W up to rounding.

## 3. Counterexamples for every n >= 45

(script 3)

**Certificates, 45 <= n <= 122.** The script contains for each of these n a point x, given by integers over 2^20, symmetric under complex conjugation. For n <= 61 all coordinates are nonzero; for 62 <= n <= 122 exactly one coordinate is 0. One pair of conjugate coordinates is multiplied by a real factor rho; sum_j x_j^{n-1} is a strictly monotone function of rho with opposite signs at the ends of an interval [lo,hi] of length 2^-20 near 1. In integer arithmetic, and for all rho in [lo,hi], it is verified that for each k = 1,...,n-2 the real numbers S_{k,0},...,S_{k,n-1-k} take a positive and a negative value. Hence there are positive coefficients with sum_p c_{k,p}S_{k,p} = 0, and g_k = sum_p c_{k,p}t^p has degree n-1-k, all coefficients positive; g_{n-1} = 1. The nonzero coordinates have different moduli (min/max between 0.829 and 0.899), so x is not a regular n-gon.
All 78 certificates hold; the smallest relative margin is 5.5e-5 (n = 45), for the other n it is at least 1.1e-4. After changing one entry by 1 per cent the certificate fails (4 of 4 trials). Independent check: a separate floating point program, written from the definition of S_{k,p}, confirms the signs for all 78 points (smallest margin 5.6e-5 for n = 45, 1.2e-4 for the others; rounding errors are about 1e-13).

**Transfer lemma.** Let x in C^n be such a zero with at least one coordinate 0, let q >= 1 and q(n-1)+1 <= N <= qn. Let y in C^N consist of all q-th roots of the nonzero x_j and of zeros. Then y is a zero of a system of the same kind for N.
*Proof.* There are at most q(n-1) < N roots. Let 1 <= K <= N-1. If q does not divide K, then sum y^K|y|^{2P} = 0 over the q-th roots of each x_j, and G_K = 1 will do. If K = qk, then k <= (N-1)/q < n. Put G_K(t) = g_k(t^q). Then deg G_K <= q(n-1-k) = q(n-1)-K <= N-1-K, G_K(0) > 0, and sum_y y^K G_K(|y|^2) = q sum_j x_j^k g_k(|x_j|^2) = 0. Finally y has coordinates that are 0 and coordinates that are not, so it is not a regular N-gon.

**All N >= 123.** Let q = ceil(N/122), n = ceil(N/q). Then q(n-1)+1 <= N <= qn, n <= 122, and N/q > 122N/(N+122) > 61, so n >= 62. Together with the certificates: **for every n >= 45 part (ii) is true with the bound deg g_k <= n-1-k.**
(Without a zero coordinate the lemma still gives N = qn; so the set of n without rigidity is closed under multiples, and the set of n with rigidity under divisors.)

**Direct evaluation.** n = 48: explicit g_k, degree exactly n-1-k, smallest coefficient 1, largest 2.7e4: max_k |E_k(x)|/(sum of moduli) = 1.2e-61 with 60 digits. N = 123 and N = 124 from n = 62, q = 2: 4.2e-30 with 30 digits.

**How the points were found.** Maximisation of the two-sided margin min_{k<=n-2} min(max_p S, -min_p S)/sum|x_j|^{k+2p} under the equation for k = n-1, by sequential linear programming from structured random starts and by continuation in n. Shape of the points: 33 to 39 per cent of the coordinates form a cluster near the positive axis with moduli around 0.9 of the largest one, then there is a gap (up to 0.19–0.23 of the full angle on each side), and the others lie on an arc of nearly constant modulus with nearly equal spacing. Script 4 finds a counterexample for n = 48 from structured random starts, without stored data, in 21 s (margin 2.1e-4).

## 4. The range 10 <= n <= 44: numerical evidence only

(scripts 4 and 5; local optimisation, so these are not proofs)

(a) *How large must the degrees be for small n?* Let D be the smallest number for which some x that is not a regular n-gon admits real exponents k <= sigma <= 2D-k (so roughly deg g_k <= D-k); a counterexample with the bound needs D = n-1. Smallest D found for mirror-symmetric points (scripts, and longer runs of the same programs):

| n | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 20 | 30 | 36 | 42 | 44 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| (n-1)/D | .006 | .004 | .082 | .183 | .204 | .196 | .201 | .200 | .280 | .319 | .443 | .740 | .854 | .966 | .986 |

Without symmetry (n = 5,...,12, one minute per n, about 1100 to 11000 starts) nothing better was found: .005, .0001, .081, .180, .124, .131, .115, .140. With one coordinate equal to 0 no solution was found for n <= 9 with any D, and only worse ones for n = 10, 11, 12 (.042, .043, .064). Coinciding points were allowed in all searches, and they occur in the best points for 7 <= n <= 12.

(b) *Best margin at the degree bound D = n-1* (structured starts; a positive number would be a counterexample):

| n | 16 | 20 | 25 | 30 | 35 | 40 | 42 | 43 | 44 | 45 | 46 | 47 | 48 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| margin | -.030 | -.021 | -.013 | -.0071 | -.0031 | -.0011 | -.0005 | -.0005 | -.0002 | +.00006 | +.00012 | +.00023 | +.00044 |

With one zero coordinate the best margins are negative for 54 <= n <= 61 and positive from n = 62 on.

(c) A least-squares search without symmetry with the exact degrees n-1-k (Levenberg–Marquardt, 20000 random starts for each n = 5,...,13) found only regular n-gons. The rest of the starts did not converge: the number of starts that ended at a regular n-gon falls from 16306 (n = 5) to 7941 (n = 13). So this is weaker evidence than (a) and (b).

So I expect rigidity for 10 <= n <= 44, but this is not proved.

## 5. The quoted facts of the draft that I checked on the way

- E_k(.;H) = sum_j x_j^k g_k(|x_j|^2) with g_k(t) = sum_l gamma_{k,l} t^l (H+1+t)^{m-2l-k}: degree of the l-th term is m-k-l, so deg g_k = n-1-k; the coefficients are nonnegative for H >= -1, and g_k(0) = gamma_{k,0}(H+1)^{m-k} > 0 for H > -1. Correct.
- "The degrees of the polynomials g_k in the proof are large": the largest exponent is p_1 = a^{2N-1} with a -> infinity. Correct.
- The systems in Section 3 have all properties listed in the introduction (section of the same bundle, nondegenerate regular n-gons of index +1, polynomials with nonnegative coefficients) and in addition the right degrees. So for n >= 45 the sentence "One has to use more about these polynomials" is true even if the degrees are given; for 5 <= n <= 9 the bound on the degrees is all that has to be added.

## 6. Issue and replacement text

**Issue 1 (minor).** Part B, after the proof of (ii): "we do not know whether part (ii) remains true with this bound on the degrees." For n = 5 the answer follows from Proposition prop:criterion of the paper itself; for n <= 9 and for n >= 45 it is now known. Replace the last two sentences of the paragraph by:

```latex
The degrees of the polynomials $g_k$ in the proof are large, whereas the polynomials which belong to $E_k(\cdot\,;H)$ have degree at most $n-1-k$. With this bound on the degrees part (ii) is false for small $n$ and true for large $n$. Let $n=5$ and $\deg g_k\le4-k$. We use Proposition~\ref{prop:criterion} with $f_k(r)=r^kg_k(r^2)$ and $w(r)=r^4$. Then $f_k(r)/w(r)$ is a combination of powers $r^a$, $|a|\le4-k$, with nonnegative coefficients, so that $|L_k|\le(4-k)\tau$ with $\tau=|\log\frac rs|$. Since $\cosh(a\tau)-1\le\frac{a^2}{16}(\cosh4\tau-1)$ for $0\le a\le4$, we get, with $y^-=\max(0,-y)$,
\[
  V(r,s,\theta)\ge F_5(\theta)+(\cosh4\tau-1)\Bigl(1-\tfrac9{10}(\cos\theta)^--\tfrac3{10}(\cos2\theta)^--\tfrac1{20}(\cos3\theta)^-\Bigr).
\]
The last factor is at least $\frac1{20}$ if $\cos2\theta\ge0$, and larger than $\frac1{100}$ if $\cos2\theta<0$, because then $|\cos\theta|<\frac1{\sqrt2}$. So $V>0$ for $r\ne s$, and all zeros $x\ne0$ are regular $5$-gons. A refinement of this argument gives the same for $n\le9$. On the other hand, for every $n\ge45$ there are polynomials $g_k$ of degree at most $n-1-k$ with nonnegative coefficients and $g_k(0)>0$ for which $\mathcal E$ has a zero $x\ne0$ that is not a regular $n$-gon. For $45\le n\le122$ such points were found by computer and verified in exact arithmetic; the other $n$ are reduced to these by taking $q$-th roots of the coordinates and adding coordinates $0$. For $10\le n\le44$ we do not know the answer.
```

If the refinement (Section 2) and the transfer lemma (Section 3) are not to be included, the sentences about n <= 9 and n >= 45 should refer to the programs and to this report, or be restricted to n = 5 and to one certified example. A certified example without zero coordinates, for instance n = 48, gives all multiples of 48 by the same argument with q-th roots.

Optional addition in Part A, after "such as the positivity of the pair kernel.": "For $n\ge45$ this remains so if also the degrees $n-1-k$ are prescribed (see the end of Section~\ref{sec:limits})."

## 7. Scripts (one core, no installation, no input files)

| script | content | time |
|---|---|---|
| `code/referee/L7-degree-bound_1_pairtest.py` | range of the pair test: n <= 5; failure for n >= 6 | 1 s |
| `code/referee/L7-degree-bound_2_refinedtest.py` | identity, lemma and V* >= W (numerically), exact proof of W > 0 for n <= 9, failure at n = 10 | 3 s |
| `code/referee/L7-degree-bound_3_certificates.py` | exact certificates for n = 45,...,122, transfer to all N >= 123, explicit systems for 48, 123, 124 | 13 s |
| `code/referee/L7-degree-bound_4_search.py` | search with mirror symmetry, n = 5,...,12 and n = 48 (contains a C program) | 55 s |
| `code/referee/L7-degree-bound_5_search_general.py` | search without symmetry, n = 5,...,10 (contains a C program) | 50 s |

What is rigorous: Sections 1, 2, 3 (scripts 1–3 use exact integer or rational arithmetic for the statements marked as proved). What is not: Section 4. The longer runs quoted there used the same optimisation programs with more time, basin hopping and continuation in n; their logs are not part of the repository.
