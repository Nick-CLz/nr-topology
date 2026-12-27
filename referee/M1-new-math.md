# Report M1-new-math: the mathematics that is new since the last referee round

Object: the new version of `paper/main.tex`, compared with the version that the referees have read, and the list of changed paragraphs. My part is

(a) the case n <= 5 of Theorem 9.1 (`thm:kernelneg`), (b) Remark 8.4 (`rem:twomoduli`), (c) Remark 8.5 (`rem:degree`), (d) Remark 10.4 (`rem:topform`) and the sentence after Theorem 1.3 (`thm:topology`) that refers to it, (e) Remark 8.6 (`rem:three`), (f) the half-sentences added to the proof of Theorem 1.6 (`thm:limits`).

**Verdict: correct with minor fixes.** Every statement in (a)-(f) is true and every proof is complete up to half-sentences. I found no fatal issue and no gap. Six small points are listed in Section 7; none of them touches a proof.

One remark on the assignment: it mentions "the given example of functions and the negative value of the kernel" for n = 6. The new version of the text and the list of changes contain neither an example nor a value; the remark only says that the kernel "can be negative". I therefore made an example myself (Section 3); it confirms the claim.

Scripts: `code/referee/M1-new-math_*.py` (one core, fixed seeds).

| script | content | time |
|---|---|---|
| `_1_smallV` | (a): exact weights, brackets on 2 000 001 angles, both inequalities on a grid, worst admissible L_k | 3 s |
| `_2_twomoduli` | (b): the facts on M_Z, the chain of inequalities, search for zeros with two moduli, the zero for n = 5 with 60 digits | 11 s |
| `_3_degree` | (c): hypothesis and bound on L_k, identity of Proposition 3.1, V > 0 on a grid, zeros of random systems, the example for n = 6 | 39 s |
| `_4_topform` | (d): classes of labelled n-gons, zeros for all real H, indices of all zeros for n = 3, 4 | 22 s |
| `_5_three` | (e): symbolic and numerical check of Remark 8.6 | 3 s |
| `_6_limits` | (f): identities, the intermediate claims of the cases (d) and (e), grids for n = 3, 4, part (ii) | 7 s |
| `_7_search` | (c): attempt to refute the remark with the best possible coefficients, with a positive control | 21 s |

## 1. (a) Theorem 9.1 for n <= 5

*Derivation.* g_k has degree m-k and nonnegative coefficients, so 0 <= C g_k'(C) <= (m-k) g_k(C). Integration of beta_k dC/C from C_2 to C_1 gives 0 <= L_k <= (m-k) tau. As g_m = 1, L_m = 0. Subtracting F_n = 1 + 2 sum c_k cos k theta we get

V = F_n + (cosh m tau - 1) + 2 sum_{k<m} c_k (cosh L_k - 1) cos k theta.

First inequality of `eq:smallV`: cos u >= -(cos u)_- and cosh L_k - 1 >= 0. Second inequality: (cosh x tau - 1)/x^2 = sum_{i>=1} tau^{2i} x^{2i-2}/(2i)! is nondecreasing in x > 0; with x = m-k < m this gives cosh L_k - 1 <= cosh((m-k) tau) - 1 <= ((m-k)^2/m^2)(cosh m tau - 1). Only |L_k| <= (m-k) tau is used, as the text says (k = m included).

The weights 2 c_k (m-k)^2/m^2 are 1/3 for n = 3; 2/3, 1/9 for n = 4; 9/10, 3/10, 1/20 for n = 5. So the bracket is at least 2/3 and 2/9 for n = 3, 4. For n = 5: if cos 2 theta >= 0 it is at least 1 - 9/10 - 1/20 = 1/20; if cos 2 theta < 0, then |cos theta| < 1/sqrt 2 and it is larger than 13/20 - 9/(10 sqrt 2) = 0.013604 (positive: exact sign). Both ranges together cover all theta, and the end points cos 2 theta = 0 belong to the first one.

*Strictness.* For tau > 0 the factor cosh m tau - 1 is positive, the bracket is positive and F_n >= 0, so V > 0. For tau = 0 we have V = F_n, which vanishes at 2 pi l/n; but the theorem has C_1 > C_2, Remark 8.5 has r > s, and the proof of Proposition 9.2(ii) treats tau = 0, l > 0 separately. For n = 2 the sum is empty and V = F_2 + cosh tau - 1 > 0; the section assumes n >= 3, so this case is needed only for Remark 8.5 (issue 2).

*Numbers.*
* Minimum of the bracket on 2 000 001 angles: 1, 2/3, 1/3, 1/20 for n = 2, 3, 4, 5 (at theta = pi for n = 3, 4, 5). For n = 5 and cos 2 theta < 0 the infimum is 1 - 9 sqrt 2/20 = 0.3636. For n = 6 the bracket becomes negative (-0.2267), so the argument does stop at n = 5.
* With the true L_k on a grid of 133 values of C_2, 100 values of tau and 1448 angles, both inequalities hold (largest violation 2.2e-16). The smallest value of V/(F_n + cosh m tau - 1) is 1, 0.766, 0.444, 0.380 for n = 2, 3, 4, 5.
* With the worst L_k that |L_k| <= (m-k) tau allows (1000 values of tau, 7201 angles), the smallest value of this quotient is 1, 0.763, 0.333, 0.230. 2 million random (tau, theta, L) for each n: no value V <= 0.

## 2. (b) Remark 8.4: at least three moduli

*Derivation.* M_Z = sum_{z in Z} v_z v_z^* with v_z = (z^a)_{0<=a<n}; hence M_Z is positive semidefinite of rank at most |Z| with trace n|Z|, and by Cauchy-Schwarz for the eigenvalues tr M_Z^2 >= n^2|Z|.

Vanishing coordinates contribute 0 to every equation because k >= 1. So with two moduli r > s we have |Z| + |Z'| <= n, with equality only if no coordinate vanishes, and the proof uses only n - |Z| >= |Z'|. From r > s, g_k(r^2) >= g_k(s^2) > 0 and k >= 1 we get q_k >= (r/s)^k > 1. The relation holds for the entries with a-b = -k by conjugation, and |a-b| takes only the values 1,...,n-1. Therefore

tr(M_Z M_Z') = n|Z||Z'| - sum_{a != b} q_{|a-b|} |(M_Z)_{ab}|^2 < n|Z||Z'| - sigma <= 0,

where the strict sign needs sigma > 0; this follows from sigma >= n|Z|(n-|Z|) >= n|Z||Z'| > 0. The trace of a product of two positive semidefinite matrices is nonnegative: contradiction.

One modulus: the equations give M_Z = |Z| I, which has rank n; so |Z| = n and no coordinate vanishes. That x is then a regular n-gon is clear, but the reason is not given: the columns v_z are orthogonal as well, so sum_a (z/z')^a = 0, that is (z/z')^n = 1 and z != z' (or: Newton's identities). An optional half-sentence.

The remark in brackets is right: for n = 5 the construction has N = 3 sets and the radii 1, exp(-a^{-4}/2), exp(-a^{-2}/2), which are different.

*Numbers.* 20 000 random families: no violation of the four facts. 40 000 random (Z, q > 1, |Z'| <= n - |Z|): the value that the equations would force on tr(M_Z M_Z') is always negative. Least-squares search for zeros with two moduli, q_k >= 1.05, all pairs with |Z| + |Z'| <= n, n = 3,...,7: the largest residual never falls below 0.042; if q_k may tend to 1 it falls to 1e-9, as it should. The zero for n = 5 (a = 32, 60 digits): all coefficients positive, relative residuals below 6e-59, three moduli.

## 3. (c) Remark 8.5: the degree bound

*The hypotheses of Proposition 3.1.* f_k(r) = r^k g_k(r^2) is positive on (0, infinity), f_k(0) = 0 by the convention in brackets, w(r) = r^m is positive. The proposition needs the equations for all k = 1,...,m, and all of them are available. It needs no continuity or differentiability, so none is missing in the remark. The normalisation is right: L_k = (k-m) log(r/s) + log(g_k(r^2)/g_k(s^2)), and the constant term of V is cosh(m log(r/s)), the same as in `eq:smallV`.

*The hypothesis on g_k.* For r > s: L_k >= -(m-k) tau if and only if g_k(r^2) >= g_k(s^2); L_k <= (m-k) tau if and only if r^{2(k-m)} g_k(r^2) <= s^{2(k-m)} g_k(s^2). So the two hypotheses together are equivalent to |L_k| <= (m-k) tau for all r > s. For k = m they say that g_m is constant. A nonzero polynomial with nonnegative coefficients satisfies them if and only if its degree is at most m-k. Hence "(ii) is false for n = 5 with this bound" follows.

*Degenerate zeros.* The proof of Proposition 3.1 covers x_j = 0 (the right-hand side -(n-n') sum w^2 would be negative) and x_i = x_j (F_n(0) = n > 0 would be a positive term). So such zeros are excluded, too.

*Numbers for n <= 5.*
* 20 000 random systems, polynomials and functions that are not C^1: no violation of |L_k| <= (m-k) tau; the bound is nearly attained 9645 times.
* The identity behind Proposition 3.1 for these f_k and w, 3000 random x, also with x_j = 0 and x_i = x_j: relative error at most 1.2e-15.
* V on 20 million points for each n with random admissible g_k: smallest V/(F_n + cosh m tau - 1) = 1, 0.763, 0.333, 0.230 for n = 2, 3, 4, 5.
* 677 zeros of random admissible systems, n = 2,...,5: all are regular n-gons.
* Search with the best possible coefficients (`_7_search`): for given points one can decide exactly whether admissible coefficients exist; F is the distance from that situation. In 600 chains for each n the quotient F/(distance from the regular n-gons) did not fall below 0.337, 0.170, 0.146 for n = 3, 4, 5. Control without the degree bound (n = 5, exponents 0, 170, 3000): the quotient falls to 6e-4, and 7 of 300 end points give irregular zeros with positive coefficients, for instance with the angles +-41.17, +-105.26, 180 degrees and three moduli. From random starts the control finds nothing; only the structured starts have this power.

*n = 6.* The claim is true. The bracket argument suggests theta = pi and L_1 = -4 tau, L_3 = -2 tau, L_2 = L_4 = 0. If g is palindromic of degree exactly m-k and rs = 1, then L_k = 0. This gives the following example with nonnegative coefficients, degrees at most 5-k and g_k(0) = 1:

g_1 = g_3 = g_5 = 1, g_2(u) = 1 + u^3, g_4(u) = 1 + u, r^2 = 3/2, s^2 = 2/3, theta = pi.

By hand: V = cosh 5t - (5/3) cosh 4t - cosh 2t + 5/3 with t = log(3/2), that is (60073 - 68170 + 20736 - 20952 + 10368 - 5184)/15552 = -3129/15552 = **-1043/5184 = -0.20120**. The script confirms this in exact arithmetic by two routes. The minimum of this function of t is -0.21182 at t = 0.36978, and it is negative for 0 < t < 0.5038. (With g_2 = u + u^2 the value is the same.) For n = 7,...,11 the bound |L_k| <= (m-k) tau does not suffice either.

## 4. (d) Remark 10.4 and the sentence after Theorem 1.3

*The implication for every real H.* The section is smooth for every real H, because the E_k are polynomials in x and its conjugate. If all zeros are nondegenerate, they are isolated, hence finite in number; if all indices are +1, their number is the Euler number 1*2*...*(n-1) = (n-1)!. A regular n-gon is a zero for every real H: sum_j (H+|z-x_j|^2)^{n-1} is a trigonometric polynomial of degree less than n and invariant under rotation by 2 pi/n. This uses neither H >= -1 nor nondegeneracy, so it also holds for those (H, rho) for which the regular n-gon is a degenerate zero; there the hypothesis of the remark fails and nothing is claimed. The labelled regular n-gons of norm rho form n!/n = (n-1)! classes. So there is no room for other zeros. The argument is complete.

*The converse for H >= -1.* If all solutions of norm rho are regular n-gons, Lemma 8.1 applies (for H >= -1 the g_k are polynomials with nonnegative coefficients) and gives nondegeneracy. It does not give the sign of the index. The sign follows by the same counting: (n-1)! indices +-1 with the sum (n-1)! are all +1. It is also shown in the proof of Theorem 1.5(i). The half-sentence is missing (issue 3).

*The sentence after Theorem 1.3* is correct, and its reference is right.

*The last sentences of the remark.* For n = 3 the claim "can be verified directly" is right: on the conic E_2 = 0, which is the sphere S^2 of the vectors n = u x v, the component E_1 is, up to a positive factor, the tangential part of Y, that is the gradient of Phi, and the complex orientations agree with that of S^2.

*Numbers.*
* Classes by enumeration: 2, 6, 24, 120, 720 for n = 3,...,7. 200 random labelled regular n-gons for each n with H ~ N(0,10): relative |E_k| at most 2.7e-16.
* Indices of regular n-gons: +1 in all 5000 cases with H >= -1. For H < -1 always +1 if n is odd (the determinant is a product of squares (a_k a_{n-k} - b_k b_{n-k})^2), and sometimes -1 for n = 4, 6.
* All zeros on 17 spheres (n = 3 and 4): the sum of the indices is 2 or 6 in each case. Examples: n = 3, H = -2, rho^2 = 2.5: 2 regular (+1), 6 others (+1), 6 others (-1). n = 4, H = -2, rho^2 = 3.3: 6 regular (-1), 24 others (+1), 12 others (-1). Whenever all indices are +1, all zeros are regular n-gons.

## 5. (e) Remark 8.6

Verified by hand and symbolically: E_2 and E_1 up to constant factors; |x_j|^2 = rho^2 (1-n_j^2)/2; E_1 = 0 if and only if Y is a multiple of n; Y = grad Phi; the second derivative of Phi along great circles is -sum (rho^2 n_j + kappa) t_j^2; at a critical point all Y_j > 0 (also for s = 0), so the numbers rho^2 n_j + kappa have the sign of kappa and the form is definite.

The new wording is correct: at a nondegenerate maximum or minimum on a surface the determinant of the Hessian is positive, so the gradient field has index +1 in both cases, and the number of critical points is chi(S^2) = 2. "Nondegenerate" is justified by definiteness.

For H < -1: ab = -1 - 2s/rho^2 = -1 + 2/q with q = rho^2/(-1-H), and |ab| <= 1/(2 sqrt 2) gives (16 - 4 sqrt 2)/7 <= q <= (16 + 4 sqrt 2)/7, that is 1.47759 <= q <= 3.09384. The end points belong to a = 1/2, b = +-1/sqrt 2, so a != b there. The value ab = 1/3 occurs for a = b, but also for a^2 = 1/6, b^2 = 2/3.

Numbers: 15 pairs (s, rho^2), also with s = 0: exactly two critical points, definite Hessian, winding number +1. H < -1: 14 critical points inside the interval (8 at q = 3/2, where the triangles are degenerate), 2 outside, checked up to a distance 0.001 from the end points; the signs of the Hessian determinants add up to 2.

## 6. (f) The additions to the proof of Theorem 1.6

I compared the new section with the draft that the earlier referees read, and then went through the whole proof again. The additions are all correct:

* "its coordinates do not all have the same modulus" (r_1 = 1 > r_2, both sets nonempty);
* "because r -> r^k g_k(r^2) is strictly increasing" (k >= 1, g_k nondecreasing and positive);
* "We may replace x by e^{i theta} x or by its conjugate" (E_k is multiplied by e^{ik theta} or conjugated, since the g_k are real; the weights stay the same);
* case (c), "also if alpha = 45 degrees (then P_2 = -i(w_4 - w_3))": here cos 2 alpha = 0 and the second observation does not apply; P_2 != 0 gives w_4 > w_3 and the argument -90 degrees = -2 alpha;
* case (d), "Then tau' <= Delta <= tau, so Delta lies between 0 and delta": from sigma, rho >= 0;
* case (e), eta < 0, "the difference of two such numbers lies strictly between 0 and 180 degrees": the intervals (-|eta|, alpha') and (-180 + alpha', -|eta|) give a difference in (0, 180);
* the names "first" and "second observation" are used consistently; "C^1" in the introduction agrees with Lemma 8.1.

Numbers: all displayed equations of the cases (d), (e) are identities (computer algebra). 294 478 random data that admit ordered positive weights for k = 1, 2: no violation of the claims on delta and Delta, and none admits weights for k = 3. Case (e), 6 million random data: none with eta < 0 is admissible for k = 1, 2; for eta = 0 only phi = 0; for eta > 0 always 0 <= phi < alpha' + eta, and k = 3 is impossible. A grid of 5.8 million triples (alpha, delta, Delta) for n = 4 and of 2.1 million pairs for n = 3 contains no admissible point. Part (ii): closed forms, signs, Q > 0 and the second-order terms for n = 5, 7, 8,...,40, and the ten numbers for n = 6: no failure.

## 7. Issues (all minor)

1. **Remark 8.5, "For n = 6 the kernel with this weight can be negative for polynomials with nonnegative coefficients and degrees at most n-1-k"**: true, but neither a reason nor an example is given, and the reader cannot see it from the text. Add the example of Section 3: "for instance, for $g_1=g_3=g_5=1$, $g_2(u)=1+u^3$, $g_4(u)=1+u$, $r^2=\frac32$, $s^2=\frac23$ and $\theta=\pi$ we have $V=-\frac{1043}{5184}$".
2. **Remark 8.5, "let n <= 5"**: includes n = 2, but the bounds after `eq:smallV` are given for n = 3, 4, 5 only, in a section with n >= 3. Add "(for $n=2$ the sums in it are empty)" after "which uses nothing else".
3. **Remark 10.4, "For H >= -1 the converse is true by Lemma 8.1"**: the lemma gives nondegeneracy, not the index. Replace by: "For $H\ge-1$ the converse is true: by Lemma~\ref{lem:nondeg} the $(n-1)!$ zeros are then nondegenerate, and their indices, which are $\pm1$, add up to $(n-1)!$. For these $H$ the condition is satisfied by Theorem~\ref{thm:topneg}."
4. **Section 9.1, "The first one ... works for n <= 29 and uses a computation ... Both use the following consequence of Lemma `lem:stieltjes`"**: not up to date for n <= 5, where neither the computation nor Lemma 9.3 is used. Write "works for $n\le29$ and uses a computation if $n\ge6$" and "For $n\ge6$ both use".
5. **Remark 10.4, "we know no proof that avoids the pair kernel"**: by Sections 1.3, 1.4 and 3 the proofs for n <= 18 in [MathRepo] and [Shmalo] use the directed test and not the (symmetric) pair kernel. Section 1.4 has the right wording: "and all proofs known to us use a test built from the Fej\'er kernel".
6. **Abstract** (new text, not in my list, but it is the summary of Theorem 1.6): "with polynomials g_k with nonnegative coefficients. For n <= 4 every such system has only the regular n-gons as solutions" is false if some g_k is the zero polynomial: n = 3, g_1 = 1, g_2 = 0, x = (1,-1,0). Write "with nonzero polynomials $g_k$ with nonnegative coefficients". The theorem itself requires g_k > 0 on (0, infinity).

Not checked: whether the proof of Remark 8.4 is really contained in the notes [Sniper], and the part of Section 9 for n >= 6.
