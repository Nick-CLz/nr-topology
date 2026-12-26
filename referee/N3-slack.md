# N3-slack: steps 2 and 3 of notes/NEGATIVE-SHIFTS-handoff.md

Verifier N3-slack, one adversarial pass. Part: step 2 (interpolated exponents, V >= F_n + M + S) and step 3 (slack S > 0).
**Verdict for this part: VERIFIED.** No error and no gap that affects a statement; five minor remarks for the write-up
(Section 2). Steps 1 and 4-8 are outside this part (what steps 2-3 need from step 1 is re-proved in 3.1).

## 1. Checked statements

| # | Statement of the handoff (steps 2 and 3) | Verdict | How it was checked |
|---|---|---|---|
| a1 | Definition: tb_k = b_e(.;k^2) on (0,2), = beta_k on [2,inf), Lambda_k = int tb_k dC/C, for 0 <= k <= m. Well defined (g_e(.;k^2) >= 1), 0 <= tb_k <= beta_k <= m-k, tb_k = beta_k when m-k is even, continuous at C = 2 | VERIFIED | PROVED (3.1, 3.2); NUMERICAL selftest T5, T6 |
| a2 | 0 <= Lambda_k <= L_k; equality if m-k even or C_2 >= 2 (in fact: if and only if). Both parities of m; k = 0 (even m: Lambda_0 = L_0; odd m: Lambda_0 < L_0 when C_2 < 2); k = m (Lambda_m = L_m = 0) | VERIFIED | PROVED (3.2); NUMERICAL chain script, links a2, every pair and every k |
| b | V >= F_n + M + S. Exactly: V - F_n - M - S = 2 sum_{k in O} c_k (cosh L_k - cosh Lambda_k)(1 + cos k theta) >= 0 | VERIFIED | PROVED (3.2); EXACT sympy with symbols L_k, Lambda_k, theta for m = 2..9 (A6); NUMERICAL at 7 angles for every pair |
| c1 | Riccati equation (R); zeta * dot d = -d [zeta (b_o + b_e) + 2m-1-zeta]; at d = 1: zeta * dot d = -(2 zeta b_e + 2m-1) | VERIFIED | by hand; EXACT sympy (A3) |
| c2 | Start: d = 1 - (2m^2+2m-1-2nu) C^2/12 + O(C^4), hence d -> 1- as C -> 0 for every nu <= m^2 (coefficient >= (2m-1)/12) | VERIFIED | EXACT sympy (A4); NUMERICAL at C = 1e-12 (D6) |
| c3 | Fact (a): 0 < b_o - b_e < 1 on (0,2) for every real nu <= m^2, including nu = m^2 (b_e = 0 there) | VERIFIED (remark R1 on the proof sketch) | PROVED in two ways (3.3: the barrier argument of the handoff completed; an independent direct proof); NUMERICAL 18919 points (m, nu, C) at 45 controlled digits, dense scans, sensitivity test |
| d1 | g_k solves the ODE with nu = k^2 and is a positive multiple of g_e(.;k^2) (m-k even) or g_o(.;k^2) (m-k odd) (from step 1, needed for a1) | VERIFIED | by hand; EXACT (A1 with symbolic m, A2 for all m <= 80); NUMERICAL T5 |
| d2 | Fact (b): beta_k nondecreasing; beta_k(2) = mu_k = (m^2-k^2)/(2m-1); 0 <= beta_k <= m-k; beta_0 < m | VERIFIED (remark R3: beta_0 < m needs m >= 2) | PROVED (3.4); EXACT rational arithmetic (B1 m <= 200, B2 m <= 60, B3 262432 evaluations, B4) |
| d3 | Lambda_0 <= L_0 for both parities; L_k <= B_k <= B; 0 <= Lambda_0 <= L_0 <= B | VERIFIED | PROVED (3.2, 3.5); NUMERICAL links i3 |
| e1 | cosh L_k - cosh Lambda_k <= q sinh(B_k) (mean value theorem, L_k - Lambda_k < q, L_k <= B_k, sinh increasing) | VERIFIED | PROVED (3.5); NUMERICAL links e1, the three sub-steps separately |
| e2 | sinh(B_k) <= (B_k/B) sinh B | VERIFIED | PROVED (3.5); EXACT series (A7b); NUMERICAL link e2 |
| e3 | cosh(m tau) - cosh(Lambda_0) >= cosh(B + lam q) - cosh B, with m tau = B + lam q, lam = m - mu_0 | VERIFIED | PROVED (3.5); EXACT identity (A8); NUMERICAL link e3 |
| e4 | Taylor step: cosh(B + x) - cosh B >= (sinh B/B) x (B + x/2) for B > 0, x >= 0 | VERIFIED | PROVED (3.5); EXACT Taylor coefficients (A7); NUMERICAL link e4 |
| e5 | S >= (q sinh B/B) [ q ((m^2-mu_0^2)/2 - 2 Sig1) + p (m(m-mu_0) - 2 Sig2) ] | VERIFIED | PROVED (3.5); EXACT algebra (A8); NUMERICAL link e5 |
| e6 | Sig1 <= Sig2 <= m^2(2m+3)/(12(m+1)) (Hermite-Hadamard for t(t+1), odd j = m-k) | VERIFIED | PROVED (3.5); EXACT for m = 2..3000 and closed forms for both parities (A9) |
| e7 | Both brackets positive for m >= 7; the first reduces to m^2-7m+1 > 0, the second to 2m^2-4m-3 > 0. Exact range of the argument as written: m >= 7 | VERIFIED (remark R2) | EXACT (A10): with the bound, bracket1 = m^3(m^2-7m+1)/(6(m+1)(2m-1)^2), bracket2 = m^2(2m^2-4m-3)/(6(m+1)(2m-1)) |
| e8 | q = 0: S = cosh(m tau) - cosh(L_0) > 0 | VERIFIED | PROVED (3.5); NUMERICAL link "q=0" |
| g | Conclusion of step 3: S > 0 for all C_1 > C_2 > 0 and every m >= 7 | VERIFIED | PROVED (3.5) |
| h | Side remark "team report P2 has all m >= 2": S > 0 also for 2 <= m <= 6 | VERIFIED | PROVED (3.6): m >= 3 by the same chain with the exact sums Sig1, Sig2 (EXACT A10, A11); m = 2 by a separate short argument; NUMERICAL 295 pairs, m = 2..6 |
| f | Numerics with the true functions: S > 0 and every link above for all m = 7..60 and for m = 61, 80, 100, 101, 151, 200, in all regimes | VERIFIED (no violation; NUMERICAL) | chain script: 2910 pairs; grid script: 1236 pairs (m = 7, 8, 29, 30); limit tau -> 0: m = 2..60 on 10015 points (m, C); precision raised until every tiny quantity is resolved (up to 1770 digits); mutation test of the tests |

Last column: PROVED = complete hand argument, written out in Section 3. EXACT = decided by exact integer, rational or
symbolic computation of the named script. NUMERICAL = high precision floating point with the true functions (evidence only).

Notation (as in the handoff): n = m+1, c_k = 1 - k/n, g_k(C) = [w^k](C+w+1/w)^m, beta_k = C g_k'/g_k, tau = log(C_1/C_2),
L_k = log(g_k(C_1)/g_k(C_2)), v = m^2 - nu, zeta = 4/C^2 - 1, dot = C d/dC; g_e, g_o = even and odd solution of
(C^2-4)g'' + (1-2m)Cg' + (m^2-nu)g = 0 with g_e(0) = 1, g_o'(0) = 1; b_e, b_o their logarithmic derivatives C g'/g;
d = b_o - b_e; W = (1 - C^2/4)^(m-1/2); mu_k = (m^2-k^2)/(2m-1); lam = m - mu_0 = m(m-1)/(2m-1); O = {0 < k < m, m-k odd};
q, p = lengths of [log C_2, log C_1] below and above log 2; B = mu_0 q + m p; B_k = mu_k q + (m-k) p;
Sig1 = sum_{k in O} c_k mu_k, Sig2 = sum_{k in O} c_k (m-k);
F_n = sum over -m <= k <= m of c_(abs k) e^{ik theta} (Fejer kernel; it is not defined in the handoff).

## 2. Details for what is not plainly VERIFIED: remarks R1-R5 (all minor; no statement has to be changed)

R1. Step 3(a), proof sketch. "At d = 1: zeta * dot d = -(2 zeta b_e + 2m-1) < 0; d -> 1- at C -> 0" gives d < 1 only together
with b_e >= 0 on (0,2); and 0 < d needs the Wronskian and g_e, g_o > 0. Both facts hold for nu <= m^2 (3.1), but the handoff
does not state them (for nu slightly above m^2 one has b_e < 0 near 0). Simpler for the paper is the direct proof in 3.3:
d = C W/(g_e g_o) <= C W / int_0^C W < 1, which needs neither the expansion at C = 0 nor a barrier.

R2. Step 3, range of m. "Both brackets are positive for m >= 7" is exact for the brackets in which Sig1 AND Sig2 are replaced by
the Hermite-Hadamard bound: then bracket1 <= 0 for m = 2,...,6 (and > 0 from m = 7: value 343/8112 at m = 7, 26.6 at m = 29),
bracket2 <= 0 only for m = 2. Since p may be 0, bracket1 > 0 is needed, so the argument as written starts exactly at m = 7.
With the exact sums the same chain works for every m >= 3 (at m = 29: bracket1 = 144.4); m = 2 needs a separate argument (3.6).
For the target m >= 29 nothing changes. The write-up should say that the bound is used for both sums and give the two closed forms.

R3. Step 3(b), wording. "beta_k nondecreasing (polynomial with nonnegative coefficients)": the polynomial is g_k; the
monotonicity of beta_k = C g_k'/g_k is the variance (Cauchy-Schwarz) identity of 3.4. "beta_0 < m" needs m >= 2 (for m = 1,
beta_0 = 1 = m). The chain also uses Lambda_k >= 0 (k in O) and Lambda_0 >= 0, because cosh and sinh are monotone only on
[0,inf); this is in step 2 and should be quoted where it is used.

R4. Step 2, wording. F_n is not defined in the handoff, and the range of k in M (and F_n) is -m <= k <= m. "Equality if" is in
fact "if and only if". For odd m the exponent Lambda_0 is built from the EVEN solution although g_0 is odd, so Lambda_0 < L_0
when C_2 < 2. This is intended (the k = 0 term of V is cosh(m tau), and the difference is absorbed in S), but a reader will ask;
one sentence is useful.

R5. Information. The correction recorded at the end of the handoff ("b_e <= v/(2m-1) holds only for v >= 2m-1") does not touch
steps 2-3: the chain bounds Lambda_0 through Lambda_0 <= L_0 <= B, i.e. through beta_0 <= mu_0 below 2, and for nu = k^2 (all
that steps 2-3 use) b_e(.;k^2) <= beta_k <= mu_k holds anyway.

## 3. The re-derivation (what PROVED refers to)

### 3.1 What steps 2-3 need from step 1, proved directly for v = m^2 - nu >= 0

(F1) Self-adjoint form (checked in A5): with P(C) = (4 - C^2)^(1/2-m), every solution satisfies
(P g')' = v (4 - C^2)^(-m-1/2) g on (-2,2).

(F2) Let nu <= m^2. g_e(0) = 1, g_e'(0) = 0. On any interval [0,c) on which g_e > 0, (P g_e')' >= 0 and P g_e' = 0 at 0, so
g_e' >= 0 and g_e >= 1 there; by continuity the interval is [0,2). Hence g_e >= 1, g_e' >= 0 and b_e >= 0 on (0,2)
(b_e > 0 if nu < m^2; g_e = 1 and b_e = 0 if nu = m^2). In the same way, from g_o(0) = 0, g_o'(0) = 1: P g_o' >= P(0),
i.e. g_o' >= W, so g_o(C) >= I(C) := int_0^C W(s) ds > 0 (equality iff nu = m^2), and b_o > 0.

(F3) Wronskian: g_e g_o' - g_e' g_o = W (it solves w' = (2m-1)C/(C^2-4) w, w(0) = 1). Hence d = b_o - b_e = C W/(g_e g_o) > 0 on (0,2).

(F4) G = (C+w+1/w)^m satisfies (C^2-4)G_CC + (1-2m)C G_C + m^2 G = (w d/dw)^2 G (A1), so g_k solves the ODE with nu = k^2.
g_k has the parity of m-k and positive coefficients, so g_k = g_k(0) g_e(.;k^2) (m-k even) and g_k = g_k'(0) g_o(.;k^2)
(m-k odd), with g_k(0) > 0 resp. g_k'(0) > 0. Thus beta_k = b_e(.;k^2) resp. b_o(.;k^2) on (0,2).

(The handoff's step 1 states positivity for nu < m(m+1); only nu <= m^2 is needed here and (F2) covers it.)

### 3.2 Step 2

Definition. For 0 <= k <= m: tb_k = b_e(.;k^2) on (0,2), defined because g_e >= 1; tb_k = beta_k on [2,inf). If m-k is even this
is beta_k everywhere. If m-k is odd, 0 <= b_e(.;k^2) < b_o(.;k^2) = beta_k on (0,2) by (F2), (F3). So 0 <= tb_k <= beta_k <= m-k,
Lambda_k = int_{C_2}^{C_1} tb_k dC/C is defined, and

    0 <= Lambda_k <= L_k,    L_k - Lambda_k = int over [C_2,C_1] cap (0,2) of d(C;k^2) dC/C  (m-k odd),   = 0  (m-k even).

Since d > 0, Lambda_k = L_k if and only if m-k is even or C_2 >= 2. k = m: nu = m^2, g_e = 1 = g_m, Lambda_m = L_m = 0.
k = 0: for even m, Lambda_0 = L_0; for odd m, g_0 is a multiple of g_o(.;0), tb_0 = b_e(.;0) < beta_0 below 2, Lambda_0 < L_0 if C_2 < 2.
Continuity at C = 2 (not needed in steps 2-3): the Frobenius exponents of the ODE at C = 2 are 0 and m + 1/2, so every solution
is C^1 up to C = 2 and (C^2-4)g'' -> 0 there (m >= 1); the ODE at C = 2 then gives b(2) = v/(2m-1) whenever g(2) != 0, and
g_e(2;k^2) = Gamma(1/2)Gamma(m+1/2)/(Gamma((m+1+k)/2)Gamma((m+1-k)/2)) > 0. So tb_k(2-) = mu_k = beta_k(2).

Decomposition. F_n + M = sum_{-m<=k<=m} c_(abs k) cosh(Lambda_(abs k)) e^{ik theta} = cosh Lambda_0 + 2 sum_{k=1}^m c_k cosh(Lambda_k) cos k theta.
Subtract from V = cosh(m tau) + 2 sum_{k=1}^m c_k cosh(L_k) cos k theta: the terms with m-k even cancel (also k = m), and

    V - F_n - M - S = 2 sum_{k in O} c_k (cosh L_k - cosh Lambda_k)(1 + cos k theta) >= 0,

because c_k > 0 and 0 <= Lambda_k <= L_k. The k = 0 term of V is cosh(m tau), not cosh L_0; for odd m the gap between L_0 and
Lambda_0 is therefore not in this sum but inside S, through cosh(Lambda_0). (The form of V agrees with my reading of
Proposition prop:criterion and Subsection 9.1 of the paper for the weight r^m; the reduction of the theorem to TARGET T is not part of this pass.)

### 3.3 Fact (a): 0 < d < 1 on (0,2) for every real nu <= m^2

d > 0 is (F3). For d < 1:

Proof 1 (the barrier of the handoff, completed). By A4, d = 1 - (2m^2+2m-1-2nu) C^2/12 + O(C^4), and the coefficient is
>= (2m-1)/12 > 0 for nu <= m^2; so d < 1 on some (0,eps). If d reached 1, then at the first such point dot d >= 0; but there
zeta * dot d = -(2 zeta b_e + 2m - 1) < 0, because zeta > 0 on (0,2) and b_e >= 0 by (F2). Contradiction.

Proof 2 (direct). By (F2), (F3): d = C W/(g_e g_o) <= C W(C)/I(C) < 1, since g_e >= 1, g_o >= I(C), and W is strictly
decreasing on (0,2) for m >= 1, so I(C) = int_0^C W > C W(C).

nu = m^2: b_e = 0, g_o = I, d = b_o = C W/I, in (0,1). Outside the claimed range: by the expansion, d > 1 near C = 0 for every
nu > m^2 + m - 1/2 (seen numerically at nu = m^2 + m and m^2 + m + 1/2, so the numerical test can fail); the claim's range
nu <= m^2 is safely inside the true one.

### 3.4 Fact (b)

g_k = sum_j a_j C^j, a_j >= 0, 0 <= j <= m-k. beta_k is the mean of j for the weights a_j C^j, and C d/dC beta_k is its variance:
g_k^2 * C beta_k' = sum_{i<j} a_i a_j (i-j)^2 C^(i+j) >= 0 (B2). So beta_k is nondecreasing and 0 <= beta_k <= m-k. For k = 0 and
m >= 2, g_0 contains m(m-1) C^(m-2), so beta_0 < m for every C > 0. At C = 2 the ODE gives (1-2m) 2 g_k'(2) + (m^2-k^2) g_k(2) = 0,
i.e. beta_k(2) = mu_k (B1; also g_k(2) = binom(2m, m+k)). Hence beta_k <= mu_k on (0,2], and (m-k) - mu_k = (m-k)(m-1-k)/(2m-1) >= 0.

### 3.5 The chain for S

Case q = 0 (C_2 >= 2): all Lambda_k = L_k, so S = cosh(m tau) - cosh L_0, and 0 <= L_0 = int beta_0 dC/C < m tau because beta_0 < m. S > 0.

Case q > 0. Then B >= mu_0 q > 0.
1. For k in O (and k = 0): 0 <= L_k - Lambda_k < q, by integrating 0 < d < 1 over the part of [C_2, C_1] below 2.
2. L_k <= B_k <= B for all k: beta_k <= mu_k below 2 and beta_k <= m-k above 2; mu_k <= mu_0, m-k <= m. Also 0 <= Lambda_0 <= L_0 <= B_0 = B.
3. Mean value theorem: cosh L_k - cosh Lambda_k = (L_k - Lambda_k) sinh(xi) with 0 <= Lambda_k <= xi <= L_k, so
   cosh L_k - cosh Lambda_k <= (L_k - Lambda_k) sinh L_k <= q sinh L_k <= q sinh B_k <= q (B_k/B) sinh B
   (sinh and x -> sinh(x)/x are increasing on [0,inf); 0 <= B_k <= B).
4. m tau = m(q+p) = B + lam q. As 0 <= Lambda_0 <= B: cosh(m tau) - cosh Lambda_0 >= cosh(B + lam q) - cosh B.
   Taylor with remainder: cosh(B+x) - cosh B = x sinh B + (x^2/2) cosh(xi') with xi' >= B, and cosh B >= sinh B/B (tanh B <= B); hence
   cosh(B+x) - cosh B >= (sinh B/B) x (B + x/2) for x >= 0.
5. With x = lam q and sum_{k in O} c_k B_k = q Sig1 + p Sig2:
   S >= (q sinh B/B) [ lam (B + lam q/2) - 2 q Sig1 - 2 p Sig2 ] = (q sinh B/B) [ q ((m^2-mu_0^2)/2 - 2 Sig1) + p (m(m-mu_0) - 2 Sig2) ],
   using lam mu_0 + lam^2/2 = (m^2 - mu_0^2)/2 and lam m = m(m - mu_0) (A8).
6. Sig1 <= Sig2 because mu_k <= m-k. With j = m-k (odd, 1 <= j <= m-1): c_k (m-k) = j(j+1)/(m+1). For convex f,
   f(j) <= (1/2) int_{j-1}^{j+1} f; the intervals [j-1, j+1], j odd, do not overlap and lie in [0,m]; so
   Sig2 <= (1/(2(m+1))) int_0^m t(t+1) dt = m^2(2m+3)/(12(m+1)).
   Exact values (A9): Sig2 = m(m+2)(2m-1)/(12(m+1)) for even m, (m-1)(2m-3)/12 for odd m; the bound exceeds them by m/(6(m+1))
   resp. (6m^2+2m-3)/(12(m+1)).
7. With the bound in place of Sig1 and of Sig2 (A10):
   bracket1 >= m^3 (m^2-7m+1)/(6(m+1)(2m-1)^2),    bracket2 >= m^2 (2m^2-4m-3)/(6(m+1)(2m-1)).
   For integers m >= 1 these are positive iff m >= 7 resp. m >= 3 (roots 6.854.. and 2.581..).

So for m >= 7, q > 0 (p >= 0):

    S >= (q sinh B/B) [ q m^3 (m^2-7m+1)/(6(m+1)(2m-1)^2) + p m^2 (2m^2-4m-3)/(6(m+1)(2m-1)) ] > 0.

### 3.6 Exact range of m; the cases m <= 6

- As written (both sums replaced by the bound): exactly m >= 7 (R2).
- With the exact sums (A10, A11): for even m, bracket1 = m(8m^4-17m^3-6m^2-4m+4)/(12(m+1)(2m-1)^2) and
  bracket2 = m(m-2)(2m^2+1)/(6(m+1)(2m-1)); for odd m, bracket1 = (m-1)(8m^3+7m^2+2m-3)/(12(2m-1)^2) and
  bracket2 = (m-1)(2m^2+8m-3)/(6(2m-1)). Both are positive for every m >= 3 (8m^4-17m^3-6m^2-4m+4 has only positive
  coefficients in m-3). For m = 2: bracket1 = -2/9, bracket2 = 0; the chain gives nothing.
- m = 2 (not needed for the target): g_0 = C^2+2, g_1 = 2C, S = cosh 2tau - cosh L_0 - (4/3)(cosh tau - cosh Lambda_1), with
  Lambda_1 >= p and L_0 <= (4/3) q + 2p. So S >= f(q) := cosh(2p+2q) - cosh(2p+4q/3) - (4/3)(cosh(p+q) - cosh p), f(0) = 0, and
  f'(q) >= (2/3) sinh(2(p+q)) - (4/3) sinh(p+q) = (4/3) sinh(p+q)(cosh(p+q) - 1) > 0. With the case q = 0 of 3.5: S > 0.
  (This is the argument of Proposition 5.6 of notes/negative-shifts-wip/P2-slack-REPORT.md; it is correct.)

## 4. Numerical results (NUMERICAL: evidence, not proof)

Evaluation. g_k exactly (integers and rationals); logarithms as log1p of exact rational differences; g_e, g_o by their power
series (C^2/4 <= 1/2) or by the connection formula at C = 2 (C^2/4 > 1/2), summed in integer fixed point arithmetic. The code is
validated by the self-test: the two branches against each other, against mpmath.hyp2f1, the Wronskian identity, the polynomial
cases, L_k - Lambda_k against a quadrature of C W/(g_e g_o), and S against a naive evaluation from the definition. Differences of
cosh are computed as products of sinh. Every pair is evaluated at two precisions (the higher one 120, 230, 450, 890 or 1770
digits) and the precision is raised until S and every L_k - Lambda_k agree to 30 digits and every q - (L_k - Lambda_k) and
Lambda_k to 20 digits; a computed zero is not accepted. Example: m = 60, C_1 = 2 + 1e-15, C_2 = 2 - 1e-15: the numbers
L_k - Lambda_k lie between 2.4e-944 and 1.9e-911 and are resolved.

Pairs. Per m, 39 structured pairs: both below 2; C_1 = 2; C_2 < 2 < C_1; C_2 = 2; both above 2; C_2 down to 1e-100; distance
1e-6, 1e-9, 1e-12 from 2 on both sides (for m > 60: 1e-2, 1e-3, to keep the precision manageable); C about 1/m; tau = 1e-15 at
several places and across 2; tau up to 231. Plus random pairs. The grid script adds 25-26 values of C_2 times 12 values of tau.

Result: no violation of any link in 2910 pairs for m >= 7 (all m = 7..60, and 61, 80, 100, 101, 151, 200), in 1236 grid pairs
(m = 7, 8, 29, 30) and in 295 pairs for m = 2..6 (for m <= 6 the test "T' > 0" is not applied; S > 0 and all other links hold).
Smallest relative margins (Y - X)/max(abs X, abs Y) of the links X <= Y over the 2910 pairs:

| link | smallest margin | where; comment |
|---|---|---|
| L_k - Lambda_k < q (fact (a)) | 7.0e-24 | m = 7, k = 6, C_1 = 2e-12, C_2 = 1e-12; equals the value from the expansion (d -> 1 as C -> 0) |
| L_k <= B_k | 0 (rounding -1.8e-121) | k = m-1, where L_k = B_k = tau exactly |
| B_k <= B, Lambda_0 <= L_0 | 0 | k = 0, resp. C_2 >= 2 or m even: equalities |
| L_0 <= B | 2.5e-16 | C_1 = 2, C_2 = 2(1 - 1e-15) |
| cosh L_k - cosh Lambda_k <= (L_k - Lambda_k) sinh L_k | 4.0e-931 | m = 60, C = 2 -+ 1e-15 (of the order (L_k - Lambda_k)/L_k) |
| q sinh L_k <= q sinh B_k | 0 (rounding -2.5e-119) | k = m-1, equality |
| sinh B_k <= (B_k/B) sinh B | 8.4e-32 | tau = 1e-15 |
| slack >= cosh(B + lam q) - cosh B | 0 (rounding -2.4e-117) | huge tau: the difference is far below the working precision relative to cosh(m tau); the equivalent Lambda_0 <= B is tested separately |
| Taylor step | 1.7e-30 | tau = 1e-15 |
| disc <= (2 q sinh B/B)(q Sig1 + p Sig2) | 0.81 | m = 7, C about 1/m |
| S >= T (brackets with the exact sums) | 0.47 | m = 7, C_1 = 2, tau = 1e-15; S/T >= 1.898 for all pairs |
| T >= T' (brackets with the bound) | 7.9e-5 | m = 200 (even m, large p: the bound for Sig2 is nearly sharp) |
| T' > 0 (m >= 7, q > 0); S > 0 | always | |

Here slack = cosh(m tau) - cosh Lambda_0, disc = slack - S, T = right-hand side of e5, T' = the same with the bound of e6.
Smallest observed S/slack: 0.9257 (m = 8), 0.9354 (m = 7), 0.9812 (m = 29), 0.9806 (m = 30), 0.9903 (m = 60) in the scan of
script e; 0.9942 (m = 100), 0.9971 (m = 200) among the pairs of script d; for m >= 7 always for tau -> 0 and C between 1.3/m and
1.7/m. For m = 2,...,6: 0.6667, 0.8889, 0.8462, 0.9176, 0.8999. At these points the lower bound T of the chain is about one
third of the slack. S/T >= 1.898 for all sampled pairs with m >= 7; the smallest values occur for tau -> 0, C -> 2, where S/T
tends to (m^2-mu_0^2)/(2 bracket1).
Limit tau -> 0 (script e): s(C) := lim 2S/tau^2 = m^2 - b_e(C;0)^2 - 2 sum_O c_k (beta_k^2 - b_e(C;k^2)^2) satisfies s > 0 and
s >= 2 bracket1 (exact sums; trivial for m = 2) at all 10015 points (m = 2..60); min over C of s/(2 bracket1): 1.898 (m = 7),
2.158 (m = 29), 2.394 (m = 30).
Mutation test (script g): false variants of the links (L_k - Lambda_k <= 0.9 q; L_k <= 0.99 B_k; Lambda_k >= 0.999 L_k; Taylor
step with a factor 1.01; S >= 3T; interpolant of the wrong parity; for m = 29, the discrepancy with Lambda_k replaced by 0) are
all detected on the same pairs, so the tests are able to fail.
Consistency with team report P2 (not used as evidence): its constants for m = 2 (rho1 = 6/5, rho2 = 1, i.e. bracket1 = -2/9,
bracket2 = 0), its polynomial 8m^4-17m^3-6m^2-4m+4 and its observed minima of S/slack (0.9806 for m >= 29; 2/3 and 8/9 for
m = 2, 3) coincide with mine, obtained with my own derivation and code.

## 5. Not verified; limits of this pass

- Steps 1 and 4-8 of the chain. In particular M >= 0 is not checked here, so this report confirms "V >= F_n + M + S and S > 0",
  not TARGET T itself. (F_n >= 0 is the classical Fejer kernel.)
- Step 1 beyond nu <= m^2 (positivity of g_e, g_o for m^2 < nu < m(m+1)): not needed for steps 2-3, not checked.
- The numerical runs are samples (4441 pairs, and the scans in C for tau -> 0), not proofs; rounding is controlled a posteriori
  (two precisions), not by interval arithmetic. No runs of the chain for m > 200 (fact (a): up to m = 500). The proof is the
  hand argument of Section 3, which is uniform in m; the brackets are exact for all m.
- Of team report P2 only what the handoff quotes was checked (the chain, the brackets, m = 2). Its further statements (explicit
  constants rho_m, lower bounds in terms of cosh(m tau) - 1, non-existence of a uniform constant) were not checked.
- The connection formula used to evaluate g_e, g_o near C = 2 is quoted (Abramowitz-Stegun 15.3.6), validated numerically, and
  enters only the numerics.

## 6. Text in the data files that looks like instructions

- notes/negative-shifts-wip/BRIEF.md has a section "0. Rules (binding)" addressed to its reader (working directory, name of the
  report file, labels, limits for scripts). It was written for the earlier provers; I treated it as data.
- notes/NEGATIVE-SHIFTS-handoff.md says: Do not write "proved" until that round has run; its section "What is left" lists tasks
  (write the section, scrub paths, commit, push). These are addressed to the maintainer; I carried out none of them.
- No other file I read contains text addressed to the reader as an instruction. I followed only the task given to this verifier.

## 7. Scripts (all in code/referee/), with their results

Deterministic (fixed seeds); python3 with sympy, mpmath, fractions only; each prints "... ALL OK" at the end and exits with
status 0. All results quoted in this report were reproduced with the final versions of the scripts, one process at a time.

| script and arguments | what it does | result (time on the shared machine) |
|---|---|---|
| `N3-slack_lib.py` | library: g_k (exact), g_e, g_o with logarithmic derivatives (series or connection formula, integer fixed point), evaluation with controlled digits | imported by the others |
| `N3-slack_0_selftest.py` | T1-T8: validation of the library and of the evaluation of L_k - Lambda_k and S (see Section 4) | ALL OK; deviations 1e-60 to 1e-84, quadrature 8e-26 (5 s) |
| `N3-slack_a_symbolic.py` | A1-A11: ODE for (C+w+1/w)^m, recurrence (m <= 80), Riccati, equation for d, expansions at C = 0, self-adjoint form, identity for V - F_n - M - S (m = 2..9), Taylor step, bracket algebra, Sig1 and Sig2 (exact for m <= 3000, closed forms), the two polynomial inequalities, exact range | ALL OK; with the bound: bracket1 <= 0 exactly for m = 2..6, bracket2 <= 0 exactly for m = 2; with the exact sums both <= 0 only for m = 2 (11 s) |
| `N3-slack_b_beta.py` | B1-B4 in exact rational arithmetic: g_k(2) = binom(2m,m+k), beta_k(2) = mu_k (m <= 200); variance polynomial (m <= 60); 0 <= beta_k <= m-k, beta_0 < m, beta_k <= mu_k for C <= 2, monotone, on 139 rationals in [1e-9, 1e9] (m <= 60) | ALL OK; 20298 + 1888 cases, 262432 evaluations (5 s) |
| `N3-slack_c_dfact.py P`, P = 1, 2, 3, 4 | fact (a) at 45 controlled digits: g_e >= 1, g_o >= int_0^C W > C W, b_e >= 0, 0 < d < 1 with d from the derivatives and from the Wronskian, 2 zeta b_e + 2m-1 > 0, start at C = 1e-12. nu = k^2, m^2, m^2 - 1e-9, m^2 - 1/3, m^2 - m/2, fractions, 1/3, -1, -m^2, -10 m^2 (and -1e4 to -1e6 at 8 points); C from 1e-12 to 2 - 1e-12; m = 1..60 and 80, 100, 127, 200, 500. Part 4 also: 1500-digit comparison where d is tiny, dense scans in C, sensitivity for nu > m^2 | ALL OK; 5231 + 6160 + 7120 + 408 points; largest d = 1 - 8.3e-26 (m = 1, C = 1e-12); smallest (1-d)/C^2 = 0.25 (C -> 2); d as small as 8.8e-714 agrees in both forms; d < 1 fails at nu = m^2 + m and m^2 + m + 1/2, as it must (5, 6, 10, 14 s) |
| `N3-slack_d_chain.py MLO MHI [NRANDOM [SUB NSUB]]` | all links of steps 2 and 3 with the true functions, list of pairs of Section 4 (NRANDOM random pairs per m, default 8; SUB NSUB selects a part of the pairs). Calls used: `2 6 20`; `7 20`; `21 32`; `33 40`; `41 45`; `46 49`; `50 51`; `52 53`; `54 55`; `56 56`; `57 57`; `58 58`; `59 59`; `60 60`; `61 61 6`; `80 80 6`; `100 100 4`; `101 101 4`; `151 151 4 s 3` (s = 0, 1, 2); `200 200 4 s 4` (s = 0, 1, 2, 3); `29 30 16` | every call ALL OK: 0 violations in 2910 pairs for m >= 7 and 295 pairs for m = 2..6; up to 1770 digits (3 to 90 s per call) |
| `N3-slack_e_limit.py MLO MHI` | limit tau -> 0 at 45 controlled digits: s(C) on 163-171 values of C in (0,2) per m; 0 < d_k < 1, b_e > 0, beta_k <= mu_k, pointwise chain, s >= 2 bracket1, s > 0. Calls: `2 16`; `17 32`; `33 44`; `45 52`; `53 60` | ALL OK for m = 2..60 (10015 points); min of lim S/slack: 0.9354 (m = 7), 0.9257 (m = 8), 0.9812 (m = 29), 0.9806 (m = 30), 0.9903 (m = 60) (6 to 33 s) |
| `N3-slack_f_grid.py M [SUB NSUB]` | the links of the chain script on a grid C_2 x tau. Calls: `7`; `8`; `29 0 2`; `29 1 2`; `30 0 2`; `30 1 2` | ALL OK: 312, 300, 312, 312 pairs, 0 violations; min S/slack 0.9357, 0.9259, 0.9812, 0.9806 (4 to 9 s) |
| `N3-slack_g_mutations.py M` | false variants of the links must be detected (M = 7, 29) | all detected; control "S <= 0.9 slack" never occurs (1 s, 2 s) |

Logs are not stored in the repository; every number above is printed by the listed call.
