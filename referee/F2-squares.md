# Referee report F2-squares

**Object:** `paper/main.tex`, Section 5 "Sums of squares" (Theorem 5.1 `thm:squares`, Lemma 5.2 `lem:GR`,
Lemma 5.3 `lem:inversion`, Proposition 5.4 `prop:elementary`, the remark at the end of the section), together with
the sentences elsewhere in the paper that make claims about this section (lines 153-158, 168, 869-873).
Equations are cited by their LaTeX labels, statements by number and label, lines refer to `paper/main.tex` (914 lines).

**Verdict: correct, with minor fixes of presentation only.**
I found no mathematical error and no gap in Section 5. Every formula of the section was re-derived by hand and
then confirmed in exact arithmetic. The five issues below are minor (wording, a `0^0`, a reused letter).

Legend: **PROVED** = re-derived by hand by me; **EXACT** = exact rational / integer / symbolic computation;
**NUMERICAL** = floating point, digits and ranges stated.
Scripts (all print `ALL CHECKS PASSED`): `code/referee/F2-squares_elementary.py`, `F2-squares_hypergeom.py`,
`F2-squares_whipple.py`, `F2-squares_sturm.py`.

---

## 1. Section 5.4: the elementary proof (Proposition 5.4)

Notation of the paper: `A_k = (lam+1)_{N-k}/(N-k)! * (lam)_{N+k}/(N+k)!` (0<=k<=N), `A_{N+1}=0`,
`rho = (lam-1)/(N(N+lam))`, `g_k = A_k - A_{k+1} - rho (k A_k + (k+1) A_{k+1})`.

### 1.1 Ratio of consecutive coefficients — PROVED, EXACT
`A_{k+1}/A_k = [(N-k)/(lam+N-k)] * [(lam+N+k)/(N+k+1)]`: the first factor comes from
`(lam+1)_{N-k-1}/(lam+1)_{N-k} = 1/(lam+N-k)` and `(N-k)!/(N-k-1)! = N-k`, the second from
`(lam)_{N+k+1}/(lam)_{N+k} = lam+N+k`. This is the paper's formula; for `k=N` it gives `A_{N+1}=0`.
EXACT: symbolic in `lam` for 1<=N<=14, all k; and in Gamma-function form with symbolic N, k, lam.

### 1.2 The identity (eq:IF) — PROVED, EXACT
From `T = A_0 + 2 sum_{k>=1} A_k cos k theta`, `T' = -2 sum k A_k sin k theta`:
`sin(theta/2) T = sum_{k=0}^N (A_k - A_{k+1}) sin((k+1/2)theta)` (shift the index in the terms `-A_k sin((k-1/2)theta)`)
and `rho cos(theta/2) T' = -rho sum_{k=0}^N (k A_k + (k+1) A_{k+1}) sin((k+1/2)theta)`. The sum is (eq:IF).
The boundary terms are right: the term `k=0` of the second sum is `-rho A_1 sin(theta/2)`, the term `k=N` of both sums
uses `A_{N+1}=0`.
EXACT: both sides compared as Laurent polynomials in `w=e^{i theta/2}` for 1<=N<=25 and 5 rational `lam`.

### 1.3 Closed formula for g_k — PROVED, EXACT
`g_k/A_k = (1 - rho k) - (1 + rho(k+1)) (N-k)(N+k+lam)/((N-k+lam)(N+k+1))`. With
`(N-k+lam)(N+k+1) - (N-k)(N+k+lam) = N-k+lam+2 lam k` and
`k(N-k+lam)(N+k+1) + (k+1)(N-k)(N+k+lam) = (2k+1)N(N+lam) + kN - 2k^2(k+1)` and `rho N(N+lam) = lam-1`
the numerator becomes `N+k+1 + rho k(2k^2+2k-N)`. This is the paper's formula. For `k=N`:
`g_N = A_N (1+rho N^2)/lam = A_N (N+1)/(N+lam) > 0` (also directly: `g_N = A_N(1-rho N)`).
EXACT: symbolic (rational-function identity and polynomial form), and against the definition of `g_k` in
Fractions for 1<=N<=40, 15 rational `lam` in [1+1e-6, 1e6] (25200 comparisons, including k=N and N=1).

### 1.4 Closed formula for g_k - g_{k+1}, the polynomials r and q — PROVED, EXACT
Write `l = N-k >= 1` (the paper's `j`), `eps = lam-1`, `E_k = N+k+1+rho k(2k^2+2k-N)`. Then
`g_k - g_{k+1} = A_k [E_k D_{k+1} - F_k E_{k+1}] / (D_k D_{k+1})` with `D_k=(N-k+lam)(N+k+1)`, `F_k=(N-k)(N+k+lam)`.
In the variables l, k, eps: `E_k = l+2k+1+rho k(2k^2+k-l)`, `E_{k+1} = l+2k+2+rho(k+1)(2k^2+5k+4-l)`,
`D_{k+1} = (l+eps)(l+2k+2)`, `F_k = l(l+2k+1+eps)`. The rho-free part of the bracket is `(2k+1)(l+2k+2) eps`,
and `eps = rho (l+k)(l+k+1+eps)`. So the bracket is `rho {...}` with a brace that is linear in eps. I expanded both
coefficients by hand:
- coefficient of eps: `(k+1)[(l+2k+2)(l+2k^2+k) - l(2k^2+5k+4-l)] = 2(k+1)[l^2-(k+1)l+k(k+1)(2k+1)]`;
- eps-free part: `2(k+1) l^3 + 2k(k+1) l^2 - 2(k+1)(2k+1) l + 2k(k+1)^2(2k+1) = 2(k+1) r`.

Since `l^2-(k+1)l+k(k+1)(2k+1) = N^2-(3k+1)N+k(2k+1)(k+2) = q`, this is exactly the paper's formula
`g_k-g_{k+1} = 2(k+1) rho A_k [r+(lam-1)q] / ((N-k+lam)(N+k+1)(N-k-1+lam)(N+k+2))`.
EXACT: symbolic in N, k, lam (rational form and polynomial form after multiplication by `N(N+lam)`), and against the
definition for 1<=N<=40, 15 values of `lam`.

### 1.5 Signs of r and q for all admissible j, k, N — PROVED (two ways), EXACT
*By hand, smallest cases* (N,k,j): (1,0,1): r=0, q=0. (2,0,2): r=6, q=2. (2,1,1): r=5, q=5. (3,0,3): r=24, q=6.
(3,1,2): r=12, q=6. (3,2,1): r=28, q=28. (4,0,4): 60, 12. (4,1,3): 33, 9. (4,2,2): 36, 28. (4,3,1): 81, 81.
So `r=q=0` for N=1 (then `g_0=g_1`; e.g. `lam=5/2`: `A=(35/4,35/8)`, `rho=3/7`, `g=(5/2,5/2)`), and this is the only zero.

*The paper's argument* is correct as written: the discriminant of q in N is
`(3k+1)^2-4k(2k+1)(k+2) = 1-2k-11k^2-8k^3 = -(k+1)(8k^2+3k-1) < 0` for k>=1, and `q=N(N-1)` for k=0;
for r the case split `j<=k(k+1)` / `j>k(k+1)` (then `j>=3`, `j^2+kj >= 9+3k > 2k+1`) is right.

*An independent argument* (mine, not using the discriminant), with `l=N-k>=1`:
`r = l(l^2+kl-2k-1) + k(k+1)(2k+1)`; for `l>=2` the bracket is `>= 3`, so `r>0`; for `l=1`, `r = k^2(2k+3)`.
`q = l(l-k-1) + k(k+1)(2k+1)`; for k=0 this is `l(l-1) >= 0`; for k>=1, `l(l-k-1) >= -(k+1)^2/4` and
`k(k+1)(2k+1) - (k+1)^2/4 = (k+1)(8k^2+3k-1)/4 > 0`. For `l=1`, `q = k^2(2k+3) = r`.
Hence `r>=0`, `q>=0`, with equality exactly for (N,k)=(1,0).

EXACT: all pairs 0<=k<N<=1200 in Python integers (720600 pairs) and all pairs with N<=12000 in 64-bit integers
(72 006 000 pairs; values stay below 2^62): r>0 and q>0 for N>=2, r=q=0 for N=1.
EXACT: the chain `g_0>=g_1>=...>=g_N>0` computed from the definition for 1<=N<=60 and 15 rational `lam`
(900 chains), and for all integer cases `lam=j+1`, `N=m-j`, 1<=j<m<=60 (1770 chains); equality `g_k=g_{k+1}` occurs
only for (N,k)=(1,0).

### 1.6 Positivity of the sine sum, summation by parts, last term — PROVED, EXACT
`2 sin(theta/2) sin((k+1/2)theta) = cos k theta - cos (k+1)theta`, hence
`2 sin(theta/2) sum_{k=0}^N g_k sin((k+1/2)theta) = g_0 - sum_{k=1}^N (g_{k-1}-g_k) cos k theta - g_N cos (N+1)theta`.
The last term `-g_N cos(N+1)theta` is present and is bounded below by `-g_N` because `g_N>0`; the other terms need
`g_{k-1}-g_k>=0`. The lower bound telescopes to `g_0-(g_0-g_N)-g_N = 0`. Equivalent form: with `g_{N+1}=0`,
`sum g_k sin((k+1/2)theta) = sum_{K=0}^N (g_K-g_{K+1}) sin^2((K+1)theta/2)/sin(theta/2)`, a nonnegative combination of
the nonnegative conjugate Dirichlet sums `sum_{k<=K} sin((k+1/2)theta) = sin^2((K+1)theta/2)/sin(theta/2)`.
EXACT: the displayed identity (as Laurent polynomials) for N<=25, 5 values of `lam`. EXACT (Sturm): the polynomial
`P(x) = sum g_k sin((k+1/2)theta)/sin(theta/2)`, `x=cos theta`, has no zero in (-1,1] for N<=18, `lam` in {11/10,2,3,9/2}.

### 1.7 Integrating factor — PROVED, EXACT
`d/dtheta [cos(theta/2)^{-2/rho} T] = (1/rho) cos(theta/2)^{-2/rho-1} [rho cos(theta/2) T' + sin(theta/2) T] >= 0`
on (0,pi). `2/rho = 2N(N+lam)/(lam-1)`. (Symbolic check with sympy.)

### 1.8 The points theta=0 and theta=pi — PROVED
The function `cos(theta/2)^{-2/rho} T` is C^1 on [0,pi) with nonnegative derivative on (0,pi), so it is nondecreasing on
[0,pi) and `>= T(0)`; at theta=0 the bound is an equality. At theta=pi the factor `cos(theta/2)^{-2/rho}` is singular, but
the inequality `T(pi) >= 0 = T(0)*0` follows by continuity of both sides (exponent `2/rho>0`); the paper says this
("since T is even and continuous"). Consistency: (eq:IF) at theta=pi reads `T(pi) = sum (-1)^k g_k >= 0`.
`T(pi)=0` does occur: `T_1^lam = 2 lam(lam+1) cos^2(theta/2)`.

### 1.9 The case lambda -> 1 — PROVED
`rho -> 0`, the exponent `2N(N+lam)/(lam-1)` tends to infinity and the bound degenerates to `T>=0` for theta != 0. This
is consistent with the hypothesis `lam>1` and with the separate treatment of `Q_0=nF_n`, which has zeros in
(-pi,pi). For `lam=1`: `rho=0`, `g_k=1` for all k, and (eq:IF) is `sin(theta/2) T = sin^2((N+1)theta/2)/sin(theta/2)`.
At the other end the bound is asymptotically sharp: for fixed N and `lam -> infinity`,
`A_k ~ lam^{2N}/((N-k)!(N+k)!)`, so `T(theta)/T(0) -> cos^{2N}(theta/2)`, and the exponent tends to `2N`.

### 1.10 The two consequences — PROVED, EXACT, NUMERICAL
- With `lam=j+1`, `N=m-j` (1<=j<m): `N+lam=n`, `lam-1=j`, exponent `2n(m-j)/j`. Correct. (EXACT for all 1<=j<m<=60.)
- `Q_j>0` on (-pi,pi) for j>=1: correct (`Q_j(0)>0`, `cos(theta/2)>0`).
- Quantitative inequality after the proof: by (eq:decomp) the left side is `(1/n) sum_{j=0}^m j!^2 a_j Q_j`; the term
  j=0 is `a_0 F_n >= 0` and is dropped, each `a_j>=0`. Correct. If `a_j=0` the term is simply absent; if all
  `a_j` (j>=1) vanish the right side is 0, consistent with the zeros of `a_0F_n`.
- j=m: exponent 0, the term is the constant `m!^2 a_m` (resp. `Q_m=n`). At theta=+-pi the expression is `0^0`; see Issue 1.
- EXACT: for 27 pairs (N,lam) with integer `1/rho` (lam in {3/2,2,3,4}, exponent up to 90) the polynomial inequality
  `T(w) >= T(0) w^{1/rho}` on [0,1], `w=cos^2(theta/2)`, by Sturm sequences.
- NUMERICAL (40 digits): 33210 points (9 values of lam in [1.001,100], N in {1,2,3,4,5,7,10,15,24}, 410 values of
  theta in [0,pi] including theta within 1e-11 of pi): `min (T - bound)/T(0) = 0` (attained at theta=0, and at theta=pi when
  `T(pi)=0`). `Q_j` bound: 2<=n<=25, all 1<=j<=m, 201 points each (60300 points). Quantitative inequality: five
  functions phi (`1/(1+nu)`, `(m^2-nu)^3`, `(m^2-nu)^m`, `1/(1+nu)^2+3`, `(m^2+1-nu)^{2m}`), n in {2,3,4,6,9,13},
  with `a_j` computed exactly by divided differences and (eq:decomp) checked exactly; 3030 points, no violation.

---

## 2. Sections 5.0-5.3: the decomposition into squares

### 2.1 Identification Q_j=(j+1)T (eq:QT) — PROVED, EXACT
`(n-|k|) C(m-|k|,j) = (m+1-|k|)!/(j!(m-|k|-j)!) = (j+1) C(m+1-|k|,j+1)`; `C(a+b,b)=(b+1)_a/a!`; with `lam=j+1`,
`N=m-j`: `(lam+1)_{N-|k|}/(N-|k|)! = C(m+1-|k|,j+1)`, `(lam)_{N+|k|}/(N+|k|)! = C(m+|k|,j)`. `j=m`: `N=0`, `T=1`, `Q_m=n`.
`j=0`: `T_N^1` has coefficients `N+1-|k|`, equal to `(sin((N+1)theta/2)/sin(theta/2))^2 = C_N^{(1)}(cos(theta/2))^2`.
EXACT: all coefficients for 2<=n<=60, 0<=j<=m (1829 pairs).

### 2.2 lambda T=(lambda+N)G-R, generating function, quadratic transformation, (eq:G) — PROVED, EXACT
`(lam+1)_a = (lam)_a (lam+a)/lam` gives the coefficient `(lam+N-|k|) g(k)/lam`. The coefficient of `rho^{2N}` in
`(1-rho e^{i phi})^{-lam}(1-rho e^{-i phi})^{-lam}` is `sum_{|k|<=N} g(k) e^{2ik phi}`, so `G=C_{2N}^{(lam)}(cos(theta/2))`.
(eq:quadratic) is applied with `2a=-2N`, `2b=2N+2lam`, `a+b+1/2=lam+1/2`, `z=sin^2(theta/4)`, `4z(1-z)=t`; both sides
are polynomials in z. Constants: `(2lam)_{2N}=4^N(lam)_N(lam+1/2)_N`, `(2N)!=4^N N!(1/2)_N`.
EXACT: (eq:TGR), (eq:G), (eq:R), (eq:Tt) as polynomials in t (the cosines converted by the Chebyshev recurrence,
independently of the hypergeometric formulas) for 1<=N<=40 and 16 rational lam in [1,40]; symbolically in lam for
N<=7; `G` against sympy's Gegenbauer polynomials.

### 2.3 The recursion proof of (eq:R), all boundary terms — PROVED, EXACT
- `(-k)_s(k)_s=(-1)^s k (k+s-1)!/(k-s)!` for k>=s, 0 for 1<=k<s; `P_0(k)=1/k`. `R = sum_s 2(-1)^s A_s t^s/((1/2)_s s!)`.
- `h(k+1)=(N-k)(N+k+lam)g(k)` for 0<=k<=N: from `g(k+1)/g(k) = (N-k)(lam+N+k)/((lam+N-k-1)(N+k+1))`; at k=N both
  sides vanish (`g(N+1)=0`).
- The bracket: `(X+lam k)(k-s)-(X-lam k)(k+s) = 2 lam k^2 - 2sX` with `X=N^2-k^2+lam N`, i.e. `2(lam+s)k^2-2sN(N+lam)`.
- Telescoping over s<=k<=N: lower boundary term `h(s)(s-s)P_s(s)=0`, upper boundary term
  `h(N+1)(N+1-s)P_s(N+1)=0`. So `(lam+s)A_s = sN(N+lam)B_s` for 1<=s<=N (for s=N the sum has the single term k=N
  and the identity reads `0=0` consistently).
- `P_{s+1}(k)=(k^2-s^2)P_s(k)` for all s>=0, k>=1 (also at k=s and for k<s); `B_{s+1}=A_s-s^2B_s` for s>=0;
  `N(N+lam)-s(lam+s)=(N-s)(N+lam+s)`; the case s=0 (`B_1=A_0`) is right; `A_{s+1}/A_s` for 0<=s<N; closed form of `A_s`.
- `h(k)-h(k+1)=2 lam k g(k)`, `2A_0=h(1)/lam=(lam)_N(lam)_{N+1}/(lam N!(N-1)!)` (also `h(1)=N(N+lam)g(0)`).
EXACT: every one of these identities, term by term, for 1<=N<=24 and 16 rational lam (N=1 and s=N included).

### 2.4 Clausen's formula (eq:clausen), both parities — PROVED, EXACT
With `a=-i/2`, `b=i/2+mu`: `2a=-i`, `2b=i+2mu`, `a+b=mu`. For odd i the intermediate function
`2F1(-i/2,i/2+mu;mu+1/2;t)` is not a polynomial in t (it represents `hatC_i` only for |theta|<pi), but its square is the
terminating 3F2; the paper's argument (both sides are polynomials in z, equal near z=0) covers both parities.
EXACT: identity of polynomials in z with symbolic mu for 0<=i<=8, and for 16 rational lam, 0<=i<=30; the
normalisation `hatC_i=2F1(-i,i+2mu;mu+1/2;(1-x)/2)` against sympy's Gegenbauer polynomials.

### 2.5 Inversion lemma 5.3 and its telescoping proof — PROVED, EXACT
`(gamma+i)_i(gamma+2i+1)_{s-i} = Gamma(gamma+i+s+1)/((gamma+2i)Gamma(gamma+i))`; the coefficient of `alpha_r t^r`; the
substitution `i=r+l`, `d=s-r`, `a=gamma+2r`. `W_{l+1}-W_l`: numerator `C(d-1,l)(a+l)+C(d-1,l-1)(a+l+d) = C(d,l)(a+2l)`
by `C(d-1,l)+C(d-1,l-1)=C(d,l)` and `d C(d-1,l-1)=l C(d,l)`. Boundary: l=0 gives `1/(a+1)_d` on both sides, l=d gives
`(-1)^d/(a+d)_d` on both sides, `W_0=W_{d+1}=0`. d=1: `1/(a+1)-1/(a+1)=0`. d=0: the sum is 1. (eq:expansion) follows by
interchanging the sums. (The hypothesis "alpha_s nonzero" is not used.)
EXACT: symbolic gamma and symbolic alpha_s for s<=8; the sum `= delta_{d0}` with symbolic a for d<=14; the W-identity
for 0<=l<=d<=12; (eq:expansion) for 60 random rational data sets.

### 2.6 beta^(1), beta^(2), Phi_1, Phi_2, (eq:kappa1) — PROVED, EXACT
`gamma=lam+1`, `alpha_s=(mu)_s/((2mu)_s(mu+1/2)_s)`, `mu+1/2=lam/2+1`; the factor `(lam+1)_s` cancels in beta^(2);
`(u)_{i+r}=(u)_i(u+i)_r` gives the two 4F3 with `-N+i=-M` and lower parameter `gamma+2i+1=lam+2i+2`.
EXACT: 300 pairs (N<=20, 15 lam).

### 2.7 Whipple's transformation as quoted, side conditions — PROVED (consistency), EXACT
The quoted form (eq:whipple) with the balance condition `a+b+c+1=d+e+f+M` agrees with the form of Whipple's
transformation that I know ([AAR, Thm 3.3.3], [DLMF 16.4.14]: `a+b+c-n+1=d+e+f`). The side condition "no denominator
parameter is one of 0,-1,...,-(M-1)" is exactly what makes all terms s<=M of both series and the prefactor
defined; both sides are then rational functions of five free parameters, and the identity extends from generic
parameters by continuity. In particular a lower parameter that is an integer `<= -M` is allowed.
EXACT: 3000 random rational parameter sets with 0<=M<=10 (identity holds in all); 600 sets in which a lower
parameter on the right is an integer `-M-u`, u=0..3; symbolic identity for M=0,1,2,3. Controls: with `d` replaced by
`d+1/3` the two sides differ in 2640 of the sets with M>=1, with a wrong lower parameter in 2635.

### 2.8 Balance and the two applications — PROVED, EXACT
Balance for Phi_1: `a+b+c+1 = d+e+f+M = N+3i+5lam/2+3 = 5lam/2+3+4i+M`.
First application (`a=N+lam+i`, `b=lam+1+i`, `c=lam/2+1+i`): `d-b=1+i`, `d-c=lam/2+1+i`, `a-e-M+1=1/2+i`,
`a-f-M+1=(lam+1)/2+i`, `e-a=1/2-N`, `f-a=(1-lam)/2-N`; `(u-N)_M=(-1)^M(1-u+i)_M`. All lower parameters on both
sides are positive, so the side condition holds for every lam>0, every M (M=0: both sides are 1). (eq:first) follows,
and (eq:kappa2) with `K_i>0` (I redid the insertion into (eq:kappa1): the common factor is
`(lam+1/2+i)_M/(1/2)_N * (-N)_i(N+lam)_i(lam/2+1)_i/((lam+1)/2)_i`, the bracket `(lam+1)_i - q_{N-1} i! = i!(q_i-q_{N-1})`).
Second application (`a=lam/2+1+i`, `b=lam+1+i`, `c=N+lam+i`, M>=2): `d-b=1+i`, `d-c=2-M`, `e-a=(lam-1)/2`,
`f-a=-1/2`, `a-e-M+1=(3-lam)/2-M`, `a-f-M+1=3/2-M`. Side condition: `3/2-M` is never an integer;
`(3-lam)/2-M` lies in {0,...,-(M-1)} only for `lam` in {1,-1,-3,...}; for odd integers `lam>=3` it is an integer
`<= -M`, which is allowed (lam=3: `-M`; lam=5: `-M-1`). So the condition holds in every case with `lam>1`, as the
paper says, and fails exactly at `lam=1`. The series stops at s=M-2 because of `(2-M)_s`.
EXACT: (eq:first) in 4600 cases and (eq:second) in 3800 cases (20 values of lam in (1,1000]: the integers 2..11,
half-integers, 1.001, 4/3, 22/3, 101/7, 40, 1000; 1<=N<=20; all 0<=i<=N, so M=0,1,2,...); the side condition was
tested in each case and never fails; the full 4F3 on the right equals the truncated sum Psi.

### 2.9 Signs, proof of Theorem 5.1 — PROVED, EXACT
For 0<=s<=M-2 all factors of `(-M)_s`, `(2-M)_s`, `(3/2-M)_s`, `((3-lam)/2-M)_s` are negative (largest factors
`-3`, `-1`, `-3/2`, `-(3+lam)/2`), so each term of Psi is positive; `((lam-1)/2)_M>0`, `(-1/2)_M<0`; `Phi_1<0` for M>=2;
`q_i` strictly increasing; `kappa_N=K_N(q_N-q_{N-1})>0`, `kappa_{N-1}=0`, `kappa_i>0` for i<=N-2.
EXACT: terms of Psi>0, `Phi_1<0`, `K_i>0` in all 3800 cases.

### 2.10 The final formula, verified independently — EXACT, NUMERICAL
`T` (from its definition) and the squares `hatC_i^2` (from the three-term recurrence of the Gegenbauer polynomials
in `x=cos(theta/2)`, `x^2=1-t`) were computed as polynomials in t, and the unique coefficients of the expansion were
obtained by elimination, without any formula of the paper. They coincide with `kappa_i` from (eq:kappa2)+(eq:second)
for 1<=N<=26 and 20 rational lam in (1,1000] (520 pairs); also with (eq:kappa1) and with (eq:kappa2) using the direct
4F3 sum (N<=14). In all cases `kappa_N>0`, `kappa_{N-1}=0`, `kappa_i>0` (i<=N-2). Symbolically in lam for N<=5.
Example N=3, lam=2: `kappa=(2, 12/7, 0, 1024/7)`, sum `150=T(0)`. Symbolic examples:
`N=2: kappa_0 = lam(lam-1)(lam+1)(lam+2)/(6(lam+3))`, `kappa_2 = 2lam(lam+1)(lam+2)^3/(3(lam+3))`.
NUMERICAL (40 digits): for lam in {pi, sqrt 2, e+3, 1+1e-6, 17/3+sqrt 5}, 1<=N<=14, 12 random theta in [0,2pi) each
(840 points), with the paper's formulas taken literally and mpmath's Gegenbauer polynomials:
`max |T - sum kappa_i hatC_i^2|/T(0) = 5e-40`.

### 2.11 The cases lambda=1, N=0, N=1 — PROVED, EXACT
`lam=1`: `T_N^1=(N+1)^2 hatC_N^2` (mu=1), so `kappa_N=(N+1)^2`, all other kappa_i=0, as the theorem states. The side
condition of the second application fails at lam=1, which is why the paper assumes lam>1 there; the final formula
(eq:kappa2)+(eq:second) nevertheless remains correct at lam=1 (Psi is still defined, `((lam-1)/2)_M=0`), EXACT for N<=24.
`N=0`: `T=1`; Theorem 5.1 and Proposition 5.4 are stated for N>=1 and the case `j=m` (`Q_m=n`) is treated
separately in both proofs. `N=1`: `T=2lam(lam+1)cos^2(theta/2)`, `kappa=(0,2lam(lam+1))`, `g_0=g_1`.
The hypothesis lam>=1 is sharp for the theorem as stated: for 0<lam<1 the coefficients kappa_i, i<=N-2, are
negative (EXACT for lam in {1/2, 9/10, 99/100}, N in {2,3,6}).

### 2.12 The remark at the end of the section — PROVED, EXACT
`u^2 = sum_k (n-|k|) z_1^{m+k} z_2^{m-k}`, and `(d_{z_1}d_{z_2})^j z_1^{m+k}z_2^{m-k} = j!^2 C(m+k,j)C(m-k,j) z_1^{m+k-j}z_2^{m-k-j}`,
which is `e^{ik theta}` at the given point. With `Delta=4 d_z d_{zbar}`: `Delta^j(u^2) = 4^j j!^2 r^{2(m-j)} Q_j(2 phi)`.
EXACT for 1<=m<=30.

### 2.13 Proof-independent confirmation of Proposition 4.1 — EXACT
`Q_j` as an integer polynomial in `cos theta`, Sturm chain in integer arithmetic, 1<=m<=60, all j (1890
polynomials, cross-checked with sympy's root counting for m<=24): for 1<=j<=m-2 there is no zero in [-1,1]
(so `Q_j>0` for all theta, also at pi), `Q_{m-1}` vanishes only at theta=pi, `Q_m=n`, and `Q_0=nF_n` has the expected
number of distinct zeros. This agrees with both proofs and with the sentence in Remark 9.5 about Sturm sequences.

---

## 3. Issues (all minor)

**Issue 1 (minor): `0^0` in the case j=m.** Lines 508, 540, 545.
> "Consequently $Q_j(\theta)\ge Q_j(0)\,(\cos\frac\theta2)^{2n(m-j)/j}$ for $1\le j\le m$ and $|\theta|\le\pi$." ...
> "for $j=m$ both sides are equal to $n$."

and the term j=m of the displayed quantitative inequality. For j=m the exponent is 0, and at theta=+-pi the right-hand
side is `n*0^0` (resp. `m!^2 a_m*0^0`). The statements are true only with the convention `0^0=1`; nothing else is
wrong. Suggested fix: state the consequence for `1<=j<m` and write the constant term separately:
`... >= m!^2 a_m + (1/n) sum_{j=1}^{m-1} j!^2 a_j Q_j(0) (cos(theta/2))^{2n(m-j)/j}`, and recall there that
`a_j=(-1)^j phi[m^2,(m-1)^2,...,(m-j)^2] >= 0` are the numbers from the proof of Theorem 1.2 (they are defined only
inside that proof).

**Issue 2 (typo level): the letter j has two meanings in the proof of Proposition 5.4.** Lines 528-530 and 539-540.
> "where, with $j=N-k\ge1$, $r=j^3+kj^2-(2k+1)j+k(k+1)(2k+1)$"

and ten lines later, in the same proof, "for $1\le j<m$ take $\lambda=j+1$ and $N=m-j$". Also `g_k`, `A_k`, `q`, `rho`
were used with other meanings earlier in the section (`g(k)`, `A_s` and the variable `rho` in the proof of Lemma 5.2,
`q_i` in Theorem 5.1). Suggested fix: write `l=N-k`; then `q` has the parallel form
`q = l^2-(k+1)l+k(k+1)(2k+1)`, and the signs can be read off as in 1.5 above.

**Issue 3 (minor): "closed formula ... (Theorem 5.1)".** Line 168.
> "the closed formula for the coefficients of the squares for all real parameters $\lambda\ge1$ (Theorem~\ref{thm:squares})"

Theorem 5.1 as stated contains no formula; the formula is (eq:kappa2) with (eq:second), it is derived for lam>1,
and it is a terminating 4F3 sum of M-1 positive terms, not a closed form. There is no product formula in general:
for N=4, EXACT,
`kappa_0 = lam(lam-1)(lam+1)(lam+2)(lam+4)(lam^2+6lam+11)(5lam^2+36lam+71)/(5040(lam+3)(lam+5))`,
with two irreducible quadratic factors. (The abstract says "explicit coefficients" and Section 5 says "the formula
for kappa_i in (eq:kappa2) and (eq:second)", which are accurate.) Suggested wording: "an explicit formula for the
coefficients of the squares, as a terminating sum of positive terms, for all real lam>1 (formulas (eq:kappa2),
(eq:second))".

**Issue 4 (typo level): "After multiplication by N(N+lambda) both formulas are identities between polynomials".** Line 532.
The two displayed formulas contain `A_k` and denominators. What is true (and what I checked): after division by `A_k`
and multiplication by the displayed denominators and by `N(N+lam)` they become polynomial identities in N, k, lam.
Suggested wording: "After division by $A_k$ and multiplication by the denominators and by $N(N+\lambda)$ both
formulas become identities between polynomials in $N$, $k$ and $\lambda$".

**Issue 5 (minor): "All displayed identities were also tested by computer" (line 157) versus `code/check_proof.py`.**
For Section 5 the parts `squares` and `elementary` of `check_proof.py` (which I ran: both pass, and their ranges agree
with Remark 9.5: 1<=N<=11 and twelve values of lam; N<=12 and seven values of lam) test the results, but not directly
these intermediate displays: the two-line telescoping identity in the proof of Lemma 5.2 (lines 391-395; only its
consequence `(lam+s)A_s=sN(N+lam)B_s` is tested), the two displays in the proof of Lemma 5.3 (lines 434-441; the
lemma itself is tested), and the summation by parts in the proof of Proposition 5.4 (line 537; (eq:IF) is tested
numerically only). All of them are correct and are now tested exactly by `F2-squares_hypergeom.py` (parts C, E) and
`F2-squares_elementary.py` (part F). Either add these tests to `check_proof.py`, or write "The displayed identities
were also tested by computer, directly or through their consequences".

## 4. Optional remarks (no action needed)

- Theorem 5.1 gives slightly more than is said after Proposition 5.4: since `kappa_0>0` for N>=2 and `hatC_0=1`,
  `Q_j(theta) >= (j+1) kappa_0 > 0` for ALL theta if 1<=j<=m-2, whereas `Q_{m-1}(pi)=0`. (Confirmed by Sturm for m<=60.)
- The exponent in Proposition 5.4 cannot be improved uniformly in lam: see the end of 1.9.
- Lemma 5.3: the hypothesis that the alpha_s are nonzero is not needed.
- After (eq:QT) the text says that Proposition 4.1 "is contained in" Theorem 5.1; the case j=m (N=0) is outside the
  theorem and is supplied in line 498. Fine as it is.

## 5. Checks run

| script (in `code/referee/`) | content | CPU |
|---|---|---|
| `F2-squares_elementary.py` | Section 5.4, parts A-G, J, K exact; part I numerical (40 digits) | about 30 s |
| `F2-squares_hypergeom.py` | Sections 5.0-5.2, all exact | about 36 s |
| `F2-squares_whipple.py` | Section 5.3 and the final formula, parts A-F exact, part G numerical (40 digits) | about 49 s |
| `F2-squares_sturm.py` | `Q_j` has no zero in (-pi,pi) for 1<=j<=m<=60, exact | about 12 s |
| `code/check_proof.py squares`, `elementary` (the paper's own program, read only after my own checks) | pass | 6 s |

All scripts compute with Python `Fraction`/integers or sympy; no file is read or written; parts can be run
separately (`python3 F2-squares_whipple.py A C`).

## 6. Not verified

- The equation and theorem numbers of the sources ([DLMF] (15.8.18), (16.12.2), (16.4.14); [AAR] Theorem 3.3.3) were
  not looked up (no network use); they agree with my memory, and the quoted formulas themselves were verified
  (exactly) as mathematical statements.
- Statements about the literature: that the integrating-factor idea is that of the proof of Lemma 3 in [KN]
  (line 501); that for lam=2 and lam>=3 the nonnegativity of kappa_i is equivalent to a lemma of the Lean development
  of [AFTD] (line 354); "we have not found elsewhere ..." (line 354); that Lemma 5.3 is a special case of
  Fields-Wimp; that the method is that of Gasper and Askey-Gasper (the squares are indeed the ones of the
  Askey-Gasper proof, as far as I remember it).
- The sentence in Remark 9.5 about programs of other referees (Sturm sequences for m<=60): I did not read those
  programs; I repeated the computation with my own (2.13).
- (eq:decomp) and the numbers a_j belong to Section 4; I only checked (eq:decomp) exactly for five functions.

Process note: by mistake I ran one read-only `git status` while looking for stray files; no other git command
was used and no existing file was modified.
