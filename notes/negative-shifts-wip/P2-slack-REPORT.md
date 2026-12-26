# REPORT P2-slack: part (S) of the brief -- (S1), (S2), (S3)

Directory: `<scratch>/shiftwf/P2-slack/`.
Labels as in the brief: PROVED / EXACT / NUMERICAL / OPEN / FAILED. Nothing in the input files asked for anything outside the brief.

## 0. Results at a glance

Notation of the brief: m >= 2, n = m+1, c_k = 1 - k/n, g_k, beta_k, tau = log(C_1/C_2), L_k, gN, gD, bN, bD, v = m^2 - nu,
zeta = 4/C^2 - 1, D = C d/dC, tau_< , Lambda_k, O = {0 < k < m, m-k odd},

    S = cosh(m tau) - cosh(Lambda_0) - 2 sum_{k in O} c_k (cosh L_k - cosh Lambda_k).

Further notation used throughout:

    mu_k = (m^2-k^2)/(2m-1),   lam = m - mu_0 = m(m-1)/(2m-1),   q = tau_<,   p = tau_> = tau - q,   A = m tau,
    slack = cosh(m tau) - cosh(Lambda_0),    disc = 2 sum_{k in O} c_k (cosh L_k - cosh Lambda_k),    S = slack - disc.

| id | statement | label | where |
|----|-----------|-------|-------|
| R1 | g_k solves (C^2-4)g''+(1-2m)Cg'+(m^2-k^2)g=0; g_k = g_k(0) gN(.;k^2) (m-k even), = g_k'(0) gD(.;k^2) (m-k odd) | PROVED (+EXACT check) | 1.1, 1.2 |
| R2 | gN > 0 and gD > 0 on (0,2) for every real nu < m(m+1), with explicit lower bounds (1.4) | PROVED | 1.3 |
| R3 | d := bD - bN = C (1-C^2/4)^(m-1/2) / (gN gD) (Wronskian) | PROVED | (1.6) |
| R4 | bN > 0 (nu < m^2), bN = 0 (nu = m^2); bD > 1 (nu < (m-1)^2), bD = 1 (nu = (m-1)^2), bD < 1 ((m-1)^2 < nu < m(m+1)) | PROVED | Lemma 2.2 |
| S1 | 0 < d < 1 on 0 < C < 2 for every real nu <= m^2 (in particular nu = k^2, 0 <= k <= m). For nu <= (m-1)^2: d strictly decreasing in C and d <= (1-C^2/4)^(m-1/2) | PROVED | Theorem 3.1 |
| S2 | for real nu <= (m-1)^2 and 0 < C < 2: 0 < bN < v/(2m-1), 1 <= bD <= v/(2m-1). Hence beta_k <= mu_k on (0,2] for 0 <= k < m and bN(C;0) < m^2/(2m-1) for both parities of m | PROVED | Theorem 4.1 |
| S2' | the bound bN <= v/(2m-1) is FALSE for (m-1)^2 < nu < m^2 near C = 2: bN - v/(2m-1) = zeta b*(1-b*)/(2m-3) + o(zeta) > 0 (m=29, nu=28.5^2, C=1.9: bN = 0.5048790 > 0.5043860) | FAILED (the extended bound); its failure is PROVED (expansion (4.2)), the instance is NUMERICAL (40 digits, 3 independent evaluations) | Remark 4.2 |
| S2'' | bN < sqrt(v/zeta) for nu < m^2;  4 lam/C^2 < m - beta_0(C) < 2m(m-1)/C^2 for C > 2 | PROVED | Lemma 4.3, Prop. 4.5 |
| S3 | for every m >= 3 and all C_1 > C_2 > 0:  S >= (1-rho_m)(cosh(m tau) - cosh(Lambda_0)) > 0, rho_m explicit, rho_m <= 49/60 (m >= 3), rho_m <= 31/45 (m >= 29) | PROVED | Theorem 5.1, Lemma 5.2 |
| S3-2 | m = 2: S > 0 for all C_1 > C_2 > 0 | PROVED | Proposition 5.6 |
| S3-all | (S) of the brief holds for every integer m >= 2 (so in particular for m >= 29) | PROVED | Corollary 5.7 |
| K1 | m >= 29, C_2 <= 2: S >= 0.215 (cosh(m tau)-1); if also C_1 <= 2: S >= 0.309 (cosh(m tau)-1) | PROVED | Corollary 5.3 |
| K2 | no bound S >= kappa (cosh(m tau)-1) with kappa > 0 holds uniformly in C_1 > C_2 > 0 (S/(cosh(m tau)-1) -> 0 as C_2 -> infinity); for C_1 <= 2 the infimum of S/(cosh(m tau)-1) is <= (3m-1)(m-1)/(2m-1)^2 < 3/4. So the brief's NUMERICAL "S >= 0.81 (cosh(m tau)-1)" is false | PROVED | Proposition 5.4 |
| N1 | all intermediate inequalities tested, >= 30 digits, m = 2..28 (all) and 16 values in 29..200, 11998 pairs for the chain, no violation; observed min of S/slack: 0.9806 for m >= 29 | NUMERICAL | Section 7 |
| O1 | sharp constant in S >= const * slack (observed 1 - O(1/m), proved 1/3 - O(1/m)) | OPEN | Section 8 |

The proof of (S3) uses only (S1), (S2) and 0 <= beta_k <= m-k, beta_0 < m (elementary). It does not use the monotonicity of beta_k in C,
nor beta_k(2) = mu_k, nor the Stieltjes property (all three were allowed without proof; none is needed).

## 1. Preliminaries (all PROVED; identities also checked by `s0_identities.py`)

### 1.1 The differential equation

Lemma 1.1.  For integers m >= 0, 0 <= k <= m, the polynomial g = g_k satisfies

    (1.1)   (C^2-4) g'' + (1-2m) C g' + (m^2 - k^2) g = 0.

Proof. Put u = C + w + 1/w, G = u^m. Then G_C = m u^(m-1), G_CC = m(m-1) u^(m-2), and with T = w d/dw:  T u = w - 1/w,
T G = m u^(m-1)(w - 1/w),  T^2 G = m(m-1) u^(m-2) (w-1/w)^2 + m u^(m-1) (w + 1/w).  Since w + 1/w = u - C and (w-1/w)^2 = (u-C)^2 - 4,

    T^2 G = m(m-1) u^(m-2) [u^2 - 2Cu + C^2 - 4] + m u^(m-1) (u - C) = m^2 u^m - m(2m-1) C u^(m-1) + m(m-1)(C^2-4) u^(m-2).

On the other hand (C^2-4) G_CC + (1-2m) C G_C + m^2 G = m(m-1)(C^2-4) u^(m-2) - m(2m-1) C u^(m-1) + m^2 u^m.  The two are equal.
Taking the coefficient of w^k (T^2 w^k = k^2 w^k) gives (1.1). []

### 1.2 Power series; identification of g_k

For real nu consider (1.1) with k^2 replaced by nu. For a power series g = sum_j a_j C^j the coefficient of C^j in the left side is
[j(j-1) + (1-2m) j + m^2 - nu] a_j - 4 (j+1)(j+2) a_{j+2}, and j(j-1) + (1-2m)j + m^2 = (m-j)^2. So g solves the equation iff

    (1.2)   a_{j+2} = ( (m-j)^2 - nu ) / ( 4 (j+1)(j+2) ) * a_j      (j >= 0).

Definition.  gN(C;nu) := the solution with a_0 = 1, a_1 = 0 (even);  gD(C;nu) := the solution with a_0 = 0, a_1 = 1 (odd).
Since a_{j+2}/a_j -> 1/4, both series converge for |C| < 2 (or terminate). They are real for every real nu.

Lemma 1.2.  (a) For nu >= 0, kappa = sqrt(nu):  gN = 2F1(-(m+kappa)/2, -(m-kappa)/2; 1/2; C^2/4) and gD = C 2F1((1-m-kappa)/2, (1-m+kappa)/2; 3/2; C^2/4),
i.e. these are the functions of the brief.
(b) For integers 0 <= k <= m:  g_k = g_k(0) gN(.;k^2) with g_k(0) = m!/( ((m-k)/2)! ((m+k)/2)! ) > 0 if m-k is even, and
g_k = g_k'(0) gD(.;k^2) with g_k'(0) = m!/( ((m-k-1)/2)! ((m+k-1)/2)! ) > 0 if m-k is odd.

Proof. (a) The ratio of consecutive terms of 2F1(a,b;c;z) is (a+l)(b+l) z / ((c+l)(1+l)). With a = -(m+kappa)/2, b = -(m-kappa)/2, c = 1/2, z = C^2/4 this is
((m-2l)^2 - nu)/4 * C^2/4 / ((2l+1)(l+1)/2) = ((m-2l)^2-nu) C^2 / (4 (2l+1)(2l+2)), which is (1.2) with j = 2l. With a = (1-m-kappa)/2, b = (1-m+kappa)/2, c = 3/2 it is
((m-2l-1)^2-nu) C^2 / (4 (2l+2)(2l+3)), which is (1.2) with j = 2l+1.
(b) g_k contains only the powers C^(m-k-2l), so it has the parity of m-k; by Lemma 1.1 its coefficients satisfy (1.2) with nu = k^2, and a solution of (1.2) of given
parity is determined by a_0 (resp. a_1). The values g_k(0), g_k'(0) are the coefficients with m-2l-k = 0 (resp. = 1) in the definition of g_k. []

### 1.3 Liouville form and positivity

Substitute C = 2 sin(eps), 0 <= eps < pi/2, and g(C) = cos^m(eps) psi(eps).  (The brief uses phi = pi/2 - eps.)
With ' = d/d eps: g_eps = 2 cos(eps) g_C, g_eps,eps = (4 - C^2) g_CC - C g_C, and C g_C = tan(eps) g_eps. So the ODE becomes
g_eps,eps + 2m tan(eps) g_eps - (m^2 - nu) g = 0, and inserting g = cos^m psi (g_eps = cos^m (psi' - m tan psi),
g_eps,eps = cos^m (psi'' - 2m tan psi' - m sec^2 psi + m^2 tan^2 psi)) gives

    (1.3)   psi'' = Q(eps) psi,     Q(eps) := m(m+1)/cos^2(eps) - nu.

Initial values: psi_N(0) = 1, psi_N'(0) = 0 (from gN(0) = 1, gN'(0) = 0);  psi_D(0) = 0, psi_D'(0) = 2 gD'(0) = 2.

Lemma 1.3.  Let nu be real with nu < m(m+1), and w := sqrt(m(m+1) - nu) > 0. Then for 0 < C = 2 sin(eps) < 2

    (1.4)   gN(C;nu) >= cos^m(eps) cosh(w eps) > 0,       gD(C;nu) >= cos^m(eps) (2/w) sinh(w eps) > 0.

Proof. Q >= w^2 > 0 on [0, pi/2). Let phi = cosh(w eps), so phi'' = w^2 phi. Let E be the set of eps_1 in (0,pi/2) with psi_N > 0 on [0,eps_1]; E is not empty.
On [0, eps_1], (psi_N' phi - psi_N phi')' = (Q - w^2) psi_N phi >= 0 and psi_N' phi - psi_N phi' = 0 at eps = 0; hence (psi_N/phi)' >= 0 and
psi_N >= phi >= 1 on [0,eps_1]. By continuity sup E = pi/2. For psi_D take phi = (2/w) sinh(w eps): psi_D > 0 on some (0,eps_0] because psi_D(0) = 0, psi_D'(0) = 2;
on an interval (0,eps_1] where psi_D > 0, psi_D' phi - psi_D phi' vanishes at 0 and has derivative (Q-w^2) psi_D phi >= 0, so psi_D/phi is nondecreasing there,
and psi_D/phi -> psi_D'(0)/phi'(0) = 1 as eps -> 0+. Hence psi_D >= phi > 0 on (0,eps_1], and again sup E = pi/2. []

Range: all real nu < m(m+1), in particular all nu <= m^2, negative nu included. (This is (N0) of the brief for gN and gD.)

### 1.4 Riccati equation

For a solution g of the ODE without zero on an interval put b = C g'/g. Then D b = b + C^2 g''/g - b^2 and, from the ODE,
C^2 g''/g = -((2m-1) b - v)/zeta  (because (C^2-4)/C^2 = -zeta). Hence, as stated in the brief,

    (1.5)  (R)   zeta D b = v - zeta b^2 - (2m-1-zeta) b,       and for d := bD - bN:    zeta D d = -[ zeta (bD+bN) + 2m-1-zeta ] d.

(R) holds for 0 < C < 2 (zeta > 0) and equally for C > 2 (-1 < zeta < 0) for the polynomial solutions g_k. Note D zeta = -2(zeta+1).
By Lemma 1.3, bN and bD are real-analytic on (0,2) for nu < m(m+1).

### 1.5 Wronskian

W := gN gD' - gN' gD satisfies W' = (2m-1) C/(C^2-4) W and W(0) = 1, hence W = (1 - C^2/4)^(m-1/2) on [0,2). Therefore, for nu < m(m+1),

    (1.6)   d = bD - bN = C W/(gN gD) = C (1-C^2/4)^(m-1/2) / ( gN(C;nu) gD(C;nu) ) = 2 tan(eps) / ( psi_N psi_D )  > 0     (0 < C < 2).

## 2. Barriers

Lemma 2.1 (barrier principle).  Let 0 <= C_a < C_b <= 2, let b be a C^1 solution of (R) on (C_a,C_b) and bh a C^1 function on (C_a,C_b). Put
Phi := [v - zeta bh^2 - (2m-1-zeta) bh] - zeta D bh.
(i) If Phi < 0 on (C_a,C_b) and b < bh on (C_a, C_a + delta) for some delta > 0, then b < bh on (C_a,C_b).
(ii) If Phi > 0 on (C_a,C_b) and b > bh on (C_a, C_a + delta), then b > bh on (C_a,C_b).

Proof of (i). Otherwise let C_0 := inf{C : b(C) >= bh(C)} > C_a. Then b(C_0) = bh(C_0) and b - bh < 0 on (C_a,C_0), so D(b-bh)(C_0) >= 0. But at C_0, since b = bh,
zeta D(b - bh) = Phi(C_0) < 0, and zeta > 0: contradiction. (ii) is the same with reversed signs. []

Lemma 2.2.  (a) As C -> 0:  bN = (v/4) C^2 + O(C^4),   bD = 1 + ((m-1)^2 - nu) C^2/12 + O(C^4),   1 - d = (2m^2 + 2m - 1 - 2 nu) C^2/12 + O(C^4).
(b) On (0,2):  bN > 0 if nu < m^2;  bN = 0 identically if nu = m^2.
(c) On (0,2):  bD > 1 if nu < (m-1)^2;  bD = 1 identically (gD = C) if nu = (m-1)^2;  bD < 1 if (m-1)^2 < nu < m(m+1).

Proof. (a) By (1.2), gN = 1 + (v/8) C^2 + ..., gD = C + ((m-1)^2-nu)/24 C^3 + ...; take logarithmic derivatives; 1 - d = 1 - bD + bN.
(b) For bh = 0: Phi = v > 0; bN > 0 near 0 by (a); Lemma 2.1(ii). If nu = m^2 then a_2 = 0 in (1.2), so gN = 1.
(c) For bh = 1: Phi = v - zeta - (2m-1-zeta) = (m-1)^2 - nu. If nu < (m-1)^2: Phi > 0 and bD > 1 near 0 by (a); Lemma 2.1(ii). If nu = (m-1)^2: a_3 = 0, gD = C.
If nu > (m-1)^2: Phi < 0 and bD < 1 near 0; Lemma 2.1(i) (bD is defined on (0,2) by Lemma 1.3). []

## 3. (S1)

Theorem 3.1 (PROVED).  Let m >= 1 and 0 < C < 2.
(a) For every real nu <= m^2:   0 < d(C;nu) < 1.   (d > 0 holds for all nu < m(m+1).)
(b) For every real nu <= (m-1)^2:  d is strictly decreasing in C, d -> 1 as C -> 0, and

    (3.1)   d(C;nu) <= (1 - C^2/4)^(m-1/2),     equivalently  gN gD >= C.

(c) For nu < m(m+1), with w = sqrt(m(m+1)-nu):   d <= 2 w tan(eps)/sinh(2 w eps)   (C = 2 sin eps).

Proof. d > 0 is (1.6) with Lemma 1.3.
(b) Let nu <= (m-1)^2. By Lemma 2.2, bD >= 1 and bN > 0 (as nu < m^2), so bD + bN - 1 > 0. From (1.5), D d = -[ (bD+bN-1) + (2m-1)/zeta ] d < 0 since d > 0.
So d is strictly decreasing, and d -> 1 - 0 = 1 as C -> 0 (Lemma 2.2(a)); hence d < 1 on (0,2). Moreover D log d <= -(2m-1)/zeta = -(2m-1) C^2/(4-C^2), and
integrating in log C from 0 to C:  log d(C) - 0 <= -(2m-1) int_0^C s ds/(4-s^2) = (m - 1/2) log(1 - C^2/4). This is (3.1); by (1.6) it says gN gD >= C.
(a) For nu <= (m-1)^2 this is (b). For (m-1)^2 < nu <= m^2: bD < 1 and bN >= 0 by Lemma 2.2, so d = bD - bN < 1.
(c) Insert (1.4) into (1.6): d = 2 tan(eps)/(psi_N psi_D) <= 2 tan(eps) w/(2 sinh(w eps) cosh(w eps)). []

Consequence used below. For integers 0 < k < m with m-k odd, g_k is a positive multiple of gD(.;k^2), so beta_k = bD(.;k^2) on (0,2), and (nu = k^2 <= (m-1)^2)

    (3.2)   0 <= L_k - Lambda_k = int_{[C_2,C_1] cap (0,2)} d(C;k^2) dC/C  <=  DelBar := int_{C_2}^{min(C_1,2)} (1-C^2/4)^(m-1/2) dC/C  <=  q (1 - C_2^2/4)^(m-1/2)  <=  q

(the middle terms only if C_2 < 2; if C_2 >= 2 everything is 0).

Remark 3.2 (range of (3.1)). From (1.5), D log( d / (1-C^2/4)^(m-1/2) ) = -(bD + bN - 1), and by Lemma 2.2(a) bD + bN - 1 = (4m^2 - 2m + 1 - 4 nu) C^2/12 + O(C^4).
So (3.1) is FALSE near C = 0 for m^2 - m/2 + 1/4 < nu < m(m+1) (for instance nu = m^2), where d/(1-C^2/4)^(m-1/2) - 1 = (4 nu - 4m^2 + 2m - 1) C^2/24 + O(C^4) > 0
(NUMERICAL confirmation in `s1_slack_d.py`). (3.1) is claimed only for nu <= (m-1)^2, which covers all integers k <= m-1; part (a) (0 < d < 1) holds for all nu <= m^2.

## 4. (S2)

Theorem 4.1 (PROVED).  Let m >= 1, nu real with nu <= (m-1)^2, 0 < C < 2, and b* := v/(2m-1) (so b* >= 1). Then

    (4.1)   0 < bN(C;nu) < b*,        1 <= bD(C;nu) <= b*,

with bD = b* only if nu = (m-1)^2 (then bD = b* = 1 identically).
Consequently, for all integers 0 <= k <= m-1 and both parities of m-k:  beta_k(C) <= mu_k = (m^2-k^2)/(2m-1) for 0 < C < 2 (and for C = 2 by continuity), and
bN(C;0) < mu_0 = m^2/(2m-1) on (0,2) for both parities of m.

Proof. For the constant function bh = b*: Phi = v - zeta b*^2 - (2m-1) b* + zeta b* = zeta b* (1 - b*).
If nu < (m-1)^2 then b* > 1 and Phi < 0 on (0,2); bN -> 0 < b* and bD -> 1 < b* as C -> 0; Lemma 2.1(i) gives bN < b* and bD < b* on (0,2). The lower bounds are Lemma 2.2.
If nu = (m-1)^2 then b* = 1, bD = 1 identically and bN = bD - d = 1 - d < 1 by Theorem 3.1.
The consequences: beta_k is bN(.;k^2) or bD(.;k^2) (Lemma 1.2(b)) and k^2 <= (m-1)^2; nu = 0 <= (m-1)^2. []

Remark 4.2 (a false extension of (4.1); FAILED).  For (m-1)^2 < nu < m^2 one has 0 < b* < 1 and the bound bN <= b* = v/(2m-1) is FALSE near C = 2. More precisely, for m >= 2:

    (4.2)   bN(C;nu) - b* = zeta b* (1-b*)/(2m-3) + o(zeta)   as C -> 2-,     and  b*(1-b*) > 0  iff  (m-1)^2 < nu < m^2.

Proof of (4.2). C = 2 is a regular singular point of the ODE with exponents 0 and m + 1/2 (indicial equation 4r(r-1) + 2(1-2m) r = 0), so
gN = alpha phi_1 + beta (2-C)^(m+1/2) phi_2 near C = 2 with phi_1, phi_2 analytic, phi_i(2) = 1, and alpha = gN(2-) is not 0 by Gauss' theorem (see Lemma 4.6).
Hence gN is C^2 and bN is C^1 on (0,2], bN(2) = b* (Lemma 4.6). Put u = bN - b* = u_1 zeta + o(zeta). Then D u = (du/dzeta) D zeta -> -2 u_1, and (R) reads
zeta D u = -(2m-1) u + zeta bN (1 - bN); comparing the terms of order zeta: -2 u_1 = -(2m-1) u_1 + b*(1-b*). []
Explicit instance (NUMERICAL, 40 digits, three independent evaluations -- power series (1.2), mpmath 2F1, numerical integration of (R); printed by `s2_upper.py`):

            m = 29, nu = 28.5^2, C = 1.9:    bN = 0.50487899685...  >  v/(2m-1) = 0.50438596491...     ((4.2) predicts 0.504877).

In `s2_upper.py` the bound failed at 1249 of 1250 random points with (m-1)^2 < nu < m^2 and 2 - C between 1e-10 and 0.5 (largest ratio bN/b* = 1.062).
This does not affect (S), where only nu = k^2 with k <= m-1 and nu = m^2 (bN = 0) occur, but it matters if somebody wants bN(C;nu) <= (m^2-nu)/(2m-1)
for ALL real nu in [0,m^2] (e.g. in part (A)): that is false. What is true for all nu < m^2 is the next lemma.

Lemma 4.3 (PROVED; the barrier mentioned in (N1) of the brief).  For real nu < m^2 and 0 < C = 2 sin(eps) < 2:

    (4.3)   0 < bN(C;nu) < sqrt(v/zeta) = sqrt(v) tan(eps).

Proof. bh := sqrt(v/zeta). D bh = bh (zeta+1)/zeta (from D zeta = -2(zeta+1)), so zeta D bh = (zeta+1) bh and
Phi = [v - v - (2m-1-zeta) bh] - (zeta+1) bh = -2m bh < 0. Near 0: bN = O(C^2), bh ~ sqrt(v) C/2, so bN < bh. Lemma 2.1(i). []

Lemma 4.4 (polynomial side; PROVED, elementary).  For 0 <= k <= m and C > 0:  0 <= beta_k(C) <= m-k, and beta_0(C) < m (m >= 2).  Moreover

    (4.4)   beta_k(2) = (m^2-k^2)/(2m-1) = mu_k.

Proof. g_k = sum_j a_j C^j with a_j >= 0 and 0 <= j <= m-k, so 0 <= C g_k' = sum j a_j C^j <= (m-k) g_k; for k = 0, m >= 2 the term j = m-2 has a_j > 0, so the
inequality is strict. At C = 2 the ODE (1.1) reads (1-2m) 2 g_k'(2) + (m^2-k^2) g_k(2) = 0. []

Proposition 4.5 (above 2; PROVED).  Let m >= 2 and lam = m(m-1)/(2m-1). For every C > 2

    (4.5)   4 lam / C^2  <  m - beta_0(C)  <  2 m (m-1) / C^2 .

Consequently, for all C_1 > C_2 > 0 (with Lambda_0 as in the brief: bN(C;0) below 2, beta_0 above 2),

    (4.8)   m tau - Lambda_0  >=  lam q + 2 lam ( max(C_2,2)^(-2) - max(C_1,2)^(-2) ),
    (4.7)   in the mixed case C_2 < 2 < C_1 (C_1 = 2 e^p):   m tau - Lambda_0 >= lam [ q + (1 - e^(-2p))/2 ].

Proof. eta := m - beta_0. From (R) with nu = 0 (valid for C > 2, where -1 < zeta < 0):

    zeta D eta = (1+zeta) [ m(m-1) - (2m-1) eta ] + zeta eta^2.

For a constant c > 0 put eta_c := 4c/C^2 = c (1+zeta); D eta_c = -2 eta_c. At a point where eta = eta_c:
zeta D(eta - eta_c) = (1+zeta) [ m(m-1) - (2m-1) c (1+zeta) + zeta c^2 (1+zeta) + 2 c zeta ].
(i) c = lam (m(m-1) = (2m-1) lam): the bracket is zeta lam [ lam(1+zeta) - (2m-3) ], so D(eta - eta_lam) = eta_lam (eta_lam - (2m-3)) < 0, because for C > 2,
eta_lam < lam and lam < 2m-3 (equivalent to 3m^2 - 7m + 3 > 0, true for m >= 2).
(ii) c = sigma := m(m-1)/2: the bracket is sigma (1+zeta) [ zeta sigma - (2m-3) ], so D(eta - eta_sigma) = (1+zeta)^2 sigma [ zeta sigma - (2m-3) ]/zeta > 0 (both factors negative).
Asymptotics: with x = 1/C^2, g_0 = C^m (1 + a_1 x + a_2 x^2 + ...), a_1 = m(m-1), a_2 = m(m-1)(m-2)(m-3)/4, hence
eta = 2 a_1 x + (4 a_2 - 2 a_1^2) x^2 + O(x^3), and 4 a_2 - 2 a_1^2 = -m(m-1)(m^2+3m-6) < 0. So for large C: eta - eta_lam ~ (2m(m-1) - 4 lam) x > 0 (as 2m-1 > 2) and eta - eta_sigma < 0.
Now let F := eta - eta_lam on (2,infinity). At every zero of F, DF < 0, so F < 0 immediately after a zero C_0; if C' := sup{C > C_0: F < 0 on (C_0,C)} were finite, then F(C') = 0 and
DF(C') >= 0, a contradiction; so F < 0 on (C_0,infinity), contradicting F > 0 for large C. Hence F has no zero and F > 0 on (2,infinity). The same argument with
reversed signs gives eta - eta_sigma < 0 on (2,infinity). This is (4.5).
(4.8): m tau - Lambda_0 = int_{[C_2,C_1] cap (0,2)} (m - bN(C;0)) dC/C + int_{[C_2,C_1] cap [2,inf)} (m - beta_0) dC/C >= (m - mu_0) q + int 4 lam C^(-3) dC, by Theorem 4.1 and (4.5).
(4.7) is (4.8) with max(C_2,2) = 2, max(C_1,2) = 2 e^p. []

Lemma 4.6 (continuity of the interpolant at C = 2; PROVED for integer k, not needed for (S)).  For integers 0 <= k <= m: bN(C;k^2) -> mu_k = beta_k(2) as C -> 2-.

    (4.6)   more generally, for real nu < (m+1)^2:   bN(2-;nu) = v/(2m-1).

Proof. Integer k: if m-k is even, bN(.;k^2) = beta_k on (0,2). If m-k is odd, bN(.;k^2) = beta_k - d and d <= (1-C^2/4)^(m-1/2) -> 0 by (3.1). Then use (4.4).
Real nu: gN = F(a,b;c;z), z = C^2/4, with c-a-b = m + 1/2 and gN' = (C/2)(ab/c) F(a+1,b+1;c+1;z) with (c+1)-(a+1)-(b+1) = m - 1/2 > 0; by Gauss' summation theorem
(and Abel's limit theorem) F(a+1,b+1;c+1;1)/F(a,b;c;1) = c/(c-a-b-1), so bN(2-) = 2ab/(c-a-b-1) = (v/2)/(m-1/2). (F(a,b;c;1) is finite and not 0 for nu < (m+1)^2.) []

## 5. (S3)

### 5.1 The theorem

Conventions. For an integer k, 0 <= k <= m, let b_k(C) := bN(C;k^2) for 0 < C < 2 and b_k(C) := beta_k(C) for C >= 2 (this is the interpolant of the brief at nu = k^2),
and Lambda_k = int_{C_2}^{C_1} b_k dC/C. The integrand is bounded (Theorem 4.1, Lemma 4.4) and piecewise continuous. Let I_< := [C_2,C_1] cap (0,2), I_> := [C_2,C_1] cap [2,inf);
q and p are their lengths in the variable log C; q + p = tau > 0.

    Sigma_1 := sum_{k in O} c_k mu_k,     Sigma_2 := sum_{k in O} c_k (m-k),
    rho1 := 4 Sigma_1 / (m^2 - mu_0^2),   rho2 := 2 Sigma_2 / (m (m - mu_0)),    rho_m := max(rho1, rho2).

Theorem 5.1 (PROVED).  Let m >= 2 and C_1 > C_2 > 0. Then

    (5.0)   slack = cosh(m tau) - cosh(Lambda_0) > 0,       0 <= disc <= rho_m * slack,       hence   S >= (1 - rho_m) (cosh(m tau) - cosh(Lambda_0)).

If C_1 <= 2 one may replace rho_m by rho1; if C_2 >= 2 then disc = 0 and S = cosh(m tau) - cosh(L_0) > 0.
By Lemma 5.2, rho_m < 1 for every m >= 3; so S > 0 for every m >= 3 and all C_1 > C_2 > 0, in every regime (small or large tau, tiny C, C_1 <= 2, C_2 < 2 < C_1, C_2 >= 2, both parities).

Proof. Put A = m tau, B := mu_0 q + m p, and for k in O: B_k := mu_k q + (m-k) p, Del_k := L_k - Lambda_k.

(5.1) Ingredients.
 (a) 0 <= Lambda_0 <= B <= A and A - B = (m - mu_0) q = lam q.  [0 < bN(C;0) < mu_0 on (0,2): Lemma 2.2(b), Theorem 4.1 (both parities of m; for odd m this is where the
     even-family value Lambda_0 is used);  0 <= beta_0 <= m on [2,inf): Lemma 4.4.]
 (b) For k in O:  Lambda_k >= 0  [bN >= 0, beta_k >= 0],  and  0 <= Del_k <= q  [(3.2), i.e. (S1)].
 (c) For k in O:  L_k = int_{I_<} bD(C;k^2) dC/C + int_{I_>} beta_k dC/C <= B_k  [Theorem 4.1 (S2) and Lemma 4.4],  and 0 < B_k <= B  [mu_k <= mu_0, m-k <= m; mu_k >= 1].
 (d) slack > 0: if q > 0 then Lambda_0 <= B < A; if q = 0 then Lambda_0 = L_0 = int beta_0 dC/C < m tau because beta_0 < m (Lemma 4.4).

If q = 0, all Del_k = 0, so disc = 0 and S = slack > 0. Let q > 0. The chain (the numbers are those of `s3_chain.py`):

 1. cosh L_k - cosh Lambda_k <= Del_k sinh L_k   (mean value theorem; 0 <= Lambda_k <= L_k, sinh increasing).  So disc <= D1 := 2 sum_O c_k Del_k sinh L_k.
 2. D1 <= D2 := 2 q sum_O c_k sinh L_k           by (b).
 3. D2 <= D3 := 2 q sum_O c_k sinh B_k           by (c).
 4. D3 <= D4 := (2 q sinh B / B) sum_O c_k B_k = (2 q sinh B/B)(q Sigma_1 + p Sigma_2),   because x -> sinh(x)/x is increasing on (0,inf) and 0 < B_k <= B.
 5. D4 <= rho_m E1,  E1 := (q sinh B/B) [ (q/2)(m^2 - mu_0^2) + p m (m - mu_0) ],   because by the definition of rho1, rho2

        (5.3a)  4 Sigma_1 = rho1 (m^2 - mu_0^2) <= rho_m (m^2 - mu_0^2),        (5.3b)  2 Sigma_2 = rho2 m (m - mu_0) <= rho_m m (m - mu_0).

    (If p = 0 only (5.3a) is used and rho_m can be replaced by rho1.)
 6. E1 <= E2 := cosh A - cosh B.   Indeed with delta := A - B = (m-mu_0) q > 0, Taylor's formula gives cosh(B+delta) - cosh B >= delta sinh B + (delta^2/2) cosh B, and
    cosh B >= sinh(B)/B (i.e. tanh B <= B). Hence E2 >= (sinh B/B) delta (B + delta/2), and
    delta (B + delta/2) = (m-mu_0) q [ mu_0 q + m p + (m-mu_0) q/2 ] = q [ (q/2)(m^2-mu_0^2) + p m (m-mu_0) ],  i.e. E2 >= E1.
 7. E2 <= slack   because 0 <= Lambda_0 <= B by (a).

Altogether disc <= rho_m slack. []

Remark. Each link is sharp in some regime (Section 7), but never all at once; the constant 1 - rho_m is far from the truth (observed: S >= 0.98 slack for m >= 29).

### 5.2 The constants

Lemma 5.2 (PROVED; all formulas also verified in exact rational arithmetic for 2 <= m <= 1500 and symbolically by `s3_rho_exact.py` = EXACT).
m^2 - mu_0^2 = m^2 (m-1)(3m-1)/(2m-1)^2,   m (m - mu_0) = m^2 (m-1)/(2m-1),   and

    even m:   (5.4)  Sigma_1 = m(m+2)(5m^2-2m+2) / (24 (m+1)(2m-1)),        (5.5)  Sigma_2 = m(m+2)(2m-1) / (12 (m+1)),
              (5.6)  rho1 = (m+2)(2m-1)(5m^2-2m+2) / (6 m (m^2-1)(3m-1)),    (5.7)  rho2 = (m+2)(2m-1)^2 / (6 m (m^2-1)),
    odd m:    (5.4)  Sigma_1 = (m-1)(5m^2-4m-3) / (24 (2m-1)),              (5.5)  Sigma_2 = (m-1)(2m-3)/12,
              (5.6)  rho1 = (2m-1)(5m^2-4m-3) / (6 m^2 (3m-1)),              (5.7)  rho2 = (2m-3)(2m-1)/(6 m^2).

Moreover:
 (i)   even m:  1 - rho2 = (m-2)(2m^2+1)/(6m(m^2-1)),  1 - rho1 = (8m^4-17m^3-6m^2-4m+4)/(6m(m^2-1)(3m-1)),  rho2 - rho1 = (m+2)(2m-1)(m^2-3m-1)/(6m(m^2-1)(3m-1)),
                rho2 = (2/3)(m+1)/m - (m-2)/(2m(m^2-1));
       odd m:   1 - rho2 = (2m^2+8m-3)/(6m^2),  1 - rho1 = (8m^3+7m^2+2m-3)/(6m^2(3m-1)),  rho2 - rho1 = (m-6)(m-1)(2m-1)/(6m^2(3m-1)),  rho2 = 2/3 - (8m-3)/(6m^2).
 (ii)  rho_m < 1 for every m >= 3.  For m = 2: rho1 = 6/5, rho2 = 1 (Theorem 5.1 gives nothing; see Proposition 5.6).
 (iii) rho_m = rho2 for even m >= 4 and odd m >= 7; rho_3 = rho1 = 25/72, rho_5 = rho1 = 153/350.
       So 1 - rho_m = (m-2)(2m^2+1)/(6m(m^2-1)) (even m >= 4),  = (2m^2+8m-3)/(6m^2) (odd m >= 7),  47/72 (m = 3),  197/350 (m = 5);  1 - rho_m -> 1/3.
 (iv)  rho_m <= 49/60 for all m >= 3 (equality for m = 4);   rho_m <= 31/45 for all m >= 29, i.e. 1 - rho_m >= 14/45 > 0.311.
 (v)   rho1 <= 233/400 = 0.5825 for all m >= 29.

Proof. Write j = m-k for k in O: j runs over the odd numbers 2i-1, 1 <= i <= N, with N = m/2 (m even) or N = (m-1)/2 (m odd); c_k = (j+1)/(m+1), m-k = j,
mu_k = j(2m-j)/(2m-1). So Sigma_2 = sum_i (2i-1)(2i)/(m+1) and Sigma_1 = sum_i (2i-1)(2i)(2m-2i+1)/((m+1)(2m-1)). With sum i = N(N+1)/2, sum i^2 = N(N+1)(2N+1)/6,
sum i^3 = N^2(N+1)^2/4:   sum_{i<=N} (2i-1)(2i) = N(N+1)(4N-1)/3   and   sum_{i<=N} (2i-1)(2i)(2m-2i+1) = N(N+1)[(2m+1)(4N-1) - 6N^2 - 2N + 2]/3.
Inserting N gives (5.4), (5.5); dividing gives (5.6), (5.7). The identities (i) are polynomial identities (expand; checked symbolically by the script).
(ii) even m >= 4: 1 - rho2 > 0 and 8m^4 - 17m^3 - 6m^2 - 4m + 4 >= m^3(8m-17) - 6m^2 - 4m > 0; odd m: both numerators are positive. m = 2: insert.
(iii) m^2 - 3m - 1 > 0 for m >= 4; (m-6)(m-1) > 0 for odd m >= 7 and < 0 for m = 3, 5.
(iv) even m >= 4: rho_m = rho2 < (2/3)(m+1)/m, which is <= 7/9 < 49/60 for m >= 6 and <= 31/45 for m >= 30; rho_4 = 49/60. Odd m >= 7: rho_m = rho2 < 2/3. m = 3, 5: 25/72, 153/350.
(v) odd m: rho1 = 5/9 - (87m^2+18m-27)/(54m^2(3m-1)) < 5/9. Even m: rho1 = 5/9 + (129m^3-18m^2+60m-36)/(54m(m^2-1)(3m-1)) < 5/9 + 129 m^2/(54 (m^2-1)(3m-1)),
and for m >= 30 this is <= 5/9 + 129*900/(54*899*89) < 0.58243. []

Values (EXACT, `logs/s3_rho_exact.log`):

      m      rho1      rho2    1-rho_m          m      rho1      rho2    1-rho_m
      3  0.347222  0.277778  0.652778          28  0.584247  0.689883  0.310117
      4  0.784848  0.816667  0.183333          29  0.536695  0.621284  0.378716
      5  0.437143  0.420000  0.562857          30  0.582315  0.688370  0.311630
      6  0.698413  0.768254  0.231746          31  0.537932  0.624176  0.375824
      7  0.473129  0.486395  0.513605         100  0.563535  0.673284  0.326716
      8  0.659938  0.744048  0.255952         101  0.550210  0.653514  0.346486
     12  0.623699  0.719308  0.280692        1000  0.556352  0.667333  0.332667

### 5.3 Explicit lower bounds in terms of cosh(m tau) - 1

Corollary 5.3 (PROVED).  Let m >= 2, 0 < C_2 <= 2, C_1 > C_2, A = m tau and delta := lam [ q + (1 - e^(-2p))/2 ]  (= lam tau if C_1 <= 2). Then

    (5.8)   cosh(m tau) - cosh(Lambda_0) >= ( 1 - min{ e^(-delta), (1 - delta/A)^2 } ) (cosh(m tau) - 1).

(a) If C_1 <= 2:  S >= (1-rho1) (1 - mu_0^2/m^2) (cosh(m tau) - 1), with 1 - mu_0^2/m^2 = (3m-1)(m-1)/(2m-1)^2.  For m >= 29 the constant is >= 0.4175 * 2408/3249 > 0.309.
(b) For m >= 29 (C_1 arbitrary):  cosh(m tau) - cosh(Lambda_0) >= 0.692 (cosh(m tau) - 1)  and  S >= (14/45)(0.692)(cosh(m tau) - 1) > 0.215 (cosh(m tau) - 1).
(c) For 3 <= m <= 28 (a) and (5.8) hold with the constants of Lemma 5.2 (e.g. C_1 <= 2: S >= (1-rho1)(1-mu_0^2/m^2)(cosh(m tau)-1); the table in `logs/s3_rho_exact.log`).

Proof. By (4.7)/(4.8) (with max(C_2,2) = 2): 0 <= Lambda_0 <= A - delta. Hence (cosh Lambda_0 - 1)/(cosh A - 1) <= sinh^2((A-delta)/2)/sinh^2(A/2). For 0 <= y <= x:
sinh(x-y) <= e^(-y) sinh x (the difference is e^(-x) sinh y >= 0) and sinh(x-y)/sinh x <= (x-y)/x (sinh t/t is increasing). With x = A/2, y = delta/2 this is (5.8).
(a) p = 0, delta/A = lam/m = (m-1)/(2m-1), 1 - (1-lam/m)^2 = 1 - mu_0^2/m^2; this is increasing in m, = 2408/3249 for m = 29; 1 - rho1 >= 0.4175 by Lemma 5.2(v); Theorem 5.1 with rho1.
(b) lam/m = (m-1)/(2m-1) >= 28/57 and lam >= 812/57 for m >= 29 (both increasing in m). Case p <= 0.1: (1-e^(-2p))/(2p) is decreasing in p, so (1-e^(-2p))/2 >= c_0 p with
c_0 = (1-e^(-0.2))/0.2 > 0.9063; then delta >= c_0 lam tau, delta/A >= 0.9063 * 28/57 > 0.4452 and 1 - (1-delta/A)^2 > 1 - 0.5548^2 > 0.692.
Case p > 0.1: delta >= lam (1-e^(-0.2))/2 > (812/57)(0.09063) > 1.291 and 1 - e^(-delta) > 0.725. Then Theorem 5.1 and Lemma 5.2(iv). []

Proposition 5.4 (PROVED; no uniform kappa, and the brief's NUMERICAL constants are not lower bounds).
(a) If C_2 >= 2 then S = cosh(m tau) - cosh(L_0) and, by (4.5),  2 lam (C_2^(-2) - C_1^(-2)) <= m tau - L_0 <= m(m-1)(C_2^(-2) - C_1^(-2)); hence

    S / (cosh(m tau) - 1)  <=  m (m-1) coth(m tau/2) / C_2^2   ->  0     as C_2 -> infinity (tau fixed).

So there is NO kappa > 0 with S >= kappa (cosh(m tau) - 1) for all C_1 > C_2 > 0; the correct uniform statement is Theorem 5.1 (S compared with cosh(m tau) - cosh(Lambda_0)).
(b) For C_1 <= 2:  inf S/(cosh(m tau)-1) <= 1 - mu_0^2/m^2 = (3m-1)(m-1)/(2m-1)^2 < 3/4  (0.7412 for m = 29).
So "S >= 0.81 (cosh(m tau)-1) (m = 29..80)" of the brief (Section 3, NUMERICAL) is not a valid lower bound, even for C <= 2: `chain.py` samples only C_2 < 2 (C_1 up to about 5.4)
with a few hundred pairs and did not come close enough to C_1, C_2 -> 2; and it never samples C_2 > 2, where the ratio tends to 0.

Proof. (a) q = 0, so disc = 0, Lambda_0 = L_0. Integrate (4.5) over [C_2,C_1] in log C. Then cosh A - cosh L_0 <= (A - L_0) sinh A and sinh A/(cosh A - 1) = coth(A/2).
(Even simpler: g_0(C)/C^m -> 1, so L_0 -> m tau.)
(b) Take C_1 = 2, C_2 = 2 e^(-tau), tau -> 0. By Lemma 4.6, bN(C;0) -> mu_0 as C -> 2-, so Lambda_0 = (mu_0 + o(1)) tau, and S <= slack = (m^2 - mu_0^2 + o(1)) tau^2/2,
while cosh(m tau) - 1 = (m^2 + o(1)) tau^2/2. []

### 5.4 Two refinements

Remark 5.5 (PROVED; not needed for S > 0).
(R1) In step 2 of the chain, q may be replaced by DelBar of (3.2). So, with theta := DelBar/q <= (1 - C_2^2/4)^(m-1/2) <= 1:   S >= (1 - rho_m theta) slack.
     (The discrepancy is exponentially small in m unless C_2 = O(1/sqrt(m)).)
(R2) For k in O: Lambda_k >= max(L_k - q, 0), and L -> cosh L - cosh(max(L-q,0)) is nondecreasing; since L_k <= B_k and B_k >= q (mu_k >= 1):
     cosh L_k - cosh Lambda_k <= cosh B_k - cosh(B_k - q) = int_{B_k-q}^{B_k} sinh t dt <= (sinh B/B) q (B_k - q/2)   (sinh t <= t sinh B/B on [0,B]).
     Hence Theorem 5.1 holds with rho1 replaced by rho1' := 4 (Sigma_1 - Sigma_0/2)/(m^2 - mu_0^2), Sigma_0 := sum_O c_k (rho2 unchanged). For m = 2: rho1' = 3/5,
     which gives S >= (2/5) slack for m = 2, C_1 <= 2. The gain for large m is O(1/m).

### 5.5 The case m = 2

Proposition 5.6 (PROVED).  Let m = 2 (n = 3). Then S > 0 for all C_1 > C_2 > 0. Moreover S >= (2/9)(cosh(2 tau) - 1) if C_1 <= 2.

Proof. g_0 = C^2 + 2, g_1 = 2C, O = {1}, c_1 = 2/3, L_1 = tau, Lambda_0 = L_0 (m even), S = cosh(2 tau) - cosh(L_0) - (4/3)(cosh tau - cosh Lambda_1).
Lambda_1 >= p (bN(C;1) >= 0 on (0,2), beta_1 = 1 on [2,inf)), and L_0 <= (4/3) q + 2p (beta_0 = 2C^2/(C^2+2) <= 4/3 for C <= 2, <= 2 always). So

    S >= f(q) := cosh(2p+2q) - cosh(2p + 4q/3) - (4/3)(cosh(p+q) - cosh p),      f(0) = 0,
    f'(q) = 2 sinh(2p+2q) - (4/3) sinh(2p+4q/3) - (4/3) sinh(p+q) >= (2/3) sinh(2(p+q)) - (4/3) sinh(p+q) = (4/3) sinh(p+q)(cosh(p+q) - 1) > 0.

Hence S > 0 if q > 0; if q = 0, S = cosh(2 tau) - cosh(L_0) > 0 since beta_0 < 2. For C_1 <= 2 (p = 0, q = tau):
f(tau) - (2/9)(cosh 2tau - 1) = sum_{i>=1} [ (7/9) 4^i - (16/9)^i - 4/3 ] tau^(2i)/(2i)!, and (7/9)4^i - (16/9)^i = (16/9)^i [(7/9)(9/4)^i - 1] is increasing in i and equals 4/3 for i = 1. []

Corollary 5.7 (PROVED).  Statement (S) of the brief, S > 0, holds for every integer m >= 2 and all C_1 > C_2 > 0 (Theorem 5.1 + Lemma 5.2 for m >= 3, Proposition 5.6 for m = 2).
For m >= 29:  S >= (14/45)(cosh(m tau) - cosh(Lambda_0)).

## 6. Remarks for the other parts of the project

1. Identity of the brief (re-derived): V - F_n - M = [cosh(m tau) - cosh Lambda_0] + 2 sum_{k in O} c_k (cosh L_k - cosh Lambda_k) cos(k theta) >= S, because
   cosh L_k >= cosh Lambda_k (0 <= Lambda_k <= L_k); the terms with m-k even and k = m vanish (Lambda_k = L_k; bN(.;m^2) = 0 = beta_m), and the k = 0 term of V is cosh(m tau).
2. (N0) of the brief is PROVED here in a larger range: gN > 0, gD > 0 for all real nu < m(m+1) (Lemma 1.3); bN > 0 for nu < m^2 (Lemma 2.2). gN, gD, bN, bD are real-analytic
   in (C,nu) there (power series (1.2) with polynomial coefficients in nu, locally uniformly convergent for |C| < 2).
3. The barrier bN < sqrt(v/zeta) used in the sketch of (N1) is PROVED (Lemma 4.3).
4. WARNING (Remark 4.2): bN(C;nu) <= (m^2-nu)/(2m-1) holds for nu <= (m-1)^2 but is false for (m-1)^2 < nu < m^2. Any argument in part (A) that bounds the factor
   bN(C_j; m^2 x^2) by (m^2/(2m-1))(1-x^2) for all x in [0,1] is wrong for x close to 1.
5. The slack available for absorbing an error in (A): S >= (14/45)(cosh(m tau) - cosh Lambda_0) (m >= 29), and cosh(m tau) - cosh Lambda_0 >= 0.692 (cosh(m tau) - 1) when C_2 <= 2;
   for C_2 > 2 the slack is cosh(m tau) - cosh L_0 >= lam (C_2^(-2) - C_1^(-2)) * 2 sinh(L_0) (from (4.5)), which is small for large C_2 (Proposition 5.4).

## 7. Numerical tests (NUMERICAL unless marked EXACT; none of this is used in the proofs)

All scripts are in this directory; `sh run_all.sh A|B|C|D|E` runs the campaign (each job about a minute or less, one process at a time); logs are in `logs/`
(75 log files, every one ends with ALL OK; `logs/summary.txt` is the table produced by `s5_collect.py`).

| script | what | precision | range | result |
|--------|------|-----------|-------|--------|
| `s0_identities.py` | Lemma 1.1 for symbolic m; ODE, recurrence, normalisations for m = 2..14, all k; (R), (1.3) symbolically | EXACT (sympy, integers) | | residuals 0 |
| `s0_identities.py` (d) | 2F1 forms = series (1.2); Wronskian; (1.6) | 40 digits | 400 random (m,C,nu) | max errors 2.8e-39, 2.6e-40, 5.7e-40 |
| `s1_slack_d.py` (seeds 1, 2) | Lemma 1.3, Lemma 2.2, Theorem 3.1 | 40 digits | 2489 + 2498 points; m in 2..28 and {29,30,31,32,37,44,45,60,61,80,99,100,127,150,199,200}; C: uniform, ~1/m, ~1/sqrt(m), 1e-8..0.1, 2-1e-12..2-0.3; nu: k^2, real in [0,m^2], negative down to -3m^2, around (m-1)^2, in ((m-1)^2,m^2], 0 | 0 violations |
| `s2_upper.py` (seeds 1, 2) | (4.1)-(4.6) | 40 digits (150 where a gap is below 1e-25) | 2495 + 2493 points for (4.1), (4.3); 2 x 625 for (4.2); 2 x 3318 for (4.4); 2 x 1250 for (4.5), C up to 2+1e5; 2 x 200 for (4.6); 2 x 60 for the expansion (4.2) | 0 violations; the false bound of Remark 4.2 is violated at 1249 of 1250 points; expansion (4.2): max relative deviation 2.6e-4 at 1e-9 < 2-C < 1e-7 |
| `s3_rho_exact.py` | Lemma 5.2, constants of Cor. 5.3, Rem. 5.5 | EXACT (Fractions, sympy) | m = 2..1500; symbolic m | 0 violations |
| `s3_chain.py m N` | every link of Theorem 5.1, (4.8), S > 0 | working precision 80 digits, tolerance 1e-60 | m = 2..28 (all; 280 pairs each), m in {29,30,31,32,37,44,45} (420 each), {60,61,80,99,100} (210), {127,150,199,200} (112); 11998 pairs; 14 sampling modes | 0 violations |
| `s3_m2.py` | Proposition 5.6 | 80 digits | 1400 pairs | 0 violations |
| `s6_crosscheck.py` | the value of S from `slib.py` against the coordinator's independent `chain.py` | double precision (limit of `chain.py`) | 12 pairs, m in {2,3,5,12,13,29,30,44,45,61}, below 2 and mixed | max difference 1.1e-16 |
| `s4_refine.py m N` | Corollary 5.3, Proposition 5.4(a), Remark 5.5 | 80 digits (DelBar by quadrature at 40 digits, tolerance 1e-25) | m in {2,...,8,12,13,20,21,28,29,30,31,32,45,60,61,100,101,150,199,200}; 6636 pairs | 0 violations |

Sampling modes for the pairs (C_1,C_2) (`slib.py`, function `sample`): small tau below 2; moderate tau; log-uniform C_2 in [1e-4,2]; mixed near 2; mixed at all scales
(|log(C/2)| from 1e-6 to 3); C ~ 1/m with small and with large tau; both above 2 (C_2 up to 1000, tau up to 10); tiny C_2 in [1e-12,1e-6] with tau from 1e-8 to 30;
tiny tau in [1e-12,1e-6] (also across C = 2); huge tau across 2 (C_2 down to 1e-8, C_1 up to 1e8); C_1 = 2 exactly or 2 - 1e-20..1e-3; C_2 = 2 exactly or 2-; C ~ 1/sqrt(m).
How S is evaluated: L_k from the polynomials; Del_k = log( r(min(C_1,2))/r(C_2) ) with r = gD/gN (mpmath 2F1, 80 digits); Lambda_k = L_k - Del_k; for odd m, Lambda_0 from gN(.;0)
below 2 and g_0 above 2; cosh differences via products of sinh (no cancellation). Values |Del_k| < 1e-65 are rounding noise of the subtraction and are set to 0 (the true Del_k <= q (1-C_2^2/4)^(m-1/2) is then positive but so small that S/slack changes by less than 1e-40).

Smallest margins (from `logs/summary.txt`; margin = 1 - X/Y for a link X <= Y; "0" means an equality case or an asymptotically tight case, see below):

| link | m = 3..28 | m = 29..200 | where it becomes tight |
|------|-----------|-------------|------------------------|
| (b) Del_k <= q (S1) | 1.6e-24 | 1.9e-23 | C -> 0 (d -> 1); margin ~ C^2 |
| (c) L_k <= B_k (S2) | 0 | 0 | equality for k = m-1 (L_k = B_k = tau) |
| 1 mean value theorem | 0 | 0 | Del_k << L_k |
| 2 (S1) | 1.6e-24 | 2.0e-22 | C -> 0 |
| 3 (S2) | 0 (m = 3: only k = m-1) | 1.7e-3 | C_1 = 2, C_2 near 2 |
| 4 sinh x/x | 5.2e-25 | 1.8e-23 | tau -> 0 |
| 5 exact inequality (5.3) | 0 (m = 3, 5: equality in (5.3a) when p = 0) | 1.3e-3 | q/p -> 0 (5.3b) |
| 6 Taylor | 1.2e-24 | 1.3e-22 | tau -> 0 |
| 7 Lambda_0 <= B | 0 | 0 | huge tau (cosh B << cosh A), or C near 2 |
| total: 1 - disc/(rho_m slack) | 0.680 (m = 3) | 0.9698 (m = 29) | |
| observed min of S/slack | 0.8468 (m = 4) | 0.9806 (m = 30) | proved: 1 - rho_m = 0.1833 (m = 4), 0.3116 (m = 30) |
| (4.8) min ratio lhs/rhs | 1.0000 | 1.0000 | C -> 2 |

Bottleneck. (1) The inequality that decides the constant 1 - rho_m of Theorem 5.1 is the exact inequality (5.3b) (rho2, the direction q/p -> 0, i.e. C_2 slightly below 2 and
C_1 large) for all even m >= 4 and odd m >= 7, and (5.3a) (rho1, the direction C_1 <= 2) for m = 3, 5; for m = 2 both fail (rho1 = 6/5, rho2 = 1). `s3_chain.py` prints this line
for every m. (2) In the sense "where the proof loses most": at the pair with the largest disc/(rho_m slack) (m = 29: C_1 = 0.05698, C_2 = 0.05691, ratio 0.0302) the seven
links lose the factors 0.69, 0.70, 0.097, 1.00, 0.86, 1.00, 0.74; the largest loss is link 3, i.e. (S2) used in the form beta_k <= mu_k at C ~ 1/m, where beta_k is much smaller.
No link has a negative margin anywhere; the links with margin 1e-22..1e-25 are tight only asymptotically (C -> 0 or tau -> 0) and their margins there are positive and
resolved at 80 digits.

Observed values of S/(cosh(m tau) - 1) (NUMERICAL): for C_1 <= 2 the minimum over the samples is 0.7412 (m = 29), 0.7415 (m = 30), 0.7488 (m = 200), attained as C_1, C_2 -> 2,
in agreement with Proposition 5.4(b) (limit 1 - mu_0^2/m^2 = 0.74115 for m = 29); the proved constant is 0.309. For C_2 <= 2: 0.7409 (m = 29); proved 0.215.
Over all pairs: as small as 1.3e-5 (m = 4, C ~ 950), in agreement with Proposition 5.4(a).
For small m the observed minimum of S/slack is at C -> 0, tau -> 0: 2/3 (m = 2), 8/9 (m = 3), i.e. 1 - 2 Sigma_0/m^2; for m >= 29 it is at C ~ 1.7/m, small tau.
Constants of Corollary 5.3 (m >= 29, `s4_refine.py`): observed min of 1 - min{e^(-delta),(1-delta/A)^2} is 0.7007 (claimed >= 0.692); observed slack/(cosh A - 1) >= 0.7409.
Remark 5.5: max Del_k/DelBar = 1.0000 (C -> 0); max disc/(rho_m theta slack) = 0.427 (m = 2), 0.393 (m = 3), 0.030 (m = 29); max disc/(rho' slack) = 0.400 (m = 3), 0.333 (m = 2), 0.030 (m = 29);
the two per-k inequalities of (R2) hold with max ratio 1.0000 (tight as C -> 0 resp. tau -> 0).
Proposition 5.6 (m = 2): min S/f = 1.0000002, min S/(cosh 2tau - 1) for C_1 <= 2 is 0.5556 (claimed 2/9), min S/slack = 0.6667.

## 8. Open points and limits of what is proved

- OPEN: the sharp constant. Theorem 5.1 gives S >= (1/3 - O(1/m)) slack; numerically S >= (1 - O(1/m)) slack (0.98 for m = 29). A sharper proof would have to use that
  beta_k << mu_k where d is not small (C = O(1/sqrt(m))), e.g. bD <= 1 + sqrt(v) tan(eps) from Lemma 4.3 and Theorem 3.1, together with (3.1) elsewhere. A floating-point
  estimate of such a case analysis suggested a constant near 0.84 for m >= 29; this was not written out and is not claimed. It is not needed for S > 0.
- Not possible (PROVED, Proposition 5.4): a bound S >= kappa (cosh(m tau) - 1) uniform in all C_1 > C_2 > 0. The task asked to "aim at" such a bound; it holds only for C_2 <= 2
  (Corollary 5.3) and with a constant below 3/4.
- Scope: this report proves (S) only. T needs (A) as well. The interpolant for non-integer nu above C = 2 (Section 6 of the paper) is not used here; Lambda_k for integer k is
  taken with b_k = beta_k on [2,inf) as stated in the brief.
- The explicit counterexample in Remark 4.2 is NUMERICAL (40 digits, margin 4.9e-4, three independent methods); the qualitative failure (4.2) is proved with standard Frobenius theory
  at the regular singular point C = 2 and Gauss' summation theorem (both quoted, not re-proved). A rigorous interval enclosure of the instance was not made.

## 9. Files (all in this directory)

`REPORT.md` (this file); `lib.py` (gN, gD, bN, bD by series and by 2F1; g_k, beta_k); `slib.py` (S, slack, disc, chain quantities, exact constants, sampler);
`s0_identities.py`, `s1_slack_d.py`, `s2_upper.py`, `s3_rho_exact.py`, `s3_chain.py`, `s3_m2.py`, `s4_refine.py`, `s5_collect.py`, `s6_crosscheck.py`, `run_all.sh`; `logs/*.log`, `logs/summary.txt`.
Nothing outside this directory was created or changed.
