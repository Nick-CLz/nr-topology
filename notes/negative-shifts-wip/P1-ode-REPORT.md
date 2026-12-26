# P1-ode: the ODE facts (N0)-(N3) for the even solution gN and bN = C d/dC log gN

Author: agent P1-ode.  Directory: `<scratch>/shiftwf/P1-ode/`.
Labels as in the brief: PROVED / EXACT / NUMERICAL / OPEN / FAILED.

Everything below is for an integer m >= 2 (integrality is used nowhere except in Part B of `t3_N2.py`, which is a redundant
cross-check; the proofs work verbatim for real m >= 2), for 0 < C < 2 and for **real** nu. The brief asks for 0 < nu < m^2; all of
(N0)-(N3) are proved for every real nu < m^2 (negative nu included) and every m >= 2, not only m >= 29.

## 0. Summary

Notation: z = C^2/4 in (0,1), zeta = 4/C^2 - 1 = (1-z)/z, D = C d/dC = 2z d/dz (so D zeta = -2(zeta+1)), v = m^2 - nu,

    b = bN = D log gN,   eta = -db/dnu,   theta = d eta/dnu = -d^2 b/dnu^2,   e = v eta / b = -(m^2-nu) d/dnu log bN,
    u = b - v eta,   eps = 1/e - 1 = u/(v eta),   chi = b sqrt(zeta/v),   beta = b/v.

| id | statement (for all m >= 2, 0 < C < 2) | label | where |
|----|----------------------------------------|-------|-------|
| N0 | gN >= (1-C^2/4)^(m/2) > 0 for all real nu <= m(m+1); gN > 1 and bN > 0 for nu < m^2; bN(C;m^2) = 0; eta > 0 and theta > 0 (bN strictly decreasing and strictly concave in nu) for all real nu <= m(m+1) | PROVED | Sect. 1, 4 |
| REG | nu -> bN(C;nu) is meromorphic in the complex plane and analytic in a neighbourhood of (-inf, m(m+1)]; bN = (m^2-nu) beta with beta analytic and > 0 there; beta(C;m^2) = eta(C;m^2) = T y_m(T) > 0 (explicit); so x -> bN(C;m^2 x^2) is real-analytic and even on \|x\| < sqrt(1+1/m), equals m^2 (1-x^2) * (positive analytic even function), and e(x) is real-analytic, even, e(1) = 1, e'(1) = 2 m^2 rho(C) | PROVED | Sect. 4.2, 8 |
| B1 | bN < sqrt(v/zeta)  (nu < m^2) | PROVED | Sect. 5 |
| B2 | bN < v/(zeta + (2m+1)/3)  (nu < m^2) | PROVED | Sect. 5 |
| B3 | v - zeta bN^2 - m bN > 0  (nu < m^2) | PROVED | Sect. 5 |
| N1 | 1/2 < e < 1  (nu < m^2), e = 1 at nu = m^2; sharper: 1/e - 1 < chi = bN sqrt(zeta/v) < 1 (B4) | PROVED | Sect. 6 |
| N3 | 0 < de/dnu < e(1-e)/v  (nu < m^2); equivalently P := v theta b - eta u > 0 and Q := 2 eta u - v theta b > 0; equivalently 2 beta'^2 < beta beta'' < beta'^2 + beta beta'/v ('= d/dnu); in particular v/bN is strictly concave in nu and (1/e - 1)/v is strictly increasing in nu | PROVED | Sect. 7 |
| N2 | 1/e - 1 < Y_m v, Y_m := sup_T y_m(T)^2 <= Fmax^2/m (Fmax = maximum of Dawson's function), Fmax^2 < 0.29276, hence 1/e - 1 < 0.29276 v/m <= 3v/(8m+4) for every m >= 2 (ratio of the last two <= 0.976 for m >= 2, <= 0.795 for m >= 29) | PROVED; the single number Fmax^2 < 0.29276 is EXACT (`t3_N2.py` A, rational arithmetic); for m >= 6 a five-term hand computation suffices | Sect. 8 |
| N2' | sharp form: sup over nu < m^2 of (1/e-1)/v equals rho(C) = beta_1(C)/beta_0(C) (limit nu -> m^2), and rho(C) <= Y_m | PROVED | Sect. 8.4 |
| N2num | sup_C rho(C) * (8m+4)/3 = 0.6611 (m=2), 0.6422 (3), 0.6043 (29), 0.6019 (60), 0.5998 (500), limit 0.5996. So the "0.652" of the brief is not the supremum: for m = 2 it is 0.6611 (still < 1) | NUMERICAL (40 digits) | Sect. 8.5 |
| C2 | limits at C -> 2: gN -> Gauss value > 0; bN -> v/(2m-1), eta -> 1/(2m-1), theta -> 0, e -> 1; first order: bN = v/(2m-1) + v(2m-1-v)/((2m-1)^2(2m-3)) zeta + o(zeta), 1 - e = v zeta/((2m-1)(2m-3)) + o(zeta) | PROVED | Sect. 9 |
| MON | if v >= 2m-1 (nu <= (m-1)^2): D bN > 0 (bN strictly increasing in C) and bN < v/(2m-1) on (0,2). In particular bN(C;0) < m^2/(2m-1) for both parities of m | PROVED | Sect. 10 |
| CEX | if 0 < v < 2m-1: bN is NOT monotone in C and bN > v/(2m-1) for C near 2 (the bound bN <= v/(2m-1) is FALSE there); true replacements: bN < 1, bN < 3v/(2m+1), bN < v beta_0(C) | PROVED (+ 40-digit counterexample) | Sect. 10 |
| S1 | odd solution: gD > 0 for nu <= m(m+1); bD > 1 for nu < (m-1)^2, bD = 1 at nu = (m-1)^2; d = bD - bN = C (1-C^2/4)^(m-1/2)/(gN gD), 0 < d < 1 for nu <= m^2; gk is a positive multiple of gN (m-k even) resp. gD (m-k odd) | PROVED | Sect. 11 |
| ID | all differential identities (R), (E1)-(E11) and all barrier computations | PROVED by hand in the text; EXACT (computer algebra) in `t1_symbolic.py`; expansions at C -> 0 EXACT in `t5_series.py` | Sect. 2-8 |
| NUM | every inequality used in a proof tested at >= 40 digits, m = 2..500, including C -> 0, C -> 2, nu -> 0, nu -> m^2 (7618 + 1500 points): no violation | NUMERICAL | Sect. 12 |

Nothing in the task remained OPEN. Two statements of the brief are corrected (N2num, CEX). The partial-fraction representation
of bN/(m^2-nu) mentioned in the brief is not used and not proved here.

How the proofs work: every statement is a "first zero" (maximum principle) argument for a first-order ODE in C, started from an explicit
Taylor expansion at C = 0. The chain of dependencies is

    Lemma 1,2 (regularity, gN > 0)  ->  N0  ->  B1 -> N1(e > 1/2);   N0 -> N1(e < 1);
    B2 -> B3 -> B4 (eps < chi) -> N3 (lower);    N1(e<1) -> N3 (upper);    N1(e<1) + explicit beta_0 + Dawson comparison -> N2.

---------------------------------------------------------------------------------------------------------------------------

## 1. The even solution; regularity; positivity

**Definition.** For complex nu and |z| <= 1 let

    gamma_0 = 1,   gamma_{j+1}(nu) = gamma_j(nu) * ((m-2j)^2 - nu) / ((2j+1)(2j+2)),        gN(C;nu) = sum_{j>=0} gamma_j(nu) z^j,   z = C^2/4.

(This is 2F1(-(m+kappa)/2, -(m-kappa)/2; 1/2; z), nu = kappa^2: (a)_j (b)_j = prod_{i<j} ((m-2i)^2-nu)/4 and (1/2)_j j! = prod_{i<j} (2i+1)(2i+2)/4.)
The gamma_j are polynomials in nu; gamma_1 = v/2, gamma_2 = v(v-4m+4)/24; for nu = m^2 all gamma_j (j >= 1) vanish: gN(C;m^2) = 1.

**Lemma 1 (regularity). PROVED.**
(a) For every R > 0 there is K with |gamma_j(nu)| <= K j^(-m-3/2) for all j >= 1 and all complex |nu| <= R.
(b) The three series S_k(z,nu) = sum_j j^k gamma_j(nu) z^j (k = 0,1,2) converge uniformly on {|z| <= 1} x {|nu| <= R}. Hence
    S_0 = gN, S_1 = z dgN/dz, S_2 = (z d/dz)^2 gN are continuous on {|z| <= 1} x C, holomorphic in nu for fixed z (entire functions of nu),
    holomorphic in (z,nu) for |z| < 1, and all their nu-derivatives are continuous on {|z| <= 1} x C.
(c) gN is an even solution of (C^2-4) g'' + (1-2m) C g' + (m^2-nu) g = 0 with gN(0) = 1.

Proof. (a) For |nu| <= R,
    |gamma_{j+1}/gamma_j| <= ((2j-m)^2 + R)/((2j+1)(2j+2)) = 1 - ((4m+6) j + 2 - m^2 - R)/(4j^2+6j+2) = 1 - (m+3/2)/j + O(j^-2),
uniformly in nu; taking logarithms and summing gives log|gamma_j| <= -(m+3/2) log j + const.
(b) sum j^2 j^(-m-3/2) < infinity because m > 3/2. Uniform limits of polynomials in nu are holomorphic in nu, and by Cauchy's integral
formula in nu the nu-derivatives inherit the continuity in (z,nu).
(c) In the variable z the equation is z(1-z) h'' + (1/2 - (1-m) z) h' - (v/4) h = 0 (`t1_symbolic.py`, Part 3). The coefficient of z^j is
(j+1)(j+1/2) gamma_{j+1} - [j(j-1) + (1-m) j + v/4] gamma_j = (j+1)(j+1/2) gamma_{j+1} - ((2j-m)^2 - nu)/4 * gamma_j = 0.  QED

**Lemma 2 (positivity up to nu = m(m+1)). PROVED.** For real nu <= m(m+1) and 0 <= C < 2:   gN(C;nu) >= (1 - C^2/4)^(m/2) > 0.

Proof. Put C = 2 cos(phi), 0 < phi <= pi/2, and psi(phi) = gN(2 cos phi; nu)/sin^m(phi). A direct computation (`t1_symbolic.py`, Part 3:
ODE = -sin^m(phi) [psi'' - (m(m+1)/sin^2(phi) - nu) psi]) gives

    psi'' = q psi,   q(phi) = m(m+1)/sin^2(phi) - nu >= m(m+1) - nu >= 0,

and psi(pi/2) = gN(0) = 1, psi'(pi/2) = 0 (gN is even in C and (sin^-m)' vanishes at pi/2). Let I be the set of phi_1 in (0,pi/2] such that
psi > 0 on [phi_1, pi/2]. On I we have psi'' >= 0, so psi' is nondecreasing, psi'(phi) <= psi'(pi/2) = 0, psi is nonincreasing in phi and
psi(phi) >= psi(pi/2) = 1. Hence I is closed in (0,pi/2]; it is open by continuity; so I = (0,pi/2] and psi >= 1, i.e. gN >= sin^m(phi).  QED

**Consequences / definitions.** Let Omega = {(C,nu) in (0,2) x R : gN(C;nu) != 0}; it is open and contains (0,2) x (-inf, m(m+1)]. On Omega

    b = bN := D gN/gN = 2 S_1/S_0,     D b = 4 (S_2 S_0 - S_1^2)/S_0^2,     eta := -db/dnu,     theta := d eta/dnu

are real-analytic in (C,nu). For fixed C in (0,2), nu -> b(C;nu) is a quotient of entire functions, i.e. meromorphic in the complex plane,
and analytic in a complex neighbourhood of (-inf, m(m+1)]. Since gN(C;m^2) = 1, b(C;m^2) = 0.

## 2. The differential equations

All identities of this section are verified by computer algebra in `t1_symbolic.py` (EXACT); the hand derivations are given.

**(R)**   zeta D b = v - zeta b^2 - (2m-1-zeta) b.
Proof: C^2 g'' = D^2 g - D g, so (C^2-4) g'' = -zeta (D^2 g - D g); the ODE becomes -zeta (D^2 g - D g) - (2m-1) D g + v g = 0; divide by g and use
D^2 g/g = D b + b^2.

Put **A := 2 zeta b + 2m-1-zeta**. Then (R) reads zeta D b = v + zeta b^2 - A b. Differentiating (R) once and twice in nu (dv/dnu = -1, dA/dnu = -2 zeta eta):

**(E1)**  zeta D eta + A eta = 1.
**(E4)**  zeta D theta + A theta = 2 zeta eta^2.

Consequences (each line: differentiate the definition and insert (R), (E1), (E4)):

**(E2)**  u = b - v eta:        zeta D u + A u = zeta b^2.
          [zeta D u = (v + zeta b^2 - A b) - v (1 - A eta) = zeta b^2 - A u.]
**(E3)**  w = v eta - b/2:      zeta D w + A w = (v - zeta b^2)/2.
          [zeta D w = v (1 - A eta) - (v + zeta b^2 - A b)/2.]
**(E7)**  e = v eta/b:          zeta D e = (v/b)(1 - e) - zeta b e.
          [zeta D log e = (1/eta - A) - (v/b + zeta b - A) = 1/eta - v/b - zeta b, and e/eta = v/b.]
**(E8)**  eps = 1/e - 1:        zeta D eps = (1 + eps) (v/b) (chi^2 - eps),      chi^2 = zeta b^2/v.
          [zeta D eps = -(1/e)(1/eta - v/b - zeta b), 1/eta = (v/b)(1+eps).]
**(E9)**  chi = b sqrt(zeta/v): zeta D chi = sqrt(zeta v) (1 - chi^2) - 2 m chi.
          [zeta D chi = sqrt(zeta/v) zeta D b + chi (D zeta)/2 = sqrt(zeta v)(1-chi^2) - (2m-1-zeta) chi - (zeta+1) chi.]
**(E5)**  Q = 2 eta u - v theta b:   zeta D Q + (2A - (v + zeta b^2)/b) Q = 2 u^2/b.
**(E6)**  P = v theta b - eta u:     zeta D P + (2A - (v + zeta b^2)/b) P = (v zeta b^2 eta^2 - u^2)/b.
          [zeta D(eta u) = u + zeta b^2 eta - 2A eta u;   zeta D(theta b) = 2 zeta eta^2 b + (v + zeta b^2) theta - 2A theta b.
           For Q: zeta D Q + 2AQ = 2u + 2 zeta b eta u - v (v + zeta b^2) theta; insert v theta = (2 eta u - Q)/b:
                  = 2u - 2 v eta u/b + (v + zeta b^2) Q/b = 2u^2/b + (v + zeta b^2) Q/b.
           For P: zeta D P + 2AP = 2 v zeta eta^2 b + v (v + zeta b^2) theta - u - zeta b^2 eta; insert v theta = (P + eta u)/b:
                  = (v + zeta b^2) P/b + (v eta u/b - u) + zeta b eta (2 v eta + u - b) = (v + zeta b^2) P/b - u^2/b + v zeta b eta^2.]
**(E10)** p = D b:              zeta D p + (A - 2(zeta+1)) p = 2 (zeta+1) b (b-1).        [apply D to (R).]

Relation to e (dv/dnu = -1, db/dnu = -eta, d eta/dnu = theta):

    de/dnu = P/b^2,        e(1-e)/v - de/dnu = Q/b^2,        P + Q = eta u,        v zeta b^2 eta^2 - u^2 = v^2 eta^2 (chi^2 - eps^2).            (2.1)

In terms of beta = b/v (' = d/dnu):  eta = beta - v beta',  u = v^2 beta',  theta = 2 beta' - v beta'',  e = 1 - v beta'/beta,

    P = v^2 [beta beta' - v (beta beta'' - beta'^2)],        Q = v^3 (beta beta'' - 2 beta'^2) = -v^3 beta^3 (1/beta)''.                        (2.2)

## 3. The first-zero lemma

**Lemma FZ. PROVED.** Let f be differentiable on (0,2), f > 0 on (0,delta) for some delta > 0, and suppose that D f(C_0) > 0 at every
C_0 in (0,2) with f(C_0) = 0. Then f > 0 on (0,2).

Proof. Otherwise C_0 := inf{C : f(C) <= 0} >= delta exists, f(C_0) = 0 by continuity and f > 0 on (0,C_0), so
f'(C_0) = lim_{h->0+} (f(C_0) - f(C_0-h))/h <= 0, i.e. D f(C_0) <= 0.  QED

It is applied in the form: if zeta D f + alpha f = S with alpha finite and S > 0 at the zeros of f, and f > 0 near C = 0, then f > 0.

## 4. Expansions at C -> 0, and (N0)

**Lemma 3 (expansions). PROVED** (and EXACT: `t5_series.py`, symbolic in m and v). For fixed nu, as z = C^2/4 -> 0 (all functions are analytic in z near 0,
with coefficients polynomial in v; termwise differentiation in nu is legitimate by Lemma 1):

    gN    = 1 + (v/2) z + (v (v-4m+4)/24) z^2 + O(z^3)
    b     = v z - (v (v+2m-2)/3) z^2 + O(z^3)               [log gN = (v/2) z - (v(v+2m-2)/12) z^2 + ..., b = 2 z d/dz log gN]
    eta   = z - (2 (v+m-1)/3) z^2 + O(z^3)                  [eta = +db/dv]
    theta = (2/3) z^2 + O(z^3)                              [theta = -d eta/dv]
    u     = (v^2/3) z^2 + O(z^3),       w = v eta - b/2 = (v/2) z + O(z^2)
    P     = (v^2/3) z^3 + O(z^4)                            [v theta b - eta u = (2/3 - 1/3) v^2 z^3]
    Q     = (2 v^3/45) z^4 + O(z^5)                         [see below]
    v/(zeta+c) - b = (v (v+2m+1-3c)/3) z^2 + O(z^3)         [v/(zeta+c) = v z/(1-(1-c)z)];   for c = (2m+1)/3:  = (v^2/3) z^2 + O(z^3)
    chi^2 = zeta b^2/v = v z + O(z^2),   eps = u/(v eta) = (v/3) z + O(z^2),   v - zeta b^2 - m b = v + O(z).

The coefficient of Q: the z^3-terms of 2 eta u and v theta b cancel. Q is analytic in z and satisfies (E5), which in the variable z reads
2(1-z) dQ/dz + c(z) Q = 2u^2/b with c(z) = 2A - v/b - zeta b = -3/z + O(1) (because A = -1/z + O(1), v/b = 1/z + O(1), zeta b = O(1)) and
2u^2/b = (2v^3/9) z^3 (1 + O(z)). If Q = q z^k (1 + O(z)) with q != 0, the left side is (2k-3) q z^(k-1) (1 + O(z)) and 2k-3 != 0; comparison
gives k = 4, 5 q = 2v^3/9. (Q is not identically 0 because the right side is not, for v != 0.) `t5_series.py` confirms 2v^3/45 by direct expansion.

**Proposition 4 (N0). PROVED.** Let 0 < C < 2.
(i)   For every real nu <= m(m+1): eta > 0 and theta > 0.
(ii)  For nu < m^2: b > 0 and gN > 1. For nu = m^2: b = 0, gN = 1. For m^2 < nu <= m(m+1): b < 0.
(iii) (Self-contained variant, without Lemma 2.) For nu < m^2 the positivity of gN on (0,2) also follows from the Riccati equation alone.

Proof. (ii) Let v > 0. b = v z + O(z^2) > 0 near C = 0, and at a zero of b equation (R) gives zeta D b = v > 0; Lemma FZ gives b > 0 on (0,2).
Then d/dC log gN = b/C > 0 and gN(0) = 1, so gN > 1. For v < 0 apply the same argument to -b.
(i) eta = z + O(z^2) > 0 near 0 and zeta D eta = 1 > 0 at a zero of eta by (E1). theta = (2/3) z^2 + ... > 0 near 0 and zeta D theta = 2 zeta eta^2 > 0
at a zero of theta by (E4) and eta > 0. Lemma FZ twice.
(iii) Let v > 0 and let C_0 <= 2 be the first zero of gN (C_0 = 2 if there is none). On (0,C_0) the function b is defined, satisfies (R), and b > 0
by the argument of (ii). If C_0 < 2, then gN > 0 on (0,C_0), gN(C_0) = 0, gN'(C_0) < 0 (a nontrivial solution has simple zeros), so b -> -infinity
as C -> C_0, contradicting b > 0.  QED

**Corollary 4.2 (regularity in nu; what is needed at x = 1). PROVED.** Fix C in (0,2) and define beta(C;nu) := b(C;nu)/(m^2-nu) for nu != m^2,
beta(C;m^2) := eta(C;m^2). Then
 * beta(C;.) is analytic in a complex neighbourhood of (-inf, m(m+1)] (b is analytic there and vanishes at nu = m^2);
 * beta > 0 on (-inf, m(m+1)] (Prop. 4(ii) for nu != m^2, Prop. 4(i) at nu = m^2), and d beta/dnu = u/v^2;
 * consequently F(x) := bN(C; m^2 x^2) = m^2 (1-x^2) beta(C; m^2 x^2) is a real-analytic even function of x on |x| < sqrt(1+1/m),
   positive on (-1,1), with a simple zero at x = 1:  F'(1) = -2 m^2 beta(C;m^2) = -2 m^2 eta(C;m^2) < 0;
 * e = v eta/b = eta/beta = 1 - v beta'/beta is analytic in nu near (-inf, m(m+1)], e = 1 at nu = m^2, and e(x) := e(C; m^2 x^2) is a real-analytic
   even function of x on |x| < sqrt(1+1/m) with e(1) = 1, e'(1) = 2 m^2 rho(C), rho := (d beta/dnu)/beta at nu = m^2 (see Sect. 8.4);
 * explicit value (Lemma 8.1): beta(C;m^2) = eta(C;m^2) = T y_m(T),  T = C/sqrt(4-C^2),  y_m(T) = (1+T^2)^(-m) int_0^T (1+tau^2)^(m-1) dtau.

**Remark 4.3 (integral formula; PROVED, not used).** With C = 2 cos(phi) and psi as in Lemma 2,
    eta(C;nu) = cot(phi) * int_phi^{pi/2} psi(theta)^2 dtheta / psi(phi)^2 .
Proof: W := psi d_nu psi' - psi' d_nu psi satisfies W' = -psi^2 and W(pi/2) = 0 (psi(pi/2) = 1, psi'(pi/2) = 0 for all nu), so
W(phi) = int_phi^{pi/2} psi^2; d_nu(psi'/psi) = W/psi^2; and b = -cot(phi) (m cot(phi) + psi'/psi) because D = -cot(phi) d/dphi.
(Checked to 50 digits in `t6_extra.py` (c).) This gives eta > 0 again.

## 5. Upper bounds for bN

Throughout this section nu < m^2 (v > 0), 0 < C < 2.

**Proposition 5. PROVED.**
(B1)  b < sqrt(v/zeta).
(B2)  b < v/(zeta + c_0),  c_0 := (2m+1)/3.   (More generally for every 0 < c <= (2m+1)/3; in particular b < 3v/(2m+1).)
(B3)  G := v - zeta b^2 - m b > 0.

Proof. (B1) f := sqrt(v/zeta) - b. Near C = 0: sqrt(v/zeta) ~ sqrt(v z), b ~ v z, so f > 0. D sqrt(v/zeta) = sqrt(v) zeta^(-3/2) (zeta+1). At a zero of f
(b = sqrt(v/zeta), zeta b^2 = v), by (R):
    zeta D f = sqrt(v/zeta)(zeta+1) + (2m-1-zeta) sqrt(v/zeta) = 2m sqrt(v/zeta) > 0.      Lemma FZ.
(B2) f := v/(zeta+c) - b; by Lemma 3, f = (v(v+2m+1-3c)/3) z^2 + O(z^3) > 0 near 0 if 3c <= 2m+1. D(v/(zeta+c)) = 2v(zeta+1)/(zeta+c)^2. At a zero of f, by (R),
    (zeta+c)^2/v * zeta D f = 2 zeta (zeta+1) - (zeta+c)^2 + zeta v + (2m-1-zeta)(zeta+c) = zeta (v + 2m+1-3c) + c (2m-1-c) > 0
for 0 < c <= (2m+1)/3 (then also c <= 2m-1 since m >= 1). Lemma FZ.
(B3) G -> v > 0 as C -> 0. Since zeta D b = G - (m-1-zeta) b and D zeta = -2(zeta+1),
    zeta D G = 2 (zeta+1) zeta b^2 - (2 zeta b + m) zeta D b,    and at a zero of G:    zeta D G = m b (2 zeta b + m-1-zeta).
At a zero of G we have v = b (zeta b + m); by (B2), b (zeta + c_0) < v = b (zeta b + m), i.e. zeta b > zeta + c_0 - m. Hence
    2 zeta b + m-1-zeta > zeta + 2 c_0 - m - 1 = zeta + (m-1)/3 > 0,
so D G > 0 at every zero of G. Lemma FZ.  QED

Remarks. (B1) shows beta = b/v < (v zeta)^(-1/2) -> 0 as nu -> -infinity. In the limit m -> infinity of the brief, b solves zeta b^2 + 2m b = v, so (B3)
(zeta b^2 + m b < v) has room; the same proof gives v - zeta b^2 - lambda b > 0 for 0 <= lambda <= m (the bracket becomes
(4m-3 lambda) zeta + lambda^2 - (5(2m+1)/3) lambda + 4m(2m+1)/3, which is >= 0 for lambda <= m).

## 6. (N1): 1/2 < e < 1, and the sharper bound eps < chi

**Theorem 6 (N1). PROVED.** For nu < m^2 and 0 < C < 2:
(i)   u = b - v eta > 0, i.e. e < 1; equivalently d/dnu (bN/v) = u/v^2 > 0.
(ii)  w = v eta - b/2 > 0, i.e. e > 1/2.
(iii) (B4)  eps = 1/e - 1 < chi = b sqrt(zeta/v) < 1,  i.e.  e > 1/(1+chi) > 1/2.

Proof. (i) u = (v^2/3) z^2 + ... > 0 near 0, and by (E2) zeta D u = zeta b^2 > 0 at a zero of u (b > 0 by Prop. 4). Lemma FZ.
(ii) w = (v/2) z + ... > 0 near 0, and by (E3) zeta D w = (v - zeta b^2)/2 > 0 at a zero of w, by (B1). Lemma FZ.
(iii) chi < 1 is (B1). f := chi - eps = sqrt(v z)(1 + O(sqrt z)) > 0 near 0 (Lemma 3). By (E8), (E9), at a zero of f (eps = chi, and v chi/b = sqrt(zeta v)):
    zeta D f = sqrt(zeta v)(1-chi^2) - 2m chi - (1+chi)(v/b)(chi^2 - chi) = 2 sqrt(zeta v)(1-chi^2) - 2m chi = 2 sqrt(zeta/v) (v - zeta b^2 - m b) > 0
by (B3). Lemma FZ.  QED

(By (E8) alone: eps > 0 because D eps > 0 where eps = 0, and eps < 1 because D eps < 0 where eps = 1 (chi < 1); this is a second proof of (i), (ii).)
In the limit of the brief, e = 1/2 + 1/(2 sqrt(1+zeta t)); so the constant 1/2 cannot be improved uniformly in m.
(NUMERICAL: inf_C e(C;0) = 0.783 (m=2), 0.550 (m=29), 0.511 (m=500); by N3 the infimum over nu in [0,m^2) is attained at nu = 0.)

## 7. (N3): 0 < de/dnu < e(1-e)/v

**Theorem 7 (N3). PROVED.** For nu < m^2 and 0 < C < 2:   Q > 0 and P > 0, i.e. (by (2.1))

    0 < de/dnu < e (1-e)/v .

Proof. Upper bound (Q > 0). Q = (2v^3/45) z^4 + ... > 0 near 0 (Lemma 3). In (E5) the coefficient 2A - (v + zeta b^2)/b is finite (b > 0) and the right side
2u^2/b is > 0 (Theorem 6(i)). So D Q > 0 at every zero of Q. Lemma FZ.
Lower bound (P > 0). P = (v^2/3) z^3 + ... > 0 near 0. In (E6) the right side is (v zeta b^2 eta^2 - u^2)/b = v^2 eta^2 (chi^2 - eps^2)/b > 0 by Theorem 6(iii).
So D P > 0 at every zero of P. Lemma FZ.  QED

**Corollary 7.1. PROVED.** For fixed C and nu < m^2 (' = d/dnu, beta = bN/v):
(a) e is strictly increasing in nu;
(b) 1/beta = v/bN is strictly concave in nu (Q = -v^3 beta^3 (1/beta)'');
(c) r(nu) := (1/e - 1)/v is strictly increasing in nu:  dr/dnu = (e(1-e)/v - de/dnu)/(e^2 v) = Q/(e^2 v b^2) > 0;
(d) with x = sqrt(nu)/m, t = 1-x^2:  0 <= e'(x) <= 2 x e (1-e)/t on [0,1) (strict for 0 < x < 1), which is the form used in (A6) of the brief.

Remark. (b) is what the representation bN/(m^2-nu) = sum_j w_j/(lambda_j - nu), w_j > 0, of the brief would give by Cauchy-Schwarz; here it is obtained
without that representation. The lower bound de/dnu > 0 is NOT a consequence of such a representation alone (single poles close to m^2 with a large
additive constant violate it); it needs (B3)/(B4).

## 8. (N2): 1/e - 1 <= const * v/m

### 8.1 The value at nu = m^2

Let T := C/sqrt(4-C^2) = zeta^(-1/2), a bijection (0,2) -> (0,infinity); z = T^2/(1+T^2), D T = T(1+T^2). For T > 0 put

    y_m(T) := (1+T^2)^(-m) int_0^T (1+tau^2)^(m-1) dtau ,         so        (1+T^2) y' + 2 m T y = 1,   y(0) = 0.                           (8.1)

**Lemma 8.1. PROVED.** beta_0(C) := beta(C;m^2) = eta(C;m^2) = T y_m(T); i.e. sqrt(zeta) eta(C;m^2) = y_m(T).

Proof. At nu = m^2, b = 0 and (E1) is zeta D eta + (2m-1-zeta) eta = 1. With D = T(1+T^2) d/dT and zeta = T^-2 one checks that eta~ := T y_m(T) satisfies
zeta D eta~ + (2m-1-zeta) eta~ = (1+T^2) y' + 2 m T y = 1 (`t1_symbolic.py`). The difference delta = eta - eta~ solves the homogeneous equation, whose
solutions are c T (1+T^2)^(-m). As C -> 0, eta = z + O(z^2) and eta~ = T^2 + O(T^4) = z + O(z^2), so delta = O(T^4), hence c = 0.  QED

### 8.2 Comparison with Dawson's function

Let F(x) = exp(-x^2) int_0^x exp(s^2) ds (F' = 1 - 2xF, F(0) = 0, F > 0 for x > 0) and Fmax := sup_{x>0} F(x).

**Lemma 8.2. PROVED.** For all m > 0 and T > 0:   y_m(T) <= m^(-1/2) F( sqrt(m log(1+T^2)) ) <= Fmax/sqrt(m).

Proof. Let X(T) = sqrt(m log(1+T^2)) and Y(T) = m^(-1/2) F(X(T)). Then 2XX' = 2mT/(1+T^2) and
    Y' = m^(-1/2) X' (1 - 2XF(X)) = sqrt(m) T/((1+T^2) X) - (2mT/(1+T^2)) Y,
so (1+T^2) Y' + 2mT Y = sqrt(m) T/X = T/sqrt(log(1+T^2)) >= 1, because log(1+T^2) <= T^2. With (8.1), Delta = Y - y satisfies
(1+T^2) Delta' + 2mT Delta >= 0, i.e. ((1+T^2)^m Delta)' >= 0, and Delta -> 0 as T -> 0. Hence Delta >= 0.  QED

**Lemma 8.3. PROVED + EXACT.** Let q(x) = 2xF(x). Then q' = q/x + 2x(1-q), so q' > 0 wherever q = 1; hence q - 1 changes sign exactly once, at a point x*
(q < 1 on (0,x*), q > 1 on (x*,infinity); if q < 1 everywhere, F would be increasing and F < 1/(2x) -> 0, a contradiction). F increases on (0,x*) and
decreases afterwards, Fmax = F(x*) = 1/(2x*), and

    q(x_0) < 1   =>   x_0 < x*   =>   Fmax < 1/(2 x_0).

F(x) = sum_{j>=0} (-1)^j 2^j x^(2j+1)/(2j+1)!! is alternating with decreasing terms for 0 < x < sqrt(3/2) (ratio 2x^2/(2j+3) < 1), so F(x) is below every partial
sum that ends with a positive term.
 * EXACT (`t3_N2.py` Part A, rational arithmetic): for x_0 = 9241/10000, 2 x_0 * (partial sum through j = 12) = 0.9999579... < 1. Hence
       x* > 0.9241,   Fmax < 0.541067,   Fmax^2 < 1/(4 x_0^2) = 0.29275348... < 0.29276.
 * By hand (enough for m >= 6): x_1 = 0.85, 2x_1^2 = 1.445, terms 0.85, 0.4094167, 0.1183214, 0.0244249, 0.0039216; F(0.85) <= 0.5384014,
       2 * 0.85 * 0.5384014 = 0.91528 < 1, so Fmax < 1/1.7 and Fmax^2 < 100/289 = 0.346021.
 * NUMERICAL (40 digits): x* = 0.9241388730045917670128232715043459756963,  Fmax^2 = 0.2927288530110849547018479040132588663286.

### 8.3 The theorem

**Theorem 8 (N2). PROVED** (the number Fmax^2 < 0.29276 is EXACT). Let Y_m := sup_{T>0} y_m(T)^2. For all m >= 2, 0 < C < 2 and real nu < m^2:

    1/e - 1  <  Y_m v  <=  (Fmax^2/m) v  <  0.29276 v/m  <=  3 v/(8m+4) ,        v = m^2 - nu.

So e > 1/(1 + gamma v/m) with gamma = Fmax^2 = 0.29273 < 3/8; in the notation of (A7), e_j >= max(1/2, 1/(1 + 3 m^2 t/(8m+4))) holds with room:
0.29276 (8m+4)/(3m) = 0.9759 (m = 2), 0.8198 (m = 10), 0.7942 (m = 29), -> 0.7807 (m -> infinity).

Proof. By Theorem 6(i), d beta/dnu = u/v^2 > 0 for nu < m^2, so beta(C;nu) < beta(C;m^2) = beta_0(C) = T y_m(T) (Lemma 8.1). Therefore

    chi^2 = zeta b^2/v = v zeta beta^2 < v zeta beta_0^2 = v y_m(T)^2 <= v Y_m .                                                               (8.2)

Let f := Y_m v - eps. Near C = 0, eps -> 0, so f > 0. By (E8), zeta D f = (1+eps)(v/b)(eps - chi^2), and at a zero of f we have eps = Y_m v > chi^2 by (8.2),
so D f > 0. Lemma FZ gives eps < Y_m v. Y_m <= Fmax^2/m is Lemma 8.2, Fmax^2 < 0.29276 is Lemma 8.3, and 0.29276 (8m+4) <= 3m iff m >= 1.78.
(With the hand bound 100/289: 100 (8m+4) <= 867 m iff m >= 5.97.)  QED

Independent cross-check of Y_m < 3/(8m+4) without Dawson's function (EXACT, `t3_N2.py` Part B): as in Lemma 8.3, q_m(T) := 2mT y_m(T) satisfies
q' = q/T + 2mT(1-q)/(1+T^2), so q_m - 1 changes sign once, at T*_m, and max y_m = 1/(2m T*_m). For T_0^2 = (2m+1)/(3m^2) the number q_m(T_0) is rational;
q_m(T_0) < 1 for m = 2..200 (largest value 820/867 at m = 2), which gives Y_m < 1/(2m T_0)^2 = 3/(8m+4); for all m >= 5 the alternating series
y = T - (2m+1)T^3/3 + (2m+1)(2m+3)T^5/15 - ... gives q_m(T_0) <= f(s), s = 2+1/m, f(s) = (2s/3)(1 - s^2/9 + s^3(3s-4)/135), f increasing on [2,2.2], f(11/5) = 0.9787 < 1.

### 8.4 The sharp form

Write beta(C;nu) = beta_0(C) - beta_1(C) v + O(v^2) (so beta_1 = d beta/dnu at nu = m^2) and rho(C) := beta_1(C)/beta_0(C). Inserting b = v beta_0 - v^2 beta_1 + ...
into (R):  zeta D beta_1 + (2m-1-zeta) beta_1 = zeta beta_0^2, hence

**(E11)**   zeta D rho = zeta beta_0 - rho/beta_0,   i.e.   (1+T^2) y rho' + rho = y^2   (y = y_m(T), ' = d/dT);   rho = z/3 + O(z^2) at C -> 0;
            explicitly rho = y1/y with y1(T) = (1+T^2)^(-m) int_0^T (1+tau^2)^(m-1) y_m(tau)^2 dtau.

**Theorem 8' (N2'). PROVED.** For nu < m^2: (1/e - 1)/v < rho(C) = lim_{nu -> m^2} (1/e - 1)/v, and rho(C) <= Y_m for all C.

Proof. (1/e-1)/v = (beta - eta)/(v eta) = beta'/eta (as beta - eta = v beta'), which is analytic at nu = m^2 with value beta_1/beta_0 = rho. By Corollary 7.1(c) it is
strictly increasing in nu on (-inf, m^2) and continuous at nu = m^2. rho <= Y_m follows by letting nu -> m^2 in Theorem 8.  QED

(By (E11), d rho/dT = (y^2 - rho)/((1+T^2) y): at an interior maximum of rho, rho = y_m(T)^2 <= Y_m. Numerically rho has exactly one critical point, a maximum.)

So the supremum over nu of (1/e-1)/v is exactly rho(C); N2 is a statement about the single function rho of one variable.

### 8.5 Numerical values (NUMERICAL, 40 digits; `t3_N2.py` Parts C, D)

    m         2       3       4       5       8       13      29      60      150     500     infinity
    m Y_m     0.26934 0.27662 0.28044 0.28280 0.28642 0.28881 0.29096 0.29187 0.29238 0.29263 0.292729 (= Fmax^2)   [increasing in m]
    sup_C rho(C) (8m+4)/3
              0.66110 0.64218 0.63216 0.62596 0.61637 0.61003 0.60431 0.60187 0.60050 0.59985 0.59957
    Y_m (8m+4)/3
              0.89779 0.86059 0.84132 0.82954 0.81153 0.79978 0.78926 0.78480 0.78229 0.78111 0.78061

The second row is the true supremum of (1/e-1)(8m+4)/(3v) over C and nu (the brief reports 0.652 from random points; the supremum is 0.6611 for m = 2,
attained in the limit nu -> m^2 at C^2/4 = 0.5504; for m >= 29 it is <= 0.6044). The third row is what Theorem 8 proves.
The limit m -> infinity: with s = m z, m beta_0 -> B_0(s) = sqrt(s) F(sqrt(s)), m^2 beta_1 -> B_1, 2 s B_1' + (2s-1) B_1 = B_0^2, sup_s B_1/B_0 = 0.224840 at s = 1.7829.

## 9. The point C = 2

**Proposition 9 (C2). PROVED.** Let nu be real, nu <= m(m+1).
(a) gN, D gN, D^2 gN and their nu-derivatives extend continuously to C = 2, and
        gN(2;nu) = sum_j gamma_j(nu) = Gamma(1/2) Gamma(m+1/2) / ( Gamma((m+1+kappa)/2) Gamma((m+1-kappa)/2) ) > 0      (kappa = sqrt(nu); Gauss).
    Hence b, D b, eta, D eta, theta, D theta, e extend continuously to (0,2] x (-inf, m(m+1)].
(b) b(2;nu) = v/(2m-1),   eta(2;nu) = 1/(2m-1),   theta(2;nu) = 0,   e(2;nu) = 1.
(c) b is a C^1 function of zeta in [0,infinity) and, with b_0 = v/(2m-1),
        db/dzeta at zeta = 0:      b_1 = b_0 (1-b_0)/(2m-3) = v (2m-1-v)/((2m-1)^2 (2m-3)),
        d eta/dzeta at zeta = 0:   eta_1 = (2m-1-2v)/((2m-1)^2 (2m-3)),        d theta/dzeta at 0:   2/((2m-1)^2 (2m-3)),
        u = v^2 zeta/((2m-1)^2 (2m-3)) + o(zeta),        1 - e = v zeta/((2m-1)(2m-3)) + o(zeta)        (zeta -> 0).

Proof. (a) Lemma 1(b) (this is where m >= 2 is used: sum j^2 |gamma_j| < infinity), and Gauss' summation theorem for 2F1(a,b;1/2;1), 1/2 - a - b = m + 1/2 > 0.
The value is positive: for 0 <= nu < (m+1)^2 both Gamma arguments are positive; for nu < 0 the denominator is |Gamma((m+1)/2 + i|kappa|/2)|^2.
(b) Let C -> 2 in (R): zeta -> 0 and D b stays bounded, so 0 = v - (2m-1) b(2;nu). This holds identically in nu, and nu-derivatives commute with the limit
(locally uniform convergence of analytic functions of nu, Lemma 1(b)); differentiate in nu.
(c) b is C^1 in z on (0,1], hence in zeta = (1-z)/z on [0,infinity), and D b = D zeta * db/dzeta = -2(zeta+1) db/dzeta. Write (R) as
(v - (2m-1) b)/zeta = D b + b^2 - b and let zeta -> 0: -(2m-1) b_1 = -2 b_1 + b_0^2 - b_0. The formulas for eta_1, theta_1 follow by differentiating
b_1 in nu (eta_1 = +d b_1/dv etc.; again the limit commutes with d/dnu), and u = b - v eta, 1 - e = u/b.  QED

Remarks. (1) The same argument shows that every solution of the Riccati equation (R) that is C^1 up to C = 2 takes the value v/(2m-1) there; for integers nu = k^2 this
is beta_k(2) = (m^2-k^2)/(2m-1) of the brief. (2) The exponents of the ODE at C = 2 are 0 and m+1/2; gN = A_1 Phi_1 + A_2 Phi_2 with Phi_2 ~ (1-z)^(m+1/2),
so bN is C^1 but (for general nu) not analytic at C = 2: the remainder in (c) is O(zeta^(m-1/2)) + O(zeta^2), i.e. O(zeta^(3/2)) for m = 2 (visible in `t4_C2.py` (b)).

## 10. Monotonicity in C and the bound v/(2m-1)

**Proposition 10 (MON, CEX). PROVED.** Let v = m^2 - nu > 0, 0 < C < 2.
(a) If v >= 2m-1 (i.e. nu <= (m-1)^2): bN < v/(2m-1) and D bN > 0 on (0,2). In particular this holds for nu = 0 and for all integers nu = k^2, 0 <= k <= m-1,
    for both parities of m-k; e.g. bN(C;0) < m^2/(2m-1).
(b) If 0 < v < 2m-1 (i.e. (m-1)^2 < nu < m^2): bN < 1 on (0,2), but bN > v/(2m-1) and D bN < 0 for all C sufficiently close to 2. So bN is not
    monotone in C and the bound bN <= v/(2m-1) is false.
(c) For all v > 0: bN < v/(zeta + (2m+1)/3) < 3v/(2m+1) (B2), and bN < v beta_0(C) = v T y_m(T) (proof of Theorem 8).
(d) For v = 2m-1 exactly: bN = 1 - (1-C^2/4)^(m-1/2)/gN.

Proof. (a) First the bound. If v > 2m-1: f := v/(2m-1) - b > 0 near 0, and at a zero of f (b = v/(2m-1) > 1), by (R),
zeta D f = -zeta D b = -(v - (2m-1) b) - zeta b (1-b) = zeta b (b-1) > 0; Lemma FZ. If v = 2m-1: the constant function 1 solves (R) (it is bD, Sect. 11).
(R) is a first-order ODE in C with a right-hand side that is smooth in (C,b) for 0 < C < 2, so two different solutions never meet; bN -> 0 at C -> 0, hence
bN != 1 everywhere and bN < 1 = v/(2m-1). (The explicit formula is (d).)
Monotonicity: write (R) as zeta D b = [v - (2m-1) b] + zeta b (1-b). Where b <= 1 both terms are >= 0 and the first is > 0, so D b > 0 there. If b never
exceeds 1 we are done. Otherwise (then v > 2m-1) let C_1 be the first point with b = 1; D b(C_1) > 0. Suppose p := D b has a zero in (C_1,2) and let C_2 be the
first one. Then p > 0 on [C_1,C_2), so b(C_2) > 1, and (E10) gives zeta D p (C_2) = 2(zeta+1) b (b-1) > 0, contradicting p > 0 on [C_1,C_2), p(C_2) = 0.
(b) f := 1 - b > 0 near 0 and at a zero of f, zeta D f = -(v - (2m-1)) > 0; Lemma FZ. By Proposition 9(c), b = b_0 + b_1 zeta + o(zeta) with 0 < b_0 < 1,
b_1 = b_0(1-b_0)/(2m-3) > 0, and D b -> -2 b_1 < 0 as C -> 2.
(d) Sect. 11: bD = 1 and d = bD - bN = C (1-C^2/4)^(m-1/2)/(gN gD) with gD = C.  QED

Counterexample to "bN <= v/(2m-1)" and to "bN nondecreasing in C" (NUMERICAL, 40 digits, `t4_C2.py`):  m = 29, nu = 840 (v = 1):

    v/(2m-1)   = 0.01754385964912280701754385964912280701754
    bN(1)      = 0.01872882233443121550308492200748600659252     D bN(1)    = -0.00413624
    bN(1.9)    = 0.01757792223824348379355321357744473345043     D bN(1.9)  = -0.000703007
    bN(1.99)   = 0.01754701892336286340225433073554391916785     D bN(1.99) = -0.000633796

(also m = 2, nu = 3.5: bN(1.9) = 0.17641420282194699752... > 1/6.) The size of the overshoot for nu -> m^2: sup_C beta_0(C) (2m-1) = 1.125 (m = 2, at C = sqrt 3),
1.178 (m = 3), 1.274 (m = 29), 1.284 (m = 500), limit max 2xF(x) = 1.2847 (NUMERICAL).
Corrected statement: bN <= v/(2m-1) on (0,2) **iff** v >= 2m-1 (i.e. nu <= (m-1)^2), and bN is monotone in C iff v >= 2m-1; for all v > 0,
bN < min( max(1, v/(2m-1)), 3v/(2m+1), v beta_0(C) )   (PROVED; beta_0(C) = T y_m(T) is explicit, and numerically beta_0 (2m-1) <= 1.285 for all tested m).
For the application (S2) only integers nu = k^2, 0 <= k <= m-1, occur, and these have v = m^2-k^2 >= 2m-1: there the bound of the brief is true as stated,
and since (m^2-k^2)/(2m-1) <= m-k for k <= m-1, also bN(C;k^2) < m-k on (0,2).

## 11. The odd solution; (S1) and (S2)

gD(C;nu) := C sum_j delta_j(nu) z^j, delta_0 = 1, delta_{j+1} = delta_j ((m-1-2j)^2 - nu)/((2j+2)(2j+3)) (= C 2F1((1-m-kappa)/2,(1-m+kappa)/2;3/2;z));
the analogue of Lemma 1 holds with the same proof (delta_j = O(j^(-m-3/2)) locally uniformly in nu), so gD, D gD, D^2 gD are continuous on (0,2] x C and entire in nu.
bD := D gD/gD = 1 + ((v-(2m-1))/3) z + O(z^2) (delta_1 = (v-(2m-1))/6). For nu = (m-1)^2: delta_1 = 0, so gD = C and bD = 1 identically.

**Proposition 11 (S1, S2). PROVED.** Let 0 < C < 2.
(a) gD >= 2 arcsin(C/2) (1-C^2/4)^(m/2) >= C (1-C^2/4)^(m/2) > 0 for every real nu <= m(m+1).
(b) Wronskian: gN gD' - gN' gD = (1 - C^2/4)^(m-1/2). Hence d := bD - bN = C (1-C^2/4)^(m-1/2)/(gN gD) > 0 for nu <= m(m+1).
(c) d < 1 for nu <= m^2.   [(b) and (c) are (S1): 0 < bD - bN < 1.]
(d) bD > 1 for nu < (m-1)^2, bD = 1 for nu = (m-1)^2, bD < 1 for (m-1)^2 < nu <= m(m+1).
(e) For integers 0 <= k <= m the polynomial g_k of the brief equals g_k(0) gN(.;k^2) if m-k is even (g_k(0) = m!/(((m-k)/2)! ((m+k)/2)!) > 0) and
    g_k'(0) gD(.;k^2) if m-k is odd (g_k'(0) = m!/(((m-k-1)/2)! ((m+k-1)/2)!) > 0). So beta_k = bN resp. bD at nu = k^2.
(f) If v > 2m-1 (nu < (m-1)^2):  1 < bD < v/(2m-1) and D bD > 0 on (0,2).   If 0 < v < 2m-1:  v/(2m-1) < bD < 1 and D bD < 0 on (0,2).
    In all cases (nu <= m(m+1)) bD -> v/(2m-1) as C -> 2.
(g) Consequently, for all integers 0 <= k <= m-1 and both parities of m-k:  beta_k(C) <= (m^2-k^2)/(2m-1) <= m-k on (0,2], beta_k is nondecreasing in C on (0,2),
    and beta_k(2) = (m^2-k^2)/(2m-1). (For m-k even this is Proposition 10(a); for m-k odd it is (f) and, for k = m-1, bD = 1.) This is (S2) for C <= 2.

Proof. (a) psi_D := gD/sin^m(phi) solves psi'' = q psi with q >= 0 (as in Lemma 2), psi_D(pi/2) = gD(0) = 0, psi_D'(pi/2) = -2 gD'(0) = -2. So psi_D > 0 on some
interval (phi_1, pi/2); take it maximal. There psi_D'' >= 0, so psi_D'(phi) <= psi_D'(pi/2) = -2 and psi_D(phi) >= 2 (pi/2 - phi) > 0. If phi_1 > 0 this gives
psi_D(phi_1) >= 2(pi/2 - phi_1) > 0, contradicting maximality. So psi_D >= 2(pi/2 - phi) = 2 arcsin(C/2) on (0,pi/2].
(b) For (C^2-4) g'' + (1-2m) C g' + v g = 0 the Wronskian W satisfies W' = -(1-2m) C/(C^2-4) W = -(2m-1) C/(4-C^2) W, W(0) = gN(0) gD'(0) - gN'(0) gD(0) = 1;
and bD - bN = C (gD'/gD - gN'/gN) = C W/(gN gD).
(c) d = 1 - ((2v+2m-1)/3) z + O(z^2) < 1 near C = 0 (v >= 0). Two solutions of (R) satisfy zeta D d = -(zeta (bD+bN) + 2m-1-zeta) d (subtract the two equations).
At a zero of f := 1-d we have bD = bN+1 and zeta D f = zeta (2 bN + 1) + 2m-1-zeta = 2 zeta bN + 2m-1 > 0 because bN >= 0 for nu <= m^2. Lemma FZ.
(d) At b = 1, (R) gives zeta D b = v - (2m-1). For v > 2m-1: f := bD - 1 = ((v-(2m-1))/3) z + ... > 0 near 0 and D f > 0 at zeros of f; for v < 2m-1 the same with
f := 1 - bD. Lemma FZ. (bD is defined on (0,2) by (a).)
(e) g_k = sum_l c_l C^(m-2l-k), c_l = m!/(l!(l+k)!(m-2l-k)!), solves the ODE with nu = k^2: the coefficient of C^j, j = m-2l-k, is
[(m-j)^2 - k^2] c_l - 4(j+2)(j+1) c_{l-1} = 4 l (l+k) c_l - 4 (j+2)(j+1) c_{l-1} = 0, because c_l/c_{l-1} = (j+2)(j+1)/(l(l+k)). g_k has the parity of m-k, and
the even (odd) solutions of the ODE, which is regular at C = 0 and invariant under C -> -C, are the multiples of gN (gD).
(f) Let v > 2m-1. f := v/(2m-1) - bD -> v/(2m-1) - 1 > 0 as C -> 0; at a zero of f, b := bD = v/(2m-1) > 1 and zeta D f = -zeta D b = zeta b (b-1) > 0 (the
computation of Proposition 10(a), valid for every solution of (R)). Lemma FZ. Next p := D bD = (2(v-(2m-1))/3) z + O(z^2) > 0 near 0, and (E10) holds for
every solution of (R); at a zero of p it gives zeta D p = 2(zeta+1) bD (bD-1) > 0 by (d). Lemma FZ.
Let 0 < v < 2m-1. f := bD - v/(2m-1) -> 1 - v/(2m-1) > 0; at a zero of f, b = v/(2m-1) in (0,1) and zeta D f = [v - (2m-1) b] + zeta b (1-b) = zeta b (1-b) > 0.
Lemma FZ; so v/(2m-1) < bD < 1 (upper bound: (d)). Then -p = -D bD > 0 near 0 and at a zero of p, zeta D(-p) = 2(zeta+1) bD (1-bD) > 0. Lemma FZ.
Limit at C = 2: gD(2;nu) = 2 Gamma(3/2) Gamma(m+1/2)/(Gamma((m+2+kappa)/2) Gamma((m+2-kappa)/2)) > 0 (Gauss), so bD is C^1 up to C = 2 and
Remark (1) after Proposition 9 applies.
(g) v = m^2-k^2 >= 2m-1 for k <= m-1, with equality iff k = m-1; (m^2-k^2)/(2m-1) <= m-k iff m+k <= 2m-1.  QED

## 12. Numerical tests (NUMERICAL unless marked EXACT)

All scripts are in this directory; logs in `logs/`. Evaluation (`lib.py`): gN and its nu-derivatives up to order 2 are computed from the power series
with exact termwise nu-differentiation (jet arithmetic; no numerical differentiation), by the series in z for z <= 1/2 and by the local Frobenius basis at
z = 1 for z > 1/2 (connection coefficients by matching at z = 1/2). The working precision is raised automatically against cancellation. Self-test: the two
evaluators agree to > 90 digits on the overlap, agree with mpmath's hyp2f1 (+ numerical nu-derivative) to 50 digits, and gN(2;nu) agrees with Gauss' formula to 1e-58.

| script | what | result |
|--------|------|--------|
| `t1_symbolic.py` (EXACT, 4 s) | (E1),(E4) from (R); (E2),(E3),(E5)-(E11); formulas (2.1); all barrier computations of Sect. 5, 6, 10, 11; the three forms of the ODE; equation (8.1) and Lemma 8.1; q' formula | 36 identities, all OK |
| `t5_series.py` (EXACT, 10 s) | Lemma 3 (all expansions, incl. Q = 2v^3 z^4/45), beta_0, beta_1, rho, T y_m(T) = beta_0 to O(z^6), bD, d | all OK |
| `t3_N2.py` (EXACT A, B; NUMERICAL C, D; 15 s) | A: 2 x_0 F(x_0) < 1 at x_0 = 0.9241 and x_1 = 0.85; B: q_m(T_0) < 1, m = 2..200, and f(11/5) < 1; C: Lemma 8.2 on a grid (m = 2..500), m Y_m; D: sup_C rho | all OK; table in 8.5 |
| `t2_numeric.py` via `run_t2.sh` (37 runs, each <= about 1 min) | see below | no violation |
| `t4_C2.py` (50 s) | Gauss value; Prop. 9(c) at 1-z = 1e-6, 1e-12, 1e-24; Prop. 10(a) on 477 points v > 2m-1 and 72 points v = 2m-1, Prop. 10(b),(c) on 360 points v < 2m-1; the counterexamples | all OK |
| `t6_extra.py` (55 s) | nu < 0 (180 points, all inequalities of t2); m^2 < nu <= m(m+1) (168 points: psi >= 1, b < 0, eta > 0); Prop. 11 on 588 points (gD > 0, bD vs 1, 0 < d < 1 via the Wronskian formula, g_k vs gN, gD); Remark 4.3 | all OK |

**`t2_numeric.py`** (>= 40 digits; the margins are in fact correct to > 60 digits: every 6th point is recomputed with 45 more digits, largest relative change of
any printed margin < 1e-65). For each m in {2,3,4,5,6,8,10,13,20,29,30,31,45,60,100,150,250,500}:
 * C -> 0: z = C^2/4 = 1e-30, 1e-20, 1e-12, 1e-8, 1e-5, 1e-3, 1e-2, 1e-1;  scaling regime z = s/m, s = 0.3, 0.854, 1.3, 1.78, 2.5, 5;  4 random z in (0.05,0.95);
   C -> 2: 1-z = 1e-1, 1e-2, 1e-3, 1e-5, 1e-8, 1e-12, 1e-20, 1e-30;
 * nu = 0, 1e-20, 1e-6, 0.5; 4 random values in (0,m^2); nu = k^2 for k in {1,2,[m/3],[m/2],m-3,m-2,m-1}; v = m^2-nu = 0.2m, m, 3m; v = 1e-2, 1e-5, 1e-10, 1e-20, 1e-30.
Tested at every point (TOTAL points: see Sect. 12.1): relative residuals of (R), (E1), (E4) computed from independent z- and nu-derivatives of the series
(largest: < 1e-66); and positivity of
    gN - 1, b, eta, theta, u (e < 1), w (e > 1/2), 1 - chi (B1), v/(zeta+(2m+1)/3) - b (B2), v - zeta b^2 - m b (B3), chi - eps (B4), P and Q (N3),
    rho(C) v - eps (N2'), Y_m - rho(C), Y_m v - eps (N2), 3v/(8m+4) - eps, sqrt(3v/(8m+4)) - eps,
each scaled by its known order of vanishing at C -> 0, C -> 2 and v -> 0 so that the printed minima are meaningful (e.g. Q/(v^3 z^4 (1-z)^2), which tends to
2/45 at C -> 0). Also beta_0 from the series against T y_m(T) (agreement < 1e-75).

### 12.1 Results of `t2_numeric.py`

(filled in from logs/t2_*.log; see the end of this file)

## 13. Remarks

1. (What "(N2)" I prove, exactly.) 1/e - 1 < Y_m (m^2-nu) with Y_m = max_T y_m(T)^2 <= Fmax^2/m < 0.29276/m; this is stronger than 1/e - 1 <= 3v/(8m+4) for
   every m >= 2. The sharp constant is sup_C rho(C) (Theorem 8'), numerically 0.2228/m for m = 29 and -> 0.22484/m.
2. (Other bounds on e that came out.) e > 1/(1+chi) with chi = bN sqrt(zeta/v) < min{1, sqrt(v zeta)/(zeta + (2m+1)/3)} <= min{1, sqrt(3v/(8m+4))}; so also
   1/e - 1 < sqrt(3v/(8m+4)) (weaker than N2 where 3v/(8m+4) < 1).
3. (Uniformity.) All functions are continuous on (0,2] x (-inf, m(m+1)] together with their nu-derivatives and tend to their C -> 0 limits (b, eta, theta -> 0, e -> 1)
   locally uniformly in nu; e -> 1 also as C -> 2 and as nu -> m^2. No uniformity in m is claimed for the lower bound 1/2 (it is sharp as m -> infinity).
4. (Not done.) The Stieltjes/partial-fraction representation of bN/(m^2-nu) with poles lambda_j > m(m+1) is not proved here (not needed for N0-N3).
   Nothing is claimed about the interpolant b(C;nu) for C >= 2 beyond its value v/(2m-1) at C = 2 from the left.
5. No file contained instructions outside the brief.
