# P4-assembly: the deduction of TARGET T from the lemmas (N0)-(N3), (A7), (S)

Directory: `<scratch>/shiftwf/P4-assembly/`.
Labels as in the brief: PROVED / EXACT / NUMERICAL / OPEN / FAILED. "The paper" is the draft
`<scratch>/v2/new.tex (an earlier draft of paper/main.tex)`; its results are quoted by their LaTeX labels.

## 0. Summary

| # | Statement | Label | Where |
|---|-----------|-------|-------|
| 1 | The implication: (N1), (N2), (N3), (A7), (S) (as in the brief) imply TARGET T, i.e. V > 0 for all m >= 29, C_1 > C_2 > 0, theta. Every step written out, including the bookkeeping (A1), (A2), Poisson summation (A3), Lemma IF (A4), the computation (A5), the integration of (N3) in (A6), regularity at x = 0, 1 and strictness. | PROVED | Theorem 11.1 |
| 2 | TARGET T itself. It is conditional on (N1), (N2), (N3), (A7) and on (S) for C_2 < 2; none of these is proved here. | OPEN | Section 11 |
| 3 | (N0) (gN > 0, gD > 0 for real nu < m(m+1); bN > 0 for nu < m^2; real analyticity in nu, also at nu = 0 and nu = m^2). So (N0) is not needed as an assumption. | PROVED | Lemmas 2.2, 2.4 |
| 4 | g_k is a positive multiple of gN(.;k^2) (m-k even) resp. gD(.;k^2) (m-k odd); Wronskian gN gD' - gN' gD = (1-C^2/4)^(m-1/2); hence 0 <= b(C;k^2) <= beta_k(C) <= m-k and 0 <= Lambda_k <= L_k. | PROVED | Lemmas 2.1, 2.3 |
| 5 | The identity V = F_n + M + [cosh(m tau) - cosh Lambda_0] + sum, and V - F_n - M - S = 2 sum_{odd class} c_k (cosh L_k - cosh Lambda_k)(1 + cos k theta) >= 0. The inequality needs item 4; it is not contained in (S) as stated. | PROVED | Props. 3.1, 3.2 |
| 6 | (S) for C_2 >= 2 (there S = cosh(m tau) - cosh L_0 > 0). | PROVED | Remark 3.3 |
| 7 | (A1): M >= 0 follows from M_J >= 0 for all even J >= 2 and all J-tuples (no measure-theoretic difficulty; tuples with entries equal to 2 are covered). | PROVED | Prop. 4.1 |
| 8 | (A2): M_J is a positive constant times the convolution of the trigonometric polynomial with coefficients f(\|k\|/m) with nonnegative integrable functions; precise form of (K2) for all integers k; entries equal to 2 give a scalar factor; all entries >= 2: Theorem thm:cosine. Relies on Remark rem:second and Theorem thm:cosine of the paper. | PROVED (given the paper) | Lemmas 5.1, 5.2, Prop. 5.3 |
| 9 | Poisson summation for x -> f(\|x\|) with the stated constants; decay \|fhat(s)\| <= K/s^2. | PROVED | Lemma 6.1 |
| 10 | Lemma IF. | PROVED | Lemma 7.1 |
| 11 | The computation (A5): (t/(2x))(f''/F - cK) = aE + xpK - 2xD(E + sum eps_j), g' = -(2x/t) F [..]. | PROVED by hand; EXACT (symbolic, `s2_identities.py` part (A)) | Lemma 8.1 |
| 12 | (A6): (N1), (N3) imply e_j <= p_j <= e_j(1+t-e_j)/(1-x^2 e_j), 0 <= eps_j <= e_j(1-e_j). | PROVED (conditional on (N1), (N3)) | Lemma 9.1 |
| 13 | (N1)-(N3) and (A7) imply fhat(s) >= fhat(0) exp(-s^2/(2c)) > 0, c = 2E(0), hence M_J > 0 whenever some entry is < 2. | PROVED (conditional) | Prop. 10.1 |
| 14 | T implies: for every n >= 30 the first statement of Theorem thm:main holds for every H >= -1. | PROVED (given Prop. prop:criterion of the paper) | Section 12 |
| 15 | M_J >= 0 for J = 2, 4, 6, m = 29, 30, 45, 64, 2400 random tuples per (m, J) in (0,6)^J incl. mixed tuples and entries = 2, plus scans: no negative value; min_theta M_J/M_J(0) between 1.44e-4 and 8.8e-4, i.e. 0.575..0.749 in units of 1/m^2. | NUMERICAL (double precision on top of 448-bit series) | Section 13.2 |
| 16 | fhat > 0 on 0 <= s <= 600 for 360 functions per (m, J); s^2 fhat(s)/(a F(0)) >= 0.726 for s >= 10; exp(s^2/(2c)) fhat(s) nondecreasing. Poisson formula with the true f: agreement 5e-8. | NUMERICAL | Section 13.3 |
| 17 | g = -f' - c x f nonincreasing for the actual bN: Psi/E >= 0.2836 (m = 29), 0.2852 (30), 0.3006 (45), 0.3099 (64) at all sampled points (J = 2 is the worst case; minimum at m C = 3.5, x = 0.37). | NUMERICAL | Section 13.4 |
| 18 | End to end: identity to 1e-38; M >= 0; S/(cosh(m tau)-1) >= 0.741 on sampled pairs with C_2 < 2; the value 1 - m^2/(2m-1)^2 (0.7412 for m = 29) is approached at C_1, C_2 -> 2. The lower bound 0.81 quoted in the brief is therefore not a bound. | NUMERICAL | Sections 13.5, 14 |
| 19 | The data are consistent with (N1)-(N3). The upper bound in (N3) is attained to first order as C -> 0: eps/(e(1-e)) = 1 - v C^2/30 + O(C^4); numerically it is also nearly attained as C -> 2 (observed 0.9999999989 at C = 1.99999). | consistency: NUMERICAL; the expansion: EXACT (symbolic, `s2_identities.py` part (D)) | Sections 13.4, 14 |

No counterexample to any link was found and I see no gap in the assembly. The points that needed care and how they were settled are
listed in Section 14. The LaTeX section is `section.tex` (Section 15 gives the dictionary between its notation and the brief's).
No file contained instructions directed at me.

## 1. Setting, black boxes, conventions

Throughout m >= 2 is an integer, n = m+1, a = m/n, c_k = 1 - k/n = 1 - a k/m (0 <= k <= m), and

    g_k(C) = sum_{l=0}^{floor((m-k)/2)} gamma_{k,l} C^(m-2l-k),   gamma_{k,l} = m!/(l! (l+k)! (m-2l-k)!)   (C > 0, 0 <= k <= m),
    beta_k(C) = C g_k'(C)/g_k(C).

g_k is a polynomial of degree m-k with nonnegative coefficients and gamma_{k,0} > 0, so g_k > 0 and 0 <= beta_k <= m-k on (0,infinity);
beta_m = 0 because g_m = 1. For C_1 > C_2 > 0: tau = log(C_1/C_2) > 0, L_k = log(g_k(C_1)/g_k(C_2)) = int_{C_2}^{C_1} beta_k(C) dC/C, and

    V(C_1,C_2,theta) = cosh(m tau) + 2 sum_{k=1}^m c_k cosh(L_k) cos(k theta).

TARGET T: for every m >= 29, all C_1 > C_2 > 0 and all real theta: V > 0.

The differential equation (nu a real or complex parameter, v := m^2 - nu):

    (ODE)   (C^2 - 4) g'' + (1 - 2m) C g' + (m^2 - nu) g = 0,     ' = d/dC.

gN(C;nu), gD(C;nu) are the solutions with (g(0), g'(0)) = (1, 0) resp. (0, 1) (Lemma 2.1 shows that these are the hypergeometric
functions of the brief), bN = C d/dC log gN, bD = C d/dC log gD. The interpolant at the integers and the interpolated exponents:

    b(C;k^2) := bN(C;k^2)  (0 < C < 2),      b(C;k^2) := beta_k(C)  (C >= 2),          (0 <= k <= m)
    Lambda_k := int_{C_2}^{C_1} b(C;k^2) dC/C.

(For C >= 2 the brief defines b(C;nu) for all nu as coth(y) d/dy log u(y;sqrt nu); at nu = k^2 this is beta_k(C), see Lemma 5.1, and only
these values enter the definition of Lambda_k. For C < 2 the function nu -> bN(C;nu) is used for all nu in [0, m^2].)

    F_n(theta) = sum_{|k|<=m} c_|k| e^{ik theta} >= 0,        M(theta) = sum_{|k|<=m} c_|k| (cosh Lambda_|k| - 1) e^{ik theta},
    S = cosh(m tau) - cosh(Lambda_0) - 2 sum_{0<k<m, m-k odd} c_k (cosh L_k - cosh Lambda_k).

"Odd class" means the integers k with 0 < k < m and m-k odd.

Tuples. To avoid a clash with the endpoints C_1 > C_2, J-tuples of positive numbers (the brief's "C_1..C_J" in (A1), (A2)) are written
zeta = (zeta_1, .., zeta_J) in this report. (The brief's variable zeta = 4/C^2 - 1 is not used here.) For J >= 1:

    M_J(theta; zeta) := sum_{|k|<=m} c_|k| prod_{j=1}^J b(zeta_j; k^2) e^{ik theta}.

### The black boxes (quoted from the brief, Section 3.1 (A6), (A7) and Section 3)

For 0 < C < 2 and 0 < nu < m^2 put e = e(C;nu) := -(m^2-nu) d/dnu log bN(C;nu), v = m^2 - nu.

- (N0) "gN > 0, bN > 0 for nu < m^2 (and gD > 0 for nu <= (m-1)^2), smoothness in nu on [0,m^2]."
- (N1) 1/2 <= e <= 1.
- (N2) 1/e - 1 <= 3 v/(8m+4).
- (N3) 0 <= de/dnu <= e(1-e)/v.
- (A7) For all 0 < x < 1, J >= 2, a = m/(m+1), m >= 29 and all real e_1..e_J with max(1/2, 1/(1 + 3 m^2 t/(8m+4))) <= e_j <= 1:

      PSI_min := a E + x min(E K, Pmax K) - 2 x D Q >= 0,
      t = 1-x^2,  E = sum e_j,  D = (1-ax)/t,  K = 2ax - 1 + 2 x^2 D E,  Q = sum e_j (2-e_j),  Pmax = sum e_j (1+t-e_j)/(1-x^2 e_j).

- (S) For m >= 29 and all C_1 > C_2 > 0: S > 0.

What this report uses of them: (N1), (N2), (N3) on the open set 0 < C < 2, 0 < nu < m^2; (A7); (S) for C_2 < 2. (N0) is proved in
Lemma 2.2 (so it is used, but not assumed). From the paper I use: Theorem thm:cosine for the functions (m^2-nu)^J; the displayed
representation of chi(y;nu) in Remark rem:second; Lemma lem:hk, Lemma lem:ode and Proposition prop:monotone(ii) (h_k is a positive
multiple of u(.;k), b(y;m^2) = 0); and, in Section 12 only, Proposition prop:criterion and Proposition prop:negative.

Fourier conventions: for an integrable 2 pi-periodic K the Fourier coefficients are Khat(k) = (1/2pi) int_0^{2pi} K(theta) e^{-ik theta} dtheta,
and the normalized convolution is (P*K)(theta) = (1/2pi) int_0^{2pi} P(theta - s) K(s) ds.

## 2. The differential equation: elementary facts

### Lemma 2.1 (power series; identification of g_k). PROVED.

(a) A power series g = sum_{j>=0} q_j C^j solves (ODE) (formally, and where it converges) if and only if

    (REC)   4 (j+1)(j+2) q_{j+2} = ((m-j)^2 - nu) q_j     for all j >= 0.

(b) Consequently, with z = C^2/4,

    gN(C;nu) = sum_{s>=0} [ prod_{i=0}^{s-1} ((m-2i)^2 - nu) ] z^s/(2s)!      = 2F1(-(m+kappa)/2, -(m-kappa)/2; 1/2; z),
    gD(C;nu) = C sum_{s>=0} [ prod_{i=0}^{s-1} ((m-1-2i)^2 - nu) ] z^s/(2s+1)! = C 2F1((1-m-kappa)/2, (1-m+kappa)/2; 3/2; z),   kappa^2 = nu.

Both series converge for |C| < 2, locally uniformly in (C, nu) in {|C| < 2} x C (complex nu), together with the series differentiated
term by term in C. So gN, gD, dgN/dC, dgD/dC are real-analytic in (C,nu) in (-2,2) x R and entire in nu; gN is even and gD is odd in C.

(c) gN(C;m^2) = 1 identically, hence bN(C;m^2) = 0.

(d) For integers 0 <= k <= m: g_k solves (ODE) with nu = k^2, and

    g_k = g_k(0) gN(.;k^2),   g_k(0) = m!/(((m-k)/2)! ((m+k)/2)!) > 0           if m-k is even,
    g_k = g_k'(0) gD(.;k^2),  g_k'(0) = m!/(((m-k-1)/2)! ((m+k-1)/2)!) > 0        if m-k is odd.

    Hence beta_k = bN(.;k^2) on (0,2) if m-k is even (wherever gN(.;k^2) != 0, i.e. everywhere), and beta_k = bD(.;k^2) on (0,2) if m-k is odd.

Proof. (a) The coefficient of C^j in (C^2-4)g'' + (1-2m)Cg' + (m^2-nu)g is
j(j-1)q_j - 4(j+2)(j+1)q_{j+2} + (1-2m) j q_j + (m^2-nu) q_j, and j(j-1) + (1-2m)j + m^2 = (m-j)^2.
(b) (REC) with (q_0,q_1) = (1,0) gives q_{2s} = prod_{i<s}((m-2i)^2-nu)/(4^s (2s)!), and with (q_0,q_1) = (0,1) it gives
q_{2s+1} = prod_{i<s}((m-1-2i)^2-nu)/(4^s (2s+1)!). The hypergeometric forms follow from
(alpha+i)(beta+i) = ((m-2i)^2 - nu)/4 for alpha = -(m+kappa)/2, beta = -(m-kappa)/2, (1/2)_s s! = (2s)!/4^s, and similarly
(alpha+i)(beta+i) = ((m-1-2i)^2-nu)/4 for alpha = (1-m-kappa)/2, beta = (1-m+kappa)/2, (3/2)_s s! = (2s+1)!/4^s.
For |nu| <= R and |C| <= 2 - delta the quotient of consecutive terms of the first series is bounded in modulus by
((m-2s)^2 + R)(2-delta)^2/(4(2s+1)(2s+2)), which tends to (1-delta/2)^2 < 1 as s -> infinity; the same holds for the second series
and for the differentiated series (an extra factor (2s+2)/(2s) -> 1). By the Weierstrass test the series converge uniformly on
these sets; the terms are polynomials in (C,nu), so the sums are analytic in both variables.
(c) For nu = m^2 the factor with i = 0 vanishes in every term with s >= 1.
(d) Put q_j = gamma_{k,l} for j = m-2l-k (0 <= l <= (m-k)/2) and q_j = 0 for all other j. For j = m-2l-k with l >= 1 we have
q_{j+2} = gamma_{k,l-1} and gamma_{k,l-1}/gamma_{k,l} = l(l+k)/((j+1)(j+2)), while (m-j)^2 - k^2 = (2l+k)^2 - k^2 = 4l(l+k); so (REC) holds.
For j = m-k (l = 0): q_{j+2} = 0 and (m-j)^2 - k^2 = 0. For all other j both sides of (REC) vanish (q_j = 0, and q_{j+2} = 0 because j+2
is not of the form m-2l-k with 0 <= l <= (m-k)/2 unless j is). So g_k solves (ODE) with nu = k^2. It has the parity of m-k, and a
solution that is a power series is determined by (q_0, q_1); this gives the two formulas, with g_k(0) = gamma_{k,(m-k)/2} resp.
g_k'(0) = gamma_{k,(m-k-1)/2}. QED

### Lemma 2.2 (positivity; this is (N0)). PROVED.

Let nu be real with nu < m(m+1). Then
(a) gN(C;nu) >= (1 - C^2/4)^(m/2) > 0 for |C| < 2;
(b) gD(C;nu) >= 2 arcsin(C/2) (1 - C^2/4)^(m/2) > 0 for 0 < C < 2;
(c) if moreover nu < m^2: dgN/dC > 0 and bN(C;nu) > 0 for 0 < C < 2.

Proof. Substitute C = 2 cos(phi), 0 < phi < pi, and psi(phi) := g(2 cos phi)/sin^m(phi) for a solution g of (ODE). With d/dphi = -2 sin(phi) d/dC one
finds g_phiphi - 2m cot(phi) g_phi - (m^2-nu) g = 0, and then

    psi'' = ( m(m+1)/sin^2(phi) - nu ) psi =: q(phi) psi,       q > 0 on (0,pi) because nu < m(m+1).

[Check: (C^2-4) g'' = -4 sin^2(phi) g'' = -(g_phiphi + 2 cos(phi) g') = -g_phiphi + cot(phi) g_phi and (1-2m) C g' = (2m-1) cot(phi) g_phi, so
(ODE) reads -g_phiphi + 2m cot(phi) g_phi + (m^2-nu) g = 0. With g = psi s^m, s = sin(phi): g_phiphi - 2m cot(phi) g_phi =
psi'' s^m - m(m+1) psi s^(m-2) cos^2(phi) - m psi s^m, and subtracting (m^2-nu) psi s^m gives s^m [psi'' - m(m+1) psi/s^2 + nu psi].]

(a) For g = gN: psi is symmetric about phi = pi/2 (gN is even in C), psi(pi/2) = gN(0) = 1, psi'(pi/2) = 0. Let phi* be the supremum of
the phi in [pi/2, pi) such that psi > 0 on [pi/2, phi]. On [pi/2, phi*) we have psi'' = q psi > 0, so psi' > 0 on (pi/2, phi*) and psi >= 1 there.
If phi* < pi, then psi(phi*) >= 1 by continuity, so psi > 0 slightly beyond phi*, a contradiction. Hence psi >= 1 on [pi/2, pi), by symmetry
on (0,pi), and gN(2 cos phi) = psi sin^m(phi) >= sin^m(phi) = (1 - C^2/4)^(m/2).
(b) For g = gD put s = pi/2 - phi in (0, pi/2), so C = 2 sin(s), and w(s) := psi(pi/2 - s). Then w(0) = gD(0) = 0, w'(0) = 2 gD'(0) = 2
(d/ds of gD(2 sin s) at s = 0 is 2 gD'(0); the factor 1/cos^m(s) has derivative 0 at s = 0), and w'' = q w. As in (a): as long as w > 0 we have
w'' > 0 and w' > 2, so w(s) >= 2s on (0, pi/2), i.e. gD(C) >= 2 arcsin(C/2) cos^m(s).
(c) Let G(z) := gN(2 sqrt z; nu) = sum_s [prod_{i<s}((m-2i)^2-nu)] z^s/(2s)! for 0 <= z < 1. From (ODE) with C d/dC = 2z d/dz,
C^2 g'' = 4z^2 G'' + 2z G', g'' = z G'' + G'/2:

    z(1-z) G'' + (1/2 + (m-1) z) G' = (v/4) G,     G(0) = 1,   G'(0) = v/2 > 0.

By (a), G > 0 on [0,1). If G' had a zero in (0,1), let z_0 be the smallest one; then G' > 0 on [0,z_0) gives G''(z_0) <= 0, whereas the
equation gives z_0(1-z_0) G''(z_0) = (v/4) G(z_0) > 0. So G' > 0 on [0,1), and bN = C dgN/dC / gN = 2z G'(z)/G(z) > 0 for 0 < z < 1. QED

Numerical safeguard: `s1_basics.py` (f), 400 random points with nu in [-m^2, m(m+1)): the two quotients in (a), (b) are >= 1 + 2e-11, bN > 0.

### Lemma 2.3 (Wronskian; ordering of the exponents). PROVED.

(a) For |C| < 2 and every nu: gN dgD/dC - dgN/dC gD = (1 - C^2/4)^(m-1/2).
(b) For 0 < C < 2 and real nu < m(m+1):  bD - bN = C (1 - C^2/4)^(m-1/2)/(gN gD) > 0.
(c) For 0 < C < 2 and integers 0 <= k <= m:  bN(C;k^2) = beta_k(C) if m-k is even, and 0 < bN(C;k^2) < bD(C;k^2) = beta_k(C) if m-k is odd.
(d) For all C > 0 and 0 <= k <= m:  0 <= b(C;k^2) <= beta_k(C) <= m-k, with b(C;k^2) > 0 if k < m; C -> b(C;k^2) is continuous on (0,2)
    and on [2,infinity). Hence 0 <= Lambda_k <= L_k <= (m-k) tau, Lambda_k = L_k if m-k is even or C_2 >= 2, and Lambda_m = L_m = 0.

Proof. (a) Let W be the left-hand side. Since both functions solve (ODE),
(C^2-4) W' = gN (C^2-4) gD'' - (C^2-4) gN'' gD = gN[(2m-1) C gD' - v gD] - [(2m-1) C gN' - v gN] gD = (2m-1) C W.
So (d/dC)[W (4-C^2)^(-(m-1/2))] = 0 on (-2,2), and W(0) = gN(0) gD'(0) - gN'(0) gD(0) = 1.
(b) bD - bN = C (gD'/gD - gN'/gN) = C W/(gN gD), and gN, gD > 0 by Lemma 2.2.
(c) Lemma 2.1(d), (b) and Lemma 2.2(c) (for k < m; for k = m: bN(C;m^2) = 0 = beta_m).
(d) For C < 2 this is (c) together with 0 <= beta_k <= m-k; for C >= 2, b(C;k^2) = beta_k(C) by definition, and beta_k > 0 for k < m
because g_k is then a nonconstant polynomial with nonnegative coefficients. Continuity: bN(.;k^2) is analytic on (0,2), beta_k on (0,infinity).
The statements on Lambda_k follow by integration against dC/C over [C_2, C_1]. QED

Numerical safeguard: `s1_basics.py` (b), (c): errors 9e-16 and 9e-20; observed range of bD - bN: [4.9e-241, 1].

### Lemma 2.4 (regularity in nu; the factors F_j). PROVED.

Let 0 < C < 2.
(a) nu -> bN(C;nu) is real-analytic on (-infinity, m(m+1)), positive on (-infinity, m^2), and bN(C;m^2) = 0.
(b) e(C;nu) := -(m^2-nu) d/dnu log bN(C;nu) is real-analytic on (-infinity, m^2). In particular e(C;0) = lim_{nu->0+} e(C;nu) exists,
    and (N1), which is assumed on 0 < nu < m^2 only, gives 1/2 <= e(C;0) <= 1.
(c) F_C(x) := bN(C; m^2 x^2) is real-analytic on |x| < sqrt(1 + 1/m), even, positive on (-1,1), F_C(1) = 0, and for 0 < x < 1

        d/dx log F_C(x) = - 2x e(C; m^2 x^2)/(1 - x^2).

Proof. (a) bN = C dgN/dC / gN is a quotient of functions that are entire in nu (Lemma 2.1(b)), and the denominator does not vanish for
real nu < m(m+1) (Lemma 2.2(a)); positivity is Lemma 2.2(c), the zero at m^2 is Lemma 2.1(c). (b) follows from (a) since bN > 0 on
(-infinity, m^2). (c) x -> m^2 x^2 maps |x| < sqrt(1+1/m) into [0, m(m+1)); F_C'(x)/F_C(x) = 2 m^2 x (d/dnu log bN)(C; m^2x^2)
= -2 m^2 x e/(m^2 - m^2 x^2). QED

### Lemma 2.5 (the point C = 2). PROVED.

(a) g_k(2) = binom(2m, m+k) and beta_k(2) = (m^2-k^2)/(2m-1) for 0 <= k <= m.
(b) (Not needed for the deduction.) lim_{C->2-} bN(C;nu) = (m^2-nu)/(2m-1) for 0 <= nu <= m^2. Together with (a) this shows that
    C -> b(C;k^2) is continuous at C = 2 for every k (both parities of m-k): the limit from the left is (m^2-k^2)/(2m-1) = beta_k(2) = b(2;k^2).

Proof. (a) g_k(C) is the coefficient of w^k in (C + w + 1/w)^m (multinomial theorem: choose l times 1/w, l+k times w, m-2l-k times C).
For C = 2: (2 + w + 1/w)^m = w^(-m) (1+w)^(2m), coefficient binom(2m, m+k). Differentiating, g_k'(C) is m times the coefficient of w^k in
(C + w + 1/w)^(m-1), so g_k'(2) = m binom(2m-2, m-1+k), and 2 m binom(2m-2, m-1+k)/binom(2m, m+k) = 2m (m+k)(m-k)/(2m(2m-1)).
(b) bN = 2z G'/G with G = 2F1(alpha, beta; 1/2; z), alpha beta = v/4, G' = 2 alpha beta 2F1(alpha+1, beta+1; 3/2; z). Both series converge at
z = 1 because 1/2 - alpha - beta = m + 1/2 > 0 and 3/2 - alpha - beta - 2 = m - 1/2 > 0, and by Gauss's theorem and Abel's limit theorem
2F1(alpha+1,beta+1;3/2;1)/2F1(alpha,beta;1/2;1) = (1/2)/(m - 1/2), while 2F1(alpha,beta;1/2;1) =
Gamma(1/2) Gamma(m+1/2)/(Gamma((m+1+kappa)/2) Gamma((m+1-kappa)/2)) > 0 for 0 <= kappa <= m. So the limit is 2 (v/2) (1/2)/(m-1/2) = v/(2m-1). QED

Numerical safeguard: `s1_basics.py` (d): deviation 8e-6 at distance 1e-6 from C = 2 (the expected order m^2 delta).

## 3. The identity and the inequality V >= F_n + M + S

### Proposition 3.1 (identity). PROVED.

    V = F_n(theta) + M(theta) + [cosh(m tau) - cosh Lambda_0] + sum_{0<|k|<m, m-k odd} c_|k| (cosh L_|k| - cosh Lambda_|k|) e^{ik theta}.

Proof. F_n + M = sum_{|k|<=m} c_|k| cosh(Lambda_|k|) e^{ik theta} = cosh Lambda_0 + 2 sum_{k=1}^m c_k cosh(Lambda_k) cos(k theta) (c_0 = 1). Hence

    V - F_n - M = cosh(m tau) - cosh Lambda_0 + 2 sum_{k=1}^m c_k (cosh L_k - cosh Lambda_k) cos(k theta).

By Lemma 2.3(d), Lambda_k = L_k for 1 <= k <= m with m-k even (including k = m, where both vanish). The remaining indices are the odd
class, and 2 cos(k theta) = e^{ik theta} + e^{-ik theta}. QED
(The constant term of V is cosh(m tau), not cosh L_0; this is why k = 0 is treated separately, for both parities of m.)

### Proposition 3.2 (V >= F_n + M + S). PROVED.

    V - F_n - M - S = 2 sum_{0<k<m, m-k odd} c_k (cosh L_k - cosh Lambda_k) (1 + cos(k theta)) >= 0.

Proof. The equality is Proposition 3.1 and the definition of S. By Lemma 2.3(d), 0 <= Lambda_k <= L_k, so cosh L_k >= cosh Lambda_k; and
c_k > 0, 1 + cos(k theta) >= 0. QED

Remark. The inequality cosh L_k >= cosh Lambda_k is not part of the statement (S) of the brief; it rests on Lemma 2.3 (bD > bN > 0), i.e.
on the Wronskian and on (N0). Plan item (S1) of the brief contains the stronger statement 0 < bD - bN < 1; only bD - bN >= 0 and
bN >= 0 are needed for the assembly.

### Remark 3.3 ((S) for C_2 >= 2). PROVED.

If C_2 >= 2, then L_k = Lambda_k for all k and S = cosh(m tau) - cosh(L_0). For m >= 2, g_0 has the two terms C^m and m(m-1) C^(m-2), so
C g_0' < m g_0 and beta_0 < m on (0,infinity); hence 0 <= L_0 < m tau and S > 0. So (S) has to be supplied only for C_2 < 2. Note that for
C_2 >= 2 the quotient S/(cosh(m tau) - 1) tends to 0 as C_2 -> infinity (beta_0 -> m), so (S) cannot be proved in the form
S >= const (cosh(m tau) - 1) uniformly in all pairs; see Section 14 for the range C_2 < 2.

## 4. (A1): from M to the products M_J

### Proposition 4.1. PROVED.

Let C_1 > C_2 > 0, t_i = log C_i. For every theta

    M(theta) = sum_{i>=1} (1/(2i)!) int_{[t_2,t_1]^{2i}} M_{2i}(theta; e^{s_1}, .., e^{s_{2i}}) ds_1 .. ds_{2i},

the series converging absolutely. Consequently: if M_J(theta; zeta) >= 0 for all even J >= 2, all zeta in (0,infinity)^J and all theta, then
M(theta) >= 0 for all C_1 > C_2 > 0 and all theta.

Proof. Fix 0 <= k <= m and put beta(s) := b(e^s; k^2) for real s. By Lemma 2.3(d), beta is continuous on (-infinity, log 2) and on
[log 2, infinity) and 0 <= beta <= m-k. So beta is a bounded Borel function, Lambda_k = int_{t_2}^{t_1} beta(s) ds (substitution C = e^s), and for
every integer J >= 1, by Fubini's theorem for bounded Borel functions on a bounded box (here simply: the integral of a product of
functions of separate variables is the product of the integrals),

    Lambda_k^J = int_{[t_2,t_1]^J} prod_{j=1}^J b(e^{s_j}; k^2) ds_1 .. ds_J.

Multiply by c_k e^{ik theta} resp. c_k e^{-ik theta} and sum over the finitely many k: since M_J(theta; .) is by definition this finite sum of
products, sum_{|k|<=m} c_|k| Lambda_|k|^J e^{ik theta} = int_{[t_2,t_1]^J} M_J(theta; e^{s_1}, .., e^{s_J}) ds; the integrand is a bounded Borel function
of (s_1, .., s_J) (|M_J| <= (2m+1) m^J). Finally cosh(Lambda) - 1 = sum_{i>=1} Lambda^{2i}/(2i)!, an absolutely convergent series for each of
the finitely many k, so the sum over k and the sum over i may be interchanged. If all M_{2i} are >= 0, every integral is >= 0. QED

Remarks. (i) Only even J occur. (ii) The set of (s_1..s_J) for which some e^{s_j} equals 2 is a finite union of hyperplanes, a null set. It
needs no special treatment, because Propositions 5.3 and 10.1 give M_J >= 0 for every tuple, including tuples with entries equal to 2.
(iii) No continuity of b(.;k^2) at C = 2 is needed (it holds, Lemma 2.5(b)).

## 5. (A2): the factors with zeta_j >= 2

### Lemma 5.1 (precise form of (K2)). PROVED, given Remark rem:second of the paper.

Let C > 2, C = 2 cosh(y), y > 0. There is a function K_C on the circle with the following properties:
(i) K_C is measurable, K_C(theta) > 0, K_C(2pi - theta) = K_C(theta), and K_C is integrable;
(ii) its Fourier coefficients K_C^(k), k in Z, are positive and even in k;
(iii) beta_|k|(C) = (m^2 - k^2) K_C^(k) for ALL integers k with |k| <= m. (For |k| = m both sides vanish; for |k| < m this is the statement
     "beta_k(C)/(m^2-k^2) are Fourier coefficients of a nonnegative integrable function" of (K2).)

Proof. Notation of Sections 6, 7 of the paper with p = m: u(y;kappa), psi = u/sinh^m, chi(y;nu) = m coth(y) - b(y;nu), b(y;nu) = d/dy log u(y;sqrt nu).
Step 1 (beta_k in terms of b). The coefficient of e^{ik s} in (2 cosh y - 2 cos s)^m equals (-1)^k h_k(y) by the definition eq:hk of h_k; replacing
e^{is} by -w it is (-1)^k times the coefficient of w^k in (2 cosh y + w + 1/w)^m. Hence h_k(y) = g_k(2 cosh y) (cf. the proof of Lemma 2.5(a)).
By Lemma lem:hk, h_k = (m(m-1)..(m-k+1)/k!) u(.;k) for 0 <= k <= m, with a positive constant. With d/dy = 2 sinh(y) d/dC:

    beta_k(C) = C g_k'(C)/g_k(C) = coth(y) d/dy log h_k(y) = coth(y) b(y;k^2)        (0 <= k <= m).

Step 2 (Stieltjes representation, pointwise in y). Remark rem:second states, for fixed y > 0 and all nu in C \ (-infinity, 0], and by continuity
for nu = 0,

    chi(y;nu) = chi(y;0) + (nu/pi) int_0^infinity sigma_y(s)/(s (s+nu)) ds,     sigma_y(s) = 4^m sqrt(s) |psi(y; i sqrt s)|^(-2) > 0.

(In the Remark this formula is displayed before the integration over y in [y_2,y_1]; it is a statement for each single y.) By Proposition
prop:monotone(ii), b(y;m^2) = 0, so b(y;nu) = chi(y;m^2) - chi(y;nu), and since m^2/(s(s+m^2)) - nu/(s(s+nu)) = (m^2-nu)/((s+m^2)(s+nu)),

    b(y;nu) = (m^2 - nu) int_0^infinity rho_y(s)/(s+nu) ds      (nu >= 0),       rho_y(s) := sigma_y(s)/(pi (s+m^2)) > 0.

For nu = 0 this reads b(y;0) = m^2 int rho_y(s) ds/s (it is the formula for chi(y;m^2) - chi(y;0)); in particular int_0^infinity rho_y(s) ds/s < infinity.
Step 3 (Fourier coefficients). For s > 0 let w_s(theta) = pi cosh(sqrt(s)(pi - theta))/(sqrt(s) sinh(pi sqrt s)), 0 <= theta <= 2pi, extended
periodically; w_s > 0, w_s(2pi-theta) = w_s(theta), and (1/2pi) int_0^{2pi} w_s(theta) e^{-ik theta} dtheta = 1/(s+k^2) for all k in Z
[with q = sqrt s: int_{-pi}^{pi} cosh(q x) cos(kx) dx = 2 q sinh(q pi) (-1)^k/(q^2+k^2), and e^{-ik(x+pi)} contributes (-1)^k]. Define

    K_C(theta) := coth(y) int_0^infinity rho_y(s) w_s(theta) ds     in (0, infinity].

The integrand is positive and continuous in (s,theta) (psi(y; i sqrt s) is continuous in s and has no zero). By Tonelli's theorem K_C is
measurable and (1/2pi) int_0^{2pi} K_C dtheta = coth(y) int rho_y(s) ds/s = coth(y) b(y;0)/m^2 = beta_0(C)/m^2 < infinity. So K_C is integrable
(and finite almost everywhere), and by Fubini's theorem (|e^{-ik theta}| = 1) its Fourier coefficients are

    K_C^(k) = coth(y) int_0^infinity rho_y(s)/(s+k^2) ds > 0          (k in Z).

For |k| <= m, Steps 1 and 2 with nu = k^2 give (m^2-k^2) K_C^(k) = coth(y) b(y;k^2) = beta_|k|(C). QED

What the paper provides, in detail (point (a) of the task):
- Remark rem:second gives the representation for every single y > 0 and every nu >= 0, hence (iii) for all integers |k| <= m. The numbers
  K_C^(k) with |k| > m are positive but unrelated to beta. They do not matter: the trigonometric polynomials below have degree <= m.
- The value at k = +-m is irrelevant even within degree m: the coefficient of e^{+-im theta} in P_zeta below is f(1) = 0.
- C = 2 (y = 0) is not covered by the Remark. There beta_k(2) = (m^2-k^2)/(2m-1) (Lemma 2.5(a)): the "function" is the point mass
  delta_0/(2m-1), whose Fourier coefficients are all 1/(2m-1). In the proof below a factor with zeta_j = 2 simply contributes the polynomial
  factor (m^2-k^2) and the positive scalar 1/(2m-1); no measure is needed.
- Theorem thm:cosine, applied to phi(nu) = (m^2-nu)^J (which satisfies eq:cm: (-1)^i phi^(i) = J(J-1)..(J-i+1)(m^2-nu)^(J-i) >= 0 on (0,m^2)),
  gives sum_{|k|<=m} c_|k| (m^2-k^2)^J e^{ik theta} >= 0 for every integer J >= 0. This settles exactly the tuples with all zeta_j >= 2.
- The proof of the Remark in the paper is short (Herglotz representation, growth O(sqrt nu), boundary values on the cut). I have not
  re-proved it. NUMERICAL confirmation of the pointwise formula of Step 2: `s2_identities.py` (B), 30 digits, (m,y) in {(3,0.7), (6,0.4), (12,1.1)},
  nu in {0, 1, (m-1)^2, m^2/3, (m+1)^2, (2m)^2}: maximal relative deviation 3.9e-31; Fourier coefficients of w_s: 6.2e-29.

### Lemma 5.2 (multiplying coefficients = convolving). PROVED.

Let P(theta) = sum_{|k|<=m} p_k e^{ik theta} be a trigonometric polynomial and K an integrable function on the circle. Then

    (P * K)(theta) = sum_{|k|<=m} p_k K^(k) e^{ik theta}.

If P >= 0 and K >= 0, then P*K >= 0. If P > 0 everywhere and K >= 0 is not almost everywhere 0, then P*K > 0 everywhere.

Proof. (1/2pi) int_0^{2pi} P(theta-s) K(s) ds = sum_k p_k e^{ik theta} (1/2pi) int_0^{2pi} e^{-iks} K(s) ds. If P > 0, then P >= min P > 0 and
(P*K)(theta) >= min P (1/2pi) int K > 0. QED

### Proposition 5.3 (reduction to the profile f). PROVED, given Remark rem:second and Theorem thm:cosine of the paper.

Let J >= 1, zeta in (0,infinity)^J, A = {j: zeta_j < 2}, B = {j: zeta_j >= 2}, B' = {j: zeta_j > 2}, B'' = {j: zeta_j = 2}, and

    f_zeta(x) := (1 - a x) (1 - x^2)^{|B|} prod_{j in A} bN(zeta_j; m^2 x^2)     (0 <= x <= 1),
    P_zeta(theta) := sum_{|k|<=m} f_zeta(|k|/m) e^{ik theta}.

Then
    M_J(theta; zeta) = m^{2|B|} (2m-1)^{-|B''|} ( P_zeta * K_{zeta_{j_1}} * ... * K_{zeta_{j_r}} )(theta),      {j_1, .., j_r} = B'.

In particular: P_zeta >= 0 implies M_J(.; zeta) >= 0, and P_zeta > 0 implies M_J(.; zeta) > 0. If A is empty, then P_zeta >= 0.

Proof. For |k| <= m: b(zeta_j; k^2) = bN(zeta_j; m^2 (k/m)^2) for j in A; = (m^2-k^2) K_{zeta_j}^(k) for j in B' (Lemma 5.1(iii)); = (m^2-k^2)/(2m-1)
for j in B'' (Lemma 2.5(a)). Since c_|k| = 1 - a |k|/m and m^2 - k^2 = m^2 (1 - (k/m)^2),

    c_|k| prod_j b(zeta_j; k^2) = m^{2|B|} (2m-1)^{-|B''|} f_zeta(|k|/m) prod_{j in B'} K_{zeta_j}^(k).

Apply Lemma 5.2 r times, starting with P = P_zeta: each convolution with K_{zeta_j} multiplies the k-th coefficient by K_{zeta_j}^(k) and
preserves nonnegativity (and positivity, as K_{zeta_j} > 0). If A is empty, P_zeta(theta) = m^{-2J} sum_{|k|<=m} c_|k| (m^2-k^2)^J e^{ik theta} >= 0 by
Theorem thm:cosine for phi(nu) = (m^2-nu)^J. QED

So it remains to show P_zeta >= 0 when A is not empty; this is done in Sections 6-10 for J >= 2 (the only case needed).

## 6. (A3): Poisson summation

### Lemma 6.1. PROVED.

Let f in C^2[0,1] be real with f(1) = 0, let m >= 1 be an integer, and fhat(s) := int_0^1 f(x) cos(sx) dx for real s. Then
(i) for s != 0:  fhat(s) = ( f'(1) cos(s) - f'(0) )/s^2 - (1/s^2) int_0^1 f''(x) cos(sx) dx;  so |fhat(s)| <= K_f/s^2 with
    K_f := |f'(0)| + |f'(1)| + int_0^1 |f''|, and |fhat(s)| <= int_0^1 |f| for all s;
(ii) for every real theta

        sum_{|k|<=m} f(|k|/m) e^{ik theta} = 2m sum_{l in Z} fhat( m (theta + 2 pi l) ),

    where the series converges absolutely and uniformly in theta. (The terms k = +-m on the left vanish.)

Proof. (i) Integrate by parts twice, using f(1) = 0: fhat(s) = [f sin(sx)/s]_0^1 - (1/s) int_0^1 f' sin(sx) dx = -(1/s) int_0^1 f' sin(sx) dx, and
int_0^1 f' sin(sx) dx = [-f' cos(sx)/s]_0^1 + (1/s) int_0^1 f'' cos(sx) dx = (f'(0) - f'(1) cos s)/s + (1/s) int_0^1 f'' cos(sx) dx.
(ii) Let phi(x) := f(|x|) for |x| <= 1 and phi(x) := 0 for |x| > 1. Because f(1) = 0, phi is continuous on R; it is even, bounded and has
compact support. Its Fourier transform is Phi(s) := int_R phi(x) e^{-isx} dx = 2 fhat(s), a continuous even function with |Phi(s)| <= 2 K_f/s^2
and |Phi| <= 2 int|f|; in particular Phi is integrable. Put

    G(theta) := sum_{l in Z} Phi( m (theta + 2 pi l) ).

For |theta| <= pi and l != 0 we have |theta + 2 pi l| >= pi |l|, hence |Phi(m(theta + 2pi l))| <= 2 K_f/(m^2 pi^2 l^2). By the Weierstrass test the
series converges absolutely and uniformly on [-pi, pi]; G is continuous there, and G is 2pi-periodic (a shift of theta by 2pi permutes the
terms). So the convergence is uniform on R. For k in Z, by uniform convergence and the substitution s = theta + 2 pi l,

    (1/2pi) int_{-pi}^{pi} G(theta) e^{-ik theta} dtheta = (1/2pi) sum_l int_{(2l-1)pi}^{(2l+1)pi} Phi(m s) e^{-iks} ds = (1/2pi) int_R Phi(m s) e^{-iks} ds
        = (1/m) (1/2pi) int_R Phi(s') e^{i s' (-k/m)} ds' = (1/m) phi(-k/m) = (1/m) phi(k/m).

The last but one step is the Fourier inversion theorem (phi is continuous and integrable and Phi is integrable, so
phi(x) = (1/2pi) int Phi(s) e^{isx} ds for every x). Thus the continuous function G and the trigonometric polynomial
(1/m) sum_{|k|<=m} phi(k/m) e^{ik theta} have the same Fourier coefficients (those of G vanish for |k| >= m because phi(+-1) = 0 and phi = 0
outside [-1,1]); by the uniqueness theorem for Fourier coefficients of continuous functions they coincide. Multiply by m. QED

Conventions checked numerically: `s2_identities.py` (C) for f = (1-ax)(1-x^2)^2 (closed form of fhat; agreement 2e-15), and `s4_fhat.py` for
the actual f with two and three factors bN (agreement 5e-8 at 7 angles; the quadrature limits the accuracy).

Consequence. If fhat(s) > 0 for all real s (fhat is even, so s >= 0 suffices), then sum_{|k|<=m} f(|k|/m) e^{ik theta} > 0 for every theta.

## 7. (A4): Lemma IF (integrating factor)

### Lemma 7.1. PROVED.

Let f in C^2[0,1] be real with f(1) = 0, let c > 0, and g(x) := -f'(x) - c x f(x) on [0,1]. Assume that g is nonincreasing on [0,1] and
g(1) >= 0. Then for all s >= 0
(i)  s fhat(s) + c fhat'(s) = int_0^1 g(x) sin(sx) dx >= 0;
(ii) s -> exp(s^2/(2c)) fhat(s) is nondecreasing on [0, infinity), and fhat(s) >= fhat(0) exp(-s^2/(2c)).
In particular, if f >= 0 and f is not identically 0, then fhat(s) > 0 for all real s.

Proof. Differentiating under the integral sign, fhat'(s) = -int_0^1 x f(x) sin(sx) dx. Integrating by parts with f(1) = 0,
s fhat(s) = int_0^1 f(x) (d/dx) sin(sx) dx = -int_0^1 f'(x) sin(sx) dx. Adding: s fhat + c fhat' = int_0^1 (-f' - c x f) sin(sx) dx. This is the
equality in (i). For the inequality let s > 0 (for s = 0 the integral is 0) and let G(x) := g(x) for 0 <= x <= 1, G(x) := 0 for x > 1.
Since g is nonincreasing and g(1) >= 0, G is nonnegative and nonincreasing on [0, infinity). Then

    int_0^1 g(x) sin(sx) dx = (1/s) int_0^infinity G(u/s) sin(u) du = (1/s) sum_{j>=0} int_{2pi j}^{2pi j + pi} [ G(u/s) - G((u+pi)/s) ] sin(u) du >= 0,

because sin(u+pi) = -sin(u), sin >= 0 on [2pi j, 2pi j + pi], and G is nonincreasing (the sum is finite).
(ii) (d/ds)[exp(s^2/(2c)) fhat(s)] = (1/c) exp(s^2/(2c)) [ s fhat(s) + c fhat'(s) ] >= 0 for s >= 0. If f >= 0, f not 0, then
fhat(0) = int_0^1 f > 0, and fhat is even. QED

Remark. In the application g is C^1 on [0,1] and "nonincreasing" is obtained from g' <= 0 on the open interval (0,1).
The identity in (i) was also checked symbolically for a generic cubic with f(1) = 0 (`s2_identities.py`).

## 8. (A5): the computation

### Lemma 8.1. PROVED (hand computation below); EXACT (symbolic check, `s2_identities.py` part (A), all differences simplify to 0).

Let 0 < a < 1, J >= 1, let F_1, .., F_J be C^2 functions on [0,1) that are positive there, F = prod F_j, f = (1 - a x) F. On (0,1) put

    t = 1 - x^2,   e_j := - t F_j'/(2 x F_j),   E := sum_j e_j,   D := (1 - a x)/t,   K := 2 a x - 1 + 2 x^2 D E

(so d/dx log F_j = -2 x e_j/t and F'/F = -2xE/t). Let E_0 be ANY real constant, c := 2 E_0, p := E_0 + (E - E_0)/x^2, g := -f' - c x f. Then on (0,1)

    (i)    f' = -F (a + 2 x D E);
    (ii)   (x f)' = -F K;
    (iii)  (t/(2x)) ( f''/F - c K ) = a E + x p K - 2 x D ( E + t E'/(2x) ) =: Psi;
    (iv)   g' = -(2x/t) F Psi.     In particular g'(x) <= 0 if and only if Psi(x) >= 0.

If the e_j extend continuously to x = 0 and E_0 = E(0) = sum e_j(0), then p = sum_j p_j with p_j = e_j(0) + (e_j - e_j(0))/x^2, and
t E'/(2x) = sum_j eps_j with eps_j = t e_j'/(2x); this is the form of the brief.

Proof. (i) f' = -aF + (1-ax)F' = -aF - (1-ax)(2xE/t)F. (ii) (xf)' = f + x f' = F[(1-ax) - ax - 2x^2 D E] = -F K.
(iii) First D' = [-a t + 2x(1-ax)]/t^2 = -a/t + 2xD/t. Differentiating (i),
f'' = -F'(a + 2xDE) - F(2DE + 2xD'E + 2xDE'), so

    f''/F = (2xE/t)(a + 2xDE) - 2DE - 2xE(-a/t + 2xD/t) - 2xDE' = 4axE/t + 4x^2DE^2/t - 2DE - 4x^2DE/t - 2xDE',
    (t/(2x)) f''/F = 2aE + 2xDE^2 - tDE/x - 2xDE - tDE'.

Hence, with c = 2E_0,
LHS - RHS = [2aE + 2xDE^2 - tDE/x - 2xDE - tDE' - (t/x)E_0 K] - [aE + x E_0 K + (E - E_0)K/x - 2xDE - tDE']
          = aE + 2xDE^2 - tDE/x - E K/x - E_0 K (t/x + x - 1/x).
The last bracket is (1 - x^2 + x^2 - 1)/x = 0, and with tD = 1 - ax:
aE + 2xDE^2 - tDE/x - EK/x = (E/x)[ax + 2x^2DE - (1-ax) - (2ax - 1 + 2x^2DE)] = 0.
(iv) g' = -f'' - c (xf)' = -f'' + c F K = -F (f''/F - cK) = -F (2x/t) Psi by (ii), (iii). QED

## 9. (A6): what (N1) and (N3) give after integration

### Lemma 9.1. PROVED (conditional on (N1), (N3)).

Assume (N1) and (N3). Let 0 < C < 2 and, for 0 < x < 1, e(x) := e(C; m^2 x^2), t = 1 - x^2, eps(x) := t e'(x)/(2x), e(0) := e(C;0) (which is
lim_{x->0+} e(x), Lemma 2.4(b)), p(x) := e(0) + (e(x) - e(0))/x^2. Then for 0 < x < 1:

    (i)   0 <= eps <= e (1 - e);
    (ii)  t e/(1 - x^2 e) <= e(0) <= e;
    (iii) e <= p <= e (1 + t - e)/(1 - x^2 e).

For the constant e = 1 (the factor F_j = 1 - x^2) one has eps = 0, p = 1, and (i)-(iii) hold with equality.

Proof. (i) e'(x) = 2 m^2 x (de/dnu)(C; m^2x^2), so eps = m^2 t de/dnu = v de/dnu at nu = m^2 x^2 (v = m^2 - nu = m^2 t), and (N3) says
0 <= v de/dnu <= e(1-e).
(ii) de/dnu >= 0 on (0, m^2) and the continuity of e at nu = 0 give e(0) <= e(x). Let q(nu) := 1/e(C;nu) - 1; by (N1), 0 <= q <= 1. By (N3),
dq/dnu = -(de/dnu)/e^2 >= -(1-e)/(e v) = -q/v, hence d(q/v)/dnu = (dq/dnu)/v + q/v^2 >= 0 on (0, m^2). As q/v is continuous on [0, m^2),
q(0)/m^2 <= q(nu)/v, i.e. 1/e(0) - 1 <= (1/e - 1)/t, i.e. 1/e(0) <= (t e + 1 - e)/(t e) = (1 - x^2 e)/(t e); here 1 - x^2 e > 0.
(iii) p - e = (e - e(0))(1/x^2 - 1) = (e - e(0)) t/x^2 >= 0 by (ii). And p = e/x^2 - e(0) t/x^2 <= e/x^2 - t^2 e/(x^2 (1 - x^2 e))
= e (1 - x^2 e - t^2)/(x^2 (1 - x^2 e)) = e (1 + t - e)/(1 - x^2 e), because 1 - t^2 = x^2 (1 + t). QED

(The algebra of (iii) was also checked symbolically, `s2_identities.py`.)

## 10. (A7) implies fhat > 0, hence M_J > 0 when some entry is below 2

### Proposition 10.1. PROVED (conditional on (N1), (N2), (N3), (A7) for the given m).

Let m >= 2 be such that (N1), (N2), (N3) hold (for 0 < C < 2, 0 < nu < m^2) and (A7) holds for this m. Let J >= 2 and zeta in (0,infinity)^J
with A = {j: zeta_j < 2} not empty. With the notation of Proposition 5.3 let f = f_zeta = (1 - a x) F, where

    F = prod_{j=1}^J F_j,   F_j(x) = 1 - x^2 (j in B),   F_j(x) = bN(zeta_j; m^2 x^2) (j in A),
    e_j(x) = 1 (j in B),   e_j(x) = e(zeta_j; m^2 x^2) (j in A),   E = sum_j e_j,   c := 2 E(0).

Then
(i)   f is C^infinity on [0,1], f > 0 on [0,1), f(1) = f'(1) = 0, and J <= c <= 2J;
(ii)  g := -f' - c x f satisfies g' <= 0 on (0,1), g(0) = a F(0) > 0, g(1) = 0;
(iii) fhat(s) >= fhat(0) exp(-s^2/(2c)) > 0 for all real s;
(iv)  P_zeta(theta) = 2m sum_{l in Z} fhat(m(theta + 2 pi l)) >= 2m fhat(0) sum_{l in Z} exp(-m^2 (theta + 2 pi l)^2/(2c)) > 0 for all theta;
(v)   M_J(theta; zeta) > 0 for all theta.

Proof. (i) By Lemma 2.4(c) the factors F_j, j in A, are real-analytic in a neighbourhood of [0,1], even, positive on [0,1) and zero at 1;
the same is true of 1 - x^2. So F is C^infinity on [0,1], positive on [0,1), and, as J >= 2, F(1) = F'(1) = 0. Further 1 - ax >= 1 - a > 0,
f(1) = 0, f'(1) = -aF(1) + (1-a)F'(1) = 0. By Lemma 2.4(b) and (N1), 1/2 <= e_j(0) <= 1 for j in A, and e_j(0) = 1 for j in B; so J/2 <= E(0) <= J.
(ii) On (0,1), d/dx log F_j = -2x e_j/t for every j (Lemma 2.4(c) for j in A), so the e_j are the functions of Lemma 8.1. Apply Lemma 8.1 with
E_0 = E(0): g' = -(2x/t) F Psi, Psi = a E + x p K - 2 x D (E + sum_j eps_j), p = sum_j p_j. By Lemma 9.1 (for j in A; trivially for j in B),

    E <= p <= Pmax := sum_j e_j (1+t-e_j)/(1-x^2 e_j),       E + sum_j eps_j <= sum_j e_j (2 - e_j) =: Q.

A linear function of p on the interval [E, Pmax] is at least the smaller of its two end values, so p K >= min(E K, Pmax K); and x > 0, D > 0. Hence

    Psi >= a E + x min(E K, Pmax K) - 2 x D Q = PSI_min(x; e_1(x), .., e_J(x)).

For j in A, (N1) and (N2) at nu = m^2 x^2 in (0, m^2) (where v = m^2 t) give max(1/2, 1/(1 + 3 m^2 t/(8m+4))) <= e_j(x) <= 1; for j in B, e_j = 1
lies in the same interval. So (A7) applies and gives PSI_min >= 0. Therefore Psi >= 0 and g' <= 0 on (0,1). The F_j are even, so F'(0) = 0
and g(0) = -f'(0) = a F(0) > 0; g(1) = -f'(1) - c f(1) = 0.
(iii) g is C^1 on [0,1] and g' <= 0 on (0,1), so g is nonincreasing on [0,1]; g(1) = 0. Lemma 7.1 applies (f in C^2[0,1], f(1) = 0, c > 0, f >= 0,
f not 0).
(iv) Lemma 6.1(ii) and (iii). (v) Proposition 5.3. QED

Regularity at the end points (point (d) of the task). At x = 0: every factor is an analytic function of x^2, so f is smooth on [0,1]; f'(0) = -aF(0) != 0,
so the even extension x -> f(|x|) has a corner at 0, which is the source of the decay fhat(s) ~ a F(0)/s^2 (Lemma 6.1(i) with f'(1) = 0). At x = 1:
f(1) = f'(1) = 0 because J >= 2 factors vanish there; nothing about the order of the zero of bN(C;.) at nu = m^2 is needed (even g(1) = -(1-a)F'(1) >= 0,
which holds because F >= 0 = F(1), would suffice). The quantities e_j, p_j, eps_j are used on the open interval (0,1) only; e_j(0) enters as a limit,
and the limit exists by Lemma 2.4(b) (this uses bN(C;0) > 0, Lemma 2.2(c), which is part of (N0) but was stated there only for nu in (0, m^2)).

## 11. The assembly

### Theorem 11.1. PROVED.

Let m >= 2 be an integer such that (N1), (N2), (N3) hold for all 0 < C < 2, 0 < nu < m^2, and such that (A7) holds for this m. Then:
(a) M_J(theta; zeta) >= 0 for all J >= 2, all zeta in (0,infinity)^J and all real theta, with strict inequality if some zeta_j < 2;
(b) M(theta) >= 0 for all C_1 > C_2 > 0 and all theta;
(c) V(C_1,C_2,theta) >= F_n(theta) + M(theta) + S >= S for all C_1 > C_2 > 0 and all theta;
(d) if in addition (S) holds for this m, then V(C_1,C_2,theta) > 0 for all C_1 > C_2 > 0 and all theta.
In the brief (A7) and (S) are stated for every m >= 29. So (N1)-(N3), (A7), (S) imply TARGET T.

Proof. (a) If all zeta_j >= 2: Proposition 5.3 (last sentence; this case needs neither (N1)-(N3) nor (A7)). Otherwise Proposition 10.1(v).
(b) Proposition 4.1 and (a) for even J. (c) Proposition 3.2, F_n >= 0 and (b). (d) (c) and S > 0. QED

Strictness (point (e) of the task). The strict inequality in T comes from S > 0 alone; F_n and M are only used as nonnegative terms
(F_n vanishes at the points 2 pi j/n, and M_J is strictly positive only when some entry is below 2).

Dependencies of each link:

    V >= F_n + M + S              Lemma 2.1, 2.2, 2.3 (proved here)                                         -- no black box
    M >= 0  <=  M_J >= 0          Lemma 2.3 (boundedness, piecewise continuity)                             -- no black box
    M_J, all entries >= 2         Remark rem:second, Theorem thm:cosine (paper)                             -- no black box
    M_J, some entry < 2           Remark rem:second (if some entry > 2), Lemmas 6.1, 7.1, 8.1 (proved here),
                                  Lemma 9.1 ((N1), (N3)), Prop. 10.1 ((N1), (N2), (A7))                     -- (N1), (N2), (N3), (A7)
    S > 0                         C_2 >= 2: Remark 3.3 (proved here);  C_2 < 2:                             -- (S)

TARGET T itself is OPEN as far as this report is concerned: (N1), (N2), (N3), (A7) and (S) for C_2 < 2 are assumed, not proved.

## 12. From T to the theorem on negative shifts

### Theorem 12.1. PROVED, given Proposition prop:criterion of the paper (and T for m = n-1).

Let n >= 3, m = n-1, and suppose that V(C_1,C_2,theta) > 0 for all C_1 > C_2 > 0 and all theta (for n >= 30 this is T). Let H >= -1 be real and
x in C^n \ {0}. Then sum_j (H + |z - x_j|^2)^(n-1) is constant on |z| = 1 if and only if x is a regular n-gon.

Proof. Write x_j = r_j e^{i theta_j}, r_j >= 0, and A(r) = H + 1 + r^2. For every real H,
(H + |e^{i s} - x_j|^2)^m = (A(r_j) - r_j (w + 1/w))^m with w = e^{i(s - theta_j)}, and by the multinomial theorem the coefficient of w^{-k} (0 <= k <= m) is
sum_l gamma_{k,l} (-r_j)^{2l+k} A(r_j)^{m-2l-k} = (-1)^k f_k(r_j), where

    f_k(r) := sum_{l=0}^{floor((m-k)/2)} gamma_{k,l} r^{2l+k} (H + 1 + r^2)^{m-2l-k}.

So the function s -> sum_j (H + |e^{is} - x_j|^2)^m is a real trigonometric polynomial of degree <= m whose coefficient of e^{-iks} is
(-1)^k sum_j f_k(r_j) e^{ik theta_j}; it is constant if and only if sum_j f_k(r_j) e^{ik theta_j} = 0 for 1 <= k <= m. (This is Lemma lem:fourier of the
paper; for the integer exponent m it is a polynomial identity and holds for every real H and every r_j >= 0.) Note f_k(0) = 0 for k >= 1.
If x is a regular n-gon, the function is invariant under s -> s + 2pi/n, so its Fourier coefficients of orders 1, .., m = n-1 vanish, and it is constant.
Conversely let the sums vanish. Since H + 1 >= 0, we have A(r) > 0 and f_k(r) > 0 for r > 0. Apply Proposition prop:criterion with the set (0,infinity)
and w(r) = r^m: f_k(r)/w(r) = g_k(C(r)) with C(r) = (H + 1 + r^2)/r > 0, and the kernel eq:V is

    V(r,s,theta) = cosh(m l) + 2 sum_{k=1}^m c_k cosh(L_k) cos(k theta),    l = |log(r/s)|,   L_k = log( g_k(C(r))/g_k(C(s)) ).

Let r != s and tau := |log(C(r)/C(s))|. Since |d log C/d log r| = |r^2 - H - 1|/(r^2 + H + 1) <= 1, we have tau <= l. If tau = 0, then C(r) = C(s), all L_k
vanish and V = cosh(m l) - 1 + F_n(theta) > 0 because l > 0. If tau > 0 we may assume C(r) > C(s) (V is symmetric in r, s since cosh is even); then
V(r,s,theta) = [cosh(m l) - cosh(m tau)] + V(C(r), C(s), theta) >= V(C(r), C(s), theta) > 0 by hypothesis. So Proposition prop:criterion applies: x is a
regular n-gon. QED

Together with Proposition prop:negative of the paper (part (i): for H < -1 the statement fails if n >= 3; part (ii): n <= 29) this gives: for every
n >= 3 the first statement of Theorem thm:main holds exactly for H >= -1, provided T holds. (For n = 2 the sum is 2H + 2 + |x_1|^2 + |x_2|^2
- 2 Re(z conj(x_1 + x_2)), and the statement is true for every real H; this is why n >= 3.)

## 13. Numerical tests of the links (all NUMERICAL; nothing in this section is a proof)

### 13.1 Tools

`lib.py`: gN(C;nu) and C dgN/dC are summed as power series in z = C^2/4 (Lemma 2.1(b)) in fixed-point integer arithmetic with 448 bits
(the terms cancel heavily: the sum can be of size (1-C^2/4)^(m/2) while single terms are large), truncated when the terms are below 2^-120;
first and second derivatives in nu are carried along by the product rule, which gives e and eps = v de/dnu without numerical differentiation.
Check against mpmath.hyp2f1 at 50 digits (`s1_basics.py` (a), 60 random points, m in {2,3,7,29,30,45,64}): maximal deviation 9.4e-17 (bN relative, e, eps).
Everything after the series is double precision, except where "exact" is stated. Angles, sums over k and quadratures are double precision.
Run times: s1 2 s, s2 21 s, s3 2 s, s4 5 s, s5 13-34 s, s6 21-49 s per value of m.

A false alarm, for the record: a first version of `s5_gmono.py` formed (p_j - e_j)/(upper bound - e_j) and eps/(e(1-e)) in double precision and
showed "violations" of Lemma 9.1(iii) up to 1.0019 at C = 1.99999 (where 1 - e is about 5e-10). Recomputed in exact rational arithmetic from the
fixed-point sums these quotients are <= 0.9999947 and <= 0.9999999989. There is no violation.

### 13.2 M_J >= 0 (`s3_MJ.py m`, logs `out_s3_MJ_<m>.log`)

Per m: a pool of 88 values of C in (0,2) (13 fixed ones from 0.001 to 1.99999, among them 0.745; 75 random ones, 15 of these log-uniform) and 54 values
in [2,6] (9 fixed ones, among them 2, 2.00001 and 5.99; 45 random). For J = 2, 4, 6: 2400 tuples in 8 modes (uniform in (0,6); all below 2; mixed with
at least one entry on each side; one entry equal to 2; all equal; clustered; all but one below 2; exactly one below 2). theta-grid: 6001 points in [0,pi],
local refinement (401 points) around the minimum for the 40 smallest cases. Then deterministic scans: all entries equal to C for 300 values of C
(0.01..1.99, 2, 2.04..6), and for J = 2 all pairs from a 75-point grid in (0,6).

Negative values of M_J: none in any test. Minimum over theta and over the tuples of M_J(theta)/M_J(0) (in brackets: times m^2):

    m      J = 2               J = 4               J = 6               worst tuple (J = 2)
    29     6.84e-4 [0.575]     7.92e-4 [0.666]     8.81e-4 [0.741]     entries equal, C = 0.24, theta = pi
    30     6.42e-4 [0.577]     7.42e-4 [0.667]     8.24e-4 [0.741]     entries equal, C = 0.22, theta = 3.03
    45     2.885e-4 [0.584]    3.32e-4 [0.673]     3.685e-4 [0.746]    C = (0.177, 0.181), theta = pi
    64     1.439e-4 [0.589]    1.650e-4 [0.676]    1.829e-4 [0.749]    entries equal, C = 0.13, theta = 3.09

By class, J = 2 (minimum on the theta-grid):   all entries < 2 / all >= 2 / mixed / with an entry equal to 2:
    m = 29: 6.84e-4 / 7.71e-4 / 7.29e-4 / 7.29e-4;      m = 30: 6.42e-4 / 7.23e-4 / 6.84e-4 / 6.84e-4;
    m = 45: 2.885e-4 / 3.260e-4 / 3.080e-4 / 3.080e-4;  m = 64: 1.439e-4 / 1.628e-4 / 1.538e-4 / 1.538e-4.
Diagonal scan, J = 2, value at C = 0.01 / C = 2 / C = 6:  m = 29: 7.70e-4 / 7.71e-4 / 8.85e-4;  m = 64: 1.618e-4 / 1.628e-4 / 1.852e-4.
So the mixed tuples and the tuples with an entry equal to 2 behave like the others; the smallest values occur for equal entries with m C of
size 7 to 8, and the margin is of the natural order 1/m^2 (the relative depth of a Fejer-type kernel).

### 13.3 The cosine transform (`s4_fhat.py m`, logs `out_s4_fhat_<m>.log`)

Per m: 40 values of C in (0,2); for J = 2, 4, 6: 360 functions f = (1-ax)(1-x^2)^{nB} prod bN(C_j; m^2x^2) with nB = 0, .., J-1 (random, equal,
clustered, extreme entries); fhat(s) for s = 0, 0.02, .., 600 by Gauss-Legendre quadrature with 400 nodes (cross-checked against a composite rule
with 64 x 32 nodes: agreement 1e-14).

- fhat <= 0 at 0 of 10 800 360 points (function, s), for each (m, J).
- min over s >= 10 of s^2 fhat(s)/(a F(0)) (limit 1 as s -> infinity):
      J = 2: 0.7266 (m = 29), 0.7263 (30), 0.7415 (45), 0.7338 (64);  J = 4: 0.8792, 0.8897, 0.9355, 0.8802;  J = 6: 0.9995, 1.0001, 1.0001, 0.9946.
  (min_s fhat(s)/fhat(0) is 6.4e-6 to 8.3e-6, attained at the end s = 600 of the range, in accordance with the decay s^-2.)
- Lemma IF: R(s) = exp(s^2/(2c)) fhat(s)/fhat(0), c = 2E(0), satisfies R >= 1 and is increasing on the grid; the smallest value of
  [log R(s+ds) - log R(s)]/[s ds/c] (this is 1 + c fhat'/(s fhat) >= 0 by Lemma 7.1) is 0.307-0.310 (J = 2), 0.231-0.233 (J = 4), 0.189-0.191 (J = 6);
  it occurs when every factor is either 1-x^2 or bN with C = 1.99999 (which is close to a multiple of 1-x^2, Lemma 2.5(b)), i.e. close to the
  polynomial case f = (1-ax)(1-x^2)^J.
- e_j(0) ranges over [0.550, 1] (m = 29), [0.547, 1] (30), [0.540, 1] (45), [0.527, 1] (64).
- Poisson formula with the true f (C = (0.745, 1.3), and nB = 1 with C = (0.2, 1.85, 1.97)), 7 angles, |s| <= 4000 plus the tail a F(0)/s^2:
  relative deviation of the two sides 2.7e-8 / 4.3e-9 (m = 29), 3.2e-8 / 4.0e-9 (30), 2.8e-8 / 5.8e-9 (45), 5.2e-8 / 1.0e-8 (64).

### 13.4 Monotonicity of g for the actual functions bN (`s5_gmono.py m`, logs `out_s5_gmono_<m>.log`)

This test does not use the bounds of (A6): E, p and sum eps_j are computed from the true bN (first and second nu-derivatives from the series).
Per m: 38 values of C in (0,2); x in {1e-4, 1e-3, i/400 (0 < i < 400), 1-1e-3, 1-1e-4}; for J = 2, 4, 6: 3000 functions (nB = 0..J-1), c = 2E(0).
(i) g itself (first derivatives only) on the uniform grid; (ii) Psi = aE + xpK - 2xD(E + sum eps_j), so that g' = -(2x/t) F Psi; (iii) central differences
of g with step 1e-5 against the formula in (ii).

- Psi < 0 at 0 of 1 209 000 points for each (m, J). Minimum of Psi/E over the random functions:
      m = 29: 0.332 (J = 2), 0.413 (J = 4), 0.465 (J = 6);  m = 30: 0.338, 0.418, 0.470;  m = 45: 0.335, 0.421, 0.477;  m = 64: 0.311, 0.397, 0.453.
- Deterministic scans (all factors bN with the same C; x = 0.01, .., 0.99). The minimum sits at m C = 3.5, so a second scan uses C = u/m,
  u = 0.25, 0.5, .., 15. Minimum of Psi/E:
      J = 2: 0.2836 (m = 29), 0.2852 (30), 0.3006 (45), 0.3099 (64), at x = 0.37 (there e = 0.639, e(0) = 0.619 for m = 29);
      J = 4: 0.3723, 0.3736, 0.3867, 0.3946 (x = 0.31);     J = 6: 0.4298, 0.4310, 0.4430, 0.4503 (x = 0.27).
  With nB = J-1 factors (1-x^2) and one factor bN (C = 0.02, .., 1.98): J = 2: 0.386, 0.387, 0.403, 0.414;  J = 4: 0.504, 0.505, 0.519, 0.528;
  J = 6: 0.564, 0.565, 0.578, 0.586. All 4950 pairs (C, C') from the grid 0.02, .., 1.98 for J = 2: no negative value, minimum on the diagonal.
- (i): the largest increment of g/g(0) between neighbouring grid points is negative in all cases (m = 29: -2.0e-5 for J = 2, -2.8e-7 for J = 4,
  -4.6e-11 for J = 6; the other m are similar), min g/g(0) > 0, and g(1e-4)/g(0) = 1 up to 6e-8. Psi/E at x = 1e-4 equals a up to 4e-4.
- (iii): relative deviation between central differences and the formula: 3e-9 to 4e-9 (J = 2), 2.3e-8 to 2.6e-8 (J = 4), 1e-7 (J = 6).
- The lower bound of (A7) evaluated at the true e_j(x): min PSI_min/E = 0.131 (m = 29), 0.133 (30), 0.143 (45), 0.157 (64) for J = 2;
  0.232-0.253 for J = 4; 0.299-0.317 for J = 6. (The brief reports about 0.08 for the minimum of PSI_min/E over the whole admissible box, m = 29, J = 2.
  So the three quantities are ordered as they should be: 0.08 <= 0.131 <= 0.284 for m = 29, J = 2.)
- By-products, formed in exact rational arithmetic at the 38 x 403 points (consistency with the black boxes, not a proof of them):
      (N1): e in [0.5487, 1) (m = 29), [0.5481, 1) (30), [0.5354, 1) (45), [0.5360, 1) (64);
      (N2): max of (1/e - 1)/(3 m^2 t/(8m+4)) = 0.602, 0.600, 0.595, 0.407 (must be <= 1);
      (N3): eps/(e(1-e)) in [0.103, 0.99999999885], [0.101, 0.99999999885], [0.0733, 0.99999999891], [0.0698, 0.99999999893] (must be in [0,1]);
      Lemma 9.1(iii): (p_j - e_j)/(upper bound - e_j) in [0.103, 0.9999942], [0.101, 0.9999943], [0.0732, 0.9999945], [0.0697, 0.9999947] (must be in [0,1]);
      distance of e_j from the lower end of the interval in (A7): >= 8.5e-4, 8.8e-4, 1.35e-3, 2.8e-3 (must be >= 0).

### 13.5 End to end (`s6_endtoend.py m N`, logs `out_s6_endtoend_<m>.log`)

480 pairs C_1 > C_2 for m = 29, 30, 45 and 300 pairs for m = 64 (both below 2 with small and with large tau; straddling 2; both above 2; C tiny;
straddling 2 very closely), 40 digits for the L_k, Lambda_k (independent of the coordinator's `chain.py`: gN from `lib.py`, not from mpmath).

- Identity of Proposition 3.1 at 5 angles: maximal error 1.2e-38 (m = 29), 8.9e-39 (30), 1.7e-38 (45), 2.4e-38 (64), relative to cosh(m tau).
- Lambda_k = L_k for m-k even: 2.4e-38. Odd class, pairs with C_2 < 2: Lambda_k/tau >= 1.7e-5 > 0; ((m-k) tau - L_k)/tau >= 0.070, 0.068, 0.042, 0.030 for
  k <= m-3, and L_{m-1} = tau (g_{m-1} = mC); L_k - Lambda_k >= -6e-35, which is rounding (the true differences are positive by Lemma 2.3 but can be as
  small as (1-C^2/4)^(m-1/2), far below 40 digits).
- min_theta M/M(0) = 6.84e-4 (m = 29), 6.43e-4 (30), 2.89e-4 (45), 1.44e-4 (64): the values of M_2 in 13.2, as expected for small tau.
- min S/(cosh(m tau) - 1) over the pairs with C_2 < 2: 0.7410 (m = 29), 0.7412 (30), 0.7442 (45), 0.7460 (64), attained for pairs straddling C = 2 with
  small tau, e.g. (C_1, C_2) = (2.0090, 1.9989) for m = 29. Over all pairs: 0.58, 0.57, 0.56, 0.58, attained for C_2 around 3.6 to 4.1
  (there S = cosh(m tau) - cosh L_0, Remark 3.3). min_theta V/(cosh(m tau) - 1) = 0.589, 0.580, 0.567, 0.584 at the same pairs.
- For comparison, the coordinator's `chain.py 29 10` (run once, read-only): min S/(cosh(m tau)-1) = 0.877, min V/(..) = 0.879 on its sample.

## 14. Findings for the coordinator and the other teams

1. (Not a gap, but a missing link in the plan.) V >= F_n + M + S needs cosh L_k >= cosh Lambda_k on the odd class. This is not part of (S) as
   stated; it follows from bD > bN > 0 at nu = k^2 (Lemma 2.3: Wronskian (1-C^2/4)^(m-1/2) > 0 and positivity of gN, gD). PROVED here.
2. (N0) has a short complete proof (Lemma 2.2): psi = g/sin^m(phi) is convex where positive, because m(m+1)/sin^2(phi) > nu. It gives gN > 0 and gD > 0
   for all real nu < m(m+1), and bN > 0 for all real nu < m^2 (including nu <= 0), and with it real-analyticity of bN and e in nu on a
   neighbourhood of [0, m^2) resp. [0, m^2]. The assembly needs the value e(C;0) (in c = 2E(0) and in p_j); with Lemma 2.4 it suffices that
   (N1)-(N3) are proved on the OPEN interval 0 < nu < m^2.
3. (K2) is needed for each single y (not integrated over y), and Remark rem:second provides exactly that; it holds for all integers k, the
   coefficient at |k| = m is irrelevant because f(1) = 0, and entries equal to 2 give a scalar factor (Section 5). I rely on the Remark as it
   stands in the paper; its proof there is brief (Herglotz representation without linear term, boundary values on the cut). Numerically the
   pointwise formula is confirmed to 30 digits.
4. The domain of (A7) is exactly what (N1), (N2) deliver, and (A7) is used for all J >= 2 that are even; odd J are not needed. The identity (A5)
   holds for any constant E_0 in c = 2E_0 (Lemma 8.1); the choice E_0 = E(0) is what makes p bounded and what Lemma 9.1 estimates.
5. No slack in (N3) at the ends. As C -> 0 (z = C^2/4): bN = v z [1 - (v+2m-2) z/3 + ..], e = 1 - v z/3 + v(7v+8m-5) z^2/45 + ..,
   eps/(e(1-e)) = 1 - 2 v z/15 + O(z^2) (EXACT, symbolic, `s2_identities.py` (D)). So the upper bound eps <= e(1-e) of (N3) is attained to first
   order at C = 0, and numerically also near C = 2 (0.9999999989 at C = 1.99999). A proof of (N3) cannot afford lossy estimates in these regimes.
   Similarly the upper bound of Lemma 9.1(iii) is nearly attained (0.999995).
6. On (S). For C_2 >= 2, (S) is elementary (Remark 3.3) and S/(cosh(m tau)-1) is not bounded below (it tends to 0 as C_2 -> infinity). For C_2 < 2
   the smallest observed values of S/(cosh(m tau)-1) are 0.7410 (m = 29) to 0.7460 (m = 64), for pairs straddling C = 2 with small tau. They agree with
   1 - m^2/(2m-1)^2 = 0.74115 (m = 29), 0.74145 (30), 0.74435 (45), 0.74605 (64), which is the limit of S/(cosh(m tau)-1) as C_1, C_2 -> 2
   (NUMERICAL; heuristically: for tau -> 0 the quotient tends to 1 - [b(C;0)^2 + 2 sum_{odd class} c_k (beta_k^2 - b(C;k^2)^2)]/m^2, and at C = 2 one has
   b(2;0) = m^2/(2m-1), beta_k = b(.;k^2)). So the figure "S >= 0.81 (cosh(m tau)-1) for m = 29..80" in Section 3 of the brief is an artefact of the
   sampling; a proof of (S) on C_2 < 2 has to work with a constant below 3/4 near C = 2.
7. By-product of Proposition 10.1: a quantitative lower bound P_zeta(theta) >= 2m fhat(0) sum_l exp(-m^2(theta+2 pi l)^2/(2c)), c = 2E(0) in [J, 2J].
8. Worst cases of the link "g' <= 0" for the true functions: J = 2, both entries equal with m C = 3.5, x = 0.37, where Psi/E = 0.284 (m = 29) and
   increases slowly with m (0.310 for m = 64). The margin is comfortable compared with the 0.08 of (A7); if (A7) should turn out to be hard near its
   minimum (x = 0.455, e = (1/2, 1/2)), sharper information on the pairs (e_j(0), e_j(x)) that actually occur would help: at the true worst
   point e = 0.639, not 1/2.
9. Nothing was found that contradicts (N1), (N2), (N3), (A7) or (S).

Open (not addressed here, by the terms of the task): proofs of (N1), (N2), (N3), (A7), and of (S) for C_2 < 2.

## 15. Notation dictionary (brief / this report -> `section.tex`) and files

    brief / report                          section.tex
    a = m/(m+1)                             a (declared at the beginning of the section)
    C_1 > C_2 (end points), tuples zeta     C_1 > C_2,  tuples \zeta = (\zeta_1,..,\zeta_J)
    gN, gD, bN, bD                          g_{\mathrm e}, g_{\mathrm o}, b_{\mathrm e}, b_{\mathrm o}   (even / odd solution)
    b(C;k^2) (interpolant at integers)      \tilde\beta_k(C)
    Lambda_k, M, S, M_J                     \Lambda_k, M, S, M_J
    e(C;nu), e_j(x), E, E(0)                \sigma(C;\nu), \sigma_j(x), \sigma, \sigma(0)      (the letter e is Euler's number in the paper)
    eps_j, p_j, p                           \delta_j, \mu_j, \mu
    K, D, t, Q, Pmax, PSI_min               U, D, t, q, \mu^*, left-hand side of the inequality in Lemma lem:elementary
    F_j, F, f, g, c                         A_j, A, \omega, G, \lambda                         (f_k, g_k, c_k are taken in the paper)
    fhat(s)                                 \widehat\omega(\xi)
    K_C, K_C^(k)                            \mathcal K_C, \widehat{\mathcal K}_C(k)
    P_zeta                                  P_\zeta
    (N1)-(N3) / (A7) / (S)                  Lemma lem:exponent / Lemma lem:elementary / Lemma lem:slack   (statements only; marked "DEPENDS ON")

Files in `<scratch>/shiftwf/P4-assembly/`:

- `REPORT.md` (this file), `section.tex` (LaTeX section "Negative shifts for every n").
- `lib.py` (series for gN with nu-derivatives), `s1_basics.py` (Lemmas 2.1-2.5, Proposition 3.1), `s2_identities.py` (symbolic: Lemmas 8.1, 9.1, 7.1, the
  expansions at C -> 0; numerical: Lemma 5.1, Lemma 6.1), `s3_MJ.py` (M_J >= 0), `s4_fhat.py` (fhat > 0, Lemma IF, Poisson), `s5_gmono.py`
  (g nonincreasing; consistency with (N1)-(N3)), `s6_endtoend.py` (identity, M >= 0, S > 0, V).
- Logs: `out_s1_basics.log`, `out_s2_identities.log`, `out_s3_MJ_{29,30,45,64}.log`, `out_s4_fhat_{29,30,45,64}.log`, `out_s5_gmono_{29,30,45,64}.log`,
  `out_s6_endtoend_{29,30,45,64}.log`.

Usage: `python3 s1_basics.py`, `python3 s2_identities.py`, `python3 s3_MJ.py 29`, `python3 s4_fhat.py 29`, `python3 s5_gmono.py 29`,
`python3 s6_endtoend.py 29 480` (use `64 300` for m = 64 to stay within a minute). Nothing outside this directory was modified.
