# Negative shifts for every n: state of the proof (handoff, 26 December 2026)

> **Superseded (27 December 2026).** This is the working note from which Section 9 of `paper/main.tex` was written.
> The paper is the authoritative text: Theorem 1.4 with its proof in Sections 9.1-9.5 (numbering of the paper:
> Theorem 9.1, Proposition 9.2, Lemmas 9.3-9.13), and the topological form, Theorem 1.5, in Section 9.6.
> Six independent verification runs read THIS note (reports `referee/N1`-`N6`, scripts `code/referee/N*`); they
> found no error in the argument, and two defects of the note, both corrected below and both absent from the paper:
> the integrating-factor lemma in step 5 lacked the hypothesis omega(1) = 0 (without it the statement is false:
> omega = 1 - x/2 with small lambda is a counterexample), and step 7 had "sigma <= mu_j" for "sigma_j <= mu_j".
> The label of the result is in `notes/STATUS.md`. Where this note and the paper differ, the paper is right.

Status label at the time of writing (26 December): DERIVED, not yet verified, not in the paper.

## Target
For n >= 3 the first statement of Theorem 1.1 holds exactly for H >= -1. H < -1 is false and n <= 29 is done
(Proposition 9.3, exact certificate). Open case: n >= 30, -1 <= H < 0. It follows from
  TARGET T: for m = n-1 >= 29, C_1 > C_2 > 0, all theta:
     V = cosh(m tau) + 2 sum_{k=1}^m c_k cosh(L_k) cos(k theta) > 0,
     g_k(C) = [w^k](C + w + 1/w)^m, L_k = log(g_k(C_1)/g_k(C_2)), tau = log(C_1/C_2), c_k = 1 - k/n.
(General H in [-1,0): C(r) = (H+1+r^2)/r, |dlog C/dlog r| <= 1, so the kernel only gains cosh(m l) - cosh(m tau) >= 0.)

## Chain (notation: a = m/n, delta = 1/n, z = C^2/4, zeta = 4/C^2 - 1, dot = C d/dC, v = m^2 - nu)
1. ODE (C^2-4)g'' + (1-2m)C g' + (m^2-nu)g = 0. Even/odd solutions g_e, g_o (power series, analytic in (C,nu)),
   g_k is a positive multiple of g_e(.;k^2) (m-k even) or g_o(.;k^2) (m-k odd). g_e, g_o > 0 on (0,2) for
   nu < m(m+1) (Liouville form psi'' = (m(m+1)/sin^2 - nu) psi). Wronskian (1-C^2/4)^(m-1/2).
   b_e, b_o = logarithmic derivatives; Riccati (R): zeta * dot b = v - zeta b^2 - (2m-1-zeta) b.
2. Interpolated exponents: tb_k = b_e(.;k^2) on (0,2), = beta_k on [2,inf); Lambda_k = int tb_k dC/C.
   0 <= Lambda_k <= L_k, equality if m-k even or C_2 >= 2.
   V >= F_n + M + S,  M = sum c_|k| (cosh Lambda_|k| - 1) e^{ik theta},
   S = cosh(m tau) - cosh(Lambda_0) - 2 sum_{0<k<m, m-k odd} c_k (cosh L_k - cosh Lambda_k).
3. SLACK S > 0 (m >= 7 by the argument below; team report P2 has all m >= 2). Needs only:
   (a) 0 < b_o - b_e < 1 on (0,2) for nu <= m^2 (at d = 1: zeta * dot d = -(2 zeta b_e + 2m-1) < 0; d -> 1- at C -> 0);
   (b) beta_k nondecreasing (polynomial with nonnegative coefficients), beta_k(2) = mu_k := (m^2-k^2)/(2m-1),
       beta_k <= m-k, beta_0 < m, Lambda_0 <= L_0.
   With q = length of [log C_2, log C_1] below log 2, p = tau - q, B = mu_0 q + m p, B_k = mu_k q + (m-k) p <= B:
     cosh L_k - cosh Lambda_k <= q sinh(B_k) <= q (B_k/B) sinh B,
     cosh(m tau) - cosh(Lambda_0) >= cosh(B + lam q) - cosh B >= (sinh B / B) lam q (B + lam q/2), lam = m - mu_0,
     S >= (q sinh B / B) [ q ((m^2-mu_0^2)/2 - 2 Sig1) + p (m(m-mu_0) - 2 Sig2) ],
     Sig1 = sum c_k mu_k <= Sig2 = sum c_k (m-k) <= m^2(2m+3)/(12(m+1))  (Hermite-Hadamard for t(t+1), odd j = m-k).
   Both brackets are positive for m >= 7 (the first reduces to m^2 - 7m + 1 > 0, the second to 2m^2 - 4m - 3 > 0).
   If q = 0 then S = cosh(m tau) - cosh(L_0) > 0.
4. M >= 0: expand cosh; M is an integral of M_J(theta; zeta_1..zeta_J) = sum c_|k| prod_j tb_|k|(zeta_j) e^{ik theta}, J even.
   Factors with zeta_j > 2: beta_k(C)/(m^2-k^2) are Fourier coefficients of a positive function (Remark 7.2 of the
   paper, pointwise in y). zeta_j = 2: scalar 1/(2m-1). So it suffices: P(theta) = sum omega(|k|/m) e^{ik theta} >= 0,
   omega(x) = (1 - a x) prod_j A_j(x), A_j = b_e(zeta_j; m^2 x^2) (zeta_j < 2) or 1 - x^2. All zeta_j >= 2: Theorem 1.2.
5. Poisson summation: P(theta) = 2m sum_l omega^(m(theta + 2 pi l)), omega^(xi) = int_0^1 omega cos(xi x) dx.
   Integrating factor (idea of Khandhawit-Nikolov, Lemma 3): let omega be C^2 on [0,1] with omega(1) = 0 [hypothesis
   added on 27 Dec; the paper's Lemmas 9.10, 9.11 have it]; if G = -omega' - lambda x omega is nonincreasing and
   G(1) >= 0 then omega^(xi) >= omega^(0) exp(-xi^2/(2 lambda)) > 0. Take lambda = 2 sigma(0).
   (Here omega(1) = 0 because of the factors A_j, which vanish at x = 1, and J >= 2 gives omega'(1) = 0, so G(1) = 0.)
6. Computation: sigma_j = -t A_j'/(2x A_j), t = 1-x^2, sigma = sum sigma_j, D = (1-ax)/t, U = 2ax - 1 + 2x^2 D sigma,
   mu = sigma(0) + (sigma - sigma(0))/x^2:   G' = -(2x A/t) [ a sigma + x mu U - 2xD (sigma + t sigma'/(2x)) ].
7. ODE lemma for sigma(C;nu) = -(m^2-nu) d/dnu log b_e, eps = 1/sigma - 1, eta = d b/dv, omega = b sqrt(zeta/v):
   (i) 1/2 < sigma < 1;  (ii) eps < 3v/(8m+4);  (iii) 0 <= d sigma/d nu <= sigma(1-sigma)/v.
   All by first-zero (barrier) arguments from the expansions at C -> 0:
     B1: b < sqrt(v/zeta) (at equality zeta*dot f = 2m sqrt(v/zeta) > 0);
     B2: b < v/(zeta + c0), c0 = (2m+1)/3;   B3: v - zeta b^2 - m b > 0 (uses B2);   B4: eps < omega (uses B3);
     zeta*dot eps = (1+eps)(zeta b - v eps/b)  =>  (i) from B1;
     (ii): zeta b^2 < v^2/(4 c0) = 3v^2/(8m+4) by B2 and AM-GM, so eps cannot cross the level 3v/(8m+4);
     (iii): eps_v := d eps/dv satisfies zeta*dot eps_v + coef eps_v = (omega^2 - eps^2)/b > 0 (B4) and
            w := eps/v - eps_v satisfies zeta*dot w + coef w = 2 eps^2/b > 0, coef = (v/b)(1+2 eps) - zeta b.
   Consequences: sigma_j <= mu_j <= sigma_j(1+t-sigma_j)/(1-x^2 sigma_j), 0 <= t sigma_j'/(2x) <= sigma_j(1-sigma_j).
8. Elementary inequality (hand proof, m >= 29). theta_m = (8m+4)/(3m^2), sigma_j in [max(1/2, theta_m/(theta_m+t)), 1],
   J >= 2, q = sum sigma_j(2-sigma_j), mu* = sum sigma_j(1+t-sigma_j)/(1-x^2 sigma_j). Claim
     a sigma + x min(sigma U, mu* U) - 2xD q > 0.
   Case U < 0: mu* <= (3/2) sigma, q <= (3/2) sigma, |U| <= 1 - 2ax - 2x^2 D (sigma >= 1), and t D = 1 - ax give
     LHS >= sigma (a - (9/2) x + 6 a x^2) > 0 because 24 a^2 > 81/4 (true for m >= 12).
   Case U >= 0: sum sigma_j^2 >= sigma^2/J gives LHS >= sigma G(x),
     G = a(1+2x^2) - x - 2xD [2 - s_min (1+2x^2)],  s_min = max(1/2, theta_m/(theta_m+t)).
     Where s_min = 1/2 (t >= theta_m): t G = (1-x) c(x) - delta u(x), c = 1 - 3x + x^2 + 4x^3, u = 2 - (2x^2-1)^2.
       c >= 64/343 on [0,1] (tangents of x^3, x^2 at 3/7), c increasing on [3/7,1], c(3/5) = 53/125, c(5/6) = 163/108.
       [0,3/5]: >= (64/343)(2/5) - 1/15 > 0;  [3/5,5/6]: >= 53/750 - 1/15 = 1/250;
       [5/6,1): u <= 599/324 and 1 - x > t/2 >= theta_m/2 > (4/3) delta, and (163/108)(4/3) = 652/324 > 599/324.
     Where t < theta_m (< 1/10): a(1+2x^2) - x >= 2.8 a - 1 >= 1.706; the bracket is <= 0.6 and positive only if
       t/theta_m > 5/11, where 2xD <= 1 + 2 delta/t < 2.65 (delta/theta_m < 3/8); so G > 1.706 - 1.59 > 0.

## Checks already made (scripts in notes/negative-shifts-wip/)
- ode_symbolic.py: 12 identities and all expansions of step 7 verified by computer algebra (all pass).
- ode_facts.py (40 digits, m up to 150): every inequality of step 7 holds; "b_e nondecreasing in C" is FALSE.
- onevar.py, slow.py, slack_exact.py, mono.py: the one-variable inequalities and the slack bound.
- Team reports (copied there): P1-ode (step 7, with corrections), P2-slack (step 3 for all m >= 2), P3-criterion
  (step 8 for all m >= 14 with exact polynomial certificates; the criterion fails for m <= 13), P4-assembly
  (steps 2, 4, 5, 6 written out; LaTeX draft P4-assembly-section.tex).
Corrections to earlier notes: b_e <= v/(2m-1) holds only for v >= 2m-1; "S >= 0.81(cosh(m tau)-1)" is not a bound.

## What was left on 26 December, and what became of it (27 December)
1. Exact checks of steps 8 and 3: done, parts `shiftexact`, `shiftproducts` of `code/check_proof.py` (and `shiftode`,
   `shiftkernel`, `shifttopology` for the rest).
2. The new section of the paper: written (Section 9), together with Theorem 1.5.
3. Adversarial verification: six verifiers on this note (`referee/N1`-`N6`), then a referee round on the LaTeX text
   (`referee/R01`-`R13`); see `notes/STATUS.md`.
4. The interrupted referee round F1-F8: F1, F2, F4 reported (their fixes are in the paper); the tasks of the others
   were taken over by the round R01-R13.
5. Absolute paths in `notes/negative-shifts-wip/`: removed.
