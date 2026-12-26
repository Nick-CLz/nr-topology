# Coordinator's own derivations for negative shifts (C < 2), 26 Dec 2026

Status of each item: DERIVED = hand derivation by the coordinator, checked numerically (`ode_facts.py`, `onevar.py`), NOT yet
independently verified. Notation of `shiftwf/BRIEF.md`: 0 < C < 2, zeta = 4/C^2 - 1 > 0, D = C d/dC (so D zeta = -2(zeta+1)),
v = m^2 - nu in (0, m^2], b = bN(C; nu) = D log gN.

## 0. Basic facts

- Series: gN(C;nu) = sum_i [prod_{l<i} (v - 4l(m-l))] C^{2i} / (4^i (2i)!), entire in v. Hence, as C -> 0,
  b = v C^2/4 - (2v^2 + 4(m-1)v) C^4/96 + O(C^6),   e := v d_v b / b = 1 - v C^2/12 + O(C^4).
- gN > 0 for nu <= m^2, 0 <= C < 2: with C = 2 cos(phi), psi = g/sin^m(phi) solves psi'' = (m(m+1)/sin^2 - nu) psi, psi'(pi/2) = 0,
  psi(pi/2) > 0, and m(m+1)/sin^2 - nu > 0; so psi is convex and positive. Hence b is real analytic in (C, v) there.
- Riccati:  (R)  zeta D b = v - zeta b^2 - (2m-1-zeta) b.
- Barrier principle used below: if U(C) > b near C = 0 and at every point where b = U one has zeta D b < zeta D U, then b < U on (0,2).

## 1. Upper bounds for b (all DERIVED)

(UB1) b < v/(zeta+1) = v C^2/4.   At b = U: zeta Db - zeta DU = v - zeta U^2 - (2m-1-zeta)U - 2 zeta U <= v - (2m-1+zeta) v/(zeta+1) < 0.
(UB2) b < v/(zeta + c0), c0 = (2m+1)/3.   At b = U = v/(zeta+c0):  (zeta+c0)^2/v * (zeta Db - zeta DU)
      = zeta(3 c0 - 2m - 1 - v) + c0(c0 - 2m + 1) = -zeta v - c0 (4m-4)/3 < 0.   Near 0: U = (vC^2/4)(1 - (c0-1)C^2/4 + ..), and
      (2v + 4(m-1))/24 > (c0-1)/4 = (4m-4)/24 for v > 0.   Consequence: zeta b^2 < v^2 zeta/(zeta+c0)^2 <= v^2/(4 c0) = 3 v^2/(8m+4).
(Bsq) b < sqrt(v/zeta).   U = sqrt(v/zeta): zeta DU = (zeta+1) U, and at b = U: zeta Db = -(2m-1-zeta) U < (zeta+1) U.
(B)   zeta b^2 + m b < v.   Let B > 0 be the root of zeta B^2 + m B = v. zeta DB = 2 zeta (zeta+1) B^2/(2 zeta B + m); at b = B:
      zeta Db = (zeta+1-m) B. So zeta Db < zeta DB iff 2 zeta B > zeta + 1 - m iff m^2 + 4 zeta v > (zeta+1)^2.
      (a) If zeta >= v + m - 1 then by (UB1) zeta b^2 + m b < (v/(zeta+1)) (zeta v/(zeta+1) + m) <= v.
      (b) If zeta < v + m - 1 then m^2 + 4 zeta v > (zeta+1)^2 (concave quadratic in zeta, positive at zeta = 0 and at zeta = v+m-1,
          where it equals 3v^2 + (2m-4) v > 0). So a first touching point cannot exist in region (b), and none exists in (a).
(LV)  If v >= 2m-1 (e.g. nu = k^2, k <= m-1 an integer) then b <= v/(2m-1).   At b = lambda v, lambda = 1/(2m-1):
      zeta Db = v zeta lambda (1 - lambda v) <= 0.     (For v < 2m-1 this is false: bN(2m-1)/v reaches 1.27; bN is not monotone in C there.)

## 2. The elasticity e = v d_v b / b = -(m^2-nu) d_nu log b (all DERIVED)

Differentiating (R) in v, with beta = d_v b:  zeta D beta = 1 - 2 zeta b beta - (2m-1-zeta) beta, hence

    (E)   zeta D e = (v/b)(1 - e) - zeta b e,     i.e.  D e = A (1-e) - b e,   A := v/(zeta b).

With s := b sqrt(zeta/v) in (0,1) (by (Bsq)), A = b/s^2, and y := 1/e - 1:   D y = (1+y)(b - A y).

(N1') 1/(1+s) < e < 1 (in particular e > 1/2).   e < 1: at e = 1, De = -b < 0.  Lower barrier phi = 1/(1+s):
      D s = b(1-s^2)/s - 2 m s/zeta;  at e = phi:  De = b(1-s)/(s(1+s)),  D phi = -b(1-s)/(s(1+s)) + 2ms/(zeta(1+s)^2);
      De > D phi  iff  b(1-s^2) > m s^2/zeta = m b^2/v  iff  v - zeta b^2 > m b,  which is (B).  Near 0: e = 1 - O(C^2) > 1 - O(C) = phi.
(N2)  1/e - 1 < Gamma := 3v/(8m+4).   At y = Gamma: D y = (1+y)(b - v Gamma/(zeta b)) < 0 because zeta b^2 < v Gamma by (UB2).
(N3a) d_v e < 0 (e increases with nu).   eps := d_v e solves  D eps = -(A+b) eps + (1-e)^2/(zeta b) - e^2 b/v, and the last two terms
      are < 0 iff e > 1/(1+s), which is (N1'). eps -> 0 as C -> 0 (eps = -C^2/12 + ..), A + b -> 1; variation of constants gives eps < 0.
(N3b) d_nu e <= e(1-e)/v, equivalently 1/R concave, R := b/v.   R(nu) = a1 + int dmu(l)/(l - nu) with a1 >= 0, mu >= 0 supported in
      l > m(m+1) (Herglotz: with psi as in section 0, Im(psi' conj(psi))(phi) = Im(nu) int_phi^{pi/2} |psi|^2, and b = -cot(phi) psi'/psi - m cot^2(phi)).
      Cauchy-Schwarz: R'^2 <= (R - a1) R''/2, so (1/R)'' <= 0.

## 3. The difference d = bD - bN (DERIVED)

zeta D d = -[zeta (bD + bN) + 2m-1-zeta] d, d -> 1 at C -> 0. d never vanishes, so d > 0. At d = 1: zeta D d = -(2 zeta bN + 2m - 1) < 0, so 0 < d < 1.
(Needs gD > 0 on (0,2), true for nu = k^2 with m-k odd since then gD is a positive multiple of the polynomial g_k.)

## 4. Reduction of the criterion (A7) to one variable (DERIVED)

Psi = a E + x p K - 2 x D (E + sum eps_j),  K = 2ax - 1 + 2 x^2 D E,  D = (1-ax)/t.   Facts used: e_j <= p_j <= e_j(1+t-e_j)/(1-x^2 e_j),
0 <= eps_j <= e_j(1-e_j),  e_j in [emin(x), 1],  emin = max(1/2, 1/(1+gamma t)), gamma = 3m^2/(8m+4),  J >= 2.

Case K >= 0.  Psi >= E(a + xK) - 2xD(2E - sum e_j^2) >= E { a - x + 2ax^2 - 4xD + 2xD E (x^2 + 1/J) }   (sum e_j^2 >= E^2/J)
              >= E { a - x + 2ax^2 - 4xD + 2xD emin (J x^2 + 1) } >= E * G2(x),   G2 := a - x + 2ax^2 - 4xD + 2xD emin (2x^2+1).
   Where emin = 1/2:  t G2 = q_a(x) := a - 4x + 4a x^2 + 3x^3 - 4a x^4 = (1-x)(1 - 3x + x^2 + 4x^3) - (1-a)(1 + 4x^2 - 4x^4).
Case K < 0.   Then E >= 1 gives |K| <= kappa0 := 1 - 2ax - 2x^2 D, and per factor
              a e - x kappa0 e(1+t-e)/(1-x^2 e) - 2xD e(2-e) = e * chi(x,e), chi increasing in e, so it suffices
              chi(x,1/2) = a - x kappa0 (3/2 - x^2)/(1 - x^2/2) - 3xD >= 0 where kappa0 > 0.

NUMERICAL (`onevar.py`, grid of 200001 points): min of t*G2 over (0,1) is > 0 for all tested m >= 14 (0.0636 at m = 29; for m >= 30 the
infimum is the limit 2(1-a) at x = 1); min of chi(x,1/2) on {kappa0 > 0} is > 0 for m >= 12 (0.094 at m = 29, increasing to 0.157).

## 5. What remains for target T

(A): Lemma IF, Poisson summation, bookkeeping (A1)-(A3), the two one-variable inequalities for all m >= 29 (elementary).
(S): S > 0, using (LV) for bN at integers, beta_k <= v_k/(2m-1) on C <= 2 (polynomial with nonnegative coefficients, beta_k nondecreasing),
     beta_k <= m-k on C >= 2, 0 < d < 1.

## 6. The slack S (DERIVED; exact check `slack_exact.py` for 3 <= m <= 3000, hand estimate for m >= 9)

Let C_2 < 2, sigma := log(min(C_1,2)/C_2) > 0, rho := log(C_1/2)_+ (tau = sigma + rho), theta0 := m/(2m-1), lambda_k := (m^2-k^2)/(2m-1), O := {0<k<m, m-k odd}.
(F1) k in O: 0 <= L_k - Lambda_k <= sigma (0 < bD - bN < 1).   (F2) L_k <= lambda_k sigma + (m-k) rho (beta_k nondecreasing, beta_k(2) = lambda_k, beta_k <= m-k).
(F3) Lambda_0 <= m theta0 sigma + m rho  (bN(C;0) < m^2/(2m-1) on (0,2) since v = m^2 >= 2m-1; beta_0 <= m).
Then with X := m(1+theta0) sigma/2 + m rho:
  cosh(m tau) - cosh(Lambda_0) >= int_{m theta0 sigma + m rho}^{m sigma + m rho} sinh >= m (1-theta0) sigma sinh(X)      (Hermite-Hadamard)
  cosh L_k - cosh Lambda_k <= sigma sinh(L_k) <= sigma sinh(alpha_k X) <= sigma alpha_k sinh(X),
      alpha_k := max( 2j(2m-j)/(m(3m-1)), j/m ) in [0,1],  j = m-k   (so lambda_k sigma + j rho <= alpha_k X).
  S >= sigma sinh(X) [ m(m-1)/(2m-1) - 2 sum_{k in O} c_k alpha_k ] > 0.
The bracket: 2 sum c_k alpha_k <= (m+2)(2m-1)/(6(m+1)) + (m+3)(m+1)^2/(27 m (3m-1)) <= (19m+39)/54 < (m-1)/2 <= m(m-1)/(2m-1) for m >= 9.
