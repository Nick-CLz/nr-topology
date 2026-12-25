"""B02_master_identity.py -- EXACT (sympy) checks of the 'lens' compactification used in report B02.

Master family:  g_k(tau; p, q) = sum_b kappa_{k,b} q^b tau^b (p + (1-p) tau)^(m-2b-k),
                kappa_{k,b} = m!/((b+k)! b! (m-2b-k)!),   Theta_k(a; p, q) = sum_j a_j^k g_k(|a_j|^2; p, q).
Checked here, symbolically, for n = 3..9:
 (M1) G_k(t; H) = S^(m-k) g_k(t/L^2; p, q)   with S = 1+H+L^2, p = (1+H)/S, q = L^2/S^2     (rational identity)
      hence  E_k(x; H) = L^k S^(m-k) Theta_k(x/L; p, q)  for every L > 0.
 (M2) lens parametrisation: p(1-p)/q = 1+H, (1-p)^2/q = L^2, q <= p(1-p) <=> H >= 0.
 (M3) edge q = 0: g_k(tau; p, 0) = C(m,k) (p + (1-p) tau)^(m-k);  corners p = 0, 1.
 (M4) g_k is the Fourier coefficient kernel: coefficient of w^k in (p + (1-p) tau + rho (w + 1/w))^m equals
      rho^k g_k(tau; p, rho^2/tau)  (i.e. q tau = rho^2).
 (M5) edge kernel in 'cosh' form: (s/r)^m f_k(r)/f_k(s) = exp((m-k)(psi(r)-psi(s))), psi(r) = log(p/r + (1-p) r),
      for f_k(r) = r^k (p + (1-p) r^2)^(m-k).
 (M6) all coefficients of g_k as a polynomial in (tau, p, 1-p, q) are nonnegative (so g_k(1) >= C(m,k), d g_k/d tau >= 0
      on the closed lens) -- by inspection of the definition; here we just evaluate g_k(1; p, q) - C(m,k) >= 0 on a rational grid.
Exact arithmetic only (sympy Rational / polynomial identities).
"""
import sympy as sp
from sympy import Rational as Q

t, H, L, tau, p, q, w, rho, r, s = sp.symbols('t H L tau p q w rho r s', positive=True)


def kappa(m, k, b):
    return sp.factorial(m) / (sp.factorial(b + k) * sp.factorial(b) * sp.factorial(m - 2 * b - k))


def G(m, k, tt, HH):
    return sum(kappa(m, k, b) * tt**b * (HH + 1 + tt)**(m - 2 * b - k) for b in range((m - k) // 2 + 1))


def g(m, k, ta, pp, qq):
    return sum(kappa(m, k, b) * qq**b * ta**b * (pp + (1 - pp) * ta)**(m - 2 * b - k) for b in range((m - k) // 2 + 1))


ok_all = True
S = 1 + H + L**2
pp = (1 + H) / S
qq = L**2 / S**2
print("(M2) p(1-p)/q - (1+H) =", sp.simplify(pp * (1 - pp) / qq - (1 + H)), "   (1-p)^2/q - L^2 =", sp.simplify((1 - pp)**2 / qq - L**2))
for n in range(3, 10):
    m = n - 1
    okM1 = okM3 = okM4 = okM5 = okM6 = True
    for k in range(1, m + 1):
        lhs = G(m, k, t, H)
        rhs = S**(m - k) * g(m, k, t / L**2, pp, qq)
        okM1 &= (sp.simplify(sp.together(lhs - rhs)) == 0)
        # (M3)
        okM3 &= (sp.expand(g(m, k, tau, p, 0) - sp.binomial(m, k) * (p + (1 - p) * tau)**(m - k)) == 0)
        okM3 &= (sp.expand(g(m, k, tau, 0, 0) - sp.binomial(m, k) * tau**(m - k)) == 0)
        okM3 &= (sp.expand(g(m, k, tau, 1, 0) - sp.binomial(m, k)) == 0)
        # (M4): coefficient of w^k in (c + rho (w + 1/w))^m, c = p + (1-p) tau
        c = sp.Symbol('c', positive=True)
        poly = sp.expand((c * w + rho * (w**2 + 1))**m)          # = w^m (c + rho(w+1/w))^m
        coeff = sp.Poly(poly, w).coeff_monomial(w**(m + k))
        target = rho**k * sum(kappa(m, k, b) * rho**(2 * b) * c**(m - 2 * b - k) for b in range((m - k) // 2 + 1))
        okM4 &= (sp.expand(coeff - target) == 0)
        # (M5)
        fk = lambda rr: rr**k * (p + (1 - p) * rr**2)**(m - k)
        lhs5 = (s / r)**m * fk(r) / fk(s)
        rhs5 = ((p / r + (1 - p) * r) / (p / s + (1 - p) * s))**(m - k)
        okM5 &= (sp.simplify(lhs5 / rhs5 - 1) == 0)
        # (M6) on a rational grid of the closed lens
        for pv in (Q(0), Q(1, 7), Q(1, 2), Q(5, 6), Q(1)):
            for frac in (Q(0), Q(1, 3), Q(1)):
                qv = frac * pv * (1 - pv)
                val = g(m, k, 1, pv, qv) - sp.binomial(m, k)
                dval = sp.diff(g(m, k, tau, pv, qv), tau).subs(tau, 1)
                okM6 &= (val >= 0) and (dval >= 0)
    print(f"n={n}: (M1) G_k = S^(m-k) g_k: {okM1};  (M3) edge/corners: {okM3};  (M4) Fourier kernel: {okM4};  (M5) cosh form: {okM5};  (M6) g_k(1)>=C(m,k), g_k'(1)>=0 on grid: {okM6}")
    ok_all &= okM1 and okM3 and okM4 and okM5 and okM6

# (M1') the full system identity on a concrete rational example (n = 5): E_k(x;H) = L^k S^(m-k) Theta_k(x/L;p,q)
n = 5; m = 4
xs = [Q(3, 2) + Q(1, 3) * sp.I, -Q(2, 5) + Q(7, 4) * sp.I, Q(0), Q(9, 4), -Q(1, 3) - Q(5, 2) * sp.I]
Hv, Lv = Q(7, 3), Q(11, 4)
Sv = 1 + Hv + Lv**2; pv = (1 + Hv) / Sv; qv = Lv**2 / Sv**2
good = True
for k in range(1, m + 1):
    E = sum(x**k * G(m, k, sp.Abs(x)**2, Hv) for x in xs)
    Th = sum((x / Lv)**k * g(m, k, sp.Abs(x)**2 / Lv**2, pv, qv) for x in xs)
    good &= (sp.simplify(E - Lv**k * Sv**(m - k) * Th) == 0)
print("(M1') E_k = L^k S^(m-k) Theta_k on an exact rational configuration (n=5, one point at 0):", good)
ok_all &= good
print("ALL EXACT CHECKS PASSED:", ok_all)
