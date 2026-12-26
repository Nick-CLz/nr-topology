#!/usr/bin/env python3
"""
S3-compact-chart_symbolic.py -- referee S3-compact-chart: EXACT checks (sympy, rational arithmetic) of
Section 7.2 of paper/main.tex (the polynomial family F_k, the chart Phi_k on the square Q = [0,1]^2).

a_j and conj(a_j) are treated as independent commuting symbols (a, A), |a_j|^2 = a*A, so that every
statement below is a polynomial or rational-function identity and "== 0" is decided exactly.
F_k, Phi_k and E_k are sums over the points of ONE one-point expression, so the identities are checked for
the one-point expressions (equivalent), and for n = 3, 4 once more for the full n-point sums.

Checks, for n = 2..7 (m = n-1), k = 1..m (k = 0..m in [fk]):
 [fk]      coeff of w^k in (H+1+r^2+r(w+1/w))^m  ==  sum_b gamma_{k,b} r^{2b+k} (H+1+r^2)^{m-2b-k}   (eq:fk)
 [fourier] Laurent coeff of z^{-k} in (H+(z-x)(1/z-X))^m == (-1)^k F_k(x;1,H+1)  (lem:fourier + eq:Epoly),
           and the coeff of z^{+k} is the same with x <-> X (the complex conjugate)
 [hom]     F_k(l a; l^2 kappa, l^2 delta) == l^{2m-k} F_k(a; kappa, delta)
 [norm]    F_k(rho a; 1, H+1) == rho^{2m-k} F_k(a; eps*delta, delta), eps = 1/(1+H), delta = (1+H)/rho^2  (eq:normalise)
 [PhiF]    Phi_k(a; eps, delta/(1+delta)) == (1+delta)^{-(m-k)} F_k(a; eps*delta, delta)             (eq:PhiF)
 [norm2]   F_k(rho a; 1, H+1) == rho^{2m-k} (1+delta)^{m-k} Phi_k(a; 1/(1+H), (1+H)/(1+H+rho^2))     (eq:normalise2)
 [sides]   Phi_k(a;eps,0), Phi_k(a;0,s), Phi_k(a;eps,1) are the three displayed systems (all eps resp. s:
           this includes the four corners); Phi_k(a;0,s) == C(m,k)(1-s)^{m-k} a^k (alpha+|a|^2)^{m-k}, alpha = s/(1-s)
 [profile] g_k(t) = sum_b gamma eps^b [s u]^b t^b (s+u t)^{m-2b-k} (u := 1-s) has nonnegative integer
           coefficients as a polynomial in (eps, s, u, t), and so does g_k - C(m,k)(s+u t)^{m-k}
 [wirt]    d/da Phi_k = a^{k-1}(k g_k + t g_k'),  d/dA Phi_k = a^{k+1} g_k'   at t = a A  (formula in lem:nondeg)
 [Dk]      D_k := a_k a_{n-k} - b_k b_{n-k} (a_k = k g_k + t g_k', b_k = t g_k'):  D_k - k(n-k) g_k g_{n-k}
           has nonnegative coefficients in (eps, s, u, t)  ==> D_k > 0 on Q for every t > 0
 [extra]   (n = 2..9) on the side s = 0:  D_k = C(m,k) C(m,n-k) t^{n-2} [m^2 - (m-k)(k-1)];
           the two examples OUTSIDE Q quoted in my report (n = 3): at s = -2 the polygon on the unit sphere is
           degenerate (g_1(1/3) = -2, a_1 = 0, D_1 = 0), and at s = -1 the point (1, i, 0)/sqrt(2) is a
           non-polygonal zero of Phi on the unit sphere.
Everything is exact; nothing here is floating point.
"""
import os
import sys
import time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))          # code/  (nrcore.py lives there; not needed here)

a, A, H, r, w, z, lam, rho, kappa, delta, eps, s, u, t, alpha = sp.symbols(
    'a A H r w z lam rho kappa delta eps s u t alpha')
x, X = sp.symbols('x X')

FAILS = []


def check(name, ok, info=''):
    if not ok:
        FAILS.append(name)
    return ok


def gam(m, k, b):
    return sp.factorial(m) / (sp.factorial(b) * sp.factorial(b + k) * sp.factorial(m - 2 * b - k))


def F1(m, k, a_, A_, kap, dlt):
    """one-point term of F_k(a; kappa, delta), eq:Ffamily"""
    return a_**k * sum(gam(m, k, b) * kap**b * (a_ * A_)**b * (dlt + a_ * A_)**(m - 2 * b - k)
                       for b in range((m - k) // 2 + 1))


def Phi1(m, k, a_, A_, e_, s_):
    """one-point term of Phi_k(a; eps, s), eq:Phifamily"""
    return a_**k * sum(gam(m, k, b) * e_**b * (s_ * (1 - s_))**b * (a_ * A_)**b
                       * (s_ + (1 - s_) * a_ * A_)**(m - 2 * b - k) for b in range((m - k) // 2 + 1))


def gk(m, k, t_, e_, s_, u_):
    """radial profile g_k(t) of Phi(.;eps,s), with u_ standing for 1-s"""
    return sum(gam(m, k, b) * e_**b * (s_ * u_)**b * t_**b * (s_ + u_ * t_)**(m - 2 * b - k)
               for b in range((m - k) // 2 + 1))


def iszero(e):
    return sp.cancel(sp.together(e)) == 0


def nonneg_coeffs(e, gens):
    p = sp.Poly(sp.expand(e), *gens)
    return all(c >= 0 for c in p.coeffs()) if not p.is_zero else True


def main():
    t0 = time.time()
    print(__doc__.split('Checks,')[0].strip())
    print()
    for n in range(2, 8):
        m = n - 1
        res = {}
        # [fk]
        ok = True
        A0 = H + 1 + r**2
        gen = sp.expand(w**m * (A0 + r * (w + 1 / w))**m)
        pg = sp.Poly(gen, w)
        for k in range(0, m + 1):
            lhs = pg.coeff_monomial(w**(m + k))
            rhs = sum(gam(m, k, b) * r**(2 * b + k) * A0**(m - 2 * b - k) for b in range((m - k) // 2 + 1))
            ok &= iszero(lhs - rhs)
            # symmetric coefficient w^{-k}
            ok &= iszero(pg.coeff_monomial(w**(m - k)) - rhs)
        res['fk'] = check(f'fk n={n}', ok)
        # [fourier]
        ok = True
        lau = sp.Poly(sp.expand(z**m * (H + (z - x) * (1 / z - X))**m), z)
        for k in range(1, m + 1):
            ok &= iszero(lau.coeff_monomial(z**(m - k)) - (-1)**k * F1(m, k, x, X, 1, H + 1))
            ok &= iszero(lau.coeff_monomial(z**(m + k)) - (-1)**k * F1(m, k, X, x, 1, H + 1))
        res['fourier'] = check(f'fourier n={n}', ok)
        # [hom], [norm], [PhiF], [norm2], [sides], [profile], [wirt], [Dk]
        okh = okn = okp = okn2 = oks = okpr = okw = okd = True
        g = {}
        for k in range(1, m + 1):
            okh &= iszero(F1(m, k, lam * a, lam * A, lam**2 * kappa, lam**2 * delta)
                          - lam**(2 * m - k) * F1(m, k, a, A, kappa, delta))
            e_ = 1 / (1 + H)
            d_ = (1 + H) / rho**2
            s_ = (1 + H) / (1 + H + rho**2)
            okn &= iszero(F1(m, k, rho * a, rho * A, 1, H + 1) - rho**(2 * m - k) * F1(m, k, a, A, e_ * d_, d_))
            okp &= iszero(Phi1(m, k, a, A, eps, delta / (1 + delta))
                          - (1 + delta)**(-(m - k)) * F1(m, k, a, A, eps * delta, delta))
            okn2 &= iszero(F1(m, k, rho * a, rho * A, 1, H + 1)
                           - rho**(2 * m - k) * (1 + d_)**(m - k) * Phi1(m, k, a, A, e_, s_))
            okn2 &= iszero(s_ - d_ / (1 + d_))
            B = sp.binomial(m, k)
            oks &= iszero(Phi1(m, k, a, A, eps, sp.Integer(0)) - B * a**k * (a * A)**(m - k))
            oks &= iszero(Phi1(m, k, a, A, sp.Integer(0), s) - B * a**k * (s + (1 - s) * a * A)**(m - k))
            oks &= iszero(Phi1(m, k, a, A, eps, sp.Integer(1)) - B * a**k)
            oks &= iszero(Phi1(m, k, a, A, sp.Integer(0), alpha / (1 + alpha))
                          - B * (1 / (1 + alpha))**(m - k) * a**k * (alpha + a * A)**(m - k))
            # corners explicitly
            for (e0, s0, target) in [(0, 0, B * a**k * (a * A)**(m - k)), (1, 0, B * a**k * (a * A)**(m - k)),
                                     (0, 1, B * a**k), (1, 1, B * a**k)]:
                oks &= iszero(Phi1(m, k, a, A, sp.Integer(e0), sp.Integer(s0)) - target)
            g[k] = gk(m, k, t, eps, s, u)
            okpr &= nonneg_coeffs(g[k], (eps, s, u, t))
            okpr &= nonneg_coeffs(g[k] - B * (s + u * t)**(m - k), (eps, s, u, t))
            # consistency of gk with Phi1:  Phi1 = a^k g_k(aA) at u = 1-s
            okpr &= iszero(Phi1(m, k, a, A, eps, s) - a**k * g[k].subs({t: a * A, u: 1 - s}))
            gs = g[k].subs(u, 1 - s)
            gps = sp.diff(gs, t)
            okw &= iszero(sp.diff(Phi1(m, k, a, A, eps, s), a)
                          - a**(k - 1) * (k * gs + t * gps).subs(t, a * A))
            okw &= iszero(sp.diff(Phi1(m, k, a, A, eps, s), A) - a**(k + 1) * gps.subs(t, a * A))
        for k in range(1, m + 1):
            kk = n - k
            gp_k, gp_kk = sp.diff(g[k], t), sp.diff(g[kk], t)
            ak, bk = k * g[k] + t * gp_k, t * gp_k
            akk, bkk = kk * g[kk] + t * gp_kk, t * gp_kk
            Dk = sp.expand(ak * akk - bk * bkk)
            okd &= nonneg_coeffs(Dk - k * kk * g[k] * g[kk], (eps, s, u, t))
            okd &= nonneg_coeffs(g[k] * g[kk] - sp.binomial(m, k) * sp.binomial(m, kk) * (s + u * t)**(m - 1),
                                 (eps, s, u, t))
        res['hom'] = check(f'hom n={n}', okh)
        res['norm'] = check(f'norm n={n}', okn)
        res['PhiF'] = check(f'PhiF n={n}', okp)
        res['norm2'] = check(f'norm2 n={n}', okn2)
        res['sides'] = check(f'sides n={n}', oks)
        res['profile'] = check(f'profile n={n}', okpr)
        res['wirt'] = check(f'wirt n={n}', okw)
        res['Dk'] = check(f'Dk n={n}', okd)
        print(f'n={n}: ' + '  '.join(f'{k_}:{"ok" if v else "FAIL"}' for k_, v in res.items())
              + f'   [{time.time() - t0:.1f}s]')

    # full n-point versions for n = 3, 4 (sums over the points; norm treated as the free symbol rho)
    for n in (3, 4):
        m = n - 1
        aa = sp.symbols(f'a1:{n + 1}')
        AA = sp.symbols(f'A1:{n + 1}')
        ok = True
        for k in range(1, m + 1):
            e_ = 1 / (1 + H)
            d_ = (1 + H) / rho**2
            s_ = (1 + H) / (1 + H + rho**2)
            E = sum(F1(m, k, rho * aa[j], rho * AA[j], 1, H + 1) for j in range(n))
            Ph = sum(Phi1(m, k, aa[j], AA[j], e_, s_) for j in range(n))
            ok &= iszero(E - rho**(2 * m - k) * (1 + d_)**(m - k) * Ph)
        check(f'full n-point norm2 n={n}', ok)
        print(f'full n-point eq:normalise2, n={n}: {"ok" if ok else "FAIL"}')

    # explicit small cases quoted in my report (n = 3: Phi does not depend on eps)
    for n in (3, 4):
        m = n - 1
        dep = [sp.diff(sp.expand(Phi1(m, k, a, A, eps, s)), eps) != 0 for k in range(1, m + 1)]
        print(f'n={n}: Phi_k depends on eps for k = {[k for k, d in zip(range(1, m + 1), dep) if d]}')
        for k in range(1, m + 1):
            print(f'    Phi_{k} one-point term = {sp.factor(Phi1(m, k, a, A, eps, s))}')

    # [extra]
    ok = True
    for n in range(2, 10):
        m = n - 1
        for k in range(1, m + 1):
            kk = n - k
            gk0 = gk(m, k, t, eps, sp.Integer(0), sp.Integer(1))
            gkk0 = gk(m, kk, t, eps, sp.Integer(0), sp.Integer(1))
            ak, bk = k * gk0 + t * sp.diff(gk0, t), t * sp.diff(gk0, t)
            akk, bkk = kk * gkk0 + t * sp.diff(gkk0, t), t * sp.diff(gkk0, t)
            target = sp.binomial(m, k) * sp.binomial(m, kk) * t**(n - 2) * (m**2 - (m - k) * (k - 1))
            ok &= iszero(ak * akk - bk * bkk - target)
            ok &= (m**2 - (m - k) * (k - 1)) > 0
    check('extra: D_k on s=0', ok)
    print(f'[extra] D_k = C(m,k)C(m,n-k) t^(n-2) [m^2-(m-k)(k-1)] on the side s = 0, n = 2..9: {"ok" if ok else "FAIL"}')
    g1 = gk(2, 1, t, eps, sp.Integer(-2), sp.Integer(3))          # n = 3, s = -2, u = 1 - s = 3
    third = sp.Rational(1, 3)
    a1 = (g1 + t * sp.diff(g1, t)).subs(t, third)
    b1 = (t * sp.diff(g1, t)).subs(t, third)
    ok2 = (g1.subs(t, third) == -2) and (a1 == 0) and (b1 == 2)     # then D_1 = a_1 a_2 - b_1 b_2 = 0 (b_2 = 0)
    check('extra: n=3, s=-2', ok2)
    print(f'[extra] n = 3, s = -2 (outside Q): g_1(1/3) = {g1.subs(t, third)}, a_1 = {a1}, b_1 = {b1}, b_2 = 0  '
          f'=> D_1 = 0: {"ok" if ok2 else "FAIL"}')
    pts = [(1 / sp.sqrt(2), 1 / sp.sqrt(2)), (sp.I / sp.sqrt(2), -sp.I / sp.sqrt(2)), (sp.Integer(0), sp.Integer(0))]
    vals = [sp.simplify(sum(Phi1(2, k, aj, Aj, eps, sp.Integer(-1)) for aj, Aj in pts)) for k in (1, 2)]
    p1 = sp.simplify(sum(aj for aj, _ in pts))
    ok3 = (vals == [0, 0]) and (p1 != 0) and (sp.simplify(sum(aj * Aj for aj, Aj in pts)) == 1)
    check('extra: n=3, s=-1', ok3)
    print(f'[extra] n = 3, s = -1 (outside Q): Phi_1, Phi_2 at (1,i,0)/sqrt(2) = {vals}, power sum p_1 = {p1} != 0: '
          f'{"ok" if ok3 else "FAIL"}')

    print()
    print(f'total time {time.time() - t0:.1f}s')
    if FAILS:
        print('FAILED:', FAILS)
        sys.exit(1)
    print('ALL EXACT CHECKS PASSED')


if __name__ == '__main__':
    main()
