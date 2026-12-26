# N6-logic, script d: the INTERFACES between the steps of notes/NEGATIVE-SHIFTS-handoff.md, evaluated with the
# true functions (own implementation, mpmath).  Each numbered block tests that the object produced by one step
# is the object consumed by the next one, with the same parameters.
#   A. steps 2 and 3:  0 <= Lambda_k <= L_k <= B_k, equality for m-k even or C_2 >= 2, L_k - Lambda_k <= q,
#      the identity V = F_n + M + R with R >= S, every inequality of the chain of step 3, S > 0.
#   B. steps 4 to 8:   for tuples (zeta_1..zeta_J) (below 2, equal to 2, above 2; J = 2, 4):
#      sigma_j in [s_min(x), 1], sigma_j <= mu_j <= mu*_j, 0 <= t sigma_j'/(2x) <= sigma_j(1-sigma_j),
#      [bracket of step 6] >= [left side of step 8] > 0, G nonincreasing with G(1) = 0,
#      P(theta) = sum omega(|k|/m) e^{ik theta} > 0, and the bound of the integrating-factor lemma.
#   C. the normalisation of the Poisson formula of step 5, and the role of the hypothesis omega(1) = 0
#      in the integrating-factor lemma (a counterexample without it).
#   D. M_J(theta) >= 0 directly, for mixed tuples, and M >= 0, V > 0 for a few pairs (C_2, C_1).
# Numerical evidence only (no proof).  Run time: about 50 s.
import mpmath as mp
import numpy as np
from fractions import Fraction as F
from math import comb, factorial
mp.mp.dps = 34
half = mp.mpf(1) / 2
bad = {}
def test(name, cond, info=''):
    if not cond:
        bad.setdefault(name, []).append(info)

# ----------------------------------------------------------------------------------------------- basic functions
def gk_coeffs(m, k):
    """g_k(C) = [w^k](C + w + 1/w)^m = sum_l m!/(l!(l+k)!(m-2l-k)!) C^(m-2l-k)"""
    return [(m - 2 * l - k, factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))) for l in range((m - k) // 2 + 1)]
def gk(m, k, C):
    return sum(c * C ** e for e, c in gk_coeffs(m, k))
def dgk(m, k, C):
    return sum(c * e * C ** (e - 1) for e, c in gk_coeffs(m, k) if e > 0)
def beta(m, k, C):
    return C * dgk(m, k, C) / gk(m, k, C)
def ab(m, nu):
    r = mp.sqrt(mp.mpc(nu)); return (-m + r) / 2, (-m - r) / 2
def ge(m, nu, C):
    al, be = ab(m, nu)
    return mp.re(mp.hyp2f1(al, be, half, mp.mpf(C) ** 2 / 4))
def b_even(m, nu, C):
    al, be = ab(m, nu); z = mp.mpf(C) ** 2 / 4
    return mp.re((m * m - nu) * z * mp.hyp2f1(al + 1, be + 1, 3 * half, z) / mp.hyp2f1(al, be, half, z))
def jets(m, nu, C):
    f = lambda x: b_even(m, x, C)
    return f(nu), -mp.diff(f, nu, 1), mp.diff(f, nu, 2)

# ----------------------------------------------------------------------------------------------- A. steps 2, 3
print('== A. steps 2 and 3 with the true functions')
pairs = [(mp.mpf('0.01'), mp.mpf('0.02')), (mp.mpf('0.3'), mp.mpf('1.9')), (mp.mpf('1.99'), mp.mpf('1.999999')),
         (mp.mpf('1.5'), mp.mpf('2.5')), (mp.mpf('1.999'), mp.mpf('2.001')), (mp.mpf('0.001'), mp.mpf(50)),
         (mp.mpf('1.2'), mp.mpf('1.2000001')), (mp.mpf(2), mp.mpf(3)), (mp.mpf('2.5'), mp.mpf(100)), (mp.mpf('1e-6'), mp.mpf(2))]
thetas = np.concatenate([np.linspace(0, np.pi, 721), np.array([np.pi - 1e-3, 1e-3])])
for m in (2, 3, 6, 7, 8, 29, 30):
    n = m + 1
    c = [mp.mpf(1) - mp.mpf(k) / n for k in range(m + 1)]
    mu = [mp.mpf(m * m - k * k) / (2 * m - 1) for k in range(m + 1)]
    lam = m - mu[0]
    odd = [k for k in range(1, m) if (m - k) % 2 == 1]
    Sig1 = sum(c[k] * mu[k] for k in odd); Sig2 = sum(c[k] * (m - k) for k in odd)
    minS = None; minbound = None; minV = None; minM = None
    for (C2, C1) in pairs:
        tau = mp.log(C1 / C2)
        q = max(mp.mpf(0), mp.log(min(C1, mp.mpf(2)) / C2)) if C2 < 2 else mp.mpf(0)
        p = tau - q
        B = mu[0] * q + m * p
        L = []; Lam = []
        for k in range(m + 1):
            Lk = mp.log(gk(m, k, C1) / gk(m, k, C2))
            if C2 >= 2:
                Lamk = Lk
            else:
                Ctop = min(C1, mp.mpf(2))
                Lamk = mp.log(ge(m, k * k, Ctop) / ge(m, k * k, C2))
                if C1 > 2: Lamk += mp.log(gk(m, k, C1) / gk(m, k, 2))
            L.append(Lk); Lam.append(Lamk)
            Bk = mu[k] * q + (m - k) * p
            info = (m, mp.nstr(C2, 8), mp.nstr(C1, 8), k)
            tol = mp.mpf(10) ** -25 * (1 + abs(Lk))
            test('A1  0 <= Lambda_k <= L_k', -tol <= Lamk <= Lk + tol, info)
            if (m - k) % 2 == 0 or C2 >= 2:
                test('A2  Lambda_k = L_k for m-k even or C_2 >= 2', abs(Lamk - Lk) <= tol, info)
            else:
                # (non-strict with a tolerance: for m = 29, C_2 = 1.99, C_1 = 1.999999 the true difference is about
                #  1e-77 > 0 (checked separately with 150 digits), which 34 digits cannot resolve; the strict sign of
                #  b_o - b_e is tested through the Wronskian in N6-logic_c_ode_extremes.py)
                test('A3  0 <= L_k - Lambda_k <= q for m-k odd, C_2 < 2', -tol <= Lk - Lamk <= q + tol, info)
                test('A5  cosh L_k - cosh Lambda_k <= q sinh B_k <= q (B_k/B) sinh B',
                     mp.cosh(Lk) - mp.cosh(Lamk) <= q * mp.sinh(Bk) * (1 + mp.mpf(10) ** -25) and q * mp.sinh(Bk) <= q * Bk / B * mp.sinh(B) * (1 + mp.mpf(10) ** -25), info)
            test('A4  L_k <= B_k <= B', Lk <= Bk + tol and Bk <= B + tol, info)
        test('A6  m tau = B + lam q', abs(m * tau - B - lam * q) < mp.mpf(10) ** -25 * (1 + m * tau), (m, C2, C1))
        lhs0 = mp.cosh(m * tau) - mp.cosh(Lam[0]); mid0 = mp.cosh(B + lam * q) - mp.cosh(B); low0 = mp.sinh(B) / B * lam * q * (B + lam * q / 2)
        test('A7  cosh(m tau) - cosh(Lambda_0) >= cosh(B + lam q) - cosh B >= (sinh B/B) lam q (B + lam q/2)',
             lhs0 >= mid0 * (1 - mp.mpf(10) ** -25) and mid0 >= low0 * (1 - mp.mpf(10) ** -25), (m, C2, C1))
        S = lhs0 - 2 * sum(c[k] * (mp.cosh(L[k]) - mp.cosh(Lam[k])) for k in odd)
        bound = q * mp.sinh(B) / B * (q * ((m * m - mu[0] ** 2) / 2 - 2 * Sig1) + p * (m * (m - mu[0]) - 2 * Sig2))
        scale = mp.cosh(m * tau) - 1
        test('A8  S >= the lower bound of step 3', S >= bound - mp.mpf(10) ** -25 * scale, (m, C2, C1))
        test('A9  S > 0', S > 0, (m, mp.nstr(C2, 8), mp.nstr(C1, 8), mp.nstr(S / scale, 5)))
        if m >= 7 and q > 0:
            test('A10 lower bound of step 3 > 0 for m >= 7', bound > 0, (m, C2, C1))
        if minS is None or S / scale < minS: minS = S / scale
        if q > 0 and (minbound is None or bound / scale < minbound): minbound = bound / scale
        # the kernel on a grid of theta (double precision after normalisation by cosh(m tau) - 1)
        cosk = np.cos(np.outer(thetas, np.arange(1, m + 1)))
        cf = np.array([float(c[k]) for k in range(1, m + 1)])
        Fn = 1 + 2 * cosk @ cf
        Mn = float((mp.cosh(Lam[0]) - 1) / scale) + 2 * cosk @ np.array([float(c[k] * (mp.cosh(Lam[k]) - 1) / scale) for k in range(1, m + 1)])
        Rn = float((mp.cosh(m * tau) - mp.cosh(Lam[0])) / scale) + 2 * cosk @ np.array([float(c[k] * (mp.cosh(L[k]) - mp.cosh(Lam[k])) / scale) for k in range(1, m + 1)])
        Vn = float(mp.cosh(m * tau) / scale) + 2 * cosk @ np.array([float(c[k] * mp.cosh(L[k]) / scale) for k in range(1, m + 1)])
        sc = float(1 / scale)
        test('A11 V = F_n + M + R', np.max(np.abs(Vn - (Fn * sc + Mn + Rn))) < 1e-9 * (1 + np.max(np.abs(Vn))), (m, C2, C1))
        test('A12 R >= S', np.min(Rn) >= float(S / scale) - 1e-10, (m, C2, C1))
        test('A13 V > 0 on the grid', np.min(Vn) > 0, (m, mp.nstr(C2, 8), mp.nstr(C1, 8), float(np.min(Vn))))
        mM = float(np.min(Mn) / Mn[0]) if Mn[0] > 0 else 0.0
        if minM is None or mM < minM: minM = mM
        if minV is None or np.min(Vn) < minV: minV = float(np.min(Vn))
    print('  m=%-3d min S/(cosh m tau - 1) = %.5f;  min of the lower bound of step 3 /(cosh m tau - 1) = %+.3e;  min_theta M / M(0) = %+.2e;  min V/(cosh m tau - 1) = %.5f'
          % (m, minS, minbound, minM, minV))

# ----------------------------------------------------------------------------------------------- B. steps 4 - 8
print('== B. steps 4 to 8 with the true A_j')
def smin(m, x):
    th = mp.mpf(8 * m + 4) / (3 * m * m); t = 1 - x * x
    return max(half, th / (th + t))
tuples = [(mp.mpf('0.5'), mp.mpf('0.5')), (mp.mpf('1.9'), mp.mpf('0.3')), (mp.mpf('0.05'), mp.mpf('1.999')), (mp.mpf('1.2'), mp.mpf(3)),
          (mp.mpf('0.7'), mp.mpf('0.7'), mp.mpf('1.5'), mp.mpf('1.5')), (mp.mpf('0.2'), mp.mpf(1), mp.mpf(2), mp.mpf(5)),
          (mp.mpf('0.001'), mp.mpf('0.001')), (mp.mpf('1.99999'), mp.mpf('1.99999')), (mp.mpf('0.12'), mp.mpf('0.12'))]
xs = [mp.mpf(i) / 32 for i in range(1, 32)] + [mp.mpf('0.001'), mp.mpf('0.99'), mp.mpf('0.999'), mp.mpf('0.99999')]
xs.sort()
for m in (29, 30):
    n = m + 1; a = mp.mpf(m) / n
    cache = {}
    def fac(zeta, x):
        """A, sigma, t sigma'/(2x), sigma(0) for one factor"""
        key = (zeta, x)
        if key in cache: return cache[key]
        t = 1 - x * x
        if zeta >= 2:
            r = (t, mp.mpf(1), mp.mpf(0), mp.mpf(1))
        else:
            nu = m * m * x * x; v = m * m * t
            b, eta, th = jets(m, nu, zeta)
            sig = v * eta / b
            epsv = 1 / v - b / (v * v * eta) - b * th / (v * eta * eta)
            if ('s0', zeta) not in cache:
                b0, eta0, _ = jets(m, mp.mpf(0), zeta); cache[('s0', zeta)] = m * m * eta0 / b0
            r = (b, sig, v * sig * sig * epsv, cache[('s0', zeta)])
        cache[key] = r
        return r
    worst_br = None; worst_gap = None
    for tup in tuples:
        J = len(tup)
        Gprev = None
        for x in xs:
            t = 1 - x * x; D = (1 - a * x) / t; sm = smin(m, x)
            A = mp.mpf(1); sig = mu_ = mus = qq = dsg = s0 = mp.mpf(0)
            for zeta in tup:
                Aj, sj, dj, s0j = fac(zeta, x)
                info = (m, mp.nstr(zeta, 8), mp.nstr(x, 8))
                muj = s0j + (sj - s0j) / (x * x); musj = sj * (1 + t - sj) / (1 - x * x * sj)
                test('B1  s_min(x) <= sigma_j <= 1', sm <= sj <= 1, info)
                if zeta < 2: test('B1s strict: s_min(x) < sigma_j < 1 for zeta_j < 2', sm < sj < 1, info)
                test('B2  sigma_j <= mu_j <= mu*_j', sj - mp.mpf(10) ** -22 <= muj <= musj + mp.mpf(10) ** -22, info + (mp.nstr(muj - sj, 5), mp.nstr(musj - muj, 5)))
                test('B3  0 <= t sigma_j\'/(2x) <= sigma_j(1 - sigma_j)', -mp.mpf(10) ** -22 <= dj <= sj * (1 - sj) + mp.mpf(10) ** -22, info)
                A *= Aj; sig += sj; mu_ += muj; mus += musj; qq += sj * (2 - sj); dsg += dj; s0 += s0j
            U = 2 * a * x - 1 + 2 * x * x * D * sig
            br = a * sig + x * mu_ * U - 2 * x * D * (sig + dsg)
            lhs8 = a * sig + x * min(sig * U, mus * U) - 2 * x * D * qq
            info = (m, [mp.nstr(zz, 6) for zz in tup], mp.nstr(x, 8))
            test('B4  bracket of step 6 >= left side of step 8', br >= lhs8 - mp.mpf(10) ** -20, info)
            test('B5  left side of step 8 > 0', lhs8 > 0, info + (mp.nstr(lhs8, 6),))
            Gx = A * (a + 2 * x * (1 - a * x) * (sig / t - s0))          # G = -omega' - 2 sigma(0) x omega
            if Gprev is None: G_first = Gx
            if Gprev is not None:
                test('B6  G nonincreasing', Gx <= Gprev * (1 + mp.mpf(10) ** -20), info)
            Gprev = Gx
            if worst_br is None or lhs8 / sig < worst_br[0]: worst_br = (lhs8 / sig, [mp.nstr(zz, 6) for zz in tup], mp.nstr(x, 6))
            if worst_gap is None or (br - lhs8) / sig < worst_gap[0]: worst_gap = ((br - lhs8) / sig, [mp.nstr(zz, 6) for zz in tup], mp.nstr(x, 6))
        # G = A [a + 2x(1-ax)(sigma/t - sigma(0))] is O(t^(J-1)) at x -> 1; for J = 2 it tends to 0 linearly in t
        # (t = 2e-5 at the last grid point; a first version of this test asked for 1e-6 and failed for that reason)
        test('B7  0 <= G(0.99999) <= 1e-3 G(0.001)  (G(1) = 0 for J >= 2)', 0 <= Gprev < mp.mpf(10) ** -3 * G_first, (m, tup, mp.nstr(Gprev / G_first, 5)))
    print('  m=%d: min over tuples and x of [left side of step 8]/sigma = %s at zeta = %s, x = %s;  min of ([bracket] - [left side])/sigma = %s'
          % (m, mp.nstr(worst_br[0], 6), worst_br[1], worst_br[2], mp.nstr(worst_gap[0], 6)))
    # P(theta) directly and the bound of the integrating-factor lemma, for three tuples
    for tup in (tuples[0], tuples[3], tuples[5]):
        J = len(tup)
        def Afun(k, zeta):
            return mp.mpf(m * m - k * k) / (m * m) if zeta >= 2 else b_even(m, mp.mpf(k * k), zeta)
        om = np.array([float((1 - a * mp.mpf(k) / m) * mp.fprod(Afun(k, z_) for z_ in tup)) for k in range(m + 1)])
        test('B8  omega(1) = 0', abs(om[m]) < 1e-25, (m, tup))
        th = np.linspace(0, np.pi, 4001)
        P = om[0] + 2 * np.cos(np.outer(th, np.arange(1, m + 1))) @ om[1:]
        test('B9  P(theta) > 0', np.min(P) > 0, (m, tup, float(np.min(P))))
        # omega^(xi) >= omega^(0) exp(-xi^2/(2 lambda)), lambda = 2 sigma(0)
        lam_ = 2 * sum(fac(z_, xs[0])[3] for z_ in tup)
        def omega(x):
            if x >= 1: return mp.mpf(0)
            return (1 - a * x) * mp.fprod((1 - x * x) if z_ >= 2 else b_even(m, m * m * x * x, z_) for z_ in tup)
        w0 = mp.quad(omega, [0, half, 1])
        rmin = None
        for xi in (1, 3, 6, 10):
            wx = mp.quad(lambda x: omega(x) * mp.cos(xi * x), mp.linspace(0, 1, 9))
            ratio = wx / (w0 * mp.exp(-mp.mpf(xi) ** 2 / (2 * lam_)))
            test('B10 omega^(xi) >= omega^(0) exp(-xi^2/(2 lambda))', ratio >= 1 - mp.mpf(10) ** -12, (m, tup, xi, mp.nstr(ratio, 8)))
            rmin = ratio if rmin is None or ratio < rmin else rmin
        print('     zeta = %s: min P/P(0) = %.3e, lambda = 2 sigma(0) = %s, min over xi in {1,3,6,10} of omega^(xi)/(omega^(0) exp(-xi^2/(2 lambda))) = %s'
              % ([mp.nstr(zz, 6) for zz in tup], float(np.min(P) / P[0]), mp.nstr(lam_, 8), mp.nstr(rmin, 8)))

# ----------------------------------------------------------------------------------------------- C. Poisson, lemma IF
print('== C. Poisson normalisation (step 5) and the hypothesis omega(1) = 0 of the integrating-factor lemma')
m = 3; a = 0.75
xg = np.linspace(0, 1, 400001)
omg = (1 - a * xg) * (1 - xg ** 2) ** 2
def what(om, xi):
    y = om * np.cos(xi * xg); h = xg[1] - xg[0]
    return h / 3 * (y[0] + y[-1] + 4 * y[1:-1:2].sum() + 2 * y[2:-1:2].sum())
for theta in (0.0, 0.7, 2.0, np.pi):
    P = sum((1 - a * abs(k) / m) * (1 - (k / m) ** 2) ** 2 * np.cos(k * theta) for k in range(-m, m + 1))
    Lmax = 400
    Ps = 2 * m * sum(what(omg, m * (theta + 2 * np.pi * l)) for l in range(-Lmax, Lmax + 1))
    # tail of the sum: omega^(xi) = -omega'(0)/xi^2 + O(xi^-3) = a/xi^2 + ... (corner of the even extension at 0)
    ll = np.arange(Lmax + 1, 4000001, dtype=float)
    tail = 2 * m * (a / (m * (theta + 2 * np.pi * ll)) ** 2).sum() + 2 * m * (a / (m * (theta - 2 * np.pi * ll)) ** 2).sum()
    test('C1  P(theta) = 2m sum_l omega^(m(theta + 2 pi l))', abs(P - Ps - tail) < 2e-7, (theta, P, Ps, tail))
    print('  theta = %.3f: sum over k = %.8f,  2m * sum over |l| <= %d = %.8f,  plus leading term of the tail = %.8f' % (theta, P, Lmax, Ps, Ps + tail))
lam_ = 0.1
omg2 = np.exp(-lam_ * xg ** 2 / 2)          # G = -omega' - lam x omega = 0: nonincreasing, G(1) = 0 >= 0, but omega(1) > 0
vals = [(xi, what(omg2, xi)) for xi in (4.0, 4.5, 5.0)]
print('  omega = exp(-0.05 x^2) (G = 0, omega(1) > 0): omega^(xi) =', ', '.join('%.4f at xi=%.1f' % (v_, x_) for x_, v_ in vals),
      ' -> the lemma as stated in the handoff (without omega(1) = 0) is false; with omega(1) = 0 it is correct.')
test('C2  counterexample without omega(1) = 0 has a negative value', min(v_ for _, v_ in vals) < 0)

# ----------------------------------------------------------------------------------------------- D. M_J directly
print('== D. M_J(theta) for mixed tuples (direct evaluation)')
th = np.linspace(0, np.pi, 6001)
for m in (29, 30):
    n = m + 1
    tb_cache = {}
    def tb(k, zeta):
        if (k, zeta) not in tb_cache:
            tb_cache[(k, zeta)] = beta(m, k, zeta) if zeta >= 2 else b_even(m, mp.mpf(k * k), zeta)
        return tb_cache[(k, zeta)]
    res = []
    for tup in [(mp.mpf('0.5'), mp.mpf(3)), (mp.mpf('1.9'), mp.mpf('2.1')), (mp.mpf('0.01'), mp.mpf(100)), (mp.mpf('1.99'), mp.mpf('1.99')),
                (mp.mpf(2), mp.mpf(2)), (mp.mpf(2), mp.mpf('0.745')), (mp.mpf('0.745'), mp.mpf('0.745')), (mp.mpf('0.2'), mp.mpf(1), mp.mpf(2), mp.mpf(5)),
                (mp.mpf('0.745'),) * 4, (mp.mpf('0.23'), mp.mpf('0.23')), (mp.mpf(3), mp.mpf(7))]:
        cf = [(1 - mp.mpf(k) / n) * mp.fprod(tb(k, z_) for z_ in tup) for k in range(m + 1)]
        cfn = np.array([float(x_ / cf[0]) for x_ in cf])
        MJ = cfn[0] + 2 * np.cos(np.outer(th, np.arange(1, m + 1))) @ cfn[1:]
        res.append(float(np.min(MJ)) / float(MJ[0]))
        test('D1  M_J >= 0', np.min(MJ) > -1e-12, (m, [mp.nstr(z_, 6) for z_ in tup], float(np.min(MJ))))
    print('  m=%d: min_theta M_J/M_J(0) over 11 tuples: smallest %.3e, largest %.3e' % (m, min(res), max(res)))

print('FAILED TESTS:', {k: (len(v_), v_[:3]) for k, v_ in bad.items()} if bad else 'none')
