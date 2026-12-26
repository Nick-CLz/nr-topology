# N6-logic, script c: the statements of steps 1, 3(a) and 7 of notes/NEGATIVE-SHIFTS-handoff.md evaluated with the
# TRUE functions at extreme parameters (C -> 0, C -> 2, nu -> m^2, nu = 0, nu < 0; m = 2, 3, 29, 30).
# Own implementation: b_e, b_o from Gauss hypergeometric functions (mpmath), nu-derivatives by mp.diff;
# cross-check against the power series with exact nu-jets at moderate C.
# Purpose (logic referee): to see for which RANGE of (m, nu, C) each statement holds, in particular that
# nothing breaks at nu = 0, for nu < 0, or near the ends, and that the strict inequalities are strict.
# The sign of d = b_o - b_e is taken from the Wronskian formula d = (1-z)^(m-1/2)/(g_e g_o/C), because for very
# negative nu the number d is positive but far below any working precision (a first version of this script, with
# 28 digits and the direct difference, reported spurious sign changes of size 1e-27 there, and spurious negative
# values of w of relative size 1e-7 at v = 1e-9, z <= 1e-6, where w/(eps/v) is about 1e-16).
# Numerical evidence only.  Run time: about 20 s.
import mpmath as mp
import sys
mp.mp.dps = 70

def ab(m, nu):
    r = mp.sqrt(mp.mpc(nu))
    return (-m + r) / 2, (-m - r) / 2

def b_even(m, nu, z):
    """b_e = C d/dC log g_e,  g_e = 2F1(al, be; 1/2; z),  z = C^2/4."""
    al, be = ab(m, nu)
    v = m * m - nu
    num = mp.hyp2f1(al + 1, be + 1, mp.mpf(3) / 2, z)
    den = mp.hyp2f1(al, be, mp.mpf(1) / 2, z)
    return mp.re(v * z * num / den), mp.re(den)

def b_odd(m, nu, z):
    """b_o = C d/dC log g_o,  g_o = C 2F1(al+1/2, be+1/2; 3/2; z)."""
    al, be = ab(m, nu)
    v = m * m - nu
    num = mp.hyp2f1(al + mp.mpf(3) / 2, be + mp.mpf(3) / 2, mp.mpf(5) / 2, z)
    den = mp.hyp2f1(al + mp.mpf(1) / 2, be + mp.mpf(1) / 2, mp.mpf(3) / 2, z)
    return mp.re(1 + z * (v - 2 * m + 1) / 3 * num / den), mp.re(den)

def jets(m, nu, z):
    """b, eta = db/dv, theta = d2b/dv2 (v = m^2 - nu) by numerical differentiation in nu."""
    f = lambda x: b_even(m, x, z)[0]
    b = f(nu)
    eta = -mp.diff(f, nu, 1)
    th = mp.diff(f, nu, 2)
    return b, eta, th

def jets_series(m, nu, z, N=400):
    """the same from the power series sum_s prod_{i<s}((m-2i)^2 - nu) z^s/(2s)!, with exact jets in nu."""
    c = [mp.mpf(1), mp.mpf(0), mp.mpf(0)]              # jet of the coefficient (orders h^0, h^1, h^2), nu = nu0 + h
    g = [mp.mpf(1), mp.mpf(0), mp.mpf(0)]; gz = [mp.mpf(0)] * 3
    zs = mp.mpf(1)
    for s in range(1, N):
        A = (m - 2 * (s - 1)) ** 2 - nu
        c = [c[0] * A, c[1] * A - c[0], c[2] * A - c[1]]
        zs_prev = zs; zs = zs * z
        fac = mp.factorial(2 * s)
        for i in range(3):
            g[i] += c[i] * zs / fac
            gz[i] += s * c[i] * zs_prev / fac
    # b = 2 z gz/g as a jet
    def div(p, q):
        r0 = p[0] / q[0]; r1 = (p[1] - r0 * q[1]) / q[0]; r2 = (p[2] - r0 * q[2] - r1 * q[1]) / q[0]
        return [r0, r1, r2]
    bj = [2 * z * t for t in div(gz, g)]
    return bj[0], -bj[1], 2 * bj[2]

print('== 0. cross-check of the two implementations (hypergeometric + mp.diff  versus  power series with jets)')
worst = 0
for m in (2, 3, 29, 30):
    for nu in (mp.mpf(-5), mp.mpf(0), mp.mpf(1), mp.mpf(m * m) / 3, mp.mpf(m * m) - mp.mpf(1) / 7):
        for z in (mp.mpf(1) / 1000, mp.mpf(1) / 5, mp.mpf(3) / 5):
            j1 = jets(m, nu, z); j2 = jets_series(m, nu, z)
            for u1, u2 in zip(j1, j2):
                worst = max(worst, abs(u1 - u2) / max(abs(u2), mp.mpf(10) ** -40))
print('  largest relative difference of (b, eta, theta):', mp.nstr(worst, 3))

print('== 1. steps 1, 3(a), 7 at extreme parameters')
viol = {}
def test(name, cond, info):
    if not cond:
        viol.setdefault(name, []).append(info)
margins = {}
def marg(name, val):
    if name not in margins or val < margins[name]: margins[name] = val
npts = 0
for m in (2, 3, 4, 7, 12, 29, 30, 100):
    c0 = mp.mpf(2 * m + 1) / 3
    zs = [mp.mpf(10) ** -12, mp.mpf(10) ** -6, mp.mpf(10) ** -3, mp.mpf('0.05'), mp.mpf('0.3'), mp.mpf('0.7'), mp.mpf('0.95'),
          mp.mpf('0.999'), 1 - mp.mpf(10) ** -6, 1 - mp.mpf(10) ** -10]
    nus = [mp.mpf(-10 * m * m), mp.mpf(-m * m), mp.mpf(-1), mp.mpf(0), mp.mpf(10) ** -9, mp.mpf(1), mp.mpf(m * m) / 4 + mp.mpf(1) / 3,
           mp.mpf((m - 1) ** 2), mp.mpf(m * m - 1), mp.mpf(m * m) - mp.mpf(10) ** -3, mp.mpf(m * m) - mp.mpf(10) ** -9]
    for z in zs:
        zeta = (1 - z) / z
        for nu in nus:
            v = m * m - nu
            b, eta, th = jets(m, nu, z)
            bo, go = b_odd(m, nu, z)
            ge = b_even(m, nu, z)[1]
            d = bo - b
            dW = (1 - z) ** (m - mp.mpf(1) / 2) / (ge * go)      # Wronskian form of d (g_o/C = go)
            info = (m, mp.nstr(z, 12), mp.nstr(nu, 12))
            if abs(dW) > mp.mpf(10) ** -40:
                test('identity b_o - b_e = C W/(g_e g_o)', abs(d - dW) < mp.mpf(10) ** -25 * max(1, abs(dW)) or abs(d / dW - 1) < mp.mpf(10) ** -20, info)
            d = dW
            npts += 1
            test('g_e > 0, g_o/C > 0', ge > 0 and go > 0, info)
            test('b_e > 0', b > 0, info)
            test('0 < b_o - b_e < 1', 0 < d < 1, info)
            test('eta = db/dv > 0', eta > 0, info)
            sig = v * eta / b; eps = 1 / sig - 1
            om = b * mp.sqrt(zeta / v)
            epsv = 1 / v - b / (v * v * eta) - b * th / (v * eta * eta)
            w = eps / v - epsv
            test('B1  b < sqrt(v/zeta)', b < mp.sqrt(v / zeta), info)
            test('B2  b < v/(zeta+c0)', b < v / (zeta + c0), info)
            test('B3  v - zeta b^2 - m b > 0', v - zeta * b * b - m * b > 0, info)
            test('(i) 1/2 < sigma < 1', mp.mpf(1) / 2 < sig < 1, info)
            test('B4  eps < omega', eps < om, info)
            test('(ii) eps < 3v/(8m+4)', eps < 3 * v / (8 * m + 4), info)
            test('(iii) d sigma/d nu > 0  (eps_v > 0)', epsv > 0, info)
            test('(iii) d sigma/d nu < sigma(1-sigma)/v  (w > 0)', w > 0, info)
            marg('min of (sigma - 1/2)', sig - mp.mpf(1) / 2)
            marg('min of 1 - eps (8m+4)/(3v)', 1 - eps * (8 * m + 4) / (3 * v))
            marg('min of 1 - eps/omega', 1 - eps / om)
            marg('min of 1 - d', 1 - d)
            marg('min of d', d)
            marg('min of w/(eps/v)', w / (eps / v))
            marg('min of eps_v/(eps/v)', epsv / (eps / v))
print('  points tested:', npts, ' (m = 2, 3, 4, 7, 12, 29, 30, 100;  z = C^2/4 from 1e-12 to 1 - 1e-10;  nu from -10 m^2 to m^2 - 1e-9)')
print('  violations:', 'none' if not viol else '')
for k, lst in viol.items():
    print('   ', k, ':', len(lst), 'e.g.', lst[:3])
for k, val in sorted(margins.items()):
    print('  %-32s %s' % (k, mp.nstr(val, 6)))

print('== 2. the end nu = m^2 (v = 0): b_e = 0 and sigma -> 1; and the limit C -> 2 of sigma at nu = 0')
for m in (2, 29, 30):
    z = mp.mpf('0.6')
    print('  m=%d: b_e(z=0.6; m^2) = %s;  sigma at v = 1e-12: %s;  sigma(C -> 2; nu = 0): z = 1-1e-8: %s, 1-1e-14: %s'
          % (m, mp.nstr(b_even(m, mp.mpf(m * m), z)[0], 5),
             mp.nstr((lambda j: 1e-12 * j[1] / j[0])(jets(m, mp.mpf(m * m) - mp.mpf(10) ** -12, z)), 15),
             mp.nstr((lambda j: m * m * j[1] / j[0])(jets(m, mp.mpf(0), 1 - mp.mpf(10) ** -8)), 12),
             mp.nstr((lambda j: m * m * j[1] / j[0])(jets(m, mp.mpf(0), 1 - mp.mpf(10) ** -14)), 12)))

print('== 3. range of nu: g_e > 0 on (0,2) needs nu < m(m+1) only; b_e changes sign for nu > m^2')
for m in (2, 29):
    z = mp.mpf('0.9')
    row = []
    for nu in (mp.mpf(m * m) + mp.mpf(1) / 2, mp.mpf(m * (m + 1)) - mp.mpf(1) / 100, mp.mpf(m * (m + 1)) + 2):
        be, ge = b_even(m, nu, z)
        zmin = min(b_even(m, nu, mp.mpf(i) / 200)[1] for i in range(1, 200))
        row.append('nu=%s: b_e(z=.9)=%s, min g_e on grid=%s' % (mp.nstr(nu, 8), mp.nstr(be, 4), mp.nstr(zmin, 4)))
    print('  m=%d: ' % m + ';  '.join(row))
print('VIOLATIONS:', sum(len(x) for x in viol.values()))
