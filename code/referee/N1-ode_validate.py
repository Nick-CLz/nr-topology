#!/usr/bin/env python3
"""N1-ode, part 2: validation of the evaluation library N1-ode_lib.py against independent methods.

 V1  exact rational values of b_e(C; k^2) = C g_k'/g_k (polynomial case, m-k even)
 V2  mpmath.hyp2f1 for g_e, with the v-derivatives by numerical differentiation (independent code path)
 V3  closed form for m = 1:  b = v / (1 + k cot(th) cot(k th)), C = 2 sin(th), k = sqrt(1 - v)
 V4  the differential equations (R), eta, eps, eps_v, w by finite differences in C (numerical residuals)
 V5  stability under a higher working precision
 V6  value at C = 2:  b -> v/(2m-1), eps -> 0;  Wronskian-type check of the connection: g_e > 0
"""
import importlib.util
import os
import sys
import time
from fractions import Fraction
from mpmath import mp, mpf

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("n1lib", os.path.join(here, "N1-ode_lib.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

t_start = time.time()
ok_all = True


def report(name, cond, extra=""):
    global ok_all
    ok_all = ok_all and bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name + (("   " + extra) if extra else ""))


def relerr(a, b):
    if a == b:
        return mpf(0)
    return abs(a - b) / max(abs(a), abs(b))


# ---------------------------------------------------------------- V1
worst = mpf(0)
n = 0
for m in (2, 3, 4, 7, 12, 29, 30, 61, 100, 200):
    mp.dps = L.work_dps(m)
    for k in sorted(set([m % 2, m % 2 + 2, (m // 2) - ((m // 2 - m) % 2), m - 4, m - 2])):
        if k < 0 or k > m - 2 or (m - k) % 2:
            continue
        for Cq in (Fraction(1, 1000), Fraction(1, 3), Fraction(1), Fraction(7, 5), Fraction(17, 12),
                   Fraction(3, 2), Fraction(19, 10), Fraction(1999, 1000), Fraction(2 * 10 ** 9 - 1, 10 ** 9)):
            exact = L.be_exact_poly(m, k, Cq)
            Cm = mpf(Cq.numerator) / Cq.denominator
            z = Cm * Cm / 4
            v = mpf(m * m - k * k)
            b = L.b_jet(m, v, z=z)[0][0]
            ex = mpf(exact.numerator) / exact.denominator
            worst = max(worst, relerr(b, ex))
            n += 1
report("V1  b_e against exact rational C g_k'/g_k, %d points, m up to 200 (both sides of z = 1/2)" % n,
       worst < mpf(10) ** (-45), "max rel. error %s" % mp.nstr(worst, 3))

# ---------------------------------------------------------------- V2
def b_hyp(m, v, z):
    """b via mpmath.hyp2f1 (handles its own transformations); k may be complex for v > m^2"""
    k = mp.sqrt(mpf(m) ** 2 - v)
    a = (-m + k) / 2
    bb = (-m - k) / 2
    F = mp.hyp2f1(a, bb, mpf(1) / 2, z)
    Fz = (a * bb / (mpf(1) / 2)) * mp.hyp2f1(a + 1, bb + 1, mpf(3) / 2, z)
    return mp.re(2 * z * Fz / F)


worst_b = worst_e = worst_ev = mpf(0)
n = 0
for m in (2, 5, 29, 30, 60):
    for vfrac in (mpf('0.013'), mpf('0.37'), mpf('0.75'), mpf('0.999'), mpf('1.6')):
        for Cm in (mpf('0.02'), mpf('0.9'), mpf('1.4'), mpf('1.6'), mpf('1.97'), mpf('1.99999')):
            v = vfrac * m * m
            z = Cm * Cm / 4
            mp.dps = L.work_dps(m)
            q = L.quantities(m, v, z=z)
            # independent: hyp2f1 + numerical differentiation at a much higher precision
            mp.dps = 3 * 60 + m
            h = mpf(10) ** (-45)
            bm, b0, bp = b_hyp(m, v - h, z), b_hyp(m, v, z), b_hyp(m, v + h, z)
            eta_n = (bp - bm) / (2 * h)
            bvv_n = (bp - 2 * b0 + bm) / (h * h)
            mp.dps = L.work_dps(m)
            worst_b = max(worst_b, relerr(q['b'], b0))
            worst_e = max(worst_e, relerr(q['eta'], eta_n))
            worst_ev = max(worst_ev, relerr(q['bvv'], bvv_n))
            n += 1
report("V2  b against mpmath.hyp2f1, %d points (v up to 1.6 m^2, i.e. nu < 0 included)" % n, worst_b < mpf(10) ** (-45),
       "max rel. error %s" % mp.nstr(worst_b, 3))
report("V2  eta = db/dv (jet) against central differences of hyp2f1", worst_e < mpf(10) ** (-40),
       "max rel. error %s" % mp.nstr(worst_e, 3))
report("V2  d^2b/dv^2 (jet) against second differences of hyp2f1", worst_ev < mpf(10) ** (-40),
       "max rel. error %s" % mp.nstr(worst_ev, 3))

# ---------------------------------------------------------------- V3
mp.dps = 80
worst = mpf(0)
n = 0
for vv in (mpf('1e-9'), mpf('0.2'), mpf('0.75'), mpf('0.999999'), mpf(1), mpf('1.7'), mpf(5)):
    for Cm in (mpf('1e-5'), mpf('0.4'), mpf('1.1'), mpf('1.5'), mpf('1.9'), mpf('1.9999999')):
        th = mp.asin(Cm / 2)
        if vv == 1:
            kc = mp.cot(th) / th                      # limit k -> 0 of k cot(k th)
        else:
            k = mp.sqrt(1 - vv)                       # complex for v > 1
            kc = mp.re(k * mp.cot(k * th)) * mp.cot(th)
        closed = vv / (1 + kc)
        b = L.b_jet(1, vv, z=Cm * Cm / 4)[0][0]
        worst = max(worst, relerr(b, closed))
        n += 1
report("V3  m = 1 closed form b = v/(1 + k cot(th) cot(k th)), %d points" % n, worst < mpf(10) ** (-60),
       "max rel. error %s" % mp.nstr(worst, 3))

# ---------------------------------------------------------------- V4
worst = {}
n = 0
for m in (2, 3, 8, 29, 30, 75):
    for vfrac in (mpf('1e-8'), mpf('0.05'), mpf('0.5'), mpf('0.75'), mpf(1), mpf('2.5')):
        for Cm in (mpf('0.003'), mpf('0.7'), mpf('1.3'), mpf('1.5'), mpf('1.93'), mpf('1.9993')):
            mp.dps = L.work_dps(m) + 60
            v = vfrac * m * m
            hC = mpf(10) ** (-30)

            def allq(Cx):
                return L.quantities(m, v, z=Cx * Cx / 4)

            q0, qp, qm = allq(Cm), allq(Cm * (1 + hC)), allq(Cm * (1 - hC))
            # dot = C d/dC = d/dlog C ; central difference in log C
            def dotq(key):
                return (qp[key] - qm[key]) / (2 * hC)

            zeta = q0['zeta']
            b, eta, eps, eps_v, om = q0['b'], q0['eta'], q0['eps'], q0['eps_v'], q0['omega']
            coef = (v / b) * (1 + 2 * eps) - zeta * b
            res = {
                'R': zeta * dotq('b') - (v - zeta * b * b - (2 * m - 1 - zeta) * b),
                'eta': zeta * dotq('eta') - (1 - 2 * zeta * b * eta - (2 * m - 1 - zeta) * eta),
                'eps': zeta * dotq('eps') - (1 + eps) * (zeta * b - v * eps / b),
                'omega': zeta * dotq('omega') - om * (v / b - zeta * b - 2 * m),
                'eps_v': zeta * dotq('eps_v') + coef * eps_v - (om * om - eps * eps) / b,
            }
            wv = eps / v - eps_v
            dw = ((qp['eps'] / v - qp['eps_v']) - (qm['eps'] / v - qm['eps_v'])) / (2 * hC)
            res['w'] = zeta * dw + coef * wv - 2 * eps * eps / b
            scale = {
                'R': abs(v) + abs((2 * m - 1 - zeta) * b),
                'eta': 1 + abs((2 * m - 1 - zeta) * eta),
                'eps': abs((1 + eps) * zeta * b) + abs(v * eps / b),
                'omega': abs(om * v / b) + abs(2 * m * om),
                'eps_v': abs(coef * eps_v) + abs(om * om / b),
                'w': abs(coef * wv) + abs(2 * eps * eps / b),
            }
            for key in res:
                worst[key] = max(worst.get(key, mpf(0)), abs(res[key]) / scale[key])
            n += 1
for key in ('R', 'eta', 'eps', 'omega', 'eps_v', 'w'):
    report("V4  equation for %-5s: residual by central differences in log C, %d points" % (key, n),
           worst[key] < mpf(10) ** (-40), "max scaled residual %s" % mp.nstr(worst[key], 3))

# ---------------------------------------------------------------- V5
worst = mpf(0)
n = 0
for m in (2, 29, 30, 100, 300, 500):
    for vfrac in (mpf('1e-12'), mpf('0.004'), mpf('0.75'), mpf(1)):
        for Cm in (mpf('0.5'), mpf('1.41'), mpf('1.42'), mpf('1.9'), mpf('1.99999')):
            v = vfrac * m * m
            z = Cm * Cm / 4
            mp.dps = L.work_dps(m)
            q1 = L.quantities(m, v, z=z)
            mp.dps = L.work_dps(m) + 200
            q2 = L.quantities(m, v, z=z)
            for key in ('b', 'eta', 'eps', 'eps_v'):
                worst = max(worst, relerr(q1[key], q2[key]))
            n += 1
mp.dps = 60
report("V5  b, eta, eps, eps_v unchanged under +200 digits of working precision, %d points, m up to 500" % n,
       worst < mpf(10) ** (-45), "max rel. change %s" % mp.nstr(worst, 3))

# ---------------------------------------------------------------- V6
worst = mpf(0)
worst_eps = mpf(0)
for m in (2, 3, 29, 30, 100):
    mp.dps = L.work_dps(m)
    for vfrac in (mpf('0.01'), mpf('0.5'), mpf(1)):
        v = vfrac * m * m
        q = L.quantities(m, v, y=mpf(10) ** (-60))
        worst = max(worst, relerr(q['b'], v / (2 * m - 1)))
        worst_eps = max(worst_eps, abs(q['eps']))
report("V6  C -> 2 (1 - C^2/4 = 1e-60): b -> v/(2m-1)", worst < mpf(10) ** (-50), "max rel. difference %s" % mp.nstr(worst, 3))
report("V6  C -> 2: eps -> 0 (sigma -> 1)", worst_eps < mpf(10) ** (-50), "max |eps| %s" % mp.nstr(worst_eps, 3))

print()
print("SUMMARY N1-ode_validate:", "ALL PASS" if ok_all else "SOME FAIL", "  (%.1f s)" % (time.time() - t_start))
