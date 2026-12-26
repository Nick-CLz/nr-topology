#!/usr/bin/env python3
"""N1-ode, part 4: numerical checks of step 1 and of the side claims.

 E1  g_e > 0 and g_o > 0 on (0,2) for real nu <= m(m+1) (also m^2 < nu <= m(m+1) and nu < 0), with the lower
     bounds of the Liouville argument: g_e >= (1-C^2/4)^(m/2), g_o >= C (1-C^2/4)^(m/2)
 E2  Wronskian g_e g_o' - g_e' g_o = (1-C^2/4)^(m-1/2)
 E3  (step 3(a), outside my part, cheap) 0 < b_o - b_e < 1 for nu <= m^2
 E4  nu = m^2 (v = 0): eta > 0, sigma = 1; rho(C) = lim eps/v; sup_C rho(C) (8m+4)/3 (sharpness of (ii))
 E5  inf_C sigma(C; nu = 0) (sharpness of the lower bound 1/2 in (i))
 E6  claim (e): overshoot of b_e over v/(2m-1) for v < 2m-1, the example m = 29, nu = 840; C b_e' < 0 there
 E7  where does positivity of g_e, g_o fail for nu > m(m+1)?  (information only)

usage:  python3 N1-ode_extra.py A    (E1, E2, E3)
        python3 N1-ode_extra.py B    (E4, E5, E6)
        python3 N1-ode_extra.py C    (E7)
"""
import importlib.util
import os
import sys
import time
from mpmath import mp, mpf

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("n1lib", os.path.join(here, "N1-ode_lib.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

PART = sys.argv[1] if len(sys.argv) > 1 else "A"
t_start = time.time()
ok_all = True


def report(name, cond, extra=""):
    global ok_all
    ok_all = ok_all and bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name + (("   " + extra) if extra else ""))


def series_plain(m, nu, z, odd, nder=1):
    """g_e (odd=False) or g_o/C (odd=True) as a power series in z = C^2/4, with z d/dz of it; plain mpf, the
    terms are summed until they are negligible (z < 1; slow but safe near z = 1)."""
    t = mpf(1)
    s = mpf(0)
    d = mpf(0)
    i = 0
    tol = mpf(10) ** (-mp.dps - 5)
    big = mpf(0)
    while True:
        s += t
        d += i * t
        big = max(big, abs(t))
        if odd:
            t = t * ((m - 1 - 2 * i) ** 2 - nu) / ((2 * i + 2) * (2 * i + 3)) * z
        else:
            t = t * ((m - 2 * i) ** 2 - nu) / ((2 * i + 1) * (2 * i + 2)) * z
        i += 1
        if i > m + 5 and abs(t) * (i + 1) < tol * (1 - z) * min(abs(s), abs(d) if d != 0 else abs(s)):
            break
        if i > 3000000:
            raise RuntimeError("too many terms")
    return s, d, big


def ge_go(m, nu, Cm):
    """g_e, C g_e', g_o, C g_o' at C from the series at 0, and the combinations
         wr = g_e (C g_o') - (C g_e') g_o   (= C * Wronskian),      d = b_o - b_e.
    The Wronskian (1-z)^(m-1/2) is tiny near C = 2 while the two products are not, so the combinations are
    formed at a raised precision (2.2 m + 60 extra digits) before rounding."""
    z = Cm * Cm / 4
    old = mp.dps
    mp.dps = old + int(2.2 * m) + 60 + (int(0.45 * mp.sqrt(max(0, -nu))) if nu < 0 else 0)
    se, de, _ = series_plain(m, nu, z, False)
    so, do, _ = series_plain(m, nu, z, True)
    ge, dge = se, 2 * de                       # C d/dC = 2 z d/dz
    go, dgo = Cm * so, Cm * (so + 2 * do)
    wr = ge * dgo - dge * go
    dd = dgo / go - dge / ge
    mp.dps = old
    return +ge, +dge, +go, +dgo, +wr, +dd


# ---------------------------------------------------------------- E1, E2, E3
if PART != 'A':
    Cs_grid = []
    ms_grid = ()
else:
    Cs_grid = [mpf(s) for s in ('1e-6', '0.01', '0.3', '0.8', '1.2', '1.6', '1.9', '1.97')]
    ms_grid = (1, 2, 3, 5, 8, 12, 29, 30)
mp.dps = 50
n1 = n3 = 0
bad_e = bad_o = bad_w = bad_d = 0
worst_w = mpf(0)
min_ge_ratio = None
min_go_ratio = None
max_d = mpf(0)
Cs = Cs_grid
for m in ms_grid:
    m2 = mpf(m) ** 2
    nus = [-m2, mpf(0), mpf(1) / 3, m2 / 2, mpf((m - 1) ** 2), m2 - mpf('0.5'), m2, m2 + mpf(m) / 2,
           mpf(m * (m + 1)) - mpf('1e-6'), mpf(m * (m + 1))]
    for nu in nus:
        for Cm in Cs:
            ge, dge, go, dgo, wr, dd = ge_go(m, nu, Cm)
            z = Cm * Cm / 4
            lb = (1 - z) ** (mpf(m) / 2)
            n1 += 1
            r_e = ge / lb
            r_o = go / (Cm * lb)
            if not (ge > 0 and r_e >= 1 - mpf(10) ** (-40)):
                bad_e += 1
            if not (go > 0 and r_o >= 1 - mpf(10) ** (-40)):
                bad_o += 1
            min_ge_ratio = r_e if min_ge_ratio is None else min(min_ge_ratio, r_e)
            min_go_ratio = r_o if min_go_ratio is None else min(min_go_ratio, r_o)
            # Wronskian times C:  g_e (C g_o') - (C g_e') g_o = C (1-z)^(m-1/2)
            target = Cm * (1 - z) ** (m - mpf(1) / 2)
            dev = abs(wr - target) / target
            worst_w = max(worst_w, dev)
            if dev > mpf(10) ** (-35):
                bad_w += 1
            if nu <= m2:
                n3 += 1
                max_d = max(max_d, dd)                    # dd = b_o - b_e
                if not (0 < dd < 1):
                    bad_d += 1
if PART == 'A':
    report("E1  g_e >= (1-C^2/4)^(m/2) > 0 for nu <= m(m+1): %d points (m = 1..30; nu from -m^2 to m(m+1))" % n1, bad_e == 0,
           "min of g_e/(1-z)^(m/2) - 1 = %s" % mp.nstr(min_ge_ratio - 1, 5))
    report("E1  g_o >= C (1-C^2/4)^(m/2) > 0 for nu <= m(m+1): %d points" % n1, bad_o == 0,
           "min of g_o/(C (1-z)^(m/2)) - 1 = %s" % mp.nstr(min_go_ratio - 1, 5))
    report("E2  Wronskian g_e g_o' - g_e' g_o = (1-C^2/4)^(m-1/2): %d points" % n1, bad_w == 0, "max rel. deviation %s" % mp.nstr(worst_w, 3))
    report("E3  0 < b_o - b_e < 1 for nu <= m^2: %d points" % n3, bad_d == 0, "max of b_o - b_e: 1 - %s" % mp.nstr(1 - max_d, 5))

if PART == 'B':
    # ---------------------------------------------------------------- E4: v = 0
    def rho_at(m, z):
        (b0, b1, b2h), F = L.b_jet(m, mpf(0), z=z)
        return -b2h / b1, b1, b0


    def maximize(f, lo, hi, n=160):
        """maximum of f on [lo, hi]: coarse scan on a logarithmic grid (the interesting scales are z ~ 1/m^2,
        z ~ 1/m and z ~ 1), then golden section in log z between the neighbours of the best grid point"""
        llo, lhi = mp.log(lo), mp.log(hi)
        ls = [llo + (lhi - llo) * mpf(i) / n for i in range(0, n + 1)]
        vals = [f(mp.exp(x)) for x in ls]
        i = max(range(len(ls)), key=lambda j: vals[j])
        a = ls[max(i - 1, 0)]
        b = ls[min(i + 1, len(ls) - 1)]
        g = (mp.sqrt(5) - 1) / 2
        c = b - g * (b - a)
        d = a + g * (b - a)
        fc, fd = f(mp.exp(c)), f(mp.exp(d))
        for _ in range(70):
            if fc > fd:
                b, d, fd = d, c, fc
                c = b - g * (b - a)
                fc = f(mp.exp(c))
            else:
                a, c, fc = c, d, fd
                d = a + g * (b - a)
                fd = f(mp.exp(d))
        x = mp.exp((a + b) / 2)
        interior = (0 < i < n)
        return x, f(x), interior


    print("E4  nu = m^2 (v = 0):  rho(C) = lim_{v->0} eps/v = -b_vv/(2 b_v);  sup over C of rho (8m+4)/3")
    ok4 = True
    for m in (2, 3, 29, 60, 500):
        mp.dps = int(40 + 0.5 * m)
        # eta > 0 and b = 0 at v = 0 on a grid
        for zs in ('1e-20', '0.001', '0.1', '0.5', '0.9', '0.999'):
            r, e1, b0 = rho_at(m, mpf(zs))
            ok4 &= (b0 == 0 and e1 > 0 and r > 0)
        zmax, val, interior = maximize(lambda zz: rho_at(m, zz)[0], mpf('1e-3') / m ** 2, mpf('0.9999'))
        sup = val * (8 * m + 4) / 3
        ok4 &= (sup < 1) and interior
        # compare with a small positive v:  eps/v at v = 1e-25 m^2
        q = L.quantities(m, mpf('1e-25') * m * m, z=zmax)
        print("      m = %3d:  sup_C rho (8m+4)/3 = %s at z = C^2/4 = %s   [eps (8m+4)/(3v) at v = 1e-25 m^2: %s]"
              % (m, mp.nstr(sup, 8), mp.nstr(zmax, 6), mp.nstr(q['eps'] * (8 * m + 4) / (3 * q['v']), 8)))
    report("E4  b = 0, eta > 0, rho > 0 at v = 0; sup_C rho (8m+4)/3 < 1 for m = 2, 3, 29, 60, 500", ok4)

    # ---------------------------------------------------------------- E5: inf sigma at nu = 0
    print("E5  inf over C of sigma(C; nu = 0)  (by (iii) sigma increases with nu, so this is the infimum over 0 <= nu < m^2)")
    ok5 = True
    for m in (2, 3, 29, 60, 500):
        mp.dps = int(40 + 0.5 * m)
        f = lambda zz: -L.quantities(m, mpf(m) ** 2, z=zz)['sigma']
        zmin, val, interior = maximize(f, mpf('1e-3') / m ** 2, mpf('0.9999'))
        ok5 &= (-val > mpf(1) / 2) and interior
        print("      m = %3d:  inf sigma = %s at z = %s  (m^2 z = %s)" % (m, mp.nstr(-val, 8), mp.nstr(zmin, 6), mp.nstr(zmin * m * m, 5)))
    report("E5  inf_C sigma(C;0) > 1/2 (m = 2, 3, 29, 60, 500); tends to 1/2 as m grows", ok5)

    # ---------------------------------------------------------------- E6: claim (e)
    print("E6  claim (e): b_e against v/(2m-1)")
    m = 29
    mp.dps = 80
    v = mpf(1)                       # nu = 840
    lev = v / (2 * m - 1)
    ok6 = True
    for Cs_ in ('1', '1.9', '1.99'):
        Cm = mpf(Cs_)
        z = Cm * Cm / 4
        q = L.quantities(m, v, z=z)
        zeta = q['zeta']
        dotb = (v - zeta * q['b'] ** 2 - (2 * m - 1 - zeta) * q['b']) / zeta
        ok6 &= (q['b'] > lev) and (dotb < 0) and (q['b'] < 1) and (q['b'] < 3 * v / (2 * m + 1))
        print("      m = 29, nu = 840 (v = 1): C = %-5s b_e = %s  > v/(2m-1) = %s ;  C b_e' = %s"
              % (Cs_, mp.nstr(q['b'], 30), mp.nstr(lev, 20), mp.nstr(dotb, 8)))
    report("E6  m = 29, nu = 840: b_e > v/(2m-1) and b_e decreasing at C = 1, 1.9, 1.99 (still b_e < 1 and b_e < 3v/(2m+1))", ok6)
    ok6b = True
    for m in (2, 3, 29, 500):
        mp.dps = int(40 + 0.5 * m)
        # v -> 0: b/v -> eta(C; m^2); sup_C eta(C;m^2) (2m-1)
        f = lambda zz: L.b_jet(m, mpf(0), z=zz)[0][1]
        zmax, val, interior = maximize(f, mpf('1e-3') / m ** 2, mpf('0.9999'))
        print("      m = %3d: sup_C (2m-1) b_e/v in the limit v -> 0: %s at C = %s  (m z = %s)"
              % (m, mp.nstr(val * (2 * m - 1), 8), mp.nstr(2 * mp.sqrt(zmax), 8), mp.nstr(zmax * m, 5)))
        ok6b &= (val * (2 * m - 1) > 1) and interior
    report("E6  for v -> 0 the ratio b_e (2m-1)/v exceeds 1 (m = 2, 3, 29, 500)", ok6b)
    # m = 1: b_e < v = v/(2m-1) for all v > 0 (closed form b = v/(1 + k cot(th) cot(k th)))
    mp.dps = 60
    ok6c = True
    for vv in ('1e-6', '0.3', '0.9', '0.999999'):
        for Cs_ in ('0.01', '1', '1.9', '1.999999'):
            q = L.quantities(1, mpf(vv), z=mpf(Cs_) ** 2 / 4)
            ok6c &= (q['b'] < mpf(vv))
    report("E6  m = 1 (not used in the chain): b_e < v/(2m-1) = v also for v < 2m-1 = 1, so 'only for v >= 2m-1' needs m >= 2", ok6c)


if PART == 'C':
    # ---------------------------------------------------------------- E7
    # Gauss' theorem gives g_e(2;nu) = G(1/2)G(m+1/2)/(G((m+1+k)/2) G((m+1-k)/2)), k = sqrt(nu), which changes
    # sign at nu = (m+1)^2, and the analogous value of g_o changes sign at nu = (m+2)^2.  So "nu < m(m+1)" is
    # sufficient for positivity on (0,2) but not sharp.  Check on a grid of 59 values of C:
    print("E7  (information) positivity of g_e, g_o on (0,2) beyond nu = m(m+1), on the grid C = 2i/60, i = 1..59:")
    ok7 = True
    for m in (2, 5, 12):
        mp.dps = 40 + m
        res = {}
        for label, nu, odd in (("g_e at nu = (m+1)^2 - 1/4", (m + 1) ** 2 - mpf(1) / 4, False),
                               ("g_e at nu = (m+1)^2 + 1/4", (m + 1) ** 2 + mpf(1) / 4, False),
                               ("g_o at nu = (m+2)^2 - 1/4", (m + 2) ** 2 - mpf(1) / 4, True),
                               ("g_o at nu = (m+2)^2 + 1/4", (m + 2) ** 2 + mpf(1) / 4, True)):
            vals = []
            for i in range(1, 60):
                Cm = mpf(2) * i / 60
                sv, dv_, _ = series_plain(m, nu, Cm * Cm / 4, odd)
                vals.append(sv)
            res[label] = min(vals)
        ok7 &= (res["g_e at nu = (m+1)^2 - 1/4"] > 0 and res["g_e at nu = (m+1)^2 + 1/4"] < 0 and
                res["g_o at nu = (m+2)^2 - 1/4"] > 0 and res["g_o at nu = (m+2)^2 + 1/4"] < 0)
        print("      m = %2d (m(m+1) = %d): " % (m, m * (m + 1)) +
              "; ".join("min %s: %s" % (k, mp.nstr(res[k], 3)) for k in res))
    report("E7  g_e > 0 up to nu = (m+1)^2 - 1/4 and g_e changes sign for nu = (m+1)^2 + 1/4; "
           "g_o > 0 up to (m+2)^2 - 1/4, changes sign at (m+2)^2 + 1/4 (m = 2, 5, 12)", ok7)

print()
print("SUMMARY N1-ode_extra part %s:" % PART, "ALL PASS" if ok_all else "SOME FAIL", "  (%.1f s)" % (time.time() - t_start))
