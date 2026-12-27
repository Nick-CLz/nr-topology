#!/usr/bin/env python3
"""R04-ode, part 6: the endpoints of the comparison arguments and the sharpness of the ranges (NUMERICAL, engine B, 150 digits).

 (a) C -> 0: the leading terms that make the comparison functions of Steps 1-9 and of Lemma lem:bobe positive near 0,
     for nu negative and large, between (m-1)^2 and m^2, and close to m^2:   quotient (function)/(claimed leading term) at C = 1e-5.
 (b) C -> 2: not needed by the principle (P); what the quantities do there (the bound of (iv) and sigma < 1 become equalities
     in the limit).
 (c) Lemma lem:even(iii): the hypothesis nu < m(m+1) is sharp for g_e >= (1-C^2/4)^(m/2).
 (d) a second derivation of Step 2 (eta > 0) by an integral formula, checked by quadrature.
 (e) nu much closer to m^2 than on the main grid (m^2 - nu = m^2 * 1e-20 and m^2 * 1e-30).

Run:  python3 code/referee/R04-ode_6_endpoints.py      (about 15 s)
"""
import importlib.util, os, time
from fractions import Fraction
from mpmath import mp, mpf

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r04lib", os.path.join(here, "R04-ode_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
F = Fraction
t0 = time.time()
ok = True

def nus(m):
    M2 = m*m
    return [F(-5*M2), F(-M2), F(0), F((m - 1)**2) - F(1, 2), F((m - 1)**2) + F(1, 2), F(M2) - F(1, 2), F(M2) - F(1, 100),
            F(M2)*(1 - F(1, 10**4)), F(M2)*(1 - F(1, 10**8))]

# ------------------------------------------------------------------ (a)
print("(a) C = 1e-5 (z = 2.5e-11): quotient of each comparison function by its claimed leading term; largest |quotient - 1|")
C = F(1, 10**5)
names = ["b/(v z)", "eta/z", "varpi/sqrt(v z)", "f1/(v^2 z^2/3)", "eps/(v z/3)", "(eps0-eps)/eps0", "f2/v", "(varpi-eps)/sqrt(v z)",
         "eps_v/(z/3)", "f3/(2 v z^2/45)", "(1-d)/((2v+2m-1)z/3)", "(b_o-1)/(((m-1)^2-nu) z/3)"]
worst = {n: (mpf(0), None) for n in names}
allpos = True
for m in (2, 3, 4, 10, 29, 30, 60):
    for nu in nus(m):
        ev = lib.eval_B(m, nu, C, 3)
        q = lib.derived(m, nu, C, ev)
        Cm = mpf(C.numerator)/C.denominator
        z = Cm*Cm/4
        rho = (1 - z)/z
        v = m*m - mpf(nu.numerator)/nu.denominator
        b = ev['be']; eta = -ev['dbe']; eps = q['eps']; varpi = mp.sqrt(q['varpi2'])
        epsv = q['iv_ratio']*eps/v
        eps0 = 3*v/(8*m + 4)
        vals = {
            "b/(v z)": b/(v*z), "eta/z": eta/z, "varpi/sqrt(v z)": varpi/mp.sqrt(v*z), "f1/(v^2 z^2/3)": q['f1_norm'],
            "eps/(v z/3)": eps/(v*z/3), "(eps0-eps)/eps0": (eps0 - eps)/eps0, "f2/v": 1 - q['f2_ratio'],
            "(varpi-eps)/sqrt(v z)": (varpi - eps)/mp.sqrt(v*z), "eps_v/(z/3)": epsv/(z/3), "f3/(2 v z^2/45)": q['f3_norm'],
            "(1-d)/((2v+2m-1)z/3)": (1 - q['d'])/((2*v + 2*m - 1)*z/3),
            "(b_o-1)/(((m-1)^2-nu) z/3)": (ev['bo'] - 1)/(((m - 1)**2 - mpf(nu.numerator)/nu.denominator)*z/3),
        }
        for n in names:
            allpos = allpos and vals[n] > 0
            dev = abs(vals[n] - 1)
            if dev > worst[n][0]:
                worst[n] = (dev, (m, nu))
for n in names:
    dev, loc = worst[n]
    print("      %-30s %-12s at m=%d, nu=%.10g" % (n, mp.nstr(dev, 3), loc[0], float(loc[1])))
print("    all quotients positive: %s" % ("PASS" if allpos else "FAIL"))
ok = ok and allpos
# the neighbourhood of 0 in which f1 is governed by its leading term v^2 z^2/3 shrinks as nu -> m^2 (next term: 4 v (m-1)(2m+1) z^3/45 > 0)
m = 2
for nu in (F(4) - F(1, 10**4), F(4) - F(1, 10**8)):
    for C in (F(1, 10**3), F(1, 10**5)):
        q = lib.derived(m, nu, C, lib.eval_B(m, nu, C, 3))
        z = mpf(C.numerator)**2/mpf(C.denominator)**2/4
        v = 4 - mpf(nu.numerator)/nu.denominator
        pred = 1 + (4*v*(m - 1)*(2*m + 1)*z**3/45)/(v*v*z*z/3)
        print("      m=2, v=%.0e, C=%.0e:  f1/(v^2 z^2/3) = %s,  1 + [4v(m-1)(2m+1)z^3/45]/[v^2 z^2/3] = %s"
              % (float(v), float(C), mp.nstr(q['f1_norm'], 12), mp.nstr(pred, 12)))

# ------------------------------------------------------------------ (b)
print("(b) C -> 2 (rho -> 0); here B0 = v/(2m-1), E1 = v/((2m-1)(2m-3))")
print("      %-4s %-12s %-9s %-14s %-14s %-16s %-22s %-12s" % ("m", "nu", "2-C", "b/B0", "1-sigma", "eps/(rho E1)", "(1-iv_ratio)/(2 v rho/((2m-3)(2m-5)))", "d"))
below = True
for m in (2, 3, 4, 10, 30, 60):
    for nu in (F(-5*m*m), F(0), F(m*m) - F(1, 2)):
        for k in (4, 6):
            C = 2 - F(1, 10**k)
            q = lib.derived(m, nu, C, lib.eval_B(m, nu, C, 3))
            Cm = mpf(C.numerator)/C.denominator
            z = Cm*Cm/4
            rho = (1 - z)/z
            v = m*m - mpf(nu.numerator)/nu.denominator
            B0 = v/(2*m - 1)
            E1 = v/((2*m - 1)*(2*m - 3))
            b = q['b_over_vz']*v*z
            last = (1 - q['iv_ratio'])/(2*v*rho/((2*m - 3)*(2*m - 5))) if m != 2 else None
            below = below and q['iv_ratio'] < 1 and q['sigma'] < 1 and q['d'] > 0 and q['i_upper'] < 1
            print("      %-4d %-12.6g %-9s %-14s %-14s %-16s %-22s %-12s"
                  % (m, float(nu), "1e-%d" % k, mp.nstr(b/B0, 10), mp.nstr(1 - q['sigma'], 6), mp.nstr(q['eps']/(rho*E1), 10),
                     (mp.nstr(last, 10) if last is not None else "(m=2: (1-iv)/sqrt(rho) = %s)" % mp.nstr((1 - q['iv_ratio'])/mp.sqrt(rho), 8)),
                     mp.nstr(q['d'], 6)))
print("    strict inequalities still hold at C = 2 - 1e-4 and 2 - 1e-6: %s" % ("PASS" if below else "FAIL"))
ok = ok and below

# ------------------------------------------------------------------ (c)
print("(c) Lemma lem:even(iii): g_e/(1-C^2/4)^(m/2) - 1 at small C, for nu just below, at, and just above m(m+1)")
sharp = True
for m in (2, 5, 30, 60):
    for C in (F(1, 1000), F(1, 10)):
        row = []
        for dn in (F(-1, 100), F(0), F(1, 100)):
            nu = F(m*(m + 1)) + dn
            ev = lib.eval_B(m, nu, C, 1)
            z = mpf(C.numerator)**2/mpf(C.denominator)**2/4
            val = ev['ge']/(1 - z)**(mpf(m)/2) - 1
            row.append(val)
        sharp = sharp and row[0] > 0 and row[1] > 0 and (row[2] < 0 if C == F(1, 1000) else True)
        print("      m=%-3d C=%-6s  nu=m(m+1)-0.01: %-14s nu=m(m+1): %-14s nu=m(m+1)+0.01: %s"
              % (m, C, mp.nstr(row[0], 6), mp.nstr(row[1], 6), mp.nstr(row[2], 6)))
print("    inequality holds up to nu = m(m+1) and fails just above it at C = 0.001: %s" % ("PASS" if sharp else "FAIL"))
ok = ok and sharp

# ------------------------------------------------------------------ (d)
# second derivation of Step 2 (referee's own):  eta = -d b_e/d nu = C * int_0^C (4-t^2)^(-m-1/2) g_e(t)^2 dt / ((4-C^2)^(1/2-m) g_e(C)^2) > 0
print("(d) eta = -d b_e/d nu against the integral formula (30-digit quadrature)")
worst_d = mpf(0)
old_dps = mp.dps
for (m, nu, C) in ((2, F(1), F('1.3')), (3, F(-20), F('0.7')), (7, F(48), F('1.6')), (12, F(100), F('1.9')), (30, F(-900), F('0.4'))):
    eta = -lib.eval_B(m, nu, C, 2)['dbe']
    mp.dps = 40
    num = mpf(nu.numerator)/nu.denominator
    def ge(t):
        kap = mp.sqrt(mp.mpc(num))
        return mp.re(mp.hyp2f1((kap - m)/2, (-kap - m)/2, mpf(1)/2, t*t/4))
    Cm = mpf(C.numerator)/C.denominator
    integral = mp.quad(lambda t: (4 - t*t)**(-mpf(m) - mpf(1)/2)*ge(t)**2, mp.linspace(0, Cm, 9))
    rhs = Cm*integral/((4 - Cm*Cm)**(mpf(1)/2 - m)*ge(Cm)**2)
    worst_d = max(worst_d, abs(rhs/eta - 1))
    mp.dps = old_dps
good = worst_d < mpf(10)**(-25)
ok = ok and good
print("    largest relative difference %s  (%s)" % (mp.nstr(worst_d, 3), "PASS" if good else "FAIL"))

# ------------------------------------------------------------------ (e)
# nu much closer to m^2 than on the main grid: v = m^2 * 1e-20 and m^2 * 1e-30 (engine B, nu-differences with step 1e-50).
# After division by the right power of v the quantities have limits as v -> 0; all claims of Lemma lem:exponent are tested.
print("(e) nu extremely close to m^2 (v = m^2 * 1e-20, m^2 * 1e-30), all C of the grid")
bad = 0; cnt = 0
ext = {}
for m in (2, 3, 4, 10, 30, 60):
    for ee in (20, 30):
        nu = F(m*m)*(1 - F(1, 10**ee))
        for C in lib.C_GRID:
            q = lib.derived(m, nu, C, lib.eval_B(m, nu, C, 3, h=mpf(10)**(-50)))
            cnt += 1
            good_pt = (q['b_over_vz'] > 0 and q['i_upper'] < 1 and q['varpi2'] < 1 and q['eta_over_z'] > 0 and mpf(1)/2 < q['sigma'] < 1
                       and q['iii_ratio'] < 1 and 0 < q['iv_ratio'] < 1 and q['dsigma_dnu'] > 0 and 0 < q['d'] < 1
                       and q['rb2_ratio'] < 1 and q['f2_ratio'] < 1 and q['eps_over_varpi'] < 1)
            if not good_pt:
                bad += 1
                print("    VIOLATION m=%d v=m^2*1e-%d C=%s" % (m, ee, C))
            for key, val in (('max iii_ratio', q['iii_ratio']), ('max rb2_ratio', q['rb2_ratio']), ('max i_upper', q['i_upper']),
                             ('max iv_ratio', q['iv_ratio'])):
                if key not in ext or val > ext[key][0]:
                    ext[key] = (val, m, ee, C)
for key in sorted(ext):
    val, m, ee, C = ext[key]
    print("    %-14s %s   (1 - value = %s)   at m=%d, v=m^2*1e-%d, C=%s" % (key, mp.nstr(val, 12), mp.nstr(1 - val, 6), m, ee, float(C)))
good = bad == 0
ok = ok and good
print("    %d points, %d violations  (%s)" % (cnt, bad, "PASS" if good else "FAIL"))
print("%s   (%.1f s)" % ("ALL ENDPOINT CHECKS PASSED" if ok else "SOME ENDPOINT CHECKS FAILED", time.time() - t0))
