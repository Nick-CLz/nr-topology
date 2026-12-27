#!/usr/bin/env python3
"""R04-ode, part 2: validation of the two numerical engines of R04-ode_lib.py (NUMERICAL, 150 digits).

 (a) engine A (series of Lemma lem:even(i), exact nu-jets) against engine B (hyp2f1 + differences)
     at random and at extreme points: all quantities of Lemmas lem:even, lem:exponent, lem:bobe;
 (b) both engines against the polynomials g_k of Section 9.1 in exact rational arithmetic:
     beta_k = C g_k'/g_k equals b_e(.;k^2) (m-k even) or b_o(.;k^2) (m-k odd)   [Lemma lem:even(ii)];
 (c) the values at C -> 2:  b_e(C;nu) -> (m^2-nu)/(2m-1)  (not used in the paper's proof; consistency);
 (d) d = b_o - b_e by direct subtraction at 700 digits where d is as small as 1e-300;
 (e) the series of Lemma lem:even(i) satisfy eq:odeC, and b = C g'/g satisfies eq:riccati (derivatives by differences).

Run:  python3 code/referee/R04-ode_2_crosscheck.py        (about 15 s)
"""
import importlib.util, os, random, time
from fractions import Fraction
from math import factorial
from mpmath import mp, mpf

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r04lib", os.path.join(here, "R04-ode_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
F = Fraction
t0 = time.time()
ok = True

# ------------------------------------------------------------------ (a)
random.seed(20261227)
pts = []
for _ in range(110):
    m = random.choice([2, 2, 3, 3, 4, 5, 6, 7, 9, 12, 17, 23, 29, 30, 31, 44, 59, 60])
    r = random.random()
    if r < 0.4:
        nu = F(random.randint(-5*10**6, 10**6 - 1), 10**6)*m*m            # uniform in [-5 m^2, m^2)
    elif r < 0.7:
        nu = F(m*m)*(1 - F(1, 10**random.randint(1, 8))*F(random.randint(1, 9), 9))   # close to m^2
    else:
        nu = F((m - 1)**2) + F(random.randint(1, 10**6 - 1), 10**6)*(2*m - 1)          # between (m-1)^2 and m^2
    C = F(random.randint(1, 1989), 1000) if random.random() < 0.8 else F(random.choice([1, 2, 5, 1990, 1985]), 1000)
    pts.append((m, nu, C))
# extreme points (C = 1.999 is slow in engine A for small m: only a few)
pts += [(2, F(1), F('1.999')), (3, F(-45), F('1.999')), (60, F(-18000), F('1.999')), (60, F(3600)*(1 - F(1, 10**8)), F('1.999')),
        (30, F(899), F('1.999')), (2, F(4)*(1 - F(1, 10**8)), F('0.001')), (60, F(-18000), F('0.001')), (29, F(-4205), F('0.1'))]
NAMES = ['ge_over_bound', 'go_over_2s_cos', 'go_over_C', 'd', 'b_over_vz', 'i_upper', 'varpi2', 'eta_over_z', 'sigma', 'eps',
         'iii_ratio', 'iv_ratio', 'dsigma_dnu', 'rb2_ratio', 'f2_ratio', 'eps_over_varpi', 'f1_norm', 'f3_norm']
worst = {n: mpf(0) for n in NAMES}
for (m, nu, C) in pts:
    qa = lib.derived(m, nu, C, lib.eval_A(m, nu, C, 3))
    qb = lib.derived(m, nu, C, lib.eval_B(m, nu, C, 3))
    for n in NAMES:
        rel = abs(qa[n] - qb[n])/abs(qb[n])
        if rel > worst[n]:
            worst[n] = rel
print("(a) engine A against engine B at %d points; largest relative difference of each quantity:" % len(pts))
for n in NAMES:
    print("      %-16s %s" % (n, mp.nstr(worst[n], 3)))
wa = max(worst.values())
ok = ok and wa < mpf(10)**(-40)
print("    worst: %s   (%s: agreement to at least 40 digits; f1_norm and f3_norm are differences with heavy cancellation)"
      % (mp.nstr(wa, 3), "PASS" if wa < mpf(10)**(-40) else "FAIL"))

# ------------------------------------------------------------------ (b)
def gk_poly(m, k):
    """coefficients {power: gamma_{k,l}} of g_k."""
    return {m - 2*l - k: F(factorial(m), factorial(l)*factorial(l + k)*factorial(m - 2*l - k)) for l in range((m - k)//2 + 1)}
worst_b = mpf(0)
cnt = 0
for m in (2, 3, 4, 5, 8, 13, 29, 30, 60):
    for k in range(0, m + 1):
        if m > 13 and k not in (0, 1, 2, m//2, m//2 + 1, m - 3, m - 2, m - 1, m):
            continue
        co = gk_poly(m, k)
        for C in (F('0.001'), F('0.37'), F('1'), F('1.7'), F('1.99')):
            g = sum(c*C**j for j, c in co.items())
            dg = sum(c*j*C**(j - 1) for j, c in co.items() if j > 0)
            beta = C*dg/g                                     # exact rational
            beta = mpf(beta.numerator)/beta.denominator
            for eng in (lib.eval_A, lib.eval_B):
                ev = eng(m, F(k*k), C, 1)
                val = ev['be'] if (m - k) % 2 == 0 else ev['bo']
                err = abs(val - beta)
                worst_b = max(worst_b, err)
                cnt += 1
ok = ok and worst_b < mpf(10)**(-60)
print("(b) beta_k = C g_k'/g_k (exact) against b_e or b_o at nu=k^2: %d comparisons, largest absolute difference %s  (%s)"
      % (cnt, mp.nstr(worst_b, 3), "PASS" if worst_b < mpf(10)**(-60) else "FAIL"))

# ------------------------------------------------------------------ (c)
# referee's expansion at C = 2 (rho = 0), valid for m >= 2:  b_e = B0 + B1 rho + O(rho^(3/2)),
#   B0 = v/(2m-1),  B1 = v (2m-1-v)/((2m-3)(2m-1)^2)       (derived in R04-ode_1_symbolic.py, part H)
worst_c = mpf(0)
for m in (2, 3, 7, 30, 60):
    for nu in (F(-5*m*m), F(0), F(m*m, 2), F(m*m) - F(1, 10)):
        C = 2 - F(1, 10**10)
        ev = lib.eval_B(m, nu, C, 1)
        v = mpf(m*m) - mpf(nu.numerator)/nu.denominator
        Cm = mpf(C.numerator)/C.denominator
        rho = 4/Cm**2 - 1
        B0 = v/(2*m - 1)
        B1 = v*(2*m - 1 - v)/((2*m - 3)*(2*m - 1)**2)
        worst_c = max(worst_c, abs((ev['be'] - B0)/(rho*B1) - 1))
good = worst_c < mpf('0.001')
ok = ok and good
print("(c) at C = 2 - 1e-10: |(b_e - B0)/(rho B1) - 1| <= %s  with B0 = v/(2m-1), B1 = v(2m-1-v)/((2m-3)(2m-1)^2)  (%s)"
      % (mp.nstr(worst_c, 3), "PASS" if good else "FAIL"))

# ------------------------------------------------------------------ (d)
old = mp.dps
mp.dps = 700
print("(d) d = b_o - b_e by direct subtraction at 700 digits against C(1-C^2/4)^(m-1/2)/(g_e g_o):")
for (m, nu, C) in ((60, F(-18000), F('1.999')), (60, F(3600), F('1.999')), (52, F(2704), F('1.999')), (2, F(4), F('1.999'))):
    ev = lib.eval_B(m, nu, C, 1)
    Cm = mpf(C.numerator)/C.denominator
    z = Cm*Cm/4
    dform = Cm*(1 - z)**(mpf(m) - mpf(1)/2)/(ev['ge']*ev['go'])
    ddir = ev['bo'] - ev['be']
    good = ddir > 0 and abs(ddir/dform - 1) < mpf(10)**(-40)
    ok = ok and good
    print("      m=%d nu=%s C=%s: direct %s, formula %s, relative difference %s  (%s)"
          % (m, nu, C, mp.nstr(ddir, 15), mp.nstr(dform, 15), mp.nstr(abs(ddir/dform - 1), 3), "PASS" if good else "FAIL"))
mp.dps = old

# ------------------------------------------------------------------ (e)
# residual of eq:odeC and of eq:riccati, with the C-derivatives taken numerically (central differences, step 1e-40)
# from engine A (series) values -- a test of Lemma lem:even(i) that does not use the recurrence.
def g_series(m, nu, Cm, par):
    """plain mpmath summation of the series of Lemma lem:even(i) at a non-rational C (mpf)."""
    z = Cm*Cm/4
    t = mpf(1); tot = mpf(0); s_ = 0
    numf = mpf(nu.numerator)/nu.denominator
    while True:
        tot += t
        t = t*z*((m - par - 2*s_)**2 - numf)/((2*s_ + 1 + par)*(2*s_ + 2 + par))
        s_ += 1
        if s_ > m + 40 and abs(t) < mpf(10)**(-145)*abs(tot)*(1 - z):
            break
    return tot*(Cm if par else 1)
worst_e = mpf(0)
h = mpf(10)**(-40)
random.seed(7)
for _ in range(24):
    m = random.choice([2, 3, 5, 9, 17, 30, 60])
    nu = F(random.randint(-5*10**4, 10**4 + 90), 10**4)*m*m           # also a little above m^2
    Cm = mpf(random.randint(5, 180))/100
    vv = m*m - mpf(nu.numerator)/nu.denominator
    for par in (0, 1):
        g0 = g_series(m, nu, Cm, par); gp = g_series(m, nu, Cm + h, par); gm = g_series(m, nu, Cm - h, par)
        g1 = (gp - gm)/(2*h); g2 = (gp - 2*g0 + gm)/(h*h)
        res = (Cm*Cm - 4)*g2 + (1 - 2*m)*Cm*g1 + vv*g0
        size = abs((Cm*Cm - 4)*g2) + abs((1 - 2*m)*Cm*g1) + abs(vv*g0)
        worst_e = max(worst_e, abs(res)/size)
        # Riccati equation for b = C g'/g
        if g0 > 0:
            b = Cm*g1/g0
            bdot = Cm*(g1/g0 + Cm*g2/g0 - Cm*g1*g1/(g0*g0))
            rho = 4/(Cm*Cm) - 1
            r2 = rho*bdot - (vv - rho*b*b - (2*m - 1 - rho)*b)
            worst_e = max(worst_e, abs(r2)/(abs(rho*bdot) + abs(vv) + abs(rho*b*b) + abs((2*m - 1 - rho)*b)))
good = worst_e < mpf(10)**(-40)
ok = ok and good
print("(e) eq:odeC and eq:riccati for the series of Lemma lem:even(i), derivatives by differences: largest relative residual %s  (%s)"
      % (mp.nstr(worst_e, 3), "PASS" if good else "FAIL"))
print("%s   (%.1f s)" % ("ALL CROSS-CHECKS PASSED" if ok else "SOME CROSS-CHECKS FAILED", time.time() - t0))
