#!/usr/bin/env python3
"""N1-ode, part 3: numerical test of every inequality of step 7 (and of b > 0, eta > 0, g_e > 0, claim (e),
the two consequences) on grids and on random points.

usage:  python3 N1-ode_scan.py PART        PART in 1, ..., 13, or 1a, 1b, ..., 13a, 13b (grids for different ranges
                                           of m; a / b = even / odd entries of the list of v), R1, R2 (random),
                                           L1, L2, L3 (m = 1000, 3000, 10000 in the regime of the smallest margins:
                                           z = s/m^2 and z = s/m, nu = 0 and a few other values),
                                           Na, Nb (m = 500 with nu = -9 m^2, outside the range of the chain: the
                                           points at which a first version of this script, which did not compare
                                           two precisions at every point, had reported violations; a / b = even /
                                           odd entries of the list of C; about 2200 to 2700 digits are needed)

Accuracy.  EVERY point is evaluated twice, at a working precision P and at P + 30 + P/5 digits, and is accepted
only if all margins agree to a relative 1e-42 (relative to the margin itself, also where the margin is tiny);
otherwise P is doubled.  So every printed number is stable to more than 40 significant digits.
(For nu < 0 and large m the Frobenius basis at C = 2 is ill-conditioned; the loop then raises P automatically.)

Grid (level 0): up to 28 values of z = C^2/4 (C -> 0: z = 1e-30 ...; scaling regime z = s/m; C -> 2:
1-z = ... 1e-30) times up to 26 values of v (v/m^2 = 1e-30 ... 1 (nu = 0); nu < 0; v near 2m-1; nu = k^2).

Margins, all of which must be > 0 for 0 < C < 2 and v = m^2 - nu > 0:
  b      b/v                          eta    eta
  B1     1 - omega                    (omega = b sqrt(zeta/v))
  B2     1 - b (zeta + c0)/v          (c0 = (2m+1)/3)
  B3     1 - (zeta b^2 + m b)/v
  B4     1 - eps/omega
  i_lo   eps        i_hi  1 - eps     (1/2 < sigma < 1)
  ii     1 - eps (8m+4)/(3v)
  iii_lo v eps_v/eps                  iii_hi  1 - v eps_v/eps      (0 <= d sigma/d nu <= sigma(1-sigma)/v)
and for 0 < v <= m^2 (x^2 = nu/m^2, t = 1 - x^2), with sigma0 = sigma(C; nu = 0), mu_j = (sigma_j - t sigma0)/x^2
(for x = 0: mu_j = sigma0 + m^2 d sigma/d nu), U = sigma_j(1+t-sigma_j)/(1-x^2 sigma_j):
  mu_lo  (mu_j - sigma_j)/(U - sigma_j)        mu_hi   (U - mu_j)/(U - sigma_j)
  (the bounds for t sigma_j'/(2x) = v d sigma/d nu are identical with iii_lo, iii_hi)
Minima are printed for all v > 0 and separately for the range 0 < v <= m^2 (0 <= nu < m^2) used by the chain.
Claim (e):  1 - b(2m-1)/v > 0 for v >= 2m-1; and it is < 0 somewhere near C = 2 for v < 2m-1 (m >= 2).
"""
import importlib.util
import os
import random
import sys
import time
from mpmath import mp, mpf

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("n1lib", os.path.join(here, "N1-ode_lib.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

PART = sys.argv[1] if len(sys.argv) > 1 else "1"
t_start = time.time()

Z_SMALL = ['1e-30', '1e-12', '1e-6', '1e-3', '0.01', '0.05', '0.1', '0.2', '0.3', '0.4', '0.5']
Y_SMALL = ['0.45', '0.4', '0.3', '0.2', '0.1', '0.05', '0.01', '1e-3', '1e-4', '1e-6', '1e-12', '1e-30']
TAU = ['1e-30', '1e-12', '1e-6', '1e-3', '0.01', '0.05', '0.2', '0.4', '0.6', '0.75', '0.9', '0.99',
       '0.999999', '1', '1.0001', '2', '10']


def grid(level, m):
    """(list of (z or None, y or None), list of tau strings)"""
    if level == 0:
        zs, ys, taus = Z_SMALL, Y_SMALL, list(TAU)
    else:
        zs, ys = Z_SMALL[0:1] + Z_SMALL[2:], Y_SMALL[:-3] + Y_SMALL[-2:]
        taus = TAU[0:1] + TAU[2:]
    if m > 100:
        taus = [s for s in taus if s != '10']          # nu = -9 m^2 only for m <= 100 (bonus range)
    pts = [(mpf(s), None) for s in zs] + [(None, mpf(s)) for s in ys]
    # the regime z = s/m where the bounds are tightest for large m
    for sv in ('0.3', '1', '1.78', '3', '6'):
        zz = mpf(sv) / m
        if zz < mpf('0.5'):
            pts.append((zz, None))
    return pts, taus


LARGE = PART.startswith('L')      # large m, small z only: no allowance of 0.5 m digits (the loop raises P if needed)


def extreme_digits(z, y):
    ez = max(0.0, -float(mp.log10(z))) if z is not None else 0.0
    ey = max(0.0, -float(mp.log10(y))) if y is not None else 0.0
    return ez + ey


def digits_start(m, z, y, tau):
    et = max(0.0, -float(mp.log10(tau))) if tau < 1 else 0.0
    extra = 0.4 * m * (float(tau) - 1) if tau > 1 else 0.0
    base = 100 if LARGE else 60 + 0.5 * m
    return int(base + 3 * (extreme_digits(z, y) + et) + extra)


NAMES = ['b', 'eta', 'B1', 'B2', 'B3', 'B4', 'i_lo', 'i_hi', 'ii', 'iii_lo', 'iii_hi', 'mu_lo', 'mu_hi']
minmargin = {k: None for k in NAMES}
where = {k: None for k in NAMES}
minchain = {k: None for k in NAMES}      # the same, restricted to 0 < v <= m^2
wherechain = {k: None for k in NAMES}
viol = {k: 0 for k in NAMES}
count = {k: 0 for k in NAMES}
npoints = 0
nchain = 0
e_stats = dict(ge_pos=0, ge_viol=0, lt_groups=0, lt_groups_with_excess=0)
e_identity = []
max_disagree = mpf(0)
n_escalated = 0
max_dps_used = 0
ge_nonpos = 0

_sig0_cache = {}


def sigma0(m, z, y):
    """sigma and eps_v at nu = 0 (v = m^2), evaluated once per (m, z) at a generous precision and itself
    checked for stability"""
    key = (m, z, y)
    if key not in _sig0_cache:
        old = mp.dps
        P = digits_start(m, z, y, mpf(1)) + 80
        mp.dps = P
        q1 = L.quantities(m, mpf(m) ** 2, z=z, y=y)
        mp.dps = P + 60
        q2 = L.quantities(m, mpf(m) ** 2, z=z, y=y)
        # P = base + 80 + 3 (digits of z or of 1-z); base contains the allowance for cancellation in the
        # series, and eps_v loses up to 3 (digits of z or 1-z) more.  Required: sigma to 1e-110 times the size
        # of z resp. 1-z cubed (absolute), eps_v to a relative 1e-110; this is far more than the margins need.
        ext = int(3 * extreme_digits(z, y))
        assert abs(q1['sigma'] - q2['sigma']) < mpf(10) ** (-(110 + ext)) and \
            abs(q1['eps_v'] - q2['eps_v']) < mpf(10) ** (-110) * abs(q2['eps_v']), "sigma0 not stable"
        _sig0_cache[key] = (q2['sigma'], q2['eps_v'])
        mp.dps = old
    return _sig0_cache[key]


def margins(m, v, z, y):
    q = L.quantities(m, v, z=z, y=y)
    zeta, b, eta, eps, eps_v, om = q['zeta'], q['b'], q['eta'], q['eps'], q['eps_v'], q['omega']
    c0 = mpf(2 * m + 1) / 3
    M = {
        'b': b / v, 'eta': eta,
        'B1': 1 - om,
        'B2': 1 - b * (zeta + c0) / v,
        'B3': 1 - (zeta * b * b + m * b) / v,
        'B4': 1 - eps / om,
        'i_lo': eps, 'i_hi': 1 - eps,
        'ii': 1 - eps * (8 * m + 4) / (3 * v),
        'iii_lo': v * eps_v / eps, 'iii_hi': 1 - v * eps_v / eps,
    }
    m2 = mpf(m) ** 2
    if v <= m2:
        s0, epsv0 = sigma0(m, z, y)
        sig = q['sigma']
        t = v / m2
        x2 = 1 - t
        if x2 > 0:
            mu = (sig - t * s0) / x2
        else:
            mu = s0 + m2 * s0 * s0 * epsv0          # limit x -> 0: sigma(0) + m^2 d sigma/d nu
        upper = sig * (1 + t - sig) / (1 - x2 * sig)
        width = upper - sig
        M['mu_lo'] = (mu - sig) / width
        M['mu_hi'] = (upper - mu) / width
    # claim (e).  At v = 2m-1 exactly, g_o = C and 1 - b_e = b_o - b_e = C W/(g_e g_o) = (1-z)^(m-1/2)/g_e,
    # which is far below any working precision near C = 2; use this identity there (it is compared with the
    # directly computed value where that is resolvable).
    direct = 1 - b * (2 * m - 1) / v
    if v == 2 * m - 1:
        e_margin = q['y'] ** (m - mpf(1) / 2) / q['F']
        if abs(e_margin) > mpf(10) ** (-30):
            e_identity.append(abs(direct - e_margin) / abs(e_margin))
    else:
        e_margin = direct
        M['_e'] = e_margin                            # included in the stability test
    return M, q, e_margin


def stable_margins(m, v, z, y, P):
    """evaluate at P and at P + 30 + P/5 digits until all margins agree to 1e-42 (relative)"""
    global max_disagree, n_escalated, max_dps_used
    tol = mpf(10) ** (-42)
    while True:
        try:
            mp.dps = P
            M1, q1, e1 = margins(m, v, z, y)
            mp.dps = P + 30 + P // 5
            M2, q2, e2 = margins(m, v, z, y)
            worst = mpf(0)
            for k in M2:
                d = abs(M1[k] - M2[k])
                if d != 0:
                    worst = max(worst, d / abs(M2[k]))
            good = worst < tol
        except ZeroDivisionError:
            good = False
        if good:
            max_disagree = max(max_disagree, worst)
            max_dps_used = max(max_dps_used, mp.dps)
            return M2, q2, e2
        n_escalated += 1
        P = 2 * P
        if P > 40000:
            raise RuntimeError("no stable evaluation at m=%d" % m)


def record(name, val, loc, chain=False):
    count[name] += 1
    if not (val > 0):
        viol[name] += 1
    if minmargin[name] is None or val < minmargin[name]:
        minmargin[name] = val
        where[name] = loc
    if chain and (minchain[name] is None or val < minchain[name]):
        minchain[name] = val
        wherechain[name] = loc


def do_point(m, v, tau, z, y, zdesc=""):
    global npoints, nchain, ge_nonpos
    P = digits_start(m, z, y, tau)
    M, q, e_margin = stable_margins(m, v, z, y, P)
    loc = "m=%d %s v/m^2=%s" % (m, zdesc, mp.nstr(tau, 8))
    in_chain = (v <= mpf(m) ** 2)
    for k in M:
        if k != '_e':
            record(k, M[k], loc, in_chain)
    if not (q['F'] > 0):
        ge_nonpos += 1
    npoints += 1
    nchain += 1 if in_chain else 0
    return e_margin


def run_grid(ms, level, half=None):
    for m in ms:
        pts, taus = grid(level, m)
        m2 = mpf(m) ** 2
        vlist = [(mpf(s), None) for s in taus]
        # special values of v: around 2m-1 (claim (e)), v = 1, nu = 1, 4, (m-2)^2
        specials = [mpf(2 * m - 1) * (1 - mpf('1e-6')), mpf(2 * m - 1), mpf(2 * m - 1) * (1 + mpf('1e-6')),
                    mpf(2 * m - 1) / 2, mpf(2 * m - 1) * 2, mpf(1), m2 - 1, m2 - 4,
                    m2 - (m - 2) ** 2 if m >= 3 else None]
        for sv in specials:
            if sv is not None and sv > 0:
                vlist.append((sv / m2, sv))
        if half is not None:
            vlist = vlist[half::2]
        for tau, vexact in vlist:
            v = vexact if vexact is not None else tau * m2
            e_margins = []
            for (z, y) in pts:
                zdesc = ("z=%s" % mp.nstr(z, 5)) if z is not None else ("1-z=%s" % mp.nstr(y, 5))
                e_margins.append(do_point(m, v, tau, z, y, zdesc=zdesc))
            if v >= 2 * m - 1:
                for em in e_margins:
                    if em > 0:
                        e_stats['ge_pos'] += 1
                    else:
                        e_stats['ge_viol'] += 1
            else:
                e_stats['lt_groups'] += 1
                if any(em < 0 for em in e_margins):
                    e_stats['lt_groups_with_excess'] += 1


def run_large(m):
    m2 = mpf(m) ** 2
    pts = [(mpf(sv) / m2, None) for sv in ('0.5', '2', '5', '10', '20', '40', '100', '400')] + \
          [(mpf(sv) / m, None) for sv in ('0.3', '1', '1.78', '3', '6')]
    vlist = [(mpf(1), m2), (mpf('0.9'), None), (mpf('0.5'), None), (mpf('0.1'), None), (mpf('1e-3'), None),
             (mpf(2 * m - 1) / m2, mpf(2 * m - 1)), (1 / m2, mpf(1))]
    for tau, vexact in vlist:
        v = vexact if vexact is not None else tau * m2
        for (z, y) in pts:
            do_point(m, v, tau, z, y, zdesc="z=%s (m^2 z=%s)" % (mp.nstr(z, 5), mp.nstr(z * m2, 5)))


def run_negative(m, half):
    """nu = -9 m^2 (v = 10 m^2) on the z-grid of level 1"""
    pts, _ = grid(1, m)
    pts = pts[half::2]
    tau = mpf(10)
    v = tau * mpf(m) ** 2
    for (z, y) in pts:
        zdesc = ("z=%s" % mp.nstr(z, 5)) if z is not None else ("1-z=%s" % mp.nstr(y, 5))
        do_point(m, v, tau, z, y, zdesc=zdesc)


def run_random(seed, n, mmax, heavy):
    rng = random.Random(seed)
    for i in range(n):
        if heavy:
            m = rng.choice([150, 200, 256, 333, 400, 450, 499, 500])
        else:
            m = rng.randint(2, mmax)
        # C uniform in (0,2), or close to 0, or close to 2, or in the scaling regime C^2/4 = s/m
        r = rng.random()
        if r < 0.4:
            Cm = mpf(rng.uniform(0.0, 2.0))
        elif r < 0.6:
            Cm = mpf(10) ** (-rng.uniform(0, 8))
        elif r < 0.8:
            Cm = 2 - mpf(10) ** (-rng.uniform(0, 8))
        else:
            Cm = 2 * mp.sqrt(mpf(rng.uniform(0.05, 8.0)) / m)
            if Cm >= 2:
                Cm = mpf(rng.uniform(0.0, 2.0))
        mp.dps = 80
        z = Cm * Cm / 4
        y = 1 - z
        # v uniform in (0, m^2], or v -> 0, or nu -> 0, or v of the order m
        r = rng.random()
        if r < 0.4:
            tau = mpf(rng.uniform(0.0, 1.0))
        elif r < 0.6:
            tau = mpf(10) ** (-rng.uniform(0, 10))
        elif r < 0.8:
            tau = 1 - mpf(10) ** (-rng.uniform(0, 10))
        else:
            tau = mpf(rng.uniform(0.1, 6.0)) / m
            if tau > 1:
                tau = mpf(rng.uniform(0.0, 1.0))
        v = tau * mpf(m) ** 2
        if z <= 0.5:
            do_point(m, v, tau, z, None, zdesc="C=%s" % mp.nstr(Cm, 12))
        else:
            do_point(m, v, tau, None, y, zdesc="C=%s" % mp.nstr(Cm, 12))


PARTS = {
    '1': ([2, 3, 4, 5], 0),
    '2': ([6, 7, 8, 9], 0),
    '3': ([10, 12, 14, 17], 0),
    '4': ([20, 24, 28], 0),
    '5': ([29, 30, 31], 0),
    '6': ([36, 45, 60], 0),
    '7': ([61, 80], 0),
    '8': ([100, 101], 1),
    '9': ([150, 200], 1),
    '10': ([255, 300], 1),
    '11': ([400], 1),
    '12': ([499], 1),
    '13': ([500], 1),
}
HALF = None
if PART[-1] in 'ab' and PART[:-1] in PARTS:
    HALF = 'ab'.index(PART[-1])
    PARTKEY = PART[:-1]
else:
    PARTKEY = PART
if PARTKEY in PARTS:
    ms, level = PARTS[PARTKEY]
    run_grid(ms, level, HALF)
    desc = "grid, m in %s, grid level %d%s" % (ms, level, "" if HALF is None else ", %s half of the v-list" % ("even", "odd")[HALF])
elif PART in ('L1', 'L2', 'L3'):
    mL = {'L1': 1000, 'L2': 3000, 'L3': 10000}[PART]
    run_large(mL)
    desc = "m = %d, z = s/m^2 (s = 0.5 ... 400) and z = s/m (s = 0.3 ... 6), v/m^2 in {1, 0.9, 0.5, 0.1, 1e-3}, v = 2m-1, v = 1" % mL
elif PART in ('Na', 'Nb'):
    run_negative(500, 'ab'.index(PART[-1]))
    desc = "m = 500, nu = -9 m^2 (v = 10 m^2), z-grid of level 1, %s entries" % ("even", "odd")['ab'.index(PART[-1])]
elif PART == 'R1':
    run_random(20261226, 700, 120, False)
    desc = "700 random points, m in 2..120"
elif PART == 'R2':
    run_random(1226, 150, 500, True)
    desc = "150 random points, m in {150, 200, 256, 333, 400, 450, 499, 500}"
else:
    raise SystemExit("unknown part")

mp.dps = 30
print("N1-ode_scan part %s: %s" % (PART, desc))
print("points: %d (of these %d with 0 < v <= m^2)    g_e <= 0 at %d points" % (npoints, nchain, ge_nonpos))
print("%-7s %7s %5s  %-13s %-40s | %-13s %s" % ("margin", "checked", "viol", "min, all v>0", "at", "min, v<=m^2", "at"))
total_viol = 0
for k in NAMES:
    total_viol += viol[k]
    print("%-7s %7d %5d  %-13s %-40s | %-13s %s" % (
        k, count[k], viol[k], mp.nstr(minmargin[k], 6) if minmargin[k] is not None else "-", where[k],
        mp.nstr(minchain[k], 6) if minchain[k] is not None else "-", wherechain[k]))
print("accuracy: every point evaluated at two precisions; largest relative disagreement of an accepted margin: %s; "
      "precision was doubled %d times; largest precision used: %d digits" % (mp.nstr(max_disagree, 3), n_escalated, max_dps_used))
if PARTKEY in PARTS:
    if e_identity:
        print("claim (e) at v = 2m-1: identity 1 - b_e = (1-z)^(m-1/2)/g_e, max rel. deviation %s (%d points)"
              % (mp.nstr(max(e_identity), 3), len(e_identity)))
    print("claim (e): v >= 2m-1: b < v/(2m-1) at %d points, violated at %d;  v < 2m-1: %d (m,v) groups, "
          "b > v/(2m-1) somewhere in the grid for %d of them" % (e_stats['ge_pos'], e_stats['ge_viol'],
                                                                  e_stats['lt_groups'], e_stats['lt_groups_with_excess']))
print("RESULT part %s: %s   (%.1f s)" % (PART, "NO VIOLATION" if (total_viol == 0 and ge_nonpos == 0 and e_stats['ge_viol'] == 0)
                                         else "VIOLATIONS FOUND", time.time() - t_start))
