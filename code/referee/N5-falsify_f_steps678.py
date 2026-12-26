"""N5-falsify_f_steps678.py -- numerical tests of the intermediate statements of steps 6, 7, 8 of the chain.

usage: python3 N5-falsify_f_steps678.py m [seed] [part]        part in {7, 6, 8, all}

Notation of the handoff: 0 < C < 2, zeta = 4/C^2 - 1, v = m^2 - nu, b = b_e(C;nu) (even solution),
  sigma = -(m^2-nu) d/dnu log b,  eps = 1/sigma - 1,  dot = C d/dC.
Part 7 (ODE lemma), at random and extreme points (C, nu), 0 < nu < m^2 (b and its first two nu-derivatives from
the differentiated power series, 512-bit fixed point, then 60-digit arithmetic):
  (R)   zeta*dot b = v - zeta b^2 - (2m-1-zeta) b          (dot b by central differences in log C)
  (i)   1/2 < sigma < 1        (ii) eps < 3v/(8m+4)        (iii) 0 <= d sigma/d nu <= sigma(1-sigma)/v
  B1    b < sqrt(v/zeta)       B2   b < v/(zeta + (2m+1)/3)
  B3    v - zeta b^2 - m b > 0 B4   eps < b sqrt(zeta/v)
  and   b_e <= v/(2m-1) for v >= 2m-1 (remark in the handoff; fails for v < 2m-1).
Part 6 (the computation), for tuples (zeta_1..zeta_J) of values below 2 and factors 1 - x^2:
  omega = (1-ax) prod A_j,  G = -omega' - lambda x omega,  lambda = 2 sigma(0),
  claim  G' = -(2xA/t) Psi,  Psi = a sigma + x mu U - 2xD (sigma + t sigma'/(2x))     (checked by central differences),
  the consequences of step 7:  sigma_j <= mu_j <= sigma_j(1+t-sigma_j)/(1-x^2 sigma_j),  0 <= t sigma_j'/(2x) <= sigma_j(1-sigma_j),
  and the sign Psi > 0 (minimum of Psi/sigma).
Part 8 (elementary inequality): with theta_m = (8m+4)/(3m^2), sigma_j in [max(1/2, theta_m/(theta_m+t)), 1], J >= 2:
  Phi := a sigma + x min(sigma U, mu* U) - 2xD q > 0,  q = sum sigma_j(2-sigma_j),  mu* = sum sigma_j(1+t-sigma_j)/(1-x^2 sigma_j).
  Minimum of Phi/sigma over x (grid) and sigma_j (grid for J = 2; corners, equal entries and random points for J <= 8).
"""
import importlib
import math
import os
import random
import sys
import time
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
L = importlib.import_module("N5-falsify_lib")
import numpy as np
import mpmath as mp

m = int(sys.argv[1]) if len(sys.argv) > 1 else 29
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
part = sys.argv[3] if len(sys.argv) > 3 else 'all'
n = m + 1
a = m / n
rng = random.Random(13000 * m + seed)
t_start = time.time()
mp.mp.dps = 60
PREC = 512
TOL = 240 if m >= 20 else 150


def rat(x, bits=48):
    e = bits - int(math.floor(math.log2(x)))
    if e < 0:
        e = 0
    return Fraction(max(1, round(x * (1 << e))), 1 << e)


def quantities(C, nu):
    """b, sigma, dsigma/dnu at (C, nu) (Fractions), as mpf"""
    z = C * C / 4
    b, b1, b2, g = L.be_mp(m, nu, z, prec=PREC, nder=2, tol_bits=TOL)
    v = m * m - L.frac_to_mp(Fraction(nu))
    sigma = -v * b1 / b
    dsig = b1 / b - v * b2 / b + v * b1 ** 2 / b ** 2
    return b, sigma, dsig, v


# ================================ part 7 =========================================================
if part in ('7', 'all'):
    pts = []
    Cext = [1e-4, 1e-2, 0.1, 0.745, 1.0, 1.5, 1.9, 1.99, 1.9999, 1.999999] + [u / m for u in (0.5, 1, 2, 3.5, 5, 7, 10, 20)]
    Cext = [c for c in Cext if c < 2]
    xext = [1e-6, 1e-3, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99, 0.9999, 0.999999]
    for c in Cext:
        for x in xext:
            pts.append((rat(c), Fraction(m * m) * rat(x) ** 2))
    # v of size O(1), O(m) (where b <= v/(2m-1) is delicate)
    for c in Cext:
        for vv in (0.01, 0.5, 1.0, m / 2.0, 2.0 * m - 1.5, 2.0 * m - 1.0, 2.0 * m, 5.0 * m):
            if vv < m * m:
                pts.append((rat(c), Fraction(m * m) - rat(vv)))
    nrand = 500 if m <= 45 else 200
    for _ in range(nrand):
        c = rng.uniform(0.01, 1.999) if rng.random() < 0.6 else math.exp(rng.uniform(math.log(1e-3), math.log(1.999)))
        x = rng.random() ** rng.choice([0.5, 1, 2])
        pts.append((rat(c), Fraction(m * m) * rat(max(x, 1e-9)) ** 2))
    st = dict(min_sig=mp.inf, max_sig=-mp.inf, max_ii=-mp.inf, min_iii=mp.inf, max_iii=-mp.inf,
              max_B1=-mp.inf, max_B2=-mp.inf, min_B3=mp.inf, max_B4=-mp.inf, max_LV=-mp.inf, max_LV_small=-mp.inf, max_R=mp.mpf(0))
    arg = {}
    viol = []
    c0 = mp.mpf(2 * m + 1) / 3
    npts = 0
    for (C, nu) in pts:
        if nu <= 0 or nu >= m * m:
            continue
        npts += 1
        b, sigma, dsig, v = quantities(C, nu)
        Cm = L.frac_to_mp(C)
        zeta = 4 / Cm ** 2 - 1
        eps = 1 / sigma - 1
        vals = dict(
            min_sig=sigma - mp.mpf(1) / 2, max_sig=sigma - 1,
            max_ii=eps / (3 * v / (8 * m + 4)),
            min_iii=dsig * v / (sigma * (1 - sigma)), max_iii=dsig * v / (sigma * (1 - sigma)),
            max_B1=b / mp.sqrt(v / zeta), max_B2=b * (zeta + c0) / v,
            min_B3=(v - zeta * b * b - m * b) / v, max_B4=eps / (b * mp.sqrt(zeta / v)))
        for key, val in vals.items():
            if key.startswith('min'):
                if val < st[key]:
                    st[key] = val
                    arg[key] = (float(C), float(nu))
            else:
                if val > st[key]:
                    st[key] = val
                    arg[key] = (float(C), float(nu))
        lv = b * (2 * m - 1) / v
        if v >= 2 * m - 1:
            if lv > st['max_LV']:
                st['max_LV'] = lv
                arg['max_LV'] = (float(C), float(nu))
        else:
            if lv > st['max_LV_small']:
                st['max_LV_small'] = lv
                arg['max_LV_small'] = (float(C), float(nu))
        ok = (sigma > mp.mpf(1) / 2 and sigma < 1 and vals['max_ii'] < 1 and 0 <= vals['min_iii'] <= 1 + mp.mpf(10) ** (-30)
              and vals['max_B1'] < 1 and vals['max_B2'] < 1 and vals['min_B3'] > 0 and vals['max_B4'] < 1)
        if not ok:
            viol.append((float(C), float(nu), mp.nstr(sigma, 12), mp.nstr(vals['max_ii'], 8), mp.nstr(vals['min_iii'], 12),
                         mp.nstr(vals['max_B1'], 8), mp.nstr(vals['max_B2'], 8), mp.nstr(vals['min_B3'], 8), mp.nstr(vals['max_B4'], 8)))
    # Riccati equation by central differences (40 points)
    for (C, nu) in pts[::max(1, len(pts) // 40)]:
        if nu <= 0 or nu >= m * m or C > Fraction(1999, 1000):
            continue
        h = Fraction(1, 10 ** 12)
        bp, _ = L.be_mp(m, nu, (C * (1 + h)) ** 2 / 4, prec=PREC, tol_bits=TOL)
        bm, _ = L.be_mp(m, nu, (C * (1 - h)) ** 2 / 4, prec=PREC, tol_bits=TOL)
        b0, _ = L.be_mp(m, nu, C * C / 4, prec=PREC, tol_bits=TOL)
        hm = L.frac_to_mp(h)
        bdot = (bp - bm) / (mp.log(1 + hm) - mp.log(1 - hm))
        Cm = L.frac_to_mp(C)
        zeta = 4 / Cm ** 2 - 1
        v = m * m - L.frac_to_mp(nu)
        res = zeta * bdot - (v - zeta * b0 ** 2 - (2 * m - 1 - zeta) * b0)
        st['max_R'] = max(st['max_R'], abs(res) / (v + (2 * m - 1 + zeta) * b0))
    print("m = %d, part 7: %d points (C, nu) with 0 < C < 2, 0 < nu < m^2  (%.1f s)" % (m, npts, time.time() - t_start))
    print("  Riccati equation (R), relative residual (central differences, step 1e-12): %s" % mp.nstr(st['max_R'], 3))
    print("  (i)   min (sigma - 1/2) = %s at %s ;  max (sigma - 1) = %s at %s      [must be > 0 resp. < 0]"
          % (mp.nstr(st['min_sig'], 6), arg['min_sig'], mp.nstr(st['max_sig'], 6), arg['max_sig']))
    print("  (ii)  max eps/(3v/(8m+4)) = %s at %s      [must be < 1]" % (mp.nstr(st['max_ii'], 8), arg['max_ii']))
    print("  (iii) v (d sigma/d nu)/(sigma(1-sigma)): min %s (at %s), 1 - max = %s (at %s)      [must be in [0, 1]]"
          % (mp.nstr(st['min_iii'], 10), arg['min_iii'], mp.nstr(1 - st['max_iii'], 5), arg['max_iii']))
    print("  B1    max b/sqrt(v/zeta) = %s at %s      [< 1]" % (mp.nstr(st['max_B1'], 8), arg['max_B1']))
    print("  B2    1 - max b (zeta + c0)/v = %s at %s      [> 0; the bound is sharp to first order as C -> 0]" % (mp.nstr(1 - st['max_B2'], 5), arg['max_B2']))
    print("  B3    min (v - zeta b^2 - m b)/v = %s at %s      [> 0]" % (mp.nstr(st['min_B3'], 8), arg['min_B3']))
    print("  B4    max eps/(b sqrt(zeta/v)) = %s at %s      [< 1]" % (mp.nstr(st['max_B4'], 8), arg['max_B4']))
    print("  remark: 1 - max b (2m-1)/v = %s for v >= 2m-1 (at %s) [>= 0 claimed];  max b (2m-1)/v = %s for v < 2m-1 (at %s) [no claim]"
          % (mp.nstr(1 - st['max_LV'], 5), arg.get('max_LV'), mp.nstr(st['max_LV_small'], 8), arg.get('max_LV_small')))
    print("  violations: %d" % len(viol))
    for vv in viol[:10]:
        print("   VIOLATION (C, nu, sigma, ii, iii, B1, B2, B3, B4):", vv)

# ================================ part 6 =========================================================
if part in ('6', 'all'):
    t6 = time.time()
    xs = np.concatenate([[1e-4, 1e-3, 0.005], np.linspace(0.01, 0.99, 99), [0.995, 0.999, 0.9999]])
    poolC = [1e-3, 0.05, 0.2, 0.745, 1.3, 1.9, 1.99999, 1.0 / m, 2.0 / m, 3.5 / m, 5.0 / m, 7.0 / m, 10.0 / m, 15.0 / m,
             2.0 / math.sqrt(m), 5.0 / math.sqrt(m)] + [rng.uniform(0.02, 1.98) for _ in range(8 if m <= 45 else 2)]
    poolC = [rat(c) for c in poolC if c < 2]
    NPL = len(poolC)
    A = np.empty((NPL + 1, len(xs)))
    SG = np.empty((NPL + 1, len(xs)))
    DS = np.empty((NPL + 1, len(xs)))        # t sigma'/(2x) = v dsigma/dnu
    MU = np.empty((NPL + 1, len(xs)))
    S0 = np.empty(NPL + 1)
    mm = Fraction(m * m)
    theta_m = mp.mpf(8 * m + 4) / (3 * m * m)
    # the consequences of step 7 are tested with 60 digits (in double precision mu_j = sigma_j(0) + (sigma_j - sigma_j(0))/x^2
    # loses all digits for small x)
    c1 = c2 = c3 = c4 = c5 = mp.inf
    for i, C in enumerate(poolC):
        b0, s0, ds0, v0 = quantities(C, Fraction(0))
        S0[i] = float(s0)
        for j, x in enumerate(xs):
            xf = Fraction(float(x))
            nu = mm * xf * xf
            b, sg, ds, v = quantities(C, nu)
            xm = L.frac_to_mp(xf)
            tm = 1 - xm * xm
            mu_ = s0 + (sg - s0) / (xm * xm)
            upper = sg * (1 + tm - sg) / (1 - xm * xm * sg)
            c1 = min(c1, mu_ - sg)
            c2 = min(c2, upper - mu_)
            c3 = min(c3, ds * v)
            c4 = min(c4, sg * (1 - sg) - ds * v)
            c5 = min(c5, sg - max(mp.mpf(1) / 2, theta_m / (theta_m + tm)))
            A[i, j] = float(b / b0)
            SG[i, j] = float(sg)
            DS[i, j] = float(ds * v)
            MU[i, j] = float(mu_)
    A[NPL] = 1 - xs * xs
    SG[NPL] = 1.0
    DS[NPL] = 0.0
    MU[NPL] = 1.0
    S0[NPL] = 1.0
    t = 1 - xs * xs
    D = (1 - a * xs) / t
    up = SG * (1 + t[None, :] - SG) / (1 - (xs * xs)[None, :] * SG)
    c1, c2, c3, c4, c5 = [float(c) for c in (c1, c2, c3, c4, c5)]
    print("m = %d, part 6: %d values of zeta < 2, %d values of x  (%.1f s)" % (m, NPL, len(xs), time.time() - t6))
    print("  consequences of step 7 on the pool (60 digits): min(mu_j - sigma_j) = %.3e, min(upper bound - mu_j) = %.3e, min t sigma_j'/(2x) = %.3e,"
          % (c1, c2, c3))
    print("      min(sigma_j(1-sigma_j) - t sigma_j'/(2x)) = %.3e, min(sigma_j - max(1/2, theta_m/(theta_m+t))) = %.3e   [all must be >= 0]" % (c4, c5))
    best = {}
    cnt = 0
    for J in (2, 4, 6):
        tuples = []
        for i in range(NPL):
            tuples.append([i] * J)
            for nB in range(1, J):
                tuples.append([NPL] * nB + [i] * (J - nB))
        for _ in range(3000):
            nB = rng.randrange(0, J)
            tuples.append([NPL] * nB + [rng.randrange(NPL) for _ in range(J - nB)])
        tuples = np.array(tuples)
        cnt += len(tuples)
        sig = SG[tuples].sum(axis=1)
        mu = MU[tuples].sum(axis=1)
        ds = DS[tuples].sum(axis=1)
        U = 2 * a * xs[None, :] - 1 + 2 * (xs * xs * D)[None, :] * sig
        Psi = a * sig + xs[None, :] * mu * U - 2 * (xs * D)[None, :] * (sig + ds)
        # the lower bound of step 8 at the true sigma_j
        qq = (SG[tuples] * (2 - SG[tuples])).sum(axis=1)
        mustar = up[tuples].sum(axis=1)
        Phi = a * sig + xs[None, :] * np.minimum(sig * U, mustar * U) - 2 * (xs * D)[None, :] * qq
        r = Psi / sig
        i, j = np.unravel_index(int(np.argmin(r)), r.shape)
        best[J] = (float(r[i, j]), tuples[i].copy(), float(xs[j]), float((Phi / sig).min()), float((Psi - Phi).min()))
    print("  %d tuples (J = 2, 4, 6; all equal, with factors 1 - x^2, random):" % cnt)
    for J in (2, 4, 6):
        r, tup, x, phimin, gap = best[J]
        print("    J=%d: min Psi/sigma = %.4f at zeta = (%s), x = %.4f ;  min Phi/sigma (bound of step 8 at the true sigma_j) = %.4f ;  min (Psi - Phi) = %.3e [>= 0]"
              % (J, r, ", ".join("1-x^2" if i == NPL else "%.5g" % float(poolC[i]) for i in tup), x, phimin, gap))
    # the identity G' = -(2xA/t) Psi by central differences, J = 2, a few tuples and points
    worst = 0.0
    hstep = 1e-6
    for trial in range(6):
        i1, i2 = rng.randrange(NPL), rng.randrange(NPL)
        j = rng.randrange(5, len(xs) - 5)
        x = float(xs[j])

        def Gval(xx):
            xf = Fraction(float(xx))
            nu = mm * xf * xf
            tot = 1.0
            sg = 0.0
            for ii in (i1, i2):
                C = poolC[ii]
                b, s_, d_, v_ = quantities(C, nu)
                b0, s0_, d0_, v0_ = quantities(C, Fraction(0))
                tot *= float(b / b0)
                sg += float(s_)
            lam = 2 * (S0[i1] + S0[i2])
            tt = 1 - xx * xx
            return tot * (a + 2 * xx * (1 - a * xx) / tt * sg - lam * xx * (1 - a * xx))
        dG = (Gval(x + hstep) - Gval(x - hstep)) / (2 * hstep)
        sig = SG[i1, j] + SG[i2, j]
        mu = MU[i1, j] + MU[i2, j]
        ds = DS[i1, j] + DS[i2, j]
        U = 2 * a * x - 1 + 2 * x * x * D[j] * sig
        Psi = a * sig + x * mu * U - 2 * x * D[j] * (sig + ds)
        pred = -(2 * x * A[i1, j] * A[i2, j] / t[j]) * Psi
        worst = max(worst, abs(dG - pred) / max(abs(pred), 1e-300))
    print("  identity G' = -(2xA/t) Psi (J = 2, 6 random cases, central differences with step 1e-6): max relative deviation %.2e" % worst)

# ================================ part 8 =========================================================
if part in ('8', 'all'):
    t8 = time.time()
    theta_m = (8 * m + 4) / (3 * m * m)
    xs = np.concatenate([np.linspace(1e-4, 0.9, 901), 1 - np.exp(np.linspace(math.log(0.1), math.log(1e-9), 1200))])
    t = 1 - xs * xs
    D = (1 - a * xs) / t
    smin = np.maximum(0.5, theta_m / (theta_m + t))

    def Phi_over_sigma(S):
        """S: array (K, J, X) of sigma_j values; returns Phi/sigma (K, X)"""
        sig = S.sum(axis=1)
        q = (S * (2 - S)).sum(axis=1)
        mustar = (S * (1 + t - S) / (1 - xs * xs * S)).sum(axis=1)
        U = 2 * a * xs - 1 + 2 * xs * xs * D * sig
        Phi = a * sig + xs * np.minimum(sig * U, mustar * U) - 2 * xs * D * q
        return Phi / sig
    res8 = {}
    # J = 2: full grid of (s1, s2) in units of the admissible interval [smin(x), 1]
    lam_grid = np.linspace(0, 1, 41)
    best = (np.inf, None)
    for l1 in lam_grid:
        S1 = smin + l1 * (1 - smin)
        S = np.stack([np.broadcast_to(S1, (len(lam_grid), len(xs))), smin[None, :] + lam_grid[:, None] * (1 - smin)[None, :]], axis=1)
        r = Phi_over_sigma(S)
        i, j = np.unravel_index(int(np.argmin(r)), r.shape)
        if r[i, j] < best[0]:
            best = (float(r[i, j]), (float(l1), float(lam_grid[i]), float(xs[j]), float(S1[j]), float(S[i, 1, j])))
    res8[2] = best
    nprng = np.random.default_rng(seed + 17 * m)
    for J in (3, 4, 5, 6, 8, 12, 40):
        best = (np.inf, None)
        # corners with k entries at the lower end, equal entries, random
        for kk in range(J + 1):
            lam = np.array([0.0] * kk + [1.0] * (J - kk))
            S = (smin[None, :] + lam[:, None] * (1 - smin)[None, :])[None, :, :]
            r = Phi_over_sigma(S)
            j = int(np.argmin(r))
            if r[0, j] < best[0]:
                best = (float(r[0, j]), ("corner with %d entries at the lower end" % kk, float(xs[j])))
        for l1 in np.linspace(0, 1, 21):
            S = (smin + l1 * (1 - smin))[None, None, :] * np.ones((1, J, 1))
            r = Phi_over_sigma(S)
            j = int(np.argmin(r))
            if r[0, j] < best[0]:
                best = (float(r[0, j]), ("all equal, position %.2f in the interval" % l1, float(xs[j])))
        lam = nprng.random((400, J, 1)) ** nprng.choice([0.5, 1, 3], size=(400, 1, 1))
        S = smin[None, None, :] + lam * (1 - smin)[None, None, :]
        r = Phi_over_sigma(S)
        i, j = np.unravel_index(int(np.argmin(r)), r.shape)
        if r[i, j] < best[0]:
            best = (float(r[i, j]), ("random", float(xs[j])))
        res8[J] = best
    print("m = %d, part 8: theta_m = %.6f; x grid of %d points in (0, 1 - 1e-9)  (%.1f s)" % (m, theta_m, len(xs), time.time() - t8))
    b = res8[2]
    print("  J=2 (41 x 41 grid of (sigma_1, sigma_2)): min Phi/sigma = %.5f at x = %.4f, sigma = (%.4f, %.4f)  %s"
          % (b[0], b[1][2], b[1][3], b[1][4], "NEGATIVE" if b[0] <= 0 else ""))
    for J in (3, 4, 5, 6, 8, 12, 40):
        b = res8[J]
        print("  J=%d: min Phi/sigma = %.5f (%s, x = %.4f)  %s" % (J, b[0], b[1][0], b[1][1], "NEGATIVE" if b[0] <= 0 else ""))
    # the two one-variable functions of the hand proof
    x1 = xs[t >= theta_m]
    c = 1 - 3 * x1 + x1 ** 2 + 4 * x1 ** 3
    u = 2 - (2 * x1 ** 2 - 1) ** 2
    tG = (1 - x1) * c - (1 - a) * u
    Gfull = a * (1 + 2 * xs ** 2) - xs - 2 * xs * D * (2 - smin * (1 + 2 * xs ** 2))
    caseU = a - 4.5 * xs + 6 * a * xs ** 2
    print("  hand proof: min of t*G on {t >= theta_m} = %.5f (at x = %.4f); min of G on (0,1) = %.5f (at x = %.4f); min of a - (9/2)x + 6ax^2 = %.5f; min c on [0,1] = %.5f (64/343 = %.5f)"
          % (float(tG.min()), float(x1[int(np.argmin(tG))]), float(Gfull.min()), float(xs[int(np.argmin(Gfull))]), float(caseU.min()),
             float((1 - 3 * xs + xs ** 2 + 4 * xs ** 3).min()), 64 / 343))
print("total time %.1f s" % (time.time() - t_start))
