#!/usr/bin/env python3
"""
S3-compact-chart_sides.py -- referee S3-compact-chart: adversarial zero search for the chart Phi(.;eps,s) on
the unit sphere S^(2n-1), on the three sides s = 0, eps = 0, s = 1 of Q = [0,1]^2, at the four corners, close
to the sides, and (for n <= 7, where the paper claims NR(n,H) for all H) in the interior and on eps = 1.

The proof of thm:compact needs: every zero of Phi(.;eps,s) on the sphere with (eps,s) on the three sides is a
regular n-gon (Theorems A, B and Newton's identities).  This script TRIES TO FALSIFY that by multi-start
Levenberg-Marquardt (square system: 2m real equations + ||a||^2 = 1 + a rotation gauge), from random and from
structured starting points (clusters / repeated points, points at the origin, two concentric polygons,
polygon + centre).  Every converged zero is classified by the paper's own criterion (power sums of orders
1..n-1 vanish <=> regular n-gon).  FLOAT ONLY (double precision); a candidate non-polygon zero would be
printed for high-precision follow-up.  Finding none is evidence, not proof.

It also counts the distinct labelled polygon classes found (there are (n-1)! of them), as a sanity check that
the search really explores the zero set.

POSITIVE CONTROL (outside the paper's range): for n = 3 and s = -1 (not in [0,1]; any eps) the point
a = (1, i, 0)/sqrt(2) is a NON-polygonal zero of Phi on the unit sphere (Phi_2 = a_1^2 + a_2^2 = 0 and the
profile g_1(t) = 2(s + (1-s)t) = 2(2t - 1) vanishes at t = |a_j|^2 = 1/2).  The same search and classifier must
find and flag such zeros there; otherwise "none found" on Q would mean nothing.
"""
import os
import sys
import math
import time
import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))

FAILS = []
CANDIDATES = []


def gam(m, k, b):
    return math.factorial(m) // (math.factorial(b) * math.factorial(b + k) * math.factorial(m - 2 * b - k))


class Chart:
    def __init__(self, n, e, s):
        self.n, self.m, self.e, self.s = n, n - 1, e, s
        m = self.m
        self.terms = {k: [(gam(m, k, b) * e**b * (s * (1 - s))**b, b, m - 2 * b - k)
                          for b in range((m - k) // 2 + 1)] for k in range(1, m + 1)}
        # constant row scales: value of sum_j |a_j|^k g_k(|a_j|^2) at a polygon on the unit sphere
        t = 1.0 / n
        self.scale = np.array([n * t**(k / 2) * self.g(k, np.array([t]))[0][0] for k in range(1, m + 1)])

    def g(self, k, t):
        s = self.s
        base = s + (1 - s) * t
        g = np.zeros_like(t)
        dg = np.zeros_like(t)
        for c, b, q in self.terms[k]:
            if c == 0:
                continue
            g += c * t**b * base**q
            if b > 0:
                dg += c * b * t**(b - 1) * base**q
            if q > 0:
                dg += c * t**b * q * (1 - s) * base**(q - 1)
        return g, dg

    def phi(self, a):
        t = np.abs(a)**2
        return np.array([np.sum(a**k * self.g(k, t)[0]) for k in range(1, self.m + 1)])

    def natural_residual(self, a):
        """max_k |Phi_k(a)| / sum_j |a_j|^k g_k(|a_j|^2)   (same normalisation as nrcore.E_residuals)"""
        t = np.abs(a)**2
        out = 0.0
        for k in range(1, self.m + 1):
            g = self.g(k, t)[0]
            out = max(out, abs(np.sum(a**k * g)) / np.sum(np.abs(a)**k * g))
        return out

    def fun(self, v, a0):
        n = self.n
        a = v[:n] + 1j * v[n:]
        ph = self.phi(a) / self.scale
        return np.concatenate([ph.real, ph.imag, [np.sum(np.abs(a)**2) - 1.0, np.sum(a0.real * a.imag - a0.imag * a.real)]])

    def jac(self, v, a0):
        n, m = self.n, self.m
        a = v[:n] + 1j * v[n:]
        t = np.abs(a)**2
        J1 = np.zeros((m, n), complex)
        J2 = np.zeros((m, n), complex)
        for k in range(1, m + 1):
            g, dg = self.g(k, t)
            J1[k - 1] = a**(k - 1) * (k * g + t * dg) / self.scale[k - 1]
            J2[k - 1] = a**(k + 1) * dg / self.scale[k - 1]
        Ju = J1 + J2
        Jv = 1j * (J1 - J2)
        top = np.block([[Ju.real, Jv.real], [Ju.imag, Jv.imag]])
        r1 = np.concatenate([2 * a.real, 2 * a.imag])
        r2 = np.concatenate([-a0.imag, a0.real])
        return np.vstack([top, r1, r2])


def is_polygon(a, tol=1e-7):
    n = len(a)
    ps = max(abs(np.sum(a**k)) / np.sum(np.abs(a)**k) for k in range(1, n))
    rad = np.abs(a)
    return ps < tol and (rad.max() - rad.min()) < tol * rad.max(), ps


def label_class(a):
    n = len(a)
    ang = np.angle(a / a[0])
    return tuple(int(round(x * n / (2 * np.pi))) % n for x in ang)


def starts(n, rng, count):
    out = []
    for i in range(count):
        typ = i % 8
        if typ <= 3:                                   # generic
            a = rng.normal(size=n) + 1j * rng.normal(size=n)
        elif typ == 4:                                 # a cluster: several nearly equal points
            a = rng.normal(size=n) + 1j * rng.normal(size=n)
            j = rng.integers(2, n + 1)
            a[:j] = a[0] + 1e-3 * (rng.normal(size=j) + 1j * rng.normal(size=j))
        elif typ == 5:                                 # some points near the origin
            a = rng.normal(size=n) + 1j * rng.normal(size=n)
            j = rng.integers(1, n)
            a[:j] *= 1e-3
        elif typ == 6:                                 # two concentric polygons / polygon plus centre
            p = rng.integers(1, n)
            q = n - p
            a = np.concatenate([np.exp(2j * np.pi * np.arange(p) / p) * rng.uniform(0.2, 3),
                                np.exp(2j * np.pi * (np.arange(q) + rng.uniform()) / q) * rng.uniform(0.0, 3)])
            a = a + 0.05 * (rng.normal(size=n) + 1j * rng.normal(size=n))
        else:                                          # widely spread radii
            a = np.exp(rng.uniform(-3, 3, size=n)) * np.exp(2j * np.pi * rng.uniform(size=n))
        a = a / np.linalg.norm(a)
        out.append(a)
    return out


def search(n, e, s, rng, count):
    ch = Chart(n, e, s)
    zeros_poly, zeros_other, nonconv = 0, 0, 0
    classes = set()
    for a0 in starts(n, rng, count):
        v0 = np.concatenate([a0.real, a0.imag])
        try:
            sol = least_squares(ch.fun, v0, jac=ch.jac, args=(a0,), method='lm', xtol=1e-15, ftol=1e-15,
                                gtol=1e-15, max_nfev=2000)
        except Exception:
            nonconv += 1
            continue
        a = sol.x[:n] + 1j * sol.x[n:]
        if abs(np.linalg.norm(a) - 1) < 1e-9 and ch.natural_residual(a) < 1e-10:
            ok, ps = is_polygon(a)
            if ok:
                zeros_poly += 1
                classes.add(label_class(a))
            else:
                zeros_other += 1
                CANDIDATES.append((n, e, s, a.copy(), ch.natural_residual(a), ps))
        else:
            nonconv += 1
    return zeros_poly, zeros_other, nonconv, len(classes)


def main():
    t0 = time.time()
    rng = np.random.default_rng(2026)
    side_s0 = [(0.0, 0.0), (0.5, 0.0), (1.0, 0.0)]
    side_e0 = [(0.0, sv) for sv in (0.02, 0.1, 0.3, 0.5, 0.7, 0.9, 0.98)]
    side_s1 = [(0.0, 1.0), (0.5, 1.0), (1.0, 1.0)]
    near = [(0.01, 0.5), (0.01, 0.05), (0.01, 0.95), (0.5, 0.01), (1.0, 0.01), (0.5, 0.99), (1.0, 0.99),
            (1e-6, 1e-6), (1e-6, 1 - 1e-6), (1.0, 1e-6), (1.0, 1 - 1e-6)]      # last four: at the corners
    budget = {3: 64, 4: 96, 5: 120, 6: 120, 7: 96, 8: 64}
    # ---- positive control: n = 3, s = -1 (outside Q)
    exact = np.array([1.0, 1.0j, 0.0]) / math.sqrt(2)
    chc = Chart(3, 0.5, -1.0)
    zp, zo, nc, c = search(3, 0.5, -1.0, rng, 96)
    ctrl = list(CANDIDATES)
    CANDIDATES.clear()
    print(f'positive control n=3, (eps,s)=(0.5,-1) [outside Q]: natural residual of (1,i,0)/sqrt2 = '
          f'{chc.natural_residual(exact):.1e}; search found {zp} polygon zeros and {zo} NON-polygon zeros, '
          f'{nc} non-converged')
    if ctrl:
        a = ctrl[0][3]
        print(f'     example of a non-polygon zero found: |a_j| = {np.array2string(np.abs(a), precision=6)}, '
              f'power-sum defect {ctrl[0][5]:.3f}')
    if zo == 0 or chc.natural_residual(exact) > 1e-12:
        FAILS.append('positive control did not detect the known non-polygon zero')
    print('float-only multi-start search; columns: zeros that are polygons / zeros that are NOT polygons / '
          'starts that did not converge to a zero / distinct labelled polygon classes found (of (n-1)!)')
    for n in (3, 4, 5, 6, 7, 8):
        tn = time.time()
        fact = math.factorial(n - 1)
        for name, plist in (('side s=0 (S_inf; includes corners (0,0),(1,0))', side_s0),
                            ('side eps=0 (S_alpha, alpha=s/(1-s))', side_e0),
                            ('side s=1 (power sums; includes corners (0,1),(1,1))', side_s1),
                            ('close to the three sides (interior)', near)):
            tp = to = tn_ = 0
            cl = 0
            for (e, s) in plist:
                zp, zo, nc, c = search(n, e, s, rng, budget[n])
                tp += zp; to += zo; tn_ += nc; cl = max(cl, c)
            print(f'n={n}  {name:55s}: {tp:5d} / {to:2d} / {tn_:4d} / up to {cl} of {fact}')
            if to:
                FAILS.append(f'non-polygon zero n={n} {name}')
        if n <= 7:
            pts = [(float(rng.uniform(0.02, 1.0)), float(rng.uniform(0.02, 0.98))) for _ in range(6)]
            pts += [(1.0, sv) for sv in (0.1, 0.3, 0.5, 0.7, 0.9)]          # the side eps = 1, i.e. H = 0
            tp = to = tn_ = 0
            for (e, s) in pts:
                zp, zo, nc, c = search(n, e, s, rng, budget[n] // 2)
                tp += zp; to += zo; tn_ += nc
            print(f'n={n}  {"interior + side eps=1 (H=0); prop:small claims none":55s}: {tp:5d} / {to:2d} / {tn_:4d}')
            if to:
                FAILS.append(f'non-polygon zero n={n} interior')
        print(f'      [n={n}: {time.time() - tn:.1f}s]')
    print(f'total time {time.time() - t0:.1f}s')
    if CANDIDATES:
        print('CANDIDATE NON-POLYGON ZEROS (need high-precision follow-up):')
        for (n, e, s, a, res, ps) in CANDIDATES[:20]:
            print(f'  n={n} eps={e} s={s} residual={res:.2e} power-sum defect={ps:.3e} |a|={np.array2string(np.abs(a), precision=5)}')
    if FAILS:
        print('FAILED / FLAGGED:', FAILS)
        sys.exit(1)
    print('NO NON-POLYGON ZERO FOUND (float evidence only)')


if __name__ == '__main__':
    main()
