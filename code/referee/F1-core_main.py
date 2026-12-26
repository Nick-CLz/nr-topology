#!/usr/bin/env python3
"""Referee F1-core, script 6: Theorem 7.3 and the proof of Theorem 1.1.

  A. NUMERICAL (30 digits): the pair kernel
        V(r,s,th) = cosh(p log(r/s)) + 2 sum_{k=1}^m c_k cosh(L_k) cos(k th),  L_k = log(h_k(Y(r))/h_k(Y(s))),
     on grids of admissible radii for H in {0, 1, -0.04, -0.25, -0.81} (boundary radii 1-h, 1+h, the radius 1
     for H = 0, pairs r, r* = (1+H)/r), n in {2,3,4,6}, p in {m, m+0.5, 2m+0.3}:
       A1  V - [cosh(p log(r/s)) - cosh(L_0) + F_n(th)] >= 0     (Theorem 7.1 in the variables r, s),
           with equality (all L_k = 0) when Y(r) = Y(s), r != s;
       A2  cosh(p log(r/s)) - cosh(L_0) > 0 for r != s            (Lemma 2.3);
       A3  V > 0 for r != s.
  B. NUMERICAL (20 digits): for a regular n-gon the Fourier coefficients of orders 1..n-1 of
     sum_j (H+|e^{it}-x_j|^2)^p vanish, and the coefficient of e^{-int} equals
     (-1)^n n r^p h_n(Y(r)) e^{in theta_1}, which is not 0 for p > n-1 (also for Y(r) = 0), and is 0 for p = n-1.
  C. NUMERICAL (double precision, weak end-to-end evidence that does not use the proof): Gauss-Newton search
     for zeros of (E_1,...,E_{n-1}) from random starting points, n = 3, p = 2.5 and n = 4, p = 3.5, H = 0.3;
     every zero found is a regular n-gon.
Run time: about 40 seconds.
"""
import sys
import mpmath as mp
import numpy as np

OK = True


def report(name, ok, extra=""):
    global OK
    OK = OK and bool(ok)
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""))


def hyp_direct(a, b, c, z):
    old = mp.mp.dps
    mp.mp.dps = old + 15
    try:
        a, b, c, z = mp.mpf(a), mp.mpf(b), mp.mpf(c), mp.mpf(z)
        eps = mp.mpf(10) ** (-(old + 12))
        term = mp.mpf(1)
        tot = mp.mpf(1)
        l = 0
        big = abs(a) + abs(b) + abs(c) + 5
        while True:
            term = term * (a + l) * (b + l) / ((c + l) * (l + 1)) * z
            tot += term
            l += 1
            if l > big and abs(term) * z / (1 - z) < eps * abs(tot):
                break
    finally:
        mp.mp.dps = old
    return +tot


def h_real(p, k, y):
    if y == 0:
        return mp.gamma(2 * p + 1) * mp.rgamma(p + k + 1) * mp.rgamma(p - k + 1)
    z = mp.exp(-2 * y)
    F = mp.hyp2f1(-p, k - p, k + 1, z) if z <= mp.mpf('0.45') else hyp_direct(-p, k - p, k + 1, z)
    return (-1) ** k * mp.rf(-p, k) / mp.factorial(k) * mp.exp((p - k) * y) * F


def radii_grid(H):
    """admissible radii; returns list of (r, Y(r)) with Y = 0 exactly at the boundary radii / at r = 1, H = 0."""
    out = []
    if H < 0:
        h = mp.sqrt(-H)
        lows = [(mp.mpf('0.2') * (1 - h), None), (mp.mpf('0.6') * (1 - h), None), ((1 - h) / 3, None), (1 - h, mp.mpf(0))]
        for (r, Y) in lows:
            rs = (1 + H) / r
            out.append((r, Y))
            out.append((rs, Y))
    else:
        g = mp.sqrt(1 + H)
        for f in ['0.2', '0.6', '0.9']:
            r = mp.mpf(f) * g
            out.append((r, None))
            out.append(((1 + H) / r, None))
        out.append((g, mp.mpf(0) if H == 0 else None))
    res = []
    for (r, Y) in out:
        if Y is None:
            Y = mp.acosh((H + 1 + r * r) / (2 * r))
        res.append((r, Y))
    res.sort(key=lambda t: t[0])
    return res


def part_A():
    mp.mp.dps = 30
    ok1 = ok2 = ok3 = okeq = True
    minV = None
    npairs = 0
    neq = 0
    for H in [mp.mpf(0), mp.mpf(1), mp.mpf('-0.04'), mp.mpf('-0.25'), mp.mpf('-0.81')]:
        grid = radii_grid(H)
        for n in [2, 3, 4, 6]:
            m = n - 1
            c = [mp.mpf(n - k) / n for k in range(0, m + 1)]
            for p in [mp.mpf(m), m + mp.mpf('0.5'), 2 * m + mp.mpf('0.3')]:
                hv = [[h_real(p, k, Y) for k in range(0, m + 1)] for (r, Y) in grid]
                for row in hv:
                    assert all(v > 0 for v in row)
                for i in range(len(grid)):
                    for j in range(i + 1, len(grid)):
                        s, Ys = grid[i]
                        r, Yr = grid[j]
                        npairs += 1
                        L = [mp.log(hv[j][k] / hv[i][k]) for k in range(0, m + 1)]
                        A = mp.cosh(p * mp.log(r / s))
                        ch = [mp.cosh(x) for x in L]
                        zero_mode = A - ch[0]
                        if not (zero_mode > 0):
                            ok2 = False
                        sameY = abs(Yr - Ys) < mp.mpf(10) ** (-25)
                        if sameY:
                            neq += 1
                            if max(abs(x) for x in L) > mp.mpf(10) ** (-20):
                                okeq = False
                        for g in range(91):
                            th = mp.pi * g / 90
                            V = A + 2 * sum(c[k] * ch[k] * mp.cos(k * th) for k in range(1, m + 1))
                            Fn = 1 + 2 * sum(c[k] * mp.cos(k * th) for k in range(1, m + 1))
                            diff = V - (zero_mode + Fn)
                            if diff < -mp.mpf(10) ** (-18) * (abs(V) + 1):
                                ok1 = False
                            if not (V > 0):
                                ok3 = False
                            rel = V / A
                            if minV is None or rel < minV:
                                minV = rel
    report("A1 NUMERICAL V >= cosh(p log(r/s)) - cosh(L_0) + F_n on all grids (%d pairs r>s, 91 angles)" % npairs, ok1)
    report("A1' all L_k = 0 when Y(r) = Y(s), r != s (%d such pairs, including (1-h, 1+h))" % neq, okeq and neq > 0)
    report("A2 NUMERICAL cosh(p log(r/s)) - cosh(L_0) > 0", ok2)
    report("A3 NUMERICAL V(r,s,theta) > 0", ok3, "min of V/cosh(p log(r/s)) = %s" % mp.nstr(minV, 4))


def part_B():
    mp.mp.dps = 20
    worst = mp.mpf(0)
    oknz = True
    okz = True
    cases = [
        # n, p, H, r, theta_1
        (2, mp.mpf('1.5'), mp.mpf(0), mp.mpf(1), mp.mpf('0.3')),        # Y = 0, n-1 < p < n
        (2, mp.mpf(2), mp.mpf(0), mp.mpf(1), mp.mpf('0.3')),            # integer p = n
        (3, mp.mpf('2.5'), mp.mpf(0), mp.mpf(1), mp.mpf('1.1')),        # Y = 0
        (3, mp.mpf(3), mp.mpf('0.5'), mp.mpf('0.7'), mp.mpf('-0.4')),
        (4, mp.mpf('3.2'), mp.mpf(0), mp.mpf(2), mp.mpf('0.25')),
        (3, mp.mpf('2.001'), mp.mpf('0.2'), mp.mpf('1.3'), mp.mpf(0)),
        (3, mp.mpf('4.6'), mp.mpf('-0.25'), mp.mpf('0.5'), mp.mpf('0.8')),   # H < 0, boundary radius (Theorem 7.3)
        (3, mp.mpf(2), mp.mpf('0.5'), mp.mpf('0.7'), mp.mpf('-0.4')),   # p = n-1: n-th coefficient vanishes
        (4, mp.mpf(3), mp.mpf(0), mp.mpf(1), mp.mpf('0.25')),           # p = n-1, Y = 0
    ]
    for (n, p, H, r, th1) in cases:
        xs = [r * mp.expj(th1 + 2 * mp.pi * j / n) for j in range(n)]
        d = (H + (1 - r) ** 2) / (4 * r)
        if abs(d) < mp.mpf(10) ** (-18):
            d = mp.mpf(0)

        def F(t):
            # H + |e^{it} - x_j|^2 = 4r (d + sin^2((t - theta_j)/2))
            return sum((4 * r * (d + mp.sin((t - th1 - 2 * mp.pi * j / n) / 2) ** 2)) ** p for j in range(n))
        brk = sorted([(th1 + 2 * mp.pi * j / n) % (2 * mp.pi) for j in range(n)])
        pts = [mp.mpf(0)] + brk + [2 * mp.pi]
        fine = []
        for a, b in zip(pts[:-1], pts[1:]):
            if b > a:
                fine += [a + (b - a) * i / 4 for i in range(4)]
        fine.append(2 * mp.pi)
        coef = []
        for k in range(1, n + 1):
            re = mp.quad(lambda t: F(t) * mp.cos(k * t), fine) / (2 * mp.pi)
            im = mp.quad(lambda t: F(t) * mp.sin(k * t), fine) / (2 * mp.pi)
            coef.append(mp.mpc(re, im))
        scale = abs(mp.quad(F, fine) / (2 * mp.pi))
        for k in range(1, n):
            worst = max(worst, abs(coef[k - 1]) / scale)
        Y = mp.acosh((H + 1 + r * r) / (2 * r)) if d > 0 else mp.mpf(0)
        pred = (-1) ** n * n * r ** p * h_real(p, n, Y) * mp.expj(n * th1)
        worst = max(worst, abs(coef[n - 1] - pred) / scale)
        if p > n - 1:
            if not (abs(pred) > mp.mpf(10) ** (-8) * scale and h_real(p, n, Y) > 0):
                oknz = False
        else:
            if not (abs(pred) < mp.mpf(10) ** (-15) * scale and abs(coef[n - 1]) < mp.mpf(10) ** (-12) * scale):
                okz = False
    report("B1 NUMERICAL regular n-gon: coefficients 1..n-1 vanish, n-th coefficient = (-1)^n n r^p h_n(Y(r)) e^{in theta_1}",
           worst < mp.mpf(10) ** (-12), "max err relative to the mean value %s" % mp.nstr(worst, 3))
    report("B2 the n-th coefficient is not 0 for p > n-1 (h_n(Y(r)) > 0), 7 cases incl. Y(r) = 0", oknz)
    report("B3 the n-th coefficient is 0 for p = n-1 (2 cases)", okz)


def part_C():
    rng = np.random.default_rng(20261226)
    Npts = 256
    t = 2 * np.pi * np.arange(Npts) / Npts
    e = np.exp(1j * t)
    H = 0.3
    summary = []
    ok = True
    for (n, p, nstart) in [(3, 2.5, 120), (4, 3.5, 120)]:
        m = n - 1

        def resid(v):
            x = v[:n] + 1j * v[n:]
            F = np.sum((H + np.abs(e[None, :] - x[:, None]) ** 2) ** p, axis=0)
            cf = np.fft.fft(F) / Npts          # cf[k] = coefficient of e^{+ik t}
            ck = np.conj(cf[1:m + 1])          # coefficient of e^{-ik t} (F real)
            return np.concatenate([ck.real, ck.imag])

        nconv = 0
        nreg = 0
        for _ in range(nstart):
            v = rng.normal(size=2 * n) * rng.uniform(0.3, 2.0)
            good = False
            for it in range(80):
                r0 = resid(v)
                nr = np.linalg.norm(r0)
                if nr < 1e-12:
                    good = True
                    break
                J = np.empty((2 * m, 2 * n))
                for q in range(2 * n):
                    dv = np.zeros(2 * n)
                    dv[q] = 1e-6
                    J[:, q] = (resid(v + dv) - resid(v - dv)) / 2e-6
                step = np.linalg.lstsq(J, -r0, rcond=None)[0]
                lam = 1.0
                while lam > 1e-4 and np.linalg.norm(resid(v + lam * step)) > nr:
                    lam /= 2
                v = v + lam * step
            x = v[:n] + 1j * v[n:]
            if good and np.linalg.norm(x) > 1e-3:
                nconv += 1
                rad = np.abs(x)
                ang = np.angle(x / x[0]) % (2 * np.pi)
                ang = np.sort(np.where(ang > 2 * np.pi - 1e-6, ang - 2 * np.pi, ang))   # angle of x_0/x_0 is 0 up to rounding
                reg = (np.max(np.abs(rad - rad.mean())) < 1e-6 * rad.mean()
                       and np.max(np.abs(ang - 2 * np.pi * np.arange(n) / n)) < 1e-6)
                if reg:
                    nreg += 1
                else:
                    ok = False
        summary.append("n=%d p=%.1f: %d zeros found from %d starts, %d regular" % (n, p, nconv, nstart, nreg))
        if nconv == 0:
            ok = False
    report("C  NUMERICAL end-to-end search (H = 0.3): every zero of (E_1..E_{n-1}) found is a regular n-gon", ok,
           "; ".join(summary))


if __name__ == "__main__":
    part_A()
    part_B()
    part_C()
    print("ALL PASS" if OK else "SOME FAILED")
    sys.exit(0 if OK else 1)
