#!/usr/bin/env python3
"""P2-own-program, part 5: attempts to refute part (i) of Proposition prop:degree for n = 5.

usage:  python3 P2-own-program_5_search_n5.py  A | B | V | E n      (each part takes less than one minute; E: n = 6, 7, 8)

A.  Random polynomials g_1,...,g_4 with coefficients >= 0, g_k(0) > 0, deg g_k <= 4 - k; the equations
    E_k(x) = sum_j x_j^k g_k(|x_j|^2) = 0, k = 1..4, are solved from random starting points
    (a) directly, (b) after multiplication of the residual by sqrt(1 + 1/D), D = sum_k |sum_j x_j^k|^2, which removes the
    regular pentagons from the set of zeros.  By scaling x -> l x we may fix |x|^2 = 5, because the coefficients are random.
B.  Search over x AND the coefficients at the same time: with T_{k,p} = sum_j |x_j|^(k+2p) and
    weights w_{k,p} > 0, sum_p w_{k,p} = 1, a zero exists for some admissible polynomials if and only if
    sum_p w_{k,p} S_{k,p}/T_{k,p} = 0 for all k.  The spread  delta = |log|x_j| - mean|_2  is prescribed, so that
    regular pentagons are excluded.  Positive control: the same code with the exponents p = 0, 90, 1400
    (no bound on the degree) must find irregular zeros, since Theorem thm:limits(ii) gives them.
V.  The pair kernel V(r,s,theta) for random functions with |L_k| <= (m-k) tau, 2 <= n <= 5 (minimum over a grid of theta).
E.  The search of part B for n = 6, 7 or 8, where the paper says that the answer is not known (only a side remark).

The solver least_squares(method="lm") is not reproducible bit by bit: the number of converged runs in A can change by one or
two when the script is repeated, although the starting points are the same.
"""
import sys
import time

import numpy as np
from scipy.optimize import least_squares

N5 = 5


def random_system(rng):
    g = []
    for k in range(1, N5):
        d = N5 - 1 - k
        co = np.exp(rng.uniform(-7, 7, size=d + 1))
        co[1:][rng.random(d) < 0.25] = 0.0
        g.append(co / co.sum())
    return g


def equations(z, g):
    x = z[:5] + 1j * z[5:]
    u = (x * x.conjugate()).real
    out = []
    xk = np.ones(5, dtype=complex)
    for co in g:
        xk = xk * x
        val = np.zeros(5)
        for a in co[::-1]:
            val = val * u + a
        E = np.sum(xk * val)
        out += [E.real, E.imag]
    out += [u.sum() - 5.0, z[5]]                       # norm, and Im x_1 = 0 (rotation)
    return np.array(out)


def powersum_defect(z):
    x = z[:5] + 1j * z[5:]
    return sum(abs(np.sum(x ** k)) ** 2 for k in range(1, 5))


def part_A():
    rng = np.random.default_rng(12345)
    print("A. random systems, n = 5")
    for deflated in (False, True):
        t0 = time.time()
        runs = conv = irregular = 0
        lowest = np.inf
        nsys, nst = (60, 10) if not deflated else (45, 10)
        for _ in range(nsys):
            g = random_system(rng)
            if deflated:
                fun = lambda z: equations(z, g) * np.sqrt(1 + 1 / (powersum_defect(z) + 1e-300))
            else:
                fun = lambda z: equations(z, g)
            for s in range(nst):
                z0 = rng.normal(size=10)
                if s % 3 == 1:                          # start near a pentagon with one or two wrong points
                    th = 2 * np.pi * np.arange(5) / 5 + rng.normal(scale=0.3, size=5)
                    ra = np.exp(rng.normal(scale=0.3, size=5))
                    z0 = np.concatenate([ra * np.cos(th), ra * np.sin(th)])
                if s % 3 == 2:                          # some coordinates near 0
                    z0[[0, 5]] *= 1e-2
                    z0[[1, 6]] *= rng.choice([1.0, 1e-2])
                z0 *= np.sqrt(5) / np.linalg.norm(z0)
                sol = least_squares(fun, z0, method="lm", xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=1500 if not deflated else 700)
                runs += 1
                e = np.abs(equations(sol.x, g)).max()
                mod = np.hypot(sol.x[:5], sol.x[5:])
                spread = mod.max() - mod.min()
                D = powersum_defect(sol.x)
                if e < 1e-9:
                    conv += 1
                    if spread > 1e-5 or D > 1e-8:
                        irregular += 1
                        print("   IRREGULAR ZERO?", g, sol.x, e, spread, D)
                if deflated:
                    lowest = min(lowest, np.abs(sol.fun).max())
        print("   %-28s runs %d, converged to a zero %d, of these not regular pentagons: %d%s   (%.1f s)" % (
            "deflated equations:" if deflated else "equations as they stand:", runs, conv, irregular,
            ", smallest max-norm of the deflated residual %.3e" % lowest if deflated else "", time.time() - t0))


def joint_residual(q, delta, expo, n):
    """q = (v_1..v_n, theta_1..theta_n, u); returns the 2(n-1) real numbers sum_p w S/T."""
    v = q[:n] - q[:n].mean()
    nv = np.linalg.norm(v)
    ell = delta * v / nv
    th = q[n:2 * n]
    pos = 2 * n
    out = []
    for k in range(1, n):
        P = expo[k - 1]
        u = q[pos:pos + len(P)]
        pos += len(P)
        w = np.exp(u - u.max())
        w = w / w.sum()
        ph = np.exp(1j * k * th)
        val = 0
        for a, p in zip(w, P):
            r = np.exp((k + 2 * p) * (ell - ell.max()))
            val = val + a * np.sum(ph * r) / r.sum()
        out += [val.real, val.imag]
    out.append(1e-3 * (nv - 1.0))                      # only a normalisation of v
    return np.array(out)


def search_B(n, expo, delta, starts, rng):
    nu = sum(len(P) for P in expo)
    best = np.inf
    bestq = None
    zeros = 0
    for s in range(starts):
        v = rng.normal(size=n)
        th = rng.uniform(0, 2 * np.pi, size=n) if s % 2 else 2 * np.pi * rng.permutation(n) / n + rng.normal(scale=0.2, size=n)
        q0 = np.concatenate([v / np.linalg.norm(v - v.mean()), th, rng.normal(scale=1.0, size=nu)])
        sol = least_squares(joint_residual, q0, args=(delta, expo, n), method="trf", xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=120)
        r = np.linalg.norm(joint_residual(sol.x, delta, expo, n)[:-1])
        zeros += r < 1e-10
        if r < best:
            best, bestq = r, sol.x
    return best, zeros, bestq


def part_B():
    rng = np.random.default_rng(777)
    print("B. joint search over x and the coefficients")
    n = 5
    expo = [list(range(0, n - k)) for k in range(1, n)]
    print("   n = 5 with the degree bound, exponents", expo)
    total = 0
    for delta in (0.01, 0.03, 0.1, 0.3, 1.0, 2.0, 4.0):
        t0 = time.time()
        best, zeros, _ = search_B(n, expo, delta, 20, rng)
        total += 20
        print("      spread %.3g: 20 runs, zeros found %d, smallest residual norm %.3e, divided by spread^2: %.3e   (%.1f s)" % (
            delta, zeros, best, best / delta ** 2, time.time() - t0))
    print("   runs with the degree bound: %d" % total)
    expo = [[0, 90, 1400]] * 4
    t0 = time.time()
    best, zeros, q = search_B(5, expo, 0.0085, 40, rng)
    v = q[:5] - q[:5].mean()
    print("   positive control, n = 5, exponents 0, 90, 1400, spread 0.0085: 40 runs, zeros found %d, smallest residual norm %.1e, moduli %s   (%.1f s)" % (
        zeros, best, np.round(np.sort(np.exp(0.0085 * v / np.linalg.norm(v))), 5), time.time() - t0))


def part_E(n):
    rng = np.random.default_rng(4242 + n)
    expo = [list(range(0, n - k)) for k in range(1, n)]
    print("E. joint search with the degree bound, n = %d" % n)
    for delta in (0.03, 0.3, 1.0, 3.0):
        t0 = time.time()
        best, zeros, _ = search_B(n, expo, delta, 10, rng)
        print("      spread %.3g: 10 runs, zeros found %d, smallest residual norm %.3e   (%.1f s)" % (delta, zeros, best, time.time() - t0))


def part_V():
    rng = np.random.default_rng(99)
    print("V. pair kernel for |L_k| <= (m-k) tau")
    th = np.linspace(0, np.pi, 721)
    for n in (2, 3, 4, 5, 6):
        m = n - 1
        low = np.inf
        for _ in range(20000):
            tau = np.exp(rng.uniform(-5, 1.5))
            val = np.cosh(m * tau) - 1 + 0 * th
            fej = 1 + 0 * th
            for k in range(1, m + 1):
                ck = 1 - k / n
                fej = fej + 2 * ck * np.cos(k * th)
                if k < m:
                    # extremal values 0 and (m-k) tau, and values between them
                    L = (m - k) * tau * rng.choice([0.0, 1.0, rng.random()])
                    val = val + 2 * ck * (np.cosh(L) - 1) * np.cos(k * th)
            low = min(low, ((fej + val) / (np.cosh(m * tau) - 1)).min())
        print("   n = %d: min of V/(cosh(m tau) - 1) over the sample: %.4f%s" % (n, low, "   (n = 6: the kernel can be negative, as the paper says)" if n == 6 else ""))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    what = sys.argv[1]
    if "A" in what:
        part_A()
    if "B" in what:
        part_B()
    if "V" in what:
        part_V()
    if "E" in what:
        part_E(int(sys.argv[2]))
