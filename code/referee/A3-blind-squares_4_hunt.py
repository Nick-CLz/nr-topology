#!/usr/bin/env python3
"""A3-blind-squares, script 4: NUMERICAL hunt for a counterexample at large m.  (double precision + FFT)

We tabulate  R(theta) = Q_{m,j}(theta) / binom(m,j)^2  on an equidistant grid with at least 16 points per
period of the highest frequency.  The normalised weights w_k = binom(m-k,j)binom(m+k,j)/binom(m,j)^2 are
in (0,1] and are produced by the stable recurrence
     w_{k+1}/w_k = (N-k)(n+k)/((N+1+k)(N+j-k)),    N=m-j, n=m+1,
so that no cancellation occurs before the FFT.  FFT error <= about 1e-15*log2(L)*sum|f| (printed as 'err').
A value of min R below -err would be a counterexample.

usage: python3 A3-blind-squares_4_hunt.py big      m = 100, 1000, 10^4, 10^5 with ~25 choices of j each
       python3 A3-blind-squares_4_hunt.py all      all 1<=j<=m-2, m<=170: global minimum of min_theta R
       python3 A3-blind-squares_4_hunt.py hp       300-digit check of the SOS formula and of R at large m
"""
import sys, time
import numpy as np


def weights(m, j):
    N, n = m - j, m + 1
    k = np.arange(0, N, dtype=np.float64)
    ratio = (N - k) * (n + k) / ((N + 1 + k) * (N + j - k)) if N else np.array([])
    w = np.concatenate([[1.0], np.cumprod(ratio)])
    return w


def R_min(m, j, over=16):
    N, n = m - j, m + 1
    w = weights(m, j)
    f = (n - np.arange(N + 1)) * w
    L = 64
    while L < over * (N + 1):
        L *= 2
    a = np.zeros(L // 2 + 1, dtype=np.complex128)
    a[: N + 1] = f
    r = np.fft.irfft(a, L) * L                       # = f_0 + 2 sum f_k cos(k theta)
    err = 1e-15 * np.log2(L) * (f[0] + 2 * f[1:].sum())
    i = int(np.argmin(r[: L // 2 + 1]))
    return r[i], 2 * np.pi * i / L, err, r


def big():
    t0 = time.time()
    worst = None
    for m in (100, 1000, 10 ** 4, 10 ** 5):
        q = int(round(m ** 0.5))
        js = sorted({1, 2, 3, 4, 5, 7, 10, int(m ** (1 / 3)), q // 2, q, 2 * q, 5 * q, m // 10, m // 4, m // 2, 3 * m // 4,
                     m - 5 * q, m - 2 * q, m - q, m - 30, m - 20, m - 10, m - 6, m - 5, m - 4, m - 3, m - 2})
        js = [j for j in js if 1 <= j <= m - 2]
        out = []
        emax = 0.0
        for j in js:
            v, th, err, _ = R_min(m, j)
            emax = max(emax, err)
            assert v > err, ("POSSIBLE COUNTEREXAMPLE", m, j, v, th)
            out.append(f"j={j}: {v:.4f}@{th/np.pi:.3f}pi")
            if worst is None or v < worst[0]:
                worst = (v, m, j, th, err)
        print(f"m={m} ({len(js)} values of j, largest err {emax:.1e}): min_theta R  " + ", ".join(out))
    print("smallest value met: %.6f at m=%d j=%d theta=%.4f (err bound %.1e); time %.1f s" % (*worst, time.time() - t0))


def allpairs():
    t0 = time.time()
    lst = []
    for m in range(3, 171):
        for j in range(1, m - 1):
            v, th, err, _ = R_min(m, j, over=64)
            assert v > err, ("POSSIBLE COUNTEREXAMPLE", m, j, v, th)
            lst.append((v, m, j, th / np.pi))
    lst.sort()
    print(f"all 1<=j<=m-2, m<=170 ({len(lst)} pairs): min_theta R > 0 everywhere; five smallest (value, m, j, theta/pi):")
    for x in lst[:5]:
        print("   %.6f  m=%d j=%d theta=%.4f pi" % x)
    print(f"exact value for (m,j)=(3,1): 8/45 = {8/45:.6f};  time {time.time()-t0:.1f} s")


def hp():
    """300 digits: direct Fourier sum against sum c_i C_i^2"""
    import importlib.util, os
    from mpmath import mp, mpf, cos, pi, binomial
    from fractions import Fraction as F
    mp.dps = 300
    here = os.path.dirname(os.path.abspath(__file__))
    spec = importlib.util.spec_from_file_location("cert", os.path.join(here, "A3-blind-squares_3_certificate.py"))
    cert = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cert)
    from math import comb
    t0 = time.time()
    for N, j in ((60, 60), (90, 9), (100, 1), (100, 10), (40, 400), (12, 3000)):
        m, n = N + j, N + j + 1
        c = cert.c_formula(N, j)
        assert min(c) >= 0
        cc = [mpf(x.numerator) / x.denominator for x in c]
        mu = 1 + mpf(j) / 2
        wmax = mpf(0)
        lo = None
        for th in [pi * mpf(p) / 37 for p in range(0, 38, 3)] + [pi, 2 * pi / n, 2 * pi * (n // 2) / n, pi * mpf(999) / 1000]:
            ct, x = cos(th), cos(th / 2)
            a, b = mpf(1), ct
            q = mpf(n * comb(m, j) ** 2)
            for k in range(1, N + 1):
                q += 2 * (n - k) * comb(m - k, j) * comb(m + k, j) * b
                a, b = b, 2 * ct * b - a
            C = [mpf(1), 2 * mu * x]
            for k in range(2, N + 1):
                C.append((2 * (k + mu - 1) * x * C[-1] - (k + 2 * mu - 2) * C[-2]) / k)
            s = sum(cc[i] * C[i] ** 2 for i in range(N + 1))
            wmax = max(wmax, abs(q - s) / s)
            r = q / comb(m, j) ** 2
            lo = r if lo is None else min(lo, r)
        print(f"(N,j)=({N},{j}): max relative |Q-SOS| = {mp.nstr(wmax,3)}, min R on sample = {mp.nstr(lo,6)}")
    print(f"time {time.time()-t0:.1f} s")


if __name__ == "__main__":
    {"big": big, "all": allpairs, "hp": hp}[sys.argv[1] if len(sys.argv) > 1 else "big"]()
