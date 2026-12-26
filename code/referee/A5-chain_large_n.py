"""A5-chain, part 6: high-precision NUMERICAL checks at larger n (not proofs).

 (1) core inequality  G(theta) := sum_{|k|<=m} c_|k| (cosh L_k - 1) e^{ik theta} >= 0  for n up to 2000, y_2 = 0 included.
     h_k(y) from the all-positive recurrence h_{k-1} = [(m+k+1) h_{k+1} + 2k cosh(y) h_k]/(m-k+1) with 80 digits (no cancellation),
     the ratios w_k = (cosh L_k - 1)/(cosh L_0 - 1) in [0,1] are then rounded to double and summed by FFT on 16 n angles
     (all Fejer zeros 2 pi l/n are on the grid; rounding error of the sum about 1e-12).
 (2) the defect identity of the chain for random configurations with n = 30, 60 (300 digits), points in/on/outside, at 0, repeated.
 (3) the converse: sum_j (H+|z-x_j|^2)^{n-1} is constant on |z|=1 for regular n-gons, n = 2..30 (80 digits), and not for exponent n.
"""
import os
import time
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
from mpmath import mp, mpf

T0 = time.time()


def h_all(m, y):
    ch = 2 * mp.cosh(y)
    h = [mpf(0)] * (m + 2)
    h[m] = mpf(1)
    for k in range(m, 0, -1):
        h[k - 1] = ((m + k + 1) * h[k + 1] + k * ch * h[k]) / (m - k + 1)
    return h[:m + 1]


mp.dps = 80
print('(1) minimum over theta of G(theta)/(cosh L_0 - 1):')
for n in (19, 100, 606, 607, 608, 1000, 2000):
    m = n - 1
    c = np.array([1 - k / n for k in range(n)])
    M = 16 * n
    best = (9, None)
    worst_wmax = 0
    grid2 = (0, '0.01', '0.3', 1, 2, 4, 7, 11) if n <= 1000 else (0, '0.3', 1, 4)
    for y2 in grid2:
        y2 = mpf(y2)
        ha = h_all(m, y2)
        for mD in ('1e-4', '0.3', 2, 10, 60):
            y1 = y2 + mpf(mD) / m
            hb = h_all(m, y1)
            q = [b / a for a, b in zip(ha, hb)]
            cl = [(x - 1) ** 2 / (2 * x) for x in q]
            w = np.array([float(x / cl[0]) for x in cl])
            assert cl[0] > 0 and q[0] < mp.exp(m * (y1 - y2))          # 0 < L_0 < mD, also for y_2 = 0
            assert abs(w[-1]) == 0 and (np.diff(w) <= 1e-15).all()       # L_k decreasing in k
            a = np.zeros(M)
            a[:n] = c * w
            a[-m:] += (c * w)[1:][::-1]
            G = np.fft.fft(a).real
            j = int(G.argmin())
            if G[j] < best[0]:
                best = (G[j], (float(y2), mD, round(j / M * 2, 4)))
    print('   n = %4d: %.5f  at (y_2, mD, theta/pi) = %s;   3/(2n) = %.5f   [%.0f s]' % (n, best[0], best[1], 1.5 / n, time.time() - T0), flush=True)
    assert best[0] > 0

mp.dps = 300
rng = np.random.default_rng(5)
for n in (30, 60):
    m = n - 1
    for H in (mpf(0), mpf('0.37')):
        r = [mpf(float(x)) for x in np.exp(rng.normal(0, 0.4, n))]
        th = [mpf(float(x)) for x in rng.uniform(0, 6.28, n)]
        r[0] = mpf(0)
        r[1] = mpf(1)
        r[3], th[3] = r[2], th[2]
        N = [i for i in range(n) if r[i] > 0]
        f = {}
        for i in N:
            A = H + 1 + r[i] ** 2
            g = [mpf(0)] * (m + 2)
            g[m] = r[i] ** m
            for k in range(m, 0, -1):
                g[k - 1] = (k * A * g[k] + (m + k + 1) * r[i] * g[k + 1]) / ((m - k + 1) * r[i])
            f[i] = g
        cos = [[mp.cos(k * t) for k in range(n)] for t in th]
        sin = [[mp.sin(k * t) for k in range(n)] for t in th]
        lhs = mpf(0)
        for k in range(1, m + 1):
            Er = mp.fsum(f[i][k] * cos[i][k] for i in N)
            Ei = mp.fsum(f[i][k] * sin[i][k] for i in N)
            Br = mp.fsum(r[i] ** (2 * m) * cos[i][k] / f[i][k] for i in N)
            Bi = mp.fsum(r[i] ** (2 * m) * sin[i][k] / f[i][k] for i in N)
            lhs += 2 * (1 - mpf(k) / n) * (Er * Br + Ei * Bi)
        tot = mp.fsum(r[i] ** (2 * m) for i in N)
        rhs = (n - len(N)) * tot
        low = rhs
        minpair = mpf(10) ** 9
        for a in range(len(N)):
            for b in range(a):
                i, j = N[a], N[b]
                R, S = r[i] ** (2 * m), r[j] ** (2 * m)
                p = R + S
                Fn = mpf(1)
                for k in range(1, m + 1):
                    cs = cos[i][k] * cos[j][k] + sin[i][k] * sin[j][k]
                    ck = 1 - mpf(k) / n
                    p += 2 * ck * (R * f[j][k] / f[i][k] + S * f[i][k] / f[j][k]) * cs
                    Fn += 2 * ck * cs
                lb = 2 * (r[i] * r[j]) ** m * Fn + (f[i][0] - f[j][0]) * (R / f[i][0] - S / f[j][0])
                assert p > 0 and p >= lb * (1 - mpf(10) ** -200) and lb >= 0
                minpair = min(minpair, p / (R + S))
                rhs += p
                low += lb
        print('(2) n=%d H=%s: identity relative error %s; R(x)/sum r^{2m} = %s >= lower bound %s; min pair term/(R+S) = %s   [%.0f s]'
              % (n, mp.nstr(H, 3), mp.nstr(abs(lhs - rhs) / rhs, 3), mp.nstr(lhs / tot, 6), mp.nstr(low / tot, 6), mp.nstr(minpair, 3), time.time() - T0), flush=True)
        assert abs(lhs - rhs) < rhs * mpf(10) ** -250

mp.dps = 80
wst = mpf(0)
mn = mpf(1)
for n in range(2, 31):
    for H in (mpf(0), mpf('0.3'), mpf(7)):
        for rad in (mpf('0.2'), mpf(1), mpf(3)):
            al = mpf('0.7')
            xs = [rad * mp.expjpi(2 * mpf(j) / n) * mp.expj(al) for j in range(n)]
            zs = [mp.expj(mpf(float(t))) for t in rng.uniform(0, 6.28, 6)]
            for ex in (n - 1, n):
                v = [mp.fsum((H + abs(z - x) ** 2) ** ex for x in xs) for z in zs]
                sp = (max(v) - min(v)) / max(v)
                if ex == n - 1:
                    wst = max(wst, sp)
                elif rad == 1 and H == 0:
                    mn = min(mn, sp)
print('(3) converse, n = 2..30: largest relative oscillation on the circle %s (exponent n-1);  exponent n: oscillation >= %s for r=1, H=0' % (mp.nstr(wst, 3), mp.nstr(mn, 3)))
assert wst < mpf(10) ** -70
print('DONE  %.0f s' % (time.time() - T0))
