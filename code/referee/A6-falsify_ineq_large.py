#!/usr/bin/env python3
"""A6-falsify, statement (1) for LARGE n (n = 100, 300, 607, 1000, 3000), reliable method.

R(theta) = G/(cosh L_0 - 1),  G = V_0 - F_n - cosh(mD) + cosh(L_0) = sum_{|k|<=m} c_|k| (cosh L_|k| - 1) e^{ik theta}.

Method (part A, 'hp'): for a structured + random set of (y_2, D) the ratios q_k = h_k(y1)/h_k(y2) are computed with
60-digit arithmetic by the recurrence for r_k = h_{k-1}/h_k,
      r_k = [ (m+k+1)/r_{k+1} + 2k cosh y ] / (m-k+1),
whose terms are all positive: relative error <= about 4m * 10^-60, no cancellation.  Then
      w_k = (q_k-1)^2/(2 q_k) / [(q_0-1)^2/(2 q_0)]   (the subtraction loses at most ~ 2 log10(1/(mD tanh y)) digits).
The d_k = c_k w_k are rounded to float64 and R is evaluated on the grid theta = 2 pi g/(16 n) by FFT; the grid contains all
zeros 2 pi l/n of F_n and pi.  Error of the FFT values: <= ~ 5 log2(N) eps * sum|coef| =: E (printed); compare with min R.
The minimum, theta = pi and the worst zero of F_n are then recomputed in 60 digits with the Chebyshev recurrence.

Part B ('scan'): float64 vectorised scan of many (y_2, D) plus Nelder-Mead on the best ones; L_k by Gauss-Legendre
integration of b_k = h_k'/h_k (positive recurrence, relative accuracy ~ 1e-13 even for tiny D).

usage: python3 A6-falsify_ineq_large.py n [hp|scan|both] [n_random] [seed]
"""
import sys, math, time, random
import numpy as np
from mpmath import mp, mpf, cosh, cos, pi

mp.dps = 60


# ---------------------------------------------------------------- part A
def ratios(m, y):
    X = 2 * cosh(y); r = [None] * (m + 1)
    inv = mpf(0)
    for k in range(m, 0, -1):
        r[k] = ((m + k + 1) * inv + k * X) / (m - k + 1)
        inv = 1 / r[k]
    return r


def weights(m, y2, D):
    a = ratios(m, mpf(y2) + mpf(D)); b = ratios(m, mpf(y2))
    q = [mpf(1)] * (m + 1)
    for k in range(m, 0, -1):
        q[k - 1] = q[k] * a[k] / b[k]
    w = [(x - 1) ** 2 / (2 * x) for x in q]
    # L_0 < m D ?
    ok = mp.log(q[0]) < m * mpf(D)
    return [v / w[0] for v in w], ok


def R_hp(n, w, th):
    c2 = 2 * cos(th); T0, T1 = mpf(1), c2 / 2
    s = w[0]
    for k in range(1, n):
        s += 2 * (n - k) * w[k] * T1 / n
        T0, T1 = T1, c2 * T1 - T0
    return s


def fft_R(n, w):
    m = n - 1; N = 16 * n
    d = np.array([float(x) for x in w]) * (1 - np.arange(n) / n)
    arr = np.zeros(N); arr[:n] = d; arr[N - m:] = d[m:0:-1]
    R = np.fft.fft(arr).real
    E = 5 * math.log2(N) * 2.3e-16 * (2 * d.sum())
    return R[:N // 2 + 1], E, N


def part_hp(n, nr, seed):
    m = n - 1; ln = math.log(n); rng = random.Random(seed)
    y2s = [0, 1e-12, 1e-5, 1 / n, 1 / math.sqrt(n), 0.3, 1.0, 2.0, 0.5 * ln, 0.75 * ln, ln, 1.25 * ln, 1.5 * ln, 2 * ln]
    Ds = [1e-12, 1e-6, 1 / n ** 1.5, 1 / n, 5 / n, 0.1, 0.7, 3.0]
    P = [(a, b) for a in y2s for b in Ds]
    if nr < 0:                      # negative: random subsample of the structured set (for very large n)
        P = rng.sample(P, -nr); nr = 0
    for _ in range(nr):
        P.append((rng.choice([rng.uniform(0, 1), rng.uniform(0, 2 * ln)]), math.exp(rng.uniform(math.log(1e-4 / n), math.log(3)))))
    t0 = time.time(); best = None; neg = 0; maxdisc = 0; count = 0; badL = 0; minferm = None; Emax = 0
    for y2, D in P:
        w, ok = weights(m, y2, D)
        badL += (not ok)
        R, E, N = fft_R(n, w); count += len(R); Emax = max(Emax, E)
        i = int(np.argmin(R))
        z = np.arange(16, N // 2 + 1, 16)                   # indices of the zeros 2 pi l/n of F_n
        iz = int(z[np.argmin(R[z])])
        for j in {i, iz, N // 2}:
            v = R_hp(n, w, 2 * pi * j / N)
            maxdisc = max(maxdisc, abs(float(v) - R[j]))
            if v <= 0:
                neg += 1; print('NEGATIVE', n, y2, D, j / N, mp.nstr(v, 10))
        neg += int((R <= E).sum())
        if best is None or R[i] < best[0]:
            best = (R[i], y2, D, 2 * i / N)
        if minferm is None or R[iz] < minferm[0]:
            minferm = (R[iz], y2, D, 2 * iz / N)
    print('n=%d hp: %d pairs, %d grid values, FFT error bound %.1e, max |fft-60digits| %.1e, values <= error bound or negative: %d, L_0<mD violated %d'
          % (n, len(P), count, Emax, maxdisc, neg, badL))
    print('   min R = %.6e  2n*R = %.6f at y2=%.3g D=%.3g theta/pi=%.5f;  min at zeros of F_n: 2n*R = %.6f (y2=%.3g D=%.3g theta/pi=%.5f)  %.1fs'
          % (best[0], 2 * n * best[0], best[1], best[2], best[3], 2 * n * minferm[0], minferm[1], minferm[2], minferm[3], time.time() - t0))


# ---------------------------------------------------------------- part B
GLX, GLW = np.polynomial.legendre.leggauss(12)


def bk(m, y):
    X = 2 * np.cosh(y); S = 2 * np.sinh(y)
    B = np.zeros((m + 2,) + y.shape); q = np.zeros_like(y)
    for k in range(m, 0, -1):
        t1 = (m + k + 1) * q; t2 = k * X; den = t1 + t2
        B[k - 1] = (t1 * B[k + 1] + t2 * B[k] + k * S) / den
        q = (m - k + 1) / den
    return B[:m + 1]


def scan_R(n, y2, D, os=8, panels=2):
    """y2, D arrays -> (min over theta, argmin/pi)"""
    m = n - 1; L = 0
    for p in range(panels):
        h = D / panels
        nodes = (y2 + p * h)[None, :] + h[None, :] * (GLX[:, None] + 1) / 2
        L = L + np.tensordot(bk(m, nodes), GLW / 2, axes=(1, 0)) * h
    L0 = L[0]
    w = np.exp(L - L0) * (np.expm1(-L) / np.expm1(-L0)) ** 2     # (cosh L_k -1)/(cosh L_0 -1), overflow-free
    d = (1 - np.arange(n) / n)[:, None] * w
    N = os * n
    arr = np.zeros((N, d.shape[1])); arr[:n] = d; arr[N - m:] = d[m:0:-1]
    R = np.fft.rfft(arr, axis=0).real
    i = np.argmin(R, axis=0)
    return R[i, np.arange(R.shape[1])], 2 * i / N


def part_scan(n, seed):
    t0 = time.time(); ln = math.log(n); rng = np.random.default_rng(seed)
    block = max(8, int(60000 / n)); budget = 25.0
    ys = np.concatenate([[0.0], np.geomspace(1e-4, 3 * ln, 24)]); Ds = np.geomspace(1e-9, 6, 20)
    Y, DD = [a.ravel() for a in np.meshgrid(ys, Ds, indexing='ij')]
    vals = []; cnt = 0
    order = rng.permutation(len(Y))
    for s in range(0, len(Y), block):
        o = order[s:s + block]
        v, th = scan_R(n, Y[o], DD[o]); cnt += len(o)
        vals += [(v[j], Y[o][j], DD[o][j], th[j]) for j in range(len(o))]
        if time.time() - t0 > budget:
            break
    vals.sort()
    neg = sum(1 for v in vals if v[0] <= 0)
    # random local search (vectorised): perturb the best points in log-space, with y2 >= 1/n (stay away from the corner) and free
    out = []
    for ymin in (1e-6, 0.5 * ln, ln):
        pool = [v for v in vals if v[1] >= ymin][:6]
        if not pool:
            continue
        cur = min(pool)
        sig = 0.7
        while sig > 1e-3 and time.time() - t0 < budget + 25:
            y = np.maximum(ymin, cur[1] * np.exp(sig * rng.standard_normal(block))); D = np.clip(cur[2] * np.exp(sig * rng.standard_normal(block)), 1e-9, 8)
            v, th = scan_R(n, y, D); cnt += block
            neg += int((v <= 0).sum())
            j = int(np.argmin(v))
            if v[j] < cur[0]:
                cur = (v[j], y[j], D[j], th[j])
            else:
                sig *= 0.6
        out.append((ymin, cur))
    print('n=%d scan: %d (y2,D) pairs (each: min over %d thetas), negative: %d; grid minimum 2n*R=%.6f at y2=%.3g D=%.3g theta/pi=%.4f'
          % (n, cnt, 4 * n + 1, neg, 2 * n * vals[0][0], vals[0][1], vals[0][2], vals[0][3]))
    for ymin, c in out:
        print('   local search with y2 >= %.3g: 2n*R = %.6f at y2=%.4g D=%.3g theta/pi=%.4f' % (ymin, 2 * n * c[0], c[1], c[2], c[3]))
    print('   %.1fs' % (time.time() - t0))


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    mode = sys.argv[2] if len(sys.argv) > 2 else 'both'
    nr = int(sys.argv[3]) if len(sys.argv) > 3 else 20
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    if mode in ('hp', 'both'):
        part_hp(n, nr, seed)
    if mode in ('scan', 'both'):
        part_scan(n, seed)


if __name__ == '__main__':
    main()
