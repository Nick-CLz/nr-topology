#!/usr/bin/env python3
"""A6-falsify, extra: END-TO-END exact test of what the theorem is used for: positivity of the pair kernel of the shifted problem,
computed directly from the original radial functions (no h_k, no mapping of radii, no transfer theorem):

  f_k(r) = sum_b m!/(b!(b+k)!(m-2b-k)!) r^{2b+k} (H+1+r^2)^{m-2b-k}
  V_H(r,s,theta) = 1/2 [ (s/r)^m K(r,s) + (r/s)^m K(s,r) ],  K(r,s) = 1 + 2 sum_k c_k f_k(r)/f_k(s) cos(k theta)

must be > 0 for all r != s, H >= 0, theta.  r, s, H, cos(theta) rational -> V_H is an exact rational number.
Also tests the identity behind the criterion for random configurations x (all n points, Gaussian rationals on rational circles
are avoided by using float only for this part):  sum_j K(r_j, r_i, theta_j - theta_i) = n + 2 sum_k (c_k/f_k(r_i)) Re(e^{-ik theta_i} E_k).
Samples include r = 1/s (H = 0), r close to s, r < 1 < s, cos(theta) near the zeros of F_n.
usage: python3 A6-falsify_shifted.py n_lo n_hi samples seed
"""
import sys, math, random, time
from fractions import Fraction as Fr
import numpy as np


def f_all(m, r, H):
    A = H + 1 + r * r; F = math.factorial; pr = [Fr(1)]; pA = [Fr(1)]
    for _ in range(2 * m): pr.append(pr[-1] * r)
    for _ in range(m): pA.append(pA[-1] * A)
    return [sum(Fr(F(m), F(b) * F(b + k) * F(m - 2 * b - k)) * pr[2 * b + k] * pA[m - 2 * b - k] for b in range((m - k) // 2 + 1)) for k in range(m + 1)]


def main():
    lo, hi, S, seed = ([int(v) for v in sys.argv[1:]] + [3, 12, 40, 1][len(sys.argv) - 1:])[:4]
    rng = random.Random(seed); t0 = time.time(); tot = 0; bad = []; worst = None
    for n in range(lo, hi + 1):
        m = n - 1
        for _ in range(S):
            H = rng.choice([Fr(0), Fr(0), Fr(1, 100), Fr(3, 10), Fr(1), Fr(5), Fr(rng.randint(1, 2000), 100)])
            base = rng.choice([Fr(1), Fr(rng.randint(10, 300), 100), Fr(rng.randint(1, 100), 100), Fr(rng.randint(1, 3 * n))])
            kind = rng.randrange(4)
            if kind == 0: r, s = base * (1 + Fr(1, 10 ** rng.randint(2, 7))), base
            elif kind == 1 and base != 1: r, s = base, 1 / base
            else: r, s = base * Fr(rng.randint(101, 400), 100), base
            if r == s: continue
            fr, fs = f_all(m, r, H), f_all(m, s, H)
            q = (r / s) ** m
            for _ in range(6):
                l = rng.randint(1, n - 1); th = 2 * math.pi * l / n + rng.choice([0, 0, 1e-5, -1e-5, 1e-2 / n, -0.1 / n, 0.3 / n])
                c = Fr(math.cos(th)).limit_denominator(10 ** 8) if rng.random() < 0.9 else Fr(-1)
                T0, T1 = Fr(1), c; K1 = K2 = Fr(1)
                for k in range(1, m + 1):
                    w = 2 * Fr(n - k, n) * T1; K1 += w * fr[k] / fs[k]; K2 += w * fs[k] / fr[k]
                    T0, T1 = T1, 2 * c * T1 - T0
                V = (K1 / q + K2 * q) / 2; tot += 1
                if V <= 0: bad.append((n, H, r, s, c, float(V)))
                scale = float((q + 1 / q) / 2 - 1)                  # cosh(m log(r/s)) - 1
                v = float(V) / scale if scale > 0 else float('inf')
                if worst is None or v < worst[0]: worst = (v, n, float(H), float(r), float(s), float(c))
        print('n=%d: running total %d exact values of V_H, non-positive: %d  %.1fs' % (n, tot, len(bad), time.time() - t0), flush=True) if n % 5 == 0 or n == hi else None
    print('TOTAL: %d exact values, non-positive %d %s; smallest V_H/(cosh(m log(r/s)) - 1) = %.4g at n=%d H=%g r=%g s=%g cos=%g' % ((tot, len(bad), bad[:2]) + worst))
    # identity behind the pair criterion (float64)
    g = np.random.default_rng(seed); err = 0
    for n in (3, 5, 8):
        for H in (0.0, 0.7):
            m = n - 1; r = np.exp(g.normal(0, .5, n)); th = g.uniform(0, 2 * np.pi, n)
            fk = np.array([[float(v) for v in f_all(m, Fr(x).limit_denominator(10 ** 6), Fr(H).limit_denominator(100))] for x in r])
            r = np.array([float(Fr(x).limit_denominator(10 ** 6)) for x in r]); k = np.arange(1, m + 1); ck = 1 - k / n
            E = (fk[:, 1:] * np.exp(1j * np.outer(th, k))).sum(0)
            for i in range(n):
                lhs = sum(1 + 2 * (ck * fk[j, 1:] / fk[i, 1:] * np.cos(k * (th[j] - th[i]))).sum() for j in range(n))
                rhs = n + 2 * (ck / fk[i, 1:] * (np.exp(-1j * k * th[i]) * E).real).sum(); err = max(err, abs(lhs - rhs) / abs(rhs))
    print('identity sum_j K = n + 2 sum_k c_k Re(e^{-ik theta_i}E_k)/f_k(r_i): max relative error %.1e' % err)


if __name__ == '__main__':
    main()
