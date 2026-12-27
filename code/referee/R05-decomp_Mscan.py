#!/usr/bin/env python3
"""R05-decomp, part 4: a wide scan of the sign of M (eq:Mdef) and of the sums M_J of Proposition prop:products,
in particular for the n < 30 for which the paper does not claim M >= 0.

usage: python3 R05-decomp_Mscan.py NMIN NMAX

For each n: 54 values of C (48 log-spaced in [0.001, 1.999], and 2, 2.05, 2.5, 4, 10, 50); the potentials
P_k(C) = int_0^C tilde beta_k dC/C and the exponents tilde beta_k(C) are computed with 40 digits (mpmath) and then
rounded to double precision.  For all 1431 pairs C_1 > C_2:
    min_theta M(theta)/M(0),  Lambda_k = P_k(C_1)-P_k(C_2);
for all 1485 pairs zeta_1 >= zeta_2:  min_theta M_2(theta;zeta)/M_2(0;zeta);
for all multisets of size J = 3 and J = 4 from every 4th grid value: min_theta M_J(theta;zeta)/M_J(0;zeta).
The minima over theta are taken on 4096 equidistant points (FFT), all coefficients being nonnegative and normalised
to sum 1, so that the rounding error is about 1e-13.  Reported is the smallest value per n and where it occurs.
"""
import os
import sys
import time
import itertools
import importlib.util

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r05lib', os.path.join(here, 'R05-decomp_lib.py'))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
import mpmath as mp

t0 = time.time()
NMIN = int(sys.argv[1]) if len(sys.argv) > 1 else 3
NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 12
lib.set_dps(40)
NFFT = 4096

low = [mp.mpf(10) ** (mp.mpf(-3) + (mp.log10(mp.mpf('1.999')) + 3) * i / 47) for i in range(48)]
high = [mp.mpf(x) for x in ('2', '2.05', '2.5', '4', '10', '50')]
PTS = low + high
NP = len(PTS)
Cf = np.array([float(x) for x in PTS])


def minima(coef):
    """coef: array (N, m+1) of nonnegative coefficients a_k; returns min over the grid of
    (a_0 + 2 sum a_k cos k theta)/(a_0 + 2 sum a_k), and the argmin angle, for each row."""
    N, m1 = coef.shape
    out = np.empty(N)
    arg = np.empty(N)
    for s in range(0, N, 256):
        blk = coef[s:s + 256]
        tot = blk[:, 0] + 2 * blk[:, 1:].sum(axis=1)
        arr = np.zeros((blk.shape[0], NFFT))
        arr[:, 0] = blk[:, 0]
        arr[:, 1:m1] = blk[:, 1:]
        arr[:, NFFT - m1 + 1:] = blk[:, 1:][:, ::-1]
        vals = np.fft.fft(arr, axis=1).real[:, :NFFT // 2 + 1] / tot[:, None]
        j = vals.argmin(axis=1)
        out[s:s + 256] = vals[np.arange(blk.shape[0]), j]
        arg[s:s + 256] = 2 * np.pi * j / NFFT
    return out, arg


def logsinh(x):
    """log(sinh(x)) for x > 0 without overflow."""
    x = np.asarray(x, dtype=float)
    res = np.empty_like(x)
    small = x < 1.0
    res[small] = np.log(np.sinh(x[small]))
    res[~small] = x[~small] + np.log1p(-np.exp(-2 * x[~small])) - np.log(2.0)
    return res


print('n | min over pairs of min_theta M/M(0) (C_1, C_2, theta) | min M_2/M_2(0) (zeta_1, zeta_2, theta) | min M_3/M_3(0) | min M_4/M_4(0) | #negative')
neg_total = 0
for n in range(NMIN, NMAX + 1):
    m = n - 1
    pot = lib.Potentials(n)
    P = np.empty((NP, m + 1))
    TB = np.empty((NP, m + 1))
    for i, C in enumerate(PTS):
        lg, Pk, be, tb = pot.at(C)
        P[i] = [float(x) for x in Pk]
        TB[i] = [float(x) for x in tb]
    c = np.array([(n - k) / n for k in range(m + 1)])
    # ---- M for all pairs
    I, J = np.triu_indices(NP, 1)          # I < J, so C[J] > C[I]
    Lam = P[J] - P[I]                      # shape (pairs, m+1), >= 0
    Lam = np.maximum(Lam, 0.0)
    la = np.full(Lam.shape, -np.inf)
    pos = Lam > 0
    la[pos] = 2 * logsinh(Lam[pos] / 2)    # log(sinh^2(Lam/2)) ; cosh-1 = 2 sinh^2
    la += np.log(c)[None, :]
    la -= la.max(axis=1)[:, None]
    coefM = np.exp(la)
    mM, aM = minima(coefM)
    iM = mM.argmin()
    # ---- M_2 for all pairs including the diagonal
    I2, J2 = np.triu_indices(NP, 0)
    coef2 = c[None, :] * TB[I2] * TB[J2]
    m2, a2 = minima(coef2)
    i2 = m2.argmin()
    # ---- M_3, M_4 on a subgrid
    sub = list(range(0, NP, 4))
    res = {}
    for JJ in (3, 4):
        combos = np.array(list(itertools.combinations_with_replacement(sub, JJ)))
        co = np.tile(c, (len(combos), 1))
        for col in range(JJ):
            co = co * TB[combos[:, col]]
        mj, aj = minima(co)
        res[JJ] = (mj.min(), len(combos), int((mj < -1e-12).sum()))
    neg = int((mM < -1e-12).sum()) + int((m2 < -1e-12).sum()) + res[3][2] + res[4][2]
    neg_total += neg
    print('%3d | %.4e (C1=%.5g, C2=%.5g, theta=%.4f) | %.4e (%.5g, %.5g, theta=%.4f) | %.4e | %.4e | %d'
          % (n, mM[iM], Cf[J[iM]], Cf[I[iM]], aM[iM], m2[i2], Cf[J2[i2]], Cf[I2[i2]], a2[i2], res[3][0], res[4][0], neg))
    sys.stdout.flush()
print()
print('pairs per n: M %d, M_2 %d, M_3 %d, M_4 %d' % (len(I), len(I2), res[3][1], res[4][1]))
print('total number of negative minima (below -1e-12):', neg_total)
print('time %.1f s' % (time.time() - t0))
sys.exit(1 if neg_total else 0)
