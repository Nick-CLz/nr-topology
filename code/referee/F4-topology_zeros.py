#!/usr/bin/env python3
"""Referee F4-topology, script 5: a search for zeros of Phi(.; alpha, beta) on the sphere
(NUMERICAL, double precision; Proposition 8.2, the count (n-1)! and the index in Theorem 1.3(i), and
Theorem 1.3(iii)).

For given (alpha, beta) the system  Phi(a; alpha, beta) = 0, ||a||^2 = 1  is solved by a damped
Gauss-Newton (Levenberg-Marquardt) iteration from many random starting points.  Every limit point with
|Phi| < 1e-11 is a numerical zero; it is classified by its distance to the set of labelled regular
n-gons, and the sign of the real determinant of the differential restricted to (C a)^perp is computed.

Expected if Section 8 is right:
   * for (alpha, beta) in Q = [0,1]^2 (interior, edges, corners): all zeros are regular n-gons,
     all (n-1)! classes modulo rotation are found (if the sample is large enough), every determinant
     is positive;  runs that do not converge to a zero ("stalled") end in local minima of |F| > 0;
   * the same for 1 < alpha <= 2 if n is small (Theorem 1.3(iii); for n <= 29 the paper claims it for
     all alpha > 0, i.e. all H > -1, in Proposition 9.3);
   * POSITIVE CONTROL: for H < -1 the paper gives non-regular solutions (Proposition 9.3(i)).  Phi is a
     polynomial in (alpha, beta), and identity (8.3) holds for H < -1 as well, with alpha < 0; for odd n
     and the example "regular n-gon of radius sqrt(-1-H) with one vertex reflected" one gets
     (alpha, beta) = (-1/R^2, -1/(n-1)).  The search must find non-regular zeros there; this shows that
     it is able to detect them.

Usage:  python3 F4-topology_zeros.py [n ...]      (default: 3 4; run 5, 6 and 7 one at a time, 20-50 s each)
Needs no input files and writes nothing.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys
import time
import math
import itertools

import numpy as np

t0 = time.time()
ns = [int(v) for v in sys.argv[1:]] or [3, 4]
rng = np.random.default_rng(1234567)


def gammas(m):
    return {(k, l): math.factorial(m) // (math.factorial(l) * math.factorial(l + k) * math.factorial(m - 2 * l - k))
            for k in range(1, m + 1) for l in range(0, (m - k) // 2 + 1)}


def phi_and_jac(a, al, be, m, G):
    """a: (K,n) complex.  Returns Phi (K,m) and the Wirtinger matrices A, B (K,m,n):
    dPhi[v] = A v + B conj(v)."""
    K, n = a.shape
    t = np.abs(a) ** 2
    base = be + (1 - be) * t
    ab = al * be * (1 - be)
    Ph = np.empty((K, m), dtype=complex)
    A = np.empty((K, m, n), dtype=complex)
    B = np.empty((K, m, n), dtype=complex)
    for k in range(1, m + 1):
        g = np.zeros_like(t)
        dg = np.zeros_like(t)
        for l in range(0, (m - k) // 2 + 1):
            c = G[(k, l)] * ab ** l
            e = m - 2 * l - k
            g += c * t ** l * base ** e
            if l > 0:
                dg += c * l * t ** (l - 1) * base ** e
            if e > 0:
                dg += c * t ** l * e * base ** (e - 1) * (1 - be)
        ak = a ** k
        Ph[:, k - 1] = (ak * g).sum(axis=1)
        A[:, k - 1, :] = k * a ** (k - 1) * g + ak * dg * a.conj()
        B[:, k - 1, :] = ak * a * dg
    return Ph, A, B


def residual_and_jacobian(a, al, be, m, G):
    K, n = a.shape
    Ph, A, B = phi_and_jac(a, al, be, m, G)
    F = np.concatenate([Ph.real, Ph.imag, (np.sum(np.abs(a) ** 2, axis=1) - 1)[:, None]], axis=1)   # (K, 2m+1)
    J = np.empty((K, 2 * m + 1, 2 * n))
    S = A + B
    D = 1j * (A - B)
    J[:, :m, :n] = S.real
    J[:, m:2 * m, :n] = S.imag
    J[:, :m, n:] = D.real
    J[:, m:2 * m, n:] = D.imag
    J[:, 2 * m, :n] = 2 * a.real
    J[:, 2 * m, n:] = 2 * a.imag
    return F, J, Ph


def solve(a, al, be, m, G, iters=300):
    K, n = a.shape
    mu = np.full(K, 1e-2)
    F, J, _ = residual_and_jacobian(a, al, be, m, G)
    cost = np.sum(F ** 2, axis=1)
    eye = np.eye(2 * n)[None]
    for it in range(iters):
        JT = np.transpose(J, (0, 2, 1))
        H = JT @ J + mu[:, None, None] * eye
        gvec = (JT @ F[:, :, None])[:, :, 0]
        step = -np.linalg.solve(H, gvec[:, :, None])[:, :, 0]
        a2 = a + step[:, :n] + 1j * step[:, n:]
        F2, J2, _ = residual_and_jacobian(a2, al, be, m, G)
        cost2 = np.sum(F2 ** 2, axis=1)
        acc = cost2 < cost
        a = np.where(acc[:, None], a2, a)
        F = np.where(acc[:, None], F2, F)
        J = np.where(acc[:, None, None], J2, J)
        cost = np.where(acc, cost2, cost)
        mu = np.clip(np.where(acc, mu / 4, mu * 5), 1e-14, 1e8)
    return a, np.sqrt(cost)


def polygons(n):
    w = np.exp(2j * np.pi / n)
    rows = [[1.0] + [w ** p for p in perm] for perm in itertools.permutations(range(1, n))]
    return np.array(rows, dtype=complex) / np.sqrt(n)


def classify(a, P):
    ov = a @ P.conj().T
    idx = np.argmax(np.abs(ov), axis=1)
    o = ov[np.arange(a.shape[0]), idx]
    phase = o / np.abs(o)
    dS = np.linalg.norm(a - phase[:, None] * P[idx], axis=1)
    return idx, dS


def det_restricted(a, al, be, m, G):
    """Sign information: real determinant of dPhi(a) restricted to (C a)^perp, unitary basis by QR."""
    n = a.shape[0]
    _, A, B = phi_and_jac(a[None, :], al, be, m, G)
    A, B = A[0], B[0]
    Q, _ = np.linalg.qr(np.concatenate([a[:, None], rng.normal(size=(n, m)) + 1j * rng.normal(size=(n, m))], axis=1))
    U = Q[:, 1:]
    AU = A @ U
    BU = B @ U.conj()
    M = np.empty((2 * m, 2 * m))
    M[0::2, 0::2] = (AU + BU).real
    M[1::2, 0::2] = (AU + BU).imag
    M[0::2, 1::2] = (1j * (AU - BU)).real
    M[1::2, 1::2] = (1j * (AU - BU)).imag
    return np.linalg.det(M)


def starts(K, n):
    z = rng.normal(size=(K, n)) + 1j * rng.normal(size=(K, n))
    heavy = rng.random(K) < 0.4
    rad = np.exp(1.0 * rng.normal(size=(K, n)))
    z = np.where(heavy[:, None], rad * np.exp(2j * np.pi * rng.random((K, n))), z)
    return z / np.linalg.norm(z, axis=1)[:, None]


ok_all = True
for n in ns:
    m = n - 1
    G = gammas(m)
    P = polygons(n)
    nclass = P.shape[0]
    K = {3: 600, 4: 800, 5: 1500, 6: 1500}.get(n, 1500)
    print(f"\n===== n = {n}: (n-1)! = {nclass};  {K} random starts for each (alpha, beta) =====")
    print("  (alpha, beta)            | zeros found | regular | classes found | non-regular zeros | max dist of regular zeros"
          " | min det | stalled runs (min |F| among them)")
    plist = [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0),
             (0.0, 0.5), (1.0, 0.5), (0.5, 0.0), (0.5, 1.0),
             (0.5, 0.5), (0.9, 0.1), (0.05, 0.95), (1e-6, 1e-6), (1.0, 0.999),
             (1.5, 0.5), (2.0, 0.2), (2.0, 0.8), (10.0, 0.5), (100.0, 0.5)]
    if n >= 6:                                     # shorter list, to stay near one minute
        plist = [(0.0, 0.0), (1.0, 1.0), (0.0, 0.5), (1.0, 0.5), (0.5, 0.5), (0.9, 0.1), (2.0, 0.5)]
    for (al, be) in plist:
        a, res = solve(starts(K, n), al, be, m, G)
        Ph, _, _ = phi_and_jac(a, al, be, m, G)
        nphi = np.linalg.norm(Ph, axis=1)
        conv = (res < 1e-11) & (np.abs(np.linalg.norm(a, axis=1) - 1) < 1e-9)
        idx, dS = classify(a[conv], P)
        reg = dS < 1e-6
        nonreg = int((~reg).sum())
        classes = len(set(idx[reg].tolist()))
        dets = [det_restricted(v, al, be, m, G) for v in a[conv][reg][:200]]
        stalled = ~conv
        msg = f"{int(stalled.sum())}" + (f" ({res[stalled].min():.2g})" if stalled.any() else "")
        inQ = al <= 1
        flag = ""
        if nonreg > 0 or (len(dets) and min(dets) <= 0):
            flag = "   <-- CHECK"
            ok_all = False
        elif classes != nclass:
            flag = "   (not all classes were hit by this sample)"
        print(f"  ({al:8.3g}, {be:6.3g}) {'in Q ' if inQ else 'al>1 '}| {int(conv.sum()):6d} | {int(reg.sum()):6d} | {classes:4d}/{nclass:<4d} |"
              f" {nonreg:4d} | {dS[reg].max() if reg.any() else float('nan'):9.2e} | {min(dets) if dets else float('nan'):10.3e} | {msg}{flag}")

    # positive control: H < -1, odd n
    if n % 2 == 1:
        R2 = 1.0                                   # H = -1 - R^2 = -2
        al, be = -1.0 / R2, -1.0 / (n - 1)
        w = np.exp(2j * np.pi / n)
        ex = w ** np.arange(n)
        ex[0] = -ex[0]
        ex = ex / np.sqrt(n)
        Ph, _, _ = phi_and_jac(ex[None, :], al, be, m, G)
        a, res = solve(starts(K, n), al, be, m, G)
        conv = (res < 1e-11) & (np.abs(np.linalg.norm(a, axis=1) - 1) < 1e-9)
        idx, dS = classify(a[conv], P)
        nonreg = int((dS > 1e-6).sum())
        print(f"  positive control (H=-2: alpha={al:.3g}, beta={be:.3g}): |Phi| at the paper's example = {np.linalg.norm(Ph):.2e};"
              f"  search: {int(conv.sum())} zeros, of which NON-regular: {nonreg}")
        if nonreg == 0 or np.linalg.norm(Ph) > 1e-12:
            print("     <-- the positive control failed")
            ok_all = False

print(f"\nRESULT: {'ALL CHECKS PASSED' if ok_all else 'SOME CHECK NEEDS ATTENTION'}   ({time.time() - t0:.1f} s)")
sys.exit(0 if ok_all else 1)
