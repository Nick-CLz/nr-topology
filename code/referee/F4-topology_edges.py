#!/usr/bin/env python3
"""Referee F4-topology, script 6: the stability quotient at fixed parameter points (NUMERICAL, double).

Supplement to F4-topology_stability.py.  For fixed (alpha, beta) the quotient
        q_S(a) = dist(a, R_n ∩ S) / |Phi(a; alpha, beta)|,     a in S,
is maximised over the sphere (random samples, then hill climbing from the best samples; points closer
than 1e-6 to a regular n-gon are not admitted).  The parameter points are the corners, the midpoints of
the edges and the centre of Q = [0,1]^2, and points close to the corners:

   alpha -> 0               H -> infinity
   beta  -> 1               ||x||^2/(1+H) -> 0      (small x, or large H at fixed x)
   beta  -> 0               ||x||^2/(1+H) -> infinity (large x)

The table shows where the constant C_n of Theorem 1.3(ii) comes from: the values on the edge beta = 0
exceed all others.  For comparison the local constant 1/sigma_min of the differential restricted to
(C a*)^perp at the same parameters is printed (the limit of q_S at the polygons in the worst direction).

Usage:  python3 F4-topology_edges.py [n ...]      (default: 3 4 5 6; about 40 s)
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
ns = [int(v) for v in sys.argv[1:]] or [3, 4, 5, 6]
rng = np.random.default_rng(271828)


def gammas(m):
    return {(k, l): math.factorial(m) // (math.factorial(l) * math.factorial(l + k) * math.factorial(m - 2 * l - k))
            for k in range(1, m + 1) for l in range(0, (m - k) // 2 + 1)}


def Phi_batch(a, al, be, m, G):
    t = np.abs(a) ** 2
    out = np.empty((a.shape[0], m), dtype=complex)
    ab = al * be * (1 - be)
    base = be + (1 - be) * t
    for k in range(1, m + 1):
        g = np.zeros_like(t)
        for l in range(0, (m - k) // 2 + 1):
            g += G[(k, l)] * ab ** l * t ** l * base ** (m - 2 * l - k)
        out[:, k - 1] = (a ** k * g).sum(axis=1)
    return out


def polygons(n):
    w = np.exp(2j * np.pi / n)
    rows = [[1.0] + [w ** p for p in perm] for perm in itertools.permutations(range(1, n))]
    return np.array(rows, dtype=complex) / np.sqrt(n)


def dist_S(a, P):
    ov = a @ P.conj().T
    idx = np.argmax(np.abs(ov), axis=1)
    o = ov[np.arange(a.shape[0]), idx]
    absо = np.abs(o)
    phase = np.where(absо > 0, o / np.where(absо > 0, absо, 1), 1)
    return np.linalg.norm(a - phase[:, None] * P[idx], axis=1)


def normalize(a):
    return a / np.linalg.norm(a, axis=1)[:, None]


def samples(N, n):
    z = rng.normal(size=(N, n)) + 1j * rng.normal(size=(N, n))
    heavy = rng.random(N) < 0.5
    rad = np.exp(rng.choice([0.3, 1.0, 2.5], size=(N, 1)) * rng.normal(size=(N, n)))
    z = np.where(heavy[:, None], rad * np.exp(2j * np.pi * rng.random((N, n))), z)
    # some clustered configurations
    cl = rng.random(N) < 0.2
    centres = rng.normal(size=(N, 2)) + 1j * rng.normal(size=(N, 2))
    pick = rng.integers(0, 2, size=(N, n))
    zc = np.take_along_axis(centres, pick, axis=1) + 0.05 * (rng.normal(size=(N, n)) + 1j * rng.normal(size=(N, n)))
    z = np.where(cl[:, None], zc, z)
    return normalize(z)


def local_constant(n, al, be, G):
    m = n - 1
    w = np.exp(2j * np.pi / n)
    a = w ** np.arange(n) / np.sqrt(n)
    t = np.abs(a) ** 2
    A = np.empty((m, n), dtype=complex)
    B = np.empty((m, n), dtype=complex)
    base = be + (1 - be) * t
    for k in range(1, m + 1):
        g = np.zeros(n)
        dg = np.zeros(n)
        for l in range(0, (m - k) // 2 + 1):
            c = G[(k, l)] * (al * be * (1 - be)) ** l
            e = m - 2 * l - k
            g += c * t ** l * base ** e
            if l > 0:
                dg += c * l * t ** (l - 1) * base ** e
            if e > 0:
                dg += c * t ** l * e * base ** (e - 1) * (1 - be)
        A[k - 1] = k * a ** (k - 1) * g + a ** k * dg * a.conj()
        B[k - 1] = a ** (k + 1) * dg
    W = np.array([[a[j] * w ** (j * l) for l in range(1, m + 1)] for j in range(n)])
    AU = A @ W
    BU = B @ W.conj()
    M = np.empty((2 * m, 2 * m))
    M[0::2, 0::2] = (AU + BU).real
    M[1::2, 0::2] = (AU + BU).imag
    M[0::2, 1::2] = (1j * (AU - BU)).real
    M[1::2, 1::2] = (1j * (AU - BU)).imag
    return 1 / np.linalg.svd(M, compute_uv=False)[-1]


points = [("corner  H->inf, x large  ", 0.0, 0.0), ("corner  H->inf, x small  ", 0.0, 1.0),
          ("corner  H=0,    x large  ", 1.0, 0.0), ("corner  H=0,    x small  ", 1.0, 1.0),
          ("edge    beta=0  (x large)", 0.5, 0.0), ("edge    beta=1  (x small)", 0.5, 1.0),
          ("edge    alpha=0 (H->inf) ", 0.0, 0.5), ("edge    alpha=1 (H=0)    ", 1.0, 0.5),
          ("centre                   ", 0.5, 0.5),
          ("near corner (1e-9,1e-9)  ", 1e-9, 1e-9), ("near corner (1e-9,1-1e-9)", 1e-9, 1 - 1e-9),
          ("H=0, ||x||=0.1           ", 1.0, 1 / 1.01), ("H=0, ||x||=10            ", 1.0, 1 / 101.0),
          ("H=1e6, ||x||=1           ", 1 / (1 + 1e6), (1 + 1e6) / (2 + 1e6))]

for n in ns:
    m = n - 1
    G = gammas(m)
    P = polygons(n)
    N = {3: 20000, 4: 20000, 5: 12000, 6: 6000}.get(n, 3000)
    iters = {3: 1200, 4: 1500, 5: 2000, 6: 2000}.get(n, 1500)
    print(f"\n===== n = {n} =====")
    print("  parameter point            | alpha     beta       | sup q_S found | at distance | local constant 1/sigma_min")
    for (name, al, be) in points:
        a = samples(N, n)
        nphi = np.linalg.norm(Phi_batch(a, al, be, m, G), axis=1)
        d = dist_S(a, P)
        q = np.where(d > 1e-6, d / nphi, 0)
        order = np.argsort(-q)[:64]
        A_ = a[order].copy()
        cur = q[order].copy()
        step = np.full(len(order), 0.05)
        for it in range(iters):
            prop = normalize(A_ + step[:, None] * (rng.normal(size=A_.shape) + 1j * rng.normal(size=A_.shape)) / np.sqrt(2 * n))
            nphi = np.linalg.norm(Phi_batch(prop, al, be, m, G), axis=1)
            d = dist_S(prop, P)
            val = np.where((d > 1e-6) & (nphi > 0), d / np.where(nphi > 0, nphi, 1), 0)
            acc = val > cur
            A_[acc] = prop[acc]
            cur[acc] = val[acc]
            step = np.clip(np.where(acc, step * 1.3, step * 0.93), 1e-9, 0.5)
        j = int(np.argmax(cur))
        dj = dist_S(A_[j:j + 1], P)[0]
        print(f"  {name} | {al:9.3g} {be:10.6g} | {cur[j]:12.6g} | {dj:8.3g} | {local_constant(n, al, be, G):10.5g}")

print(f"\ntotal time {time.time() - t0:.1f} s")
