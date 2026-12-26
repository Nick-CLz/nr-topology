#!/usr/bin/env python3
"""Referee F4-topology, script 3: the stability estimate, Theorem 1.3(ii) (NUMERICAL, double precision,
and 60 digits for the part in the original variables).

The proof of (ii) claims: there is C_n with
        dist(a, R_n ∩ S) <= C_n |Phi(a; alpha, beta)|     for all a in S, (alpha, beta) in Q = [0,1]^2,
and the theorem follows by ||x|| dist(a, R_n) = dist(x, R_n) and identity (8.3).
This script examines the two quotients
        q_S = dist(a, R_n ∩ S) / |Phi|        (the claim in the proof)
        q   = dist(a, R_n)     / |Phi|        (= dist(x,R_n) / right-hand side of the theorem without C_n)
for
  (a) random points of the sphere (several radial distributions, points at the centre),
  (b) near-degenerate configurations (clusters, coincident points, unions of smaller regular polygons with
      different radii, regular (n-1)-gon plus the centre, points on a line, one dominant point),
  (c) perturbations of regular n-gons of size 1e-1 ... 1e-6,
with (alpha, beta) uniform in Q, on the edges, at the corners, and log-uniformly close to the edges
(alpha -> 0: H -> infinity;  beta -> 0: ||x||^2/(1+H) -> infinity;  beta -> 1: ||x||^2/(1+H) -> 0),
followed by a hill-climbing maximisation of q_S started at the best samples and at local minima of
|Phi| on the sphere found by a Levenberg-Marquardt iteration.  It also computes the local
constant 1/sigma_min of the differential restricted to (C a*)^perp on a grid of Q: every admissible C_n
is at least  max_Q 1/sigma_min.

Finally (part "original variables") the inequality of Theorem 1.3(ii) is evaluated directly from its
statement, with E_k from the polynomial formula of Section 8.2, for H in {0,...,1e12} and
||x|| in {1e-6,...,1e6}.

Usage:  python3 F4-topology_stability.py [n ...]        (default: 2 3 4 5 6, about 35 s; run 7 and 8 one at a time)
The distance uses all (n-1)! labellings, so n <= 8 is practical.  Needs no input files, writes nothing.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"          # one core only (the machine is shared); must precede the import of numpy
import sys
import time
import math
import itertools

import numpy as np
import mpmath as mp

t0 = time.time()
ns = [int(v) for v in sys.argv[1:]] or [2, 3, 4, 5, 6]
rng = np.random.default_rng(31415)


def gammas(m):
    return {(k, l): math.factorial(m) // (math.factorial(l) * math.factorial(l + k) * math.factorial(m - 2 * l - k))
            for k in range(1, m + 1) for l in range(0, (m - k) // 2 + 1)}


def Phi_batch(a, al, be, m, G):
    """a: (N,n) complex, al, be: (N,) -> (N,m) complex, formula (8.1)."""
    t = np.abs(a) ** 2
    out = np.empty((a.shape[0], m), dtype=complex)
    ab = (al * be * (1 - be))[:, None]
    base = be[:, None] + (1 - be)[:, None] * t
    for k in range(1, m + 1):
        g = np.zeros_like(t)
        for l in range(0, (m - k) // 2 + 1):
            g += G[(k, l)] * ab ** l * t ** l * base ** (m - 2 * l - k)
        out[:, k - 1] = (a ** k * g).sum(axis=1)
    return out


def phi_and_jac(a, al, be, m, G):
    """a: (K,n) complex, scalar al, be.  Phi (K,m) and the Wirtinger matrices A, B (K,m,n)."""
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


def lm_local_minima(a, al, be, m, G, weight=30.0, iters=400):
    """Levenberg-Marquardt for the residual (Phi(a), weight*(||a||^2-1)): local minima of |Phi| on the
    sphere (up to the penalty).  Returns the end points, normalised to the sphere."""
    K, n = a.shape

    def res_jac(a):
        Ph, A, B = phi_and_jac(a, al, be, m, G)
        F = np.concatenate([Ph.real, Ph.imag, weight * (np.sum(np.abs(a) ** 2, axis=1) - 1)[:, None]], axis=1)
        J = np.empty((K, 2 * m + 1, 2 * n))
        S_ = A + B
        D_ = 1j * (A - B)
        J[:, :m, :n] = S_.real
        J[:, m:2 * m, :n] = S_.imag
        J[:, :m, n:] = D_.real
        J[:, m:2 * m, n:] = D_.imag
        J[:, 2 * m, :n] = 2 * weight * a.real
        J[:, 2 * m, n:] = 2 * weight * a.imag
        return F, J

    mu = np.full(K, 1e-2)
    F, J = res_jac(a)
    cost = np.sum(F ** 2, axis=1)
    eye = np.eye(2 * n)[None]
    for it in range(iters):
        JT = np.transpose(J, (0, 2, 1))
        step = -np.linalg.solve(JT @ J + mu[:, None, None] * eye, (JT @ F[:, :, None]))[:, :, 0]
        a2 = a + step[:, :n] + 1j * step[:, n:]
        F2, J2 = res_jac(a2)
        cost2 = np.sum(F2 ** 2, axis=1)
        acc = cost2 < cost
        a = np.where(acc[:, None], a2, a)
        F = np.where(acc[:, None], F2, F)
        J = np.where(acc[:, None, None], J2, J)
        cost = np.where(acc, cost2, cost)
        mu = np.clip(np.where(acc, mu / 4, mu * 5), 1e-14, 1e8)
    return normalize(a)


def polygons(n):
    """(n-1)! labelled regular n-gons of norm 1, one for each class modulo rotation."""
    w = np.exp(2j * np.pi / n)
    rows = []
    for perm in itertools.permutations(range(1, n)):
        rows.append([1.0] + [w ** p for p in perm])
    return np.array(rows, dtype=complex) / np.sqrt(n)


def distances(a, P, chunk=400):
    """dist(a, R_n ∩ S) and dist(a, R_n) for unit vectors a (rows); R_n = all labelled regular n-gons."""
    dS = np.empty(a.shape[0])
    dC = np.empty(a.shape[0])
    Pc = P.conj().T
    for i in range(0, a.shape[0], chunk):
        b = a[i:i + chunk]
        ov = b @ Pc                                   # <a, b_sigma>
        idx = np.argmax(np.abs(ov), axis=1)
        o = ov[np.arange(b.shape[0]), idx]
        best = P[idx]
        absо = np.abs(o)
        # residual vectors (no cancellation near the polygons)
        phase = np.where(absо > 0, o / np.where(absо > 0, absо, 1), 1)
        dS[i:i + chunk] = np.linalg.norm(b - phase[:, None] * best, axis=1)
        dC[i:i + chunk] = np.linalg.norm(b - o[:, None] * best, axis=1)
    return dS, dC


def normalize(a):
    return a / np.linalg.norm(a, axis=1)[:, None]


def sample_params(N):
    al = rng.random(N)
    be = rng.random(N)
    mode = rng.integers(0, 10, N)
    # edges and corners
    al = np.where(mode == 0, 0.0, al)
    al = np.where(mode == 1, 1.0, al)
    be = np.where(mode == 2, 0.0, be)
    be = np.where(mode == 3, 1.0, be)
    corner = mode == 4
    al = np.where(corner, rng.integers(0, 2, N).astype(float), al)
    be = np.where(corner, rng.integers(0, 2, N).astype(float), be)
    # log-uniformly close to the edges
    e1 = 10.0 ** rng.uniform(-14, 0, N)
    e2 = 10.0 ** rng.uniform(-14, 0, N)
    al = np.where(mode == 5, e1, al)
    be = np.where(mode == 6, e2, be)
    be = np.where(mode == 7, 1 - e2, be)
    both = mode == 8
    al = np.where(both, e1, al)
    be = np.where(both, np.where(rng.random(N) < 0.5, e2, 1 - e2), be)
    return al, be


def sample_generic(N, n):
    kind = rng.integers(0, 4, N)
    z = rng.normal(size=(N, n)) + 1j * rng.normal(size=(N, n))
    sig = np.array([0.0, 0.5, 1.5, 4.0])[kind]
    rad = np.exp(sig[:, None] * rng.normal(size=(N, n)))
    a = np.where((kind == 0)[:, None], z, rad * np.exp(2j * np.pi * rng.random((N, n))))
    # put some points exactly at the centre
    zero = (rng.random((N, n)) < 0.1) & (rng.random(N) < 0.3)[:, None]
    zero[:, 0] = False
    a = np.where(zero, 0, a)
    return normalize(a)


def sample_degenerate(N, n):
    out = np.empty((N, n), dtype=complex)
    for i in range(N):
        kind = rng.integers(0, 7)
        eps = 10.0 ** rng.uniform(-8, -1)
        if kind == 0:                                   # c clusters of (nearly) coincident points
            c = rng.integers(1, max(2, n))
            centres = rng.normal(size=c) + 1j * rng.normal(size=c)
            v = centres[rng.integers(0, c, n)] + eps * (rng.normal(size=n) + 1j * rng.normal(size=n))
        elif kind == 1:                                 # regular (n-1)-gon and one point at/near the centre
            v = np.concatenate([np.exp(2j * np.pi * np.arange(n - 1) / max(1, n - 1)), [eps * rng.normal()]])
        elif kind == 2:                                 # union of regular d-gons with different radii, d | n
            ds = [d for d in range(1, n) if n % d == 0]
            d = ds[rng.integers(0, len(ds))]
            parts = []
            for q in range(n // d):
                r = math.exp(rng.normal() * rng.choice([0.01, 0.3, 2.0]))
                ph = rng.uniform(0, 2 * np.pi) if rng.random() < 0.5 else 2 * np.pi * q / n
                parts.append(r * np.exp(1j * ph) * np.exp(2j * np.pi * np.arange(d) / d))
            v = np.concatenate(parts)
        elif kind == 3:                                 # all points on one circle, arbitrary angles
            v = np.exp(2j * np.pi * rng.random(n))
        elif kind == 4:                                 # collinear points
            v = rng.normal(size=n).astype(complex)
        elif kind == 5:                                 # one dominant point
            v = eps * (rng.normal(size=n) + 1j * rng.normal(size=n))
            v[0] = 1.0
        else:                                           # regular n-gon with one vertex moved radially / removed
            v = np.exp(2j * np.pi * np.arange(n) / n).astype(complex)
            v[rng.integers(0, n)] *= rng.choice([0.0, eps, 1 - eps, 1 + eps, 1 / eps])
        v = v + 0j
        rng.shuffle(v)
        out[i] = v
    return normalize(out)


def sample_near_regular(N, n, P):
    idx = rng.integers(0, P.shape[0], N)
    eps = 10.0 ** rng.integers(-6, 0, N).astype(float)
    pert = rng.normal(size=(N, n)) + 1j * rng.normal(size=(N, n))
    pert = normalize(pert)
    ph = np.exp(2j * np.pi * rng.random(N))
    return normalize(ph[:, None] * P[idx] + eps[:, None] * pert), eps


def jac_restricted(n, al, be, G, with_basis=False):
    """Real 2m x 2m matrix of d_a Phi(a*; al, be) restricted to (C a*)^perp, a*_j = w^j/sqrt(n),
    with respect to the orthonormal basis W_{jl} = a*_j w^{jl} (l=1..m) of the complement."""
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
    if with_basis:
        return M, a, W
    return M


summary = []
for n in ns:
    tn = time.time()
    m = n - 1
    G = gammas(m)
    P = polygons(n)
    nclass = P.shape[0]
    assert nclass == math.factorial(n - 1)
    Nper = {2: 60000, 3: 60000, 4: 60000, 5: 40000, 6: 20000, 7: 6000, 8: 1200}.get(n, 1000)

    print(f"\n===== n = {n}   ((n-1)! = {nclass} classes of labelled regular n-gons) =====")
    best = []
    stats = {}
    for name in ("generic", "degenerate", "near-regular"):
        if name == "generic":
            a = sample_generic(Nper, n)
        elif name == "degenerate":
            a = sample_degenerate(Nper // 2, n)
        else:
            a, eps = sample_near_regular(Nper, n, P)
        al, be = sample_params(a.shape[0])
        ph = Phi_batch(a, al, be, m, G)
        nphi = np.linalg.norm(ph, axis=1)
        dS, dC = distances(a, P)
        ok = dS > 1e-7                    # exclude exact polygons / rounding-dominated points
        qS = np.where(ok, dS / np.where(nphi > 0, nphi, np.nan), 0)
        q = np.where(ok, dC / np.where(nphi > 0, nphi, np.nan), 0)
        i = int(np.nanargmax(qS))
        stats[name] = (float(np.nanmax(qS)), float(np.nanmax(q)), float(np.nanmin(np.where(ok, nphi, np.inf))))
        print(f"  {name:12s}: {a.shape[0]:6d} samples   max q_S = {stats[name][0]:.6g}   max q = {stats[name][1]:.6g}"
              f"   (at alpha={al[i]:.3g}, beta={be[i]:.3g}, dist={dS[i]:.3g}, |Phi|={nphi[i]:.3g})")
        if np.isnan(qS).any() or np.isinf(qS).any():
            print("     WARNING: a sample with Phi = 0 away from the regular n-gons was found")
        order = np.argsort(-np.nan_to_num(qS))[:24]
        for j in order:
            best.append((qS[j], a[j].copy(), al[j], be[j]))
        if name == "near-regular":
            for e in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
                sel = np.isclose(eps, e) & ok
                if sel.any():
                    print(f"       perturbation {e:.0e}: max q_S = {np.nanmax(qS[sel]):.6g}   min q_S = {np.nanmin(qS[sel]):.6g}")

    # far field: how small can |Phi| be away from the regular polygons?
    a = sample_generic(Nper, n)
    al, be = sample_params(a.shape[0])
    nphi = np.linalg.norm(Phi_batch(a, al, be, m, G), axis=1)
    dS, _ = distances(a, P)
    far = dS > 0.25
    print(f"  far field (dist > 0.25): min |Phi| = {nphi[far].min():.4g},   max q_S = {(dS[far] / nphi[far]).max():.6g}")

    # hill climbing from the best samples (points closer than 1e-6 to a polygon are not admitted)
    # 24 best samples of each of the three families
    best.sort(key=lambda r: -r[0])
    best = best[:72]
    # ... and local minima of |Phi| on the sphere (Levenberg-Marquardt from random starts) on the edge
    # beta = 0, where all large quotients were found, and at an interior point
    Klm = {3: 300, 4: 300, 5: 400, 6: 400, 7: 400, 8: 300}.get(n, 0)
    if Klm:
        for (al0, be0) in ((0.5, 0.0), (0.5, 0.5)):
            amin = lm_local_minima(sample_generic(Klm, n), al0, be0, m, G)
            alv = np.full(Klm, al0)
            bev = np.full(Klm, be0)
            nphi = np.linalg.norm(Phi_batch(amin, alv, bev, m, G), axis=1)
            dS, dC = distances(amin, P)
            okm = dS > 0.05
            near = (~okm) & (dS > 1e-9)
            if okm.any():
                qm = dS[okm] / nphi[okm]
                print(f"  local minima of |Phi| on the sphere at (alpha,beta)=({al0},{be0}), LM from {Klm} starts: "
                      f"{int(okm.sum())} runs end at distance > 0.05 from the polygons; there min |Phi| = {nphi[okm].min():.4g},"
                      f" max q_S = {qm.max():.6g}   ({int(near.sum())} further runs were still approaching a polygon)")
                order = np.argsort(-qm)[:36]
                for j in order:
                    best.append((qm[j], amin[okm][j].copy(), al0, be0))
            else:
                print(f"  local minima of |Phi| on the sphere at (alpha,beta)=({al0},{be0}), LM from {Klm} starts: "
                      f"all runs end within 0.05 of a regular n-gon (largest distance {dS.max():.2g}, largest |Phi| {nphi.max():.2g})")
    A_ = np.array([b[1] for b in best])
    AL = np.array([b[2] for b in best])
    BE = np.array([b[3] for b in best])
    cur = np.array([b[0] for b in best])
    step = np.full(len(best), 0.05)
    iters = {2: 400, 3: 4000, 4: 4000, 5: 6000, 6: 6000, 7: 5000, 8: 1500}.get(n, 200)
    for it in range(iters):
        K = len(best)
        prop = normalize(A_ + step[:, None] * (rng.normal(size=A_.shape) + 1j * rng.normal(size=A_.shape)) / np.sqrt(2 * n))
        freeze = rng.random(K) < 0.3
        al2 = np.clip(AL + np.where(freeze, 0, step * rng.normal(size=K)), 0, 1)
        be2 = np.clip(BE + np.where(freeze, 0, step * rng.normal(size=K)), 0, 1)
        nphi = np.linalg.norm(Phi_batch(prop, al2, be2, m, G), axis=1)
        dS, _ = distances(prop, P)
        val = np.where((dS > 1e-6) & (nphi > 0), dS / np.where(nphi > 0, nphi, 1), 0)
        acc = val > cur
        A_[acc] = prop[acc]
        AL[acc] = al2[acc]
        BE[acc] = be2[acc]
        cur[acc] = val[acc]
        step = np.where(acc, step * 1.3, step * 0.93)
        step = np.clip(step, 1e-9, 0.5)
    j = int(np.argmax(cur))
    dSj, dCj = distances(A_[j:j + 1], P)
    nphij = np.linalg.norm(Phi_batch(A_[j:j + 1], AL[j:j + 1], BE[j:j + 1], m, G), axis=1)
    print(f"  hill climbing ({iters} iterations, {len(best)} starts): sup q_S found = {cur.max():.6g}  (q = {dCj[0] / nphij[0]:.6g})"
          f"   at alpha={AL[j]:.4g}, beta={BE[j]:.4g}, dist(a, R_n∩S)={dSj[0]:.3g}, |Phi|={nphij[0]:.4g}")
    aj = A_[j] * np.exp(-1j * np.angle(A_[j][np.argmax(np.abs(A_[j]))]))
    od = np.argsort(-np.abs(aj))
    print("     maximiser: |a_j| = " + " ".join(f"{v:.4f}" for v in np.abs(aj)[od])
          + "   arg/2pi = " + " ".join(f"{v:+.4f}" for v in np.angle(aj)[od] / (2 * np.pi)))
    print(f"     spread of the {len(best)} hill-climbing results: min {cur.min():.5g}, median {np.median(cur):.5g}, max {cur.max():.5g}")

    # local constant: 1/sigma_min of the restricted differential on a grid of Q
    gridn = 81 if n <= 5 else 41
    smin = np.inf
    arg = None
    smin_edges = {}
    for i in range(gridn):
        for jx in range(gridn):
            al0 = i / (gridn - 1)
            be0 = jx / (gridn - 1)
            s = np.linalg.svd(jac_restricted(n, al0, be0, G), compute_uv=False)
            if s[-1] < smin:
                smin = s[-1]
                arg = (al0, be0)
    for (al0, be0) in ((0, 0), (0, 1), (1, 0), (1, 1), (0.5, 0.5), (1e-12, 1e-12), (1, 1 - 1e-12)):
        smin_edges[(al0, be0)] = np.linalg.svd(jac_restricted(n, al0, be0, G), compute_uv=False)[-1]
    print(f"  local constant: min over a {gridn}x{gridn} grid of Q of sigma_min = {smin:.6g} at (alpha,beta)={arg}"
          f"   =>  C_n >= {1 / smin:.6g}")
    print("     sigma_min at special points: " + ", ".join(f"{k}: {v:.4g}" for k, v in smin_edges.items()))
    # consistency of the local constant with the function itself: move from a* along the weakest
    # singular direction of the restricted differential at the minimising (alpha, beta)
    M, astar, W = jac_restricted(n, arg[0], arg[1], G, with_basis=True)
    _, sv, Vt = np.linalg.svd(M)
    c = Vt[-1][0::2] + 1j * Vt[-1][1::2]
    vdir = W @ c
    line = []
    for e in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5):
        ae = normalize((astar + e * vdir)[None, :])
        nphi = np.linalg.norm(Phi_batch(ae, np.array([arg[0]]), np.array([arg[1]]), m, G), axis=1)
        dS, _ = distances(ae, P)
        line.append(f"{e:.0e}: {dS[0] / nphi[0]:.6g}")
    print("     q_S along the weakest direction at that (alpha,beta), step -> quotient:  " + ",  ".join(line)
          + f"   (limit 1/sigma_min = {1 / sv[-1]:.6g})")
    allmax = max(max(v[0] for v in stats.values()), float(cur.max()))
    summary.append((n, allmax, 1 / smin, arg, time.time() - tn))

print("\n===== Summary (NUMERICAL, double precision) =====")
print(" n | largest q_S found (samples + hill climbing) | max_Q 1/sigma_min (lower bound for C_n) | ratio | seconds")
for (n, allmax, loc, arg, sec) in summary:
    print(f"{n:2d} | {allmax:14.6g} | {loc:14.6g} at {arg} | {allmax / loc:6.3f} | {sec:5.1f}")

# ------------------------------------------------------------------ original variables
print("\n===== Theorem 1.3(ii) in the original variables (NUMERICAL, 60 digits) =====")
mp.mp.dps = 60
import random
prng = random.Random(2718)


def E_poly(xs, Hv, m):
    out = []
    for k in range(1, m + 1):
        s = mp.mpc(0)
        for xj in xs:
            t = abs(xj) ** 2
            inner = mp.mpf(0)
            for l in range(0, (m - k) // 2 + 1):
                g = mp.factorial(m) / (mp.factorial(l) * mp.factorial(l + k) * mp.factorial(m - 2 * l - k))
                inner += g * t ** l * (Hv + 1 + t) ** (m - 2 * l - k)
            s += xj ** k * inner
        out.append(s)
    return out


def dist_to_Rn(xs, n):
    """Euclidean distance of x to the cone of labelled regular n-gons (all radii, rotations, labellings)."""
    w = mp.e ** (2j * mp.pi / n)
    nrm2 = sum(abs(v) ** 2 for v in xs)
    bestov = mp.mpf(0)
    for perm in itertools.permutations(range(1, n)):
        ov = abs(xs[0] + sum(xs[j + 1] * mp.conj(w ** perm[j]) for j in range(n - 1))) ** 2 / n
        bestov = max(bestov, ov)
    return mp.sqrt(max(nrm2 - bestov, 0))


for n in [v for v in ns if v <= 5]:
    m = n - 1
    lo, hi = mp.inf, mp.mpf(0)
    lo_shape, hi_shape = mp.inf, mp.mpf(0)
    cnt = 0
    for shape_id in range(6):
        if shape_id < 3:
            shape = [mp.mpc(prng.gauss(0, 1), prng.gauss(0, 1)) for _ in range(n)]
        elif shape_id == 3:       # perturbed regular polygon
            shape = [mp.e ** (2j * mp.pi * j / n) * (1 + mp.mpf('0.001') * mp.mpc(prng.gauss(0, 1), prng.gauss(0, 1))) for j in range(n)]
        elif shape_id == 4:       # two coincident points
            shape = [mp.mpc(prng.gauss(0, 1), prng.gauss(0, 1)) for _ in range(n)]
            shape[1] = shape[0]
        else:                     # a point at the centre
            shape = [mp.mpc(prng.gauss(0, 1), prng.gauss(0, 1)) for _ in range(n)]
            shape[0] = mp.mpc(0)
        nrm = mp.sqrt(sum(abs(v) ** 2 for v in shape))
        shape = [v / nrm for v in shape]
        d0 = dist_to_Rn(shape, n)
        ratios = []
        for Hs in ('0', '1e-6', '1', '1e3', '1e6', '1e12'):
            for sc in ('1e-6', '1e-3', '1', '1e3', '1e6'):
                Hv, s = mp.mpf(Hs), mp.mpf(sc)
                xs = [s * v for v in shape]
                nx = s
                E = E_poly(xs, Hv, m)
                rhs = nx * mp.sqrt(sum(abs(E[k - 1]) ** 2 / (nx ** (2 * k) * (1 + Hv + nx ** 2) ** (2 * (m - k)))
                                       for k in range(1, m + 1)))
                ratios.append(s * d0 / rhs)
                cnt += 1
        lo, hi = min(lo, min(ratios)), max(hi, max(ratios))
        print(f"  n={n} shape {shape_id}: dist(a,R_n)={mp.nstr(d0, 4):>9}   LHS/RHS over 30 pairs (H, ||x||): "
              f"min {mp.nstr(min(ratios), 5)}, max {mp.nstr(max(ratios), 5)}")
    print(f"  n={n}: {cnt} evaluations, LHS/RHS in [{mp.nstr(lo, 5)}, {mp.nstr(hi, 5)}]")

print(f"\ntotal time {time.time() - t0:.1f} s")
