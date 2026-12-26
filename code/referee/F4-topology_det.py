#!/usr/bin/env python3
"""Referee F4-topology, script 2: Lemma 8.1 (nondegeneracy), formula (8.4), and the sign of the determinant
of the intrinsic derivative in the proof of Theorem 1.3(i).

For a labelled regular n-gon a* on the unit sphere of C^n (random labelling, random rotation) and
parameters (alpha, beta) the script builds the Wirtinger matrices
      A = (d Phi_k / d a_j),      B = (d Phi_k / d conj(a_j))          (m x n, m = n-1)
of Phi(.; alpha, beta) from formula (8.1), so that d Phi[v] = A v + B conj(v), and checks

  (1) the analytic derivative against central differences                       (NUMERICAL, 40 digits)
  (2) A a* = 0 and B conj(a*) = 0, i.e. C a* is contained in the kernel         (NUMERICAL)
  (3) the restriction to Pi = (C a*)^perp is injective: smallest singular value > 0
      (singular values in double precision, reported for (alpha, beta) in Q only)
  (4) the real determinant of the restriction, with respect to a unitary basis of Pi and the
      standard basis of C^m (both with the complex orientation), is POSITIVE
  (5) this determinant equals the closed form which follows from the proof of Lemma 8.1:
         prod_{k=1}^m (n R^k)^2 * prod_{k<n-k} (a_k a_{n-k} - b_k b_{n-k})^2 * prod_{2k=n} (a_k^2 - b_k^2),
      R = n^{-1/2}, tau = R^2, a_k = k g_k(tau) + tau g_k'(tau), b_k = tau g_k'(tau)
  (6) for beta = 1 the matrix B vanishes (the derivative is complex linear)

Parameters: the four corners and the four edges of Q = [0,1]^2, random interior points, and also
alpha > 1 (formula (8.4) and Lemma 8.3 are stated for all alpha >= 0).
The unitary basis of Pi in (4) is produced by Gram-Schmidt from random vectors, so that the test does not
use the Fourier basis of the proof.  Everything is NUMERICAL with 40 significant digits.
The script needs no input files and writes nothing.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"          # one core only (the machine is shared); must precede the import of numpy
import sys
import time
import random

import mpmath as mp
import numpy as np

mp.mp.dps = 40
t0 = time.time()
rng = random.Random(8126)
ok_all = True


def gam(m, k, l):
    return mp.factorial(m) / (mp.factorial(l) * mp.factorial(l + k) * mp.factorial(m - 2 * l - k))


def g_and_dg(m, k, al, be, tau):
    """g_k(tau) and g_k'(tau) for g_k(tau) = sum_l gamma al^l [be(1-be)]^l tau^l (be+(1-be)tau)^{m-2l-k}."""
    g = mp.mpf(0)
    dg = mp.mpf(0)
    base = be + (1 - be) * tau
    for l in range(0, (m - k) // 2 + 1):
        c = gam(m, k, l) * al ** l * (be * (1 - be)) ** l
        e = m - 2 * l - k
        g += c * tau ** l * base ** e
        t = mp.mpf(0)
        if l > 0:
            t += l * tau ** (l - 1) * base ** e
        if e > 0:
            t += tau ** l * e * base ** (e - 1) * (1 - be)
        dg += c * t
    return g, dg


def Phi(a, al, be, m):
    out = []
    for k in range(1, m + 1):
        s = mp.mpc(0)
        for aj in a:
            g, _ = g_and_dg(m, k, al, be, abs(aj) ** 2)
            s += aj ** k * g
        out.append(s)
    return out


def wirtinger(a, al, be, m):
    n = len(a)
    A = mp.zeros(m, n)
    B = mp.zeros(m, n)
    for k in range(1, m + 1):
        for j, aj in enumerate(a):
            g, dg = g_and_dg(m, k, al, be, abs(aj) ** 2)
            A[k - 1, j] = k * aj ** (k - 1) * g + aj ** k * dg * mp.conj(aj)
            B[k - 1, j] = aj ** (k + 1) * dg
    return A, B


def unitary_basis_of_Pi(astar):
    """m orthonormal vectors spanning (C a*)^perp, from random vectors (Gram-Schmidt)."""
    n = len(astar)
    basis = [list(astar)]
    out = []
    while len(out) < n - 1:
        v = [mp.mpc(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(n)]
        for b in basis:
            ip = sum(v[i] * mp.conj(b[i]) for i in range(n))
            v = [v[i] - ip * b[i] for i in range(n)]
        nv = mp.sqrt(sum(abs(c) ** 2 for c in v))
        v = [c / nv for c in v]
        basis.append(v)
        out.append(v)
    return out


def real_matrix(A, B, U):
    """Real 2m x 2m matrix of c -> A U c + B conj(U) conj(c) in the bases (Re c, Im c) -> (Re w, Im w),
    ordered (Re c_1, Im c_1, Re c_2, ...), which is the complex orientation on both sides."""
    m = A.rows
    n = A.cols
    Um = mp.matrix(n, m)
    for l in range(m):
        for i in range(n):
            Um[i, l] = U[l][i]
    AU = A * Um
    BU = B * Um.apply(mp.conj)
    M = mp.zeros(2 * m, 2 * m)
    for r in range(m):
        for c in range(m):
            p_, q_ = AU[r, c], BU[r, c]
            # w = p c + q conj(c): c = s + i t -> w = (p+q) s + i (p-q) t
            col_re = p_ + q_
            col_im = 1j * (p_ - q_)
            M[2 * r, 2 * c] = mp.re(col_re)
            M[2 * r + 1, 2 * c] = mp.im(col_re)
            M[2 * r, 2 * c + 1] = mp.re(col_im)
            M[2 * r + 1, 2 * c + 1] = mp.im(col_im)
    return M


def closed_form(n, al, be):
    m = n - 1
    R = 1 / mp.sqrt(n)
    tau = R ** 2
    a = {}
    b = {}
    for k in range(1, m + 1):
        g, dg = g_and_dg(m, k, al, be, tau)
        a[k] = k * g + tau * dg
        b[k] = tau * dg
    val = mp.mpf(1)
    for k in range(1, m + 1):
        val *= (n * R ** k) ** 2
        if 2 * k < n:
            val *= (a[k] * a[n - k] - b[k] * b[n - k]) ** 2
        elif 2 * k == n:
            val *= a[k] ** 2 - b[k] ** 2
    return val, a, b


def params():
    pts = [(0, 0), (0, 1), (1, 0), (1, 1)]
    for _ in range(3):
        pts += [(0, rng.random()), (1, rng.random()), (rng.random(), 0), (rng.random(), 1)]
    for _ in range(6):
        pts.append((rng.random(), rng.random()))
    pts += [(1e-9, 1e-9), (1e-9, 1 - 1e-9), (1 - 1e-9, 1e-9), (0.5, 0.5)]
    # alpha > 1 (negative shifts) and large alpha: (8.4) is claimed for all alpha >= 0
    for _ in range(4):
        pts.append((1 + 9 * rng.random(), rng.random()))
    pts += [(2, 0.5), (50, 0.3), (1e6, 0.5)]
    return [(mp.mpf(p[0]), mp.mpf(p[1])) for p in pts]


print("n | tests | max (|A a*|+|B conj a*|)/|(A,B)| | max FD error | min sigma_min on Q | min det | max rel.dev. from closed form | all det>0")
for n in range(2, 11):
    m = n - 1
    w = mp.e ** (2j * mp.pi / n)
    worst_ker = mp.mpf(0)
    worst_fd = mp.mpf(0)
    min_sv = mp.inf
    min_det = mp.inf
    worst_cf = mp.mpf(0)
    all_pos = True
    ntests = 0
    max_B_beta1 = mp.mpf(0)
    for (al, be) in params():
        perm = list(range(n))
        rng.shuffle(perm)
        phase = mp.e ** (1j * rng.uniform(0, 6.283185307179586))
        astar = [phase * w ** perm[j] / mp.sqrt(n) for j in range(n)]
        A, B = wirtinger(astar, al, be, m)
        # (1) finite differences, at a generic point near a* (not only at a*), central, h = 1e-12
        base = [astar[j] + mp.mpc(rng.gauss(0, 0.05), rng.gauss(0, 0.05)) for j in range(n)]
        Ab, Bb = wirtinger(base, al, be, m)
        v = [mp.mpc(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(n)]
        h = mp.mpf(10) ** (-12)
        fp = Phi([base[j] + h * v[j] for j in range(n)], al, be, m)
        fm = Phi([base[j] - h * v[j] for j in range(n)], al, be, m)
        scale = max(1, max(abs(c) for c in fp))
        for k in range(m):
            fd = (fp[k] - fm[k]) / (2 * h)
            an = sum(Ab[k, j] * v[j] + Bb[k, j] * mp.conj(v[j]) for j in range(n))
            worst_fd = max(worst_fd, abs(fd - an) / scale)
        # (2) kernel contains C a*
        ka = sum(abs(sum(A[k, j] * astar[j] for j in range(n))) for k in range(m))
        kb = sum(abs(sum(B[k, j] * mp.conj(astar[j]) for j in range(n))) for k in range(m))
        normAB = max(max(abs(A[i, j]), abs(B[i, j])) for i in range(m) for j in range(n))
        worst_ker = max(worst_ker, (ka + kb) / normAB)
        # (3), (4), (5)
        U = unitary_basis_of_Pi(astar)
        M = real_matrix(A, B, U)
        det = mp.det(M)
        if al <= 1:
            Mf = np.array([[float(M[i, j]) for j in range(2 * m)] for i in range(2 * m)])
            min_sv = min(min_sv, float(np.linalg.svd(Mf, compute_uv=False)[-1]))
        min_det = min(min_det, det)
        all_pos &= (det > 0)
        cf, _, _ = closed_form(n, al, be)
        worst_cf = max(worst_cf, abs(det - cf) / cf)
        # (6)
        if be == 1:
            max_B_beta1 = max(max_B_beta1, max(abs(B[i, j]) for i in range(m) for j in range(n)))
        ntests += 1
    print(f"{n:2d} | {ntests:3d} | {mp.nstr(worst_ker, 3):>10} | {mp.nstr(worst_fd, 3):>10} | {mp.nstr(min_sv, 5):>12} |"
          f" {mp.nstr(min_det, 5):>12} | {mp.nstr(worst_cf, 3):>10} | {all_pos}   (max |B| at beta=1: {mp.nstr(max_B_beta1, 3)})")
    ok_all &= all_pos and worst_ker < mp.mpf(10) ** (-30) and worst_fd < mp.mpf(10) ** (-18) \
        and worst_cf < mp.mpf(10) ** (-25) and min_sv > 0 and max_B_beta1 == 0

# The hypothesis a_k > b_k >= 0 of the proof of Lemma 8.1, and a_k a_{n-k} > b_k b_{n-k}, on a grid of Q
print("\nGrid check of a_k > b_k >= 0 (proof of Lemma 8.1) on a 41 x 41 grid of Q, and for alpha up to 1e3:")
bad = 0
min_gap = mp.inf
for n in range(2, 16):
    for i in range(0, 41, 4 if n > 8 else 1):
        for j in range(0, 41, 4 if n > 8 else 1):
            for almult in (1, 1000):
                al = mp.mpf(i) / 40 * almult
                be = mp.mpf(j) / 40
                _, a, b = closed_form(n, al, be)
                for k in range(1, n):
                    if not (a[k] > b[k] >= 0):
                        bad += 1
                    min_gap = min(min_gap, (a[k] - b[k]) / a[k])
print(f"  violations = {bad};  min over the grid of (a_k-b_k)/a_k = {mp.nstr(min_gap, 6)}  (n=2..15)")
ok_all &= (bad == 0)

print(f"\nRESULT: {'ALL CHECKS PASSED' if ok_all else 'SOME CHECK FAILED'}   ({time.time() - t0:.1f} s)")
sys.exit(0 if ok_all else 1)
