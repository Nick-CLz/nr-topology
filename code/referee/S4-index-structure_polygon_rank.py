"""S4-index-structure_polygon_rank.py -- Jacobian ranks and the local index at regular polygons.

Tests Lemma lem:nondeg / Theorem thm:index(ii) / Lemma lem:rank at polygons, n = 2..8 (and 12):
 (1) E(.;H) at a labelled, rotated regular n-gon of radius R:  E = 0,  real rank of d_xE = 2n-2, kernel = span(x, ix),
     real rank of d(E, |x|^2) = 2n-1.         [mpmath, 40 digits, SVD]
 (2) cross-check of the analytic Jacobian against central differences of E built from code/nrcore.py (float).
 (3) Phi(.;eps,s) at the unit-norm polygon for (eps,s) on a 7x7 grid of the CLOSED square Q (corners and sides included):
     zero, kernel of the full differential = C a, and the determinant of the intrinsic derivative
     dPhi(a)|_{(C a)^perp} in complex-oriented bases is POSITIVE and equals the closed form
         prod_k (n R^k)^2 * prod_{1<=k<n/2} (a_k a_{n-k} - b_k b_{n-k})^2 * [n even: a_{n/2}^2 - b_{n/2}^2],
     a_k = k g_k(t) + t g_k'(t), b_k = t g_k'(t), t = R^2 = 1/n   (derived from the formula in the proof of lem:nondeg).
     This gives index +1 directly, without the homotopy to the side s = 1.   [mpmath, 40 digits]
 (4) all (n-1)! labellings for n = 3, 4, 5 at a few mu: determinant > 0 (float, generic orthonormal basis via QR).
Precision: (1),(3) 40-digit mpmath; (2),(4) float.
"""
import importlib.util
import itertools
import os
import sys
import time

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import nrcore  # noqa: E402

_s = importlib.util.spec_from_file_location('s4lib', os.path.join(HERE, 'S4-index-structure_lib.py'))
L = importlib.util.module_from_spec(_s)
_s.loader.exec_module(L)

mp.mp.dps = 40
t0 = time.time()
rng = np.random.default_rng(20261226)
ok_all = True
NCHECKS = 0
TOL = mp.mpf(10) ** (-28)


def check(name, cond):
    global ok_all, NCHECKS
    NCHECKS += 1
    ok_all &= bool(cond)
    if not cond:
        print('FAIL ' + name)


def svals(J):
    S = mp.svd_r(J, compute_uv=False)
    return sorted([S[i] for i in range(len(S))], reverse=True)


def row_normalise(J, m, n):
    for k in range(m):
        rn = mp.sqrt(sum(J[2 * k, j] ** 2 + J[2 * k + 1, j] ** 2 for j in range(2 * n)))
        for j in range(2 * n):
            J[2 * k, j] /= rn
            J[2 * k + 1, j] /= rn


def mp_polygon(n, R, rot, perm):
    pts = [mp.mpf(R) * mp.expjpi(mp.mpf(2 * j) / n + mp.mpf(rot) / mp.pi) for j in range(n)]
    return [pts[p] for p in perm]


def E_nrcore(xr, n, H):
    """E_k from nrcore.log_f_direct, x given as real vector of length 2n (nonzero points)."""
    x = xr[0::2] + 1j * xr[1::2]
    lf = nrcore.log_f_direct(n, H, np.abs(x))
    k = np.arange(1, n)
    val = (np.exp(lf[:, 1:]) * np.exp(1j * np.outer(np.angle(x), k))).sum(axis=0)
    out = np.empty(2 * (n - 1))
    out[0::2] = val.real
    out[1::2] = val.imag
    return out


NVALS = list(range(2, 9)) + [12]
print('--- (1),(2): E(.;H) at polygons ---')
worst_gap = None
worst_fd = 0.0
for n in NVALS:
    m = n - 1
    for H in (0, mp.mpf(1) / 10, 1, 7, 100):
        for R in (mp.mpf(1) / 5, 1, 3):
            perm = list(rng.permutation(n))
            rot = float(rng.uniform(0, 2 * np.pi))
            x = mp_polygon(n, R, rot, perm)
            par = L.params_E(mp.mpf(H))
            val = L.sysval(x, par)
            scale = max(abs(mp.mpf(R)) ** (2 * m), mp.mpf(1)) * (1 + mp.mpf(H)) ** m * n * 4 ** m
            check('E=0 n=%d' % n, max(abs(v) for v in val) < TOL * scale)
            J = L.real_jacobian(x, par, mp=mp)
            # the components E_k have very different sizes (R^k (H+1)^(m-k) ...): normalise each complex row pair,
            # which does not change rank or kernel
            row_normalise(J, m, n)
            S = svals(J)                       # 2m singular values (J is 2m x 2n)
            rank = sum(1 for sv in S if sv > TOL * S[0])
            check('rank d_xE = 2n-2, n=%d H=%s R=%s' % (n, H, R), rank == 2 * m)
            gap = S[-1] / S[0]
            if worst_gap is None or gap < worst_gap[0]:
                worst_gap = (gap, n, H, R)
            # kernel contains x and ix
            xr = mp.matrix(L.realvec(x))
            ixr = mp.matrix(L.realvec([mp.mpc(0, 1) * z for z in x]))
            check('J x = 0', mp.norm(J * xr) < TOL * S[0] * mp.norm(xr))
            check('J ix = 0', mp.norm(J * ixr) < TOL * S[0] * mp.norm(xr))
            # augmented map (E, |x|^2)
            Ja = mp.zeros(2 * m + 1, 2 * n)
            for i in range(2 * m):
                for j in range(2 * n):
                    Ja[i, j] = J[i, j] / S[0]
            for j in range(2 * n):
                Ja[2 * m, j] = 2 * xr[j] / (2 * mp.norm(xr))
            Sa = svals(Ja)
            ranka = sum(1 for sv in Sa if sv > TOL * Sa[0])
            check('rank d(E,|x|^2) = 2n-1, n=%d' % n, ranka == 2 * n - 1)
            # (2) finite differences with nrcore (float), moderate sizes only
            if n <= 8 and H <= 7:
                xf = np.array([complex(z) for z in x])
                xr_f = np.array(L.realvec(list(xf)))
                Jf = L.real_jacobian(list(xf), L.params_E(float(H)))
                Jfd = np.zeros_like(Jf)
                for j in range(2 * n):
                    hstep = 1e-6 * max(1.0, abs(xr_f[j]))
                    e = np.zeros(2 * n)
                    e[j] = hstep
                    Jfd[:, j] = (E_nrcore(xr_f + e, n, float(H)) - E_nrcore(xr_f - e, n, float(H))) / (2 * hstep)
                err = np.abs(Jf - Jfd).max() / np.abs(Jf).max()
                worst_fd = max(worst_fd, err)
                check('analytic Jacobian vs nrcore finite differences (n=%d,H=%s,R=%s): %.2e' % (n, H, R, err), err < 1e-6)
print('smallest ratio sigma_min/sigma_max of the row-normalised d_xE at a polygon: %s  at (n,H,R)=(%d,%s,%s)' %
      (mp.nstr(worst_gap[0], 5), worst_gap[1], mp.nstr(worst_gap[2], 4), mp.nstr(worst_gap[3], 4)))
print('largest relative deviation analytic Jacobian vs nrcore finite differences: %.2e' % worst_fd)

print('--- (3): Phi(.;eps,s) at the unit polygon, (eps,s) on the closed square ---')
grid = [mp.mpf(i) / 6 for i in range(7)]
min_det = None
max_rel = mp.mpf(0)
for n in NVALS:
    m = n - 1
    R = 1 / mp.sqrt(n)
    t = mp.mpf(1) / n
    a = mp_polygon(n, R, 0, list(range(n)))
    w = [mp.expjpi(mp.mpf(2 * j) / n) for j in range(n)]
    U = [[a[j] * w[(j * l) % n] for j in range(n)] for l in range(1, n)]     # orthonormal Fourier basis of (C a)^perp
    for l in range(m):
        check('basis orthogonal to a', abs(sum(U[l][j] * a[j].conjugate() for j in range(n))) < TOL)
    for eps in grid:
        for s in grid:
            par = L.params_Phi(eps, s)
            val = L.sysval(a, par)
            check('Phi(a*)=0', max(abs(v) for v in val) < TOL)
            J = L.real_jacobian(a, par, mp=mp)
            row_normalise(J, m, n)
            S = svals(J)
            check('rank dPhi = 2n-2 at (eps,s)=(%s,%s), n=%d' % (eps, s, n), sum(1 for sv in S if sv > TOL * S[0]) == 2 * m)
            D = mp.zeros(2 * m, 2 * m)
            for l in range(m):
                for q, fac in enumerate((mp.mpc(1), mp.mpc(0, 1))):
                    d = L.dsys(a, [fac * U[l][j] for j in range(n)], par)
                    col = L.realvec(d)
                    for i in range(2 * m):
                        D[i, 2 * l + q] = col[i]
            det = mp.det(D)
            ak = {}
            bk = {}
            for k in range(1, n):
                g, gp = L.profile(m, k, t, par)
                ak[k] = k * g + t * gp
                bk[k] = t * gp
                check('a_k > b_k >= 0', ak[k] > bk[k] >= 0)
            closed = mp.mpf(1)
            for k in range(1, n):
                closed *= (n * R ** k) ** 2
            for k in range(1, n):
                if 2 * k < n:
                    closed *= (ak[k] * ak[n - k] - bk[k] * bk[n - k]) ** 2
                elif 2 * k == n:
                    closed *= ak[k] ** 2 - bk[k] ** 2
            rel = abs(det - closed) / closed
            max_rel = max(max_rel, rel)
            check('det > 0 at (eps,s)=(%s,%s), n=%d' % (eps, s, n), det > 0)
            check('det = closed form (rel %s)' % mp.nstr(rel, 3), rel < mp.mpf(10) ** (-25))
            if min_det is None or det < min_det[0]:
                min_det = (det, n, eps, s)
print('determinant of the intrinsic derivative: positive at all %d grid points x %d values of n' % (len(grid) ** 2, len(NVALS)))
print('  smallest value %s at (n,eps,s)=(%d,%s,%s); max relative deviation from the closed form %s'
      % (mp.nstr(min_det[0], 6), min_det[1], mp.nstr(min_det[2], 4), mp.nstr(min_det[3], 4), mp.nstr(max_rel, 3)))

print('--- (4): all labellings, n = 3,4,5 (float) ---')
for n in (3, 4, 5):
    m = n - 1
    classes = 0
    minsign = 1
    mind = np.inf
    for perm in itertools.permutations(range(1, n)):          # label 0 fixed: one representative per S^1-orbit
        perm = [0] + list(perm)
        classes += 1
        a = L.polygon(n, R=n ** -0.5, rot=float(rng.uniform(0, 6.28)), perm=perm)
        for (eps, s) in ((0, 0), (0, 1), (1, 0), (1, 1), (0.5, 0.5), (1, 0.3), (0.2, 0.9), (0, 0.5), (0.7, 0)):
            D = L.intrinsic_matrix_np(a, L.params_Phi(eps, s))
            d = np.linalg.det(D)
            mind = min(mind, d)
            minsign = min(minsign, np.sign(d))
    check('n=%d: %d classes, all determinants positive' % (n, classes), minsign > 0 and classes == int(np.prod(range(1, n))))
    print('n=%d: %d polygon classes ((n-1)! = %d), min determinant over 9 parameter points %.4g' %
          (n, classes, int(np.prod(range(1, n))), mind))

print('ALL PASS' if ok_all else 'SOME FAILED', '(%d individual checks; %.1f s)' % (NCHECKS, time.time() - t0))
sys.exit(0 if ok_all else 1)
