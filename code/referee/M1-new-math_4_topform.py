"""Checker M1-new-math, script 4: Remark rem:topform (the conjecture as a topological statement).

A  labelled regular n-gons of given norm: number of classes modulo rotation, by enumeration, n = 3..7
B  they are zeros of E(.;H) for every real H, also for H < -1
C  index of the regular n-gons for H >= -1 and H < -1 (real determinant on the complex orthogonal complement, complex orientations),
   compared with the formula that follows from the proof of Lemma lem:nondeg:
   product over pairs {k,n-k} of (a_k a_{n-k} - b_k b_{n-k})^2 and, for even n, the factor a_{n/2}^2 - b_{n/2}^2
D  all zeros on a sphere for n = 3 and n = 4 and several (H, rho^2), found from many starts, with their indices: the sum is (n-1)! in every case,
   also for H < -1 where there are zeros which are not regular; and whenever all indices are +1, all zeros are regular n-gons
"""
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import time
from itertools import permutations
from math import factorial
import numpy as np

T0 = time.time()
rng = np.random.default_rng(99)


def gam(m, k):
    return [(l, factorial(m) / (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))) for l in range((m - k) // 2 + 1)]


def EJ(x, H):
    """E_k(x;H), and the real derivative as pair (dE/dx, dE/dxbar)"""
    n = len(x)
    m = n - 1
    t = np.abs(x) ** 2
    h = H + 1
    E = np.zeros(m, complex)
    A = np.zeros((m, n), complex)
    B = np.zeros((m, n), complex)
    for k in range(1, m + 1):
        g = np.zeros(n)
        dg = np.zeros(n)
        for l, c in gam(m, k):
            q = m - 2 * l - k
            g += c * t ** l * (h + t) ** q
            dg += c * ((l * t ** (l - 1) if l else 0) * (h + t) ** q + (q * (h + t) ** (q - 1) if q else 0) * t ** l)
        E[k - 1] = np.sum(x ** k * g)
        A[k - 1] = k * x ** (k - 1) * g + x ** k * dg * x.conj()
        B[k - 1] = x ** k * dg * x
    return E, A, B


def index(x, H):
    """sign of the determinant of the intrinsic derivative and its smallest singular value (scaled)"""
    n = len(x)
    _, A, B = EJ(x, H)
    q, _ = np.linalg.qr(np.column_stack([x, rng.normal(size=(n, n - 1)) + 1j * rng.normal(size=(n, n - 1))]))
    cols = []
    for j in range(1, n):
        for f in (1, 1j):
            v = f * q[:, j]
            d = A @ v + B @ v.conj()
            cols.append(np.column_stack([d.real, d.imag]).ravel())
    M = np.array(cols).T
    M = M / np.repeat(np.linalg.norm(np.concatenate([M[::2], M[1::2]], axis=1), axis=1), 2)[:, None]
    s = np.linalg.svd(M, compute_uv=False)
    return int(np.sign(np.linalg.det(M))), s[-1]


# ------------------------------------------------------------------ A, B
for n in range(3, 8):
    w = np.exp(2j * np.pi * np.arange(n) / n)
    cl = set()
    for p in permutations(range(n)):
        cl.add(tuple((a - p[0]) % n for a in p))     # class of (w^{p_1},...,w^{p_n}) modulo rotation by n-th roots of unity
    big = 0
    for _ in range(200):
        x = 10 ** rng.uniform(-1, 1) * np.exp(1j * rng.uniform(0, 7)) * w[rng.permutation(n)]
        H = rng.normal(0, 10)
        E, A, B = EJ(x, H)
        big = max(big, (np.abs(E) / (np.abs(A * x[None, :]).sum(1) + np.abs(B * x[None, :]).sum(1))).max())
    print("A,B n=%d: %d classes, (n-1)! = %d; largest relative |E_k| at 200 random labelled regular n-gons, H ~ N(0,10): %.1e" % (n, len(cl), factorial(n - 1), big))

# ------------------------------------------------------------------ C
for n in range(3, 8):
    m = n - 1
    stat = {}
    mism = 0
    for i in range(1500):
        H = -1 + (rng.exponential(2) if i % 3 == 0 else (0 if i % 3 == 1 else -rng.exponential(2)))
        t = 10 ** rng.uniform(-1.2, 1.2)
        x = np.sqrt(t) * np.exp(2j * np.pi * rng.permutation(n) / n)
        sg, sv = index(x, H)
        h = H + 1
        a, b = np.zeros(n), np.zeros(n)
        for k in range(1, m + 1):
            g = sum(c * t ** l * (h + t) ** (m - 2 * l - k) for l, c in gam(m, k))
            dg = sum(c * ((l * t ** (l - 1) if l else 0) * (h + t) ** (m - 2 * l - k) + (((m - 2 * l - k) * (h + t) ** (m - 2 * l - k - 1)) if m - 2 * l - k else 0) * t ** l) for l, c in gam(m, k))
            a[k], b[k] = k * g + t * dg, t * dg
        pred = 1 if n % 2 else int(np.sign(a[n // 2] ** 2 - b[n // 2] ** 2))
        if sv > 1e-9:
            mism += sg != pred
            key = ("H>=-1" if H >= -1 else "H<-1", sg)
            stat[key] = stat.get(key, 0) + 1
    print("C  n=%d: index of regular n-gons %s; mismatches with the formula: %d" % (n, dict(sorted(stat.items())), mism))
print("C  so for odd n a nondegenerate regular n-gon has index +1 for every real H; for even n and H < -1 the index -1 occurs   [%.1f s]" % (time.time() - T0))


# ------------------------------------------------------------------ D
def zeros(n, H, rho2, starts, iters=60):
    X = rng.normal(size=(starts, n)) + 1j * rng.normal(size=(starts, n))
    out = []
    for x in X:
        x = x * np.sqrt(rho2) / np.linalg.norm(x)
        ok = False
        for it in range(iters):
            E, A, B = EJ(x, H)
            sc = np.linalg.norm(np.concatenate([A, B], axis=1), axis=1) * np.sqrt(rho2) + 1e-300
            # unknown real (dx = u+iv); equations E=0, |x|^2=rho2, gauge Im<x,dx>=0
            J = np.zeros((2 * n, 2 * n))
            r = np.zeros(2 * n)
            for k in range(n - 1):
                cu, cv = (A[k] + B[k]) / sc[k], 1j * (A[k] - B[k]) / sc[k]
                J[2 * k, :n], J[2 * k, n:] = cu.real, cv.real
                J[2 * k + 1, :n], J[2 * k + 1, n:] = cu.imag, cv.imag
                r[2 * k], r[2 * k + 1] = (E[k] / sc[k]).real, (E[k] / sc[k]).imag
            J[-2, :n], J[-2, n:] = 2 * x.real / rho2, 2 * x.imag / rho2
            r[-2] = np.sum(np.abs(x) ** 2) / rho2 - 1
            J[-1, :n], J[-1, n:] = -x.imag / rho2, x.real / rho2
            d = np.linalg.lstsq(J, -r, rcond=1e-12)[0]
            step = min(1.0, .4 * np.sqrt(rho2) / (np.linalg.norm(d) + 1e-300))
            x = x + step * (d[:n] + 1j * d[n:])
            if np.abs(r).max() < 1e-13 and np.linalg.norm(d) < 1e-10 * np.sqrt(rho2):
                ok = True
                break
        if ok:
            out.append(x)
    return out


def orbits(n, zs):
    """classes modulo rotation, permutations of the coordinates and conjugation; size of each orbit in CP^{n-1}"""
    reps = []
    P = lambda x: np.outer(x, x.conj())
    perms = [list(p) for p in permutations(range(n))]
    for x in zs:
        inv = np.concatenate([np.sort(np.abs(x)), np.sort_complex(np.round((np.outer(x, x.conj())).ravel(), 6)).real])
        for r in reps:
            if np.abs(r[1] - inv).max() < 1e-4:
                if any(np.abs(P(y[p]) - r[2]).max() < 1e-5 for p in perms for y in (x, x.conj())):
                    break
        else:
            reps.append((x, inv, P(x)))
    res = []
    for x, _, _ in reps:
        S = {tuple(np.round(P(y[p]) / np.linalg.norm(x) ** 2, 5).ravel() + 0.0) for p in perms for y in (x, x.conj())}
        # merge entries that differ by rounding only
        L = []
        for s in S:
            s = np.array(s)
            if all(np.abs(s - t).max() > 1e-3 for t in L):
                L.append(s)
        res.append((x, len(L)))
    return res


def isreg(x):
    a = np.sort(np.angle(x) % (2 * np.pi))
    return np.ptp(np.abs(x)) < 1e-6 * np.abs(x).max() and np.abs(np.diff(np.append(a, a[0] + 2 * np.pi)) - 2 * np.pi / len(x)).max() < 1e-6


for n, cases in ((3, [(-1, 2.0), (0.5, 1.0), (-2, 1.3), (-2, 1.46), (-2, 1.6), (-2, 2.5), (-2, 3.05), (-2, 3.2), (-2, 6.0)]),
                 (4, [(-1, 2.0), (0, 1.0), (-2, 0.8), (-2, 1.7), (-2, 2.5), (-2, 3.3), (-2, 5.0), (-2, 9.0)])):
    for H, rho2 in cases:
        zs = zeros(n, H, rho2, 220 if n == 3 else 420)
        orb = orbits(n, zs)
        tot = 0
        txt = []
        mn = np.inf
        allplus = True
        allreg = True
        for x, size in orb:
            sg, sv = index(x, H)
            mn = min(mn, sv)
            tot += sg * size
            allplus &= sg == 1
            allreg &= isreg(x)
            txt.append("%s%d of index %+d" % ("regular " if isreg(x) else "OTHER ", size, sg))
        print("D  n=%d H=%5.2f rho^2=%.2f (rho^2/(-1-H)=%s): %3d converged, %s; sum of indices %d, (n-1)! = %d, smallest singular value %.1e%s"
              % (n, H, rho2, "%.2f" % (rho2 / (-1 - H)) if H < -1 else "-", len(zs), "; ".join(txt), tot, factorial(n - 1), mn,
                 "" if (not allplus or allreg) else "   *** all +1 but not all regular ***"), flush=True)
print("total %.1f s" % (time.time() - T0))
