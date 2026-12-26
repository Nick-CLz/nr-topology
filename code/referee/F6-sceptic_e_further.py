#!/usr/bin/env python3
"""
F6-sceptic, part e.  Spot checks of the results of paper/main.tex that go beyond Theorem 1.1
(Sections 7 and 8, Remark second).  These are NOT part of the chain of Theorem 1.1.

  E1  (kernel) and the index: real Jacobian of Phi(.;alpha,beta) at a regular n-gon restricted to
      (C a*)^perp has rank 2m and positive determinant, for alpha in [0,50], beta in [0,1]
  E2  Prop square: the limiting kernels are positive
  E3  Prop negative(ii): constants for n<=4; beta_k(2); T(C) for C>=2; T(C) on (0,2] for n<=29 (float scan,
      NOT a proof); n=30 at C=0.745
  E4  last Remark: the identity behind the 'explicit estimate'
  E5  Remark second: boundary values on the cut, the integral representation of b, Toeplitz positivity

EXACT where stated, otherwise NUMERICAL (float64 or mpmath 30 digits).
Run:  python3 F6-sceptic_e_further.py
"""
import sys
from fractions import Fraction as Fr
from math import comb, factorial
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # one core only (shared machine)
import numpy as np  # noqa: E402
import mpmath as mp

mp.mp.dps = 30
FAIL = []
rng = np.random.default_rng(7)


def check(name, ok, info=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + info if info else ""))
    if not ok:
        FAIL.append(name)


def info(text):
    print("INFO  " + text)


def gam(m, k, l):
    return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))


# =============================================================== E1
def gk_and_derivative(m, k, tau, al, be):
    g = 0.0
    dg = 0.0
    for l in range(0, (m - k) // 2 + 1):
        c = gam(m, k, l) * (al * be * (1 - be)) ** l
        e = m - 2 * l - k
        base = be + (1 - be) * tau
        g += c * tau ** l * base ** e
        dg += c * (l * tau ** (l - 1) * base ** e if l > 0 else 0.0)
        dg += c * tau ** l * (e * (1 - be) * base ** (e - 1) if e > 0 else 0.0)
    return g, dg


def jacobian(a, al, be):
    """real 2m x 2n matrix of d_a Phi(a; alpha, beta); coordinates (Re a_1, Im a_1, ...)."""
    n = len(a)
    m = n - 1
    J = np.zeros((2 * m, 2 * n))
    for k in range(1, m + 1):
        for j in range(n):
            tau = abs(a[j]) ** 2
            g, dg = gk_and_derivative(m, k, tau, al, be)
            # d Phi_k = A da_j + B conj(da_j)
            A = k * a[j] ** (k - 1) * g + a[j] ** k * dg * np.conj(a[j])
            B = a[j] ** k * dg * a[j]
            for col, da in ((2 * j, 1.0), (2 * j + 1, 1j)):
                v = A * da + B * np.conj(da)
                J[2 * (k - 1), col] = v.real
                J[2 * (k - 1) + 1, col] = v.imag
    return J


ok_rank = True
ok_det = True
mindet = np.inf
count = 0
for n in range(2, 9):
    m = n - 1
    perm = rng.permutation(n)
    a = np.exp(2j * np.pi * perm / n + 0.37j) / np.sqrt(n)
    # complex orthonormal basis of (C a)^perp
    Mx = np.column_stack([a] + [rng.normal(size=n) + 1j * rng.normal(size=n) for _ in range(m)])
    Qm, _ = np.linalg.qr(Mx)
    E = Qm[:, 1:]
    for al in (0.0, 0.3, 1.0, 1.7, 2.0, 8.0, 50.0):
        for be in (0.0, 0.05, 0.4, 0.8, 1.0):
            J = jacobian(a, al, be)
            sv = np.linalg.svd(J, compute_uv=False)
            ok_rank &= sv[-1] > 1e-9 * sv[0]
            # kernel contains a and i a
            for vec in (a, 1j * a):
                real = np.column_stack([vec.real, vec.imag]).reshape(-1)
                ok_rank &= np.linalg.norm(J @ real) < 1e-9 * sv[0]
            cols = []
            for i in range(m):
                for vec in (E[:, i], 1j * E[:, i]):
                    cols.append(J @ np.column_stack([vec.real, vec.imag]).reshape(-1))
            R = np.column_stack(cols)
            sign, logdet = np.linalg.slogdet(R)
            ok_det &= sign > 0
            count += 1
check("E1a (kernel): d_a Phi(a*;alpha,beta) has rank 2m and kernel C a*  (2<=n<=8, alpha in [0,50], beta in [0,1])", ok_rank,
      "%d parameter points" % count)
check("E1b index: determinant of the restriction to (C a*)^perp (complex orientations) is positive at all these points", ok_det)

# =============================================================== E2
TH = np.linspace(0, np.pi, 1441)
worst = np.inf
for n in range(2, 13):
    m = n - 1
    for ell in (1e-3, 0.05, 0.4, 1.0, 2.0):
        for frac in (0.0, 0.2, 0.7, 1.0):
            tau = frac * ell
            V = np.cosh(m * ell) * np.ones_like(TH)
            for k in range(1, m + 1):
                V += 2 * (1 - k / n) * np.cosh((m - k) * tau) * np.cos(k * TH)
            worst = min(worst, V.min() / (np.cosh(m * ell) - 1))
check("E2  Prop square: V = cosh(m l)+2 sum c_k cosh((m-k)tau) cos(k theta) > 0 for 0<=tau<=l, l>0 (2<=n<=12)", worst > 0,
      "min V/(cosh(ml)-1) = %.3g" % worst)

# =============================================================== E3
vals = {}
for n in (3, 4, 5):
    m = n - 1
    vals[n] = 1 - 2 * sum(Fr(n - k, n) * Fr((m - k) ** 2, m * m) for k in range(1, m))
check("E3a EXACT: 1-2 sum_{k<m} c_k (m-k)^2/m^2 = 2/3 (n=3), 2/9 (n=4); negative for n=5 (so the case split at n=4 is right)",
      vals[3] == Fr(2, 3) and vals[4] == Fr(2, 9) and vals[5] < 0, "n=5: %s" % vals[5])

ok = True
for m in range(2, 16):
    for k in range(0, m):
        g = sum(gam(m, k, l) * Fr(2) ** (m - 2 * l - k) for l in range(0, (m - k) // 2 + 1))
        dg = sum(gam(m, k, l) * (m - 2 * l - k) * Fr(2) ** (m - 2 * l - k - 1) for l in range(0, (m - k) // 2 + 1))
        ok &= (g == comb(2 * m, m + k)) and (2 * dg / g == Fr(m * m - k * k, 2 * m - 1))
check("E3b EXACT: g_k(2) = C(2m,m+k) and beta_k(2) = (m^2-k^2)/(2m-1), 2<=m<=15", ok)


def beta_all(m, C):
    """beta_k(C), k=0..m-1 (float, numerically stable for C>0)."""
    out = np.zeros(m)
    for k in range(m):
        ex = np.array([m - 2 * l - k for l in range(0, (m - k) // 2 + 1)], dtype=float)
        lc = np.array([mp.log(gam(m, k, l)) for l in range(0, (m - k) // 2 + 1)], dtype=float) + ex * np.log(C)
        wgt = np.exp(lc - lc.max())
        out[k] = (wgt * ex).sum() / wgt.sum()
    return out


def Tmat(m, C):
    b = beta_all(m, C)
    T = np.eye(m) / m
    for i in range(m):
        for j in range(m):
            if i != j:
                k = abs(i - j)
                T[i, j] = b[k] / (m * m - k * k)
    return T


ok = True
okmono = True
minev = np.inf
for n in list(range(3, 31)) + [40]:
    m = n - 1
    prev = None
    for C in (2.0, 2.01, 2.3, 3.0, 5.0, 12.0, 60.0, 400.0):
        b = beta_all(m, C)
        okmono &= all(0 <= b[k] <= m - k + 1e-12 for k in range(m))
        if prev is not None:
            okmono &= np.all(b >= prev - 1e-12)
        prev = b
        ev = np.linalg.eigvalsh(Tmat(m, C))[0]
        ok &= ev > 0
        minev = min(minev, ev * m)
check("E3c T(C) positive definite for C>=2 (n=3..30 and 40; C in {2,...,400})", ok, "min eigenvalue * m = %.4g" % minev)
check("E3d 0<=beta_k<=m-k and beta_k nondecreasing in C on these grids", okmono)

grid = np.concatenate([np.linspace(1e-4, 0.3, 120), np.linspace(0.3, 2.0, 341)])
res = {}
for n in range(5, 33):
    m = n - 1
    evs = [np.linalg.eigvalsh(Tmat(m, C))[0] * m for C in grid]
    res[n] = (min(evs), grid[int(np.argmin(evs))])
check("E3e float scan (461 points of (0,2]): min eigenvalue of T(C) is > 0 for 5<=n<=29  [NUMERICAL, not a proof]",
      all(res[n][0] > 0 for n in range(5, 30)), "min over n<=29 of (m * eigenvalue): %.4g at n=%d" %
      min((res[n][0], n) for n in range(5, 30)))
ev30 = np.linalg.eigvalsh(Tmat(29, 0.745))[0]
check("E3f n=30: T(0.745) is not positive semidefinite (as stated in the paper)", ev30 < 0, "smallest eigenvalue %.3e" % ev30)
info("smallest (m*eigenvalue, C) on the scan for n=28..32: %s" % {n: (round(res[n][0], 5), round(res[n][1], 3)) for n in range(28, 33)})

# kernel for H=-1 against (1/2)(cosh m tau - 1) when one of the C's is below 2
worst = np.inf
for n in (5, 12, 30, 31, 45):
    m = n - 1
    for _ in range(150):
        C1 = 10 ** rng.uniform(-2, 0.3)
        C2 = C1 * 10 ** rng.uniform(-1, 1)
        if abs(np.log(C1 / C2)) < 1e-3:
            continue
        tau = abs(np.log(C1 / C2))
        Lk = []
        for k in range(1, m + 1):
            ex = np.array([m - 2 * l - k for l in range(0, (m - k) // 2 + 1)], dtype=float)
            lc = np.array([mp.log(gam(m, k, l)) for l in range(0, (m - k) // 2 + 1)], dtype=float)
            a1 = lc + ex * np.log(C1)
            a2 = lc + ex * np.log(C2)
            Lk.append((a1.max() + np.log(np.exp(a1 - a1.max()).sum())) - (a2.max() + np.log(np.exp(a2 - a2.max()).sum())))
        Lk = np.array(Lk)
        # V / cosh(m tau), computed without overflow
        ratio = np.exp(np.abs(Lk) - m * tau) * (1 + np.exp(-2 * np.abs(Lk))) / (1 + np.exp(-2 * m * tau))
        V = np.ones_like(TH)
        for k in range(1, m + 1):
            V += 2 * (1 - k / n) * ratio[k - 1] * np.cos(k * TH)
        half = 0.5 * (1 - 1 / np.cosh(m * tau))
        worst = min(worst, (V - half).min())
check("E3g H=-1: V > (1/2)(cosh(m tau)-1) on 750 random pairs with min(C1,C2)<2, n in {5,12,30,31,45}  [NUMERICAL]", worst > 0,
      "min of (V-(cosh(m tau)-1)/2)/cosh(m tau) = %.3g" % worst)

# =============================================================== E4
n, H = 4, 0.7
m = n - 1
x = rng.normal(size=n) + 1j * rng.normal(size=n)
r = abs(x)
th = np.angle(x)


def fk(k, rr):
    return sum(gam(m, k, l) * rr ** (2 * l + k) * (H + 1 + rr * rr) ** (m - 2 * l - k) for l in range(0, (m - k) // 2 + 1))


lhs = 0.0
for i in range(n):
    for j in range(i + 1, n):
        ell = np.log(r[i] / r[j])
        V = np.cosh(m * ell)
        for k in range(1, m + 1):
            Lk = np.log((fk(k, r[i]) / r[i] ** m) / (fk(k, r[j]) / r[j] ** m))
            V += 2 * (1 - k / n) * np.cosh(Lk) * np.cos(k * (th[i] - th[j]))
        lhs += 2 * r[i] ** m * r[j] ** m * V
rhs = 0.0
for k in range(1, m + 1):
    Ek = sum(fk(k, r[j]) * np.exp(1j * k * th[j]) for j in range(n))
    rhs += 2 * ((1 - k / n) * Ek * sum(r[i] ** (2 * m) * np.exp(-1j * k * th[i]) / fk(k, r[i]) for i in range(n))).real
check("E4  identity of the last Remark (explicit estimate), random x in C^4, H=0.7", abs(lhs - rhs) < 1e-9 * abs(lhs),
      "lhs=%.10g rhs=%.10g" % (lhs, rhs))

# =============================================================== E5
def psi_c(y, kap, p):
    z = mp.e ** (-2 * y)
    return mp.e ** ((p - kap) * y) * mp.hyp2f1(-p, kap - p, kap + 1, z) / mp.sinh(y) ** p


def chi_c(y, kap, p):
    return -mp.diff(lambda t: psi_c(t, kap, p), y) / psi_c(y, kap, p)


def b_real(y, nu, p):
    return p * mp.coth(y) - chi_c(y, mp.sqrt(nu), p)


worst = 0
for (p, y, s) in [(mp.mpf(2), mp.mpf('0.7'), mp.mpf('1.9')), (mp.mpf('3.4'), mp.mpf('0.3'), mp.mpf(11)),
                  (mp.mpf(1), mp.mpf('1.2'), mp.mpf('0.05'))]:
    kap = 1j * mp.sqrt(s)
    im = mp.im(chi_c(y, kap, p))
    pred = 4 ** p * mp.sqrt(s) / abs(psi_c(y, kap, p)) ** 2
    worst = max(worst, abs(im - pred) / pred)
check("E5a Remark second: Im chi(y;-s+i0) = 4^p sqrt(s)/|psi(y;i sqrt s)|^2, 3 samples", worst < mp.mpf(10) ** -18,
      "max rel. diff %s" % mp.nstr(worst, 3))

mp.mp.dps = 20
worst = 0
for (p, y, nu) in [(mp.mpf(2), mp.mpf('0.7'), mp.mpf(1)), (mp.mpf('2.5'), mp.mpf('0.5'), mp.mpf(4))]:
    dens = lambda s: 4 ** p * mp.sqrt(s) / (mp.pi * (s + p * p) * abs(psi_c(y, 1j * mp.sqrt(s), p)) ** 2) / (s + nu)
    # substitution s = t^2 removes the square-root behaviour at 0
    integ = mp.quad(lambda t: 2 * t * dens(t * t), [0, 1, 4, 16, 64, 256, mp.inf])
    lhs_ = b_real(y, nu, p)
    worst = max(worst, abs(lhs_ - (p * p - nu) * integ) / abs(lhs_))
check("E5b Remark second: b(y;nu) = (p^2-nu) int_0^infty rho_y(s)/(s+nu) ds, 2 samples", worst < mp.mpf(10) ** -6,
      "max rel. diff %s (quadrature over an s^{-3/2} tail)" % mp.nstr(worst, 3))

mp.mp.dps = 30
ok = True
minev = np.inf
for (p, y) in [(mp.mpf(4), mp.mpf('0.6')), (mp.mpf(7), mp.mpf('0.2')), (mp.mpf('5.5'), mp.mpf('1.5')), (mp.mpf(9), mp.mpf('2.5'))]:
    K = int(mp.floor(p)) if p != int(p) else int(p) - 1          # use k = 0..K, k < p
    d = [float(b_real(y, mp.mpf(k * k), p) / (p * p - k * k)) for k in range(K + 1)]
    Tm = np.array([[d[abs(i - j)] for j in range(K + 1)] for i in range(K + 1)])
    ev = np.linalg.eigvalsh(Tm)[0]
    ok &= ev > 0
    minev = min(minev, ev / d[0])
check("E5c Toeplitz matrices of b(y;k^2)/(p^2-k^2), 0<=k<p, are positive definite (4 pairs (p,y))", ok,
      "min eigenvalue / d_0 = %.4g" % minev)

print()
if FAIL:
    print("FAILED:", FAIL)
    sys.exit(1)
print("all checks of part e passed")
