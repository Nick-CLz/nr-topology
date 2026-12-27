"""R09-topneg-falsify, part 0: tests of the tools and of the identities on
which the search is based.

 (a) EXACT (rational arithmetic): (-1)^k E_k(x;H) is the coefficient of
     exp(-ik theta) of sum_j (H+|exp(i theta)-x_j|^2)^(n-1)   [Section 8];
 (b) EXACT: identity (eq:EPsi)  E_k = |x|^k D^(m-k) (1+c)^(l_k) Psi_k(a;beta,s)
     in the form  E_k(x;H)^2 ... avoided: we test it with |x|^2 rational and
     |x| a rational number (x chosen with rational norm);
 (c) EXACT: the inverse of the chart, D=(1-beta)/c, |x|^2=(1-beta)^2/c,
     1+H=beta(1-beta)/c;
 (d) NUMERICAL: the analytic Jacobian of the batched evaluation against
     central differences; the batched evaluation against the FFT evaluation
     and against mpmath;
 (e) NUMERICAL: regular n-gons are zeros of Psi for all (beta,s) in [0,1]^2
     and of E for all real H; dist_regular vanishes exactly on them.
"""
import importlib.util
import os
import sys
import time
from fractions import Fraction

import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r09lib", os.path.join(HERE, "R09-topneg-falsify_lib.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

t0 = time.time()
rng = np.random.default_rng(20261227)
ok_all = True


# ---------- exact complex rationals ----------
class CQ:
    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re = Fraction(re)
        self.im = Fraction(im)

    def __add__(self, o):
        o = o if isinstance(o, CQ) else CQ(o)
        return CQ(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __sub__(self, o):
        o = o if isinstance(o, CQ) else CQ(o)
        return CQ(self.re - o.re, self.im - o.im)

    def __mul__(self, o):
        o = o if isinstance(o, CQ) else CQ(o)
        return CQ(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def conj(self):
        return CQ(self.re, -self.im)

    def abs2(self):
        return self.re ** 2 + self.im ** 2

    def __pow__(self, k):
        r = CQ(1)
        for _ in range(k):
            r = r * self
        return r

    def iszero(self):
        return self.re == 0 and self.im == 0


def E_exact(x, H, n):
    m = n - 1
    out = []
    for k in range(1, m + 1):
        tot = CQ(0)
        for xj in x:
            t = xj.abs2()
            G = Fraction(0)
            for (kk, l, e, g, lk) in L.gamma_table(n):
                if kk == k:
                    G += g * t ** l * (H + 1 + t) ** e
            tot = tot + (xj ** k) * G
        out.append(tot)
    return out


def psi_exact(a, beta, s, n):
    m = n - 1
    out = []
    for k in range(1, m + 1):
        tot = CQ(0)
        for aj in a:
            t = aj.abs2()
            G = Fraction(0)
            for (kk, l, e, g, lk) in L.gamma_table(n):
                if kk == k:
                    G += g * s ** l * (1 - s) ** (lk - l) * t ** l * (beta + (1 - beta) * t) ** e
            tot = tot + (aj ** k) * G
        out.append(tot)
    return out


def laurent_coeffs(x, H, n):
    """coefficients of z^{-k} of sum_j (H+1+|x_j|^2 - z conj(x_j) - x_j/z)^m,
    by exact multiplication of Laurent polynomials (dict power -> CQ)."""
    m = n - 1
    total = {}
    for xj in x:
        base = {0: CQ(H + 1 + xj.abs2()), 1: CQ(0) - xj.conj(), -1: CQ(0) - xj}
        p = {0: CQ(1)}
        for _ in range(m):
            q = {}
            for d1, c1 in p.items():
                for d2, c2 in base.items():
                    q[d1 + d2] = q.get(d1 + d2, CQ(0)) + c1 * c2
            p = q
        for d, c in p.items():
            total[d] = total.get(d, CQ(0)) + c
    return total


import random
random.seed(7)


def rq(lo=-3, hi=3, den=7):
    return Fraction(random.randint(lo * den, hi * den), den)


# (a)
bad = 0
cnt = 0
for n in range(2, 9):
    for trial in range(6):
        H = [Fraction(-1), Fraction(-999, 1000), Fraction(-1, 2), Fraction(0), Fraction(-2), rq()][trial]
        x = [CQ(rq(), rq()) for _ in range(n)]
        if trial == 1:
            x[0] = CQ(0)
        E = E_exact(x, H, n)
        co = laurent_coeffs(x, H, n)
        for k in range(1, n):
            lhs = co.get(-k, CQ(0))
            rhs = E[k - 1] * ((-1) ** k)
            cnt += 1
            if not (lhs - rhs).iszero():
                bad += 1
print("(a) EXACT  coefficient of z^-k equals (-1)^k E_k: %d identities, %d failures" % (cnt, bad))
ok_all &= (bad == 0)

# (b), (c): choose a with rational |a|^2 = 1 impossible in general; instead take
# x = rho * a with a having rational squared norm N2 and work with the
# homogeneity:  put a' = x/|x| formally; Psi_k(a') = Psi_k(x)/|x|^k only when the
# inner brackets are rescaled.  We therefore test the identity in the equivalent
# polynomial form obtained by writing |x|^2 = r2 (rational), a_j = x_j/|x|:
#   Psi_k(a;beta,s) * |x|^k = sum_j x_j^k sum_l gamma s^l(1-s)^(lk-l)
#                             (|x_j|^2/r2)^l (beta+(1-beta)|x_j|^2/r2)^(m-2l-k),
# so that (eq:EPsi) reads  E_k = D^(m-k) (1+c)^(lk) * [that sum].
bad = 0
cnt = 0
for n in range(3, 9):
    m = n - 1
    for trial in range(8):
        H = [Fraction(-1), Fraction(-999, 1000), Fraction(-9, 10), Fraction(-1, 2), Fraction(0), Fraction(3),
             Fraction(-1) + Fraction(1, 10 ** 6), rq(0, 5)][trial]
        x = [CQ(rq(), rq()) for _ in range(n)]
        if trial % 3 == 0:
            x[1] = CQ(0)
        r2 = sum(z.abs2() for z in x)
        if r2 == 0:
            continue
        D = 1 + H + r2
        beta = (1 + H) / D
        c = r2 / D ** 2
        s = c / (1 + c)
        # inverse chart (c)
        assert D == (1 - beta) / c and r2 == (1 - beta) ** 2 / c and 1 + H == beta * (1 - beta) / c
        assert 0 <= beta < 1 and 0 < s < 1
        E = E_exact(x, H, n)
        for k in range(1, m + 1):
            lk = (m - k) // 2
            tot = CQ(0)
            for xj in x:
                t = xj.abs2() / r2
                G = Fraction(0)
                for (kk, l, e, g, lkk) in L.gamma_table(n):
                    if kk == k:
                        G += g * s ** l * (1 - s) ** (lk - l) * t ** l * (beta + (1 - beta) * t) ** e
                tot = tot + (xj ** k) * G
            rhs = tot * (D ** (m - k) * (1 + c) ** lk)
            cnt += 1
            if not (E[k - 1] - rhs).iszero():
                bad += 1
print("(b),(c) EXACT  (eq:EPsi) and the inverse chart: %d identities, %d failures" % (cnt, bad))
ok_all &= (bad == 0)

# (d) Jacobian against central differences, evaluation against FFT and mpmath
worst_fd = 0.0
worst_fft = 0.0
worst_mp = 0.0
mp.mp.dps = 40
for n in range(3, 8):
    N = 20
    a = L.random_sphere(rng, N, n)
    beta = rng.uniform(0, 1, (N, 1))
    s = rng.uniform(0, 1, (N, 1))
    P, Q, W = L.weights_psi(n, beta, s)
    F, A, B = L.eval_general(a, P, Q, W, n)
    R, J = L.real_system(a, F, A, B, sphere_r2=1.0)
    u = L.to_u(a)
    h = 1e-6
    for d in range(2 * n):
        up = u.copy(); up[:, d] += h
        um = u.copy(); um[:, d] -= h
        ap = L.to_a(up); am = L.to_a(um)
        Fp, Ap, Bp = L.eval_general(ap, P, Q, W, n)
        Fm, Am, Bm = L.eval_general(am, P, Q, W, n)
        Rp, _ = L.real_system(ap, Fp, Ap, Bp, sphere_r2=1.0)
        Rm, _ = L.real_system(am, Fm, Am, Bm, sphere_r2=1.0)
        fd = (Rp - Rm) / (2 * h)
        worst_fd = max(worst_fd, np.abs(fd - J[:, :, d]).max() / (1 + np.abs(J).max()))
    # E against FFT
    for H in (-1.0, -0.9, -0.3, 0.0, 2.0, -1.5):
        x = a * rng.uniform(0.3, 3.0, (N, 1))
        Ed = L.E_direct(x, H)
        for i in range(N):
            Ef = L.E_fft(x[i], H)
            worst_fft = max(worst_fft, np.abs(Ed[i] - Ef).max() / (1 + np.abs(Ef).max()))
    # batched Psi against mpmath
    for i in range(3):
        Pm, Qm, Wm = L.mp_weights_psi(n, float(beta[i, 0]), float(s[i, 0]))
        Fm_, Jm_ = L.mp_eval_general([mp.mpc(z) for z in a[i]], Pm, Qm, Wm, n)
        for k in range(n - 1):
            worst_mp = max(worst_mp, abs(complex(Fm_[k]) - F[i, k]))
        Jnp = np.array([[float(Jm_[r, c]) for c in range(2 * n)] for r in range(2 * (n - 1))])
        worst_mp = max(worst_mp, np.abs(Jnp - J[i, :2 * (n - 1), :]).max())
print("(d) NUMERICAL  Jacobian vs central differences (rel.): %.2e ; E vs FFT (rel.): %.2e ; numpy vs mpmath: %.2e"
      % (worst_fd, worst_fft, worst_mp))
ok_all &= (worst_fd < 1e-7 and worst_fft < 1e-11 and worst_mp < 1e-12)

# (e) regular n-gons are zeros; distance function
worst = 0.0
worstd = 0.0
for n in range(3, 8):
    om = np.exp(2j * np.pi * np.arange(n) / n)
    N = 400
    perm = np.array([rng.permutation(n) for _ in range(N)])
    phase = np.exp(1j * rng.uniform(0, 2 * np.pi, (N, 1)))
    a = om[perm] * phase / np.sqrt(n)
    beta = rng.uniform(0, 1, (N, 1)); s = rng.uniform(0, 1, (N, 1))
    beta[:50] = 0; beta[50:100] = 1; s[100:150] = 0; s[150:200] = 1
    beta[:10], s[:10] = 0, 0
    beta[10:20], s[10:20] = 0, 1
    beta[50:60], s[50:60] = 1, 0
    beta[60:70], s[60:70] = 1, 1
    worst = max(worst, np.abs(L.psi(a, beta, s)).max())
    for H in (-1.0, -0.5, 0.0, 5.0, -1.7, -30.0):
        rho = 10 ** rng.uniform(-2, 2, (N, 1))
        x = a * rho
        Ed = L.E_direct(x, H)
        kk = np.arange(1, n)
        if H >= -1:
            # the natural size of E_k is |x|^k D^(m-k) (1+c)^(l_k), see (eq:EPsi)
            bb, ss, cc, DD = L.chart(H, rho)
            scale = (rho ** kk) * DD ** (n - 1 - kk) * (1 + cc) ** ((n - 1 - kk) // 2)
        else:
            scale = (rho ** kk) * (abs(1 + H) + rho ** 2) ** (n - 1 - kk)
        worst = max(worst, (np.abs(Ed) / scale).max())
    dc, ds = L.dist_regular(a)
    worstd = max(worstd, ds.max())
    # a non-regular point has positive distance: flip one vertex
    b = a.copy(); b[:, 0] = -b[:, 0]
    dc, ds = L.dist_regular(b)
    if n % 2 == 1:
        ok_all &= bool(ds.min() > 0.1)
print("(e) NUMERICAL  max |Psi| and scaled |E| on regular n-gons: %.2e ; max dist_regular on regular n-gons: %.2e"
      % (worst, worstd))
ok_all &= (worst < 1e-12 and worstd < 1e-7)

print("ALL OK" if ok_all else "FAILURE")
print("time %.1f s" % (time.time() - t0))
