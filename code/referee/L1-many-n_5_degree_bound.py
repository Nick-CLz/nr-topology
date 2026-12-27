"""Checker L1-many-n, script 5: the last sentence after the proof,
"we do not know whether part (ii) remains true with this bound on the degrees" (degree of g_k at most n-1-k).

Part a (a proof for n = 5; all steps checked here).  Let n = 5, m = 4, and let g_k be nonzero polynomials with nonnegative
coefficients and deg g_k <= 4-k.  Put f_k(r) = r^k g_k(r^2), w(r) = r^4 in the paired Fejer test (Proposition prop:criterion of
the paper).  For r > s > 0, tau = log(r/s):  1 <= g_k(r^2)/g_k(s^2) <= (r/s)^(2(4-k)), hence |L_k| <= (4-k) tau.  So
    V = F_5(theta) + (cosh 4tau - 1) + 2 sum_{k=1}^{3} c_k (cosh L_k - 1) cos k theta,     c_k = 1 - k/5,
and cosh(j tau) - 1 <= (j^2/16)(cosh 4tau - 1) for 0 <= j <= 4 (compare power series), so with u^- = max(0,-u)
    V >= F_5(theta) + (cosh 4tau - 1)(1 - S),   S = (9/10)cos^-(theta) + (3/10)cos^-(2theta) + (1/20)cos^-(3theta).
S <= 19/20 if cos 2theta >= 0;  if cos 2theta < 0 then |cos theta| < 1/sqrt2 and S < 9/(10 sqrt2) + 7/20 < 1.
So V > 0 for r != s, and the zeros of the system are exactly the regular 5-gons.  Thus part (ii) is false for n = 5
with the degree bound.

Part b: a search for n = 5,6,7,8 with free positive coefficients (NOT exhaustive, proves nothing).
"""
import math
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import least_squares

ok = True


def check(name, cond):
    global ok
    print(("ok    " if cond else "FAIL  ") + name, flush=True)
    ok = ok and bool(cond)


# ---------------------------------------------------------------- a
n, m = 5, 4
co = [2 * (1 - Fr(k, n)) * Fr((m - k) ** 2, m ** 2) for k in (1, 2, 3, 4)]
check("a  coefficients 2 c_k (4-k)^2/16 = 9/10, 3/10, 1/20, 0", co == [Fr(9, 10), Fr(3, 10), Fr(1, 20), 0])
# 9/(10 sqrt2) + 7/20 < 1  <=>  (9/10)^2/2 < (13/20)^2
check("a  9/(10 sqrt 2) + 3/10 + 1/20 < 1 (exact)", Fr(81, 100) / 2 < Fr(13, 20) ** 2 and Fr(9, 10) + Fr(1, 20) < 1)
# power series: (j tau)^(2i)/(2i)! <= (j^2/16) (4 tau)^(2i)/(2i)!  <=>  j^(2i-2) <= 4^(2i-2)
check("a  cosh(j tau)-1 <= (j^2/16)(cosh 4 tau-1), 0<=j<=4, termwise", all(j ** (2 * i) * 16 <= j ** 2 * 4 ** (2 * i) for j in range(5) for i in range(1, 40)))
th = np.linspace(0, np.pi, 4001)
c = [1 - k / 5 for k in range(1, 5)]
F5 = 1 + 2 * sum(c[k - 1] * np.cos(k * th) for k in range(1, 5))
worst = np.inf
for tau in np.concatenate([np.geomspace(1e-3, 1, 200), np.linspace(1, 8, 100)]):
    # the minimum of V over all |L_k| <= (4-k) tau is attained at the end points of the range of cosh L_k
    V = math.cosh(4 * tau) + 2 * sum(c[k - 1] * np.cos(k * th) * np.where(np.cos(k * th) < 0, math.cosh((4 - k) * tau), 1.0) for k in range(1, 5))
    worst = min(worst, ((V - F5) / (math.cosh(4 * tau) - 1)).min())
check("a  numerically: min over tau, theta and all admissible L_k of (V-F_5)/(cosh 4tau-1) = %.4f > 0" % worst, worst > 0.013)
rng = np.random.default_rng(3)
mn = np.inf
for _ in range(20000):
    r, s = np.exp(rng.normal(0, 1, 2))
    if r < s:
        r, s = s, r
    t = rng.uniform(0, 2 * np.pi)
    tau = math.log(r / s)
    V = math.cosh(4 * tau)
    for k in range(1, 5):
        a = np.exp(rng.normal(0, 3, 5 - k))
        g = lambda y: sum(ai * y ** (2 * i) for i, ai in enumerate(a))
        V += 2 * c[k - 1] * math.cosh(math.log(g(r) / g(s)) - (4 - k) * tau) * math.cos(k * t)
    mn = min(mn, V)
check("a  random polynomials g_k with deg g_k <= 4-k: V > 0 in 20000 samples (min %.3g)" % mn, mn > 0)
S6 = 2 * sum((1 - k / 6) * (5 - k) ** 2 / 25 for k in (1, 3, 5))
print("      n = 6: at theta = pi the same estimate gives S = %.4f > 1 and F_6(pi) = 0, so this simple argument stops at n = 5" % S6)


# ---------------------------------------------------------------- b
def layout(n):
    pos, o = [], 0
    for k in range(1, n):
        pos.append((o, o + n - k))
        o += n - k
    return pos, o


def F_and_J(v, n, pos):
    lam, ph, gam = v[:n], v[n:2 * n], v[2 * n:]
    F = np.zeros(2 * (n - 1))
    J = np.zeros((2 * (n - 1), len(v)))
    for i in range(n - 1):
        k = i + 1
        a, b = pos[i]
        g = gam[a:b]
        c = np.exp(g - g.max())
        q = k + 2 * np.arange(0, n - k)
        w = np.exp(np.outer(q, lam))
        W = c @ w
        z = np.exp(1j * k * ph)
        s = W.sum()
        e = (W * z).sum() / s
        F[2 * i], F[2 * i + 1] = e.real, e.imag
        dW = (c * q) @ w
        cw = c[:, None] * w
        for off, D in ((0, dW * z / s - e * dW / s), (n, 1j * k * W * z / s), (2 * n + a, (cw @ z) / s - e * cw.sum(axis=1) / s)):
            J[2 * i, off:off + len(D)] = D.real
            J[2 * i + 1, off:off + len(D)] = D.imag
    return F, J


def distance(v, n):
    """0 exactly for regular n-gons: spread of the log-moduli and of the gaps between the sorted arguments"""
    ph = np.sort(v[n:2 * n] % (2 * np.pi))
    gaps = np.diff(np.append(ph, ph[0] + 2 * np.pi))
    return max(np.ptp(v[:n]), np.abs(gaps - 2 * np.pi / n).max())


rng = np.random.default_rng(12)
np.seterr(over="ignore", invalid="ignore")
for n, starts in ((5, 250), (6, 150), (7, 100), (8, 70)):
    pos, o = layout(n)
    reg = other = 0
    for _ in range(starts):
        v0 = np.concatenate([rng.normal(0, rng.choice([0.02, 0.1, 0.3]), n), rng.uniform(0, 2 * np.pi, n), rng.normal(0, rng.choice([0.5, 3.0]), o)])
        r = least_squares(lambda v: F_and_J(v, n, pos)[0], v0, jac=lambda v: F_and_J(v, n, pos)[1], max_nfev=300,
                          xtol=1e-14, ftol=1e-14, gtol=1e-14)
        if np.abs(r.fun).max() < 1e-9:
            if distance(r.x, n) < 1e-4:
                reg += 1
            else:
                other += 1
    print("      b  n=%2d  starts %4d  zeros reached %4d  regular %4d  not regular %d" % (n, starts, reg + other, reg, other), flush=True)

print("\nALL CHECKS PASSED" if ok else "\nSOME CHECK FAILED")
