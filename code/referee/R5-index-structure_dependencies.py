"""R5-index-structure_dependencies.py  --  spot checks of the results from earlier sections on which Section 9 relies.

These are NOT verifications of the proofs of those results (they belong to other referees); they only make sure that
the statements quoted in Theorem thm:structure are not obviously false.  mpmath, 40 digits (not interval arithmetic).

 (a) Theorem thm:A:   V_inf(tau,theta) >= D_1 > 0 on a grid (side delta = 0 of the rectangle Q).
 (b) Theorem thm:B:   pair kernel of S_alpha = [cosh m(u-v) - cosh m sigma] + V_inf(sigma,theta) > 0 for u != v (side eps = 0).
 (c) Theorem thm:convex at the boundary e^{2 y_2} = 2 n^3 (used through thm:explicitH in thm:structure (ii)):
     all second differences D_j >= 0 and D_1 > 0, n = 3..40, D on a grid.
 (d) The relation between the two notions of nondegeneracy used in Section 9, at random (non-solution) points:
        d_x E(x;H)[w] = diag(rho^(2m-k-1)) d_a F(a; eps*delta, delta)[w],   x = rho a, |a| = 1,
     so "nondegenerate zero of sigma_mu"  <=>  d_xE restricted to (C x)^perp is injective  <=>  rank (E, |x|^2) = 2n-1.
 (e) The n = 3 system does not depend on kappa: F_1 = 2 sum a_j (delta + |a_j|^2), F_2 = sum a_j^2  (so it is S_delta
     exactly, and Theorem thm:B alone gives NR(3,H) for all H; consistency check for H_3 = empty set).
 (f) The implementation of E_k = F_k(x;1,H+1) used in all R5 scripts against the trusted helper code/nrcore.py (float64).

Run:  python3 R5-index-structure_dependencies.py     (well under a minute)
"""
import os
import random
import sys
import time

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))  # code/ (nrcore lives there)

mp.mp.dps = 40
mpf, mpc = mp.mpf, mp.mpc
rnd = random.Random(11)
T0 = time.time()


def Vinf_coeffs(n, tau):
    m = n - 1
    return [mp.cosh(m * tau)] + [(1 - mpf(k) / n) * mp.cosh((m - k) * tau) for k in range(1, n)]


def cos_sum(d, th):
    return d[0] + 2 * sum(d[k] * mp.cos(k * th) for k in range(1, len(d)))


print("== (a) V_inf >= D_1 > 0 ==")
worst = mp.inf
for n in (2, 3, 4, 5, 8, 19, 50):
    for tau in ('1e-8', '1e-3', '0.1', '0.5', '2', '6'):
        tau = mpf(tau)
        d = Vinf_coeffs(n, tau)
        dd = d + [mpf(0)] * 3
        D1 = dd[0] - 2 * dd[1] + dd[2]
        assert D1 > 0
        for th in [2 * mp.pi * j / (6 * n) for j in range(0, 6 * n + 1)]:
            worst = min(worst, (cos_sum(d, th) - D1) / D1)
print("   min over grid of (V_inf - D_1)/D_1 =", mp.nstr(worst, 5), " (must be >= 0)")

print("== (b) pair kernel of S_alpha > 0 for u != v ==")
worst = mp.inf
for trial in range(3000):
    n = rnd.choice([2, 3, 4, 5, 7, 12, 30])
    m = n - 1
    u, v = mpf(rnd.uniform(-4, 4)), mpf(rnd.uniform(-4, 4))
    if trial % 4 == 0:
        v = u + mpf(10) ** rnd.uniform(-8, -1)
    if trial % 9 == 0:
        v = -u + mpf(10) ** rnd.uniform(-8, -1)
    sig = mp.log(mp.cosh(u) / mp.cosh(v))
    th = mpf(rnd.uniform(0, 6.2832)) if trial % 3 else 2 * mp.pi * rnd.randint(1, n - 1) / n
    # direct from the definition (eq:Vcosh) with phi_k(r) = r^k (alpha + r^2)^(m-k), alpha = 1, r = e^u, s = e^v
    r, s = mp.exp(u), mp.exp(v)
    Lam = [mp.log((r ** k * (1 + r * r) ** (m - k)) / (s ** k * (1 + s * s) ** (m - k))) for k in range(0, m + 1)]
    V = mp.cosh(Lam[m]) + 2 * sum((1 - mpf(k) / n) * mp.cosh(Lam[k] - Lam[m]) * mp.cos(k * th) for k in range(1, m + 1))
    V2 = (mp.cosh(m * (u - v)) - mp.cosh(m * sig)) + cos_sum(Vinf_coeffs(n, sig), th)
    assert abs(V - V2) <= mpf(10) ** (-25) * max(1, abs(V)), (n, u, v)
    worst = min(worst, V / (mp.cosh(m * (u - v)) - 1))
print("   min of V/(cosh m(u-v) - 1) over 3000 random samples =", mp.nstr(worst, 5), " (must be > 0)")

print("== (c) Theorem thm:convex at e^{2 y_2} = 2 n^3 ==")


def h(m, k, y):
    return sum(mp.binomial(m, b) * mp.binomial(m, b + k) * mp.exp((2 * b + k - m) * y) for b in range(m - k + 1))


okc = True
minD1 = mp.inf
for n in list(range(3, 21)) + [25, 30, 40]:
    m = n - 1
    y2 = mp.log(2 * mpf(n) ** 3) / 2
    for D in ('1e-6', '1e-3', '0.03', '0.3', '1', '1.0001', '3', '8'):
        D = mpf(D)
        y1 = y2 + D
        L = [mp.log(h(m, k, y1) / h(m, k, y2)) for k in range(m + 1)]
        d = [mp.cosh(m * D)] + [(1 - mpf(k) / n) * mp.cosh(L[k]) for k in range(1, n)] + [mpf(0)] * 3
        Dj = [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 1)]
        okc &= all(x >= 0 for x in Dj) and Dj[0] > 0
        minD1 = min(minD1, Dj[0] / (mp.cosh(m * D) - 1))
print("   all second differences >= 0 and D_1 > 0:", okc, "; min D_1/(cosh mD - 1) =", mp.nstr(minD1, 5))

print("== (d) d_x E(x;H) = diag(rho^(2m-k-1)) d_a F(a; eps*delta, delta) ==")


def gam(m, k, b):
    return mp.factorial(m) / (mp.factorial(b) * mp.factorial(b + k) * mp.factorial(m - 2 * b - k))


def F(a, kappa, delta):
    n = len(a)
    m = n - 1
    out = []
    for k in range(1, m + 1):
        s = mpc(0)
        for aj in a:
            t = abs(aj) ** 2
            s += aj ** k * sum(gam(m, k, b) * kappa ** b * t ** b * (delta + t) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))
        out.append(s)
    return out


def dirder(fun, x, w, hstep=mpf(10) ** (-14)):
    fp = fun([x[j] + hstep * w[j] for j in range(len(x))])
    fm = fun([x[j] - hstep * w[j] for j in range(len(x))])
    return [(fp[k] - fm[k]) / (2 * hstep) for k in range(len(fp))]


worst = mpf(0)
for trial in range(40):
    n = rnd.choice([2, 3, 4, 5, 6])
    m = n - 1
    H = mpf(rnd.choice([0, 0.5, 3, 50]))
    x = [mpc(rnd.gauss(0, 1), rnd.gauss(0, 1)) * mpf(10) ** rnd.uniform(-0.7, 0.7) for _ in range(n)]
    rho = mp.sqrt(sum(abs(xj) ** 2 for xj in x))
    a = [xj / rho for xj in x]
    eps, delta = 1 / (1 + H), (1 + H) / rho ** 2
    w = [mpc(rnd.gauss(0, 1), rnd.gauss(0, 1)) for _ in range(n)]
    dE = dirder(lambda xx: F(xx, mpf(1), H + 1), x, w)
    dF = dirder(lambda aa: F(aa, eps * delta, delta), a, w)
    for k in range(1, m + 1):
        worst = max(worst, abs(dE[k - 1] - rho ** (2 * m - k - 1) * dF[k - 1]) / max(abs(dE[k - 1]), mpf(10) ** (-30)))
print("   max relative defect over 40 random (x, H, w):", mp.nstr(worst, 3))

print("== (e) n = 3: the system is S_{H+1} exactly ==")
worst = mpf(0)
for trial in range(20):
    a = [mpc(rnd.gauss(0, 1), rnd.gauss(0, 1)) for _ in range(3)]
    kappa, delta = mpf(rnd.uniform(0, 5)), mpf(rnd.uniform(0, 5))
    Fa = F(a, kappa, delta)
    worst = max(worst, abs(Fa[0] - 2 * sum(aj * (delta + abs(aj) ** 2) for aj in a)), abs(Fa[1] - sum(aj ** 2 for aj in a)))
print("   max |F_1 - 2 sum a_j(delta+|a_j|^2)|, |F_2 - sum a_j^2| over random (a, kappa, delta):", mp.nstr(worst, 3))
print("== (f) F_k(x;1,H+1) against the trusted helper code/nrcore.py (float64 comparison) ==")
import numpy as np
import nrcore as nc
worst = 0.0
for trial in range(60):
    n = rnd.choice([2, 3, 4, 5, 8, 13])
    m = n - 1
    H = rnd.choice([0.0, 0.4, 3.0, 60.0])
    x = np.array([complex(rnd.gauss(0, 1), rnd.gauss(0, 1)) * 10 ** rnd.uniform(-0.6, 0.6) for _ in range(n)])
    lf = nc.log_f_direct(n, H, np.abs(x))                       # log f_k(r_j), k = 0..m
    th = np.angle(x)
    Eref = np.array([(np.exp(lf[:, k]) * np.exp(1j * k * th)).sum() for k in range(1, m + 1)])
    Emine = F([mpc(z) for z in x], mpf(1), mpf(H) + 1)
    scale = np.array([np.exp(lf[:, k]).sum() for k in range(1, m + 1)])
    worst = max(worst, max(abs(complex(Emine[k]) - Eref[k]) / scale[k] for k in range(m)))
print("   max |E_k(mine) - E_k(nrcore)| / sum_j f_k(r_j) over 60 random (x, H):", f"{worst:.2e}")
print(f"total time {time.time()-T0:.0f}s")
