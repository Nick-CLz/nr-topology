"""Checker M1-new-math, script 6: the half-sentences that were added to the proof of Theorem thm:limits, and the claims they support.

A  symbolic identities: symmetries E_k(e^{i t}x), E_k(conj x); alpha = 45 degrees: P_2 = -i(w_4-w_3); forms of P_k, R_k, real part of P_3; the two equations
   displayed in case (e)
B  case (d): data (alpha, delta, Delta) that admit ordered positive weights for k = 1 and k = 2: Delta lies between 0 and delta, |delta| <= 30
C  case (e): eta < 0 excludes k = 1 and k = 2 together; eta = 0 forces phi = 0; eta > 0 gives 0 <= phi < alpha'+eta; k = 3 is then impossible
D  all (alpha, delta, Delta) on a shifted grid: no point admits ordered positive weights for k = 1, 2, 3 (n = 4); the same for n = 3, k = 1, 2
E  part (ii): closed forms of T_l(k), signs for 2 <= k <= n-2, the second-order terms, the ten numbers for n = 6
Admissible = there are weights 0 < w_1 <= w_2 <= ... with sum w_j z_j^k = 0. With V_i = sum_{j>=i} z_j^k this means -V_1 in cone(V_2,...,V_n).
"""
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import time
import numpy as np
import sympy as sp

T0 = time.time()
rng = np.random.default_rng(5)
DEG = np.pi / 180


def stamp(s):
    print("%s   [%.1f s]" % (s, time.time() - T0), flush=True)


# ------------------------------------------------------------------ A
al, de, De, ap, et, ph = sp.symbols("alpha delta Delta alpha_p eta phi", real=True)
w = sp.symbols("w1:5", positive=True)
E = lambda t: sp.exp(sp.I * t)
rw = lambda e: sp.simplify(sp.expand(e.rewrite(sp.cos), trig=False))
zero = lambda e: sp.simplify(sp.expand(sp.expand_complex(e))) == 0
Z = {4: E(-al), 3: E(al), 2: -E(De - de), 1: -E(De + de)}
Pk = lambda k: w[3] * E(-k * al) + w[2] * E(k * al)
Rk = lambda k: w[1] * E(-k * de) + w[0] * E(k * de)
print("A  sum w_j z_j^k = P_k + (-1)^k e^{ik Delta} R_k, k = 1, 2, 3:",
      all(sp.simplify(sp.expand(sum(w[j - 1] * Z[j] ** k for j in Z) - Pk(k) - (-1) ** k * E(k * De) * Rk(k))) == 0 for k in (1, 2, 3)))
print("A  alpha = 45 degrees: P_2 = -i(w_4 - w_3):", sp.simplify(Pk(2).subs(al, sp.pi / 4) + sp.I * (w[3] - w[2])) == 0)
print("A  Re P_3 = -(w_3+w_4) sin 3 alpha', alpha' = 90 - alpha:", zero(sp.re(sp.expand_complex(Pk(3).subs(al, sp.pi / 2 - ap))) + (w[2] + w[3]) * sp.sin(3 * ap)))
print("A  e^{3i Delta} R_3 = 2 w_1 cos(3 delta) e^{3i Delta} + (w_2-w_1) e^{3i(Delta-delta)}:",
      zero(E(3 * De) * Rk(3) - 2 * w[0] * sp.cos(3 * de) * E(3 * De) - (w[1] - w[0]) * E(3 * (De - de))))
u = E(ph)
Y = {1: u * E(et), 2: -u * E(-et), 3: sp.I * E(-ap), 4: -sp.I * E(ap)}
S = lambda k: sum(w[j - 1] * Y[j] ** k for j in Y)
e1 = (w[3] + w[2]) * sp.sin(ap) - sp.I * (w[3] - w[2]) * sp.cos(ap) - u * ((w[1] - w[0]) * sp.cos(et) - sp.I * (w[1] + w[0]) * sp.sin(et))
e2 = w[3] * E(2 * ap) + w[2] * E(-2 * ap) - E(2 * ph) * (w[1] * E(-2 * et) + w[0] * E(2 * et))
e3 = (w[3] + w[2]) * sp.sin(3 * ap) - sp.I * (w[3] - w[2]) * sp.cos(3 * ap) - sp.I * u ** 3 * ((w[1] + w[0]) * sp.sin(3 * et) + sp.I * (w[1] - w[0]) * sp.cos(3 * et))
print("A  case (e): the displayed equations for k = 1, 2, 3 are S_1 = 0, -S_2 = 0, -S_3 = 0:", zero(S(1) - e1), zero(S(2) + e2), zero(S(3) + e3))
eq0 = sp.simplify(sp.re(sp.expand_complex(S(3).subs({et: 0, ph: 0}))) + (w[2] + w[3]) * sp.sin(3 * ap) + (w[1] - w[0]))
print("A  case (e), eta = phi = 0: Re S_3 = -(w_3+w_4) sin 3alpha' - (w_2-w_1):", eq0 == 0)
# symmetries, numerically exact statement checked on random data
g = [lambda t, a=a: 1 + a * t + t ** 3 for a in (0.3, 1.7, 2.9)]
x = rng.normal(size=4) + 1j * rng.normal(size=4)
Ek = lambda x, k: np.sum(x ** k * g[k - 1](np.abs(x) ** 2))
print("A  symmetries: %.1e" % max(max(abs(Ek(np.exp(.7j) * x, k) - np.exp(.7j * k) * Ek(x, k)), abs(Ek(x.conj(), k) - np.conj(Ek(x, k)))) for k in (1, 2, 3)))


# ------------------------------------------------------------------ admissibility
def cross(a, b):
    return a.real * b.imag - a.imag * b.real


def incone(p, a, b, tol):
    """p = x a + y b with x, y >= -tol (a, b not parallel)"""
    d = cross(a, b)
    with np.errstate(divide="ignore", invalid="ignore"):
        xx, yy = cross(p, b) / d, cross(a, p) / d
    return (np.abs(d) > 1e-14) & (xx >= -tol) & (yy >= -tol)


def onray(p, a, tol):
    """p = x a, x >= 0"""
    return (np.abs(cross(p, a)) <= tol) & ((p * a.conj()).real >= -tol)


def admissible(z, k, tol=1e-12):
    """z = list z_1,...,z_n (arrays)"""
    n = len(z)
    V = [None] * n
    acc = 0
    for i in range(n - 1, -1, -1):
        acc = acc + z[i] ** k
        V[i] = acc
    p = -V[0]
    ok = np.abs(p) <= tol
    for i in range(1, n):
        ok = ok | onray(p, V[i], tol)
        for j in range(i + 1, n):
            ok = ok | incone(p, V[i], V[j], tol)
    return ok


def quad(a, d, D):
    return [-np.exp(1j * (D + d)), -np.exp(1j * (D - d)), np.exp(1j * a), np.exp(-1j * a)]


# control of the criterion: data built from weights are admissible
N = 200000
W = np.sort(rng.random((4, N)) + 1e-3, axis=0)
th = rng.uniform(0, 2 * np.pi, (4, N))
# solve w_1 z_1 + w_2 z_2 = -(w_3 z_3 + w_4 z_4) for z_1, z_2
s = -(W[2] * np.exp(1j * th[2]) + W[3] * np.exp(1j * th[3]))
q = np.abs(s)
c = (q ** 2 + W[0] ** 2 - W[1] ** 2) / (2 * q * W[0])
good = np.abs(c) < 1
z1 = s / q * np.exp(1j * np.arccos(np.where(good, c, 0)))
z2 = (s - W[0] * z1) / W[1]
adm = admissible([z1[good], z2[good], np.exp(1j * th[2])[good], np.exp(1j * th[3])[good]], 1, 1e-9)
print("B  control: %d solutions built from ordered weights, recognised: %d; random quadruples recognised: %.3f" %
      (good.sum(), adm.sum(), admissible([np.exp(1j * t) for t in th], 1).mean()))

# ------------------------------------------------------------------ B
tot = viol = 0
mx = 0
for _ in range(6):
    N = 1_000_000
    a = rng.uniform(45, 90, N)
    d = rng.uniform(-45, 45, N)
    D = rng.uniform(-180, 180, N)
    if _ % 2:
        D = d * rng.uniform(-.3, 1.3, N) + 180 * rng.integers(0, 2, N)
    z = quad(a * DEG, d * DEG, D * DEG)
    ok = admissible(z, 1) & admissible(z, 2)
    D = (D + 180) % 360 - 180
    between = (D * np.sign(d) >= -1e-7) & (np.abs(D) <= np.abs(d) + 1e-7)
    tot += ok.sum()
    viol += (ok & (~between | (np.abs(d) > np.maximum(np.where(90 - a <= 30, 90 - a, 0), 45) + 1e-7))).sum()
    ok3 = ok & admissible(z, 3)
    viol += ok3.sum()
    a1 = 90 - a
    lim = ok & (a1 <= 30)                             # |delta| <= alpha' needs k = 2 only
    viol += (lim & (np.abs(d) > a1 + 1e-7)).sum()
    mx = max(mx, (np.abs(D[ok]) / np.abs(d[ok])).max())
print("B  case (d): %d data admissible for k = 1, 2; violations of 'Delta between 0 and delta', '|delta| <= alpha' if alpha' <= 30' or 'k = 3 impossible': %d;"
      " largest |Delta|/|delta| = %.4f" % (tot, viol, mx))
stamp("B done")

# ------------------------------------------------------------------ C
cnt = [0, 0, 0]
viol = [0, 0, 0]
mxr = 0
for _ in range(6):
    N = 1_000_000
    ap_, eta = rng.uniform(0, 45, N), rng.uniform(-45, 45, N)
    if _ == 5:
        eta[:] = 0
    phi = rng.uniform(-180, 180, N) if _ % 2 == 0 else rng.uniform(-60, 120, N) + 180 * rng.integers(0, 2, N)
    if _ == 5:
        phi[:N // 2] = 0
    U = np.exp(1j * phi * DEG)
    z = [U * np.exp(1j * eta * DEG), -U * np.exp(-1j * eta * DEG), 1j * np.exp(-1j * ap_ * DEG), -1j * np.exp(1j * ap_ * DEG)]
    ok = admissible(z, 1) & admissible(z, 2)
    phi = (phi + 180) % 360 - 180
    cnt[0] += (eta < 0).sum()
    viol[0] += (ok & (eta < 0)).sum()
    cnt[1] += (ok & (eta == 0)).sum()
    viol[1] += (ok & (eta == 0) & (np.abs(phi) > 1e-7)).sum()
    p = ok & (eta > 0)
    cnt[2] += p.sum()
    viol[2] += (p & ((phi < -1e-7) | (phi >= ap_ + eta + 1e-7))).sum()
    viol[2] += (ok & admissible(z, 3)).sum()
    if p.any():
        mxr = max(mxr, (phi[p] / (ap_ + eta)[p]).max())
print("C  case (e): eta < 0: %d data, admissible for k = 1 and 2: %d;  eta = 0: %d admissible data, phi != 0: %d;"
      "  eta > 0: %d admissible data, violations of 0 <= phi < alpha'+eta or of 'k = 3 impossible': %d, largest phi/(alpha'+eta) = %.4f"
      % (cnt[0], viol[0], cnt[1], viol[1], cnt[2], viol[2], mxr))
stamp("C done")

# ------------------------------------------------------------------ D
surv = 0
pts = 0
step = 1.0
dd, DD = np.meshgrid(np.arange(-90 + step * .37, 90, step), np.arange(-180 + step * .21, 180, step), indexing="ij")
near = np.inf
for a in np.arange(step * .43, 90, step):
    z = quad(a * DEG, dd * DEG, DD * DEG)
    ok = admissible(z, 1)
    ok[ok] = admissible([t[ok] if np.ndim(t) else np.full(ok.sum(), t) for t in z], 2)
    if ok.any():
        ok3 = admissible([t[ok] if np.ndim(t) else np.full(ok.sum(), t) for t in z], 3)
        surv += ok3.sum()
    pts += dd.size
print("D  n = 4: %d grid points (alpha, delta, Delta), admissible for k = 1, 2, 3: %d" % (pts, surv))
t1, t2 = np.meshgrid(np.arange(.1, 360, .25), np.arange(.17, 360, .25), indexing="ij")
z = [np.exp(1j * t1 * DEG), np.exp(1j * t2 * DEG), np.ones_like(t1) + 0j]
ok = admissible(z, 1) & admissible(z, 2)
print("D  n = 3: %d grid points, admissible for k = 1 and 2: %d" % (t1.size, ok.sum()))
stamp("D done")

# ------------------------------------------------------------------ E
bad = 0
for n in list(range(5, 41)):
    if n == 6:
        continue
    M = n // 2
    k = np.arange(1, n)
    kap = k * np.pi / n
    if n % 2:
        T = np.array([np.sin(2 * l * kap) / np.sin(kap) for l in range(1, M + 1)] + [0 * kap])
        direct = np.cumsum([2 * np.cos(k * (2 * l - 1) * np.pi / n) for l in range(1, M + 1)] + [(-1.0) ** k], axis=0)
        t = [(2 * l - 1) * np.pi / n for l in (1, 2)]
    else:
        T = np.array([np.sin((2 * l + 1) * kap) / np.sin(kap) for l in range(M)] + [0 * kap])
        direct = np.cumsum([1.0 + 0 * k] + [2 * np.cos(k * 2 * np.pi * l / n) for l in range(1, M)] + [(-1.0) ** k], axis=0)
        t = [2 * np.pi * l / n for l in (1, 2)]
    bad += np.abs(T - direct).max() > 1e-11
    mid = (k >= 2) & (k <= n - 2)
    bad += not ((T[:, mid].max(0) > 1e-3).all() and (T[:, mid].min(0) < -1e-3).all())
    Q = np.sin(t[1]) ** 2 * np.cos(t[0]) + np.sin(t[0]) ** 2 * np.cos(t[1])
    bad += not Q > 0
    if n % 2:
        f = np.pi / n
        bad += abs(Q - 2 * np.sin(f) ** 2 * np.cos(f) * np.cos(2 * f) * (3 + 2 * np.cos(2 * f))) > 1e-14
    for kk, lead in ((1, -Q), (n - 1, (n - 1) ** 2 * Q * (1 if n % 2 else -1))):
        h = 1e-3 / n
        val = lambda e: 2 * (np.cos(kk * (t[0] + e * np.sin(t[1]))) - np.cos(kk * t[0]) + np.cos(kk * (t[1] - e * np.sin(t[0]))) - np.cos(kk * t[1]))
        bad += abs((val(h) + val(-h)) / (2 * h * h) - lead) > 1e-3 * abs(lead)
        bad += abs((val(h) - val(-h)) / (2 * h)) > 1e-4 * abs(lead)
e = sp.symbols("epsilon", real=True)
s6 = lambda k: [2 * sp.cos(k * (sp.pi / 2 + e)), 2 * sp.cos(k * sp.pi / 4), 1, 1]
T6 = lambda l, k: sp.simplify(sp.expand_trig(sum(s6(k)[:l])))
want = {(1, 1): -2 * sp.sin(e), (2, 1): sp.sqrt(2) - 2 * sp.sin(e), (1, 2): -2 * sp.cos(2 * e), (4, 2): 2 - 2 * sp.cos(2 * e), (1, 3): 2 * sp.sin(3 * e),
        (2, 3): 2 * sp.sin(3 * e) - sp.sqrt(2), (1, 4): 2 * sp.cos(4 * e), (2, 4): 2 * sp.cos(4 * e) - 2, (1, 5): -2 * sp.sin(5 * e), (4, 5): 2 - sp.sqrt(2) - 2 * sp.sin(5 * e)}
six = all(sp.simplify(sp.expand_trig(T6(*i) - v)) == 0 for i, v in want.items())
print("E  n = 5, 7, 8, ..., 40: closed forms, signs, Q > 0, second-order terms: %d failures; the ten numbers for n = 6: %s" % (bad, six))
stamp("done")
