"""A5-chain, part 5: NUMERICAL (double precision) search for solutions of E_1 = ... = E_m = 0, and residual versus distance to polygons.

Scale-free residual:  rho_k = E_k / S_k,  S_k = sum_j |f_k(r_j)|  (|rho_k| <= 1, rho_k = 0 iff E_k = 0).
Batched Levenberg-Marquardt on (rho_1..rho_m, |x|^2/(n L^2) - 1), L prescribed at random in [0.03, 30]*sqrt(1+|H|): the norm is
fixed so that "escape to infinity" and "collapse to 0" cannot be mistaken for solutions.

Distance to the set of regular n-gons centred at 0 (all radii, rotations, labellings):
     D(x)^2 = min_P |x-P|^2/|x|^2 = 1 - max_pi |sum_j x_j w^{-pi(j)}|^2 / (n |x|^2),  w = e^{2 pi i/n}   (all (n-1)! labellings, n <= 7).

Along all trajectories we also test the PROVED inequality (referee/A5-chain.md, Section 1.6, formula (9))
     2 sum_k c_k |E_k| |B_k| >= R(x) >= (n-n') sum r_i^{2m} + sum_pairs { 2(r_i r_j)^m F_n + (f_0(r_i)-f_0(r_j))(r_i^{2m}/f_0(r_i)-r_j^{2m}/f_0(r_j)) }.

Usage: python3 A5-chain_search.py n H starts [mode]      mode in {free, double, origin, lowexp}
  free    n free points
  double  x_2 = x_1 forced (repeated point);   origin: x_1 = 0 forced
  lowexp  CONTROL: exponent n-2 instead of n-1 (non-polygonal solutions exist)
A shift H < -1 is a second CONTROL (the conjecture is false there).
"""
import os
import sys
import time
from itertools import permutations
from math import factorial as F
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')                       # threaded BLAS is extremely slow on batches of tiny systems
import numpy as np

T0 = time.time()
n = int(sys.argv[1])
H = float(sys.argv[2])
starts = int(sys.argv[3])
mode = sys.argv[4] if len(sys.argv) > 4 else 'free'
m = n - 2 if mode == 'lowexp' else n - 1
rng = np.random.default_rng(1000 * n + int(10 * abs(H)) + 7 * len(mode))
ck = np.array([1 - k / n for k in range(m + 1)])
MULT = {(k, b): F(m) / (F(b) * F(b + k) * F(m - 2 * b - k)) for k in range(m + 1) for b in range((m - k) // 2 + 1)}


def G_all(t):
    """G_k(t), G_k'(t), k=0..m; f_k(r) = r^k G_k(r^2)"""
    base = H + 1 + t
    tp = [np.ones_like(t)]
    bp = [np.ones_like(t)]
    for _ in range(m):
        tp.append(tp[-1] * t)
        bp.append(bp[-1] * base)
    G = np.zeros((m + 1,) + t.shape)
    dG = np.zeros_like(G)
    for (k, b), M in MULT.items():
        e = m - 2 * b - k
        G[k] += M * tp[b] * bp[e]
        if b:
            dG[k] += M * b * tp[b - 1] * bp[e]
        if e:
            dG[k] += M * e * tp[b] * bp[e - 1]
    return G, dG


def evaluate(x, jac=True):
    """x: (B,n) complex.  returns rho (B,m), and real Jacobian (B,2m,2n) of (Re rho, Im rho)"""
    t = np.abs(x) ** 2
    r = np.sqrt(t)
    rs = np.where(r > 0, r, 1e-300)
    G, dG = G_all(t)
    xp = [np.ones_like(x)]
    rp = [np.ones_like(r)]
    for _ in range(m):
        xp.append(xp[-1] * x)
        rp.append(rp[-1] * r)
    B = x.shape[0]
    rho = np.zeros((B, m), complex)
    if jac:
        J = np.zeros((B, 2 * m, 2 * x.shape[1]))
    for k in range(1, m + 1):
        E = (xp[k] * G[k]).sum(1)
        sg = np.sign(G[k])
        S = (rp[k] * np.abs(G[k])).sum(1)
        S = np.where(S > 0, S, 1e-300)
        rho[:, k - 1] = E / S
        if jac:
            A = k * xp[k - 1] * G[k] + xp[k] * dG[k] * np.conj(x)
            C = xp[k] * dG[k] * x
            g = sg * (k * rp[k - 1] / rs * G[k] + 2 * rp[k] * dG[k])
            du = (A + C) / S[:, None] - (E / S ** 2)[:, None] * g * x.real
            dv = 1j * (A - C) / S[:, None] - (E / S ** 2)[:, None] * g * x.imag
            J[:, k - 1, ::2] = du.real
            J[:, k - 1, 1::2] = dv.real
            J[:, m + k - 1, ::2] = du.imag
            J[:, m + k - 1, 1::2] = dv.imag
    return (rho, J) if jac else rho


def expand(y):
    """free variables -> full configuration"""
    if mode == 'double':
        return np.concatenate([y[:, :1], y], axis=1)
    if mode == 'origin':
        return np.concatenate([np.zeros((len(y), 1), complex), y], axis=1)
    return y


def residual(y, L, jac=True):
    x = expand(y)
    out = evaluate(x, jac)
    rho, J = out if jac else (out, None)
    g = (np.abs(x) ** 2).sum(1) / (n * L ** 2) - 1
    vec = np.concatenate([rho.real, rho.imag, g[:, None]], axis=1)
    if not jac:
        return vec
    Jg = np.zeros((len(x), 1, 2 * n))
    Jg[:, 0, ::2] = 2 * x.real / (n * L ** 2)[:, None]
    Jg[:, 0, 1::2] = 2 * x.imag / (n * L ** 2)[:, None]
    J = np.concatenate([J, Jg], axis=1)
    if mode == 'double':
        J = np.concatenate([J[:, :, 0:2] + J[:, :, 2:4], J[:, :, 4:]], axis=2)
    elif mode == 'origin':
        J = J[:, :, 2:]
    return vec, J


def perm_matrix():
    w = np.exp(-2j * np.pi / n)
    P = np.array([(0,) + p for p in permutations(range(1, n))])
    return w ** P                                        # ((n-1)!, n)


PW = perm_matrix() if n <= 7 else None


def distance(x):
    """normalised distance to the set of regular n-gons"""
    nrm = (np.abs(x) ** 2).sum(1)
    best = np.zeros(len(x))
    for i in range(0, len(x), 2000):
        best[i:i + 2000] = (np.abs(x[i:i + 2000] @ PW.T) ** 2).max(1)
    return np.sqrt(np.clip(1 - best / (n * nrm), 0, None))


def proved_bound_ratio(x):
    """(2 sum c_k |E_k||B_k|) / lower bound; must be >= 1 (only for H >= 0, exponent n-1)"""
    t = np.abs(x) ** 2
    r = np.sqrt(t)
    lam = r / r.max(1, keepdims=True)
    # work with normalised quantities to avoid overflow: weights (r_i/rmax)^{2m}
    G, _ = G_all(t)
    f = np.array([r ** k * G[k] for k in range(m + 1)])     # (m+1,B,n)
    W = lam ** (2 * m)
    u = np.where(r > 0, x / np.where(r > 0, r, 1), 0)
    pos = r > 0
    lhs = np.zeros(len(x))
    for k in range(1, m + 1):
        fk = np.where(pos, f[k], 1)
        Ek = (f[k] * u ** k).sum(1)
        Bk = (np.where(pos, W * u ** k / fk, 0)).sum(1)
        lhs += 2 * ck[k] * np.abs(Ek) * np.abs(Bk)
    low = (~pos).sum(1) * W.sum(1)
    th = np.angle(x)
    for i in range(n):
        for j in range(i + 1, n):
            both = pos[:, i] & pos[:, j]
            d = th[:, i] - th[:, j]
            Fn = 1 + 2 * sum(ck[k] * np.cos(k * d) for k in range(1, m + 1))
            qi, qj = W[:, i] / f[0][:, i], W[:, j] / f[0][:, j]
            low += np.where(both, 2 * (lam[:, i] * lam[:, j]) ** m * Fn + (f[0][:, i] - f[0][:, j]) * (qi - qj), 0)
    return lhs, low


def start_points(B, q):
    kind = rng.integers(0, 6, B)
    x = np.zeros((B, q), complex)
    for i in range(B):
        a = rng.uniform(0, 2 * np.pi, q)
        if kind[i] == 0:                                    # log-uniform radii
            r = np.exp(rng.uniform(np.log(0.05), np.log(20), q))
        elif kind[i] == 1:                                  # two shells
            r = np.where(rng.random(q) < 0.5, 1.0, rng.uniform(1, 6))
        elif kind[i] == 2:                                  # Gaussian
            z = rng.normal(size=q) + 1j * rng.normal(size=q)
            r, a = np.abs(z), np.angle(z)
        elif kind[i] == 3:                                  # clusters
            r = np.exp(rng.normal(0, 0.5, q))
            for l in range(1, q):
                if rng.random() < 0.4:
                    a[l] = a[l - 1] + 1e-2 * rng.normal()
                    r[l] = r[l - 1] * (1 + 1e-2 * rng.normal())
        elif kind[i] == 4:                                  # perturbed regular (n-1)-gon plus a small or a large point
            a = 2 * np.pi * np.arange(q) / max(q - 1, 1) + 0.3 * rng.normal(size=q)
            r = 1 + 0.3 * rng.normal(size=q)
            r = np.abs(r) + 1e-3
            r[-1] = rng.choice([1e-2, 0.2, 5.0])
        else:                                               # strongly perturbed polygon
            a = 2 * np.pi * np.arange(q) / q + 0.8 * rng.normal(size=q)
            r = np.exp(0.8 * rng.normal(size=q))
        x[i] = r * np.exp(1j * a)
    return x


q = n if mode in ('free', 'lowexp') else n - 1
scale = np.sqrt(abs(1 + H))
y = start_points(starts, q)
L = scale * np.exp(rng.uniform(np.log(0.03), np.log(30), starts))
if H < -1:
    L = np.exp(rng.uniform(np.log(0.2), np.log(3), starts))
y *= (L * np.sqrt(n) / np.sqrt((np.abs(expand(y)) ** 2).sum(1)))[:, None]
mu = np.full(starts, 1e-2)
edges = np.array([0, 1e-6, 1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.01])
minres = np.full(len(edges) - 1, np.inf)
count = np.zeros(len(edges) - 1, int)
min_ratio = np.inf
viol = 0
checked = 0
with np.errstate(all='ignore'):
    vec, J = residual(y, L)
    cost = (vec ** 2).sum(1)
    active = np.ones(starts, bool)
    for it in range(400):
        idx = np.where(active)[0]
        if len(idx) == 0 or time.time() - T0 > 50:
            break
        if mode == 'free' and H >= 0 and n <= 7 and it % 2 == 0:
            xx = expand(y[idx])
            D = distance(xx)
            res = np.abs(evaluate(xx, False)).max(1)
            w = np.digitize(D, edges) - 1
            for b in range(len(minres)):
                sel = w == b
                if sel.any():
                    count[b] += sel.sum()
                    minres[b] = min(minres[b], res[sel].min())
            lhs, low = proved_bound_ratio(xx)
            tot = np.maximum(lhs, low)
            good = np.isfinite(lhs) & np.isfinite(low) & (low > 1e-9)
            checked += good.sum()
            viol += (lhs[good] < low[good] * (1 - 1e-6)).sum()
            if good.any():
                min_ratio = min(min_ratio, (lhs[good] / low[good]).min())
        Jx = J[idx] * L[idx][:, None, None]                 # derivative with respect to x/L
        JTJ = np.einsum('bij,bik->bjk', Jx, Jx)
        g = np.einsum('bij,bi->bj', Jx, vec[idx])
        Mx = JTJ + mu[idx][:, None, None] * np.eye(JTJ.shape[1])
        step = np.linalg.solve(Mx, -g[:, :, None])[:, :, 0]
        dy = (step[:, ::2] + 1j * step[:, 1::2]) * L[idx][:, None]
        ynew = y[idx] + dy
        vnew, Jnew = residual(ynew, L[idx])
        cnew = (vnew ** 2).sum(1)
        ok = np.isfinite(cnew) & (cnew < cost[idx])
        a = idx[ok]
        stall = np.zeros(starts, bool)
        stall[a] = (cost[a] - cnew[ok]) < 1e-13 * cost[a]
        y[a], vec[a], J[a], cost[a] = ynew[ok], vnew[ok], Jnew[ok], cnew[ok]
        mu[a] = np.maximum(mu[a] * 0.2, 1e-14)
        bad = idx[~ok]
        mu[bad] *= 5
        active[cost < 1e-27] = False
        active[mu > 1e12] = False
        active &= ~stall
    x = expand(y)
    res = np.abs(evaluate(x, False)).max(1)
    normdev = np.abs(np.sqrt((np.abs(x) ** 2).sum(1) / n) / L - 1)

conv = (res < 1e-11) & (normdev < 1e-6)
r = np.abs(x)
rm = r.mean(1, keepdims=True)
spread = np.abs(r / rm - 1).max(1)
ang = np.sort(np.angle(x), axis=1)
gaps = np.diff(np.concatenate([ang, ang[:, :1] + 2 * np.pi], axis=1), axis=1)
gdev = np.abs(gaps - 2 * np.pi / n).max(1)
poly = (spread < 1e-6) & (gdev < 1e-6)
print('n=%d H=%g mode=%s starts=%d: converged %d, of which regular %d-gons %d, NOT polygons %d; not converged %d (smallest residual there %s)'
      % (n, H, mode, starts, conv.sum(), n, (conv & poly).sum(), (conv & ~poly).sum(), (~conv).sum(),
         '%.4f' % res[~conv].min() if (~conv).any() else '-'))
if conv.any():
    print('   radii of converged solutions: %.3g .. %.3g;  worst deviation from a regular polygon %.1e (radii), %.1e (angles)'
          % (r[conv].min(), r[conv].max(), spread[conv & poly].max() if (conv & poly).any() else -1,
             gdev[conv & poly].max() if (conv & poly).any() else -1))
if mode == 'free' and (conv & poly).any():                 # which labelled polygons were reached?  there are (n-1)! modulo rotation
    X = x[conv & poly]
    lab = np.round(np.angle(X / X[:, :1]) * n / (2 * np.pi)).astype(int) % n
    print('   distinct labelled polygons reached (mod rotation, scale): %d of (n-1)! = %d' % (len({tuple(l) for l in lab}), F(n - 1)))
if (conv & ~poly).any():
    i = np.where(conv & ~poly)[0][0]
    print('   example of a non-polygonal solution: ', np.round(x[i], 6), ' residual %.1e' % res[i])
if mode == 'free' and H >= 0 and n <= 7:
    print('   smallest residual max_k|rho_k| seen at normalised distance D from the polygons (all iterates of all runs):')
    for b in range(len(minres)):
        if count[b]:
            print('      D in [%7.0e,%7.0e): min residual %.2e   (%d iterates)' % (edges[b], edges[b + 1], minres[b], count[b]))
    print('   proved bound 2 sum c_k|E_k||B_k| >= lower bound: %d iterates tested, %d violations, smallest ratio %.4f' % (checked, viol, min_ratio))
print('   %.1f s' % (time.time() - T0))
