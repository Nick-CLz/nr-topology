#!/usr/bin/env python3
"""A6-falsify, item (5) for LARGE n: search for non-polygonal solutions with C_k symmetry, n = p k.

x = union over i = 1..p of {a_i w^j : w = e^{2 pi i/k}, j = 0..k-1}.  Then E_l(x) = 0 automatically unless k | l, and the system
E_l = 0 (1 <= l <= n-1) becomes  sum_{i=1}^p f_{lk}(r_i) e^{i l beta_i} = 0,  l = 1..p-1,  r_i = |a_i|, beta_i = k arg a_i.
(p-1 complex equations, 2p real unknowns, for any k.)  f_q(r) = r^m h_q(Y_H(r)), cosh Y_H = (H+1+r^2)/(2r).
log h_q and h_q'/h_q by the positive downward recurrence (float64, vectorised over all points).
Batched Levenberg-Marquardt in (log r_i, beta_i) on rho_l = sum_i F_l(r_i) e^{i l beta_i} / (sum_i F_l(r_i)^2)^{1/2}.
The regular n-gons are r_1 = ... = r_p, {e^{i beta}} a regular p-gon.  'spread' = m * (max log r_i - min log r_i).
Reported: polygons found, zeros with spread > 1e-5 (would be COUNTEREXAMPLES), smallest |rho| among the other end points.
Positive control: the option fake=1 multiplies f_q by a non-monotone k-independent factor (1 + 3 exp(-(m(log r - c))^2)); then mixed radii
with equal values of the common factor are near-solutions and genuinely non-polygonal zeros exist; the search must find them.
usage: python3 A6-falsify_symmetric.py p k H starts seed [fake]      (sixth argument `fake` or 1: run the positive control)
"""
import sys, math, time
import numpy as np
np.seterr(all='ignore')


def radial(n, p, k, H, t, fake=0, c=0.0):
    """t = log r, shape (B,p).  returns a = log f_{lk}(r) and da/dt, shape (p-1,B,p)"""
    m = n - 1; r = np.exp(t)
    coshY = (H + 1 + r * r) / (2 * r); sinhY = np.sqrt(np.maximum(coshY ** 2 - 1, 0))
    if H == 0: sinhY = np.abs(r - 1 / r) / 2
    dY = np.where(sinhY > 0, (r * r - (H + 1)) / (2 * r * np.where(sinhY > 0, sinhY, 1)), 0.0)
    X = 2 * coshY; S = 2 * sinhY
    a = np.empty((p - 1,) + t.shape); da = np.empty_like(a)
    q = np.zeros_like(t); lh = np.zeros_like(t); b1 = np.zeros_like(t); b0 = np.zeros_like(t)      # h_{j+1}/h_j, log h_j, b_{j+1}, b_j
    for j in range(m, 0, -1):
        if j % k == 0 and 1 <= j // k <= p - 1: a[j // k - 1] = lh; da[j // k - 1] = b0
        t1 = (m + j + 1) * q; t2 = j * X; den = t1 + t2
        bn = (t1 * b1 + t2 * b0 + j * S) / den
        rk = den / (m - j + 1); lh = lh + np.log(rk); q = 1 / rk; b1 = b0; b0 = bn
        if j == k: break
    a = a + m * t; da = m + da * dY
    if fake:
        z = m * (t - c); g = 3 * np.exp(-z * z); a = a - m * t * 0.999 + np.log1p(g); da = da - 0.999 * m + (-2 * z * m * g) / (1 + g)
    return a, da


def system(n, p, k, H, y, jac=True, fake=0):
    B = y.shape[0]; t, be = y[:, :p], y[:, p:]
    a, da = radial(n, p, k, H, t, fake)
    a = a - a.max(2, keepdims=True); e = np.exp(a); w = e / np.sqrt((e * e).sum(2, keepdims=True))          # (p-1,B,p)
    l = np.arange(1, p)[:, None, None]; ph = np.exp(1j * l * be[None]); z = w * ph; R = z.sum(2)              # (p-1,B)
    F = np.concatenate([R.real, R.imag], 0).T
    if not jac: return F
    Jt = (z - R[:, :, None] * w * w) * da; Jb = 1j * l * z
    J = np.concatenate([np.concatenate([Jt.real, Jb.real], 2), np.concatenate([Jt.imag, Jb.imag], 2)], 0).transpose(1, 0, 2)
    return F, J


def lm(n, p, k, H, y, iters=300, tol=1e-13, fake=0):
    B, N = y.shape; y = y.copy(); lam = np.full(B, 1e-2); nu = np.full(B, 2.0); act = np.arange(B)
    F = system(n, p, k, H, y, False, fake); cost = (F ** 2).sum(1); gr = np.full(B, np.inf); idx = np.arange(N)
    m = n - 1; D = np.concatenate([np.full(p, 1.0 / m), np.ones(p)])
    for it in range(iters):
        if len(act) == 0: break
        Fa, J = system(n, p, k, H, y[act], True, fake); J = J * D
        A = np.einsum('bij,bik->bjk', J, J); g = np.einsum('bij,bi->bj', J, Fa); gr[act] = np.abs(g).max(1)
        A[:, idx, idx] += (lam[act] + 1e-14)[:, None]
        st = -np.linalg.solve(A, g[:, :, None])[:, :, 0]
        st = st * np.minimum(1, 1.5 / np.maximum(np.abs(st).max(1), 1e-300))[:, None]
        yn = y[act] + st * D; Fn = system(n, p, k, H, yn, False, fake); cn = (Fn ** 2).sum(1)
        ok = np.isfinite(cn) & (cn < cost[act]); i = act[ok]; y[i] = yn[ok]; cost[i] = cn[ok]
        lam[act] = np.where(ok, np.maximum(lam[act] * 0.25, 1e-14), np.minimum(lam[act] * nu[act], 1e10)); nu[act] = np.where(ok, 2.0, np.minimum(nu[act] * 2, 1e5))
        act = act[(cost[act] > tol ** 2) & (gr[act] > 1e-11)]
    return y, np.sqrt(cost), gr


def main():
    p, k, H, B, seed = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    fake = int(sys.argv[6] in ('1', 'fake')) if len(sys.argv) > 6 else 0
    n = p * k; m = n - 1; rng = np.random.default_rng(seed); t0 = time.time()
    # self-check of the radial functions against the binomial formula (small n only)
    if n <= 40:
        r = 1.7; a, _ = radial(n, p, k, H, np.array([[math.log(r)]] * 1)); q = k
        ex = sum(math.factorial(m) / (math.factorial(b) * math.factorial(b + q) * math.factorial(m - 2 * b - q)) * r ** (2 * b + q) * (H + 1 + r * r) ** (m - 2 * b - q) for b in range((m - q) // 2 + 1))
        print('   check f_k(1.7): relative error %.1e' % abs(math.exp(a[0, 0, 0] - math.log(ex)) - 1))
    c = 0.5 * math.log(1 + H)
    base = c + rng.uniform(-2.2, 2.2, (B, 1)) * math.log(n)                         # common log-radius, |y| up to 2.2 log n
    base[: B // 4] = c + rng.normal(0, 1.0, (B // 4, 1)); base[B // 4: B // 3] = c + rng.normal(0, 3.0 / m, (B // 3 - B // 4, 1))
    width = np.exp(rng.uniform(math.log(0.3), math.log(3 * m), (B, 1))) / m          # spread of log r between 0.3/m and 3
    if fake: base = rng.normal(0, 2.0 / m, (B, 1)); width = np.full((B, 1), 1.5 / m)
    t = base + width * rng.standard_normal((B, p)); be = 2 * np.pi * rng.random((B, p))
    y, r, g = lm(n, p, k, H, np.concatenate([t, be], 1), fake=fake)
    w = np.where((r > 1e-11) & (g > 1e-7))[0]                                         # every run that is not yet stationary
    if len(w): y[w], r[w], g[w] = lm(n, p, k, H, y[w], iters=1500, fake=fake)
    t = y[:, :p]; sp = m * (t.max(1) - t.min(1)); zero = r < 1e-10; pol = zero & (sp < 1e-5); cex = zero & ~pol; oth = ~zero
    # points at r = 0 or infinity relative to the others would show up as huge spread; they cannot be zeros unless listed in cex
    s = 'n=%d (p=%d, k=%d) H=%g%s: %d starts -> polygons %d, NON-POLYGONAL ZEROS %d, other end points %d' % (n, p, k, H, ' [FAKE control]' if fake else '', B, pol.sum(), cex.sum(), oth.sum())
    if oth.sum(): s += ', smallest |rho| among them %.4f; not stationary (gradient > 1e-5): %d%s' % (r[oth].min(), (oth & (g > 1e-5)).sum(),
                       ', their smallest |rho| %.4f' % r[oth & (g > 1e-5)].min() if (oth & (g > 1e-5)).any() else '')
    print(s + '  [%.0fs]' % (time.time() - t0), flush=True)
    for i in np.where(cex)[0][:3]: print('     zero: |rho|=%.1e spread=%.4g  m log r = %s  beta/pi = %s' % (r[i], sp[i], np.round(m * t[i], 4), np.round(np.mod(y[i, p:] / np.pi, 2), 4)))


if __name__ == '__main__':
    main()
