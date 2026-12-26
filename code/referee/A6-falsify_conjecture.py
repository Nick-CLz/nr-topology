#!/usr/bin/env python3
"""A6-falsify, item (5): search for non-polygonal solutions of the Nikolov-Rafailov system.

System: sum_j (H + |z - x_j|^2)^{n-1} constant on |z| = 1  <=>  E_k(x) = sum_j x_j^k g_k(|x_j|^2) = 0, k = 1..m = n-1,
   x^k g_k(|x|^2) = f_k(|x|) e^{ik arg x},  f_k(r) = [w^k] (H+1+r^2 + r(w+1/w))^m   (sign (-1)^k dropped).
The formula for g_k is checked against a direct FFT of the left-hand side (selftest).

Scale-free residual:  rho_k = E_k / (sum_j f_k(|x_j|)^2)^{1/2},  |rho|^2 = sum_k |rho_k|^2 .
   (x -> 0 is NOT a zero of rho: there rho_k -> p_k(x)/(sum |x_j|^{2k})^{1/2}, p_k = power sums.)
x is a regular n-gon centred at 0 iff p_1 = ... = p_{n-1} = 0.  Smooth, permutation-invariant deflation factor:
   eta(x)^2 = sum_{k=1}^{m} |p_k|^2 / sum_j |x_j|^{2k}  (zero exactly at the regular n-gons).
Distance d(x) = relative distance of x to the best regular n-gon (points sorted by angle), 0 <= d <= 1.

Runs (batched Levenberg-Marquardt, analytic Jacobian, random starts of several kinds incl. repeated points, conjugation-symmetric
configurations, points at 0, near-polygons, widely spread radii, overall scale 10^-2..10^2 times sqrt(1+|H|)):
 plain    : minimise |rho|^2;  every run is classified: polygon (d < 1e-6 and |rho| < 1e-9), other zero (|rho| < 1e-9, d > 1e-6:
            would be a COUNTEREXAMPLE), or local minimum with |rho| > 0 (smallest value reported).
 deflated : minimise |rho/eta|^2: polygons are removed, so a zero is a counterexample; the smallest value of q = |rho|/eta is
            'the smallest residual away from polygons, relative to the distance'.
 shell    : minimise |rho| subject to d = delta (penalty), delta = 0.05, 0.1, 0.3: smallest residual at a given distance.
 control  : the same code for H < -1, where non-polygonal solutions exist, must find them.
 follow   : repeats the plain search and continues EVERY run that had not finished for `more` further iterations.
usage: python3 A6-falsify_conjecture.py run n H1,H2,.. starts seed | control n H starts seed | follow n H starts seed more | selftest
"""
import sys, math, time
import numpy as np

np.seterr(all='ignore')


class NR:
    def __init__(self, n, H):
        self.n, self.m, self.H = n, n - 1, H
        m = self.m; a = 1.0 + H; self.G = []; self.dG = []
        for k in range(1, m + 1):
            c = np.zeros(m - k + 1)                               # ascending powers of s
            for b in range((m - k) // 2 + 1):
                e = m - 2 * b - k
                w = math.factorial(m) / (math.factorial(b) * math.factorial(b + k) * math.factorial(e))
                for i in range(e + 1):                             # s^b (a+s)^e
                    c[b + i] += w * math.comb(e, i) * a ** (e - i)
            self.G.append(c); self.dG.append(c[1:] * np.arange(1, len(c)))

    @staticmethod
    def horner(c, s):
        r = np.zeros_like(s)
        for v in c[::-1]: r = r * s + v
        return r

    def rho(self, x, jac=True):
        """x: (B,n) complex -> rho (B,m) complex, d rho/du, d rho/dv (B,m,n) complex"""
        B, n = x.shape; m = self.m; s = (x * x.conj()).real
        R = np.empty((B, m), complex)
        if jac: Ju = np.empty((B, m, n), complex); Jv = np.empty((B, m, n), complex)
        xk1 = np.ones_like(x); sk1 = np.ones_like(s)
        for k in range(1, m + 1):
            xk = xk1 * x; sk = sk1 * s
            g = self.horner(self.G[k - 1], s)
            E = (xk * g).sum(1); P = (sk * g * g).sum(1); N = np.sqrt(P); R[:, k - 1] = E / N
            if jac:
                dg = self.horner(self.dG[k - 1], s)
                h1 = k * xk1 * g + xk * x.conj() * dg; h2 = xk * x * dg
                dP = k * sk1 * g * g + 2 * sk * g * dg
                f = (0.5 * E / (P * N))[:, None]
                Ju[:, k - 1] = (h1 + h2) / N[:, None] - f * dP * 2 * x.real
                Jv[:, k - 1] = 1j * (h1 - h2) / N[:, None] - f * dP * 2 * x.imag
            xk1 = xk; sk1 = sk
        return (R, Ju, Jv) if jac else R

    def eta2(self, x, jac=True):
        s = (x * x.conj()).real; B, n = x.shape; e = np.zeros(B)
        gu = np.zeros((B, n)); gv = np.zeros((B, n)); xk1 = np.ones_like(x); sk1 = np.ones_like(s)
        for k in range(1, self.m + 1):
            xk = xk1 * x; sk = sk1 * s; p = xk.sum(1); S = sk.sum(1); a2 = (p * p.conj()).real
            e += a2 / S
            if jac:
                t = 2 * k * (p.conj()[:, None] * xk1) / S[:, None]
                c = (a2 / S ** 2)[:, None] * k * sk1 * 2
                gu += t.real - c * x.real; gv += -t.imag - c * x.imag
            xk1 = xk; sk1 = sk
        return (e, gu, gv) if jac else e


def dist(x):
    """relative distance to the regular n-gons (vertices matched in angular order)"""
    n = x.shape[1]; o = np.argsort(np.angle(x), axis=1); xs = np.take_along_axis(x, o, 1)
    c = (xs * np.exp(-2j * np.pi * np.arange(n) / n)).mean(1)
    return np.sqrt(np.maximum(0, 1 - n * np.abs(c) ** 2 / (np.abs(x) ** 2).sum(1)))


def residual(sys_, x, mode, delta, jac=True):
    """real residual vector F (B, M) and Jacobian (B, M, 2n) with respect to (u, v)"""
    B, n = x.shape; m = sys_.m
    if not jac:
        R = sys_.rho(x, False)
        if mode == 'deflated':
            R = R / np.sqrt(sys_.eta2(x, False))[:, None]
        F = np.concatenate([R.real, R.imag], 1)
        if mode == 'shell':
            d = dist(x); F = np.concatenate([F, 3.0 * (d[:, None] ** 2 / delta ** 2 - 1)], 1)
        return F
    R, Ju, Jv = sys_.rho(x)
    if mode == 'deflated':
        e, gu, gv = sys_.eta2(x); q = np.sqrt(e)[:, None]
        # d(R/eta) = dR/eta - R d(eta^2)/(2 eta^3)
        f = (R / (2 * q ** 3))[:, :, None]
        Ju = Ju / q[:, :, None] - f * gu[:, None, :]; Jv = Jv / q[:, :, None] - f * gv[:, None, :]; R = R / q
    J = np.concatenate([np.concatenate([Ju.real, Jv.real], 2), np.concatenate([Ju.imag, Jv.imag], 2)], 1)
    F = np.concatenate([R.real, R.imag], 1)
    if mode == 'shell':
        o = np.argsort(np.angle(x), axis=1); rk = np.argsort(o, axis=1)
        w = np.exp(-2j * np.pi * rk / n); c = (x * w).mean(1); S = (np.abs(x) ** 2).sum(1); d2 = 1 - n * np.abs(c) ** 2 / S
        t = 2 * c.conj()[:, None] * w                                  # d(n|c|^2) = Re(t dx)
        du = -t.real / S[:, None] + (1 - d2)[:, None] * 2 * x.real / S[:, None]
        dv = t.imag / S[:, None] + (1 - d2)[:, None] * 2 * x.imag / S[:, None]
        F = np.concatenate([F, 3.0 * (d2[:, None] / delta ** 2 - 1)], 1)
        J = np.concatenate([J, 3.0 / delta ** 2 * np.concatenate([du, dv], 1)[:, None, :]], 1)
    return F, J


def lm(sys_, x, mode='plain', delta=0.1, iters=400, tol=1e-13, gtol=1e-8):
    """batched Levenberg-Marquardt with gain-ratio damping (Nielsen).  Returns x, |F|, scaled gradient norm.
    A run stops only when |F| < tol or the scaled gradient max_j |x|_max |dF^2/dx_j| < gtol; otherwise it uses all iterations."""
    B, n = x.shape; x = x.copy(); lam = np.full(B, 1e-2); nu = np.full(B, 2.0); act = np.arange(B); gr = np.full(B, np.inf)
    F = residual(sys_, x, mode, delta, False); cost = (F ** 2).sum(1); idx = np.arange(2 * n)
    for it in range(iters):
        if len(act) == 0: break
        xa = x[act]; Fa, J = residual(sys_, xa, mode, delta)
        A = np.einsum('bij,bik->bjk', J, J); g = np.einsum('bij,bi->bj', J, Fa)
        r2 = np.abs(xa) ** 2; gr[act] = np.abs(g).max(1) * np.sqrt(r2.max(1))
        sc = np.sqrt(np.maximum(r2, 0.01 * r2.mean(1, keepdims=True))); D = np.concatenate([sc, sc], 1)
        A = A * D[:, :, None] * D[:, None, :]; g = g * D
        tr = np.einsum('bii->b', A) / (2 * n) + 1e-300; mu = lam[act] * tr
        A[:, idx, idx] += (mu + 1e-15 * tr)[:, None]
        try:
            st = -np.linalg.solve(A, g[:, :, None])[:, :, 0]
        except np.linalg.LinAlgError:
            A[:, idx, idx] += 1e-9 * tr[:, None]; st = -np.linalg.solve(A, g[:, :, None])[:, :, 0]
        dx = st * D; dx = dx[:, :n] + 1j * dx[:, n:]
        shrink = np.minimum(1, 0.7 / np.maximum(np.abs(dx).max(1) / np.sqrt(r2.max(1)), 1e-300))
        xn = xa + dx * shrink[:, None]; Fn = residual(sys_, xn, mode, delta, False); cn = (Fn ** 2).sum(1)
        pred = (st * (mu[:, None] * st - g)).sum(1)                       # predicted decrease of |F|^2
        gain = (cost[act] - cn) / np.maximum(pred, 1e-300); ok = np.isfinite(cn) & (cn < cost[act])
        i = act[ok]; x[i] = xn[ok]; cost[i] = cn[ok]
        lam[act] = np.where(ok, np.maximum(lam[act] * np.clip(1 - (2 * np.minimum(gain, 1) - 1) ** 3, 0.1, 1.0), 1e-15), np.minimum(lam[act] * nu[act], 1e12))
        nu[act] = np.where(ok, 2.0, np.minimum(nu[act] * 2, 1e6))
        act = act[(cost[act] > tol ** 2) & (gr[act] > gtol)]
    return x, np.sqrt(cost), gr


def starts(n, H, B, rng):
    """mixture of start distributions"""
    sc = math.sqrt(1 + abs(H)); out = []
    ang = lambda b: np.exp(2j * np.pi * rng.random((b, n)))
    b = B // 8 + 1
    out.append(ang(b) * np.exp(rng.normal(0, 0.3, (b, n))))                          # near one circle
    out.append(ang(b) * np.exp(rng.uniform(-2, 2, (b, n))))                          # spread radii
    out.append(rng.standard_normal((b, n)) + 1j * rng.standard_normal((b, n)))       # gaussian
    base = np.exp(2j * np.pi * np.arange(n) / n)[None, :]
    out.append(base * np.exp(rng.normal(0, 0.5, (b, n)) + 1j * rng.normal(0, 0.4, (b, n))))     # distorted polygons
    z = ang(b) * np.exp(rng.normal(0, 0.6, (b, n))); z[:, 1] = z[:, 0]                # a double point
    if n >= 5: z[b // 2:, 3] = z[b // 2:, 2]                                          # two double points
    out.append(z)
    z = ang(b) * np.exp(rng.normal(0, 0.6, (b, n)))                                   # symmetric under conjugation
    npairs = rng.integers(0, n // 2 + 1, b)
    for p in range(n // 2 + 1):
        w = npairs == p
        for q in range(p): z[w, 2 * q + 1] = z[w, 2 * q].conj()
        for j in range(2 * p, n): z[w, j] = np.abs(z[w, j]) * np.sign(rng.standard_normal(w.sum()))
    out.append(z)
    k = rng.integers(1, n); z = np.exp(2j * np.pi * np.outer(np.ones(b), np.arange(n)) / max(k, 1)) * np.exp(rng.normal(0, 0.15, (b, n)))
    out.append(z)                                                                     # multiply covered k-gons, perturbed
    z = ang(b) * np.exp(rng.normal(0, 0.3, (b, n))); z[:, 0] *= 1e-3; out.append(z)   # one point near 0
    x = np.concatenate(out)[:B]
    return x * sc * np.exp(rng.normal(0, 1.2, (len(x), 1)))


def selftest():
    rng = np.random.default_rng(0); worst = 0; wj = {'plain': 0, 'deflated': 0, 'shell': 0}
    for n in range(3, 8):
        for H in (0, 0.3, 5, -2.0):
            S = NR(n, H); x = starts(n, H, 64, rng); N = 64; z = np.exp(2j * np.pi * np.arange(N) / N); m = n - 1
            f = ((H + np.abs(z[None, :, None] - x[:, None, :]) ** 2) ** m).sum(2); c = np.fft.fft(f, axis=1) / N
            s = np.abs(x) ** 2
            for k in range(1, m + 1):
                g = S.horner(S.G[k - 1], s); E = (x ** k * g).sum(1)                   # coefficient of e^{-ik phi} is (-1)^k E_k
                worst = max(worst, np.max(np.abs(c[:, -k] - (-1) ** k * E) / np.abs(c[:, 0])))
            for mode in wj:                                                           # Jacobian by central differences
                # 'shell' uses the matching sorted by angle, which is not differentiable at configurations with equal arguments
                # (start kinds 4, 5, 6); there only kinds 0-3 and 7 are compared
                b = 64 // 8 + 1; y = np.concatenate([x[:4 * b], x[7 * b:]]) if mode == 'shell' else x
                F, J = residual(S, y, mode, 0.2); h = 1e-6
                for j in range(2 * n):
                    e = np.zeros((1, n), complex); e[0, j % n] = h if j < n else 1j * h
                    sc = np.abs(y).max(1, keepdims=True)
                    D = (residual(S, y + e * sc, mode, 0.2, False) - residual(S, y - e * sc, mode, 0.2, False)) / (2 * h * sc)
                    wj[mode] = max(wj[mode], np.max(np.abs(D - J[:, :, j]) / (np.abs(J).max((1, 2))[:, None] + 1e-30)))
    print('selftest: Fourier coefficients (FFT of the original sum) vs formula: %.1e ; Jacobian vs central differences: %s' % (worst, {k: '%.0e' % v for k, v in wj.items()}))


def run(n, Hs, B, seed, control=False):
    for H in Hs:
        t0 = time.time(); rng = np.random.default_rng(seed + 1000 * n + int(1000 * abs(H))); S = NR(n, H)
        # plain
        x, r, g = lm(S, starts(n, H, B, rng))
        w = np.where((r > 1e-11) & (g > 1e-6))[0]                          # unfinished runs: continue them
        if len(w): x[w], r[w], g[w] = lm(S, x[w], iters=1000)
        w = np.where((r > 1e-11) & (r < 0.2))[0]                           # small residual but not zero: a degenerate zero?  continue
        if len(w): x[w], r[w], g[w] = lm(S, x[w], iters=4000, gtol=1e-14)
        d = dist(x)
        zero = r < 1e-9; pol = zero & (d < 1e-6); cex = zero & (d >= 1e-6); stat = ~zero & (g < 1e-4); unf = ~zero & ~stat
        txt = 'n=%d H=%-5g plain: %d starts -> polygons %d, NON-POLYGONAL ZEROS %d, nonzero stationary %d, unfinished %d' % (n, H, len(x), pol.sum(), cex.sum(), stat.sum(), unf.sum())
        for nm, q in (('stationary', stat), ('unfinished', unf)):
            if q.sum():
                i = np.where(q)[0][np.argmin(r[q])]; txt += '; smallest |rho| %s %.4f (d=%.3f)' % (nm, r[i], d[i])
        print(txt, flush=True)
        if cex.sum():
            for i in np.where(cex)[0][:3]: print('    zero: |rho|=%.1e d=%.4f |x_j|=%s arg/pi=%s' % (r[i], d[i], np.round(np.sort(np.abs(x[i])), 4), np.round(np.sort(np.angle(x[i]) / np.pi), 4)))
        # deflated
        x, q, g = lm(S, starts(n, H, B, rng), 'deflated', iters=200, gtol=1e-6)
        w = np.where((q > 1e-11) & (q < 0.45))[0]                          # small q but not zero: continue
        if len(w): x[w], q[w], g[w] = lm(S, x[w], 'deflated', iters=2000)
        d = dist(x); i = int(np.argmin(q)); rr = np.sqrt((np.abs(S.rho(x, False)) ** 2).sum(1))
        print('          deflated: %d starts, zeros of rho/eta: %d, slowly drifting %d; smallest q=|rho|/eta = %.5f at d=%.3g, |rho|=%.3g, |x_j|=%s (median end value %.3f)'
              % (len(x), int((q < 1e-9).sum()), int(((q > 1e-9) & (g > 1e-4)).sum()), q[i], d[i], rr[i], np.round(np.sort(np.abs(x[i])), 3), np.median(q)), flush=True)
        if not control:
            out = []
            for delta in (0.05, 0.1, 0.3):
                y, c, g = lm(S, starts(n, H, B // 4, rng), 'shell', delta, iters=300); d = dist(y); rr = np.sqrt((np.abs(S.rho(y, False)) ** 2).sum(1))
                w = np.abs(d / delta - 1) < 0.1
                out.append('d~%.2f: min|rho|=%.4f (|rho|/d=%.3f)' % (delta, rr[w].min() if w.any() else np.nan, (rr[w] / d[w]).min() if w.any() else np.nan))
            print('          shells:   ' + '; '.join(out) + '   [%.0fs]' % (time.time() - t0), flush=True)


def follow(n, H, B, seed, more):
    t0 = time.time(); rng = np.random.default_rng(seed + 1000 * n + int(1000 * abs(H))); S = NR(n, H)       # same starts as `run`
    x, r, g = lm(S, starts(n, H, B, rng)); w = np.where((r > 1e-11) & (g > 1e-6))[0]; x[w], r[w], g[w] = lm(S, x[w], iters=1000)
    u = np.where((r > 1e-9) & (g > 1e-4))[0]; r0 = r[u]
    y, q, h = lm(S, x[u], iters=more, gtol=1e-7); d = dist(y); z = q < 1e-9
    print('n=%d H=%g seed %d: %d unfinished runs (|rho| from %.4f) continued for %d iterations -> polygons %d, NON-POLYGONAL ZEROS %d, nonzero %d with smallest |rho| %.4f, largest remaining gradient %.0e, largest further decrease of |rho|^2 in the last stage among them %.1e  [%.0fs]'
          % (n, H, seed, len(u), r0.min(), more, (z & (d < 1e-6)).sum(), (z & (d >= 1e-6)).sum(), (~z).sum(), q[~z].min(), h[~z].max(), (r0[~z] ** 2 - q[~z] ** 2).max(), time.time() - t0), flush=True)


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'selftest'
    if mode == 'selftest': selftest()
    elif mode == 'follow': follow(int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]))
    else:
        n = int(sys.argv[2]); Hs = [float(v) for v in sys.argv[3].split(',')]; B = int(sys.argv[4]); seed = int(sys.argv[5])
        run(n, Hs, B, seed, mode == 'control')
