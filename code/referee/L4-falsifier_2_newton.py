"""Checker L4, part 2: the statement of Theorem thm:limits(i) itself, by Newton's method.

Many systems E_k(x) = sum_j x_j^k g_k(|x_j|^2), k = 1..n-1, with random nondecreasing C^1 functions g_k (every start has its
own system); damped minimum-norm Newton iteration on the sphere |x|^2 = n; every zero that is found is classified.
Families:  polynomial: c_0 + sum of powers <= 12;   step: c_0 + sum of logistic steps of width 0.003..0.3;
           steep: c_0 + powers 5..80;               mixed: the family is drawn separately for each k;
           targeted: x is prescribed near a configuration whose margin (part 1) is small, and the g_k are sharp steps
           between the moduli of x whose heights minimise |E_k(x)| (exactly, in the plane); Newton starts near x.
The random families are also run for n = 5, 6, 7 to see how strong this test is.
Positive control: the targeted family for n = 5 must produce zeros that are not regular pentagons (Theorem thm:limits(ii)).
"""
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import time
import numpy as np

T0 = time.time()
rng = np.random.default_rng(4242)
Q = 4        # number of increasing terms per function


class Systems:
    """g_k(t) = c0 + sum_q h_q B_q(t), B_q = logistic((t-a)/b) (kind 0) or t^a (kind 1); arrays of shape (N, n-1[, Q])"""

    def __init__(self, c0, h, a, b, kind):
        self.p = (c0, h, a, b, kind)

    def take(self, idx):
        return Systems(*[x[idx] for x in self.p])

    def g(self, tau):
        """values and derivatives, shape (N, n-1, n)"""
        c0, h, a, b, kind = self.p
        t = tau[:, None, None, :]
        A, B, H, K = a[..., None], b[..., None], h[..., None], kind[..., None]
        y = np.clip((t - A) / B, -600, 600)
        s = 1 / (1 + np.exp(-y))
        tt = np.maximum(t, 1e-200)
        with np.errstate(under="ignore"):
            pw = np.exp(np.clip(A * np.log(tt), -690, 690))
        val = np.where(K == 0, s, pw)
        der = np.where(K == 0, s * (1 - s) / B, A * pw / tt)
        return c0[..., None] + (H * val).sum(2), (H * der).sum(2)


def random_systems(N, n, fam):
    m = n - 1
    kind = np.zeros((N, m, Q), int)
    f = np.full((N, m), {"polynomial": 0, "step": 1, "steep": 2, "mixed": -1}[fam])
    if fam == "mixed":
        f = rng.integers(0, 3, (N, m))
    kind = np.where(f[..., None] == 1, 0, 1)
    kind = np.broadcast_to(kind, (N, m, Q)).copy()
    a = np.where(f[..., None] == 0, rng.integers(1, 13, (N, m, Q)), 0.0)
    a = np.where(f[..., None] == 1, rng.uniform(0, 2.5, (N, m, Q)), a)
    a = np.where(f[..., None] == 2, rng.uniform(5, 80, (N, m, Q)), a)
    b = 10 ** rng.uniform(-2.5, -0.5, (N, m, Q))
    h = np.exp(1.5 * rng.standard_normal((N, m, Q))) * (rng.random((N, m, Q)) < 0.7)
    c0 = 10 ** rng.uniform(-3, 1, (N, m))
    return Systems(c0, h, a, b, kind)


def residual(S, X, jac=True):
    """relative residuals E_k / sum_j |x_j|^k g_k and the real Jacobian of the E_k with the same scaling"""
    N, n = X.shape
    tau = X.real ** 2 + X.imag ** 2
    v, d = S.g(tau)
    r = np.sqrt(tau)
    E = np.empty((N, n - 1), complex)
    J = np.empty((N, 2 * (n - 1), 2 * n)) if jac else None
    P = np.ones_like(X)
    for k in range(1, n):
        Pm, P = P, P * X
        s = np.maximum((r ** k * v[:, k - 1]).sum(1), 1e-300)
        E[:, k - 1] = (P * v[:, k - 1]).sum(1) / s
        if jac:
            a = (k * Pm * v[:, k - 1] + P * d[:, k - 1] * X.conj()) / s[:, None]
            b = P * d[:, k - 1] * X / s[:, None]
            cu, cv = a + b, 1j * (a - b)
            J[:, 2 * k - 2, :n], J[:, 2 * k - 2, n:] = cu.real, cv.real
            J[:, 2 * k - 1, :n], J[:, 2 * k - 1, n:] = cu.imag, cv.imag
    return E, J


def newton(S, X, iters=60):
    N, n = X.shape
    nor = lambda Y: Y * np.sqrt(n / (np.abs(Y) ** 2).sum(1))[:, None]
    X = nor(X)
    merit = lambda S, Y: (np.abs(residual(S, Y, False)[0]) ** 2).sum(1)
    f = merit(S, X)
    act = np.ones(N, bool)
    for _ in range(iters):
        idx = np.nonzero(act)[0]
        if len(idx) == 0:
            break
        Y, Si = X[idx], S.take(idx)
        E, J = residual(Si, Y)
        m = len(idx)
        R = np.zeros((m, 2 * n - 1))
        R[:, 0:-1:2], R[:, 1:-1:2] = E.real, E.imag
        A = np.empty((m, 2 * n - 1, 2 * n))
        A[:, :-1] = J
        A[:, -1, :n], A[:, -1, n:] = 2 * Y.real / n, 2 * Y.imag / n
        G = A @ A.transpose(0, 2, 1)
        G += 1e-14 * np.eye(2 * n - 1) * np.trace(G, axis1=1, axis2=2)[:, None, None]
        s = -(A.transpose(0, 2, 1) @ np.linalg.solve(G, R[:, :, None]))[:, :, 0]
        dx = s[:, :n] + 1j * s[:, n:]
        best, Xb = f[idx].copy(), Y.copy()
        for t in (1, 0.5, 0.2, 0.05, 0.01, 0.001):
            Z = nor(Y + t * dx)
            g = merit(Si, Z)
            b = g < best
            best[b], Xb[b] = g[b], Z[b]
        done = (best >= f[idx] * (1 - 1e-6)) | (best < 1e-28)
        X[idx], f[idx] = Xb, best
        act[idx[done]] = False
    return X, np.sqrt(f)


def defect(X):
    """0 exactly for the labelled regular n-gons: spread of the moduli and deviation of the sorted gaps from 2 pi/n"""
    n = X.shape[1]
    r = np.abs(X)
    a = np.sort(np.angle(X), axis=1)
    gap = np.diff(np.hstack([a, a[:, :1] + 2 * np.pi]), axis=1)
    return np.maximum((r.max(1) - r.min(1)) / r.max(1), np.abs(gap - 2 * np.pi / n).max(1))


def starts(N, n):
    kind = rng.integers(0, 3, N)[:, None]
    mod = np.where(kind == 0, np.exp(rng.uniform(0, 1, (N, 1)) * rng.standard_normal((N, n))),
                   np.exp(10 ** rng.uniform(-3, -0.5, (N, 1)) * rng.standard_normal((N, n))))
    reg = np.array([rng.permutation(n) for _ in range(N)]) * 2 * np.pi / n + 10 ** rng.uniform(-2, 0, (N, 1)) * rng.standard_normal((N, n))
    return mod * np.exp(1j * np.where(kind == 2, reg, rng.uniform(0, 2 * np.pi, (N, n))))


def margin(theta):
    n = theta.shape[1]
    out = np.full(len(theta), -np.inf)
    for k in range(1, n):
        V = np.cumsum(np.exp(1j * k * theta)[:, ::-1], axis=1)[:, ::-1]
        c = [np.angle(V[:, i]) for i in range(n)]
        for i in range(n):
            for j in range(i):
                a = np.angle(V[:, i] - V[:, j])
                c += [a + np.pi / 2, a - np.pi / 2]
        L = np.exp(-1j * np.stack(c, 1))
        out = np.maximum(out, (L[:, :, None] * V[:, None, :]).real.min(axis=2).max(axis=1))
    return out


def heights(V):
    """h >= 0 which minimises |V_1 + sum_i h_i V_{i+1}| in the plane: a pair of generators if -V_1 is in their cone, else one ray"""
    b, W = -V[0], V[1:]
    q = len(W)
    best, sol = abs(b), np.zeros(q)
    exact = None
    for i in range(q):
        t = (b * W[i].conjugate()).real / max(abs(W[i]) ** 2, 1e-300)
        if t > 0 and abs(b - t * W[i]) < best:
            best, sol = abs(b - t * W[i]), t * np.eye(q)[i]
        for j in range(i):
            D = (W[i].conjugate() * W[j]).imag
            if abs(D) > 1e-9:
                u, v = (b.conjugate() * W[j]).imag / D, (W[i].conjugate() * b).imag / D
                if u >= 0 and v >= 0 and (exact is None or u + v < exact.sum()):
                    exact = u * np.eye(q)[i] + v * np.eye(q)[j]
    return sol if exact is None else exact


def targeted(N, n, pool, iters):
    """angles with small margin (random pool, then a few steps of a random search), moduli |x_1| < ... < |x_n|, fitted steps"""
    th = rng.uniform(-np.pi, np.pi, (pool, n))
    f = margin(th)
    th = th[np.argsort(f)[:N]]
    f = margin(th)
    s = np.full(N, 0.2)
    for _ in range(iters):
        p = th + s[:, None] * rng.standard_normal(th.shape)
        g = margin(p)
        b = g < f
        th[b], f[b] = p[b], g[b]
        s = np.where(b, s * 1.4, s * 0.87)
    # keep the points away from the regular polygons
    keep = defect(np.exp(1j * th)) > 0.02
    th, f = th[keep], f[keep]
    N = len(th)
    gap = 10 ** rng.uniform(-2.5, -0.7, (N, 1)) * rng.uniform(0.3, 1, (N, n))
    r = np.exp(np.cumsum(gap, axis=1))
    X = r * np.exp(1j * th)
    X *= np.sqrt(n / (np.abs(X) ** 2).sum(1))[:, None]
    tau = np.abs(X) ** 2
    m = n - 1
    c0 = np.ones((N, m))
    h = np.zeros((N, m, Q))
    a = np.zeros((N, m, Q))
    b = np.ones((N, m, Q))
    mid, wid = (tau[:, 1:] + tau[:, :-1]) / 2, np.diff(tau, axis=1) / rng.uniform(12, 60, (N, 1))
    a[:, :, : n - 1], b[:, :, : n - 1] = mid[:, None, :], wid[:, None, :]
    for i in range(N):
        for k in range(1, n):
            z = X[i] ** k
            V = np.cumsum(z[::-1])[::-1]
            h[i, k - 1, : n - 1] = heights(V)
    return Systems(c0, h, a, b, np.zeros((N, m, Q), int)), X, f


def reseed(seed):
    global rng
    rng = np.random.default_rng(seed)


def report(name, n, X, f, extra=""):
    ok = f < 1e-10
    d = defect(X[ok])
    print(f"   n={n} {name:11s} systems {len(X)}, zeros found {ok.sum()}, not regular {int(np.sum(d > 1e-6))},"
          f" largest defect of the others {d[d <= 1e-6].max() if np.any(d <= 1e-6) else 0:.1e}{extra}  [{time.time() - T0:.0f}s]", flush=True)
    return ok


for n in (3, 4):
    for fam in ("polynomial", "step", "steep", "mixed"):
        N = 9000
        S = random_systems(N, n, fam)
        X, f = newton(S, starts(N, n))
        report(fam, n, X, f)
print("   the same random test for n = 5, 6, 7 (it does not find the zeros of part (ii), so it is a weak test):")
for n in (5, 6, 7):
    for fam in ("polynomial", "step", "steep"):
        S = random_systems(3000, n, fam)
        X, f = newton(S, starts(3000, n))
        report(fam, n, X, f)
for n, N, pool, iters in ((3, 3000, 40000, 10), (4, 3000, 60000, 25), (5, 900, 60000, 700)):
    reseed(500 + n)
    S, X0, mu = targeted(N, n, pool, iters)
    N = len(X0)
    e0 = np.sqrt((np.abs(residual(S, X0, False)[0]) ** 2).sum(1))
    X, f = newton(S, X0.copy())
    ok = report("targeted", n, X, f, f"; relative residual at the prescribed x: median {np.median(e0):.3f}, smallest {e0.min():.1e}")
    if n == 5:
        d = defect(X)
        i = [j for j in range(N) if ok[j] and d[j] > 1e-6]
        if i:
            x = X[i[0]] * np.exp(-1j * np.angle(X[i[0]][-1]))
            print("        positive control, one of the zeros: moduli", np.round(np.abs(x), 4), "angles", np.round(np.degrees(np.angle(x)), 2))

print("index of the regular n-gons (first paragraph of the new section): sign of the determinant on the complement of Cx")
for n in (3, 4, 5, 6):
    N = 1500
    signs, smin = set(), np.inf
    for fam in ("polynomial", "step", "steep", "mixed"):
        S = random_systems(N, n, fam)
        X = np.exp(2j * np.pi * np.array([rng.permutation(n) for _ in range(N)]) / n) * np.exp(1j * rng.uniform(0, 7, (N, 1)))
        E, J = residual(S, X)
        assert np.abs(E).max() < 1e-12
        U = np.array([np.linalg.svd(x.conj()[None, :])[2][1:].conj() for x in X])        # (N, n-1, n)
        B = np.zeros((N, 2 * n, 2 * n - 2))
        B[:, :n, 0::2], B[:, n:, 0::2] = U.real.transpose(0, 2, 1), U.imag.transpose(0, 2, 1)
        B[:, :n, 1::2], B[:, n:, 1::2] = -U.imag.transpose(0, 2, 1), U.real.transpose(0, 2, 1)
        A = J @ B
        A /= np.linalg.norm(A, axis=2)[:, :, None]
        d = np.linalg.det(A)
        signs |= set(np.sign(d).astype(int).tolist())
        smin = min(smin, np.abs(d).min())
    print(f"   n={n}: {4 * N} random systems, indices {sorted(signs)}, smallest |determinant| (rows normalised) {smin:.1e}")
print(f"total time {time.time() - T0:.1f}s")
