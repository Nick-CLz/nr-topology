"""Checker L4, part 1: the relaxed problem behind Theorem thm:limits(i).

Given unit numbers z_1,...,z_n (z_n belongs to the heaviest point).  For one k there are weights
0 < w_1 <= ... <= w_n with sum w_j z_j^k = 0 if and only if 0 = sum_i c_i V_i with c_1 > 0, c_i >= 0, where
V_i = V_i(k) = sum_{j>=i} z_j^k (partial sums over the heaviest points, V_1 = full sum).  By the lemma of Farkas this is
impossible if and only if there is a direction l with l.V_1 > 0 and l.V_i >= 0 for i >= 2.

A. the criterion against linear programming, on random angles;
B. minimisation of the margin max_k max_l min_i l.V_i(k) from many starts, n = 3, 4 and (positive control) n = 5, 6;
   for n = 5, 6 one quarter of the starts lies near the configurations of the draft;
C. exhaustive subdivision of the torus of angles for n = 3 and n = 4: every box gets a certificate l for some k,
   after a blow-up at the regular polygons and an exact argument near the borderline configurations (+-i, +-i, -1, 1).
"""
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import itertools, time
import numpy as np
from scipy.optimize import linprog

T0 = time.time()
TOL = 1e-9


# ---------------------------------------------------------------- the criterion
def suffix(theta, k):
    z = np.exp(1j * k * theta)
    return np.cumsum(z[:, ::-1], axis=1)[:, ::-1]


def M(V):
    """max over unit vectors l of min_i l.V_i: > 0 strictly infeasible, < 0 feasible with all c_i > 0."""
    n = V.shape[1]
    c = [np.angle(V[:, i]) for i in range(n)]
    for i in range(n):
        for j in range(i):
            a = np.angle(V[:, i] - V[:, j])
            c += [a + np.pi / 2, a - np.pi / 2]
    L = np.exp(-1j * np.stack(c, 1))
    return (L[:, :, None] * V[:, None, :]).real.min(axis=2).max(axis=1)


def F(theta):
    n = theta.shape[1]
    return np.max(np.stack([M(suffix(theta, k)) for k in range(1, n)], 1), axis=1)


print("A. criterion against linear programming")
rng = np.random.default_rng(1)
for n in (3, 4, 5, 6):
    agree = feas = 0
    for _ in range(250):
        th = rng.uniform(-np.pi, np.pi, (1, n))
        k = int(rng.integers(1, n))
        z = np.exp(1j * k * th[0])
        # w_1 = 1, increments d_i >= 0
        S = suffix(th, k)[0]
        A = np.vstack([S[1:].real, S[1:].imag])
        b = -np.array([S[0].real, S[0].imag])
        res = linprog(np.ones(n - 1), A_eq=A, b_eq=b, bounds=[(0, None)] * (n - 1), method="highs")
        lp = res.status == 0
        mine = M(suffix(th, k))[0] < 0
        agree += lp == mine
        feas += lp
    print(f"   n={n}: 250 random (angles, k): agreement in {agree} cases, {feas} feasible")


# ---------------------------------------------------------------- B: many starts
def es(theta, iters, s0, allowed=None):
    """(1+1) evolution strategy with step adaptation, vectorised over the starts; theta_n = 0 is fixed"""
    f = F(theta)
    s = np.full(len(theta), s0)
    for _ in range(iters):
        p = theta + s[:, None] * rng.standard_normal(theta.shape)
        p[:, -1] = 0
        g = F(p)
        b = g < f
        if allowed is not None:
            b &= allowed(p)
        theta[b] = p[b]
        f[b] = g[b]
        s = np.clip(np.where(b, s * 1.4, s * 0.87), 1e-13, 2)
    return theta, f


def dist_poly(theta):
    """max-norm distance (radians) of the angles, relative to theta_n, to the nearest labelled regular n-gon"""
    n = theta.shape[1]
    t = np.mod(theta - theta[:, -1:], 2 * np.pi)
    best = np.full(len(t), np.inf)
    for p in itertools.permutations(range(1, n)):
        q = np.array(list(p) + [0]) * 2 * np.pi / n
        d = np.abs(np.mod(t - q + np.pi, 2 * np.pi) - np.pi).max(axis=1)
        best = np.minimum(best, d)
    return best


print("B. minimisation of the margin max_k M_k(z) (negative = counterexample to the relaxed statement)")
for n, m, iters in ((3, 600, 500), (4, 2100, 600), (5, 600, 800), (6, 450, 800)):
    rng = np.random.default_rng(100 + n)
    starts = [rng.uniform(-np.pi, np.pi, (m // 3, n))]
    q = np.arange(n) * 2 * np.pi / n
    near = np.array([rng.permutation(q) for _ in range(m // 3)])
    starts.append(near + 10 ** rng.uniform(-4, -0.3, (m // 3, 1)) * rng.standard_normal((m // 3, n)))
    deg = rng.integers(0, 4, (m // 3, n)) * np.pi / 2           # coinciding and opposite points
    starts.append(deg + 10 ** rng.uniform(-4, -0.3, (m // 3, 1)) * rng.standard_normal((m // 3, n)))
    if n >= 5:                                                 # near the configurations of the draft, heaviest points last
        t = {5: [180, -108, 108, -36, 36], 6: [0, 0, -45, 45, -92, 92]}[n]
        starts.append(np.radians(t) + 10 ** rng.uniform(-3, -1, (m // 3, 1)) * rng.standard_normal((m // 3, n)))
    th = np.concatenate(starts)
    th -= th[:, -1:]
    th, f = es(th, iters, 0.2)
    d = dist_poly(th)
    print(f"   n={n}: {len(th)} starts, smallest margin {f.min():.3e}; starts with margin < -1e-9: {np.sum(f < -1e-9)}")
    if n <= 4:
        zero = f < 1e-7
        far = zero & (d > 1e-3)
        print(f"        margin < 1e-7 reached {zero.sum()} times, of these {np.sum(zero & (d < 1e-5))} within 1e-5 of a regular {n}-gon,"
              f" {far.sum()} away from regular polygons")
        if far.any():
            u = np.unique(np.round(np.degrees(np.mod(th[far] + 1e-4, 2 * np.pi))), axis=0)
            print("        the latter converge to the angles", [tuple(int(x) for x in r) for r in u])
        special = [np.angle(np.exp(2j * np.pi * np.array(list(q) + [0]) / n)) for q in itertools.permutations(range(1, n))]
        if n == 4:
            special += [np.array([a, a, np.pi, 0]) for a in (np.pi / 2, -np.pi / 2)]
        def far_from(theta, rad):
            return np.all([np.abs(np.mod(theta - q + np.pi, 2 * np.pi) - np.pi).max(axis=1) >= rad for q in special], axis=0)
        for rad in (0.3, 0.1, 0.03, 0.01):
            t0 = np.concatenate([rng.uniform(-np.pi, np.pi, (800, n)),
                                 np.array(special)[rng.integers(0, len(special), 1600)] + rad * rng.uniform(1.0, 2.0, (1600, 1)) * rng.uniform(-1, 1, (1600, n))])
            t0 -= t0[:, -1:]
            t0 = t0[far_from(t0, rad)]
            _, g = es(t0, 200, 2 * rad, lambda q: far_from(q, rad))
            print(f"        smallest margin at distance >= {rad} rad from the {len(special)} configurations above: {g.min():.2e}")
    else:
        i = int(np.argmin(f))
        print("        angles of the best configuration (degrees):", np.round(np.degrees(np.mod(th[i], 2 * np.pi)), 2))
print(f"   time {time.time() - T0:.1f}s")


# ---------------------------------------------------------------- C: exhaustive subdivision
def certified(Vs, rhos):
    """one direction l with l.V_i > rho_i + TOL for all i (an intersection of arcs, V_n first, arcs shorter than pi)"""
    a0 = None
    for V, rho in zip(Vs, rhos):
        m = np.abs(V)
        r = rho + TOL
        good = m > r
        hw = np.arccos(np.clip(r / np.where(good, m, 1.0), 0, 1))
        a = np.angle(V)
        if a0 is None:
            a0, lo, up, ok = a, -hw, hw, good
        else:
            d = np.mod(a - a0 + np.pi, 2 * np.pi) - np.pi
            lo, up, ok = np.maximum(lo, d - hw), np.minimum(up, d + hw), ok & good
    return ok & (up - lo > 1e-12)


def outer(n, exclude, N0, maxlev, ks=None, cap=3_000_000):
    d = n - 1
    h = np.pi / N0
    ax = -np.pi + h * (2 * np.arange(N0) + 1)
    C = np.stack(np.meshgrid(*([ax] * d), indexing="ij"), -1).reshape(-1, d)
    total = 0
    for lev in range(maxlev):
        total += len(C)
        C = C[~exclude(C, h)]
        alive = np.ones(len(C), bool)
        for k in ks or range(1, n):
            idx = np.nonzero(alive)[0]
            if len(idx) == 0:
                break
            z = np.exp(1j * k * C[idx])
            s = 2 * np.sin(min(k * h / 2, np.pi / 2))          # |z^k - z_c^k| <= s on the box
            V = np.ones(len(idx), complex)
            Vs, rh = [V], [0.0]
            for j in range(d - 1, -1, -1):
                V = V + z[:, j]
                Vs.append(V)
                rh.append((d - j) * s)
            alive[idx[certified(Vs, rh)]] = False
        C = C[alive]
        if len(C) == 0 or len(C) * 2 ** d > cap:
            return total, C, h, lev
        if lev < maxlev - 1:
            h /= 2
            sh = np.array(list(itertools.product([-h, h], repeat=d)))
            C = (C[:, None, :] + sh[None]).reshape(-1, d)
    return total, C, h, lev


def blowup(zeta, r0, n, N0=4, maxlev=24):
    """theta_j = arg zeta_j + r u_j, max|u_j| = 1, 0 <= r <= r0, theta_n = 0, for a regular polygon zeta.
    Partial sums which vanish at r = 0 are divided by r.  Certificates: a strict direction, l = +-i, or l = 1
    (for l = +-i we have l.V_n = 0; for l = 1 we have l.V_n = 1 and l.V_{n-1} >= 0 in all cases)."""
    d = n - 1
    zeta = np.array(zeta, complex)
    total = left = 0
    for f in range(d):
        for sgn in (1, -1):
            free = [j for j in range(d) if j != f]
            hu, hr = 1.0 / N0, r0 / 2 / N0
            au = -1 + hu * (2 * np.arange(N0) + 1)
            ar = hr * (2 * np.arange(N0) + 1)
            G = np.stack(np.meshgrid(*([au] * (d - 1) + [ar]), indexing="ij"), -1).reshape(-1, d)
            for lev in range(maxlev):
                total += len(G)
                alive = np.ones(len(G), bool)
                for k in range(1, n):
                    idx = np.nonzero(alive)[0]
                    if len(idx) == 0:
                        break
                    U = np.empty((len(idx), d))
                    U[:, f] = sgn
                    for a, j in enumerate(free):
                        U[:, j] = G[idx, a]
                    r = G[idx, d - 1]
                    rb = r + hr
                    y = k * r[:, None] * U
                    phi = 1j * k * U * np.exp(1j * y / 2) * np.sinc(y / 2 / np.pi)      # (e^{iy}-1)/r
                    one = np.ones(len(idx))
                    Vs, rh = [one.astype(complex)], [0 * one]
                    pos, neg, rep = (np.ones(len(idx), bool) for _ in range(3))
                    for i in range(n - 2, -1, -1):
                        js = range(i, d)
                        W = sum(zeta[j] ** k * phi[:, j] for j in js)
                        nf = sum(1 for j in js if j != f)
                        cnt = len(js)
                        V0 = np.sum(zeta[i:] ** k)
                        rW = (k * hu * nf + cnt * k * k / 2 * hr) * one
                        rV = k * rb * hu * nf + cnt * k * hr
                        V = V0 + r * W
                        small = abs(V0) < 1e-12
                        Vs.append(W if small else V)
                        rh.append(rW if small else rV)
                        im, ri = (W.imag, rW) if abs(V0.imag) < 1e-12 else (V.imag, rV)
                        pos &= im > ri + TOL
                        neg &= im < -ri - TOL
                        if i <= n - 3:
                            re, rr = (W.real, rW) if abs(V0.real) < 1e-12 else (V.real, rV)
                            rep &= re > rr + TOL
                    alive[idx[certified(Vs, rh) | pos | neg | rep]] = False
                G = G[alive]
                if len(G) == 0:
                    break
                hu /= 2
                hr /= 2
                sh = np.array(list(itertools.product(*([[-hu, hu]] * (d - 1) + [[-hr, hr]]))))
                G = (G[:, None, :] + sh[None]).reshape(-1, d)
            left += len(G)
    return total, left


print("C. exhaustive subdivision of the torus of angles (theta_n = 0)")
none = lambda C, h: np.zeros(len(C), bool)
R0 = 0.4
wrap = lambda x: np.abs(np.mod(x + np.pi, 2 * np.pi) - np.pi)
for n in (3, 4):
    root = np.exp(2j * np.pi / n)
    polys = [[root ** a for a in p] + [1] for p in itertools.permutations(range(1, n))]
    res = [blowup(p, R0, n) for p in polys]
    print(f"   n={n}: blow-up at the {len(polys)} labelled regular {n}-gons, radius {R0} rad: boxes {sum(a for a, b in res)},"
          f" without certificate {sum(b for a, b in res)}")

    def exclude(C, h, n=n, polys=polys):
        out = np.zeros(len(C), bool)
        for p in polys:
            out |= np.all(wrap(C - np.angle(np.array(p[:-1]))) + h <= R0, axis=1)
        if n == 4:
            # near (+-i, +-i, -1, 1): exact argument, see the report (|a|, |b| < 30 degrees, |c| <= 60 degrees)
            for s in (1, -1):
                out |= ((wrap(C[:, 0] - s * np.pi / 2) + h < np.pi / 6) & (wrap(C[:, 1] - s * np.pi / 2) + h < np.pi / 6)
                        & (wrap(C[:, 2] - np.pi) + h <= np.pi / 3))
        return out

    total, C, h, lev = outer(n, exclude, 16, 25)
    print(f"        rest of the torus: boxes {total}, levels {lev + 1}, smallest half-width {np.degrees(h):.4f} degrees, without certificate {len(C)}")
    total, C, h, lev = outer(n, none, 17, 20)
    ang = np.unique(np.round(np.degrees(np.mod(C + 1e-3, 2 * np.pi))), axis=0)
    print(f"        without the special treatment, at half-width {np.degrees(h):.1e} degrees the boxes left lie at the angles",
          [tuple(int(x) for x in a) for a in ang])

print("   self-tests:")
bad = cert = 0
for h in (0.3, 0.1, 0.03, 0.01, 0.001):
    C = np.pi * rng.integers(-1, 3, (6000, 3)) / 2 + rng.standard_normal((6000, 3)) * rng.choice([4 * h, 1.0], (6000, 1))
    for k in (1, 2, 3):
        z = np.exp(1j * k * C)
        s = 2 * np.sin(min(k * h / 2, np.pi / 2))
        V = np.ones(len(C), complex)
        Vs, rh = [V], [0.0]
        for j in (2, 1, 0):
            V = V + z[:, j]
            Vs.append(V)
            rh.append((3 - j) * s)
        ok = certified(Vs, rh)
        cert += int(ok.sum())
        for t in range(8):
            u = rng.uniform(-1, 1, (int(ok.sum()), 3)) if t < 4 else rng.choice([-1, 1], (int(ok.sum()), 3))
            bad += int((M(suffix(np.hstack([C[ok] + h * u, 0 * u[:, :1]]), k)) <= 0).sum())
print(f"        {cert} random certified (box, k): random points and corners that are not strictly infeasible: {bad}")
worst = np.inf
for q in itertools.permutations([np.pi / 2, np.pi, -np.pi / 2]):
    r = 10 ** rng.uniform(-4, np.log10(R0), 40000)
    u = rng.integers(-1, 2, (40000, 3)) + rng.standard_normal((40000, 3)) * 10 ** rng.uniform(-6, 0, (40000, 1))
    u /= np.abs(u).max(1)[:, None]
    worst = min(worst, (F(np.hstack([np.array(q) + r[:, None] * u, 0 * u[:, :1]])) / r ** 2).min())
print(f"        240000 random points at distance r in [1e-4, {R0}] from the labelled squares: smallest margin/r^2 = {worst:.3f}")
print("   exact argument near (i, i, -1, 1), numerically: z_1=ie^{ia}, z_2=ie^{ib}, z_3=-e^{ic}, z_4=1")
a, b = rng.uniform(-np.pi / 6, np.pi / 6, (2, 200000))
c = rng.uniform(-np.pi / 3, np.pi / 3, 200000)
th = np.stack([np.pi / 2 + a, np.pi / 2 + b, np.pi + c, 0 * a], 1)
V1, V3 = suffix(th, 1), suffix(th, 3)
ok1 = np.all(V1[:, :3].imag > 0, axis=1)
ok3 = np.all(V3[:, :3].imag < 0, axis=1)
print(f"        c < 0: l=i certifies k=1 in all cases: {bool(np.all(ok1[c < 0]))};  c > 0: l=-i certifies k=3 in all cases: {bool(np.all(ok3[c > 0]))}")

print("   positive controls for the subdivision (solutions must exist, so boxes must survive):")
for ks in ((1, 2), (1, 3), (2, 3)):
    total, C, h, lev = outer(4, none, 16, 5, ks=ks)
    vol = len(C) * (2 * h) ** 3 / (2 * np.pi) ** 3
    print(f"        n=4 with the equations k in {ks} only: {len(C)} boxes left at half-width {np.degrees(h):.2f} degrees, share of the torus {vol:.4f},"
          f" strictly feasible centres {int(np.sum(np.max(np.stack([M(suffix(np.hstack([C, 0 * C[:, :1]]), k)) for k in ks], 1), axis=1) < 0))}")
print(f"total time {time.time() - T0:.1f}s")
