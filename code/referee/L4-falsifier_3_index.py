"""Checker L4, part 3: explicit systems as in Theorem thm:limits(ii) for n = 5 and n = 6, their zeros, and the indices.

x* has the coordinates e^{l+ i t} listed in 'groups' (log moduli l, angles t); g_k(tau) = sum_i c_i(k) tau^{p_i} with c_i(k) > 0
is obtained as in the draft from the real numbers S_i(k) = sum_j x_j^k |x_j|^{2 p_i}, which take both signs for every k.
All zeros are sought on the sphere |x| = |x*| by Newton's method from random starts, in the coordinates
nu_j = arsinh(log|x_j| / s0) and arg x_j (the exponents are large, so the moduli matter on several scales).
Index of a zero = sign of the determinant of the real differential on the Hermitian complement of Cx (complex orientations).
A class is counted with its labelled versions modulo rotation: n!/(symmetries), and the complex conjugate if it is different.
"""
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import itertools, math, time, warnings
import numpy as np

warnings.filterwarnings("ignore", category=RuntimeWarning)
T0 = time.time()
rng = np.random.default_rng(77)
DEG = np.pi / 180


class System:
    def __init__(self, n, p, c):
        self.n, self.p, self.c = n, np.array(p, float), np.array(c, float)

    def g(self, lam):
        """g_k and tau g_k' at tau = e^{2 lam}, shape (N, n-1, n)"""
        e = np.exp(np.clip(2 * lam[:, None, :, None] * self.p, -700, 700))
        return (self.c[None, :, None, :] * e).sum(-1), (self.c[None, :, None, :] * self.p * e).sum(-1)


def evaluate(S, lam, th, jac=True):
    """E_k divided by sum_j |x_j|^k g_k, derivatives with respect to log|x_j| and arg x_j (same scaling)"""
    k = np.arange(1, S.n)[None, :, None]
    v, d = S.g(lam)
    u = np.exp(k * lam[:, None, :])
    w, z = u * v, np.exp(1j * k * th[:, None, :])
    s = w.sum(2)
    E = (w * z).sum(2) / s
    if not jac:
        return E, None, None
    return E, (k * w + 2 * u * d) * z / s[..., None], 1j * k * w * z / s[..., None]


def build(n, groups, p, mix=None):
    lam = np.concatenate([[l] * len(a) for l, a in groups]).astype(float)
    th = np.concatenate([a for _, a in groups]).astype(float)
    c = []
    for k in range(1, n):
        s = np.array([np.sum(np.exp((k + 2 * q) * lam + 1j * k * th)) for q in p]).real
        if not (s.max() > 0 > s.min()):
            return None
        m = np.ones(len(p)) if mix is None else mix[k - 1]
        P = s > 0
        ck = np.where(P, m / np.abs(s) / m[P].sum(), m / np.abs(s) / m[~P].sum())      # sum ck*s = 1 - 1 = 0
        c.append(ck / ck.sum())
    return System(n, p, c), lam, th


def index(S, lam, th):
    n = S.n
    _, dl, dt = evaluate(S, lam[None], th[None])
    x = np.exp(lam + 1j * th)
    U = np.linalg.svd(x.conj()[None, :])[2][1:].conj()          # orthonormal basis of the complement of Cx
    assert np.abs(U @ x.conj()).max() < 1e-12
    cols = []
    for u in U:
        for f in (1, 1j):
            xi = f * u / x
            col = dl[0] @ xi.real + dt[0] @ xi.imag
            cols.append(np.stack([col.real, col.imag], 1).ravel())
    A = np.array(cols).T
    A /= np.linalg.norm(A, axis=1)[:, None]
    sv = np.linalg.svd(A, compute_uv=False)
    return int(np.sign(np.linalg.det(A))), sv[-1] / sv[0]


def newton(S, nu, th, rho2, s0, iters=60, trust=1.0):
    n = S.n
    q = n - 1

    def res(a, h, jac):
        L = s0 * np.sinh(a)
        E, dl, dt = evaluate(S, L, h, jac)
        return np.hstack([E.real, E.imag, (100 * (np.exp(2 * L).sum(1) / rho2 - 1))[:, None]]), dl, dt, L

    f = np.nan_to_num((res(nu, th, False)[0] ** 2).sum(1), nan=1e9)
    act = np.ones(len(nu), bool)
    for _ in range(iters):
        ix = np.nonzero(act)[0]
        if len(ix) == 0:
            break
        a, h = nu[ix], th[ix]
        R, dl, dt, L = res(a, h, True)
        ch = s0 * np.cosh(a)
        A = np.zeros((len(ix), 2 * n - 1, 2 * n))
        A[:, :q, :n], A[:, q:2 * q, :n] = dl.real * ch[:, None], dl.imag * ch[:, None]
        A[:, :q, n:], A[:, q:2 * q, n:] = dt.real, dt.imag
        A[:, -1, :n] = 200 * np.exp(2 * L) * ch / rho2
        A, R = np.nan_to_num(A), np.nan_to_num(R)
        G = A @ A.transpose(0, 2, 1)
        G += (1e-15 * np.trace(G, axis1=1, axis2=2) + 1e-300)[:, None, None] * np.eye(2 * n - 1)
        s = -(A.transpose(0, 2, 1) @ np.linalg.solve(G, R[:, :, None]))[:, :, 0]
        s *= np.minimum(1, trust / np.maximum(np.abs(s).max(1), 1e-300))[:, None]
        best, a1, h1 = f[ix].copy(), a.copy(), h.copy()
        for t in (1, 0.5, 0.25, 0.1, 0.03, 0.005):
            u, w = a + t * s[:, :n], h + t * s[:, n:]
            g = np.nan_to_num((res(u, w, False)[0] ** 2).sum(1), nan=1e9)
            b = g < best
            best[b], a1[b], h1[b] = g[b], u[b], w[b]
        done = (best >= f[ix] * (1 - 1e-6)) | (best < 1e-28)
        nu[ix], th[ix], f[ix] = a1, h1, best
        act[ix[done]] = False
    return s0 * np.sinh(nu), th, np.sqrt(f)


def canon(l, h, conj):
    """canonical form modulo rotation and permutation (and conjugation if conj): points in the order of the angles"""
    best = None
    for s in ((1, -1) if conj else (1,)):
        for j in range(len(l)):
            a = np.mod(s * (h - h[j]) + 1e-6, 2 * np.pi) - 1e-6
            o = np.lexsort((l, np.round(a, 6)))
            t = tuple(np.round(np.degrees(a[o]), 2) + 0.0) + tuple(np.round(l[o] * 1e5, 2) + 0.0)
            if best is None or t < best:
                best = t
    return best


def explore(S, lam, th, s0, numax, N, rounds, verbose=True):
    n = S.n
    rho2 = np.exp(2 * lam).sum()
    found, reg = {}, 0
    for rd in range(rounds):
        nu = -rng.uniform(-1, numax, (N, n))
        if rd % 3 == 0:
            T = rng.uniform(0, 2 * np.pi, (N, n))
        elif rd % 3 == 1:
            T = np.array([rng.permutation(n) for _ in range(N)]) * 2 * np.pi / n + rng.standard_normal((N, n)) * 10 ** rng.uniform(-2, 0, (N, 1))
        else:
            T = th + rng.standard_normal((N, n)) * 10 ** rng.uniform(-2, 0.3, (N, 1))
            nu = np.arcsinh(lam / s0) + rng.standard_normal((N, n)) * 10 ** rng.uniform(-1, 0.7, (N, 1))
        l, h, f = newton(S, nu, T, rho2, s0)
        for a, b in zip(l[f < 1e-11], h[f < 1e-11]):
            if np.ptp(a) < 1e-10:
                gaps = np.diff(np.sort(np.mod(b - b[0] + 1e-7, 2 * np.pi)))
                assert np.abs(gaps - 2 * np.pi / n).max() < 1e-7
                reg += 1
            else:
                found.setdefault(canon(a, b, True), [0, a, b])[0] += 1
    total = 0
    out = []
    for key, (cnt, a, b) in sorted(found.items(), key=lambda t: -t[1][0]):
        i, cond = index(S, a, b)
        x = np.exp(a + 1j * b)
        same = 1 if canon(a, b, False) == canon(a, -b, False) else 2
        stab = 0
        if n <= 5:
            for pm in itertools.permutations(range(n)):
                y = x[list(pm)]
                stab += abs(abs(np.vdot(x, y)) - np.vdot(x, x).real) < 1e-9
        else:
            stab = 1 if np.min(np.abs(x[:, None] - x[None, :]) + 9 * np.eye(n)) > 1e-7 else None
        size = math.factorial(n) // stab * same
        total += i * size
        out.append((cnt, i, size, cond, key, a, b))
    if verbose:
        print(f"   zeros found from {N * rounds} starts: regular {n}-gons {reg} times; classes of other zeros: {len(out)}   [{time.time() - T0:.0f}s]")
        for cnt, i, size, cond, key, _, _ in out:
            print(f"     found {cnt:5d} times, index {i:+d}, {size} labelled classes, angles {key[:n]}, 10^5 log|x_j| {key[n:]}, s_min/s_max {cond:.1e}")
        print(f"     sum of the indices of the zeros that are not regular: {total}")
    return out, total, reg


def follow(S, lam, th, s0):
    """path of zeros of (1-t) g_k + t C_k that starts at t = 0 in the zero (lam, th); returns the first return to t = 0"""
    n = S.n
    rho2 = np.exp(2 * lam).sum()
    C = S.g(lam[None])[0][0].mean(1)
    q = n - 1

    def F(u):
        L, h, t = s0 * np.sinh(u[:n]), u[n:2 * n], u[2 * n]
        ch = s0 * np.cosh(u[:n])
        v, d = (y[0] for y in S.g(L[None]))
        k = np.arange(1, n)[:, None]
        G, D = (1 - t) * v + t * C[:, None], (1 - t) * d
        z = np.exp(k * (L + 1j * h))
        sc = (np.exp(k * L) * np.abs(G)).sum(1)[:, None]
        E = (z * G / sc).sum(1)
        Jl, Jt, Jp = (k * G + 2 * D) * z * ch / sc, 1j * k * z * G / sc, ((C[:, None] - v) * z / sc).sum(1)
        J = np.zeros((2 * n, 2 * n + 1))
        J[:q] = np.hstack([Jl.real, Jt.real, Jp.real[:, None]])
        J[q:2 * q] = np.hstack([Jl.imag, Jt.imag, Jp.imag[:, None]])
        J[2 * q, :n] = 2 * np.exp(2 * L) * ch / rho2
        J[2 * q + 1, n] = 1
        return np.concatenate([E.real, E.imag, [np.exp(2 * L).sum() / rho2 - 1, h[0] - th[0]]]), J

    def tangent(u, old):
        J = F(u)[1]
        T = np.linalg.svd(J / np.linalg.norm(J, axis=1)[:, None])[2][-1]
        return T if T @ old > 0 else -T

    u = np.concatenate([np.arcsinh(lam / s0), th, [0.0]])
    T = tangent(u, np.eye(2 * n + 1)[-1])
    h, tmax = 1e-3, 0.0
    for it in range(3000):
        v, ok = u + h * T, False
        for _ in range(8):
            R, J = F(v)
            A = np.vstack([J, T])
            r = np.concatenate([R, [0.0]])
            w = np.linalg.norm(A, axis=1)
            dv = -np.linalg.solve(A / w[:, None], r / w)
            v = v + dv
            if np.abs(dv).max() < 1e-10:
                ok = True
                break
        if ok:
            Tn = tangent(v, T)
            ok = Tn @ T > 0.95
        if not ok:
            h /= 2
            if h < 1e-11:
                return None
            continue
        if v[-1] < 0:
            w = u + (v - u) * (u[-1] / (u[-1] - v[-1]))
            w[-1] = 0
            for _ in range(15):
                R, J = F(w)
                w[:-1] -= np.linalg.solve(J[:, :-1], R)
            return s0 * np.sinh(w[:n]), w[n:2 * n], tmax, it
        tmax, u, T, h = max(tmax, v[-1]), v, Tn, min(1.4 * h, 0.05)
    return None


# ------------------------------------------------------------------ the two systems
cases = {
    5: ([(0.0, [41.7 * DEG, -41.7 * DEG]), (-0.00045, [105 * DEG, -105 * DEG]), (-0.0086, [np.pi])], [0, 170, 3000], 3e-5, 9, 4000, 3),
    6: ([(0.0, [92.7 * DEG, -92.7 * DEG]), (-7.2e-6, [44.6 * DEG, -44.6 * DEG]), (-0.0055, [0.0]), (-0.0059, [0.0])], [0, 530, 200000], 1e-6, 12, 4000, 6),
}
for n, (groups, p, s0, numax, N, rounds) in cases.items():
    S, lam, th = build(n, groups, p)
    print(f"n={n}: groups (log modulus: angles)", "; ".join(f"{l}: {[round(float(np.degrees(a)), 2) for a in A]}" for l, A in groups), f"; exponents {p}")
    print("   coefficients c_i(k):", np.array2string(S.c, precision=5, suppress_small=True).replace("\n", ""))
    print(f"   largest relative residual |E_k(x*)|: {np.abs(evaluate(S, lam[None], th[None], False)[0]).max():.1e};  index of x*: {index(S, lam, th)[0]:+d}")
    ind = [index(S, np.full(n, 0.5 * np.log(np.exp(2 * lam).sum() / n)), np.array((0,) + q) * 2 * np.pi / n)[0]
           for q in itertools.permutations(range(1, n))]
    print(f"   the {len(ind)} labelled regular {n}-gons: indices {sorted(set(ind))}, sum {sum(ind)} = ({n}-1)! = {math.factorial(n - 1)}")
    out, total, reg = explore(S, lam, th, s0, numax, N, rounds)
    for name, a, b in [("x*", lam, th)] + [(f"class {j + 1}", o[5], o[6]) for j, o in enumerate(out)]:
        b = b - np.angle(np.sum(np.exp(2 * a + 2j * b))) / 2 if name != "x*" else b
        r = follow(S, a, b, s0)
        if r:
            l, h, tmax, it = r
            h = np.mod(h - h[0] + np.pi, 2 * np.pi) - np.pi
            print(f"   path of zeros of (1-t)g_k+tC_k from {name}: back at t=0 after {it} steps, largest t {tmax:.3e}, 10^5 log|x_j| {np.round(l * 1e5, 2) + 0.0},"
                  f" angles minus the first {np.round(np.degrees(h), 2) + 0.0}, index {index(S, l, h)[0]:+d}")

# ------------------------------------------------------------------ more systems for n = 5
print("further systems for n=5 (random parameters with both signs for every k, random positive coefficients):")
done = tries = 0
while done < 6:
    tries += 1
    t1, t2 = rng.uniform(39, 46) * DEG, rng.uniform(103, 107) * DEG
    a, b = 10 ** rng.uniform(-4.3, -3.2), 10 ** rng.uniform(-2.6, -1.8)
    p = [0, int(10 ** rng.uniform(1.8, 2.9)), int(10 ** rng.uniform(3.2, 4.3))]
    sysm = build(5, [(0.0, [t1, -t1]), (-a, [t2, -t2]), (-b, [np.pi])], p, mix=np.exp(rng.standard_normal((4, 3))))
    if sysm is None:
        continue
    S, lam, th = sysm
    out, total, reg = explore(S, lam, th, 3e-5, 9, 2000, 3, verbose=False)
    print(f"   exponents {p}: other zeros (index, labelled classes) {[(o[1], o[2]) for o in out]}, sum {total}")
    done += 1
print(f"   ({tries} random parameter sets tried)   total time {time.time() - T0:.1f}s")
