"""Checker L4, part 3b: the zeros of part 3 and their indices again, with 60 digits (the exponents are large).

The coefficients c_i(k) are recomputed exactly as in part 3 (all weights m = 1); the second zero is refined by Newton's method in the
class of configurations which are symmetric under complex conjugation; the index is the sign of the determinant of the real
differential on the Hermitian complement of Cx, computed from an orthonormal basis obtained by Gram-Schmidt.
"""
import time
from mpmath import mp, mpf, mpc, matrix, exp, cos, sin, pi, sqrt, log, lu_solve, det, conj

T0 = time.time()
mp.dps = 60
D = pi / 180


def build(n, pts, p):
    """pts: list of (log modulus, angle); returns the coefficients c[k][i]"""
    c = {}
    for k in range(1, n):
        s = [sum(exp((k + 2 * q) * l) * cos(k * t) for l, t in pts) for q in p]
        P, N = sum(1 for v in s if v > 0), sum(1 for v in s if v < 0)
        assert P and N
        c[k] = [1 / (P * v) if v > 0 else 1 / (N * -v) for v in s]
        tot = sum(c[k])
        c[k] = [v / tot for v in c[k]]
        assert min(c[k]) > 0
    return c


def g(c, p, k, l):
    e = [ci * exp(2 * q * l) for ci, q in zip(c[k], p)]
    return sum(e), sum(q * v for q, v in zip(p, e))             # g_k and tau g_k'


def E(n, c, p, pts, k):
    return sum(exp(k * l) * g(c, p, k, l)[0] * mpc(cos(k * t), sin(k * t)) for l, t in pts)


def index(n, c, p, pts):
    x = [exp(l) * mpc(cos(t), sin(t)) for l, t in pts]
    nx = sqrt(sum(abs(v) ** 2 for v in x))
    basis = [[v / nx for v in x]]
    for i in range(n):
        v = [mpc(1 if j == i else 0) for j in range(n)]
        for b in basis:
            h = sum(conj(b[j]) * v[j] for j in range(n))
            v = [v[j] - h * b[j] for j in range(n)]
        nv = sqrt(sum(abs(w) ** 2 for w in v))
        if nv > mpf(10) ** -20 and len(basis) < n:
            basis.append([w / nv for w in v])
    A = matrix(2 * n - 2, 2 * n - 2)
    for k in range(1, n):
        sc = sum(exp(k * l) * g(c, p, k, l)[0] for l, t in pts)
        for b, u in enumerate(basis[1:]):
            for f, unit in enumerate((mpc(1), mpc(0, 1))):
                d = mpc(0)
                for j, (l, t) in enumerate(pts):
                    G, H = g(c, p, k, l)
                    xi = unit * u[j] / x[j]
                    d += exp(k * l) * mpc(cos(k * t), sin(k * t)) * ((k * G + 2 * H) * xi.real + 1j * k * G * xi.imag)
                d /= sc
                A[2 * k - 2, 2 * b + f], A[2 * k - 1, 2 * b + f] = d.real, d.imag
    dt = det(A)
    return int(mp.sign(dt)), mp.nstr(dt, 5)


def symmetric_newton(n, c, p, groups, rho2):
    """groups: (log modulus, angle, pair?) ; unknowns: all log moduli and the angles of the pairs"""
    lam = [mpf(v[0]) for v in groups]
    th = [mpf(v[1]) for v in groups]
    pr = [i for i, v in enumerate(groups) if v[2]]
    m = [2 if v[2] else 1 for v in groups]
    for it in range(60):
        F = matrix(n, 1)
        J = matrix(n, n)
        for k in range(1, n):
            sc = sum(m[i] * exp(k * lam[i]) * g(c, p, k, lam[i])[0] for i in range(len(lam)))
            for i in range(len(lam)):
                G, H = g(c, p, k, lam[i])
                e = m[i] * exp(k * lam[i]) / sc
                F[k - 1] += e * G * cos(k * th[i])
                J[k - 1, i] = e * (k * G + 2 * H) * cos(k * th[i])
                if i in pr:
                    J[k - 1, len(lam) + pr.index(i)] = -e * k * G * sin(k * th[i])
        F[n - 1] = sum(m[i] * exp(2 * lam[i]) for i in range(len(lam))) / rho2 - 1
        for i in range(len(lam)):
            J[n - 1, i] = 2 * m[i] * exp(2 * lam[i]) / rho2
        d = lu_solve(J, -F)
        for i in range(len(lam)):
            lam[i] += d[i]
        for a, i in enumerate(pr):
            th[i] += d[len(lam) + a]
        if max(abs(v) for v in d) < mpf(10) ** -50:
            break
    pts = []
    for i in range(len(lam)):
        pts += [(lam[i], th[i]), (lam[i], -th[i])] if i in pr else [(lam[i], th[i])]
    return pts, it


def dec(v):
    return mpf(v)


cases = {
    5: ([("0", "41.7", True), ("-0.00045", "105", True), ("-0.0086", "180", False)], [0, 170, 3000],
        [("-0.0001124", "41.21", True), ("-0.0006624", "105.2", True), ("-0.0079401", "180", False)]),
    6: ([("0", "92.7", True), ("-0.0000072", "44.6", True), ("-0.0055", "0", False), ("-0.0059", "0", False)], [0, 530, 200000],
        [("0.00000001", "92.697", True), ("-0.0000072", "44.599", True), ("-0.00569997", "0.218", True)]),
}
for n, (gr, p, second) in cases.items():
    pts = []
    for l, t, pair in gr:
        l, t = dec(l), dec(t) * D
        pts += [(l, t), (l, -t)] if pair else [(l, t)]
    c = build(n, pts, p)
    rho2 = sum(exp(2 * l) for l, t in pts)
    res = max(abs(E(n, c, p, pts, k)) for k in range(1, n))
    print(f"n={n}: x*: largest |E_k| {mp.nstr(res, 2)}, index and determinant {index(n, c, p, pts)}")
    q, it = symmetric_newton(n, c, p, [(dec(l), dec(t) * D, pair) for l, t, pair in second], rho2)
    res = max(abs(E(n, c, p, q, k)) for k in range(1, n))
    print(f"      second zero after {it} Newton steps: largest |E_k| {mp.nstr(res, 2)}, | |x|^2 - rho^2 | {mp.nstr(abs(sum(exp(2 * l) for l, t in q) - rho2), 2)}, index and determinant {index(n, c, p, q)}")
    print("      log|x_j| and angles:", [(mp.nstr(l, 8), mp.nstr(t / D, 8)) for l, t in q])
    rp = [(log(rho2 / n) / 2, 2 * pi * j / n) for j in range(n)]
    print(f"      regular {n}-gon of the same norm: index and determinant {index(n, c, p, rp)}")
print(f"total time {time.time() - T0:.1f}s")
