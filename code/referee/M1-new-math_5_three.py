"""Checker M1-new-math, script 5: Remark rem:three (n = 3), as it now reads.

A  symbolic: E_2, E_1; frames; |x_j|^2; grad Phi = Y; Hessian of Phi restricted to the sphere
B  H >= -1: all critical points of Phi on the sphere (many starts): two, definite Hessian, index of the gradient field +1 (winding number computed directly)
C  H < -1: symbolic derivation of the interval; critical points for ratios inside, outside and at the end points; Euler characteristic as a check
"""
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import time
import numpy as np
import sympy as sp

T0 = time.time()
rng = np.random.default_rng(31)

# ------------------------------------------------------------------ A
s, rho = sp.symbols("s rho", positive=True)
n1, n2, n3, ka = sp.symbols("n1 n2 n3 kappa", real=True)
N = sp.Matrix([n1, n2, n3])
Phi = sum((s + rho ** 2 / 2) * v - rho ** 2 / 6 * v ** 3 for v in N)
Y = sp.Matrix([s + rho ** 2 / 2 * (1 - v ** 2) for v in N])
print("A  grad Phi = Y:", sp.simplify(sp.Matrix([Phi.diff(v) for v in N]) - Y) == sp.zeros(3, 1))
# Hessian along the sphere: second derivative of Phi(cos e n + sin e t) at e=0, |t|=1, t orthogonal to n, at a critical point Y = kappa n
t1, t2, t3, e = sp.symbols("t1 t2 t3 e", real=True)
T = sp.Matrix([t1, t2, t3])
c = sum((s + rho ** 2 / 2) * v - rho ** 2 / 6 * v ** 3 for v in (sp.cos(e) * N + sp.sin(e) * T))
d2 = sp.diff(c, e, 2).subs(e, 0)
# d2 = t^T Hess t - grad . n ;  grad . n = kappa |n|^2 = kappa = kappa |t|^2
expect = -sum(rho ** 2 * a * b ** 2 for a, b in zip(N, T)) - (N.T * Y)[0]
print("A  second derivative along a great circle = -sum rho^2 n_j t_j^2 - n.Y, and n.Y = kappa at Y = kappa n:", sp.simplify(d2 - expect) == 0)
H = sp.symbols("H", real=True)
z = sp.symbols("z")
xs = sp.symbols("x1:4")
xb = sp.symbols("y1:4")                                # complex conjugates
F = sp.expand(sum((H + 1 + a * b - z * b - a / z) ** 2 for a, b in zip(xs, xb)))
P = sp.Poly(sp.expand(F * z ** 2), z)
co = lambda k: P.coeff_monomial(z ** (2 + k))          # coefficient of z^k
print("A  coefficient of z^-1 is -2 sum x_j(H+1+|x_j|^2):", sp.expand(co(-1) + 2 * sum(a * (H + 1 + a * b) for a, b in zip(xs, xb))) == 0,
      "; coefficient of z^-2 is sum x_j^2:", sp.expand(co(-2) - sum(a ** 2 for a in xs)) == 0)
err = 0
for _ in range(2000):
    q, _r = np.linalg.qr(rng.normal(size=(3, 3)))
    u, v = q[:, 0], q[:, 1]
    nn = np.cross(u, v)
    r, ss = rng.uniform(.1, 3), rng.uniform(-3, 3)
    x = r / np.sqrt(2) * (u + 1j * v)
    YY = ss + r * r / 2 * (1 - nn ** 2)
    E1 = np.sum(x * (ss + np.abs(x) ** 2))
    err = max(err, abs(np.sum(x ** 2)), abs(np.linalg.norm(x) - r), np.abs(np.abs(x) ** 2 - r * r / 2 * (1 - nn ** 2)).max(),
              abs(E1 - r / np.sqrt(2) * (u @ YY + 1j * (v @ YY))), abs(abs(E1) - r / np.sqrt(2) * np.linalg.norm(YY - (YY @ nn) * nn)))
print("A  frames: E_2(x)=0, |x|=rho, |x_j|^2 = rho^2(1-n_j^2)/2, |E_1/2| = (rho/sqrt 2)|Y - (Y.n)n|: largest error %.1e" % err)


# ------------------------------------------------------------------ B, C
def crit(s, r2, starts=250):
    X = rng.normal(size=(starts, 3))
    X /= np.linalg.norm(X, axis=1)[:, None]
    X = np.concatenate([X, np.array([[1, 1, 1], [-1, -1, -1]]) / np.sqrt(3)])
    P = -1 - 2 * s / r2                               # closed form: (a,a,b), 2a^2+b^2 = 1, ab = P, that is 2a^4 - a^2 + P^2 = 0
    D = 1 - 8 * P * P
    if D >= 0:
        for a2 in ((1 + D ** .5) / 4, (1 - D ** .5) / 4):
            for a in (a2 ** .5, -a2 ** .5):
                if a2 > 1e-14:
                    v = [a, a, P / a]
                    X = np.concatenate([X, [v, v[::-1], [v[0], v[2], v[1]]]])
    out = []
    for n in X:
        for _ in range(80):
            Y = s + r2 / 2 * (1 - n * n)
            k = Y @ n
            # Newton for (Y - kappa n, |n|^2 - 1) in (n, kappa)
            J = np.zeros((4, 4))
            J[:3, :3] = np.diag(-r2 * n - k)
            J[:3, 3] = -n
            J[3, :3] = 2 * n
            d = np.linalg.lstsq(J, -np.concatenate([Y - k * n, [n @ n - 1]]), rcond=1e-13)[0]
            d *= min(1, .3 / (np.linalg.norm(d[:3]) + 1e-300))
            n = n + d[:3]
            n /= np.linalg.norm(n)
            if np.linalg.norm(d[:3]) < 1e-14:
                break
        Y = s + r2 / 2 * (1 - n * n)
        if np.linalg.norm(Y - (Y @ n) * n) < 1e-11 * (abs(s) + r2) and all(np.abs(n - o).max() > 1e-6 for o in out):
            out.append(n)
    return out


def hess(n, s, r2):
    k = (s + r2 / 2 * (1 - n * n)) @ n
    q, _ = np.linalg.qr(np.column_stack([n, rng.normal(size=(3, 2))]))
    Q = q[:, 1:]
    return Q.T @ np.diag(-r2 * n - k) @ Q


def winding(n, s, r2, rad=1e-3):
    a = np.linspace(0, 2 * np.pi, 4001)
    q, _ = np.linalg.qr(np.column_stack([n, rng.normal(size=(3, 2))]))
    e1, e2 = q[:, 1], q[:, 2]
    p = n[None, :] + rad * (np.cos(a)[:, None] * e1 + np.sin(a)[:, None] * e2)
    p /= np.linalg.norm(p, axis=1)[:, None]
    G = s + r2 / 2 * (1 - p * p)
    G -= (G * p).sum(1)[:, None] * p
    ang = np.unwrap(np.arctan2(G @ e2, G @ e1))
    return int(round((ang[-1] - ang[0]) / (2 * np.pi)))


allok = True
cases = [(0.0, r2) for r2 in (.01, 1, 100)] + [(10 ** rng.uniform(-3, 3), 10 ** rng.uniform(-3, 3)) for _ in range(12)]
for ss, r2 in cases:
    cs = crit(ss, r2, 40)
    good = len(cs) == 2
    for n in cs:
        ev = np.linalg.eigvalsh(hess(n, ss, r2))
        good &= np.ptp(np.abs(n)) < 1e-9 and ev[0] * ev[1] > 0 and winding(n, ss, r2) == 1
        YY = ss + r2 / 2 * (1 - n * n)
        good &= (YY > 0).all()
    allok &= good
print("B  H >= -1, %d pairs (s, rho^2) including s = 0: exactly the critical points +-(1,1,1)/sqrt 3, Hessian definite, winding number +1: %s" % (len(cases), allok))

a, b, q = sp.symbols("a b q", real=True)
lo, hi = (16 - 4 * sp.sqrt(2)) / 7, (16 + 4 * sp.sqrt(2)) / 7
# s = -T, q = rho^2/T : ab = -1 - 2s/rho^2 = -1 + 2/q
print("C  ab = -1+2/q equals +1/(2 sqrt 2) at q = (16-4 sqrt 2)/7 and -1/(2 sqrt 2) at q = (16+4 sqrt 2)/7:",
      sp.simplify(-1 + 2 / lo - 1 / (2 * sp.sqrt(2))) == 0, sp.simplify(-1 + 2 / hi + 1 / (2 * sp.sqrt(2))) == 0, " =", float(lo), float(hi))
print("C  1 -+ 2 sqrt 2 ab = (sqrt 2 a -+ b)^2 if 2a^2+b^2 = 1:", sp.expand((sp.sqrt(2) * a - b) ** 2 - (2 * a ** 2 + b ** 2 - 2 * sp.sqrt(2) * a * b)) == 0,
      "; extreme at a = 1/2, b = 1/sqrt 2: a != b")
print("C  ab = 1/3 with 2a^2+b^2 = 1:", sp.solve([2 * a ** 2 + b ** 2 - 1, a * b - sp.Rational(1, 3)], [a, b]))
for qv in (0.5, 1.2, float(lo) - 1e-3, float(lo), float(lo) + 1e-3, 1.49, 1.5, 1.51, 2.0, 2.7, 3.0, float(hi) - 1e-3, float(hi), float(hi) + 1e-3, 3.5, 20.0):
    cs = crit(-1.0, qv, 250)
    if abs(qv - float(hi)) < 1e-12 or abs(qv - float(lo)) < 1e-12:
        sg = 1 if abs(qv - float(lo)) < 1e-12 else -1
        p = np.array([.5, .5, sg / np.sqrt(2)])
        Yv = -1 + qv / 2 * (1 - p * p)
        print("C  q = end point %.6f: n = (1/2, 1/2, %+.4f) has |Y - (Y.n)n| = %.1e: solution, not equilateral" % (qv, p[2], np.linalg.norm(Yv - (Yv @ p) * p)))
        continue
    irr = [n for n in cs if np.ptp(n) > 1e-5]
    det = [np.linalg.det(hess(n, -1.0, qv)) for n in cs]
    print("C  q = %.6f (inside: %5s): %2d critical points, %2d of them not +-(1,1,1)/sqrt 3; sum of signs of det Hess = %s"
          % (qv, lo < qv < hi, len(cs), len(irr), sum(int(np.sign(x)) for x in det) if min(map(abs, det)) > 1e-7 else "degenerate"))
print("total %.1f s" % (time.time() - T0))
