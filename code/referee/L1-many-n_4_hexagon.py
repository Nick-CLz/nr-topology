"""Checker L1-many-n, script 4: n = 6 is not exceptional for "zeros close to a regular n-gon".

The draft says (correctly) that for n != 6 the zero in the proof can be chosen arbitrarily close to a regular n-gon.
For n = 6 the draft uses sets which are far from a regular hexagon.  The criterion also applies to
    L1 = {exp(+-i(2pi/3 + eps + eps^2))},  L2 = {1},  L3 = {exp(+-i(pi/3 + eps))},  L4 = {-1},
which gives zeros arbitrarily close to a regular hexagon.  This script proves the sign conditions
(sympy identities + interval arithmetic + a Taylor argument written out below) and evaluates E_k(x) directly.
"""
import sympy as sp
from mpmath import mp, mpf, mpc, iv

ok = True


def check(name, cond):
    global ok
    print(("ok    " if cond else "FAIL  ") + name)
    ok = ok and bool(cond)


p1, p2 = sp.symbols("phi1 phi2", real=True)      # phi1 = eps, phi2 = eps + eps^2
A = [[2 * sp.pi / 3 + p2, -(2 * sp.pi / 3 + p2)], [sp.Integer(0)], [sp.pi / 3 + p1, -(sp.pi / 3 + p1)], [sp.pi]]


def T(l, k):
    return sum(sp.cos(k * t) for S in A[:l] for t in S)


def same(u, v):
    return sp.simplify(sp.expand_trig(sp.expand(u - v))) == 0


s3 = sp.sqrt(3)
check("k=1: T_1 = -cos phi2 - sqrt3 sin phi2", same(T(1, 1), -sp.cos(p2) - s3 * sp.sin(p2)))
check("k=1: T_3 = 1 + (cos phi1 - cos phi2) - sqrt3 (sin phi1 + sin phi2)",
      same(T(3, 1), 1 + sp.cos(p1) - sp.cos(p2) - s3 * (sp.sin(p1) + sp.sin(p2))))
check("k=2: T_1 = -cos 2phi2 + sqrt3 sin 2phi2", same(T(1, 2), -sp.cos(2 * p2) + s3 * sp.sin(2 * p2)))
check("k=2: T_4 = (2 - cos 2phi1 - cos 2phi2) + sqrt3 (sin 2phi2 - sin 2phi1)",
      same(T(4, 2), 2 - sp.cos(2 * p1) - sp.cos(2 * p2) + s3 * (sp.sin(2 * p2) - sp.sin(2 * p1))))
check("k=3: T_1 = 2 cos 3phi2", same(T(1, 3), 2 * sp.cos(3 * p2)))
check("k=3: T_4 = 2 cos 3phi2 - 2 cos 3phi1", same(T(4, 3), 2 * sp.cos(3 * p2) - 2 * sp.cos(3 * p1)))
check("k=4: T_1 = -cos 4phi2 - sqrt3 sin 4phi2", same(T(1, 4), -sp.cos(4 * p2) - s3 * sp.sin(4 * p2)))
check("k=4: T_4 = (2 - cos 4phi1 - cos 4phi2) - sqrt3 (sin 4phi2 - sin 4phi1)",
      same(T(4, 4), 2 - sp.cos(4 * p1) - sp.cos(4 * p2) - s3 * (sp.sin(4 * p2) - sp.sin(4 * p1))))
check("k=5: T_1 = -cos 5phi2 + sqrt3 sin 5phi2", same(T(1, 5), -sp.cos(5 * p2) + s3 * sp.sin(5 * p2)))
check("k=5: T_3 = 1 + (cos 5phi1 - cos 5phi2) + sqrt3 (sin 5phi1 + sin 5phi2)",
      same(T(3, 5), 1 + sp.cos(5 * p1) - sp.cos(5 * p2) + s3 * (sp.sin(5 * p1) + sp.sin(5 * p2))))
# T_1(k) and T_3(1), T_3(5) have the limits -1, -1, 2, -1, -1 and 1, 1 for eps -> 0; the three remaining ones:
#   T_4(2) > 0 because 0 < phi1 < phi2 < pi/4 (both brackets > 0);  T_4(3) < 0 because 0 < 3phi1 < 3phi2 < pi;
#   T_4(4) = 8(phi1^2+phi2^2) - 4 sqrt3 (phi2-phi1) + O(eps^3) = (16 - 4 sqrt3) eps^2 + O(eps^3) > 0.
e = sp.symbols("epsilon", positive=True)
ser = lambda f, o: sp.series(f.subs({p1: e, p2: e + e ** 2}), e, 0, o).removeO()
check("k=4: T_4 = (16 - 4 sqrt3) eps^2 + O(eps^3)", sp.simplify(ser(2 - sp.cos(4 * p1) - sp.cos(4 * p2) - s3 * (sp.sin(4 * p2) - sp.sin(4 * p1)), 3) - (16 - 4 * s3) * e ** 2) == 0)
check("k=3: T_4 = -18 eps^3 + O(eps^4)", sp.simplify(ser(2 * sp.cos(3 * p2) - 2 * sp.cos(3 * p1), 4) + 18 * e ** 3) == 0)

mp.dps = 140
iv.dps = 60


def sets(eps, c):
    f1, f2 = eps, eps + eps * eps
    return [[2 * c.pi / 3 + f2, -(2 * c.pi / 3 + f2)], [c.mpf(0)], [c.pi / 3 + f1, -(c.pi / 3 + f1)], [c.pi]]


for q, a in ((20, 200), (100, 10 ** 4), (1000, 10 ** 6), (10 ** 4, 10 ** 8)):
    N, n = 4, 6
    p = [a ** 7, a ** 5, a ** 3, 0]
    Si = sets(iv.mpf(1) / q, iv)
    S = sets(mpf(1) / q, mp)
    r = [mpf(1)] + [mp.exp(-mpf(1) / (2 * a ** (2 * (N - l + 1)))) for l in range(2, N + 1)]
    cert = True
    c = {}
    for k in range(1, n):
        si = [sum((iv.cos(k * t) for t in s), iv.mpf(0)) for s in Si]
        t = [sum((si[l] * (1 if l == 0 else iv.exp(-iv.mpf(k + 2 * p[j]) / (2 * a ** (2 * (N - l))))) for l in range(N)), iv.mpf(0)) for j in range(N)]
        P = [j for j in range(N) if t[j].a > 0]
        M = [j for j in range(N) if t[j].b < 0]
        cert &= bool(P) and bool(M)
        s = [mp.fsum(mp.cos(k * u) for u in v) for v in S]
        tt = [mp.fsum(mp.power(r[l], k + 2 * p[j]) * s[l] for l in range(N)) for j in range(N)]
        tot = mp.fsum(tt)
        cc = [mpf(1)] * N
        j = min(M, key=lambda j: tt[j]) if tot > 0 else max(P, key=lambda j: tt[j])
        cc[j] = 1 + abs(tot) / abs(tt[j])
        c[k] = cc
    x = [r[l] * mpc(mp.cos(u), mp.sin(u)) for l in range(N) for u in S[l]]
    rel = mpf(0)
    for k in range(1, n):
        terms = [z ** k * mp.fsum(cj * mp.power(z.real ** 2 + z.imag ** 2, pj) for cj, pj in zip(c[k], p)) for z in x]
        rel = max(rel, abs(mp.fsum(terms)) / mp.fsum(abs(w) for w in terms))
    reg = [mp.expjpi(mpf(v) / 3) for v in (2, -2, 0, 1, -1, 3)]
    lam = mp.fsum(z * mp.conj(w) for z, w in zip(x, reg)) / 6
    dist = mp.sqrt(mp.fsum(abs(z - lam * w) ** 2 for z, w in zip(x, reg)) / mp.fsum(abs(z) ** 2 for z in x))
    check("n=6, eps=1/%d, a=%d: signs certified, c_j(k) >= 1, max_k|E_k|/sum|terms| = %s, dist(x, regular hexagons)/|x| = %s"
          % (q, a, mp.nstr(rel, 3), mp.nstr(dist, 4)), cert and rel < mpf(10) ** (-60) and all(v >= 1 for w in c.values() for v in w))

print("\nALL CHECKS PASSED" if ok else "\nSOME CHECK FAILED")
