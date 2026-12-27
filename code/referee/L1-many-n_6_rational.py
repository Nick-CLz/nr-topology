"""Checker L1-many-n, script 6: a counterexample for n = 5 in exact rational arithmetic (no floating point in the check).

    x = ( (55 +- 48 i)/73 ,  (1499/1500) (-60 +- 221 i)/229 ,  -99/100 ),
    g_k(tau) = c_1(k) tau^1400 + c_2(k) tau^90 + c_3(k),    k = 1,2,3,4,
with positive rational c_j(k).  E_k(x) = sum_j x_j^k g_k(|x_j|^2) is computed exactly from the five coordinates and is 0.
The moduli are 1, 1, 1499/1500, 1499/1500, 99/100, so x is not a regular 5-gon.
"""
from fractions import Fraction as Fr


class G:
    """Gaussian rationals"""
    def __init__(s, a, b=0):
        s.a, s.b = Fr(a), Fr(b)

    def __mul__(s, o):
        return G(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a)

    def __add__(s, o):
        return G(s.a + o.a, s.b + o.b)

    def scale(s, q):
        return G(s.a * q, s.b * q)

    def norm(s):
        return s.a * s.a + s.b * s.b


def power(z, k):
    w = G(1)
    for _ in range(k):
        w = w * z
    return w


assert 55 ** 2 + 48 ** 2 == 73 ** 2 and 60 ** 2 + 221 ** 2 == 229 ** 2
r2 = Fr(1499, 1500)
x = [G(Fr(55, 73), Fr(48, 73)), G(Fr(55, 73), Fr(-48, 73)),
     G(r2 * Fr(-60, 229), r2 * Fr(221, 229)), G(r2 * Fr(-60, 229), r2 * Fr(-221, 229)), G(Fr(-99, 100))]
exps = [1400, 90, 0]
norms = [z.norm() for z in x]
assert norms == [1, 1, r2 ** 2, r2 ** 2, Fr(99, 100) ** 2]
pw = [[t ** p for t in norms] for p in exps]

ok = True
for k in range(1, 5):
    xk = [power(z, k) for z in x]
    T = []
    for i in range(3):
        s = G(0)
        for j in range(5):
            s = s + xk[j].scale(pw[i][j])
        assert s.b == 0
        T.append(s.a)
    assert max(T) > 0 > min(T)
    S = sum(T)
    c = [Fr(1)] * 3
    i = T.index(min(T)) if S > 0 else T.index(max(T))
    c[i] = 1 + abs(S) / abs(T[i])
    # direct evaluation from the coordinates
    E = G(0)
    for j in range(5):
        gval = sum(c[i] * norms[j] ** exps[i] for i in range(3))
        E = E + xk[j].scale(gval)
    good = E.a == 0 and E.b == 0 and all(v > 0 for v in c)
    ok &= good
    print("k=%d  sums sum_j x_j^k |x_j|^(2p) for p=1400,90,0: %+.6f %+.6f %+.6f   c = (%.6f, %.6f, %.6f)   E_k(x) = 0 exactly: %s"
          % (k, *[float(v) for v in T], *[float(v) for v in c], good))
print("\nALL CHECKS PASSED" if ok else "\nSOME CHECK FAILED")
