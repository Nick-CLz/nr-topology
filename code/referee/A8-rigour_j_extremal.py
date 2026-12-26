# Referee A8-rigour (j): the abstract core of the note (Steps 2+3) as a statement about ALL functions phi with (-1)^j phi^{(j)} >= 0, j<=m, on (0,m^2):
#        C[phi](th) = sum_{|k|<=m} (1-|k|/n) phi(k^2) e^{ik th} >= 0.
# Extreme rays of that class are the truncated powers phi_a(nu) = (a-nu)_+^{m-1}, 0 < a <= m^2 (their m-th divided difference is a B-spline >= 0).
# They vanish identically for nu > a, so they are as far as possible from being completely monotone on (0,oo).  If C[phi_a] were negative
# somewhere, the proof would be wrong.
#   T1  EXACT for n <= 9: C[phi_a] >= 0 on [0,pi] for rational a (Sturm count of roots in x = cos th on (-1,1), all of even multiplicity or none).
#   T2  NUMERICAL for n <= 60, 400 values of a, 16n angles.
#   T3  smaller exponents s < m-1 (hypothesis violated): is the conclusion still true?  Smallest s for which it holds (NUMERICAL): shows that the
#       hypothesis is sharp for n = 3 and not vacuous for larger n.
# Usage: python3 A8-rigour_j_extremal.py T1|T2|T3
import sys, time
from fractions import Fraction as F
import numpy as np


def T1():
    import sympy as sp
    x = sp.symbols('x')
    t0 = time.time()
    cnt, eq = 0, []
    for n in range(3, 10):
        m = n - 1
        cand = sorted({F(i * i) + F(p, q) for i in range(0, m) for (p, q) in ((1, 7), (1, 2), (2 * i + 1, 2), (2 * i + 1, 1))} | {F(m * m), F(m * m) - F(1, 10)})
        for a in cand:
            if not 0 < a <= m * m:
                continue
            q = [F(n - k, n) * (max(a - k * k, F(0)) / a) ** (m - 1) for k in range(m + 1)]
            pol = sp.Poly(q[0].numerator * sp.Rational(1, q[0].denominator) + sum(2 * sp.Rational(c.numerator, c.denominator) * sp.chebyshevt(k, x)
                          for k, c in enumerate(q) if k and c), x)
            if pol.degree() < 1:
                assert q[0] > 0; cnt += 1; continue
            # nonnegativity on [-1,1]: strip the squarefree factors of even multiplicity, the rest must have no root in (-1,1) and be positive at 0
            c0, facs = sp.factor_list(pol)
            odd = sp.Poly(1, x)
            for f, e in facs:
                if e % 2:
                    odd = odd * sp.Poly(f, x)
            r = odd.count_roots(-1, 1) if odd.degree() > 0 else 0
            ends = [pol.eval(-1), pol.eval(1)]
            r_int = r - sum(1 for z in (-1, 1) if odd.degree() > 0 and odd.eval(z) == 0)
            assert r_int == 0 and min(ends) >= 0, (n, a, r, ends)
            if min(ends) == 0:
                eq.append((n, str(a)))
            cnt += 1
    print(f"T1 EXACT: C[(a-nu)_+^(m-1)] >= 0 on the whole circle for {cnt} pairs (n,a), 3<=n<=9; value 0 at th=pi exactly for (n,a) in {eq}   [{time.time()-t0:.1f}s]")


def minC(n, s, L=400):
    m = n - 1
    k = np.arange(m + 1)
    a = np.concatenate([np.linspace(0, m * m, L + 1)[1:], (np.arange(1, m + 1) ** 2)])
    base = np.clip(1 - k[None, :] ** 2 / a[:, None], 0, None)
    q = np.where(base > 0, np.power(base, s, where=base > 0, out=np.zeros_like(base)), 0.0) * (1 - k / n)
    A = np.zeros((len(a), 8 * n + 1)); A[:, :m + 1] = q
    V = np.fft.irfft(A, n=16 * n, axis=1) * 16 * n
    i = np.unravel_index(np.argmin(V), V.shape)
    return V[i], a[i[0]], 2 * np.pi * min(i[1], 16 * n - i[1]) / (16 * n)


def T2():
    w = min(((minC(n, n - 2)), n) for n in range(3, 61))
    print(f"T2 NUMERICAL: n=3..60, exponent m-1: smallest value of C[phi_a]/phi_a(0) = {w[0][0]:.3e} (n={w[1]}, a={w[0][1]:.3f}, th={w[0][2]:.3f})")


def T3():
    out = []
    for n in (3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 100):
        lo, hi = 0.0, float(n - 2)
        if minC(n, hi)[0] < -1e-12:
            out.append(f"n={n}: FAILS AT s=m-1"); continue
        for _ in range(30):
            mid = (lo + hi) / 2
            if minC(n, mid)[0] < -1e-12:
                lo = mid
            else:
                hi = mid
        out.append(f"n={n}: s*={hi:.3f} (m-1={n-2})")
    print("T3 NUMERICAL: threshold exponent s* below which C[(a-nu)_+^s] takes negative values:", "; ".join(out))


if __name__ == "__main__":
    globals()[sys.argv[1]]()
