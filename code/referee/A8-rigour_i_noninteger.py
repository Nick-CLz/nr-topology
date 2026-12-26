# Referee A8-rigour (i): Step 1 at NON-INTEGER kappa, and an independent second route to Steps 1-2.
#   N1  EXACT.  For X = e^{-2y} rational, b(y;nu) = (m-kappa) - 2X P_X/P (P = 2F1(-m,kappa-m;kappa+1;X)) is a rational function of
#       kappa = sqrt(nu).  At rational kappa_0 its Taylor coefficients in nu = kappa^2 are rational (kappa = kappa_0 sqrt(1+t/kappa_0^2)).
#       Checked: (-1)^j coeff_j > 0 for j = 1..J; b > 0 for kappa_0 < m, b < 0 for kappa_0 > m.  The list contains kappa_0 for which the
#       series P has terms of both signs.  The Taylor coefficients of phi = cosh L - 1 are NOT covered here (L is not rational), see N2.
#   N2  NUMERICAL (mpmath, 120 digits): Taylor coefficients of L(nu) and of cosh L - 1 at the same kappa_0, all orders up to m+2.
#   S1  Second route: Q(y;.) is a complete Bernstein function, b(y;0)=.. , b(y;m^2) = 0, hence b(y;nu) = (m^2-nu) g_y(nu), g_y a Stieltjes function
#       int d rho(s)/(nu+s); (g(k^2))_k is positive definite because 1/(k^2+s) are the Fourier coefficients of a positive function; so
#       cosh L_k - 1 = sum_i (m^2-k^2)^{2i} G_k^{2i}/(2i)! with G^{2i} positive definite, and S >= 0 follows from the purely polynomial claim
#           P_p(th) = sum_{|k|<=m} (1-|k|/n)(m^2-k^2)^p e^{ik th} >= 0  (p >= 1),
#       which follows from Q_j >= 0 by (m^2-nu) N_j = N_{j+1} + j(2m-j) N_j, N_j = prod_{i<j}((m-i)^2-nu)   (no divided differences).
#       Checked: EXACT the recursion; NUMERICAL positive definiteness of (g(k^2)) and min of P_p.
# Usage: python3 A8-rigour_i_noninteger.py N1|N2|S1
import sys, time
from fractions import Fraction as F
from math import comb, factorial
import mpmath as mp
import numpy as np


def ser_mul(a, b, J):
    r = [F(0)] * (J + 1)
    for i, x in enumerate(a):
        if x:
            for j in range(0, J + 1 - i):
                r[i + j] += x * b[j]
    return r


def ser_div(a, b, J):
    q = []
    for j in range(J + 1):
        q.append((a[j] - sum(b[i] * q[j - i] for i in range(1, j + 1))) / b[0])
    return q


def b_series(m, X, k0, J):
    """Taylor coefficients in t of b(y; k0^2+t)"""
    kap, c = [], F(1)
    for j in range(J + 1):                                   # k0 (1+t/k0^2)^{1/2}
        kap.append(k0 * c / k0 ** (2 * j))
        c = c * (F(1, 2) - j) / (j + 1)
    lin = lambda s: [kap[0] + s] + kap[1:]
    one = [F(1)] + [F(0)] * J
    # Ptilde = sum_b (-m)_b/b! (kappa-m)_b (kappa+1+b)_{m-b} X^b   ( = P * (kappa+1)_m )
    up = [one]
    for b in range(m):
        up.append(ser_mul(up[-1], lin(b - m), J))
    dn = [one]                                               # dn[r] = (kappa+m-r+1)...(kappa+m), r factors
    for r in range(m):
        dn.append(ser_mul(dn[-1], lin(m - r), J))
    P, PX, signs = [F(0)] * (J + 1), [F(0)] * (J + 1), set()
    for b in range(m + 1):
        co = F((-1) ** b * comb(m, b))
        term = ser_mul(up[b], dn[m - b], J)
        signs.add((co * term[0]) > 0 if term[0] else None)
        for i in range(J + 1):
            P[i] += co * term[i] * X ** b
            PX[i] += co * term[i] * b * X ** b
    q = ser_div(PX, P, J)
    out = [-kap[i] - 2 * q[i] for i in range(J + 1)]
    out[0] += m
    return out, signs


def N1():
    t0 = time.time()
    tot = mixed = 0
    for m in (1, 2, 3, 5, 8, 11):
        J = m + 3
        for X in (F(1, 1000), F(1, 4), F(221, 730), F(9, 10), F(999, 1000)):
            for k0 in (F(1, 50), F(1, 3), F(1, 2), F(3, 2), m - F(1, 2), m - F(3, 4), m - F(1, 100), F(m, 3), F(m), m + F(1, 2), m + F(3)):
                if k0 <= 0:
                    continue
                c, sg = b_series(m, X, k0, J)
                assert all((-1) ** j * c[j] > 0 for j in range(1, J + 1)), (m, X, k0)
                assert (c[0] > 0) if k0 < m else (c[0] == 0 if k0 == m else c[0] < 0)
                tot += J
                mixed += (True in sg and False in sg)
    print(f"N1 EXACT: {tot} Taylor coefficients of b(y;nu) at rational kappa_0 (m in 1,2,3,5,8,11; e^(-2y) from 1/1000 to 999/1000): "
          f"(-1)^j coeff_j > 0 always; b>0 for kappa<m, =0 at m, <0 for kappa>m; {mixed} of the cases have a series with terms of both signs   [{time.time()-t0:.1f}s]")


def N2():
    mp.mp.dps = 120
    t0 = time.time()
    cnt = 0
    def logu(y, nu, m):
        k = mp.sqrt(nu); X = mp.exp(-2 * y); s = mp.mpf(1); a = mp.mpf(1)
        for b in range(1, m + 1):
            a *= (-m + b - 1) * (k - m + b - 1) / ((k + b) * b) * X
            s += a
        return (m - k) * y + mp.log(s)
    for m in (2, 5, 9, 14):
        for y1, y2 in (('0.02', '0.01'), ('0.7', '0.6'), ('3', '0.2'), ('6', '5.9')):
            y1, y2 = mp.mpf(y1), mp.mpf(y2)
            for nu0 in (mp.mpf('0.05'), mp.mpf('0.3'), mp.mpf(m) ** 2 / 7, (m - mp.mpf('0.5')) ** 2, mp.mpf(m) ** 2 - mp.mpf('0.01')):
                J = m + 2
                rad = nu0 / 2
                N = 4 * J + 40
                vals = []
                for i in range(N):
                    z = nu0 + rad * mp.expj(2 * mp.pi * i / N)
                    vals.append(logu(y1, z, m) - logu(y2, z, m))
                for f, name in ((lambda x: x, 'L'), (lambda x: mp.cosh(x) - 1, 'phi')):
                    fv = [f(v) for v in vals]
                    for j in range(0, J + 1):
                        c = mp.fsum(fv[i] * mp.expj(-2 * mp.pi * i * j / N) for i in range(N)) / N
                        v = (-1) ** j * c.real
                        big = max(abs(x) for x in fv)
                        assert v > big * mp.mpf(10) ** -15 * 0 and v > 0, (m, y1, y2, nu0, j, name, mp.nstr(v, 5))
                        cnt += 1
    print(f"N2 NUMERICAL: {cnt} Taylor coefficients of L and cosh L - 1 (Cauchy integrals, 120 digits, circle of radius nu_0/2): all (-1)^j c_j > 0   [{time.time()-t0:.1f}s]")


def S1():
    t0 = time.time()
    ok = True
    for m in range(1, 13):
        for k in range(0, m + 1):
            nu = k * k
            N = [1]
            for i in range(m + 1):
                N.append(N[-1] * ((m - i) ** 2 - nu))
            ok &= all((m * m - nu) * N[j] == N[j + 1] + j * (2 * m - j) * N[j] for j in range(m + 1))
    print("S1 EXACT: (m^2-nu) N_j = N_{j+1} + j(2m-j) N_j for m<=12:", ok)
    worst = (9,)
    for n in (2, 3, 5, 9, 17, 40, 100):
        m = n - 1
        for p in list(range(1, 21)) + [40, 100]:
            q = [(1 - k / n) * ((m * m - k * k) / (m * m)) ** p for k in range(m + 1)]
            A = np.zeros(8 * n + 1); A[:m + 1] = q
            v = (np.fft.irfft(A, n=16 * n) * 16 * n).min()
            if v < worst[0]:
                worst = (v, n, p)
    print(f"S1 NUMERICAL: min of P_p/m^(2p) over n<=100, p<=100, 16n angles: {worst[0]:.3e} at n={worst[1]}, p={worst[2]}")
    mp.mp.dps = 200
    res = []
    for m, y in ((6, '0.05'), (6, '0.6'), (20, '0.05'), (20, '0.6'), (20, '3'), (40, '0.6')):
        y = mp.mpf(y); X = mp.exp(-2 * y)
        def b(k):
            s = d = mp.mpf(0); a = mp.mpf(1)
            for q in range(0, m + 1):
                if q:
                    a *= (-m + q - 1) * (k - m + q - 1) / ((k + q) * q) * X
                s += a; d += q * a
            return m - k - 2 * d / s
        K = 2 * m                                     # also beyond |k| = m: g is a Stieltjes function on all of (0,oo)
        g = []
        for k in range(K + 1):
            if k == m:
                e = mp.mpf(10) ** -60
                g.append((b(k - e) - b(k + e)) / (2 * e) / (2 * m))
            else:
                g.append(b(mp.mpf(k)) / (m * m - k * k))
        # LDL^T with 200 digits: all pivots positive <=> positive definite (double precision is useless here: eigenvalues reach 1e-20 and less)
        N = K + 1
        A = [[g[abs(i - j)] / g[0] for j in range(N)] for i in range(N)]
        piv = []
        for c in range(N):
            d = A[c][c]; piv.append(d)
            for i in range(c + 1, N):
                f = A[i][c] / d
                if f:
                    for j in range(c + 1, N):
                        A[i][j] -= f * A[c][j]
        res.append(f"m={m},y={mp.nstr(y,3)}: {'PD' if min(piv) > 0 else 'NOT PD'} (smallest pivot {mp.nstr(min(piv),3)})")
    print("S1 NUMERICAL (200 digits): Toep(g(k^2)), |k|<=2m, b = (m^2-nu) g:", "; ".join(res), f"  [{time.time()-t0:.1f}s]")


if __name__ == "__main__":
    globals()[sys.argv[1]]()
