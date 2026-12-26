"""S7-falsify_a_convex.py -- target (a): Theorem thm:convex at its NEW threshold X_n (eq:Xn), n = 3..60.

Part 1 (EXACT integer/rational arithmetic; MACHINE-CHECKED at the listed points).
  X = e^{2 y_2} = c/d in {X_n, X_n + 1/1000, 2 X_n, 100 X_n} and rational w = e^D = a/b > 1 (list below).  With
  p_k(t) = sum_i C(m,i) C(m,i+k) t^i and N = m-k:
      e^{L_k} = w^{-N} p_k(X w^2)/p_k(X) = P_k / M_k,   P_k = sum_i coef_i (c a^2)^i (d b^2)^(N-i),
                                                        M_k = (ab)^N Q_k,  Q_k = sum_i coef_i c^i d^(N-i),
      d_k = (n-k)(P_k^2 + M_k^2) / (2n P_k M_k),   d_0 = (a^2m + b^2m)/(2 a^m b^m),  d_m = 1/n,  d_k = 0 (k >= n),
  so the sign of every second difference Delta_j is the sign of an integer.  Tested with exact comparisons:
    (T1) Delta_j >= 0 for 1 <= j <= n, Delta_1 > 0, Delta_n = 1/n                   [the statement of thm:convex]
    (T2) Delta_j >= Delta_j^0 (1 - (m/X) R_j), 1 <= j <= m-1                        [eq:Rj]
    (T3) 1 <= e^{L_k} <= w^{m-k}   (i.e. 0 <= L_k <= (m-k) D)                       [eq:deltabounds, rational part]
    (T4) n Delta_j^0 = 2q(cosh D - 1)cosh((q-1)D) + 2 sinh D sinh((q-1)D) > 0 and
         U sinh(qD) <= n Delta_j^0                                                  [eq:ideal, Step 2]
    (T5) for n <= 14 (Fractions): V_0 >= Delta_1 at theta in {0, pi/3, pi/2, 2pi/3, pi} (cos k theta rational
         there) and the Abel identity of Lemma lem:convex at theta = 0, pi:
         V_0(0) = sum j^2 Delta_j,  V_0(pi) = sum_{j odd} Delta_j.
  The script also records min Delta_j/Delta_j^0 at X = X_n (the paper quotes 0.488 at n = 4, j = 2, D -> 0).

Part 2 (rigorous fixed-point interval arithmetic on integers; MACHINE-CHECKED at the grid points).
  V_0(e^{y_1}, e^{y_2}, theta_p) - Delta_1 >= 0 on theta_p = 2 pi p/(8n), p = 0..8n-1 (this grid contains all
  Fejer zeros).  d_k and Delta_1 are enclosed by floor/ceil of the exact rationals scaled by 2^P, cos(k theta_p)
  by floor/ceil of an mpmath interval (iv) enclosure; the sum is evaluated in integers with directed bounds.

First the formula for h_k used here is cross-checked against the DEFINITION eq:hk (trapezoidal rule, exact for
trigonometric polynomials; mpmath 90 digits) and against code/nrcore.py.

Usage: python3 S7-falsify_a_convex.py [nmin nmax]      (default 3 60)
No absolute path, no user name.
"""
import os
import sys
import time
from fractions import Fraction
from math import comb

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import numpy as np
import mpmath as mp
from mpmath import iv

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import nrcore as nc  # noqa: E402

t_start = time.time()
NMIN = int(sys.argv[1]) if len(sys.argv) > 1 else 3
NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 60


def Xn(n):
    return Fraction(1) if n == 3 else Fraction((n - 1) * (3 * n * n - 13 * n + 16), 4)


def pk_coeffs(m, k):
    return [comb(m, i) * comb(m, i + k) for i in range(m - k + 1)]


def Rj(n, j):
    if j == 1:
        return Fraction((n - 2) * (n - 3), 3)
    return Fraction((n - j + 1) * (n - j), j) + Fraction((n - j - 1) * (n - j - 2), j + 2)


# ---------------------------------------------------------------------------------------------------------------
# cross-check of the h_k formula against the definition eq:hk and against nrcore
# ---------------------------------------------------------------------------------------------------------------
mp.mp.dps = 90            # the trapezoidal sum cancels about 22 digits for n = 25, k = m
worst_def = mp.mpf(0)
worst_nc = 0.0
for n in (3, 4, 7, 12, 25):
    m = n - 1
    for y in (0.0, 0.3, 1.7):
        N = 2 * m + 3
        psi = nc.log_h(n, [y])[0]
        for k in range(0, m + 1):
            integ = sum((2 * mp.cosh(y) + 2 * mp.cos(2 * mp.pi * p / N)) ** m * mp.cos(2 * mp.pi * p * k / N)
                        for p in range(N)) / N
            co = pk_coeffs(m, k)
            mine = mp.exp(-(m - k) * mp.mpf(y)) * sum(c * mp.exp(2 * mp.mpf(y) * i) for i, c in enumerate(co))
            worst_def = max(worst_def, abs(integ - mine) / mine)
            worst_nc = max(worst_nc, abs(float(mp.log(mine)) - psi[k]))
print(f'cross-check h_k: definition eq:hk (mp) rel.diff {mp.nstr(worst_def, 3)};  nrcore.log_h abs.diff {worst_nc:.1e}')
assert worst_def < mp.mpf('1e-60') and worst_nc < 1e-11

# ---------------------------------------------------------------------------------------------------------------
# the w list
# ---------------------------------------------------------------------------------------------------------------
W_FIXED = ([Fraction(10 ** e + 1, 10 ** e) for e in (12, 9, 6, 5, 4, 3, 2)]
           + [Fraction(a, b) for (a, b) in ((51, 50), (21, 20), (11, 10), (5, 4), (3, 2), (2, 1), (3, 1), (5, 1),
                                             (10, 1), (100, 1), (10 ** 4, 1), (10 ** 8, 1))])
W_IV = [Fraction(10 ** 9 + 1, 10 ** 9), Fraction(10 ** 5 + 1, 10 ** 5), Fraction(1001, 1000), Fraction(21, 20),
        Fraction(11, 10), Fraction(3, 2), Fraction(3, 1), Fraction(100, 1)]
rng = np.random.default_rng(7)


def w_list(n):
    m = n - 1
    out = list(W_FIXED)
    out += [1 + Fraction(c, 10 * m) for c in (1, 5, 10, 20, 50)]         # m D of order 0.1 .. 5
    out += [1 + Fraction(1, n ** 3), 1 + Fraction(1, n ** 2), 1 + Fraction(3, n)]
    for _ in range(12 if n <= 30 else 8):                                 # random rationals in (1, 4)
        q = int(rng.integers(2, 1000))
        out.append(1 + Fraction(int(rng.integers(1, 3 * q)), q))
    return out


# ---------------------------------------------------------------------------------------------------------------
# exact case
# ---------------------------------------------------------------------------------------------------------------
def case(n, X, w, QX, coefs, abp, a2p):
    """Returns A, Bd (d_k = A[k]/Bd[k], k = 0..n+1), S (Delta_j = S[j]/(Bd[j-1] Bd[j] Bd[j+1])), t3ok."""
    m = n - 1
    c, d = X.numerator, X.denominator
    a, b = w.numerator, w.denominator
    ca2 = c * a * a
    db2 = d * b * b
    db2p = [1]
    for _ in range(m):
        db2p.append(db2p[-1] * db2)
    A = [0] * (n + 2)
    Bd = [1] * (n + 2)
    am, bm = a ** m, b ** m
    A[0] = am * am + bm * bm
    Bd[0] = 2 * am * bm
    t3ok = True
    for k in range(1, m):
        N = m - k
        co = coefs[k]
        acc = co[N]
        for i in range(N - 1, -1, -1):
            acc = acc * ca2 + co[i] * db2p[N - i]
        P = acc
        M = abp[N] * QX[k]
        if P < M or P > a2p[N] * QX[k]:          # e^{L_k} >= 1  and  e^{L_k} <= w^N
            t3ok = False
        A[k] = (n - k) * (P * P + M * M)
        Bd[k] = 2 * n * P * M
    A[m] = 1
    Bd[m] = n
    S = [None] * (n + 1)
    for j in range(1, n + 1):
        S[j] = A[j - 1] * Bd[j] * Bd[j + 1] - 2 * A[j] * Bd[j - 1] * Bd[j + 1] + A[j + 1] * Bd[j - 1] * Bd[j]
    return A, Bd, S, t3ok


tot_cases = 0
viol = {key: 0 for key in ('T1', 'T2', 'T3', 'T4', 'T5')}
glob_min_ratio = None
glob_min_D1 = None
store = {}
print('\nPart 1 (exact).  Per n: X_n, cases, min over (j, w) of Delta_j/Delta_j^0 (1 <= j <= m-1) at X = X_n '
      '[where], min Delta_1/Delta_1^0 over all X, violations')
for n in range(NMIN, NMAX + 1):
    m = n - 1
    coefs = {k: pk_coeffs(m, k) for k in range(1, m)}
    X0 = Xn(n)
    Xs = [X0, X0 + Fraction(1, 1000), 2 * X0, 100 * X0]
    ws = w_list(n)
    nmin_ratio = None
    nmin_D1 = None
    nviol = 0
    # quantities depending on w only: powers, n Delta_j^0 = ND0[j] / (2 a^q b^q)   (T4)
    wdata = {}
    for w in ws:
        a, b = w.numerator, w.denominator
        ab = a * b
        abp = [1]
        a2p = [1]
        b2p = [1]
        for _ in range(m + 1):
            abp.append(abp[-1] * ab)
            a2p.append(a2p[-1] * a * a)
            b2p.append(b2p[-1] * b * b)
        CH = [a2p[e] + b2p[e] for e in range(m + 2)]
        SH = [a2p[e] - b2p[e] for e in range(m + 2)]
        ND0 = [None] * (m + 1)
        for j in range(1, m):
            q = n - j
            ND0[j] = (q + 1) * CH[q] - 2 * q * ab * CH[q - 1] + (q - 1) * ab * ab * CH[q - 2]
            ideal = q * (CH[1] - 2 * ab) * CH[q - 1] + SH[1] * SH[q - 1]
            if ND0[j] != ideal or ND0[j] <= 0 or (a * a - b * b) * SH[q] > a * a * ND0[j]:
                viol['T4'] += 1
                nviol += 1
                print(f'   !!! T4 (eq:ideal / Step 2) VIOLATION n={n} j={j} w={w}')
        wdata[w] = (ND0, abp, a2p)
    for X in Xs:
        c, d = X.numerator, X.denominator
        QX = {}
        for k in range(1, m):
            N = m - k
            co = coefs[k]
            acc = co[N]
            dp = 1
            for i in range(N - 1, -1, -1):
                dp *= d
                acc = acc * c + co[i] * dp
            QX[k] = acc
        rho = {j: 1 - Fraction(m) / X * Rj(n, j) for j in range(1, m)}
        for w in ws:
            tot_cases += 1
            ND0, abp, a2p = wdata[w]
            A, Bd, S, t3ok = case(n, X, w, QX, coefs, abp, a2p)
            if not t3ok:
                viol['T3'] += 1
                nviol += 1
                print(f'   !!! T3 VIOLATION n={n} X={X} w={w}')
            bad = [j for j in range(1, n + 1) if S[j] < 0]
            if bad or S[1] <= 0 or n * S[n] != Bd[n - 1] * Bd[n] * Bd[n + 1]:
                viol['T1'] += 1
                nviol += 1
                print(f'   !!! T1 VIOLATION n={n} X={X} w={float(w)}: Delta_j < 0 at j={bad}; sign S_1 = {S[1] > 0}')
            for j in range(1, m):
                q = n - j
                BBB = Bd[j - 1] * Bd[j] * Bd[j + 1]
                lhs = S[j] * 2 * n * abp[q]
                rhs = ND0[j] * BBB
                r = rho[j]
                if lhs * r.denominator < rhs * r.numerator:
                    viol['T2'] += 1
                    nviol += 1
                    print(f'   !!! T2 (eq:Rj) VIOLATION n={n} j={j} X={X} w={w}')
                ratio = lhs / rhs                      # correctly rounded quotient of two integers
                if j == 1:
                    if nmin_D1 is None or ratio < nmin_D1:
                        nmin_D1 = ratio
                if X == X0 and (nmin_ratio is None or ratio < nmin_ratio[0]):
                    nmin_ratio = (ratio, j, float(w))
            if n <= 14:                                  # T5 with Fractions
                dfr = [Fraction(A[k], Bd[k]) for k in range(n + 2)]
                Dl = [None] + [dfr[j - 1] - 2 * dfr[j] + dfr[j + 1] for j in range(1, n + 1)]
                cos_tab = {'0': lambda k: Fraction(1),
                           'pi': lambda k: Fraction((-1) ** k),
                           'pi/2': lambda k: Fraction(0) if k % 2 else Fraction((-1) ** (k // 2)),
                           'pi/3': lambda k: Fraction((2, 1, -1, -2, -1, 1)[k % 6], 2),
                           '2pi/3': lambda k: Fraction((2, -1, -1)[k % 3], 2)}
                for name, cf in cos_tab.items():
                    V = dfr[0] + 2 * sum(dfr[k] * cf(k) for k in range(1, m + 1))
                    okv = V >= Dl[1]
                    if name == '0':
                        okv &= (V == sum(j * j * Dl[j] for j in range(1, n + 1)))
                    if name == 'pi':
                        okv &= (V == sum(Dl[j] for j in range(1, n + 1, 2)))
                    if not okv:
                        viol['T5'] += 1
                        nviol += 1
                        print(f'   !!! T5 VIOLATION at theta={name}, n={n} X={X} w={w}')
            if X in (X0, X0 + Fraction(1, 1000)) and w in W_IV:
                store[(n, X, w)] = (A, Bd, S[1])
    if glob_min_ratio is None or nmin_ratio[0] < glob_min_ratio[0]:
        glob_min_ratio = nmin_ratio + (n,)
    if glob_min_D1 is None or nmin_D1 < glob_min_D1[0]:
        glob_min_D1 = (nmin_D1, n)
    if n <= 10 or n % 5 == 0 or nviol:
        print(f'  n={n:2d}  X_n={str(X0):>9s}  cases={len(Xs) * len(ws):3d}  min ratio={nmin_ratio[0]:.6f} '
              f'[j={nmin_ratio[1]}, w-1={nmin_ratio[2] - 1:.1e}]  min D1 ratio={nmin_D1:.6f}  violations={nviol}'
              f'   ({time.time() - t_start:.0f} s)')
print(f'\nPart 1 totals: n = {NMIN}..{NMAX}, {tot_cases} exact (n, X, w) cases, violations: {viol}')
print(f'   global min Delta_j/Delta_j^0 at X = X_n: {glob_min_ratio[0]:.6f} at n={glob_min_ratio[3]}, '
      f'j={glob_min_ratio[1]}, w-1={glob_min_ratio[2] - 1:.1e}')
print(f'   global min Delta_1/Delta_1^0: {glob_min_D1[0]:.9f} at n = {glob_min_D1[1]}')
print(f'   time so far {time.time() - t_start:.1f} s')


# ---------------------------------------------------------------------------------------------------------------
# Part 2: fixed-point interval arithmetic on the theta grid
# ---------------------------------------------------------------------------------------------------------------
def floor_scaled(raw, P):
    """floor(x * 2^P), exactly, for a raw mpmath number raw = (sign, mantissa, exponent, bitcount)."""
    sign, man, exp, bc = raw
    e = exp + P
    if man == 0:
        return 0
    if e >= 0:
        v = man << e
        return -v if sign else v
    if sign:
        return -((man + (1 << (-e)) - 1) >> (-e))
    return man >> (-e)


def ceil_scaled(raw, P):
    sign, man, exp, bc = raw
    return -floor_scaled((1 - sign, man, exp, bc), P)


# self-test of the two helpers on exactly representable numbers
for _v, _P, _f, _c in ((mp.mpf(3) / 8, 2, 1, 2), (-mp.mpf(3) / 8, 2, -2, -1), (mp.mpf(5), 3, 40, 40),
                       (-mp.mpf(1) / 1024, 4, -1, 0), (mp.mpf(0), 9, 0, 0)):
    assert floor_scaled(_v._mpf_, _P) == _f and ceil_scaled(_v._mpf_, _P) == _c


print('\nPart 2 (integer interval arithmetic): V_0(theta_p) - Delta_1 on theta_p = 2 pi p/(8n)')
PB = 192                                    # fractional bits
iv.prec = PB + 64
mp.mp.prec = PB + 64
pts = cert = undecided = neg = 0
min_rel = None
for n in range(NMIN, NMAX + 1):
    m = n - 1
    N = 8 * n
    cl = []
    cu = []
    for q in range(N):
        cq = iv.cos(2 * iv.pi * q / N)
        lo_raw, hi_raw = cq._mpi_                 # raw endpoints of the enclosure of cos(2 pi q / N)
        cl.append(floor_scaled(lo_raw, PB))
        cu.append(ceil_scaled(hi_raw, PB))
        assert cl[-1] <= cu[-1] <= cl[-1] + 4 and abs(cl[-1]) <= (1 << PB)
    X0 = Xn(n)
    for X in (X0, X0 + Fraction(1, 1000)):
        for w in W_IV:
            A, Bd, S1 = store[(n, X, w)]
            dlo = [(A[k] << PB) // Bd[k] for k in range(m + 1)]
            dhi = [v + 1 for v in dlo]
            BBB = Bd[0] * Bd[1] * Bd[2]
            D1hi = (S1 << PB) // BBB + 1
            for p in range(N):
                acc = 0
                for k in range(1, m + 1):
                    c = cl[(k * p) % N]
                    acc += (dlo[k] if c >= 0 else dhi[k]) * c
                Vlo = (dlo[0] << PB) + 2 * acc              # lower bound of V_0 * 2^(2 PB)
                g = Vlo - (D1hi << PB)
                pts += 1
                if g >= 0:
                    cert += 1
                else:
                    # upper bound, to distinguish "undecided" from "certified negative"
                    acc = 0
                    for k in range(1, m + 1):
                        c = cu[(k * p) % N]
                        acc += (dhi[k] if c >= 0 else dlo[k]) * c
                    Vhi = (dhi[0] << PB) + 2 * acc
                    if Vhi < ((D1hi - 2) << PB):
                        neg += 1
                        print(f'   !!! V_0 < Delta_1 CERTIFIED at n={n} X={X} w={w} p={p}')
                    else:
                        undecided += 1
                rel = g / (D1hi << PB)
                if min_rel is None or rel < min_rel[0]:
                    min_rel = (rel, n, float(w), p, str(X))
print(f'Part 2 totals: {pts} grid points, certified V_0 - Delta_1 >= 0 at {cert}, undecided {undecided}, '
      f'certified negative {neg}')
print(f'   smallest certified lower bound of (V_0 - Delta_1)/Delta_1: {min_rel[0]:.4e} at n={min_rel[1]}, '
      f'w-1={min_rel[2] - 1:.1e}, p={min_rel[3]} (theta = 2 pi p/(8n)), X={min_rel[4]}')
print(f'total time {time.time() - t_start:.1f} s')
