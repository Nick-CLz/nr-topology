"""R4-explicit: EXACT (rational arithmetic) test of the conclusion of Theorem thm:convex.

If X = e^{2 y2} and w = e^D (D = y1 - y2) are RATIONAL, then every quantity in the statement is rational:
    h_k(y) = e^{-(m-k) y} p_k(e^{2y}),   p_k(t) = sum_b C(m,b) C(m,b+k) t^b,
    E_k := e^{L_k} = h_k(y1)/h_k(y2) = w^{-(m-k)} p_k(X w^2)/p_k(X),
    u_k = cosh L_k = (E_k + 1/E_k)/2,      d_0 = cosh(mD) = (w^m + w^-m)/2,
    d_k = (1 - k/n) u_k (1 <= k <= m),     d_k = 0 (k >= n),      D_j = d_{j-1} - 2 d_j + d_{j+1}.
So the signs of all D_j are decided here with Python integers / Fractions: NO floating point is involved
in any verdict (floats/mpmath are used only to print magnitudes and to choose the rational grid).

Part A (at and above the threshold): n = 3..40, X = lam * 2 n^3 for lam in a list (lam = 1 is the threshold
  itself), D = log w for w in a rational grid with D from about 1e-8 to about 50.
  Checks D_j >= 0 for 1 <= j <= n, D_1 > 0, D_n = 1/n, and u_0 >= u_1 >= ... >= u_m = 1.
Part B (below the threshold): same n, X = C n^3 for C on a descending grid (only X > 1, i.e. y2 > 0);
  reports, for each n, the largest grid C at which some D_j < 0 (an exactly certified failure of convexity)
  together with a witness (C, D, j); or that the sequence was convex at every tested grid point.

Run:  python3 R4-explicit_exact_convexity.py A      (about 2 minutes)
      python3 R4-explicit_exact_convexity.py B      (about 2.5 minutes)
"""
import sys
import time
from fractions import Fraction
from math import comb

import mpmath as mp

mp.mp.dps = 40


def w_grid():
    """Rational values w = e^D, with D = log w ranging from about 1e-8 to about 50 (52 values)."""
    out = []
    for e in range(8, 1, -1):                 # D ~ c * 10^-e : 1e-8 .. 5e-2
        for c in (1, 2, 5):
            out.append(Fraction(10 ** e + c, 10 ** e))
    for Ds in ['0.1', '0.15', '0.2', '0.3', '0.4', '0.5', '0.6', '0.7', '0.8', '0.9', '0.95', '1', '1.05',
               '1.1', '1.25', '1.5', '2', '2.5']:
        den = 10 ** 4
        out.append(Fraction(int(mp.nint(mp.exp(mp.mpf(Ds)) * den)), den))
    for Ds in ['3', '4', '5', '6.5', '8', '10', '12', '16', '20', '25', '30', '40', '50']:
        out.append(Fraction(int(mp.nint(mp.exp(mp.mpf(Ds)))), 1))
    return out


def Dval(w):
    return mp.log(mp.mpf(w.numerator) / w.denominator)


def binom_products(m):
    return [[comb(m, b) * comb(m, b + k) for b in range(m - k + 1)] for k in range(m + 1)]


def scaled_eval_h(coeffs, P, Q):
    """Homogeneous Horner: returns sum_b coeffs[b] P^b Q^(N-b) as an exact integer (N = deg)."""
    acc = 0
    qpow = 1
    # from the top coefficient down:  acc <- acc * P + c_b * Q^(N-b)
    for c in reversed(coeffs):
        acc = acc * P + c * qpow
        qpow *= Q
    return acc


def second_differences(n, cp, I2, PX, QX, w):
    """All D_j, j = 1..n, exactly (Fractions), for X = PX/QX and e^D = w.  I2[k] = QX^N p_k(X)."""
    m = n - 1
    a, b = w.numerator, w.denominator
    P1 = PX * a * a
    Q1 = QX * b * b
    u = []
    for k in range(m + 1):
        N = m - k
        I1 = scaled_eval_h(cp[k], P1, Q1)                  # (QX b^2)^N p_k(X w^2)
        E = Fraction(I1, (a ** N) * (b ** N) * I2[k])      # e^{L_k} = w^-N p_k(X w^2)/p_k(X)
        u.append((E + 1 / E) / 2)
    wm = w ** m
    d = [(wm + 1 / wm) / 2] + [Fraction(n - k, n) * u[k] for k in range(1, m + 1)] + [Fraction(0), Fraction(0)]
    Dj = [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 1)]
    return Dj, d, u


def part_A(ns, lams, ws):
    print('Part A: exact signs of D_j at and above the threshold X = 2 n^3')
    print(f'  X = lam * 2 n^3, lam in {[str(l) for l in lams]}')
    print(f'  {len(ws)} values of D = log w in [{mp.nstr(Dval(ws[0]), 4)}, {mp.nstr(Dval(ws[-1]), 6)}]')
    total = 0
    fails = 0
    for n in ns:
        m = n - 1
        cp = binom_products(m)
        nmin = None
        for lam in lams:
            X = lam * 2 * n ** 3
            PX, QX = X.numerator, X.denominator
            I2 = [scaled_eval_h(cp[k], PX, QX) for k in range(m + 1)]
            for w in ws:
                Dj, d, u = second_differences(n, cp, I2, PX, QX, w)
                total += len(Dj)
                ok = all(v >= 0 for v in Dj) and Dj[0] > 0
                ok = ok and all(u[k] >= u[k + 1] for k in range(m)) and u[m] == 1 and Dj[n - 1] == Fraction(1, n)
                if not ok:
                    fails += 1
                    print(f'  FAIL n={n} lam={lam} D={mp.nstr(Dval(w), 6)} '
                          f'neg j={[j + 1 for j, v in enumerate(Dj) if v < 0]}')
                # scale-free margin  D_j / ((d_{j-1}+d_{j+1}) min(1,D^2))  for 1 <= j <= m-1 (printing only)
                Dv = Dval(w)
                sc = min(mp.mpf(1), Dv * Dv)
                for j in range(1, m):
                    r = Dj[j - 1] / (d[j - 1] + d[j + 1])
                    rr = mp.mpf(r.numerator) / r.denominator / sc
                    if nmin is None or rr < nmin[0]:
                        nmin = (rr, lam, Dv, j)
        rr, lam, Dv, j = nmin
        if n <= 6 or n % 5 == 0 or n == 40:
            print(f'  n={n:3d}: all D_j >= 0 and D_1 > 0;  min over 1<=j<=m-1 of D_j/((d_(j-1)+d_(j+1)) min(1,D^2)) = '
                  f'{mp.nstr(rr, 4)}  (lam={lam}, D={mp.nstr(Dv, 3)}, j={j})')
    print(f'  second differences tested: {total};  failing (n,X,D) triples: {fails}')
    return fails


def part_B(ns, Cs, ws):
    print('Part B: probing below the threshold, X = C n^3 (only X > 1 is meaningful: y2 > 0)')
    print(f'  C grid: {[str(c) for c in Cs]}')
    res = {}
    for n in ns:
        m = n - 1
        cp = binom_products(m)
        first_bad = None
        nbad_C = 0
        ntested = 0
        Xmin = None
        for C in Cs:
            X = C * n ** 3
            if X <= 1:
                continue
            ntested += 1
            Xmin = X
            PX, QX = X.numerator, X.denominator
            I2 = [scaled_eval_h(cp[k], PX, QX) for k in range(m + 1)]
            badhere = None
            for w in ws:
                Dj, d, u = second_differences(n, cp, I2, PX, QX, w)
                neg = [j + 1 for j, v in enumerate(Dj) if v < 0]
                if neg:
                    badhere = (C, w, neg)
                    break
            if badhere is not None:
                nbad_C += 1
                if first_bad is None:
                    first_bad = badhere
        res[n] = first_bad
        if first_bad is None:
            print(f'  n={n:3d}: convex at ALL {ntested} tested C with X > 1 (smallest X tested = {float(Xmin):.4g})')
        else:
            C, w, neg = first_bad
            print(f'  n={n:3d}: largest grid C with some D_j < 0: C={str(C):>6s} (X={float(C * n ** 3):9.5g}); '
                  f'witness D={mp.nstr(Dval(w), 3)}, j={neg[:4]}{"..." if len(neg) > 4 else ""}; '
                  f'non-convex at {nbad_C} of {ntested} tested C')
    return res


if __name__ == '__main__':
    part = sys.argv[1] if len(sys.argv) > 1 else 'A'
    t0 = time.time()
    ws = w_grid()
    ns = list(range(3, 41))
    rc = 0
    if part == 'A':
        lams = [Fraction(1), Fraction(10 ** 9 + 1, 10 ** 9), Fraction(101, 100), Fraction(11, 10), Fraction(3, 2),
                Fraction(2), Fraction(5), Fraction(20), Fraction(10 ** 3), Fraction(10 ** 6), Fraction(10 ** 12)]
        rc = 1 if part_A(ns, lams, ws) else 0
    else:
        Cs = [Fraction(s) for s in ['1.999', '1.9', '1.5', '1', '0.7', '0.5', '0.35', '0.25', '0.18', '0.13', '0.1',
                                    '0.085', '0.07', '0.06', '0.05', '0.042', '0.035', '0.03', '0.025', '0.021',
                                    '0.018', '0.015', '0.013', '0.011', '0.01', '0.008', '0.006', '0.004', '0.002',
                                    '0.001']]
        part_B(ns, Cs, ws)
    print(f'  elapsed {time.time() - t0:.1f} s')
    sys.exit(rc)
