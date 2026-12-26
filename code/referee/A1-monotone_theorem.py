# Referee A1-monotone: the THEOREM STATEMENT of notes/PROOF-all-n.md.   Independent code.
# Usage: python3 A1-monotone_theorem.py link            EXACT: V_0 of the note = pair kernel of the paper (def:system, eq:fk, H = 0) for rational radii,
#                                                       coefficient by coefficient; for H > 0 the transfer identity eq:transfer at rational data
#        python3 A1-monotone_theorem.py exact n1,n2,... EXACT (Sturm): S(theta) = V_0 - F_n - [cosh mD - cosh L_0] has no zero for theta in [0,pi] and is > 0;
#                                                       also cosh mD - cosh L_0 > 0; rational e^{y1}, e^{y2}
#        python3 A1-monotone_theorem.py Qj M            EXACT (Sturm): Q_j(theta) > 0 on [0,pi) and >= 0 at pi for 1 <= j <= m <= M (NOT my part; sanity check only)
#        python3 A1-monotone_theorem.py float seed n1,.. FLOAT: random + structured pairs, large n, FFT on >= 16 n angles; min of S/(cosh L_0 - 1)
# The polynomials are written in t = cos^2(theta/2) in [0,1]: cos(k theta) = T_k(2t-1).
import sys, time
from fractions import Fraction as Fr
from math import comb, factorial, gcd

t0 = time.time()
mode = sys.argv[1]


def H(m, k, p, q):
    return sum(comb(m, b) * comb(m, b + k) * p**(2 * b) * q**(2 * (m - k - b)) for b in range(m - k + 1))


def ratios(m, X1, X2):
    out = []
    for k in range(m + 1):
        num = H(m, k, X1.numerator, X1.denominator) * (X2.numerator * X2.denominator)**(m - k)
        den = H(m, k, X2.numerator, X2.denominator) * (X1.numerator * X1.denominator)**(m - k)
        out.append(Fr(num, den))
    return out


def ch(r):      # cosh(log r)
    return (r + 1 / r) / 2


def cheb_table(K):
    """coefficients of T_k(2t-1) in powers of t, k = 0..K (integers)"""
    T = [[1], [-1, 2]]
    for k in range(2, K + 1):
        a = [0] * (k + 1)
        for i, v in enumerate(T[k - 1]):
            a[i + 1] += 4 * v
            a[i] -= 2 * v
        for i, v in enumerate(T[k - 2]):
            a[i] -= v
        T.append(a)
    return T


def cos_poly(c, T):
    """c[0] + 2 sum_{k>=1} c[k] cos(k theta) as polynomial in t"""
    r = [Fr(0)] * len(c)
    for k, v in enumerate(c):
        w = v if k == 0 else 2 * v
        for i, z in enumerate(T[k]):
            r[i] += w * z
    return r


def sturm(c):
    """number of distinct real roots in (0,1] (exact)"""
    def trim(p):
        while p and p[-1] == 0:
            p.pop()
        return p

    def norm(p):
        den = 1
        for v in p:
            den = den * v.denominator // gcd(den, v.denominator)
        ints = [int(v * den) for v in p]
        g = 0
        for v in ints:
            g = gcd(g, v)
        return [Fr(v // g) for v in ints]

    def ev(p, x):
        r = Fr(0)
        for v in reversed(p):
            r = r * x + v
        return r
    p0 = norm(trim([Fr(v) for v in c]))
    if len(p0) == 1:
        return 0
    seq = [p0, norm([i * p0[i] for i in range(1, len(p0))])]
    while len(seq[-1]) > 1:
        a, b = seq[-2][:], seq[-1]
        while len(a) >= len(b):
            f = a[-1] / b[-1]
            s = len(a) - len(b)
            for i in range(len(b)):
                a[s + i] -= f * b[i]
            a.pop()
        a = trim(a)
        if not a:
            break
        seq.append(norm([-v for v in a]))

    def var(x):
        s = [v for v in (ev(p, x) for p in seq) if v != 0]
        return sum(1 for i in range(len(s) - 1) if (s[i] > 0) != (s[i + 1] > 0))
    return var(Fr(0)) - var(Fr(1))


if mode == 'link':
    def f(m, k, r, HH):    # eq:fk of the paper
        t = Fr(0)
        for b in range((m - k) // 2 + 1):
            t += Fr(factorial(m), factorial(b) * factorial(b + k) * factorial(m - 2 * b - k)) * r**(2 * b + k) * (HH + 1 + r * r)**(m - 2 * b - k)
        return t
    cnt = 0
    for n in range(2, 13):
        m = n - 1
        for (r, s) in ((Fr(2), Fr(1)), (Fr(3), Fr(2)), (Fr(11, 10), Fr(1)), (Fr(7, 3), Fr(9, 4)), (Fr(12), Fr(5, 4))):
            R = ratios(m, r, s)                                  # e^{y1} = r, e^{y2} = s
            # definition eq:V with phi_m(r) = r^m:  V = [s^{2m} K(r,s) + r^{2m} K(s,r)] / (2 (rs)^m)
            assert f(m, m, r, 0) == r**m
            for k in range(m + 1):
                ck = Fr(n - k, n)
                q = f(m, k, r, 0) / f(m, k, s, 0) if k else Fr(1)
                v = ck * (s**(2 * m) * q + r**(2 * m) / q) / (2 * (r * s)**m)
                w = ck * ch(R[k]) if k else ch((r / s)**m)
                assert v == w, (n, r, s, k)
                cnt += 1
    print("link ok (EXACT): V_0 of the note = V_f(r,s,.) of the paper at H = 0,", cnt, "coefficients, n <= 12; y_1 > y_2 >= 0 <=> 1 <= s < r (def:PC)")
    # transfer: H > 0 with rational mapped radii. Choose R rational >= 1, and r with (H+1+r^2)/(2r) = (R+1/R)/2  <=>  r^2 - (R+1/R) r + H+1 = 0.
    # H = 3/16 etc.: discriminant must be a square; pick r, R and define H by it.
    cnt = 0
    for n in (3, 5, 8):
        m = n - 1
        for (r, Rr, s) in ((Fr(3, 2), Fr(3), Fr(1)), (Fr(2), Fr(4), Fr(5, 4))):
            HH = (Rr + 1 / Rr) * r - 1 - r * r
            assert HH > 0
            for k in range(m + 1):
                assert f(m, k, r, HH) == r**m * Fr(H(m, k, Rr.numerator, Rr.denominator), (Rr.numerator * Rr.denominator)**(m - k))
                cnt += 1
    print("link ok (EXACT): f_k(r) = r^m h_k(Y_H(r)) for H > 0 at rational data,", cnt, "values")

PAIRS = [(Fr(2), Fr(1)), (Fr(1001, 1000), Fr(1)), (Fr(6, 5), Fr(1)), (Fr(3, 2), Fr(7, 5)), (Fr(3), Fr(2)), (Fr(21, 20), Fr(26, 25)), (Fr(20), Fr(1)), (Fr(9), Fr(8)),
         (Fr(301), Fr(300)), (Fr(10**4 + 1), Fr(10**4))]

if mode == 'exact':
    cnt = 0
    mn = None
    for n in [int(v) for v in sys.argv[2].split(',')]:
        m = n - 1
        T = cheb_table(max(m, 1))
        for (X1, X2) in PAIRS:
            R = ratios(m, X1, X2)
            gain = ch((X1 / X2)**m) - ch(R[0])
            assert gain > 0
            V0 = [ch((X1 / X2)**m)] + [Fr(n - k, n) * ch(R[k]) for k in range(1, m + 1)]
            Fn = [Fr(n - k, n) for k in range(m + 1)]
            c = [V0[k] - Fn[k] - (gain if k == 0 else 0) for k in range(m + 1)]
            p = cos_poly(c, T)
            assert p[0] > 0                 # value at t = 0 (theta = pi)
            assert sum(p) > 0               # value at t = 1 (theta = 0)
            assert sturm(p) == 0, (n, X1, X2)
            r = p[0] / (ch(R[0]) - 1)
            mn = r if mn is None else min(mn, r)
            cnt += 1
    print("exact ok: V_0 - F_n - [cosh mD - cosh L_0] > 0 for ALL theta and cosh mD > cosh L_0:", cnt, "cases, n in", sys.argv[2],
          "; smallest value at theta = pi relative to cosh L_0 - 1: %.4f; time %.1f s" % (float(mn), time.time() - t0))

if mode == 'Qj':
    M = int(sys.argv[2])
    cnt = zpi = 0
    for m in range(1, M + 1):
        n = m + 1
        T = cheb_table(max(m, 1))
        for j in range(1, m + 1):
            c = [Fr((n - k) * comb(m - k, j) * comb(m + k, j)) for k in range(m - j + 1)]
            p = cos_poly(c, T)
            assert p[0] >= 0 and sum(p) > 0
            if p[0] == 0:
                zpi += 1
            assert sturm(p) == 0, (m, j)
            cnt += 1
    print("Qj ok (EXACT): Q_j > 0 for theta in [0,pi), >= 0 at pi,", cnt, "pairs (m,j), m <=", M, "; zeros at theta = pi:", zpi, "; time %.1f s" % (time.time() - t0))

if mode == 'float':
    import numpy as np
    from math import lgamma
    rng = np.random.default_rng(int(sys.argv[2]))
    tot = 0
    print("   n   pairs   angles   min of S/(cosh L_0 - 1)   at (y2, D, theta/pi)     T_n/(n-1)^2")
    for n in [int(v) for v in sys.argv[3].split(',')]:
        m = n - 1
        lg = np.array([lgamma(i + 1) for i in range(2 * m + 2)])
        lb = lg[m] - lg[np.arange(m + 1)] - lg[m - np.arange(m + 1)]      # log C(m,b)

        def Lk(y1, y2):
            """L_k with full RELATIVE accuracy even for tiny D: h_k = sum_b W_b cosh(r_b y), r_b = m-k-2b, and
               h_k(y1)/h_k(y2) - 1 = sum W_b 2 sinh(r(y1+y2)/2) sinh(r(y1-y2)/2) / sum W_b cosh(r y2), all terms >= 0"""
            L = np.zeros(m + 1)
            for k in range(m):
                b = np.arange(m - k + 1)
                r = np.abs(m - k - 2 * b).astype(float)
                lw = lb[b] + lb[b + k]
                A, B = r * (y1 + y2) / 2, r * (y1 - y2) / 2
                lden = lw + r * y2 + np.log1p(np.exp(-2 * r * y2)) - np.log(2)
                M0 = lden.max()
                den = np.exp(lden - M0).sum()
                pos = r > 0
                lnum = lw[pos] + A[pos] + B[pos] + np.log(-np.expm1(-2 * A[pos])) + np.log(-np.expm1(-2 * B[pos])) - np.log(2)
                M1 = lnum.max()
                num = np.exp(lnum - M1).sum()
                x = np.log(num) + M1 - np.log(den) - M0           # log(ratio - 1)
                L[k] = np.logaddexp(0.0, x) if x > -30 else np.exp(x)
            return L
        ck = 1 - np.arange(m + 1) / n
        npairs = 60 if n <= 200 else (16 if n <= 700 else 6)
        ys = []
        for y2 in (0.0, 0.01, 0.3, 1.0, 2.5, 1.5 * np.log(n) - 1.0, 1.5 * np.log(n) + 1.5):
            for mD in (1e-4, 0.3, 3.0):
                ys.append((max(y2, 0.0), mD / m))
        ys = ys if n <= 700 else ys[::4]
        for _ in range(npairs):
            ys.append((float(rng.choice([0.0, 1.0])) * 10**rng.uniform(-3, 1.1), 10**rng.uniform(-4, 1.0) / rng.choice([1.0, m])))
        N = 1
        while N < 16 * n:
            N *= 2
        worst = None
        for (y2, D) in ys:
            L = Lk(y2 + D, y2)
            if not (L[0] < m * D * (1 + 1e-12)):
                print("  L_0 >= mD ?", n, y2, D, L[0], m * D)
            assert np.all(np.diff(L) < 0) or m == 0
            # phi_k/phi_0 = (sinh(L_k/2)/sinh(L_0/2))^2
            with np.errstate(divide='ignore'):
                l = L / 2 + np.log(-np.expm1(-L))
            ph = np.exp(2 * (l - l[0]))
            ph[m] = 0.0
            buf = np.zeros(N)
            buf[0] = ph[0]
            buf[1:m + 1] += ck[1:] * ph[1:]
            buf[N - m:] += (ck[1:] * ph[1:])[::-1]
            S = np.fft.fft(buf).real
            i = int(S.argmin())
            tot += N
            if worst is None or S[i] < worst[0]:
                worst = (S[i], y2, D, 2 * min(i, N - i) / N)
        Tn = m**2 + 2 * sum((-1)**k * (1 - k / n) * (m - k)**2 for k in range(1, m))
        print("%5d  %4d  %6d   %.6e   (%.4g, %.4g, %.6f)   %.6e" % (n, len(ys), N, worst[0], worst[1], worst[2], worst[3], Tn / m**2))
        assert worst[0] > 0
    print("FLOAT (double precision, FFT rounding about 1e-13): S > 0 at all", tot, "points; time %.1f s" % (time.time() - t0))
