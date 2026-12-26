#!/usr/bin/env python3
"""A7-literature-recheck, script 4.   Does the Khandhawit-Nikolov method also give Theorem thm:kernel (and with it
Theorem thm:fourier) for REAL p >= m = n-1, where only the frequencies 0..m occur?   (Question: is thm:fourier out of
reach of the published method?  Answer proved by hand in the report: no.)

Hand proof uses: p^2-k^2 = (p^2-m^2) + x_k with x_k = m^2-k^2 >= 0, the integral equation
    b_k(y) = int_y^oo (sinh y/sinh t)^{2p} (p^2-k^2+b_k(t)^2) dt,
the bound 0 <= b_k <= p-k for real p >= k, which follows from
    d/dz 2F1(-p,k-p;k+1;z) = p(p-k)/(k+1) (1-z)^{2p} 2F1(k+1+p,1+p;k+2;z) >= 0,
and Lemma 3 of Khandhawit-Nikolov with the integer m in place of p.

NUMERICAL checks here (digits stated): the derivative formula, the bounds, the integral equation, the signs of the Taylor
coefficients of b and of L in x = m^2-nu (these are the limits of the iterates; computed by power series arithmetic in x,
no numerical differentiation), and positivity of the kernel.
"""
import random
import mpmath as mp

random.seed(11)


# ------------------------------------------------------------------ own evaluation of the series, no library hypergeometrics
def F21(a, b, c, z):
    s = t = mp.mpf(1)
    i = 0
    eps = mp.mpf(10) ** (-mp.mp.dps - 5)
    while True:
        t = t * (a + i) * (b + i) / ((c + i) * (i + 1)) * z
        s += t
        i += 1
        if t == 0 or (abs(t) < eps * abs(s) and i > abs(a) + abs(b) + 2):
            return s


def u(p, ka, y):
    return mp.exp((p - ka) * y) * F21(-p, ka - p, ka + 1, mp.exp(-2 * y))


def b(p, ka, y):
    z = mp.exp(-2 * y)
    dF = p * (p - ka) / (ka + 1) * F21(1 - p, ka + 1 - p, ka + 2, z)
    return (p - ka) - 2 * z * dF / F21(-p, ka - p, ka + 1, z)


# ------------------------------------------------------------------ truncated power series in one variable, order J
J = 14


def smul(A, B):
    return [mp.fsum(A[i] * B[j - i] for i in range(j + 1)) for j in range(J + 1)]


def sdiv(A, B):
    C = []
    for j in range(J + 1):
        C.append((A[j] - mp.fsum(C[i] * B[j - i] for i in range(j))) / B[0])
    return C


def ssqrt(A):
    C = [mp.sqrt(A[0])]
    for j in range(1, J + 1):
        C.append((A[j] - mp.fsum(C[i] * C[j - i] for i in range(1, j))) / (2 * C[0]))
    return C


def slog(A):
    C = [mp.log(A[0])]
    for j in range(1, J + 1):
        C.append((A[j] - mp.fsum(i * C[i] * A[j - i] for i in range(1, j)) / j) / A[0])
    return C


def const(v):
    return [mp.mpf(v)] + [mp.mpf(0)] * J


def shift(A, v):
    return [A[0] + v] + A[1:]


def series_F(p, K, y):
    """F = 2F1(-p,K-p;K+1;z) and z dF/dz, z = e^{-2y}, where K = kappa(x) is a power series."""
    z = mp.exp(-2 * y)
    tt = const(1)
    S, S1 = const(1), const(0)
    i = 0
    eps = mp.mpf(10) ** (-mp.mp.dps)
    while True:
        tt = smul(tt, shift(K, i - p))
        tt = sdiv(tt, shift(K, i + 1))
        fac = (i - p) / mp.mpf(i + 1) * z
        tt = [q * fac for q in tt]
        i += 1
        S = [q + w for q, w in zip(S, tt)]
        S1 = [q + i * w for q, w in zip(S1, tt)]
        if i > 2 * p + 5 and max(abs(q) for q in tt) * i < eps:
            return S, S1


# 1. derivative formula and bounds
mp.mp.dps = 40
e1 = mp.mpf(0)
viol = 0
for _ in range(400):
    ka = mp.mpf(random.choice([0, 0, .3, 1, 2, 3.5, 6]))
    p = ka + mp.mpf(random.choice([0, .01, .4, 1, 2.7, 9.3])) + (1 if ka == 0 else 0)
    y = mp.mpf(random.choice([.1, .5, 1.3, 3]))
    z = mp.exp(-2 * y)
    d1 = p * (p - ka) / (ka + 1) * F21(1 - p, ka + 1 - p, ka + 2, z)
    d2 = p * (p - ka) / (ka + 1) * (1 - z) ** (2 * p) * F21(ka + 1 + p, 1 + p, ka + 2, z)
    e1 = max(e1, abs(d1 - d2) / (1 + abs(d1)))
    B = b(p, ka, y)
    viol += not (-mp.mpf(10) ** -30 <= B <= p - ka + mp.mpf(10) ** -30)
print("[1] Euler form of the derivative, 400 points, 40 digits: largest error", mp.nstr(e1, 3),
      "| violations of 0 <= b <= p-kappa for real p:", viol, flush=True)

# 2. integral equation for real p
mp.mp.dps = 20
e2 = mp.mpf(0)
for (p, k, y) in [(2.5, 0, .4), (2.5, 2, .4), (4.3, 1, 1.1), (7.9, 3, .3), (1.2, 1, .8)]:
    p, y = mp.mpf(p), mp.mpf(y)
    I = mp.quad(lambda s: (mp.sinh(y) / mp.sinh(s)) ** (2 * p) * (p * p - k * k + b(p, mp.mpf(k), s) ** 2), [y, y + .5, y + 1.5, y + 4, y + 30])
    e2 = max(e2, abs(I - b(p, mp.mpf(k), y)))
print("[2] integral equation, 5 parameter sets, 20 digits: largest deviation", mp.nstr(e2, 3), flush=True)

# 3. Taylor coefficients in x = m^2 - nu at nu = m^2  (nonnegative, because the iterates have nonnegative coefficients)
mp.mp.dps = 120
neg = tot = 0
small = mp.inf
for (m, p) in [(1, 1), (1, 1.5), (2, 2), (2, 2.7), (3, 3.1), (4, 4.5), (6, 6.25), (6, 11.3), (9, 9.9)]:
    m, p = mp.mpf(m), mp.mpf(p)
    K = ssqrt([m * m, mp.mpf(-1)] + [mp.mpf(0)] * (J - 1))              # kappa = sqrt(m^2 - x)
    for (y1, y2) in [(.6, .3), (2, .4)]:
        y1, y2 = mp.mpf(y1), mp.mpf(y2)
        S1, dS1 = series_F(p, K, y1)
        S2, dS2 = series_F(p, K, y2)
        mK = [-q for q in K]
        q = sdiv(dS2, S2)
        bser = [shift(mK, p)[i] - 2 * q[i] for i in range(J + 1)]        # b = p - kappa - 2 z F'/F
        l1, l2 = slog(S1), slog(S2)
        Lser = [(y1 - y2) * shift(mK, p)[i] + l1[i] - l2[i] for i in range(J + 1)]
        for ser in (bser, Lser):
            for i, v in enumerate(ser):
                if p == m and i == 0:                                    # b(y;p^2) = 0 exactly
                    neg += abs(v) > mp.mpf(10) ** -100
                else:
                    neg += v <= 0
                    small = min(small, v * m ** (2 * i))
                tot += 1
print(f"[3] Taylor coefficients of b and L in x = m^2-nu, orders 0..{J}, 120 digits: {tot} numbers, not positive: {neg}, "
      f"smallest scaled value {mp.nstr(small, 4)}", flush=True)

# 4. kernel positivity for real p >= m  (Theorem thm:kernel)
mp.mp.dps = 40
vmin = mp.inf
cnt = 0
for _ in range(220):
    m = random.choice([1, 2, 3, 5, 8, 13])
    p = mp.mpf(m) + mp.mpf(random.choice([0, .001, .3, .5, 1.5, 7.7]))
    y2 = mp.mpf(random.choice([.1, .4, 1.5]))
    y1 = y2 + mp.mpf(random.choice([1e-4, .02, .3, 1.2]))
    n = m + 1
    Lk = [mp.log(u(p, mp.mpf(k), y1) / u(p, mp.mpf(k), y2)) for k in range(m + 1)]
    ch = [mp.cosh(q) for q in Lk]
    chp = mp.cosh(p * (y1 - y2))
    for th in [mp.pi * q / 12 for q in range(13)] + [2 * mp.pi * q / n for q in range(1, n)]:
        fej = (mp.sin(n * th / 2) / mp.sin(th / 2)) ** 2 / n if th != 0 else mp.mpf(n)
        V = chp + 2 * mp.fsum((1 - mp.mpf(k) / n) * ch[k] * mp.cos(k * th) for k in range(1, m + 1))
        vmin = min(vmin, (V - (fej + chp - ch[0])) / (chp - 1))
        cnt += 1
print(f"[4] (V - lower bound of thm:kernel)/(cosh pD - 1) at {cnt} points, real p >= m, 40 digits: minimum {mp.nstr(vmin, 4)}",
      flush=True)
ok = e1 < mp.mpf(10) ** -30 and viol == 0 and e2 < mp.mpf(10) ** -12 and neg == 0 and vmin > -mp.mpf(10) ** -25
print("RESULT:", "PASS - the Khandhawit-Nikolov method covers real p >= n-1 with frequencies 0..n-1" if ok else "FAIL")
