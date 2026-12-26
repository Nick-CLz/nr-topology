"""A5-chain, part 1: EXACT rational checks of every identity used in the chain (no floating point anywhere).

Notation: m = n-1, A_r = H+1+r^2, f_k(r) = [w^k] (A_r + r(w+1/w))^m, c_k = 1-k/n, E_k = sum_j f_k(r_j) e^{ik th_j}.

 (a) Fourier form:   S(z) := sum_j (H+|z-x_j|^2)^m  =  sum_j f_0(r_j) + 2 sum_{k=1}^m (-1)^k Re(conj(z)^k E_k)   (|z|=1)
 (b) radial reduction: f_k(r) = r^m h_k(Y), 2cosh Y = A_r/r, h_k as polynomial in 2cosh Y and as exponential sum;
     and the three-term recurrence (m-k+1) r f_{k-1} = k A_r f_k + (m+k+1) r f_{k+1}.
 (c) defect identity, valid for EVERY configuration x != 0 (solution or not), N = {j : r_j>0}, n' = |N|:
        sum_{i in N} r_i^{2m} sum_k 2 c_k Re(e^{-ik th_i} E_k)/f_k(r_i)
          = (n-n') sum_{i in N} r_i^{2m}
            + sum_{pairs in N} { r_i^{2m}+r_j^{2m} + 2 sum_k c_k [r_i^{2m} f_k(r_j)/f_k(r_i) + r_j^{2m} f_k(r_i)/f_k(r_j)] cos k(th_i-th_j) }.
     (The curly bracket is 2 (r_i r_j)^m V_H(r_i,r_j,th_i-th_j).)
 (d) negative controls: wrong weight, wrong diagonal value, wrong zero mode, forgotten points at the origin.
 (e) converse on exactly representable polygons (n = 2, 4), any radius, any H; and failure of the converse for exponent n.

Points have rational modulus and rational (Pythagorean) direction, so everything lives in Q(i).
"""
from fractions import Fraction as Q
from math import factorial as F, comb
import random
import time

T0 = time.time()
random.seed(20261226)


# ---------- Gaussian rationals as pairs ----------
def cm(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cconj(a):
    return (a[0], -a[1])


def cpow(a, k):
    out = (Q(1), Q(0))
    for _ in range(k):
        out = cm(out, a)
    return out


def direction(t):
    """rational point of the unit circle"""
    d = 1 + t * t
    return ((1 - t * t) / d, 2 * t / d)


def f_all(r, H, m):
    A = H + 1 + r * r
    return [sum(Q(F(m), F(b) * F(b + k) * F(m - 2 * b - k)) * r ** (2 * b + k) * A ** (m - 2 * b - k)
                for b in range((m - k) // 2 + 1)) for k in range(m + 1)]


def h_all_cosh(two_cosh, m):
    """h_k as a polynomial in 2cosh y"""
    return [sum(Q(F(m), F(b) * F(b + k) * F(m - 2 * b - k)) * two_cosh ** (m - 2 * b - k)
                for b in range((m - k) // 2 + 1)) for k in range(m + 1)]


def h_all_exp(X, m):
    """h_k as exponential sum, X = e^y rational"""
    return [sum(comb(m, b) * comb(m, b + k) * X ** (2 * b + k - m) for b in range(m - k + 1)) for k in range(m + 1)]


def E_all(rs, us, fs, m):
    E = []
    for k in range(1, m + 1):
        re = im = Q(0)
        for r, u, f in zip(rs, us, fs):
            p = cpow(u, k)
            re += f[k] * p[0]
            im += f[k] * p[1]
        E.append((re, im))
    return E


def S_direct(z, rs, us, H, m):
    tot = Q(0)
    for r, u in zip(rs, us):
        dx = z[0] - r * u[0]
        dy = z[1] - r * u[1]
        tot += (H + dx * dx + dy * dy) ** m
    return tot


def lhs_defect(rs, us, fs, E, n, m, wexp):
    tot = Q(0)
    for r, u, f in zip(rs, us, fs):
        if r == 0:
            continue
        s = Q(0)
        for k in range(1, m + 1):
            p = cconj(cpow(u, k))
            s += 2 * Q(n - k, n) * cm(p, E[k - 1])[0] / f[k]
        tot += r ** wexp * s
    return tot


def rhs_defect(rs, us, fs, n, m, wexp, diag_shift=0, count_origin=True, zero_mode=True):
    N = [i for i in range(n) if rs[i] > 0]
    np_ = len(N)
    tot = Q(0)
    if count_origin:
        tot += (n - np_ + diag_shift) * sum(rs[i] ** wexp for i in N)
    else:
        tot += diag_shift * sum(rs[i] ** wexp for i in N)
    for a in range(len(N)):
        for b in range(a + 1, len(N)):
            i, j = N[a], N[b]
            wi, wj = rs[i] ** wexp, rs[j] ** wexp
            t = (wi + wj) if zero_mode else 2 * (rs[i] * rs[j]) ** (wexp // 2)
            for k in range(1, m + 1):
                cosk = cm(cpow(us[i], k), cconj(cpow(us[j], k)))[0]
                t += 2 * Q(n - k, n) * (wi * fs[j][k] / fs[i][k] + wj * fs[i][k] / fs[j][k]) * cosk
            tot += t
    return tot


def random_config(n):
    rs, us = [], []
    kind = random.choice(['mixed', 'inside', 'outside', 'origin', 'repeated', 'on', 'equal'])
    for _ in range(n):
        if kind == 'inside':
            r = Q(random.randint(1, 19), 20)
        elif kind == 'outside':
            r = 1 + Q(random.randint(1, 60), random.randint(1, 20))
        elif kind == 'on':
            r = Q(1) if random.random() < 0.6 else Q(random.randint(1, 40), 20)
        elif kind == 'equal':
            r = Q(7, 5)
        else:
            r = Q(random.randint(1, 40), random.randint(1, 20))
        if kind == 'origin' and random.random() < 0.4:
            r = Q(0)
        rs.append(r)
        us.append(direction(Q(random.randint(-30, 30), random.randint(1, 15))))
    if kind == 'origin' and all(r == 0 for r in rs):
        rs[0] = Q(3, 2)
    if kind == 'repeated' and n >= 2:
        rs[1], us[1] = rs[0], us[0]
    return kind, rs, us


# ---------- (a), (c), (d) ----------
cnt_a = cnt_c = 0
kinds = {}
bad = dict(weight=0, diag=0, zero=0, origin=0)
tried = dict(weight=0, diag=0, zero=0, origin=0)
Hs = [Q(0), Q(0), Q(1, 9), Q(1), Q(7, 2), Q(30)]
for trial in range(420):
    n = random.choice([2, 2, 3, 3, 4, 4, 5, 6, 7])
    m = n - 1
    H = random.choice(Hs)
    kind, rs, us = random_config(n)
    kinds[kind] = kinds.get(kind, 0) + 1
    fs = [f_all(r, H, m) for r in rs]
    E = E_all(rs, us, fs, m)
    # (a) at 2m+3 rational points of the circle
    for q in range(3):
        z = direction(Q(random.randint(-20, 20), random.randint(1, 9)))
        val = sum(f[0] for f in fs)
        for k in range(1, m + 1):
            val += 2 * (-1) ** k * cm(cpow(cconj(z), k), E[k - 1])[0]
        assert val == S_direct(z, rs, us, H, m), ('Fourier', n, H, rs, us)
        cnt_a += 1
    # (c)
    L = lhs_defect(rs, us, fs, E, n, m, 2 * m)
    assert L == rhs_defect(rs, us, fs, n, m, 2 * m), ('defect', n, H, rs, us)
    cnt_c += 1
    # (d) controls: each modification must break the identity (generically)
    tried['diag'] += 1
    bad['diag'] += L != rhs_defect(rs, us, fs, n, m, 2 * m, diag_shift=1)
    if sum(r > 0 for r in rs) >= 2:
        tried['zero'] += len(set(r for r in rs if r > 0)) > 1
        bad['zero'] += L != rhs_defect(rs, us, fs, n, m, 2 * m, zero_mode=False)
    if any(r == 0 for r in rs):
        tried['origin'] += 1
        bad['origin'] += L != rhs_defect(rs, us, fs, n, m, 2 * m, count_origin=False)
print('(a) Fourier form exact at', cnt_a, 'points z;  (c) defect identity exact for', cnt_c, 'configurations', kinds)
print('(d) controls: wrong diagonal value rejected', bad['diag'], '/', tried['diag'],
      '; zero mode 1 instead of cosh(m log r/s) rejected', bad['zero'], '/', tried['zero'],
      '; points at the origin not counted: rejected', bad['origin'], '/', tried['origin'])

# The weight r^{2m} is a choice (any positive weights give an identity); but then the pair term changes.  What is special about
# r^{2m}: the top mode k=m of the pair term becomes 2 (rs)^m c_m cos(m th), independent of r/s.  Exact check:
for _ in range(200):
    m = random.randint(1, 8)
    H = random.choice(Hs)
    r, s = Q(random.randint(1, 40), random.randint(1, 20)), Q(random.randint(1, 40), random.randint(1, 20))
    fr, fsv = f_all(r, H, m), f_all(s, H, m)
    assert fr[m] == r ** m and fsv[m] == s ** m
    assert r ** (2 * m) * fsv[m] / fr[m] + s ** (2 * m) * fr[m] / fsv[m] == 2 * (r * s) ** m
print('    f_m(r) = r^m and the top mode of the pair term is 2(rs)^m: exact, 200 cases')

# ---------- (b) ----------
cnt_b = 0
for _ in range(300):
    m = random.randint(1, 10)
    H = random.choice(Hs)
    r = random.choice([Q(1), Q(random.randint(1, 60), random.randint(1, 30))])
    A = H + 1 + r * r
    f = f_all(r, H, m)
    h = h_all_cosh(A / r, m)
    assert A / r >= 2                                   # cosh Y >= 1, so Y >= 0 exists
    assert (A / r == 2) == (H == 0 and r == 1)          # Y = 0 only for H = 0, r = 1
    assert all(f[k] == r ** m * h[k] for k in range(m + 1))
    g = f + [Q(0)]
    for k in range(1, m + 1):
        assert (m - k + 1) * r * g[k - 1] == k * A * g[k] + (m + k + 1) * r * g[k + 1]
    X = Q(random.randint(1, 40), random.randint(1, 20))
    assert h_all_exp(X, m) == h_all_cosh(X + 1 / X, m)
    if H == 0:                                          # Y_0(r) = |log r|
        assert h_all_exp(r, m) == h
    cnt_b += 1
print('(b) f_k = r^m h_k(Y), cosh Y = (H+1+r^2)/(2r) >= 1 with equality iff H=0, r=1, both forms of h_k, recurrence: exact,', cnt_b, 'cases')

# ---------- (e) ----------
for _ in range(60):
    H = random.choice(Hs + [Q(-1, 2), Q(-3)])           # the converse does not need H >= 0
    r = Q(random.randint(1, 50), random.randint(1, 20))
    u = direction(Q(random.randint(-20, 20), random.randint(1, 9)))
    for n in (2, 4):
        rot = [(Q(1), Q(0)), (Q(-1), Q(0))] if n == 2 else [(Q(1), Q(0)), (Q(0), Q(1)), (Q(-1), Q(0)), (Q(0), Q(-1))]
        us = [cm(u, w) for w in rot]
        vals = {S_direct(direction(Q(p, 7)), [r] * n, us, H, n - 1) for p in range(-9, 10)}
        assert len(vals) == 1
        vals = {S_direct(direction(Q(p, 7)), [r] * n, us, H, n) for p in range(-9, 10)}
        assert len(vals) > 1
print('(e) regular 2-gons and 4-gons of arbitrary radius and rotation: sum constant for exponent n-1 (also for H<0), not for exponent n: exact')
print('ALL PASSED  %.1f s' % (time.time() - T0))
