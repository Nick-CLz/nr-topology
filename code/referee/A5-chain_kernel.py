"""A5-chain, part 3: EXACT rational test of the pair-kernel bound used in the chain, in every radial regime.

For H >= 0, r, s > 0, theta real put  P := 2 (rs)^m V_H(r,s,theta)
      = r^{2m} + s^{2m} + 2 sum_{k=1}^m c_k [ r^{2m} f_k(s)/f_k(r) + s^{2m} f_k(r)/f_k(s) ] cos k theta .
Claimed (referee/A5-chain.md, Lemma 2, formula (8)):
      P  >=  2 (rs)^m F_n(theta) + (f_0(r)-f_0(s)) (r^{2m}/f_0(r) - s^{2m}/f_0(s)),
both summands >= 0, the second one > 0 for r != s.  Also the transfer identity of the paper is tested in the exact form
      cosh(Y(r)-Y(s)) <= cosh log(r/s)   <=>   H (r^2-s^2)^2 >= 0 .

All quantities are rational for rational H, r, s, cos theta; no rounding anywhere.
Usage: python3 A5-chain_kernel.py [small|large|negH]
"""
from fractions import Fraction as Q
from math import factorial as F, cos, pi
import sys
import time

T0 = time.time()
mode = sys.argv[1] if len(sys.argv) > 1 else 'small'


def f_all(r, H, m):
    """recurrence (m-k+1) r f_{k-1} = k A f_k + (m+k+1) r f_{k+1} (checked in A5-chain_identity.py), all terms positive"""
    A = H + 1 + r * r
    g = [Q(0)] * (m + 2)
    g[m] = r ** m
    for k in range(m, 0, -1):
        g[k - 1] = (k * A * g[k] + (m + k + 1) * r * g[k + 1]) / ((m - k + 1) * r)
    return g[:m + 1]


def angles(n, base):
    out = [Q(p, base) for p in range(-base, base + 1)]
    for l in range(1, n // 2 + 1):                      # rational cosines very near the Fejer zeros
        z = Q(round(cos(2 * pi * l / n) * 10**7), 10**7)
        out += [z, min(Q(1), z + Q(1, 1000)), max(Q(-1), z - Q(1, 1000))]
    return out


def region(r, s, H):
    a = 'in' if r < 1 else ('on' if r == 1 else 'out')
    b = 'in' if s < 1 else ('on' if s == 1 else 'out')
    tag = '-'.join(sorted([a, b]))
    if r * s == H + 1:
        tag += ' [rs=H+1]'
    return tag


if mode == 'negH':
    # Remark: for -1 < H < 0 the Lipschitz inequality FAILS (the identity gives the opposite sign), but the f_0-form of the bound
    # still holds for radii with H + (1-r)^2 >= 0, i.e. whenever Y(r) is real.
    cnt = lipfail = 0
    for n in (2, 3, 4, 5, 7, 9):
        m = n - 1
        c = [Q(n - k, n) for k in range(n)]
        for H in (Q(-1, 100), Q(-1, 4), Q(-1, 2), Q(-9, 10), Q(-99, 100)):
            radii = [r for r in [Q(1, 200), Q(1, 50), Q(1, 21), Q(1, 10), Q(1, 4), Q(1, 2), Q(9, 10), Q(11, 10), Q(3, 2), Q(7, 4), Q(39, 20), Q(2), Q(5, 2), Q(3), Q(10), Q(200)]
                     if H + (1 - r) ** 2 >= 0]
            for r in radii:
                for s in radii:
                    if s >= r:
                        continue
                    fr, fs = f_all(r, H, m), f_all(s, H, m)
                    R, S = r ** (2 * m), s ** (2 * m)
                    br = (fr[0] - fs[0]) * (R / fr[0] - S / fs[0])
                    assert br > 0
                    A, B, ct = (H + 1 + r * r) / (2 * r), (H + 1 + s * s) / (2 * s), (r / s + s / r) / 2
                    # cosh(Y-Y') > cosh t  <=>  AB - ct > sinh sinh'  (both sides compared exactly through squares)
                    lipfail += (A * B - ct > 0 and (A * B - ct) ** 2 > (A * A - 1) * (B * B - 1))
                    for p in range(-12, 13):
                        x = Q(p, 12)
                        T = [Q(1), x]
                        for k in range(2, m + 1):
                            T.append(2 * x * T[-1] - T[-2])
                        Fn = 1 + 2 * sum(c[k] * T[k] for k in range(1, m + 1))
                        P = R + S + 2 * sum(c[k] * (R * fs[k] / fr[k] + S * fr[k] / fs[k]) * T[k] for k in range(1, m + 1))
                        assert P >= 2 * (r * s) ** m * Fn + br > 0
                        cnt += 1
    print('mode negH: bound P >= 2(rs)^m F_n + bracket > 0 exact in %d cases with -1 < H < 0 and real Y; Lipschitz inequality violated for %d combinations (n,H,r,s)' % (cnt, lipfail))
    print('ALL PASSED  %.1f s' % (time.time() - T0))
    sys.exit()

if mode == 'small':
    ns = [2, 3, 4, 5, 6, 7, 8, 10, 12]
    radii = [Q(1, 1000), Q(1, 10), Q(1, 2), Q(4, 5), Q(99, 100), Q(1), Q(101, 100), Q(5, 4), Q(2), Q(7), Q(1000)]
    Hs = [Q(0), Q(1, 1000), Q(1, 3), Q(3), Q(50)]
    base = 10
else:
    ns = [19, 25, 40]
    radii = [Q(1, 2), Q(1), Q(6, 5), Q(3), Q(50)]
    Hs = [Q(0), Q(1, 3)]
    base = 6

stat = {}
total = 0
worst_gap = None
for n in ns:
    m = n - 1
    c = [Q(n - k, n) for k in range(n)]
    angs = angles(n, base)
    cheb = []
    for x in angs:
        T = [Q(1), x]
        for k in range(2, m + 1):
            T.append(2 * x * T[-1] - T[-2])
        cheb.append(T)
    fejer = [1 + 2 * sum(c[k] * T[k] for k in range(1, m + 1)) for T in cheb]
    assert min(fejer) >= 0
    for H in Hs:
        pairs = set()
        for i, r in enumerate(radii):
            for s in radii[:i + 1]:
                pairs.add((r, s))
            pairs.add((r, (H + 1) / r))                 # equal mapped radii Y(r) = Y(s)
            pairs.add((r, r * Q(1001, 1000)))           # near the diagonal
            pairs.add((r, r * Q(10**6 + 1, 10**6)))
        for r, s in pairs:
            fr, fs = f_all(r, H, m), f_all(s, H, m)
            R, S = r ** (2 * m), s ** (2 * m)
            co = [None] + [c[k] * (R * fs[k] / fr[k] + S * fr[k] / fs[k]) for k in range(1, m + 1)]
            br = (fr[0] - fs[0]) * (R / fr[0] - S / fs[0])
            assert br >= 0 and (br > 0) == (r != s)
            # Lipschitz inequality in exact form: sinh^2 sinh'^2 - (cosh cosh' - cosh t)^2 = H sinh^2 t
            A, B, ct = (H + 1 + r * r) / (2 * r), (H + 1 + s * s) / (2 * s), (r / s + s / r) / 2
            assert (A * A - 1) * (B * B - 1) - (A * B - ct) ** 2 == H * (ct * ct - 1)
            key = region(r, s, H)
            for T, Fn in zip(cheb, fejer):
                P = R + S + 2 * sum(co[k] * T[k] for k in range(1, m + 1))
                LB = 2 * (r * s) ** m * Fn + br
                assert P >= LB, ('BOUND FAILS', n, H, r, s, T[1])
                if r != s:
                    assert P > 0
                    rel = P / (R + S)
                    if n > 2 and r * s != H + 1:
                        g = (P - LB) / br
                        if worst_gap is None or g < worst_gap[0]:
                            worst_gap = (g, n, H, r, s, T[1])
                else:
                    assert P == LB
                    rel = P / (R + S)
                d = stat.setdefault(key, [0, None])
                d[0] += 1
                if r != s and (d[1] is None or rel < d[1]):
                    d[1] = rel
                total += 1
print('mode', mode, ' n in', ns, ' exact evaluations:', total)
for k in sorted(stat):
    print('   %-22s %8d   min P/(r^2m+s^2m) over r != s: %s' % (k, stat[k][0], 'n/a' if stat[k][1] is None else '%.3e' % float(stat[k][1])))
g = worst_gap
print('   smallest (P - lower bound)/(bracket), n>2, Y(r) != Y(s): %.3e at n=%d H=%s r=%s s=%s cos=%s' % (float(g[0]), g[1], g[2], g[3], g[4], g[5]))

if mode == 'small':
    # equality case at exact Fejer zeros with rational cosine: n = 2 (pi), 3 (2pi/3), 4 (pi/2, pi), 6 (pi/3, 2pi/3, pi)
    for n, xs in {2: [Q(-1)], 3: [Q(-1, 2)], 4: [Q(0), Q(-1)], 6: [Q(1, 2), Q(-1, 2), Q(-1)]}.items():
        m = n - 1
        for x in xs:
            T = [Q(1), x]
            for k in range(2, m + 1):
                T.append(2 * x * T[-1] - T[-2])
            assert 1 + 2 * sum(Q(n - k, n) * T[k] for k in range(1, m + 1)) == 0
            for H in Hs:
                for r in radii:
                    fr = f_all(r, H, m)
                    for s in radii + [(H + 1) / r]:
                        fs = f_all(s, H, m)
                        P = r ** (2 * m) + s ** (2 * m) + 2 * sum(
                            Q(n - k, n) * (r ** (2 * m) * fs[k] / fr[k] + s ** (2 * m) * fr[k] / fs[k]) * T[k] for k in range(1, m + 1))
                        assert (P == 0) == (r == s) and P >= 0
    print('   exact Fejer zeros (n=2,3,4,6): P = 0 iff r = s, for all tested H, r, s')
print('ALL PASSED  %.1f s' % (time.time() - T0))
