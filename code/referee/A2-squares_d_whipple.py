# A2-squares, part (d) of Step 3 of notes/PROOF-all-n.md, and Whipple's 4F3 transformation. EXACT rational arithmetic only.
# Statement (W):  if a+b+c-n+1 = d+e+f then
#   4F3(-n,a,b,c; d,e,f; 1) = (e-a)_n (f-a)_n/((e)_n (f)_n) * 4F3(-n,a,d-b,d-c; d, a+1-n-e, a+1-n-f; 1).
# Division free form (W'), needs only (d)_n != 0:
#   sum_s (-n)_s (a)_s (b)_s (c)_s /((d)_s s!) (e+s)_{n-s} (f+s)_{n-s}
#     = sum_s (-n)_s (a)_s (d-b)_s (d-c)_s /((d)_s s!) (e-a)_{n-s} (f-a)_{n-s}.
#  d1  (W) at random rational parameters; controls: unbalanced parameters / perturbed prefactor fail
#  d2  (W') at random parameters AND at parameters where (W) is 0/0 or has poles (e,f,e-a,f-a integers <= 0)
#  d3  the Euler-identity proof: both products of 2F1's have the same x^n coefficient, and that coefficient is (W')
#  d4  the second use: Phi_1 (direct sum) = prefactor * Psi, for M>=2, lambda>=1 incl. lambda=1, odd integers, lambda near 1
#  d5  where a denominator can vanish: list all (lambda,M,s); only lambda=1, s=M (a 0/0 that the truncation removes)
#  d6  signs of every Pochhammer factor in Psi for s<=M-2, and what goes wrong for s=M-1,M or M=0,1
#  d7  division free version of (d): Phi_1 (e)_M (f)_M = sum_{s<=M-2} (nonneg)*((lam-1)/2)_{M-s}(-1/2)_{M-s}; no exception at lambda=1
#  d8  lambda=1 independently: Phi_1 is a balanced 3F2 summed by Pfaff-Saalschuetz, value 0 for M>=2; T_N is the Fejer kernel
import importlib.util
import os
import random
import time
from fractions import Fraction as F

_p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'A2-squares_lib.py')
_s = importlib.util.spec_from_file_location('a2lib', _p)
L = importlib.util.module_from_spec(_s)
_s.loader.exec_module(L)
rf, fact, binom, padd, pmul, pad, peq = L.rf, L.fact, L.binom, L.padd, L.pmul, L.pad, L.peq
H = F(1, 2)
t0 = time.time()
rnd = random.Random(20261226)


def rr(lo=-6, hi=9, dmax=7):
    return F(rnd.randint(lo * 5, hi * 5), rnd.randint(1, dmax))


def lhsW(n, a, b, c, d, e, f):
    return L.hyp1([F(-n), a, b, c], [d, e, f], n)


def rhsW(n, a, b, c, d, e, f):
    return rf(e - a, n) * rf(f - a, n) / (rf(e, n) * rf(f, n)) * L.hyp1([F(-n), a, d - b, d - c], [d, a + 1 - n - e, a + 1 - n - f], n)


def lhsWp(n, a, b, c, d, e, f):
    return sum((rf(F(-n), s) * rf(a, s) * rf(b, s) * rf(c, s) / (rf(d, s) * fact(s)) * rf(e + s, n - s) * rf(f + s, n - s) for s in range(n + 1)), F(0))


def rhsWp(n, a, b, c, d, e, f):
    return sum((rf(F(-n), s) * rf(a, s) * rf(d - b, s) * rf(d - c, s) / (rf(d, s) * fact(s)) * rf(e - a, n - s) * rf(f - a, n - s) for s in range(n + 1)), F(0))


# d1
cnt = skipped = 0
ctrl = [0, 0, 0]
while cnt < 1500:
    n = rnd.randint(0, 9)
    a, b, c, d, e = [rr() for _ in range(5)]
    f = a + b + c - n + 1 - d - e
    try:
        x, y = lhsW(n, a, b, c, d, e, f), rhsW(n, a, b, c, d, e, f)
    except ZeroDivisionError:
        skipped += 1
        continue
    assert x == y, (n, a, b, c, d, e, f)
    cnt += 1
    if n >= 2:
        try:
            if lhsW(n, a, b, c, d, e, f + 1) != rhsW(n, a, b, c, d, e, f + 1):
                ctrl[0] += 1
            ctrl[1] += 1
            z = rf(e - a, n) * rf(f - a, n) / (rf(e, n) * rf(f, n)) * L.hyp1([F(-n), a, d - b, d - c], [d, a + 1 - n - e, a - n - f], n)
            ctrl[2] += z != x
        except ZeroDivisionError:
            pass
print('d1  (W): %d random balanced parameter sets, n<=9, all equal (%d sets skipped: zero denominator); control unbalanced: %d of %d differ; shifted lower parameter: %d differ  %.1fs' % (cnt, skipped, ctrl[0], ctrl[1], ctrl[2], time.time() - t0))

# d2
cnt = deg = 0
while cnt < 3000:
    n = rnd.randint(0, 9)
    a, b, c, d, e = [rr() for _ in range(5)]
    mode = rnd.randint(0, 5)
    if mode == 1:
        e = F(-rnd.randint(0, n + 2))
    elif mode == 2:
        e = a - rnd.randint(-2, n + 2)
    elif mode == 3:
        e = a
    elif mode == 4:                       # force f-a integer
        c = d + e - b + n - 1 + F(rnd.randint(-n - 2, 3))
    elif mode == 5:
        c = d + e - a - b + n - 1 - F(rnd.randint(0, n + 2))
    if rf(d, n) == 0:
        continue
    f = a + b + c - n + 1 - d - e
    x, y = lhsWp(n, a, b, c, d, e, f), rhsWp(n, a, b, c, d, e, f)
    assert x == y, (n, a, b, c, d, e, f)
    try:
        u, v = lhsW(n, a, b, c, d, e, f), rhsW(n, a, b, c, d, e, f)
        assert u == v and u * rf(e, n) * rf(f, n) == x
    except ZeroDivisionError:
        deg += 1
    cnt += 1
print("d2  (W'): %d sets, of which %d have a vanishing denominator in (W); all equal  %.1fs" % (cnt, deg, time.time() - t0))

# d3  Euler: 2F1(al,be;ga;x) 2F1(al',be';ga';x) = 2F1(ga-al,ga-be;ga;x) 2F1(ga'-al',ga'-be';ga';x) if (ga-al-be)+(ga'-al'-be')=0


def cf(al, be, ga, s):
    return rf(al, s) * rf(be, s) / (rf(ga, s) * fact(s))


cnt = 0
while cnt < 400:
    n = rnd.randint(0, 8)
    a, b, c, d, e = [rr() for _ in range(5)]
    f = a + b + c - n + 1 - d - e
    al, be, ga = b, c, d
    alp, bep, gap = 1 - e - n, 1 - f - n, 1 - a - n
    assert (ga - al - be) + (gap - alp - bep) == 0
    assert (gap - alp, gap - bep) == (e - a, f - a)
    if rf(ga, n) == 0 or rf(gap, n) == 0:
        continue
    for nn in range(n + 1):
        c1 = sum((cf(al, be, ga, s) * cf(alp, bep, gap, nn - s) for s in range(nn + 1)), F(0))
        c2 = sum((cf(ga - al, ga - be, ga, s) * cf(gap - alp, gap - bep, gap, nn - s) for s in range(nn + 1)), F(0))
        assert c1 == c2
    w = rf(gap, n) * fact(n)
    assert c1 * w == lhsWp(n, a, b, c, d, e, f) and c2 * w == rhsWp(n, a, b, c, d, e, f)
    cnt += 1
print("d3  Euler-identity proof: %d sets; x^n coefficient times (1-a-n)_n n! is exactly (W')  %.1fs" % (cnt, time.time() - t0))

# d4-d7
lams = [F(1), F(3), F(5), F(7), F(9), F(11), F(2), F(4), F(6), F(3, 2), F(4, 3), F(1001, 1000), F(10 ** 9 + 1, 10 ** 9), F(22, 7), F(101, 3), F(60)]
cnt = zero_den = 0
vanish = set()
for lam in lams:
    for M in range(0, 13):
        for i in range(0, 11):
            N = M + i
            if N == 0:
                continue
            a, d = lam / 2 + 1 + i, lam + 2 * i + 2
            b, c = N + lam + i, lam + 1 + i
            e, f = lam + H + i, (lam + 1) / 2 + i
            assert a + b + c - M + 1 == d + e + f
            assert (d - b, d - c, e - a, f - a) == (2 - M, i + 1, (lam - 1) / 2, -H)
            assert (a + 1 - M - e, a + 1 - M - f) == ((3 - lam) / 2 - M, F(3, 2) - M)
            Phi1 = L.hyp1([F(-M), a, b, c], [d, e, f], M)
            # d5: scan for vanishing denominators of the right side for s=0..M
            for s in range(0, M + 1):
                assert rf(d, s) > 0 and rf(F(3, 2) - M, s) != 0
                if rf((3 - lam) / 2 - M, s) == 0:
                    vanish.add((lam, s - M))
                    assert rf(F(2 - M), s) == 0 or M < 2
            if M >= 2:
                Psi = F(0)
                for s in range(0, M - 1):
                    f1, f2, f3, f4 = rf(F(-M), s), rf(F(2 - M), s), rf(F(3, 2) - M, s), rf((3 - lam) / 2 - M, s)
                    for v in (f1, f2, f3, f4):
                        assert v * (-1) ** s > 0                                              # d6: strict sign (-1)^s
                    term = f1 * f2 * rf(F(i + 1), s) * rf(a, s) / (rf(d, s) * f3 * f4 * fact(s))
                    assert term > 0
                    Psi += term
                assert rf(F(2 - M), M - 1) == 0 and rf(F(2 - M), M) == 0
                pre = rf((lam - 1) / 2, M) * rf(-H, M) / (rf(e, M) * rf(f, M))
                assert Phi1 == pre * Psi, (lam, M, i)
                assert rf(-H, M) < 0 and rf((lam - 1) / 2, M) >= 0 and (rf((lam - 1) / 2, M) == 0) == (lam == 1)
                assert Phi1 <= 0
                # d7
                sm = F(0)
                for s in range(0, M - 1):
                    w = rf(F(-M), s) * rf(F(2 - M), s) * rf(F(i + 1), s) * rf(a, s) / (rf(d, s) * fact(s))
                    assert w > 0
                    x = rf((lam - 1) / 2, M - s) * rf(-H, M - s)
                    assert x <= 0
                    sm += w * x
                assert sm == Phi1 * rf(e, M) * rf(f, M)
                # the untruncated version, whenever it is defined
                try:
                    full = L.hyp1([F(-M), a, F(2 - M), F(i + 1)], [d, (3 - lam) / 2 - M, F(3, 2) - M], M)
                    assert full == Psi
                except ZeroDivisionError:
                    zero_den += 1
                    assert lam == 1
                cnt += 1
            elif M == 1:
                # (d) is NOT available for M=1: the truncated sum would be empty; the full 4F3 is right unless lambda=1
                if lam != 1:
                    full = L.hyp1([F(-1), a, F(1), F(i + 1)], [d, (3 - lam) / 2 - 1, H], 1)
                    assert Phi1 == (lam - 1) / 2 * (-H) / (e * f) * full
            else:
                assert Phi1 == 1
print('d4/d6/d7  second use of Whipple: %d triples (lambda,M,i), 2<=M<=12, i<=10: Phi_1 = prefactor*Psi, all signs strict as claimed, division free form equal  %.1fs' % (cnt, time.time() - t0))
print('d5  vanishing denominators ((3-lambda)/2-M)_s, s<=M, found only at (lambda, s-M) in', sorted((str(a), b) for a, b in vanish), '; literal 4F3 undefined in', zero_den, 'triples, all with lambda=1')
# symbolic reason: (3-lambda)/2-M+r=0 with 0<=r<=M-1 iff lambda=3-2(M-r) in {1,-1,-3,...}
for M in range(1, 40):
    assert [3 - 2 * (M - r) for r in range(M) if 3 - 2 * (M - r) >= 1] == [1]

# d8
for M in range(0, 15):
    for i in range(0, 12):
        N = M + i
        # lambda=1: 4F3(-M,N+1+i,2+i,3/2+i;3/2+i,1+i,2i+3;1) = 3F2(-M,M+2i+1,i+2;i+1,2i+3;1)
        v = L.hyp1([F(-M), F(M + 2 * i + 1), F(i + 2)], [F(i + 1), F(2 * i + 3)], M)
        w = L.hyp1([F(-M), F(N + 1 + i), F(2 + i), F(3, 2) + i], [F(3, 2) + i, F(1 + i), F(2 * i + 3)], M)
        assert v == w
        # Pfaff-Saalschuetz: (c-a)_M (c-b)_M/((c)_M (c-a-b)_M), c=i+1,a=M+2i+1,b=i+2
        assert (i + 1) + (2 * i + 3) == -M + (M + 2 * i + 1) + (i + 2) + 1
        ps = rf(F(i + 1 - (M + 2 * i + 1)), M) * rf(F(-1), M) / (rf(F(i + 1), M) * rf(F(i + 1 - (M + 2 * i + 1) - (i + 2)), M))
        assert v == ps
        assert (v == 0) == (M >= 2)
for N in range(1, 13):
    fej = [F(0)]
    for k in range(N + 1):
        fej = padd(fej, L.cos_k(k), F(N + 1 - k) * (1 if k == 0 else 2))
    assert peq(fej, L.T_poly(N, F(1)))
    sq, v1 = L.geg_sq_normalised(N, F(1))
    assert v1 == N + 1 and peq(fej, [(N + 1) * (N + 1) * v for v in sq])      # F_{N+1} = (sin((N+1)x)/sin x)^2, x=theta/2
print('d8  lambda=1: Phi_1=0 for M>=2 by Pfaff-Saalschuetz; T_N = Fejer kernel = single square  OK')
print('ALL OK  %.1fs' % (time.time() - t0))
