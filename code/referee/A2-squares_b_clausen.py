# A2-squares, part (b) of Step 3 of notes/PROOF-all-n.md. EXACT arithmetic only.
#  b1  [C_i^{(mu)}(x)/C_i^{(mu)}(1)]^2 = 3F2(-i,i+2mu,mu;2mu,mu+1/2;1-x^2), i even AND odd, rational mu and symbolic mu
#  b2  C_i^{(mu)}(1) = (2mu)_i/i!  (= q_i for mu=(lambda+1)/2)
#  b3  the two ingredients separately as power series in z=1-x^2:
#        C_i(x)/C_i(1) = 2F1(-i/2,i/2+mu;mu+1/2;z)  (terminating iff i even; for i odd it is sqrt(1-z)*polynomial)
#        (2F1)^2 = 3F2 (Clausen) through order z^K, in particular the 3F2 terminates for odd i as well
#  b4  the third order ODE argument that treats both parities at once: two-term recurrence for y^2
#  b5  inversion formula a_s t^s = sum_i c_{s,i} 3F2_i(t); generic gamma, symbolic gamma; and its proof by Newton interpolation
import importlib.util
import os
import time
from fractions import Fraction as F
from sympy import QQ
from sympy.polys.fields import field

_p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'A2-squares_lib.py')
_s = importlib.util.spec_from_file_location('a2lib', _p)
L = importlib.util.module_from_spec(_s)
_s.loader.exec_module(L)
rf, fact, binom, padd, pmul, pad, peq = L.rf, L.fact, L.binom, L.padd, L.pmul, L.pad, L.peq
H = F(1, 2)
t0 = time.time()
K, X = field('X', QQ)


def f32(i, mu):
    """coefficients of 3F2(-i,i+2mu,mu;2mu,mu+1/2;t)"""
    u = L.one(mu)
    h = (mu + mu + 1) / 2          # mu+1/2 in the ring of mu
    return [rf(-i * u, s) * rf(i + 2 * mu, s) * rf(mu, s) / (rf(2 * mu, s) * rf(h, s) * fact(s)) for s in range(i + 1)]


# b1, b2 rational
mus = [F(1), F(3, 2), F(2), F(5, 2), F(3), F(7, 2), F(5), F(29, 14), F(2001, 2000), F(1, 2), F(1, 3), F(3, 4), F(17)]
cnt = [0, 0]
for mu in mus:
    for i in range(0, 17):
        sq, v1 = L.geg_sq_normalised(i, mu)
        assert v1 == rf(2 * mu, i) / fact(i)
        assert peq(sq, f32(i, mu)), (mu, i)
        assert len(sq) == i + 1 and sq[i] != 0
        cnt[i % 2] += 1
print('b1/b2 rational: %d even, %d odd cases (i<=16) OK  %.1fs' % (cnt[0], cnt[1], time.time() - t0))
# symbolic mu
cnt = [0, 0]
for i in range(0, 10):
    sq, v1 = L.geg_sq_normalised(i, X)
    assert v1 == rf(2 * X, i) / fact(i)
    assert peq(sq, f32(i, X)), i
    cnt[i % 2] += 1
print('b1/b2 symbolic in mu: i<=9 (%d even, %d odd) OK  %.1fs' % (cnt[0], cnt[1], time.time() - t0))

# b3 power series
KMAX = 24


def ser_mul(a, b):
    return [sum(a[u] * b[s - u] for u in range(s + 1)) for s in range(KMAX + 1)]


sqrt1mz = [rf(-H, s) / fact(s) for s in range(KMAX + 1)]          # (1-z)^{1/2}
for mu in mus:
    for i in range(0, 14):
        a, b, c = F(-i, 2), F(i, 2) + mu, mu + H
        f = [rf(a, s) * rf(b, s) / (rf(c, s) * fact(s)) for s in range(KMAX + 1)]
        assert c == a + b + H
        # C_i(x)/C_i(1) as a power series in z=1-x^2 (branch x=sqrt(1-z)>0)
        cg = L.gegenbauer(i, mu)
        v1 = sum(cg)
        par = i % 2
        z_poly = [F(0)]
        q = [F(1)]
        for co in cg[par::2]:
            z_poly = padd(z_poly, q, co / v1)
            q = pmul(q, [F(1), F(-1)])
        z_poly = pad(z_poly, KMAX + 1)
        lhs = z_poly if par == 0 else ser_mul([F(v) for v in z_poly], sqrt1mz)
        assert lhs == f, (mu, i)
        if par == 0:
            assert all(v == 0 for v in f[i // 2 + 1:])
        else:
            assert all(v != 0 for v in f)                          # genuinely infinite series for odd i
        # Clausen
        g3 = [rf(2 * a, s) * rf(2 * b, s) * rf(a + b, s) / (rf(2 * a + 2 * b, s) * rf(a + b + H, s) * fact(s)) for s in range(KMAX + 1)]
        assert ser_mul(f, f) == g3
        assert all(v == 0 for v in g3[i + 1:])
        assert (2 * a, 2 * b, a + b, 2 * a + 2 * b, a + b + H) == (-i, i + 2 * mu, mu, 2 * mu, mu + H)
print('b3 power series in z to order %d, both parities (odd i: infinite 2F1, terminating square) OK  %.1fs' % (KMAX, time.time() - t0))

# b4  ODE:  y'' + P y' + Q y = 0 with P=(c-(a+b+1)z)/(z(1-z)), Q=-ab/(z(1-z)) (c=mu+1/2,a+b=mu,ab=-i(i+2mu)/4)
# => w=y^2:  w'''+3P w''+(2P^2+P'+4Q) w'+(4PQ+2Q') w = 0.  Multiply by z^2(1-z)^2 and substitute w=sum w_s z^s.
# Result must be the recurrence (s+1)(s+2mu)(s+mu+1/2) w_{s+1} = (s-i)(s+i+2mu)(s+mu) w_s  (times (1-z), i.e. telescoped)
# Check: the operator applied to z^s equals  z^{s-1}(1-z) * [ s(s+2mu-1)(s+mu-1/2) - z (s-i)(s+i+2mu)(s+mu) ].
import sympy as sp
z, mu_, i_, s_ = sp.symbols('z mu i s')
c_ = mu_ + sp.Rational(1, 2)
P = (c_ - (mu_ + 1) * z) / (z * (1 - z))
Q = i_ * (i_ + 2 * mu_) / (4 * z * (1 - z))
w0, w1, w2, w3 = 1, s_ / z, s_ * (s_ - 1) / z ** 2, s_ * (s_ - 1) * (s_ - 2) / z ** 3      # derivatives of z^s divided by z^s
op = w3 + 3 * P * w2 + (2 * P ** 2 + sp.diff(P, z) + 4 * Q) * w1 + (4 * P * Q + 2 * sp.diff(Q, z)) * w0
target = (1 - z) * (s_ * (s_ + 2 * mu_ - 1) * (s_ + mu_ - sp.Rational(1, 2)) - z * (s_ - i_) * (s_ + i_ + 2 * mu_) * (s_ + mu_)) / z ** 3 / (1 - z) ** 2
assert sp.simplify(sp.together(op - target)) == 0
print('b4 symmetric square ODE <=> two-term recurrence of the 3F2 (symbolic in mu,i,s,z) OK  %.1fs' % (time.time() - t0))

# b5 inversion
def c_inv(s, i, ga):
    return (-1) ** i * binom(s, i) / (rf(ga + i, i) * rf(ga + 2 * i + 1, s - i))


cnt = 0
for ga in [F(2), F(3), F(4), F(5), F(10), F(5, 2), F(7, 3), F(2001, 1000), F(1, 3), F(37, 5)]:
    for s in range(0, 15):
        for r in range(0, s + 1):
            tot = sum((c_inv(s, i, ga) * rf(F(-i), r) * rf(i + ga, r) / fact(r) for i in range(r, s + 1)), F(0))
            assert tot == (1 if r == s else 0)
            cnt += 1
        for i in range(s + 1):
            assert c_inv(s, i, ga) == rf(F(-s), i) * (ga + 2 * i) / (fact(i) * rf(ga + i, s + 1))
            # Newton interpolation proof: x_i=i(i+ga); prod_{j!=i}(x_i-x_j)=(-1)^{s-i} i!(s-i)! (ga+i)_{s+1}/(ga+2i)
            pr = F(1)
            for j in range(s + 1):
                if j != i:
                    pr *= i * (i + ga) - j * (j + ga)
            assert pr == (-1) ** (s - i) * fact(i) * fact(s - i) * rf(ga + i, s + 1) / (ga + 2 * i)
            assert c_inv(s, i, ga) == (-1) ** s * fact(s) / pr
            assert (rf(F(-i), s) * rf(i + ga, s) == 0) == (i < s)          # vanishes exactly at the nodes x_0..x_{s-1}
            pr2 = F(1)
            for j in range(s):
                pr2 *= i * (i + ga) - j * (j + ga)
            assert rf(F(-i), s) * rf(i + ga, s) == (-1) ** s * pr2
        for i in range(s + 1, s + 6):
            pr2 = F(1)
            for j in range(s):
                pr2 *= i * (i + ga) - j * (j + ga)
            assert rf(F(-i), s) * rf(i + ga, s) == (-1) ** s * pr2 != 0
print('b5 inversion, rational gamma, s<=14: %d matrix entries OK; Newton-interpolation proof lines OK  %.1fs' % (cnt, time.time() - t0))
for s in range(0, 9):
    for r in range(0, s + 1):
        tot = X * 0
        for i in range(r, s + 1):
            tot = tot + c_inv(s, i, X) * rf(F(-i), r).numerator * rf(i + X, r) / fact(r)
        assert tot == (1 if r == s else 0)
print('b5 inversion symbolic in gamma, s<=8 OK  %.1fs' % (time.time() - t0))
# with the Clausen polynomials themselves
for mu in mus[:9]:
    for s in range(0, 11):
        r = [F(0)]
        for i in range(s + 1):
            sq, _ = L.geg_sq_normalised(i, mu)
            r = padd(r, sq, c_inv(s, i, 2 * mu))
        a_s = rf(mu, s) / (rf(2 * mu, s) * rf(mu + H, s))
        assert peq(r, [F(0)] * s + [a_s])
print('b5 a_s t^s = sum_i c_{s,i} [C_i/C_i(1)]^2 with Gegenbauer polynomials from the recurrence, s<=10 OK  %.1fs' % (time.time() - t0))
print('ALL OK')
