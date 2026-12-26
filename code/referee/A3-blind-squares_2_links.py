#!/usr/bin/env python3
"""A3-blind-squares, script 2: EXACT (rational) test of every link of the proof in the report.

Notation: N=m-j, n=m+1, mu=1+j/2, s=sin^2(theta/2), t=1-s, W(k)=binom(N+j-k,j)binom(N+j+k,j),
K=sum W(k)e^{ik theta}, J=sum |k|W(k)e^{ik theta}, Y_i=C_i^{(mu)}(cos(theta/2))^2.

Checked for all 0<=N<=Nmax, 0<=j<=jmax, 0<=i<=N (one assertion per line of the proof):
 (0) recurrence of W, symmetry and difference of B(k)=(N-k)(n+k)W(k), action of the operator H on K and J;
     lines (1), (2) and the differential identities of step 2 as Laurent polynomials in e^{i phi} over Q(i)
     (N<=6, j<=5, random Fourier coefficients)
 (1) K and J are the stated terminating hypergeometric polynomials in s
 (2) Clausen form of Y_i
 (3) inversion formula (also as a polynomial identity)  =>  u_i (from K), v_i (from J) as balanced 4F3's
 (4) transformation (W') for random rational data, and its use v <-> u;  Pfaff-Saalschuetz in polynomial form
 (5) v_i = u_i (N)_{j+2}/(i+1)_{j+1}
 (6) c_i = n u_i (1-(N)_{j+1}/(i+1)_{j+1}),  Q = sum c_i Y_i
 (7) sign: u_N>0, u_{N-1}<0, u_i<=0 for i<=N-2 (=0 iff j=0), via the sum T_i whose summands are all >=0

usage: python3 A3-blind-squares_2_links.py [Nmax jmax]    (default 16 16)
"""
import sys, time, random
from fractions import Fraction as F
from math import comb, factorial


def rf(a, k):
    r, a = F(1), F(a)
    for i in range(k):
        r *= a + i
    return r


def padd(a, b, cb=1):
    r = [F(0)] * max(len(a), len(b))
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] += cb * x
    return r


def pmul(a, b):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for k, y in enumerate(b):
                r[i + k] += x * y
    return r


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def cos_basis(Nmax):
    """cos(k theta)=T_k(1-2s) as polynomials in s"""
    T = [[F(1)], [F(1), F(-2)]]
    for k in range(2, Nmax + 1):
        T.append(padd(pmul([F(2), F(-4)], T[-1]), T[-2], -1))
    return T


def geg_sq_in_s(Nmax, mu):
    """C_i^{(mu)}(x)^2 as polynomials in s=1-x^2 (from the three term recurrence)"""
    C = [[F(1)], [F(0), 2 * mu]]
    for k in range(2, Nmax + 1):
        C.append(padd([2 * (k + mu - 1) / k * c for c in [F(0)] + C[-1]], C[-2], -(k + 2 * mu - 2) / F(k)))
    out = []
    for c in C[: Nmax + 1]:
        sq = pmul(c, c)
        p, pw = [F(0)], [F(1)]
        for i in range(0, len(sq), 2):          # x^2 = 1-s
            p = padd(p, [sq[i] * y for y in pw])
            pw = pmul(pw, [F(1), F(-1)])
        out.append(trim(p))
    return out


def expand_in(q, basis):
    q = list(q) + [F(0)] * (len(basis) - len(q))
    c = [F(0)] * len(basis)
    for d in range(len(basis) - 1, -1, -1):
        c[d] = q[d] / basis[d][d]
        for i, x in enumerate(basis[d]):
            q[i] -= c[d] * x
    assert not any(q)
    return c


def S(M, a, b, c, d, e, f):
    return sum(rf(-M, r) * rf(a, r) * rf(b, r) * rf(c, r) / (rf(d, r) * rf(e, r) * rf(f, r) * factorial(r)) for r in range(M + 1))


def Wprime_rhs(M, a, b, c, d, e, f):
    return sum(rf(-M, q) * rf(a, q) * rf(d - b, q) * rf(d - c, q) / (rf(d, q) * factorial(q)) * rf(e - a, M - q) * rf(f - a, M - q) for q in range(M + 1))


def check_transformations(rng, trials=400):
    for _ in range(trials):
        M = rng.randint(0, 7)
        a, b, c, d, e = [F(rng.randint(1, 60), rng.choice([1, 2, 3, 5, 7])) for _ in range(5)]
        f = a + b + c + 1 - M - d - e
        if all(rf(x, M) != 0 for x in (d, e, f)):
            assert rf(e, M) * rf(f, M) * S(M, a, b, c, d, e, f) == Wprime_rhs(M, a, b, c, d, e, f)
        # polynomial form of Pfaff-Saalschuetz
        r = rng.randint(0, 7)
        assert rf(b, r) * rf(c, r) == sum(comb(r, q) * rf(d - b, q) * rf(d - c, q) * rf(b + c - d, r - q) * rf(d + q, r - q) for q in range(r + 1))


class Gauss:
    """a+bi with rational a,b"""
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = F(a), F(b)

    def __add__(self, o):
        return Gauss(self.a + o.a, self.b + o.b)

    def __mul__(self, o):
        return Gauss(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a)


def check_operator_and_ode(rng):
    """(1), (2) and step 2, exactly, with Laurent polynomials {exponent: coefficient} in w=e^{i phi}"""
    G = Gauss

    def add(*ps):
        r = {}
        for p in ps:
            for x, c in p.items():
                r[x] = r.get(x, G(0)) + c
        return r

    def mul(p, q):
        r = {}
        for x, c in p.items():
            for y, d in q.items():
                r[x + y] = r.get(x + y, G(0)) + c * d
        return r

    sc = lambda z, p: {x: G(z) * c if not isinstance(z, G) else z * c for x, c in p.items()}
    D = lambda p: {x: G(0, x) * c for x, c in p.items()}
    zero = lambda p: all(c.a == 0 and c.b == 0 for c in p.values())
    eq = lambda p, q: zero(add(p, sc(-1, q)))
    sin, cos = {1: G(0, F(-1, 2)), -1: G(0, F(1, 2))}, {1: G(F(1, 2)), -1: G(F(1, 2))}
    s2 = mul(sin, sin)
    pw = [{0: G(1)}]
    for _ in range(8):
        pw.append(mul(pw[-1], s2))
    for N in range(7):
        for j in range(6):
            n = N + j + 1
            H = lambda f: add(mul(s2, D(D(f))), sc(2 * (j + 1), mul(mul(sin, cos), D(f))), sc(4 * N * n, mul(s2, f)))
            f = {k: rng.randint(-9, 9) for k in range(-N, N + 1)}
            g = lambda k: (N - k) * (n + k) * f.get(k, 0) - (N + 1 + k) * (N + j - k) * f.get(k + 1, 0)
            lhs = H({2 * k: G(c) for k, c in f.items()})
            assert eq(lhs, sc(G(0, -2), mul(sin, {2 * k + 1: G(g(k)) for k in range(-N - 1, N + 1)})))      # (2)
            for l in range(8):
                assert eq(H(pw[l]), add(sc(2 * l * (2 * l + 2 * j + 1), pw[l]), sc(4 * (N - l) * (n + l), pw[l + 1])))   # (1)
    for j in range(6):
        mu = 1 + F(j, 2)
        C = [{0: G(1)}, sc(2 * mu, cos)]
        for i in range(2, 8):
            C.append(add(sc(2 * (i + mu - 1) / i, mul(cos, C[-1])), sc(-(i + 2 * mu - 2) / i, C[-2])))
        for i, y in enumerate(C):
            L = i * (i + 2 * mu)
            Y, Z = mul(y, y), sc(2, mul(D(y), D(y)))
            assert eq(mul(sin, Z), add(mul(sin, add(D(D(Y)), sc(2 * L, Y))), sc(2 * mu, mul(cos, D(Y)))))
            assert zero(add(mul(sin, add(D(Z), sc(2 * L, D(Y)))), sc(4 * mu, mul(cos, Z))))


def binz(a, b):
    return comb(a, b) if a >= 0 else 0


def check_step0(N, j, K, J):
    """displayed lines of step 1 of the proof; K, J = coefficient lists in s obtained from the Fourier series"""
    n = N + j + 1
    w = lambda k: binz(N + j - k, j) * binz(N + j + k, j) if abs(k) <= N else 0
    B = lambda k: (N - k) * (n + k) * w(k)
    for k in range(-N - 1, N + 1):
        assert (N - k) * (n + k) * w(k) == (N + 1 + k) * (N + j - k) * w(k + 1)
        assert B(k) == B(-k - 1)
        assert B(k - 1) - B(k) == 2 * (j + 1) * k * w(k) if k > -N - 1 else True
    assert B(0) == N * n * comb(N + j, j) ** 2

    def H(p):                                 # H s^l = 2l(2l+2j+1) s^l + 4(N-l)(n+l) s^{l+1}
        r = [F(0)] * (len(p) + 1)
        for l, x in enumerate(p):
            r[l] += 2 * l * (2 * l + 2 * j + 1) * x
            r[l + 1] += 4 * (N - l) * (n + l) * x
        return r
    assert not any(H(K))
    assert trim(padd(H(J), J, -2 * (j + 1))) == trim([F(-2 * B(0))])


def check_inversion(kmax, j):
    """beta_k s^k = sum_i (-1)^i binom(k,i) (2i+a)(i+a-1)!/(i+a+k)! p_i(s),  a=j+2"""
    a, mu = j + 2, 1 + F(j, 2)
    beta = [rf(mu, l) / (rf(a, l) * rf(mu + F(1, 2), l)) for l in range(kmax + 1)]
    p = [[rf(-i, l) * rf(i + a, l) / factorial(l) * beta[l] for l in range(i + 1)] for i in range(kmax + 1)]
    for k in range(kmax + 1):
        tot = [F(0)] * (k + 1)
        for i in range(k + 1):
            tot = padd(tot, p[i], F((-1) ** i * comb(k, i) * (2 * i + a) * factorial(i + a - 1), factorial(i + a + k)))
        assert tot == [F(0)] * k + [beta[k]]


def T_sum(N, j, i):
    """T_i = - sum_{q=0}^{M} (-M)_q (2-M)_q (i+1)_q (i+mu+1/2)_q / ((2i+j+3)_q q!) (j/2)_{M-q} (-1/2)_{M-q},  M=N-i>=1.
    Every single summand (with the minus sign) is asserted to be >= 0."""
    M, mu = N - i, 1 + F(j, 2)
    tot = F(0)
    for q in range(M + 1):
        term = -rf(-M, q) * rf(2 - M, q) * rf(i + 1, q) * rf(i + mu + F(1, 2), q) / (rf(2 * i + j + 3, q) * factorial(q)) \
            * rf(F(j, 2), M - q) * rf(-F(1, 2), M - q)
        assert term >= 0
        tot += term
    return tot


def main():
    Nmax, jmax = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (16, 16)
    t0 = time.time()
    check_transformations(random.Random(1))
    check_operator_and_ode(random.Random(2))
    T = cos_basis(Nmax)
    cnt = 0
    for j in range(jmax + 1):
        mu = 1 + F(j, 2)
        Y = geg_sq_in_s(Nmax, mu)
        w = [(rf(j + 2, i) / factorial(i)) ** 2 for i in range(Nmax + 1)]
        beta = [rf(mu, l) / (rf(j + 2, l) * rf(mu + F(1, 2), l)) for l in range(Nmax + 1)]
        check_inversion(min(Nmax, 10), j)                                               # (3)
        for i in range(Nmax + 1):                                                       # (2)
            assert Y[i] == trim([w[i] * rf(-i, l) * rf(i + j + 2, l) / factorial(l) * beta[l] for l in range(i + 1)])
        for N in range(Nmax + 1):
            n = N + j + 1
            Wt = [comb(N + j - k, j) * comb(N + j + k, j) for k in range(N + 1)]
            K, J, Q = [F(Wt[0])], [F(0)], [F(n * Wt[0])]
            for k in range(1, N + 1):
                K = padd(K, T[k], 2 * Wt[k])
                J = padd(J, T[k], 2 * k * Wt[k])
                Q = padd(Q, T[k], 2 * (n - k) * Wt[k])
            check_step0(N, j, K, J)                                                     # (0)
            kap = F(comb(2 * N + 2 * j + 1, 2 * N))
            assert kap == rf(j + 1, N) * rf(j + F(3, 2), N) / (factorial(N) * rf(F(1, 2), N))
            b0 = F(comb(N + j, j + 1) * comb(N + j + 1, j + 1))
            Kc = [kap * rf(-N, l) * rf(N + j + 1, l) / (rf(j + F(3, 2), l) * factorial(l)) for l in range(N + 1)]
            Jc = [(j + 1) * b0 * rf(-N, l) * rf(N + j + 1, l) / (rf(F(1, 2), l) * rf(j + 2, l)) for l in range(N + 1)]
            assert trim(K) == trim(Kc) and trim(J) == trim(Jc)                          # (1)
            u, v, c = expand_in(K, Y[: N + 1]), expand_in(J, Y[: N + 1]), expand_in(Q, Y[: N + 1])
            for i in range(N + 1):
                M, A = N - i, N + j + 1 + i
                Pi = F((-1) ** i * factorial(i + j + 1), factorial(i) * factorial(2 * i + j + 1)) * rf(-N, i) * rf(N + j + 1, i) * rf(F(j + 3, 2), i) / rf(mu, i)
                assert Pi > 0
                for coeffs, val in ((Kc, u[i]), (Jc, v[i])):                            # (3) raw inversion
                    raw = F((-1) ** i * factorial(i + j + 1), factorial(i) * factorial(2 * i + j + 1)) * sum(
                        factorial(i + r) * coeffs[i + r] / (beta[i + r] * factorial(r) * rf(2 * i + j + 3, r)) for r in range(M + 1))
                    assert raw == w[i] * val
                p1 = (A, F(i + j + 2), i + F(j + 3, 2), F(2 * i + j + 3), i + j + F(3, 2), i + mu)
                p2 = (A, F(i + 1), i + F(j + 3, 2), F(2 * i + j + 3), i + F(1, 2), i + mu)
                S1, S2 = S(M, *p1), S(M, *p2)
                assert w[i] * u[i] == Pi * kap * rf(j + 2, i) / rf(j + F(3, 2), i) * S1  # (3)
                assert w[i] * v[i] == Pi * (j + 1) * b0 * factorial(i) / rf(F(1, 2), i) * S2
                assert rf(i + j + F(3, 2), M) * S1 == rf(i + F(1, 2), M) * S2           # (4) first use
                assert v[i] == u[i] * rf(N, j + 2) / rf(i + 1, j + 1)                   # (5)
                assert c[i] == n * u[i] * (1 - rf(N, j + 1) / rf(i + 1, j + 1))         # (6)
                if M == 0:
                    assert S1 == 1 and u[i] > 0 and c[i] == (j + 1) * u[i]
                    assert u[i] == comb(2 * N + j, j) * (factorial(N) / rf(mu, N)) ** 2
                else:                                                                   # (7)
                    Ti = T_sum(N, j, i)
                    assert S1 == -Ti / (rf(i + j + F(3, 2), M) * rf(i + mu, M))
                    assert u[i] == -rf(j + 1, N + i) * factorial(i) * Ti / (4 ** i * factorial(M) * rf(F(1, 2), N) * rf(mu, i) * rf(mu, N))
                    if M == 1:
                        assert Ti == (i + mu) / 2 and u[i] < 0 and c[i] == 0
                    elif j:
                        assert Ti > 0 and u[i] < 0 and c[i] > 0
                    else:
                        assert Ti == 0 and u[i] == 0 and c[i] == 0
                cnt += 1
    print(f"all links exact for 0<=N<={Nmax}, 0<=j<={jmax}: {cnt} triples (N,j,i); time {time.time()-t0:.1f} s")


if __name__ == "__main__":
    main()
