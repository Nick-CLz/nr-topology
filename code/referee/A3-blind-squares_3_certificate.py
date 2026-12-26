#!/usr/bin/env python3
"""A3-blind-squares, script 3: the explicit certificate

  Q_{m,j}(theta) = sum_{i=0}^{N} c_i [C_i^{(1+j/2)}(cos(theta/2))]^2 ,   N=m-j,

with the closed formula for c_i of the report, tested through FOURIER COEFFICIENTS
(autocorrelations of the coefficients of C_i^{(mu)}(cos phi)); this is independent of the
s-polynomials used in script 2.

part "exact":   exact integers/rationals for ALL 0<=j<=m<=mmax
part "modular": the same identity modulo p=2^61-1 at a random point x=cos(theta/2) in F_p,
                for large (N,j); a false identity would survive with probability < 10^-14.
                (c_i >= 0 is visible from the formula, so nothing else is needed.)

usage: python3 A3-blind-squares_3_certificate.py exact [mlo mhi]   (default 0 40)
       python3 A3-blind-squares_3_certificate.py modular
"""
import sys, time, random
from fractions import Fraction as F
from math import comb, factorial


def rf(a, k):
    r = F(1)
    a = F(a)
    for i in range(k):
        r *= a + i
    return r


def c_formula(N, j):
    """the explicit coefficients c_0..c_N (exact), mu=1+j/2, n=N+j+1:
       c_N = (j+1) binom(2N+j,j) (N!/(mu)_N)^2,   c_{N-1}=0,   and for i<=N-2, M=N-i
       c_i = n [ (N)_{j+1}/(i+1)_{j+1} - 1 ] (j+1)_{N+i} i! / (4^i M! (1/2)_N (mu)_i (mu)_N) * T_i,
       T_i = sum_{q=0}^{M-2} M!/(M-q)! (M-2)!/(M-2-q)! (i+1)_q (i+mu+1/2)_q/((2i+j+3)_q q!) * (j/2)_{M-q} * (1/2)(1/2)_{M-q-1}"""
    n, mu = N + j + 1, 1 + F(j, 2)
    c = [F(0)] * (N + 1)
    c[N] = (j + 1) * comb(2 * N + j, j) * (factorial(N) / rf(mu, N)) ** 2
    top = rf(N, j + 1)
    common = n / (rf(F(1, 2), N) * rf(mu, N))
    g = [None, F(j, 4)]                                   # g[p] = (j/2)_p * (1/2)(1/2)_{p-1}
    for p in range(1, N):
        g.append(g[-1] * (F(j, 2) + p) * (F(1, 2) + p - 1))
    for i in range(N - 1):
        M = N - i
        T, h = F(0), F(1)
        for q in range(M - 1):
            assert h > 0 and g[M - q] >= 0
            T += h * g[M - q]
            h = h * (M - q) * (M - 2 - q) * (i + 1 + q) * (i + mu + F(1, 2) + q) / ((2 * i + j + 3 + q) * (q + 1))
        c[i] = (top / rf(i + 1, j + 1) - 1) * common * rf(j + 1, N + i) * factorial(i) * T / (4 ** i * factorial(M) * rf(mu, i))
    return c


def exact(mlo, mhi):
    t0 = time.time()
    pairs = 0
    smallest = None
    for j in range(0, mhi + 1):
        Nmax = mhi - j
        # integers beta_a = 4^a (mu)_a/a!,  C_i^{(mu)}(cos phi) = 4^-i sum_a beta_a beta_{i-a} e^{i(i-2a)phi}
        beta = [1]
        for a in range(1, Nmax + 1):
            num = beta[-1] * (2 * j + 4 * a)              # 4*(mu+a-1)=2j+4a
            assert num % a == 0
            beta.append(num // a)
        auto = []                                         # auto[i][k] = 16^i [e^{ik theta}] C_i^2
        for i in range(Nmax + 1):
            al = [beta[a] * beta[i - a] for a in range(i + 1)]
            auto.append([sum(al[a] * al[a + k] for a in range(i + 1 - k)) for k in range(i + 1)])
        for N in range(max(0, mlo - j), Nmax + 1):
            m = N + j
            c = c_formula(N, j)
            assert all(x >= 0 for x in c)
            if j >= 1:
                assert c[N] > 0 and (N == 0 or c[N - 1] == 0) and all(x > 0 for x in c[: max(0, N - 1)])
            for k in range(N + 1):
                lhs = (m + 1 - k) * comb(m - k, j) * comb(m + k, j)
                assert lhs == sum(c[i] * auto[i][k] / 16 ** i for i in range(k, N + 1)), (m, j, k)
            pairs += 1
    print(f"certificate exact for all 0<=j<=m, m in [{mlo},{mhi}]: {pairs} pairs; time {time.time()-t0:.1f} s")


P = 2 ** 61 - 1


def modular():
    rng = random.Random(20261226)
    t0 = time.time()
    inv = lambda a: pow(a % P, P - 2, P)
    half = inv(2)

    def test(N, j, x, spoil=0):
        """spoil=1: use weight (n+1-|k|) on the left; spoil=2: change T_i of one index i by 1 on the right"""
        n, m = N + j + 1, N + j
        mu = (1 + j * half) % P
        L = 4 * N + 4 * j + 20
        fact = [1] * (L + 1)
        for a in range(1, L + 1):
            fact[a] = fact[a - 1] * a % P
        ifact = [1] * (L + 1)
        ifact[L] = inv(fact[L])
        for a in range(L, 0, -1):
            ifact[a - 1] = ifact[a] * a % P
        bi = lambda a, b: fact[a] * ifact[b] % P * ifact[a - b] % P if 0 <= b <= a else 0
        rint = lambda a, k: fact[a + k - 1] * ifact[a - 1] % P       # (a)_k, integer a>=1

        def table(a, k):                                              # (a)_0..(a)_k
            r = [1]
            for i in range(k):
                r.append(r[-1] * ((a + i) % P) % P)
            return r
        mup, halfp = table(mu, N + 2), table(half, N + 2)
        # left side
        ct = (2 * x * x - 1) % P                                      # cos theta
        lhs = n * bi(m, j) * bi(m, j) % P
        a, b = 1, ct
        for k in range(1, N + 1):
            lhs = (lhs + 2 * (n + (spoil == 1) - k) * bi(m - k, j) % P * bi(m + k, j) % P * b) % P
            a, b = b, (2 * ct * b - a) % P
        # Gegenbauer values
        C = [1, 2 * mu * x % P]
        for k in range(2, N + 1):
            C.append((2 * (k + mu - 1) * x % P * C[-1] - (k + 2 * mu - 2) * C[-2]) % P * ifact[k] % P * fact[k - 1] % P)
        muh = table(mu + half, 2 * N + 2)                             # (i+mu+1/2)_q = (mu+1/2)_{i+q}/(mu+1/2)_i
        g = [0, j * inv(4) % P]                                       # (j/2)_p (1/2)(1/2)_{p-1}
        for p in range(1, N + 1):
            g.append(g[-1] * ((j * half + p) % P) % P * ((half + p - 1) % P) % P)
        rhs = (j + 1) * bi(2 * N + j, j) % P * pow(fact[N] * inv(mup[N]) % P, 2, P) % P * C[N] % P * C[N] % P
        common = n * inv(halfp[N] * mup[N]) % P
        top = rint(N, j + 1) if N else 0
        i4 = inv(4)
        p4 = 1
        for i in range(N - 1):
            M = N - i
            T, im, base = 0, inv(muh[i]), ifact[i]
            for q in range(M - 1):
                T += (fact[M] * ifact[M - q] % P) * (fact[M - 2] * ifact[M - 2 - q] % P) % P * (fact[i + q] * base % P) % P * (muh[i + q] * im % P) % P \
                    * (ifact[2 * i + j + 2 + q] * fact[2 * i + j + 2] % P) % P * ifact[q] % P * g[M - q] % P
            T = (T + (spoil == 2 and i == (N - 2) // 2)) % P
            ci = (top * inv(rint(i + 1, j + 1)) - 1) % P * common % P * rint(j + 1, N + i) % P * fact[i] % P * T % P * p4 % P * inv(fact[M] * mup[i]) % P
            rhs = (rhs + ci * C[i] % P * C[i]) % P
            p4 = p4 * i4 % P
        return lhs == rhs % P

    done, rejected = [], 0
    for N, j in [(0, 0), (1, 0), (5, 0), (1, 1), (2, 1), (2, 2), (7, 3), (30, 1), (30, 2), (31, 30), (3, 500),
                 (300, 1), (301, 2), (300, 7), (300, 17), (300, 150), (300, 300), (299, 1501),
                 (40, 1600), (41, 40000), (10, 100000), (600, 25), (700, 1), (800, 28)]:
        x = rng.randrange(2, P)
        assert test(N, j, x), ("IDENTITY FAILS", N, j)
        done.append((N, j))
        if j >= 1 and 2 <= N <= 320:                                  # negative controls
            assert not test(N, j, x, 1) and not test(N, j, x, 2), ("control not rejected", N, j)
            rejected += 2
    print("identity verified mod 2^61-1 at a random point for (N,j) in", done)
    print("spoiled identities rejected (negative controls):", rejected)
    print(f"time {time.time()-t0:.1f} s")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "exact"
    if mode == "exact":
        a, b = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (0, 40)
        exact(a, b)
    else:
        modular()
