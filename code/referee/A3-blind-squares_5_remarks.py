#!/usr/bin/env python3
"""A3-blind-squares, script 5: EXACT checks for the remarks of the report (not needed for (*)).

For real j>-1 put W(k)=(j+1)_{N-k}(j+1)_{N+k}/((N-k)!(N+k)!), n=N+j+1, Q=sum_{|k|<=N}(n-|k|)W(k)e^{ik theta}.
 (a) the certificate with the same formula for c_i holds for rational j (Gamma quotients in place of factorials)
     and all c_i>=0 if j>=0;
 (b) for -1<j<0 and N=2 the function Q takes negative values;
 (c) for N=1 the weight x-|k| is admissible only for x<=n: the constant n=m+1 cannot be enlarged;
 (d) for every real x in [N,n] the kernel sum (x-|k|)W(k)e^{ik theta} is sum c_i(x) Y_i with c_i(x)>=0,
     c_i(x) = u_i (x - n (N)_{j+1}/(i+1)_{j+1})   (tested for x=N, two inner points and x=n).
"""
import time
from fractions import Fraction as F
from math import factorial


def rf(a, k):
    r, a = F(1), F(a)
    for i in range(k):
        r *= a + i
    return r


def W(N, j, k):
    return rf(j + 1, N - k) * rf(j + 1, N + k) / (factorial(N - k) * factorial(N + k))


def coeffs(N, j):
    n, mu = N + j + 1, 1 + F(j) / 2
    c = [F(0)] * (N + 1)
    c[N] = (j + 1) * rf(j + 1, 2 * N) * F(factorial(N)) ** 2 / (factorial(2 * N) * rf(mu, N) ** 2)
    for i in range(N - 1):
        M = N - i
        # (N)_{j+1}/(i+1)_{j+1} = (i+j+2)_{N-1-i}/(i+1)_{N-1-i}
        ratio = rf(i + j + 2, M - 1) / rf(i + 1, M - 1)
        T = sum(rf(-M, q) * rf(2 - M, q) * rf(i + 1, q) * rf(i + mu + F(1, 2), q) / (rf(2 * i + j + 3, q) * factorial(q))
                * rf(j / 2, M - q) * -rf(-F(1, 2), M - q) for q in range(M - 1))
        c[i] = n * (ratio - 1) * rf(j + 1, N + i) * factorial(i) * T / (4 ** i * factorial(M) * rf(F(1, 2), N) * rf(mu, i) * rf(mu, N))
    return c


def main():
    t0 = time.time()
    cnt = 0
    for j in (F(1, 2), F(1, 3), F(7, 5), F(5, 2), F(1, 100), F(22, 7), F(-1, 2), F(-1, 3), F(-9, 10), F(2), F(3)):
        mu = 1 + j / 2
        al = [rf(mu, a) / factorial(a) for a in range(13)]
        for N in range(0, 13):
            c = coeffs(N, j)
            if j >= 0:
                assert all(x >= 0 for x in c)
            elif N >= 2:
                assert all(x < 0 for x in c[: N - 1]) and c[N] > 0
            for k in range(N + 1):
                rhs = sum(c[i] * sum(al[a] * al[i - a] * al[a + k] * al[i - a - k] for a in range(i + 1 - k)) for i in range(k, N + 1))
                assert (N + j + 1 - k) * W(N, j, k) == rhs
            cnt += 1
    print(f"(a) certificate exact for {cnt} pairs (N, rational j); c_i>=0 for j>=0;  c_i<0 (i<=N-2) for -1<j<0")
    # (b) N=2: Q = const*(lam+2(lam+1)c+(lam+3)c^2), lam=j+1, c=cos theta; value at c0=-(lam+1)/(lam+3) is (lam-1)/(lam+3)
    for j in (F(-1, 2), F(-1, 10), F(-9, 10), F(-1, 1000)):
        lam, n = j + 1, j + 3
        c0 = -(lam + 1) / (lam + 3)
        val = n * W(2, j, 0) + 2 * (n - 1) * W(2, j, 1) * c0 + 2 * (n - 2) * W(2, j, 2) * (2 * c0 ** 2 - 1)
        assert -1 < c0 < 0 and val == lam ** 2 * (lam + 1) * (lam + 2) / 6 * (lam - 1) / (lam + 3) and val < 0
        print(f"(b) j={j}, N=2: Q = {val} < 0 at cos(theta) = {c0}")
    # (c) N=1: at theta=pi the kernel with weight x-|k| equals x W(0) - 2(x-1) W(1) = (j+1)(n-x)
    for j in range(0, 50):
        n = j + 2
        for x in (F(n), n + F(1, 1000), F(n + 1)):
            v = x * W(1, j, 0) - 2 * (x - 1) * W(1, j, 1)
            assert v == (j + 1) * (n - x)
    print("(c) N=1: value at theta=pi with weight x-|k| is (j+1)(n-x): negative as soon as x>n=m+1")
    cnt = 0
    for j in range(0, 9):
        mu = 1 + F(j, 2)
        al = [rf(mu, a) / factorial(a) for a in range(12)]
        for N in range(0, 12):
            n = N + j + 1
            # u_i, i.e. the expansion of K = sum W(k) e^{ik theta}, solved from the Fourier coefficients
            A = [[sum(al[a] * al[i - a] * al[a + k] * al[i - a - k] for a in range(i + 1 - k)) if k <= i else F(0) for k in range(N + 1)] for i in range(N + 1)]
            res = [W(N, F(j), k) for k in range(N + 1)]
            u = [F(0)] * (N + 1)
            for i in range(N, -1, -1):
                u[i] = res[i] / A[i][i]
                res = [r - u[i] * a for r, a in zip(res, A[i])]
            assert not any(res) and u[N] > 0 and all(x <= 0 for x in u[:N])
            for x in (F(N), N + F(j + 1, 3), n - F(1, 7), F(n)):
                c = [u[i] * (x - n * rf(N, j + 1) / rf(i + 1, j + 1)) for i in range(N + 1)]
                assert all(y >= 0 for y in c)
                for k in range(N + 1):
                    assert (x - k) * W(N, F(j), k) == sum(c[i] * A[i][k] for i in range(N + 1))
                cnt += 1
    print(f"(d) weights x-|k| with N<=x<=n: nonnegative certificate exact in {cnt} cases")
    print(f"time {time.time()-t0:.1f} s")


if __name__ == "__main__":
    main()
