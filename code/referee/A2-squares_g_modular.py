# A2-squares: Step 3 of notes/PROOF-all-n.md for LARGE N, modulo the prime p=2^127-1 at random (lambda, x).
# The final identity   T_N = sum_i kappa_i [C_i^{(mu)}(x)/C_i^{(mu)}(1)]^2  (x=cos(theta/2), kappa_i by the final formula of the text,
# Psi truncated at s=M-2) is, for fixed N, an identity between rational functions of (lambda,x) of total degree < 40N; a false identity
# would survive one random evaluation with probability < 40N/p < 1e-33 (Schwartz-Zippel; the points come from a seeded pseudorandom
# generator, so this is a very strong consistency check, not a proof).
# Also checked mod p, for random i:  Phi_1 = direct 4F3,  Phi_1=(1/2+i)_M/(lam+1/2+i)_M Phi_2,  Phi_1 = prefactor * Psi.
# usage: python3 A2-squares_g_modular.py N1 N2 ...
import random
import sys
import time

p = 2 ** 127 - 1
rnd = random.Random(987654321)
t0 = time.time()
Ns = [int(v) for v in sys.argv[1:]] or [1, 2, 3, 4, 5, 10, 25, 60, 100, 150]


def inv(a):
    a %= p
    assert a != 0
    return pow(a, p - 2, p)


half = inv(2)


def rf(a, n):
    r = 1
    for i in range(n):
        r = r * (a + i) % p
    return r


def hyp(nu, de, smax):
    """sum_{s<=smax} prod(nu)_s/(prod(de)_s s!) mod p, common denominator, one inversion"""
    # Horner form: 1 + r0(1 + r1(1 + ...)), r_s = n_s/d_s
    P, Q = 1, 1
    for s in range(smax - 1, -1, -1):
        n = 1
        for a in nu:
            n = n * (a + s) % p
        d = s + 1
        for a in de:
            d = d * (a + s) % p
        # value = 1 + (n/d)*(P/Q)
        P, Q = (d * Q + n * P) % p, d * Q % p
    return P * inv(Q) % p


for N in Ns:
    lam = rnd.randrange(1, p)
    x = rnd.randrange(1, p)
    t = (1 - x * x) % p
    # T_N from its definition; cos(k theta)=T_k(1-2t)
    w = (1 - 2 * t) % p
    A = [1]                                   # (lam+1)_a/a!
    B = [1]                                   # (lam)_b/b!
    for a in range(1, 2 * N + 1):
        ia = inv(a)
        A.append(A[-1] * (lam + a) % p * ia % p)
        B.append(B[-1] * (lam + a - 1) % p * ia % p)
    c0, c1 = 1, w
    T = A[N] * B[N] % p
    for k in range(1, N + 1):
        T = (T + 2 * A[N - k] * B[N + k] % p * c1) % p
        c0, c1 = c1, (2 * w * c1 - c0) % p
    # squares by the Gegenbauer recurrence, C_i(1) by the same recurrence at x=1
    mu = (lam + 1) * half % p
    ca, cb = 1, 2 * mu * x % p
    da, db = 1, 2 * mu % p
    C = [1, cb]
    D = [1, db]
    for l in range(2, N + 1):
        il = inv(l)
        ca, cb = cb, (2 * x * (l + mu - 1) * cb - (l + 2 * mu - 2) * ca) % p * il % p
        da, db = db, (2 * (l + mu - 1) * db - (l + 2 * mu - 2) * da) % p * il % p
        C.append(cb)
        D.append(db)
    tests = set(rnd.randrange(0, N + 1) for _ in range(12))
    R = 0
    facN = rf(1, N)
    common = rf(lam, N) * (lam + N) % p * inv(lam * facN) % p * inv(rf(half, N)) % p
    for i in range(N + 1):
        M = N - i
        assert D[i] == A[i]                   # C_i(1)=q_i
        if i == N - 1:
            continue
        dq = (A[i] - A[N - 1]) % p
        pre = common * (rf(-N, i) if i % 2 == 0 else -rf(-N, i)) % p * rf(N + lam, i) % p * rf(lam * half + 1, i) % p
        pre = pre * inv(rf(lam + 1 + i, i) * rf(mu, i)) % p              # the i! cancels
        pre = pre * rf(lam + half + i, M) % p * dq % p
        if i == N:
            phi = 1
        else:
            psi = hyp([-M, 2 - M, i + 1, lam * half + 1 + i], [lam + 2 * i + 2, 3 * half - M, (3 - lam) * half - M], M - 2)
            phi = rf((lam - 1) * half, M) * rf(-half, M) % p * inv(rf(lam + half + i, M) * rf(mu + i, M)) % p * psi % p
        if i in tests:
            f1 = hyp([-M, N + lam + i, lam + 1 + i, lam * half + 1 + i], [lam + half + i, mu + i, lam + 2 * i + 2], M)
            f2 = hyp([-M, N + lam + i, 1 + i, lam * half + 1 + i], [half + i, mu + i, lam + 2 * i + 2], M)
            assert f1 == phi % p
            assert f1 == rf(half + i, M) * inv(rf(lam + half + i, M)) % p * f2 % p
        sq = C[i] * inv(D[i]) % p
        R = (R + pre * phi % p * sq % p * sq) % p
    assert R == T, N
    print('N=%d: T_N = sum kappa_i (squares) mod p at a random (lambda,x) OK  %.1fs' % (N, time.time() - t0))
    sys.stdout.flush()
print('ALL OK')
