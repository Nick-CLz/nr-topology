# A2-squares: NUMERICAL check (mpmath, 400 digits) of  Q_j(theta) = (j+1) sum kappa_i [C_i^{(mu)}(cos(theta/2))/C_i^{(mu)}(1)]^2
# for large n, with Q_j evaluated as the plain cosine sum of its definition.  No shared code with the exact scripts.
# usage: python3 A2-squares_h_numeric.py n1 n2 ...
import random
import sys
import time
from mpmath import mp, mpf, cos, pi, binomial, rf, factorial, nstr

mp.dps = 400
rnd = random.Random(7)
t0 = time.time()
ns = [int(v) for v in sys.argv[1:]] or [30, 90, 150]
worst = mpf(0)
low = None
cnt = 0
for n in ns:
    m = n - 1
    js = sorted(v for v in set([1, 2, 3, 4, 7, m // 4, m // 2, 3 * m // 4, m - 3, m - 2, m - 1, m]) if 1 <= v <= m)
    for j in js:
        N = m - j
        lam = mpf(j + 1)
        mu = (lam + 1) / 2
        co = [(n - k) * binomial(m - k, j) * binomial(m + k, j) for k in range(N + 1)]
        # kappa_i from the final formula
        q = [mpf(1)]
        for i in range(1, N + 1):
            q.append(q[-1] * (lam + i) / i)
        kap = []
        for i in range(N + 1):
            M = N - i
            if i == N - 1:
                kap.append(mpf(0))
                continue
            pre = rf(lam, N) * (lam + N) / (lam * factorial(N)) * factorial(N) / factorial(N - i) * rf(N + lam, i) * rf(lam / 2 + 1, i)
            pre /= rf(lam + 1 + i, i) * rf(mu, i)                          # i! cancelled
            pre *= rf(lam + mpf(1) / 2 + i, M) / rf(mpf(1) / 2, N) * (q[i] - q[max(N - 1, 0)])
            if N == 0:
                pre = mpf(1)                                               # T_0 = 1
            phi = mpf(1)
            if i <= N - 2:
                psi = mpf(0)
                term = mpf(1)
                for s in range(M - 1):
                    psi += term
                    term *= mpf(-M + s) * (2 - M + s) * (i + 1 + s) * (lam / 2 + 1 + i + s)
                    term /= (lam + 2 * i + 2 + s) * (mpf(3) / 2 - M + s) * ((3 - lam) / 2 - M + s) * (s + 1)
                phi = rf((lam - 1) / 2, M) * rf(mpf(-1) / 2, M) / (rf(lam + mpf(1) / 2 + i, M) * rf(mu + i, M)) * psi
                assert phi < 0
            kap.append(pre * phi)
            assert kap[-1] > 0
        ths = [mpf(0), pi, pi / 2, 2 * pi / n, 3 * pi / n] + [pi * mpf(rnd.random()) for _ in range(6)]
        for th in ths:
            Q = co[0] + 2 * sum(co[k] * cos(k * th) for k in range(1, N + 1))
            x = cos(th / 2)
            a, b, da, db = mpf(1), 2 * mu * x, mpf(1), 2 * mu
            R = kap[0]
            if N >= 1:
                R += kap[1] * (b / db) ** 2
            for l in range(2, N + 1):
                a, b = b, (2 * x * (l + mu - 1) * b - (l + 2 * mu - 2) * a) / l
                da, db = db, (2 * (l + mu - 1) * db - (l + 2 * mu - 2) * da) / l
                R += kap[l] * (b / db) ** 2
            R *= j + 1
            err = abs(Q - R) / co[0]
            worst = max(worst, err)
            r = Q / co[0]
            if low is None or r < low[0]:
                low = (r, n, j, th / pi)
            assert err < mpf(10) ** (-300), (n, j, nstr(th, 5), nstr(err, 5))
            assert Q > -co[0] * mpf(10) ** (-300)
            cnt += 1
    print('n=%d: j in %s OK  %.1fs' % (n, js, time.time() - t0))
    sys.stdout.flush()
print('%d points; largest |Q_j - (j+1) sum|/coefficient(0) = %s;  smallest Q_j/coefficient(0) = %s at n=%d j=%d theta/pi=%s' % (cnt, nstr(worst, 3), nstr(low[0], 5), low[1], low[2], nstr(low[3], 6)))
