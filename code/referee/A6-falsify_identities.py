#!/usr/bin/env python3
"""A6-falsify, extra: exact tests of the identities DISPLAYED in Step 1 and Step 3 of notes/PROOF-all-n.md, at random rational
parameters (exact fractions; polynomial identities in t or x are compared coefficientwise or at more points than the degree).

 S1  recurrence a_b 4b(b+kappa) = a_{b-1} 4(m-b+1)(m-kappa-b+1) and the ODE u'' - 2m coth(y) u' + (m^2-kappa^2) u = 0 (coefficientwise)
 a1  sum g(k) e^{ik theta} = (lam)_N (lam+1/2)_N/(N! (1/2)_N) 2F1(-N, N+lam; lam+1/2; t),  g(k) = (lam)_{N-k}(lam)_{N+k}/((N-k)!(N+k)!)
 a2  sum |k| g(k) e^{ik theta} = (lam)_N (lam)_{N+1}/(lam N! (N-1)!) 3F2(-N, N+lam, 1; 1/2, lam+1; t)
 a3  tt(k) P_s(k) - tt(k+1) P_s(k+1) = g(k) p_s(k) [2(lam+s)k^2 - 2 s N (N+lam)],  A_{s+1} = (s+1)(N-s)(N+lam+s)/(lam+s+1) A_s, A_0 = tt(1)/(2 lam)
 a4  lam T_N = (lam+N) sum g(k) e^{ik theta} - sum |k| g(k) e^{ik theta}
 b1  Clausen: [C_i^{(mu)}(cos phi)/C_i^{(mu)}(1)]^2 = 3F2(-i, i+2mu, mu; 2mu, mu+1/2; sin^2 phi)
 b2  inversion: a_s t^s = sum_{i<=s} (-1)^i binom(s,i)/((gam+i)_i (gam+2i+1)_{s-i}) 3F2_i(t)
 c1  Phi_1 = (1/2+i)_M/(lam+1/2+i)_M Phi_2
 d1  Phi_1 = ((lam-1)/2)_M (-1/2)_M/((lam+1/2+i)_M ((lam+1)/2+i)_M) Psi  (M >= 2)
usage: python3 A6-falsify_identities.py [samples] [seed]
"""
import sys, math, random, time
from fractions import Fraction as Fr

h = Fr(1, 2)


def P(a, s):
    r = Fr(1)
    for i in range(s): r *= a + i
    return r


def hyp(num, den, x, terms):
    s = Fr(0); t = Fr(1)
    for r in range(terms + 1):
        s += t
        for a in num: t *= a + r
        for b in den:
            if b + r == 0: return s if t == 0 else None
            t /= b + r
        t = t * x / (r + 1)
    return s


def main():
    S = int(sys.argv[1]) if len(sys.argv) > 1 else 40; rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    cnt = {}; bad = {}; t0 = time.time()

    def chk(name, ok):
        cnt[name] = cnt.get(name, 0) + 1
        if not ok: bad[name] = bad.get(name, 0) + 1
    f = math.factorial
    for _ in range(S):
        m = rng.randint(1, 25); kap = Fr(rng.randint(0, 40 * m), 40)
        a = [Fr(1)]
        for b in range(1, m + 2): a.append(a[-1] * (b - 1 - m) * (kap - m + b - 1) / ((kap + b) * b))
        for b in range(1, m + 2): chk('S1 recurrence', a[b] * 4 * b * (b + kap) == a[b - 1] * 4 * (m - b + 1) * (m - kap - b + 1))
        # ODE times (1 - e^{-2y}): coefficient of e^{(m-kappa-2b) y}
        for b in range(0, m + 2):
            p = m - kap - 2 * b; q = p + 2
            v = a[b] * (p * p - 2 * m * p + m * m - kap * kap) - (a[b - 1] * (q * q + 2 * m * q + m * m - kap * kap) if b else 0)
            chk('S1 ODE', v == 0)
        N = rng.randint(1, 22); lam = rng.choice([Fr(1), 1 + Fr(rng.randint(0, 300), rng.randint(1, 30)), Fr(rng.randint(1, 40)), Fr(rng.randint(1, 99), 100)])
        g = lambda k: P(lam, N - k) * P(lam, N + k) / (f(N - k) * f(N + k))
        G = [g(k) for k in range(N + 1)]
        for _ in range(3):
            x = Fr(rng.randint(-30, 30), 30); t = 1 - x * x; c = 2 * x * x - 1; T = [Fr(1), c]
            for k in range(1, N): T.append(2 * c * T[k] - T[k - 1])
            s0 = G[0] + 2 * sum(G[k] * T[k] for k in range(1, N + 1)); s1 = 2 * sum(k * G[k] * T[k] for k in range(1, N + 1))
            chk('a1', s0 == P(lam, N) * P(lam + h, N) / (f(N) * P(h, N)) * hyp([-N, N + lam], [lam + h], t, N))
            chk('a2', s1 == P(lam, N) * P(lam, N + 1) / (lam * f(N) * f(N - 1)) * hyp([-N, N + lam, 1], [h, lam + 1], t, N))
            TN = sum(P(lam + 1, N - k) * P(lam, N + k) / (f(N - k) * f(N + k)) * T[k] * (2 if k else 1) for k in range(N + 1))
            chk('a4', lam * TN == (lam + N) * s0 - s1)
        tt = lambda k: (N + k) * (N - k + lam) * G[k] if k <= N else Fr(0)
        ps = lambda s, k: Fr(f(k + s - 1), f(k - s)) if k >= max(s, 1) else Fr(0)
        A = []
        for s in range(0, N + 1):
            A.append(sum(k * k * G[k] * ps(s, k) for k in range(max(1, s), N + 1)))
            for k in range(max(1, s), N + 1):
                nxt = tt(k + 1) * (k + 1 - s) * ps(s, k + 1) if k < N else 0
                chk('a3 telescoping', tt(k) * (k - s) * ps(s, k) - nxt == G[k] * ps(s, k) * (2 * (lam + s) * k * k - 2 * s * N * (N + lam)))
        chk('a3 A_0', A[0] == tt(1) / (2 * lam))
        for s in range(0, N): chk('a3 A_s', A[s + 1] == (s + 1) * (N - s) * (N + lam + s) / (lam + s + 1) * A[s])
        # Clausen and inversion
        mu = (lam + 1) / 2; gam = 2 * mu; i = rng.randint(0, 14); x = Fr(rng.randint(-25, 25), 25); t = 1 - x * x
        Z = [Fr(1), x]
        for r in range(1, i): Z.append(((2 * r + gam) * x * Z[r] - r * Z[r - 1]) / (r + gam))
        F = lambda i, t: hyp([-i, i + gam, mu], [gam, mu + h], t, i)
        chk('b1 Clausen', Z[i] ** 2 == F(i, t))
        s = rng.randint(0, 12); as_ = P(mu, s) / (P(gam, s) * P(mu + h, s))
        chk('b2 inversion', as_ * t ** s == sum((-1) ** i * math.comb(s, i) / (P(gam + i, i) * P(gam + 2 * i + 1, s - i)) * F(i, t) for i in range(s + 1)))
        for i in range(N + 1):
            M = N - i; den = [(lam + 1) / 2 + i, lam + 2 * i + 2]
            p1 = hyp([-M, N + lam + i, lam + 1 + i, lam / 2 + 1 + i], [lam + h + i] + den, Fr(1), M)
            p2 = hyp([-M, N + lam + i, 1 + i, lam / 2 + 1 + i], [h + i] + den, Fr(1), M)
            chk('c1', p1 == P(h + i, M) / P(lam + h + i, M) * p2)
            if M >= 2:
                q = hyp([-M, 2 - M, i + 1, lam / 2 + 1 + i], [lam + 2 * i + 2, Fr(3, 2) - M, (3 - lam) / 2 - M], Fr(1), M - 2)
                if q is not None: chk('d1', p1 == P((lam - 1) / 2, M) * P(-h, M) / (P(lam + h + i, M) * P((lam + 1) / 2 + i, M)) * q)
    print('identities tested exactly (number of tests / failures):')
    for k in cnt: print('   %-16s %6d / %d' % (k, cnt[k], bad.get(k, 0)))
    print('%.1fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
