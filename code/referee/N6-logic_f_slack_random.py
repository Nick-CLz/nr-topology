# N6-logic, script f: every link of the chain of step 3 of notes/NEGATIVE-SHIFTS-handoff.md (the handoff's own
# variant of the slack bound, which is not the argument of the team report P2) on random pairs C_2 < 2, with
# the true functions.  m = 7 (the smallest m for which the handoff claims its bound), 8, 29, 30, 31.
# Tested for each pair:  0 <= L_k - Lambda_k <= q (m-k odd),  L_k <= B_k <= B,  Lambda_0 <= L_0 <= B,
#   cosh L_k - cosh Lambda_k <= q sinh B_k <= q (B_k/B) sinh B,
#   cosh(m tau) - cosh(Lambda_0) >= cosh(B + lam q) - cosh B >= (sinh B/B) lam q (B + lam q/2),
#   S >= (q sinh B/B)[ q((m^2-mu_0^2)/2 - 2 Sig1) + p (m(m-mu_0) - 2 Sig2) ] >= the same with the Hermite-Hadamard
#   bound m^2(2m+3)/(12(m+1)) in place of Sig1 and Sig2  > 0.
# Numerical evidence only.  Run time: about 30 s.
import mpmath as mp, random
from math import factorial
mp.mp.dps = 40
random.seed(626)
half = mp.mpf(1) / 2
def gk(m, k, C):
    return sum(mp.mpf(factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))) * C ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
def ge(m, nu, C):
    r = mp.sqrt(mp.mpf(nu))
    return mp.hyp2f1((-m + r) / 2, (-m - r) / 2, half, mp.mpf(C) ** 2 / 4)
bad = {}
def test(name, cond, info):
    if not cond: bad.setdefault(name, []).append(info)
eps_ = mp.mpf(10) ** -30
for m in (7, 8, 29, 30, 31):
    n = m + 1
    c = [1 - mp.mpf(k) / n for k in range(m + 1)]
    mu = [mp.mpf(m * m - k * k) / (2 * m - 1) for k in range(m + 1)]
    lam = m - mu[0]
    odd = [k for k in range(1, m) if (m - k) % 2 == 1]
    Sig1 = sum(c[k] * mu[k] for k in odd); Sig2 = sum(c[k] * (m - k) for k in odd)
    HH = mp.mpf(m * m * (2 * m + 3)) / (12 * (m + 1))
    br1, br2 = (m * m - mu[0] ** 2) / 2 - 2 * Sig1, m * (m - mu[0]) - 2 * Sig2
    cr1, cr2 = (m * m - mu[0] ** 2) / 2 - 2 * HH, m * (m - mu[0]) - 2 * HH
    test('brackets with the Hermite-Hadamard bound are positive and below the exact ones', 0 < cr1 <= br1 and 0 < cr2 <= br2, m)
    npairs = 60 if m <= 8 else 36
    rmin = None; rmin2 = None
    for it in range(npairs):
        mode = it % 4
        if mode == 0:   C2 = mp.mpf(10) ** random.uniform(-4, 0.3)
        elif mode == 1: C2 = 2 - mp.mpf(10) ** random.uniform(-8, -0.5)
        elif mode == 2: C2 = mp.mpf(random.uniform(0.05, 1.99))
        else:           C2 = mp.mpf(10) ** random.uniform(-2, 0.29)
        tau = mp.mpf(10) ** random.uniform(-6, 0.9) if mode != 3 else mp.mpf(10) ** random.uniform(-3, -0.5) / m
        C1 = C2 * mp.exp(tau)
        if C2 >= 2: continue
        q = mp.log(min(C1, mp.mpf(2)) / C2); p = tau - q
        B = mu[0] * q + m * p
        Ctop = min(C1, mp.mpf(2))
        L = []; Lam = []
        for k in range(m + 1):
            Lk = mp.log(gk(m, k, C1) / gk(m, k, C2))
            Lamk = mp.log(ge(m, k * k, Ctop) / ge(m, k * k, C2)) + (mp.log(gk(m, k, C1) / gk(m, k, 2)) if C1 > 2 else 0)
            Bk = mu[k] * q + (m - k) * p
            L.append(Lk); Lam.append(Lamk)
            info = (m, mp.nstr(C2, 10), mp.nstr(C1, 10), k)
            tol = eps_ * (1 + abs(Lk))
            if (m - k) % 2 == 0:
                test('Lambda_k = L_k (m-k even)', abs(Lk - Lamk) <= tol, info)
            else:
                test('0 <= L_k - Lambda_k <= q (m-k odd)', -tol <= Lk - Lamk <= q + tol, info)
                test('cosh L_k - cosh Lambda_k <= q sinh B_k', mp.cosh(Lk) - mp.cosh(Lamk) <= q * mp.sinh(Bk) * (1 + eps_), info)
                test('q sinh B_k <= q (B_k/B) sinh B', mp.sinh(Bk) <= Bk / B * mp.sinh(B) * (1 + eps_), info)
            test('0 <= Lambda_k, L_k <= B_k <= B', Lamk >= -tol and Lk <= Bk + tol and Bk <= B + tol, info)
        info = (m, mp.nstr(C2, 10), mp.nstr(C1, 10))
        a0 = mp.cosh(m * tau) - mp.cosh(Lam[0]); a1 = mp.cosh(B + lam * q) - mp.cosh(B); a2 = mp.sinh(B) / B * lam * q * (B + lam * q / 2)
        test('cosh(m tau) - cosh(Lambda_0) >= cosh(B + lam q) - cosh B', a0 >= a1 * (1 - eps_), info)
        test('cosh(B + lam q) - cosh B >= (sinh B/B) lam q (B + lam q/2)', a1 >= a2 * (1 - eps_), info)
        S = a0 - 2 * sum(c[k] * (mp.cosh(L[k]) - mp.cosh(Lam[k])) for k in odd)
        low = q * mp.sinh(B) / B * (q * br1 + p * br2)
        low2 = q * mp.sinh(B) / B * (q * cr1 + p * cr2)
        test('S >= bound with exact Sig1, Sig2 >= bound with Hermite-Hadamard > 0', S >= low * (1 - eps_) and low >= low2 > 0, info + (mp.nstr(S, 5), mp.nstr(low, 5), mp.nstr(low2, 5)))
        r = low2 / S
        rmin = r if rmin is None or r < rmin else rmin
        r2 = S / (mp.cosh(m * tau) - 1)
        rmin2 = r2 if rmin2 is None or r2 < rmin2 else rmin2
    print('m=%-3d pairs: %d;  brackets exact (%.3f, %.3f), with Hermite-Hadamard (%.3f, %.3f);  min of [bound of the handoff]/S = %s;  min S/(cosh m tau - 1) = %s'
          % (m, npairs, br1, br2, cr1, cr2, mp.nstr(rmin, 4), mp.nstr(rmin2, 6)))
print('FAILED TESTS:', {k: (len(v), v[:3]) for k, v in bad.items()} if bad else 'none')
