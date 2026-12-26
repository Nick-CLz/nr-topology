# Is the crude lower bound S_low(sigma, rho) positive?  NUMERICAL (mpmath 30 digits because of large cosh).
import mpmath as mp, sys
mp.mp.dps = 30
def Slow(m, sg, rho):
    n = m + 1; th0 = mp.mpf(m) / (2 * m - 1)
    tot = mp.cosh(m * (sg + rho)) - mp.cosh(m * th0 * sg + m * rho)
    disc = mp.mpf(0)
    for k in range(1, m):
        if (m - k) % 2 == 1:
            lam = mp.mpf((m - k) * (m + k)) / (2 * m - 1)
            disc += (1 - mp.mpf(k) / n) * mp.sinh(lam * sg + (m - k) * rho)
    return tot, 2 * sg * disc
for m in (2, 3, 4, 5, 8, 12, 29, 30, 31, 60, 200):
    worst = (mp.inf, None)
    for i in range(-40, 21):
        sg = mp.mpf(10) ** (mp.mpf(i) / 10) / m          # m*sigma from 1e-4 to 100
        for j in [None] + list(range(-40, 21)):
            rho = mp.mpf(0) if j is None else mp.mpf(10) ** (mp.mpf(j) / 10) / m
            tot, disc = Slow(m, sg, rho)
            r = (tot - disc) / tot
            if r < worst[0]: worst = (r, (float(m * sg), float(m * rho)))
    print(f'm={m:4d}  min of (slack - discrepancy)/slack = {mp.nstr(worst[0], 5)}  at (m sigma, m rho) = {worst[1]}')
