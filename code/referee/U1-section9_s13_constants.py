# U1 / s13: exact constants of Section 9.4; rigorous (interval) proof of the negativity claim for J = 1, 2 <= m <= 7; Steps 2, 4, 5 at very extreme points with 80 digits
from fractions import Fraction as F
import mpmath as mp, random, time
t0 = time.time()
# --- Section 9.4
for m in range(2, 3000):
    n = m + 1; assert F(m) - F(m*(m + 1), 2*n)*1 == F(m, 2)                                     # sum_{k=1}^m (1-k/n) = m - m(m+1)/(2n) = m/2
    if m < 60:
        c = [1 - F(k, n) for k in range(n)]; assert sum(c[1:]) == F(m, 2) and 2*sum(c[1:m]) == m - F(2, m + 1) and c[1] + c[2 if m >= 2 else 1] == F(2*m - 1, m + 1)
assert F(3, 2)**14 < F(1548, 1000)**13                                                         # (3/2)^{14/13} < 1.548
r = F(774, 1000); br = lambda m: F(m, 2**(m + 1)) + F(2*m - 1, m + 1)*r**m + F(1, 4)
print('bracket, m = 8:', float(br(8)), ' < 0.481:', br(8) < F(481, 1000)); assert br(8) < F(481, 1000)
assert all(F((2*m + 1)*(m + 1), (m + 2)*(2*m - 1)) == 1 + F(3, 2*m*m + 3*m - 2) for m in range(1, 500)) and F(17*9, 10*15) == F(153, 150) and F(153, 150)*r < 1
assert all(F(m + 1, 2**(m + 2)) < F(m, 2**(m + 1)) for m in range(2, 500)) and 2*8 - 3 == 13 and 1 + F(1, 13) == F(14, 13)
# with the sharper of the two bounds for each k the estimate e^{L_k-m tau} <= 2^-k (k >= 3), rho^m (k = 1, 2); is the bound rho^m really needed?  (2^-1+2^-2 alone would give)
print('with 2^-k for all k one would get c_1/2+c_2/4+1/4+m/2^{m+1} =', float(F(8, 9)/2 + F(7, 9)/4 + F(1, 4) + F(8, 512)), '(> 1/2, so the other bound for k = 1, 2 is needed)')
# --- J = 1, limit zeta -> 0 and a definite small zeta: interval arithmetic
from mpmath import iv
iv.dps = 40
for m in range(2, 8):
    ths = [mp.pi*j/600 for j in range(601)]; w = [(1 - mp.mpf(k)/(m + 1))*mp.sqrt(m*m - k*k)*(2 if k else 1) for k in range(m + 1)]; best = min(ths, key=lambda t: mp.fsum(a*mp.cos(k*t) for k, a in enumerate(w)))
    q = mp.nstr(best, 12); th = iv.mpf(q)
    for ze in ('1e-3', '1e-6', '1e-30'):
        z = iv.mpf(ze); s = iv.mpf(0)
        for k in range(m + 1): a2 = iv.mpf(m*m - k*k); s += (iv.mpf(m + 1 - k)/(m + 1))*a2/(m + iv.sqrt(k*k + 4/z**2*a2))*(2 if k else 1)*iv.cos(k*th)
        s = s/z; assert s.b < 0, (m, ze, s)
    print(f'  J = 1, m = {m}: sum/zeta at theta = {q} is negative for zeta = 1e-3, 1e-6, 1e-30; for 1e-30 it is in [{mp.nstr(mp.mpf(s.a), 8)}, {mp.nstr(mp.mpf(s.b), 8)}]')
# --- extreme points
mp.mp.dps = 80; random.seed(4); lo = {}
def parts(x, r, nu):
    t = (1 - x)*(1 + x); S = mp.sqrt(t + (r*x)**2); u = r/S; sg = 1 + u; la = 1 + r; Om = x*sg - (nu - 2*x)*(sg - la*t) - x*x*(nu - x)*sg*(sg*(1 - u)/t + la); return t, S, u, sg, la, Om
def low(k, v, w):
    if k not in lo or v < lo[k][0]: lo[k] = (v, w)
rl = [mp.mpf(a) for a in ('1e-20', '1e-9', '1e-3', '0.05', '0.2346', '0.5', '0.999999', '1', '1.000001', '1.5', '1.999999', '2')]
xl = [mp.mpf(a) for a in ('1e-20', '1e-6', '0.01', '0.2', '0.4', '0.5', '0.5625', '0.57735', '0.57736', '0.6', '0.8', '0.95', '0.999', '0.9999999')] + [1 - mp.mpf(10)**(-j) for j in (12, 20, 30)] + [1/mp.sqrt(3)]
for m in (8, 9, 10**6):
    nu = 1 + mp.mpf(1)/m
    for x in xl:
        for ri in rl:
            t, S, u, si, li, Oi = parts(x, ri, nu)
            assert 0 <= si - li*t + mp.mpf(10)**(-60) and si - li*t <= mp.mpf(9)/8*x*x*si + mp.mpf(10)**(-60) and li <= 1.5*si + mp.mpf(10)**(-60)
            if 3*x*x <= 1: low('Omega/(x sigma), x^2 <= 1/3', Oi/(x*si), (m, mp.nstr(x, 5), mp.nstr(ri, 5)))
            for rj in rl:
                _, _, _, sj, lj, _ = parts(x, rj, nu); X = x*x*(nu - x)*(si*(sj/t - lj) + sj*(si/t - li)); assert X >= -mp.mpf(10)**(-50)*(1 + 1/t)
                if 3*x*x >= 1: low('(Omega_i+X_ij/2)/(x sigma_i), x^2 >= 1/3', (Oi + X/2)/(x*si), (m, mp.nstr(x, 5), mp.nstr(ri, 5), mp.nstr(rj, 5)))
for k, (v, w) in lo.items(): print('  extreme points:', k, 'smallest', mp.nstr(v, 6), 'at', w); assert v > 0
print(f'{time.time() - t0:.0f} s')
