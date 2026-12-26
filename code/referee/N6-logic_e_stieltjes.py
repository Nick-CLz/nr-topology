# N6-logic, script e: what step 4 of notes/NEGATIVE-SHIFTS-handoff.md takes from Remark 7.2 (rem:second) of the paper,
# "pointwise in y":   for C = 2 cosh y > 2 and 0 <= k < m,
#     beta_k(C)/(m^2-k^2) = (coth y / pi) * int_0^inf  4^m sqrt(s) |psi(y; i sqrt s)|^-2 / ((s+m^2)(s+k^2)) ds ,
# so that these numbers are the Fourier coefficients of a positive function (1/(s+k^2) are the Fourier
# coefficients of pi cosh(sqrt s (pi - theta))/(sqrt s sinh(pi sqrt s)) > 0).
# The remark displays the formula for chi(y; nu) before the integration over y; the proof of Proposition 9.3 (ii)
# uses it in exactly this pointwise form.  Here the formula is tested numerically (it is not proved here):
#   1. beta_k(C) = coth(y) b(y; k^2),  b = d/dy log u(y; sqrt nu);
#   2. the Wronskian of psi(.; i sqrt s) and its conjugate is 2 i sqrt(s) 4^p;
#   3. the integral representation, for squares nu = k^2 and for one value of nu that is not a square;
#   4. the Fourier coefficients of the positive function.
# Run time: about 20 s.
import mpmath as mp
from math import factorial
mp.mp.dps = 22

def gk(m, k, C):
    return sum(mp.mpf(factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))) * C ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
def dgk(m, k, C):
    return sum(mp.mpf(factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))) * (m - 2 * l - k) * C ** (m - 2 * l - k - 1)
               for l in range((m - k) // 2 + 1) if m - 2 * l - k > 0)
def u(p, y, kap):
    return mp.exp((p - kap) * y) * mp.hyp2f1(-p, kap - p, kap + 1, mp.exp(-2 * y))
def psi(p, y, kap):
    return u(p, y, kap) / mp.sinh(y) ** p
def b(p, y, nu):
    return mp.re(mp.diff(lambda t: mp.log(u(p, t, mp.sqrt(nu))), y))

worst = {1: 0, 2: 0, 3: 0, 4: 0}
for m in (2, 3, 6):
    p = m
    for C in (mp.mpf('2.05'), mp.mpf('2.5'), mp.mpf(4), mp.mpf(30)):
        y = mp.acosh(C / 2)
        # 2. Wronskian
        for s in (mp.mpf('0.3'), mp.mpf(7)):
            f = lambda t: psi(p, t, 1j * mp.sqrt(s))
            W = f(y) * mp.conj(mp.diff(f, y)) - mp.diff(f, y) * mp.conj(f(y))
            worst[2] = max(worst[2], abs(W / (2j * mp.sqrt(s) * 4 ** p) - 1))
        def rep(nu):
            g = lambda sg: 4 ** p * 2 * sg * sg / abs(psi(p, y, 1j * sg)) ** 2 / ((sg * sg + p * p) * (sg * sg + nu))
            return mp.quad(g, [0, 1, 4, 16, 64, 256, mp.inf]) / mp.pi
        for k in range(0, m):
            bk = C * dgk(m, k, C) / gk(m, k, C)
            worst[1] = max(worst[1], abs(bk / (mp.coth(y) * b(p, y, mp.mpf(k * k))) - 1))
            worst[3] = max(worst[3], abs(mp.coth(y) * rep(mp.mpf(k * k)) / (bk / (m * m - k * k)) - 1))
        nu = mp.mpf('2.5')
        worst[3] = max(worst[3], abs(rep(nu) / (b(p, y, nu) / (p * p - nu)) - 1))
    print('m=%d done' % m)
for s in (mp.mpf('0.2'), mp.mpf(3)):
    for k in (0, 1, 5):
        fc = mp.quad(lambda th: mp.pi * mp.cosh(mp.sqrt(s) * (mp.pi - th)) / (mp.sqrt(s) * mp.sinh(mp.pi * mp.sqrt(s))) * mp.cos(k * th), [0, mp.pi, 2 * mp.pi]) / (2 * mp.pi)
        worst[4] = max(worst[4], abs(fc * (s + k * k) - 1))
print('1. beta_k(C) = coth(y) b(y;k^2):                         largest relative deviation', mp.nstr(worst[1], 3))
print('2. Wronskian of psi(.; i sqrt s) and its conjugate = 2i sqrt(s) 4^p:     ', mp.nstr(worst[2], 3))
print('3. integral representation of b(y;nu)/(p^2-nu) (nu = k^2 and nu = 2.5):  ', mp.nstr(worst[3], 3))
print('4. Fourier coefficients of pi cosh(sqrt s (pi-theta))/(sqrt s sinh(pi sqrt s)) are 1/(s+k^2):', mp.nstr(worst[4], 3))
print('ALL SMALL' if max(worst.values()) < mp.mpf(10) ** -8 else 'DEVIATION FOUND')
