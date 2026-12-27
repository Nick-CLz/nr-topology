# Checker L7: for which n does the paired Fejer test (Proposition prop:criterion, w(r) = r^{n-1}) prove rigidity for all systems
# E_k(x) = sum_j x_j^k g_k(|x_j|^2), g_k != 0 with nonnegative coefficients and deg g_k <= n-1-k ?
# Here |L_k| <= d_k tau with d_k = m-k, m = n-1, tau = |log(r/s)|, and for a given pair (r,s) all values |L_k| in [0, d_k tau] occur
# independently of each other (g_k = t^{m-k} gives d_k tau; r = 1/s and g_k = 1 + t^{m-k} gives 0). So the test works for all systems iff
#     V_min(tau,theta) = F_n(theta) + (cosh m tau - 1) - 2 sum_k c_k (cosh d_k tau - 1) (cos k theta)^-  > 0   for tau > 0 and all theta.
# Since cosh(a tau)-1 <= (a/m)^2 (cosh(m tau)-1) for 0 <= a <= m,   V_min >= F_n + (cosh m tau - 1)(1 - M_n(theta)/m^2),
#     M_n(theta) = 2 sum_k c_k d_k^2 (cos k theta)^- .
# Result: the test works exactly for n <= 5.
import math
from fractions import Fraction as Fr

def cheb(m, c):
    T = [Fr(1), c]
    for k in range(2, m + 1): T.append(2 * c * T[-1] - T[-2])
    return T

def max_M(n, N=512):
    """rigorous upper bound for max M_n/m^2 (exact arithmetic, cells in c = cos theta, linear interpolation with error term), and the value at theta = pi"""
    m = n - 1
    best = Fr(0)
    prev = cheb(m, Fr(-1))
    pi_val = sum(2 * Fr(n - k, n) * (m - k) ** 2 for k in range(1, n, 2)) / m ** 2
    for i in range(-N + 1, N + 1):
        cur = cheb(m, Fr(i, N))
        h = Fr(1, N) ** 2 / 8
        s = sum(2 * Fr(n - k, n) * (m - k) ** 2 * max(Fr(0), max(-prev[k], -cur[k]) + Fr(k * k * (k * k - 1), 3) * h) for k in range(1, n)) / m ** 2
        best = max(best, s); prev = cur
    return best, pi_val

print('A. V_min >= F_n + (cosh m tau - 1)(1 - M_n/m^2)')
for n in range(3, 8):
    b, p = max_M(n)
    print('   n = %d: M_n/m^2 = %s = %.5f at theta = pi, rigorous bound max M_n/m^2 <= %.5f  %s' % (n, p, float(p), float(b), '-> the test works' if b < 1 else ''))
a1, a2, a3 = (2 * Fr(5 - k, 5) * Fr(4 - k, 4) ** 2 for k in (1, 2, 3))
print('   n = 5 by hand: M_5/16 = %s (cos t)^- + %s (cos 2t)^- + %s (cos 3t)^-; cos 2t >= 0: <= %.4f; cos 2t < 0 (|cos t| < 1/sqrt 2): < %.5f' % (a1, a2, a3, a1 + a3, float(a1) * math.sqrt(.5) + float(a2 + a3)))

print('B. n >= 6: at a zero theta_0 of F_n (n even: pi, n odd: pi - pi/n) take g_1 = t^{n-2} and |L_k| = 0 for k >= 2 (g_k = 1 + t^{m-k}, r = 1/s).')
print('   V = (tau^2/2)(m^2 - 2 c_1 (m-1)^2 |cos theta_0|) + O(tau^4), and R(n) = 2(1-1/n)((n-2)/(n-1))^2 |cos theta_0| increases with n for even and for odd n:')
R = lambda n: float(2 * Fr(n - 1, n) * Fr(n - 2, n - 1) ** 2) * (1.0 if n % 2 == 0 else math.cos(math.pi / n))
print('   ' + ', '.join('R(%d) = %.4f' % (n, R(n)) for n in range(4, 13)))
assert 2 * Fr(5, 6) * Fr(4, 5) ** 2 > 1                                                      # R(6) > 1
assert 1 - Fr(22, 49) ** 2 / 2 > Fr(899, 1000) and 2 * Fr(6, 7) * Fr(5, 6) ** 2 * Fr(899, 1000) > 1   # R(7) > 1, since pi < 22/7, cos y >= 1 - y^2/2
print('   R(6) > 1 and R(7) > 1 confirmed with rational bounds, so R(n) > 1 for all n >= 6')

print('C. explicit pairs with V < 0:')
def V(n, tau, th, L):
    m = n - 1
    return math.cosh(m * tau) + 2 * sum((1 - k / n) * math.cosh(L[k]) * math.cos(k * th) for k in range(1, n))
# n = 6, theta = pi, exact values
ch = lambda q, j: (q ** j + q ** -j) / 2
def V6(q, active):
    return ch(q, 5) + 2 * sum(Fr(6 - k, 6) * (ch(q, 5 - k) if k in active else 1) * (-1) ** k for k in range(1, 6))
v, v2 = V6(Fr(11, 10), (1,)), V6(Fr(3, 2), (1, 3, 5))
assert v < 0 and v2 < 0
print('   n = 6, theta = pi: V = %.6f for r/s = 11/10 and only L_1 != 0;  V = %.5f for r/s = 3/2 and L_k = d_k tau for all odd k' % (float(v), float(v2)))
for n in range(3, 13):
    m = n - 1; best = (1e9,)
    for i in range(0, 181):
        th = math.pi * i / 180
        for j in range(1, 120):
            tau = .02 * j * 4 / m
            val = V(n, tau, th, [0] + [(m - k) * tau if math.cos(k * th) < 0 else 0 for k in range(1, n)]) / (math.cosh(m * tau) - 1)
            if val < best[0]: best = (val, tau, i)
    print('   n = %2d: min V_min/(cosh m tau - 1) on a grid = %8.4f at tau = %.3f, theta = %d deg' % (n, best[0], best[1], best[2]))
