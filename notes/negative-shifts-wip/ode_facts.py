# Numerical test of the Riccati-barrier facts for bN (0 < C < 2, 0 < v <= m^2).  NUMERICAL, 40 digits.
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp, random
from ing import bN
mp.mp.dps = 40; random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 7)
st = {}
def rec(k, val):
    st[k] = min(st.get(k, mp.inf), val)
N = 0
for t in range(260):
    m = random.choice([2, 3, 4, 5, 8, 13, 29, 30, 60, 150])
    C = 2 * mp.mpf(random.choice([random.random(), random.random() / m, 1 - random.random() / m, random.random() / mp.sqrt(m)]))
    if not (0 < C < 2): continue
    nu = m * m * mp.mpf(random.choice([random.random(), random.random() ** 4, 1 - random.random() ** 3 / m, 1 - random.random() / m ** 2]))
    v = m * m - nu; z = 4 / C ** 2 - 1
    if v <= 0: continue
    b = bN(C, m, nu)
    fb = lambda vv: bN(C, m, m * m - vv)
    bv = mp.diff(fb, v); bvv = mp.diff(fb, v, 2)
    e = v * bv / b; ev = bv / b + v * bvv / b - v * bv ** 2 / b ** 2       # d e / d v
    s = b * mp.sqrt(z / v); y = 1 / e - 1
    # Riccati and the e-equation (D = C d/dC)
    Db = C * mp.diff(lambda c: bN(c, m, nu), C)
    De = C * mp.diff(lambda c: (lambda bb, bbv: v * bbv / bb)(bN(c, m, nu), mp.diff(lambda vv: bN(c, m, m * m - vv), v)), C)
    rec('riccati residual (neg abs)', -abs(z * Db - (v - z * b * b - (2 * m - 1 - z) * b)) / (1 + abs(v)))
    rec('e-equation residual (neg abs)', -abs(z * De - ((v / b) * (1 - e) - z * b * e)) / (1 + abs(v / b)))
    rec('UB1: v/(zeta+1) - b > 0 (rel)', (v / (z + 1) - b) / b)
    rec('UB2: v/(zeta+(2m+1)/3) - b > 0 (rel)', (v / (z + mp.mpf(2 * m + 1) / 3) - b) / b)
    rec('Bsqrt: sqrt(v/zeta) - b > 0 (rel)', (mp.sqrt(v / z) - b) / b)
    rec('B: v - zeta b^2 - m b > 0 (rel v)', (v - z * b * b - m * b) / v)
    rec('N1: e - 1/2', e - mp.mpf(1) / 2); rec('N1: 1 - e', 1 - e)
    rec('e - 1/(1+s) > 0', e - 1 / (1 + s))
    rec('N2: 3v/(8m+4) - (1/e-1) > 0 (rel)', (3 * v / (8 * m + 4) - y) / (3 * v / (8 * m + 4)))
    rec('N3a: -de/dv > 0 (times v)', -ev * v)
    rec('N3b: e(1-e)/v + de/dv >= 0 (times v)', (e * (1 - e) / v + ev) * v)
    rec('Db >= 0', Db / b)
    N += 1
print('points', N)
for k, x in st.items(): print(f'{k:45s} min = {mp.nstr(x, 6)}')
