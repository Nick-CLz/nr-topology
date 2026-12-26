# (S*):  2 * sum_{0<k<m, m-k odd} c_k alpha_k  <  m(m-1)/(2m-1),   alpha_k = max( 2j(2m-j)/(m(3m-1)), j/m ),  j = m-k,  c_k = (j+1)/(m+1).   EXACT.
from fractions import Fraction as F
worst = None; first_ok = None
for m in range(2, 3001):
    s = F(0)
    for j in range(1, m, 2):
        al = max(F(2 * j * (2 * m - j), m * (3 * m - 1)), F(j, m)); assert 0 <= al <= 1
        s += 2 * F(j + 1, m + 1) * al
    rhs = F(m * (m - 1), 2 * m - 1); ratio = s / rhs
    if ratio < 1 and first_ok is None: first_ok = m
    if ratio >= 1: first_ok = None
    if m >= 29 and (worst is None or ratio > worst[0]): worst = (ratio, m)
    if m in (2, 3, 4, 5, 9, 14, 29, 30, 100, 1000, 3000): print(m, float(ratio))
print('holds for all m >=', first_ok, 'up to 3000; largest ratio for m >= 29:', float(worst[0]), 'at m =', worst[1])
