"""R6-intro-evidence: exact checks of the paragraph "At infinity this is a theorem" (Section 10 of paper/main.tex).

(1) T_n := m^2 + 2 sum_{k=1}^{m-1} (-1)^k c_k (m-k)^2, c_k = 1 - k/n, m = n-1, in exact rational arithmetic;
    paper: T_n = (3n-4)/2 for n = 4, 100;  T_n = (3n-4)/2 + 1/(2n) for n = 19, 607.
    We also test the closed form  T_n = (3n-4)/2 + [n odd]/(2n)  for all 2 <= n <= 1500.
(2) Convexity of d'_k = c_k (cosh((m-k)D) - 1), 0 <= k <= m, d'_k = 0 for k > m: EXACT, with e^D = q rational
    (cosh(jD) = (q^j + q^-j)/2 is then rational).  Paper's formulas for the second differences are compared term by term.
(3) Lemma 4.1 identity for this sequence: Omega_inf(D,theta) = sum_j D'_j S_j(theta) (mpmath, 40 digits), and the
    lower bound Omega_inf >= D'_1.
(4) The limit (eq:Tn): Omega_inf(D,pi)/(cosh(mD)-1) -> T_n/m^2 as D -> 0 (mpmath, 40 digits), and whether the ratio
    increases with D (so that the infimum over D at theta = pi is the limit D -> 0).
(5) Value of the D -> 0 limit at the Fejer zeros: W_inf(theta_l) = (2m - n/2)/sin^2(pi l/n)  (exact identity check
    in mpmath) -- explains the minima of V_0/(cosh mD - 1) printed by scout_global.py for odd n.
Exact unless stated.  Run: python3 R6-intro-evidence_Tn_exact.py
"""
from fractions import Fraction as Fr
import mpmath as mp

mp.mp.dps = 40


def T_exact(n):
    m = n - 1
    return Fr(m * m) + 2 * sum(Fr((-1) ** k) * (1 - Fr(k, n)) * (m - k) ** 2 for k in range(1, m))


def T_closed(n):
    return Fr(3 * n - 4, 2) + (Fr(1, 2 * n) if n % 2 else 0)


def dprime_exact(n, q):
    """d'_k for k = 0..m+3 with e^D = q (Fraction)."""
    m = n - 1
    c = lambda k: 1 - Fr(k, n)
    w = lambda k: (q ** (m - k) + q ** (-(m - k))) / 2
    d = [c(k) * (w(k) - 1) for k in range(0, m + 1)] + [Fr(0)] * 3
    return d, c, w


print("(1) T_n in exact rational arithmetic")
for n in (4, 19, 100, 607):
    T = T_exact(n)
    m = n - 1
    print(f"   n={n:4d}: T_n = {T} ;  T_n - (3n-4)/2 = {T - Fr(3*n-4, 2)} ;  paper value "
          f"{'(3n-4)/2' if n % 2 == 0 else '(3n-4)/2 + 1/(2n)'} -> match: {T == T_closed(n)} ;"
          f"  T_n/(n-1)^2 = {float(T / m**2):.10g}")
bad = [n for n in range(2, 1501) if T_exact(n) != T_closed(n)]
print(f"   closed form T_n = (3n-4)/2 + [n odd]/(2n) for all 2 <= n <= 1500: mismatches = {bad}")

print("(2) exact convexity of d'_k (e^D = q rational)")
allok = True
cnt = 0
for n in (3, 4, 5, 6, 7, 19, 40, 100):
    m = n - 1
    for q in (Fr(1000001, 1000000), Fr(101, 100), Fr(11, 10), Fr(3, 2), Fr(2), Fr(7), Fr(50)):
        d, c, w = dprime_exact(n, q)
        for j in range(1, m + 3):
            Dj = d[j - 1] - 2 * d[j] + d[j + 1]
            if 1 <= j <= m - 1:
                paper = c(j) * (w(j - 1) - 2 * w(j) + w(j + 1)) + Fr(1, n) * (w(j - 1) - w(j + 1))
                ok = (Dj == paper) and Dj > 0
            elif j == m:
                paper = Fr(2, n) * ((q + 1 / q) / 2 - 1)
                ok = (Dj == paper) and Dj > 0
            else:
                ok = (Dj == 0)
            cnt += 1
            if not ok:
                allok = False
                print("   FAILURE at", n, q, j, Dj)
print(f"   {cnt} second differences checked exactly: formulas of the paper and signs all correct: {allok}")

print("(3) Lemma 4.1 identity and lower bound for Omega_inf (mpmath 40 digits)")
worst_id = mp.mpf(0)
worst_lb = mp.inf
for n in (3, 4, 7, 19, 100):
    m = n - 1
    for D in (mp.mpf('1e-3'), mp.mpf('0.05'), mp.mpf('0.4'), mp.mpf(2)):
        d = [(1 - mp.mpf(k) / n) * (mp.cosh((m - k) * D) - 1) for k in range(0, m + 1)] + [mp.mpf(0)] * 3
        Dj = [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, m + 2)]
        for i in range(0, 41):
            th = mp.pi * i / 40 if i else mp.mpf('1e-9')
            lhs = d[0] + 2 * mp.fsum(d[k] * mp.cos(k * th) for k in range(1, m + 1))
            rhs = mp.fsum(Dj[j - 1] * (mp.sin(j * th / 2) / mp.sin(th / 2)) ** 2 for j in range(1, m + 2))
            worst_id = max(worst_id, abs(lhs - rhs) / (1 + abs(lhs)))
            worst_lb = min(worst_lb, (lhs - Dj[0]) / Dj[0])
print(f"   max relative error of the identity: {mp.nstr(worst_id, 3)};  min over grid of (Omega_inf - D'_1)/D'_1 = {mp.nstr(worst_lb, 5)} (must be >= 0)")

print("(4) limit (eq:Tn) and monotonicity in D of Omega_inf(D,pi)/(cosh mD - 1)")
for n in (4, 19, 100, 607):
    m = n - 1
    lim = mp.mpf(T_exact(n).numerator) / T_exact(n).denominator / m ** 2
    vals = []
    for mD in ('1e-8', '1e-4', '0.01', '0.1', '1', '4', '16'):
        D = mp.mpf(mD) / m
        num = (mp.cosh(m * D) - 1) + 2 * mp.fsum((-1) ** k * (1 - mp.mpf(k) / n) * (mp.cosh((m - k) * D) - 1) for k in range(1, m))
        vals.append(num / (mp.cosh(m * D) - 1))
    mono = all(vals[i] < vals[i + 1] for i in range(len(vals) - 1))
    print(f"   n={n:4d}: T_n/m^2 = {mp.nstr(lim, 10)};  ratio at mD=1e-8: {mp.nstr(vals[0], 10)}, mD=0.01: {mp.nstr(vals[2], 10)}, "
          f"mD=1: {mp.nstr(vals[4], 8)}, mD=16: {mp.nstr(vals[6], 8)};  increasing in D on this list: {mono}")

print("(5) D -> 0 limit at the Fejer zeros: W_inf(theta_l)/m^2 with W_inf = m^2 + 2 sum c_k (m-k)^2 cos(k theta)")
for n in (19, 100, 606, 607, 608):
    m = n - 1
    worst = mp.mpf(0)
    best = (mp.inf, None)
    for l in range(1, n):
        th = 2 * mp.pi * l / n
        if n > 200 and not (l in (1, 2, n // 3, n // 2 - 1, n // 2, n // 2 + 1, n - 1)):
            continue
        W = m * m + 2 * mp.fsum((1 - mp.mpf(k) / n) * (m - k) ** 2 * mp.cos(k * th) for k in range(1, m + 1))
        formula = (2 * m - mp.mpf(n) / 2) / mp.sin(mp.pi * l / n) ** 2
        worst = max(worst, abs(W - formula) / formula)
        if W / m ** 2 < best[0]:
            best = (W / m ** 2, l)
    print(f"   n={n:4d}: max rel. error of W_inf(theta_l) = (2m - n/2)/sin^2(pi l/n): {mp.nstr(worst, 3)};"
          f"  min_l W_inf/m^2 = {mp.nstr(best[0], 8)} at l={best[1]}  (compare scout_global: min V/(cosh mD - 1))")
