# Referee A8-rigour (k): signs of all Newton coefficients a_1..a_m of phi(k^2) = cosh L_k - 1 for large n (default n = 607) in the range that
# notes/STATUS.md calls the "gap regime" (n^{2/3} <~ e^y <~ n^{3/2}, near the diagonal) and at the radius where the matrix criterion fails.
# Fixed-point integers: phi(k^2) is computed to DIG digits; a_j = (-1)^j sum_i phi(nu_i)/prod_{l != i}(nu_i-nu_l) through the difference table.
# The table is evaluated twice, with phi rounded to DIG and to DIG-400 digits; both must give the same signs and agree to >= 20 digits.
# NUMERICAL (no enclosure of the rounding, but two precisions 400 digits apart).
# Usage: python3 A8-rigour_k_newton607.py n y2 mD DIG
import sys, time
import mpmath as mp

n = int(sys.argv[1]); m = n - 1
DIG = int(sys.argv[4])
t0 = time.time()
mp.mp.dps = DIG + 30
y2 = mp.mpf(sys.argv[2]); D = mp.mpf(sys.argv[3]) / m


def h_all(y):
    X = mp.exp(-2 * y)
    P = mp.mp.prec
    one = 1 << P
    x = int(mp.floor(X * one))
    # fixed point: t_b = C(m,b) X^b, h_k = e^{(m-k)y} sum_b t_b C(m,b+k)
    from math import comb
    C = [comb(m, b) for b in range(m + 1)]
    pw = [one]
    for _ in range(m):
        pw.append((pw[-1] * x) >> P)
    t = [C[b] * pw[b] for b in range(m + 1)]
    ey = mp.exp(y)
    out, e = [], mp.mpf(1)
    es = [mp.mpf(1)]
    for _ in range(m):
        es.append(es[-1] * ey)
    for k in range(m + 1):
        s = sum(t[b] * C[b + k] for b in range(m - k + 1))
        out.append(mp.mpf(s) / one * es[m - k])
    return out


h1, h2 = h_all(y2 + D), h_all(y2)
R = [a / b for a, b in zip(h1, h2)]
ph = [(r - 1) ** 2 / (2 * r) for r in R]
ph = [x / ph[0] for x in ph]


def signs(dig):
    mp.mp.dps = dig
    nodes = [(m - i) ** 2 for i in range(m + 1)]
    d = [+ph[m - i] for i in range(m + 1)]
    lead = [d[0]]
    for j in range(1, m + 1):
        d = [(d[i + 1] - d[i]) / (nodes[i + j] - nodes[i]) for i in range(len(d) - 1)]
        lead.append(d[0] if j % 2 == 0 else -d[0])
    return lead


A = signs(DIG); B = signs(DIG - 400)
mp.mp.dps = DIG                                   # compare at full precision
bad = [j for j in range(1, m + 1) if not A[j] > 0]
agree = min((-mp.log10(abs(a / b - 1)) if a != b else mp.mpf(DIG)) for a, b in zip(A[1:], B[1:]))
mp.mp.dps = 50
print(f"n={n} y2={sys.argv[2]} mD={sys.argv[3]}: a_1..a_{m} all > 0: {not bad}{'' if not bad else ' BAD '+str(bad[:10])}; a_0={mp.nstr(A[0],3)};"
      f" the two precisions ({DIG}, {DIG-400} digits) agree to at least {mp.nstr(agree,4)} digits; a_m/a_1 = {mp.nstr(A[m]/A[1],3)}   [{time.time()-t0:.0f}s]")
