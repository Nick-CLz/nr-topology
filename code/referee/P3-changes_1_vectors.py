#!/usr/bin/env python3
"""P3-changes, part 1: the vectors behind Proposition prop:degree(ii) of the new version of paper/main.tex, checked independently.

    python3 P3-changes_1_vectors.py [FILE.tex] [degree_examples.json]

Defaults: paper/main.tex and code/degree_examples.json of this repository.  Nothing is written.

(a) RIGOROUS: ball arithmetic with integers (midpoint and radius, 2^-320 as unit), written for this check, not taken from
    check_proof.py.  For every vector ALL sums S_{k,p}, 1 <= k <= m-1, 0 <= p <= m-k, are enclosed; for every k one of them must be
    certainly positive and one certainly negative.  The radius that is defined by S_{m,0} = 0 is enclosed by a sign change.
(b) The same for the vector printed in the paper (N = 59, m = 58), which is read from the table in the TeX file.
(c) Which n are covered (all n from the smallest one on), by the union of the intervals [dN+1, dN+d], d = 2^i.
(d) NUMERICAL: for some n the point x in C^n and polynomials g_k (three positive coefficients) are built and E_k(x) is evaluated.
(e) RIGOROUS, not claimed in the paper: the c equal coordinates a may be replaced by c different positive numbers (steps of 10^-10); all
    conditions remain true.  So for 45 <= n <= 118 the zero can be chosen with pairwise different coordinates.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')
import json, math, re, sys, time

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(os.path.dirname(here))
TEX = sys.argv[1] if len(sys.argv) > 1 else os.path.join(root, 'paper', 'main.tex')
JSN = sys.argv[2] if len(sys.argv) > 2 else os.path.join(root, 'code', 'degree_examples.json')
P = 320
ONE = 1 << P

# ---- balls (m, r): all real numbers t with |t - m/2^P| <= r/2^P
def mul(x, y):
    return (x[0] * y[0]) >> P, ((abs(x[0]) * y[1] + abs(y[0]) * x[1] + x[1] * y[1]) >> P) + 2
def add(x, y): return x[0] + y[0], x[1] + y[1]
def sub(x, y): return x[0] - y[0], x[1] + y[1]
def smul(c, x): return c * x[0], abs(c) * x[1]
def quo(a, b):                      # a/b for integers, b > 0
    return (a << P) // b, 1
def powers(x, q):                   # x^0, ..., x^q
    L = [(ONE, 0)]
    for _ in range(q): L.append(mul(L[-1], x))
    return L

def verify(N, m, c, A, R0, pairs, free, D, split=False):
    """pairs: (R, T), r = R/D, tan(psi/2) = T/D; returns the smallest normalized margin, number of sums, the radius `free`.
    split: the positive coordinates are the c different numbers (A - c//2 + i)/D, i = 0..c-1, instead of c times A/D"""
    assert m in (N - 1, N) and c >= 1 and N == c + 2 * len(pairs) + (1 if R0 else 0)
    assert 0 < A and all(R > 0 and T > 0 for R, T in pairs)
    # cos(k psi_j) by complex powers of (D^2 - T^2 + 2 i D T)/(D^2 + T^2)
    cosk = []
    for R, T in pairs:
        q = D * D + T * T; u, v = quo(D * D - T * T, q), quo(2 * D * T, q)
        x, y = (ONE, 0), (0, 0); L = [x]
        for k in range(m):
            x, y = sub(mul(x, u), mul(y, v)), add(mul(x, v), mul(y, u)); L.append(x)
        cosk.append(L)
    sgn = lambda k: -1 if k % 2 else 1
    if split:                       # pa[e] = sum of the e-th powers of the positive coordinates
        L = [powers(quo(A - c // 2 + i, D), 2 * m) for i in range(c)]; pa = [(sum(l[e][0] for l in L), sum(l[e][1] for l in L)) for e in range(2 * m + 1)]
    else: pa = [smul(c, z) for z in powers(quo(A, D), 2 * m)]
    p0 = powers(quo(R0, D), 2 * m) if R0 else None
    # the free radius: S_{m,0} is a strictly monotone function of it
    rest = pa[m]
    if R0: rest = add(rest, smul(sgn(m), p0[m]))
    for j, (R, T) in enumerate(pairs):
        if j != free: rest = add(rest, smul(2 * sgn(m), mul(powers(quo(R, D), m)[m], cosk[j][m])))
    cf = smul(2 * sgn(m), cosk[free][m])
    def side(x):                    # sign of S_{m,0} for the radius x/2^P, 0 if undecided
        s = add(rest, mul(cf, powers((x, 0), m)[m])); return 1 if s[0] > s[1] else -1 if s[0] < -s[1] else 0
    lo, hi = 0, 2 * ONE; a, b = side(lo), side(hi); assert a * b == -1
    while hi - lo > 1 << 80:        # interval of length 2^-240
        x = (lo + hi) >> 1; t = side(x); assert t != 0
        if t == a: lo = x
        else: hi = x
    rf = ((lo + hi) >> 1, ((hi - lo) >> 1) + 1)
    assert abs(rf[0] * D - pairs[free][0] * ONE) < (10 ** 3) * ONE          # the listed approximation is good
    rad = [quo(R, D) if j != free else rf for j, (R, T) in enumerate(pairs)]
    pw = [powers(r, 2 * m) for r in rad]
    # not all moduli are equal
    au = quo(A, D); assert any(abs(r[0] - au[0]) > r[1] + au[1] for r in rad)
    worst, cnt = 9.0, 0
    for k in range(1, m):
        best = [-9.0, 9.0]; sure = [False, False]
        for p in range(0, m - k + 1):
            e = k + 2 * p; s = pa[e]; w = pa[e][0]
            t = (0, 0)
            if R0: t = add(t, p0[e]); w += p0[e][0]
            for j in range(len(pairs)):
                t = add(t, smul(2, mul(pw[j][e], cosk[j][k]))); w += 2 * pw[j][e][0]
            s = add(s, smul(sgn(k), t)); cnt += 1; q = (s[0] << 60) // w / 2.0 ** 60
            if s[0] > s[1]: sure[0] = True; best[0] = max(best[0], q)
            if s[0] < -s[1]: sure[1] = True; best[1] = min(best[1], q)
        assert all(sure), (N, m, k)
        worst = min(worst, best[0], -best[1])
    return worst, cnt, rf

t0 = time.time()
J = json.load(open(JSN, encoding='utf-8')); D = J['unit']
res = {}; total = 0
for ex in J['examples']:
    N, m = ex['N'], ex['order']; assert (N, m) not in res
    w, c, rf = verify(N, m, ex['positive'][0], ex['positive'][1], ex['negative'], ex['pairs'], ex['free'], D)
    res[N, m] = (w, rf, ex); total += c
full = sorted(N for N, m in res if m == N); less = sorted(N for N, m in res if m == N - 1)
assert full == list(range(59, 118)) and less == list(range(45, 60))
print(f'(a) {len(res)} vectors, order N for N = {full[0]}..{full[-1]}, order N-1 for N = {less[0]}..{less[-1]}: all conditions hold; '
      f'{total} sums enclosed; smallest normalized margins {min(res[N, N][0] for N in full):.2e} and {min(res[N, N - 1][0] for N in less):.2e}; {time.time() - t0:.0f} s')
print(f'    vectors with a negative coordinate: {sum(1 for v in res.values() if v[2]["negative"])} of {len(res)}')

# ---- (b) the table in the paper
tex = open(TEX, encoding='utf-8').read()
i = tex.index(r'For $N=59$ and $m=58$, for example'); part = tex[i:tex.index(r'\end{array}', i)]
c = int(re.search(r'\$c=(\d+)\$', part).group(1)); A = re.search(r'\$a=([0-9.]+)\$', part).group(1); npairs = int(re.search(r'\$(\d+)\$ pairs', part).group(1))
row = lambda name: [z for l in re.findall(r'^' + name + r'((?:&[0-9.]+)+)', part, flags=re.M) for z in l.split('&')[1:]]
rj, tj = row('r_j'), row('t_j'); assert len(rj) == len(tj) == npairs == 18 and c + 2 * npairs == 59
dec = lambda z: int(z.split('.')[0]) * 10 ** 5 + int(z.split('.')[1])
assert all(len(z.split('.')[1]) == 5 for z in rj + tj + [A])
w, cc, rf = verify(59, 58, c, dec(A), None, list(zip(map(dec, rj), map(dec, tj))), 17, 10 ** 5)
psi = [math.degrees(2 * math.atan(float(z))) for z in tj]; st = [psi[i] - psi[i + 1] for i in range(17)]
print(f'(b) printed vector for N = 59, m = 58: all conditions hold, {cc} sums, margin {w:.2e}; r_18 = {rf[0] / ONE:.12f}, printed {rj[17]}')
assert abs(rf[0] / ONE - float(rj[17])) < 0.5e-5
ex = res[59, 58][2]; same = c == ex['positive'][0] and dec(A) * 10 ** 5 == ex['positive'][1] and all(dec(r) * 10 ** 5 == R for r, (R, T) in list(zip(rj, ex['pairs']))[:17]) and all(dec(t) * 10 ** 5 == T for t, (R, T) in zip(tj, ex['pairs']))
print(f'    identical with the entry (59, 58) of the data file: {same}; psi_1 = {psi[0]:.2f}, psi_18 = {psi[-1]:.2f} degrees, steps between {min(st):.2f} and {max(st):.2f}')

# ---- (c) coverage
iv = [(N, N) for N in less]
d = 1
while d < 2 ** 60:
    iv += [(d * N + 1, d * N + d) for N in full]; d *= 2
iv.sort(); end = iv[0][0] - 1
for a, b in iv:
    assert a <= end + 1; end = max(end, b)
print(f'(c) every n from {iv[0][0]} to {end:.3e} is covered without a gap (d = 1, 2, 4, ..., 2^59); for d and 2d the ranges 59d+1..118d and 118d+1..236d are adjacent')

# ---- (d) direct evaluation
import mpmath as mp
mp.mp.dps = 50; worst = mp.mpf(0); ns = [45, 52, 59, 60, 61, 118, 119, 120, 178, 236, 237]
for n in ns:
    if n in less: N, d, r, m = n, 1, 0, n - 1
    else:
        d = 1
        while n > 118 * d: d *= 2
        N = (n - 1) // d; r = n - d * N; m = N; assert 59 <= N <= 117 and 1 <= r <= d
    _, rf, ex = res[N, m]; y = [mp.mpf(ex['positive'][1]) / D] * ex['positive'][0]
    for j, (R, T) in enumerate(ex['pairs']):
        rr = mp.mpf(rf[0]) / ONE if j == ex['free'] else mp.mpf(R) / D; ph = 2 * mp.atan2(T, D)
        y += [-rr * mp.expj(ph), -rr * mp.expj(-ph)]
    if ex['negative']: y.append(-mp.mpf(ex['negative']) / D)
    y = [mp.mpc(z) for z in y]; assert len(y) == N
    x = [mp.root(abs(z), d) * mp.expj((mp.arg(z) + 2 * mp.pi * q) / d) for z in y for q in range(d)] + [mp.mpc(0)] * r
    assert len(x) == n
    ax2 = [abs(z) ** 2 for z in x]; la = [mp.log(t) if t else None for t in ax2]; zx = [mp.mpf(1)] * n
    ay = [abs(z) for z in y]; zy = [mp.mpf(1)] * N; H = {}
    for k in range(1, m + 1):
        zy = [u * z for u, z in zip(zy, y)]; S = []
        fl = [(float(u.real), 2 * math.log(float(t))) for u, t in zip(map(mp.mpc, zy), ay)]
        ap = [sum(u * math.exp(p * l) for u, l in fl) for p in range(m - k + 1)]
        if k == m: H[k] = {0: mp.mpf(1)}; continue
        ip, im = ap.index(max(ap)), ap.index(min(ap)); ex_ = lambda p: mp.fsum(u.real * t ** (2 * p) for u, t in zip(map(mp.mpc, zy), ay))
        s0, sp, sm = ex_(0), ex_(ip), ex_(im); assert sp > 0 > sm
        if s0 > 0: cp, cm = mp.mpf(1), (s0 + sp) / -sm
        else: cp, cm = (sm + s0) / -sp, mp.mpf(1)
        h = {0: mp.mpf(1)}; h[ip] = h.get(ip, 0) + cp; h[im] = h.get(im, 0) + cm; H[k] = h
        assert abs(mp.fsum(co * ex_(p) for p, co in h.items())) < mp.mpf(10) ** -40
    for k in range(1, n):
        zx = [u * z for u, z in zip(zx, x)]; g = {d * p: co for p, co in H[k // d].items()} if k % d == 0 else {0: mp.mpf(1)}
        assert g[0] > 0 and min(g.values()) > 0 and max(g) <= n - 1 - k
        v = [u * mp.fsum(co * mp.exp(p * l) for p, co in g.items()) for u, l in zip(zx, la) if l is not None]
        worst = max(worst, abs(mp.fsum(v)) / mp.fsum(abs(t) for t in v))
assert worst < mp.mpf(10) ** -40
print(f'(d) systems written out and evaluated for n = {ns}: g_k(0) > 0, coefficients >= 0, degrees <= n-1-k, relative residual <= {mp.nstr(worst, 2)}')

# ---- (e) pairwise different coordinates
t1 = time.time(); low = 9.0
for (N, m), (w0, rf, ex) in sorted(res.items()):
    assert len({T for R, T in ex['pairs']}) == len(ex['pairs'])            # different angles in (0, pi): only the copies of a coincide
    w, _, _ = verify(N, m, ex['positive'][0], ex['positive'][1], ex['negative'], ex['pairs'], ex['free'], D, split=True); low = min(low, w)
print(f'(e) multiplicities c of a: {min(v[2]["positive"][0] for v in res.values())}..{max(v[2]["positive"][0] for v in res.values())}; with c different positive numbers instead of a all conditions still hold '
      f'for all {len(res)} vectors, smallest margin {low:.2e}; {time.time() - t1:.0f} s')
print('    => for 45 <= n <= 118 (n = N from order N-1, n = N+1 from order N with one zero) there is a zero with pairwise different coordinates')
print(f'all checks passed, {time.time() - t0:.0f} s')
