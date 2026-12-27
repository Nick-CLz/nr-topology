# Own check of the vectors for Prop. 8.5(ii): all sums S_{k,p}, 0<=p<=m-k, in double precision (relative margins are compared with the rounding error),
# the free radius with 60 digits; the table for N=59, m=58; and a direct evaluation of E_k(x)=0 for some n with own g_k.
import json, time
import numpy as np, mpmath as mp
mp.mp.dps = 60; t0 = time.time()
J = json.load(open('code/degree_examples.json')); D = mp.mpf(J['unit'])
def vector(ex):
    m = ex['order']; c, A = ex['positive']; a = mp.mpf(A) / D; prs = [(mp.mpf(R) / D, 2 * mp.atan(mp.mpf(T) / D)) for R, T in ex['pairs']]; fr = ex['free']
    rest = c * a ** m + (mp.mpf(-ex['negative']) / D) ** m if ex['negative'] else c * a ** m
    rest += mp.fsum(2 * (-r) ** m * mp.cos(m * ps) for i, (r, ps) in enumerate(prs) if i != fr)
    q = 2 * (-1) ** m * mp.cos(m * prs[fr][1]); z = -rest / q; assert z > 0
    r = z ** (mp.mpf(1) / m); assert abs(r - prs[fr][0]) < mp.mpf(10) ** -7, (ex['N'], m, r - prs[fr][0]); prs[fr] = (r, prs[fr][1])
    y = [mp.mpc(a)] * c + ([mp.mpc(-mp.mpf(ex['negative']) / D)] if ex['negative'] else [])
    for r, ps in prs: y += [-r * mp.expj(ps), -r * mp.expj(-ps)]
    assert len(y) == ex['N']; return y, prs
seen = {}; worst = 9
for ex in J['examples']:
    N, m = ex['N'], ex['order']; y, prs = vector(ex); assert m in (N, N - 1)
    assert abs(mp.fsum(z ** m for z in y)) < mp.mpf(10) ** -50
    mod = [abs(z) for z in y]; assert max(mod) - min(mod) > 0.05
    Y = np.array([complex(z) for z in y]); R2 = np.abs(Y) ** 2; th = np.angle(Y); lr = np.log(np.abs(Y)); mg = 9
    for k in range(1, m):
        p = np.arange(m - k + 1)[:, None]; w = np.exp((k + 2 * p) * lr[None, :]); S = (w * np.cos(k * th)[None, :]).sum(1); n1 = w.sum(1); q = S / n1
        assert q.max() > 1e-6 and q.min() < -1e-6, (N, m, k, q.max(), q.min()); mg = min(mg, q.max(), -q.min())
    seen[N, m] = mg; worst = min(worst, mg)
assert sorted(N for N, m in seen if m == N) == list(range(59, 118)) and sorted(N for N, m in seen if m == N - 1) == list(range(45, 60)) and len(seen) == 74
print(f'all 74 vectors admissible; smallest normalized margin {worst:.2e}; {time.time()-t0:.1f}s')
# the table in the paper
tab_r = '0.95837 0.97577 0.98239 0.98544 0.98788 0.98986 0.99190 0.99400 0.99513 0.99553 0.99589 0.99634 0.99697 0.99782 0.99912 1.00000 0.99994 0.99992'.split()
tab_t = '1.18042 1.08551 0.99311 0.90321 0.81821 0.73873 0.66379 0.59386 0.52800 0.46496 0.40428 0.34585 0.28929 0.23428 0.18065 0.12866 0.07711 0.02562'.split()
ex = [e for e in J['examples'] if (e['N'], e['order']) == (59, 58)][0]; y, prs = vector(ex)
assert ex['positive'] == [23, 8309500000] and ex['negative'] is None and ex['free'] == 17 and len(prs) == 18
for i in range(18):
    assert mp.mpf(ex['pairs'][i][1]) / D == mp.mpf(tab_t[i]) or abs(mp.mpf(ex['pairs'][i][1]) / D - mp.mpf(tab_t[i])) < mp.mpf(10) ** -30
    if i < 17: assert abs(prs[i][0] - mp.mpf(tab_r[i])) < mp.mpf(10) ** -30
print('r_18 =', mp.nstr(prs[17][0], 12), 'table', tab_r[17]); ang = [2 * mp.atan(mp.mpf(t)) * 180 / mp.pi for t in tab_t]; st = [ang[i] - ang[i + 1] for i in range(17)]
print('angles', mp.nstr(ang[0], 6), '...', mp.nstr(ang[-1], 6), 'steps', mp.nstr(min(st), 5), mp.nstr(max(st), 5))
# with r_1..r_17 exactly as printed and r_18 from the equation: is the vector as printed admissible?  (same data as in the file)
# direct evaluation for n = dN + r
def powers(v, q):
    L = [mp.mpf(1)]
    for _ in range(q): L.append(L[-1] * v)
    return L
def direct(n):
    if n < 60: d, N, r, m = 1, n, 0, n - 1
    else:
        d = 1
        while n > 118 * d: d *= 2
        N = next(N for N in range(59, 118) if d * N + 1 <= n <= d * N + d); r = n - d * N; m = N
    ex = [e for e in J['examples'] if (e['N'], e['order']) == (N, m)][0]; y, _ = vector(ex)
    x = [abs(z) ** (mp.mpf(1) / d) * mp.expj((mp.arg(z) + 2 * mp.pi * i) / d) for z in y for i in range(d)] + [mp.mpc(0)] * r; assert len(x) == n
    ry = [abs(z) ** 2 for z in y]; Py = [powers(v, m) for v in ry]; res = mp.mpf(0); h = {}
    pw = [mp.mpc(1)] * N
    for k in range(1, m + 1):
        pw = [a * b for a, b in zip(pw, y)]; S = [mp.fsum((a * q[p]).real for a, q in zip(pw, Py)) for p in range(m - k + 1)]
        if k == m: h[k] = [mp.mpf(1)]; continue
        pos = mp.fsum(s for s in S if s > 0); neg = -mp.fsum(s for s in S if s < 0); assert pos > 0 and neg > 0
        h[k] = [1 / pos if s > 0 else (1 / neg if s < 0 else mp.mpf(1)) for s in S]
    xx = [abs(z) ** 2 for z in x]; pw = [mp.mpc(1)] * n; Pd = [powers(v ** d, m) for v in xx]
    for k in range(1, n):
        pw = [a * b for a, b in zip(pw, x)]; g = h[k // d] if k % d == 0 else [mp.mpf(1)]; assert min(g) > 0 and d * (len(g) - 1) <= n - 1 - k
        val = [a * mp.fsum(cc * q[p] for p, cc in enumerate(g)) for a, q in zip(pw, Pd)]; res = max(res, abs(mp.fsum(val)) / mp.fsum(abs(v) for v in val))
    return d, N, r, res
for n in (45, 60, 118, 119, 150):
    d, N, r, res = direct(n); assert res < mp.mpf(10) ** -45; print(f'n={n}: d={d}, N={N}, r={r}, relative residual {mp.nstr(res,3)}; {time.time()-t0:.1f}s', flush=True)
