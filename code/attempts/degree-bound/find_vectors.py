#!/usr/bin/env python3
"""Numerical search for the vectors of Proposition 8.5(ii) (systems with deg g_k <= n-1-k that have an irregular zero).

    python3 find_vectors.py n seconds [seed] [pool folder]

Searches for vectors of order n-1 (examples for n points) and for smaller n.  The start is the pool folder (default: ./pool, created
from ../../degree_examples.json if it is empty).  Several processes with different seeds can share one folder.  A vector is stored as
three arrays: multiplicity (1, 2 = pair of conjugate numbers, or more for the real number at angle 0), log |y|, angle.
Step 1 (opt): sequential linear programming; it maximises the normalised margin
    min over k = 1..m-1 of min(max_p S_{k,p}/|S|_{k,p}, max_p -S_{k,p}/|S|_{k,p}),   |S|_{k,p} = sum |y_i|^(k+2p),   subject to S_{m,0} = 0.
Step 2: basin hopping: add or remove a coordinate, move pairs, split the multiple point; the best eight results for every n are kept.
A positive margin is only a numerical statement; the proof is the exact check of the rounded vectors (check_proof.py degrees).
With --json N the best vector of the pool for N points is printed in the format of degree_examples.json (ten decimals)."""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys, json, glob, math, time
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.abspath(__file__))

def setup(n, mu):
    m = n - 1; K = np.concatenate([np.full(m - k + 1, k) for k in range(1, n)]); E = np.concatenate([k + 2 * np.arange(m - k + 1) for k in range(1, n)]).astype(float)
    st = np.r_[0, np.cumsum([m - k + 1 for k in range(1, n)])]
    def ev(rho, th, jac=True):
        P = np.exp(E[:, None] * rho) * mu; N = P.sum(1); c = np.cos(K[:, None] * th); u = (P * c).sum(1) / N
        if not jac: return u
        s = np.sin(K[:, None] * th); return u, np.hstack([E[:, None] * P * (c - u[:, None]) / N[:, None], -K[:, None] * P * s / N[:, None]])
    def marg(u):
        return np.minimum(np.maximum.reduceat(u, st[:-1]), -np.minimum.reduceat(u, st[:-1]))[:-1], u[-1]
    return m, st, ev, marg

def margin(n, b):
    _, _, ev, marg = setup(n, b[0]); g, e = marg(ev(b[1], b[2], False)); return g.min() - 50 * abs(e)

def opt(n, mu, rho, th, fix, T=3.0, tr=.02):
    m, st, ev, marg = setup(n, mu); d = len(mu); t0 = time.time(); rho = rho - rho.max(); u, J = ev(rho, th); g, e = marg(u); f = g.min() - 50 * abs(e)
    while time.time() - t0 < T and tr > 1e-9:
        A, b = [], []
        for a in range(m - 1):
            s, t = st[a], st[a + 1]; ip = s + u[s:t].argmax(); im = s + u[s:t].argmin(); A += [np.r_[-J[ip], 1], np.r_[J[im], 1]]; b += [u[ip], -u[im]]
        bd = [(-tr * .3, tr * .3)] * d + [((-tr, tr) if not fx else (0, 0)) for fx in fix] + [(None, 1)]
        r = linprog(np.r_[np.zeros(2 * d), -1], A_ub=np.array(A), b_ub=np.array(b), A_eq=np.r_[J[-1], 0][None], b_eq=[-u[-1]], bounds=bd, method='highs')
        if r.status != 0:
            tr *= 2
            if tr > .5: break
            continue
        r2 = rho + r.x[:d]; r2 -= r2.max(); t2 = th + r.x[d:2 * d]; u2, J2 = ev(r2, t2); g2, e2 = marg(u2); f2 = g2.min() - 50 * abs(e2)
        if f2 > f + 1e-10: rho, th, u, J, f = r2, t2, u2, J2, f2; tr = min(tr * 1.5, .1)
        else: tr *= .4
    return f, marg(ev(rho, th, False))[1], rho, th

def pool(P, n):
    return sorted(((float(os.path.basename(f).split('_')[1]), f) for f in glob.glob(os.path.join(P, f'{n}_*.npy'))), reverse=True)

def save(P, n, b, g, tag):
    np.save(os.path.join(P, f'{n}_{g:+.3e}_{tag}.npy'), b)
    for _, h in pool(P, n)[8:]:
        try: os.remove(h)
        except OSError: pass

def fill(P):
    J = json.load(open(os.path.join(HERE, '..', '..', 'degree_examples.json'), encoding='utf-8')); D = J['unit']
    for ex in J['examples']:
        if ex['order'] == ex['N'] - 1:
            L = [(ex['positive'][0], ex['positive'][1] / D, 0.0)] + [(2, R / D, math.pi - 2 * math.atan2(T, D)) for R, T in ex['pairs']] + ([(1, ex['negative'] / D, math.pi)] if ex['negative'] else [])
            b = np.array([[float(q[0]) for q in L], [math.log(q[1]) for q in L], [q[2] for q in L]]); save(P, ex['N'], b, margin(ex['N'], b), 'start')

def edit(b, k, rng):                 # change the number of coordinates by k = -1, 0, 1 and mutate
    L = [list(q) for q in b.T]; n = sum(q[0] for q in L)
    pairs = lambda: [i for i in range(1, len(L)) if L[i][0] == 2]
    single = lambda: [i for i in range(1, len(L)) if L[i][0] == 1]
    if k == 1:
        if rng.random() < .5: L[0][0] += 1
        elif single(): L.pop(single()[0]); L.append([2., 0., math.pi - math.pi / n])
        else: L.append([1., 0., math.pi])
    if k == -1:
        if rng.random() < .5 and L[0][0] > 1: L[0][0] -= 1
        elif single(): L.pop(single()[0])
        else: L.pop(rng.choice(pairs())); L.append([1., 0., math.pi])
    r = rng.random()
    if r < .25: i = rng.choice(pairs()); L[i][1:] = [-abs(rng.normal(0, 3)) / n, rng.uniform(.087, math.pi - .01)]
    elif r < .45 and L[0][0] > 3: L[0][0] -= 2; L.append([2., -abs(rng.normal(0, 3)) / n, rng.uniform(.087, math.pi - .01)])
    elif r < .6: L.pop(rng.choice(pairs())); L[0][0] += 2
    elif r < .75 and L[0][0] > 3: L[0][0] -= 2; L.append([2., L[0][1] + rng.normal(0, 2) / n, abs(rng.normal(0, .4)) + .01])
    s = 10 ** rng.uniform(-3.3, -1.3); mu, rho, th = np.array(L).T; fix = (np.abs(th) < 1e-12) | (np.abs(th - math.pi) < 1e-12)
    return mu, rho + rng.normal(0, s, len(rho)) * 10 / n, th + np.where(fix, 0, rng.normal(0, s, len(th))), list(fix)

def to_json(P, N, dig=10):
    Q = 10 ** dig; m = N - 1; mu, rho, th = np.load(pool(P, N)[0][1]); r = np.exp(rho); pr = []; neg = None
    for a, q, t in zip(mu[1:], r[1:], th[1:]):
        if a == 1: neg = round(q * Q)
        else: pr.append([round(q * Q), round(math.tan(abs(math.pi - t % (2 * math.pi)) / 2) * Q)])
    pr.sort(key=lambda q: -q[1]); psi = [2 * math.atan2(T, Q) for _, T in pr]; j = max(range(len(pr)), key=lambda i: (pr[i][0] / Q) ** m * abs(math.cos(m * psi[i])))
    A = round(r[0] * Q); s = mu[0] * (A / Q) ** m + (-1) ** m * (((neg or 0) / Q) ** m + sum(2 * (R / Q) ** m * math.cos(m * p) for i, ((R, T), p) in enumerate(zip(pr, psi)) if i != j))
    pr[j][0] = round((-s * (-1) ** m / (2 * math.cos(m * psi[j]))) ** (1 / m) * Q)
    return json.dumps(dict(N=N, order=m, positive=[int(mu[0]), A], negative=neg, free=j, pairs=pr))

if __name__ == '__main__':
    P = os.path.join(HERE, 'pool')
    if '--json' in sys.argv:
        i = sys.argv.index('--json'); print(to_json(sys.argv[i + 2] if len(sys.argv) > i + 2 else P, int(sys.argv[i + 1]))); sys.exit()
    start, tot = int(sys.argv[1]), float(sys.argv[2]); seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1; P = sys.argv[4] if len(sys.argv) > 4 else P
    os.makedirs(P, exist_ok=True); rng = np.random.default_rng(seed); t0 = time.time(); top = {}; c = 0
    if not glob.glob(os.path.join(P, '*.npy')): fill(P)
    while time.time() - t0 < tot:
        f0 = start + 1                                   # f0, f0 + 1, ... have an example already
        while pool(P, f0 - 1) and pool(P, f0 - 1)[0][0] > 1e-6: f0 -= 1
        n = f0 + int(rng.choice([-1, -1, -1, -1, -1, -2, -2, 0, 1])); k = int(rng.choice([0, 0, 0, -1, -1, 1])); L = pool(P, n - k)
        if not L: k = 0; L = pool(P, n)
        if not L: k = -1; n = f0 - 1; L = pool(P, f0)
        try: mu, rho, th, fix = edit(np.load(L[min(len(L) - 1, int(rng.exponential(1.5)))][1]), k, rng)
        except (OSError, ValueError, EOFError, IndexError): continue
        if abs(mu.sum() - n) > 1e-9 or not (mu > 0).all(): continue
        f, e, rho, th = opt(n, mu, rho, th, fix); L = pool(P, n); c += 1
        if abs(e) < 1e-7 and (len(L) < 8 or f > L[-1][0]) and all(abs(f - q) > 1e-7 for q, _ in L): save(P, n, np.array([mu, rho, th]), f, f'{seed}-{c}')
        if f > top.get(n, -9) and (not L or f > L[0][0]): top[n] = f; print(f'n = {n}: margin {f:+.3e}, multiplicity {int(mu[0])}, {int((mu == 2).sum())} pairs, {time.time() - t0:.0f} s', flush=True)
