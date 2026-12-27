#!/usr/bin/env python3
"""Checker P1, script 2: independent verification of the vectors for Proposition 8.5(ii).

    python3 P1-degree-proof_2_vectors.py degree_examples.json main.tex

Nothing is taken from check_proof.py.  Differences: all sums S_{k,p}, 1 <= k <= m, 0 <= p <= m-k, are enclosed (not only two for every k),
floating point is used only for the statistics, never for a decision, cos(k psi) and the powers of the radii are fixed-point numbers X with |x - X/2^P| <= 2^-P, and the free
radius comes from an exact integer m-th root.  The table in the paper is parsed from the LaTeX source and verified in the same way.

Extra test: the c equal coordinates a are replaced by numbers of the same modulus with pairwise different tiny arguments (conjugate pairs, and a
itself if c is odd); the new vectors are admissible as well, so repeated coordinates are not essential for 45 <= n <= 118.

Error bound: |x - X/s| <= 1/s and |y - Y/s| <= 1/s with |x|, |y| <= 1 + 2^-20 (s = 2^P) give |xy - XY/s^2| <= 3/s, so a sum with total
multiplicity N has an error of at most 3N/s, that is 3 N s in units of 1/s^2.
"""
import json, re, sys
from operator import mul
from fractions import Fraction as F
from sympy import integer_nthroot

P = 256; s = 1 << P; P2 = 700; s2 = 1 << P2

def fl(p, q): return p // q                          # floor for q > 0, also for negative p
def cl(p, q): return -((-p) // q)                     # ceiling

def cosines(t, m):
    """exact (numerators, denominator base) of cos(k psi), t = tan(psi/2) rational: e^{i psi} = (q + i p)^2/(q^2 + p^2)"""
    p, q = t.numerator, t.denominator; u, v = q * q - p * p, 2 * p * q; x, y = 1, 0; L = [1]
    for _ in range(m): x, y = x * u - y * v, x * v + y * u; L.append(x)
    return L, q * q + p * p

def verify(N, m, c, a, neg, pairs, free):
    """a, neg, r, t: Fractions; returns the statistics, or raises an AssertionError"""
    assert m in (N - 1, N) and N >= 2 and c >= 0 and c + 2 * len(pairs) + (neg is not None) == N
    assert a > 0 and (neg is None or neg > 0) and all(r > 0 and t > 0 for r, t in pairs)
    # rows: multiplicity, radius (None = free), list of the numbers sign^k cos(k psi) as fixed-point numbers
    rows = [[c, a, [s] * (m + 1)]] if c else []
    if neg is not None: rows.append([1, neg, [s * (-1) ** k for k in range(m + 1)]])
    ex = None
    for j, (r, t) in enumerate(pairs):
        X, d = cosines(t, m); rows.append([2, None if j == free else r, [(-1) ** k * fl(X[k] * s, d ** k) for k in range(m + 1)]])
        if j == free: ex = ((-1) ** m * X[m], d ** m)
        # |cos| <= 1 and floor: error < 1 unit
    # the free radius: 2 (ex[0]/ex[1]) r^m = - (rest at (m, 0));   the rest is enclosed with denominators 2^P2
    lo = hi = 0
    for (mu, r, C), t in zip(rows, [None] * (len(rows) - len(pairs)) + [t for _, t in pairs]):
        if r is None: continue
        if t is None: num, den = mu * r.numerator ** m * (1 if C[1] > 0 else (-1) ** m), r.denominator ** m      # a or -r_0
        else: X, d = cosines(t, m); num, den = mu * (-1) ** m * X[m] * r.numerator ** m, r.denominator ** m * d ** m
        lo += fl(num * s2, den); hi += cl(num * s2, den)
    cn, cd = 2 * ex[0], ex[1]; assert cn != 0
    if cn > 0: lo, hi = -hi, -lo
    else: cn = -cn
    assert lo > 0                                       # so S_{m,0} = 0 has exactly one solution r > 0, namely ((lo..hi)/s2 * cd/cn)^(1/m)
    A = integer_nthroot(fl(lo * cd * s2 ** (m - 1), cn), m)[0]; B = integer_nthroot(cl(hi * cd * s2 ** (m - 1), cn), m)[0] + 1
    assert 0 < A < B and B - A < 2 ** 40                # A/s2 <= r <= B/s2
    assert any(r is not None and (F(B, s2) < r or F(A, s2) > r) for _, r, _ in rows)      # two different moduli
    assert F(B, s2) < 1 + F(1, 2 ** 20)
    # powers of the radii as fixed-point numbers with error <= 1 unit
    pw = []
    for mu, r, C in rows:
        if r is None:
            L = []; pl = ph = 1
            for e in range(2 * m):
                x, y = fl(pl * s, 1 << (P2 * e)), cl(ph * s, 1 << (P2 * e)); assert 0 <= y - x <= 2; L.append((x + y) // 2 if y - x == 2 else x); pl *= A; ph *= B
        else:
            assert r <= 1 + F(1, 2 ** 20); L = [fl(r.numerator ** e * s, r.denominator ** e) for e in range(2 * m)]
        pw.append(L)
    err = 3 * N * s; col = [[mu * q[e] for (mu, _, _), q in zip(rows, pw)] for e in range(2 * m)]
    tot = [sum(v) for v in col]                          # normalisation (approximate): sum of the absolute values of the y_i^k |y_i|^(2p)
    und = 0; worst = 9.0; npos = nneg = 10 ** 9; cnt = 0
    for k in range(1, m + 1):
        ck = [C[k] for _, _, C in rows]; S = [sum(map(mul, ck, col[e])) for e in range(k, 2 * m - k + 1, 2)]; cnt += len(S)
        if k == m: assert len(S) == 1 and abs(S[0]) <= err; continue
        pos = sum(v > err for v in S); nega = sum(v < -err for v in S); und += len(S) - pos - nega
        assert pos >= 1 and nega >= 1, (N, m, k)
        npos, nneg = min(npos, pos), min(nneg, nega)
        z = [v / (s * tot[e]) for v, e in zip(S, range(k, 2 * m - k + 1, 2))]; worst = min(worst, max(z), -min(z))
    return dict(worst=worst, npos=npos, nneg=nneg, und=und, cnt=cnt, r=A / s2, width=(B - A))

if __name__ == '__main__':
    J = json.load(open(sys.argv[1], encoding='utf-8')); D = J['unit']; got = {}
    for e in J['examples']:
        assert sorted(e) == ['N', 'free', 'negative', 'order', 'pairs', 'positive']
        assert all(type(z) is int for z in [e['N'], e['order'], e['free'], *e['positive']] + [z for q in e['pairs'] for z in q]) and (e['negative'] is None or type(e['negative']) is int)
        pairs = [(F(R, D), F(T, D)) for R, T in e['pairs']]; key = (e['N'], e['order'] - e['N']); assert key not in got
        st = verify(e['N'], e['order'], e['positive'][0], F(e['positive'][1], D), None if e['negative'] is None else F(e['negative'], D), pairs, e['free'])
        assert abs(st['r'] - e['pairs'][e['free']][0] / D) < 1e-7; got[key] = st
    A0 = sorted(N for N, d in got if d == 0); A1 = sorted(N for N, d in got if d == -1)
    assert A0 == list(range(59, 118)) and A1 == list(range(45, 60))
    w = sorted((v['worst'], k) for k, v in got.items())
    print(f'file: {len(got)} vectors; order N for N = {A0[0]}..{A0[-1]}, order N-1 for N = {A1[0]}..{A1[-1]}: all admissible')
    print(f'      {sum(v["cnt"] for v in got.values())} sums S_(k,p) enclosed, undecided signs: {sum(v["und"] for v in got.values())}')
    print('      smallest normalised margins:', ', '.join(f'{x:.2e} (N={k[0]}, m={k[0] + k[1]})' for x, k in w[:5]))
    print('      smallest number of positive / of negative sums for one k:', min(v['npos'] for v in got.values()), '/', min(v['nneg'] for v in got.values()))
    tex = open(sys.argv[2], encoding='utf-8').read(); i = tex.index('\\begin{array}{c|cccccc}'); tab = tex[i:tex.index('\\end{array}', i)]
    row = {'r_j': [], 't_j': []}
    for line in tab.split('\\\\'):
        q = [x.strip() for x in re.sub(r'\[\d+pt\]', '', line).split('&')]
        if q[0].strip() in row: row[q[0].strip()] += [F(x) for x in q[1:]]
    pairs = list(zip(row['r_j'], row['t_j'])); assert len(pairs) == 18
    ex59 = [e for e in J['examples'] if (e['N'], e['order']) == (59, 58)][0]; same = [F(T, D) for _, T in ex59['pairs']] == [t for _, t in pairs] and [F(R, D) for R, _ in ex59['pairs'][:17]] == [r for r, _ in pairs[:17]] and ex59['positive'] == [23, D * 83095 // 10 ** 5] and ex59['free'] == 17 and ex59['negative'] is None
    print('table in the paper = entry (N, order) = (59, 58) of the file, apart from the approximate r_18:', same)
    assert re.search(r'For \$N=59\$ and \$m=58\$, for example, we can take \$c=23\$, \$a=0\.83095\$, no negative number', tex)
    st = verify(59, 58, 23, F('0.83095'), None, pairs, 17)
    print(f'table in the paper: admissible of order 58; r_18 = {st["r"]:.12f} (table: {float(pairs[17][0])}), margin {st["worst"]:.2e}, undecided signs {st["und"]}')
    import math
    ps = [2 * math.degrees(math.atan(t)) for _, t in pairs]
    print(f'      psi_1 = {ps[0]:.3f}, psi_18 = {ps[-1]:.3f} degrees; steps from {min(x - y for x, y in zip(ps, ps[1:])):.3f} to {max(x - y for x, y in zip(ps, ps[1:])):.3f}')
    # pairwise different coordinates: a exp(+- i (pi - psi)) with tan(psi/2) = 10^7 l, l = 1, 2, ...
    cnt = 0; w = 9.0
    for e in J['examples']:
        if e['N'] % 4 != 1: continue                      # every fourth N is enough here
        c, a = e['positive'][0], F(e['positive'][1], D); pairs2 = [(F(R, D), F(T, D)) for R, T in e['pairs']] + [(a, F(10 ** 7 * l)) for l in range(1, c // 2 + 1)]
        assert len(set(pairs2)) == len(pairs2); st2 = verify(e['N'], e['order'], c % 2, a, None if e['negative'] is None else F(e['negative'], D), pairs2, e['free']); cnt += 1; w = min(w, st2['worst'])
    print(f'pairwise different coordinates: {cnt} of the vectors (N = 1 mod 4) stay admissible when the c equal numbers are separated; smallest margin {w:.2e}')
    # negative controls: the verification must fail for perturbed data
    bad = 0
    for j in range(18):
        q = list(pairs); q[j] = (q[j][0], q[j][1] * F(103, 100))
        try: verify(59, 58, 23, F('0.83095'), None, q, 17)
        except AssertionError: bad += 1
    print(f'      negative control: with one t_j enlarged by 3 percent the verification fails in {bad} of 18 cases')
