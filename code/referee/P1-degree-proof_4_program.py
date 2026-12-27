#!/usr/bin/env python3
"""Checker P1, script 4: tests of the function degrees() of check_proof.py itself.

    python3 -B P1-degree-proof_4_program.py check_proof.py degree_examples.json

The nested function verify() is cut out of the source text and executed unchanged; its inner functions rest, root, total and its local
variables are taken from the frame when it returns.
(a) root(): A and B really satisfy  cf (A/W)^m/df <= lo_/U <= hi_/U < cf (B/W)^m/df, and the start value 2W of the bisection was never the answer;
(b) rest() against exact rational numbers: l <= U * value <= h, with terms of both signs (direction of the rounding of //);
(c) total() against values with 90 digits, for the two exponents used (every third k) and for the first and last one (every fifth k), all vectors;
    width of the enclosures; how far the bounds for the term of the free pair are apart (in units of 10^-60);
(d) exponents: range(k, 2m-k+1, 2) is {k + 2p : 0 <= p <= m-k};
(e) controls: verify() must reject perturbed vectors;
(f) controls: the test that the list of N is complete must reject incomplete lists; it does not test where the lists begin.
"""
import copy, json, math, random, sys, textwrap
from fractions import Fraction as F
import mpmath as mp

rnd = random.Random(104)
src = open(sys.argv[1], encoding='utf-8').read(); J = json.load(open(sys.argv[2], encoding='utf-8'))
i = src.index('def degrees():'); body = src[i:]
v0 = body.index('    def verify(ex):'); v1 = body.index('    direct, base, out = [], [], {}'); v2 = body.index('    # ---- direct evaluation with polynomials g_k')
assert "D = J['unit']; W = 10 ** 45; U = 10 ** 60" in body[:v0]
D, W, U = J['unit'], 10 ** 45, 10 ** 60
glob = dict(D=D, W=W, U=U, math=math); exec(compile(textwrap.dedent(body[v0:v1]), 'verify', 'exec'), glob); verify = glob['verify']

def run(ex):
    box = {}
    def prof(frame, event, arg):
        if event == 'return' and frame.f_code is verify.__code__: box.update(frame.f_locals)
    sys.setprofile(prof)
    try: res = verify(ex)
    finally: sys.setprofile(None)
    return res, box

mp.mp.dps = 90; dmax = 0; wfree = 0; nb = nc = 0; widthr = 0
for ex in J['examples']:
    (N, m, worst, (A, B), used), L = run(ex); rest, total, C, den, pts, fr = L['rest'], L['total'], L['C'], L['den'], L['pts'], L['fr']
    assert sorted(used) == list(range(1, m))
    # (a)
    cf, df, lo_, hi_ = L['cf'], L['df'], L['lo_'], L['hi_']; assert cf > 0 and 0 < lo_ <= hi_
    assert cf * A ** m * U <= lo_ * df * W ** m and cf * B ** m * U > hi_ * df * W ** m and B < 2 * W - 1; widthr = max(widthr, B - A)
    # (b) exact values for a few (k, e)
    for _ in range(2):
        k = rnd.randint(1, m); e = k + 2 * rnd.randint(0, m - k); l, h = rest(k, e)
        q = F(ex['positive'][0] * ex['positive'][1] ** e, D ** e); terms = []
        for j, (mu, R, T) in enumerate(pts):
            if j == fr: continue
            u = (F(D * D - T * T, D * D + T * T), F(2 * D * T, D * D + T * T))        # e^{i psi}
            x, y = u; r0, r1, b = F(1), F(0), k                                                       # e^{i k psi} by repeated squaring
            while b:
                if b & 1: r0, r1 = r0 * x - r1 * y, r0 * y + r1 * x
                x, y = x * x - y * y, 2 * x * y; b >>= 1
            assert r0 ** 2 + r1 ** 2 == 1; terms.append(mu * (-1) ** k * F(R, D) ** e * r0)
        t = [math.floor(U * v) for v in [q] + terms]; assert l == sum(t) and h == l + len(t)          # floors, also of negative terms
        assert any(v < 0 for v in terms) and any(v > 0 for v in terms); nb += 1
    # (c)
    r = [mp.mpf(R) / D for mu, R, T in pts]; ps = [2 * mp.atan(mp.mpf(T) / D) for mu, R, T in pts]; a = mp.mpf(ex['positive'][1]) / D; c = ex['positive'][0]
    s = c * a ** m + (-1) ** m * mp.fsum(mu * r[j] ** m * mp.cos(m * ps[j]) for j, (mu, _, _) in enumerate(pts) if j != fr)
    r[fr] = mp.root(-s / ((-1) ** m * pts[fr][0] * mp.cos(m * ps[fr])), m); assert mp.mpf(A) / W <= r[fr] <= mp.mpf(B) / W
    for k in range(1, m):
        ex_ = list(range(k, 2 * m - k + 1, 2)); assert ex_ == [k + 2 * p for p in range(m - k + 1)]              # (d)
        ep, en = used[k]; assert ep in ex_ and en in ex_; ck = [mu * mp.cos(k * q) for (mu, _, _), q in zip(pts, ps)]
        for e in ((ep, en) if k % 3 == 1 else ()) + ((ex_[0], ex_[-1]) if k % 5 == 1 else ()):
            S = c * a ** e + (-1) ** k * mp.fsum(u * v ** e for u, v in zip(ck, r)); l, h = total(k, e)
            assert l <= U * S <= h; nc += 1; dmax = max(dmax, h - l)
            if e == ep: assert S > 0
            if e == en: assert S < 0
        q = abs(C[fr][k]); d = W ** ep * den[fr] ** k; wfree = max(wfree, q * U * B ** ep // d - q * U * A ** ep // d)
print(f'(a) root(): exact for all {len(J["examples"])} vectors; largest B - A = {widthr} (r is enclosed in an interval of length {widthr}e-45)')
print(f'(b) rest(): {nb} pairs (k, e), l = sum of the floors and h = l + number of terms, exact')
print(f'(c) total(): {nc} enclosures contain the value computed with 90 digits; largest width {mp.nstr(mp.mpf(dmax) / U, 3)} = {mp.nstr(mp.mpf(dmax), 3)} units of 1e-60;')
print(f'    bounds of the term of the free pair: up to {mp.nstr(mp.mpf(wfree), 3)} units of 1e-60 apart (so not consecutive multiples)')
print('(d) exponents e = k + 2p, 0 <= p <= m-k, 1 <= k <= m-1: complete')

# (e) ---------------------------------------------------------------------------------------------
def rejected(ex):
    try: verify(ex); return False
    except (AssertionError, ZeroDivisionError, ValueError, OverflowError): return True
by = {(e['N'], e['order']): e for e in J['examples']}; res = {}
def control(name, f):
    k = t = 0
    for key in ((59, 58), (45, 44), (59, 59), (83, 83), (117, 117)):
        ex = copy.deepcopy(by[key]); f(ex); t += 1; k += rejected(ex)
    res[name] = f'{k} of {t}'
def ch(j, i, fac):
    def f(ex): ex['pairs'][j][i] = ex['pairs'][j][i] * fac.numerator // fac.denominator
    return f
control('t_3 enlarged by 3%', ch(2, 1, F(103, 100)))
control('r_3 enlarged by 1%', ch(2, 0, F(101, 100)))
def f(ex): ex['order'] += 1 if ex['order'] < ex['N'] else -1
control('other order', f)
def f(ex): ex['free'] = (ex['free'] + 1) % len(ex['pairs'])
control('other free pair (accepted if the data are consistent: S_(m,0) = 0 holds up to 1e-10)', f)
def f(ex): ex['positive'][0] += 1
control('multiplicity + 1', f)
def f(ex): ex['positive'][0] += 2; ex['pairs'].pop(0)
control('one pair replaced by two more points a', f)
def f(ex): ex['pairs'][ex['free']][0] += 10 ** 4
control('approximate value of the free radius changed by 1e-6', f)
for name, v in res.items(): print(f'(e) rejected: {v} vectors - {name}')

# (f) ---------------------------------------------------------------------------------------------
part = textwrap.dedent(body[v1:v2]).replace('range(lo + 1, 20001)', 'range(lo + 1, 2001)'); log = []
def lists(ex):
    g = dict(J=dict(examples=ex), verify=lambda e: (e['N'], e['order'], 0.1, (1, 2), {}), report=lambda *a: log.append(a)); log.clear()
    try: exec(part, g); return 'accepted, reports: ' + log[-1][0].split(':')[0]
    except (AssertionError, IndexError) as err: return 'rejected'
E = J['examples']; without = lambda *keys: [e for e in E if (e['N'], e['order']) not in keys]
print('(f) complete file:', lists(E))
for keys in ([(80, 80)], [(59, 59)], [(59, 58)], [(117, 117)], [(50, 49)], [(45, 44)]): print(f'    without {keys}:', lists(without(*keys)))
print('    with N = 80 twice:', lists(E + [by[80, 80]]))
print('all assertions passed')
