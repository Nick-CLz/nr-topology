# compares the 74 vectors in ExamplesData.lean with code/degree_examples.json ("multiplied by 2^20 and rounded to integers")
import json, re
from mpmath import mp, mpf, iv
mp.dps = 60
d = json.load(open('code/degree_examples.json'))
unit = mpf(d['unit']); ex = d['examples']
print('unit', d['unit'], 'number of examples', len(ex)); print({k: (v if not isinstance(v, list) or len(v) < 4 else v[:2]) for k, v in ex[0].items()})
txt = open('lean/NRConjecture/ExamplesData.lean', encoding='utf-8').read()
thms = re.findall(r'theorem examples_good_(\d+)_(\d+) : ExamplesGood (\d+) (\d+) := ⟨(\d+), (\d+), \[([^\]]*)\],\s*\[(.*?)\],\s*\[(.*?)\],\s*by decide \+kernel⟩', txt, re.S)
print('Lean theorems', len(thms))
lean = {}
for a, b, m, N, mu, lo, neg, pairs, ps in thms:
    assert (a, b) == (m, N)
    prs = [(int(u), int(v)) for u, v in re.findall(r'\((-?\d+), (\d+)\)', pairs)]
    lean[(int(m), int(N))] = (int(mu), int(lo), [int(t) for t in neg.split(',') if t.strip()], prs)
sc = mpf(2) ** 20
worst = 0; worsta = 0; cnt = 0; over = 0; tot = 0; miss = []
stat = {}
for e in ex:
    N = e['N'] if 'N' in e else None
    m = e.get('order', e.get('m'))
    key = (int(m), int(N))
    if key not in lean: miss.append(key); continue
    mu, lo, neg, prs = lean[key]
    c, A = e['positive']
    a = mpf(A) / unit * sc
    da = max(abs(a - lo), abs(a - lo - 1)); worsta = max(worsta, da)
    assert int(c) == mu, (key, c, mu)
    ng = e.get('negative')
    l1 = [] if ng in (None, 0) else [mpf(ng) / unit * sc]
    assert len(l1) == len(neg), key
    dif = [abs(x - y) for x, y in zip(l1, neg)]
    pj = []
    for R, T in e['pairs']:
        r = mpf(R) / unit; z = (mp.mpc(unit, T)) ** 2 / (unit ** 2 + mpf(T) ** 2)
        y = -r * z * sc
        pj.append((y.real, abs(y.imag)))
    assert len(pj) == len(prs), (key, len(pj), len(prs))
    # match greedily by nearest
    rest = list(prs)
    for i, (u, v) in enumerate(pj):
        j = min(range(len(rest)), key=lambda t: abs(rest[t][0] - u) + abs(rest[t][1] - v))
        q = rest.pop(j)
        dd = [abs(q[0] - u), abs(q[1] - v)]
        fr = (i == e.get('free'))
        for t in dd:
            tot += 1
            if t > mpf('0.5') + mpf('1e-9'): over += 1
            if fr: stat['free'] = max(stat.get('free', 0), t)
            else: stat['other'] = max(stat.get('other', 0), t)
        dif += dd
    worst = max([worst] + dif); cnt += 1
print('compared', cnt, 'missing', miss, 'Lean only', sorted(set(lean) - {(int(e.get("order", e.get("m"))), int(e["N"])) for e in ex}))
print('largest difference of a coordinate other than a:', mp.nstr(worst, 6), ' free pair:', mp.nstr(stat.get('free', 0), 6), ' other pairs:', mp.nstr(stat.get('other', 0), 6))
print('numbers (real/imaginary parts of pairs) that differ by more than 0.5:', over, 'of', tot)
print('largest distance of the scaled a from the Lean interval [lo, lo+1]:', mp.nstr(worsta, 6), '  2^20/10^4 =', mp.nstr(sc / 10 ** 4, 6))
