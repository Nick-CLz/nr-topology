# V2: compares the 74 vectors in lean/NRConjecture/ExamplesData.lean with code/degree_examples.json (times 2^20)
import json, re, os
from fractions import Fraction as Fr
root = os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../../..'))
d = json.load(open(root + '/code/degree_examples.json'))
U = d['unit']
src = open(root + '/lean/NRConjecture/ExamplesData.lean').read()
lean = {}
for m in re.finditer(r'theorem examples_good_(\d+)_(\d+) : ExamplesGood (\d+) (\d+) := ⟨(.*?),\s*by decide \+kernel⟩', src, re.S):
    order, N = int(m.group(3)), int(m.group(4))
    body = '(' + m.group(5).replace('\n', ' ') + ')'
    mu, lo, neg, pairs, ps = eval(body, {'__builtins__': {}})
    lean[(order, N)] = (mu, lo, neg, pairs, ps)
S = 2 ** 20
js = {(e['order'], e['N']): e for e in d['examples']}
print('vectors in json, in lean, same index set:', len(js), len(lean), set(js) == set(lean))
print('orders N-1:', sorted(N for (o, N) in js if o == N - 1)[0:1], sorted(N for (o, N) in js if o == N - 1)[-1:], ' orders N:', min(N for (o, N) in js if o == N), max(N for (o, N) in js if o == N))
maxd = 0; maxa = 0; maxfree = 0; bad = 0; negs = set(); maxcomp = 0
for key, e in js.items():
    mu, lo, neg, pairs, ps = lean[key]
    c, A = e['positive']
    if c != mu: bad += 1
    a = Fr(A, U) * S
    maxa = max(maxa, abs(float(a - lo)))
    n0 = e.get('negative')
    negs.add(len(neg))
    if (n0 is None) != (len(neg) == 0): bad += 1
    if n0 is not None:
        maxd = max(maxd, abs(float(Fr(n0, U) * S - neg[0])))
    if len(pairs) != len(e['pairs']): bad += 1
    P = []
    for i, (R, T) in enumerate(e['pairs']):
        r = Fr(R, U)
        den = U * U + T * T
        re_, im_ = -r * Fr(U * U - T * T, den) * S, -r * Fr(2 * U * T, den) * S
        P.append((re_, abs(im_), i == e['free']))
    # match each json pair with the nearest lean pair
    used = set()
    for (x, y, free) in P:
        j = min((j for j in range(len(pairs)) if j not in used), key=lambda j: float((pairs[j][0] - x) ** 2 + (pairs[j][1] - y) ** 2))
        used.add(j)
        dist = float((pairs[j][0] - x) ** 2 + (pairs[j][1] - y) ** 2) ** 0.5
        maxd = max(maxd, dist); maxcomp = max(maxcomp, abs(float(pairs[j][0] - x)), abs(float(pairs[j][1] - y)))
        if free: maxfree = max(maxfree, dist)
    if len(neg) > 1: bad += 1
print('structure differences (multiplicity, number of pairs, negative number):', bad, ' lengths of neg:', negs)
print('largest distance of a coordinate (without a) from the integer point:', maxd, ' largest component:', maxcomp, ' for the free pair:', maxfree)
print('largest |2^20 a_json - lo|:', maxa, ' 2^20/10^4 =', S / 1e4)
print('N = mu+neg+2 pairs in all cases:', all(k[1] == v[0] + len(v[2]) + 2 * len(v[3]) for k, v in lean.items()))
print('largest number of binary digits of (coordinate)^(order+..):', max(k[0] for k in lean) )
