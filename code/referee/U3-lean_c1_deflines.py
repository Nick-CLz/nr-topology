# number of source lines of the definitions of the README list and of the computed dependency closure (doc comments not counted)
import re, glob
src = {}
for f in sorted(glob.glob('lean/NRConjecture/*.lean')):
    L = open(f, encoding='utf-8').read().split('\n')
    i = 0
    while i < len(L):
        m = re.match(r'^(noncomputable )?(def|abbrev|structure) ([\w\'.₀-₉]+)', L[i])
        if m:
            j = i + 1
            while j < len(L) and L[j].strip() != '' and not re.match(r'^(/--|theorem|lemma|noncomputable def|def|end|open|macro|structure)', L[j]):
                j += 1
            src.setdefault(m.group(3), []).append((f.split('/')[-1], i + 1, j - i, L[i:j]))
            i = j
        else:
            i += 1
readme18 = 'potential ConstOnCircle IsRegularPolygon coef sys Gk E sysMap Sol rotSetoid enorm2 potentialR fourierR dir pairV pairVstar G expSum'.split()
intro = 'potential ConstOnCircle IsRegularPolygon Conjecture ShiftedConjecture coef sys Gk E sysMap Sol rotSetoid enorm2 potentialR potentialExp'.split()
def show(name, l):
    tot = 0
    print('==', name, len(l))
    for d in l:
        for (f, ln, k, t) in src[d]:
            if d in ('E','G') and f not in ('System.lean','Radial.lean'): continue
            tot += k
            print(f'   {d:18s} {f:22s} line {ln:4d}  {k:2d} lines')
    print('   total', tot)
show('README list', readme18)
show('closure of the theorems of the introduction (table rows 1.1-1.6)', intro)
show('missing', ['Conjecture', 'ShiftedConjecture', 'potentialExp', 'exponentE', 'cc'])
for d in ['rotSetoid', 'coef', 'fourierR']:
    print('\n'.join(src[d][0][3])); print()
