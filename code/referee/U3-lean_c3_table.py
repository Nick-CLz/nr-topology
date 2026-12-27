# every theorem of the README table: does it exist, is it in a file of the row, is it in Axioms.lean, and is every file of the row used
import re, glob
L = 'lean/'
where = {}
for f in glob.glob(L + 'NRConjecture/*.lean'):
    base = f.split('/')[-1][:-5]
    ns = []
    for i, l in enumerate(open(f, encoding='utf-8').read().split('\n')):
        m = re.match(r'^namespace (\S+)', l)
        if m: ns.append(m.group(1))
        m = re.match(r'^end (\S+)', l)
        if m and ns and ns[-1] == m.group(1): ns.pop()
        m = re.match(r'^(?:@\[[^\]]*\] )?(?:private )?(?:protected )?(theorem|lemma|def|noncomputable def|structure|abbrev) ([^\s:({\[]+)', l)
        if m: where.setdefault('.'.join(ns + [m.group(2)]), []).append((base, i + 1))
ax = [l.split()[-1] for l in open(L + 'Axioms.lean') if l.startswith('#print axioms')]
seen = []
for l in open(L + 'README.md', encoding='utf-8'):
    if not l.startswith('| ') or l.startswith('| Paper'): continue
    c = [t.strip() for t in l.strip().strip('|').split('|')]
    if len(c) != 3: print('ROW?', l); continue
    names = re.findall(r'`([^`]+)`', c[1]); files = re.findall(r'`([^`]+)`', c[2])
    full = []; stem = None
    for t in names:
        if t.startswith('…'):
            t = stem + t[1:]
        elif t.startswith('AsStated.lemma'):
            m = re.match(r'(AsStated\.lemma_\d+_\d+)', t); stem = m.group(1)
        full.append('NR.' + t)
    used = set()
    for t in full:
        if t not in where:
            print('MISSING', t); continue
        b = {x[0] for x in where[t]}; used |= b
        flag = '' if b & set(files) else '   <-- file not in the row: ' + str(files)
        a = '' if t in ax else '   <-- not in Axioms.lean'
        seen.append(t)
        print(f'{t:50s} {sorted(b)}{flag}{a}')
    ex = [x for x in files if x not in used]
    if ex: print('    files of the row without a theorem of the row:', ex, '|', c[0][:60])
print('in Axioms.lean but not in the table:', [t for t in ax if t not in seen])
print('number of theorems in the table', len(set(seen)), 'of', len(ax))
