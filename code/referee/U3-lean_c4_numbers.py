# numbers of theorems, sections and equations cited in the README and in the Lean files, next to numbers.txt
import re, glob, os
D='lean/'
num = open(D+'scratch/ref/final/numbers.txt', encoding='utf-8').read()
print(num[:6000]); print('... total', len(num))
pat = re.compile(r"(?:Theorems?|Lemmas?|Propositions?|Corollary|Remarks?|Sections?) \d+(?:\.\d+)?(?:\([iv]+\))?(?:(?:,| and| to|–) \d+\.\d+(?:\([iv]+\))?)*|\(\d{1,2}\)|label `[^`]*`")
from collections import defaultdict
c = defaultdict(set)
for f in sorted(glob.glob(D+'NRConjecture/*.lean'))+[D+'README.md', D+'Axioms.lean', D+'NRConjecture.lean']:
    t = open(f, encoding='utf-8').read()
    # only comments of Lean files
    if f.endswith('.lean'):
        parts = re.findall(r'/-.*?-/', t, flags=re.S) + re.findall(r'--[^\n]*', t)
        t = '\n'.join(parts)
    for m in pat.finditer(t):
        s = m.group(0)
        if re.fullmatch(r'\(\d{1,2}\)', s):
            a = max(0, m.start()-45); ctx = t[a:m.end()+5].replace('\n',' ')
            c['EQ '+s].add(os.path.basename(f)+': '+ctx)
        else:
            c[s].add(os.path.basename(f))
print('=================== citations')
for k in sorted(c):
    if k.startswith('EQ '):
        for x in sorted(c[k])[:4]: print(k, '|', x)
    else:
        print(k, '|', ', '.join(sorted(c[k])))
