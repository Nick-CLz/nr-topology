# mechanical checks of the text of my part: repeated words, unbalanced braces/dollars per paragraph, typed-in numbers of sections/theorems, old notation
import re
T = open('lean/scratch/ref/final/paper.tex', encoding='utf-8').read().split('\n')
C = open('lean/scratch/ref/final/changes.txt', encoding='utf-8').read()
mine = [i for i in range(len(T)) if not (1304 <= i + 1 <= 1583)]
for i in mine:
    s = T[i]
    if s.lstrip().startswith('%'): continue
    m = re.search(r'\b(\w+)\s+\1\b', re.sub(r'\$[^$]*\$|\\[a-zA-Z]+\{[^}]*\}|\\[a-zA-Z]+', ' ', s))
    if m and m.group(1).lower() not in ('that',): print('repeated word', i + 1, m.group(0))
    if len(re.findall(r'(?<!\\)\$', s)) % 2: print('odd number of $', i + 1, s[:80])
    for m in re.finditer(r'(?:Theorem|Lemma|Section|Remark|Proposition|Corollary|Step|equation)s?[~ ]+(\d+(?:\.\d+)?)', s):
        print('typed number', i + 1, s[max(0, m.start() - 30):m.end() + 40])
    for w in ('Toeplitz', 'n\\ge30', 'le29', 'b_e', 'b_o', 'evensol', 'sec:toeplitz', 'sec:products', 'Chapter', 'TODO', 'XXX', '??'):
        if w in s: print('old notion?', w, i + 1, s[max(0, s.find(w) - 60):s.find(w) + 60])
txt = '\n'.join(T); 
for a, b in (('{', '}'),): print('braces', txt.count(a) - txt.count(b))
for env in set(re.findall(r'\\begin\{(\w+\*?)\}', txt)): 
    if len(re.findall(r'\\begin\{' + re.escape(env) + r'\}', txt)) != len(re.findall(r'\\end\{' + re.escape(env) + r'\}', txt)): print('unbalanced', env)
# spelling of a few words in both variants
for a, b in (('centred', 'centered'), ('neighbour', 'neighbor'), ('formaliz', 'formalis'), ('optimiz', 'optimis'), ('labelled', 'labeled'), ('normaliz', 'normalis'), ('honour','honor'), ('colour','color')):
    print(a, txt.count(a), b, txt.count(b))
