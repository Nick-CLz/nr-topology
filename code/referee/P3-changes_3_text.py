#!/usr/bin/env python3
"""P3-changes, part 3: references, citations, numbering and the ranges of n in the new version of paper/main.tex.

    python3 P3-changes_3_text.py [FILE.tex [FILE.txt]]

Default: paper/main.tex of this repository.  FILE.txt is the plain text of the typeset paper (optional): with it the theorem numbers
computed here from the TeX source are compared with the printed ones.  Nothing is written."""
import os, re, sys

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(os.path.dirname(here))
TEX = sys.argv[1] if len(sys.argv) > 1 else os.path.join(root, 'paper', 'main.tex')
raw = open(TEX, encoding='utf-8').read()
lines = [re.sub(r'(?<!\\)%.*', '', l) for l in raw.split('\n')]
text = '\n'.join(lines)

# ---- numbering: sections, subsections and the environments that share the theorem counter
env = {}
for l in lines:
    m = re.match(r'\\newtheorem\{(\w+)\}(?:\[(\w+)\])?\{([^}]*)\}(?:\[(\w+)\])?', l)
    if m: env[m.group(1)] = (m.group(2), m.group(3), m.group(4))
print('theorem-like environments:', {k: v for k, v in env.items()})
sec = sub = thm = eq = 0; label = {}; cur = None; stack = []; eqs = []
body = text[text.index(r'\begin{document}'):]; off = text[:text.index(r'\begin{document}')].count('\n')
for i, l in enumerate(body.split('\n')):
    ln = i + off + 1
    for m in re.finditer(r'\\(section|subsection)(\*?)\{|\\begin\{(\w+\*?)\}|\\end\{(\w+\*?)\}|\\label\{([^}]*)\}|\\appendix', l):
        if m.group(1) == 'section' and not m.group(2): sec += 1; sub = thm = 0; cur = ('Section', f'{sec}')
        elif m.group(1) == 'subsection' and not m.group(2): sub += 1; cur = ('Section', f'{sec}.{sub}')
        elif m.group(3):
            e = m.group(3); stack.append((e, cur))
            if e in env: thm += 1; cur = (env[e][1], f'{sec}.{thm}')
            elif e in ('equation',): eq += 1; cur = ('Eq', f'({eq})')
        elif m.group(4):
            e, c = stack.pop(); assert e == m.group(4), (ln, e, m.group(4))
            if e in env or e == 'equation': cur = c
        elif m.group(5) and stack and stack[-1][0] == 'align':              # every labelled line of align has its own number
            assert m.group(5) not in label; eq += 1; label[m.group(5)] = (('Eq', f'({eq})'), ln)
        elif m.group(5):
            assert m.group(5) not in label, m.group(5); label[m.group(5)] = (cur, ln)
assert not stack
refs = [(m.group(1), m.group(2), text[:m.start()].count('\n') + 1) for m in re.finditer(r'\\(ref|eqref|pageref)\{([^}]*)\}', text)]
cites = [(c.strip(), text[:m.start()].count('\n') + 1) for m in re.finditer(r'\\cite(?:\[[^\]]*\])?\{([^}]*)\}', text) for c in m.group(1).split(',')]
bib = re.findall(r'\\bibitem\{([^}]*)\}', text)
print(f'{len(label)} labels, {len(refs)} references, {len(cites)} citations, {len(bib)} entries in the bibliography')
print('references without label:', sorted({r for _, r, _ in refs} - set(label)), ' labels never used:', sorted(set(label) - {r for _, r, _ in refs}))
print('citations without entry:', sorted({c for c, _ in cites} - set(bib)), ' entries never cited:', sorted(set(bib) - {c for c, _ in cites}))
assert not ({r for _, r, _ in refs} - set(label)) and not ({c for c, _ in cites} - set(bib))

# ---- the word before every \ref agrees with the kind of the object
kind = {'Theorem': 'Theorem', 'Theorems': 'Theorem', 'Proposition': 'Proposition', 'Propositions': 'Proposition', 'Lemma': 'Lemma', 'Lemmas': 'Lemma', 'Remark': 'Remark',
        'Remarks': 'Remark', 'Section': 'Section', 'Sections': 'Section', 'Corollary': 'Corollary', 'Definition': 'Definition'}
bad = 0; flat = text
for m in re.finditer(r'(\w+)(?:~|\s)(?:\\ref\{([^}]*)\})', flat):
    w, r = m.group(1), m.group(2)
    if w in kind:
        k = label[r][0][0]
        if not k.startswith(kind[w]): bad += 1; print('   wrong word?', w, r, label[r], 'line', flat[:m.start()].count('\n') + 1)
for m in re.finditer(r'\\eqref\{([^}]*)\}', flat):
    if label[m.group(1)][0][0] != 'Eq': bad += 1; print('   eqref to', label[m.group(1)])
print('references whose word does not agree with the kind of the object:', bad)

want = ['thm:main', 'thm:cosine', 'thm:topology', 'thm:negshift', 'thm:topneg', 'thm:limits', 'prop:criterion', 'prop:elementary', 'thm:kernel', 'thm:fourier', 'sec:limits', 'lem:nondeg', 'prop:square',
        'lem:local', 'rem:twomoduli', 'prop:degree', 'rem:three', 'thm:kernelneg', 'prop:negative', 'lem:KC', 'sec:toeplitz', 'eq:smallV', 'rem:topform', 'rem:computer', 'sec:relation', 'sec:products']
print('numbers:', '; '.join(f'{w} = {label[w][0][0]} {label[w][0][1]}' for w in want if w in label))
if len(sys.argv) > 2:
    txt = re.sub(r'\s+', ' ', open(sys.argv[2], encoding='utf-8').read()); miss = []
    for w, ((k, nr), ln) in label.items():
        if k not in ('Eq', 'Section') and not re.search(re.escape(k) + r'\s*' + re.escape(nr) + r'\b', txt): miss.append((w, k, nr))
    print('numbers that do not occur in the typeset text:', miss)

# ---- leftovers
print('placeholders @@..@@:', re.findall(r'@@\w*@@', raw), ' old label rem:degree:', raw.count('rem:degree'))
for pat in (r'the rigidity theorem', r'\bn\s*\\ge\s*(?:4[0-9]|5[0-9]|6[0-9])\b', r'n\\ge4[0-9]|n\\ge5[0-9]|n\\ge60', r'(?<![0-9.])(?:44|45|59|60|117|118)(?![0-9.])', r'n=6(?![0-9])'):
    print(f'-- {pat}')
    for i, l in enumerate(lines, 1):
        for m in re.finditer(pat, l): print(f'   {i}: ...{l[max(0, m.start() - 60):m.end() + 45]}...')
