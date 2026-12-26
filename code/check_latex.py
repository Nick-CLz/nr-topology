#!/usr/bin/env python3
"""Static checks for a LaTeX file (no TeX installation needed).
    python3 check_latex.py ../paper/proof.tex
Checks: environments, braces, $...$ and \\[ \\], \\left/\\right, labels, references, citations, undefined macros (heuristic), long lines.
This does not replace compiling the paper."""
import re, sys
src = open(sys.argv[1], encoding='utf-8').read()
lines = src.split('\n')
clean = '\n'.join(re.sub(r'(?<!\\)%.*', '', l) for l in lines)
bad = 0
def err(msg):
    global bad; bad += 1; print('PROBLEM', msg)
def line_of(pos): return clean.count('\n', 0, pos) + 1
# environments
st = []
for m in re.finditer(r'\\(begin|end)\{([^}]+)\}', clean):
    if m[1] == 'begin': st.append((m[2], line_of(m.start())))
    elif not st or st[-1][0] != m[2]: err(f'line {line_of(m.start())}: \\end{{{m[2]}}} does not match {st[-1] if st else None}'); st and st.pop()
    else: st.pop()
for e in st: err(f'environment {e} not closed')
# braces
depth = 0
for i, c in enumerate(clean):
    if c in '{}' and (i == 0 or clean[i - 1] != '\\' or (i > 1 and clean[i - 2] == '\\')):
        depth += 1 if c == '{' else -1
        if depth < 0: err(f'line {line_of(i)}: extra closing brace'); depth = 0
if depth: err(f'{depth} braces not closed')
# paragraphs: $ parity, \left \right, \[ \]
for par in re.finditer(r'(?:[^\n]+\n?)+', clean):
    t = par[0]
    if len(re.findall(r'(?<!\\)\$', t)) % 2: err(f'line {line_of(par.start())}: odd number of $ in paragraph')
    if len(re.findall(r'\\left(?![a-z])', t)) != len(re.findall(r'\\right(?![a-z])', t)): err(f'line {line_of(par.start())}: \\left/\\right not balanced')
    if len(re.findall(r'(?<!\\)\\\[', t)) != len(re.findall(r'(?<!\\)\\\]', t)): err(f'line {line_of(par.start())}: \\[ \\] not balanced')
labels = re.findall(r'\\label\{([^}]+)\}', clean)
for l in set(labels):
    if labels.count(l) > 1: err(f'label {l} defined {labels.count(l)} times')
refs = set(re.findall(r'\\(?:eq|page|auto|c)?ref\{([^}]+)\}', clean))
for r in sorted(refs - set(labels)): err(f'reference to undefined label {r}')
unused = sorted(set(labels) - refs)
bib = re.findall(r'\\bibitem\{([^}]+)\}', clean)
cites = {c.strip() for m in re.findall(r'\\cite(?:\[[^\]]*\])?\{([^}]+)\}', clean) for c in m.split(',')}
for c in sorted(cites - set(bib)): err(f'citation of undefined entry {c}')
for c in sorted(set(bib) - cites): err(f'bibliography entry never cited: {c}')
print('environments', len(re.findall(r'\\begin\{', clean)), '| labels', len(labels), '| never referenced:', ', '.join(unused) or 'none')
known = set('''documentclass usepackage newtheorem theoremstyle newcommand DeclareMathOperator title author date begin end maketitle section subsection
label ref eqref cite bibitem emph textup textbf item today dots cdots ldots le ge ne sum prod int infty pi theta nu lambda mu kappa gamma alpha beta eta omega sigma tau rho phi varphi psi xi zeta
epsilon varepsilon vartheta Phi Psi Gamma Delta Pi partial frac tfrac dfrac binom tbinom sqrt cosh sinh coth sin cos exp log min max det bigl bigr Bigl Bigr biggl biggr bigg Big big left right quad qquad
mathbb mathcal mathsf mathrm widehat hat bar overline dot in subset to mapsto times oplus cong setminus emptyset prime ker arg ell text hyperref
atop perp equiv sim Re Im newblock medskip smallskip bigskip noindent and or not mid colon langle rangle lfloor rfloor lceil rceil iff implies pm mp approx ll gg'''.split())
own = set(re.findall(r'\\newcommand\{\\(\w+)\}', src)) | set(re.findall(r'\\DeclareMathOperator\{\\(\w+)\}', src))
used = {m for m in re.findall(r'\\([A-Za-z]+)', clean)}
print('macros to double-check by eye:', ', '.join(sorted(used - known - own)) or 'none')
print('RESULT', 'no problems found' if not bad else f'{bad} problems')
sys.exit(bool(bad))
