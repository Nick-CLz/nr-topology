#!/usr/bin/env python3
"""R12-cold-reader: numbers of all labels of paper/main.tex as LaTeX (amsart) assigns them, and the list of all references with context.
    python3 R12-cold-reader_refs.py [label ...]     # without arguments: table label -> number; with labels: every place that uses them
Numbering: theorem-like environments share one counter that restarts in each section; equations are numbered through the paper."""
import os, re, sys
root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
lines = [re.sub(r'(?<!\\)%.*', '', l) for l in open(os.path.join(root, 'paper', 'main.tex'), encoding='utf-8').read().split('\n')]
THM = {'theorem': 'Theorem', 'lemma': 'Lemma', 'proposition': 'Proposition', 'corollary': 'Corollary', 'remark': 'Remark'}
sec = sub = thm = eq = 0
cur, num, where = None, {}, {}
in_align = False
for i, l in enumerate(lines, 1):
    for m in re.finditer(r'\\section\{|\\subsection\{|\\begin\{(\w+\*?)\}|\\end\{(\w+\*?)\}|\\label\{([^}]+)\}|\\\\', l):
        s = m.group(0)
        if s == '\\section{': sec, sub, thm, cur = sec + 1, 0, 0, f'Section {sec + 1}'
        elif s == '\\subsection{': sub += 1; cur = f'Section {sec}.{sub}'
        elif m.group(1) in THM: thm += 1; cur = f'{THM[m.group(1)]} {sec}.{thm}'
        elif m.group(1) == 'equation': eq += 1; cur = f'({eq})'
        elif m.group(1) == 'align': eq += 1; cur = f'({eq})'; in_align = True
        elif m.group(2) == 'align': in_align = False
        elif s == '\\\\' and in_align: eq += 1; cur = f'({eq})'
        elif m.group(3): num[m.group(3)] = cur; where[m.group(3)] = i
if len(sys.argv) == 1:
    for k in num: print(f'{num[k]:18s} line {where[k]:5d}  {k}')
else:
    for lab in sys.argv[1:]:
        print('==', lab, num[lab], 'defined in line', where[lab])
        for i, l in enumerate(lines, 1):
            for m in re.finditer(r'\\(?:eq)?ref\{' + re.escape(lab) + r'\}', l):
                print(f'  line {i}: ...{l[max(0, m.start() - 110):m.end() + 110]}...')
