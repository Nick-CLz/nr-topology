"""M2-changes, script 1: references, citations, environments, left-over symbols, ranges of n.

Usage: python3 M2-changes_1_refs.py NEW.tex [OLD.tex]
NEW.tex is the new version of paper/main.tex, OLD.tex the version read by the earlier referees.
Only the standard library is used; nothing is written.
"""
import re
import sys

new = open(sys.argv[1], encoding='utf-8').read()
old = open(sys.argv[2], encoding='utf-8').read() if len(sys.argv) > 2 else None


def strip_comments(t):
    return '\n'.join(re.sub(r'(?<!\\)%.*$', '', l) for l in t.split('\n'))


def analyse(t):
    s = strip_comments(t)
    lines = s.split('\n')
    lab, ref, cite, bib = {}, {}, {}, {}
    for i, l in enumerate(lines, 1):
        for x in re.findall(r'\\label\{([^}]*)\}', l):
            lab.setdefault(x, []).append(i)
        for x in re.findall(r'\\(?:eq)?ref\{([^}]*)\}', l):
            ref.setdefault(x, []).append(i)
        for y in re.findall(r'\\cite(?:\[(?:[^\[\]]|\{[^}]*\})*\])?\{([^}]*)\}', l):
            for x in y.split(','):
                cite.setdefault(x.strip(), []).append(i)
        for x in re.findall(r'\\bibitem\{([^}]*)\}', l):
            bib.setdefault(x, []).append(i)
    return s, lines, lab, ref, cite, bib


s, lines, lab, ref, cite, bib = analyse(new)
print('labels %d, distinct references %d, citations %d keys, bibliography %d entries' % (len(lab), len(ref), len(cite), len(bib)))
print('references without label      :', sorted(set(ref) - set(lab)))
print('labels defined twice          :', sorted(k for k, v in lab.items() if len(v) > 1))
print('labels never used             :', sorted(set(lab) - set(ref)))
print('citations without entry       :', sorted(set(cite) - set(bib)))
print('entries never cited           :', sorted(set(bib) - set(cite)))
print('every \\cite was recognised    :', len(re.findall(r'\\cite', s)) ==
      len(re.findall(r'\\cite(?:\[(?:[^\[\]]|\{[^}]*\})*\])?\{([^}]*)\}', s)))

# environments
stack, bad = [], []
for i, l in enumerate(lines, 1):
    for kind, env in re.findall(r'\\(begin|end)\{([^}]*)\}', l):
        if kind == 'begin':
            stack.append((env, i))
        elif not stack or stack[-1][0] != env:
            bad.append((env, i))
        else:
            stack.pop()
print('environments not balanced     :', bad, stack)
print('braces { }                    :', len(re.findall(r'(?<!\\)\{', s)), len(re.findall(r'(?<!\\)\}', s)))
print('display brackets \\[ \\]        :', len(re.findall(r'(?<!\\)\\\[', s)), len(re.findall(r'(?<!\\)\\\]', s)))
print('single dollars (even?)        :', len(re.findall(r'(?<!\\)\$', s)) % 2 == 0)

# kind of the object behind every label: the environment or sectioning command that is open at the label
kind = {}
open_env = []
last_sec = None
for i, l in enumerate(lines, 1):
    for tok in re.finditer(r'\\(begin|end)\{([^}]*)\}|\\(section|subsection)\b|\\label\{([^}]*)\}|\\item', l):
        if tok.group(1) == 'begin':
            open_env.append(tok.group(2))
        elif tok.group(1) == 'end':
            if open_env:
                open_env.pop()
        elif tok.group(3):
            last_sec = tok.group(3)
        elif tok.group(4):
            e = [x for x in open_env if x not in ('document', 'enumerate', 'itemize', 'aligned', 'split', 'gathered', 'cases')]
            kind[tok.group(4)] = e[-1] if e else last_sec
print('\nword in front of \\ref against the kind of the labelled object (only disagreements):')
words = {'Theorem': 'theorem', 'Theorems': 'theorem', 'Lemma': 'lemma', 'Lemmas': 'lemma', 'Proposition': 'proposition',
         'Propositions': 'proposition', 'Corollary': 'corollary', 'Remark': 'remark', 'Remarks': 'remark',
         'Section': 'section', 'Sections': 'section'}
n = 0
for m in re.finditer(r'(Theorems?|Lemmas?|Propositions?|Corollary|Remarks?|Sections?)[~ ]\\ref\{([^}]*)\}', s):
    n += 1
    k = kind.get(m.group(2))
    w = words[m.group(1)]
    if not (k == w or (w == 'section' and k in ('section', 'subsection'))):
        print('   line %d: %s -> %s is a %s' % (s[:m.start()].count('\n') + 1, m.group(1), m.group(2), k))
print('   %d compared' % n)
eq = [(x, kind.get(x)) for x in re.findall(r'\\eqref\{([^}]*)\}', s)]
print('\\eqref to something that is no display:', sorted({x for x, k in eq if k not in ('equation', 'align', 'multline', 'gather')}))

# left-over symbols and place holders
print('\nplace holders and left-overs:')
for pat in (r'@@', r'\?\?', r'TODO', r'XXX', r'\\varepsilon_v', r'\\partial_v', r'v=m\^2-\\nu', r'v=m\^2', r'\\,v\b'):
    hits = [i for i, l in enumerate(lines, 1) if re.search(pat, l)]
    print('   %-20s %s' % (pat, hits))

# doubled words
dw = [(s[:m.start()].count('\n') + 1, m.group(0)) for m in re.finditer(r'\b([A-Za-z]{2,})\s+\1\b', s)]
print('doubled words:', dw)

# every place where a bound for n occurs
print('\nplaces with n and 4, 5, 6, 29, 30 (line: text around):')
for m in re.finditer(r'[^.\n]{0,60}(?:n\s*\\(?:le|ge)\s*(?:4|5|6|29|30)\b|\\le\s*n\s*\\le\s*(?:4|5|29|30)\b|n\s*=\s*(?:5|6|29|30)\b)[^.\n]{0,50}', s):
    print('   %4d: %s' % (s[:m.start()].count('\n') + 1, m.group(0).strip()))

if old:
    _, ol, olab, oref, ocite, obib = analyse(old)
    print('\nagainst the old version')
    print('   labels removed             :', sorted(set(olab) - set(lab)))
    print('   labels added               :', sorted(set(lab) - set(olab)))
    print('   citations added            :', sorted(set(cite) - set(ocite)))
    print('   entries removed            :', sorted(set(obib) - set(bib)))
