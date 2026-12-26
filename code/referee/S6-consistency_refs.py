#!/usr/bin/env python3
"""S6-consistency: static checks of paper/main.tex (no TeX engine needed).

 (1) every \\ref / \\eqref has a \\label, no duplicate labels, labels never referred to;
 (2) every \\cite key has a \\bibitem and vice versa; entries carrying a "to be verified" comment;
 (3) leftovers of the old explicit constants (threshold 2 n^3, H >= n^3/2) in the paper, the notes, the README
     and the top-level scripts;
 (4) a table "label -> kind of environment and its first line" and the list of all references with their line,
     for the manual comparison "does the cited label state what the citing sentence says".

Read-only.  Paths are computed from __file__.  Usage: python3 S6-consistency_refs.py [--refs]
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..'))
TEX = os.path.join(ROOT, 'paper', 'main.tex')


def read(path):
    with open(path, encoding='utf-8') as fh:
        return fh.read().split('\n')


def strip_comment(line):
    # remove a TeX comment (an unescaped %)
    out = []
    i = 0
    while i < len(line):
        ch = line[i]
        if ch == '\\' and i + 1 < len(line):
            out.append(line[i:i + 2])
            i += 2
            continue
        if ch == '%':
            break
        out.append(ch)
        i += 1
    return ''.join(out)


def main():
    lines = read(TEX)
    body = [strip_comment(l) for l in lines]
    labels = {}
    dup = []
    env_stack = []
    label_env = {}
    for no, l in enumerate(body, 1):
        for mm in re.finditer(r'\\begin\{([a-zA-Z*]+)\}(\[[^\]]*\])?', l):
            env_stack.append((mm.group(1), no))
        for mm in re.finditer(r'\\label\{([^}]+)\}', l):
            key = mm.group(1)
            if key in labels:
                dup.append((key, labels[key], no))
            labels[key] = no
            envs = [e for e, _ in env_stack if e not in ('document', 'enumerate', 'proof', 'align', 'align*')]
            label_env[key] = env_stack[-1][0] if env_stack else 'section'
            if l.lstrip().startswith('\\section') or l.lstrip().startswith('\\subsection'):
                label_env[key] = 'section'
        for mm in re.finditer(r'\\end\{([a-zA-Z*]+)\}', l):
            if env_stack and env_stack[-1][0] == mm.group(1):
                env_stack.pop()
    refs = []
    for no, l in enumerate(body, 1):
        for mm in re.finditer(r'\\(eqref|ref)\{([^}]+)\}', l):
            refs.append((no, mm.group(1), mm.group(2)))
    undefined = sorted({(k, no) for no, _, k in refs if k not in labels})
    used = {k for _, _, k in refs}
    unused = sorted((labels[k], k) for k in labels if k not in used)
    print(f'[1] labels: {len(labels)}; references (\\ref + \\eqref): {len(refs)}')
    print(f'    undefined references: {undefined if undefined else "none"}')
    print(f'    duplicate labels: {dup if dup else "none"}')
    print(f'    labels never referred to ({len(unused)}): ' + ', '.join(f'{k} (l.{no})' for no, k in unused))
    # \eqref used for a non-equation label, or \ref for an equation label
    wrong = []
    for no, kind, k in refs:
        if k not in labels:
            continue
        is_eq = k.startswith('eq:')
        if (kind == 'eqref') != is_eq:
            wrong.append((no, kind, k))
    print(f'    \\eqref/\\ref used with the wrong kind of label: {wrong if wrong else "none"}')
    # forward references to equation labels (information only)
    cites = []
    for no, l in enumerate(body, 1):
        for mm in re.finditer(r'\\cite(?:\[[^\]]*\])?\{([^}]+)\}', l):
            for key in mm.group(1).split(','):
                cites.append((no, key.strip()))
    bib = {}
    tbv = []
    for no, l in enumerate(lines, 1):
        mm = re.search(r'\\bibitem\{([^}]+)\}', l)
        if mm:
            bib[mm.group(1)] = no
            if 'to be verified' in l:
                tbv.append((mm.group(1), no, l[l.index('%'):].strip() if '%' in l else ''))
    cited = {k for _, k in cites}
    print(f'[2] \\cite keys used: {sorted(cited)}')
    print(f'    \\bibitem keys:   {sorted(bib)}')
    print(f'    cited without \\bibitem: {sorted(cited - set(bib)) or "none"};  '
          f'\\bibitem never cited: {sorted(set(bib) - cited) or "none"}')
    for key in sorted(bib):
        where = sorted({no for no, k in cites if k == key})
        print(f'      {key:11s} bibitem l.{bib[key]}, cited on lines {where}')
    print(f'    entries marked "to be verified" ({len(tbv)}):')
    for key, no, com in tbv:
        print(f'      {key:11s} l.{no}: {com}')
    # (3) leftovers of old constants
    pats = [
        (r'2\s*\\?,?\s*n\s*\^\s*\{?3\}?', '2 n^3'),
        (r'n\s*\^\s*\{?3\}?\s*/\s*2(?!\d)', 'n^3/2'),
        (r'\\t?frac\s*\{?1\}?\s*\{?2\}?\s*n\s*\^\s*\{?3\}?', '(1/2) n^3'),
        (r'\\t?frac\s*12\s*n\s*\^\s*\{?3\}?', '(1/2) n^3'),
        (r'n³\s*/\s*2(?!\d)', 'n^3/2'),
        (r'2\s*n³', '2 n^3'),
        (r'0\.26\s*n', '0.26 n^{3/2} (old numerical threshold)'),
    ]
    files = [os.path.join('paper', 'main.tex'), 'README.md', os.path.join('notes', 'STATUS.md'),
             os.path.join('notes', 'BRIEF.md')]
    for fn in sorted(os.listdir(os.path.join(ROOT, 'code'))):
        if fn.endswith('.py'):
            files.append(os.path.join('code', fn))
    print('[3] occurrences of the old constants (2 n^3, n^3/2):')
    for rel in files:
        path = os.path.join(ROOT, rel)
        if not os.path.exists(path):
            continue
        for no, l in enumerate(read(path), 1):
            hits = sorted({name for pat, name in pats if re.search(pat, l)})
            # do not count 3/2 exponents such as n^{3/2}
            l2 = re.sub(r'n\s*\^\s*\{3/2\}', '', l)
            l2 = re.sub(r'n\^\(3/2\)|n\^1\.5|n\*\*1\.5', '', l2)
            hits = sorted({name for pat, name in pats if re.search(pat, l2)})
            if hits:
                print(f'    {rel}:{no}: [{", ".join(hits)}] {l.strip()[:150]}')
    if '--refs' in sys.argv:
        print('[4] labels:')
        for k in sorted(labels, key=lambda z: labels[z]):
            print(f'    l.{labels[k]:4d}  {k:18s} in {label_env.get(k, "?"):12s} | {lines[labels[k] - 1].strip()[:90]}')
        print('    references:')
        for no, kind, k in refs:
            tgt = labels.get(k)
            print(f'    l.{no:4d} -> {k:16s} (l.{tgt}) | {lines[no - 1].strip()[:110]}')
    return 0 if not undefined and not dup and not (cited - set(bib)) and not (set(bib) - cited) else 1


if __name__ == '__main__':
    sys.exit(main())
