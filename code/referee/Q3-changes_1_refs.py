#!/usr/bin/env python3
"""Q3-changes, script 1: numbering, references and citations of the new version of paper/main.tex.

usage:  python3 Q3-changes_1_refs.py NEW.tex NEW.txt [OLD.tex]

* simulates the counters of the LaTeX source (sections, subsections, theorems, numbered displays) and gives every
  label its number;
* checks: no undefined reference, no duplicate label, no reference with the wrong command (\\ref for a display,
  \\eqref for a theorem), no undefined or unused bibliography item;
* checks that the word in front of a reference (Theorem, Lemma, ...) fits the kind of the object;
* compares the headings with those of the typeset plain text;
* prints the table label -> number, and with OLD.tex the labels whose number has changed.
"""
import re
import sys

KINDS = {'theorem': 'Theorem', 'lemma': 'Lemma', 'proposition': 'Proposition', 'corollary': 'Corollary', 'remark': 'Remark'}
NUMBERED = ('equation', 'align', 'gather', 'multline')


def strip_comments(src):
    return '\n'.join(re.sub(r'(?<!\\)%.*$', '', line) for line in src.split('\n'))


def numbering(src):
    """list of (position, kind, number, label or None, title)"""
    src = strip_comments(src)
    token = re.compile(
        r'\\section(\*)?\{|\\subsection(\*)?\{|\\begin\{(theorem|lemma|proposition|corollary|remark)\}|'
        r'\\begin\{(equation|align|gather|multline)\}|\\end\{(equation|align|gather|multline)\}|\\label\{([^}]*)\}|\\\\|\\nonumber|\\notag|\\tag\{')
    sec = sub = thm = eq = 0
    current = None          # what the next \label refers to
    labels = {}
    heads = []
    env = None
    depth_inner = 0
    row_label = None
    for m in token.finditer(src):
        t = m.group(0)
        if t.startswith('\\section'):
            if m.group(1):
                current = None
                continue
            sec += 1
            sub = thm = 0
            current = ('Section', str(sec))
            heads.append((m.start(),) + current)
        elif t.startswith('\\subsection'):
            if m.group(2):
                current = None
                continue
            sub += 1
            current = ('Section', '%d.%d' % (sec, sub))
            heads.append((m.start(),) + current)
        elif m.group(3):
            thm += 1
            current = (KINDS[m.group(3)], '%d.%d' % (sec, thm))
            heads.append((m.start(),) + current)
        elif m.group(4):
            env = m.group(4)
            if env == 'equation':
                eq += 1
                saved, current = current, ('eq', str(eq))
            else:
                eq += 1
                saved, current = current, ('eq', str(eq))
        elif m.group(5):
            env = None
            current = saved
        elif t == '\\\\' and env in ('align', 'gather'):
            # a new row of a numbered multi-row display
            eq += 1
            current = ('eq', str(eq))
        elif t in ('\\nonumber', '\\notag') and env:
            eq -= 1
        elif m.group(6):
            lab = m.group(6)
            if lab in labels:
                print('DUPLICATE LABEL', lab)
            labels[lab] = current
    return labels, heads, src


def main():
    new = open(sys.argv[1], encoding='utf8').read()
    txt = open(sys.argv[2], encoding='utf8').read()
    labels, heads, src = numbering(new)
    bad = 0
    # references
    used = {}
    for m in re.finditer(r'\\(ref|eqref)\{([^}]*)\}', src):
        cmd, lab = m.groups()
        line = src.count('\n', 0, m.start()) + 1
        used.setdefault(lab, []).append(line)
        if lab not in labels:
            print('UNDEFINED', lab, 'line', line)
            bad += 1
            continue
        kind, num = labels[lab]
        if (kind == 'eq') != (cmd == 'eqref'):
            print('WRONG COMMAND', cmd, lab, kind, num, 'line', line)
            bad += 1
        before = src[max(0, m.start() - 60):m.start()]
        w = re.search(r'(Theorems?|Lemmas?|Propositions?|Corollar\w+|Remarks?|Sections?|Section~)[~\s]*$', before)
        if w and cmd == 'ref':
            word = w.group(1).rstrip('~').rstrip('s')
            if word != kind:
                print('KIND MISMATCH', w.group(1), lab, kind, num, 'line', line)
                bad += 1
    unused = [l for l in labels if l not in used]
    print('labels: %d, references: %d, unused labels: %s' % (len(labels), sum(map(len, used.values())), unused))
    # citations
    bib = re.findall(r'\\bibitem\{([^}]*)\}', src)
    cites = []
    for m in re.finditer(r'\\cite(?:\[[^\]]*\])?\{([^}]*)\}', src):
        cites += [c.strip() for c in m.group(1).split(',')]
    print('bibliography items: %d, citations: %d' % (len(bib), len(cites)))
    for c in sorted(set(cites) - set(bib)):
        print('UNDEFINED CITATION', c)
        bad += 1
    for c in sorted(set(bib) - set(cites)):
        print('UNUSED BIBLIOGRAPHY ITEM', c)
        bad += 1
    # typeset headings
    typeset = re.findall(r'^(Theorem|Lemma|Proposition|Remark|Corollary) (\d+\.\d+)\b', txt, re.M)
    mine = [(k, n) for _, k, n in heads if k != 'Section']
    print('theorem-like objects: %d in the source, %d in the typeset text, equal: %s' % (len(mine), len(typeset), mine == typeset))
    if mine != typeset:
        print('  only source :', [x for x in mine if x not in typeset])
        print('  only typeset:', [x for x in typeset if x not in mine])
        bad += 1
    # equation numbers of the typeset text
    eqs = set(int(x) for x in re.findall(r'^\((\d+)\)$', txt, re.M))
    top = max(int(n) for k, n in labels.values() if k == 'eq')
    print('largest equation number: source %d, typeset %s; typeset numbers missing: %s'
          % (top, max(eqs) if eqs else None, [i for i in range(1, top + 1) if i not in eqs]))
    print('problems:', bad)
    print()
    for lab, (kind, num) in labels.items():
        print('%-18s %-12s %s' % (lab, kind, num))
    if len(sys.argv) > 3:
        old, _, _ = numbering(open(sys.argv[3], encoding='utf8').read())
        print('\nchanged numbers (old -> new):')
        for lab, v in labels.items():
            if lab not in old:
                print('  new label', lab, v)
            elif old[lab] != v:
                print('  %-18s %s -> %s' % (lab, old[lab], v))
        for lab in old:
            if lab not in labels:
                print('  label removed:', lab)


if __name__ == '__main__':
    main()
