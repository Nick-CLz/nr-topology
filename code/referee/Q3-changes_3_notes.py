#!/usr/bin/env python3
"""Q3-changes, script 3: the notes (new STATUS.md, README.md and attempts-README.md) against the paper and the repository.

usage:  python3 Q3-changes_3_notes.py NEW.tex STATUS.md README.md attempts-README.md [REPOSITORY]

* every number of a theorem, lemma, proposition, remark, section or equation must exist in the paper with the same kind of object
  (numbers of other works are listed in OTHER);
* every file or folder in backquotes must exist, every check part must be a part of check_proof.py and every part must be mentioned;
* prints all ranges of n, all placeholders, and searches for e-mail addresses, local paths and the name of the account that runs the script.
"""
import importlib.util
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sp = importlib.util.spec_from_file_location('refs', os.path.join(HERE, 'Q3-changes_1_refs.py'))
refs = importlib.util.module_from_spec(sp)
sp.loader.exec_module(refs)

# numbers of other works which are quoted in the notes
OTHER = {('Corollary', '2.5'): 'Bosuwan 2020', ('Theorem', '2.3'): 'Bosuwan 2020', ('Theorem', '3.1'): 'Hartman 1979', ('Theorem', '1.1'): 'own, or Hartman 1976',
         ('Conjecture', '4.3'): 'Khandhawit', ('Conjecture', '2.2'): 'Bosuwan', ('Theorem', '6.1'): 'Khandhawit', ('Theorem', '3.3'): 'arXiv:2610.04136',
         ('Example', '4.3'): 'Khandhawit'}


def main():
    tex = open(sys.argv[1], encoding='utf8').read()
    notes = {os.path.basename(p): open(p, encoding='utf8').read() for p in sys.argv[2:5]}
    root = sys.argv[5] if len(sys.argv) > 5 else os.path.join(HERE, '..', '..')
    labels, heads, _ = refs.numbering(tex)
    have = {}
    for lab, (kind, num) in labels.items():
        have.setdefault((kind, num), lab)
    for _, kind, num in heads:
        have.setdefault((kind, num), '-')
    eqs = {num for (kind, num) in have if kind == 'eq'}
    bad = 0
    kinds = r'(Theorem|Lemma|Proposition|Corollary|Remark|Section|Example|Conjecture)'
    for name, text in notes.items():
        flat = re.sub(r'\s*\n>?\s*', ' ', text)
        found = {}
        for m in re.finditer(kinds + r's? (\d+(?:\.\d+)?)((?:(?:, | and |, and |–|-)\d+\.\d+)*)', flat):
            kind = m.group(1)
            nums = [m.group(2)] + re.findall(r'\d+\.\d+', m.group(3))
            if '–' in m.group(3) and len(nums) == 2:                       # a range such as Sections 9.3–9.5
                a, b = nums
                sec = a.split('.')[0]
                nums = ['%s.%d' % (sec, i) for i in range(int(a.split('.')[1]), int(b.split('.')[1]) + 1)]
            for z in nums:
                found.setdefault((kind, z), []).append(flat[max(0, m.start() - 60):m.end() + 60])
        print('== %s: %d different objects quoted' % (name, len(found)))
        for (kind, z), ctx in sorted(found.items(), key=lambda t: (t[0][0], [int(i) for i in t[0][1].split('.')])):
            if (kind, z) in have:
                print('   %-12s %-5s %-16s %d x' % (kind, z, have[kind, z], len(ctx)))
            elif (kind, z) in OTHER:
                print('   %-12s %-5s (%s) %d x' % (kind, z, OTHER[kind, z], len(ctx)))
            else:
                bad += 1
                print('   MISSING', kind, z, ctx[0])
        num = sorted({int(x) for x in re.findall(r'(?<![\w\d)])\((\d\d)\)', flat)})
        print('   equations quoted:', [(i, have.get(('eq', str(i)), 'unnumbered label' if str(i) in eqs else 'MISSING')) for i in num])
        print('   placeholders:', sorted(set(re.findall(r'@@\w+@@', text))))

        # files
        missing = []
        nfiles = 0
        for z in sorted(set(re.findall(r'`([^`\n]+)`', text))):
            if re.search(r'[ <|*]', z) or not ('/' in z or re.search(r'\.(py|md|js|json|tex|pdf|html|sh)$', z)):
                continue
            if re.match(r'^[A-Za-z0-9-]+/[A-Za-z0-9-]+$', z) and not os.path.exists(os.path.join(root, z)):
                if z in ('FlareZ123/sniper', 'vinnor/proof-ledger', 'jacksundaynature/lts-stopped-targets', 'mxym/math'):
                    continue
            nfiles += 1
            cand = [z] + ['%s/%s' % (d, z) for d in ('code', 'code/attempts/degree-bound', 'notes', 'paper', 'referee', 'code/referee')]
            if '*' not in z and not any(os.path.exists(os.path.join(root, c)) for c in cand):
                missing.append(z)
        print('   files and folders named: %d, missing: %s' % (nfiles, missing))
        bad += len(missing)

        # commands
        for z in sorted(set(re.findall(r'python3 (code/\S+\.py)(?: (\w+))?', text))):
            ok = os.path.exists(os.path.join(root, z[0]))
            print('   command %s %s: %s' % (z[0], z[1], 'file exists' if ok else 'MISSING'))
            bad += not ok

        # personal data
        user = os.path.basename(os.path.expanduser('~'))
        for what, pat in (('e-mail', r'[\w.+-]+@[\w-]+\.\w+'), ('local path', r'/Users/|/home/|/private/|C:\\\\'), ('account name', r'\b' + re.escape(user) + r'\b')):
            hit = re.findall(pat, text, re.I)
            if hit:
                bad += 1
                print('   PERSONAL DATA?', what, len(hit))
        print()
    for what, pat in (('e-mail', r'[\w.+-]+@[\w-]+\.\w+'), ('local path', r'/Users/|/home/|/private/')):
        print('paper, %s: %d' % (what, len(re.findall(pat, tex))))

    # parts of the check program
    prog = open(os.path.join(root, 'code', 'check_proof.py'), encoding='utf8').read()
    parts = re.findall(r"'(\w+)': \1\b", prog)
    status = [t for n, t in notes.items() if n.startswith('STATUS')][0]
    readme = [t for n, t in notes.items() if n.startswith('README')][0]
    table = re.findall(r'^\| `(\w+)` \|', status, re.M)
    cmd = re.findall(r'python3 code/check_proof\.py (\w+)', readme)
    sh = open(os.path.join(root, 'code', 'run_all_checks.sh'), encoding='utf8').read()
    runs = re.findall(r'\brun (\w+) (\w+)', sh)
    print('parts of check_proof.py: %d; in the STATUS table: %d; commands in the README: %d; runs in run_all_checks.sh: %d' % (len(parts), len(table), len(cmd), len(runs)))
    for what, L in (('STATUS table', table), ('README', cmd), ('run_all_checks', [p for _, p in runs])):
        if set(L) != set(parts):
            bad += 1
            print('   DIFFERENT PARTS in', what, set(L) ^ set(parts))
    logs = os.path.join(root, 'logs', 'check_proof')
    nolog = [n for n, _ in runs if not os.path.exists(os.path.join(logs, n + '.log'))]
    fail = [n for n, _ in runs if n not in nolog and not open(os.path.join(logs, n + '.log')).read().rstrip().endswith('exit 0')]
    print('runs without a log: %s; logs that do not end with "exit 0": %s' % (nolog, fail))
    print('problems:', bad)

    print('\nranges of n in the notes')
    for name, text in notes.items():
        flat = re.sub(r'\s*\n>?\s*', ' ', text)
        for m in re.finditer(r'(?:\d+ ≤ )?n ≤ \d+|n ≥ \d+|n = \d+(?:, \d+)*(?: and \d+)?|n > \d+', flat):
            print('  %-18s %-16s ...%s...' % (name, m.group(0), flat[max(0, m.start() - 50):m.end() + 50]))


if __name__ == '__main__':
    main()
