#!/usr/bin/env python3
"""S8-latex_selftest.py -- mutation test of the static checker S8-latex_static.py.

"The checker found nothing" is only informative if the checker can find something.  This script
plants one typical LaTeX error at a time into an in-memory copy of paper/main.tex, writes the
mutated copy into a temporary directory (outside the repository, removed afterwards), runs the
static checker on it and verifies that the planted error is reported.

The paper itself is never modified.  Exact string processing only.
"""
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, '..', '..'))
PAPER = os.path.join(REPO, 'paper', 'main.tex')
CHECKER = os.path.join(HERE, 'S8-latex_static.py')

with open(PAPER, encoding='utf-8') as fh:
    ORIG = fh.read()


def sub1(old, new, count=1):
    def f(s):
        assert s.count(old) >= 1, 'anchor not found: %r' % old
        return s.replace(old, new, count)
    return f


def insert_after_line(lineno, textline):
    def f(s):
        lines = s.split('\n')
        lines.insert(lineno, textline)
        return '\n'.join(lines)
    return f


# (name, mutation, list of substrings one of which must appear in a FAIL/REVIEW/flagged output line)
MUT = [
    ('unclosed inline $', sub1('Let $n\\ge 3$ and let', 'Let $n\\ge 3 and let'), ['blank line (\\par) inside math', '$ inside', 'unescaped _ in text mode', 'math-only command used in text mode']),
    ('blank line inside equation', insert_after_line(176, ''), ['blank line (\\par) inside math']),
    ('blank line inside \\[ \\]', insert_after_line(167, ''), ['blank line (\\par) inside math']),
    ('blank line inside align', insert_after_line(261, ''), ['blank line (\\par) inside math']),
    ('blank line inside inline math', sub1('$\\sum_j|z-x_j|^{2m}$ is constant on every', '$\\sum_j|z-x_j|^{2m}\n\n$ is constant on every'),
     ['blank line (\\par) inside math']),
    ('& in text', sub1('R.~Bott and L.', 'R.~Bott & L.'), ['alignment tab & outside']),
    ('& in equation', sub1('f_x(z)=\\sum_{j=1}^n', 'f_x(z)&=\\sum_{j=1}^n'), ['alignment tab & outside']),
    ('bare _ in text', sub1('certify\\_convexity.py', 'certify_convexity.py'), ['unescaped _ in text mode']),
    ('bare ^ in text', sub1('The exponent $n-1$ is critical', 'The exponent n^2 is critical'), ['unescaped ^ in text mode']),
    ('# in text', sub1('The exponent $n-1$ is critical', 'The exponent #1 is critical'), ['parameter character #']),
    ('missing }', sub1('\\emph{configuration} and write', '\\emph{configuration and write'), ['unclosed', 'closes nothing', 'does not match', 'blank line inside a brace group']),
    ('extra }', sub1('\\emph{configuration} and write', '\\emph{configuration}} and write'), ['closes nothing']),
    ('undefined reference', sub1('\\label{eq:fk}', '\\label{eq:fkk}'), ['undefined references']),
    ('duplicate label', sub1('\\label{eq:hk}', '\\label{eq:fk}'), ['multiply defined']),
    ('env mismatch', sub1('\\end{equation}', '\\end{align}'), ['does not match']),
    ('missing \\end{proof}', sub1('\\end{proof}', ''), ['does not match', 'unclosed']),
    ('double superscript', sub1('x^*_j=R\\,\\omega^j', 'x^*^2_j=R\\,\\omega^j'), ['double superscript']),
    ('prime after superscript', sub1('x^*_j=R\\,\\omega^j', "x^*'_j=R\\,\\omega^j"), ['double superscript']),
    ('double subscript through a macro', sub1('$\\Sinf$ is the radial', '$\\Sinf_k$ is the radial'), ['double subscript']),
    ('\\bigl( closed by plain )', sub1('\\bigr)^m .', ')^m .'), ['never closed by a \\bigr', 'no matching opening']),
    ('\\bigl( closed by \\Bigr)', sub1('\\bigr)^m .', '\\Bigr)^m .'), ['size mismatch']),
    ('\\left without \\right', sub1('\\Bigl(\\frac{\\sin(n\\theta/2)}', '\\left(\\frac{\\sin(n\\theta/2)}'), ['\\left without matching \\right']),
    ('\\cite without \\bibitem', sub1('\\cite{BR}', '\\cite{BRR}'), ['citations without bibitem']),
    ('\\eqref to a theorem', sub1('by \\eqref{eq:fk} and the substitution', 'by \\eqref{thm:A} and the substitution'), ['\\eqref to non-equation labels']),
    ('label in unnumbered display', sub1('f_x(z)=\\sum_{j=1}^n\\bigl(H+|z-x_j|^2\\bigr)^m .', 'f_x(z)=\\sum_{j=1}^n\\bigl(H+|z-x_j|^2\\bigr)^m .\\label{eq:test}'),
     ['inside the unnumbered display']),
    ('unknown control sequence', sub1('\\bigl(2\\cosh y+2\\cos\\psi\\bigr)^m', '\\bigl(2\\cohs y+2\\cos\\psi\\bigr)^m'), ['unknown control sequence \\cohs']),
    ('math-only command in text', sub1('The exponent $n-1$ is critical', 'The exponent \\alpha is critical'), ['math-only command used in text mode']),
    ('preamble macro in text', sub1('In the notation of Definition~\\ref{def:system}, $\\Sinf$ is', 'In the notation of Definition~\\ref{def:system}, \\Sinf is'),
     ['math-only command used in text mode']),
    ('text accent in math', sub1('$T=F_n$', "$T=F\\'e_n$"), ['text-only command used inside math']),
    ('enumerate package syntax', sub1('\\begin{enumerate}[label=\\textup{(\\alph*)}]', '\\begin{enumerate}[(a)]'), ['not enumitem key=value']),
    ('undeclared environment', sub1('\\begin{remark}\\label{rem:forced}', '\\begin{claim}\\label{rem:forced}'), ['is used but neither declared', 'does not match']),
    ('\\frac with missing argument', sub1('$H\\ge\\frac3{16}n^3$, for every', '$H\\ge\\frac3$, for every'), ['argument 2 missing or malformed']),
    ('script without argument', sub1('$h_m\\equiv1$', '$h_\\equiv1^$'), ['script character ^ without argument']),
    ('$$ display', sub1('$T=F_n$', '$$T=F_n$$'), ['plain-TeX $$ display']),
    ('\\item outside list', sub1('\\subsection{Results}', '\\subsection{Results}\n\\item stray'), ['\\item outside a list']),
    ('\\[ inside inline math', sub1('$T=F_n$', '$T=\\[F_n\\]$'), ['\\[ inside math mode']),
    ('display env inside inline math', sub1('$T=F_n$', '$T=\\begin{equation}F_n\\end{equation}$'), ['inside math mode']),
    ('wrong word before \\ref', sub1('(Theorem~\\ref{thm:B}).', '(Lemma~\\ref{thm:B}).'), ['points to a theorem but is preceded by']),
    ('preamble clash with kernel', sub1('\\newcommand{\\eps}{\\varepsilon}', '\\newcommand{\\eps}{\\varepsilon}\n\\newcommand{\\Re}{\\mathrm{Re}}'), ['clashes']),
    ('macro defined twice', sub1('\\newcommand{\\eps}{\\varepsilon}', '\\newcommand{\\eps}{\\varepsilon}\n\\newcommand{\\CC}{\\mathbb{C}}'), ['defined twice']),
    ('\\\\ in running text', sub1('Regular $n$-gons are solutions, and so', 'Regular $n$-gons are solutions,\\\\ and so'), ["(171, 'doc'"]),
    ('% swallowing text', sub1('increases from about $0.011$ $(n=8)$ towards', 'increases by 50% from about $0.011$ $(n=8)$ towards'),
     ['of which 6 start in mid-line']),
    ('label inside inline math', sub1('$T=F_n$', '$T=F_n\\label{eq:zz}$'), ['inside inline math']),
    ('theorem env never closed at section', sub1('\\end{conjecture}\n\nThe exponent', '\nThe exponent'), ['inside env', 'does not match', 'unclosed']),
    ('odd unmatched parenthesis in formula', sub1('$T(0)\\le n$, with equality', '$T(0\\le n$, with equality'), ['opening ( never closed']),
    ('non-ASCII character', sub1("Fej\\'er kernel}", 'Fej\u00e9r kernel}'), ['non-ASCII characters']),
    ('function name in italics', sub1('$\\cosh Y_H=\\sqrt{H+1}\\cosh u', '$cosh Y_H=\\sqrt{H+1}\\cosh u'), ["'cosh', 'cosh'"]),
    ('duplicated word', sub1('is the source of', 'is the the source of'), ["'the')"]),
]

tmp = tempfile.mkdtemp(prefix='s8latex_')
ok_all = True
try:
    base = subprocess.run([sys.executable, CHECKER], capture_output=True, text=True, timeout=120)
    base_out = base.stdout
    base_flag = sum(1 for l in base_out.split('\n') if 'FAIL' in l or 'REVIEW' in l)
    print('baseline run on the real paper: %d output lines, FAIL/REVIEW lines = %d, return code %d'
          % (len(base_out.split('\n')), base_flag, base.returncode))
    print('%-40s %-9s %s' % ('planted error', 'detected', 'evidence (first matching output line)'))
    for name, mut, needles in MUT:
        try:
            text = mut(ORIG)
        except AssertionError as e:
            print('%-40s %-9s %s' % (name, 'SKIPPED', e))
            ok_all = False
            continue
        assert text != ORIG
        path = os.path.join(tmp, 'mutant.tex')
        with open(path, 'w', encoding='utf-8') as fh:
            fh.write(text)
        r = subprocess.run([sys.executable, CHECKER, path], capture_output=True, text=True, timeout=120)
        out = r.stdout + r.stderr
        hit = None
        for line in out.split('\n'):
            if any(nd in line for nd in needles) and line not in base_out.split('\n'):
                hit = line.strip()
                break
        print('%-40s %-9s %s' % (name, 'yes' if hit else 'NO', (hit or '-- not reported --')[:120]))
        if not hit:
            ok_all = False
            if r.returncode != 0:
                print('      (checker crashed: %s)' % r.stderr.strip().split('\n')[-1][:150])
finally:
    shutil.rmtree(tmp, ignore_errors=True)

print('RESULT:', 'all %d planted errors detected' % len(MUT) if ok_all else 'SOME PLANTED ERRORS WERE NOT DETECTED')
