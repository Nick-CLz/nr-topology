#!/usr/bin/env python3
"""S8-latex_fixes.py -- the corrected source lines proposed in referee/S8-latex.md, tested.

The referee may not edit paper/main.tex.  This script applies the proposed replacements to a COPY of
the paper in a temporary directory (outside the repository, removed afterwards), and re-runs
  * the static checker  S8-latex_static.py   (must report 0 FAIL on the patched copy), and
  * the width model     S8-latex_widths.py   (every display must fit),
so that the corrected lines quoted in the report are themselves checked by the same tools.
Each replacement is anchored on the original text of its first line; the script stops if the paper has
changed.  Exact string processing + the float width model.
"""
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, '..', '..'))
PAPER = os.path.join(REPO, 'paper', 'main.tex')

with open(PAPER, encoding='utf-8') as fh:
    LINES = fh.read().split('\n')

# (first line, last line, anchor = start of the original first line, replacement lines, comment)
FIX = [
    (159, 159, r'\section{The Fourier system and the reduction to $H=0$}', [
        r'\section{The Fourier system and the reduction to \texorpdfstring{$H=0$}{H=0}}\label{sec:prelim}',
    ], 'hyperref bookmark'),
    (175, 178, r'\begin{equation}\label{eq:fk}', [
        r'\begin{equation}\label{eq:fk}',
        r'\begin{split}',
        r'  f_k(r)&=\frac1{2\pi}\int_0^{2\pi}\bigl(H+1+r^2+2r\cos\psi\bigr)^m\cos k\psi\,d\psi\\',
        r'  &=\sum_{b=0}^{\lfloor (m-k)/2\rfloor}\frac{m!}{b!\,(b+k)!\,(m-2b-k)!}\,r^{2b+k}\,(H+1+r^2)^{m-2b-k}.',
        r'\end{split}',
        r'\end{equation}',
    ], 'eq:fk'),
    (201, 201, r'\subsection{The functions $h_k$ and the reduction to $H=0$}', [
        r'\subsection{The functions \texorpdfstring{$h_k$}{h\_k} and the reduction to \texorpdfstring{$H=0$}{H=0}}',
    ], 'hyperref bookmark'),
    (310, 313, r'\begin{equation}\label{eq:VH}', [
        r'\begin{equation}\label{eq:VH}',
        r'\begin{split}',
        r'  V_H(r,s,\theta):=V_f(r,s,\theta)&=\cosh\bigl(m\log\tfrac rs\bigr)+2\sum_{k=1}^m c_k\cosh\bigl(L_k\bigr)\cos k\theta,\\',
        r'  L_k&=\log\frac{h_k(Y_H(r))}{h_k(Y_H(s))} .',
        r'\end{split}',
        r'\end{equation}',
    ], 'eq:VH'),
    (451, 451, r'\section{Transfer from $H=0$ to all shifts}', [
        r'\section{Transfer from \texorpdfstring{$H=0$}{H=0} to all shifts}\label{sec:transfer}',
    ], 'hyperref bookmark'),
    (512, 515, r'\[', [
        r'\begin{align*}',
        r'  d\mathcal E_k(x^*)[\dot x]&=R^k\sum_{j}\omega^{jk}\bigl(a_k\xi_j+b_k\bar\xi_j\bigr)',
        r'  =nR^k\bigl(a_k\hat\xi_{-k}+b_k\overline{\hat\xi_{k}}\bigr),\\',
        r'  \hat\xi_l&:=\frac1n\sum_j\xi_j\omega^{-jl}\qquad(l\in\ZZ/n\ZZ).',
        r'\end{align*}',
    ], 'display at 512'),
    (556, 559, r'\begin{equation}\label{eq:normalise}', [
        r'\begin{equation}\label{eq:normalise}',
        r'\begin{gathered}',
        r'  x\ne0\text{ solves \eqref{eq:Ek} with shift }H\iff \mathcal F(a;\eps\delta,\delta)=0,\\',
        r'  a=\frac x{\|x\|},\quad \eps=\frac1{1+H},\quad\delta=\frac{1+H}{\|x\|^2}.',
        r'\end{gathered}',
        r'\end{equation}',
    ], 'eq:normalise'),
    (560, 564, r'To compactify the range of $\delta$ we put $s=\delta/(1+\delta)$ and define, for real $\eps,s$ and $a\in\CC^n$,', [
        r'To compactify the range of $\delta$ we put $s=\delta/(1+\delta)$ and define, for real $\eps,s$, for $a\in\CC^n$ and for $k=1,\dots,m$,',
        r'\begin{equation}\label{eq:Phifamily}',
        r'  \Phi_k(a;\eps,s)=\sum_{j=1}^na_j^{\,k}\sum_{b=0}^{\lfloor(m-k)/2\rfloor}\gamma_{k,b}\,\eps^b\bigl[s(1-s)\bigr]^b|a_j|^{2b}',
        r'  \bigl(s+(1-s)|a_j|^2\bigr)^{m-2b-k},',
        r'\end{equation}',
    ], 'eq:Phifamily'),
    (570, 573, r'\begin{equation}\label{eq:normalise2}', [
        r'\begin{equation}\label{eq:normalise2}',
        r'\begin{gathered}',
        r'  x\ne0\text{ solves \eqref{eq:Ek} with shift }H\iff \Phi(a;\eps,s)=0,\\',
        r'  a=\frac x{\|x\|},\quad \eps=\frac1{1+H},\quad s=\frac{1+H}{1+H+\|x\|^2},',
        r'\end{gathered}',
        r'\end{equation}',
    ], 'eq:normalise2'),
    (642, 645, r'\begin{equation}\label{eq:beta}', [
        r'\begin{equation}\label{eq:beta}',
        r'\begin{gathered}',
        r"  \beta_k(y):=(m-k)-\frac{h_k'(y)}{h_k(y)}=\sum_{i=1}^{m-k}\frac{2a_{k,i}}{a_{k,i}+e^{2y}},\\",
        r'  \frac{2s_1(k)}{e^{2y}}-\frac{2s_1(k)^2}{e^{4y}}\ \le\ \beta_k(y)\ \le\ \frac{2s_1(k)}{e^{2y}} .',
        r'\end{gathered}',
        r'\end{equation}',
    ], 'eq:beta'),
    (689, 689, r'  0\ \le\ e_k=c_k\int_{L_k}^{(m-k)D}\sinh t\,dt\ \le\ ', [
        r'  0\le e_k=c_k\int_{L_k}^{(m-k)D}\sinh t\,dt\le c_k\,\delta_k\,\sinh((m-k)D)\le c_k\,s_1(k)\,\frac UX\,\sinh((m-k)D).',
    ], 'eq:defect'),
    (694, 696, r'\begin{equation}\label{eq:ideal}', [
        r'\begin{equation}\label{eq:ideal}',
        r'\begin{split}',
        r'  n\Delta^0_j:={}&n\bigl(d^0_{j-1}-2d^0_j+d^0_{j+1}\bigr)\\',
        r'  ={}&2q(\cosh D-1)\cosh((q-1)D)+2\sinh D\,\sinh((q-1)D)\ >\ 0 .',
        r'\end{split}',
        r'\end{equation}',
    ], 'eq:ideal'),
    (713, 716, r'\begin{equation}\label{eq:Rj}', [
        r'\begin{equation}\label{eq:Rj}',
        r'\begin{gathered}',
        r'  \Delta_j\ \ge\ \Delta_j^0\Bigl(1-\frac mX\,R_j\Bigr),\qquad R_1=\frac{(n-2)(n-3)}3,\\',
        r'  R_j=\frac{(n-j+1)(n-j)}j+\frac{(n-j-1)(n-j-2)}{j+2}\quad(2\le j\le m-1).',
        r'\end{gathered}',
        r'\end{equation}',
    ], 'eq:Rj'),
    (831, 831, r'bundle of rank $m=\dim_\CC\CC P^{n-1}$.', [
        r'bundle of rank $m=\dim_{\CC}\CC P^{n-1}$. Base and fibres carry their complex orientations.',
    ], 'braced subscript'),
    (913, 913, r'  \operatorname{rank}_\RR\,d\bigl(E(\cdot\,;H),\|\cdot\|^2\bigr)(x)=2n-1-\dim_\RR\ker D\sigma_\mu([a]).', [
        r'  \operatorname{rank}_{\RR}\,d\bigl(E(\cdot\,;H),\|\cdot\|^2\bigr)(x)=2n-1-\dim_{\RR}\ker D\sigma_\mu([a]).',
    ], 'braced subscript'),
    (951, 951, r'if $\operatorname{rank}_\RR d_xE(x;H)<2n-2$', [
        r'if $\operatorname{rank}_{\RR} d_xE(x;H)<2n-2$, that is, if $d_xE(x;H)\colon\CC^n\to\CC^m$ is not onto. By',
    ], 'braced subscript'),
    (1034, 1037, r'\begin{equation}\label{eq:PCform}', [
        r'\begin{equation}\label{eq:PCform}',
        r'\begin{gathered}',
        r'  V_0(e^{y_1},e^{y_2},\theta)=\cosh(mD)+2\sum_{k=1}^mc_k\cosh\Bigl(\log\frac{h_k(y_1)}{h_k(y_2)}\Bigr)\cos k\theta>0\\',
        r'  (y_1>y_2\ge0,\ D=y_1-y_2),',
        r'\end{gathered}',
        r'\end{equation}',
    ], 'eq:PCform'),
    (1068, 1069, r'$(y_1,y_2)$: $y_2\in\{0\}\cup\{56\text{-point geometric grid in }[10^{-3},12]\}$ with', [
        r'$(y_1,y_2)$: $y_2\in\{0\}\cup\{56\text{-point geometric grid in }[10^{-3},12]\}$ with',
        r'$mD\in\{0.003,\allowbreak0.01,\allowbreak0.03,\allowbreak0.1,\allowbreak0.3,\allowbreak1,2,4,8,16,32,64\}$, and all pairs of grid points; and on the $8n$ angles',
    ], 'allowbreak'),
    (1087, 1087, r'$e^{y_n^*}/n^{3/2}\approx0.107,\,0.194,', [
        r'$e^{y_n^*}/n^{3/2}\approx0.107,\allowbreak\,0.194,\allowbreak\,0.221,\allowbreak\,0.228,\allowbreak\,0.233,\allowbreak\,0.2345,\allowbreak\,0.235$ for these $n$, which suggests the limit',
    ], 'allowbreak'),
]


def apply():
    lines = list(LINES)
    for first, last, anchor, new, why in sorted(FIX, key=lambda f: -f[0]):
        cur = lines[first - 1]
        if not cur.startswith(anchor):
            raise SystemExit('anchor mismatch at line %d (%s):\n   paper : %s\n   anchor: %s' % (first, why, cur[:100], anchor[:100]))
        lines[first - 1:last] = new
    return '\n'.join(lines)


def main():
    patched = apply()
    tmp = tempfile.mkdtemp(prefix='s8latex_fix_')
    try:
        path = os.path.join(tmp, 'patched.tex')
        with open(path, 'w', encoding='utf-8') as fh:
            fh.write(patched)
        print('patched copy: %d lines (original %d); %d replacements applied' % (patched.count('\n'), len(LINES) - 1, len(FIX)))
        for first, last, anchor, new, why in FIX:
            print()
            print('--- lines %d-%d (%s): replace by' % (first, last, why))
            for l in new:
                print('    ' + l)
        print()
        r = subprocess.run([sys.executable, os.path.join(HERE, 'S8-latex_static.py'), path], capture_output=True, text=True, timeout=120)
        out = r.stdout
        summ = [l for l in out.split('\n') if 'FAIL findings' in l]
        print('static checker on the patched copy:', summ[0].strip() if summ else 'NO SUMMARY (crash?) ' + r.stderr[-300:])
        for l in out.split('\n'):
            if l.strip().startswith('FAIL'):
                print('   ', l.strip())
        print('   fragile script arguments:', [l.strip() for l in out.split('\n') if 'script arguments that are macros' in l][0].split(':', 1)[1].strip())
        print('   section titles with math left for the bookmarks:',
              len([l for l in out.split('\n') if 'title at line' in l and 'contains math' in l and 'texorpdfstring' not in l]))
        r = subprocess.run([sys.executable, os.path.join(HERE, 'S8-latex_widths.py'), path], capture_output=True, text=True, timeout=120)
        out = r.stdout
        if r.returncode != 0:
            print('width model crashed:', r.stderr[-500:])
        keep = False
        print('width model on the patched copy:')
        for l in out.split('\n'):
            if l.startswith('line  kind'):
                keep = True
            if l.startswith('displays that do not simply fit'):
                print('   ' + l)
                keep = False
            if keep:
                print('   ' + l)
        print('   widest unbreakable inline pieces after the patch:')
        tail = out.split('top-level relation or binary operator')[-1].split('\n')[1:6]
        for l in tail:
            print('   ' + l)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == '__main__':
    main()
