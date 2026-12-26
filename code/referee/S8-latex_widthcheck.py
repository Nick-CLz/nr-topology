#!/usr/bin/env python3
"""S8-latex_widthcheck.py -- independent cross-check of the width model of S8-latex_widths.py.

The width model is my own implementation of TeX's math layout.  To catch gross errors (a mis-parsed
formula, a forgotten term) every displayed formula of the paper is also measured with a second,
independent layout engine: matplotlib's mathtext (a TeX-like box model written by other people, with
the same Computer Modern fonts).  mathtext is NOT TeX: scripts are set at 70% (TeX: 8pt/10.95pt with
wider 8pt designs, i.e. about 78%), relations and binary operators get 0.2em on each side (TeX:
5mu = 0.278em and 4mu = 0.222em), \\bigl-delimiters are replaced by ordinary ones, there are no
italic corrections.  So mathtext must come out a few per cent SMALLER than the model; a ratio far from
that range would reveal a bug in the model.  Float only.
"""
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fn))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


W = load('s8w', 'S8-latex_widths.py')
L = W.L

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['mathtext.fontset'] = 'cm'
from matplotlib.mathtext import MathTextParser
from matplotlib.font_manager import FontProperties

_parser = MathTextParser('path')
SCALE = 10.0
_fp = FontProperties(size=10.95 * SCALE)

REN = {'ge': r'\geq', 'le': r'\leq', 'ne': r'\neq', 'neq': r'\neq', 'to': r'\rightarrow', 'mapsto': r'\rightarrow',
       'notin': r'\in', 'nmid': r'\mid', 'cong': r'\sim', 'perp': r'\bot', 'setminus': r'\backslash',
       'emptyset': r'\emptyset', '|': r'\Vert', '{': r'\{', '}': r'\}', 'prime': r"'"}


def ser(nodes, style=0):
    out = []
    for nd in nodes:
        k = nd.kind
        if k == 'space':
            kind, amount, _ = nd.data
            if kind == 'brk':
                continue
            if kind == 'mu':
                out.append({3: r'\,', 5: r'\;', 4: r'\:', -3: r'\!'}.get(amount, r'\,'))
            else:
                out.append(r'\qquad' if amount > 1.5 else (r'\quad' if amount > 0.5 else r'\ '))
            continue
        if k == 'glyph':
            t = nd.tok
            if t.type == 'cs':
                s = REN.get(t.val, '\\' + t.val) + ' '
            else:
                s = t.val
        elif k == 'group':
            s = '{' + ser(nd.data, style) + '}'
        elif k == 'func':
            s = r'\operatorname{' + nd.data[0] + '}'
        elif k == 'bigop':
            s = '\\' + nd.tok.val + ' '
        elif k == 'frac':
            v, num, den = nd.data
            st = style
            if v in ('dfrac', 'dbinom'):
                st = 0
            elif v in ('tfrac', 'tbinom'):
                st = 1
            inner = 1 if st == 0 else 2
            # mathtext: \dfrac = display fraction (full-size numerator), \frac = text fraction (script size)
            if 'binom' in v:
                s = (r'\genfrac{(}{)}{0}{0}{' if st == 0 else r'\binom{') + ser(num, inner) + '}{' + ser(den, inner) + '}'
            else:
                s = (r'\dfrac{' if st == 0 else r'\frac{') + ser(num, inner) + '}{' + ser(den, inner) + '}'
        elif k == 'sqrt':
            s = r'\sqrt{' + ser(nd.data, style) + '}'
        elif k == 'alpha':
            v, txt = nd.data
            s = '\\' + v + '{' + txt + '}'
        elif k == 'bigdel':
            dn = nd.data[0]
            s = {'\\{': r'\{', '\\}': r'\}', '\\|': r'\Vert '}.get(dn, dn)
        elif k == 'text':
            txt = ''
            for t in nd.data:
                if t.type in ('letter', 'other'):
                    txt += t.val
                elif t.type in ('space', 'active'):
                    txt += r'\ '
                elif t.type == 'cs' and t.val in ('eqref',):
                    txt += '(00)'
            txt = txt.replace('eq:Ek', '').replace('$', '').replace('-', '{-}')
            s = r'\mathrm{' + txt + '}'
        elif k == 'dots':
            s = r'\ldots '
        elif k == 'colon':
            s = ':'
        elif k == 'rawrel':
            s = r'\Leftrightarrow ' if nd.tok.val == 'iff' else r'\longrightarrow '
        else:
            raise ValueError(k)
        if nd.sub is not None:
            s += '_{' + ser(nd.sub, 2) + '}'
        if nd.sup is not None:
            s += '^{' + ser(nd.sup, 2) + '}'
        out.append(s)
    return ''.join(out)


def mt_width(nodes):
    s = ser(nodes)
    r = _parser.parse('$' + s + '$', dpi=72, prop=_fp)
    return r[0] / SCALE, s


def main():
    raw, text, toks, comments = L.load_tokens(sys.argv[1] if len(sys.argv) > 1 else None)
    disp = W.find_displays(toks)
    print('%-5s %-9s %9s %9s %7s' % ('line', 'kind', 'model', 'mathtext', 'ratio'))
    ratios = []
    fails = 0
    W.USE_IC = True
    for name, a, b, l0, l1 in disp:
        tl = toks[a:b]
        if name.startswith('align'):
            rows = W.split_rows(tl)
            cells = [c for r in rows for c in W.split_cells(r)]
        else:
            cells = [tl]
        wm = 0.0
        wt = 0.0
        ok = True
        for c in cells:
            nodes = W.parse(c)
            if not nodes:
                continue
            wm += W.measure(nodes, 0)[0]
            try:
                w2, s = mt_width(nodes)
                wt += w2
            except Exception as e:
                ok = False
                msg = str(e).split('\n')[0][:80]
        if not ok:
            fails += 1
            print('%-5d %-9s %9.1f %9s   mathtext could not parse the serialised formula (%s)' % (l0, name, wm, '-', msg))
            continue
        ratios.append(wt / wm)
        print('%-5d %-9s %9.1f %9.1f %7.3f' % (l0, name, wm, wt, wt / wm))
    if ratios:
        print('ratio mathtext/model over %d displays: min %.3f, max %.3f, mean %.3f; not parsed by mathtext: %d'
              % (len(ratios), min(ratios), max(ratios), sum(ratios) / len(ratios), fails))


if __name__ == '__main__':
    main()
