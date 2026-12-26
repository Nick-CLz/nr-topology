#!/usr/bin/env python3
"""S8-latex_widths.py -- estimate the natural width of every displayed formula of paper/main.tex
and compare it with the text width of amsart 11pt on A4 with 1.15in margins (referee S8-latex).

There is no TeX engine on this machine, so this is a MODEL, not a measurement by TeX:
  * glyph advance widths are read from the Computer Modern fonts that ship with matplotlib
    (cmr10, cmmi10, cmsy10, cmex10; BaKoMa conversions, same advance widths as the TFM files
    up to 1/2048 em);
  * sizes: text 10.95pt, script 8pt, scriptscript 6pt (amsart [11pt]); cm fonts of design size 8
    and 6 are wider than a scaled cm10 by the factors 1.0625 and 1.2222 (ratio of the unit
    widths u#), which is applied to all script material;
  * inter-atom spacing follows the table of The TeXbook p.170 (thin 3mu, medium 4mu, thick 5mu;
    Bin -> Ord conversion rules of Appendix G), limits above/below sums and products in display
    style, fractions and binomials with \\nulldelimiterspace, \\bigl-type delimiters from cmex10;
  * ignored: kerns and ligatures, italic corrections (except for \\int), accents' skew.
All numbers are FLOAT estimates; the expected error is a few points per formula (about 1-2%).

Usage:  python3 S8-latex_widths.py            (table for the paper + the proposed replacements)
"""
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('s8lib', os.path.join(HERE, 'S8-latex_lib.py'))
L = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(L)

try:
    import matplotlib
    from matplotlib import ft2font
    _TTF = os.path.join(matplotlib.get_data_path(), 'fonts', 'ttf')
    _FONTS = {}
    for _n in ('cmr10', 'cmmi10', 'cmsy10', 'cmex10'):
        _FONTS[_n] = ft2font.FT2Font(os.path.join(_TTF, _n + '.ttf'))
    HAVE_FONTS = True
except Exception as _e:      # pragma: no cover
    HAVE_FONTS = False
    print('matplotlib fonts not available (%s); cannot estimate widths' % _e)
    sys.exit(0)

_cache = {}


def em(font, code):
    key = (font, code)
    if key not in _cache:
        g = _FONTS[font].load_char(code, flags=ft2font.LOAD_NO_SCALE)
        _cache[key] = g.horiAdvance / float(_FONTS[font].units_per_EM)
    return _cache[key]


def pos2code(p):
    """TeX font position -> code point in the BaKoMa TrueType fonts."""
    if p <= 0x09:
        return p + 0xA1
    if p <= 0x20:
        return p + 0xA3
    if p == 0x7F:
        return 0xC4
    return p


# --- geometry of the page -------------------------------------------------------------------------
PT_PER_IN = 72.27
PT_PER_MM = 72.27 / 25.4
TEXTWIDTH = 210 * PT_PER_MM - 2 * 1.15 * PT_PER_IN          # a4paper, margin=1.15in
SIZE = {0: 10.95, 1: 10.95, 2: 8.0, 3: 6.0}                  # D, T, S, SS
CORR = {0: 1.0, 1: 1.0, 2: 1.0625, 3: 1.2222}
NULLDELIM = 1.2
SCRIPTSPACE = 0.5


def unit(style):
    return SIZE[style] * CORR[style]


def mu(style):
    return unit(style) / 18.0


def sub_style(style):
    return 2 if style in (0, 1) else 3


def frac_style(style):
    return {0: 1, 1: 2, 2: 3, 3: 3}[style]


ORD, OP, BIN, REL, OPEN, CLOSE, PUNCT, INNER = range(8)
_T = [
    '0 1 (2) (3) 0 0 0 (1)',
    '1 1 * (3) 0 0 0 (1)',
    '(2) (2) * * (2) * * (2)',
    '(3) (3) * 0 (3) 0 0 (3)',
    '0 0 * 0 0 0 0 0',
    '0 1 (2) (3) 0 0 0 (1)',
    '(1) (1) * (1) (1) (1) (1) (1)',
    '(1) 1 (2) (3) (1) 0 (1) (1)',
]
SPACING = [row.split() for row in _T]


def interatom(a, b, style):
    """returns (width, shrink, stretch) of the space TeX inserts between atoms of class a and b."""
    e = SPACING[a][b]
    if e == '*':
        e = '0'
    nonscript = e.startswith('(')
    k = int(e.strip('()'))
    if k == 0 or (nonscript and style >= 2):
        return (0.0, 0.0, 0.0)
    m = mu(style)
    if k == 1:
        return (3 * m, 0.0, 0.0)
    if k == 2:
        return (4 * m, 4 * m, 2 * m)
    return (5 * m, 0.0, 5 * m)


# --- symbol tables --------------------------------------------------------------------------------
def G(font, code, cls=ORD):
    return ('glyph', font, code, cls)


SY = lambda p, cls=ORD: G('cmsy10', pos2code(p), cls)
MI = lambda p, cls=ORD: G('cmmi10', pos2code(p), cls)
RM = lambda p, cls=ORD: G('cmr10', pos2code(p), cls)

CHAR = {
    '(': RM(0x28, OPEN), ')': RM(0x29, CLOSE), '[': RM(0x5B, OPEN), ']': RM(0x5D, CLOSE),
    '+': RM(0x2B, BIN), '=': RM(0x3D, REL), ':': RM(0x3A, REL), ';': RM(0x3B, PUNCT), '!': RM(0x21, CLOSE),
    '-': SY(0x00, BIN), '*': SY(0x03, BIN), '|': SY(0x6A, ORD),
    ',': MI(0x3B, PUNCT), '.': MI(0x3A, ORD), '/': MI(0x3D, ORD), '<': MI(0x3C, REL), '>': MI(0x3E, REL),
    '?': RM(0x3F, CLOSE),
}
GREEK = {'alpha': 0x0B, 'beta': 0x0C, 'gamma': 0x0D, 'delta': 0x0E, 'epsilon': 0x0F, 'zeta': 0x10, 'eta': 0x11,
         'theta': 0x12, 'iota': 0x13, 'kappa': 0x14, 'lambda': 0x15, 'mu': 0x16, 'nu': 0x17, 'xi': 0x18, 'pi': 0x19,
         'rho': 0x1A, 'sigma': 0x1B, 'tau': 0x1C, 'upsilon': 0x1D, 'phi': 0x1E, 'chi': 0x1F, 'psi': 0x20,
         'omega': 0x21, 'varepsilon': 0x22, 'vartheta': 0x23, 'varpi': 0x24, 'varrho': 0x25, 'varsigma': 0x26,
         'varphi': 0x27, 'partial': 0x40, 'ell': 0x60}
UGREEK = {'Gamma': 0, 'Delta': 1, 'Theta': 2, 'Lambda': 3, 'Xi': 4, 'Pi': 5, 'Sigma': 6, 'Upsilon': 7, 'Phi': 8,
          'Psi': 9, 'Omega': 10}
SYM = {
    'ge': SY(0x15, REL), 'geq': SY(0x15, REL), 'le': SY(0x14, REL), 'leq': SY(0x14, REL),
    'ne': RM(0x3D, REL), 'neq': RM(0x3D, REL), 'in': SY(0x32, REL), 'notin': SY(0x32, REL),
    'subset': SY(0x1A, REL), 'supset': SY(0x1B, REL), 'to': SY(0x21, REL), 'mapsto': SY(0x21, REL),
    'sim': SY(0x18, REL), 'cong': SY(0x18, REL), 'equiv': SY(0x11, REL), 'approx': SY(0x19, REL),
    'perp': SY(0x3F, REL), 'nmid': SY(0x6A, REL),
    'times': SY(0x02, BIN), 'cdot': SY(0x01, BIN), 'oplus': SY(0x08, BIN), 'cup': SY(0x5B, BIN),
    'cap': SY(0x5C, BIN), 'setminus': SY(0x6E, BIN), 'pm': SY(0x06, BIN),
    'infty': SY(0x31), 'emptyset': SY(0x3B), '|': SY(0x6B), 'prime': SY(0x30),
    '{': SY(0x66, OPEN), '}': SY(0x67, CLOSE), 'lfloor': SY(0x62, OPEN), 'rfloor': SY(0x63, CLOSE),
    'lceil': SY(0x64, OPEN), 'rceil': SY(0x65, CLOSE),
}
FUNCS = {'cos': 'cos', 'sin': 'sin', 'cosh': 'cosh', 'sinh': 'sinh', 'tanh': 'tanh', 'log': 'log', 'max': 'max',
         'min': 'min', 'sup': 'sup', 'ker': 'ker', 'det': 'det', 'dim': 'dim', 'arccosh': 'arccosh',
         'rank': 'rank', 're': 'Re', 'im': 'Im', 'exp': 'exp'}
LIMFUNCS = {'max', 'min', 'sup', 'det'}
BIGOPS = {'sum': (0x50, 0x58, True), 'prod': (0x51, 0x59, True), 'int': (0x52, 0x5A, False)}
BIGDEL = {  # delimiter -> cmex10 positions for big, Big, bigg, Bigg
    '(': (0x00, 0x10, 0x12, 0x20), ')': (0x01, 0x11, 0x13, 0x21),
    '[': (0x02, 0x68, 0x14, 0x22), ']': (0x03, 0x69, 0x15, 0x23),
    '\\{': (0x08, 0x6E, 0x1A, 0x28), '\\}': (0x09, 0x6F, 0x1B, 0x29),
    '|': (0x0C, 0x0C, 0x0C, 0x0C), '\\|': (0x0D, 0x0D, 0x0D, 0x0D),
}
BIGL = {'bigl': 0, 'Bigl': 1, 'biggl': 2, 'Biggl': 3}
BIGR = {'bigr': 0, 'Bigr': 1, 'biggr': 2, 'Biggr': 3}
MACROS = {  # the 0-argument macros of the preamble
    'CC': r'\mathbb{C}', 'RR': r'\mathbb{R}', 'ZZ': r'\mathbb{Z}', 'NN': r'\mathbb{N}', 'TT': r'\mathbb{T}',
    'eps': r'\varepsilon', 'Sinf': r'\mathcal{S}_\infty', 'Salpha': r'\mathcal{S}_\alpha',
    'NR': r'\mathrm{NR}', 'PC': r'\mathrm{PC}',
}
MSBM = {'C': 0.7222, 'R': 0.7222, 'Z': 0.6667, 'N': 0.7222, 'T': 0.6667, 'Q': 0.7778}

# Italic corrections of cmmi10 (em).  TeX adds the italic correction of a math-italic character to its
# width whenever the atom has no subscript (TeX the program, section 755); with a subscript it only
# shifts the superscript.  The TrueType files carry no italic corrections, so they are tabulated here
# (values of cmmi10.tfm, quoted from memory; they matter at the level of 0.5% of a formula width).
IC_LETTER = {
    'B': 0.05017, 'C': 0.07153, 'D': 0.02778, 'E': 0.05764, 'F': 0.13889, 'H': 0.08125, 'I': 0.07847,
    'J': 0.09618, 'K': 0.07153, 'M': 0.10903, 'N': 0.10903, 'O': 0.02778, 'P': 0.13889, 'R': 0.00773,
    'S': 0.05764, 'T': 0.13889, 'U': 0.10903, 'V': 0.22222, 'W': 0.13889, 'X': 0.07847, 'Y': 0.22222,
    'Z': 0.07153,
    'f': 0.10764, 'g': 0.03588, 'j': 0.05724, 'k': 0.03148, 'l': 0.01968, 'q': 0.03588, 'r': 0.02778,
    'v': 0.03588, 'w': 0.02691, 'y': 0.03588, 'z': 0.04398,
}
IC_GREEK = {'alpha': 0.0037, 'beta': 0.05278, 'gamma': 0.05556, 'delta': 0.03785, 'zeta': 0.07378,
            'eta': 0.03588, 'theta': 0.02778, 'nu': 0.06366, 'xi': 0.04601, 'pi': 0.03588, 'sigma': 0.03588,
            'tau': 0.1132, 'upsilon': 0.03588, 'psi': 0.03588, 'omega': 0.03588, 'varpi': 0.02778,
            'varsigma': 0.07986, 'partial': 0.05556}
IC_CAL = {'C': 0.0583, 'E': 0.0894, 'F': 0.0993, 'N': 0.1474, 'O': 0.0278, 'Q': 0.0629, 'S': 0.0752,
          'T': 0.2541, 'X': 0.1463, 'Z': 0.0794}
USE_IC = True


def text_width(s, style):
    """width of roman text (cmr10 metrics), interword space 1/3 em."""
    w = 0.0
    for ch in s:
        if ch == ' ':
            w += 0.33333
        elif ch == '~':
            w += 0.33333
        else:
            try:
                w += em('cmr10', ord(ch))
            except Exception:
                w += 0.5
    return w * unit(style)


# --- parser: tokens -> nodes ----------------------------------------------------------------------
class Node(object):
    __slots__ = ('kind', 'cls', 'data', 'sup', 'sub', 'tok')

    def __init__(self, kind, cls, data=None, tok=None):
        self.kind = kind
        self.cls = cls
        self.data = data
        self.sup = None
        self.sub = None
        self.tok = tok


def expand_macros(tl):
    out = []
    for t in tl:
        if t.type == 'cs' and t.val in MACROS:
            sub, _ = L.tokenize(MACROS[t.val])
            sub = [x for x in sub if x.type != 'par']
            while sub and sub[-1].type == 'space':
                sub.pop()
            for x in sub:
                out.append(L.Tok(x.type, x.val, t.line, t.col))
        else:
            out.append(t)
    return out


def parse(tl):
    tl = expand_macros(tl)
    nodes = []
    i = 0
    n = len(tl)

    def arg(j):
        a, j2, ok, first = L.read_arg(tl, j)
        return a, j2

    while i < n:
        t = tl[i]
        ty = t.type
        if ty in ('space', 'par'):
            i += 1
            continue
        node = None
        if ty == 'bgroup':
            e = L.group_end(tl, i)
            node = Node('group', ORD, parse(tl[i + 1:e]), t)
            i = e + 1
        elif ty == 'letter':
            node = Node('glyph', ORD, ('cmmi10', ord(t.val), IC_LETTER.get(t.val, 0.0)), t)
            i += 1
        elif ty == 'other':
            if t.val.isdigit():
                node = Node('glyph', ORD, ('cmr10', ord(t.val)), t)
                i += 1
            elif t.val == "'":
                # primes: attach to previous node as superscript material
                j = i
                k = 0
                while j < n and tl[j].type == 'other' and tl[j].val == "'":
                    j += 1
                    k += 1
                pr = [Node('glyph', ORD, ('cmsy10', pos2code(0x30)), t) for _ in range(k)]
                if j < n and tl[j].type == 'sup':
                    a, j = arg(j + 1)
                    pr = pr + parse(a)
                if nodes:
                    nodes[-1].sup = (nodes[-1].sup or []) + pr
                else:
                    nd = Node('group', ORD, [], t)
                    nd.sup = pr
                    nodes.append(nd)
                i = j
                continue
            elif t.val in CHAR:
                g = CHAR[t.val]
                node = Node('glyph', g[3], (g[1], g[2]), t)
                i += 1
            else:
                node = Node('glyph', ORD, ('cmr10', ord(t.val)), t)
                i += 1
        elif ty in ('sup', 'sub'):
            a, j = arg(i + 1)
            # a single control sequence with arguments as script (e.g. _\mathbb{R})
            if len(a) == 1 and a[0].type == 'cs' and a[0].val in ('mathbb', 'mathcal', 'mathrm'):
                a2, j = arg(j)
                a = [a[0], L.Tok('bgroup', '{', t.line, t.col)] + a2 + [L.Tok('egroup', '}', t.line, t.col)]
            sc = parse(a)
            if not nodes:
                nodes.append(Node('group', ORD, [], t))
            if ty == 'sup':
                nodes[-1].sup = (nodes[-1].sup or []) + sc
            else:
                nodes[-1].sub = (nodes[-1].sub or []) + sc
            i = j
            continue
        elif ty == 'active':
            node = Node('space', None, ('em', 0.33333, 0.11111), t)
            i += 1
        elif ty == 'align':
            i += 1
            continue
        elif ty == 'cs':
            v = t.val
            i += 1
            if v in GREEK:
                node = Node('glyph', ORD, ('cmmi10', pos2code(GREEK[v]), IC_GREEK.get(v, 0.0)), t)
            elif v in UGREEK:
                node = Node('glyph', ORD, ('cmr10', pos2code(UGREEK[v])), t)
            elif v in SYM:
                g = SYM[v]
                node = Node('glyph', g[3], (g[1], g[2]), t)
            elif v in FUNCS:
                node = Node('func', OP, (FUNCS[v], v in LIMFUNCS), t)
            elif v == 'operatorname':
                a, i = arg(i)
                node = Node('func', OP, (''.join(x.val for x in a), False), t)
            elif v in BIGOPS:
                node = Node('bigop', OP, BIGOPS[v], t)
            elif v in ('frac', 'dfrac', 'tfrac', 'binom', 'tbinom', 'dbinom'):
                a, i = arg(i)
                b, i = arg(i)
                node = Node('frac', ORD, (v, parse(a), parse(b)), t)
            elif v == 'sqrt':
                a, i = arg(i)
                node = Node('sqrt', ORD, parse(a), t)
            elif v in ('overline', 'hat', 'bar', 'dot', 'tilde', 'widehat', 'underline'):
                a, i = arg(i)
                node = Node('group', ORD, parse(a), t)
            elif v in ('mathcal', 'mathbb', 'mathrm'):
                a, i = arg(i)
                s = ''.join(x.val for x in a if x.type in ('letter', 'other'))
                node = Node('alpha', ORD, (v, s), t)
            elif v in BIGL or v in BIGR:
                k = L.skip_spaces(tl, i)
                d = tl[k]
                dn = ('\\' + d.val) if d.type == 'cs' else d.val
                i = k + 1
                sz = BIGL[v] if v in BIGL else BIGR[v]
                node = Node('bigdel', OPEN if v in BIGL else CLOSE, (dn, sz), t)
            elif v in ('text', 'textup', 'textrm', 'mbox', 'emph'):
                k = L.skip_spaces(tl, i)
                e = L.group_end(tl, k)
                node = Node('text', ORD, tl[k + 1:e], t)
                i = e + 1
            elif v == ',':
                node = Node('space', None, ('mu', 3, 0), t)
            elif v == ';':
                node = Node('space', None, ('mu', 5, 0), t)
            elif v == ':':
                node = Node('space', None, ('mu', 4, 4), t)
            elif v == '!':
                node = Node('space', None, ('mu', -3, 0), t)
            elif v == ' ':
                node = Node('space', None, ('em', 0.33333, 0.11111), t)
            elif v == 'quad':
                node = Node('space', None, ('em', 1.0, 0), t)
            elif v == 'qquad':
                node = Node('space', None, ('em', 2.0, 0), t)
            elif v in ('dots', 'ldots', 'cdots'):
                node = Node('dots', INNER, None, t)
            elif v == 'colon':
                node = Node('colon', PUNCT, None, t)
            elif v == 'iff':
                node = Node('rawrel', REL, 1.8333 + 2 * 5 / 18.0, t)
            elif v == 'longrightarrow':
                node = Node('rawrel', REL, 1.6111, t)
            elif v in ('label',):
                a, i = arg(i)
                continue
            elif v in ('eqref', 'ref'):
                a, i = arg(i)
                node = Node('text', ORD, L.tokenize('(00)' if v == 'eqref' else '0.0')[0][:-1], t)
            elif v in ('limits', 'nolimits', 'displaystyle', 'textstyle', 'notag', 'nonumber'):
                continue
            elif v == 'allowbreak':
                node = Node('space', None, ('brk', 0.0, 0.0), t)
            elif v == '\\':
                continue
            else:
                raise ValueError('width model: unknown control sequence \\%s at line %d' % (v, t.line))
        if node is not None:
            nodes.append(node)
    return nodes


# --- measuring ------------------------------------------------------------------------------------
def nucleus_width(nd, style):
    k = nd.kind
    if k == 'glyph':
        return em(nd.data[0], nd.data[1]) * unit(style)
    if k == 'group':
        return measure(nd.data, style)[0]
    if k == 'func':
        return text_width(nd.data[0], style)
    if k == 'bigop':
        tpos, dpos, lim = nd.data
        return em('cmex10', pos2code(dpos if style == 0 else tpos)) * unit(style)
    if k == 'frac':
        v, num, den = nd.data
        st = style
        if v in ('dfrac', 'dbinom'):
            st = 0
        elif v in ('tfrac', 'tbinom'):
            st = 1
        fs = frac_style(st)
        w = max(measure(num, fs)[0], measure(den, fs)[0])
        if 'binom' in v:
            dpos = {0: 0x12, 1: 0x00, 2: 0x00, 3: 0x00}[st]
            return w + 2 * em('cmex10', pos2code(dpos)) * unit(st)
        return w + 2 * NULLDELIM
    if k == 'sqrt':
        return 0.8333 * unit(style) + measure(nd.data, style)[0]
    if k == 'alpha':
        v, s = nd.data
        if v == 'mathcal':
            return sum(em('cmsy10', ord(c)) for c in s) * unit(style)
        if v == 'mathbb':
            return sum(MSBM.get(c, 0.7222) for c in s) * unit(style)
        return text_width(s, style)
    if k == 'bigdel':
        dn, sz = nd.data
        return em('cmex10', pos2code(BIGDEL[dn][sz])) * unit(style)
    if k == 'text':
        # roman text with embedded $...$ math
        w = 0.0
        tl = nd.data
        i = 0
        buf = []
        while i < len(tl):
            t = tl[i]
            if t.type == 'math':
                j = i + 1
                while j < len(tl) and tl[j].type != 'math':
                    j += 1
                w += text_width(''.join(buf), style)
                buf = []
                w += measure(parse(tl[i + 1:j]), 1 if style <= 1 else style)[0]
                i = j + 1
                continue
            if t.type == 'cs' and t.val in ('eqref', 'ref'):
                a, i2, ok, first = L.read_arg(tl, i + 1)
                buf.append('(00)' if t.val == 'eqref' else '0.0')
                i = i2
                continue
            if t.type == 'cs' and t.val in MACROS:
                w += text_width(''.join(buf), style)
                buf = []
                w += measure(parse([t]), 1)[0]
                i += 1
                continue
            if t.type in ('letter', 'other'):
                buf.append(t.val)
            elif t.type in ('space', 'active'):
                buf.append(' ')
            elif t.type == 'cs' and t.val == ' ':
                buf.append(' ')
            i += 1
        w += text_width(''.join(buf), style)
        return w
    if k == 'dots':
        return (3 * 0.27778 + 2 * 3 / 18.0) * unit(style)
    if k == 'colon':
        return 0.27778 * unit(style) + 8 * mu(style)
    if k == 'rawrel':
        return nd.data * unit(style)
    raise ValueError(k)


def italic(nd, style):
    if not USE_IC:
        return 0.0
    if nd.kind == 'glyph' and len(nd.data) > 2:
        return nd.data[2] * unit(style)
    if nd.kind == 'alpha' and nd.data[0] == 'mathcal' and len(nd.data[1]) == 1:
        return IC_CAL.get(nd.data[1], 0.0) * unit(style)
    return 0.0


def node_width(nd, style):
    w = nucleus_width(nd, style)
    ic = italic(nd, style)
    if nd.sup is None and nd.sub is None:
        return w + ic
    if nd.sub is None:
        w += ic
        ic = 0.0
    ss = sub_style(style)
    wsup = measure(nd.sup, ss)[0] if nd.sup is not None else 0.0
    wsub = measure(nd.sub, ss)[0] if nd.sub is not None else 0.0
    limits = False
    if nd.kind == 'bigop' and nd.data[2] and style == 0:
        limits = True
    if nd.kind == 'func' and nd.data[1] and style == 0:
        limits = True
    if limits:
        return max(w, wsup, wsub)
    if nd.kind == 'bigop' and not nd.data[2]:
        ici = (0.44445 if style == 0 else 0.19445) * unit(style)     # italic correction of the integral sign
        return w + max(ici + wsup if nd.sup is not None else 0.0, wsub) + SCRIPTSPACE
    return w + max(wsup + (ic if nd.sup is not None else 0.0), wsub) + SCRIPTSPACE


def measure(nodes, style, trace=None):
    """natural width, total shrink, total stretch of a math list set in the given style."""
    # first pass: Bin -> Ord
    cls = []
    atoms = [nd for nd in nodes if nd.kind != 'space']
    prev = None
    for nd in atoms:
        c = nd.cls
        if c == BIN and (prev is None or prev in (BIN, OP, REL, OPEN, PUNCT)):
            c = ORD
        if c in (REL, CLOSE, PUNCT) and cls and cls[-1] == BIN:
            cls[-1] = ORD
        cls.append(c)
        prev = c
    if cls and cls[-1] == BIN:
        cls[-1] = ORD
    w = sh = st = 0.0
    k = 0
    prev = None
    for nd in nodes:
        if nd.kind == 'space':
            kind, amount, shrink = nd.data
            if kind == 'brk':
                if trace is not None:
                    trace.append((nd.tok, w, 'BRK'))
                continue
            if kind == 'mu':
                w += amount * mu(style)
                sh += shrink * mu(style)
            else:
                # \quad, \qquad and the control space are measured in the text font
                w += amount * unit(style)
                sh += shrink * unit(style)
            if trace is not None:
                trace.append((nd.tok, w, None))
            continue
        c = cls[k]
        k += 1
        if prev is not None:
            a, b, s2 = interatom(prev, c, style)
            w += a
            sh += b
            st += s2
        if trace is not None:
            trace.append((nd.tok, w, c))
        w += node_width(nd, style)
        prev = c
    return w, sh, st


def width_of(src, style=0):
    tl, _ = L.tokenize(src)
    tl = [t for t in tl if t.type != 'par']
    return measure(parse(tl), style)


# --- the displays of the paper --------------------------------------------------------------------
def split_rows(tl):
    rows = [[]]
    depth = 0
    for t in tl:
        if t.type == 'bgroup':
            depth += 1
        elif t.type == 'egroup':
            depth -= 1
        if t.type == 'cs' and t.val == '\\' and depth == 0:
            rows.append([])
            continue
        rows[-1].append(t)
    return [r for r in rows if any(x.type not in ('space', 'par') for x in r)]


def split_cells(row):
    cells = [[]]
    depth = 0
    for t in row:
        if t.type == 'bgroup':
            depth += 1
        elif t.type == 'egroup':
            depth -= 1
        if t.type == 'align' and depth == 0:
            cells.append([])
            continue
        cells[-1].append(t)
    return cells


def find_displays(toks):
    """yield (kind, name, start_index, end_index, line) for \\[..\\] and display environments."""
    out = []
    i = 0
    n = len(toks)
    names = ('equation', 'equation*', 'align', 'align*', 'multline', 'multline*', 'gather', 'gather*')
    while i < n:
        t = toks[i]
        if t.type == 'cs' and t.val == '[':
            j = i + 1
            while not (toks[j].type == 'cs' and toks[j].val == ']'):
                j += 1
            out.append(('\\[', i + 1, j, t.line, toks[j].line))
            i = j + 1
            continue
        if t.type == 'cs' and t.val == 'begin':
            a, j, ok, first = L.read_arg(toks, i + 1)
            name = ''.join(x.val for x in a)
            if name in names:
                k = j
                while True:
                    if toks[k].type == 'cs' and toks[k].val == 'end':
                        a2, k2, ok2, f2 = L.read_arg(toks, k + 1)
                        if ''.join(x.val for x in a2) == name:
                            break
                    k += 1
                out.append((name, j, k, t.line, toks[k].line))
                i = k + 1
                continue
        i += 1
    return out


def tag_width(number):
    return text_width('(%d)' % number, 0)


MINALIGNSEP = 10.0


def strip_inner(tl):
    """if the display consists of one inner environment (split, aligned, gathered), return (envname, body)."""
    idx = [k for k, t in enumerate(tl) if t.type == 'cs' and t.val in ('begin', 'end')]
    if len(idx) != 2:
        return None, tl
    a, b = idx
    n1 = ''.join(x.val for x in L.read_arg(tl, a + 1)[0])
    n2 = ''.join(x.val for x in L.read_arg(tl, b + 1)[0])
    if n1 != n2 or n1 not in ('split', 'aligned', 'gathered'):
        return None, tl
    return n1, tl[L.read_arg(tl, a + 1)[1]:b]


def analyse_display(name, tl, eqno):
    """returns dict with natural width etc.  eqno = number of the (first) tag or None."""
    res = {'name': name}
    inner, body = strip_inner(tl)
    if inner in ('split', 'aligned'):
        sub = analyse_display('align*', body, None)
        res.update(sub)
        res['name'] = name + '+' + inner
        return res
    if inner == 'gathered':
        sub = analyse_display('multline*', body, None)
        res.update(sub)
        res['name'] = name + '+' + inner
        return res
    if name.startswith('align'):
        rows = split_rows(tl)
        cols = {}
        rowinfo = []
        for r in rows:
            cells = split_cells(r)
            ws = []
            for ci, c in enumerate(cells):
                # amsmath puts an empty Ord in front of the even (left-aligned) cells
                nodes = parse(c)
                if ci % 2 == 1:
                    nodes = [Node('group', ORD, [])] + nodes
                wc, sc, _ = measure(nodes, 0)
                ws.append(wc)
                cols[ci] = max(cols.get(ci, 0.0), wc)
            rowinfo.append(ws)
        npairs = (max(cols) + 2) // 2
        total = sum(cols.values()) + (npairs - 1) * MINALIGNSEP
        res['width'] = total
        res['shrink'] = 0.0
        res['rows'] = rowinfo
        res['cols'] = [cols[k] for k in sorted(cols)]
    elif name.startswith('multline'):
        rows = split_rows(tl)
        ws = [measure(parse(r), 0)[0] for r in rows]
        res['width'] = max(ws)
        res['shrink'] = 0.0
        res['rows'] = ws
    else:
        w, sh, st = measure(parse(tl), 0)
        res['width'] = w
        res['shrink'] = sh
    return res


def verdict(w, sh, tagw):
    z = TEXTWIDTH
    if tagw is None:
        if w <= z:
            return 'fits', 0.0
        if w - sh <= z:
            return 'fits only after shrinking the spaces around binary operators', w - z
        return 'OVERFULL', w - sh - z
    q = tagw + unit(0)            # e + one quad
    if w + q <= z:
        return 'fits', 0.0
    if w - sh + q <= z:
        return 'fits beside the number only after shrinking the binary-operator spaces', w + q - z
    if w <= z:
        return 'TAG DISPLACED (number set on a line of its own; formula still inside the margins)', w + q - z
    if w - sh <= z:
        return 'TAG DISPLACED and formula squeezed to the full text width', w - z
    return 'OVERFULL (and number on a line of its own)', w - sh - z


def breakpoints(tl):
    """top-level relation atoms with the natural width accumulated before them."""
    tr = []
    measure(parse(tl), 0, trace=tr)
    out = []
    for tok, w, c in tr:
        if c == REL and tok is not None:
            out.append((tok.line, tok.col, tok.src(), w))
    return out


def inline_formulas(toks, lo, hi):
    """(line, token list) of every $...$ formula between token indices lo and hi (outside displays)."""
    out = []
    i = lo
    in_disp = 0
    while i < hi:
        t = toks[i]
        if t.type == 'cs' and t.val == '[':
            while not (toks[i].type == 'cs' and toks[i].val == ']'):
                i += 1
            i += 1
            continue
        if t.type == 'cs' and t.val == 'begin':
            a, j, ok, first = L.read_arg(toks, i + 1)
            name = ''.join(x.val for x in a)
            if name in ('equation', 'align', 'align*', 'multline', 'gather', 'equation*'):
                k = j
                while True:
                    if toks[k].type == 'cs' and toks[k].val == 'end':
                        if ''.join(x.val for x in L.read_arg(toks, k + 1)[0]) == name:
                            break
                    k += 1
                i = k + 1
                continue
        if t.type == 'cs' and t.val in ('label', 'ref', 'eqref', 'cite', 'bibitem'):
            # skip raw arguments (and the optional argument of \cite is ordinary text)
            opt, j = L.read_optarg(toks, i + 1) if t.val in ('cite', 'bibitem') else (None, i + 1)
            if t.val == 'cite' and opt is not None:
                i += 1
                continue
            i = L.read_arg(toks, j)[1]
            continue
        if t.type == 'math':
            j = i + 1
            depth = 0
            while j < hi and not (toks[j].type == 'math' and depth == 0):
                # a $ inside \text{...} belongs to the inner text; none occurs in inline formulas of this paper
                j += 1
            out.append((t.line, toks[i + 1:j]))
            i = j + 1
            continue
        i += 1
    return out


def unbreakable_pieces(tl):
    """TeX may break an inline formula only after a top-level Bin or Rel atom (penalties 700 / 500).
    Returns (total width, widest unbreakable piece) in text style."""
    nodes = parse(tl)
    tr = []
    total = measure(nodes, 1, trace=tr)[0]
    cuts = [0.0]
    atoms = [x for x in tr if x[2] is not None]
    k = 0
    for idx, (tok, w, c) in enumerate(tr):
        if c == 'BRK':
            cuts.append(w)
        elif c in (BIN, REL):
            # the break comes after the atom: position = start of the next traced item
            nxt = tr[idx + 1][1] if idx + 1 < len(tr) else total
            cuts.append(nxt)
    cuts.append(total)
    widest = max(b - a for a, b in zip(cuts, cuts[1:]))
    return total, widest


def main():
    raw, text, toks, comments = L.load_tokens(sys.argv[1] if len(sys.argv) > 1 else None)
    src = text.split('\n')
    print('text width  = 210mm - 2 x 1.15in = %.2f pt ; text size 10.95pt (1 quad = %.2f pt)' % (TEXTWIDTH, unit(0)))
    print('amsart sets equation numbers on the LEFT (leqno is the class default); no \\numberwithin, so the')
    print('numbers are (1), (2), ...  A number of width e needs e + 1 quad beside the formula (TeXbook p.188).')
    print()
    # --- calibration of the model against widths that can be computed by hand from the TFM values
    cal = [('a+b=c', 5.28589 + 2.22222 + 7.77778 + 2.22222 + 4.29166 + 2.77778 + 7.77778 + 2.77778 + 4.32755),
           ('0123456789', 50.0002),
           ('(x,y)', 3.88889 + 5.71527 + 2.77778 + 1.66667 + 4.90279 + 0.35880 + 3.88889),
           ('\\sum', 14.44445)]
    print('calibration (formula, model at 10pt, value from the TFM widths at 10pt):')
    for s, ref in cal:
        w = width_of(s)[0] / 1.095
        print('   %-12s model %8.3f   TFM %8.3f   diff %+.3f' % (s, w, ref, w - ref))
    print()
    disp = find_displays(toks)
    eq = 0
    rows_out = []
    print('%-5s %-10s %-4s %8s %7s %6s  %s' % ('line', 'kind', 'tag', 'width', 'shrink', 'excess', 'verdict'))
    for name, a, b, l0, l1 in disp:
        tl = toks[a:b]
        numbered = name in ('equation', 'align', 'multline', 'gather')
        tagn = None
        if numbered:
            if name == 'align':
                nrows = len(split_rows(tl))
                tagn = eq + nrows
                eq += nrows
            else:
                eq += 1
                tagn = eq
        res = analyse_display(name, tl, tagn)
        tagw = tag_width(tagn) if tagn else None
        v, exc = verdict(res['width'], res['shrink'], tagw)
        labels = [''.join(x.val for x in L.read_arg(tl, k + 1)[0]) for k, t in enumerate(tl) if t.type == 'cs' and t.val == 'label']
        rows_out.append((l0, l1, name, tagn, res, v, exc, labels, tl))
        print('%-5d %-10s %-4s %8.1f %7.1f %6.1f  %s%s' % (l0, name, ('(%d)' % tagn) if tagn else '-', res['width'], res['shrink'],
                                                             exc, v, ('   [' + ','.join(labels) + ']') if labels else ''))
    print()
    bad = [r for r in rows_out if r[5] != 'fits']
    print('displays that do not simply fit: %d of %d' % (len(bad), len(rows_out)))
    for l0, l1, name, tagn, res, v, exc, labels, tl in bad:
        print()
        print('--- lines %d-%d  %s %s  natural width %.1f pt (text width %.1f), shrink %.1f: %s'
              % (l0, l1, name, labels, res['width'], TEXTWIDTH, res['shrink'], v))
        if not name.startswith('align'):
            for ln, col, s, w in breakpoints(tl):
                print('      relation %-8s at line %d col %3d : %.1f pt before it, %.1f pt from it to the end'
                      % (s, ln, col, w, res['width'] - w))
    # --- inline formulas -------------------------------------------------------------------------
    bd = [k for k, t in enumerate(toks) if t.type == 'cs' and t.val == 'begin'
          and ''.join(x.val for x in L.read_arg(toks, k + 1)[0]) == 'document'][0]
    ed = [k for k, t in enumerate(toks) if t.type == 'cs' and t.val == 'end'
          and ''.join(x.val for x in L.read_arg(toks, k + 1)[0]) == 'document'][0]
    inl = []
    nerr = 0
    for ln, tl in inline_formulas(toks, bd, ed):
        try:
            total, widest = unbreakable_pieces(tl)
        except Exception as e:
            nerr += 1
            continue
        inl.append((widest, total, ln, L.toks_to_src(tl)))
    inl.sort(reverse=True)
    print()
    print('inline formulas measured: %d (not measured: %d).  TeX can break an inline formula only after a'
          % (len(inl), nerr))
    print('top-level relation or binary operator; the widest unbreakable pieces are (text style, pt):')
    print('%7s %7s %5s  %s' % ('piece', 'total', 'line', 'formula'))
    for widest, total, ln, srcs in inl[:14]:
        print('%7.1f %7.1f %5d  $%s$' % (widest, total, ln, srcs[:100]))
    return rows_out


if __name__ == '__main__':
    main()
