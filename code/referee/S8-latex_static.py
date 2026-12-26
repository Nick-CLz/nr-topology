#!/usr/bin/env python3
"""S8-latex_static.py -- static LaTeX checks of paper/main.tex (referee S8-latex).

No TeX engine is installed, so this script emulates the parts of TeX/LaTeX that decide whether the
source compiles:  tokenisation, group/environment/math-mode nesting, alignment characters, blank lines
in math, scripts, \\left/\\right, \\bigl/\\bigr, labels/refs/cites, theorem environments, enumerate
arguments, special characters in text mode.

It prints one block per check.  Lines starting with 'FAIL' are findings; 'REVIEW' lines are candidates
that need a human decision; 'ok' lines are passed checks.  Exit status 0 always (it is a report).

Everything here is exact string/token processing (no floating point).
"""
import importlib.util
import os
import sys
from collections import OrderedDict, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('s8lib', os.path.join(HERE, 'S8-latex_lib.py'))
L = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(L)

TARGET = sys.argv[1] if len(sys.argv) > 1 else None
raw, text, toks, comments = L.load_tokens(TARGET)
SRC = text.split('\n')
N = len(toks)

findings = []          # (severity, line, message)


def fail(line, msg):
    findings.append(('FAIL', line, msg))


def review(line, msg):
    findings.append(('REVIEW', line, msg))


def srcline(ln):
    return SRC[ln - 1] if 1 <= ln <= len(SRC) else ''


# ----------------------------------------------------------------------------------------------
# environments
# ----------------------------------------------------------------------------------------------
DISPLAY_ENVS = {  # name -> (numbered, alignment)
    'equation': (True, False), 'equation*': (False, False),
    'align': (True, True), 'align*': (False, True),
    'gather': (True, True), 'gather*': (False, True),
    'multline': (True, True), 'multline*': (False, True),
    'flalign': (True, True), 'flalign*': (False, True),
    'alignat': (True, True), 'alignat*': (False, True),
    'eqnarray': (True, True), 'eqnarray*': (False, True),
    'displaymath': (False, False),
}
INNER_MATH_ENVS = {'aligned', 'alignedat', 'gathered', 'split', 'cases', 'matrix', 'pmatrix', 'bmatrix',
                   'vmatrix', 'Vmatrix', 'Bmatrix', 'smallmatrix', 'array', 'subarray', 'multlined',
                   'dcases', 'rcases'}
TEXT_ALIGN_ENVS = {'tabular', 'tabular*', 'tabbing'}
TEXT_ARG_CMDS = {'text', 'textup', 'textrm', 'textit', 'textbf', 'texttt', 'textsc', 'textsf', 'textnormal',
                 'emph', 'mbox', 'hbox', 'intertext', 'shortintertext'}
RAW_ARG_CMDS = {'label', 'ref', 'eqref', 'pageref', 'bibitem', 'theoremstyle', 'usepackage',
                'documentclass', 'bibliographystyle', 'bibliography', 'input', 'include', 'nameref',
                'autoref', 'cref', 'Cref'}

# ----------------------------------------------------------------------------------------------
# 0. split preamble / body
# ----------------------------------------------------------------------------------------------
i_begin_doc = i_end_doc = None
for i, t in enumerate(toks):
    if t.type == 'cs' and t.val in ('begin', 'end'):
        arg, j, ok, _ = L.read_arg(toks, i + 1)
        name = ''.join(x.val for x in arg)
        if name == 'document':
            if t.val == 'begin' and i_begin_doc is None:
                i_begin_doc = i
            elif t.val == 'end':
                i_end_doc = i
print('== 0. document skeleton')
print('   \\begin{document} at line', toks[i_begin_doc].line, '; \\end{document} at line', toks[i_end_doc].line)
tail = [t for t in toks[i_end_doc:] if t.type not in ('space', 'par')]
tail_after = tail[4:]  # \end { document } = cs + bgroup + 8 letters + egroup ; handle generically below
after_idx = L.read_arg(toks, i_end_doc + 1)[1]
rest = [t for t in toks[after_idx:] if t.type not in ('space', 'par')]
print('   tokens after \\end{document}:', len(rest))

# ----------------------------------------------------------------------------------------------
# 1. preamble: packages, definitions
# ----------------------------------------------------------------------------------------------
print('== 1. preamble')
packages = []
newcommands = OrderedDict()     # name -> (nargs, body tokens, line)
mathops = OrderedDict()
theorems = OrderedDict()        # env -> (title, shared, within, style, line)
cur_style = 'plain'
docclass = None
i = 0
pre = toks[:i_begin_doc]
while i < len(pre):
    t = pre[i]
    if t.type == 'cs':
        if t.val == 'documentclass':
            opt, j = L.read_optarg(pre, i + 1)
            arg, j, ok, _ = L.read_arg(pre, j)
            docclass = (''.join(x.val for x in arg), ''.join(x.src() for x in (opt or [])), t.line)
            i = j
            continue
        if t.val == 'usepackage':
            opt, j = L.read_optarg(pre, i + 1)
            arg, j, ok, _ = L.read_arg(pre, j)
            for p in ''.join(x.val for x in arg).split(','):
                packages.append((p.strip(), ''.join(x.src() for x in (opt or [])), t.line))
            i = j
            continue
        if t.val in ('newcommand', 'renewcommand', 'providecommand'):
            arg, j, ok, _ = L.read_arg(pre, i + 1)
            name = arg[0].val if arg and arg[0].type == 'cs' else None
            opt, j = L.read_optarg(pre, j)
            nargs = int(''.join(x.val for x in opt)) if opt else 0
            opt2, j = L.read_optarg(pre, j)
            body, j, ok, _ = L.read_arg(pre, j)
            if name is None or not ok:
                fail(t.line, 'malformed \\%s' % t.val)
            else:
                if name in newcommands and t.val == 'newcommand':
                    fail(t.line, '\\newcommand{\\%s} defined twice (first at line %d)' % (name, newcommands[name][2]))
                newcommands[name] = (nargs, body, t.line, t.val)
                # parameters used in body
                used = set()
                for k, b in enumerate(body):
                    if b.type == 'param':
                        nxt = body[k + 1] if k + 1 < len(body) else None
                        if nxt is None or nxt.type != 'other' or not nxt.val.isdigit():
                            fail(b.line, 'bad parameter character in body of \\%s' % name)
                        else:
                            used.add(int(nxt.val))
                if used and max(used) > nargs:
                    fail(t.line, '\\%s uses #%d but declares %d arguments' % (name, max(used), nargs))
            i = j
            continue
        if t.val == 'DeclareMathOperator':
            star = False
            j = i + 1
            if j < len(pre) and pre[j].type == 'other' and pre[j].val == '*':
                star = True
                j += 1
            arg, j, ok, _ = L.read_arg(pre, j)
            name = arg[0].val if arg and arg[0].type == 'cs' else None
            body, j, ok2, _ = L.read_arg(pre, j)
            if name is None or not ok2:
                fail(t.line, 'malformed \\DeclareMathOperator')
            else:
                if name in mathops or name in newcommands:
                    fail(t.line, '\\%s declared twice' % name)
                mathops[name] = (''.join(x.src() for x in body), t.line)
            i = j
            continue
        if t.val == 'theoremstyle':
            arg, j, ok, _ = L.read_arg(pre, i + 1)
            cur_style = ''.join(x.val for x in arg)
            if cur_style not in ('plain', 'definition', 'remark'):
                fail(t.line, 'unknown theorem style %r (amsthm defines plain, definition, remark)' % cur_style)
            i = j
            continue
        if t.val == 'newtheorem':
            j = i + 1
            star = False
            if j < len(pre) and pre[j].type == 'other' and pre[j].val == '*':
                star = True
                j += 1
            arg, j, ok, _ = L.read_arg(pre, j)
            env = ''.join(x.val for x in arg)
            shared, j = L.read_optarg(pre, j)
            title, j, ok, _ = L.read_arg(pre, j)
            within, j = L.read_optarg(pre, j)
            shared = ''.join(x.val for x in shared) if shared else None
            within = ''.join(x.val for x in within) if within else None
            if env in theorems:
                fail(t.line, 'theorem environment %r declared twice' % env)
            if shared and within:
                fail(t.line, '\\newtheorem{%s} has both a shared counter and a within counter' % env)
            if shared and shared not in theorems:
                fail(t.line, '\\newtheorem{%s}[%s]: counter %r not yet defined' % (env, shared, shared))
            theorems[env] = (''.join(x.src() for x in title), shared, within, cur_style, t.line, star)
            i = j
            continue
    if t.type == 'param':
        fail(t.line, 'stray # in preamble outside a definition')
    i += 1

print('   class:', docclass)
for p in packages:
    print('   package: %-10s options=[%s]  (line %d)' % p)
order = [p[0] for p in packages]
if 'hyperref' in order and order.index('hyperref') != len(order) - 1:
    review(0, 'hyperref is not the last package loaded')
else:
    print('   ok   hyperref is loaded last')
dups = [p for p in set(order) if order.count(p) > 1]
print('   ok   no package loaded twice' if not dups else '   FAIL duplicate packages %s' % dups)
print('   \\newcommand:', ', '.join('\\%s[%d]' % (k, v[0]) for k, v in newcommands.items()))
print('   \\DeclareMathOperator:', ', '.join('\\%s' % k for k in mathops))
print('   \\newtheorem:', ', '.join('%s(%s%s%s)' % (k, v[3], ',shares ' + v[1] if v[1] else '',
                                                    ',within ' + v[2] if v[2] else '') for k, v in theorems.items()))

# ----------------------------------------------------------------------------------------------
# 2. body: mode / group / environment state machine
# ----------------------------------------------------------------------------------------------
print('== 2. groups, environments, math modes, alignment characters, blank lines in math')


class Frame(object):
    __slots__ = ('kind', 'mode', 'name', 'line', 'align', 'numbered', 'start', 'display', 'cells')

    def __init__(self, kind, mode, name, line, align=False, numbered=False, start=None, display=False):
        self.kind = kind
        self.mode = mode
        self.name = name
        self.line = line
        self.align = align
        self.numbered = numbered
        self.start = start
        self.display = display
        self.cells = None


stack = [Frame('doc', 'text', 'document', toks[i_begin_doc].line)]
formulas = []            # dict(kind, name, start, end, line, text_ranges)
open_formula = []        # stack of dicts for math frames
labels = OrderedDict()   # key -> dict
label_dups = []
refs = []                # (cmd, key, line, index)
cites = []               # (key, line)
bibitems = OrderedDict()
env_uses = defaultdict(list)
enum_opts = []
section_titles = []      # (level, tokens, line)
cs_uses = defaultdict(list)
cs_modes = defaultdict(list)   # name -> list of (line, mode)
text_specials = []
raw_skip = {}
pending_text_arg = False
last_section = None      # (level, line)
current_sectioning = ('none', 0)
item_counts = []         # stack for list envs
bb_line_breaks = []
display_list = []        # all display formulas with info
n_inline = 0

LIST_ENVS = {'enumerate', 'itemize', 'description', 'thebibliography'}


def in_math():
    return stack[-1].mode == 'math'


def any_math_frame():
    return any(f.mode == 'math' for f in stack)


body_start = L.read_arg(toks, i_begin_doc + 1)[1]
i = body_start
# also record control sequences of the preamble
for t in toks[:body_start]:
    if t.type == 'cs':
        cs_uses[t.val].append(t.line)

while i < i_end_doc:
    if i in raw_skip:
        i = raw_skip[i]
        continue
    t = toks[i]
    ty = t.type
    top = stack[-1]

    if ty == 'cs':
        cs_uses[t.val].append(t.line)
        cs_modes[t.val].append((t.line, top.mode, any_math_frame()))
        v = t.val
        if v in ('begin', 'end'):
            arg, j, ok, first = L.read_arg(toks, i + 1)
            name = ''.join(x.val for x in arg)
            if not ok or toks[first].type != 'bgroup':
                fail(t.line, '\\%s without a braced environment name' % v)
                i += 1
                continue
            if v == 'begin':
                env_uses[name].append(t.line)
                if name in DISPLAY_ENVS:
                    numbered, al = DISPLAY_ENVS[name]
                    if any_math_frame():
                        fail(t.line, '\\begin{%s} inside math mode (opened at line %d)' % (name, top.line))
                    elif top.kind == 'group':
                        review(t.line, '\\begin{%s} inside a brace group opened at line %d' % (name, top.line))
                    fr = Frame('env', 'math', name, t.line, align=al, numbered=numbered, start=j, display=True)
                    stack.append(fr)
                    open_formula.append({'kind': 'display', 'name': name, 'start': j, 'line': t.line,
                                         'text_ranges': [], 'numbered': numbered, 'labels': []})
                elif name in INNER_MATH_ENVS:
                    if not in_math():
                        fail(t.line, '\\begin{%s} outside math mode' % name)
                    stack.append(Frame('env', 'math', name, t.line, align=True, start=j))
                else:
                    if any_math_frame():
                        fail(t.line, 'text environment \\begin{%s} inside math mode' % name)
                    fr = Frame('env', 'text', name, t.line, align=(name in TEXT_ALIGN_ENVS), start=j)
                    stack.append(fr)
                    if name in LIST_ENVS:
                        item_counts.append([name, t.line, 0])
                    # optional argument bookkeeping
                    opt, j2 = L.read_optarg(toks, j)
                    if name == 'enumerate' or name == 'itemize' or name == 'description':
                        enum_opts.append((name, t.line, L.toks_to_src(opt) if opt is not None else None))
                    if name == 'thebibliography':
                        a2, j3, ok2, f2 = L.read_arg(toks, j)
                        if not ok2 or toks[f2].type != 'bgroup':
                            fail(t.line, 'thebibliography without widest-label argument')
                i = j
                continue
            else:
                # \end
                if top.kind != 'env' or top.name != name:
                    fail(t.line, '\\end{%s} does not match the open %s %r (opened at line %d)'
                         % (name, top.kind, top.name, top.line))
                    # try to recover: pop until matching env
                    k = len(stack) - 1
                    while k > 0 and not (stack[k].kind == 'env' and stack[k].name == name):
                        k -= 1
                    if k > 0:
                        del stack[k:]
                else:
                    if top.display:
                        f = open_formula.pop()
                        f['end'] = i
                        f['endline'] = t.line
                        formulas.append(f)
                    if name in LIST_ENVS:
                        nm, ln, cnt = item_counts.pop()
                        if cnt == 0:
                            fail(ln, 'list environment %s has no \\item / \\bibitem' % nm)
                    stack.pop()
                i = j
                continue

        if v == '[':
            if any_math_frame():
                fail(t.line, '\\[ inside math mode (opened at line %d)' % top.line)
            stack.append(Frame('dmath', 'math', '\\[', t.line, start=i + 1, display=True))
            open_formula.append({'kind': 'display', 'name': '\\[', 'start': i + 1, 'line': t.line,
                                 'text_ranges': [], 'numbered': False, 'labels': []})
            i += 1
            continue
        if v == ']':
            if top.kind != 'dmath':
                fail(t.line, '\\] does not close a \\[ (top frame: %s %r opened at line %d)'
                     % (top.kind, top.name, top.line))
            else:
                stack.pop()
                f = open_formula.pop()
                f['end'] = i
                f['endline'] = t.line
                formulas.append(f)
            i += 1
            continue
        if v == '(':
            if any_math_frame():
                fail(t.line, '\\( inside math mode')
            stack.append(Frame('imath', 'math', '\\(', t.line, start=i + 1))
            open_formula.append({'kind': 'inline', 'name': '\\(', 'start': i + 1, 'line': t.line,
                                 'text_ranges': [], 'numbered': False, 'labels': []})
            i += 1
            continue
        if v == ')':
            if top.kind != 'imath' or top.name != '\\(':
                fail(t.line, '\\) does not close a \\(')
            else:
                stack.pop()
                f = open_formula.pop()
                f['end'] = i
                f['endline'] = t.line
                formulas.append(f)
            i += 1
            continue

        if v == '\\':
            ok_ctx = (top.kind == 'env' and top.align)
            if not ok_ctx:
                bb_line_breaks.append((t.line, top.kind, top.name, top.mode))
            i += 1
            continue

        if v in RAW_ARG_CMDS:
            opt, j = (None, i + 1)
            if v == 'bibitem':
                opt, j = L.read_optarg(toks, i + 1)
            arg, j2, ok, first = L.read_arg(toks, j)
            key = ''.join(x.src() for x in arg)
            if not ok or toks[first].type != 'bgroup':
                fail(t.line, '\\%s without braced argument' % v)
                i += 1
                continue
            if v == 'label':
                # context
                ctx = None
                for fr in reversed(stack):
                    if fr.kind == 'env' and fr.name in DISPLAY_ENVS:
                        ctx = ('display', fr.name, fr.numbered, fr.line)
                        break
                    if fr.kind == 'dmath':
                        ctx = ('display', '\\[', False, fr.line)
                        break
                    if fr.kind == 'env' and fr.name in theorems:
                        ctx = ('theorem', fr.name, True, fr.line)
                        break
                    if fr.kind == 'env' and fr.name in ('enumerate',):
                        ctx = ('item', fr.name, True, fr.line)
                        break
                if ctx is None:
                    ctx = ('section', current_sectioning[0], True, current_sectioning[1])
                if key in labels:
                    label_dups.append((key, labels[key]['line'], t.line))
                    fail(t.line, 'label %r multiply defined (first at line %d)' % (key, labels[key]['line']))
                labels[key] = {'line': t.line, 'ctx': ctx, 'index': i}
                if open_formula:
                    open_formula[-1]['labels'].append(key)
                if ctx[0] == 'display' and not ctx[2]:
                    fail(t.line, '\\label{%s} inside the unnumbered display %s opened at line %d'
                         % (key, ctx[1], ctx[3]))
                if any(f.kind == 'imath' for f in stack):
                    fail(t.line, '\\label{%s} inside inline math' % key)
            elif v in ('ref', 'eqref', 'pageref'):
                refs.append((v, key, t.line, i))
            elif v == 'bibitem':
                if key in bibitems:
                    fail(t.line, '\\bibitem{%s} defined twice' % key)
                bibitems[key] = t.line
                if item_counts and item_counts[-1][0] == 'thebibliography':
                    item_counts[-1][2] += 1
                else:
                    fail(t.line, '\\bibitem outside thebibliography')
            i = j2
            continue

        if v == 'cite':
            opt, j = L.read_optarg(toks, i + 1)
            k = L.skip_spaces(toks, j)
            if k >= N or toks[k].type != 'bgroup':
                fail(t.line, '\\cite without braced key list')
            else:
                e = L.group_end(toks, k)
                keys = ''.join(x.src() for x in toks[k + 1:e])
                for key in keys.split(','):
                    cites.append((key.strip(), t.line))
                raw_skip[k] = e + 1
            i += 1
            continue

        if v == 'item':
            if not item_counts:
                fail(t.line, '\\item outside a list environment')
            else:
                # must be the innermost env frame that is a list
                inner = [f for f in stack if f.kind == 'env'][-1]
                if inner.name not in LIST_ENVS:
                    fail(t.line, '\\item directly inside environment %r' % inner.name)
                item_counts[-1][2] += 1
            if any_math_frame():
                fail(t.line, '\\item inside math mode')
            i += 1
            continue

        if v in ('section', 'subsection', 'subsubsection', 'paragraph'):
            j = i + 1
            if j < N and toks[j].type == 'other' and toks[j].val == '*':
                j += 1
            opt, j = L.read_optarg(toks, j)
            k = L.skip_spaces(toks, j)
            if k >= N or toks[k].type != 'bgroup':
                fail(t.line, '\\%s without braced title' % v)
            else:
                e = L.group_end(toks, k)
                section_titles.append((v, toks[k + 1:e], t.line))
                current_sectioning = (v, t.line)
            if any_math_frame() or len(stack) > 1:
                fail(t.line, '\\%s inside %s %r (opened at line %d)' % (v, top.kind, top.name, top.line))
            i += 1
            continue

        if v in TEXT_ARG_CMDS:
            k = L.skip_spaces(toks, i + 1)
            if k >= N or toks[k].type != 'bgroup':
                review(t.line, '\\%s is not followed by a braced argument' % v)
            else:
                pending_text_arg = True
            i += 1
            continue

        if v in ('left', 'right', 'middle') and not in_math():
            fail(t.line, '\\%s outside math mode' % v)
        if v in ('verb', 'verbatim'):
            fail(t.line, '\\verb is not handled by this checker')
        i += 1
        continue

    if ty == 'bgroup':
        mode = top.mode
        if pending_text_arg:
            mode = 'text'
            if open_formula and top.mode == 'math':
                open_formula[-1]['text_ranges'].append([i, None])
            pending_text_arg = False
            fr = Frame('group', mode, 'textarg', t.line, start=i)
        else:
            fr = Frame('group', mode, '{', t.line, start=i)
        stack.append(fr)
        i += 1
        continue
    if ty == 'egroup':
        if top.kind != 'group':
            fail(t.line, '} closes nothing: the innermost open construct is %s %r opened at line %d'
                 % (top.kind, top.name, top.line))
        else:
            if top.name == 'textarg' and open_formula and open_formula[-1]['text_ranges'] \
                    and open_formula[-1]['text_ranges'][-1][1] is None \
                    and open_formula[-1]['text_ranges'][-1][0] == top.start:
                open_formula[-1]['text_ranges'][-1][1] = i
            stack.pop()
        i += 1
        continue
    if ty == 'math':
        # $$ ?
        if i + 1 < N and toks[i + 1].type == 'math' and toks[i + 1].line == t.line and toks[i + 1].col == t.col + 1:
            fail(t.line, 'plain-TeX $$ display')
        if top.mode == 'text':
            stack.append(Frame('imath', 'math', '$', t.line, start=i + 1))
            open_formula.append({'kind': 'inline', 'name': '$', 'start': i + 1, 'line': t.line,
                                 'text_ranges': [], 'numbered': False, 'labels': []})
        else:
            if top.kind == 'imath' and top.name == '$':
                stack.pop()
                f = open_formula.pop()
                f['end'] = i
                f['endline'] = t.line
                formulas.append(f)
            else:
                fail(t.line, '$ inside %s %r opened at line %d (math shift in math mode)'
                     % (top.kind, top.name, top.line))
        i += 1
        continue
    if ty == 'par':
        if any_math_frame():
            mf = [f for f in stack if f.mode == 'math'][0]
            fail(t.line, 'blank line (\\par) inside math: %s %r opened at line %d' % (mf.kind, mf.name, mf.line))
            # recover from an unclosed inline formula so that later lines are still checked
            if mf.kind == 'imath':
                k = stack.index(mf)
                del stack[k:]
                while open_formula and open_formula[-1]['kind'] == 'inline':
                    open_formula.pop()
        elif top.kind == 'group':
            # a paragraph break inside a brace group: legal for \long arguments only
            review(t.line, 'blank line inside a brace group opened at line %d' % top.line)
        i += 1
        continue
    if ty == 'align':
        if not (top.kind == 'env' and top.align):
            fail(t.line, 'alignment tab & outside an alignment (innermost: %s %r opened at line %d)'
                 % (top.kind, top.name, top.line))
        i += 1
        continue
    if ty == 'param':
        fail(t.line, 'parameter character # in the document body')
        i += 1
        continue
    if ty in ('sup', 'sub'):
        if top.mode != 'math':
            fail(t.line, 'unescaped %s in text mode (col %d): %s' % (t.val, t.col, srcline(t.line)[max(0, t.col - 30):t.col + 20]))
        i += 1
        continue
    if ty == 'other' and top.mode == 'text' and t.val in '<>|"':
        text_specials.append((t.line, t.col, t.val))
    i += 1

for fr in stack[1:]:
    fail(fr.line, 'unclosed %s %r at \\end{document}' % (fr.kind, fr.name))
if pending_text_arg:
    fail(0, 'dangling text-argument command')

n_fail_before = len([f for f in findings if f[0] == 'FAIL'])
n_disp = len([f for f in formulas if f['kind'] == 'display'])
n_inl = len([f for f in formulas if f['kind'] == 'inline'])
print('   formulas found: %d inline, %d display' % (n_inl, n_disp))
print('   environments used:', ', '.join('%s x%d' % (k, len(v)) for k, v in sorted(env_uses.items())))
byname = defaultdict(int)
for f in formulas:
    if f['kind'] == 'display':
        byname[f['name']] += 1
print('   display constructs:', dict(byname))
print('   \\\\ outside alignment environments:', bb_line_breaks if bb_line_breaks else 'none')
print('   characters < > | " in text mode:', text_specials if text_specials else 'none')

# ----------------------------------------------------------------------------------------------
# 3. formula-level checks
# ----------------------------------------------------------------------------------------------
print('== 3. scripts, \\left/\\right, \\bigl/\\bigr, delimiter balance inside formulas')

SIMPLE = {k: v[1] for k, v in newcommands.items() if v[0] == 0}


def expand_simple(tl, depth=0):
    out = []
    for t in tl:
        if t.type == 'cs' and t.val in SIMPLE and depth < 5:
            for b in expand_simple(SIMPLE[t.val], depth + 1):
                out.append(L.Tok(b.type, b.val, t.line, t.col))
        else:
            out.append(t)
    return out


def formula_tokens(f):
    """tokens of the formula with \\text{...} arguments replaced by a single opaque token."""
    tr = sorted((a, b) for a, b in f['text_ranges'] if b is not None)
    out = []
    i = f['start']
    while i < f['end']:
        hit = None
        for a, b in tr:
            if a == i:
                hit = (a, b)
                break
        if hit:
            out.append(L.Tok('textbox', '<text>', toks[i].line, toks[i].col))
            i = hit[1] + 1
            continue
        out.append(toks[i])
        i += 1
    return out


NO_NUCLEUS = {'limits', 'nolimits', 'displaylimits', 'relax', 'nonumber', 'notag'}
ARG_MACROS = {'frac': 2, 'dfrac': 2, 'tfrac': 2, 'binom': 2, 'tbinom': 2, 'dbinom': 2, 'sqrt': 1,
              'overline': 1, 'underline': 1, 'hat': 1, 'bar': 1, 'dot': 1, 'ddot': 1, 'tilde': 1,
              'widehat': 1, 'widetilde': 1, 'vec': 1, 'mathcal': 1, 'mathbb': 1, 'mathrm': 1, 'mathbf': 1,
              'mathit': 1, 'mathsf': 1, 'mathfrak': 1, 'operatorname': 1, 'text': 1, 'textup': 1,
              'stackrel': 2, 'overset': 2, 'underset': 2, 'boldsymbol': 1}
BIG_L = {'bigl': 1, 'Bigl': 2, 'biggl': 3, 'Biggl': 4}
BIG_R = {'bigr': 1, 'Bigr': 2, 'biggr': 3, 'Biggr': 4}
BIG_M = {'bigm': 1, 'Bigm': 2, 'biggm': 3, 'Biggm': 4, 'big': 1, 'Big': 2, 'bigg': 3, 'Bigg': 4}
DELIM_CS = {'{', '}', '|', 'langle', 'rangle', 'lfloor', 'rfloor', 'lceil', 'rceil', 'vert', 'Vert',
            'lvert', 'rvert', 'lVert', 'rVert', 'backslash', 'uparrow', 'downarrow', 'updownarrow',
            'Uparrow', 'Downarrow', 'Updownarrow', 'lbrace', 'rbrace', 'lbrack', 'rbrack'}
DELIM_CH = set('()[]|/.<>')
OPEN_OF = {')': '(', ']': '[', '\\}': '\\{', '\\rfloor': '\\lfloor', '\\rceil': '\\lceil', '\\rangle': '\\langle'}


def is_delim(t):
    return (t.type == 'other' and t.val in DELIM_CH) or (t.type == 'cs' and t.val in DELIM_CS)


def dname(t):
    return ('\\' + t.val) if t.type == 'cs' else t.val


script_issues = 0
fragile_script_args = []


def check_scripts(tl, f):
    """double superscripts / subscripts and missing script arguments, recursively through groups."""
    global script_issues
    n = len(tl)
    i = 0
    has_sup = has_sub = False
    while i < n:
        t = tl[i]
        if t.type == 'space':
            i += 1
            continue
        if t.type == 'other' and t.val == "'":
            j = i
            while j < n and tl[j].type == 'other' and tl[j].val == "'":
                j += 1
            if has_sup:
                fail(t.line, "double superscript: prime after a superscript (col %d)" % t.col)
                script_issues += 1
            has_sup = True
            if j < n and tl[j].type == 'sup':
                # x'^a is legal: the prime macro absorbs the following ^
                k = L.skip_spaces(tl, j + 1)
                if k < n and tl[k].type == 'bgroup':
                    e = L.group_end(tl, k)
                    check_scripts(tl[k + 1:e], f)
                    j = e + 1
                else:
                    j = k + 1
            i = j
            continue
        if t.type in ('sup', 'sub'):
            which = t.type
            k = L.skip_spaces(tl, i + 1)
            if k >= n or tl[k].type in ('egroup', 'sup', 'sub', 'align', 'math', 'par') or \
                    (tl[k].type == 'cs' and tl[k].val in ('\\', 'right', 'bigr', 'Bigr', 'end', ']')):
                fail(t.line, 'script character %s without argument (col %d)' % (t.val, t.col))
                script_issues += 1
                i += 1
                continue
            if which == 'sup':
                if has_sup:
                    fail(t.line, 'double superscript (col %d): %s' % (t.col, srcline(t.line)[max(0, t.col - 25):t.col + 15]))
                    script_issues += 1
                has_sup = True
            else:
                if has_sub:
                    fail(t.line, 'double subscript (col %d): %s' % (t.col, srcline(t.line)[max(0, t.col - 25):t.col + 15]))
                    script_issues += 1
                has_sub = True
            if tl[k].type == 'bgroup':
                e = L.group_end(tl, k)
                check_scripts(tl[k + 1:e], f)
                i = e + 1
            else:
                a = tl[k]
                if a.type == 'cs' and (a.val in ARG_MACROS or a.val in BIG_L or a.val in BIG_R):
                    fragile_script_args.append((a.line, a.col, t.val + '\\' + a.val))
                i = k + 1
            continue
        if t.type == 'bgroup':
            e = L.group_end(tl, i)
            if e is None:
                fail(t.line, 'unbalanced { inside formula')
                return
            check_scripts(tl[i + 1:e], f)
            has_sup = has_sub = False
            i = e + 1
            continue
        if t.type == 'cs' and t.val in NO_NUCLEUS:
            i += 1
            continue
        # any other token starts a new nucleus
        has_sup = has_sub = False
        i += 1


n_left = n_right = 0
big_pairs = []
big_issues = []
paren_issues = []
bar_odd = []
arity_issues = []


def check_delims(tl, f):
    """\\left/\\right nesting (must close in the same group and the same alignment cell),
    \\bigl/\\bigr size pairing, plain bracket balance."""
    global n_left, n_right

    def walk(seq, depth):
        global n_left, n_right
        lr = []
        i = 0
        n = len(seq)
        while i < n:
            t = seq[i]
            if t.type == 'bgroup':
                e = L.group_end(seq, i)
                walk(seq[i + 1:e], depth + 1)
                i = e + 1
                continue
            if t.type == 'cs' and t.val in ('left', 'right', 'middle'):
                k = L.skip_spaces(seq, i + 1)
                if k >= n or not is_delim(seq[k]):
                    fail(t.line, '\\%s is not followed by a delimiter' % t.val)
                if t.val == 'left':
                    n_left += 1
                    lr.append(t)
                elif t.val == 'right':
                    n_right += 1
                    if not lr:
                        fail(t.line, '\\right without \\left in the same group')
                    else:
                        lr.pop()
                else:
                    if not lr:
                        fail(t.line, '\\middle outside \\left...\\right')
            if (t.type == 'align' or (t.type == 'cs' and t.val == '\\')) and lr:
                fail(t.line, '\\left opened at line %d is still open at an alignment/row boundary' % lr[-1].line)
            i += 1
        for t in lr:
            fail(t.line, '\\left without matching \\right in the same group')

    walk(tl, 0)

    # \bigl / \bigr pairing over the whole formula (ignoring groups: these are not syntactic pairs)
    st = []
    n = len(tl)
    for i, t in enumerate(tl):
        if t.type == 'cs' and (t.val in BIG_L or t.val in BIG_R or t.val in BIG_M):
            k = L.skip_spaces(tl, i + 1)
            if k >= n or not is_delim(tl[k]):
                fail(t.line, '\\%s is not followed by a delimiter (col %d)' % (t.val, t.col))
                continue
            d = dname(tl[k])
            if t.val in BIG_L:
                st.append((t, d))
            elif t.val in BIG_R:
                if not st:
                    big_issues.append((t.line, '\\%s%s has no matching opening \\bigl-type delimiter in this formula' % (t.val, d)))
                else:
                    o, od = st.pop()
                    big_pairs.append((o.val, od, t.val, d, o.line))
                    if BIG_L[o.val] != BIG_R[t.val]:
                        big_issues.append((t.line, 'size mismatch: \\%s%s (line %d) closed by \\%s%s' % (o.val, od, o.line, t.val, d)))
                    exp = {'(': ')', '[': ']', '\\{': '\\}', '\\lfloor': '\\rfloor', '\\lceil': '\\rceil',
                           '|': '|', '\\|': '\\|', '\\langle': '\\rangle'}.get(od)
                    if exp != d:
                        big_issues.append((t.line, 'delimiter kinds differ: \\%s%s (line %d) closed by \\%s%s' % (o.val, od, o.line, t.val, d)))
    for o, od in st:
        big_issues.append((o.line, '\\%s%s is never closed by a \\bigr-type delimiter in this formula' % (o.val, od)))

    # plain bracket balance (typographic check), all delimiters whatever their size prefix
    st = []
    for i, t in enumerate(tl):
        d = None
        if t.type == 'other' and t.val in '()[]':
            d = t.val
        elif t.type == 'cs' and t.val in ('{', '}', 'lfloor', 'rfloor', 'lceil', 'rceil', 'langle', 'rangle'):
            d = '\\' + t.val
        if d is None:
            continue
        if d in ('(', '[', '\\{', '\\lfloor', '\\lceil', '\\langle'):
            st.append((d, t))
        else:
            if not st:
                paren_issues.append((t.line, t.col, 'closing %s without opening' % d, f))
            else:
                od, ot = st.pop()
                if OPEN_OF[d] != od:
                    paren_issues.append((t.line, t.col, '%s (line %d col %d) closed by %s' % (od, ot.line, ot.col, d), f))
    for od, ot in st:
        paren_issues.append((ot.line, ot.col, 'opening %s never closed' % od, f))
    nb = sum(1 for t in tl if (t.type == 'other' and t.val == '|'))
    nbb = sum(1 for t in tl if (t.type == 'cs' and t.val == '|'))
    if nb % 2 or nbb % 2:
        bar_odd.append((f['line'], nb, nbb, f))


def check_arity(tl, f):
    n = len(tl)
    for i, t in enumerate(tl):
        if t.type == 'cs' and t.val in ARG_MACROS:
            j = i + 1
            if t.val == 'sqrt':
                opt, j = L.read_optarg(tl, j)
            for a in range(ARG_MACROS[t.val]):
                arg, j, ok, first = L.read_arg(tl, j)
                if not ok or (first < n and tl[first].type in ('sup', 'sub', 'align', 'math')) or \
                        (first < n and tl[first].type == 'cs' and tl[first].val in ('\\', 'right', 'end')):
                    arity_issues.append((t.line, t.col, '\\%s: argument %d missing or malformed' % (t.val, a + 1)))
                    break


for f in formulas:
    tl = formula_tokens(f)
    tlx = expand_simple(tl)
    check_scripts(tlx, f)
    check_delims(tl, f)
    check_arity(tl, f)

print('   %s   double/missing scripts: %d issue(s) in %d formulas (preamble macros expanded)'
      % ('ok  ' if script_issues == 0 else 'FAIL', script_issues, len(formulas)))
print('   script arguments that are macros with arguments (legal only by accident; brace them):',
      fragile_script_args if fragile_script_args else 'none')
print('   \\left count = %d, \\right count = %d' % (n_left, n_right))
from collections import Counter
cnt = Counter((a, b, c, d) for a, b, c, d, _ in big_pairs)
print('   \\bigl-type pairs: %d' % len(big_pairs))
for (a, b, c, d), k in sorted(cnt.items()):
    print('        \\%s%s ... \\%s%s   x%d' % (a, b, c, d, k))
if big_issues:
    for ln, msg in big_issues:
        print('   REVIEW line %d: %s' % (ln, msg))
else:
    print('   ok   every \\bigl-type delimiter is closed by a \\bigr-type delimiter of the same size and kind')
if arity_issues:
    for ln, col, msg in arity_issues:
        print('   FAIL line %d col %d: %s' % (ln, col, msg))
else:
    print('   ok   every \\frac, \\binom, \\sqrt, accent and alphabet command has its arguments')
print('   plain bracket imbalances inside a formula (half-open intervals are legitimate): %d' % len(paren_issues))
for ln, col, msg, f in paren_issues:
    print('   REVIEW line %d col %d: %s   | %s' % (ln, col, msg, srcline(ln)[max(0, col - 40):col + 25]))
print('   formulas with an odd number of | or \\|: %d' % len(bar_odd))
for ln, nb, nbb, f in bar_odd:
    print('   REVIEW formula at line %d: %d bars, %d double bars | %s' % (ln, nb, nbb, L.toks_to_src(toks[f['start']:f['end']])[:110]))

# blank lines / empty displays
empty_disp = [f for f in formulas if f['kind'] == 'display' and not [t for t in toks[f['start']:f['end']] if t.type not in ('space',)]]
print('   ok   no empty display' if not empty_disp else '   FAIL empty displays at lines %s' % [f['line'] for f in empty_disp])

# ----------------------------------------------------------------------------------------------
# 4. labels, refs, cites
# ----------------------------------------------------------------------------------------------
print('== 4. labels, references, citations')
print('   labels: %d, refs: %d (\\ref %d, \\eqref %d), cites: %d keys, bibitems: %d'
      % (len(labels), len(refs), sum(1 for r in refs if r[0] == 'ref'), sum(1 for r in refs if r[0] == 'eqref'),
         len(cites), len(bibitems)))
print('   ok   labels are unique' if not label_dups else '   FAIL duplicate labels: %s' % label_dups)
undefined = [(c, k, ln) for c, k, ln, _ in refs if k not in labels]
print('   ok   every \\ref/\\eqref resolves' if not undefined else '   FAIL undefined references: %s' % undefined)
bad_eq = [(k, ln, labels[k]['ctx']) for c, k, ln, _ in refs if c == 'eqref' and k in labels and labels[k]['ctx'][0] != 'display']
print('   ok   every \\eqref points to a label set in a numbered display' if not bad_eq else '   FAIL \\eqref to non-equation labels: %s' % bad_eq)
bad_ref = [(k, ln) for c, k, ln, _ in refs if c == 'ref' and k in labels and labels[k]['ctx'][0] == 'display']
print('   ok   no \\ref (without parentheses) to an equation label' if not bad_ref else '   REVIEW \\ref to equation labels: %s' % bad_ref)
unnumbered = [(k, v['line'], v['ctx']) for k, v in labels.items() if v['ctx'][0] == 'display' and not v['ctx'][2]]
print('   ok   no label inside an unnumbered display' if not unnumbered else '   FAIL labels in unnumbered displays: %s' % unnumbered)

# the word in front of each \ref must agree with the kind of the target
WORD_FOR = {'theorem': ('Theorem', 'Theorems'), 'lemma': ('Lemma', 'Lemmas'), 'proposition': ('Proposition', 'Propositions'),
            'corollary': ('Corollary', 'Corollaries'), 'conjecture': ('Conjecture', 'Conjectures'),
            'definition': ('Definition', 'Definitions'), 'remark': ('Remark', 'Remarks'), 'example': ('Example', 'Examples'),
            'section': ('Section', 'Sections'), 'subsection': ('Section', 'Sections', 'Subsection')}
mismatch = []
checked = 0
for c, k, ln, idx in refs:
    if c != 'ref' or k not in labels:
        continue
    ctx = labels[k]['ctx']
    kind = ctx[1]
    # find the preceding word: walk back over '~', spaces, 'and', commas and other \ref{..}
    j = idx - 1
    words = []
    guard = 0
    while j > 0 and guard < 60:
        tt = toks[j]
        guard += 1
        if tt.type in ('space', 'active'):
            j -= 1
            continue
        if tt.type == 'letter':
            e = j
            while j >= 0 and toks[j].type == 'letter':
                j -= 1
            w = ''.join(x.val for x in toks[j + 1:e + 1])
            if w in ('and', 'or'):
                continue
            words.append(w)
            break
        if tt.type == 'other' and tt.val in ',':
            j -= 1
            continue
        if tt.type == 'egroup':
            # skip a previous \ref{...}
            d = 0
            while j >= 0:
                if toks[j].type == 'egroup':
                    d += 1
                elif toks[j].type == 'bgroup':
                    d -= 1
                    if d == 0:
                        break
                j -= 1
            j -= 1
            if j >= 0 and toks[j].type == 'cs' and toks[j].val == 'ref':
                j -= 1
                continue
            break
        break
    w = words[0] if words else None
    checked += 1
    if w is None or w not in WORD_FOR.get(kind, ()):
        mismatch.append((ln, k, kind, w))
    # prefix convention
    pref = k.split(':')[0]
    exp_pref = {'theorem': 'thm', 'lemma': 'lem', 'proposition': 'prop', 'corollary': 'cor', 'conjecture': 'conj',
                'definition': 'def', 'remark': 'rem', 'section': 'sec', 'subsection': 'sec'}.get(kind)
    if exp_pref != pref:
        mismatch.append((ln, k, kind, 'label prefix %r' % pref))
print('   %s   word in front of each of the %d \\ref agrees with the kind of the target (Theorem/Lemma/...)'
      % ('ok  ' if not mismatch else 'FAIL', checked))
for m in mismatch:
    print('   REVIEW line %d: \\ref{%s} points to a %s but is preceded by %r' % m)
# label placement: prefix vs context
for k, v in labels.items():
    kind = v['ctx'][1]
    pref = k.split(':')[0]
    exp = {'theorem': 'thm', 'lemma': 'lem', 'proposition': 'prop', 'corollary': 'cor', 'conjecture': 'conj',
           'definition': 'def', 'remark': 'rem', 'section': 'sec', 'subsection': 'sec', 'equation': 'eq', 'align': 'eq'}.get(kind)
    if exp != pref:
        print('   REVIEW label %s (line %d) is set in context %s' % (k, v['line'], v['ctx']))
# label right after the opening of its theorem / section?
late = []
for k, v in labels.items():
    ctx = v['ctx']
    if ctx[0] in ('theorem', 'section') and v['line'] != ctx[3]:
        late.append((k, v['line'], ctx))
print('   ok   every theorem/section label is on the line that opens its environment/section' if not late
      else '   REVIEW labels not on the opening line: %s' % late)
used = set(k for _, k, _, _ in refs)
unused = [(k, v['line']) for k, v in labels.items() if k not in used]
print('   labels never referenced (harmless): %s' % (', '.join('%s@%d' % u for u in unused) if unused else 'none'))
# numbered displays without labels, and labelled rows
nolab = [(f['name'], f['line']) for f in formulas if f['kind'] == 'display' and f['numbered'] and not f['labels']]
print('   numbered displays without a label: %s' % (nolab if nolab else 'none'))
multi = [(f['name'], f['line'], f['labels']) for f in formulas if f['kind'] == 'display' and len(f['labels']) > 1]
for name, ln, labs in multi:
    f = [g for g in formulas if g['line'] == ln and g['kind'] == 'display'][0]
    rows = 1 + sum(1 for t in toks[f['start']:f['end']] if t.type == 'cs' and t.val == '\\')
    print('   display %s at line %d carries %d labels %s on %d rows %s' % (name, ln, len(labs), labs, rows,
          'ok' if (name.startswith('align') and len(labs) <= rows) else 'FAIL'))
    # one label per row?
    row_labels = [0]
    for t in toks[f['start']:f['end']]:
        if t.type == 'cs' and t.val == '\\':
            row_labels.append(0)
        if t.type == 'cs' and t.val == 'label':
            row_labels[-1] += 1
    if max(row_labels) > 1:
        fail(ln, 'two labels in one row of %s' % name)

cited = OrderedDict()
for k, ln in cites:
    cited.setdefault(k, []).append(ln)
missing = [(k, v) for k, v in cited.items() if k not in bibitems]
print('   ok   every \\cite key has a \\bibitem' if not missing else '   FAIL citations without bibitem: %s' % missing)
uncited = [k for k in bibitems if k not in cited]
print('   bibitems never cited: %s' % (uncited if uncited else 'none'))
print('   citation counts:', ', '.join('%s x%d' % (k, len(v)) for k, v in cited.items()))
bk = list(bibitems)
print('   bibitems in alphabetical order of key:', bk == sorted(bk, key=str.lower))

# ----------------------------------------------------------------------------------------------
# 5. theorem environments, enumerate arguments
# ----------------------------------------------------------------------------------------------
print('== 5. theorem-like environments and list arguments')
KNOWN_ENVS = set(DISPLAY_ENVS) | INNER_MATH_ENVS | TEXT_ALIGN_ENVS | {
    'document', 'abstract', 'proof', 'enumerate', 'itemize', 'description', 'thebibliography', 'center',
    'quote', 'quotation', 'figure', 'table', 'flushleft', 'flushright', 'verbatim'}
for env, lines in sorted(env_uses.items()):
    if env in theorems:
        continue
    if env not in KNOWN_ENVS:
        fail(lines[0], 'environment %r is used but neither declared by \\newtheorem nor provided by the loaded packages' % env)
undecl = [e for e in env_uses if e not in theorems and e not in KNOWN_ENVS]
print('   ok   every environment used is declared' if not undecl else '   FAIL undeclared environments: %s' % undecl)
print('   theorem-like environments declared but never used: %s' % ([e for e in theorems if e not in env_uses] or 'none'))
for name, ln, opt in enum_opts:
    if opt is None:
        print('   %s at line %d: no optional argument' % (name, ln))
    else:
        ok = '=' in opt
        print('   %s at line %d: [%s]  -> %s' % (name, ln, opt, 'enumitem key=value syntax, ok' if ok
              else 'FAIL: not key=value (needs enumitem option shortlabels)'))
        if not ok:
            fail(ln, 'enumerate optional argument %r is not enumitem key=value syntax' % opt)

# ----------------------------------------------------------------------------------------------
# 6. control sequences
# ----------------------------------------------------------------------------------------------
print('== 6. control sequences and their provenance')
PROV = {}


def reg(src, names):
    for nm in names.split():
        PROV[nm] = src


reg('LaTeX kernel', 'documentclass usepackage newcommand begin end label ref cite bibitem item emph textup texttt '
    'textbf today date section subsection arabic alph roman '
    'ge le ne neq sum prod int cos sin cosh sinh tanh log max min sup ker det dim infty '
    'alpha beta gamma delta kappa lambda mu nu xi rho sigma tau phi psi omega theta eta '
    'varepsilon varphi vartheta Delta Lambda Omega Phi Psi '
    'sqrt overline hat bar dot mathcal mathrm lfloor rfloor lceil rceil to mapsto setminus subset supset '
    'in notin times cdot oplus cup sim cong equiv approx perp partial emptyset iff longrightarrow '
    'quad qquad S H pi pm cap')
reg('LaTeX kernel (control symbol)', ", \\ { } | ' [ ] _ % & # $")
PROV[' '] = 'LaTeX kernel (control space)'
reg('LaTeX kernel, redefined by amsmath', 'frac bigl bigr Bigl Bigr biggl biggr Biggl Biggr dots colon')
reg('amsmath', 'text eqref binom tbinom dbinom dfrac tfrac operatorname DeclareMathOperator')
reg('amsfonts (loaded by amsart and amssymb)', 'mathbb')
reg('amssymb', 'nmid')
reg('hyperref', 'texorpdfstring')          # not used by the paper; needed for the patched copy of S8-latex_fixes.py
reg('LaTeX kernel', 'allowbreak phantom')    # idem
reg('amsart class (amsthm code built in)', 'newtheorem theoremstyle title author maketitle')
for k in newcommands:
    PROV[k] = 'preamble \\newcommand (line %d)' % newcommands[k][2]
for k in mathops:
    PROV[k] = 'preamble \\DeclareMathOperator (line %d)' % mathops[k][1]

# names that the loaded class/packages (or the kernel) already define: a \newcommand or
# \DeclareMathOperator of one of these would stop with "Command ... already defined".
PREDEFINED = set('''
AA AE DH DJ IJ L NG O OE P S SS TH aa ae dh dj i ij j l ng o oe ss th H b c d k r t u v
Re Im Pr arg deg exp gcd hom inf lg lim liminf limsup ln sec csc cot coth tan arccos arcsin arctan
injlim projlim varinjlim varprojlim varliminf varlimsup mod bmod pmod pod
aleph hbar imath jmath ell wp top bot angle forall exists neg flat natural sharp
C G U T sp sb
'''.split()) | set(k for k, v in PROV.items() if 'preamble' not in v)
clash = [k for k in list(newcommands) + list(mathops) if k in PREDEFINED]
print('   ok   no preamble definition clashes with a command of the kernel/class/packages listed in this script'
      if not clash else '   FAIL clashes: %s' % clash)
unknown = sorted(k for k in cs_uses if k not in PROV)
print('   distinct control sequences used: %d' % len(cs_uses))
if unknown:
    for k in unknown:
        print('   FAIL unknown control sequence \\%s (lines %s)' % (k, cs_uses[k][:8]))
        fail(cs_uses[k][0], 'control sequence \\%s is not defined by the class, the loaded packages or the preamble' % k)
else:
    print('   ok   every control sequence is accounted for')
bysrc = defaultdict(list)
for k in sorted(cs_uses, key=lambda s: s.lower()):
    bysrc[PROV.get(k, 'UNKNOWN')].append('\\%s(%d)' % (k if k != ' ' else '<space>', len(cs_uses[k])))
for src in sorted(bysrc):
    print('   [%s]' % src)
    line = '      '
    for item in bysrc[src]:
        if len(line) + len(item) > 112:
            print(line)
            line = '      '
        line += item + ' '
    print(line)
defined_unused = [k for k in list(newcommands) + list(mathops) if len(cs_uses.get(k, [])) <= 1]
print('   preamble macros defined but never used in the body: %s' % (['\\' + k for k in defined_unused] or 'none'))
pk_used = {
    'mathtools': [k for k in cs_uses if k in ('coloneqq', 'mathclap', 'DeclarePairedDelimiter', 'shortintertext',
                                              'prescript', 'mathrlap', 'mathllap', 'vcentcolon', 'cramped', 'smashoperator')],
    'booktabs': [k for k in cs_uses if k in ('toprule', 'midrule', 'bottomrule', 'cmidrule', 'addlinespace')],
}
for p, u in pk_used.items():
    print('   package %s: commands used = %s' % (p, u if u else 'none (package loaded but unused; harmless)'))

# ----------------------------------------------------------------------------------------------
# 7. text-mode problems, comments, section titles
# ----------------------------------------------------------------------------------------------
print('== 7. text-mode characters, comments, section titles')
nonascii = [(ln + 1, c) for ln, l in enumerate(SRC) for c in l if ord(c) > 126 or (ord(c) < 32 and c != '\t')]
print('   ok   the file is pure 7-bit ASCII (no non-ASCII character, no control character)' if not nonascii
      else '   non-ASCII characters: %s' % nonascii)
mid = [(ln, col, txt) for ln, col, txt, whole in comments if not whole]
print('   comments: %d, of which %d start in mid-line:' % (len(comments), len(mid)))
for ln, col, txt in mid:
    print('      line %d col %d: %s' % (ln, col, txt[:70]))
# unescaped specials: all were tested by the state machine; list escaped ones for the record
esc = defaultdict(list)
for t in toks[body_start:i_end_doc]:
    if t.type == 'cs' and t.val in ('_', '%', '&', '#', '$'):
        esc[t.val].append(t.line)
print('   escaped specials in the body:', dict(esc) if esc else 'none')
tt = []
for i, t in enumerate(toks):
    if t.type == 'cs' and t.val == 'texttt':
        arg, j, ok, first = L.read_arg(toks, i + 1)
        s = L.toks_to_src(arg)
        tt.append((t.line, s, any(x.type == 'sub' for x in arg)))
for ln, s, bad in tt:
    print('   \\texttt at line %d: {%s}  -> %s' % (ln, s, 'FAIL: bare underscore' if bad else 'underscores escaped, ok'))
    if bad:
        fail(ln, 'bare underscore inside \\texttt')
for lvl, tl, ln in section_titles:
    has_math = any(t.type == 'math' for t in tl)
    has_cs = sorted(set(t.val for t in tl if t.type == 'cs'))
    if has_math or has_cs:
        print('   %s title at line %d contains %s%s: {%s}' % (lvl, ln, 'math ' if has_math else '',
              ('commands ' + str(has_cs)) if has_cs else '', L.toks_to_src(tl)))
print('   sectioning commands: %d sections, %d subsections' % (
    sum(1 for s in section_titles if s[0] == 'section'), sum(1 for s in section_titles if s[0] == 'subsection')))

# quotes
dq = [(ln + 1) for ln, l in enumerate(SRC) if '"' in l.split('%')[0]]
print('   straight double quotes outside comments: lines %s' % (dq if dq else 'none'))

# ----------------------------------------------------------------------------------------------
# 8. is every control sequence used in a mode in which it is legal?
# ----------------------------------------------------------------------------------------------
print('== 8. math-only commands in text mode, text-only commands in math mode')
MATH_ONLY = set("""ge le ne neq sum prod int cos sin cosh sinh tanh log max min sup ker det dim infty
alpha beta gamma delta kappa lambda mu nu xi rho sigma tau phi psi omega theta eta pi varepsilon varphi vartheta
Delta Lambda Omega Phi Psi sqrt overline hat bar dot mathcal mathrm mathbb lfloor rfloor lceil rceil to mapsto
setminus subset supset in notin times cdot oplus cup cap sim cong equiv approx perp partial emptyset iff
longrightarrow frac dfrac tfrac binom tbinom dbinom bigl bigr Bigl Bigr biggl biggr Biggl Biggr colon
operatorname nmid pm | left right""".split()) | set(newcommands) | set(mathops)
TEXT_ONLY = set("' H item section subsection maketitle bibitem today".split())
PREAMBLE_ONLY = set('documentclass usepackage DeclareMathOperator newtheorem theoremstyle'.split())
bad_mode = []
for name, uses in cs_modes.items():
    for ln, mode, anym in uses:
        if name in MATH_ONLY and mode != 'math':
            bad_mode.append((ln, name, 'math-only command used in text mode'))
        if name in TEXT_ONLY and anym:
            bad_mode.append((ln, name, 'text-only command used inside math'))
        if name in PREAMBLE_ONLY:
            bad_mode.append((ln, name, 'preamble-only command used in the document body'))
if bad_mode:
    for ln, name, msg in sorted(bad_mode):
        print('   FAIL line %d: \\%s: %s | %s' % (ln, name, msg, srcline(ln)[:90]))
        fail(ln, '\\%s: %s' % (name, msg))
else:
    print('   ok   all %d uses of math-only commands are in math mode; no text-only command in math; '
          'no preamble-only command in the body' % sum(len(v) for k, v in cs_modes.items() if k in MATH_ONLY))
unclassified = sorted(k for k in cs_modes if k not in MATH_ONLY and k not in TEXT_ONLY and k not in PREAMBLE_ONLY)
print('   commands legal in both modes or handled structurally:', ' '.join('\\' + (k if k != ' ' else '<space>') for k in unclassified))

# ----------------------------------------------------------------------------------------------
# 9. optional-argument traps and other structural details
# ----------------------------------------------------------------------------------------------
print('== 9. optional-argument traps, proofs ending with a display, lists inside theorems')
traps = []
opt_args = []
for i in range(body_start, i_end_doc):
    t = toks[i]
    if t.type != 'cs':
        continue
    if t.val in ('item', '\\', 'sqrt', 'linebreak', 'pagebreak', 'newline', 'nolinebreak'):
        k = L.skip_spaces(toks, i + 1) if t.val != '\\' else i + 1
        # TeX skips spaces after a control word; after \\ LaTeX's \@ifnextchar also skips spaces
        k = L.skip_spaces(toks, i + 1)
        if k < N and toks[k].type == 'other' and toks[k].val in '[*':
            traps.append((t.line, '\\%s is followed by %s' % (t.val, toks[k].val)))
    if t.val == 'begin':
        arg, j, ok, first = L.read_arg(toks, i + 1)
        name = ''.join(x.val for x in arg)
        if name in theorems or name in ('proof', 'abstract'):
            opt, j2 = L.read_optarg(toks, j)
            k = L.skip_spaces(toks, j)
            if opt is not None:
                opt_args.append((t.line, name, L.toks_to_src(opt)))
            elif k < N and toks[k].type == 'other' and toks[k].val == '[':
                traps.append((t.line, '\\begin{%s} is followed by an unterminated [' % name))
        if name in DISPLAY_ENVS:
            k = L.skip_spaces(toks, j)
            if k < N and toks[k].type == 'other' and toks[k].val == '[':
                traps.append((t.line, 'display %s starts with [' % name))
if traps:
    for ln, msg in traps:
        print('   REVIEW line %d: %s' % (ln, msg))
        review(ln, msg)
else:
    print('   ok   no \\item, \\\\, \\sqrt or display environment is followed by an unintended [ or *')
print('   optional arguments of theorem-like environments (%d):' % len(opt_args))
for ln, name, o in opt_args:
    flag = '' if (']' not in o) else '   <-- contains ]'
    print('      line %4d %-12s [%s]%s' % (ln, name, o, flag))

# proofs that end with a display (the QED box would be set on a line of its own)
qed = []
depth_proof = []
for i in range(body_start, i_end_doc):
    t = toks[i]
    if t.type == 'cs' and t.val == 'end':
        arg, j, ok, first = L.read_arg(toks, i + 1)
        if ''.join(x.val for x in arg) == 'proof':
            k = i - 1
            while k > 0 and toks[k].type in ('space', 'par'):
                k -= 1
            prev = toks[k]
            if prev.type == 'cs' and prev.val == ']':
                qed.append(t.line)
            if prev.type == 'egroup':
                b = k
                while b > 0 and toks[b].type != 'bgroup':
                    b -= 1
                nm = ''.join(x.val for x in toks[b + 1:k])
                if b > 0 and toks[b - 1].type == 'cs' and toks[b - 1].val == 'end' and (nm in DISPLAY_ENVS or nm in LIST_ENVS):
                    qed.append(t.line)
print('   ok   no proof ends with a display or a list (no \\qedhere needed)' if not qed
      else '   REVIEW proofs ending with a display/list at lines %s' % qed)

# list directly after a theorem head
runin = []
for i in range(body_start, i_end_doc):
    t = toks[i]
    if t.type == 'cs' and t.val == 'begin':
        arg, j, ok, first = L.read_arg(toks, i + 1)
        name = ''.join(x.val for x in arg)
        if name in theorems or name == 'proof':
            opt, j2 = L.read_optarg(toks, j)
            k = j2
            while k < N:
                tk = toks[k]
                if tk.type in ('space', 'par'):
                    k += 1
                    continue
                if tk.type == 'cs' and tk.val == 'label':
                    k = L.read_arg(toks, k + 1)[1]
                    continue
                break
            if toks[k].type == 'cs' and toks[k].val == 'begin':
                nm = ''.join(x.val for x in L.read_arg(toks, k + 1)[0])
                runin.append((t.line, name, nm))
print('   theorem-like environments whose body starts with another environment: %s' % (runin if runin else 'none'))

# ----------------------------------------------------------------------------------------------
# 10. typographic details (not compile errors)
# ----------------------------------------------------------------------------------------------
print('== 10. typographic details')
FUNCS = ['arccosh', 'cosh', 'sinh', 'tanh', 'coth', 'cos', 'sin', 'tan', 'log', 'exp', 'max', 'min', 'rank',
         'ker', 'dim', 'det', 'ind', 'lim', 'sup', 'inf', 'arg', 'deg', 'mod', 'Re', 'Im']
runs = []
for f in formulas:
    tl = formula_tokens(f)
    k = 0
    skip_until = -1
    while k < len(tl):
        t = tl[k]
        if t.type == 'cs' and t.val in ('operatorname', 'mathrm', 'label', 'eqref', 'ref'):
            a, j, ok, first = L.read_arg(tl, k + 1)
            k = j
            continue
        if t.type == 'letter':
            e = k
            while e + 1 < len(tl) and tl[e + 1].type == 'letter' and tl[e + 1].line == tl[e].line and tl[e + 1].col == tl[e].col + 1:
                e += 1
            w = ''.join(x.val for x in tl[k:e + 1])
            for fn in FUNCS:
                if fn in w:
                    runs.append((t.line, w, fn))
                    break
            k = e + 1
            continue
        k += 1
print('   function names typed as italic letters in math: %s' % (runs if runs else 'none'))

# words in text mode: duplicated words, ties before \ref and \cite
words = []     # (word, line)
i = body_start
tstack = []
# simple pass: use the formula ranges to skip math
math_ranges = sorted((f['start'], f['end']) for f in formulas)
in_math_idx = set()
for a, b in math_ranges:
    in_math_idx.update(range(a - 1, b + 1))
text_ranges_idx = set()
for f in formulas:
    for a, b in f['text_ranges']:
        if b is not None:
            text_ranges_idx.update(range(a, b + 1))
prev_word = None
dups = []
k = body_start
while k < i_end_doc:
    t = toks[k]
    if (k in in_math_idx and k not in text_ranges_idx):
        prev_word = None
        k += 1
        continue
    if t.type == 'letter':
        e = k
        while e + 1 < i_end_doc and toks[e + 1].type == 'letter' and toks[e + 1].line == toks[e].line and toks[e + 1].col == toks[e].col + 1:
            e += 1
        w = ''.join(x.val for x in toks[k:e + 1])
        if prev_word is not None and prev_word.lower() == w.lower():
            dups.append((t.line, w))
        prev_word = w
        k = e + 1
        continue
    if t.type in ('space',):
        k += 1
        continue
    prev_word = None
    k += 1
print('   duplicated consecutive words in text: %s' % (dups if dups else 'none'))

noties = []
for c, key, ln, idx in refs:
    p = toks[idx - 1]
    if p.type == 'space':
        q = toks[idx - 2]
        noties.append((ln, c, key, q.src()))
print('   \\ref/\\eqref preceded by an ordinary space instead of a tie (line-break risk only): %d' % len(noties))
for ln, c, key, q in noties:
    print('      line %d: \\%s{%s} after %r' % (ln, c, key, q))
cite_noties = []
for i in range(body_start, i_end_doc):
    t = toks[i]
    if t.type == 'cs' and t.val == 'cite' and toks[i - 1].type == 'space':
        cite_noties.append(t.line)
print('   \\cite preceded by an ordinary space: lines %s' % (cite_noties if cite_noties else 'none'))

# quotes in text: `` and '' balance
opens = sum(l.split('%')[0].count('``') for l in SRC)
closes = 0
for f_ln, l in enumerate(SRC):
    pass
tq_open = tq_close = 0
k = body_start
while k < i_end_doc - 1:
    t = toks[k]
    if k in in_math_idx and k not in text_ranges_idx:
        k += 1
        continue
    if t.type == 'other' and t.val == '`' and toks[k + 1].type == 'other' and toks[k + 1].val == '`':
        tq_open += 1
        k += 2
        continue
    if t.type == 'other' and t.val == "'" and toks[k + 1].type == 'other' and toks[k + 1].val == "'":
        tq_close += 1
        k += 2
        continue
    k += 1
print('   text-mode quotes: %d opening ``, %d closing \'\'  -> %s' % (tq_open, tq_close, 'balanced' if tq_open == tq_close else 'UNBALANCED'))
three = [ln + 1 for ln, l in enumerate(SRC) if '...' in l.split('%')[0]]
print('   literal "..." in the source (should be \\dots): %s' % (three if three else 'none'))
hyph = [ln + 1 for ln, l in enumerate(SRC) if ' - ' in l.split('%')[0]]
print('   " - " (hyphen used as dash) in the source: %s' % (hyph if hyph else 'none'))

# ----------------------------------------------------------------------------------------------
# 11. displays: unsized delimiters around tall material, final punctuation
# ----------------------------------------------------------------------------------------------
print('== 11. displays: delimiter sizes and final punctuation (typographic)')
TALL = {'frac', 'dfrac', 'sum', 'prod', 'int', 'binom', 'dbinom'}
small = []
for f in formulas:
    if f['kind'] != 'display':
        continue
    tl = formula_tokens(f)
    st = []
    for k, t in enumerate(tl):
        if t.type == 'other' and t.val in '([':
            prev = tl[k - 1] if k > 0 else None
            sized = prev is not None and prev.type == 'cs' and (prev.val in BIG_L or prev.val in BIG_R or prev.val in ('left', 'right'))
            st.append([t, sized, False, 0])
        elif t.type == 'other' and t.val in ')]':
            if st:
                o, sized, tall, _ = st.pop()
                if tall and not sized:
                    small.append((o.line, o.col, srcline(o.line)[max(0, o.col - 12):o.col + 48]))
        elif t.type == 'cs' and t.val in TALL:
            # only material at brace depth 0 relative to the delimiter counts; a rough depth test
            for e in st:
                e[2] = True
        elif t.type == 'bgroup':
            pass
# the rough test above marks delimiters that enclose tall material even inside sub/superscripts and
# fraction arguments; refine: recompute with brace depth
small = []
for f in formulas:
    if f['kind'] != 'display':
        continue
    tl = formula_tokens(f)
    st = []
    depth = 0
    for k, t in enumerate(tl):
        if t.type == 'bgroup':
            depth += 1
        elif t.type == 'egroup':
            depth -= 1
        elif t.type == 'other' and t.val in '([':
            prev = tl[k - 1] if k > 0 else None
            sized = prev is not None and prev.type == 'cs' and (prev.val in BIG_L or prev.val in BIG_R or prev.val in ('left', 'right'))
            st.append([t, sized, False, depth])
        elif t.type == 'other' and t.val in ')]':
            if st and st[-1][3] == depth:
                o, sized, tall, d0 = st.pop()
                if tall and not sized:
                    small.append((o.line, o.col, srcline(o.line)[max(0, o.col - 12):o.col + 48]))
        elif t.type == 'cs' and t.val in TALL:
            for e in st:
                if e[3] == depth:
                    e[2] = True
print('   plain ( or [ enclosing a display-size fraction, sum or integral: %s' % (small if small else 'none'))
endp = []
for f in formulas:
    if f['kind'] != 'display':
        continue
    k = f['end'] - 1
    while k > f['start'] and (toks[k].type in ('space', 'par') or toks[k].type == 'egroup'
                              or (toks[k].type == 'cs' and toks[k].val in ('end',))
                              or (toks[k].type == 'letter' and toks[k - 1].type in ('letter', 'bgroup') and False)):
        k -= 1
    # skip a trailing \end{split}-like or \label{...}
    last = toks[k]
    # what follows the display
    j = f['end'] + 1
    if toks[f['end']].type == 'cs' and toks[f['end']].val == 'end':
        j = L.read_arg(toks, f['end'] + 1)[1]
    nxt = []
    while j < N and len(nxt) < 1:
        if toks[j].type in ('space',):
            j += 1
            continue
        nxt.append(toks[j])
        j += 1
    lastsrc = last.src()
    nsrc = nxt[0].src() if nxt else ''
    npar = nxt and nxt[0].type == 'par'
    endp.append((f['line'], f['endline'], lastsrc, 'PAR' if npar else nsrc))
nopunct = [(a, b, l, n) for a, b, l, n in endp if l not in ('.', ',', ';', ':')]
print('   displays not ending with punctuation (last token, what follows):')
for a, b, l, n in nopunct:
    print('      lines %d-%d: last token %r, followed by %r' % (a, b, l, n))
if not nopunct:
    print('      none')
ends_period_then_lower = [(a, b, n) for a, b, l, n in endp if l == '.' and n not in ('PAR',) and n[:1].islower()]
print('   displays ending with a period but followed by a lower-case word: %s' % (ends_period_then_lower or 'none'))
ends_comma_then_par = [(a, b) for a, b, l, n in endp if l == ',' and n == 'PAR']
print('   displays ending with a comma but followed by a paragraph break: %s' % (ends_comma_then_par or 'none'))

# ----------------------------------------------------------------------------------------------
# summary
# ----------------------------------------------------------------------------------------------
print('== SUMMARY')
nf = [f for f in findings if f[0] == 'FAIL']
nr = [f for f in findings if f[0] == 'REVIEW']
print('   FAIL findings: %d ; REVIEW items: %d' % (len(nf), len(nr)))
for sev, ln, msg in findings:
    print('   %s line %s: %s' % (sev, ln, msg))
