#!/usr/bin/env python3
"""S8-latex_lib.py -- a small TeX tokenizer used by the S8-latex static checks.

Referee S8-latex (LaTeX checker).  No TeX engine is installed on this machine, so the paper is checked
statically.  This module reproduces TeX's *tokenisation* rules for the default LaTeX category codes
(TeXbook ch. 8): states N (new line) / M (mid line) / S (skipping blanks), comments, control words and
control symbols, the blank-line => \\par rule.  It does NOT expand macros.

Paths are computed from __file__ (no absolute path, no user name).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, '..', '..'))
PAPER = os.path.join(REPO, 'paper', 'main.tex')


def read_paper(path=None):
    with open(path or PAPER, 'rb') as fh:
        raw = fh.read()
    return raw


class Tok(object):
    """type in {cs, bgroup, egroup, math, align, param, sup, sub, active, letter, other, space, par}."""
    __slots__ = ('type', 'val', 'line', 'col')

    def __init__(self, type_, val, line, col):
        self.type = type_
        self.val = val
        self.line = line
        self.col = col

    def __repr__(self):
        return 'Tok(%s,%r,%d:%d)' % (self.type, self.val, self.line, self.col)

    def src(self):
        if self.type == 'cs':
            return '\\' + self.val
        if self.type == 'par':
            return '\\par '
        return self.val


LETTERS = set('abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ')


def tokenize(text):
    """Return (tokens, comments).  comments = list of (line, col, text, whole_line_is_comment)."""
    toks = []
    comments = []
    lines = text.split('\n')
    # a final newline produces a last empty string; TeX does not see a line there
    if lines and lines[-1] == '':
        lines = lines[:-1]
    for ln0, line in enumerate(lines):
        ln = ln0 + 1
        line = line.rstrip(' \t\r')          # TeX removes trailing spaces, then appends the end-of-line char
        state = 'N'
        i = 0
        n = len(line)
        eol_done = False
        while i < n:
            ch = line[i]
            if ch == '\\':
                if i + 1 >= n:
                    # backslash at end of line: control symbol "\^^M" = control space in LaTeX
                    toks.append(Tok('cs', ' ', ln, i + 1))
                    state = 'S'
                    i += 1
                    eol_done = True
                    break
                j = i + 1
                if line[j] in LETTERS:
                    while j < n and line[j] in LETTERS:
                        j += 1
                    toks.append(Tok('cs', line[i + 1:j], ln, i + 1))
                    state = 'S'
                    i = j
                else:
                    toks.append(Tok('cs', line[j], ln, i + 1))
                    state = 'S' if line[j] == ' ' else 'M'
                    i = j + 1
                continue
            if ch == '%':
                comments.append((ln, i + 1, line[i:], line[:i].strip() == ''))
                eol_done = True               # the comment swallows the end-of-line character
                break
            if ch in ' \t':
                if state == 'M':
                    toks.append(Tok('space', ' ', ln, i + 1))
                    state = 'S'
                i += 1
                continue
            if ch == '{':
                toks.append(Tok('bgroup', ch, ln, i + 1))
            elif ch == '}':
                toks.append(Tok('egroup', ch, ln, i + 1))
            elif ch == '$':
                toks.append(Tok('math', ch, ln, i + 1))
            elif ch == '&':
                toks.append(Tok('align', ch, ln, i + 1))
            elif ch == '#':
                toks.append(Tok('param', ch, ln, i + 1))
            elif ch == '^':
                toks.append(Tok('sup', ch, ln, i + 1))
            elif ch == '_':
                toks.append(Tok('sub', ch, ln, i + 1))
            elif ch == '~':
                toks.append(Tok('active', ch, ln, i + 1))
            elif ch in LETTERS:
                toks.append(Tok('letter', ch, ln, i + 1))
            else:
                toks.append(Tok('other', ch, ln, i + 1))
            state = 'M'
            i += 1
        if not eol_done:
            if state == 'N':
                toks.append(Tok('par', '', ln, n + 1))
            elif state == 'M':
                toks.append(Tok('space', '\n', ln, n + 1))
            # state S: the end of line is skipped
    return toks, comments


def group_end(toks, i):
    """toks[i] is a bgroup; return index of the matching egroup (or None)."""
    depth = 0
    for j in range(i, len(toks)):
        t = toks[j]
        if t.type == 'bgroup':
            depth += 1
        elif t.type == 'egroup':
            depth -= 1
            if depth == 0:
                return j
    return None


def skip_spaces(toks, i):
    while i < len(toks) and toks[i].type == 'space':
        i += 1
    return i


def read_arg(toks, i):
    """Read one undelimited macro argument starting at index i (spaces skipped).
    Returns (list_of_tokens_of_the_argument_without_outer_braces, next_index, ok_flag, first_index)."""
    i = skip_spaces(toks, i)
    if i >= len(toks):
        return [], i, False, i
    t = toks[i]
    if t.type == 'bgroup':
        j = group_end(toks, i)
        if j is None:
            return [], len(toks), False, i
        return toks[i + 1:j], j + 1, True, i
    if t.type in ('egroup', 'par'):
        return [], i, False, i
    return [t], i + 1, True, i


def read_optarg(toks, i):
    """If the next non-space token is '[', read up to the matching ']' at brace level 0.
    Returns (tokens or None, next_index)."""
    k = skip_spaces(toks, i)
    if k < len(toks) and toks[k].type == 'other' and toks[k].val == '[':
        depth = 0
        j = k + 1
        while j < len(toks):
            t = toks[j]
            if t.type == 'bgroup':
                depth += 1
            elif t.type == 'egroup':
                depth -= 1
                if depth < 0:
                    return None, i
            elif t.type == 'other' and t.val == ']' and depth == 0:
                return toks[k + 1:j], j + 1
            elif t.type == 'par':
                return None, i
            j += 1
        return None, i
    return None, i


def toks_to_src(toks):
    out = []
    for k, t in enumerate(toks):
        s = t.src()
        out.append(s)
        if t.type == 'cs' and t.val and t.val[0] in LETTERS:
            # keep a separating space if the next token is a letter
            if k + 1 < len(toks) and toks[k + 1].type == 'letter':
                out.append(' ')
    return ''.join(out)


def load_tokens(path=None):
    raw = read_paper(path)
    text = raw.decode('utf-8')
    toks, comments = tokenize(text)
    return raw, text, toks, comments


if __name__ == '__main__':
    raw, text, toks, comments = load_tokens()
    print('bytes', len(raw), 'lines', text.count('\n'), 'tokens', len(toks), 'comments', len(comments))
    sys.exit(0)
