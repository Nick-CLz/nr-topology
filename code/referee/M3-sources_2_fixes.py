#!/usr/bin/env python3
"""M3-sources, part 2: the replacement texts of the report referee/M3-sources.md as exact (old, new) pairs, and a test of them.

    python3 M3-sources_2_fixes.py [FILE.tex]          # test the pairs against FILE.tex (default: paper/main.tex of this repository)
    python3 M3-sources_2_fixes.py [FILE.tex] --show   # print the pairs as well

The pairs refer to the new version of paper/main.tex (the one with Theorem thm:limits).  Nothing is written: the pairs are applied
to a copy in memory only.  Tested: every old text occurs exactly once; braces, dollar signs and environments stay balanced; every
label and every key that is used is defined.  No replacement alters a statement or a proof."""
import os, re, sys

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(os.path.dirname(here))
args = [a for a in sys.argv[1:] if not a.startswith('--')]
TEX = args[0] if args else os.path.join(root, 'paper', 'main.tex')

FIX = [
# ---- issue 1: Theorem thm:fourier for negative H and integer exponents
('1a', r"Theorem~\ref{thm:fourier} for real exponents and for negative $H$ (for integer exponents and $H\ge0$ the argument of~\cite{Sniper} also uses only the Fourier coefficients of orders up to $n-1$);",
       r"Theorem~\ref{thm:fourier} for real exponents (for integer exponents the argument of~\cite{Sniper} also uses only the Fourier coefficients of orders up to $n-1$, and the hypotheses of one of these notes admit, although negative shifts are not mentioned there, every common shift $H\ge-1$ for which all summands are nonnegative on the circle);"),
('1b', r"Theorem~\ref{thm:topology}, except for the statements on $H=0$ just mentioned;",
       r"Theorem~\ref{thm:topology}, except for the statements on $H=0$ just mentioned and for the estimates of~\cite{Shmalo} and~\cite{Sniper} described after that theorem;"),
# ---- issue 2: Theorem thm:main in the notes of 12 December
('2a', r"The notes~\cite{Sniper} of 12 December contain a proof for $n\ge3$ distinct points and all $H\ge0$.",
       r"The notes~\cite{Sniper}, dated 12 December, contain a proof for all $H\ge0$; one of them allows repeated points, and also weights and different shifts under a condition on pairs of points which holds for equal weights and equal shifts, and another one shows that nonintegral exponents cannot occur. By their own account these two notes have not been reviewed independently."),
('2b', r"(for $H=0$ it was proved before by Hornung; for distinct points see also~\cite{Sniper})",
       r"(for $H=0$ it was proved before by Hornung; see also the notes~\cite{Sniper})"),
('2c', r"\begin{theorem}[Khandhawit and Nikolov~\cite{KN}; for $n\ge3$ distinct points also~\cite{Sniper}; the first statement for $H=0$ also in \cite{Hornung,AFTD,Ledger}]",
       r"\begin{theorem}[Khandhawit and Nikolov~\cite{KN}; see also~\cite{Sniper}; the first statement for $H=0$ also in \cite{Hornung,AFTD}, for distinct points in~\cite{Ledger}]"),
('2d', r"""the most general of these results in the plane, for the sums $\sum_j(H+|z-x_j|^2)^{p}$ with $H\ge0$ and real $p$,
is due to Khandhawit and Nikolov.""",
       r"""a proof for all the sums $\sum_j(H+|z-x_j|^2)^{p}$ with $H\ge0$ and real $p$
is due to Khandhawit and Nikolov."""),
# ---- issue 3: how the paper was produced
('3a', r"Theorem~\ref{thm:topneg} was added on 27 December by the run that wrote the paper, and was then examined by a further run.",
       r"Theorem~\ref{thm:topneg} was added on 27 December by the run that wrote the paper."),
('3b', r"After that the whole paper was read by thirteen runs that acted as referees: they checked the proofs line by line, repeated the computation of Section~\ref{sec:toeplitz} with programs of their own, searched for counterexamples and compared the credits with the sources. They found no error in a proof; their corrections concern wording, omitted justifications and credits, and have been made.",
       r"After that thirteen runs acted as referees of the paper. Eight of them checked one part each line by line (one of these parts was Theorem~\ref{thm:topneg} with its proof); of the others two searched for counterexamples, one examined the logical structure, one read the whole paper, and one compared the credits with the sources. Three of the thirteen repeated the computation of Section~\ref{sec:toeplitz} with programs of their own. They found no error in a proof; their corrections concern wording, omitted justifications, the description of that computation, and credits, and have been made."),
# ---- issue 4: cosine sums of powers
('4', r"(who write $p$ for $m$); they prove it by Fourier analysis.",
      r"(who write $p$ for $m$); they prove it by Fourier analysis. For exponents $j\ge2$ it is also proved in~\cite{Sniper} and~\cite{Ledger}, by Fourier analysis and a finite computation."),
# ---- issue 5: Poisson summation in Hornung's proof
('5', r"where the same two tools are applied to the cosine sums of the powers $(m^2-k^2)^\ell$.",
      r"where the same two tools are applied to the cosine sums of the powers $(m^2-k^2)^\ell$. Hornung~\cite{Hornung} also uses Poisson summation to prove that cosine sums are nonnegative, for $n\ge31$."),
# ---- issue 6: the case n = 3 in the note of 5 December
('6', r"Since $\pm\frac1{\sqrt3}(1,1,1)$ are critical points, there are no others; they correspond to the two labelled equilateral triangles.",
      r"Since $\pm\frac1{\sqrt3}(1,1,1)$ are critical points, there are no others; they correspond to the two labelled equilateral triangles. (For $H=0$ the relation between $|x_j|^2$ and $\mathsf n_j^2$ is contained in~\cite{Stopped}, where the equality of the $|x_j|$ is deduced from it by an elementary monotonicity argument.)"),
# ---- issue 7: what was read of the Lean development
('7', r"As far as we can tell from the Lean source, that proof also rests on squares",
      r"As far as we can tell from summaries of the Lean source, that proof also rests on squares"),
# ---- issue 8: undefined "the rigidity theorem", "the theorem"
('8a', r"By part (ii), for $n\ge5$ the rigidity theorem does not follow from",
       r"By part (ii), for $n\ge5$ the first statement of Theorem~\ref{thm:main} does not follow from"),
('8b', r"In this sense the theorem says that the section meets the zero section transversally and with positive sign everywhere, as it would automatically do, once it is transversal, if it were holomorphic.",
       r"In this sense Theorem~\ref{thm:topneg} says that the section meets the zero section transversally and with positive sign everywhere. (For a holomorphic section with nondegenerate zeros the sign would be positive automatically.)"),
# ---- issue 9: abstract
('9', r"with polynomials $g_k$ with nonnegative coefficients. For $n\le4$ every such system has only the regular $n$-gons as solutions,",
      r"with nonzero polynomials $g_k$ with nonnegative coefficients. For $n\le4$ every such system has, apart from $x=0$, only the regular $n$-gons as solutions,"),
# ---- issue 10: ambiguous relative clause
('10', r"is that of Hornung~\cite{Hornung}, with a formalization in Lean, which was made public on 9 December.",
       r"is that of Hornung~\cite{Hornung}; it was made public on 9 December, with a formalization in Lean."),
# ---- issue 11: titles in the bibliography
('11a', r"\bibitem{MathRepo} Text on two regimes of the Nikolov--Rafailov conjecture, no author named, 19 November 2026,",
        r"\bibitem{MathRepo} A regular polygon from a constant powered-distance sum, no author named, 19 November 2026,"),
('11b', r"\bibitem{Stopped} Note on the problem MO~234062, no author named, 5 December 2026,",
        r"\bibitem{Stopped} mo-234062: the formal statement is the Nikolov--Rafailov conjecture on regular polygons (with repeated points allowed), no author named, 5 December 2026,"),
]


def strip_comments(t):
    return '\n'.join(re.sub(r'(?<!\\)%.*', '', l) for l in t.split('\n'))


def structure(t):
    t = strip_comments(t)
    u = t.replace(r'\\', '').replace(r'\{', '').replace(r'\}', '').replace(r'\$', '')
    lab = re.findall(r'\\label\{([^}]*)\}', t)
    ref = re.findall(r'\\(?:eq)?ref\{([^}]*)\}', t)
    cit = [c.strip() for g in re.findall(r'\\cite(?:\[[^\]]*\])?\{([^}]*)\}', t) for c in g.split(',')]
    bib = re.findall(r'\\bibitem\{([^}]*)\}', t)
    return (u.count('{') - u.count('}'), u.count('$') % 2, len(re.findall(r'\\begin\{', t)) - len(re.findall(r'\\end\{', t)),
            sorted(set(ref) - set(lab)), sorted(set(cit) - set(bib)), sorted(set(bib) - set(cit)))


text = open(TEX, encoding='utf8').read()
bad = 0
for i, old, new in FIX:
    c = text.count(old)
    line = text[:text.find(old)].count('\n') + 1 if c else '-'
    print(f'{i:>4}: line {line}, occurs {c} time(s)')
    bad += c != 1
    if '--show' in sys.argv:
        print('   OLD', old, '\n   NEW', new, '\n')
if bad:
    print(f'{bad} old texts do not occur exactly once: this is not the version of the paper to which the report refers')
    sys.exit(1)
before, out = structure(text), text
for i, old, new in FIX:
    assert out.count(old) == 1, i
    out = out.replace(old, new)
after = structure(out)
print('before (braces, dollars, environments, undefined refs, undefined keys, uncited entries):', before)
print('after                                                                                   :', after)
assert before == after == (0, 0, 0, [], [], [])
print(f'all {len(FIX)} replacements can be applied')
