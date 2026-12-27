#!/usr/bin/env python3
"""R12-cold-reader: the replacement sentences of the report referee/R12-cold-reader.md, as exact (old, new) pairs, and a test of them.

    python3 R12-cold-reader_fixes.py                                    # check that every quoted text occurs exactly once in paper/main.tex; print line numbers
    python3 R12-cold-reader_fixes.py --show [ID ...]                    # print the pairs
    python3 R12-cold-reader_fixes.py --test <katex dist folder> <browser>   # apply everything (with the displays of _displays.py) to a temporary copy, check and typeset it

The paper is not changed.  No replacement alters a statement or a proof; they concern wording, attribution, notation and layout."""
import importlib.util, os, re, shutil, subprocess, sys, tempfile
here = os.path.dirname(os.path.abspath(__file__)); root = os.path.dirname(os.path.dirname(here)); TEX = os.path.join(root, 'paper', 'main.tex')
FIX = [
# ---- abstract
('B1', r"Let $x_1,\dots,x_n$ be points of the plane, not all at the origin. If", r"Let $n\ge2$, and let $x_1,\dots,x_n$ be points of the plane, not all at the origin. If"),
('B3a', r"the most general result, for the sums", r"the most general of these results, for the sums"),
('A1', r"""We give another proof, which was found without knowledge of these works, and we claim no priority for the theorem. Like the earlier proofs it establishes the positivity
of a pair kernel built from the Fej\'er kernel. We derive it from two facts.""",
 r"""We give another proof and claim no priority for the theorem. It was found with knowledge of the partial results of Shmalo and of Khandhawit, from which we take the paired Fej\'er test, but without knowledge of the complete proofs.
Like the complete proofs known to us it uses a test built from the Fej\'er kernel; what has to be shown is the positivity of a pair kernel. We derive it from two facts."""),
('B2', r"""for every function $\varphi$ that is completely
monotone up to order $n-1$ on $(0,(n-1)^2)$ the cosine sum""", r"""for every continuous function $\varphi$ on $[0,(n-1)^2]$ that is completely
monotone up to order $n-1$ in the interior the cosine sum"""),
('B3b', r"The second fact reduces to one family of trigonometric polynomials, for which we give two proofs:", r"The second fact reduces to the nonnegativity of one family of trigonometric polynomials, for which we give two proofs:"),
('B3c', r"""modulo rotation and scaling the
solutions are the $(n-1)!$ nondegenerate zeros""", r"""for every $H\ge0$ and every value of the norm the
solutions, as ordered $n$-tuples $(x_1,\dots,x_n)$ modulo rotation, are the $(n-1)!$ nondegenerate zeros"""),
('A10', r"""For $n\ge30$ this is proved by Poisson summation and an integrating factor,
applied to""", r"""The positivity of the pair kernel for these shifts is proved for $n\ge30$ by a method of Khandhawit and Nikolov, Poisson summation with an integrating factor,
applied to"""),
# ---- introduction
('A9', r"none of these texts has been peer reviewed yet.", r"none of these texts has been peer reviewed yet; neither has the present paper."),
('A3', r"""because its main steps are different from those of~\cite{KN}, and because it leads to further results: Theorem~\ref{thm:cosine}, Theorem~\ref{thm:topology}, Theorem~\ref{thm:negshift} and Theorem~\ref{thm:topneg}. Its relation to the earlier proofs is described in Section~\ref{sec:relation}.""",
 r"""because its main steps are different from those of~\cite{KN} (they are close to those of~\cite{AFTD}), and because of the further results in Theorems~\ref{thm:cosine}, \ref{thm:topology}, \ref{thm:negshift} and~\ref{thm:topneg}; for $n\ge30$ the proof of Theorem~\ref{thm:negshift} uses a method of~\cite{KN}. The relation to the earlier proofs is described in Section~\ref{sec:relation}."""),
('C7', r"After a similarity we may assume that the circle is the unit circle $\TT$.", r"After a similarity we may assume that the circle is the unit circle $\TT$ (for a circle of radius $R$ the shift $H$ becomes $H/R^2$, so that the condition $H\ge-1$ in Theorem~\ref{thm:negshift} reads $H\ge-R^2$)."),
('E8a', r"""We write \emph{regular $n$-gon} for the set of
vertices of a regular $n$-gon of positive radius centred at the origin, listed in any order (for $n=2$: two points
$x,-x$ with $x\ne0$).""", r"""We call $x=(x_1,\dots,x_n)\in\CC^n$ a \emph{regular $n$-gon} if $x_1,\dots,x_n$ are, in some order, the
vertices of a regular $n$-gon of positive radius centred at the origin (for $n=2$: $x_2=-x_1\ne0$); to stress that the order matters
we also say \emph{labelled} regular $n$-gon."""),
('A14a', r"\begin{theorem}[Khandhawit and Nikolov~\cite{KN}; for $H=0$ also \cite{Hornung,AFTD,Ledger}]", r"\begin{theorem}[Khandhawit and Nikolov~\cite{KN}; the first statement for $H=0$ also in \cite{Hornung,AFTD,Ledger}]"),
('A14b', r"The case $H=0$ is the conjecture of Nikolov and Rafailov, and the case $H\ge0$ is Bosuwan's extension.", r"The first statement is the conjecture of Nikolov and Rafailov if $H=0$, and Bosuwan's extension of it if $H\ge0$."),
('N1', r"""for real $p\ge n-1$, if only the
Fourier coefficients of orders $1,\dots,n-1$ of the function in question vanish, then $x$ is a regular $n$-gon; and $H$""", r"""for real $p\ge n-1$ it suffices to assume that the
Fourier coefficients of orders $1,\dots,n-1$ of the function in question vanish; and $H$"""),
('E8d', r"and up to rotation with a point of $\CC P^{n-1}$.", r"and up to positive scaling and rotation with a point of $\CC P^{n-1}$."),
('E8b', r"\item For every $H\ge0$ and $\rho>0$, the solutions $x$ of norm $\rho$ correspond, modulo rotation, to the zeros of a", r"\item Let $H\ge0$ and $\rho>0$. The solutions of norm $\rho$, that is, the $x\in\CC^n$ with $\|x\|=\rho$ for which the sum in Theorem~\ref{thm:main} is constant, correspond, modulo rotation, to the zeros of a"),
('E8e', r"they are the labelled regular $n$-gons, each is nondegenerate", r"they are the classes of the labelled regular $n$-gons of norm $\rho$, each is nondegenerate"),
('E8c', r"the number of solutions is equal to the Euler number of the bundle:", r"the number of solutions of given norm, modulo rotation, is equal to the Euler number of the bundle:"),
('E9', r"""the proof consists in the positivity of a pair kernel. But for $-1\le H<0$ the radial functions of the problem belong to two different solutions of a differential equation, and the argument that proves Theorem~\ref{thm:main} breaks down.""",
 r"""the proof rests on the positivity of a pair kernel. But for $-1\le H<0$ the radial functions of the problem belong to two different families of solutions of a differential equation, and our argument for Theorem~\ref{thm:main} breaks down."""),
('C2', r"For $n\le29$ we use positive definite Toeplitz matrices, and for $5\le n\le29$ a computation in exact arithmetic (Section~\ref{sec:negative}).", r"For $n\le4$ a direct estimate suffices, and for $5\le n\le29$ we use positive definite Toeplitz matrices and a computation in exact arithmetic (Section~\ref{sec:toeplitz})."),
('C6', r"and Theorem~\ref{thm:cosine} gives the positivity of $V$.", r"and Theorem~\ref{thm:cosine}, together with a comparison of the constant terms (Lemma~\ref{lem:f0}), gives the positivity of $V$."),
('C4a', r"""  \sum_{|k|\le m-j}(n-|k|)\binom{m-|k|}j\binom{m+|k|}j\,e^{ik\theta}\ \ge0\qquad(0\le j\le m).""", r"""  Q_j(\theta):=\sum_{|k|\le m-j}(n-|k|)\binom{m-|k|}j\binom{m+|k|}j\,e^{ik\theta}\ \ge0\qquad(0\le j\le m)."""),
('C1', r"A second, elementary proof of \eqref{eq:Qintro} is given in Section~\ref{sec:elementary}.", r"""A second, elementary proof of \eqref{eq:Qintro} is given in Section~\ref{sec:elementary}.

Theorem~\ref{thm:topology} is proved in Section~\ref{sec:topology}. After a change of variables the systems with $H\ge0$ form a family over $(0,1]\times(0,1)$, which extends to the closed square $[0,1]^2$.
The limiting systems on the boundary are treated by the paired test and Theorem~\ref{thm:cosine} as well, or by Newton's identities, and regular $n$-gons are nondegenerate zeros of every system of the family.
Parts (ii) and (iii) follow from these facts by compactness, and the indices in part (i) by deformation to the holomorphic system $\sum_ja_j^{\,k}=0$, $1\le k\le n-1$."""),
('C4b', r"""the kernel to be studied is $\mathcal V=\cosh(m\tau)+2\sum_{k=1}^mc_k\cosh(L_k)\cos k\theta$ with $L_k=\log\bigl(g_k(C_1)/g_k(C_2)\bigr)$ and $\tau=\log(C_1/C_2)$, where""",
 r"""the kernel to be studied is $\mathcal V=\cosh(m\tau)+2\sum_{k=1}^m(1-\frac kn)\cosh(L_k)\cos k\theta$ with $L_k=\log\bigl(g_k(C_1)/g_k(C_2)\bigr)$, $\tau=\log(C_1/C_2)$ and $C_1>C_2>0$, where"""),
('C5', r"""For $C<2$ the polynomials $g_k$ are, alternately, even and odd solutions of a second-order equation.
We replace the logarithmic derivatives""", r"""The polynomials $g_k$ solve a second-order equation with the parameter $k^2$. They are even functions of $C$ if $m-k$ is even and odd functions if $m-k$ is odd, and for $C<2$ the two kinds belong to two different families of solutions.
For $n\ge30$ we replace the logarithmic derivatives"""),
('C3', r"the cosine sums of all products of the interpolated logarithmic derivatives are nonnegative.", r"the cosine sums of all products of at least two interpolated logarithmic derivatives are nonnegative."),
('A4', r"The following steps of our proof are also contained in earlier texts, which we did not know when the proof was found.", r"The paired test itself (Proposition~\ref{prop:criterion}) was taken from \cite{Shmalo} and~\cite{Khandhawit}. The steps of the proof of Theorem~\ref{thm:main} that are described in the next three paragraphs are also contained in texts which we did not know when the proof was found."),
('C4c', r"in the form of a Riccati integral equation for $h_k'/h_k$.", r"in the form of a Riccati integral equation for $h_k'/h_k$, where $h_k$ is the function \eqref{eq:hk}."),
('A13', r"As far as we can tell from the Lean source, that proof", r"As far as we can tell from summaries of the Lean source, that proof"),
('A5', r"What we add in these sections is the general Theorem~\ref{thm:cosine}, the case of real exponents and of shifts $H\ge0$, an explicit formula", r"What we add to~\cite{AFTD} in these sections is the general Theorem~\ref{thm:cosine}, the case of real exponents and of shifts $H\ge0$ (which \cite{KN} treats by a different method), an explicit formula"),
('C4d', r"for all real parameters $\lambda>1$ (formulas", r"for all real $\lambda>1$ in the family $T_N^\lambda$ of Section~\ref{sec:squares}, to which $Q_j$ belongs with $\lambda=j+1$ (formulas"),
('A6', r"Section~\ref{sec:negative} was written after we had read~\cite{KN}.", r"Section~\ref{sec:negative} was written after we had read~\cite{KN}. The integrating factor in the second proof of Proposition~\ref{prop:Q} (Section~\ref{sec:elementary}) is also taken from there."),
# ---- Sections 5 to 8
('E13d', r"nor the remaining real values of $\lambda$.", r"nor the nonnegativity for the remaining real values of $\lambda$."),
('E11a', r"with $t=\coth y$ the equation becomes Legendre's equation", r"in the variable $\coth y$ the equation becomes Legendre's equation"),
('E11b', r"For large $p$ and fixed $\kappa_0=\sqrt\nu/p$ the function $\chi(y;\nu)$ is close to $p\sqrt{\kappa_0^2+\sinh^{-2}y}$.", r"As a heuristic guide, which is not used below: for large $p$ and fixed $y$ and $\kappa_0=\sqrt\nu/p$, the quotient of $\chi(y;\nu)$ and $p\sqrt{\kappa_0^2+\sinh^{-2}y}$ is close to $1$."),
('A7', r"\section{Proof of the main theorem}\label{sec:proof}", r"\section{Proof of Theorem~\ref{thm:main}}\label{sec:proof}"),
('A8', r"""\ \ge\ F_n(\theta)\qquad\text{for all }\theta\in\RR .
\end{equation}
\end{theorem}
""", r"""\ \ge\ F_n(\theta)\qquad\text{for all }\theta\in\RR .
\end{equation}
\end{theorem}

Together with Lemma~\ref{lem:f0} this inequality gives the positivity of the pair kernel, which was proved before, by a different method, in~\cite{KN}; see Section~\ref{sec:relation}.
"""),
('F6', r"the formula in part (c) is its Herglotz representation.)", r"the formula in part (c) is its Herglotz representation. In the language of spectral theory $-\chi(y;-\lambda)$ is the Weyl--Titchmarsh function of the operator $-d^2/dv^2+p(p+1)\sinh^{-2}v$ on $[y,\infty)$ with Dirichlet condition at $y$, and $(s+p^2)\,\varrho_y(s)$ is its spectral density, expressed in the classical way by the Jost function.)"),
('E10', r"by the theorems of Tonelli and Fubini, and $\mathcal G(k^2)$, $k\in\ZZ$, are the Fourier coefficients", r"by the theorems of Tonelli and Fubini. So the numbers $\mathcal G(k^2)$, $k\in\ZZ$, are the Fourier coefficients"),
('E7', r"""combines the rigidity theorem with two further facts: regular $n$-gons are nondegenerate solutions, and rigidity persists
in the limits""", r"""combines Theorem~\ref{thm:main} with two further facts: regular $n$-gons are nondegenerate solutions, and they remain the only solutions
in the limits"""),
('E13c', r"Proposition~\ref{prop:criterion} with $f_k(r)=r^k(\beta+(1-\beta)r^2)^{m-k}$ and $w(r)=r^m$.", r"Proposition~\ref{prop:criterion} with $\mathcal A=(0,\infty)$, $f_k(r)=r^k(\beta+(1-\beta)r^2)^{m-k}$ and $w(r)=r^m$."),
('D4d', r'''with $2i$ factors $g$ and normalized convolutions. By Theorem~\ref{thm:cosine} for the functions $(p^2-\nu)^{2i}$ all $S_{2i}$ are nonnegative, and \eqref{eq:toshow} follows.
Since $(p^2-\nu)^{2i}$ is a polynomial in $m^2-\nu$ with nonnegative coefficients, the nonnegativity of $S_{2i}$ is also''', r'''with $2q$ factors $g$ and normalized convolutions. By Theorem~\ref{thm:cosine} for the functions $(p^2-\nu)^{2q}$ all $S_{2q}$ are nonnegative, and \eqref{eq:toshow} follows.
Since $(p^2-\nu)^{2q}$ is a polynomial in $m^2-\nu$ with nonnegative coefficients, the nonnegativity of $S_{2q}$ is also'''),
('H1b', r"For $a\in\CC^n$ and real $\alpha,\beta$ define", r"For $a\in\CC^n$, real $\alpha,\beta$ and $1\le k\le m$ define"),
# ---- Section 9
('E2', r"In this section we prove Theorem~\ref{thm:negshift}. For $n=2$", r"In this section we prove Theorems~\ref{thm:negshift} and~\ref{thm:topneg}. For $n=2$"),
('E4', r"""Theorem~\ref{thm:negshift} follows from Proposition~\ref{prop:negative} and Theorem~\ref{thm:kernelneg}.

\begin{proof}""", r"""Theorem~\ref{thm:negshift} follows from Proposition~\ref{prop:negative} and Theorem~\ref{thm:kernelneg}.

\begin{proof}[Proof of Proposition~\ref{prop:negative}]"""),
('E1', r"The kernel $V(r,s,\theta)$ depends on $H$ only through $\ell\ge\tau$ and through the numbers $C(r)$, $C(s)$.", r"The kernel $V(r,s,\theta)$ depends on $r$, $s$ and $H$ only through $\ell$ and the numbers $C(r)$, $C(s)$, and $\ell\ge\tau$."),
('E5', r"""then belong to two different solutions of a
differential equation, and the numbers $\beta_k(C)$ are not the values at $\nu=k^2$ of a function of $\nu$ whose derivatives alternate in sign (for $C\to0$ they tend to $0$ if $m-k$ is even and to $1$ if $m-k$ is odd).""",
 r"""then belong to two different families of solutions of a
differential equation, and the numbers $\beta_k(C)$ are not the values at $\nu=k^2$ of a function of $\nu$ whose derivatives alternate in sign: as $\beta_m=0$, $\beta_{m-1}=1$ and $\beta_{m-2}=2(m-1)C^2/((m-1)C^2+2)$, the second divided difference of these numbers at the nodes $(m-2)^2,(m-1)^2,m^2$ has the sign of $C^2-4$, while for such a function it would be nonnegative."""),
('D4a', r"""  \mathcal V(C_1,C_2,\theta)=F_n(\theta)+\sum_{i\ge1}\frac1{(2i)!}\sum_{|k|<m}c_{|k|}(m^2-k^2)^{2i}P_{|k|}^{2i}e^{ik\theta} .""", r"""  \mathcal V(C_1,C_2,\theta)=F_n(\theta)+\sum_{q\ge1}\frac1{(2q)!}\sum_{|k|<m}c_{|k|}(m^2-k^2)^{2q}P_{|k|}^{2q}e^{ik\theta} ."""),
('D4b', r"for the function $(m^2-\nu)^{2i}$, the trigonometric polynomial $\vartheta\mapsto\sum_{|k|<m}c_{|k|}(m^2-k^2)^{2i}e^{ik(\theta+\vartheta)}$ is nonnegative.", r"for the function $(m^2-\nu)^{2q}$, the trigonometric polynomial $\vartheta\mapsto\sum_{|k|<m}c_{|k|}(m^2-k^2)^{2q}e^{ik(\theta+\vartheta)}$ is nonnegative."),
('D4c', r"the inner sum above is $\sum_{j,l}\alpha_j\bar\alpha_l\,P_{|j-l|}^{2i}$.", r"the inner sum above is $\sum_{j,l}\alpha_j\bar\alpha_l\,P_{|j-l|}^{2q}$."),
('E6', r"For $C=2$ we have $\beta_k(2)/(m^2-k^2)=\frac1{2m-1}<\frac1m$, with the same conclusion.", r"For $C=2$ these numbers are all equal to $\frac1{2m-1}<\frac1m$, so that $T(2)$ is the sum of a positive semidefinite matrix and a positive multiple of $I$."),
('G2', r"For every $n$ with $3\le n\le29$ we have covered", r"For every $n$ with $5\le n\le29$ (and, as a check, for $n=3,4$) we have covered"),
('E3', r"In the rest of this section we prove Theorem~\ref{thm:kernelneg} for $n\ge30$.", r"In Sections~\ref{sec:evensol}--\ref{sec:products} we prove Theorem~\ref{thm:kernelneg} for $n\ge30$."),
('D5a', r"Indeed, at the smallest zero of $f$ we would have $\dot f\le0$.", r"Indeed, at the smallest zero of $f$ we would have $\dot f\le0$. In the proofs of the next two lemmas ``the derivative'' of a function $f$ of $C$ always means $\dot f$."),
('D5b', r"We recall that $\dot\rho=-2(\rho+1)$.", r"We note that $\dot\rho=-2(\rho+1)$."),
('A11', r"What is new is that it is applied to the functions", r"Here it is applied to the functions"),
('D3', r"$\partial_\nu\varepsilon=-\partial_\nu\sigma/\sigma^2>-\varepsilon/(m^2-\nu)$", r"$\partial_\nu\varepsilon=-\partial_\nu\sigma(\zeta_j;\nu)/\sigma(\zeta_j;\nu)^2>-\varepsilon/(m^2-\nu)$"),
('E13b', r"The strict inequality in Theorem~\ref{thm:kernelneg} comes from $S>0$ alone.", r"For $n\ge30$ the strict inequality in Theorem~\ref{thm:kernelneg} comes from $S>0$ alone."),
('D1', r"Recall from Section~\ref{sec:topology} that for every real $H$ and every $x\in\CC^n$ the sum", r"In this subsection the letters $a$, $\beta$, $D$, $S$, $s$, $\rho$ and $\sigma$ no longer have the meaning of Sections~\ref{sec:negkernel}--\ref{sec:products}: as in Section~\ref{sec:topology}, $a$ is a point of the unit sphere $S=S^{2n-1}$, and $\rho$ is the norm of $x$. Recall from Section~\ref{sec:topology} that for every real $H$ and every $x\in\CC^n$ the sum"),
# ---- Section 10
('E12a', r"are forced: a nonnegative trigonometric polynomial of degree at most $n-1$ with mean value $1$ has value at most $n$ at $\theta=0$, with equality only for $F_n$.", r"are forced: the proof of Proposition~\ref{prop:criterion} needs a nonnegative trigonometric polynomial $1+2\sum_{k=1}^{n-1}c_k\cos k\theta$ with the value $n$ at $\theta=0$, and by a classical theorem of Fej\'er such a polynomial has at most the value $n$ there, with equality only for $F_n$."),
('E12b', r"makes the zero mode of $V$ larger than", r"makes the constant term of $V$ larger than"),
('E13a', r"An explicit identity of this kind, which however does not by itself bound", r"An explicit identity that points in this direction, but does not by itself bound"),
('G5', r"All programs accompany the paper.", r"All programs accompany the paper; the certificate for $5\le n\le29$ is computed by \texttt{check\_proof.py shifts}, which finds the intervals adaptively and prints their numbers."),
('G3', r"working at the request of the author on material in which, of the recent literature, only the preprints \cite{Shmalo} and \cite{Khandhawit} were taken into account.", r"working at the request of the author. Of the recent literature, the material from which it started took only the preprints \cite{Shmalo} and \cite{Khandhawit} into account."),
('G4', r"then examined the links of the argument as they were set down in a working note;", r"then examined the single steps of the argument, as set down in a working note;"),
('G1', r"are quoted from summaries of their web pages and files made by such runs.", r"are quoted from summaries of their web pages and files made by such runs. Of the classical sources, the formulas from \cite{DLMF} were taken from such summaries, \cite{AAR} is quoted from memory (the number of the theorem was confirmed through papers that cite it), and for \cite{AskeyGasper}, \cite{FieldsWimp}, \cite{Gasper} and \cite{HartmanWatson} only the bibliographic data were checked. An erratum to \cite{Hartman76} exists (same volume, p.~725), which we have not seen; no proof in this paper depends on \cite{Hartman76} or \cite{Hartman79}."),
]
LATEX_ONLY = [
('H2', r"\date{\today}", r"\date{27 December 2026}"),
('H3', r"\subsection{Proof of Theorem~\ref{thm:kernelneg} for $n\le29$}\label{sec:toeplitz}", r"\subsection{Proof of Theorem~\ref{thm:kernelneg} for \texorpdfstring{$n\le29$}{n <= 29}}\label{sec:toeplitz}"),
('H4a', r"\texttt{https://rainwangphy.github.io/aftd-platform/blog/2026-12-15-op-3583-7/}; source files at \texttt{https://github.com/rainwangphy/aftd-platform}.", r"\url{https://rainwangphy.github.io/aftd-platform/blog/2026-12-15-op-3583-7/}; source files at \url{https://github.com/rainwangphy/aftd-platform}."),
('H4b', r"\texttt{https://dlmf.nist.gov}", r"\url{https://dlmf.nist.gov}"),
('H4c', r"\texttt{https://github.com/vinnor/proof-ledger}", r"\url{https://github.com/vinnor/proof-ledger}"),
]
src = open(TEX, encoding='utf-8').read()
bad = 0; where = {}
for i, o, n in FIX + LATEX_ONLY:
    c = src.count(o)
    if c != 1: print(f'!! {i}: quoted text occurs {c} times'); bad += 1
    else: where[i] = src.count('\n', 0, src.index(o)) + 1
print(f'{len(FIX) + len(LATEX_ONLY)} replacements, {bad} quotations not found exactly once')
if '--show' in sys.argv:
    ids = sys.argv[sys.argv.index('--show') + 1:]
    for i, o, n in FIX + LATEX_ONLY:
        if not ids or i in ids: print(f'\n[{i}] line {where.get(i)}\n  OLD: {o}\n  NEW: {n}')
elif '--test' not in sys.argv:
    print(', '.join(f'{i}: {where[i]}' for i, _, _ in FIX + LATEX_ONLY if i in where))
else:
    katex, browser = sys.argv[sys.argv.index('--test') + 1:][:2]
    spec = importlib.util.spec_from_file_location('displays', os.path.join(here, 'R12-cold-reader_displays.py')); D = importlib.util.module_from_spec(spec); spec.loader.exec_module(D)
    lines = src.split('\n')
    for l in sorted(D.R, reverse=True):
        first = lines[l-1].strip(); m = re.match(r'\\\[|\\begin\{(\w+\*?)\}', first); end = '\\]' if first.startswith('\\[') else '\\end{%s}' % m.group(1)
        e = next(i for i in range(l-1, l+12) if lines[i].strip().startswith(end)); tail = lines[e].strip()[len(end):]
        lines[l-1:e+1] = (D.R[l] + tail).split('\n')
    new = '\n'.join(lines)
    for i, o, n in FIX:                                         # the entries of LATEX_ONLY use commands that code/render_paper.js does not know
        assert new.count(o) == 1, i; new = new.replace(o, n)
    tmp = tempfile.mkdtemp()
    try:
        for d in ('paper', 'code/referee'): os.makedirs(os.path.join(tmp, d))
        t = os.path.join(tmp, 'paper', 'main.tex'); open(t, 'w', encoding='utf-8').write(new)
        for cmd in ([sys.executable, os.path.join(root, 'code', 'check_latex.py'), t], ['node', os.path.join(root, 'code', 'render_paper.js'), katex, t, os.path.join(tmp, 'paper', 'main.html')]):
            r = subprocess.run(cmd, capture_output=True, text=True); print((r.stdout + r.stderr).replace(tmp, '<tmp>').strip())
        w = 'R12-cold-reader_widths.py'; shutil.copy(os.path.join(here, w), os.path.join(tmp, 'code', 'referee', w))
        r = subprocess.run([sys.executable, os.path.join(tmp, 'code', 'referee', w), browser], capture_output=True, text=True); print((r.stdout + r.stderr[-600:]).strip())
    finally: shutil.rmtree(tmp, ignore_errors=True)
