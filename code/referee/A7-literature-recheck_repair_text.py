#!/usr/bin/env python3
r"""A7-literature-recheck, script 6.   The complete repair of issues 1-3, as replacement text for paper/proof.tex.

    python3 A7-literature-recheck_repair_text.py            check only (nothing is written)
    python3 A7-literature-recheck_repair_text.py OUT.tex    also write the repaired COPY to OUT.tex

paper/proof.tex itself is never changed.  Every block replaces the text from START to END (both included); each marker must
occur exactly once.  Afterwards: every \cite key has a \bibitem, every \bibitem is cited, every \ref has a \label, braces and
environments balance.  Version of proof.tex for which this was written: md5 e457df79af8c913f325bb8f22a461e0e.
"""
import hashlib
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "..", "paper", "proof.tex")
src = open(SRC, encoding="utf8").read()

E = []                                          # (name, START, END, new text)

# ------------------------------------------------------------------------------------------------ issue 1
E.append(("title (suggestion, the choice is the author's)",
r"\title[A proof of the Nikolov--Rafailov conjecture]", r"on sums of powered distances}",
r"""\title[The Nikolov--Rafailov conjecture]{The Nikolov--Rafailov conjecture on sums of powered distances:\\ another proof, stability, and the topology of the solution set}"""))

E.append(("abstract",
r"Let $x_1,\dots,x_n$ be points of the plane, not all at the origin. We prove that if", r"rigidity for slightly negative $H$.",
r"""Let $x_1,\dots,x_n$ be points of the plane, not all at the origin. If $\sum_j|z-x_j|^{2(n-1)}$ is constant on the unit circle, then
the $x_j$ are the vertices of a regular $n$-gon centred at the origin. This was conjectured by Nikolov and Rafailov in 2011, and
proofs for every $n$ were made public by several authors in December 2026; Khandhawit and Nikolov also treated the sums
$\sum_j(H+|z-x_j|^2)^p$ for all $H\ge0$ and all real $p$. We give another proof for $p=n-1$ and for real $p>n-1$, where no such
configuration exists. As in the proofs by Khandhawit and Nikolov and by AFTD, the main step is the positivity of a pair kernel built
from the Fej\'er kernel. It rests on two facts. By a theorem of Hartman, the logarithms of the radial functions of the problem are completely monotone in the
square of the frequency. And for every function $\varphi$ that is completely monotone up to order $n-1$ on $(0,(n-1)^2)$ the
cosine sum $\sum_{|k|<n}(1-|k|/n)\varphi(k^2)e^{ik\theta}$ is nonnegative. The second fact reduces to the
nonnegativity of certain explicit trigonometric polynomials. This was also proved by AFTD, by comparison with a family of squares; we
identify these as squares of Gegenbauer polynomials and compute the coefficients. Finally we describe the topology of the solution set: modulo rotation and scaling the solutions are the
$(n-1)!$ nondegenerate zeros of a section of a vector bundle with Euler number $(n-1)!$. This gives, for every $n$, a stability
estimate that is uniform in $H\ge0$, and rigidity for slightly negative $H$."""))

E.append(("history (replaces l. 54-64)",
r"If $x_1,\dots,x_n$ are the vertices of a regular $n$-gon, then $\sum_j|z-x_j|^{2(n-1)}$ is constant on every circle",
r"these computations, but we do use the method, a positivity test built from the Fej\'er kernel (Section~\ref{sec:pair}).",
r"""If $x_1,\dots,x_n$ are the vertices of a regular $n$-gon, then $\sum_j|z-x_j|^{2(n-1)}$ is constant on every circle
concentric with the polygon. Nikolov and Rafailov \cite[Remark~2.3]{NR11}, \cite[Conjecture~1]{NR} conjectured the converse: if
$x_1,\dots,x_n$ are distinct points of the plane and $\sum_j|z-x_j|^{2(n-1)}$ is constant on a circle, then the $x_j$ are the
vertices of a regular $n$-gon with the same centre. Bosuwan \cite[Conjecture~2.2]{Bosuwan} extended the conjecture to the sums in
which $|z-x_j|^2$ is replaced by $H+|z-x_j|^2$ with $H\ge0$; the point $z$ then runs over a circle at height $\sqrt H$ above the
plane of the $x_j$. The exponent $n-1$ is critical: the conditions are $2n-2$ real equations for $2n$ real unknowns, which leaves
the two parameters of the regular polygons (radius and rotation).

\subsection{Earlier work}\label{sec:history}
The case $n=3$ was settled by Nikolov and Rafailov \cite[Proposition~2]{NR} for $H=0$ and by Bosuwan
\cite[Corollary~2.5]{Bosuwan} for $H\ge0$; in \cite[Remark~2.3]{NR11} the case $n=4$, $H=0$ is reported as verified, without proof.
Bosuwan and Ruengrot \cite{BR} wrote the condition for $H=0$ as a system of $n-1$ complex equations and treated special
configurations, among them points of equal norm; Bosuwan \cite[Theorem~2.3]{Bosuwan} gave the system for $H\ge0$. In December 2026 the
following preprints and formal proofs appeared. To our knowledge none of them had been peer reviewed when this was written.
\begin{enumerate}[label=\textup{(\roman*)}]
\item Shmalo \cite{Shmalo} (3 December) proved the shifted conjecture for $n\le18$, with computer assistance, and for every $n$ if
$|x_j|\,b\le1+H$ for all points with $|x_j|<b$, where $b=\max_i|x_i|$. In these cases he also gave a stability estimate.
\item Khandhawit \cite{Khandhawit} (9 December) proved the case $H=0$ for $n\le606$, with computer assistance, and for every $n$ if
all points lie in the closed unit disc.
\item Proofs for every $n$ and $H=0$ were given by Hornung \cite{Hornung} (posted in parts from 8 December on) and by AFTD
\cite{AFTD} (15 December), both with Lean formalisations, and in the repository \cite{Ledger} (15 December).
\item Khandhawit and Nikolov \cite{KN} (17 December) gave an analytic proof for all $n$, all $H\ge0$ and all real exponents.
\end{enumerate}
Theorem~\ref{thm:main} below is contained in \cite[Theorem~1]{KN}. Indeed, points at the centre contribute constants and can be
dropped. For one remaining point the sum is not constant, and for $n'\ge2$ remaining points it is shown in \cite{KN} that an exponent
$p>0$ for which the sum is constant is an integer with $p\le n'-1$, and that $p=n'-1$ occurs only for regular $n'$-gons.

The proofs in \cite{AFTD,KN,Ledger} and the present one have the same frame: the Fourier system, the paired Fej\'er test of
\cite{Khandhawit}, and a second-order equation for the radial functions, or its Riccati form, in which $k^2$ is a parameter. They differ
in the proof that the pair kernel is positive. In \cite{KN} the logarithmic derivatives of the radial functions are approximated by
polynomials in $p^2-k^2$ with nonnegative coefficients, and the corresponding cosine sums are estimated by a Fourier integral. In
\cite{AFTD} the signs of the divided differences of these logarithmic derivatives are derived from the Riccati equation, and the
polynomials \eqref{eq:Qintro} below are compared with certain squares by induction. Here we use a theorem of Hartman \cite{Hartman76,Hartman79} on complete monotonicity in a spectral
parameter, and Newton interpolation with the same nodes, the same polynomials and the same squares as in \cite{AFTD}; we identify the
squares as squares of Gegenbauer polynomials and determine the coefficients explicitly.

We have not found the following elsewhere: Theorem~\ref{thm:cosine} as a statement about functions that are completely monotone on a
finite interval; the coefficients in Theorem~\ref{thm:squares} and their signs for all real $\lambda\ge1$; Theorem~\ref{thm:fourier}
for real $p>n-1$, where only the Fourier coefficients of orders $1,\dots,n-1$ are assumed to vanish; and the results of
Sections~\ref{sec:topology} and~\ref{sec:remarks} on the topology of the solution set, on stability for every $n$ uniformly in
$H\ge0$, and on negative $H$."""))

E.append(("after thm:main",
r"The case $H=0$ is the conjecture of Nikolov and Rafailov. We obtain slightly more:", r"We obtain slightly more:",
r"""The case $H=0$ is the conjecture of Nikolov and Rafailov, the case $H\ge0$ is Bosuwan's extension, and the whole theorem is
contained in \cite[Theorem~1]{KN}. We obtain slightly more:"""))

E.append(("before thm:kernel",
r"\begin{theorem}[Positivity of the pair kernel]\label{thm:kernel}", r"\begin{theorem}[Positivity of the pair kernel]\label{thm:kernel}",
r"""For $p=n-1$ the positivity of the pair kernel had been posed as a question by Khandhawit \cite[Section~6]{Khandhawit}. It was proved in
\cite{AFTD,Ledger}, and in \cite{KN} together with the reduction for $H>0$.

\begin{theorem}[Positivity of the pair kernel]\label{thm:kernel}"""))

E.append(("after the proof of thm:fourier",
r"So the hypothesis of Proposition~\ref{prop:criterion} is satisfied, and $x$ is a regular $n$-gon." + "\n" + r"\end{proof}",
r"So the hypothesis of Proposition~\ref{prop:criterion} is satisfied, and $x$ is a regular $n$-gon." + "\n" + r"\end{proof}",
r"""So the hypothesis of Proposition~\ref{prop:criterion} is satisfied, and $x$ is a regular $n$-gon.
\end{proof}

\begin{remark}
For $p=n-1$ Theorem~\ref{thm:fourier} is part of \cite[Theorem~1]{KN}. The method of \cite{KN} also applies to real $p>n-1$, which is not
stated there. By \eqref{eq:hkseries} and Euler's transformation of ${}_2F_1$ we have $h_k'/h_k\le p-k$ for real $p\ge k$. If one writes
$p^2-k^2=(p^2-m^2)+(m^2-k^2)$ in the integral equation for $h_k'/h_k$, the successive approximations are polynomials in $m^2-k^2$ with
nonnegative coefficients, and \cite[Lemma~3]{KN} can be applied with $m$ in place of $p$.
\end{remark}"""))

E.append(("after thm:topology",
r"Part (i) says that the equations have no solutions beyond those forced by topology.", r"beyond those forced by topology.",
r"""Part (i) says that the equations have no solutions beyond those forced by topology. A stability estimate with explicit constants, in terms
of the oscillation of the sum, was given earlier by Shmalo \cite[Theorem~1.3]{Shmalo} for $n\le18$ and under his condition on the norms."""))

E.append(("how the paper was produced (AUTHOR: confirm the facts)",
r"The proof was found, written and checked with Claude, an AI system by Anthropic, working on material supplied by the author.",
r"but not yet by a human expert.",
r"""% AUTHOR: keep the second to fourth sentences only if they are accurate.
The proof was found, written and checked with Claude, an AI system by Anthropic, working on material supplied by the author. It was
found on 26 December 2026, when the proofs in items (iii) and (iv) of Section~\ref{sec:history} were already public. We knew and used
\cite{Shmalo} and \cite{Khandhawit}. The proofs in (iii) and (iv) and the papers of Hartman came to our attention only afterwards, in a
search of the literature. The proof has been examined by several independent runs of the system acting as referees, but not yet by a
human expert."""))

# ------------------------------------------------------------------------------------------------ issue 2
E.append(("before thm:cosine",
r"The analytic core is the following result on cosine sums, which may be of independent interest.", r"which may be of independent interest.",
r"""The analytic core is the following result on cosine sums, which may be of independent interest. The proof is by Newton interpolation, with
the nodes and the polynomials used in \cite{AFTD}."""))

E.append(("example after thm:cosine",
r"$[0,m^2]$; for instance $\varphi(\nu)=(m^2-\nu)^j$ is allowed.", r"for instance $\varphi(\nu)=(m^2-\nu)^j$ is allowed.",
r"""$[0,m^2]$; for instance $\varphi(\nu)=(m^2-\nu)^\ell$ with an integer $\ell\ge0$ is allowed. For these functions \eqref{eq:cosine} is
\cite[Lemma~3]{KN}. That lemma implies \eqref{eq:cosine} whenever $(-1)^j\varphi^{(j)}\ge0$ for all $j\ge0$, since then $\varphi$ is
the sum of its Taylor series at $m^2$, by Bernstein's theorem on absolutely monotone functions."""))

E.append(("outline, radial functions",
r"and $k^2$ enters the equation as spectral parameter. From this we deduce in Section~\ref{sec:monotone}",
r"that $L_k=L(k^2)$ with a function $L\geq0$ whose derivatives alternate in sign.",
r"""and $k^2$ enters the equation as spectral parameter; this equation is also used in
\cite{Khandhawit,KN,Ledger}. A theorem of Hartman \cite[Theorem~3.1]{Hartman79}, of which we give a short direct proof in
Section~\ref{sec:monotone}, shows that $L_k=L(k^2)$ with a function $L$ whose derivatives alternate in sign; moreover $L\ge0$ on
$[0,m^2]$, because $L$ is decreasing and vanishes at $p^2$."""))

E.append(("outline, squares",
r"In Section~\ref{sec:squares} we show that the left-hand side is a combination with nonnegative coefficients of the squares",
r"$C_i^{(j/2+1)}(\cos\frac\theta2)^2$ of Gegenbauer polynomials.",
r"""The interpolation at these nodes and the inequality \eqref{eq:Qintro} also occur in \cite{AFTD}, the former in the accompanying Lean files.
In Section~\ref{sec:squares} we show that the left-hand side is a combination with nonnegative coefficients of the squares
$C_i^{(j/2+1)}(\cos\frac\theta2)^2$ of Gegenbauer polynomials, and we compute the coefficients. The squares are the same as in
\cite{AFTD}, see Remark~\ref{rem:aftd}."""))

E.append(("before lem:fourier (credit for the system; found in this recheck)",
r"\begin{lemma}\label{lem:fourier}", r"\begin{lemma}\label{lem:fourier}",
r'''For $p=n-1$ the equations $E_1=\dots=E_{n-1}=0$ with the sums \eqref{eq:Ek} below are those of \cite[Theorem~1]{BR} for $H=0$ and
of \cite[Theorem~2.3]{Bosuwan} for $H\ge0$.

\begin{lemma}\label{lem:fourier}'''))

E.append(("before lem:lipschitz",
r"\begin{lemma}\label{lem:lipschitz}", r"\begin{lemma}\label{lem:lipschitz}",
r"""The next lemma reduces the case $H>0$ to estimates in the variable $y=Y(r)$. The same step is used in \cite{KN}.

\begin{lemma}\label{lem:lipschitz}"""))

E.append(("after eq:Q",
r"In particular $Q_0=nF_n$ and $Q_m=n$.", r"In particular $Q_0=nF_n$ and $Q_m=n$.",
r"""In particular $Q_0=nF_n$ and $Q_m=n$. The polynomials $K_j=\frac{j!^2}n\,Q_j$ form the ``angular ladder'' of \cite{AFTD}: $K_0=F_n$, and the
coefficients of $K_{j+1}$ are those of $K_j$ multiplied by $(m-j)^2-k^2$. The following proposition is also proved there."""))

E.append(("remark on the squares of AFTD, before the last remark of the section",
r"\begin{remark}" + "\n" + r"In terms of the homogeneous polynomial $u(z_1,z_2)=\sum_{a=0}^mz_1^az_2^{m-a}$ we have",
r"$u(z_1,z_2)=\sum_{a=0}^mz_1^az_2^{m-a}$ we have",
r"""\begin{remark}\label{rem:aftd}
The squares in Theorem~\ref{thm:squares} are those of \cite{AFTD}. There one fixes $\alpha=\lambda-1$ and puts $g_l(r)=\sum_sv_sv_{s+r}$, where
$v_0=1$, $v_s=0$ for $s>l$, and
\[
  \frac{v_{s+1}}{v_s}=\frac{(\alpha+2+2s)(l-s)}{(s+1)(\alpha+2l-2s)}\qquad(0\le s<l).
\]
Since $C_l^{(\mu)}(\cos\phi)=\sum_{s=0}^l\frac{(\mu)_s(\mu)_{l-s}}{s!\,(l-s)!}\,e^{i(l-2s)\phi}$, the $v_s$ are proportional to the coefficients of
$C_l^{(\mu)}$ with $\mu=\frac\alpha2+1=\frac{\lambda+1}2$, and $\sum_{|r|\le l}g_l(|r|)e^{ir\theta}=\bigl|\sum_sv_se^{is\theta}\bigr|^2$ is a positive multiple of
$\widehat C_l(\theta)^2$. It is proved in \cite{AFTD}, by induction on $N$, that every linear functional which is nonnegative on $g_0,\dots,g_N$ is
nonnegative on the coefficient sequence of $T_N^\lambda$. As $g_0,\dots,g_N$ are linearly independent, this says exactly that the
coefficients $\kappa_l$ are nonnegative. The Lean version assumes $\lambda=2$ or $\lambda\ge3$. Theorem~\ref{thm:squares} gives the
values of the $\kappa_l$ and holds for all real $\lambda\ge1$; for Proposition~\ref{prop:Q} integers $\lambda$ suffice.
\end{remark}

\begin{remark}
In terms of the homogeneous polynomial $u(z_1,z_2)=\sum_{a=0}^mz_1^az_2^{m-a}$ we have"""))

E.append(("before lem:ode",
r"\begin{lemma}\label{lem:ode}", r"\begin{lemma}\label{lem:ode}",
r"""For integers $p$ the equation in part (i) of the following lemma is also used in \cite{KN,Ledger}, and in other coordinates in
\cite[(33)]{Khandhawit}.

\begin{lemma}\label{lem:ode}"""))

# ------------------------------------------------------------------------------------------------ issue 3
E.append(("before prop:monotone",
r"\begin{proposition}\label{prop:monotone}", r"\begin{proposition}\label{prop:monotone}",
r"""Apart from the strictness of the inequalities, part (i) of the next proposition is a special case of a theorem of Hartman
\cite[Theorem~3.1 and formula (3.15)]{Hartman79}. Indeed, the equation in Lemma~\ref{lem:ode}(ii) is disconjugate, since its potential
$q=\nu+p(p+1)/\sinh^2y$ is positive; $\psi$ is its principal solution at infinity by \eqref{eq:psiinf}; and $\partial_\nu q=1$ is completely monotone
in $\nu$. In the variable $t=\coth y$ the equation becomes Legendre's equation
$[(t^2-1)x']'-\bigl[p(p+1)+\kappa^2/(t^2-1)\bigr]x=0$, and $\psi(y;\kappa)=2^p\,\Gamma(1+\kappa)\,P_p^{-\kappa}(\coth y)$; this equation is one of the examples
in \cite[p.~272]{Hartman76}. Hartman's proof uses a comparison theorem and finite differences. The direct proof below also gives strict
inequalities.

\begin{proposition}\label{prop:monotone}"""))

E.append(("remark on Weyl functions",
r"Statement (i) is an instance of a general fact:", r"and $Q(y;\cdot)$ is a complete Bernstein function.",
r"""Here is another way to see (i). Let $\nu\in\CC\setminus(-\infty,0]$, $\re\sqrt\nu>0$, and $q_0(v)=p(p+1)/\sinh^2v$. Then $\psi=\psi(\cdot\,;\sqrt\nu)$ decays
exponentially at infinity, and multiplying $\psi''=(\nu+q_0)\psi$ by $\bar\psi$ and integrating by parts we get
\[
  Q(y;\nu)\,|\psi(y)|^2=\nu\int_y^\infty|\psi|^2dv+\int_y^\infty|\psi'|^2dv+\int_y^\infty q_0|\psi|^2dv .
\]
Hence $\psi(y)\ne0$, $Q(y;\cdot)$ is analytic in $\CC\setminus(-\infty,0]$ and positive on $(0,\infty)$, and its imaginary part has the sign of the imaginary part of $\nu$. So
$Q(y;\cdot)$ is a complete Bernstein function \cite[Theorem~6.2]{SSV}, which implies \eqref{eq:Qj} with $\ge$ in place of $>$. In other words, $\nu\mapsto-Q(y;\nu)$ is, up to
the sign of the spectral parameter, the Weyl function of a Schr\"odinger operator with nonnegative potential on a half-line."""))

# ------------------------------------------------------------------------------------------------ bibliography
E.append(("bibliography",
r"\bibitem{AAR}", r"doi:10.5281/zenodo.24787840 (December 2026). % details to be verified",
r"""\bibitem{AAR} G.~E.~Andrews, R.~Askey and R.~Roy, \emph{Special functions}, Encyclopedia of Mathematics and its Applications 71, Cambridge University Press, 1999.
\bibitem{AFTD} AFTD (Auto-Formalizing Theoretical Domains), Constant sums of powered distances on a circle force regular polygons at every order, research blog, OP-3583, 15 December 2026, \texttt{https://rainwangphy.github.io/aftd-platform/blog/2026-12-15-op-3583-7/}; Lean files \texttt{lean/AFTD/Kb/Tcs/Op3583*.lean} in \texttt{https://github.com/rainwangphy/aftd-platform}, in particular \texttt{Op3583NewtonNonneg}, \texttt{Op3583PlanarComparison} and \texttt{Op3583PlanarLadder}.
\bibitem{AskeyGasper} R.~Askey and G.~Gasper, Positive Jacobi polynomial sums, II, \emph{Amer. J. Math.} \textbf{98} (1976), 709--737.
\bibitem{Bosuwan} N.~Bosuwan, Constant generalized Riesz potential functions and polarization optimality problems, \emph{Thai J. Math.} \textbf{18} (2020), 1841--1855.
\bibitem{BR} N.~Bosuwan and P.~Ruengrot, Constant Riesz potentials on a circle in a plane with an application to polarization optimality problems, \emph{ScienceAsia} \textbf{43} (2017), 267--274.
\bibitem{FieldsWimp} J.~L.~Fields and J.~Wimp, Expansions of hypergeometric functions in hypergeometric functions, \emph{Math. Comp.} \textbf{15} (1961), 390--395.
\bibitem{Gasper} G.~Gasper, Positive sums of the classical orthogonal polynomials, \emph{SIAM J. Math. Anal.} \textbf{8} (1977), 423--447.
\bibitem{Hartman76} P.~Hartman, Completely monotone families of solutions of $n$-th order linear differential equations and infinitely divisible distributions, \emph{Ann. Scuola Norm. Sup. Pisa Cl. Sci. (4)} \textbf{3} (1976), 267--287.
\bibitem{Hartman79} P.~Hartman, Uniqueness of principal values, complete monotonicity of logarithmic derivatives of principal solutions, and oscillation theorems, \emph{Math. Ann.} \textbf{241} (1979), 257--281.
\bibitem{Hornung} V.~Hornung, Regular polygons from constant sums of powers of distances: a proof of the Nikolov--Rafailov conjecture for every number of points, Zenodo, December 2026, doi:10.5281/zenodo.25603672.
\bibitem{Khandhawit} T.~Khandhawit, Constant sums of powered distances on a circle and the Nikolov--Rafailov conjecture, preprint, arXiv:2612.15239 (December 2026).
\bibitem{KN} T.~Khandhawit and N.~Nikolov, Constant sums of powers of distances on a circle, preprint, Zenodo, 17 December 2026, doi:10.5281/zenodo.25335617.
\bibitem{Ledger} A proof of the Nikolov--Rafailov conjecture by triangularly tapered transforms, folder \texttt{conjectures/khandhawit-powered-distance} of the repository \texttt{https://github.com/vinnor/proof-ledger}, 15 December 2026.
\bibitem{NR11} N.~Nikolov and R.~Rafailov, On the sum of powered distances to certain sets of points on the circle, \emph{Pacific J. Math.} \textbf{253} (2011), 157--168.
\bibitem{NR} N.~Nikolov and R.~Rafailov, On extremums of sums of powered distances to a finite set of points, \emph{Geom. Dedicata} \textbf{167} (2013), 69--89.
\bibitem{SSV} R.~L.~Schilling, R.~Song and Z.~Vondra\v{c}ek, \emph{Bernstein functions}, 2nd ed., De Gruyter, Berlin, 2012. % number of the theorem to be checked in the book
\bibitem{Shmalo} Y.~Shmalo, Constant powered-distance sums on a circle: regular polygons with at most eighteen vertices, preprint, Zenodo, 3 December 2026, doi:10.5281/zenodo.24787840."""))


def main():
    out = src
    problems = []
    md5 = hashlib.md5(src.encode("utf8")).hexdigest()
    print("paper/proof.tex md5", md5, "(as reviewed)" if md5 == "e457df79af8c913f325bb8f22a461e0e" else "(CHANGED since the review: check every block)")
    for name, a, b, new in E:
        na = out.count(a)
        if na != 1:
            problems.append(f"{name}: START occurs {na} times")
            continue
        i = out.index(a)
        j = out.find(b, i)
        if j < 0:
            problems.append(f"{name}: END not found")
            continue
        out = out[:i] + new + out[j + len(b):]
        print(f"  replaced: {name}")
    out = out.replace("% NOTE: details marked \"to be verified\" must be checked against the sources before circulation.\n", "")
    code = "\n".join(re.sub(r"(^|[^\\])%.*$", r"\1", ln) for ln in out.split("\n"))
    cites = {k.strip() for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", code) for k in m.group(1).split(",")}
    bibs = re.findall(r"\\bibitem\{([^}]+)\}", code)
    labels = re.findall(r"\\label\{([^}]+)\}", code)
    refs = set(re.findall(r"\\(?:eq)?ref\{([^}]+)\}", code))
    for k in sorted(cites - set(bibs)):
        problems.append("citation without bibitem: " + k)
    for k in sorted(set(bibs) - cites):
        problems.append("bibitem never cited: " + k)
    for k in sorted(refs - set(labels)):
        problems.append("undefined label: " + k)
    for k in sorted({x for x in labels if labels.count(x) > 1}):
        problems.append("label defined twice: " + k)
    if len(bibs) != len(set(bibs)):
        problems.append("duplicate bibitem")
    depth = 0
    for ch in re.sub(r"\\[{}\\]", "", code):
        depth += (ch == "{") - (ch == "}")
    if depth:
        problems.append(f"braces do not balance: {depth}")
    stack = []
    for m in re.finditer(r"\\(begin|end)\{([^}]+)\}", code):
        if m.group(1) == "begin":
            stack.append(m.group(2))
        elif not stack or stack.pop() != m.group(2):
            problems.append("environment mismatch at " + m.group(0))
    if code.count("$") % 2:
        problems.append("odd number of $")
    for word in ("was known for small $n$ only", "Rafailov in 2012", "to be verified"):
        if word in code:
            problems.append("old wording still present: " + word)
    print(f"  {len(E)} blocks, {len(bibs)} bibliography items, {len(cites)} cited keys, {len(set(labels))} labels, {len(refs)} referenced labels")
    if len(sys.argv) > 1:
        if os.path.realpath(sys.argv[1]).startswith(os.path.realpath(os.path.join(HERE, "..", "..", "paper"))):
            sys.exit("refusing to write into the paper folder")
        with open(sys.argv[1], "w", encoding="utf8") as fh:
            fh.write(out)
        print("  repaired copy written to", sys.argv[1])
    print("RESULT:", "PASS - all blocks apply, citations and labels resolve" if not problems else "FAIL\n  " + "\n  ".join(problems))
    return not problems


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
