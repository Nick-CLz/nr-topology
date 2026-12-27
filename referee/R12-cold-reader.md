# Referee report R12-cold-reader: complete reading of `paper/main.tex`

## Verdict

**Correct with minor fixes.** I read all 1497 lines twice, in order, and derived the proofs again by hand, with computer algebra for the longer identities. I found **no false theorem, no wrong proof step and no gap**. The attribution of the main theorem is clear in the title, the header of Theorem 1.1 and l. 69-70. Every issue below is of level *minor* or *typo*: a few sentences of the abstract, the introduction and Section 1.4 do not agree with what the paper says elsewhere, the outline omits the proof of Theorem 1.3, some letters clash, and 22 displays are wider than the text block; three of them would run off the page.

Line numbers refer to `paper/main.tex` (1497 lines, state of 27 December 2026); numbers of theorems and equations are those LaTeX will print. Every quotation that has a replacement was checked by program to occur exactly once in the source. All replacements, except those marked "LaTeX only", were applied together to a temporary copy, which passed `code/check_latex.py` and typeset without errors in KaTeX with no display too wide. The exact pairs (old, new) are in `code/referee/R12-cold-reader_fixes.py` (option `--show`), the displays in `code/referee/R12-cold-reader_displays.py`.

## What I checked, and how

**Mathematics (PROVED: derived again by hand).** Lemmas 2.1-2.3; Proposition 3.1; the proof of Theorem 1.2 from Proposition 4.1; (14)-(26), Lemmas 5.2 and 5.3 and Theorem 5.1 for every N, from the quadratic transformation and the formulas of Clausen and Whipple as quoted; the integrating factor, the signs of r and q and the summation by parts in Proposition 5.4; Lemma 6.1, Proposition 6.2; Theorem 7.1, Lemma 7.2 (a)-(d) with the sign of the contour integral, Remark 7.3, Theorems 7.4 and 1.1, and the derivation of Theorem 1.1 from the theorem quoted from [KN]; all of Section 8; in Section 9: Proposition 9.2, Lemma 9.3, the case n <= 4 (constants 2/3 and 2/9), the Toeplitz criterion with its rounding, Lemmas 9.4-9.8, 9.10-9.13, Proposition 9.9 with (57), Remark 9.14, and all of Section 9.6 (bijection, (59), the four cases of Lemma 9.15, both parts of Theorem 1.5); Remarks 10.1-10.3.

**EXACT (computer algebra or rational arithmetic).**
- `_sec2to5.py`: (12), (14)-(17), (24)-(26), Theorem 5.1 for six values of lambda and N <= 6, Lemma 5.3 for s <= 6 with symbolic gamma, both formulas and the discriminant in the proof of Proposition 5.4, Remark 5.5. ((6) and the value h_k(0): NUMERICAL, errors below 2e-24.)
- `_sec9_symbolic.py`: (41)-(48), every step of Lemma 9.5, Lemma 9.6, the closed forms of Lemma 9.8, (55), every number in Lemma 9.13, (m-13)/(6(m+1)) in Remark 9.14, mu_j in (57), (59) for n <= 8.
- The part `shifts` of `code/check_proof.py`, the only computation on which a proof depends: I read its code (outward rounding, row sums including the diagonal, Bareiss elimination) and agree that it proves the claim of Section 9.2; it runs in 7 s and reports 8 to 373 intervals for n = 3..29, in agreement with "at most 373".

**NUMERICAL.**
- `_toeplitz.py`: the criterion of Section 9.2 for n = 3..29 with g_k from the recurrence of Lemma 9.4 and eigenvalues in double precision; smallest accepted margin 7.4e-7, rounding about 1e-14. For n = 30 the smallest eigenvalue of T(0.745) is -6.84e-4, as l. 963 claims.
- `_numeric.py`: Lemma 7.2 to 1.2e-9 in three cases; Lemmas 9.5 and 9.6 at 400 random points with 40 digits, all margins positive; the last sentence of Remark 6.3 (quotient 0.990, 0.998, 0.999 for p = 10, 40, 160).
- `_claims.py`: the inequality of Lemma 9.13 is violated for 4 <= m <= 13 and not for 14 <= m <= 30, as Remark 9.14 says; cosine sums of one and of two interpolated factors (see C3); identity of Remark 10.3 to 7e-16.

**References inside the paper.** I compared every `\ref` and `\eqref` with its target (`_refs.py`): none points to a wrong place. The labels eq:Mexp, eq:Q, eq:T, eq:Y, eq:calV, eq:first, eq:slack, lem:inversion, rem:threshold and sec:decomp, sec:fourier, sec:intro, sec:pair, sec:proof, sec:remarks are never used; this is harmless.

**Abstract, outline, attribution, production note, LaTeX.** By reading against the theorems and against each other; results in the next section. Display widths were measured with KaTeX fonts (`_widths.py`). After forming my opinion I compared Remark 10.4 with `code/check_proof.py`: the ranges for Theorem 5.1, Proposition 5.4, the a_j, Theorem 7.1 (n <= 14), Lemmas 9.5, 9.6, 9.8, 9.13, (57) and Theorem 1.5 agree with the program.

## Issues

Priority: no sentence claims that this paper proved the conjecture first; the only place that could be misread is the heading of Section 7 (A7). What needs care are sentences that blur what was known when the proof was found, or that give no credit on the spot.

### A. Attribution

**A1** (abstract, l. 37; minor). "These works" are the "several preprints" of the sentence before; after reading l. 64-67 one counts those of Shmalo and Khandhawit among them. But l. 69 and l. 1457 say that these two were known, and the paired test, Proposition 3.1, comes from them (l. 285), which the abstract does not say. Also "Like the earlier proofs it establishes the positivity of a pair kernel" says more than Section 1.4, which states only that all known proofs "use a test built from the Fejer kernel" (l. 187).

```latex
% paper: We give another proof, which was found without knowledge of these works, and we claim no priority for the theorem. Like the earlier proofs it establis ... air kernel built from the Fej\'er kernel. We derive it from two facts.
We give another proof and claim no priority for the theorem. It was found with knowledge of the partial results of Shmalo and of Khandhawit, from which we take the paired Fej\'er test, but without knowledge of the complete proofs.
Like the complete proofs known to us it uses a test built from the Fej\'er kernel; what has to be shown is the positivity of a pair kernel. We derive it from two facts.
```

**A3** (sec:intro, l. 70; minor). "it leads to further results: ... Theorem 1.4": l. 139 says that the argument breaks down there, and l. 140 that the proof for n >= 30 follows [KN]. And "its main steps are different from those of [KN]" should not stand without the remark of l. 193 that the route is close to [AFTD].

```latex
% paper: because its main steps are different from those of~\cite{KN}, and because it leads to further results: Theorem~\ref{thm:cosine}, Theorem~\ref{thm:topo ... tion to the earlier proofs is described in Section~\ref{sec:relation}.
because its main steps are different from those of~\cite{KN} (they are close to those of~\cite{AFTD}), and because of the further results in Theorems~\ref{thm:cosine}, \ref{thm:topology}, \ref{thm:negshift} and~\ref{thm:topneg}; for $n\ge30$ the proof of Theorem~\ref{thm:negshift} uses a method of~\cite{KN}. The relation to the earlier proofs is described in Section~\ref{sec:relation}.
```

**A4** (sec:relation, l. 187; minor). "The following steps of our proof are also contained in earlier texts, which we did not know when the proof was found" is followed by "The paired kernel ..." and, as last item, by a method taken knowingly from [KN] (l. 198). A reader can conclude that the paired test was found independently.

```latex
% paper: The following steps of our proof are also contained in earlier texts, which we did not know when the proof was found.
The paired test itself (Proposition~\ref{prop:criterion}) was taken from \cite{Shmalo} and~\cite{Khandhawit}. The steps of the proof of Theorem~\ref{thm:main} that are described in the next three paragraphs are also contained in texts which we did not know when the proof was found.
```

**A5** (sec:relation, l. 194; minor). Real exponents and shifts H >= 0 are an addition to [AFTD] only; [KN] has both (l. 66).

```latex
% paper: What we add in these sections is the general Theorem~\ref{thm:cosine}, the case of real exponents and of shifts $H\ge0$, an explicit formula
What we add to~\cite{AFTD} in these sections is the general Theorem~\ref{thm:cosine}, the case of real exponents and of shifts $H\ge0$ (which \cite{KN} treats by a different method), an explicit formula
```

**A6** (sec:relation, l. 198; minor). Section 1.4 does not mention that the integrating factor of Section 5.4 also comes from [KN]; l. 529 does.

```latex
% paper: Section~\ref{sec:negative} was written after we had read~\cite{KN}.
Section~\ref{sec:negative} was written after we had read~\cite{KN}. The integrating factor in the second proof of Proposition~\ref{prop:Q} (Section~\ref{sec:elementary}) is also taken from there.
```

**A7** (sec:proof, l. 656; minor). This heading is the one place where a reader who skips the introduction can take Theorem 1.1 for the main theorem of this paper.

```latex
% paper: \section{Proof of the main theorem}\label{sec:proof}
\section{Proof of Theorem~\ref{thm:main}}\label{sec:proof}
```

**A8** (thm:kernel, l. 662; minor). Theorem 7.1 has no word of credit, although l. 67 and l. 189 say that the positivity of the kernel is proved in [KN]. Insert after the theorem (the last sentence is the addition):

```latex
% paper: \ \ge\ F_n(\theta)\qquad\text{for all }\theta\in\RR . \end{equation} \end{theorem}
\ \ge\ F_n(\theta)\qquad\text{for all }\theta\in\RR .
\end{equation}
\end{theorem}

Together with Lemma~\ref{lem:f0} this inequality gives the positivity of the pair kernel, which was proved before, by a different method, in~\cite{KN}; see Section~\ref{sec:relation}.
```

**A10** (abstract, l. 44; minor). "this" can mean the range of shifts, the topological description, or both, and the method is not credited, although l. 1200 says "we took the method from there".

```latex
% paper: For $n\ge30$ this is proved by Poisson summation and an integrating factor, applied to
The positivity of the pair kernel for these shifts is proved for $n\ge30$ by a method of Khandhawit and Nikolov, Poisson summation with an integrating factor,
applied to
```

**A11** (sec:products, l. 1200; minor). Conflicts with l. 201, "This is not a claim that they are new".

```latex
% paper: What is new is that it is applied to the functions
Here it is applied to the functions
```

**A13** (sec:relation, l. 193; minor). l. 1462 says that [AFTD] is quoted from summaries of its files, so "from the Lean source" claims too much. (The comparison with [AFTD] in l. 382 rests on the same summaries.)

```latex
% paper: As far as we can tell from the Lean source, that proof
As far as we can tell from summaries of the Lean source, that proof
```

**A14a-A14b** (thm:main, l. 77, 86; minor). According to l. 65 and l. 192 the works [Hornung, AFTD, Ledger] prove the conjecture for H = 0 (AFTD: "integer exponents"); the paper does not say that they contain the second statement, on real p > n-1. And only the first statement is the conjecture or its extension by Bosuwan.

```latex
% paper: \begin{theorem}[Khandhawit and Nikolov~\cite{KN}; for $H=0$ also \cite{Hornung,AFTD,Ledger}]
\begin{theorem}[Khandhawit and Nikolov~\cite{KN}; the first statement for $H=0$ also in \cite{Hornung,AFTD,Ledger}]
```
```latex
% paper: The case $H=0$ is the conjecture of Nikolov and Rafailov, and the case $H\ge0$ is Bosuwan's extension.
The first statement is the conjecture of Nikolov and Rafailov if $H=0$, and Bosuwan's extension of it if $H\ge0$.
```

**A12** (eq:cosine, sec:relation, rem:second, l. 108, 189, 198, 740; minor). Lemma 3 of [KN] is described with the powers `(m^2-\nu)^j` in l. 108 and 740, but with `(p^2-k^2)^i` and `(p^2-k^2)^\ell` in l. 189 and 198. State it once, exactly as in [KN], for instance in l. 108, and refer to that place in the other lines. I have not seen [KN] and cannot say which form is right.

**A9** (sec:intro, l. 67; minor, optional). The same is said of the present paper only at the very end (l. 1463).

```latex
% paper: none of these texts has been peer reviewed yet.
none of these texts has been peer reviewed yet; neither has the present paper.
```

### B. Abstract against theorems

**B1** (abstract, l. 34; minor). For n = 1 the exponent is 0 and the sum is constant for every x_1; all theorems assume n >= 2.

```latex
% paper: Let $x_1,\dots,x_n$ be points of the plane, not all at the origin. If
Let $n\ge2$, and let $x_1,\dots,x_n$ be points of the plane, not all at the origin. If
```

**B2** (abstract, l. 39; minor). Continuity on the closed interval (Theorem 1.2) is missing, and without it the sentence is false. Counterexample: n = 2, phi = 0 on [0,1), phi(1) = 1; the sum is cos(theta), which is -1 at theta = pi.

```latex
% paper: for every function $\varphi$ that is completely monotone up to order $n-1$ on $(0,(n-1)^2)$ the cosine sum
for every continuous function $\varphi$ on $[0,(n-1)^2]$ that is completely
monotone up to order $n-1$ in the interior the cosine sum
```

**B3a-B3c** (abstract, l. 36, 41, 42; minor). Two unclear phrases ("the most general result"; "polynomials, for which we give two proofs"). In the third sentence the solutions must be ordered n-tuples: as point sets modulo rotation and scaling there is exactly one solution, not (n-1)!. Moreover the section depends on H and on the norm (Theorem 1.3(i)).

```latex
% paper: the most general result, for the sums
the most general of these results, for the sums
```
```latex
% paper: The second fact reduces to one family of trigonometric polynomials, for which we give two proofs:
The second fact reduces to the nonnegativity of one family of trigonometric polynomials, for which we give two proofs:
```
```latex
% paper: modulo rotation and scaling the solutions are the $(n-1)!$ nondegenerate zeros
for every $H\ge0$ and every value of the norm the
solutions, as ordered $n$-tuples $(x_1,\dots,x_n)$ modulo rotation, are the $(n-1)!$ nondegenerate zeros
```

### C. Outline (Section 1.3) and statement of results

**C1** (sec:squares paragraph of the outline, l. 175; minor). The outline has no word on the proof of Theorem 1.3 and does not mention Section 8, although l. 181 refers to "the arguments that prove Theorem 1.3". Add after the paragraph:

```latex
% paper: A second, elementary proof of \eqref{eq:Qintro} is given in Section~\ref{sec:elementary}.
A second, elementary proof of \eqref{eq:Qintro} is given in Section~\ref{sec:elementary}.

Theorem~\ref{thm:topology} is proved in Section~\ref{sec:topology}. After a change of variables the systems with $H\ge0$ form a family over $(0,1]\times(0,1)$, which extends to the closed square $[0,1]^2$.
The limiting systems on the boundary are treated by the paired test and Theorem~\ref{thm:cosine} as well, or by Newton's identities, and regular $n$-gons are nondegenerate zeros of every system of the family.
Parts (ii) and (iii) follow from these facts by compactness, and the indices in part (i) by deformation to the holomorphic system $\sum_ja_j^{\,k}=0$, $1\le k\le n-1$.
```

**C2** (thm:negshift, l. 140; minor). Section 9.2 treats n <= 4 by a direct estimate, without Toeplitz matrices.

```latex
% paper: For $n\le29$ we use positive definite Toeplitz matrices, and for $5\le n\le29$ a computation in exact arithmetic (Section~\ref{sec:negative}).
For $n\le4$ a direct estimate suffices, and for $5\le n\le29$ we use positive definite Toeplitz matrices and a computation in exact arithmetic (Section~\ref{sec:toeplitz}).
```

**C3** (outline, l. 178; minor). Too strong. Proposition 9.9 is stated for J >= 2 and n >= 30. For one factor the assertion is false for n = 3: there the sum at theta = pi is `\tilde\beta_0-\frac43\tilde\beta_1=-\frac43z^2+O(z^3)`, z = C^2/4, which is negative for small C (PROVED from (42)); at C = 1.2 it is -0.048 (NUMERICAL; also negative for n = 4).

```latex
% paper: the cosine sums of all products of the interpolated logarithmic derivatives are nonnegative.
the cosine sums of all products of at least two interpolated logarithmic derivatives are nonnegative.
```

**C5** (outline, l. 177; minor). The parity of g_k in C does not depend on whether C < 2; what changes at C = 2 is that the two kinds no longer belong to one family of solutions. The equation depends on k. That the method works for n >= 30 only is said four lines later.

```latex
% paper: For $C<2$ the polynomials $g_k$ are, alternately, even and odd solutions of a second-order equation. We replace the logarithmic derivatives
The polynomials $g_k$ solve a second-order equation with the parameter $k^2$. They are even functions of $C$ if $m-k$ is even and odd functions if $m-k$ is odd, and for $C<2$ the two kinds belong to two different families of solutions.
For $n\ge30$ we replace the logarithmic derivatives
```

**C4a-C4d** (outline, sec:relation, l. 171, 177, 189, 194; minor). Symbols used before their definition: Q_j (l. 192 names "our Q_j in (3)", but (3) has no name; defined in l. 325), c_k (defined in l. 204) and C_1 > C_2 > 0, h_k (defined in l. 216), lambda (defined in l. 360).

```latex
% paper: \sum_{|k|\le m-j}(n-|k|)\binom{m-|k|}j\binom{m+|k|}j\,e^{ik\theta}\ \ge0\qquad(0\le j\le m).
  Q_j(\theta):=\sum_{|k|\le m-j}(n-|k|)\binom{m-|k|}j\binom{m+|k|}j\,e^{ik\theta}\ \ge0\qquad(0\le j\le m).
```
```latex
% paper: the kernel to be studied is $\mathcal V=\cosh(m\tau)+2\sum_{k=1}^mc_k\cosh(L_k)\cos k\theta$ with $L_k=\log\bigl(g_k(C_1)/g_k(C_2)\bigr)$ and $\tau=\log(C_1/C_2)$, where
the kernel to be studied is $\mathcal V=\cosh(m\tau)+2\sum_{k=1}^m(1-\frac kn)\cosh(L_k)\cos k\theta$ with $L_k=\log\bigl(g_k(C_1)/g_k(C_2)\bigr)$, $\tau=\log(C_1/C_2)$ and $C_1>C_2>0$, where
```
```latex
% paper: in the form of a Riccati integral equation for $h_k'/h_k$.
in the form of a Riccati integral equation for $h_k'/h_k$, where $h_k$ is the function \eqref{eq:hk}.
```
```latex
% paper: for all real parameters $\lambda>1$ (formulas
for all real $\lambda>1$ in the family $T_N^\lambda$ of Section~\ref{sec:squares}, to which $Q_j$ belongs with $\lambda=j+1$ (formulas
```

**C6** (outline, l. 166; minor). Theorem 1.2 alone does not give V > 0: the constant term cosh(p log(r/s)) has to be compared with cosh L_0, which is Lemma 2.3.

```latex
% paper: and Theorem~\ref{thm:cosine} gives the positivity of $V$.
and Theorem~\ref{thm:cosine}, together with a comparison of the constant terms (Lemma~\ref{lem:f0}), gives the positivity of $V$.
```

**N1** (sec:intro, l. 87; minor). "if only the Fourier coefficients ... vanish" can be read as "only if" or as a wish.

```latex
% paper: for real $p\ge n-1$, if only the Fourier coefficients of orders $1,\dots,n-1$ of the function in question vanish, then $x$ is a regular $n$-gon; and $H$
for real $p\ge n-1$ it suffices to assume that the
Fourier coefficients of orders $1,\dots,n-1$ of the function in question vanish; and $H$
```

**C7** (sec:intro, l. 73; minor, optional). The normalization changes H, which matters for the bound H >= -1.

```latex
% paper: After a similarity we may assume that the circle is the unit circle $\TT$.
After a similarity we may assume that the circle is the unit circle $\TT$ (for a circle of radius $R$ the shift $H$ becomes $H/R^2$, so that the condition $H\ge-1$ in Theorem~\ref{thm:negshift} reads $H\ge-R^2$).
```

### D. Clashes of notation within one argument

**D1** (sec:topneg, l. 1364; minor). l. 876 fixes "In this section ... We write a=m/n". In Section 9.6 a is a point of the sphere, and D ((1-ax)/t in Section 9.5, 1+H+|x|^2 here), S (the slack (52), the sphere), beta, rho (4/C^2-1, a norm), sigma (Lemma 9.5, a section) and s also change their meaning without notice.

```latex
% paper: Recall from Section~\ref{sec:topology} that for every real $H$ and every $x\in\CC^n$ the sum
In this subsection the letters $a$, $\beta$, $D$, $S$, $s$, $\rho$ and $\sigma$ no longer have the meaning of Sections~\ref{sec:negkernel}--\ref{sec:products}: as in Section~\ref{sec:topology}, $a$ is a point of the unit sphere $S=S^{2n-1}$, and $\rho$ is the norm of $x$. Recall from Section~\ref{sec:topology} that for every real $H$ and every $x\in\CC^n$ the sum
```

**D2** (eq:riccati, lem:exponent, l. 1010-1105; minor). `v=m^2-\nu` and `\partial_v=-\partial_\nu`: in print the letters v and nu can hardly be told apart, and they occur side by side in (42), in the statement of Lemma 9.5 and in l. 1035, 1093 and 1105. Rename v, for instance to `\Delta`, which is free in Section 9.

**D3** (eq:ranges, l. 1346; minor). In this proof sigma is the function of Lemma 9.5 (l. 1346) and the sum of the sigma_j (l. 1338, 1349).

```latex
% paper: $\partial_\nu\varepsilon=-\partial_\nu\sigma/\sigma^2>-\varepsilon/(m^2-\nu)$
$\partial_\nu\varepsilon=-\partial_\nu\sigma(\zeta_j;\nu)/\sigma(\zeta_j;\nu)^2>-\varepsilon/(m^2-\nu)$
```

**D4a-D4d** (sec:toeplitz, rem:second, l. 951, 953, 954, 739; minor). i is the summation index and the imaginary unit in one formula, `(m^2-k^2)^{2i}P_{|k|}^{2i}e^{ik\theta}`; the display of l. 736 is treated in the same way in the file of displays. (In l. 300 and 1439 the index of r_i, theta_i meets `e^{-ik\theta_i}`; there it is harmless.)

```latex
% paper: \mathcal V(C_1,C_2,\theta)=F_n(\theta)+\sum_{i\ge1}\frac1{(2i)!}\sum_{|k|<m}c_{|k|}(m^2-k^2)^{2i}P_{|k|}^{2i}e^{ik\theta} .
  \mathcal V(C_1,C_2,\theta)=F_n(\theta)+\sum_{q\ge1}\frac1{(2q)!}\sum_{|k|<m}c_{|k|}(m^2-k^2)^{2q}P_{|k|}^{2q}e^{ik\theta} .
```
```latex
% paper: for the function $(m^2-\nu)^{2i}$, the trigonometric polynomial $\vartheta\mapsto\sum_{|k|<m}c_{|k|}(m^2-k^2)^{2i}e^{ik(\theta+\vartheta)}$ is nonnegative.
for the function $(m^2-\nu)^{2q}$, the trigonometric polynomial $\vartheta\mapsto\sum_{|k|<m}c_{|k|}(m^2-k^2)^{2q}e^{ik(\theta+\vartheta)}$ is nonnegative.
```
```latex
% paper: the inner sum above is $\sum_{j,l}\alpha_j\bar\alpha_l\,P_{|j-l|}^{2i}$.
the inner sum above is $\sum_{j,l}\alpha_j\bar\alpha_l\,P_{|j-l|}^{2q}$.
```
```latex
% paper: with $2i$ factors $g$ and normalized convolutions. By Theorem~\ref{thm:cosine} for the functions $(p^2-\nu)^{2i}$ all $S_{2i}$ are nonnegative, and \e ... $ with nonnegative coefficients, the nonnegativity of $S_{2i}$ is also
with $2q$ factors $g$ and normalized convolutions. By Theorem~\ref{thm:cosine} for the functions $(p^2-\nu)^{2q}$ all $S_{2q}$ are nonnegative, and \eqref{eq:toshow} follows.
Since $(p^2-\nu)^{2q}$ is a polynomial in $m^2-\nu$ with nonnegative coefficients, the nonnegativity of $S_{2q}$ is also
```

**D5a-D5b** (sec:evensol, l. 1022, 1035; minor). "the derivative of 1-epsilon is ..." (l. 1049, 1065, 1067, 1105) means C d/dC, not d/dC. And "We recall": the formula has not occurred before.

```latex
% paper: Indeed, at the smallest zero of $f$ we would have $\dot f\le0$.
Indeed, at the smallest zero of $f$ we would have $\dot f\le0$. In the proofs of the next two lemmas ``the derivative'' of a function $f$ of $C$ always means $\dot f$.
```
```latex
% paper: We recall that $\dot\rho=-2(\rho+1)$.
We note that $\dot\rho=-2(\rho+1)$.
```

### E. Sentences that are ambiguous, imprecise, or had to be read twice

**E1** (prop:negative, l. 914; minor). l = |log(r/s)| does not depend on H, so V does not depend on H "through l".

```latex
% paper: The kernel $V(r,s,\theta)$ depends on $H$ only through $\ell\ge\tau$ and through the numbers $C(r)$, $C(s)$.
The kernel $V(r,s,\theta)$ depends on $r$, $s$ and $H$ only through $\ell$ and the numbers $C(r)$, $C(s)$, and $\ell\ge\tau$.
```

**E2-E3** (sec:negative, sec:evensol, l. 872, 966; minor). Section 9 also proves Theorem 1.5; and "the rest of this section" contains Section 9.6, which is about something else.

```latex
% paper: In this section we prove Theorem~\ref{thm:negshift}. For $n=2$
In this section we prove Theorems~\ref{thm:negshift} and~\ref{thm:topneg}. For $n=2$
```
```latex
% paper: In the rest of this section we prove Theorem~\ref{thm:kernelneg} for $n\ge30$.
In Sections~\ref{sec:evensol}--\ref{sec:products} we prove Theorem~\ref{thm:kernelneg} for $n\ge30$.
```

**E4** (prop:negative, l. 898; minor). The proof environment follows the sentence on Theorem 1.4 and looks like its proof.

```latex
% paper: Theorem~\ref{thm:negshift} follows from Proposition~\ref{prop:negative} and Theorem~\ref{thm:kernelneg}. \begin{proof}
Theorem~\ref{thm:negshift} follows from Proposition~\ref{prop:negative} and Theorem~\ref{thm:kernelneg}.

\begin{proof}[Proof of Proposition~\ref{prop:negative}]
```

**E5** (sec:negkernel, l. 916; minor). The parenthesis proves the claim only for small C. It is true for every C < 2 and n >= 3, with a reason that is no longer (PROVED and EXACT, `_claims.py`): from g_m = 1, g_{m-1} = mC, g_{m-2} = m + m(m-1)C^2/2 the second divided difference at the nodes (m-2)^2, (m-1)^2, m^2 is `(C^2-4)/(2(2m-1)(2m-3)((m-1)C^2+2))`. Moreover the equation depends on k, so one should say "families of solutions".

```latex
% paper: then belong to two different solutions of a differential equation, and the numbers $\beta_k(C)$ are not the values at $\nu=k^2$ of a function of $\nu$ ... $C\to0$ they tend to $0$ if $m-k$ is even and to $1$ if $m-k$ is odd).
then belong to two different families of solutions of a
differential equation, and the numbers $\beta_k(C)$ are not the values at $\nu=k^2$ of a function of $\nu$ whose derivatives alternate in sign: as $\beta_m=0$, $\beta_{m-1}=1$ and $\beta_{m-2}=2(m-1)C^2/((m-1)C^2+2)$, the second divided difference of these numbers at the nodes $(m-2)^2,(m-1)^2,m^2$ has the sign of $C^2-4$, while for such a function it would be nonnegative.
```

**E6** (sec:toeplitz, l. 957; minor). For C = 2 the matrix of the preceding sentence is not positive definite but has rank one; the conclusion holds for the reason given in the replacement.

```latex
% paper: For $C=2$ we have $\beta_k(2)/(m^2-k^2)=\frac1{2m-1}<\frac1m$, with the same conclusion.
For $C=2$ these numbers are all equal to $\frac1{2m-1}<\frac1m$, so that $T(2)$ is the sum of a positive semidefinite matrix and a positive multiple of $I$.
```

**E7** (sec:topology, l. 771; minor). "the rigidity theorem" and "rigidity" are not defined.

```latex
% paper: combines the rigidity theorem with two further facts: regular $n$-gons are nondegenerate solutions, and rigidity persists in the limits
combines Theorem~\ref{thm:main} with two further facts: regular $n$-gons are nondegenerate solutions, and they remain the only solutions
in the limits
```

**E8a-E8e** (thm:topology, l. 73, 117, 131, 112, 119; minor). "set of vertices ... listed in any order" is a set and a tuple at once, while l. 82 says that x in C^n "is a regular n-gon"; "solutions", "labelled" and "number of solutions" are not explained; a point of CP^{n-1} is a class up to scaling and rotation.

```latex
% paper: We write \emph{regular $n$-gon} for the set of vertices of a regular $n$-gon of positive radius centred at the origin, listed in any order (for $n=2$: two points $x,-x$ with $x\ne0$).
We call $x=(x_1,\dots,x_n)\in\CC^n$ a \emph{regular $n$-gon} if $x_1,\dots,x_n$ are, in some order, the
vertices of a regular $n$-gon of positive radius centred at the origin (for $n=2$: $x_2=-x_1\ne0$); to stress that the order matters
we also say \emph{labelled} regular $n$-gon.
```
```latex
% paper: \item For every $H\ge0$ and $\rho>0$, the solutions $x$ of norm $\rho$ correspond, modulo rotation, to the zeros of a
\item Let $H\ge0$ and $\rho>0$. The solutions of norm $\rho$, that is, the $x\in\CC^n$ with $\|x\|=\rho$ for which the sum in Theorem~\ref{thm:main} is constant, correspond, modulo rotation, to the zeros of a
```
```latex
% paper: the number of solutions is equal to the Euler number of the bundle:
the number of solutions of given norm, modulo rotation, is equal to the Euler number of the bundle:
```
```latex
% paper: and up to rotation with a point of $\CC P^{n-1}$.
and up to positive scaling and rotation with a point of $\CC P^{n-1}$.
```
```latex
% paper: they are the labelled regular $n$-gons, each is nondegenerate
they are the classes of the labelled regular $n$-gons of norm $\rho$, each is nondegenerate
```

**E9** (thm:negshift, l. 139; minor). "consists in" is too much; "the argument that proves Theorem 1.1" is ours, not that of [KN]; "solutions of a differential equation" as in E5.

```latex
% paper: the proof consists in the positivity of a pair kernel. But for $-1\le H<0$ the radial functions of the problem belong to two different solutions of a ... tion, and the argument that proves Theorem~\ref{thm:main} breaks down.
the proof rests on the positivity of a pair kernel. But for $-1\le H<0$ the radial functions of the problem belong to two different families of solutions of a differential equation, and our argument for Theorem~\ref{thm:main} breaks down.
```

**E10** (rem:second, l. 735; minor). Doubled "and" in a sentence of four lines.

```latex
% paper: by the theorems of Tonelli and Fubini, and $\mathcal G(k^2)$, $k\in\ZZ$, are the Fourier coefficients
by the theorems of Tonelli and Fubini. So the numbers $\mathcal G(k^2)$, $k\in\ZZ$, are the Fourier coefficients
```

**E11a-E11b** (rem:hartman, l. 651, 652; minor). t is the independent variable of Hartman's equation two lines above. The last sentence states an unproved asymptotic relation without error term, which is not used; mark it as heuristic.

```latex
% paper: with $t=\coth y$ the equation becomes Legendre's equation
in the variable $\coth y$ the equation becomes Legendre's equation
```
```latex
% paper: For large $p$ and fixed $\kappa_0=\sqrt\nu/p$ the function $\chi(y;\nu)$ is close to $p\sqrt{\kappa_0^2+\sinh^{-2}y}$.
As a heuristic guide, which is not used below: for large $p$ and fixed $y$ and $\kappa_0=\sqrt\nu/p$, the quotient of $\chi(y;\nu)$ and $p\sqrt{\kappa_0^2+\sinh^{-2}y}$ is close to $1$.
```

**E12a-E12b** (sec:remarks, l. 1427, 1428; minor). The sentence does not say why the extremal property forces the weights; "zero mode" is not used elsewhere.

```latex
% paper: are forced: a nonnegative trigonometric polynomial of degree at most $n-1$ with mean value $1$ has value at most $n$ at $\theta=0$, with equality only for $F_n$.
are forced: the proof of Proposition~\ref{prop:criterion} needs a nonnegative trigonometric polynomial $1+2\sum_{k=1}^{n-1}c_k\cos k\theta$ with the value $n$ at $\theta=0$, and by a classical theorem of Fej\'er such a polynomial has at most the value $n$ there, with equality only for $F_n$.
```
```latex
% paper: makes the zero mode of $V$ larger than
makes the constant term of $V$ larger than
```

**E13a-E13d** (sec:remarks, rem:threshold, prop:square, sec:squares, l. 1436, 1360, 818, 382; minor). "of this kind" refers to "an explicit value"; the strict inequality for n <= 29 has another reason (Section 9.2); the set A is not named; "nor the remaining real values" lacks its noun.

```latex
% paper: An explicit identity of this kind, which however does not by itself bound
An explicit identity that points in this direction, but does not by itself bound
```
```latex
% paper: The strict inequality in Theorem~\ref{thm:kernelneg} comes from $S>0$ alone.
For $n\ge30$ the strict inequality in Theorem~\ref{thm:kernelneg} comes from $S>0$ alone.
```
```latex
% paper: Proposition~\ref{prop:criterion} with $f_k(r)=r^k(\beta+(1-\beta)r^2)^{m-k}$ and $w(r)=r^m$.
Proposition~\ref{prop:criterion} with $\mathcal A=(0,\infty)$, $f_k(r)=r^k(\beta+(1-\beta)r^2)^{m-k}$ and $w(r)=r^m$.
```
```latex
% paper: nor the remaining real values of $\lambda$.
nor the nonnegativity for the remaining real values of $\lambda$.
```

### F. Missing references for classical facts

The numbers in this list are from my memory and must be checked by the author (level: minor).

- F1, l. 108: Bernstein's theorem: D. V. Widder, *The Laplace Transform*, Princeton 1941, Chapter IV.
- F2, l. 236: the integral of (2-2cos psi)^p cos(k psi): [DLMF, (5.12.5)].
- F3, l. 953-954: theorems of Fejer and Riesz and of Schur: e.g. R. A. Horn and C. R. Johnson, *Matrix Analysis*, 2nd ed., Section 7.5, for the Schur product theorem.
- F4, l. 865: "the Euler number, which is the sum of the indices": R. Bott and L. W. Tu, *Differential Forms in Algebraic Topology*, Theorem 11.17.
- F5, l. 1427: the extremal property of F_n: L. Fejer, *Ueber trigonometrische Polynome*, J. reine angew. Math. 146 (1916), 53-82.

**F6** (lem:stieltjes, rem:second, l. 731; minor). The paper mentions the Herglotz representation only in passing. The core of Lemma 7.2 is the classical representation of the Weyl-Titchmarsh function of a half-line Schroedinger operator, with the spectral density expressed by the Jost function (I checked the identification: `-\chi(y;-\lambda)=\psi'/\psi`, spectral parameter lambda = -nu). A textbook on Schroedinger operators can be cited.

```latex
% paper: the formula in part (c) is its Herglotz representation.)
the formula in part (c) is its Herglotz representation. In the language of spectral theory $-\chi(y;-\lambda)$ is the Weyl--Titchmarsh function of the operator $-d^2/dv^2+p(p+1)\sinh^{-2}v$ on $[y,\infty)$ with Dirichlet condition at $y$, and $(s+p^2)\,\varrho_y(s)$ is its spectral density, expressed in the classical way by the Jost function.)
```

### G. Computer checks (Remark 10.4) and "How this paper was produced"

Both are clear and neutral in tone and agree with l. 69 and l. 198. Points to improve:

**G1** (note on production, l. 1462; minor). The two lists of references "read" and "quoted from summaries" omit [AAR], [AskeyGasper], [DLMF], [FieldsWimp], [Gasper] and [HartmanWatson]. What is known about them, and that an erratum to [Hartman76] exists, stands only in a comment of the source (l. 1466-1475), which readers do not see.

```latex
% paper: are quoted from summaries of their web pages and files made by such runs.
are quoted from summaries of their web pages and files made by such runs. Of the classical sources, the formulas from \cite{DLMF} were taken from such summaries, \cite{AAR} is quoted from memory (the number of the theorem was confirmed through papers that cite it), and for \cite{AskeyGasper}, \cite{FieldsWimp}, \cite{Gasper} and \cite{HartmanWatson} only the bibliographic data were checked. An erratum to \cite{Hartman76} exists (same volume, p.~725), which we have not seen; no proof in this paper depends on \cite{Hartman76} or \cite{Hartman79}.
```

**G2** (sec:toeplitz, l. 961; minor). l. 1445 says that a computer is used only for 5 <= n <= 29, and n = 3, 4 were settled in l. 942-946.

```latex
% paper: For every $n$ with $3\le n\le29$ we have covered
For every $n$ with $5\le n\le29$ (and, as a check, for $n=3,4$) we have covered
```

**G3-G4** (note on production, l. 1457, 1460; minor). Two sentences that I had to read twice.

```latex
% paper: working at the request of the author on material in which, of the recent literature, only the preprints \cite{Shmalo} and \cite{Khandhawit} were taken into account.
working at the request of the author. Of the recent literature, the material from which it started took only the preprints \cite{Shmalo} and \cite{Khandhawit} into account.
```
```latex
% paper: then examined the links of the argument as they were set down in a working note;
then examined the single steps of the argument, as set down in a working note;
```

**G5** (rem:computer, l. 1446; minor). Part of a proof depends on a program, so the paper should name it. Please also say where it can be obtained (ancillary files or address of the repository).

```latex
% paper: All programs accompany the paper.
All programs accompany the paper; the certificate for $5\le n\le29$ is computed by \texttt{check\_proof.py shifts}, which finds the intervals adaptively and prints their numbers.
```

### H. LaTeX

No undefined macro, no missing package, no unbalanced delimiter, no unknown reference; I expect the file to compile (no TeX system was available to try).

**H1** (layout; minor). With 11pt, A4 and margins of 1.15in the text is 431pt = 39.4em wide. Measured with KaTeX fonts, 22 of the 149 displays are wider; excess in pt by line:

248 (41), 412 (7), 419 (139), 462 (67), 506 (16), 564 (38), 633 (24), 754 (81), 784 (6), 882 (68), 943 (55), 1052 (164), 1076 (54), 1114 (35), 1152 (36), 1164 (52), 1291 (17), 1297 (17), 1317 (61), 1333 (8), 1373 (78), 1400 (143).

The margin is 83pt, so **l. 419, 1052 and 1400 would be cut off at the edge of the page**. Lines 435, 736, 796 and 976 fit only with compressed spacing. The reading copy `paper/main.pdf` hides this, because the browser shrinks every page to the widest display: its text is printed at 8.65pt instead of the 10.6pt set in `code/render_paper.js`. Line-broken versions of all 26 displays are in `code/referee/R12-cold-reader_displays.py`; with them all displays fit. I compared them with the originals by program: only line breaks and spacing differ, except that l. 736 uses the index q (see D4), l. 784 has the word "where", l. 882 states the range 0 <= k <= m, and l. 796 leaves the range of k to the text (H1b). The two worst ones:

```latex

% l. 1052
\[
\begin{aligned}
  \rho\,\dot f_1&=\frac{2v\rho(\rho+1)}{(\rho+c_0)^2}-v+\frac{\rho v^2}{(\rho+c_0)^2}+\frac{(2m-1-\rho)\,v}{\rho+c_0}\\
  &=\frac{v\,\bigl[\rho\,(v+2m+1-3c_0)+c_0(2m-1-c_0)\bigr]}{(\rho+c_0)^2}=\frac{v\,\bigl[\rho\,v+c_0(4m-4)/3\bigr]}{(\rho+c_0)^2}>0 .
\end{aligned}
\]
% l. 1400
\[
\begin{aligned}
  V(r,r',\theta)&=\cosh(m\ell)-1+F_n(\theta)+2\,(\cosh\tau-1)\sum_{m-k\ \mathrm{odd}}c_k\cos k\theta\\
  &\ge\cosh(m\ell)-1-m\,(\cosh\ell-1)\ \ge\ (m^2-m)(\cosh\ell-1)>0 ;
\end{aligned}
\]
```

**H1b** (eq:Phi, l. 795; minor). Only together with the new version of the display in l. 796.

```latex
% paper: For $a\in\CC^n$ and real $\alpha,\beta$ define
For $a\in\CC^n$, real $\alpha,\beta$ and $1\le k\le m$ define
```

**H2** (preamble, l. 29; minor, LaTeX only). The date changes with every run, although the paper discusses dates and priority.

```latex
% paper: \date{\today}
\date{27 December 2026}
```

**H3** (sec:toeplitz, l. 939; typo, LaTeX only). Mathematics in a heading gives hyperref warnings and the bookmark "n29". (`code/render_paper.js` does not know the command.)

```latex
% paper: \subsection{Proof of Theorem~\ref{thm:kernelneg} for $n\le29$}\label{sec:toeplitz}
\subsection{Proof of Theorem~\ref{thm:kernelneg} for \texorpdfstring{$n\le29$}{n <= 29}}\label{sec:toeplitz}
```

**H4a-H4c** (bibliography, l. 1478, 1482, 1491; typo, LaTeX only). Addresses in \texttt cannot be broken and run into the margin; hyperref provides \url. (`code/render_paper.js` does not know it.)

```latex
% paper: \texttt{https://rainwangphy.github.io/aftd-platform/blog/2026-12-15-op-3583-7/}; source files at \texttt{https://github.com/rainwangphy/aftd-platform}.
\url{https://rainwangphy.github.io/aftd-platform/blog/2026-12-15-op-3583-7/}; source files at \url{https://github.com/rainwangphy/aftd-platform}.
```
```latex
% paper: \texttt{https://dlmf.nist.gov}
\url{https://dlmf.nist.gov}
```
```latex
% paper: \texttt{https://github.com/vinnor/proof-ledger}
\url{https://github.com/vinnor/proof-ledger}
```

**H5** (proof of lem:stieltjes, l. 726-727; typo). The proof ends with a display, so the box stands alone on the next line; put `\qedhere` before `\]`.

## What I could not verify

- The contents, theorem numbers and dates of the cited works ([KN], [AFTD], [Hornung], [Ledger], [Shmalo], [Khandhawit], [Hartman76], [Hartman79], [NR], [NR11], [BR], [Bosuwan], [DLMF], [AAR]); I had no access to them. My remarks on attribution compare statements of the paper with each other. The formulas quoted from [DLMF] and [AAR] were tested through their consequences (16), (24)-(26) and Theorem 5.1 (EXACT).
- Compilation with a real TeX system. Widths come from KaTeX metrics, which differ slightly from those of TeX.
- In Remark 10.4: the checks for n up to 9000 (the default run of the program stops at n = 4000), and the programs "written independently in the course of the refereeing" (Sturm sequences for m <= 60; (32) for n <= 12), which I was not allowed to read.
- The history told in "How this paper was produced".

Note on the ground rules: one read-only `git status` was run by oversight while the displays were tested; no other git command, and no file of others was changed.
