# R13-credit: what the paper says about other work

Object: `paper/main.tex` (1497 lines). Scripts of this run: `code/referee/R13-credit_aftd.py`, `code/referee/R13-credit_prior.py` (both pass, together under 3 seconds).

## Verdict: correct with minor fixes

- No quoted theorem, proposition, lemma, remark or formula number is wrong. No description of a cited work contradicts its source in a way that touches a proof.
- Lemma 3 of Khandhawit and Nikolov (KN) is proved exactly as the paper says, by Poisson summation and an integrating factor. The credit for the case n >= 30 is adequate.
- Not found in any source: the results on negative shifts H >= -1 with the counterexamples for H < -1, the statement on indices and the Euler number, the linear stability estimate that is uniform in x and H, the closed formula for kappa_i, the lower bound with a power of cos(theta/2), Theorem thm:fourier for real exponents and for negative H.
- The history and the list "We have not found the following in the literature" need corrections. Three public repositories contain earlier results that the paper does not mention (issues 1-3), the discrete form of Theorem thm:cosine is contained in the AFTD lemmas (issue 4), and Section sec:toeplitz uses an argument of Khandhawit without saying so (issue 5). The remaining points are wording and bibliography.

## 0. How the sources were read

- PDFs cannot be read as text by the fetch tool. I read the copies that this tool stores, with a PDF text extractor that is already installed: KN, Khandhawit (both papers), Shmalo, BR, Bosuwan, NR (arXiv version), NR11 (arXiv and journal version), Hartman76 with its erratum, Hartman79 (relevant pages as images).
- Web pages, Lean files and repository notes (AFTD, Hornung, Ledger, and the three repositories of issues 1-3) were read through the reader model of the fetch tool, the decisive ones two or three times with different questions. They are not first-hand readings.
- Labels: PROVED = derived by hand here; EXACT = exact arithmetic in one of the two scripts; NUMERICAL = floating point; READ = comparison with the source.

## 1. Source by source

**KN** (Zenodo 25335617, 17 December 2026, v1.0, no newer version). READ in full.
- Theorem 1 is as quoted in line 66: H >= 0, real exponent different from 0, points not at the centre, repetitions allowed.
- Lemma 3: with p >= 1 an integer and x_k = p^2 - k^2, the cosine sums with weights 1 - k/(p+1) of polynomials in x_k with nonnegative coefficients are nonnegative. The proof takes f(t) = (1-a|t|)(1-t^2)^l, shows that g = -f' - 2l t f is nonnegative and decreasing, obtains the monotonicity of e^{s^2/(4l)} times the cosine transform, and ends with Poisson summation. So lines 140, 198, 459, 529 and 1200 are accurate. Lemmas lem:poisson and lem:if are the steps of KN for the factors A_j = 1 - x^2 (PROVED by comparison, lambda = 2l).
- Lemma 4: Riccati integral equation and successive approximation. Convergence is shown for k >= 1 only; for k = 0 an upper bound is used (issue 11).
- Line 86 (thm:main follows from KN) and lines 108-109 (equivalence with Bernstein's theorem): PROVED. Line 740: correct.
- Not in KN: negative H, the version with derivatives, topology. KN cites the AFTD text of 15 December.

**Khandhawit** (arXiv:2612.15239v1, submitted 9 December 2026, 16:21 UTC; only version). READ. n <= 606, the closed disc, Propositions 3.3 and 3.4, the question in Section 6: lines 64, 65, 285 correct. Section 4.1 and Lemma 4.1 contain the Toeplitz argument (issue 5). Their equation (9) already has the constant term cosh((n-1)log(r/s)) (issue 10).

**Shmalo** (Zenodo 24787840, 3 December 2026; the repository of the paper shows no later mathematical change). READ. Theorems 1.2 and 1.3, test at an outermost point: lines 64, 131, 285 correct as descriptions of their text.

**NR11** (Pacific J. Math. 253 (2011), 157-168): Remark 2.3 stands on p. 161 of the journal version. **NR** (Geom. Dedicata 167 (2013), 69-89): Conjecture 1, Propositions 1 and 2. READ. Lines 56, 61 correct.

**BR** (ScienceAsia 43 (2017), 267-274): Theorem 1, Proposition 1, the special cases with unequal norms. **Bosuwan** (Thai J. Math. 18 (2020), no. 4, 1841-1855): Conjecture 2.2, Theorem 2.3, Corollaries 2.4, 2.5, parallel planes. READ in full. Lines 61, 62, 157, 265 correct (for the word "due" see issue 9).

**Hornung** (Zenodo 25603672). Exists; type "Software", publication date 9 December 2026, record created 25 December 2026, version 1.0.0. Complete proof for every n and H = 0, public as a pull request on 9 December 2026, 12:53 UTC, that is before the arXiv submission of Khandhawit and before every other complete proof (issue 6). No shifts.

**AFTD** (15 December 2026). Title, date, main theorem (H = 0, integer p >= 2, repetitions allowed) correct. Lines 192, 193, 333, 382 agree with the Lean statements `op3583_trig_test`, `op3583_planar_comparison`, `op3583_newton_cosh`, `op3583_autocorrelation_nonneg`. EXACT: the test polynomials are positive multiples of the Q_j (m <= 14), and the squares are those of C_i^{(j/2+1)}(cos(theta/2)). READ: the comparison lemma covers lambda = 2 and real lambda >= 3, as line 382 says. Overlap with thm:cosine: issue 4. A stronger text of 17 December: issue 8.

**Ledger** (commit of 15 December 2026, 19:35 UTC, no author named): exists, title correct, H = 0, p = n-1, distinct points. Line 190 correct.

**Hartman76** (Ann. SNS Pisa (4) 3 (1976), 267-287): Theorem 1.1 and the Legendre example on p. 272, READ; the erratum (vol. 3 no. 4, p. 725) was read and is harmless for the paper. **Hartman79**: Theorem 3.1, pp. 262-263, READ. Remark rem:hartman is accurate (PROVED: t = coth y gives Legendre's equation). Page range: issue 13. **HartmanWatson**: data correct, text not read.

**FieldsWimp, AskeyGasper, Gasper, AAR**: data correct. Gasper's own later accounts (arXiv:math/9307210 and the article of 1990) confirm the description of the method in lines 174-175 and the occurrence of the same squares; the article of 1990 contains eq:clausen as its formula (5.4). Theorem 3.3.3 of AAR is Whipple's transformation (confirmed by arXiv:1208.3342 and one more citing text). For FieldsWimp see issue 12. **DLMF** (15.8.18), (16.12.2), (16.4.14): numbers and contents correct, READ.

## 2. The opposite direction

| Item of the paper | Found? |
|---|---|
| Theorem thm:cosine, finitely many derivatives | The discrete form follows from two AFTD lemmas (issue 4). Formulation with derivatives: not found |
| Closed formula for kappa_i, all real lambda > 1 | Not found |
| Lower bound with a power of cos(theta/2) | Not found |
| Theorem thm:fourier (only orders up to n-1) | For H >= 0 and integer p contained in the argument of [S] (issue 2). Real p, and H < 0: not found |
| Nondegeneracy of regular n-gons | For H = 0 in [L], with the computation of Lemma lem:nondeg; stated in [S] (issue 3) |
| Exactly (n-1)! zeros, index +1, Euler number | Not found. The number (n-1)! occurs in [L] as a Bezout number of a frozen system (issue 3) |
| Stability for every n | For H = 0, radii in a fixed annulus, with a square root: [S] (issue 3). Linear and uniform: not found |
| Range H >= -1, counterexamples for H < -1, Theorem thm:topneg | Not found. All sources have H >= 0 only |
| Newer versions, new texts after 17 December 2026 | No new versions. A Lean proof of 25 December (open-math-agents, PR 369342) that credits AFTD; Zenodo 25575286 (23 December) on polytopes. Neither concerns the new results |

The three repositories, found through the commit search of GitHub:

- **[M]** `github.com/mxym/math`, folder `research/nr-powered-distance-rigidity`, merged on 19 November 2026, 04:23 UTC (commit made and signed by GitHub).
- **[L]** `github.com/jacksundaynature/lts-stopped-targets`, file `mo-234062.md`, commit of 5 December 2026.
- **[S]** `github.com/FlareZ123/sniper`, folder `problems/nikolov-rafailov-circle-rigidity`, notes `radial-classes-agent7`, `riccati-fejer-complete-agent37`, `shifted-powers-rigidity-agent37`, `independent-review-agent116`, commits of 11 and 12 December 2026 (unsigned; last push to the repository on 19 December).

They are produced by AI systems and not refereed, like AFTD and Ledger, which the paper does cite.

Checks of what they contain:
- [S], shifted theorem: true. PROVED from KN: for integers d >= n-1 the cosine sums of (d^2-k^2)^i with the weights 1-k/n follow from Lemma 3 of KN because d^2-k^2 = (d^2-m^2)+(m^2-k^2). Its identity for the first power is confirmed for n <= 16 (EXACT).
- [S], stability: true. PROVED from the identity in line 1439 and V >= cosh(d tau) - cosh(B tau) >= (d^2-B^2) tau^2/2 with B = max b_0 < d. 4000 random configurations agree (NUMERICAL).
- [L], Theorem C: true. PROVED: in the notation of Lemma lem:nondeg, A = a_k+b_k and B = a_k-b_k, so that A_k B_{n-k} + A_{n-k} B_k = 2(a_k a_{n-k} - b_k b_{n-k}) > 0. EXACT for n <= 14 and five radii; rank 2n-2 for n <= 9 (NUMERICAL).
- [M]: for n <= 18 its test function is K(r,R,theta) of line 299 with R the largest norm (EXACT, n <= 12). In the part on the disc the constant term 1 is replaced by f_0(r)/f_0(R).

## 3. Issues (all minor or typo)

**1. Lines 64, 157-158, 285: the directed Fejer test and the first partial results are older than Shmalo's text.**
Line 64: "In December 2026 the conjecture was settled. Shmalo~\cite{Shmalo} proved the shifted conjecture for $n\le18$"; line 285: "The following criterion is due to Shmalo~\cite{Shmalo} (in a directed form, applied to an outermost point)". [M], two weeks earlier, has the same test at the point of largest norm (its phrase: "Apply this at S=R≤1"). It proves H = 0 for n <= 18, and for every n the case |x_j| <= sqrt(1+H) with H >= 0.
Fix, line 64: insert before "Shmalo": "A text in the repository~\cite{MathRepo} of 19 November 2026 proved, for distinct points, the case $H=0$, $n\le18$, and for every $n$ and $H\ge0$ the case in which $|x_j|\le\sqrt{1+H}$ for all $j$ (for the unit circle)." and write "In November and December 2026". Line 158: "due to~\cite{MathRepo} and Shmalo (directed form) and to Khandhawit (paired form)". Line 285: "The following criterion is due to~\cite{MathRepo} and Shmalo~\cite{Shmalo} (in a directed form, applied to an outermost point) and Khandhawit ...".

**2. Lines 65-69, 77, 190, 200: a proof for every n and H >= 0 from 12 December 2026 is missing.**
[S] has the kernel with the constant term cosh(d log(r/s)), the Riccati integral equation, approximation by polynomials in d^2-k^2 with nonnegative coefficients, and the cosine sums of the powers: the scheme of KN, five days earlier (the cosine sums are treated differently, by Fourier transforms with a finite exact check). The companion note covers H >= 0 and integer exponents d >= n-1 for n >= 3 distinct points: constant sums occur only for d = n-1 and regular n-gons. It says: "Use the first D=n-1 Fourier equations of constancy". So the parenthesis in line 200, "(for $H\ge0$ it can probably also be obtained by the method of~\cite{KN})", can be replaced by a fact. New in KN, compared with [S], are real exponents, repeated points and the short proof of the cosine lemma.
Fix, line 65: see issue 6. Line 190: "For $H=0$ the text~\cite{Ledger} proceeds along similar lines, and so do the notes~\cite{Sniper}, which also treat $H\ge0$ with integer exponents." Line 200: "Theorem~\ref{thm:fourier} for real exponents and for negative $H$ (for $H\ge0$ and integer $p$ the argument of~\cite{Sniper} also uses only the Fourier coefficients of orders up to $n-1$)".

**3. Lines 131, 200-201, 776-790, 865, 1436: parts of Theorem thm:topology occur in earlier texts.**
Line 200: "We have not found the following in the literature: ... Theorem~\ref{thm:topology}". Nondegeneracy for H = 0 and every n is Theorem C of [L], with the computation of Lemma lem:nondeg; [S] states it on 11 December. [L] also notes that the system with frozen values |a_j| is homogeneous "with (N−1)! projective solutions (Bézout; confirmed by the counts below)". [S] has a stability estimate for every n (H = 0, radii in a fixed annulus, error of the order of the square root of the defect), which is the use of the identity that line 1436 calls for.
Fix, line 201: "Theorem~\ref{thm:topology}, except that for $H=0$ the nondegeneracy of the regular $n$-gons is proved in~\cite{Stopped}, where the number $(n-1)!$ occurs as a B\'ezout number, and that~\cite{Sniper} contains a weaker estimate for $H=0$ and points in a fixed annulus;". Line 131, after the sentence on Shmalo: "For $H=0$, every $n$ and points in a fixed annulus an estimate with a square root is contained in~\cite{Sniper}." Before Lemma lem:nondeg: "For $H=0$ the following is proved by the same computation in~\cite{Stopped}."

**4. Lines 109, 194, 200: the overlap of Theorem thm:cosine with AFTD is understated.**
Line 194: "What we add in these sections is the general Theorem~\ref{thm:cosine}"; line 200: "Theorem~\ref{thm:cosine} for functions with finitely many derivatives". `op3583_newton_nonneg` is stated for arbitrary data: if the test sums over the Newton products are nonnegative and the initial divided differences of f are nonnegative, then sum w_j f_j >= 0. Put x_j = m^2-(m-j)^2 and w_j = 2c_{m-j}cos((m-j)theta) for j < m, w_m = 1. The test sums are then j!^2 Q_j/n, nonnegative by `op3583_trig_test`. This gives (eq:cosine) for every phi whose divided differences at m^2, (m-1)^2, ..., 0 alternate; thm:cosine follows by the mean value theorem for divided differences. PROVED; the identities are EXACT for m <= 9. What remains new in Sections 4-6 is the formulation with derivatives, real exponents, shifts, the formula for kappa_i and the lower bound.
Fix, line 193 (end): "The Lean development also contains the interpolation argument in general form: \texttt{op3583\_newton\_nonneg} states that $\sum_jw_jf_j\ge0$ for all data with nonnegative divided differences as soon as the test sums $\sum_jw_j\prod_{l<k}(x_j-x_l)$ are nonnegative. Together with $Q_j\ge0$ (\texttt{op3583\_trig\_test}) it gives \eqref{eq:cosine} for every $\varphi$ whose divided differences at $m^2,(m-1)^2,\dots,0$ alternate in sign, and Theorem~\ref{thm:cosine} follows by the mean value theorem for divided differences." Line 194: "What we add in these sections is the formulation with derivatives, the case of real exponents ...". Line 200: "the formulation of Theorem~\ref{thm:cosine} with derivatives (its discrete form is contained in the lemmas of~\cite{AFTD}, see above)".

**5. Lines 140, 948-954 (sec:toeplitz): credit to Khandhawit is missing.**
"We claim that $\mathcal V>0$ if $T(C)$ is positive definite for all $C>0$." The scheme (integrate a Toeplitz matrix of logarithmic derivatives, Fejer-Riesz, entrywise cosh, Schur's product theorem) is Section 4.1 and Lemma 4.1 of Khandhawit. T(C) is that matrix in the variable log C with the k-th diagonal divided by m^2-k^2 (EXACT for m <= 8). Hornung also uses positive definite Toeplitz matrices and integer arithmetic, for n <= 30.
Fix, before "We claim": "The argument is a weighted form of that of Khandhawit~\cite[Section~4.1 and Lemma~4.1]{Khandhawit}, whose Toeplitz matrix has the entries $m$ on the diagonal and $h_k'/h_k$ off it; here the $k$-th diagonals are divided by $m^2-k^2$, which is possible by Theorem~\ref{thm:cosine}. Hornung~\cite{Hornung} also uses positive definite Toeplitz matrices and integer arithmetic, for $n\le30$." In sec:relation: "\emph{Toeplitz matrices.} The argument of Section~\ref{sec:toeplitz} is a weighted form of Khandhawit's~\cite[Section~4]{Khandhawit}, who used it for $H=0$ and $n\le606$."

**6. Lines 65, 69: the order of the complete proofs.**
"Proofs for every $n$ and $H=0$ were then given by Hornung~\cite{Hornung} and by the AFTD project". The word "then" is not right: Hornung's proof was public some hours before Khandhawit's submission and is the first complete one known to me.
Fix, line 65: "The first complete proof for every $n$ and $H=0$ that we know of is that of Hornung~\cite{Hornung}, with a formalization in Lean; it was made public on 9 December 2026 (and deposited on Zenodo on 25 December). The notes~\cite{Sniper}, dated 12 December, contain a proof for $n\ge3$ distinct points, for $H\ge0$ and integer exponents $p\ge n-1$. Further proofs for $H=0$ were given on 15 December by the AFTD project~\cite{AFTD}, also with a formalization in Lean, and in~\cite{Ledger}." Line 69: after "is a theorem of Khandhawit and Nikolov" add "(for $H=0$ it was proved before by Hornung; for distinct points and integer exponents see also~\cite{Sniper})".

**7. Line 77 (header of thm:main): the second statement is credited too widely.**
"Khandhawit and Nikolov~\cite{KN}; for $H=0$ also \cite{Hornung,AFTD,Ledger}". The theorem includes "if $p>n-1$ is a real number, then ... is not constant". Hornung and Ledger treat only p = n-1, AFTD and [S] only integer exponents.
Fix: "[Khandhawit and Nikolov~\cite{KN}; the first statement for $H=0$ also in \cite{Hornung,AFTD,Ledger}, and for distinct points in~\cite{Sniper}]".

**8. Lines 36, 64-67, bibliography: two related texts are missing.**
"the most general result, for the sums ..., is due to Khandhawit and Nikolov" holds in the plane. For H = 0 and integer exponents the AFTD text of 17 December 2026 announces, with Lean, the bound and the case of equality in all dimensions, that is Conjecture 4.3 of arXiv:2612.17520, whose planar case of equality is the conjecture.
Fix: line 36 "the most general result in the plane"; after line 67: "For $H=0$ and integer exponents Khandhawit~\cite[Conjecture~4.3]{Khandhawit2} proposed a generalization to all dimensions, whose planar case of equality is the conjecture; a proof with a formalization in Lean was announced by the AFTD project on 17 December 2026~\cite{AFTD2}."

**9. Lines 157, 265: origin of the system (second-hand, to be checked before a change).**
"for $p=n-1$ this system is due to Bosuwan and Ruengrot". According to Hornung's history the system for H = 0 was posed as MathOverflow question 234062 on 19 March 2016; BR was received in June 2017. The formal statement file of that question (open-math-agents) shows the system of BR. The page itself is not open to the fetch tool.
Fix, after opening the page: "this system is in ... Bosuwan and Ruengrot; for $H=0$ it was posed as a question on MathOverflow (no.~234062) in March 2016".

**10. Lines 286, 1428: the weight r^p.**
"with the weight $w(r)=r^p$ it is also the starting point of~\cite{KN}"; "The choice $w(r)=r^p$, which is also the one of~\cite{KN}". The weight r^{n-1} is already in Proposition 3.3 and equation (9) of Khandhawit.
Fix, line 286: "with the weight $w(r)=r^p$, which for $p=n-1$ is already in~\cite[Proposition~3.3 and (9)]{Khandhawit}, it is also the starting point of~\cite{KN}"; line 1428: "which is also the one of~\cite{Khandhawit} and~\cite{KN}".

**11. Lines 108, 189: two descriptions that are slightly too wide.**
Line 189: "work with the same kernel $V$". In KN p is an integer and the weights are 1-k/(p+1) with orders 1..p; this is V of the paper only for p = n-1. The approximation of h_k'/h_k is proved for k >= 1 only.
Fix, line 189: "work with the same kernel $V$ (for integer $p$ and with the weights $1-k/(p+1)$, which is our kernel for $p=n-1$)" and "for $k\ge1$" before "$h_k'/h_k$ is a limit". Line 108, after "who prove it by Fourier analysis": "; for exponents $j\ge2$ it is also proved in~\cite{Ledger}, and it follows from the lemmas of~\cite{AFTD} described in Section~\ref{sec:relation}".

**12. Line 460: Fields and Wimp or Verma.**
"This is a special case of the expansion formulas of Fields and Wimp~\cite{FieldsWimp}". Their formula has hypergeometric parameters; the form with arbitrary sequences alpha_s, beta_s, which is literally (eq:expansion), is due to Verma (quoted by Gasper in 1990 as equation (6.1)). For finitely many nonzero terms the paper's sentence can be defended, so this is a matter of precision.
Fix: "This is the expansion formula of Fields and Wimp~\cite{FieldsWimp} in the form with arbitrary sequences due to Verma~\cite{Verma}; here is a direct proof."

**13. Lines 1486 and 1472 (typo).** Hartman79: "257--282"; the printed first page gives 257-281, and the last page is 281. Fix: "257--281".

**14. Line 1488: Hornung's entry.** "preprint with a Lean~4 development, Zenodo, December 2026". Fix: "software record with a Lean~4 development, version 1.0.0, Zenodo, 9 December 2026 (deposited 25 December 2026), doi:10.5281/zenodo.25603672; repository \texttt{https://github.com/muhuuh/nikolov-rafailov-lean}."

New entries for the bibliography:

```latex
\bibitem{AFTD2} AFTD (Auto-Formalizing Theoretical Domains), Constant power distance sums obey the spherical Fisher bound in every dimension and at every order, research note OP-3583 with a Lean~4 development, 17 December 2026, \texttt{https://rainwangphy.github.io/aftd-platform/blog/2026-12-17-op-3583-2/}.
\bibitem{Khandhawit2} T.~Khandhawit, Constant distance potentials, cross-polytopes and tight spherical 5-designs, preprint, arXiv:2612.17520 (2026).
\bibitem{MathRepo} A regular polygon from a constant powered-distance sum (no author named), repository \texttt{https://github.com/mxym/math}, folder \texttt{research/nr-powered-distance-rigidity}, 19 November 2026.
\bibitem{Sniper} Nikolov--Rafailov circle rigidity (notes of an autonomous research project, no author named), repository \texttt{https://github.com/FlareZ123/sniper}, folder \texttt{problems/nikolov-rafailov-circle-rigidity}, 11--12 December 2026.
\bibitem{Stopped} Note on the problem MO~234062 (no author named), repository \texttt{https://github.com/jacksundaynature/lts-stopped-targets}, file \texttt{mo-234062.md}, 5 December 2026.
\bibitem{Verma} A.~Verma, Certain expansions of the basic hypergeometric functions, \emph{Math. Comp.} \textbf{20} (1966), 151--157.
```

If they are added, line 1462 should say that these texts, too, are quoted from summaries of their files.

## 4. Optional remarks (not issues)

- Line 61 could mention that NR11 reports a verification for n = 4 without proof.
- Line 174: the combination of Clausen's formula with the expansion of Fields and Wimp is already in G. Gasper, Positivity and special functions, in Theory and Application of Special Functions (R. Askey, ed.), Academic Press 1975, 375-433.
- Line 1427: the extremal property of F_n is a classical theorem of Fejer.
- Line 1462 does not say how AAR, AskeyGasper, DLMF, FieldsWimp, Gasper and HartmanWatson were checked; only the source comment before the bibliography does.
- Source comment, lines 1473-1475: the erratum of Hartman76 has now been read (harmless), and Theorem 3.3.3 of AAR is confirmed.

## 5. Lines checked and found accurate

56, 61, 62, 64 and 65 (contents of the cited texts), 66, 67, 86, 108-109, 131, 140, 157 (content), 173-175, 187, 189-190 (with issue 11), 192-193, 196, 198, 265, 285 (as descriptions), 333, 382, 404, 441, 491, 529, 649-652, 740, 1200, 1459, and all bibliographic data except issues 13 and 14.

## 6. Not verified

- Original texts of Gasper 1977, Askey-Gasper, Fields-Wimp, Verma, Hartman-Watson and AAR (secondary sources only); journal version of NR.
- MathOverflow questions 227009 and 234062 (closed to the fetch tool; not circumvented).
- The Lean code was not compiled. AFTD, Hornung, Ledger, [M], [L], [S] were read through a reader model. The AFTD proof of 17 December was not checked.
- Dates of unsigned commits are those set by the committer. When the repositories [L] and [S] became public is not known to me; both are public now, and their last pushes were on 5 and 19 December.
- That something does not occur in the literature cannot be proved. MathSciNet, zbMATH and code search on GitHub were not available.
- The statements of the paper on its own production (lines 69, 1456-1463).

## 7. URLs read

- zenodo.org/records/ 25335617, 25603672, 24787840, 24516799, 25575286; zenodo.org/api/records (searches)
- arxiv.org: 2612.15239, 2612.17520, 1108.4652, 1211.2975, 1208.3342, 1905.10406, 2202.08911, math/9307210, math/9603217, math/0505215, math/0607823; export.arxiv.org/api (searches)
- rainwangphy.github.io/aftd-platform/blog/ (index) and the posts 2026-12-15-op-3583-3, 2026-12-15-op-3583-7, 2026-12-17-op-3583, 2026-12-17-op-3583-2, 2026-12-26-op-3853; the declaration pages of the op3583 lemmas; github.com/rainwangphy/aftd-platform (Lean files Op3583*, commits, audit commit of 16 December)
- github.com/muhuuh/nikolov-rafailov-lean (README, HISTORY, PROOF, SOURCES), github.com/muhuuh/open_math_solved
- github.com/vinnor/proof-ledger (files and commits)
- github.com/lefttosolve2/open-math-agents: pull requests 228662, 238412, 369342, issues 352733, 374696, statement file mo-234062.lean
- github.com/mxym/math: pull request 145, commit 14bcafe, files README, PROOF, SOURCES, WITNESS-LIMIT; CONTENTS, SOLVED_PROBLEMS
- github.com/jacksundaynature/lts-stopped-targets: commit d1ae8c4, mo-234062.md
- github.com/FlareZ123/sniper: README, folder problems/nikolov-rafailov-circle-rigidity (all ten notes except one, ShiftBoundaries96.lean), its commits, record on Bosuwan's Conjecture 2.2
- github.com/yspennstate/circle-distance-power-sums, github.com/12fn/polygon-charge-equilibria, github.com/the-omega-institute/trureturing (two commits), github.com/blakestone-x/math (one commit), github.com/TauCetiProject/TauCeti/pull/62558; api.github.com (searches for commits, issues, repositories)
- scienceasia.org (abstract and PDF of BR); science.mahidol.ac.th and mathematics.sc.mahidol.ac.th (publication lists); math.bas.bg (list of citations of Nikolov, 2021)
- numdam.org: ASNSP_1976_4_3_2_267_0, ASNSP_1976_4_3_4_725_0; eudml.org/doc/163265; gdz.sub.uni-goettingen.de (Hartman79); geodesic.mathdoc.fr (Hartman79)
- dlmf.nist.gov: 15.8, 16.4, 16.10, 16.12, 18.38; sites.math.northwestern.edu/~george/preprints/usesymbolic/usesymb.pdf (Gasper 1990); cambridge.org (Canad. Math. Bull. 25 (1982)); dcce.ibilce.unesp.br/~dimitrov/papers/main.pdf
- research.draconitic.com/paper/awxevnwtnaew1, globalresearchspace.com/space?star=W7252673248 (index pages of arXiv:2612.15239)
- Bosuwan 2020 and the journal version of NR11: published PDFs, read from copies stored by the fetch tool. Not reachable: the site of the Thai J. Math., zbmath.org, ams.org, link.springer.com, epubs.siam.org, projecteuclid.org, mathoverflow.net
