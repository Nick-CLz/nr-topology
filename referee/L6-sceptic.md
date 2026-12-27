# L6-sceptic

This checker returned its report as a structured result and wrote no file. The text below was saved from that result by the coordinator, unchanged except that paths of this computer were removed and the parts were given headings.

**Verdict:** correct with minor fixes

## Summary

Theorem thm:limits is stated correctly and completely. I re-derived both proofs and Remark rem:three and found no error; computer tests agree. The systems E_k(.;H) with H >= -1 belong to the class as Part A says, and the degree is exactly n-1-k. One interpretation is misleading: Part A quotes the degree bound but does not say that part (ii) ignores it. For n=5 the bound alone already gives rigidity, by the paper's own Proposition prop:criterion, while for n=60 there are counterexamples that respect it (certified in interval arithmetic), so "we do not know" can be replaced by facts. The other points are editorial: a second "last result", g_k against G_k, reused letters in Section 8.4, and credit for earlier work on n=3 and n=4. A web search found no source for the theorem or for the counting argument for n=3. I did not write referee/L6-sceptic.md, because the standing instructions of this agent thread forbid report files; its content is in the fields below.

## Issues

1. **minor** — where: Part A, last paragraph: "By part (ii), for $n\ge5$ the rigidity theorem does not follow from ... and the fact that the $g_k$ are polynomials with nonnegative coefficients. One has to use more about these polynomials, for instance a relation between the $g_k$ with different $k$"; Part B after the proof of (ii): "we do not know whether part (ii) remains true with this bound on the degrees"

   Description: This is the most important point. The sentences are true but misleading. Part A begins by stating deg g_k <= n-1-k, so a reader will think that (ii) covers this property. It does not: in my runs of the construction the smallest degree for n=5 was 759375, against the bound 3. For n=5 the degree bound is exactly the 'more' that is needed, and no relation between different k is used. For large n the draft's message is right even with the degree bound. So the open question in Part B can be answered: part (ii) with the bound is false for n=5 and true for n=60 and all multiples of 60. The word 'alone' is also missing after 'does not follow from'.

   Evidence: n=5: f_k(r)/r^4 is a nonnegative combination of powers r^i with |i| <= 4-k, so |L_k| <= (4-k)l with l=|log(r/s)|. With t=cosh l-1 and a_k=max(0,-cos k theta), V >= F_5 + t[8t^3+32t^2+40t+16-(8/5)(4t^2+12t+9)a_1-(6/5)(2t+4)a_2-(4/5)a_3]. The coefficients of t^3, t^2, t are at least 8, 25.6, 18.4; the constant term is >= 4/5 if a_2=0 and > 0.217 if a_2>0 (then a_1<1/sqrt2). Checked exactly at all 8 vertices (script 4). n=60: 24 coordinates at 0.81612582 and 18 conjugate pairs with moduli between 0.949 and 1. Interval arithmetic gives strict sign changes of sum|x_i|^e cos(k arg x_i) over e=k,k+2,...,118-k for all k=1..58 (smallest normalised margin 2.6e-4) and a sign change of the single equation k=59 in one parameter. Direct evaluation with all coefficients positive and degree exactly n-1-k gives residual 6.5e-50 (script 5). Taking all d-th roots of the coordinates, with G_{dk'}(tau)=g_{k'}(tau^d), gives n=60d within the bound.

   Suggested fix: Part A: "By part (ii), for $n\ge5$ the rigidity theorem cannot be deduced from the symmetry of the system, the topology of the bundle, the nondegeneracy of the regular $n$-gons and the fact that the $G_k$ are polynomials with nonnegative coefficients alone. The polynomials in our proof of (ii) have large degrees. If one also uses that $\deg G_k\le n-1-k$, then rigidity does follow for $n=5$, but not for every $n$: for $n=60$ there are counterexamples with this bound (Section~\ref{sec:limits}). So in general one has to use more about these polynomials, for instance a relation between the $G_k$ with different $k$ such as the positivity of the pair kernel."

Part B, in place of the last sentence of the paragraph after the proof of (ii): "The polynomials which belong to $E_k(\cdot\,;H)$ have degree $n-1-k$. With the bound $\deg g_k\le n-1-k$ part (ii) is false for $n=5$. Indeed, let $f_k(r)=r^kg_k(r^2)$, $w(r)=r^4$ and $\ell=|\log\frac rs|$. As $f_k(r)/r^4$ is a combination with nonnegative coefficients of powers $r^i$, $|i|\le4-k$, we have $|L_k|\le(4-k)\ell$ in \eqref{eq:V}. With $t=\cosh\ell-1$ and $a_k=\max(0,-\cos k\theta)$ it follows for $r\ne s$ that \[V(r,s,\theta)\ge F_5(\theta)+t\bigl[8t^3+32t^2+40t+16-\tfrac85(4t^2+12t+9)a_1-\tfrac65(2t+4)a_2-\tfrac45a_3\bigr]>0,\] since the coefficients of $t^3,t^2,t$ in the bracket are positive and its constant term $16-\frac{72}5a_1-\frac{24}5a_2-\frac45a_3$ is at least $\frac45$ if $a_2=0$ and larger than $\frac15$ if $a_2>0$, because then $a_1<\frac1{\sqrt2}$. So Proposition~\ref{prop:criterion} applies. For $n=60$, however, a computation in interval arithmetic yields polynomials of degree $n-1-k$ with positive coefficients for which there is a zero that is not a regular $60$-gon; taking all $d$-th roots of its coordinates one gets examples for $n=60d$."

If the n=60 example is included, Remark~\ref{rem:computer} and the sentence on computation in the outline must mention it.

2. **minor** — where: Part A: "The last result says when this suffices." and main.tex, line before Theorem thm:topneg: "The last result is the topological form of Theorem~\ref{thm:negshift}."

   Description: After insertion the introduction has two 'last results'. Several lists of theorems in main.tex also become incomplete. Apart from this the placement after the paragraph that follows Theorem thm:topneg is sensible: that paragraph says that topology does not exclude cancelling zeros, and Part A continues this question.

   Evidence: Text search in main.tex: line 142 ('The last result is'), line 111 ('third result'), line 133 ('fourth result'); lists of the paper's theorems in lines 70, 183 and 201.

   Suggested fix: Line 142: "The fifth result is the topological form of Theorem~\ref{thm:negshift}." Add Theorem~\ref{thm:limits} to the lists in line 70 (further results), line 183 (proofs that do not depend on computation), line 201 (not found in the literature) and to the note on how the paper was produced.

3. **minor** — where: Part A: "we have $E_k(x;H)=\sum_jx_j^{\,k}g_k(|x_j|^2)$, where $g_k$ is a polynomial of degree at most $n-1-k$ with nonnegative coefficients, and $g_k(0)>0$ if $H>-1$"

   Description: Notation clash inside the introduction. The outline (main.tex line 177) and Section 9 use g_k(C) for the coefficient of w^k in (C+w+1/w)^{n-1}. These are different polynomials, also of degree n-1-k and with nonnegative coefficients. For exactly the functions of Part A the paper already writes G_k(tau) (proof of Theorem thm:topneg, line 1407). The degree is exactly n-1-k, so 'at most' is not needed.

   Evidence: Line 177: 'where $g_k(C)$ is the coefficient of $w^k$ in $(C+w+w^{-1})^{n-1}$'; line 1407: '$E_k(x;H)=\sum_jx_j^{\,k}G_k(|x_j|^2)$'. Exact computation for n=2..10: degree n-1-k with leading coefficient binom(n-1,k), and G_k(0)=binom(n-1,k)(H+1)^{n-1-k} (script 1).

   Suggested fix: "For $H\ge-1$ we have $E_k(x;H)=\sum_jx_j^{\,k}G_k(|x_j|^2)$, where $G_k$ is a polynomial of degree $n-1-k$ with nonnegative coefficients (depending on $H$), and $G_k(0)>0$ if $H>-1$." Keep $g_k$ for the general functions of the theorem and write $G_k$ again in the last two sentences of Part A.

4. **minor** — where: Part A: "Part (i) contains, for $n\le4$, an elementary proof of the first statement of Theorem~\ref{thm:main} and of its extension to $H\ge-1$."

   Description: The claim is justified: with Lemma lem:fourier the reduction to E_1=...=E_{n-1}=0 is elementary, and H=-1 is included because g_k(0)=0 is allowed. But earlier elementary results for these n should be mentioned. For n=3, H=0 the proof of Nikolov and Rafailov also rests on the monotonicity of the weights 1+|x_j|^2. For n=4, H=0 their 2011 paper reports a verification without proof, and the preprint cited as Khandhawit contains a proof by hand.

   Evidence: Read in the extracted text of arXiv:1211.2975, Proposition 2: from p a_1+q a_2+r a_3=0 with p=1+|a_1|^2 etc. it derives (p-1)/(q-1)=(q^2+r^2)/(p^2+r^2), hence p=q=r. Read in arXiv:1108.4652, Remark 2: the conjecture 'has been verified for n = 3 and n = 4'. arXiv:2612.15239, introduction and Example 4.3 (through a web reader): three rational 4x4 Toeplitz matrices, called a hand proof for four points with arbitrary radii. Corollary 2.5 of the extension paper for n=3, H>=0 is known to me only from its citation in doi:10.5281/zenodo.25335617.

   Suggested fix: Add: "For $n=3$ see also \cite[Proposition~2]{NR} ($H=0$), whose proof uses the monotonicity of the weights as well, and \cite[Corollary~2.5]{Bosuwan} ($H\ge0$). For $n=4$ and $H=0$ the statement is reported as verified, without proof, in \cite[Remark~2.3]{NR11}, and a proof by hand is given in \cite[Example~4.3]{Khandhawit}."

5. **minor** — where: Part A: "How much of this can be obtained from topology alone, together with simple properties of the radial functions?", "For every system of this form with nondecreasing functions $g_k$ that are positive on $(0,\infty)$", "The last result says when this suffices."

   Description: 'Topology alone, together with' contradicts itself. The hypothesis C^1, needed for nondegeneracy, is missing in the second sentence. The third sentence suggests that topology contributes to part (i), but the proof of (i) uses only the ordering of the weights; topology is used only in Remark rem:three.

   Evidence: The proof of (i) uses only 0<w_1(k)<=...<=w_n(k), equality only for equal moduli, and the n-1 equations. Lemma lem:nondeg assumes C^1.

   Suggested fix: "How much of this can be obtained from topology and from simple properties of the radial functions?" ... "For every system of this form with nondecreasing $C^1$ functions $g_k$ that are positive on $(0,\infty)$, ..." ... "The last result says that these properties exclude further zeros exactly for $n\le4$; there the monotonicity alone suffices, and topology is not needed."

6. **minor** — where: Part B: "we write $\kappa=k\pi/n$" and, in Remark rem:three, "is a multiple $\kappa\mathsf n$ of $\mathsf n$" and "critical point of the function $\Phi(\mathsf n)$"; case n=4: "$z_4=e^{-i\alpha}$", "$-180^\circ+2\rho$", "$\tau$ between $0$ and $\delta$"

   Description: Letters are reused within one subsection and against the rest of Section 8. kappa has two meanings in 8.4 (and others in Sections 5 to 7). rho is the norm in the first paragraph and in the remark, but an angle in cases (d) and (e). tau is the argument of g_k in (ii) and an angle in (i). alpha, Phi and sigma are the parameter, the system and the sections of 8.2 and 8.3. The letters M, N, T, P, R, Q, Delta and the integer a are only locally reused and cause no confusion.

   Evidence: Count of each letter per section of main.tex. In Section 8: alpha=1/(1+H) in (eq:chart), Phi_k(a;alpha,beta) in (eq:Phi), sigma_{alpha,beta} in the proof of Theorem thm:topology(i), rho the norm in that theorem.

   Suggested fix: At the start of the case n=4: "In this case all Greek letters denote angles; they have nothing to do with the parameters used above." In Remark~\ref{rem:three} replace $\kappa$ by $\mu$ everywhere ("a multiple $\mu\mathsf n$", "the sign of $\mu$", "$-\sum_j(\rho^2\mathsf n_j+\mu)t_j^2$", "$=\mu t$") and $\Phi$ by $W$.

7. **minor** — where: Theorem thm:limits: "where $g_k\colon[0,\infty)\to[0,\infty)$ are nondecreasing $C^1$ functions" and "(ii) ... for which $\mathcal E$ has a zero $x\in\CC^n\setminus\{0\}$ that is not a regular $n$-gon"; Part B: "The case $n=6$."

   Description: Optional improvements; nothing is wrong. (1) The proof of (i) uses less than the hypothesis: it is enough that r^k g_k(r^2) is positive and strictly increasing on (0,infinity), and no differentiability is needed. (2) In (ii) the zero has pairwise different coordinates, which is worth saying because the conjecture is about distinct points. (3) The reader is not told why n=6 is separate: Q=0 there.

   Evidence: (1) Checked line by line, including the reduction for coordinates x_j=0. (2) For n different from 6 the sets Lambda_l are disjoint; for n=6 the two copies of {1} get different radii. In my runs the smallest distance between coordinates was at least 0.36 for n different from 6 and 3.0e-4 for n=6. (3) For n=6, theta_1=60 and theta_2=120 degrees give Q=(3/4)(1/2)-(3/4)(1/2)=0.

   Suggested fix: After the proof of (i): "The proof uses only that the functions $r\mapsto r^kg_k(r^2)$ are positive and strictly increasing on $(0,\infty)$; differentiability is needed only for the statement about the indices." In (ii): "has a zero $x$ with pairwise different coordinates that is not a regular $n$-gon". Before the case $n=6$: "For $n=6$ the expression $Q$ vanishes, and we use other sets."

## Checks

- Class membership (exact, n=2..10, all k): E_k(.;H) computed from the Laurent polynomial of (H+|z-x|^2)^{n-1}, not from the paper's formula. Degree in |x|^2 is exactly n-1-k, all coefficients are polynomials in H+1 with nonnegative coefficients, G_k(0)=binom(n-1,k)(H+1)^{n-1-k}. For H=-1 G_k(0)=0 for k<n-1, which the class allows. Script code/referee/L6-sceptic_1_class.py
- Statement of the theorem: n=2 is correct; zeros with some x_j=0 are excluded correctly (q nonzero coordinates form a regular q-gon, then E_q is not 0 and q<=n-1); C^1 at 0 makes E a C^1 map also where x_j=0; g_k(0)=0 is allowed.
- First paragraph of Part B: index +1 also follows directly, because in Fourier coordinates the real determinant for the pair (k,n-k) is (a_k a_{n-k}-b_k b_{n-k})^2>0. The sign was confirmed numerically for 280 random systems with n=2..8. Number (n-1)! and the sentence on further zeros are correct.
- Part (ii): criterion, limits of r_l^{2p_j}, sums T_l(k) for odd and even n, sign argument, second-order terms, Q and the case n=6 re-derived without error. Direct evaluation of E_k on the n points for n=5..16 with 60 digits: residual at most 1.2e-61; Q identity confirmed symbolically. Script L6-sceptic_2_construction.py in the same directory
- Part (i), n=3 and n=4: every case (a)-(e), the two observations, all interval end points and all congruences modulo 180 and 360 degrees re-derived without error.
- Part (i), n=4, exhaustive scan: 6,969,600 direction triples with an exact feasibility test for ordered weights with w_1 >= 0.05 w_4. Only squares are feasible; the smallest ratio residual/deviation from a square is 0.063. Script L6-sceptic_3b_n4_scan.py
- Part (i), local search with free ordered weights: no non-regular zero in 136 starts (n=3) and 152 starts (n=4); the control n=5 found 2 in 42 starts. Script L6-sceptic_3_small_n.py
- Remark rem:three: 25 random pairs (H,rho) with H>=-1 always give exactly 2 solutions with definite Hessian. For H<-1 the range [(16-4 sqrt2)/7,(16+4 sqrt2)/7]=[1.477592,3.093836] was re-derived and agrees with a search at 45 values; it contains the value 3 of Theorem thm:topneg(ii). Same script
- Degree bound, n=5: exact proof that all zeros are regular 5-gons if deg g_k<=4-k. Script L6-sceptic_4_degree_bound_n5.py. The same simple estimate fails for n>=6 (values -17/3, -124/7, -37 for n=6,7,8).
- Degree bound, n=60: interval certificate for a zero that is not a regular 60-gon, with deg g_k=n-1-k and positive coefficients; margin 2.6e-4, residual 6.5e-50. Script L6-sceptic_5_degree_bound_n60.py
- Degree bound, other n (numerical evidence only): 3077 starts for n=5,6,7,8,10,12,14 gave no non-regular zero; the control n=7 with degrees up to 128 gave 19 in 672. Script L6-sceptic_6_degree_bound_search.py. Exploratory runs, not saved in the repository, found such zeros also for n=50, 51, 53 (margins 8.7e-5, 1.3e-4, 1.6e-4, not certified) and none for n=38, 42, 46.
- Interpretations: 'contains an elementary proof ... for n<=4' is justified; 'does not follow from ...' is true but needs 'alone' and a word on the degrees; 'One has to use more' is true, but for n=5 the degree bound is enough.
- References: all 5 labels used in the draft exist, none is defined twice, environments, braces and dollar signs are balanced. No TeX engine is installed, so the draft was not compiled.
- Credit: 17 web searches with general terms, using no personal names except Nikolov and Rafailov. No source found for ordered weights that depend on k, for the counterexamples, for the count (n-1)! of such zeros, or for n=3 by Poincare-Hopf. Nearest known result: if the weights do not depend on k, any positive weights force the regular n-gon with equal weights, for every n (arXiv:2610.04136, Theorem 3.3).
- Sources read in extracted text: https://arxiv.org/pdf/1211.2975 (pages 1-6); https://arxiv.org/pdf/1108.4652 (Remark 2); https://www.scienceasia.org/2017.43.n4/scias43_267.pdf (pages 1-5; n=4 is proved there only for equally spaced angles); https://zenodo.org/records/25335617/files/Khandhawit_Nikolov_2026.pdf?download=1 (pages 1-4; no general class, no topology)
- Sources opened only through a web reader that summarises: https://arxiv.org/html/2612.15239v1 ; https://arxiv.org/abs/1211.2975 ; https://ar5iv.labs.arxiv.org/html/1211.2975 ; https://arxiv.org/html/1108.4652 ; https://arxiv.org/abs/2610.04136 ; https://arxiv.org/html/2610.04136 ; https://zenodo.org/records/25335617 ; https://zenodo.org/records/24787840 ; https://zenodo.org/records/25603672 ; https://zenodo.org/records/24516799
- Not opened: the Thai J. Math. paper (not found by search), the two GitHub repositories in the bibliography, and the full text of the preprint for n<=18.
- Conduct: only the seven scripts L6-sceptic_*.py were added; the slowest takes 48 s on one core. The counts in scripts 3 and 6 depend on machine speed, because their loops stop by time. One early exploratory run used several threads and ran past two minutes before I stopped it, and later exploratory runs took up to about 110 s. The web tool stored copies of the four PDFs in its own results folder.
