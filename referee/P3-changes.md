# P3-changes

This checker returned its report as a structured result and wrote no file. The text below was saved from that result by the coordinator, unchanged except that paths of this computer were removed and the parts were given headings.

**Verdict:** correct with minor fixes

## Summary

All 32 changed paragraphs are mathematically correct: I found no fatal error and no gap, only seven minor points. The main new statement, Proposition 8.5(ii), holds. My own program (integer ball arithmetic, independent of check_proof.py) confirms all 74 vectors and the printed example for N = 59, and shows that the listed orders cover every n >= 45. The threshold n >= 45 and the open range 6 <= n <= 44 agree in the abstract, Section 1, Section 8.4 and its proof, and nothing in Remark 10.5 or the production note contradicts them. The points to fix are: repeated coordinates in Proposition 8.5(ii) are not mentioned; the production note counts a seventh run (L7) that had not reported when I finished; the computation is described slightly inexactly in Remark 10.5; three letters are reused; the data file is not named; two credit sentences are incomplete; one docstring says 50 instead of 45. A working copy of main.tex newer than the frozen text already has sentences for the first and third points; I had found both before I opened it. I did not write referee/P3-changes.md, because the rules of my session forbid report files; the details are in the checks below, and three scripts are in code/referee.

## Issues

1. **minor** — where: Proposition prop:degree (8.5)(ii), Section 8.4: "For every $n\ge45$ there is such a system for which $\mathcal E$ has a zero $x\in\CC^n\setminus\{0\}$ that is not a regular $n$-gon." and the sentence after it: "For $6\le n\le44$ we do not know which of the two statements is true."

   Description: Theorem 1.6(ii) now promises a zero "with pairwise different coordinates" (change 9). Proposition 8.5(ii) does not, and the text does not say so. Every vector behind (ii) contains the number a with multiplicity c >= 3, and for n = dN+r with r >= 2 (from n = 120 on) x also has several zero coordinates. The statements in the proposition, the abstract and Section 1.2 are true, because Theorem 1.1 does not assume distinct points. But the original conjecture is about distinct points, so the reader should be told. For 45 <= n <= 118 pairwise different coordinates are possible.

   Evidence: Data file: c runs from 3 to 47 over the 74 vectors, and the angles within each vector are pairwise different, so only the copies of a coincide. Script P3-changes_1_vectors.py, part (e), rigorous: with c different positive numbers in steps of 10^-10 in place of a, and the free radius solved again, all sign conditions still hold for all 74 vectors (smallest normalized margin 2.26e-05). This covers n = N (order N-1) and n = N+1 (order N, one zero), that is 45 <= n <= 118.

   Suggested fix: After "For $6\le n\le44$ we do not know which of the two statements is true." add: "The zeros which we construct in the proof of (ii) have repeated coordinates. For $n\le118$ this can be avoided; see the end of the proof." At the end of the proof of (ii) add: "If $45\le n\le118$, then $x=y$ or $x=(y,0)$ with an admissible vector $y$. If the $c$ equal coordinates $a$ of $y$ are replaced by $c$ different positive numbers close to $a$, the strict inequalities remain true, and the equation $S_{m,0}=0$ can be satisfied again by a small change of one $r_j$; so there is also a zero with pairwise different coordinates." (The newer working copy has an equivalent passage after the proposition; I checked it and it is correct.)

2. **minor** — where: Section "How this paper was produced": "Seven further runs examined this theorem and the statements around it, and three others compared the text with the refereed version and with the sources once more; they found no error in a proof either."

   Description: When I finished, only six of the seven runs (L1 to L6) had a result. L7 was still running, with no report and no script in the repository. Its task was also a different one: to explore the open question about bounded degrees, not to examine the theorem. The description of the other three fits M2 (changes against the refereed version) and M3 (sources), but M1 re-derived the mathematics of the newly added passages.

   Evidence: workflows/verify-limits.js ("six independent checkers of the draft, and one explorer"), workflows/verify-new-passages.js, reports L1 to L6 and M1 to M3 in referee/. There is no L7 file in referee/ or code/referee/, and the scratch files of L7 were still changing at 17:39 on 27 December.

   Suggested fix: "Six further runs examined this theorem and the statements around it, and a seventh one explored the question which is left open after Proposition~\ref{prop:degree}. Three others checked the passages that had been added since the refereeing just described, all other changes, and the statements about other work. They found no error in a proof either." (If L7 ends without a result, delete the clause about the seventh run. If it finds an example for some n <= 44, the threshold has to be changed in all places listed in the checks.)

3. **minor** — where: Remark rem:computer (10.5), Section 10: "In the second one the signs of the finitely many sums $S_{k,p}$ are determined with integers: ... each term of a sum is enclosed between consecutive multiples of $10^{-60}$, and the radius which is defined by $S_{m,0}=0$ is enclosed between two close rational numbers."

   Description: This describes a computation that belongs to a proof, and it is slightly inexact in two points. The program does not determine the signs of all sums S_{k,p}: for every vector and every k < m it certifies two sums, chosen beforehand in floating point, which is enough. And the terms that contain the radius defined by S_{m,0} = 0 are not enclosed between consecutive multiples of 10^-60, because that radius is itself only known to lie in an interval of length below 10^-39.

   Evidence: Read in check_proof.py, function degrees(): the exponents ep and en are chosen from floating-point sums, then total(k, ep) and total(k, en) are certified. In total() the term of the free pair uses A for one bound and B for the other, with W = 10^45 and the assertion B - A < 10^6. (My own program encloses all 259,555 sums.)

   Suggested fix: "In the second one, for each of the finitely many vectors and each $k<m$ the signs of two suitable sums $S_{k,p}$ are determined with integers: the powers of the rational numbers $a$ and $r_j$ and of the Gaussian rational numbers $e^{i\psi_j}$ are computed exactly, each term of a sum is enclosed between multiples of $10^{-60}$, and the radius which is defined by $S_{m,0}=0$ is enclosed between two rational numbers which differ by less than $10^{-39}$." (The newer working copy already has the first correction, but still says "consecutive multiples".)

4. **minor** — where: Section 8.4: (a) "So $x$ is a zero of a system with $g_k(\tau)=a_k\tau^{1400}+b_k\tau^{90}+c_k$, where $a_k,b_k,c_k$ are positive rational numbers." (b) proof of Proposition prop:degree(ii): "Let $N\ge2$ and $m\in\{N-1,N\}$." (c) same proof: "the polynomials $h_k(\tau)=\sum_{p=0}^{m-k}c_{k,p}\tau^p$"

   Description: Three letters with a fixed meaning are reused. Section 1.5 says "Throughout $n\ge2$, $m=n-1$, $c_k=1-k/n$", and h_k is the function defined in eq:hk and used from Section 2 to Section 9. In (a) c_k is an arbitrary coefficient, in (b) m is not n-1 when the order is N, and in (c) h_k is a polynomial. Nothing becomes wrong.

   Evidence: Section 1.5 (Notation) and equation eq:hk in Section 2; all occurrences of c_k and h_k listed by a text search.

   Suggested fix: (a) "So $x$ is a zero of a system in which every $g_k$ is a combination of $\tau^{1400}$, $\tau^{90}$ and $1$ with positive rational coefficients." (b), (c) "Let $N\ge2$ and $m\in\{N-1,N\}$; in this proof $m$ does not denote $n-1$, and the polynomials $h_k$ below are not the functions \eqref{eq:hk}."

5. **minor** — where: Proof of Proposition prop:degree(ii), Section 8.4: "We determined such vectors by numerical optimization; they are listed in a file that accompanies the paper."

   Description: The proof of (ii) depends on this file, but its name occurs nowhere in the paper. Remark 10.5 names only the program.

   Evidence: Text search in the new version: "degree_examples" does not occur, "check_proof.py" occurs twice (lines 1740 and 1749).

   Suggested fix: "We determined such vectors by numerical optimization; they are listed in the file \texttt{degree\_examples.json} that accompanies the paper."

6. **minor** — where: (a) Section 1.2: "(For $n=3$ the proof in \cite[Proposition~2]{NR} for $H=0$ is elementary as well, and for $n=4$ and $H=0$ a proof by hand is given in \cite[Example~4.3]{Khandhawit}.)" (b) optional, Section 1.1: "it was made public on 9 December, with a formalization in Lean"

   Description: (a) The remark of the 2011 paper that states the conjecture also says that it has been verified for n = 3 and n = 4, without giving a proof. The paper cites this remark for the conjecture but never mentions the claim for n = 4. A7-recheck, R13 and L6 had all pointed this out. (b) On 9 December the Lean files covered the statement about the system of equations; the step from the circle to these equations was formalized on 24 December.

   Evidence: (a) HTML version of arXiv:1108.4652, Remark 2 (Remark 2.3 of the journal version), and the README of [MathRepo], which says the original authors had already announced N = 3 and N = 4; in the new version NR11 is cited only for the conjecture and in the list of sources. (b) README of the repository of [Hornung]. All read through a web reader that summarises.

   Suggested fix: (a) "(For $n=3$ the proof in \cite[Proposition~2]{NR} for $H=0$ is elementary as well. For $n=4$ and $H=0$ the statement is reported as verified, without proof, in \cite[Remark~2.3]{NR11}, and a proof by hand is given in \cite[Example~4.3]{Khandhawit}.)" (b) "it was made public on 9 December, with a formalization in Lean of the statement about the Fourier system (the step from the circle to this system was formalized on 24 December)"

7. **minor** — where: check_proof.py, docstring of the function degrees(): "zeros which are not regular n-gons for polynomials g_k with deg g_k <= n-1-k, for every n from 50 on."

   Description: Old threshold. The paper, the data file and the program's own output all say 45.

   Evidence: Line 1508 of the frozen program. Its run prints "every n from 45 on is covered", and the data file starts with N = 45, order 44.

   Suggested fix: "... for every n from 45 on."

## Checks

- Completeness of the list: the diff of the two TeX files has 35 hunks, all contained in the 32 entries of changes.txt.
- Changes 1, 4, 5 (credit to [KN], [Sniper], [Ledger]): agree with M3 and with the public pages. [Ledger] treats n >= 3 distinct points and H = 0 only.
- Change 2 (abstract): correct. "nonzero" and "apart from x = 0" are needed. The claim for n = 5 needs no condition g_k(0) > 0, by the more general statement in the proof of Proposition 8.5(i).
- Change 3 (Section 1.1): correct. The README of [Sniper] has one note with repeated points, weights and different shifts under a pair condition and one note excluding nonintegral exponents, both marked as awaiting independent review. On the Lean formalization see issue 6(b).
- Change 6: agrees with Theorem 7.4.
- Change 7: correct. [Ledger] proves the cosine inequality for the powers p >= 2 of m^2-k^2 by a Fourier transform and a finite exact computation. For [Sniper] the README describes a Fourier-transform lemma for (1-x^2)^m, m >= 2, with 30 exact endpoint checks.
- Changes 8, 10, 22 (G_k): exact for n = 2..8. Degree exactly n-1-k, leading coefficient binom(n-1,k), G_k(0) = binom(n-1,k)(H+1)^(n-1-k), nonnegative coefficients for H >= -1.
- Changes 9, 16, 17: correct. The radii r_1 = 1 > r_2 > ... > r_N are different, so the coordinates are pairwise different.
- Change 10: the deductions (possible for n = 5, impossible for n >= 45) follow from Proposition 8.5. Example 4.3 of [Khandhawit] is a hand proof for four points with H = 0. Missing credit for n = 4: issue 6(a).
- Changes 11, 12: correct. Proposition 8.5 is referred to only in lines 172, 208, 231, 1738, 1749 and 1763 and is used in no other proof.
- Changes 13, 14: 13 agrees with R12 and M3. 14 is correct: PROOF.md of [Hornung] uses Poisson summation for n >= 31 and positive definite Toeplitz matrices for n <= 30.
- Change 15: correct. The clause on irregular solutions for n = 3 with unequal weights or shifts was in no earlier report; the README of [Sniper] confirms it (note real-power-cancellation-agent96).
- Change 18: Q = 0 for n = 6 exactly; Q > 0 for all other n = 5..399.
- Change 19, sets near the regular hexagon, leading terms: k=1: T_1 -> -1, T_3 -> 1; k=2: T_1 -> -1, T_4 ~ (4+2 sqrt 3) eps^2; k=3: T_1 -> 2, T_4 ~ -18 eps^3; k=4: T_1 -> -1, T_4 ~ (16-4 sqrt 3) eps^2; k=5: T_1 -> -1, T_3 -> 1. Both signs for every k, so the criterion applies.
- Change 19, example for n = 5: all twelve signs confirmed in exact rational arithmetic, positive rational coefficients exist for k = 1..4. Smallest absolute sums 0.0068, 0.0043, 0.0060, 0.0082.
- Changes 20, 21: re-derived, correct (one modulus gives M_Z = |Z| I, so |Z| >= n, then Newton's identities; all Greek letters in the case n = 4 are angles).
- Change 22, Proposition 8.5(i): the two monotonicity hypotheses give |L_k| <= (m-k) tau; bracket weights 1/3; 2/3, 1/9; 9/10, 3/10, 1/20. Smallest V/(cosh(m tau)-1) over all admissible L_k (numerical): 1.000, 0.833, 0.333, 0.251 for n = 2, 3, 4, 5 and -0.227 for n = 6.
- Change 22, kernel for n = 6: V = -1043/5184 exactly; the degrees 0, 3, 0, 1, 0 respect the bound 5-k.
- Change 22, Proposition 8.5(ii), reduction: re-derived, including k = m, k not divisible by d, k' = N, d = 1, the degrees and the r zeros. The ranges 59d+1..118d for d and 2d are adjacent.
- Change 22, vectors, own rigorous program (part a): 74 vectors, order N for N = 59..117 and order N-1 for N = 45..59; 259,555 sums enclosed, all conditions hold; smallest normalized margins 2.26e-05 and 2.84e-05; 53 vectors have a negative coordinate.
- Change 22, printed example N = 59, m = 58, read from the TeX table: all conditions hold (1,710 sums, margin 1.97e-04), r_18 = 0.999916337621, identical with the data file. The angles go from 99.46 to 2.94 degrees in steps between 4.76 and 5.90 degrees.
- Change 22, systems written out for n = 45, 52, 59, 60, 61, 118, 119, 120, 178, 236, 237: g_k(0) > 0, nonnegative coefficients, degrees <= n-1-k, relative residual <= 1.4e-49.
- Changes 23, 24 (Remark 8.6): gradient, Hessian, Vieta converse and the interval [1.477592, 3.093836] confirmed; one exact irregular solution with n = (2/3, 2/3, 1/3) and ratio 18/11. Numerical count: 2 solutions outside the interval and for s >= 0, 14 at the tested ratios inside it.
- Changes 25, 26: correct. For n <= 5 neither the computation nor Lemma 9.3 is used. The converse for H >= -1 follows from Lemma 8.1 and counting.
- Changes 27, 28: the frozen program was run: degrees passes in 47 s, limits in 9 s, and the tests named in Remark 10.5 exist. The wording of change 27 is issue 3.
- Changes 29, 30 compared with referee/ and workflows/: thirteen runs, R01-R08 one part each (R08 = Theorem 1.5), R09 and R10 counterexamples, R11 logic, R12 whole paper, R13 credits; own programs by R03, R11 (3 <= n <= 29) and R10 (3 <= n <= 17); no fatal issue and no gap in any report. The n = 5 example is from L1 and the n = 60 zero from L6. Exception: issue 2.
- Changes 31, 32: both titles agree with the headings of the files.
- References: 124 labels, 452 references, 132 citations, 24 bibliography entries; nothing undefined, no wrong kind of object. Theorem, lemma, proposition and remark numbers computed from the source occur in the typeset text; eq:smallV is (40). No placeholder left, rem:degree is gone.
- Places that depend on the threshold: lines 46, 172, 1056 (n >= 45), 1060 (6 <= n <= 44), 1082 (59, 117, 118, n >= 60), 1084 (59..117 and 45..59), 1086 (N = 59, m = 58). All consistent.
- L7: its scratch files show no example below n = 45 within the degree bound so far, so "we do not know" agrees with everything on disk.
- Abstract, Section 1 and Section 10 read completely against Theorems 1.1-1.6, 7.4, 9.1 and Proposition 8.5: nothing overstated or contradicted apart from the listed issues.
- For the notes (task of P4): rows 1 and 10 and the 11-12 December row of STATUS.md, and the theorem line of README.md, still give [Sniper] the older, narrower credit that the paper has now corrected.
- Not checked: the unchanged text was not refereed again; how the results were found cannot be verified. Typeset pages: only the two with Proposition 8.5 and Remark 8.6, as images rendered by P1.
- Web pages read, only through a summarising reader: the repositories of [Sniper], [Ledger], [Stopped], [MathRepo] and [Hornung], arXiv:1108.4652 and arXiv:2612.15239. One [Sniper] note (riccati-fejer-complete-agent37.md) was not found at the address I tried, so I relied on the README and M3 for it.
- Files: only code/referee/P3-changes_1_vectors.py (26 s), P3-changes_2_small_n.py (5 s) and P3-changes_3_text.py were written; no existing file was edited, no git command was used. Until the new version is installed as paper/main.tex, scripts 1 and 3 need the paths of the TeX and JSON files on the command line.
