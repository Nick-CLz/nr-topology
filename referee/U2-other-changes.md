# U2-other-changes

(Report returned by the reader; saved by the coordinator; only local paths were shortened. Line numbers refer to the version of the paper that was read.)

**Part:** All changed passages outside lines 1304-1583 of paper.tex: title, abstract, Sections 1.1-1.4, the sentence after Proposition 4.1, Section 7.1 (Lemmas 7.5, 7.6, shorter proof, Remark 7.7), Lemma 8.1 with proof, Sections 8.2-8.3 and the beginning of 8.4, Proposition 8.5 and the beginning of its proof, Remark 8.8, Section 9.5 with Lemma 9.9 and the proof of Theorem 1.5, Remarks 10.4-10.6, "How this paper was produced"

**Verdict:** correct after minor corrections

## Findings

1. **credit** — Section 8.1, the sentence directly before Lemma 8.1 (paper.tex line 917)

   *Problem.* The sentence says that for H=0 'the following lemma' is proved in [Stopped]. Since the revision, Lemma 8.1 also states that the determinant on the orthogonal complement of C x* is positive. Section 1.4 credits this source only with the nondegeneracy, and it lists Theorem 1.3 (which contains the index +1) as not found in the literature 'except for the statements on H=0 just mentioned'. Read literally, the unchanged sentence now credits the source with the sign as well and contradicts Section 1.4.

   *Correction.* For the functions which belong to $H=0$ the statement on the kernel in the following lemma is proved in~\cite{Stopped} by the same computation.

   *How verified.* Compared the present lemma with the previous version (git show HEAD:paper/main.tex, line 835 ff.): the credit sentence is identical, but the old lemma contained only the statement on the kernel. Compared with Section 1.4 and with notes/STATUS.md line 87, which describes the source as 'the regular n-gons are nondegenerate solutions; remark on the Bezout number'. The source itself was not opened (no network).

2. **credit** — Abstract, first paragraph (paper.tex line 34): 'Nikolov and Rafailov conjectured this in 2011'

   *Problem.* 'This' refers to the preceding sentence, which allows repeated points (only 'not all at the origin'). According to Section 1.1, Nikolov and Rafailov conjectured the statement for distinct points. The abstract therefore attributes a slightly more general conjecture to them than Section 1.1 does.

   *Correction.* Nikolov and Rafailov conjectured this for distinct points in 2011, and several authors proved it in December 2026;

   *How verified.* Compared the abstract with the first paragraph of Section 1.1 and with the sentence 'The points x_j below are not assumed distinct' in Section 1.2.

3. **unclear** — Section 1.4, first paragraph (paper.tex line 202): 'The steps of the proof of Theorem 1.1 that are described in the next three paragraphs are also contained in texts which we did not know when the proof was found.'

   *Problem.* The paper now contains two proofs of Theorem 1.1. By Section 1.1 the second one (Section 7.1) was found 'when these texts were known', and the second of the three paragraphs also discusses that shorter proof. So 'the proof' is ambiguous, and for the second proof the sentence is false.

   *Correction.* The steps of our first proof of Theorem~\ref{thm:main} that are described in the next three paragraphs are also contained in texts which we did not know when that proof was found.

   *How verified.* Compared with the last two paragraphs of Section 1.1, with the end of the paragraph 'Newton interpolation and the polynomials Q_j', and with the production section.

4. **unclear** — Section 8.1, the convention between Lemma 8.1 and its proof (paper.tex line 924): 'is formed with respect to complex bases'

   *Problem.* A determinant of a real linear map needs real bases, and the text does not say which real bases belong to the complex ones. This matters for the sign: with the order e_1,ie_1,...,e_m,ie_m on one side and e_1,...,e_m,ie_1,...,ie_m on the other, the sign changes by (-1)^{m(m-1)/2}. The intended meaning is clear, but the new statement of the lemma is precisely about this sign.

   *Correction.* The determinant of a real linear map between complex vector spaces of the same dimension $m$ is formed with respect to the real bases $e_1,ie_1,\dots,e_m,ie_m$ that belong to complex bases $e_1,\dots,e_m$ of the two spaces; its sign does not depend on the choice of these bases, and it is positive for complex linear isomorphisms.

   *How verified.* By hand, and numerically for m = 1,...,6 (script u2_s11_orientation.py): mixed ordering gives the factor (-1)^{m(m-1)/2}; with the ordering above, det = |det_C|^2 > 0 for complex linear maps.

5. **suggestion** — Proof of Lemma 8.1, first sentence (paper.tex line 927): 'and E is invariant under permutations; so let x_j^* = R omega^j'

   *Problem.* The reduction to this special labelling and rotation was written when the lemma contained only the statement on the kernel. For the new statement on the sign one also needs that the reduction does not change the sign. This is true and easy to supply, but the text does not say it.

   *Correction.* We have $\mathcal E_k(e^{i\vartheta}x)=e^{ik\vartheta}\mathcal E_k(x)$, and $\mathcal E$ is invariant under permutations of the coordinates. The rotations and permutations are unitary maps, so they respect orthogonal complements and do not change the sign of a determinant. So let $x_j^*=R\,\omega^j$ with $\omega=e^{2\pi i/n}$, $R>0$, $j\in\ZZ/n\ZZ$.

   *How verified.* By hand: dE(e^{it}x*) composed with e^{it} equals diag(e^{ikt}) dE(x*), and dE(pi x*) composed with pi equals dE(x*). The sign was positive in all numerical tests with random rotation, labelling and radius (n = 2,...,7).

6. **suggestion** — Title of Remark 7.3 (paper.tex line 771): 'A second proof of Theorem 7.1'

   *Problem.* Section 1.1 now says 'We give two proofs ... The second one, which is shorter (Section 7.1)'. These two proofs of Theorem 1.1 differ in the proof of Theorem 7.1. A reader who looks for 'the second proof' finds the title of Remark 7.3, which is a different, third argument.

   *Correction.* \begin{remark}[Another proof of Theorem~\ref{thm:kernel}]\label{rem:second}

   *How verified.* Compared Section 1.1, the heading of Section 7.1 and the title and content of Remark 7.3.

## What was checked

I found no false statement and no gap in the mathematics of my part.

DERIVED BY HAND, line by line:
- Section 7.1: the cone representation (35); Lemma 7.5(i)-(iv) with the identity (36), the ratios of the q_k and the formula for b_k; the proof of Theorem 1.2 contained in it, including the strict case; Lemma 7.6; the shorter proof; the statement on what it depends on; Remark 7.7.
- Lemma 8.1: formula for the differential, kernel, homotopy t*b_k, sign.
- Sections 8.2 and 8.3 and the beginning of 8.4.
- Proposition 8.5: the reduction in part (ii), the coverage of all n >= 45, the proof of part (i) for n <= 8 with all its numbers, and the concavity remark for n = 11.
- Remark 8.8.
- Section 9.5: chart, (54), limit points, the four cases of Lemma 9.9, proof of Theorem 1.5, final sentence.
- Remark 10.4, and the derivation of Theorem 1.1 from the quoted theorem of Khandhawit and Nikolov.

OWN PROGRAMS (all pass; in code/referee/U2-other-changes_*):
- b_k symbolically; (36) and b_k >= 0 exactly for all 820 pairs with m <= 40; Lemma 7.5(i)-(iii) in 300 exact random cases; Lemma 7.6 for m <= 22 and nine values of C.
- Remark 7.7 with 30 digits: integral formula to 4.6e-27; cone property for real p >= m; it fails for p < m, as expected.
- Lemma 8.1: determinant positive in 400 random cases for each n = 2,...,7. A closed product formula for the determinant agrees. A decreasing g_2 gives a negative sign, so the hypothesis g_k' >= 0 is needed.
- (41), (54) and the inverse charts in exact Gaussian rationals, n = 2,...,7; both kernels in Lemma 9.9; the points in Theorem 1.5(ii).
- Proposition 8.5(i) for n = 9 and 10: W > 0 with a different exact enclosure (Taylor forms and real root counting). The bound W < 0 for v_k = 9-k at tau^2 = 17/50 was also confirmed exactly.
- n = 11: cutting planes give about -21.3 as upper bound for the best possible minimum of W/tau^2, so the claim that no choice of v_k works is confirmed numerically.
- Proposition 8.5(ii): all 74 vectors, the printed table for N = 59, the angle steps, and direct evaluation for n = 45, 60, 118, 119, 150.
- Lemma 8.6 identity, Lemma 8.7 bounds, V = -1043/5184 and the brackets in (43).
- Zero search for n = 3,...,6: 607 zeros found for H >= -1, all regular n-gons; irregular zeros found for H = -1.8. The stability quotient stays bounded for H >= -1.

CLAIMS AND CREDITS:
- Abstract, introduction, theorems, outline and remarks agree with each other, apart from the findings listed.
- Every number in Remark 10.5 about check_proof.py was compared with the program. All 17 parts in their present form were run by me and end with exit 0; 'large' was run for n = 607, 1500, 4000 and 9000.
- Remark 10.6 was compared with the formal statements and definitions of the Lean files. They match, including repeated points, real p, the sign of the determinant and infinitely many zeros for even n. The axiom log shows only the three standard axioms for all 74 theorems. The nanoda log reports 74 theorems and 52998 declarations accepted.
- The dates in the production section agree with the commit history, the notes and the previous version. 'Six further runs' and 'more than twenty runs' agree with the notes. Every bibliography entry occurs in exactly one group of the paragraph on sources.
- No undefined reference or citation, no duplicate label, no '??' in the PDF. No leftover of the removed Sections 9.x (the numbers 30 and 29 occur only in the history). All 30 NEW blocks of changes.txt occur verbatim in paper.tex. The rendered pages of my part that I looked at (1, 2, 19-22, 39-42) are in order.

Outside the paper: lean/README.md line 140 and notes/STATUS.md line 174 still contain the placeholder NDECL; the log gives 52998.

## What was not checked

- The content of the cited works: who proved what, theorem numbers, dates of deposit, the restriction to distinct points, Hornung's ranges n >= 31 and n <= 30, and what [Stopped] really proves. There was no network access. I only checked that these statements agree within the paper and with the project's notes.
- Lines 1304-1583 (Sections 9 to 9.4), which belong to another referee. I read parts of them only to check references from my part; Theorems 9.1 and 1.4 were used as given.
- Unchanged passages such as Sections 2-6, Lemma 7.2, the proof of Theorem 1.6 and Remarks 8.4 and 8.9 were read, but not derived again in full.
- The Lean proofs were not rebuilt and nanoda was not run again. I read the statements, the definitions and the stored logs of 28 December 2026.
- The statements about what earlier referee runs found ('no error in a proof', 'their corrections have been made') and about the referee programs with m <= 60 and 2 <= n <= 12 in Remark 10.5. I did not read the reports, as instructed.
- While looking up dates in notes/STATUS.md I saw a few truncated lines that summarise reports of the last referee round. My own checks of those passages were already finished, and nothing from these lines was used.
- My computations for n = 11, Remark 7.7, the zero search and the stability quotient are numerical and prove nothing by themselves. The check of the 74 vectors used floating-point margins (smallest 2.3e-5, far above the rounding error); the exact version is the part 'degrees' of the program, which I ran.
