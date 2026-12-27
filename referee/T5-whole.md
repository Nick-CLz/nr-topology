# T5-whole

(Report returned by the referee; saved by the coordinator; only local paths were shortened. Line numbers refer to the version of the paper that the referee read.)

**Part:** The paper as a whole: dependencies, consistency, claims, ranges, bibliography, language. Refereed text: lean/scratch/ref/paper.tex (1819 lines, 28 Dec 01:17). Line numbers below refer to this file. "WC" = status in the working copy lean/scratch/paper/main_new.tex of 01:42:39, which I only compared by diff and did not referee.

**Verdict:** correct after minor corrections

## Findings

1. **overclaim** — Remark 10.6, l.1762: "They were accepted also by a second checker, which is independent of the first one."

   *Problem.* Not supported by the files for all listed statements. The only nanoda logs (lean/scratch/logs/nanoda_main.log 00:08:15, 30,909 declarations; nanoda_all.log 00:13:36, 50,707 declarations) cover the older 34 theorems. The files for Theorem 1.4 (n>=11), Theorem 1.5 (all n), Theorem 9.1 and real exponents (PosDef, KernelNeg, Slack, Barrier, ShiftAll, Bet, RealExponent, StabilityNeg, Approx, Product) are later (00:54 to 01:23). Product.lean was changed at 01:23:41, after the last logged build (01:15:31) and axiom listing (01:16:03); at 01:49 its build product was still the older one (01:15:12). WC: open.

   *Correction.* Rerun lake build, Axioms.lean, export and nanoda for all 48 theorems with the final files before printing the sentence; otherwise restrict it: "The proofs of (a), except for real exponents, ... were accepted also by a second checker".

   *How verified.* Dates and contents of the logs, the sources and the .olean files; list of theorems in lean/Axioms.lean (48). I did not run the checker.

2. **overclaim** — Abstract, l.47: "The theorems have been verified with the proof assistant Lean, except for the notions of the vector bundle and its Euler number"

   *Problem.* Theorem 5.1 is not formalized and Theorem 9.1 is formalized for n>=11 only (Remark 10.6 says both). WC: fixed.

   *Correction.* "The theorems of the introduction have been verified ...", as in l.208.

   *How verified.* Compared with Remark 10.6 and the signatures in lean/NRConjecture.

3. **overclaim** — Remark 10.6, l.1753 "The results of this paper were formalized" and l.1760 "Not formalized are the expansion in squares ..., the strict inequalities of Proposition 6.2, Lemma 7.2, and most of the remarks"

   *Problem.* The list reads as complete, but it is not. (1) Proposition 6.2 (derivatives in real nu) is not formalized at all; Lean has only the version with divided differences at the integers (cone_logDeriv, rexp_cone). (2) Lemmas 9.5 and 9.6 (Poisson summation, integrating factor for the Fourier transform) are not formalized: Proposition 9.7 is proved in Lean from the criterion posdef_of_deriv (PosDef.lean), obtained by averaging over the points (theta+2 pi l)/q from the discrete criterion cosPoly_nonneg. Together with l.1769 ("found when a proof was sought that could be verified in Lean; its Fourier-analytic part ...") a reader would think that the Fourier argument was checked. WC: open.

   *Correction.* "Most results of this paper were formalized ..." and "Not formalized are the expansion in squares and the lower bound of Section 5, Proposition 6.2 (the formal proof uses divided differences at the integers instead, as in Section 7.1 and Remark 7.7), Lemma 7.2, Lemmas 9.5 and 9.6 (Proposition 9.7 is proved formally with a discrete criterion of the kind used in Lemma 7.5), and most of the remarks."

   *How verified.* Read the module descriptions and signatures of RealExponent.lean, PosDef.lean, Product.lean, KernelNeg.lean; no Lean file contains the word Poisson; Product.lean l.500 applies posdef_of_deriv.

4. **overclaim** — Remark 10.6(d), l.1758: "both parts of Proposition 8.5 with the computations described in Remark 10.5"

   *Problem.* The formal computations are different ones. n=10: speeds 8.001, 7.8, 6.001, 5.85, 4.001, 4.4, 2.2, 3.7, 0.001 instead of v_2^2=62, v_4^2=33, v_6^2=23 and 9-k; n=9: other speeds than m-k; n<=8: v_k=m-k+1/100; 16 intervals for n=10 instead of 29; certificates in Bernstein form instead of Sturm's theorem; the bound 2cosh(v tau) instead of the full bound of Lemma 8.7. Part (ii): vectors multiplied by 2^20 and rounded to Gaussian integers; the condition S_{m,0}=0 determines the positive coordinate a, not a radius. WC: open.

   *Correction.* "... with computations of the same kind as those described in Remark 10.5 (with other constants v_k and other subdivisions, and with rounded vectors)".

   *How verified.* Read KernelTenBase.lean, KernelNine.lean, KernelSmall.lean, Reduction.lean, Examples.lean and ExamplesData.lean and compared them with Remark 10.5.

5. **unclear** — Remark 10.6(c), l.1757: "Theorem 9.1 for n>=11 (for n<=10 the formal proof uses Proposition 8.5(i))"

   *Problem.* Proposition 8.5(i) does not prove Theorem 9.1 (positivity of the kernel) for n=9,10; it proves Theorem 1.4 there. WC: open.

   *Correction.* "Theorem 9.1 for n>=11 (for n<=10 the formal proof of Theorem 1.4 uses Proposition 8.5(i))"; keep the number in step with the final Lean files (at present kernel_pos needs m>=10, fsum_prod_nonneg already m>=8).

   *How verified.* Signatures of kernel_pos, shift_range and constOnCircle_iff_of_ge_neg_one.

6. **overclaim** — l.71 "The proof given here was found on 26 December 2026 by an AI system ... that knew of the preprints [Shmalo] and [Khandhawit] only"; l.1766 "The proof of Theorem 1.1 in Sections 2-7 was found on 26 December 2026"; abstract l.37

   *Problem.* Sections 2-7 now contain Section 7.1, which was found during the work in Lean (27/28 December) and which the paper itself calls "even closer to [AFTD]", and Section 5.4, whose integrating factor is taken from [KN] and which was found by a later run. So "the proof given here" is no longer one proof found without knowledge of the complete proofs. WC: l.71 and l.1766 open.

   *Correction.* "The first proof given here (Sections 2-7 without Sections 5.4 and 7.1) was found on 26 December 2026 ..."; in the final note add that Section 7.1 was found on 27/28 December, when the earlier proofs were known.

   *How verified.* Compared with l.219, 223, 825, 1766 and 1773 of the paper itself.

7. **credit** — l.71: "is a theorem of Khandhawit and Nikolov (for H=0 it was proved before by Hornung; see also the notes [Sniper])"

   *Problem.* By l.67 the notes [Sniper] (11/12 December) contain a proof for all H>=0, five days before [KN] (17 December). "See also" hides this. WC: open.

   *Correction.* "(for H=0 it was proved before by Hornung, and the notes [Sniper], dated 11 and 12 December, contain a proof for all H>=0)".

   *How verified.* Comparison of l.67, l.71 and the bibliography. The dates themselves were not checked (no network access).

8. **misprint** — l.67 "The notes [Sniper], dated 12 December" and bibliography l.1813 "11 and 12 December 2026"

   *Problem.* Two different dates. WC: open.

   *Correction.* "dated 11 and 12 December" in l.67 (or correct the entry).

   *How verified.* Read both places.

9. **unclear** — l.67 "Section 6 of [Khandhawit] asks whether the kernel of the paired form of this test is positive for every n"; l.69 "the kernel in question"

   *Problem.* No test has been mentioned before, so "this test" has no antecedent, and "in question" refers back to it. WC: open.

   *Correction.* "These texts use a test built from the Fejer kernel (Section 3); Section 6 of [Khandhawit] asks whether the kernel of its paired form is positive for every n." In l.69: "that the kernel of the paired test is positive for every n".

   *How verified.* Read Section 1.1 from the beginning; first use of "test" is here.

10. **unclear** — l.110-111: "Conversely, if phi is infinitely differentiable ... so that for such phi Theorem 1.2 is equivalent to their lemma"

   *Problem.* After the inserted sentences on [Sniper], [Ledger] and [AFTD], "Conversely" has nothing to be the converse of, and "their lemma" now points to the lemmas of [AFTD]; Lemma 3 of [KN] is meant. WC: open.

   *Correction.* "If phi is infinitely differentiable ..., so that for such phi Theorem 1.2 is equivalent to Lemma 3 of [KN]."

   *How verified.* Read; the mathematical statement (Bernstein: phi(nu)=sum C_i (m^2-nu)^i with C_i>=0) was checked by hand and is right.

11. **unclear** — l.208 "a shorter proof of Theorem 1.1, which avoids Theorem 1.2"

   *Problem.* Contradicts l.876: Lemma 7.5(iv), which this proof uses, contains Theorem 1.2. WC: fixed.

   *Correction.* "a shorter proof of Theorem 1.1, in which a discrete form of Theorem 1.2 with a short proof replaces Sections 4-6".

   *How verified.* By hand: Lemma 7.5(iv) and the mean value theorem for divided differences give Theorem 1.2.

12. **unclear** — Abstract l.41 "for which we give two proofs"; l.367 "Two proofs are given in Section 5"

   *Problem.* l.876 says that Lemma 7.5(iv) gives a third proof of Proposition 4.1. WC: fixed.

   *Correction.* "three proofs" in the abstract (or drop the number), and in l.367 add "a third one is contained in Section 7.1".

   *How verified.* Read; implication Lemma 7.5(iv) => Proposition 4.1 checked by hand.

13. **unclear** — l.876: "So part (iv) contains this theorem"

   *Problem.* This holds only for the first statement of Theorem 1.2. The strict inequality needs one more line. WC: fixed.

   *Correction.* Add: the coefficient a_m of P_{m,m} is positive if (-1)^m phi^(m)>0, and P_{m,m}(k)=0 for k>=1, P_{m,m}(0)=m!^2, so this term is a positive constant.

   *How verified.* By hand.

14. **unclear** — l.1645: "Every regular n-gon of norm rho is a zero, for every real H (see the proof of Proposition 9.2(ii))"; l.1347, proof of 9.2(i), n odd

   *Problem.* Part (ii) assumes H>=-1. And the proof of (i) for odd n uses for H<-1, without saying so, that the sum is constant for a regular n-gon. The fact is true for every real H. WC: (i) fixed, but the reference still says (ii).

   *Correction.* In (i) say: "For a regular n-gon and every real H the sum is a trigonometric polynomial of degree at most n-1 with period 2 pi/n in the argument of z, hence constant." In l.1645 refer to (i).

   *How verified.* By hand; numerically for n=3,...,9 with H<-1.

15. **unclear** — l.1316 "For n<=8 both theorems follow from Proposition 8.5(i), see Remark 8.8"; l.1639 likewise

   *Problem.* Only the absence of further solutions for H>=-1 follows, and it follows from the proof of 8.5(i) (Remark 8.8), since g_k(0)>0 fails for H=-1. The case H<-1, the indices and the estimate in Theorem 1.5 still use Sections 9.1 and 9.5. WC: l.1316 fixed, l.1639 open.

   *Correction.* "For n<=8 the absence of further solutions for H>=-1 follows from the proof of Proposition 8.5(i), see Remark 8.8."

   *How verified.* Dependency graph; read the proofs of Theorems 1.4 and 1.5.

16. **unclear** — Remark 9.8, l.1639: "Lemma 9.3 holds for m>=4, and the condition m>=8 was used in Proposition 9.7 and in the last case"

   *Problem.* m>=8 is also used in the case C_1<=4 of the proof of Theorem 9.1 (q<=1/13, 1/2+1/8<7/10, (3/5)(14/13)<7/10, the lower bound for A and the estimates of B and C). WC: open; there Lemma 9.3 is stated for m>=2, so the first clause has to be changed too.

   *Correction.* "... and the condition m>=8 was used in Proposition 9.7 and at several places of Section 9.4."

   *How verified.* Went through Section 9.4 by hand and noted every use of m.

17. **overclaim** — l.155: "What excludes them for H>=-1 is the positivity of the pair kernel."

   *Problem.* For 6<=n<=8 the paper proves positivity only for the modified kernel V* (Lemma 8.6), not for the pair kernel. WC: open.

   *Correction.* "What excludes them for H>=-1 is the positivity of the pair kernel (for n<=8 of a modified kernel, Lemma 8.6)."

   *How verified.* Section 8.5, Remark 8.8 and Theorem 9.1 (n>=9). On a grid the kernel itself is positive for n=6,7,8, so the sentence is probably true, but it is not proved.

18. **unclear** — l.133: "under the condition on the norms just mentioned"; l.66 "a condition on the norms |x_j|"

   *Problem.* The condition was mentioned in Section 1.1, three pages earlier, and "norm" means ||x|| in this place (solutions of given norm). WC: open.

   *Correction.* l.66: "a condition on the moduli |x_j|"; l.133: "under the condition on the moduli |x_j| mentioned in Section 1.1".

   *How verified.* Read.

19. **unclear** — Abstract l.36, l.42, l.46

   *Problem.* (a) "a proof for all the sums ... with H>=0 and real p": the statement for integers p<n-1 is a different one. (b) "every value of the norm": the norm must be positive. (c) "the proof of this last statement" is said for n=9,10 and n>=45, but the last statement is the one for n>=45 only. WC: (b) still there.

   *Correction.* (a) "a theorem on all the sums"; (b) "every positive value of the norm"; (c) "for n=9,10 and for n>=45 the proofs of these two statements rely on ...". See the shortened abstract below.

   *How verified.* Compared with the theorem quoted in l.68, Theorem 1.3(i) and Proposition 8.5.

20. **suggestion** — Proposition 8.5(i), l.1144-1150

   *Problem.* Stated for g_k(0)>0, while the abstract (nonzero polynomials), Remark 8.8 (needed for H=-1 and for the limit systems), its own proof ("here g_k(0)=0 is allowed") and the Lean theorem regular_of_bounded_degree (g_k not 0) concern the more general statement.

   *Correction.* State (i) for nonzero polynomials g_k with nonnegative coefficients and deg g_k<=n-1-k; keep g_k(0)>0 in (ii). Then the abstract and Remark 8.8 can refer to the statement instead of the proof.

   *How verified.* Went through the proof: g_k(0)>0 is not used in (i). Signature of the Lean theorem.

21. **overclaim** — Remark 10.5, l.1747 and l.1749

   *Problem.* "both parts of Lemma 9.3 for m<=200", "the sums of Proposition 9.7 for m<=150", "(54), N>=0 and V>0 for m<=100": the programs test selected m only (2..40, 60, 100, 200; then 8, 9, 10, 11, 14, 20, 35, 60, 150; then 8, 9, 10, 12, 20, 40, 100) with random factors and points. "confirms the identities in the proofs of Lemmas 8.6 and 8.7 by computer algebra": the identity for Lemma 8.6 is tested exactly with random rational data (n<=9), only those of Lemma 8.7 symbolically. WC: open.

   *Correction.* "for selected m<=200", "for selected m<=150", "for selected m<=100"; "confirms the identity in the proof of Lemma 8.6 with rational data and those of Lemma 8.7 by computer algebra".

   *How verified.* Read the functions shiftkappa, shiftproducts, shiftkernel and refined of code/check_proof.py after my own examination.

22. **credit** — Final note, l.1775 (how the sources were checked)

   *Problem.* The list names 28 of the 30 entries; [Lean] and [Mathlib] are missing. WC: open.

   *Correction.* Add both to the list "only the bibliographic data were checked".

   *How verified.* Script comparing the \\cite keys of the paragraph with the bibliography.

23. **suggestion** — Final note, l.1773: "their corrections concern wording, omitted justifications and credits"

   *Problem.* One referee report (R03) also found that the displayed criterion of the Toeplitz computation, which is no longer in the paper, was not the one the program verified (the conclusion was not affected). Also notes/STATUS.md records that the round on Lemmas 8.6, 8.7 and Proposition 8.5(i) for n=10 was interrupted before it reported.

   *Correction.* Add "and one inexact description of a computation that is no longer part of the paper"; keep the sentence "They found no error in a proof", which agrees with the reports.

   *How verified.* Looked through the verdicts in referee/*.md and STATUS.md after my own examination.

24. **suggestion** — l.184, l.1733, l.173, title

   *Problem.* l.184: the function L is introduced in the proof of Theorem 7.1, not only "in Section 6". l.1733: "all proofs known to us use a test built from the Fejer kernel" is false for n<=4 (Theorem 1.6(i), [NR]). l.173: "cannot be deduced from the symmetry ..., the topology ... alone": "alone" stands far from its list. Title: a conjecture has no solution set.

   *Correction.* "in Sections 6 and 7"; "all proofs for n>=5 known to us"; "cannot be deduced from the following facts alone: ..."; "... and the topology of the solution set".

   *How verified.* Read; dependency graph for l.184.

25. **suggestion** — After Proposition 9.7, l.1571

   *Problem.* The reader asks why at least two factors are required. WC: a remark has been added; I confirm it.

   *Correction.* Facts that I confirm: for one factor (J=1) the sum becomes negative for 2<=m<=7 as C -> 0 (m=6: about -0.0102, m=7: about -0.0030 at the minimum), and it was positive in all tests for m=8,...,59, 100, 200, 400, 1000. The step of the proof fails for J=1 near x=1 exactly if r+1/r^2>2m-1.

   *How verified.* Own scripts t9.py, t10.py; Omega(1)=(2/m)(2m-1-r-r^{-2}) by hand.

26. **suggestion** — lean/README.md on disk (01:25:14); comment "Theorem 7.3" in code/check_proof.py l.356

   *Problem.* README still describes the state with 34 theorems (Theorem 1.4 for n>=11, Theorem 9.1 and real exponents "not covered", old numbering) and contradicts Remark 10.6. The theorem number in the comment is old (now 7.4).

   *Correction.* Replace the README by the prepared lean/scratch/paper/README_new.md with the numbers of the final run; change 7.3 to 7.4.

   *How verified.* Read both README files; searched for old numbers in the programs.

## What was checked

RESULT. No circularity, no gap and no mathematical error found. The findings concern claims, wording and references. It is plain in the abstract, l.68-72, the header of Theorem 1.1, Section 1.4 and the final note that the main theorem was proved before by others; no priority is claimed.

(1) DEPENDENCIES (by script graph.py/deps.py and by hand). 123 labels, no undefined reference; 30 bibliography entries, all cited, no undefined citation, alphabetical order. Labels that are never referenced (cosmetic): (7), (11), (13), (24), (44), Lemma 5.3, Remark 9.8.
Graph ("<-" = uses):
2.1 (series) -> 6.1 -> 2.1 (positivity): no circle, 6.1 uses only the series and the equation; 2.3 <- 2.1; 3.1 <- (4).
5.1 <- 5.2, 5.3, (20), (23). 4.1 <- 5.1, or 5.4 with Q_0 and Q_m, or 7.5(iv). 1.2 <- 4.1. 6.2 <- 6.1.
7.1 <- 6.2 and 1.2; or 7.2 and 1.2 (or [KN, Lemma 3]); or 7.5 and 7.6 (p=m) and Remark 7.7 (real p).
7.4 <- 2.1, 2.2, 2.3, 3.1, 7.1. 1.1 <- 7.4, 2.1, 2.2, 6.1.
8.1 self-contained. 8.2 <- 8.1, 1.1, 3.1, 1.2. 8.3 <- 8.1. 1.3 <- 8.2, 8.3, (40), (41). 1.6 <- 8.1 and elementary arguments.
8.6 <- proof of 3.1. 8.7 self-contained. 8.5(i) <- 8.1, 8.6, 8.7 (and exact computation for n=9,10). 8.5(ii) <- exact computation. Remark 8.8 <- proof of 8.5(i).
9.3 <- (37), (38) of 7.6. 9.4 <- 9.3. 9.7 <- 9.5, 9.6. 9.1 <- 7.1 (C_2>=2), 9.3, 9.4, 9.7. 9.2 <- 3.1.
1.4 <- 9.2, 9.1 (n>=9), 8.8 (n<=8). 9.9 <- 8.1, 3.1, 8.2, 1.4, 8.8, 9.1. 1.5 <- 1.4, 8.1, 1.3(i), argument of 8.3, 9.9, 9.2(i).
Leftovers of the old Section 9: none in the mathematical text. Toeplitz, n>=30 and 6<=n<=29 occur only in the history (l.1769, right) and about Hornung (l.223, right). The numbers n<=8, n>=9, n<=10, n>=45 agree everywhere.

(3)+(4) TABLE: statement | place of the proof | range and cases | auxiliary results. All complete.
Thm 1.1 | after Thm 7.4 | n>=2, H>=0, p=n-1 and real p>n-1; cases Y(r)>0 and Y(r)=0 | 7.4, 2.1, 2.2, 6.1.
Thm 1.2 | Section 4 | n>=2; j=0, 1..m-1, m | 4.1.
Thm 1.3 | Section 8.3 | n>=2, H>=0; Prop 8.2 in the cases 0<alpha<=1, 0<beta<1; beta=1; beta=0 or alpha=0 | 8.1-8.3.
Thm 1.4 | Section 9.1 | n>=3, all real H: H<-1 by 9.2(i), n even and odd; H>=-1 by 9.2(ii) and 9.1 for n>=9, by Remark 8.8 for 3<=n<=8 (by hand).
Thm 1.5 | Section 9.5 | n>=3; Lemma 9.9 in the cases 0<s<1, beta<1; s=0; 0<s<1, beta=1 (n<=8 and n>=9); s=1.
Thm 1.6 | Sections 8.4 | (i) n=2,3,4; for n=4 the cases (a)-(e) exhaust all angles; (ii) odd n>=5, even n>=8, n=6.
Thm 7.1, 7.4 | Section 7 | n>=2, real p>=n-1.
Thm 9.1 | Section 9.4 | n>=9; C_2>=2; C_2<2 with C_1<=4 or C_1>=4.
Prop 8.5 | Section 8.5 | (i) 2<=n<=8 by hand, n=9,10 exact computation; (ii) 45<=n<=59 vectors of order n-1, n>=60 vectors of order N with 59<=N<=117 and intervals [59d+1,118d], d=1,2,4,...; 11<=n<=44 is stated as open.

(2) Abstract, introduction, outline, Section 1.4, Remarks 10.4-10.6 and the final note were compared sentence by sentence with the body and with each other; the deviations are the findings.

CHECKED BY HAND: Lemma 2.3; Prop 3.1; deduction of Thm 1.1 from [KN]; the remark on Bernstein's theorem; Thm 7.1, 7.4 and the proof of Thm 1.1 including Y(r)=0; Lemma 7.2(a),(c),(d); Remark 7.3; Lemma 7.5; Remark 7.7; Lemma 8.1; Prop 8.2, Lemma 8.3, proof of Thm 1.3; the index by deformation; the numbers of Prop 8.5(i) for n<=8; concavity of W; the charts and limit systems; Remarks 8.4, 8.8, 8.9; Prop 9.2; Lemma 9.3(i); all of Section 9.4; Lemma 9.9 and the proof of Thm 1.5; Remarks 10.1-10.4.

CHECKED BY MY OWN PROGRAMS (folder code/referee/T5-whole_*, all passed):
- t1: signs of the n=5 example exactly; V=-1043/5184 for n=6 exactly; the bracket in (43): minimum 1, 2/3, 1/3 for n=2,3,4 (the printed bound 2/9 is right but not sharp), 1/20 for n=5, negative for n=6.
- t2, t3: printed vector for N=59; criterion of Thm 1.6(ii) for n=5,...,40.
- t4, t5: Thm 1.2 for truncated powers, n<=15; Thm 5.1 to 2e-39; Thm 7.1 for n<=9 and p=m, m+0.3, m+1, m+4.7; Lemma 7.2.
- t6: kernel of Section 9 positive on a grid for n=3..15, 20, 30, 45.
- t7: identity of Remark 10.3; (41), (58) and the inverse chart; construction for H<-1, n=3..9.
- t8: symbolic checks of Prop 5.4 and Lemma 7.5.
- t9, t10: both parts of Lemma 9.3 for m=3..29, 60, 100; Prop 9.7 on a grid; one factor only.
- t11: all 74 vectors for Prop 8.5(ii) with 60 digits (smallest |S| 4.3e-4), orders complete, every n>=45 covered (tested to 100000).
- t12, t12b: independent exact proof that W>0 for n=3,...,10 (other estimate than in Remark 10.5: tangent bounds, bisection, exact root counting; 19 intervals for n=9, 63 for n=10); as controls the test fails for n=10 with v_k=m-k (W<0 at theta=pi, tau^2=17/50) and for n=11.
Programs and logs of the authors were read only afterwards; the numbers in Remark 10.5 (7 and 29 intervals, 10^-60, 10^-39, 80 digits, 5<=n<=40) agree with the programs.
Lean: the statements in Remark 10.6(a)-(d) agree with the signatures; no sorry and no native_decide; the 48 listed theorems use only the three standard axioms in the log of 01:16; the definitions used take about 40 lines, as stated.

## What was not checked

Statements, dates and bibliographic data of the cited literature (no network access). Line-by-line proof of Section 5 (only Theorem 5.1 and Prop 5.4 by exact, symbolic or numerical tests). Steps 1-4 of the proof of Prop 9.7 and all details of Lemma 9.3(ii) (numerically only; other referees have these parts). Prop 8.5(ii): the signs were confirmed with 60 digits, not with interval arithmetic of my own. The Lean proofs were not rebuilt and the second checker was not run; I read statements, comments, dates and logs. The new passages of the working copy main_new.tex were not refereed. The older referee reports were only looked through for their verdicts.

## Possible simplifications

SHORTENED ABSTRACT (258 words, each formula counted as one word; the snapshot has 536, the working copy 295 by the same count). Also in code/referee/T5-whole_abstract_proposal.tex:

Let $n\ge2$, and let $x_1,\dots,x_n$ be points of the plane, not all at the origin. If $\sum_j|z-x_j|^{2(n-1)}$ is constant on the unit circle, then the $x_j$ are the vertices of a regular $n$-gon centred at the origin. Nikolov and Rafailov conjectured this in 2011, and several authors proved it in December 2026; Khandhawit and Nikolov treat all sums $\sum_j(H+|z-x_j|^2)^p$ with $H\ge0$ and real $p$. We give another proof and claim no priority. It uses the paired Fej\'er test of Shmalo and Khandhawit and the inequality $\sum_{|k|<n}(1-|k|/n)\,\varphi(k^2)\,e^{ik\theta}\ge0$ for continuous $\varphi$ on $[0,(n-1)^2]$ that are completely monotone up to order $n-1$ in the interior.

For $p=n-1$ and $n\ge3$ the statement holds if and only if $H\ge-1$; for $n\ge9$ and $-1\le H<0$ our proof uses a method of Khandhawit and Nikolov. For these $H$ and every positive norm the solutions, as ordered $n$-tuples modulo rotation, are the $(n-1)!$ nondegenerate zeros of a section of a vector bundle with Euler number $(n-1)!$, and a stability estimate holds uniformly in $H$. The equations have the form $\sum_jx_j^{\,k}g_k(|x_j|^2)=0$, $1\le k<n$, with nonzero polynomials $g_k$ with nonnegative coefficients. For $n\le4$ all nonzero solutions of such systems are regular $n$-gons; for every $n\ge5$ some systems have others, although the topology is the same. With the degrees bounded as in the problem there are no others for $n\le10$, but some for every $n\ge45$; for $n=9,10$ and $n\ge45$ this relies on exact computer arithmetic.

The theorems of the introduction have been verified with the proof assistant Lean, except for the notions of vector bundle and Euler number.

REMARKS ON THE ABSTRACT. (1) In the second paragraph "For these $H$" could be read as $-1\le H<0$; "For all $H\ge-1$" is unambiguous and has the same length. (2) The abstract of the working copy no longer says that the paired test comes from Shmalo and Khandhawit, nor that the case n>=9, -1<=H<0 uses a method of Khandhawit and Nikolov. Both credits should stay. (3) The credit to Hartman is left out here for length; it is in Section 1.4 and Remark 6.3, and no proof depends on his theorem.

SHORTER STRUCTURE (logic checked by hand). (a) Lemma 7.5(iv) and the mean value theorem for divided differences give Theorem 1.2, with strictness from the term a_m P_{m,m}. (b) Lemmas 7.5, 7.6 and Remark 7.7 (which needs only Lemma 6.1(ii), (28) and (30)) give Theorem 7.1 for all real p>=n-1. So Sections 4 and 5 and Proposition 6.2 are not needed for any theorem of the introduction; they could be shortened or moved to an appendix as additional results (explicit squares, lower bound, relation to Hartman). (c) Stating Proposition 8.5(i) for nonzero g_k with nonnegative coefficients shortens Remark 8.8 and makes the references in Sections 1 and 9 exact.
