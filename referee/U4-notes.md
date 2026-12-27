# U4-notes

(Report returned by the reader; saved by the coordinator; only local paths were shortened. Line numbers refer to the version of the paper that was read.)

**Part:** U4 (notes): README.md (219 lines), notes/STATUS.md (358 lines), lean/README.md (141 lines), compared with lean/scratch/ref/final/paper.tex. Line numbers below refer to the notes with SHA-1 aeb55e3a…, a7706ea1…, d76bf73e…

**Verdict:** correct after minor corrections

## Findings

1. **error** — notes/STATUS.md l.64, item 16a, last cell: "not known to us; the literature search for this item was interrupted (section 6, round Q)"

   *Problem.* Out of date. The search was repeated on 28 December; l.73-74 and l.289-290 of the same file report its result. Lemma 8.7 is known (Schur's comparison theorem), and the cell does not say so.

   *Correction.* Not found (literature search of 28 December, see below the table). Lemma 8.7, which is used in the proof, is a case of Schur's comparison theorem; the paper says so.

   *How verified.* Compared with l.73-74 and l.289-290 and with the last paragraph of Section 1.4 of the paper (l.218-219).

2. **error** — notes/STATUS.md l.294-295: "T1–T5 did not look at the check programs of the project or at older reports."

   *Problem.* False for T1 and T5. T1 writes that after finishing it compared with the program and the Lean files. T5 writes that programs and logs were read afterwards and that the older reports were looked through for their verdicts. The instruction was only not to look before they had finished.

   *Correction.* T1–T5 were told not to look at the check programs of the project or at older reports before they had finished. T2, T3 and T4 did not look at them at all; T1 compared its result with the program and the Lean files afterwards; T5 read the programs, the logs and the verdicts of the older reports afterwards.

   *How verified.* referee/T1-short.md l.115, T2-kernel.md l.53, T3-products.md l.37, T4-proof.md l.61, T5-whole.md l.193 and its section on own programs; rule text in workflows/referee-new-parts.js l.15.

3. **error** — notes/STATUS.md l.199-200 (caveat about old numbers), with l.191, 220-225, 235-240, 263

   *Problem.* The caveat is too narrow. Not covered are Section 9.6 (l.240), Proposition 9.9 and Remark 9.14 (l.238-239), the overview line l.191 ("Sections 9.3–9.5") and round M (l.263: "estimate (40) for n ≤ 5"; it is now (43), and (40) is another formula). In l.220-222 the word "now" ("now Lemmas 9.4–9.6", "now Lemmas 9.12, 9.13", "now Lemmas 9.7, 9.8") points to numbers that no longer exist or mean something else.

   *Correction.* The overview line N1–N6 and the tables of rounds N, R and M use the numbers of the paper up to commit `3dfa3b1` (Sections 9.2–9.6, Lemmas 9.3–9.15, Proposition 9.9, Remark 9.14 and the formula numbers); "now" in these tables means "in that version". The present Section 9 has another proof with other numbers: the topological form is now Section 9.5, and the estimate for n ≤ 5, (40) in the table of round M, is now (43).

   *How verified.* Numbered all labels of git show 3dfa3b1:paper/main.tex with a script of my own (topological form = Section 9.6, estimate = (40), last lemma = 9.15) and compared with numbers.txt (Section 9.5, (43), Lemma 9.9).

4. **overclaim** — notes/STATUS.md l.41-43 ("is an independent second proof") and l.60 ("An independent second proof, computer-assisted for 9 ≤ n ≤ 29")

   *Problem.* It is not independent: for n ≥ 30 the former Section 9 uses the same two lemmas (Poisson summation, integrating factor; now Lemmas 9.5 and 9.6), the same expansion of cosh and thus the method of Khandhawit and Nikolov. The computation was for 6 ≤ n ≤ 29 (n ≤ 5 by hand). Missing credits: the Toeplitz argument is a weighted form of Khandhawit's Lemma 4.1, and Hornung also uses positive definite Toeplitz matrices (n ≤ 30) and Poisson summation (n ≥ 31).

   *Correction.* l.41-43: "The earlier Section 9 is a second proof: positive definite Toeplitz matrices, computed exactly, for 6 ≤ n ≤ 29 (a weighted form of Khandhawit's Lemma 4.1; Hornung also uses such matrices, for n ≤ 30), and for n ≥ 30 differential inequalities followed by the same two lemmas on Poisson summation and the integrating factor as in the present proof. It is in the git history (commit `3dfa3b1`, `paper/main.tex`)." l.60, Label: "A second proof, computer-assisted for 9 ≤ n ≤ 29, is in the git history (item 5 above)"; l.60, last cell, add at the end: "; Hornung also uses Poisson summation for cosine sums (n ≥ 31)".

   *How verified.* Read the former Section 9 (commit 3dfa3b1) and compared it with the present Sections 9.2-9.4; paper l.214 and l.1711; referee/R13-credit.md issue 5.

5. **error** — notes/STATUS.md l.53 "PROVED (two proofs)" and l.57 "PROVED, with two proofs: Sections 4–7 and the shorter one in Section 7.1"

   *Problem.* Wrong count. The paper has three proofs of Proposition 4.1 (two in Section 5, a third in Section 7.1), and Remark 7.3 is titled "A second proof of Theorem 7.1", so there are three for item 9.

   *Correction.* l.53: "PROVED (three proofs: two in Section 5, a short one in Section 7.1)". l.57: "PROVED, with three proofs: Sections 4–7, a variant with Lemma 7.2 (Remark 7.3), and the shorter one in Section 7.1".

   *How verified.* Paper l.358, l.607, l.771; numbers.txt.

6. **error** — notes/STATUS.md l.135-136 "all 21 runs of 28 December end with `exit 0`"; also README.md l.78 and l.120-124

   *Problem.* Not yet true for the files on disk. logs/check_proof/ contains 22 logs of 27 December. Three of them (shifts, shiftexact, shiftode) belong to parts that no longer exist, and there is none for `short` and `shiftkappa`. run_all_checks.sh does not delete old logs and would list the three dead ones as passed. Also paper/main.tex, .pdf and .html are still the version of commit 3dfa3b1, so every reference of the notes to the present Section 9 points to a file with another Section 9.

   *Correction.* No change of the text is needed if, before the commit, (1) the final paper files are copied to paper/main.tex, main.pdf and main.html, (2) logs/check_proof/shifts.log, shiftexact.log and shiftode.log are removed, (3) `sh code/run_all_checks.sh` is run once with the final program.

   *How verified.* Dates and names of the logs; SHA-1 of paper/main.tex equals that of commit 3dfa3b1; read run_all_checks.sh. I ran all 21 runs myself (logs in my folder): every part passed, exit 0.

7. **credit** — notes/STATUS.md l.122-123 and l.171-172

   *Problem.* The paper says that Section 7.1 was found on 27 and 28 December (l.62) and that the short form of Lemma 9.3, Corollary 9.4 and Section 9.4 goes back to a referee run (l.1711). Line 122 dates both to 28 December and gives everything to the coordinator; l.171 does not name T4 either.

   *Correction.* l.122-123: "The shorter proofs (Section 7.1, found on 27 and 28 December, and Sections 9.1–9.4, found on 28 December) were found by the coordinator while it prepared the proofs for Lean; the present short form of Lemma 9.3, Corollary 9.4 and Section 9.4 was proposed by referee T4. Runs working in parallel wrote most of the Lean files, along a plan made by the coordinator." l.171, end of the first sentence: "Section 7.1 and Sections 9.2–9.4 (Lemma 9.3, Corollary 9.4 and Section 9.4 in the short form proposed by referee T4)."

   *How verified.* Paper l.62 and l.1711; referee/T4-proof.md; STATUS l.41 and l.302, which already name T4.

8. **credit** — notes/STATUS.md l.66, item 17, last cell "Not found"

   *Problem.* The paper (Remark 8.9, last sentence) credits a part of the argument for n = 3 to the repository lts-stopped-targets; the note does not.

   *Correction.* Not found. For n = 3 and H = 0 the relation between the \|x_j\|² and the vector used in Remark 8.9 is in jacksundaynature/lts-stopped-targets, where the equality of the \|x_j\| is deduced from it by an elementary monotonicity argument

   *How verified.* Paper l.1297.

9. **overclaim** — notes/STATUS.md l.175-176 "AI runs compared the statements with the paper (30 of them on 27 December, those added later in round T)"

   *Problem.* T6 examined the 48 theorems that Axioms.lean contained at that time. The 24 theorems of `AsStated` in the present list and the changed statements (for example Theorem 9.1, then only for n ≥ 11) came later and were not part of round T.

   *Correction.* AI runs compared the statements with the paper (30 of them on 27 December; all 48 that existed then in round T, by T6; the file `AsStated` and the statements changed after T6 in the last round, by U3).

   *How verified.* referee/T6-lean-audit.md l.16 and l.44 (48 theorems); 74 names in Axioms.lean, 24 of them in AsStated; T5-whole.md l.45-47 (kernel_pos then needed m ≥ 10); workflows/verify-final-text.js, task U3.

10. **error** — notes/STATUS.md l.325-327

   *Problem.* "For m ≤ 7 the sum itself has negative values" is false for m = 1, where the sum is a positive constant; the paper says 2 ≤ m ≤ 7. "The proof of Theorem 9.1 therefore uses hyperbolic cosines" gives a wrong reason: the hyperbolic cosines belong to the kernel; the point is that their series contains only products of an even number of factors, so the case J = 1 is not needed.

   *Correction.* For the present Section 9: the estimates in the proof of Proposition 9.7 fail for one single factor κ (J = 1). For 2 ≤ m ≤ 7 the sum itself has negative values; for m ≥ 8 no negative value was found (NUMERICAL, referee T3), but there is no proof. The proof of Theorem 9.1 does not need this case, because the series of the hyperbolic cosine contains only products of an even number of factors.

   *How verified.* Paper l.1538 (after the proof of Proposition 9.7) and the proof of Theorem 9.1; for m = 1 the only coefficients are κ(C;0) > 0 and κ(C;1) = 0.

11. **error** — notes/STATUS.md l.150, row `short`: "sums and products in the cone for random elements, m ≤ 12"

   *Problem.* The program does not test sums. It tests restrictions, products and the quotients 1/(A − φ) (Lemma 7.5(i)-(iii)).

   *Correction.* restrictions, products and quotients 1/(A − φ) in the cone for random elements, m ≤ 12

   *How verified.* Read the function short in code/check_proof.py and ran it (144 cases).

12. **overclaim** — notes/STATUS.md l.149, l.152, l.153

   *Problem.* The ranges read as if every n or m in them were tested. Only selected values are; Remark 10.5 of the paper says so ("for selected values of m"). For Lemmas 9.5 and 9.6 the kind of check is missing.

   *Correction.* l.149: "kernel at H = −1 for 18 values of n from 3 to 2500". l.152: "Section 9.3: Lemmas 9.5 and 9.6 on examples (12 and 125 cases, NUMERICAL); …" and "the proposition itself by direct summation for nine values of m from 8 to 150 and 2 to 6 factors (469,980 cases, NUMERICAL)". l.153: "for random C_1 > C_2 and seven values of n from 9 to 101".

   *How verified.* Lists in code/check_proof.py: n = 3..13, 16, 21, 32, 61, 150, 607 and 2500; m = 8, 9, 10, 11, 14, 20, 35, 60, 150; m = 8, 9, 10, 12, 20, 40, 100. The case numbers agree with my runs.

13. **error** — notes/STATUS.md l.61, item 13: "an earlier version, which differed only in the kernel estimate, was examined line by line by R08"

   *Problem.* The argument for the index +1 is also different now: the former version used the continuity of the determinant in H, starting from H ≥ 0; the present one uses the sign of the determinant in Lemma 8.1.

   *Correction.* an earlier version, which differed in the kernel estimate and in the argument for the index +1 (now Lemma 8.1, before a continuity argument in H), was examined line by line by R08

   *How verified.* Compared the former Section 9.6 (commit 3dfa3b1) with the present Section 9.5.

14. **unclear** — notes/STATUS.md l.280-281, l.286 and l.289-291 (round Q)

   *Problem.* The present tense ("has NOT been examined independently as a whole. What exists instead", "there is no check by anyone but the coordinator") contradicts l.289-291. The last sentence ("A critical reading of these passages by another AI run found no error and no gap") names no run; there is no report of it in the project, and it is not in the count of l.124-128. "including the computation for n = 9 and 10" can be read as if Lean had checked the computation of the paper; Lean has its own one. The best independent check is not mentioned: the exact proof by T5 that W > 0 for n = 3, …, 10.

   *Correction.* l.280-281: "So the text that was new since round P had not been examined independently as a whole at that time. What existed instead:" l.286: "for n = 10, for Lemma 8.7 with v > d and for Remark 8.8 there was at that time no check by anyone but the coordinator." l.289-291: "**What replaced this round (28 December):** Lemmas 8.6 and 8.7 (with v ≥ d) and Proposition 8.5(i) for all n ≤ 10 are verified in Lean (section 5a; for n = 9 and 10 with a computation of its own, with other numbers v_k and other intervals); referee T5 proved W > 0 for 3 ≤ n ≤ 10 again by an exact computation with other estimates (19 intervals for n = 9, 63 for n = 10) and checked the numbers for n ≤ 8 by hand; and the literature search was repeated (end of section 2)." Keep the sentence about the critical reading only if the run is named ("no report on file") and counted in section 4.

   *How verified.* Text search for that reading in README, notes, referee, workflows and code: it occurs only in STATUS.md. I ran T5's programs T5-whole_t12.py and T5-whole_t12b.py again: 19 and 63 intervals, all tests passed, the two controls fail as they must.

15. **unclear** — notes/STATUS.md l.112-114, l.190, l.192, l.227

   *Problem.* The names of versions mislead a new reader. "wrote Section 9" (l.114) means the former Section 9. "paper before Section 9 was rewritten" (l.190) sounds like the rewriting of 28 December. "final round" (l.192, l.227) was followed by rounds L, M, P, Q, T and U.

   *Correction.* l.112: "The first proof for −1 ≤ H < 0, n ≥ 30, was found by the coordinator with a team of five parallel runs …"; l.114: "the coordinator then derived everything again and wrote the former Section 9 (replaced on 28 December, see section 2, item 5)." l.190: "the paper of 26 December (commit `9dabdfb`)". l.192: "round on the paper with the first version of Section 9 and Theorem 1.5". l.227: "Round R (then planned as the final round; script `workflows/referee-final-round.js`)."

   *How verified.* git log; sections 2 and 6 of STATUS.md.

16. **unclear** — notes/STATUS.md l.166-167 "Item 5 is covered for the integer parameters that the theorems need, in the form of Lemma 7.5(iv)"; table in lean/README.md

   *Problem.* Item 5 is Proposition 4.1, which has only integer parameters (0 ≤ j ≤ m = n − 1). It is covered completely: `kernel_sum_nonneg` is this statement up to the positive factor j!²/n. The sentence sounds like a gap, and the Lean table has no row for Proposition 4.1.

   *Correction.* STATUS l.166-167: "Item 5 (Proposition 4.1) is covered (`kernel_sum_nonneg`, up to a positive factor); item 8 only in the discrete form of Section 7.1." lean/README.md, new row after Proposition 3.1: "| Proposition 4.1 (Q_j ≥ 0, up to the positive factor j!²/n) | `kernel_sum_nonneg` | `Kernel` |".

   *How verified.* Compared formula (eq:Q) and Proposition 4.1 with the Lean statement; the product of (m−i)² − k² over i < j equals j!² C(m−k,j) C(m+k,j) (checked exactly for m ≤ 12).

17. **suggestion** — notes/STATUS.md l.127-128, l.131 and the table l.186-197

   *Problem.* The last round (four runs U1–U4, script workflows/verify-final-text.js) does not occur in the list of rounds, in the count of runs or in the closing sentence of section 4.

   *Correction.* Table: "| U1–U4 | Sections 9.1–9.4 again; all other changes of the text; the file `AsStated` and the last changes of the Lean statements; these notes | the final text of 28 December | see "Round U" below |". l.127-128: "After that: 23 for the Lean proofs (5 for the plan, 18 for the files), 7 in round T (T1–T6 and one run that extended a Lean file), 4 in round U and 2 readers of web sources." l.131: "the runs of rounds A, F, N, R, L, M, P, Q, T and U".

   *How verified.* workflows/verify-final-text.js; the sum 119 up to round Q is right (36+17+9+5+6+6+13+7+3+5+4+8).

18. **unclear** — notes/STATUS.md, small points: l.13, l.62, l.130, l.161, l.202

   *Problem.* l.13 uses "the coordinator" before it is explained (l.28). l.62 "(L3 also found a second proof)": only for n = 4. l.130 "two arguments that worked": there are now also the two shorter ones. l.161 "about 17548 lines": the number is exact. l.202: the reports T1–T6 were also saved from the returned results.

   *Correction.* l.13: "Readings adopted by the coordinating AI run (below: "the coordinator"; judgement calls, not confirmed by the owner):". l.62: "(L3 also found a second proof for n = 4)". l.130: "two arguments that worked (later two shorter ones, found during the work with Lean)". l.161: "47 files, 17,548 lines". l.202: "(A2, A4 and A8, and later L3, L5, L6, P1, P3, P5 and T1–T6, returned their report as a result …)".

   *How verified.* wc over the 47 Lean files (17,548 lines); referee/L3-small-n-last.md (second proof only of the direction statement for n = 4); lean/scratch/ref/save_reports.py.

19. **suggestion** — notes/STATUS.md l.339-340 "(Sections 2–7 are the proof of the conjecture: about twelve pages; with Section 7.1 instead of Sections 4–6 it is shorter)"

   *Problem.* In the reading copy Sections 2–7 go from the lower part of page 7 to the upper part of page 21, about 13.5 pages; they contain two proofs.

   *Correction.* (the first proof is Sections 2–7 without Section 7.1, about eleven pages in the reading copy; with Section 7.1 instead of Sections 4–6 about seven)

   *How verified.* Positions of the section titles in paper.pdf, read with PyMuPDF.

20. **credit** — README.md l.15-17: "close to those in the AFTD Lean files, which this project did not know when it found the proof"

   *Problem.* True for the first proof only. The paper gives two proofs and says that the second one (Section 7.1) was found when these texts were known and is even closer to the AFTD files (l.62, l.210).

   *Correction.* What the paper offers is another proof (its main steps are different from those of Khandhawit and Nikolov, but close to those in the AFTD Lean files, which this project did not know when it found this proof; a shorter proof, Section 7.1, which is even closer to the AFTD files, was found on 27 and 28 December, when these texts were known) and some further results, listed below.

   *How verified.* Paper l.62 and l.210.

21. **credit** — README.md l.106-107: "and there is also a half-page elementary proof by an integrating factor"

   *Problem.* The credit is missing: the integrating factor is taken from the proof of Lemma 3 of Khandhawit and Nikolov (the paper says so in Section 1.4, STATUS in item 7).

   *Correction.* and there is also a short elementary proof by an integrating factor, an idea taken from the proof of Lemma 3 of Khandhawit and Nikolov.

   *How verified.* Paper l.214 (last sentence) and Section 5.4; STATUS l.55.

22. **credit** — README.md l.112-114 (Section 7.1)

   *Problem.* Divided differences are named as if they were new here. The paper says that this proof is even closer to AFTD because it works with divided differences throughout. The recursion in the exponent is available only for p = n − 1; for real p the paper uses an integral formula (Remark 7.7).

   *Correction.* Section 7.1 of the paper contains a shorter version of steps 3–5, found while the proof was prepared for Lean: divided differences instead of derivatives (as in the AFTD Lean files), for the exponent n − 1 a recursion in the exponent instead of the differential equation, and a look at the minimum of the polynomials of step 5.

   *How verified.* Paper l.210, Section 7.1 and Remark 7.7.

23. **error** — README.md l.109-110: "and Section 9 of the paper replaces it by the comparison described under Theorem 1.4 above"

   *Problem.* Section 9 does this only for n ≥ 9; for n ≤ 8 the refined paired test is used (Remark 8.8). And not only step 3 is replaced: steps 4 and 5 also get a substitute (the cosine sums of products, by Poisson summation and an integrating factor).

   *Correction.* For n ≤ 8 the refined paired test is used instead, which needs only the degrees of the equations (Remark 8.8). For n ≥ 9 Section 9 of the paper replaces steps 3–5, where they fail, by the comparison and the cosine sums described under Theorem 1.4 above.

   *How verified.* Paper Section 9.1 (text before and after Proposition 9.2), Section 9.4, Remark 8.8.

24. **credit** — README.md l.62-65 (Proposition 8.5)

   *Problem.* The paper (Section 1.4 and the text at Lemma 8.7) and STATUS l.74 say that the comparison of chords used in the proof is a case of Schur's comparison theorem. The README lists Proposition 8.5 under "What the paper adds" without this.

   *Correction.* Add at the end of the item: "(The comparison of chords used in the proof, Lemma 8.7, is a case of Schur's comparison theorem.)"

   *How verified.* Paper l.219; STATUS l.74.

25. **misprint** — README.md l.9 "(dated 12 December, …)" and notes/STATUS.md l.49 "(dated 12 Dec: …)"

   *Problem.* The paper and STATUS l.91 date these notes 11 and 12 December.

   *Correction.* README l.9: "(dated 11 and 12 December, …)". STATUS l.49: "(dated 11 and 12 Dec: …)".

   *How verified.* Paper l.58 and the bibliography; STATUS l.91.

26. **unclear** — README.md l.31 "the polynomials to which everything reduces" and l.149-150 (which part belongs to which section)

   *Problem.* l.31: only Theorem 1.2 reduces to these polynomials, not Theorems 1.4–1.6. l.149: the part `negative` also belongs to Section 9 (Proposition 9.2(i)) but is not mentioned.

   *Correction.* l.31: "the polynomials to which Theorem 1.2 reduces are written as sums of squares of Gegenbauer polynomials". l.149: "`short` belongs to Section 7.1, `negative` and the parts from `shiftkappa` to `shifttopology` to Section 9 (negative shifts and the topological form)".

   *How verified.* Paper Sections 4 and 9; output of the part `negative`.

27. **error** — lean/README.md l.115-117: "The computations are carried out by the kernel of Lean itself (`decide +kernel`, exact rational numbers and integers)."

   *Problem.* This describes part (ii) only. `decide +kernel` occurs in ExamplesData (74 times, part (ii)) and in Limits (9 times, Theorem 1.6(ii)). Part (i) (KernelSmall, KernelNine, KernelTen…) does not use it; there explicit certificates with rational coefficients are checked by ordinary tactics.

   *Correction.* - **Proposition 8.5.** The computations have another form than in the paper. Part (i): other numbers v_k and other intervals for cos θ (2 for n = 9, 16 for n = 10); on each interval explicit polynomial identities with rational coefficients, checked by ordinary tactics (`ring`, `positivity`). Part (ii): the same 74 vectors, multiplied by 2^20 and rounded to integers; here the kernel of Lean itself evaluates the conditions (`decide +kernel`). No compiled code is used in either part.

   *How verified.* grep over all 47 files; read KernelSmall, KernelTenBase, KernelTen1 and ExamplesData.

28. **error** — lean/README.md l.5-6, l.81, l.91, l.93-95 (the definitions a human has to read)

   *Problem.* The statements named in l.81 need 17 of the 18 definitions; `G` is not among them. The theorems of the introduction alone need only 12. Some variants in the table need six more definitions that are not explained. `kerCoeff` and `cosPoly` occur in none of the 74 statements; `wt` and `G` are missing in the second list. For a reader who has to check exactly this list it should be exact.

   *Correction.* l.5-6: "(17 short definitions, about 45 lines, for the theorems of the introduction and the main auxiliary results; they are listed below)". l.81: "… and Proposition 8.5 depend on these 17 definitions (the theorems of the introduction on all except `fourierR`, `dir`, `pairV`, `pairVstar` and `expSum`):". l.91: "- `expSum` (`Chord`): the sum Σ_j A_j e^{λ_j t}." New paragraph after it: "Some variants in the table use six more: `Conjecture`, `ShiftedConjecture` (`Defs`: the conjecture for one n, for different points), `potentialExp`, `exponentE` (`Exponent`: the sum with an integer exponent p, and its Fourier coefficients up to the sign (−1)^k), `cc` (`Radial`: (H + 1 + r²)/r) and `G` (`Radial`: the coefficient of v^k in (C + v + 1/v)^m)." l.93-95: "… `AsStated.cone_iff` uses only `K` (which is defined by `P`). The other statements about Sections 4, 7 and 9 use `G` (`Radial`), `Cone` (`Cone`), `nodeProd` (`Kernel`), `wt` (`PairTest`), `rexpG` (`RealExponent`), `zz`, `kap`, `bet`, `fsum`, `kk` (`Approx`), `stabnegC` and `stabnegG` (`StabilityNeg`)."

   *How verified.* A Lean program of my own (U4/Deps.lean) lists for each of the 74 statements all project definitions on which it depends, directly or through other definitions; the result was compared by script with the table and with the two lists; the lines of the definitions were counted (44 for the 17, 33 for the 12).

29. **unclear** — lean/README.md l.135-136: "The last command prints the axioms used by each theorem of the table"

   *Problem.* Axioms.lean lists 74 theorems, the table 67 of them. Missing in the table: isRegularPolygon_iff_exists, constOnCircle_iff_of_le_ten, shift_range_of_le_ten, shift_card_iff_of_le_ten, kernel_sum_nonneg, rexp_kernel, AsStated.K_iff.

   *Correction.* The last command prints the axioms used by each of the 74 theorems listed in `Axioms.lean` (those of the table and seven more); every line has to show only `propext`, `Classical.choice` and `Quot.sound`, the three standard axioms of Lean.

   *How verified.* Compared the names of the table (with the abbreviations "…_ii" written out) with Axioms.lean by script; every name of the table is in Axioms.lean. If the row for Proposition 4.1 is added, there are six more.

## What was checked

All three notes were read completely and compared sentence by sentence with the paper. Everything not listed in the findings agreed.

PAPER: numbers of theorems, lemmas, remarks, sections and formulas against numbers.txt; ranges of n and H; labels PROVED / EXACT / NUMERICAL / OPEN; the list of prior work, dates and credits against Sections 1.1 and 1.4, the bibliography and the section on how the paper was produced. The statement that Theorems 1.1-1.6 need no computer and that Proposition 8.5 does for n = 9, 10 and n >= 45 agrees with the paper.

PROGRAMS: I ran all 21 runs of code/check_proof.py that run_all_checks.sh contains, one after another (Python 3.12, together 167 s, longest 34 s). Every part passed with exit 0. The case numbers in section 5 of STATUS agree with the output, apart from the points of wording above. The 17 single commands in the README are the 17 parts of the program and the 17 rows of the table. I also ran T5's independent exact proof of W > 0 for n = 3..10 again (passed).

LEAN: 47 files, 17,548 lines, versions 4.37.1; no sorry, native_decide or additional axiom. Every theorem named in the table exists in a file named there and in Axioms.lean. I checked each of the 47 files again against the compiled modules: exit 0 and no message at all. I printed the axioms of all 74 theorems myself: only the three standard ones. The second checker finished at 02:35 with the final files: 74 theorems accepted, 52,998 declarations; so the sentence about nanoda is true, and NDECL = 52,998. I repeated the three negative tests (false axiom, gap, altered proof): all rejected, the three controls accepted. nanoda is part of the installed toolchain, as stated.

REPORTS AND COUNTS: the statements about T1-T6 against the six reports; 119 = sum of the runs listed up to round Q; 13 of 17 reports of the first two passes exist; samples of the numbers for rounds A, N, R, L, M and P against the reports (for example A1, A2, A4, N1, N2, L3, L6, L7, M2, P2, P4).

FILES: every path named in the notes exists, except paper/draft-limits.tex, which STATUS itself describes as a former name. No file that would be committed contains a local path, except a search pattern in code/referee/Q3-changes_3_notes.py. Commits c2ef802, 9dabdfb, 657b00b, 47437f9 and 3dfa3b1 are what the notes say. The former Section 9 (commit 3dfa3b1) was compared with the present one for statements that were true for the former one only.

My scripts and logs are in code/referee/U4-notes_*. No existing file was changed.

## What was not checked

The texts of other authors (no network): the prior-work table and the credits were compared only with the paper and with the reports R13, M3 and A7, not with the sources; the same holds for the three references on Schur's theorem in STATUS l.74. Statements about past runs that left no file: the 23 runs for Lean, the readers of web sources, the order in which things were found, and the quoted words of the owner. Whether the repository on GitHub is public and what it shows. In the tables of the older rounds A to P only samples of the numbers were compared. A few numbers I did not find in the reports by a text search (N5: 1,410,555 pairs; R09: 574,483 and 230,732 runs; R01: 3289 points; L4: 72,000 systems; N4: deviation below 10^-57); they may be written there in another form, and I did not follow this up, so they are neither confirmed nor refuted. The list of failed ideas in STATUS section 7 was checked only where the paper or a program covers it. No complete build from an empty folder was made: I checked the files one by one against the existing compiled modules and read the build logs, which are incremental. The mathematics of the paper was not refereed here. The placeholders LASTROUND, NDECL and @@REFEREES@@ were ignored, as instructed.
