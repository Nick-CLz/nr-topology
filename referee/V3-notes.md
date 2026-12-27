# V3-notes

**Part:** last reading of `README.md`, `lean/README.md`, `notes/STATUS.md`, of what the paper says about Lean and about its production, and of the four statements of `lean/NRConjecture/Literal.lean` that were added or changed last. Line numbers in the findings refer to the files before the points below were adopted.

**Verdict:** correct after minor corrections. Theorems, Lean names, tables, numbers and credits are described as in the sources, apart from the points below. None of these concerns the statement of a theorem or a proof. The earlier corrections were carried out correctly, but they brought in some inexact sentences, above all point 2.

## Points

1. *Wrong reference* (`notes/STATUS.md`, section 5a). The step that had to say that the set of regular n-gons is closed belongs to the proof of Theorem 1.3(iii), not (ii). This is older than the last corrections.
2. *"Only the degrees of the equations are needed"* for n ≤ 8 (`README.md` twice, Section 1.2 of the paper once). This is too strong: the refined test also needs nonnegative coefficients, as Proposition 8.5(i) and Remark 8.8 say. For H < −1 the degrees are the same, and the statement is false.
3. The same hypothesis is missing where `README.md` and `notes/STATUS.md` summarize Proposition 8.5(i).
4. `lean/README.md` says that two AI runs compared the statements of `Literal` with the paper. V1 and V2 read 19 of the present 22. The three later ones and the extended Lemma 2.1 were compared in this reading, without Lean tests.
5. "A complete build" and "about two minutes" are not supported by the logs. The files were compiled in several steps on two days, together in more than six minutes. They are up to date, and no warning is recorded.
6. Small points: Lean covers most, not all, of the further results; Proposition 9.2(ii) is missing in the list "What is not covered"; `Gk` has no explanation; `lean/README.md` should say that Theorem 1.1 was proved before by Khandhawit and Nikolov; the script named for round V does not contain V3; one inexact sentence each in `README.md`, `code/check_proof.py` and `referee/V1-literal-1.md`.

## The four Lean statements

| Lean | Paper | Result |
|---|---|---|
| `theorem_1_3_i_section` | Theorem 1.3(i): behaviour under rotation, every real H | faithful |
| `theorem_1_3_i_zeros` | Theorem 1.3(i): the zeros are the solutions, every real H | faithful |
| `theorem_1_5_i_index` | index +1 as in Section 8: kernel ℂx, positive determinant on the orthogonal complement, H ≥ −1 | faithful |
| `lemma_2_1_positive` | last sentence of Lemma 2.1, every p > 0 | faithful, even for all real y |

The function F in the first three is (E_1, …, E_{n−1}) of the paper, with the same sign.

## What was compared

A script confirmed that the two tables of `lean/README.md` contain exactly the 96 theorems of `lean/Axioms.lean`, each in a file named in its row. According to the logs, all 96 use only the three standard axioms, and the second checker accepted them (53,127 declarations). All 21 runs of the check program ended with `exit 0`; the numbers in `notes/STATUS.md`, section 5, agree with the program and the logs. The numbers of runs and points and the quoted verdicts agree with the reports. No file to be saved contains a local path.

## Not checked

Lean, the second checker and the check program were not started again; their logs were read. The proofs of the paper were not refereed. Texts of other authors were not opened. Messages of the owner, the state of the repository on GitHub and runs without a report cannot be verified from the files. In the tables of the older rounds only the changed parts were compared. The new paper was read in the working folder, before it replaced `paper/main.tex`.

(Report returned by the reader; saved by the coordinator. All points have been adopted since; for point 5 a complete build of all files in one run was made afterwards.)

## The points in full

1. **error** — notes/STATUS.md, section 5a, lines 190-192: "Lean found no error in the paper. Points of wording that came up: ..."

   *Problem.* Wrong reference. The step "zeros near a regular n-gon are regular n-gons", which needed the remark that the set of these n-gons is closed, stands in the proof of Theorem 1.3(iii), not in that of 1.3(ii). The mistake was already in the committed version; the corrections did not cause it.

   *Correction.* - Lean found no error in the paper. Points of wording that came up: Section 1, "φ(ν) = e^{−tν}" had to say t ≥ 0; in the proof of Theorem 1.3(iii) the step "zeros near a regular n-gon are regular n-gons" uses that the set of these n-gons is closed. Both are corrected.

   *How verified.* Read both versions of the paper: new text line 1002 and committed text line 916. In both the sentence stands under "Proof of (iii)". The proof of (ii) (lines 996-999 and 910-913) does not contain this step and was not changed.

2. **overclaim** — README.md line 48 ("For −1 ≤ H < 0 and n ≤ 8 only the degrees of the equations are needed (Remark 8.8).") and line 115 ("For n ≤ 8 a refined paired test is used instead, which needs only the degrees of the equations (Remark 8.8)."); the same in the new paper, lean/scratch/paper/main_new.tex line 133, Section 1.2 after Theorem 1.4

   *Problem.* Not true as written. The refined test also needs that the radial functions are polynomials with nonnegative coefficients; Proposition 8.5(i) and Remark 8.8 say so. For H < −1 the degrees are the same, but the statement is false for every n ≥ 3 (Theorem 1.4). These sentences came in with the last changes (the wording of README line 115 was proposed by reader U4, point 23).

   *Correction.* README line 48: "For −1 ≤ H < 0 and n ≤ 8 it is enough that the radial functions are polynomials with nonnegative coefficients and bounded degrees (Remark 8.8)."
   
   README line 115: "For n ≤ 8 a refined paired test is used instead, which needs only that the radial functions are polynomials with nonnegative coefficients and bounded degrees (Remark 8.8)."
   
   Paper line 133: "For $n\le8$ the theorem follows from a refinement of the paired test which uses only that the radial functions are polynomials with nonnegative coefficients and bounded degrees (Remark~\ref{rem:smallshift})."

   *How verified.* Read Proposition 8.5 (line 1137) and Remark 8.8 (line 1291) of the paper. Recomputed two examples for n = 3 with the same degrees: H = −3/2 with x = R(1, ω, −ω²), R² = 1/2, ω = e^{2πi/3}, gives a constant sum and is not a regular triangle; g_1 = 1 − y, g_2 = 1 with x = (1, e^{πi/3}, e^{2πi/3}) (example of reader V2) is an irregular zero.

3. **overclaim** — README.md lines 75-77 ("Together with the bound n−1−k for the degree of g_k these properties are enough for n ≤ 10 ...") and notes/STATUS.md lines 21-23 ("if one also uses the bound for the degrees of the radial polynomials, it can be proved for n ≤ 10 ...")

   *Problem.* "These properties" are the symmetry, the bundle and the monotonicity. Proposition 8.5(i) assumes more: nonzero polynomials with nonnegative coefficients. For nondecreasing polynomials with coefficients of any sign nothing is proved in the paper. Reader V2 found the same omission in a comment of the Lean file, and it was corrected there.

   *Correction.* README: "Together with the facts that the g_k are polynomials with nonnegative coefficients and that deg g_k ≤ n−1−k, these properties are enough for n ≤ 10 (by a refined version of the paired test) and still not enough for n ≥ 45; for 11 ≤ n ≤ 44 we do not know (Proposition 8.5)."
   
   STATUS: "if one also uses that the radial functions are polynomials with nonnegative coefficients and the bound for their degrees, it can be proved for n ≤ 10 and still cannot be proved for any n ≥ 45 (for 11 ≤ n ≤ 44 we do not know)."

   *How verified.* Compared with Proposition 8.5 in the paper (line 1137), with the exact wording in Section 1.2 (line 164) and with the hypotheses of proposition_8_5_i in Literal.lean. A short numerical search for n = 5, 6, 8, 9, 10 with nondecreasing polynomials found no further solution, so the shorter claim is unproved, not refuted.

4. **overclaim** — lean/README.md lines 190-191: "Two AI runs compared these statements with the paper, symbol by symbol, and derived the wording of the paper from them in Lean files of their own ..."

   *Problem.* "These statements" are the statements of the first table, now 22. V1 compared 11 and V2 compared 8, together 19. theorem_1_3_i_section, theorem_1_3_i_zeros and theorem_1_5_i_index were added afterwards, and lemma_2_1_positive was extended to all p > 0 afterwards.

   *Correction.* Two AI runs compared the 19 statements which the first table had at that time with the paper, symbol by symbol, and derived the wording of the paper from them in Lean files of their own (`referee/V1-literal-1.md`, `referee/V2-literal-2.md`). The three statements added afterwards (`theorem_1_3_i_section`, `theorem_1_3_i_zeros`, `theorem_1_5_i_index`) and the extended `lemma_2_1_positive` were compared with the paper by a third run, by reading (`referee/V3-notes.md`).

   *How verified.* Counted the statements in the reports V1 ("All eleven statements are faithful") and V2 ("All eight statements are faithful") and in the table of lean/README.md (22 names, checked by script against Axioms.lean); both reports say that they describe the file before the corrections.

5. **overclaim** — lean/README.md line 186 ("a complete build without warnings (7301 jobs)") and line 182 ("about two minutes after Mathlib is there"); notes/STATUS.md line 185 ("complete build without warnings (7301 jobs)")

   *Problem.* The logs show partial builds only. The files were compiled in several steps on 27 and 28 December; the last run of lake build, with 7301 jobs, compiled only Literal and the root file. A build of all 48 files in one run is not on record, and the time of two minutes was not measured: the steps together took more than six minutes. If such a build is made before the files are saved, the sentences can stay, with the time measured there.

   *Correction.* lean/README.md line 186: "Checks made on 28 December 2026: `lake build` ends without errors and warnings (7301 jobs; the files were compiled in several steps on 27 and 28 December, each of them again after its last change, not all in one run);"
   
   lean/README.md line 182: "`lake build` checks all files (after Mathlib is there this takes some minutes)."
   
   notes/STATUS.md line 185: "- Checks of the check: `lake build` ends without errors and warnings (7301 jobs; compiled in several steps on 27 and 28 December, not all files in one run);"

   *How verified.* Read the five build logs (build_all: 9 files, 1 min 44 s; build2 to build5: 11, 10, 2 and 2 files) and the time stamps of the compiled files (36 of 49 from 27 December, 13 from 28 December). In favour of the files: no source is newer than its compiled file, all 48 files are imported by the root, and no warning is recorded. Reader U4 also noted that no build from an empty folder was made.

6. **overclaim** — lean/README.md line 15 ("The files here were written without using theirs, and they also cover the further results of the paper.") and README.md line 129 (table "Layout", row lean/)

   *Problem.* Not all further results are covered: Theorem 5.1 and Proposition 5.4, which README.md lists under "What the paper adds", are not formalized. The first sentence of lean/README.md and the section "What is not covered" say this correctly.

   *Correction.* lean/README.md: "The files here were written without using theirs, and they also cover most of the further results of the paper (see "What is not covered")."
   
   README.md: "| `lean/` | proofs of most of the results in Lean 4; start with `lean/README.md` |"

   *How verified.* Compared with the section "What is not covered" of the same file, with Remark 10.6 and with the 96 names in Axioms.lean; none of them concerns Section 5 apart from Proposition 4.1.

7. **unclear** — lean/README.md, section "What is not covered", lines 135-142

   *Problem.* README.md calls this list "the exact list", but Proposition 9.2(ii) is missing in it. The gap is mentioned only in the section "What is covered" (lines 102-103), in STATUS section 5a and in Remark 10.6.

   *Correction.* Add a bullet: "- Proposition 9.2(ii) as a separate statement; its argument occurs only for n ≥ 9, inside the proof of Theorem 1.4 (`ShiftAll`)."

   *How verified.* Compared the list with Remark 10.6 (line 1700 of the new paper), STATUS lines 178-181 and lean/README.md lines 102-103.

8. **unclear** — lean/README.md lines 114-115: "`coef`, `sys`, `Gk`, `E` (`System`): the coefficients in the expansion of (A + a + b)^m, the systems ..., and the functions E_k(x; H)"

   *Problem.* Four names and only three explanations: `Gk` is not explained. A reader who has to check exactly these definitions will assign them wrongly.

   *Correction.* - `coef`, `sys`, `Gk`, `E` (`System`): the coefficients in the expansion of (A + a + b)^m, the systems Σ_j x_j^k g_k(|x_j|²), the polynomials G_k of the problem, and the functions E_k(x; H) = Σ_j x_j^k G_k(|x_j|²); the meaning of `E` is the theorem `potential_expansion`;

   *How verified.* Read the four definitions in System.lean: Gk n H k y is the coefficient with A = H + 1 + y, and E n H k x is sys (Gk n H) k x.

9. **credit** — lean/README.md line 19: "Theorem 1.1 of the paper, first statement (for `H = 0` this is the conjecture of Nikolov and Rafailov)."

   *Problem.* The file mentions earlier Lean proofs for H = 0 only. It presents the theorem for all H ≥ 0 without saying that it was proved before; a reader who starts with this file does not learn this.

   *Correction.* Theorem 1.1 of the paper, first statement (for `H = 0` this is the conjecture of Nikolov and Rafailov; the theorem is not new: for all H ≥ 0 and all real exponents it was proved before by T. Khandhawit and N. Nikolov, see the main `README.md`).

   *How verified.* Compared with README.md lines 7-24, STATUS item 1 and the abstract of the paper.

10. **unclear** — README.md lines 115-116: "For n ≥ 9 Section 9 of the paper replaces steps 3–5 by the comparison and the cosine sums described under Theorem 1.4 above."

   *Problem.* Under Theorem 1.4 no cosine sums are described. The text there speaks of a comparison with an algebraic function, Poisson summation and an integrating factor. The reader looks for something that is not there.

   *Correction.* For n ≥ 9 Section 9 of the paper replaces steps 3–5 by the comparison and the Fourier-analytic argument described under Theorem 1.4 above.

   *How verified.* Read README.md lines 47-51 and Sections 9.1-9.4 of the paper.

11. **unclear** — notes/STATUS.md line 340: "Round V (28 December; script `workflows/verify-literal-statements.js`; ...)"

   *Problem.* The script named there contains V1 and V2 only. V3 does not occur in it, and there is no other script for V3 in workflows/.

   *Correction.* Round V (28 December; V1 and V2: script `workflows/verify-literal-statements.js`; V3 was started separately afterwards; reports in `referee/`, scripts in `code/referee/`): the file `Literal` and the last changes.

   *How verified.* Searched all files in workflows/ for V3: no match; the script has the two keys V1 and V2 and returns these two results.

12. **overclaim** — code/check_proof.py, introductory comment, lines 8-9: "(All theorems were also verified with Lean, see the folder lean.)"

   *Problem.* Theorem 5.1 is a theorem of the paper and is not formalized. Meant are Theorems 1.1-1.6 and Proposition 8.5, which are named just before.

   *Correction.* (Theorems 1.1-1.6 and Proposition 8.5 were also verified with Lean, see the folder lean.)

   *How verified.* Read the comment and compared it with "What is not covered" in lean/README.md and with Axioms.lean.

13. **unclear** — referee/V1-literal-1.md line 97: "All files are in code/referee/V1-literal-1_*, each with its output (.out)."

   *Problem.* The outputs are not in code/referee, and files with the ending .out are excluded by .gitignore. A reader of the repository will look for them in vain.

   *Correction.* All files are in code/referee/V1-literal-1_* (their outputs are not kept in the repository).

   *How verified.* Listed code/referee: eight Lean files and one Python file of V1, no file with the ending .out; read .gitignore.

## Checked

Read completely: README.md, lean/README.md, notes/STATUS.md (also against the committed version), Remark 10.6, the section on the production of the paper and all sentences on Lean in the paper, the header and the four last statements of Literal.lean. The rest of the paper was read for comparison, small parts of Sections 8 and 9 only quickly.

LEAN: 48 files, 18,223 lines, all imported by the root file; no sorry, native_decide or added axiom. Axioms.lean has 96 names (22 Literal, 24 AsStated, 50 others); a script confirmed that the two tables of lean/README.md contain exactly these names and that each one is in a file named in its row. The lists of definitions agree with the files and with the dependency listing; the 22 statements of the first table use no definition of the project; the two quoted theorems are literal. Logs: three standard axioms for all 96 theorems; the second checker accepted 96 theorems, 53,127 declarations (the value for NDECL).

THE FOUR STATEMENTS: theorem_1_3_i_section, theorem_1_3_i_zeros, theorem_1_5_i_index and lemma_2_1_positive are faithful to Theorem 1.3(i), to the index in Section 8 and to the last sentence of Lemma 2.1; sign and order of the coefficients agree, and the hypotheses can be satisfied.

CHECK PROGRAM: 17 parts, 17 rows, 17 single commands, 21 runs; all 21 new logs end with exit 0; case numbers, ranges and digits in STATUS section 5 agree with the program and the logs.

COUNTS AND REPORTS: 119 and 158 runs, thirteen runs in rounds T, U and V, numbers of points and quoted verdicts of T1-T6, U1-U4, V1 and V2. The description of the earlier Section 9 was compared with commit 3dfa3b1. All named files, folders and scripts exist. Page counts (about eleven, about seven) agree with the new reading copy. No file to be saved contains a local path.

## Not checked

I did not start Lean, lake, nanoda or the check program; builds, axioms, the second checker and the 21 runs were judged from logs and time stamps. The proofs of the paper were not refereed. The texts of other authors, their dates and the web links were not opened (no network); credits were only compared between the paper, the notes and the reports. Not verifiable from the files: the quoted messages of the owner, the state of the repository on GitHub, the order in which results were found, and the runs that left no report (the planning and writing runs for Lean, the readers of web sources). In the tables of the older rounds in STATUS section 6 only the changed parts were compared. The installation commands were not tried, and the LaTeX file was not compiled. paper/main.tex, main.pdf and main.html are still the old version, as announced; I read the new text in the working folder, so the copies have to be compared once more after they are replaced.
