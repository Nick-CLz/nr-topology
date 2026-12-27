# P4-notes: the new versions of README.md and notes/STATUS.md, compared with the paper and with the repository

Objects: the new version of `README.md` (182 lines) and the new version of `notes/STATUS.md` (267 lines). They were compared with the new
version of `paper/main.tex` (cited as "paper l. ..."), its typeset text, the check program, the data file, the logs, the workflow scripts and the
reports in `referee/`. Placeholders `@@...@@` were ignored.

Script: `code/referee/P4-notes_1_fixes.py`. It contains the 55 replacement texts of this report as exact (old, new) pairs and tests that every old
text occurs exactly once, that all pairs can be applied together, and that every number of a theorem, lemma, proposition, remark, corollary and
section in the notes exists in the typeset paper, before and after the changes. It writes nothing.

## Verdict: gap (credits only; no theorem, no range and no proof is concerned)

- All numbers of statements, sections and equations, all ranges of n and H, all labels, dates, paths and check parts, and all but one of the
  numbers taken from reports and logs are right.
- Issues 1 and 2 are about **by whom** something was proved. At these places the notes still have the wording that the paper had before the changes
  that M3 asked for: they credit the notes [Sniper] with less than the paper does, and they list as "not found in the earlier texts" two things
  that the paper says are, in part, in [Sniper] and in the AFTD files. By the rule of the task these two are not minor. Each is repaired by
  replacing a few sentences.
- Issues 3 to 21 are minor. Issue 10 is the one passage that was true before Proposition 8.5 existed and is not any more.
- Personal data: none.

## Issues

"R" is the new README, "S" the new STATUS; the numbers are lines. The exact replacement texts are in the last section, under the same numbers.

### 1. (gap) The notes [Sniper] get less credit for the main theorem than in the paper

- Where: R 8-11, "in notes in the repository `FlareZ123/sniper` (12 December, distinct points, all shifts H ≥ 0) ... and, in the most general form
  (all shifts H ≥ 0, all real exponents), by T. Khandhawit and N. Nikolov"; R 16, "for distinct points also sniper; for H = 0 also Hornung, AFTD,
  proof-ledger"; S 39, "n ≥ 3 distinct points, H ≥ 0: FlareZ123/sniper (12 Dec)"; S 78, "n ≥ 3 distinct points, all H ≥ 0, integer exponents".
- Paper l. 66: the notes "contain a proof for all H>=0. One of them allows repeated points, and also weights and different shifts under a condition on
  pairs of points which holds for equal weights and equal shifts; another one shows that nonintegral exponents cannot occur. By their own account these
  two notes have not been reviewed independently." Header of Theorem 1.1 (l. 78): "Khandhawit and Nikolov; see also [Sniper]; the first statement for
  H=0 also in [Hornung, AFTD], for distinct points in [Ledger]". The superlative "the most general of these results" was removed from the abstract.
- So a reader of the notes learns that for repeated points and H > 0, and for nonintegral exponents, there is only the proof of 17 December; the paper
  says that notes dated 12 December have this too. S 217 says that the corresponding findings of M3 were adopted; they were adopted in the paper only.
- Two smaller credits of the same kind: [Ledger] assumes distinct points (l. 78; missing in R 10 and S 80), and the inequality for the powers
  ((n−1)²−ν)^i, i ≥ 2, is also proved in [Sniper] and [Ledger] (l. 109; missing in R 24 and S 40).
- Fixes 1a to 1g.

### 2. (gap) The list "What the paper adds (not found in the earlier texts)" is longer than the list in the paper

- R 33-34, Theorem 7.4: "only the Fourier coefficients of orders 1, …, n−1 are needed; ... negative shifts H > −1 as long as all summands stay
  nonnegative on the circle", and S 48: "For integer exponents and H ≥ 0 the argument of FlareZ123/sniper also uses only these coefficients; real
  exponents and negative H: not found". Paper l. 230 lists only the case of **real** exponents as not found: "for integer exponents the argument of
  [Sniper] also uses only the Fourier coefficients of orders up to n-1, and the hypotheses of one of these notes admit, although negative shifts are not
  mentioned there, every common shift H>=-1 for which all summands are nonnegative on the circle". (M3, issue 1, with a proof.)
- R 26-28: the decomposition into squares of Gegenbauer polynomials stands in the list of additions, and only the nonnegativity is credited to AFTD. Paper
  l. 218: "As far as we can tell from summaries of the Lean source, that proof also rests on squares of the same Gegenbauer polynomials". The second
  opinion on A7 warns against exactly this ("If that suggested wording were used, the paper would contain a new false claim of novelty"). What the
  paper claims (l. 220) is the explicit formula for the coefficients and the lower bound, both for real λ > 1 (l. 420, Proposition 5.4); R 27 says λ ≥ 1.
- R 13-14: "What the paper offers is a different proof". Paper l. 71: the main steps "are different from those of [KN] (they are close to those of
  [AFTD])"; l. 219: "the route of Sections 4-6 is close to the one taken there".
- Fixes 2a to 2d.

### 3. (minor) Items 6 and 7 of the table in S

S 44 speaks of "a closed formula for the coefficients, all real λ ≥ 1". The formula contains the terminating sum Ψ and is for λ > 1 (for λ = 1 there is
one square only, l. 418); the paper says "an explicit formula ..., as a terminating sum of positive terms". The same row does not say that the squares are
those of the AFTD files. S 45: the bound needs λ > 1 and |θ| ≤ π (Proposition 5.4). Fixes 3a to 3c.

### 4. (minor) Three README bullets leave out credits that the paper gives

R 31: the nondegeneracy for H = 0 is also stated in [Sniper] (l. 228). R 32: Shmalo has explicit constants also for every n under a condition on the norms,
and [Sniper] has a square-root estimate for H = 0 in an annulus (l. 132). R 44-48: further solutions have at least three different moduli by [Sniper]
(l. 991), and elementary proofs of the conjecture for n = 3 and n = 4 were known (l. 170). The STATUS has all this (S 41, 52, 78). Fixes 4a to 4c.

### 5. (minor) Who found the earlier proofs, and when

- R 11-13: "it learned of the complete proofs later the same day". By l. 1755 the search of 26 December (A7) found Hornung, AFTD, Ledger and KN; the notes
  [Sniper], which R 8 names among the complete proofs, were found by R13 on 27 December.
- R 65-66: "one of them found the earlier proofs listed above". Two of them did, A7 and R13.
- S 68, heading "found on 26 and 27 December 2026, after the proof", against S 73 and S 75, "known to the project from the start", "known from the start".
- S 89: "described only the first two preprints". The first two rows of the table above are now `mxym/math` and Shmalo; meant are Shmalo and Khandhawit.
- Fixes 5a to 5d.

### 6. (minor) Theorem 1.2 without the continuity on the closed interval

R 23, R 77 and S 40 ask only that φ is completely monotone on the open interval (0, (n−1)²), but the sum contains φ(0) and φ((n−1)²). As written the statement
is false: take φ = 1 on (0, (n−1)²] and φ(0) = 0; then the sum is F_n − 1, which is −1 at the zeros of the Fejér kernel F_n (for n = 2 it is cos θ). Theorem 1.2
assumes that φ is continuous on [0, (n−1)²]; the abstract was corrected for the same reason. R 77 also lacks "up to order n−1". Fixes 6a to 6c.

### 7. (minor) The class of functions in Theorem 1.6

R 44-45, "arbitrary nondecreasing positive functions g_k": the theorem is about C¹ functions, and without C¹ the sentence "the regular n-gons are nondegenerate
zeros of index +1" has no meaning. S 52, "C¹ functions g_k > 0": the theorem allows g_k(0) = 0 (l. 163, "positive on (0,∞)"), which is needed for H = −1. Fixes 7a, 7b.

### 8. (minor) n ≥ 3 is missing in Theorem 1.5

R 40-43 and S 51. For n = 2 the statement holds for every real H (l. 140), so "For H < −1 there are radii at which the section has further zeros" and "holds
exactly for H ≥ −1" are false for n = 2. Fixes 8a, 8b.

### 9. (minor) R 55-58, "But it cannot be *proved* by topology alone"

The sentence is unqualified and the next one says that for n ≤ 4 "these properties are enough", which reads like a contradiction. It also says that the indices of
the extra zeros in Theorem 1.6 cancel ("this really happens for every n ≥ 5"); the paper says so only if there are finitely many of them (l. 933). Fix 9.

### 10. (minor) R 58-60, what remains OPEN

"What remains OPEN: a topological proof for n ≥ 5 that uses more special properties of the radial functions. The bound n−1−k for the degree of g_k is enough for
n = 5 and not enough for n ≥ 45 (Proposition 8.5)." This was right before Proposition 8.5. Now the second sentence answers the first one for n = 5, and the
range that is really open for this property, 6 ≤ n ≤ 44, is not named here. S 58-59 has the right statement: open is a proof for all n that does not use the
positivity of the pair kernel (the proof for n = 5 uses an estimate of that kernel, l. 1064). Fix 10.

### 11. (minor) R 83-84, "replaces steps 3–5"

Section 9 still uses steps 4 and 5 for the powers φ(ν) = ((n−1)²−ν)^i: l. 1201 and 1206 (Section 9.2, all n from 6 to 29) and l. 1607 (Section 9.5). And the radial
functions belong to two different *families* of solutions (l. 140, 200), not to "two different solutions". Fix 11.

### 12. (minor) S 50, "Theorem 1.4 = Proposition 9.2(ii) + Theorem 9.1"

Theorem 1.4 is an equivalence; the part H < −1 is Proposition 9.2(i), which is item 11 of the same table. Fix 12.

### 13. (minor) S 33-34 and S 20

"the question how much topology alone can prove was answered (Theorem 1.6, Proposition 8.5)": with the bound for the degrees it is not answered for 6 ≤ n ≤ 44, as S 55
says. S 20, "(items 14–17 below)": Theorem 1.6 and Proposition 8.5 are the items 14 to 16b; item 17 is Remark 10.4. Fixes 13a, 13b.

### 14. (minor) S 61-62, what "not found" rests on

M3 opened the sources again and made two searches, and it changed what counts as found (issue 2); it belongs in the list. Proposition 8.5 is later than all these searches. L6
had searched for systems with weights that depend on k, and no checker had the task to search the literature for systems with bounded degrees (scripts of the rounds L, M and P). Items 16a and 16b say "Not found", so the
reader should be told. Rule 2 of S section 9 asks for this ("say how far the search went"). Fix 14.

### 15. (minor) R 29, "Modulo rotation and scaling the solutions are the (n−1)! nondegenerate zeros of a section"

The equations are not invariant under scaling, and the section depends on the norm: Theorem 1.3(i) fixes ρ. The abstract was corrected for this. Fix 15.

### 16. (minor) Numbers of runs in S

- S 106-109: "Counting everything ..." and at the end "(second opinions not counted)". The "9 in round A" are A1 to A8 and the second opinion on A7, so one is counted.
- S 148, "F3, F5–F8 did not report", against "6 in round F" in S 107: eight referees were planned, six were started, three reported.
- S 150, "R01–R13 (+ rechecks)": there was no recheck in round R (it starts only after a gap or a fatal issue, and S 181 says that there was none), and there is no such file.
- Fixes 16a to 16d.

### 17. (minor) Tasks of round L in S 204-207

L2 had the proof of Theorem 1.6(i) up to case (d) for n = 4, L3 had case (e) and the completeness of the cases; they were not a "first" and a "second reader" of the
whole part. L4 had Theorem 1.6 and Remark 8.6, not only part (i). L5: 5 of its 15 exact counts and 28 of its 76 numerical cases have H ≥ −1, so "agree with the statement
for H < −1" is too narrow. Evidence: `workflows/verify-limits.js` and the reports. Fixes 17a to 17d.

### 18. (minor) S 181, "All their fixes are in the paper"

R12 also proposed references for classical facts, from memory (F1 to F5 of its report: Widder; DLMF (5.12.5); Horn and Johnson; Bott and Tu; Fejér 1916). None of them is in the
paper. All corrections are: of the 66 replacement pairs of R12, 54 are in the paper literally and 12 in other words. Fix 18.

### 19. (minor) R 93 and S 122, "every displayed identity"

Paper l. 208: "The displayed identities were also tested by computer, directly or through their consequences." For example the telescoping identities in the proofs of
Lemmas 5.2 and 5.3 are tested only through the recursion and the inversion formula that follow from them. Fixes 19a, 19b.

### 20. (minor) R 73 and R 100

R 73, "The paired Fejér test (Shmalo; Khandhawit; ...)": by l. 177 Shmalo has the directed form, as `mxym/math` before, and Khandhawit the paired one (S 42 is right). R 100 lists
the folder `attempts/`; at the top level it is empty, so git does not store it. The scripts are in `code/attempts/`. Fixes 20a, 20b.

### 21. (minor) Small numbers and words in S

- S 134, "71,821 points for 14 ≤ m ≤ 28": the number in the log includes the one case m = 13 in which the inequality fails; so there are 71,820.
- S 216, "nothing lost": M2 says "that a later proof needs", and its issue 2 is a conclusion that was lost.
- S 217, "11 minor points, mostly credits that were too small": five of the eleven are about credits (1, 2, 4, 5, 6).
- S 155: the reports of L3, L5, L6, P1 and P3 were saved in the same way as those of A2, A4 and A8; their first lines say so.
- S 142: the prefixes P1 to P4 are also used in `notes/negative-shifts-wip/`, for other reports.
- S 64, "PROVED here always means: complete written argument", against "PROVED, computer-assisted" in items 12 and 16b.
- Fixes 21a to 21f.

## What was checked, with numbers

1. **Numbers of statements.** 12 different numbers of theorems, lemmas, propositions, corollaries and remarks in R and 40 in S, 4 numbers of sections in R and 15 in S. All exist in the
   typeset paper, except five in S that are correctly numbers of other works (Bosuwan, Corollary 2.5 and Theorem 2.3; Hartman 1979, Theorem 3.1; Khandhawit, Theorem 6.1; arXiv:2610.04136,
   Theorem 3.3). The equations (40), (43), (56), (57), (58), (60) quoted in S are the right ones. The statement behind each number was read.
2. **Ranges.** n ≤ 4, n ≥ 5, n = 5, n ≥ 45, OPEN 6 ≤ n ≤ 44; computer for 6 ≤ n ≤ 29, by hand for n ≤ 5 and n ≥ 30; H ≥ −1 and H < −1. They agree with Theorems 1.1 to 1.6, 9.1, Propositions 8.5, 9.2 and among the
   notes, except for issues 6, 8, 9, 10.
3. **Labels** PROVED, EXACT, NUMERICAL, OPEN: right, also "computer-assisted" for items 12 and 16b.
4. **Program and logs.** 17 parts, 21 runs in 7 groups; 19 logs exist and end with `exit 0`; `shiftode` took 99 s, no other part more than 33 s. For `degrees` and `limits` there was no log; I ran both from the
   reviewed version of the program: no failure, 28 s and 9 s, and their output agrees with S 137 and S 138. All numbers in the table of section 5 agree with program and logs, except 71,821.
5. **Data file.** 74 vectors: 59 of order N (N = 59, ..., 117) and 15 of order N−1 (N = 45, ..., 59), none missing.
6. **Reports.** The numbers quoted in section 6 were compared with the reports: rounds A (5712, 4605; 2288; 60; 670,472; 12; 7.15 million, 2,000,000), N (44, 23,019; 36, 27 million, 30,000, 14 to 400; 288; 1,410,555,
   23,509, 761 of 1088), R (1200, 3289 = 1904+120+11+1200+54; 3 to 29; 574,483, 230,732; 3 to 17; 46; 14), L (291,252, 46,800; 128+280, 2544+5184, 72,000; 15, 76; 17, 6,969,600, n = 60), M (137, 88). All right.
   The numbers of issues in S agree with the reports (R01 to R13, L1 to L6, M1 to M3); no report of round R contains a gap or a fatal issue.
7. **Runs.** The numbers in S 106-108 add up to 110 without round P and without the five second starts.
8. **Prior work.** Dates, ranges and contents in the table of section 3 agree with A7, its second opinion, R13, M3 and the bibliography, except for issues 1, 2 and 5. The bibliographic data in S 83-87 agree with the bibliography.
   The source comment in the bibliography says what S 252 says it says.
9. **Paths.** All 31 files and folders named in the notes exist (or are among those that will be added), except that `attempts/` is empty.
10. **Failed ideas** (S section 7): compared with the brief, the working notes and the reports; right.
11. **Pages.** Sections 2 to 7 fill 12 pages ("about twelve pages"), Section 9 is the longest part, the elementary proof takes about half a page.
12. **Personal data.** No name except authors and repository owners of cited works, no e-mail address, no absolute path.

## Reminders, not errors of the notes

- S 116-117, "all 21 runs of 27 December end with `exit 0`", becomes true when all parts have been run again; at the moment `limits.log` and `degrees.log` are missing.
- The docstring of `degrees` in the check program says "for every n from 50 on"; it must be 45.
- The range 6 ≤ n ≤ 44 or the number 45 is in R 50, 51, 60 and in S 22, 55, 138, 243, 257, and in the fixes 10 and 13a. If a checker finds an example for a smaller n, all these places change.
- The solutions behind Proposition 8.5(ii) have repeated coordinates (l. 1084), those of Theorem 1.6(ii) have not. The notes are right, because the main theorem allows repeated points. If the paper gets a sentence about this, R 50 and S 55
  should get one too.

## Not verified

- The contents of the commits named in S (no git commands were allowed), that the repository is pushed, that nothing was submitted or published, and the request about the cloud environment.
- Which texts the coordinator read itself, and what the eight readers of web sources did.
- The web sources themselves. For them I rely on A7 and its second opinion, R13, M3 and L6.

## Replacement texts

Printed by `python3 code/referee/P4-notes_1_fixes.py --show`. Line breaks and the quotation marks ">" of the README are left out; in tables of S the bars are written `\|`, as there.

**1a** (`README.md`)

- old: by V. Hornung (public since 9 December, with a Lean development), in notes in the repository `FlareZ123/sniper` (12 December, distinct points, all shifts H ≥ 0), by the AFTD project (15 December, Lean), in an unsigned text in the repository `vinnor/proof-ledger` (15 December), and, in the most general form (all shifts H ≥ 0, all real exponents), by T. Khandhawit and N. Nikolov (Zenodo, 17 December).
- new: by V. Hornung (public since 9 December, H = 0, with a Lean development), in notes in the repository `FlareZ123/sniper` (dated 12 December, all shifts H ≥ 0; one of the notes allows repeated points, another one shows that nonintegral exponents cannot occur; by their own account these two have not been reviewed independently), by the AFTD project (15 December, H = 0, Lean), in an unsigned text in the repository `vinnor/proof-ledger` (15 December, H = 0, distinct points), and, for all shifts H ≥ 0 and all real exponents, by T. Khandhawit and N. Nikolov (Zenodo, 17 December).

**1b** (`README.md`)

- old: (Khandhawit and Nikolov; for distinct points also sniper; for H = 0 also Hornung, AFTD, proof-ledger)
- new: (Khandhawit and Nikolov; see also the sniper notes; the first statement for H = 0 also Hornung and AFTD, for distinct points proof-ledger)

**1c** (`notes/STATUS.md`)

- old: **Yes**: Khandhawit–Nikolov (17 Dec 2026); n ≥ 3 distinct points, H ≥ 0: FlareZ123/sniper (12 Dec); H = 0: Hornung (9 Dec), AFTD, proof-ledger
- new: **Yes**: Khandhawit–Nikolov (17 Dec 2026); also the notes FlareZ123/sniper (dated 12 Dec: all H ≥ 0, repeated points allowed; another of these notes shows that nonintegral exponents cannot occur; both not reviewed independently, by their own account). First statement for H = 0: Hornung (9 Dec), AFTD (15 Dec); for distinct points proof-ledger (15 Dec)

**1d** (`notes/STATUS.md`)

- old: n ≥ 3 distinct points, all H ≥ 0, integer exponents; no zero with exactly two moduli for general increasing functions; square-root stability in an annulus | read by R13 and by a web reader
- new: all H ≥ 0, integer exponents, n ≥ 3 distinct points; another note allows repeated points, and also weights and different shifts under a condition on pairs of points (its hypotheses admit every common shift H ≥ −1 with nonnegative summands); a third note shows that nonintegral exponents cannot occur (the last two not reviewed independently, by their own account); the cosine sums of the powers ((n−1)²−ν)^i, i ≥ 2; no zero with exactly two moduli for general increasing functions; square-root stability in an annulus; for n = 3 irregular solutions with unequal weights or unequal shifts | read by R13, by M3 and by a web reader

**1e** (`notes/STATUS.md`)

- old: all n ≥ 3, H = 0; written proof with exact finite checks; no author named
- new: all n ≥ 3, H = 0, distinct points; written proof with exact finite checks; the cosine sums of the powers ((n−1)²−ν)^i, i ≥ 2; no author named

**1f** (`notes/STATUS.md`)

- old: For φ = ((n−1)²−ν)^i: Lemma 3 of Khandhawit–Nikolov; by Bernstein's theorem
- new: For φ = ((n−1)²−ν)^i: Lemma 3 of Khandhawit–Nikolov, for i ≥ 2 also in FlareZ123/sniper and in proof-ledger; by Bernstein's theorem

**1g** (`README.md`)

- old: For the powers φ(ν) = ((n−1)² − ν)^i this is a lemma of Khandhawit and Nikolov, and a discrete form
- new: For the powers φ(ν) = ((n−1)² − ν)^i this is a lemma of Khandhawit and Nikolov (for i ≥ 2 also in the sniper notes and in proof-ledger), and a discrete form

**2a** (`README.md`)

- old: negative shifts H > −1 as long as all summands stay nonnegative on the circle.
- new: negative shifts H > −1 as long as all summands stay nonnegative on the circle. (For integer exponents the argument of the sniper notes also uses only these coefficients, and the hypotheses of one of these notes admit such shifts, although negative shifts are not mentioned there. Only the case of real exponents was not found.)

**2b** (`notes/STATUS.md`)

- old: For integer exponents and H ≥ 0 the argument of FlareZ123/sniper also uses only these coefficients; real exponents and negative H: not found
- new: For integer exponents the argument of FlareZ123/sniper also uses only these coefficients, and the hypotheses of one of these notes admit, although negative shifts are not mentioned there, every common shift H ≥ −1 for which all summands are ≥ 0 on the circle (M3, issue 1). Real exponents: not found

**2c** (`README.md`)

- old: the polynomials to which everything reduces are sums of squares of Gegenbauer polynomials with an explicit formula for the coefficients (all real parameters λ ≥ 1), and they satisfy an explicit lower bound. (That these polynomials are nonnegative, for the integer parameters the conjecture needs, is already in the AFTD Lean files.)
- new: the polynomials to which everything reduces are written as sums of squares of Gegenbauer polynomials; the additions are an explicit formula for the coefficients (a terminating sum of positive terms, for all real parameters λ > 1) and an explicit lower bound for these polynomials, also for λ > 1. (For the integer parameters the conjecture needs, the nonnegativity of the polynomials is already in the AFTD Lean files and, as far as we can tell, it is proved there with the same squares.)

**2d** (`README.md`)

- old: What the paper offers is a different proof and some further results, listed below.
- new: What the paper offers is another proof (its main steps are different from those of Khandhawit and Nikolov, but close to those in the AFTD Lean files, which were not known when it was found) and some further results, listed below.

**3a** (`notes/STATUS.md`)

- old: Sum of squares of Gegenbauer polynomials with a closed formula for the coefficients, all real λ ≥ 1
- new: Sum of squares of Gegenbauer polynomials with nonnegative coefficients, all real λ ≥ 1; for λ > 1 an explicit formula for the coefficients (a terminating sum of positive terms)

**3b** (`notes/STATUS.md`)

- old: Nonnegativity of the coefficients for λ = 2 and real λ ≥ 3: equivalent to an AFTD lemma (per the second opinion on referee A7). Closed formula, other λ: not found
- new: The same squares are used in the AFTD Lean files, as far as we can tell; nonnegativity of the coefficients for λ = 2 and real λ ≥ 3 is equivalent to a lemma there (per the second opinion on referee A7). Explicit formula, other λ: not found

**3c** (`notes/STATUS.md`)

- old: Lower bound T(θ) ≥ T(0) cos(θ/2)^{2N(N+λ)/(λ−1)}, elementary proof
- new: Lower bound T(θ) ≥ T(0) cos(θ/2)^{2N(N+λ)/(λ−1)} for λ > 1 and \|θ\| ≤ π, elementary proof

**4a** (`README.md`)

- old: (For H = 0, that the regular n-gons are nondegenerate is already in `jacksundaynature/lts-stopped-targets`.)
- new: (For H = 0, that the regular n-gons are nondegenerate is already in `jacksundaynature/lts-stopped-targets`, and it is stated in the sniper notes.)

**4b** (`README.md`)

- old: (not explicit; Shmalo has explicit constants for n ≤ 18)
- new: (not explicit; Shmalo has explicit constants for n ≤ 18, and for every n under a condition on the norms; for H = 0 the sniper notes have an estimate with a square root for points in an annulus)

**4c** (`README.md`)

- old: even with polynomials g_k with nonnegative coefficients, that have further solutions.
- new: even with polynomials g_k with nonnegative coefficients, that have further solutions. (Related, in the sniper notes: the nonzero coordinates of such a further solution have at least three different moduli. For n = 3 and n = 4 elementary proofs of the conjecture itself were known.)

**5a** (`README.md`)

- old: and it learned of the complete proofs later the same day, from a literature check made by one of its own AI referees.
- new: and it learned of the complete proofs afterwards, from literature checks made by its own AI referees (of most of them later the same day, of the sniper notes on 27 December).

**5b** (`README.md`)

- old: one of them found the earlier proofs listed above.
- new: two of them (A7 and R13) found the earlier proofs listed above.

**5c** (`notes/STATUS.md`)

- old: ## 3. Prior work (found on 26 and 27 December 2026, after the proof)
- new: ## 3. Prior work (found on 26 and 27 December 2026, after the proof, except for two preprints that were known from the start: Shmalo, and Khandhawit, arXiv:2612.15239)

**5d** (`notes/STATUS.md`)

- old: the archive this project started from described only the first two preprints
- new: the archive this project started from described only the preprints of Shmalo and of Khandhawit (arXiv:2612.15239)

**6a** (`README.md`)

- old: for every φ that is completely monotone up to order n−1 on (0, (n−1)²).
- new: for every φ that is continuous on [0, (n−1)²] and completely monotone up to order n−1 on (0, (n−1)²).

**6b** (`README.md`)

- old: For every completely monotone φ on (0, (n−1)²) the sum
- new: For every φ that is continuous on [0, (n−1)²] and completely monotone up to order n−1 inside, the sum

**6c** (`notes/STATUS.md`)

- old: ≥ 0 for φ completely monotone up to order n−1 on (0,(n−1)²)
- new: ≥ 0 for φ continuous on [0,(n−1)²] and completely monotone up to order n−1 on (0,(n−1)²)

**7a** (`README.md`)

- old: by arbitrary nondecreasing positive functions g_k, that is,
- new: by arbitrary nondecreasing C¹ functions g_k that are positive on (0, ∞), that is,

**7b** (`notes/STATUS.md`)

- old: with nondecreasing C¹ functions g_k > 0 has only
- new: with nondecreasing C¹ functions g_k that are > 0 on (0,∞) has only

**8a** (`README.md`)

- old: - Theorem 1.5: the topological form for the full range. For every H ≥ −1
- new: - Theorem 1.5: the topological form for the full range, for n ≥ 3. For every H ≥ −1

**8b** (`notes/STATUS.md`)

- old: Topological form for the full range: for H ≥ −1 exactly
- new: Topological form for the full range, n ≥ 3: for H ≥ −1 exactly

**9** (`README.md`)

- old: But it cannot be *proved* by topology alone: the section is not holomorphic, so topology does not exclude extra zeros whose indices cancel, and by Theorem 1.6 this really happens for every n ≥ 5 in systems with the same symmetry, the same bundle and increasing radial functions. For n ≤ 4 these properties are enough, and for n = 3 there is a short proof by the theorem of Poincaré and Hopf (Remark 8.6).
- new: But for n ≥ 5 it cannot be *proved* by topology alone, not even together with the monotonicity of the radial functions: the section is not holomorphic, so topology does not exclude extra zeros whose indices cancel, and by Theorem 1.6 there are, for every n ≥ 5, systems with the same symmetry, the same bundle and increasing radial functions that have extra zeros. For n ≤ 4 the monotonicity is enough, and for n = 3 there is also a short proof by the theorem of Poincaré and Hopf (Remark 8.6).

**10** (`README.md`)

- old: What remains OPEN: a topological proof for n ≥ 5 that uses more special properties of the radial functions. The bound n−1−k for the degree of g_k is enough for n = 5 and not enough for n ≥ 45 (Proposition 8.5).
- new: Together with the bound n−1−k for the degree of g_k these properties are enough for n = 5 (by an estimate of the kernel) and still not enough for n ≥ 45; for 6 ≤ n ≤ 44 we do not know (Proposition 8.5). What remains OPEN: a proof for all n that uses topology and more special properties of the radial functions, but not the positivity of the kernel.

**11** (`README.md`)

- old: (the radial functions belong to two different solutions of the differential equation), and Section 9 of the paper replaces steps 3–5 by the arguments described under Theorem 1.4 above.
- new: (the radial functions belong to two different families of solutions of the differential equation), and Section 9 of the paper replaces it by the arguments described under Theorem 1.4 above; of step 4 it still uses the case φ(ν) = ((n−1)² − ν)^i.

**12** (`notes/STATUS.md`)

- old: Theorem 1.4 = Proposition 9.2(ii) + Theorem 9.1
- new: Proposition 9.2(ii) + Theorem 9.1; together with item 11 this is Theorem 1.4

**13a** (`notes/STATUS.md`)

- old: and the question how much topology alone can prove was answered (Theorem 1.6, Proposition 8.5).
- new: and the question how much topology and the monotonicity of the radial functions can prove was answered (Theorem 1.6). If the degrees are bounded as in the conjecture, it is answered for n ≤ 5 and for n ≥ 45 (Proposition 8.5) and OPEN for 6 ≤ n ≤ 44.

**13b** (`notes/STATUS.md`)

- old: (items 14–17 below)
- new: (items 14–16b below)

**14** (`notes/STATUS.md`)

- old: and in the later credit checks `referee/R13-credit.md` and `referee/L6-sceptic.md`. It is not a claim of novelty.
- new: and in the later credit checks `referee/R13-credit.md`, `referee/L6-sceptic.md` and `referee/M3-sources.md`. It is not a claim of novelty. Proposition 8.5 (items 16a and 16b) was stated after these searches; L6 had searched for the more general systems of Theorem 1.6, but no separate search was made for bounded degrees.

**15** (`README.md`)

- old: Modulo rotation and scaling the solutions are the (n−1)! nondegenerate zeros of a section of the bundle
- new: For every H ≥ 0 and every value of the norm the solutions, modulo rotation, are the (n−1)! nondegenerate zeros of a section of the bundle

**16a** (`notes/STATUS.md`)

- old: 9 in round A; 5 in the team for negative shifts; 6 in round F; 6 in round N;
- new: 9 in round A (A1–A8 and a second opinion on A7); 5 in the team for negative shifts; 6 in round F (of 8 that were planned); 6 in round N;

**16b** (`notes/STATUS.md`)

- old: 8 readers of web sources (second opinions not counted).
- new: 8 readers of web sources.

**16c** (`notes/STATUS.md`)

- old: (interrupted: F3, F5–F8 did not report)
- new: (interrupted: six of the eight planned referees were started; F3 and F5–F8 left no report)

**16d** (`notes/STATUS.md`)

- old: | R01–R13 (+ rechecks) |
- new: | R01–R13 |

**17a** (`notes/STATUS.md`)

- old: | L2-small-n-first | Theorem 1.6(i), first reader |
- new: | L2-small-n-first | Theorem 1.6(i) from the beginning to case (d) for n = 4, line by line |

**17b** (`notes/STATUS.md`)

- old: | L3-small-n-last | Theorem 1.6(i), second reader |
- new: | L3-small-n-last | Theorem 1.6(i): case (e) for n = 4 and completeness of the cases (a)–(e), line by line |

**17c** (`notes/STATUS.md`)

- old: | L4-falsifier | counterexample hunter for part (i) |
- new: | L4-falsifier | counterexample hunter for Theorem 1.6 and Remark 8.6 |

**17d** (`notes/STATUS.md`)

- old: 15 exact counts and 76 direct cases agree with the statement for H < −1
- new: 15 exact counts and 76 direct numerical cases agree with the remark, for H ≥ −1 and for H < −1

**18** (`notes/STATUS.md`)

- old: All their fixes are in the paper.
- new: All their corrections are in the paper (not the references for classical facts that R12 proposed from memory, F1–F5 of its report).

**19a** (`README.md`)

- old: checks of every displayed identity and inequality of the paper; logs in
- new: checks of the displayed identities (directly or through their consequences) and of the main inequalities of the paper; logs in

**19b** (`notes/STATUS.md`)

- old: Sections 4, 5: every displayed identity, the coefficients κ_i
- new: Sections 4, 5: the displayed identities, directly or through their consequences; the coefficients κ_i

**20a** (`README.md`)

- old: (Shmalo; Khandhawit; also the starting point of Khandhawit–Nikolov)
- new: (Khandhawit; in a directed form `mxym/math` and Shmalo; also the starting point of Khandhawit–Nikolov)

**20b** (`README.md`)

- old: other files in `code/`, `logs/`, `attempts/`, `workflows/`, `notes/BRIEF.md`
- new: other files in `code/` (also `code/attempts/`) and `logs/`, `workflows/`, `notes/BRIEF.md`

**21a** (`notes/STATUS.md`)

- old: 71,821 points for 14 ≤ m ≤ 28
- new: 71,820 points without failure for 14 ≤ m ≤ 28

**21b** (`notes/STATUS.md`)

- old: were derived again; nothing lost |
- new: were derived again; nothing lost that a later proof needs |

**21c** (`notes/STATUS.md`)

- old: 11 minor points, mostly credits that were too small (adopted)
- new: 11 minor points, among them five credits that were too small or missing (adopted)

**21d** (`notes/STATUS.md`)

- old: Round A (three referees returned their report as a result instead of writing the file; those reports were saved from the returned results by the coordinator and are marked as such):
- new: Round A (A2, A4 and A8, and later L3, L5, L6, P1 and P3, returned their report as a result instead of writing the file; those reports were saved from the returned results by the coordinator and are marked as such):

**21e** (`notes/STATUS.md`)

- old: Reports in `referee/`, scripts in `code/referee/`. Which prefix is which round:
- new: Reports in `referee/`, scripts in `code/referee/`. Which prefix is which round (the reports P1–P4 in `notes/negative-shifts-wip/` belong to the team of section 4, not to round P):

**21f** (`notes/STATUS.md`)

- old: PROVED here always means: complete written argument, checked by AI runs and computer tests only.
- new: PROVED here always means: complete written argument (for items 12 and 16b together with an exact computation), checked by AI runs and computer tests only.
