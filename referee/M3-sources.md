# M3-sources: earlier work, production of the paper, reading as a newcomer

Object: the new version of `paper/main.tex` (1742 lines, with Theorem thm:limits). Line numbers refer to it.
Scripts: `code/referee/M3-sources_1_condition.py` (exact test behind issue 1, 3 s), `code/referee/M3-sources_2_fixes.py` (all replacement
texts of this report as exact pairs, with a self-test in memory; call it with the file of the new version).

## Verdict: correct with minor fixes

- Every date in the paper agrees with the sources. No quoted theorem or lemma number is wrong. No statement about earlier work touches a proof.
- The one substantial finding: the notes [Sniper] of 12 December contain more than the paper says. The earlier credit referee (R13) had read four
  of the ten notes. Two that it did not list contain (a) the first statement of Theorem thm:main with repeated points allowed, (b) the exclusion
  of nonintegral exponents, (c) a theorem whose hypotheses admit negative common shifts H >= -1 with nonnegative summands. The paper says
  "distinct points" (l. 66, 70, 78) and lists Theorem thm:fourier "for negative H" among the things not found (l. 228). Issues 1, 2.
- All numbers in Remark rem:computer agree with the logs, the program and the reports.
- The production section counts one referee run twice and says of thirteen runs that they read the whole paper; one did. Issue 3.
- Nothing in the text stops a reader for long. Two undefined references ("the rigidity theorem", "the theorem"), one sentence of the abstract
  that is false as written, one ambiguous relative clause. Issues 8 to 10.

Labels: PROVED = derived by hand here. EXACT = rational arithmetic. [W] = the page was read through the fetch tool, whose answers come from a small
reader model; quotations were asked for word by word, the decisive ones two or three times with different questions. These are not first-hand readings.
LOCAL = compared with files of this repository.

## 1. Sources opened

All [W].

- [Sniper]: https://github.com/FlareZ123/sniper/tree/main/problems/nikolov-rafailov-circle-rigidity , its subfolder `im-results`, the commit list
  https://github.com/FlareZ123/sniper/commits/main/problems/nikolov-rafailov-circle-rigidity , and under
  https://raw.githubusercontent.com/FlareZ123/sniper/main/problems/nikolov-rafailov-circle-rigidity/ the files `README.md`,
  `im-results/radial-classes-agent7.md`, `riccati-fejer-complete-agent37.md`, `shifted-powers-rigidity-agent37.md`,
  `independent-review-agent116.md`, `real-power-cancellation-agent96.md`, `spherical-comonotone-rigidity-agent118.md`, `cubic-cardinality-agent118.md`.
  Not opened: `review-agent96`, `bosuwan-c22-scope-agent118`, `bosuwan-c22-source-scope-agent37`.
- [MathRepo]: https://github.com/mxym/math/tree/main/research/nr-powered-distance-rigidity , its commit list, and the raw files `README.md`, `PROOF.md`.
- [Stopped]: https://github.com/jacksundaynature/lts-stopped-targets/blob/main/mo-234062.md , the raw file, its commit list.
- [Hornung]: https://zenodo.org/records/25603672 ; https://raw.githubusercontent.com/muhuuh/nikolov-rafailov-lean/main/ with `README.md`, `HISTORY.md`, `PROOF.md`, `SOURCES.md`.
- [Ledger]: https://github.com/vinnor/proof-ledger/tree/main/conjectures/khandhawit-powered-distance , its commit list, the raw file `paper.tex`.
- [AFTD], [AFTD2]: https://rainwangphy.github.io/aftd-platform/blog/2026-12-15-op-3583-7/ and .../blog/2026-12-17-op-3583-2/ ; the Lean files
  `Op3583NewtonNonneg.lean`, `Op3583NewtonCosh.lean`, `Op3583PlanarLadder.lean`, `Op3583PairedAngularCriterion.lean` under
  https://raw.githubusercontent.com/rainwangphy/aftd-platform/main/lean/AFTD/Kb/Tcs/
- [KN]: https://zenodo.org/records/25335617 . [Shmalo]: https://zenodo.org/records/24787840 (records and abstracts only).
- [Khandhawit], [Khandhawit2]: https://arxiv.org/abs/2612.15239 , https://arxiv.org/abs/2612.17520 (abstract pages only).
- Not readable: https://mathoverflow.net/questions/234062 (closed to the fetch tool; not circumvented).
- Two web searches with the names of the conjecture and general terms: no text on negative shifts, no source that is missing in the paper.

For the contents of the PDFs (KN, both papers of Khandhawit, Shmalo, BR, Bosuwan, NR, NR11, Hartman) I rely on R13, which read them; I compared the
paper with what R13 recorded.

## 2. Statements about earlier work

| Place | Statement | Result |
|---|---|---|
| l. 57, 62, 63 | conjecture, cases proved by Nikolov-Rafailov, Bosuwan-Ruengrot, Bosuwan | agrees with R13 |
| l. 65 | [MathRepo], 19 November: distinct points; H = 0, n <= 18; every n and H >= 0 if all norms are at most sqrt(1+H) | correct ("The same conclusion holds if max r_j≤√(1+h)"); one commit, Nov 19 |
| l. 65 | [Shmalo], 3 December | correct |
| l. 65 | [Khandhawit]: n <= 606, closed disc | correct; submitted 9 December 2026, 16:21 UTC |
| l. 66 | [Hornung]: first proof for every n, H = 0; 9 December | correct: public since 9 December (last part 12:53), merged 10 December, record created 25 December. Clause ambiguous: issue 10 |
| l. 66, 70, 78 | [Sniper]: n >= 3 distinct points, H >= 0 | **too little credit**: issue 2 |
| l. 66 | [AFTD], [Ledger], 15 December | correct. [Ledger] and the first version of [Hornung] assume distinct points; [Hornung] has a version with repeated points of 25 December |
| l. 67 | theorem of [KN], 17 December | agrees with the record and with R13 |
| l. 68 | [Khandhawit2] Conjecture 4.3, [AFTD2], 17 December | correct |
| l. 109 | inequality for the powers: Lemma 3 of [KN] | correct, but [Sniper] and [Ledger] have it too: issue 4 |
| l. 132 | estimates of [Shmalo] and [Sniper] (annulus, square root) | correct (annulus rho <= r_j <= R, errors O(sqrt(epsilon))) |
| l. 174 | MathOverflow 234062, March 2016, according to [Hornung] | correct: its history gives 19 March 2016 |
| l. 210 | all known proofs use a test built from the Fejer kernel | correct. Hornung's test is P = n cosh(m tau/2) + 2 sum (n-k) cosh(tau Y_k) cos k theta; n-k = n(1-k/n). The text does not use the name |
| l. 212-213 | method of [KN], [Sniper], [Ledger] | correct (Riccati integral equation, polynomials in m^2-k^2 with nonnegative coefficients, cosine transforms) |
| l. 216 | `op3583_newton_nonneg` | correct. Statement read: nodes x increasing, `hw : ∀ k ≤ p, 0 ≤ ∑ j, w j * ∏ l ∈ range k, (x j - x l)`, `hf : ∀ n ≤ p, 0 ≤ op3583_dd x n 0 f`, conclusion `0 ≤ ∑ j, w j * f j` |
| l. 216 | "from the Lean source" | R12, A13 not carried out: issue 7 |
| l. 222 | Poisson summation and integrating factor from [KN] | correct as a description of the origin (A7, section 4.4 says the same of the elementary proof). Hornung used Poisson summation before: issue 5 |
| l. 224 | Toeplitz matrices: Khandhawit; Hornung for n <= 30 | correct |
| l. 226 | nondegeneracy: proved in [Stopped], stated in [Sniper]; (n-1)! by Bezout | correct. [Sniper], note of 11 December, section 5: the Jacobian "has rank 2n-2, with exactly common scaling and rotation in its kernel" |
| l. 228 | not found: Theorem thm:fourier for negative H | **not right for integer exponents**: issue 1 |
| l. 983 | Remark rem:twomoduli | correct. The note has the same proof for "any positive strictly increasing frequency weights f_k, provided f_k(0)=0"; it assumes distinct points, and the argument does not use this. I derived the proof again: correct |
| l. 1047 | Remark rem:three | credit missing: issue 6 |
| l. 1714-1739 | bibliography | all dates and identifiers agree. Two titles replaced by descriptions: issue 11 |

### Issue 1 in detail

The note `spherical-comonotone-rigidity-agent118` (12 December; "New companion proof; independent mathematical review requested") treats
F(x) = sum_i q_i (2 cosh u_i - 2 x.v_i)^d, q_i > 0, u_i >= 0, on the unit sphere, where the number m of terms counts the sources that are not at the
centre, "with multiplicity if necessary". Its Theorem 2 (circle): under the pair condition
(q_i G_i - q_j G_j)(q_i/G_i - q_j/G_j) >= 0, G_i = g_0(u_i), and d >= m-1, constancy of F forces d = m-1 and a regular m-gon. For distances it puts
A_i = 1+r_i^2+h_i, u_i = arcosh(A_i/(2r_i)), q_i = c_i r_i^d with h_i >= 0 and adds: "More generally A_i>=2r_i suffices."

Take equal weights and a common shift h. PROVED:
- A_i >= 2r_i means h+(1-r_i)^2 >= 0, that is h+|z-x_i|^2 >= 0 on the circle. This is the hypothesis of Theorem thm:fourier.
- q_i G_i = f_0(r_i) and q_i/G_i = 1/(r_i^{-2d} f_0(r_i)), where f_0(r) is the constant coefficient of (A+r(w+1/w))^d. It is a polynomial in A and r^2
  with nonnegative coefficients, so it is nondecreasing in r. And r^{-2d} f_0(r) is the constant coefficient of (A/r^2+(w+1/w)/r)^d, a polynomial with
  nonnegative coefficients in A/r^2 = 1+(1+h)/r^2 and 1/r^2; so it is nonincreasing if h >= -1. Hence the pair condition holds for every h >= -1.
  (For h > -1 this is Lemma lem:f0 of the paper.)

EXACT (script 1): the condition holds for 18000 random admissible pairs with h = -1, -1 < h < 0 and h >= 0 (d = 1,...,9), for 3000 pairs on different
sides of the circle, and fails for some admissible pairs with h < -1. (My first version of the test asked for strict inequality also for h = -1, d = 1,
where equality holds; the note allows equality.)

So for integers p >= n-1 and H >= -1 with nonnegative summands the note contains the statement of Theorem thm:fourier for constant sums; its proof uses
the Fejer polynomial of order m-1 and then the equation of order m < n, that is only orders up to n-1. Not contained: real p with only finitely many
vanishing coefficients, and shifts -1 <= H < 0 without the condition on the summands (Theorem thm:negshift). I did not check the proof of the note
completely; its positivity statement for the Fejer polynomial follows from Lemma 3 of [KN] (R13).

### Issue 2 in detail

- Repeated points: Theorem 2 above; "In particular common h>=0 and equal weights satisfy (C)." With n points, not all at the centre, and d = n-1 >= m-1 it
  gives m = n and a regular n-gon. This is the first statement of Theorem thm:main for all H >= 0.
- Real exponents: `real-power-cancellation-agent96` (12 December; review pending): a positive combination of real powers of shifted squared distances
  "cannot be a polynomial on the testing sphere if a noncentral term has exponent outside the nonnegative integers". For n >= 3 distinct points it states
  that the possible exponents are 0,...,n-1. This gives the second statement of Theorem thm:main for nonintegral p; for integers d >= n it is Theorem 2 above.
- So the header is right to credit [Sniper] with both statements, but "distinct points" is too narrow, l. 66 and 70 do not mention the exponents, and
  "the most general of these results in the plane" (l. 36) is not safe.
- Caution about priority: the commits are dated 12 December but unsigned, and the last push to the repository was on 19 December (R13). "Dated" is the right word.

## 3. How the paper was produced; Remark rem:computer (LOCAL)

| Statement | Evidence | Result |
|---|---|---|
| starting material: only [Shmalo], [Khandhawit] | `notes/BRIEF.md` | agrees |
| literature search by a referee run on the same day; the same run found Proposition prop:elementary | A7 (26 December), section 4.4 | agrees |
| several parallel runs; six further runs on the working note; omissions and one misprint in the note, not in the paper | working notes, N1 to N6 (omega(1) = 0; "sigma <= mu_j"); the paper has both right | agrees |
| Theorem thm:topneg examined by "a further run", "after that" thirteen runs | that run is R08, one of the thirteen | **counted twice**: issue 3 |
| "the whole paper was read by thirteen runs" | scopes in `workflows/referee-final-round.js`: R01 to R08 one part each, R09 and R10 counterexamples, R11 logic, R12 the whole text, R13 credits | **overstated**: issue 3 |
| no error in a proof | thirteen reports: no fatal issue, no gap | agrees |
| corrections concern wording, omitted justifications and credits | R03, issue 1: the text described another criterion than the one the program tests | incomplete: issue 3 |
| corrections "have been made" | R12: of 66 pairs 54 are in the text word by word, 11 in other words, 1 not (A13). R01 to R11: all required ones made. R13: issue 11, second half, not made | two open: issues 4, 7 |
| Theorem thm:squares: N <= 11, twelve lambda | log: 132 = 11 x 12 cases | agrees |
| chain for N <= 12, seven lambda | 84 = 12 x 7 cases | agrees |
| a_j > 0: twelve pairs, sixteen n <= 100 | log lists 16 values of n, 12 pairs | agrees |
| kernel: 40 to 60 digits, real p, n <= 14; p = n-1 up to 9000 | 40 digits, n in {2,3,4,6,9,14}; 60 digits, n = 607, 1500, 4000, 9000 | agrees |
| Q_j >= 0 for j <= m <= 60, Sturm | A3: 1891 pairs | agrees |
| (eq:core) for n <= 12, all y_1, y_2 | A5, section 5, exact certificate | agrees |
| m <= 3000; about 15000 points; n <= 71; 3 <= n <= 7; n <= 5 | logs: m = 2..3000; 15104; m <= 70; n = 3..7; n = 3, 4, 5 | agrees |
| certificate: at most 373 intervals, n = 30 fails at C = 0.745 | log: 8 to 373 intervals, 373 for n = 29; Rayleigh quotient -6.843e-4 | agrees |
| repeated by two programs for 3 <= n <= 29 and a third with determinants for n <= 17 | R03, R11; R10, part 9 | agrees |
| the statements of the AFTD lemmas "were read in the source" (l. 1704, 1711) | no file of the repository records this; R13 calls its own reading not first-hand | not verifiable here; the statements themselves are quoted correctly |

The tests of Theorem thm:limits named in l. 1690 have no counterpart in `code/check_proof.py` yet; as instructed this is not an issue, but
"All programs accompany the paper" becomes true only when they are added.

## 4. Reading as a newcomer

Mechanical: 124 labels, none defined twice, no undefined reference; 24 bibliography entries, all cited, none missing; no doubled words.
What stops a reader is in issues 8, 9 and 10. Two small things that need no change: "the kernel of the paired form of his test" (l. 66) is explained only in
the outline, and "pair kernel" in the abstract is explained there as well.

## 5. Issues (all minor); replacement texts in `M3-sources_2_fixes.py`

1. **l. 228, Section 1.4: "Theorem thm:fourier for real exponents and for negative H".** For integer exponents the hypotheses of a note in [Sniper] admit these shifts (above).
   Fix 1a. Also l. 229: part (ii) of Theorem thm:topology overlaps with the estimates of [Shmalo] and [Sniper] named in l. 132; fix 1b.
2. **l. 66, 70, 78, 36: [Sniper] is credited with too little, [KN] in the abstract with a superlative that is not safe, [Ledger] in the header without "distinct".** Fixes 2a to 2d.
3. **l. 1700, 1702: one run counted twice, "the whole paper", incomplete description of the corrections.** Fixes 3a, 3b.
4. **l. 109: the inequality for the powers.** [Sniper] (12 December: exponents >= 2, cosine transform and 30 exact finite tests) and [Ledger] (15 December: "for every integer p≥2") prove it too. R13, issue 11. Fix 4.
5. **l. 222: Poisson summation.** Hornung's proof has, for n >= 31, the lemma that F(0)+2 sum F(k/m) cos k theta >= 0 if F(1) = 0 and the cosine transform of F is nonnegative. Fix 5.
6. **l. 1047-1048, Remark rem:three.** [Stopped], Lemma A1: "If S > 0, then x_j² + y_j² = S (1 − p_j²/|p|²)" with p_j = 1+|a_j|^2. With S = rho^2/2 and p/|p| = ±n this is the relation of the remark.
   Then |a_j|^2+(S/|p|^2)(1+|a_j|^2)^2 = S is strictly increasing in |a_j|, so all |a_j| are equal; the same works for all H >= -1 (PROVED). Fix 6.
7. **l. 216: "As far as we can tell from the Lean source".** By l. 1704 only the statements of lemmas were read in the source; this sentence is about a proof. R12, A13. Fix 7.
8. **l. 170 "the rigidity theorem", l. 1675 "the theorem says".** Neither is defined; a reader cannot tell which theorem is meant. The end of the sentence in l. 1675 is hard to parse. Fixes 8a, 8b.
9. **l. 46, abstract.** "polynomials g_k with nonnegative coefficients. For n<=4 every such system has only the regular n-gons as solutions" is false if a g_k may be 0 (n = 3, g_1 = 1, g_2 = 0, x = (1,1,-2)), and x = 0 is always a solution. Fix 9.
10. **l. 66: "with a formalization in Lean, which was made public on 9 December".** It is unclear what "which" refers to; the step from the circle to the equations was formalized only on 24 December. Fix 10.
11. **l. 1733, 1738.** The files have titles; the entries give descriptions of their own in the place of a title. Fixes 11a, 11b.

## 6. Not verified

- The PDFs (through R13 only), MathOverflow, the Lean code (not compiled), the correctness of the notes in [Sniper] beyond what is said above.
- When the repositories [Sniper] and [Stopped] became public.
- That something does not occur in the literature.
- The history of Theorem thm:limits (l. 1702).

Side remarks, outside the object: `README.md` and `notes/STATUS.md` still date Hornung's proof 10 December and speak of 5 <= n <= 29, and STATUS lists R04 and R09 to R13 as unfinished.

Disclosure: early in this run I executed one read-only `git log`, although the rules say "no git commands". It changed nothing.
