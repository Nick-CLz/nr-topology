# T6-lean-audit

(Report returned by the referee; saved by the coordinator; only local paths were shortened. Line numbers refer to the version of the paper that the referee read.)

**Part:** 

**Verdict:** The formal statements are faithful to the paper. I found no trap: no unsatisfiable hypothesis, harmful junk value, wrong quantifier order, misleading definition or trivially true statement.

Of the results in part (2) of the task:
- Two are weaker in Lean than in the paper: Theorem 7.1 (lower bound 0 instead of F_n(θ)) and, at present, Theorem 9.1 (n≥11 instead of n≥9).
- Two are stronger: Theorem 1.6(i) and Proposition 8.5(i).
- All others are the same or an equivalent form. The one part not formalized is the statement about the vector bundle and its Euler number, as the paper says.

GAPS AND AXIOMS:
- The text search found no sorry, admit, native_decide, axiom, unsafe, implemented_by, extern, opaque or reduceBool in the code.
- #print axioms gives only propext, Classical.choice and Quot.sound for all 48 theorems of Axioms.lean and for 23 further ones.
- My own traversal of all 2294 constants of the project (52991 constants visited) finds exactly the same three axioms.

DEFINITIONS were tested with small Lean proofs in code/referee/T6-lean-audit_* (S1 to S7, all accepted):
- The square is a regular polygon. A rhombus, a non-square rectangle, repeated points and a translated square are not.
- fourierR is the integral of f(t)e^{-ikt}, and for p=n-1 it equals 2π(-1)^k conj(E_k).
- Theorem 1.2 with explicit derivative functions, Lemmas 7.5, 7.6 and 9.3, Remark 7.7, Corollary 9.4 and the kernel part of Lemma 9.9 follow from the project's theorems in the literal form of the paper.
- Theorem 7.1 with F_n(θ) on the right also follows from them (S4_thm71.lean).

REMARK 10.6, claims that are right: items (a), (b) and (c) in substance; "no gaps"; "inside the logic"; "about forty lines" (18 definitions, 39 lines of code).

REMARK 10.6, claims to correct:
1. "Accepted also by a second checker" is not true for the present files. The last run covered 34 older theorems, before ten of the modules existed.
2. The Lean computations for Proposition 8.5 are not those described in Remark 10.5.
3. The list of what is not formalized is incomplete.
4. The parenthesis in (c) is misleading.
5. The three axioms are axioms of Lean, not of Mathlib.

The file lean/README.md is out of date and contradicts the remark. A complete corrected text of Remark 10.6 is in the last finding.

## Findings

1. **overclaim** — Remark 10.6 (paper.tex, line 1762): 'They were accepted also by a second checker, which is independent of the first one.'

   *Problem.* This is not true for the present files. The logs show two runs of nanoda on 28 December: 00:08 (only constOnCircle_iff) and 00:13 (34 theorems, 50707 declarations). The modules Approx, Barrier, Bet, KernelNeg, PosDef, Product, RealExponent, ShiftAll, Slack and StabilityNeg were written after that. Of the 48 theorems in Axioms.lean, 14 were not exported by name; two of them (cone_logDeriv, kernel_sum_nonneg) were checked as parts of constOnCircle_iff. NOT accepted by the second checker so far: the second statement of Theorem 1.1 and Theorem 7.4 for non-integer p; Theorem 1.4 and the count in Theorem 1.5 for n≥11; the estimate of Theorem 1.5(i) for -1≤H<0; Theorem 9.1; Lemma 9.3; Proposition 9.7.

   *Correction.* Repeat 'lake build', Axioms.lean, the export and nanoda on the final files. The build has to be repeated anyway, because Product.lean was changed at 01:23, after the last complete build at 01:15. If all theorems pass, the sentence can stay. Otherwise write: 'The proofs of the first statement of Theorem 1.1, of Theorems 1.2, 1.3, 1.5(ii) and 1.6, of Theorem 1.4 for n≤10, of Proposition 3.1, of Lemmas 8.6 and 8.7 and of Proposition 8.5 were accepted also by a second, independent checker.'

   *How verified.* Read scratch/logs/nanoda_all.log, nanoda_main.log and scratch/ax_all.lean; compared the names with Axioms.lean by script (48 against 34, 14 missing); compared the times of logs, sources and compiled modules.

2. **error** — Remark 10.6(d) (line 1758): 'both parts of Proposition 8.5 with the computations described in Remark 10.5'

   *Problem.* The computations in Lean are different ones. Part (i): the paper divides -1≤cosθ≤1 into 7 (n=9) and 29 (n=10) intervals with dyadic end points, takes v_k=m-k (n≤9), uses the bound with δ_k, and Bernstein coefficients or Sturm. Lean uses 2 intervals for n=9 (split at -1/2) and 16 for n=10 (end points multiples of 1/100; four of them divided further by signs of cos kθ), other numbers v_k (n=9: 7.05, 6.5, 5.05, ...; n≤8: m-k+1/100), only the upper bound 2cosh(v_kτ) in Lemma 8.7, only F_n≥0, and explicit certificates without Sturm. Part (ii): Lean uses no enclosures by multiples of 10^{-60} and no radius enclosed up to 10^{-39}. The same 74 vectors are multiplied by 2^20 and rounded to integers, and S_{m,0}=0 is solved for the positive number a, not for a radius.

   *Correction.* '(d) Theorem 1.6, Lemmas 8.6 and 8.7, and both parts of Proposition 8.5. The computations in the proof of Proposition 8.5 are carried out in Lean in another form than in Remark 10.5: in part (i) with other numbers v_k, with the simpler upper bound 2cosh(v_kτ) in Lemma 8.7, and with a division of -1≤cosθ≤1 into 2 intervals for n=9 and 16 intervals for n=10; in part (ii) with the same 74 vectors, multiplied by 2^20 and rounded to integers, where the equation S_{m,0}=0 defines the number a instead of one of the radii, so that only integers occur.'

   *How verified.* Read KernelBound, KernelSmall, KernelNine, KernelTen*, Examples and ExamplesData, and the proof of Proposition 8.5 with Remark 10.5. Compared the 74 vectors with code/degree_examples.json by script (data_cmp.py).

3. **overclaim** — Remark 10.6, first sentence ('The results of this paper were formalized') and line 1760 ('Not formalized are ...')

   *Problem.* The list of what is missing is incomplete. Also not formalized are:
   - Theorem 7.1 as stated (the files prove only ≥0 instead of ≥F_n(θ)).
   - Proposition 6.2 as a whole, not only its strict inequalities, and Lemma 6.1 for real κ. There is no statement about derivatives in ν, only the discrete form (Lemma 7.6, Remark 7.7).
   - Lemmas 9.5 and 9.6. The formal proof of Proposition 9.7 uses another argument.
   - The hypergeometric series of Lemma 2.1.

   *Correction.* 'The main results of this paper were formalized ...' and 'Not formalized are the expansion in squares and the lower bound of Section 5; the statements of Section 6 on derivatives with respect to ν, instead of which the discrete form of Section 7.1 and Remark 7.7 was formalized; Theorem 7.1 with F_n(θ) on the right-hand side (only the bound 0, which is sufficient for the theorems); Lemma 7.2; Lemmas 9.5 and 9.6, which are replaced by a minimum argument on a fine lattice; and most of the remarks.' The clause on Theorem 7.1 can be dropped if S4_thm71.lean is added to the project.

   *How verified.* Read the statements of all theorems and definitions of the 47 modules (script stmts.py) and compared them with the paper; read PosDef.lean and Product.lean.

4. **unclear** — Remark 10.6(c) (line 1757): 'Theorem 9.1 for n≥11 (for n≤10 the formal proof uses Proposition 8.5(i))'; also line 208: 'the theorems use this proposition for n≤8 only'

   *Problem.* The parenthesis reads as if Theorem 9.1 were proved for n≤10 by Proposition 8.5(i). In fact it is Theorems 1.4 and 1.5 that use Proposition 8.5(i) for n≤10. Hence the formal proofs of these theorems depend on the computations for n=9 and n=10, unlike the proofs in the paper (line 208). For n=9,10 Theorem 9.1 is not formalized at present.

   *Correction.* Present state: 'Theorem 1.4 for all n≥3 and all real H, and Theorem 9.1 for n≥11. For n≤10 the formal proofs of Theorems 1.4 and 1.5 use Proposition 8.5(i); so for n=9 and n=10, unlike the proofs given here, they depend on the computation in its proof.' After the change to 8 ≤ m in Slack, KernelNeg, ShiftAll and StabilityNeg: 'Theorem 1.4 for all n≥3 and all real H, and Theorem 9.1 (for n≤8 the formal proof of Theorem 1.4 uses Proposition 8.5(i), as in the paper)'.

   *How verified.* At 02:05 kernel_pos, shiftall_kernel_pos and stabneg_kernel_pos have the hypothesis 10 ≤ m, and only Product.lean has 8 ≤ m. Read the case distinction n ≤ 10 / n ≥ 11 in ShiftAll.lean and StabilityNeg.lean.

5. **misprint** — Remark 10.6 (line 1762): 'the three standard axioms of Mathlib'; line 1753: '... Lean 4 and its library Mathlib, which check every step'

   *Problem.* propext, Classical.choice and Quot.sound are declared in the core library of Lean, not in Mathlib (Axioms.lean itself says 'the three standard axioms of Lean'). And it is Lean that checks the proofs, not Mathlib.

   *Correction.* '... use only the three standard axioms of Lean (propositional extensionality, the axiom of choice, and the soundness of quotients)'; 'with the proof assistant Lean 4, which checks every step of a proof mechanically, and its library Mathlib'.

   *How verified.* The environment scan (A3_scan.lean) lists the axioms of the whole environment; all come from the Lean core.

6. **overclaim** — Abstract, last sentence (line 47): 'The theorems have been verified with the proof assistant Lean, except for the notions of the vector bundle and its Euler number'

   *Problem.* The paper contains further theorems that are not formalized as stated: Theorem 5.1 (squares) not at all, Theorem 7.1 only with 0 instead of F_n(θ), Theorem 9.1 only for n≥11.

   *Correction.* 'The theorems of the introduction have been verified with the proof assistant Lean, except for the notions of the vector bundle and its Euler number, which were not formalized.' (The draft main_new.tex already has this wording; it is correct.)

   *How verified.* Comparison of all theorems of the paper with the Lean statements (see the table). The corresponding sentence in Section 1 (line 208, 'All theorems of this introduction ...') is correct.

7. **gap** — Remark 10.6: 'The files accompany the paper; their list of statements contains the following ones'; file lean/README.md

   *Problem.* The README in the Lean folder contradicts the remark. It says that Theorem 1.4 for n≥11, the count in Theorem 1.5 for n≥11, the estimate for -1≤H<0, Theorem 9.1 and non-integer exponents are NOT covered, and it speaks of 34 theorems. The main README (line 83) also claims Theorem 1.4 only for n≤10. Axioms.lean contains all statements claimed in (a) to (d).

   *Correction.* Replace lean/README.md and the paragraph in the main README before the paper is distributed. In the draft scratch/paper/README_new.md: the list 'definitions not in Defs.lean' lacks coef, sys, Gk, E, sysMap, Sol, enorm2, pairVstar, dir, G, expSum, zz, nodeProd, cosPoly, kerCoeff, rexpG, stabnegC and stabnegG; the section 'What is not covered' has the same omissions as the remark; 'Theorem 9.1, n ≥ 9' is right only after the change to 8 ≤ m.

   *How verified.* Read lean/README.md, README.md and README_new.md; compared with the closure of definitions computed by A4_closure.lean.

8. **unclear** — Remark 10.6(b) (line 1756): 'the derivative has the kernel that is prescribed by the symmetry, and a positive determinant in every chart'

   *Problem.* This is correct but not precise. For fixed H the scaling x→tx is not a symmetry of the system, although the kernel contains the radial direction. 'Chart' is not explained, although the bundle was not formalized.

   *Correction.* 'at each of them the kernel of the real derivative is the complex line Cx, and for every injective complex linear map ψ: C^{n-1}→C^n whose image does not contain x the composition of the derivative with ψ has a positive determinant (that is, the zero is nondegenerate of index +1)'.

   *How verified.* Read the statement of NR.nondegenerate_E; nondeg_exists_orthogonal shows that such ψ exist.

9. **suggestion** — Remark 10.6: 'The formal proof of Theorem 1.1 is the one of Section 7.1, including Remark 7.7'

   *Problem.* This is right for the positivity of the kernel; Theorem 1.2 is not used. Small differences:
   - For p=n-1 the end of the proof uses equality of the moduli and Newton's identities instead of the zeros of F_n.
   - For real p the positivity of the integrals is proved by a monotonicity argument in C=2cosh y instead of the hypergeometric series.
   Elsewhere the formal proofs differ more: Theorem 1.6(ii) uses other point sets, with a small rational computation for 5≤n≤13; Proposition 9.7 is proved without Fourier transform.

   *Correction.* 'The formal proof of Theorem 1.1 follows Section 7.1 and Remark 7.7, up to small changes. In the proofs of Theorem 1.6(ii) and of Propositions 8.5 and 9.7 the formal version deviates from the text in details; in particular Proposition 9.7 is proved without Poisson summation.'

   *How verified.* Read Kernel, Cone, Monotone, PairTest, Main, RealExponent, Limits, PosDef and Product; Main does not import Cosine.lean.

10. **suggestion** — Theorem 7.1 and the literal form of the lemmas

   *Problem.* Theorem 7.1 is the only result of part (2) of the task, apart from the range of n in Theorem 9.1, whose stated form is missing. It follows easily from the project's lemmas.

   *Correction.* Add the content of code/referee/T6-lean-audit_S4_thm71.lean (theorem Audit.thm_kernel: h_k as in formula (hk), all real p≥n-1, right-hand side F_n(θ)) to the project and to Axioms.lean; then (a) can list Theorem 7.1. The literal forms of Lemma 7.5 (S7_lem75.lean), Lemma 7.6, Remark 7.7 and Lemma 9.3 (S6_lem76.lean), Corollary 9.4 and the kernel part of Lemma 9.9 (S5_misc.lean) could go into the same file and would make the comparison by a human reader easier.

   *How verified.* All these files were accepted by chk.sh; #print axioms shows only the three standard axioms.

11. **suggestion** — Remark 10.6: 'the definitions, which take about forty lines'

   *Problem.* The number is confirmed. The statements in (a) to (d) depend on 18 definitions: 39 lines of code without comments and without the proof that rotation is an equivalence relation, 71 lines with everything. But they are spread over nine files; Defs.lean (43 lines) contains only those of the first statement of Theorem 1.1.

   *Correction.* 'the definitions (eighteen, in nine files, about forty lines without comments)', or collect them in one file. The 18 are: potential, ConstOnCircle, IsRegularPolygon (Defs); potentialR, fourierR (RealExponent); pairV, pairVstar (Criterion); dir, G (Radial); coef, sys, Gk, E (System); sysMap (Nondegenerate); Sol, rotSetoid (Count); enorm2 (Stability); expSum (Chord). Lemma 9.3 and Proposition 9.7 need zz, kap, bet and fsum in addition.

   *How verified.* Computed by a Lean program that collects the project definitions on which the statements depend (A4_closure.lean), then counted lines.

12. **suggestion** — Remark 10.6: 'the computations in (d) are carried out inside the logic'

   *Problem.* The claim is correct: 83 evaluations by 'decide +kernel', no native_decide, no additional axiom, no external data that is trusted. For the reader it may be useful that kernel evaluation relies on built-in arithmetic for large natural numbers, in Lean and in the second checker (nat_extension is switched on in nanoda.json). Versions and the name of the second checker are missing.

   *Correction.* '... in particular the computations in (d) are carried out by the kernel of Lean itself (with its built-in arithmetic for natural numbers), without compiled code.' Name the versions: Lean 4.37.1, Mathlib v4.37.1, second checker nanoda.

   *How verified.* Text search in all files; #print axioms; own traversal of all constants (A5_allaxioms.lean: 2294 constants of the project, 52991 visited, axioms propext, Quot.sound, Classical.choice); scratch/nanoda.json, lakefile.toml, lean-toolchain.

13. **suggestion** — Axioms.lean

   *Problem.* Some theorems that the draft README_new.md lists as covered are not in Axioms.lean: stabneg_regular_of_zero (Lemma 9.9), Cone.add, Cone.restrict, Cone.mul, Cone.inv_sub, Cone.sum_nonneg, cosPoly_kerCoeff_nonneg. rexp_kernel (the kernel for real p) is missing as well.

   *Correction.* Add '#print axioms' lines for them. All constants of the project already use only the three standard axioms, so no surprise is to be expected.

   *How verified.* Comparison of README_new.md with Axioms.lean; A1_axioms.lean and A5_allaxioms.lean.

14. **misprint** — Section 'How this paper was produced' (line 1773 of the copy, line 1752 of main_new.tex)

   *Problem.* The placeholder @@REFEREES@@ is still in the text, directly after the sentence on the formalization.

   *Correction.* Replace or delete it.

   *How verified.* Search in both files.

15. **suggestion** — Remark 10.6 as a whole

   *Problem.* This is a proposal that contains all corrections above. It describes the present state (Theorem 9.1 for n≥11) and assumes that the second checker has been run again on the final files.

   *Correction.* 'The main results of this paper were formalized with the proof assistant Lean 4 (version 4.37.1), which checks every step of a proof mechanically, and its library Mathlib. The files accompany the paper. They contain proofs of the following statements. (a) Theorem 1.1 for all n≥2, including the second statement for real p; Theorem 1.2; Proposition 3.1; Theorem 7.4. (b) Theorems 1.3 and 1.5, with the following formulation of the first parts: for H≥-1 and ρ>0 the solutions of norm ρ are the zeros of the system E_1,...,E_{n-1} on the sphere, and modulo rotation there are exactly (n-1)! of them; at each of them the kernel of the real derivative is the complex line Cx, and the derivative has a positive determinant on every complex complement of this line. The vector bundle and its Euler number were not formalized as objects. (c) Theorem 1.4 for all n≥3 and all real H, and Theorem 9.1 for n≥11; for n≤10 the formal proofs of Theorems 1.4 and 1.5 use Proposition 8.5(i). (d) Theorem 1.6, Lemmas 8.6 and 8.7, and both parts of Proposition 8.5; the computations in the proof of Proposition 8.5 have another form than in Remark 10.5 (other numbers v_k and other intervals in part (i), integers instead of rational enclosures in part (ii)). Not formalized are the expansion in squares and the lower bound of Section 5, the statements of Section 6 on derivatives with respect to ν (the discrete form in Section 7.1 and Remark 7.7 was formalized instead), Theorem 7.1 with F_n(θ) on the right-hand side (only the bound 0), Lemma 7.2, Lemmas 9.5 and 9.6 (Proposition 9.7 is proved in another way), and most of the remarks. The formal proofs have no gaps and use only the three standard axioms of Lean (propositional extensionality, the axiom of choice, and the soundness of quotients); in particular the computations in (d) are carried out by the kernel of Lean, without compiled code. They were accepted also by a second checker (nanoda), which is independent of the first one. What remains to be read by a human are the definitions, about forty lines, and the statements; no human expert has compared them with the paper yet. The formal proof of Theorem 1.1 follows Section 7.1 and Remark 7.7. Formal proofs of the conjecture itself, for H=0, were given before in [Hornung] and [AFTD]; they were not used.'

   *How verified.* Summary of the checks described in the other findings.

## What was not checked

- The Lean proofs were not read line by line. I read all statements and definitions, and those parts of the proofs that matter for the claims of the paper. Correctness of the proofs rests on the Lean kernel (including its built-in arithmetic) and on Mathlib's definitions.
- I did not run the second checker, and I did not run 'lake build' (only chk.sh was allowed). My axiom checks concern the compiled modules in lean/scratch/out, which were made by other agents. Three of them (Approx, Circle, Criterion) are older than their sources, so I elaborated the current sources again: no errors, only the three axioms. For the other modules, agreement with the current sources is inferred from time stamps and from the build log of 01:15. Product.lean was changed after that build; its new version was compiled at 01:24 and is covered by my axiom check.
- The drafts for 8 ≤ m (scratch/work/Kernel8, Product8, Simple) were not examined. After they are integrated, build, axiom check, second checker and item (c) have to be checked again.
- The computations of Remark 10.5 (check_proof.py) were not run again; I only established that they differ from those in Lean. The 74 vectors of the Lean file were checked with my own integer program.
- The translation between the bundle language (section, index, Euler number (n-1)!) and the Lean statements was checked by reading, not in Lean.
- The rows for Lemmas 2.2, 8.1, 8.2, 8.3, Propositions 4.1 and 9.2(i) and Remark 8.8 were compared by reading only.
- The claims about dates and production of the formalization, that it revealed no error, that no human expert has compared the statements, and that the developments of Hornung and AFTD were not used cannot be verified from the files. The project depends only on Mathlib and its packages, and no Lean file mentions the other developments.
- The audit refers to the copy scratch/ref/paper.tex. In main_new.tex (state 01:42) the text of Remark 10.6 is unchanged; the abstract is already corrected.
- No existing file was changed. My files are in code/referee/T6-lean-audit_*: A1 to A5, S1 to S7, data_cmp.py, stmts.py, cur/, with logs for the Lean files.

## Table

[
 {
  "paper": "Theorem 1.1, first statement: n≥2, H≥0, x∈C^n, x≠0 (points may repeat). Σ_j (H+|z-x_j|²)^{n-1} is constant on |z|=1 if and only if x is a regular n-gon (in some order the vertices of a regular n-gon of positive radius centred at 0).",
  "lean": "NR.constOnCircle_iff (Main): (hn : 2 ≤ n) (hH : 0 ≤ H) {x : Fin n → ℂ} (hx : x ≠ 0) : ConstOnCircle n H x ↔ IsRegularPolygon x. ConstOnCircle: ∃ c, ∀ z, normSq z = 1 → Σ_j (H + normSq (z - x j))^(n-1) = c. IsRegularPolygon x: x injective and ∃ a ≠ 0, ∀ j, x j ^ n = a.",
  "relation": "same",
  "comment": "isRegularPolygon_iff_exists proves that IsRegularPolygon means x_j = r e^{i(t+2πσ(j)/n)} with r>0 and a permutation σ. n-1 is harmless because n≥2. Tested in S1_poly.lean: square yes; rhombus (2,i,-2,-i), rectangle, repeated points and shifted square no; for the rhombus also directly (746 at z=1, 314 at z=i)."
 },
 {
  "paper": "Theorem 1.1, second statement: if p>n-1 is real, then Σ_j (H+|z-x_j|²)^p is not constant on |z|=1 (n≥2, H≥0, x≠0).",
  "lean": "NR.not_const_of_real_exponent (RealExponent): (2 ≤ n) ((n:ℝ) - 1 < p) (0 ≤ H) (x ≠ 0) : ¬ ∃ c, ∀ z, normSq z = 1 → potentialR n p H x z = c, with potentialR = Σ_j (H + normSq (z - x j))^p (Real.rpow).",
  "relation": "same",
  "comment": "The bases are ≥0, so rpow is the usual power. For p=n-1 potentialR is the potential of the first statement (S2_fourier.lean). rexp_not_const is the version for -1<H and admissible points."
 },
 {
  "paper": "Theorem 1.2: m=n-1≥1, φ continuous on [0,m²], m times differentiable on (0,m²), (-1)^j φ^(j)≥0 there for 0≤j≤m. Then Σ_{|k|≤m}(1-|k|/n)φ(k²)e^{ikθ}≥0 for all θ.",
  "lean": "NR.cosine_sum_nonneg (Cosine): (1 ≤ m) (ContinuousOn φ (Icc 0 (m²))) (∀ j < m, ∀ y ∈ Ioo 0 (m²), DifferentiableAt ℝ (iteratedDeriv j φ) y) (∀ j ≤ m, ∀ y ∈ Ioo 0 (m²), 0 ≤ (-1)^j * iteratedDeriv j φ y) θ : 0 ≤ φ 0 + 2 Σ_{k=1}^m (1 - k/(m+1)) φ(k²) cos(kθ). cosine_sum_eq_exp: this is literally the exponential sum.",
  "relation": "same",
  "comment": "iteratedDeriv is a global notion, but at points of the open interval it is the usual derivative. S3_cosine.lean derives the theorem with given functions D_0=φ, D_1, ..., D_m and HasDerivAt (D j) (D (j+1) y) y on the open interval, so there is no junk value of deriv."
 },
 {
  "paper": "Theorem 1.2, strict form: if in addition (-1)^m φ^(m)>0 on (0,m²), the inequality is strict for all θ.",
  "lean": "NR.cosine_sum_pos (Cosine): the same hypotheses and ∀ y ∈ Ioo 0 (m²), 0 < (-1)^m * iteratedDeriv m φ y; conclusion 0 < ... for every θ.",
  "relation": "same",
  "comment": "Checked in S3_cosine.lean with explicit derivative functions as well."
 },
 {
  "paper": "Theorem 1.3(i): H≥0, ρ>0. The solutions of norm ρ are, modulo rotation, the zeros of a section; there are exactly (n-1)!; they are the classes of the labelled regular n-gons; each is nondegenerate of index +1.",
  "lean": "constOnCircle_iff_E (every real H, every n): ConstOnCircle n H x ↔ ∀ k, 1≤k≤n-1 → E n H k x = 0. sys_rotate: E_k(ux) = u^k E_k(x) for |u|=1. constOnCircle_iff. card_solutions (2 ≤ n) (0 ≤ H) (0 < ρ) : Nat.card (Quotient (rotSetoid n H ρ)) = (n-1)!. nondegenerate_E (2 ≤ n) (-1 ≤ H) (x regular): sysMap = 0 and ∃ L, HasFDerivAt L, L v = 0 ↔ ∃ c : ℂ, v = c x, and 0 < det_ℝ(L∘ψ) for every injective complex linear ψ : ℂ^{n-1} → ℂ^n with x ∉ range ψ.",
  "relation": "different form, equivalent",
  "comment": "A section of O(1)+...+O(n-1) over CP^{n-1} is a map with E_k(ux)=u^k E_k(x) on the sphere. Its derivative at a zero in an affine chart is L∘ψ, because Lx=0, and the sign of the real determinant is the index. rotSetoid: y = u x with |u|=1, labelled points. nondeg_exists_orthogonal shows that such ψ exist. The meaning of E is potential_expansion; for n=3 I also checked E_1=2Σ(H+1+|x_j|²)x_j and E_2=Σx_j²."
 },
 {
  "paper": "Theorem 1.3(i), the words 'section of the complex vector bundle O(1)+...+O(n-1)' and '(n-1)! is the Euler number of the bundle'.",
  "lean": "None.",
  "relation": "not formalized",
  "comment": "The paper says so in Remark 10.6(b), in Section 1.2 and in the abstract."
 },
 {
  "paper": "Theorem 1.3(ii): there is C_n such that for all H≥0, x≠0: dist(x,R_n) ≤ C_n ‖x‖ (Σ_{k=1}^{n-1} |E_k(x;H)|²/(‖x‖^{2k}(1+H+‖x‖²)^{2(n-1-k)}))^{1/2}.",
  "lean": "NR.stability (2 ≤ n): ∃ C, 0 < C ∧ ∀ H, 0 ≤ H → ∀ x ≠ 0, ∃ y, IsRegularPolygon y ∧ enorm2 (x - y) ≤ C * enorm2 x * √(Σ_{k∈Icc 1 (n-1)} normSq (E n H k x)/(enorm2 x^(2k) * (1+H+enorm2 x^2)^(2(n-1-k)))).",
  "relation": "same",
  "comment": "C depends only on n (it is chosen before H and x). Lean gives a point y instead of the distance; the two forms are equivalent up to the constant. enorm2 is the Euclidean norm. Denominators are positive for x≠0; n-1-k is harmless for k≤n-1. By potential_expansion (-1)^k E_k is the coefficient of e^{-ikϑ}."
 },
 {
  "paper": "Theorem 1.3(iii): there is η_n>0 such that the first statement of Theorem 1.1 remains true for all H>-η_n.",
  "lean": "NR.exists_negative_shift (2 ≤ n): ∃ η, 0 < η ∧ ∀ H, -η < H → ∀ x ≠ 0, (ConstOnCircle n H x ↔ IsRegularPolygon x).",
  "relation": "same",
  "comment": "The quantifier order is right: η depends only on n."
 },
 {
  "paper": "Theorem 1.4: n≥3, H real. The equivalence 'constant ⇔ regular n-gon for all x≠0' holds if and only if H≥-1.",
  "lean": "NR.shift_range (3 ≤ n) {H : ℝ} : (∀ x, x ≠ 0 → (ConstOnCircle n H x ↔ IsRegularPolygon x)) ↔ -1 ≤ H.",
  "relation": "same",
  "comment": "All n≥3, all real H, both directions. Separately: constOnCircle_iff_of_ge_neg_one (2 ≤ n), exists_irregular_of_lt_neg_one (3 ≤ n). The case n=2 for all real H is negative_constOnCircle_iff_two. The formal proof uses Proposition 8.5(i) for n≤10 and kernel_pos for n≥11 (paper: n≤8 and n≥9)."
 },
 {
  "paper": "Theorem 1.5(i), first part: Theorem 1.3(i) holds for all H≥-1 (n≥3).",
  "lean": "shift_card_of_forall (2 ≤ n) together with constOnCircle_iff_of_ge_neg_one (2 ≤ n) (-1 ≤ H), or shift_card_iff: Nat.card (Quotient (rotSetoid n H ρ)) = (n-1)! for every ρ>0; nondegenerate_E for -1 ≤ H; constOnCircle_iff_E for every H.",
  "relation": "different form, equivalent",
  "comment": "As for Theorem 1.3(i); also valid for n=2. Bundle and Euler number are not formalized."
 },
 {
  "paper": "Theorem 1.5(i), second part: the estimate of Theorem 1.3(ii) holds for all H≥-1 with another constant.",
  "lean": "NR.stability_of_ge_neg_one (2 ≤ n): the statement of NR.stability with -1 ≤ H in place of 0 ≤ H.",
  "relation": "same",
  "comment": "1+H+‖x‖²>0 also for H=-1, since x≠0."
 },
 {
  "paper": "Theorem 1.5(ii): if H<-1 and ρ²=n(-1-H), the section has zeros on ‖x‖=ρ which are not regular n-gons, and infinitely many zeros if n is even.",
  "lean": "shift_exists_irregular (3 ≤ n) (H < -1) (ρ^2 = n*(-1-H)) : ∃ x : Sol n H ρ, ¬ IsRegularPolygon x.1. shift_infinite_of_even (3 ≤ n) (Even n), same H and ρ: Infinite (Quotient (rotSetoid n H ρ)).",
  "relation": "same",
  "comment": "'Infinitely many' is counted modulo rotation, as in the paper."
 },
 {
  "paper": "Theorem 1.5, last sentence: the number of zeros is (n-1)! for every ρ>0 if and only if H≥-1.",
  "lean": "NR.shift_card_iff (3 ≤ n) (H : ℝ) : (∀ ρ, 0 < ρ → Nat.card (Quotient (rotSetoid n H ρ)) = (n-1)!) ↔ -1 ≤ H.",
  "relation": "same",
  "comment": "Nat.card of an infinite type is 0, which is different from (n-1)!, so the junk value does no harm."
 },
 {
  "paper": "Theorem 1.6(i): n≤4, g_k:[0,∞)→[0,∞) nondecreasing C¹, positive on (0,∞). The zeros x≠0 of E_k(x)=Σx_j^k g_k(|x_j|²), 1≤k≤n-1, are exactly the regular n-gons.",
  "lean": "NR.regular_of_monotone (2 ≤ n) (n ≤ 4) {g : ℕ → ℝ → ℝ} (∀ k, 1≤k≤n-1, ∀ y>0, 0 < g k y) (∀ k, 1≤k≤n-1, MonotoneOn (g k) (Ioi 0)) (x ≠ 0) : (∀ k, 1≤k≤n-1 → sys g k x = 0) ↔ IsRegularPolygon x.",
  "relation": "Lean stronger",
  "comment": "No C¹ and no condition at 0. The value g_k(0) does not matter, since x_j^k=0 for x_j=0 and k≥1."
 },
 {
  "paper": "Theorem 1.6(ii): for n≥5 there are polynomials g_k with nonnegative coefficients, g_k(0)>0, and a zero x with pairwise different coordinates that is not a regular n-gon.",
  "lean": "NR.exists_irregular_zero (5 ≤ n) : ∃ (g : ℕ → Polynomial ℝ) (x : Fin n → ℂ), (∀ k, 1≤k≤n-1 → (∀ i, 0 ≤ (g k).coeff i) ∧ 0 < (g k).coeff 0) ∧ Injective x ∧ ¬ IsRegularPolygon x ∧ ∀ k, 1≤k≤n-1 → sys (eval of g) k x = 0.",
  "relation": "same",
  "comment": "The formal proof uses other point sets than the paper, and for 5≤n≤13 a small rational computation by 'decide +kernel'. The paper's proof has no computation."
 },
 {
  "paper": "Proposition 3.1 (paired Fejér test): A⊂(0,∞), f_1..f_m, w>0 on A, f_k(0)=0, V(r,s,θ)>0 for r≠s in A and all θ; x≠0 with moduli in A∪{0} and Σf_k(r_j)e^{ikθ_j}=0 for k=1..m. Then x is a regular n-gon.",
  "lean": "NR.regular_of_pair_test (Criterion): the same hypotheses with pairV n w f r s θ = (w r/w s + w s/w r)/2 + 2Σ_{k=1}^{n-1}(1-k/n) cosh(log((f k r/w r)/(f k s/w s))) cos(kθ) and dir x = x/‖x‖; conclusion IsRegularPolygon x.",
  "relation": "same",
  "comment": "dir 0 = 0 is harmless because f k 0 = 0. All arguments of log are positive."
 },
 {
  "paper": "Theorem 7.1: n≥2, p≥m=n-1 real, y_1,y_2≥0, L_k=log(h_k(y_1)/h_k(y_2)). Then Σ_{|k|≤m}c_{|k|}cosh(L_{|k|})e^{ikθ} ≥ F_n(θ).",
  "lean": "pairK_nonneg (p=m, C,D≥2) and rexp_kernel (1 ≤ p) (m ≤ p) (2 ≤ C) (2 ≤ D) (|w|=1): 0 ≤ Σ_{k≤m} wt m w k * cosh(log g_{p,k}(C) - log g_{p,k}(D)), with C=2cosh y_1, D=2cosh y_2.",
  "relation": "Lean weaker",
  "comment": "The project proves only the lower bound 0, not F_n(θ); that is enough for all theorems. The stated form follows from the project's cone lemmas: code/referee/T6-lean-audit_S4_thm71.lean (113 lines) proves it literally, with h_k defined by formula (hk) and fejer n θ on the left, using only the three standard axioms."
 },
 {
  "paper": "Theorem 7.4: n≥2, p≥n-1 real, H>-1, x≠0 with H+|z-x_j|²≥0 for |z|=1. The Fourier coefficients of orders 1..n-1 of Σ_j(H+|e^{iϑ}-x_j|²)^p vanish if and only if x is a regular n-gon.",
  "lean": "NR.realExponent_iff (2 ≤ n) ((n:ℝ)-1 ≤ p) (-1 < H) (x ≠ 0) (∀ j z, normSq z = 1 → 0 ≤ H + normSq (z - x j)) : (∀ k, 1≤k≤n-1 → fourierR n p H x k = 0) ↔ IsRegularPolygon x, with fourierR = ∫_0^{2π} potentialR(e^{it}) e^{-ikt} dt.",
  "relation": "same",
  "comment": "fourierR is 2π times the coefficient of e^{ikϑ}. The integrand is continuous. For p=n-1, fourierR = 2π(-1)^k conj(E_k) (S2_fourier.lean). The condition on the points can be satisfied for negative H (example in S5_misc.lean)."
 },
 {
  "paper": "Lemma 7.5: K_m = nonnegative combinations of P_{m,j}(k)=Π_{i<j}((m-i)²-k²). (i) closed convex cone, contains constants, restriction to K_{m-1}; (ii) products; (iii) 1/(a-bφ); (iv) Σc_{|k|}φ(|k|)e^{ikθ}≥0.",
  "lean": "Cone m φ, defined by the recursion (cone) of the paper. cone_of_newton and Cone.exists_newton (equivalence with Newton coefficients). (i) Cone.const, .add, .smul, .restrict, rexp_cone_of_tendsto; (ii) Cone.mul; (iii) Cone.inv_sub; (iv) kernel_sum_nonneg with Cone.sum_nonneg, or cosPoly_kerCoeff_nonneg.",
  "relation": "different form, equivalent",
  "comment": "S7_lem75.lean derives all parts literally with the paper's definition of K_m."
 },
 {
  "paper": "Lemma 7.6: g_{m,k}(C) = coefficient of w^k in (C+w+1/w)^m, β=C g'/g. The equation (C²-4)g''+(1-2m)Cg'+(m²-k²)g=0, the recursion for β, and k↦β_{m,k}(C)∈K_m for C≥2.",
  "lean": "G (recursive), hasDerivAt_G (G_m' = m G_{m-1}), G_three_term, bet_succ_mul, bet_factor_pos, cone_logDeriv (2 ≤ C) m : Cone m (k ↦ m G_{m-1,k}(C)/G_{m,k}(C)).",
  "relation": "different form, equivalent",
  "comment": "cone_logDeriv is stated for β/C, which differs by the positive factor C. S6_lem76.lean derives the differential equation with literal derivatives, the recursion with positive denominator, β_{m+1,m+1}=0 and the cone statement for β. S3 shows that G is the trinomial sum of the paper."
 },
 {
  "paper": "Remark 7.7: for real p≥m and y>0 the function k↦b(y;k²) belongs to K_m.",
  "lean": "NR.rexp_cone (1 ≤ p) m (m ≤ p) (2 < C) : Cone m (k ↦ p g_{p-1,k}(C)/g_{p,k}(C)), g_{q,k}(C)=∫_0^{2π}(C+2cos t)^q cos(kt)dt.",
  "relation": "different form, equivalent",
  "comment": "With C=2cosh y, b(y;k²) is 2 sinh y times this function. S6_lem76.lean proves the statement for ∂_y log g_{p,k}(2cosh y), and S4 proves h_k(y)=g_{p,k}(2cosh y)/(2π). The proof is the Wronskian argument in the variable C."
 },
 {
  "paper": "Lemma 8.6 (refined pair test): Proposition 3.1 with V* = V + Σc_k f_k(r)f_k(s)/(w(r)w(s))(u_k(r)-u_k(s))² cos kθ in place of V, u_k arbitrary.",
  "lean": "NR.regular_of_refined_pair_test: as regular_of_pair_test with pairVstar n w f u.",
  "relation": "same",
  "comment": "The definition of pairVstar agrees with the formula of the paper."
 },
 {
  "paper": "Lemma 8.7: v≥d≥0, δ=d(2-d²/v²)^{1/2} (0 if d=0), φ=ΣA_je^{λ_jt}, A_j>0, |λ_j|≤d. There is u with 2+v²τ² ≤ φ(t)/φ(s)+φ(s)/φ(t)+φ(t)φ(s)(u(t)-u(s))² ≤ 2+v²τ²+2v²Σ_{i≥2}δ^{2i-2}τ^{2i}/(2i)!.",
  "lean": "NR.chord: (S.Nonempty) (∀ j∈S, 0 < A j) (0 ≤ d) (d ≤ v) (∀ j∈S, |lam j| ≤ d) (δ = d*√(2-d²/v²)) : ∃ u, ∀ s t, both inequalities, the series written as ∑' i, δ^(2i+2)(t-s)^(2i+4)/(2i+4)!.",
  "relation": "same",
  "comment": "The conventions for d=0 and v=0 agree (0/0=0 in Lean, multiplied by d=0). The series converges, so tsum has no junk value."
 },
 {
  "paper": "Proposition 8.5(i): n≤10, polynomials g_k with nonnegative coefficients, g_k(0)>0, deg g_k≤n-1-k. The zeros x≠0 are exactly the regular n-gons.",
  "lean": "NR.regular_of_bounded_degree (2 ≤ n) (n ≤ 10) (g k ≠ 0) (coefficients ≥ 0) (natDegree ≤ n-1-k) (x ≠ 0) : (∀ k, 1≤k≤n-1 → sys (eval of g) k x = 0) ↔ IsRegularPolygon x.",
  "relation": "Lean stronger",
  "comment": "g_k≠0 instead of g_k(0)>0; this is the general form proved in the text of the paper. The computations for n=9 and n=10 differ from Remark 10.5 (see findings)."
 },
 {
  "paper": "Proposition 8.5(ii): for every n≥45 there is such a system with a zero x≠0 that is not a regular n-gon.",
  "lean": "NR.exists_irregular_zero_of_bounded_degree (45 ≤ n) : ∃ g x, (coefficients ≥ 0, coeff 0 > 0, natDegree ≤ n-1-k) ∧ x ≠ 0 ∧ ¬ IsRegularPolygon x ∧ all sys = 0.",
  "relation": "same",
  "comment": "74 explicit vectors, checked by 'decide +kernel'. data_cmp.py: they are the 74 vectors of code/degree_examples.json times 2^20, rounded (largest difference 2.40 units); the number a changes by less than 8.5e-5. My own exact integer check of all sign conditions agrees."
 },
 {
  "paper": "Theorem 9.1: n≥9. cosh(mτ)+2Σ_{k=1}^m c_k cosh(L_k)cos kθ>0 for all C_1>C_2>0 and θ, τ=log(C_1/C_2), L_k=log(g_k(C_1)/g_k(C_2)).",
  "lean": "NR.kernel_pos {m} (10 ≤ m) (0 < D) (D < C) θ : 0 < cosh(m log(C/D)) + 2Σ_{k=1}^m (1-k/(m+1)) cosh(log G m k C - log G m k D) cos(kθ).",
  "relation": "Lean weaker",
  "comment": "m≥10 means n≥11; the cases n=9 and n=10 are missing at present (state 02:05). Product.lean already has 8 ≤ m; Slack, KernelNeg, ShiftAll and StabilityNeg still have 10 ≤ m. After the change to 8 ≤ m the statement is the same."
 },
 {
  "paper": "Lemma 9.3: m≥4, 0≤k≤m. (i) 0<C≤2: κ_k≤β_k≤κ_k+1 if m-k is odd, |β_k-κ_k|≤1/3 if m-k is even. (ii) 2≤C≤4: κ_k≤β_k≤(1+1/(2m-3))κ_k.",
  "lean": "bet_odd_of_le_two, bet_even_of_le_two (4 ≤ m) (k ≤ m) (0 < C) (C ≤ 2); bet_of_two_le (3 ≤ m) (k ≤ m) (2 ≤ C) (C ≤ 4).",
  "relation": "same",
  "comment": "bet = C g'/g and kap = κ(C;k) for C>0. S6_lem76.lean derives the lemma literally with the paper's formulas. Part (ii) holds in Lean already for m≥3."
 },
 {
  "paper": "Corollary 9.4: κ_k≤d_k/2 for 0<C≤2; κ_k≤C/(C+2) d_k for C≥2; ∫_2^c κ_k dC/C ≤ d_k log((c+2)/4), and ≤(3/5)d_k log(c/2) if c≤4.",
  "lean": "kap_le_of_le_two, kap_le_of_two_le (Approx); kneg_kk_two_le, kneg_kk_le_two, kneg_log_le (KernelNeg), with kk m D k C = ∫_D^C kap m t k / t dt.",
  "relation": "different form, equivalent",
  "comment": "Several auxiliary statements instead of one. S5_misc.lean derives the four inequalities literally. They are not in Axioms.lean; the paper does not claim them."
 },
 {
  "paper": "Proposition 9.7: m≥8, J≥2, 0<ζ_j≤4. Σ_{|k|≤m}c_{|k|}Π_jκ(ζ_j;|k|)e^{ikθ}≥0.",
  "lean": "NR.fsum_prod_nonneg {m} (8 ≤ m) {l : List ℝ} (2 ≤ l.length) (∀ C ∈ l, 0 < C ∧ C ≤ 4) θ : 0 ≤ fsum m (k ↦ Π_{C∈l} kap m C k) θ.",
  "relation": "same",
  "comment": "fsum is the exponential sum (S5_misc.lean). The formal proof replaces Lemmas 9.5 and 9.6 (Poisson summation, integrating factor) by posdef_of_deriv: a minimum principle on a fine lattice and an average over rotations."
 },
 {
  "paper": "Lemma 9.9: n≥3, (β,s)∈[0,1]². The zeros of Ψ(·;β,s) on the sphere are exactly the regular n-gons, and ker d_aΨ(a*)=C a* at every regular n-gon.",
  "lean": "stabneg_regular_of_zero (2 ≤ n) (0≤β≤1) (0≤s≤1) (a ≠ 0) (∀ k, sys (stabnegG (n-1) β s) k a = 0) : IsRegularPolygon a; converse stab_sys_regular; the kernel is an instance of nondegenerate.",
  "relation": "same",
  "comment": "stabnegG agrees with formula (Psi). The kernel statement occurs only inside the proof of stabneg_uniform; S5_misc.lean states and proves it separately. The lemma is not in Axioms.lean."
 },
 {
  "paper": "Other results with formal counterparts: Lemma 2.2, Proposition 4.1, Lemmas 8.1, 8.2, 8.3, Proposition 9.2(i), Remark 8.8.",
  "lean": "potential_expansion, rexp_fourierR; kernelT_nonneg with kernelT_eq_sum_exp; nondegenerate; stab_regular_of_zero; stab_local_regular; exists_irregular_of_lt_neg_one; constOnCircle_iff_of_le_ten.",
  "relation": "different form, equivalent",
  "comment": "Read, but not derived literally by me. Lemma 8.1 is stronger in Lean (only differentiable g_k, and orientation is included)."
 },
 {
  "paper": "Theorem 5.1, Lemmas 5.2 and 5.3, Proposition 5.4; the hypergeometric series in Lemma 2.1; Lemma 6.1 for real κ and Proposition 6.2; Lemma 7.2; Lemmas 9.5 and 9.6; most remarks.",
  "lean": "None.",
  "relation": "not formalized",
  "comment": "Remark 10.6 names only the expansion in squares, the lower bound, the strict inequalities of Proposition 6.2, Lemma 7.2 and most of the remarks."
 }
]
