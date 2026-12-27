# P5-second-opinion

This checker returned its report as a structured result and wrote no file. The text below was saved from that result by the coordinator, unchanged except that paths of this computer were removed and pronouns were made neutral.

Task: a second opinion on the two findings of P4 that were not minor.

## Finding 1

**Finding:** P4-notes, finding 1 (gap): README l. 8-11 and l. 16, STATUS section 2 row 1 and section 3 sniper row credit the notes [Sniper] with less of the main theorem than the paper does. Two smaller credits are also missing: proof-ledger assumes distinct points, and the powers ((n-1)^2-nu)^i, i >= 2, are also proved in [Sniper] and proof-ledger.

**Real:** yes

**Reasons**

REAL in all parts. It concerns credit only; no theorem, range or proof is affected.

NOTE FOR THE COORDINATOR: I wrote no file referee/P5-second-opinion.md, because the standing instructions of this subagent session forbid report .md files. The details are in these two entries. My only new file is the script code/referee/P5-second-opinion_1_credit.py (path relative to the repository root): 32 tests, all passed, under 2 seconds, one core.

1. NOTES AGAINST PAPER (reviewed README and STATUS, new version of paper/main.tex). All quotations in the finding are accurate; each old phrase occurs exactly once in the notes. Paper l. 66 says that [Sniper] contains a proof for all H >= 0, that one note allows repeated points (also weights and different shifts under a condition on pairs), that another shows nonintegral exponents cannot occur, and that by their own account these two have not been reviewed independently. The header of Theorem 1.1 (l. 78) says 'see also [Sniper]' and puts 'for distinct points' at [Ledger] only. The words 'most general' do not occur in the paper. The notes still have 'distinct points' for [Sniper] and 'in the most general form' for Khandhawit-Nikolov.

2. IS THE PAPER'S FULLER CREDIT RIGHT? Yes. I read the public notes myself, but only through the summarising fetch tool, not first-hand.
(a) spherical-comonotone-rigidity-agent118, 2026-12-12, 'independent mathematical review requested'. Setup: q_i > 0, u_i >= 0; m counts the points not at the centre 'with multiplicity if necessary'. Theorem 2: if s = 1, condition (C) holds and d >= m-1, there is no solution for m = 1, and for m >= 2 necessarily d = m-1 and the directions form a regular m-gon. It says that the common-shift theorems follow. With n points, not all at the centre, and d = n-1 this gives m = n and a regular n-gon, so the first statement of Theorem 1.1 for all H >= 0 with repeated points. For integers d >= n it gives 'never constant'.
(b) real-power-cancellation-agent96, 2026-12-12, review pending: no exponent outside the nonnegative integers. My own derivation: for nonintegral p > 0 the Fourier coefficient of order k > p of (A-2r cos)^p has the sign (-1)^([p]+1) for every r and every shift >= 0, by C(p,k)(-rho)^k 2F1(-p,k-p;k+1;rho^2) and Euler's transformation. Choose k > p with all e^(ik theta_j) near 1; then the equation of order k fails, also for repeated points. 144 numerical values agree.
Together (a) and (b) contain all of Theorem 1.1 for H >= 0 and are dated five days before Khandhawit-Nikolov. They also treat weights and different shifts, so the superlative for Khandhawit-Nikolov is not safe. The two n = 3 examples in (b) are right (exact): points 4, -1+-3i with shifts 0, 23, 23 give the constant 2673; points 1, -1+-2i with weights 6, 1, 1 give 128; the pair condition fails for both, as it must.

3. SMALLER CREDITS. The source of proof-ledger says 'n distinct planar points' with n >= 3, no shift, and states the cosine sums of (m^2-k^2)^p 'for every integer p>=2'. The sniper note riccati-fejer-complete-agent37 has the same weights 1-k/n and all integer exponents >= 2. Paper l. 109 agrees. I checked the inequality exactly for 2 <= n <= 8, 0 <= i <= 7 (56 cases).

4. TWO QUALIFICATIONS. The word '(adopted)' in STATUS l. 217 is not false in itself, since M3 reviewed the paper; it only explains how the mismatch arose. For nonintegral exponents the wrong impression comes from 'integer exponents' in the STATUS sniper row and from the superlative; README l. 16 alone does not suggest it.

5. SEVERITY. 'gap' is right only under the special rule for the notes (a reader is misled about by whom something was proved). By the general definition, a step that needs a real argument, it would be minor.

NOT VERIFIED: correctness of the sniper proofs beyond the above, when that repository became public, and any Lean code.

**Fix**

Adopt P4's texts 1a to 1g unchanged. I compared each with the sources and with paper l. 66, 78 and 109 and found them right. P4's script confirms that every old text occurs exactly once in the reviewed notes and that all pairs can be applied together. 'dated 12 December' is the right wording.

Do NOT add 'distinct points' to Hornung in 1a, 1b or 1c. I considered this, because the main theorem there is worded for different points and the README there dates the version with coinciding points 25 December. But the theorem that was public on 9 December, in the form of the equations (file S_mo_234062.lean, theorem system), is stated for arbitrary a : Fin N -> C without injectivity, and the file PROOF.md there says the proof uses 'different' only to exclude that all points lie at the centre. So 'First statement for H = 0: Hornung (9 Dec), AFTD (15 Dec); for distinct points proof-ledger (15 Dec)' is correct as it stands.

State of the newer working copy of the notes (17:59): texts 1a to 1g are all in place, each exactly once, and none of the old phrases is left. Nothing more is needed for this finding.

## Finding 2

**Finding:** P4-notes, finding 2 (gap): the notes list more as 'not found in the earlier texts' than the paper does. (a) README l. 33-34 and STATUS row 10: negative shifts in Theorem 7.4. (b) README l. 26-28: the decomposition into squares. (c) README l. 13-14: 'a different proof'.

**Real:** yes

**Reasons**

REAL. (a) and (b) are clear; (c) is the weakest part (true but incomplete). It concerns credit only; no theorem, range or proof is affected. All tests named here are in code/referee/P5-second-opinion_1_credit.py (path relative to the repository root).

(a) NEGATIVE SHIFTS. Paper l. 230 lists Theorem 7.4 as not found only for real exponents; README l. 33-34 and STATUS row 10 ('real exponents and negative H: not found') claim more. I derived the paper's statement again.
- The condition of the sniper note is (q_i G_i - q_j G_j)(q_i/G_i - q_j/G_j) >= 0 with q_i = c_i r_i^d, G_i = g_0(u_i), 2cosh u_i = A_i/r_i, A_i = 1+r_i^2+h_i. For equal weights and a common shift H, q_i G_i = f_0(r_i) and q_i/G_i = r_i^(2d)/f_0(r_i), where f_0(r) = sum_b C(d,2b) C(2b,b) (e+r^2)^(d-2b) r^(2b) and e = 1+H.
- For e >= 0 all coefficients in e and r^2 are positive, so f_0 is increasing; r^(-2d) f_0 contains only powers r^(-2j), j >= 0, with nonnegative coefficients, so it is nonincreasing. Hence the condition holds for EVERY H >= -1, with equality for different radii only if H = -1 and d = 1, which the note allows. Checked exactly for d <= 14; control: it fails for 98 of 1500 random pairs with -3 <= H < -1.
- A - 2r = H+(1-r)^2, so the note's remark 'More generally A_i>=2r_i suffices' means exactly that the summand is >= 0 on the circle. The note writes h_i >= 0 in its translation to distances and never mentions negative shifts, as the paper says.
- Orders used: that note takes cos k theta for 1 <= k <= m-1, m <= n points not at the centre; the note shifted-powers-rigidity-agent37 says 'Use the first D=n-1 Fourier equations'. If m < n, the order m <= n-1 is used as well; the order n serves only to exclude exponents d >= n. So for integer exponents the argument uses only the orders 1..n-1.

(b) SQUARES. Paper l. 218 says that the AFTD proof, as far as can be told, also rests on squares of the same Gegenbauer polynomials; l. 220 claims as additions only the formula for the coefficients for real lambda > 1 and the lower bound (besides derivatives, real exponents and shifts). README l. 26-28 lists the decomposition itself and credits AFTD only with the nonnegativity. My checks:
- The AFTD post of 15 December defines v_0 = 1, v_(j+1)/v_j = (k+2+2j)(m-j)/((j+1)(k+2m-2j)). These are, up to a factor, the coefficients of C_m^(k/2+1)(cos(theta/2)); exact for m <= 12 and seven values of k. So its autocorrelations are the squares of the paper, mu = (lambda+1)/2, lambda = k+1.
- Its array T_n equals lambda T_n^lambda of the paper (n <= 10), and Q_j = (j+1) T_(m-j)^(j+1) (m <= 12).
- As reported by the fetch tool, the Lean theorem op3583_trig_test is proved by op3583_planar_comparison (k = 1 or k >= 2) and op3583_autocorrelation_nonneg (a sum of two squares), with k = 0 done directly. This covers all integers that the conjecture needs.
- 'all real parameters lambda >= 1' is right for the squares (at lambda = 1 only kappa_N = (N+1)^2 is not 0) but not for the lower bound: T_N^1 vanishes at 2pi/(N+1) < pi for N >= 2, so no bound T(0)cos(theta/2)^c can hold. Proposition 5.4 needs lambda > 1.
- Signs and explicit formula of kappa_i confirmed exactly for eight lambda > 1, N <= 10. STATUS row 6 already has most of this credit; the README does not.

(c) 'A DIFFERENT PROOF'. Paper l. 71: the main steps differ from those of Khandhawit-Nikolov but 'are close to those of [AFTD]'; l. 219 says the same of Sections 4-6. The README sentence omits this. In mitigation, step 4 of its 'five lines' does credit AFTD with the same reduction.

SEVERITY: 'gap' only under the special rule for the notes (a reader is misled about what is new); by the general definition it would be minor.

NOT VERIFIED: public texts were read through the summarising fetch tool, not first-hand; the Lean code was not compiled; that something does not occur in the literature cannot be checked here.

**Fix**

Adopt P4's texts 2a, 2b and 2c unchanged; I checked them against paper l. 218, 220, 230 and 419-420, Proposition 5.4 and the sources. (2c claims slightly less than the paper: l. 419 also lists the nonnegativity of the kappa_i for the remaining real lambda, that is 1 < lambda < 2 and 2 < lambda < 3, as not found. This is harmless.)

Adopt 2d with one change of wording. 'the AFTD Lean files, which were not known when it was found' can be read as if they had not been public; they were, since 15 December. New text:
'What the paper offers is another proof (its main steps are different from those of Khandhawit and Nikolov, but close to those in the AFTD Lean files, which this project did not know when it found the proof) and some further results, listed below.'

Optional, for consistency with step 4 of 'The proof in five lines', in step 5:
'5. Those polynomials are nonnegative: they are sums of squares of Gegenbauer polynomials with explicit nonnegative coefficients (Clausen, Whipple; as far as we can tell, the AFTD Lean files use the same squares), and there is also a half-page elementary proof by an integrating factor.'

State of the newer working copy of the notes (17:59): 2a to 2d are all in place, each exactly once. Only the wording of 2d and the optional half-sentence in step 5 remain.
