# T1-short

(Report returned by the referee; saved by the coordinator; only local paths were shortened. Line numbers refer to the version of the paper that the referee read.)

**Part:** Section 7.1 "A shorter proof of Theorem 7.1" (label sec:short, paper.tex lines 824-917): the cone K_m and (eq:cone), Lemma 7.5, the sentence after it, Lemma 7.6, the second proof of Theorem 7.1 for p=m, the dependency statement (line 909), Remark 7.7; and the sentences on this proof in Section 1.4 (line 219) and at the end of Section 1.3 (line 208).

**Verdict:** correct after minor corrections

## Findings

1. **overclaim** — Line 876, after Lemma 7.5: "So part (iv) contains this theorem"

   *Problem.* Lemma 7.5(iv) gives only the weak inequality >= 0. Theorem 1.2 has a second assertion: strict inequality for all theta if (-1)^m phi^(m) > 0 on (0,m^2). That assertion is not contained in (iv) as stated; for example phi=1 is in K_m and its sum, the Fejer kernel, has zeros. (The claim "it gives a third proof of Proposition 4.1" is right, because that proposition is a weak inequality and Q_j = q/j!^2.)

   *Correction.* Replace by: "So part (iv) contains the first assertion of this theorem. If (-1)^m phi^(m) > 0, then a_m = (-1)^m phi^(m)(xi)/m! > 0, and (iv) applied to phi - a_m P_{m,m} gives the second one, because P_{m,m}(0)=m!^2 and P_{m,m}(k)=0 for 1<=k<=m, so that the term a_m P_{m,m} contributes the positive constant m!^2 a_m."

   *How verified.* By hand: phi - a_m P_{m,m} has the coordinates a_0,...,a_{m-1},0 >= 0, so it is in K_m, and c_0=1. Exact check of P_{m,m}(0)=m!^2 and P_{m,m}(k)=0 for m<=40. Numerical check of sum >= m!^2 a_m for phi=(m^2-nu)^m, m<=8. The formal proof also proves this lower-bound form (newton_cosPoly_ge in lean/NRConjecture/Kernel.lean).

2. **unclear** — Line 909: "the first statement of Theorem 1.1 depends only on Sections 2 and 3, the present subsection, and the last part of the proof of Theorem 7.4"

   *Problem.* Read literally, this is not accurate. (a) The proof of Lemma 2.1 in Section 2 takes the positivity of h_k on (0,infinity) for p>=1 from Lemma 6.1 in Section 6, so Section 2 is not independent of Section 6. (b) The whole proof of Theorem 7.4 is used, not only its last part: its first sentence gives the direction "regular n-gon implies constant", its middle part applies Lemma 2.2 and Proposition 3.1, and its end uses Lemma 2.3. (c) The first two sentences of the proof of Theorem 1.1 are also used (trigonometric polynomial of degree at most m).

   *Correction.* For example: "With this proof the first statement of Theorem 1.1 depends only on Sections 2 and 3, the present subsection and the short proofs of Theorems 7.4 and 1.1. Section 6, to which the proof of Lemma 2.1 refers for the positivity of h_k, is not needed: for p=m this is clear from the finite sum given after that lemma (or from h_k(y)=g_{m,k}(2cosh y))."

   *How verified.* Traced every reference used for p=m, H>=0: proof of Theorem 1.1 -> Theorem 7.4 -> Lemma 2.1 (f_k>0), Lemma 2.2, Lemma 2.3, Proposition 3.1, Theorem 7.1 with p=m. Lemma 2.1 cites Lemma 6.1 (line 262). Line 267 gives h_k for p=m as a finite sum of positive terms. Lemmas 2.2, 2.3 and Proposition 3.1 do not refer to Sections 4-6.

3. **unclear** — Line 901, heading "Second proof of Theorem 7.1 for p=m"

   *Problem.* Remark 7.3 (line 780) already has the title "A second proof of Theorem 7.1" and gives a different argument (Lemma 7.2, a Stieltjes-type representation). So the paper has two different "second proofs" of the same theorem.

   *Correction.* Rename this one, for example "Shorter proof of Theorem 7.1 for p=m" or "Third proof of Theorem 7.1 for p=m".

   *How verified.* Text search in paper.tex.

4. **unclear** — Abstract, line 41: "one family of trigonometric polynomials, for which we give two proofs" (compare line 367, "Two proofs are given in Section 5")

   *Problem.* This does not agree with line 876, where Lemma 7.5(iv) "gives a third proof of Proposition 4.1". The paper now contains three proofs, and the shortest one is not mentioned in the abstract or next to Proposition 4.1.

   *Correction.* Abstract: "for which we give three proofs: a decomposition into squares ..., an elementary argument which yields a lower bound, and a short argument at the minimum". Line 367: add "and a third, short one in Section 7.1".

   *How verified.* Text search. The three proofs are Theorem 5.1, Proposition 5.4 and Lemma 7.5(iv).

5. **unclear** — Proof of Lemma 7.5(iii), line 853, together with line 847

   *Problem.* The letter a has two meanings. The proof starts with "let phi be as in (eq:cone)", which fixes a = phi(m) >= 0, but in "Let psi = 1/(a - b phi)" the letter a is the arbitrary real number of statement (iii). A reader who keeps the first meaning gets a wrong formula.

   *Correction.* Write (iii) with other letters, for example "If A in R, B >= 0 and A - B phi > 0, then 1/(A - B phi) in K_m". Alternatively use the geometric-series proof given under simplifications, which avoids the clash.

   *How verified.* Re-derived: psi(k)-psi(m) = b(phi(k)-phi(m))psi(k)psi(m) holds with the a of the statement, and phi(k)-phi(m) = (m^2-k^2)phi_1(k).

6. **suggestion** — Proof of Lemma 7.5(iv), line 855: "(iv) Let m >= 1."

   *Problem.* The lemma is stated for K_m with m >= 0. The case m=0 of (iv) is not mentioned; the remark "for m=0 they are trivial" refers only to (i)-(iii).

   *Correction.* "(iv) For m=0 the sum is phi(0) >= 0. Let m >= 1."

   *How verified.* By hand.

7. **suggestion** — Line 831: "For m >= 1 the function phi belongs to K_m if and only if (eq:cone)"

   *Problem.* The equivalence on which the whole induction rests is stated without a reason. It is correct.

   *Correction.* Add: "because P_{m,0}=1 and P_{m,j}(k)=(m^2-k^2)P_{m-1,j-1}(k) for 1<=j<=m and k<=m-1; the value phi_1(m) is arbitrary".

   *How verified.* By hand (index shift). Exact test for m<=12: the coordinates of phi_1 with respect to P_{m-1,i} are a_1,...,a_m.

8. **suggestion** — Proof of Lemma 7.6, line 891

   *Problem.* Two trivial points are not said. (1) g_{m,k}(C)>0 for C>0, which is needed for the definition of beta_{m,k}, for the division by (m+1)C g_{m,k} and for "in particular the denominator is positive". (2) The coefficient equation is checked only for j=m-2l-k with 0<=l<=(m-k)/2.

   *Correction.* After the formula for g_{m,k} add "in particular g_{m,k}(C)>0 for C>0"; and after the check "for all other j>=0 both sides are 0".

   *How verified.* By hand: gamma_l>0 and l=0 always occurs; for the other j>=0 both q_j and q_{j+2} vanish. Exact check for m<=30.

9. **suggestion** — Section 1.4, line 219: "an identity at the minimum of Q_j"

   *Problem.* The identity (eq:minimum) holds for all theta; only its use is at the minimum. The rest of the sentence is consistent with Section 7.1: divided differences are used throughout, and the two other ingredients differ from what the two preceding paragraphs describe.

   *Correction.* "and an identity for Q_j that is evaluated at the minimum".

   *How verified.* Identity derived by hand for all theta. The comparison with [AFTD] and [KN] was made only against their description in the paper, not against the sources.

10. **suggestion** — Section 1.3, line 208: "a shorter proof of Theorem 1.1, which avoids Theorem 1.2"

   *Problem.* This sounds inconsistent with line 876, where Lemma 7.5(iv), the core of the shorter proof, is said to contain Theorem 1.2. The shorter proof avoids the version with derivatives; it proves and uses the discrete version.

   *Correction.* "a shorter proof of Theorem 1.1, in which Theorem 1.2 is replaced by a discrete form with a short direct proof (Section 7.1)".

   *How verified.* Comparison of the two passages.

## What was checked

All mathematical statements of the subsection are correct; the findings concern one overclaim, one inaccurate dependency statement, naming and small omissions. My scripts s1-s11 are in code/referee/T1-short_*.

1. Cone K_m. By hand: a_j = (-1)^j times the divided difference at m^2,...,(m-j)^2; uniqueness of the a_j by triangularity; equivalence (eq:cone) by P_{m,j}(k)=(m^2-k^2)P_{m-1,j-1}(k). Exact arithmetic for m<=12 with arbitrary rational functions.

2. Lemma 7.5(i)-(iii). Re-derived line by line, including the order of the induction ((i) for m uses (i) for m-1; (ii) for m uses (i) for m and (ii) for m-1; (iii) for m uses (i) for m and (ii),(iii) for m-1), the case m=1, and b=0. Exact tests: (i) on all extreme rays for m<=40; (ii) on all products of two extreme rays for m<=16; (iii) in 4992 cases for m<=12, including a-b*phi close to 0 and b=0.

3. Lemma 7.5(iv).
- (eq:minimum) derived by hand by comparing Fourier coefficients for all k (1<=k<=m, k=m+1, k>=m+2, and the constant term by theta=0). It holds for any D.
- The ratios q_{k+1}/q_k and q_{k+2}/q_{k+1}, D=(k+l)(j+k+l+2), and the formula for b_k with R: by hand and symbolically (sympy).
- Exact integer check of the identity, the ratios, the formula for b_k and b_k>=0 for all 1<=m<=60, 0<=j<=m, 0<=k<=m (75640 triples), including k>m-j, k=m, k=m-1, j=0, j=m, k=0. In the regular range b_k=0 exactly when jk=0.
- The conclusion at the minimum is correct: D>0 for j<m, q'=0 at the minimum, and q(theta)>0 if cos(theta)=1.

4. Sentence after the lemma. P_{m,j}=j!^2 binom(m-k,j) binom(m+k,j) checked exactly for m<=40. The mean value theorem (and continuity for j=0) gives membership in K_m. So (iv) covers the weak inequality of Theorem 1.2 and Proposition 4.1, but not the strict inequality; see the first finding.

5. Lemma 7.6. The multinomial formula, the coefficient equation, (eq:odeC), g'_{m+1,k}=(m+1)g_{m,k}, (eq:recursion), beta_{m+1,m+1}=0 and positivity of the denominator: derived by hand, and checked exactly for m<=30 at 12 rational values of C from 1/100 to 10^6 (expansion of (C+w+1/w)^m from scratch). Membership in K_m for C>=2, including C=2, checked exactly for m<=29. The induction uses 7.5(iii) with a=2m+1, b=1-4/C^2>=0, which is correct.

6. Second proof of Theorem 7.1. h_k(y)=g_{m,k}(2cosh y) by hand (substitution psi -> psi+pi) and by numerical integration. L_k as an integral of cone elements, and cosh L_k - 1 as a limit in a closed cone, are correct; y_2=0 (C_2=2) is included. Exact check that cosh L - 1 lies in K_m for m<=25 and six pairs (C_1,C_2); final sums nonnegative on fine grids.

7. Dependency statement (line 909): traced reference by reference; see the second finding.

8. Remark 7.7. The Wronskian derivative, its limit 0 (k+lambda>0, also for k=0), the difference formula, b(y;k^2)>=0 from lambda=p, the base case j=0, the induction up to j=m<=p, convergence of the improper integral and continuity at y_2=0 were all re-derived by hand. Formula confirmed numerically (relative error below 1e-22) for p=1, 3, 3.7, 7.25, with k=0, real lambda and lambda=p. Membership of b(y;k^2) in K_m for m<=12, six values of p per m (including p=m and p=m+1e-6) and y from 0.001 to 5. The final inequality for m<=9 and real p>=m, including y_2=0. For p<m the membership fails, so the tests can detect errors.

9. Sections 1.3 and 1.4: consistent with Section 7.1 apart from the wording points listed. After finishing I compared with the authors' program and the Lean files: Remark 10.5 (m<=30; m<=26 and five values of C) describes the program correctly, and Cone.lean and Kernel.lean follow the same argument with the same polynomial R.

## What was not checked

- The contents of [AFTD], [KN] and the other cited texts (no network access). The statements \"as in [AFTD]\", \"even closer to [AFTD]\" and \"different from those described above\" were compared only with the paper's own description and with local notes. The bibliography comment mentions a lemma op3583_newton_cosh of [AFTD]; if it states that cosh preserves nonnegative Newton coefficients, Section 1.4 could say that this step of the shorter proof is also there. I could not verify this.
- The proofs of Lemma 6.1, (eq:psiinf) and Proposition 6.2 were read and tested numerically where Remark 7.7 uses them, but not refereed.
- Sections 2, 3 and the proofs of Theorems 7.4 and 1.1 were read only to trace dependencies.
- The Lean files were read in part but not compiled; the paper was not typeset.

## Possible simplifications

All of the following were verified; the first two shorten the text noticeably.

(1) The polynomial R factors into two evidently nonnegative products: R = (j+1)(k+1)(k+2)(2k+1) + l(k+l)(l+j). Verified by hand and symbolically.

(2) The auxiliary variable l is not needed. For 0<=k<m
 q_{k+1} = (m-j-k)(m+k+1) / ((m+1-k)(m-j+k+1)) * q_k,
 q_{k+2} = (m-j-k-1)(m+k+2) / ((m-k)(m-j+k+2)) * q_{k+1},
 b_k = 2jk [ (j+1)(k+1)(k+2)(2k+1) + (m-j)(m-k)(m-j-k) ] q_k / ( (m-k)(m+1-k)(m-j+k+1)(m-j+k+2) ).
These hold for all 0<=k<m, also for k>m-j, where both sides are 0. For k=m one has b_m=(D-jm)q_m, which is D if j=0 and 0 if j>=1. So the only special case is k=m, and b_k>=0 is visible because q_k=0 for k>m-j. Verified symbolically and exactly for all m<=60 (73810 triples).

(3) Part (iii) follows from (i) and (ii) without a separate induction. The functions P_{m,j} are nonnegative on {0,...,m}, so phi>=0 and a>b*phi>=0; hence 1/(a-b*phi) = sum_{i>=0} b^i phi^i / a^{i+1} converges at every k, its partial sums are in K_m by (i) and (ii), and K_m is closed. This is the argument already used for cosh L_k - 1 and for the exponential in Remark 7.7. The induction is then needed only for (i) and (ii), and the double use of the letter a disappears.

(4) Optional remark: the hypothesis C>=2 in Lemma 7.6 is sharp for m=2. There a_0=0, a_1=1/3 and a_2=(C^2-4)/(6(C^2+2)), which is negative for 0<C<2. This explains in one line why the argument breaks down for the shifts of Section 9.

(5) Optional: Lemma 7.5(iv) with the mean value theorem for divided differences and the supplement on strictness proves Theorem 1.2 completely in less than a page, so Section 5 is needed only for its additional results (explicit squares and the lower bound). The introduction could say so.

I also tried adding a multiple of (1-cos theta) q''(theta), which has a sign at the minimum, to the identity (eq:minimum). It did not give simpler coefficients.
