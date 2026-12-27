# T2-kernel

(Report returned by the referee; saved by the coordinator; only local paths were shortened. Line numbers refer to the version of the paper that the referee read.)

**Part:** Section 9 introduction, 9.1 and 9.2 (paper.tex lines 1312-1457): g_k, beta_k, kernel V, Proposition 9.2, deduction of Theorem 1.4 (with Remark 8.8; Remark 8.9 in lines 1302-1309 was read too), remarks on H=-1 and C>=2, kappa, (45)-(50), Lemma 9.3 (i),(ii), Corollary 9.4

**Verdict:** correct after minor corrections

## Findings

1. **unclear** — Introduction of Section 9, line 1316: "For $n\le8$ both theorems follow from Proposition 8.5(i), see Remark 8.8." The same short form is in Remark 9.8, line 1639.

   *Problem.* The announcement is not literally true; the deduction in line 1344 is correct. (a) Proposition 8.5(i) assumes g_k(0)>0. For H=-1 the polynomials are G_k(t)=sum_l gamma_{k,l} t^{m-k-l}, so G_k(0)=0 for every k<m and the statement does not apply. What is used is its proof, which allows g_k(0)=0, as Remark 8.8 says correctly. (b) The assertions for H<-1 (the 'only if' of Theorem 1.4 and part (ii) of Theorem 1.5) do not follow from it for any n. They come from Proposition 9.2(i). Theorem 1.5(i) also needs the argument of Section 9.5.

   *Correction.* For example: "For $n\le8$ the solutions for $H\ge-1$ are determined by the proof of Proposition 8.5(i), see Remark 8.8, and Theorem 9.1 is not needed." In Remark 9.8: "since for $n\le8$ and $H\ge-1$ the solutions are determined by the proof of Proposition 8.5(i) (Remark 8.8)".

   *How verified.* By hand. G_k(0)=0 for all k<m at H=-1, with G_k nonzero and of degree <= m-k, was also confirmed symbolically for 2<=m<=9 (s11_final.py).

2. **unclear** — Proof of Proposition 9.2(i), lines 1347-1348: "If $n$ is odd, then $n-1$ is even, and the sum does not change if we replace a vertex $x_1$ of a regular $n$-gon of radius $R$ by $-x_1$."

   *Problem.* The text does not say that the sum is constant for the regular n-gon itself at this H<-1. That is the fact needed. It is proved only later, in part (ii), under the heading H>=-1, although the argument there is valid for every real H.

   *Correction.* Insert before it: "For a regular $n$-gon the sum is constant for every real $H$, because as a function of $\vartheta=\arg z$ it is a trigonometric polynomial of degree at most $n-1$ with period $2\pi/n$."

   *How verified.* By hand. The constructed points for n=3,...,11 and random H<-1 give a sum constant to about 1e-34 in 40-digit arithmetic, and none of them is a regular n-gon (s5_prop92.py).

3. **suggestion** — Lemma 9.3(i), upper bound for even m-k, line 1417: "and $\lim_{C\to0}f\le0$"

   *Problem.* The existence and sign of this limit are stated without a reason, unlike the other three cases where the limit is computed. The claim is true.

   *Correction.* Write "and $f=g'-\frac43\kappa g/C\to-\frac23\sqrt\Delta\,g(0)<0$ as $C\to0$, because $\kappa/C\to\frac12\sqrt\Delta$".

   *How verified.* By hand: kappa/C = Delta/(mC+sqrt(k^2C^2+4 Delta)). Numerically f(1e-12) divided by this limit is 1 to 11 digits for five pairs (m,k).

4. **suggestion** — Lemma 9.3(i), lines 1413 and 1417: "this defines an interval $(0,c^*)$ with $c^*\le2$" and "If $c^*<2$, then ..."

   *Problem.* This is correct, but the case c*=2 never occurs under the hypotheses. For even m-k>0 we have kappa(2)=Delta/(2m)>=2-2/m>1.

   *Correction.* "We have $\kappa\le1$ exactly for $C\le c^*:=2(\Delta-2m+1)^{-1/2}$, and $c^*\le2(2m-3)^{-1/2}<2$." Then drop "If $c^*<2$".

   *How verified.* By hand: kappa=1 in (46) means rho+2m=Delta, that is 4/C^2=Delta-2m+1, and Delta>=4m-4. Checked numerically for five pairs (m,k).

5. **suggestion** — Lemma 9.3, line 1378: "Let $m\ge4$" (also Remark 9.8, "Lemma 9.3 holds for $m\ge4$")

   *Problem.* Nothing is wrong, but the hypothesis is stronger than necessary, while Section 9 assumes n>=3. The lemma as stated is true for all m>=2. For m=2, k=0, C=2 the upper bound in (i) is an equality, beta-kappa=1/3. For m=1 part (i) is true and part (ii) is false, because 1+1/(2m-3)=0. In the proof m>=4 is used only for (4/9)(2m-7)>0.

   *Correction.* Optional. Use the identity T=m-kappa-k^2/W, hence T<=m-kappa. For kappa<=1 this gives R(4kappa/3) >= (4/9)[(4m-7)-(2m-3)kappa] >= (8/9)(m-2) >= 0. Together with the shorter induction described under simplifications this proves the lemma for all m>=2.

   *How verified.* The identity was checked by hand and with sympy. The lemma for m=2,3 was certified in exact integer arithmetic (s2_exact_lemma.py, s10_simplify.py).

## What was checked

Result: I found no mathematical error and no gap in this part. The findings concern wording and optional shortening. My scripts are in code/referee/T2-kernel_* (s1 to s11). I did not look at the authors' programs, the Lean files or earlier reports.

1. Introduction of Section 9 (by hand). The n=2 formula, the translation of the condition to ||x_j|-1|>=sqrt(-H), and the use of Theorems 1.3(iii) and 7.4 are correct, apart from the sentence in finding 1.

2. Section 9.1.
- The gamma-formula equals the coefficient of w^k in (C+w+1/w)^m, and the ODE (37) and recursion (38) hold: symbolically for m<=10.
- 0<=beta_k<=m-k, beta_m=0 and beta_0<m: by hand.
- g_k(2cosh y)=h_k(y): by hand, and numerically to 1e-36.

3. Proposition 9.2(i). Both parities were re-derived by hand, including why the new points are not a regular n-gon, and tested for n=3..11.

4. Proposition 9.2(ii).
- The Fourier coefficients (-1)^k sum f_k(r_j)e^{ik theta_j} were derived by hand and tested for random H in (-3,2), including points x_j=0.
- f_k/w=g_k(C(r)) was checked symbolically for m<=8, and |dlogC/dlogr|<=1 for H>=-1 by hand.
- The case tau=0, the symmetry in r and s, the identity V=[cosh ml-cosh m tau]+calV (400 random tests, error 3e-40) and all hypotheses of Proposition 3.1 are correct. For H<-1 the inequality tau<=l really fails.
- The remark on H=-1 (C(r)=r, l=tau) is correct. The remark on C_2>=2 is correct: calV >= cosh(m tau)-cosh L_0+F_n > 0.

5. Theorem 1.4.
- The logic is complete: H<-1 by (i), H>=-1 by (ii) with Theorem 9.1 for n>=9, and Remark 8.8 for n<=8.
- For n<=8 I recomputed all numbers in the proof of Proposition 8.5(i) exactly (6-10/n, the q_k, 1351, 1717, 1179, -280.5, 30103.5 and the discriminant). I also checked that this proof covers H=-1.
- A direct search (40 random starts per case, n=3..9; for the larger n many starts did not converge) found only regular n-gons for H=-1, -0.97 and -0.5. For H=-1.3 it found irregular solutions, except for n=8 where no start converged.
- Remark 8.9 (n=3) was checked by hand and numerically.

6. (45)-(49) and the Riccati equation. All identities were verified by hand and with sympy, as were kappa<=m/2, kappa<=(1/2)sqrt(Delta)C, 0<kappa-dot<=kappa and the bounds on T.

7. Comparison principle. Re-derived with a maximal-interval argument. It needs rho>0, b>=0 and the limit at the left end point, and all of these are present in every use.

8. Lemma 9.3(i).
- Both odd cases and the lower and upper even cases were checked line by line, including the limits at C->0 (g'(0), 0, 0, -(2/3)sqrt(Delta)g(0)), the passage at c*, k=m, k=m-1, k=0, and C=2 by continuity.
- The signs of all four barrier expressions were also tested on a grid for m<=120 and all k.

9. Lemma 9.3(ii). The monotonicity in m, the positivity of the denominators, the reduction to (5m-3)xi/(m(2m-3))<=2 and the six initial inequalities were re-derived by hand and symbolically.

10. Independent test of Lemma 9.3.
- Each inequality was rewritten as a polynomial inequality in C^2 and certified in exact integer arithmetic (Bernstein coefficients). This covers all k with 1<=m<=56 for (i) and 2<=m<=56 for (ii). False constants were rejected in control runs.
- High-precision extremal values were computed for all k and 1<=m<=40, and for m=60, 80, 100. For 4<=m<=40 and even m-k, beta-kappa lies between -0.2708 and 0.2858.
- For odd m-k, beta-kappa lies strictly between 0 and 1 and tends to 1 as C->0.
- On [2,4] the maximum of (beta/kappa-1)(2m-3) rises from 0.815 (m=4) to 0.981 (m=40).
- The lemma does not fail for m=2,3. For m=1 only part (ii) fails.

11. Corollary 9.4. Checked by hand, including the concavity argument and 243/32<8, and numerically. The bound with 3/5 stays true up to C about 4.55. Its later use in (55) is consistent.

12. Extra search for a counterexample to calV>0. On a grid with 1e-4<=C<=30 for 3<=n<=20 and n=24, 30, 40 none was found; calV stayed positive also for n=6, 7, 8.

## What was not checked

I used the following as given: Theorem 7.1, Theorem 7.4, Theorem 1.3(iii), and Lemmas 8.6 and 8.7 (only their use for n<=8 was checked). I read the proofs of Proposition 3.1 and Lemma 7.6 and saw no problem, but did not referee them in detail.

I did not referee the proof of Theorem 9.1 (Sections 9.3 and 9.4) or Section 9.5. The positivity of calV was only searched numerically on a grid, which is not a proof. The credits and the literature were not checked.

Outside my part: line 1773 still contains the literal placeholder "@@REFEREES@@".

## Possible simplifications

All optional; each step was verified by hand and with sympy or exact arithmetic (s10_simplify.py).

(A) In (47) use the closed form (1+rho)kappa-rho*kappa-dot = T = m(1+rho)kappa/W = m-kappa-k^2/W. Then 0<T<=m-kappa. Since kappa+k^2/W >= (Delta+k^2)/(m+W) = m^2/(m+W), also T <= mW/(m+W) <= (m+W)/4.
- Odd case: R(kappa+1) = -T+2rho*kappa+2m-1 >= m-1+kappa > 0.
- Even case, kappa<=1: R(4kappa/3) >= (4/9)[(4m-7)-(2m-3)kappa] >= (8/9)(m-2) >= 0.
- Even case, kappa>=1, with rho*kappa=W-m: R(kappa+1/3) >= -(m+W)/4+(4/9)(W-m)+(2m-1)/3 = (7W-m)/36-1/3 >= m/6-1/3 > 0 for m>=3. The auxiliary quantity alpha is no longer needed. For m=2 we have kappa<1 on (0,2), so this case does not occur.

This proves (i) for all m>=2.

(B) In (ii) the initial values at m=3 can be avoided, that is, the display with three double inequalities and the six polynomial inequalities. Replace the factor (2m-2)/(2m-3) by r_1=2 for m=1 and r_2=3/2 for m=2, and keep it for m>=3.
- Start at m=k for k>=1, where both functions vanish, and at m=1 for k=0, where beta_{1,0}=1 and kappa_{1,0}=C/(C+2) lies in [1/2,1).
- The step for the lower bound is unchanged for all m>=1.
- The step for the upper bound, with 0<=xi<=m/2: for m=1, (4-2xi)/(3-2xi)<=3/2 because xi<=1/2; for m=2, (6-(3/2)xi)/(5-(3/2)xi)<=4/3 because xi<=1; for m>=3 as in the paper.
- For m=2 the factor 3/2 is smaller than the stated factor 1+1/(2m-3)=2.

With (A) and (B) Lemma 9.3 holds as stated for all m>=2, that is, for all n>=3, which is the general assumption of Section 9.
