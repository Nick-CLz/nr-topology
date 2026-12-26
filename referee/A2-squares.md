# A2-squares — referee report

> Saved by the coordinator from the structured result that this referee run returned (the run did not write the file itself).
> The text below is the referee's, unedited except for this header and the Markdown layout.

**Verdict:** correct_with_minor_fixes

## Summary

Step 3 is correct. I found no error in any formula, prefactor or sign. I re-derived every line by hand and checked it exactly against reference values built only from the definition of T_N and the Gegenbauer recurrence: the identification Q_j=(j+1)T_N, the split, both hypergeometric forms with boundary terms and base case, Clausen for even and odd i, the inversion, both balance conditions, both uses of Whipple, and kappa_i.

For the values the theorem uses (lambda=j+1>=2) no denominator vanishes. The only degenerate value with lambda>=1 is lambda=1: there the s=M term of the right-hand 4F3 in (d) is 0/0, so Whipple's theorem does not apply as usually stated, although the truncated formula in the text is true. Odd lambda>=3 is harmless.

The remaining issues are omitted steps, not errors. useful_extras gives a gap-free text for Step 3 with one formula for kappa_i that has no exceptional lambda. The hypothesis lambda>=1 is sharp: T_2 takes negative values for every 0<lambda<1.

The report file referee/A2-squares.md was NOT written: my session's system rules forbid report .md files. This result is the full report; save it under that name if a later step reads the file. The scripts are in code/referee/A2-squares_*.py.

## Issues

### 1. [minor] notes/PROOF-all-n.md, Step 3(d), lines 63-65: 'For M >= 2, Whipple's transformation with a = lambda/2+1+i, d = lambda+2i+2 gives Phi_1 = ... * Psi, Psi = sum_{s=0}^{M-2} ...'

At lambda=1 the cited transformation does not apply as usually stated. The right-hand lower parameter (3-lambda)/2-M equals 1-M, and the s=M term of the untruncated right-hand 4F3 is 0/0. Example: lambda=1, M=2, i=0 has numerator factor (2-M)_M=(0)_2=0 and denominator factor ((3-lambda)/2-M)_M=(-1)_2=0. So the truncation to s<=M-2 does not follow from the theorem there. The displayed formula is still true at lambda=1: both sides are 0 (exact check for 2<=M<=12, i<=10, and independently by Pfaff-Saalschuetz). This is the only bad case: ((3-lambda)/2-M+r)=0 with 0<=r<=M-1 forces lambda=3-2(M-r), i.e. lambda in {1,-1,-3,...}. For every lambda>1, including lambda=3,5,7,..., all denominators with s<=M are nonzero, and the terms s=M-1 and s=M vanish because (2-M)_s=0. The theorem only uses lambda=j+1>=2 (a_0=0), so it is not affected. The Proposition as stated (lambda>=1) is.

*Suggested fix.* Use the division-free form (W') given in useful_extras, which needs no exception. Alternatively, state the Proposition for lambda>1 and remark that for lambda=1 T_N is the Fejer kernel (N+1)^2 [C_N^{(1)}(cos(theta/2))/C_N^{(1)}(1)]^2. A third option is to add: 'for lambda=1 let lambda decrease to 1; both sides are continuous once the sum is truncated'.

### 2. [minor] notes/PROOF-all-n.md, Step 3(b), line 54: 'Clausen: [C_i^{(mu)}(cos phi)/C_i^{(mu)}(1)]^2 = 3F2(-i, i+2mu, mu; 2mu, mu+1/2; sin^2 phi)'

Clausen's formula squares 2F1(-i/2, i/2+mu; mu+1/2; z) with z=sin^2 phi. For odd i this series does not terminate (none of its coefficients vanishes), and it equals C_i(cos phi)/C_i(1) only for cos phi>0. The step to the displayed polynomial identity therefore needs a sentence. The identity itself is right for both parities: exact for i<=16 at 13 rational mu, and symbolic in mu for i<=9.

*Suggested fix.* Add: 'The quadratic transformation and Clausen's formula hold as power series at z=0. Both sides of the display are polynomials in z=1-x^2, so they agree for all x.' Or use the differential-equation argument in useful_extras (b), which treats both parities at once.

### 3. [minor] notes/PROOF-all-n.md, Step 3(a), lines 51-53: 'summing over k, and with p_{s+1} = (k^2-s^2) p_s, one gets for A_s = sum_k k^2 g p_s: A_{s+1} = ..., A_0 = tt(1)/(2 lambda)'

The result is right, but three things are missing. (i) Range: k runs over 1..N. For k=0, s=0 the quantity p_0(0)=(-1)!/0! is undefined, and the convention 1/(k-s)!=0 for k<s must be stated. (ii) Boundary terms: tt(N+1), read from its definition, contains (lambda)_{-1}/(-1)!, which is infinity times 0 at lambda=1, so set tt(N+1)=0. At the lower end the term vanishes for s>=1, but for s=0 it is tt(1)P_0(1)=tt(1), and this is what produces A_0. (iii) One summation does not give the recursion. It gives (lambda+s)A_s = sN(N+lambda)B_s for s>=1, with the second sum B_s=sum_k g p_s. One also needs B_{s+1}=A_s-s^2 B_s and the summed relation at s+1.

*Suggested fix.* Insert the lines of useful_extras (a), 'Second form'. With k starting at 1 for every s, the lower boundary term is G(1)(1-s)p_s(1), equal to G(1) for s=0 and 0 for s>=1, so no case distinction in the summation range is needed.

### 4. [minor] notes/PROOF-all-n.md, Step 3(c), lines 56-61: 'The coefficient of the i-th square is ... a combination of Phi_1 and Phi_2. Whipple's transformation with a = N+lambda+i, d = lambda+2i+2 gives ...'

The combination is never displayed, so a reader cannot check the prefactors and signs of kappa_i from the text. Whipple's transformation is used twice without a statement or a reference. The text also does not say that the first use is non-degenerate. I reconstructed the combination, and the final kappa_i is right: 2288 coefficients agree exactly with values obtained by back substitution.

*Suggested fix.* Display the two-term formula of useful_extras (c), state (W) with its balance condition and a reference, and add: 'all lower parameters on both sides of the first use are positive'. Cosmetic: the first bracket (lambda)_N(lambda+N)/(lambda N!) is simply q_N.

### 5. [minor] notes/PROOF-all-n.md, Step 3(b), lines 54-55: 'Inversion ... a_s t^s = sum_{i<=s} (-1)^i binom(s,i) / ((gamma+i)_i (gamma+2i+1)_{s-i}) * 3F2_i(t)'

The inversion formula is stated without proof or reference. It is correct: exact for s<=14 at 10 rational gamma, and symbolic in gamma for s<=8.

*Suggested fix.* Add the short proof in useful_extras (b): it is Newton interpolation at the distinct nodes x_i = i(i+gamma).

### 6. [minor] notes/PROOF-all-n.md, Step 3(a), line 49: 'sum g(k) e^{ik theta} = C_{2N}^{(lambda)}(cos(theta/2)) = ... * 2F1(-N, N+lambda; lambda+1/2; t)'

Only the second hypergeometric form is proved. The first, a quadratic transformation of the even Gegenbauer polynomial, is used without proof or reference. It is correct: 192 pairs (lambda,N) exactly, and symbolic in lambda for N<=13.

*Suggested fix.* Cite the expression of C_{2N}^{(lambda)}(x) as a Jacobi polynomial with parameters (lambda-1/2,-1/2) in 2x^2-1, or use the telescoping proof in useful_extras (a), 'First form'.

## Checks run

- PROVED (by hand): every displayed line of Step 3 for all N>=1, 0<=i<=N and real lambda>=1, including M=0,1,2, N=1,2, i=0, lambda=1 and odd integer lambda. The arguments that the text omits are written out in useful_extras.
- EXACT, code/referee/A2-squares_a_forms.py: Newton product and support |k|<=m-j for n<=60; Q_j=(j+1)T_N for n<=26, all j,k; the split, both hypergeometric forms and the telescoping proof with every boundary term, base case and recursion for 16 rational lambda and N<=12 (192 pairs).
- EXACT, A2-squares_b_clausen.py: Clausen identity for 117 even and 104 odd cases (i<=16), symbolic in mu for i<=9; the 2F1 and its square as power series to order 24; the third-order ODE recurrence symbolically; the inversion (1200 entries, symbolic in gamma for s<=8) and each line of its Newton-interpolation proof.
- EXACT, A2-squares_c_kappa.py: 2288 coefficients kappa_i (22 values of lambda, N<=13). Back substitution, the two-term formula and the final formula of the text all agree. Balance conditions, positivity of all lower parameters and all sign claims hold. Control: for 0<lambda<1 every kappa_i with i<=N-2 is negative.
- EXACT, A2-squares_d_whipple.py: Whipple's statement at 1500 random balanced parameter sets (n<=9), with controls that fail as they should; the division-free form at 3000 sets, 1507 of them with a vanishing denominator in the usual form; the Euler-identity proof at 400 sets; the second use for 1936 triples (lambda,M,i) with the sign of every factor; the scan for vanishing denominators (only lambda=1, s=M).
- EXACT, A2-squares_e_symbolic.py 13: all identities of (a)-(d) as rational functions of lambda for every N<=13. Also kappa_i(1+x) is a quotient of polynomials in x with nonnegative coefficients. This certifies kappa_i>=0 for all real lambda>=1 and N<=13 without using Whipple.
- EXACT, A2-squares_f_endtoend.py: for every n<=60 and every j (1829 pairs, 37760 coefficients, run in separate ranges of n), Q_j from its definition equals (j+1) sum kappa_i (square), with kappa_i from the final formula of the text and all kappa_i>=0. The three ranges covering n=42..60 took 75-88 s each when run in parallel, slightly over the one-minute guideline.
- MODULAR (strong consistency check, not a proof), A2-squares_g_modular.py: the full identity at pseudorandom (lambda,x) modulo 2^127-1 for N=1..7, 10, 25, 60, 100, 150, 200, 250, 400.
- NUMERICAL (400 digits), A2-squares_h_numeric.py: Q_j as a plain cosine sum against the sum of squares for n=2,3,4,5,30,90,150,220, selected j, 627 points; relative difference below 1.2e-396. The code is independent of the exact scripts.
- EXACT, A2-squares_i_replacement.py: every line of the replacement text in useful_extras for 16 values of lambda and N<=12 (1440 coefficients); the division-free Whipple identity symbolically in all five parameters for n<=4; the worked example.
- All nine scripts passed in one final clean run (scripts e-h with selected ranges). The failures I met along the way were bugs in my own scripts (an int/int float, a wrong assertion, j out of range) and were fixed. None came from the text. The refereed file was unchanged during my pass (md5 8459f7eb30ad4400cd7da531890b3f86).

## Not verified

- The report file referee/A2-squares.md that the task asked for was not written, because my session's system rules forbid report .md files. Its content is in this result.
- The number 'Theorem 3.3.3' in Andrews-Askey-Roy was not compared with the book (no downloads allowed). The statement itself is proved in useful_extras and checked exactly, so only the citation needs checking.
- Steps 1 and 2 of the proof, the passage to V_0 and the link to NR(n,H) are outside my part. From Step 2 I checked only the identity prod_{i<j}((m-i)^2-k^2) = j!^2 C(m-k,j) C(m+k,j) and the support |k|<=m-j.
- For N>13 the statement kappa_i>=0 for all real lambda>=1 rests on the hand proof. The machine checks there cover finitely many lambda.

## Further material returned by the referee

GAP-FREE TEXT FOR STEP 3 (what must be added for full rigour; the displays are checked exactly in A2-squares_a, _b, _d and _i)

Notation: x=cos(theta/2), t=1-x^2, lambda>=1 real, N>=1, mu=(lambda+1)/2, gamma=2mu=lambda+1, q_i=(lambda+1)_i/i!=C_i^{(mu)}(1), S_i=[C_i^{(mu)}(x)/q_i]^2, M=N-i, and 1/r!=0 for integers r<0.

(a) For |k|<=N let g(k) be as in the text, G(k)=(N+k)(N-k+lambda)g(k), and G(N+1):=0. Then G(k+1)=(N-k)(N+k+lambda)g(k) for -N<=k<=N.

Second form. For k>=1, s>=0 let p_s(k)=(k+s-1)!/(k-s)!. Then (k+1-s)p_s(k+1)=(k+s)p_s(k), p_{s+1}=(k^2-s^2)p_s, (-k)_s(k)_s=(-1)^s k p_s(k), and
  G(k)(k-s)p_s(k) - G(k+1)(k+1-s)p_s(k+1) = 2g(k)p_s(k)[(lambda+s)k^2 - sN(N+lambda)].
Sum over k=1..N. The upper boundary term is 0. The lower one is G(1)(1-s)p_s(1), which is G(1) for s=0 and 0 for s>=1. With A_s=sum_{k=1}^N k^2 g p_s and B_s=sum_{k=1}^N g p_s:
  2 lambda A_0 = G(1) = N(N+lambda)g(0) = (lambda)_N(lambda)_{N+1}/(N!(N-1)!);
  (lambda+s)A_s = sN(N+lambda)B_s for s>=1;   B_{s+1} = A_s - s^2 B_s for s>=0.
Hence N(N+lambda)B_{s+1}=(N-s)(N+lambda+s)A_s for all s>=0, so (lambda+s+1)A_{s+1}=(s+1)(N-s)(N+lambda+s)A_s. Insert this in sum|k|g e^{ik theta} = 2 sum_s (-1)^s A_s t^s/((1/2)_s s!).

First form (or cite the quadratic transformation). Let U_s(k)=(k-1/2)(k-s)(k-s+1)...(k+s-1) and pi_s(k)=prod_{r<s}(k^2-r^2), -N<=k<=N. Then
  G(k)U_s(k) - G(k+1)U_s(k+1) = 2g pi_s[(lambda+s+1/2)(k^2-s^2) - (s+1/2)(N-s)(N+lambda+s)],
and both boundary terms are 0. So E_s=sum_k g pi_s satisfies (lambda+s+1/2)E_{s+1}=(s+1/2)(N-s)(N+lambda+s)E_s, with E_0=(2lambda)_{2N}/(2N)!.

(b) Clausen, both parities at once. In z=1-x^2 on (0,1), y=C_i^{(mu)}(x)/q_i solves z(1-z)y''+[(mu+1/2)-(mu+1)z]y'+(i(i+2mu)/4)y=0. Write this as y''+Py'+Qy=0. Then w=y^2 solves w'''+3Pw''+(2P^2+P'+4Q)w'+(4PQ+2Q')w=0. For every i, w is a polynomial sum w_s z^s with w_0=1, and the equation reads
  (s+1)(s+2mu)(s+mu+1/2)w_{s+1} = (s-i)(s+i+2mu)(s+mu)w_s,
which is the claimed 3F2.

Inversion. With x_i=i(i+gamma), strictly increasing in i, (-i)_s(i+gamma)_s=(-1)^s prod_{r<s}(x_i-x_r). So S_i=sum_s [(-1)^s a_s t^s/s!] prod_{r<s}(x_i-x_r) is a Newton interpolation series, and (-1)^s a_s t^s/s! is the divided difference sum_{i<=s} S_i/prod_{r<=s, r!=i}(x_i-x_r), where the product equals (-1)^{s-i} i!(s-i)!(gamma+i)_i(gamma+2i+1)_{s-i}.

(c) Substitution gives the two-term formula missing from the text:
  kappa_i = (1/lambda) * (-1)^i(-N)_i(N+lambda)_i(lambda/2+1)_i/(i!(lambda+1+i)_i((lambda+1)/2)_i)
     * { (lambda+N)(lambda)_N(lambda+1/2)_N/(N!(1/2)_N) * (lambda+1)_i/(lambda+1/2)_i * Phi_1
         - (lambda)_N(lambda)_{N+1}/(lambda N!(N-1)!) * i!/(1/2)_i * Phi_2 }.

Whipple. (W) If a+b+c-n+1=d+e+f, then
  4F3(-n,a,b,c;d,e,f;1) = (e-a)_n(f-a)_n/((e)_n(f)_n) * 4F3(-n,a,d-b,d-c;d,a+1-n-e,a+1-n-f;1).
Division-free form, valid whenever (d)_n != 0:
(W') sum_s (-n)_s(a)_s(b)_s(c)_s/((d)_s s!) (e+s)_{n-s}(f+s)_{n-s} = sum_s (-n)_s(a)_s(d-b)_s(d-c)_s/((d)_s s!) (e-a)_{n-s}(f-a)_{n-s}.
Proof. Put g1=d, g2=1-a-n, alpha=b, beta=c, alpha'=1-e-n, beta'=1-f-n. The balance condition says (g1-alpha-beta)+(g2-alpha'-beta')=0, so Euler's transformation gives
  2F1(alpha,beta;g1;X) 2F1(alpha',beta';g2;X) = 2F1(g1-alpha,g1-beta;g1;X) 2F1(g2-alpha',g2-beta';g2;X).
The coefficient of X^n, times (g2)_n n!, is (W') for generic parameters. Both sides of (W') are polynomials in a,b,c,e once f is eliminated, so (W') holds without exception.

First use: a=N+lambda+i, b=lambda+1+i, c=lambda/2+1+i, d=lambda+2i+2, e=lambda+1/2+i, f=(lambda+1)/2+i. Then d-b=1+i, d-c=c, a+1-M-e=1/2+i, a+1-M-f=f, (e-a)_M=(-1)^M(1/2+i)_M and (f-a)_M=(-1)^M(f)_M. All lower parameters on both sides are positive, and Phi_1=(1/2+i)_M/(lambda+1/2+i)_M Phi_2.

(d) Second use, in the form (W'): a=lambda/2+1+i, b=N+lambda+i, c=lambda+1+i, with d,e,f as before. Then e-a=(lambda-1)/2, f-a=-1/2, d-b=2-M, d-c=i+1, and
  (lambda+1/2+i)_M((lambda+1)/2+i)_M Phi_1 = Psi_i :=
     sum_{s=0}^{M} (-M)_s(2-M)_s(i+1)_s(lambda/2+1+i)_s/((lambda+2i+2)_s s!) * ((lambda-1)/2)_{M-s} (-1/2)_{M-s}.
No denominator can vanish. For M>=2 the terms with s>=M-1 are 0 because of (2-M)_s. For s<=M-2 we have (-M)_s(2-M)_s>0, ((lambda-1)/2)_{M-s}>=0 with equality only for lambda=1, and (-1/2)_{M-s}<0. So Psi_i<=0, with equality iff lambda=1.

One formula for all 0<=i<=N:
  kappa_i = q_N * N!/(N-i)! * (N+lambda)_i(lambda/2+1)_i/((lambda+1+i)_i((lambda+1)/2)_N(1/2)_N) * (q_i-q_{N-1}) * Psi_i.
All factors before (q_i-q_{N-1}) are positive and q_i is strictly increasing. Hence kappa_i>=0 for i<=N-2, kappa_{N-1}=0, and kappa_N>0 (Psi_N=1). QED

FURTHER REMARKS
1. Closed form: kappa_N = ((lambda+1)_N)^2 (lambda/2)_N/(N!(1/2)_N((lambda+1)/2)_N).
2. Strictness: for lambda>1 and N>=2, T_N>=kappa_0>0, so Q_j>0 for 1<=j<=m-2. But Q_{m-1}=2m^2 n cos^2(theta/2) vanishes at theta=pi, so only Q_j>=0 can be claimed in general.
3. Sharpness: min over theta of T_2 is lambda(lambda+1)(lambda+2)(lambda-1)/(6(lambda+3)), attained at cos(theta)=-(lambda+1)/(lambda+3). It is negative for every 0<lambda<1. The hypothesis lambda>=1 enters only through ((lambda-1)/2)_{M-s}>=0.
4. Hand-checkable example, lambda=2, N=3 (n=5, j=1): 40+60cos(theta)+36cos(2theta)+14cos(3theta) = 2+(12/7)x^2+(1024/7)((7x^3-3x)/4)^2. Values at theta=0, pi/2, 2pi/3, pi are 150, 4, 6, 2 on both sides, and four values determine a cubic in cos(theta).
5. I looked for a shortcut by citation and found none. Expanding T_N in Askey-Gasper sums sum_{k<=n}P_k^{(alpha,0)} gives negative coefficients for the 12 natural choices of alpha(lambda) I tried, and squares with 7 other choices of mu fail too (exploration only: six lambda, N<=8).
