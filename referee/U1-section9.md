# U1-section9

(Report returned by the reader; saved by the coordinator; only local paths were shortened. Line numbers refer to the version of the paper that was read.)

**Part:** Sections 9.1-9.4 (paper.tex lines 1304-1583: kernel, Prop. 9.2, Lemma 9.3, Cor. 9.4, Lemmas 9.5 and 9.6, Prop. 9.7, proof of Theorem 9.1, Remark 9.8), and the functions shiftkappa, shiftproducts, shiftkernel of code/check_proof.py

**Verdict:** correct after minor corrections

## Findings

1. **misprint** — paper.tex line 1502, last line of display (50) (eq:split), Step 1 of the proof of Proposition 9.7; PDF page 36

   *Problem.* The display ends with a full stop, but the sentence continues after it with 'where the last sum runs over all ordered pairs (i,j) with i\ne j.'

   *Correction.* Replace the end of line 1502, '\sigma_j\Bigl(\frac{\sigma_i}t-\lambda_i\Bigr)\Bigr] .', by '\sigma_j\Bigl(\frac{\sigma_i}t-\lambda_i\Bigr)\Bigr] ,'.

   *How verified.* Read in the TeX source and on the rendered PDF page. The formula itself is correct: derived by hand, and confirmed symbolically for J=2 and by numerical differentiation for J=2..6.

2. **suggestion** — paper.tex line 1409, proof of Lemma 9.3(ii), sentence before the display with \beta_{m+1,k}/\kappa_{m+1,k}; PDF page 34

   *Problem.* Optional. The second inequality of the display and the words 'is equivalent to' after it use that the denominator 2m+1-\mu_m\xi is positive. This is true but not stated. It is immediate: \mu_m\le2 and \xi\le m/2 give 2m+1-\mu_m\xi\ge m+1. It is not a gap.

   *Correction.* Replace 'By \eqref{eq:betarec} and the induction hypothesis' by 'As $\mu_m\le2$, we have $2m+1-\mu_m\,\xi\ge m+1>0$. So by \eqref{eq:betarec} and the induction hypothesis'.

   *How verified.* By hand; exact rational check for 1\le m<5000 at \xi=m/2, the worst case because the expression is linear in \xi.

3. **suggestion** — paper.tex line 1382, first lines of the proof of Lemma 9.3; PDF page 33

   *Problem.* Optional. '\beta_{k,k}=\kappa_{k,k}=0' is stated without restriction on k, but for k=0 formula (45) gives \kappa_{0,0}=0/0, since W_{0,0}=0. The proof uses \kappa_{k,k}=0 only for k\ge1 (for k=0 the induction in (ii) starts at m=1), so nothing depends on it.

   *Correction.* Replace 'that $\beta_{k,k}=\kappa_{k,k}=0$, and the equations' by 'that $\beta_{k,k}=0$ for $k\ge0$ and $\kappa_{k,k}=0$ for $k\ge1$, and the equations'.

   *How verified.* By hand, and with computer algebra: W=0 for m=k=0, and W=m, \kappa=0 for m=k\ge1. I checked every use of \kappa_{k,k} in the proof.

4. **suggestion** — code/check_proof.py, function shiftproducts, line 795 (docstring) and line 807 (comment)

   *Problem.* Cosmetic. The docstring says 'formula (split) for G'' and the comment says '(siglam)'. These are LaTeX label names, which a reader of the PDF cannot find; the other two functions use printed numbers.

   *Correction.* Line 795: 'formula (50) for G''. Line 807: '# (51)'.

   *How verified.* Read in the program; numbers.txt gives eq:split = 50 and eq:siglam = 51.

## What was checked

RESULT: I found no mathematical error and no gap in lines 1304-1583. The only objective defect is one punctuation mark; the other three findings are optional.

BY HAND: I derived every formula and inequality of lines 1304-1583 again.
- Introduction of Section 9, including n=2.
- Prop. 9.2(i) for even and odd n, and (ii) including H=-1, tau=0 and the symmetry; the case C_2>=2.
- (45)-(48), the Riccati equation, Step 1 with its induction start, Lemma 9.3(i) in both cases, and (ii) with all induction starts and the three equivalences.
- Cor. 9.4 (m>=6; the case C_1<=2 needs only the first bound and is covered), Lemmas 9.5 and 9.6, and Prop. 9.7 Steps 1-5 with the conclusion.
- The remark on the sign of Omega_i near x=1; (52) and the convexity argument; the case C_1>=4 with all constants; Remark 9.8 including the brackets of (43) for n<=5.

HYPOTHESES: Every later use lies in the stated range. Prop. 9.7 is used with J=2i>=2, zeta in (0,4] and m>=8; Cor. 9.4 with m>=8; Lemma 9.3(ii) on [2,4], which lies in [C_2,C_1]; Theorem 9.1 in Lemma 9.9 with n>=9. All denominators are positive where they are used.

BY COMPUTER (my own scripts s1-s15 in the folder U1; all final runs passed):
- The identities of 9.1-9.3 symbolically.
- Lemma 9.3 and Step 1 in exact arithmetic: 15180 points (m=1..26, 33, 48, all k, C from 1e-9 to 1e6, including 2 and 4), and on the whole intervals of C for m<=10 by exact root isolation, with false variants as controls. Equality in (i) occurred only for m=1, k=0, outside the lemma.
- Cor. 9.4 in 2760 cases, with a closed form for K_k. Lemma 9.5 in 160 cases and Lemma 9.6 in 16000.
- Steps 2-5 by minimisation and at extreme points (r from 1e-20 to 2, x near 0, 9/16, 1/sqrt 3 and 1). Smallest normalised values: about 0.153 in Step 4, 0.356 in Step 5.
- Prop. 9.7 by direct summation for m=8..200.
- All inequalities of 9.4 in 604 pairs and 57 further extreme cases (C_2 down to 1e-30, C_1=2, C_1=4), and a minimisation of the kernel: always positive.
- J=1: negative values for 2<=m<=7 proved with interval arithmetic at zeta=1e-3, 1e-6 and 1e-30; for m>=8 only positive values found (all m<=120 and selected m up to 6000).

PROGRAM: I read the three functions completely and ran them; all checks pass, in 1-2 s each. They test what their docstrings and Remark 10.5 say, including '(50) for J<=3' (J=2 and 3) and 'at least up to m=100'. In memory only, I changed one constant, sign or term at a time: 34 variants of formulas, constants or tested ranges in the three functions, of which 30 made a check fail. The four that did not: a larger range of xi (a true statement), lambda halved (a weaker, true statement), lambda times 1.5 in Lemma 9.6, and 1/(1.3m) for 1/m in the convexity estimate. The last two only show that those tests are not sharp at that level; lambda doubled and 1/(1.6m) are caught.

I changed no existing file; my scripts and logs are only in code/referee/U1-section9_*.

## What was not checked

- Section 9.5 and the other sections were not refereed. I read them only for definitions and for the uses of the results of 9.1-9.4. Theorem 7.1, Theorem 7.4, Prop. 3.1, Lemma 7.6 and Prop. 8.5(i) were used as stated; of Lemma 7.6 only equations (37) and (38) were tested.
- The credit to [KN] (that their Lemma 3 uses the same method) was not compared with the source.
- The agreement of the Lean statements with the paper was not checked.
- The numerical tests are evidence at the points used, not proofs. Lemma 9.3 was certified by computer on whole intervals only for m<=10; for general m I rely on the proof in the text, which I derived again by hand.
- The statement that Prop. 9.7 seems to hold for J=1 and m>=8 was tested only numerically; the paper claims no more than that.
- The negative values for J=1, 2<=m<=7 were proved at three values of zeta; that they persist for all smaller zeta rests on continuity as zeta tends to 0.
