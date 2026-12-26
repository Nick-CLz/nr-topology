# A4-blind-monotone — referee report

> Saved by the coordinator from the structured result that this referee run returned (the run did not write the file itself).
> The text below is the referee's, unedited except for this header and the Markdown layout.

**Verdict:** correct

## Summary

(**) is TRUE and PROVED, strictly for 1<=j<=m (j=0 gives exactly 0). For every real k>=0 the solution smallest at infinity has a closed form H(y,k)=sinh^m(y) e^{-ky} p(coth y-1,k), where p has positive coefficients. So existence, positivity, the limits y->infinity and y->0, and continuity at nu=0 are immediate, and h_k=c_k H(.,k). Put w=H/sinh^m, M=(log w)'. Differentiating M'+M^2=nu+m(m+1)/sinh^2 y j times in nu gives (-1)^j d^jM/dnu^j>0 for all j>=1 by a short induction. Integrating over y gives the same signs for L(nu), where L(k^2)=L_k. h_m=1 gives L(m^2)=0, so L>0 on [0,m^2). Faa di Bruno then gives the signs for cosh L-1, and the mean value theorem for divided differences needs only continuity at nu=0. A second, independent proof gives an explicit positive integral for (-1)^j L[x_0,...,x_j].
Tests: 30,107 triples (m<=40, y1, y2) with rational e^y, 670,472 signs certified in integer arithmetic, all positive. Three wrong variants are rejected by the same code.
REPORT FILE NOT WRITTEN: my session instructions forbid creating report .md files, so referee/A4-blind-monotone.md does not exist. The full report is in useful_extras, ready to be saved there.

## Issues

### 1. [minor] Task text, suggested route: "show that nu -> d/dy log h is (after a sign) a Bernstein function of nu"

This does not affect (**). Taken literally the phrase is false: a Bernstein function must be >= 0, but -d/dy log h is negative for nu < m^2. Example m=1, nu=0: h_0 = 2 cosh y, so -h_0'/h_0 = -tanh y < 0. What is true is (-1)^j d^j/dnu^j (d/dy log h) > 0 for j >= 1, i.e. -d/dy log h is Bernstein only up to an additive constant. The sign for j=0 (L >= 0) is a separate input and the step from L to cosh L - 1 needs it: it comes from h_m = 1 and holds only on [0,m^2]. Beyond m^2 the claim fails. Exact example: m=1, e^{y1}=2, y2=0, nodes 4 and 1: phi(1)=0, phi(4)=25/352, so -phi[4,1] = -25/1056 < 0.

*Suggested fix.* State the lemma as "(-1)^j d^j/dnu^j (d/dy log h) > 0 for all j >= 1, nu > 0", then derive L > 0 on [0,m^2) from L(m^2)=0 and L' < 0, and keep all nodes in [0,m^2].

### 2. [minor] Task text, numerical advice: "First test (**) numerically with at least 300 digits for m up to 40 ... including y_2=0, tiny D"

300 digits are not enough in the corner y2=0, y1 small, because there phi[nu_0,...,nu_j] = O(y1^(2j)). For m=40, y2=0 a 300-digit floating-point test shows false negative signs: 2 at y1=1e-4 (first j=36), 5 at y1=1e-5 (first j=30), 10 at y1=1e-8 (first j=21). They all disappear at 900 digits. Digits lost to cancellation (exact measurement): 254 at D=1e-3, 330 at 1e-4, 406 at 1e-5, 634 at 1e-8, 4586 at 1e-60. A "counterexample" found there with 300 digits would be rounding noise.

*Suggested fix.* Take e^{y1}, e^{y2} rational. Then cosh(L_k)-1 = (r-1)^2/(2r) is an exact rational and every sign can be certified in integer arithmetic (script A4-blind-monotone_exact_signs.py), or raise the precision until the sign is certified.

## Checks run

- PROVED by hand: the whole chain, i.e. closed form, ODE, identification with h_k (including k=0), limits at y->infinity and y->0, key lemma for all j, sign of L, cosh step, divided differences with end point nu=0. Second proof of the key lemma also derived by hand.
- EXACT (integer arithmetic, certified signs), A4-blind-monotone_exact_signs.py: grid 1,800 + tiny D 1,200 + large D 1,000 + random 26,107 = 30,107 triples (m,y1,y2), m=1..40, including y2=0, D down to 1e-60 and D up to about 230. 670,472 signs with j>=1, all certified strictly positive, 0 negative, 0 undecided; j=0 is exactly 0 every time.
- EXACT, negative controls in the same script: using variable k instead of k^2 gives 412 of 1,045 certified negative signs; replacing cosh L - 1 by 1 - sech L gives 288 of 627; changing one single value by a relative 1e-10 is detected in 79 of 80 cases at m=40.
- EXACT, A4-blind-monotone_identities.py: recursion and ODE for p, p(0,k), leading coefficient (2m-1)!!, positivity of all coefficients, ODE for h_k from its definition, h_k = binom(2m,m+k)/(2m-1)!! * H(y,k), h_m=1, for all m<=40 and all 0<=k<=m. Riccati equation and integrated equations for M_1, M_2 (m<=4) and M_3 (m<=3) as rational function identities.
- EXACT, same script: for (m,j) with m=1,j<=8; m=2,j<=6; m=3,j<=4; m=4,j<=3; m=5,j<=2 the numerator of (-1)^j M_j has only non-negative coefficients in (t,k), an independent confirmation of the key lemma in these cases.
- NUMERICAL (500 and 800 digits), A4-blind-monotone_highprec.py taylor: 264 random (m,y,nu), m<=40, derivative orders 1..40, 10,560 signs, 0 violations.
- NUMERICAL (1600 digits), highprec nodes: 592 random sets of REAL nodes in [0,m^2], up to 31 nodes, for both L and cosh L - 1, 19,078 signs, 0 violations.
- NUMERICAL (600 digits), highprec definition: (**) straight from the definition of h_k with irrational y, 538 pairs, 6,590 signs, 0 violations.
- NUMERICAL (40 digits), highprec integral: M_1, M_2, M_3 against the integrals over (y,infinity) used in the proof, 6 cases, worst relative error 1.8e-33; boundary terms w^2 M_j seen to vanish.
- NUMERICAL (400 digits), highprec ends: L(m^2)=0 and L(k^2)=L_k to 1e-398, limit y2->0, behaviour at nu=0.
- EXACT + NUMERICAL, A4-blind-monotone_second_proof.py: identity (I) exact for m<=40; formula (II) for 19 divided differences of M, worst relative error 5e-30; formula (III) for 6 divided differences of L_k from the definition, worst relative error 6e-20; a deliberately wrong density gives relative error 0.75.
- All four scripts are in code/referee/ and each part runs in under about one minute. No existing file was changed, no git command was used, and the folders notes, paper, code/discovery and referee were not opened.

## Not verified

- The report file referee/A4-blind-monotone.md was not written (see summary); its full text is in useful_extras.
- How (**) is used elsewhere in the project, and whether the project's own proof of it is correct: I worked blind and did not read it. F_n and V_0 from the notation were not needed and not examined.
- Non-integer m was not treated; the proof is written for integers m>=1.
- The literature references at the end of useful_extras are from memory and were not looked up. Neither proof depends on them.

## Further material returned by the referee

# A4-blind-monotone: proof of (**)

**Result.** (**) is true, with strict inequality for 1<=j<=m and value exactly 0 for j=0.

**Theorem.** Let m>=1 be an integer and y1>y2>=0. There is a function L, continuous on [0,oo) and C^oo on (0,oo), with L(k^2)=L_k for k=0,...,m, L(m^2)=0, and (-1)^j L^(j)(nu)>0 for all j>=1, nu>0. Hence for phi=cosh L-1 and any distinct REAL nodes x_0,...,x_j in [0,m^2], j>=1: (-1)^j phi[x_0,...,x_j]>0. The choice x_i=nu_i is (**).

## Step 1. Closed form: existence and positivity
For real k>=0, t>=0 put
  p(t,k)=sum_{i=0}^m A_i(k) t^i,  A_i(k)=(m+i)!/(2^i i!(m-i)!) * prod_{s=i+1}^m (k+s).
All A_i(k)>0, so p>0 on [0,oo)^2. Also p(0,k)=prod_{s=1}^m(k+s), and A_m=(2m-1)!! does not depend on k. The ratio of consecutive coefficients gives, with A_{m+1}=0,
  2(i+1)(k+i+1)A_{i+1}=(m-i)(m+i+1)A_i=[m(m+1)-i(i+1)]A_i,
which is the coefficient of t^i in
  (1) t(t+2)p_tt+(2t+2+2k)p_t=m(m+1)p.
For y>0 let t=coth y-1 and T=t(t+2)=coth^2 y-1=1/sinh^2 y, so dt/dy=-T. Put w(y,k)=e^{-ky}p(t,k)>0. Then w'=e^{-ky}(-kp-Tp_t) and w''=e^{-ky}[k^2 p+T(2kp_t+Tp_tt+(2t+2)p_t)], so by (1)
  (2) w''=(k^2+m(m+1)/sinh^2 y) w.

## Step 2. Identification with h_k, y->infinity, y->0
Let H(y,k)=sinh^m(y)w(y,k). Then (2) is equivalent to H''-2m coth(y)H'+(m^2-k^2)H=0.

h_k solves the same equation. With A=2cosh y+2cos phi and G=A^m:
  G_yy+G_phiphi=2m^2(cosh y-cos phi)A^{m-1},  2m coth(y)G_y=4m^2 cosh(y)A^{m-1},  m^2G=m^2(2cosh y+2cos phi)A^{m-1},
so G_yy+G_phiphi-2m coth(y)G_y+m^2G=0. Also h_k=sum_j C(m,j)C(m,j+k)e^{(m-k-2j)y}>0.

At infinity t->0, so e^{-(m-k)y}H->2^{-m}p(0,k)>0 and H'/H=m coth y-k-Tp_t/p->m-k. Likewise e^{-(m-k)y}h_k->C(m,k) and h_k'/h_k->m-k. The Wronskian W=Hh_k'-H'h_k=Hh_k(h_k'/h_k-H'/H) satisfies W'=2m coth(y)W, so W=C sinh^{2m}y. But W e^{-2my}=O(e^{-2ky})*o(1)->0, so C=0. This includes k=0. Hence h_k=c_k H(.,k) with a constant c_k>0.

At y=0: sinh(y)t=e^{-y}, so H(y,k)=e^{-ky} sum_i A_i(k)e^{-iy}sinh^{m-i}(y) is entire in (y,k). H>0 on [0,oo)^2, and H(0,k)=(2m-1)!! for every k. Therefore
  (3) L(nu):=log H(y1,sqrt nu)-log H(y2,sqrt nu)
satisfies L(k^2)=L_k for all y1>y2>=0, is continuous on [0,oo) and C^oo on (0,oo). Since h_m=1, L(m^2)=0.

## Step 3. Key lemma
Let M(y,nu)=d/dy log w=-k-Tp_t/p with k=sqrt nu, and M_j=d^jM/dnu^j.

**Lemma.** (-1)^j M_j(y,nu)>0 for all y>0, nu>0, j>=1.

Proof. M is C^oo on (0,oo)^2 because p>0. At fixed y, d/dnu is (2k)^{-1}d/dk at fixed t, so for fixed nu>0 each M_j is continuous in t on [0,oo) (its denominators are powers of p and of k). Hence M_j is bounded on [y,oo), where t runs through (0,coth y-1], while w^2=e^{-2ky}p^2 decays exponentially. So w^2M_j->0 at infinity and the integrals below converge.

(2) gives M'+M^2=nu+m(m+1)/sinh^2 y. Differentiate j times in nu and multiply by w^2, using (w^2)'=2Mw^2:
  (w^2M_1)'=w^2,
  (w^2M_j)'=-w^2 sum_{i=1}^{j-1}C(j,i)M_iM_{j-i}  (j>=2).
Integrate over (y,oo):
  M_1=-w(y)^{-2} int_y^oo w^2 ds<0,
  M_j=w(y)^{-2} int_y^oo w^2 sum_{i=1}^{j-1}C(j,i)M_iM_{j-i} ds.
By induction M_iM_{j-i} has sign (-1)^i(-1)^{j-i}=(-1)^j. QED

## Step 4. Signs for L
In (y,nu), log H is C^oo near [0,oo)x(0,oo), and d/dy log H=m coth y+M for y>0. For j>=1 the fundamental theorem of calculus gives
  L^(j)(nu)=int_{y2}^{y1} M_j(y,nu)dy,
also for y2=0, because d/dy d^j/dnu^j log H is continuous up to y=0. So (-1)^jL^(j)>0 on (0,oo) for j>=1. With continuity at 0, L is strictly decreasing on [0,oo), and L(m^2)=0, so L>0 on [0,m^2).

## Step 5. cosh L-1
For j>=1, Faa di Bruno: phi^(j)=sum over set partitions P of {1,...,j} of cosh^{(|P|)}(L) prod_{B in P}L^{(|B|)}. On (0,m^2) we have L>0, so cosh^{(r)}(L), which is cosh L or sinh L, is >0, and each product has sign (-1)^{sum|B|}=(-1)^j. Hence (-1)^j phi^(j)>0 on (0,m^2).

## Step 6. Divided differences and the end point nu=0
If f is continuous on [a,b], j>=1 times differentiable on (a,b), and x_0,...,x_j in [a,b] are distinct, then f[x_0,...,x_j]=f^(j)(xi)/j! for some xi in (a,b). (f minus its interpolation polynomial has j+1 zeros. The first Rolle step uses only continuity at the ends and gives j interior zeros; then apply Rolle j-1 more times.) Apply this to phi on [nu_j,nu_0], a subset of [0,m^2]: xi lies in (0,m^2), so (-1)^j phi[nu_0,...,nu_j]>0. At nu=0 only continuity is used, from (3). For j=0, phi[nu_0]=cosh(0)-1=0. This proves (**). QED

The care at nu=0 is needed: L is not differentiable there. L(0)-L(nu)=c sqrt(nu)+o(sqrt nu) with c=int_{y2}^{y1}(m!/p(coth y-1,0))^2 dy>0 (heuristic derivation, checked to 15 digits in 3 cases; not used in the proof).

# Second, independent proof (no induction, no mean value theorem)
Let k=i kappa, kappa real. By (1), (Tp_t)_t=m(m+1)p-2kp_t, so E(t)=kappa|p|^2+T Im(p_t conj p) has E'(t)=0. Its value at t=0 gives
  (I) kappa|p(t,i kappa)|^2+T Im(p_t conj p)=kappa prod_{s=1}^m(s^2+kappa^2).

p(t,k) has no zero with Re k>=0, t>0:
- k=0: p>0.
- k=i kappa, kappa not 0: by (I).
- Re k>0: if w(y0)=0, multiply (2) by conj w and integrate over (y0,oo). This gives k^2 int|w|^2=-int(|w'|^2+m(m+1)|w|^2/sinh^2)<0, so k is purely imaginary, a contradiction.

So M is analytic in nu off (-oo,0], continuous up to the cut, and M=-k+O(1/|k|). On the upper side of the cut (nu=-kappa^2) -Im M=kappa prod(s^2+kappa^2)/|p(t,i kappa)|^2>0 by (I). Collapse Cauchy's integral for the divided difference onto the cut; the large circle contributes O(R^{1/2-j}). For distinct nodes x_i>=0 and j>=1:
  (II) (-1)^j M[x_0,...,x_j]=(2/pi) int_0^oo kappa^2 prod_{s=1}^m(s^2+kappa^2) / ( |p(coth y-1,i kappa)|^2 prod_{i=0}^j(kappa^2+x_i) ) d kappa > 0
(a node 0 is allowed by monotone convergence). Integrating in y:
  (III) (-1)^j L[x_0,...,x_j]=int_{y2}^{y1} (right side of (II)) dy > 0.
By the Leibniz rule (fg)[x_a..x_b]=sum_c f[x_a..x_c]g[x_c..x_b], functions on the nodes with alternating divided differences over consecutive nodes are closed under products, sums and limits. L is such a function (L(nu_i)>=0 and (III)), hence so is cosh L-1=sum_{p>=1}L^{2p}/(2p)!. This proves (**) again, purely on the nodes.

# Remarks that may help
1. **Newton form.** For 0<=k<=m: cosh(L_k)-1=sum_{j=1}^m a_j prod_{i=0}^{j-1}((m-i)^2-k^2), with a_j=(-1)^j phi[nu_0,...,nu_j]>0.
2. **Generality.** The proof works for any real nodes in [0,m^2] and with cosh-1 replaced by any g whose derivatives g^(r), r>=0, are all >=0 on [0,oo). It fails for nodes above m^2 (see issue 1).
3. **Explicit constant.** h_k(y)=binom(2m,m+k)/(2m-1)!! * H(y,k), checked exactly for m<=40.
4. **Why it is true.** M is a Weyl-Titchmarsh function of -d^2/dy^2+m(m+1)/sinh^2 y, and (II) is its spectral representation. As y->0 with nu y^2 fixed, the lemma becomes the infinite divisibility of the Student t law with 2m+1 degrees of freedom (Grosswald 1976, Ismail 1977; references from memory, not checked, not used).

# Scripts
code/referee/A4-blind-monotone_exact_signs.py (parts: grid, tiny, large, corner, random SEED, controls)
code/referee/A4-blind-monotone_identities.py (parts: poly, rational)
code/referee/A4-blind-monotone_highprec.py (parts: taylor SEED, nodes SEED, definition, integral, ends)
code/referee/A4-blind-monotone_second_proof.py
