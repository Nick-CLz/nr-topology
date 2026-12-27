# L1-many-n: part (ii) of Theorem `thm:limits` (draft `paper/draft-limits.tex`)

**Verdict: correct with minor fixes.** Part (ii) and its proof are correct; I found no gap. Every formula was re-derived by hand and
then checked by independent code. There are two minor points, both outside the proof itself: a missing "$C^1$" in the introduction (M1), and
the open question about the degrees, which can be answered for $n=5$ (M2).

Not checked here: part (i), Remark `rem:three`.
Read: the draft, and of `paper/main.tex` the introduction, Section 2, Proposition `prop:criterion` (needed for M2), Section 8 and the first page of Section 9 (for O3).

Scripts (`code/referee/`, all pass, 0.1 s to 27 s each):

| script | content |
|---|---|
| `L1-many-n_1_exact.py` | exact/symbolic checks of all formulas of the proof |
| `L1-many-n_2_rebuild.py` | the construction for $n=5,\dots,12$, signs certified with interval arithmetic, direct evaluation of $\mathcal E_k(x)$ |
| `L1-many-n_3_topology.py` | index, counting, Euler number, polynomials of $E_k(\cdot;H)$, an example with all zeros found |
| `L1-many-n_4_hexagon.py` | $n=6$: zeros close to a regular hexagon (optional improvement O1) |
| `L1-many-n_5_degree_bound.py` | the degree question for $n=5$ (M2) and a search for $n\le8$ |
| `L1-many-n_6_rational.py` | a counterexample for $n=5$ in exact rational arithmetic |

## 1. The criterion

* $r_l^{2p_j}=\exp(-p_ja^{-2(N-l+1)})=\exp(-a^{2(l-j)-1})$ for $l\ge2$, $j<N$. The exponent $2(l-j)-1$ is $\le-1$ for $l\le j$ (limit 1)
  and $\ge1$ for $l>j$ (limit 0). The cases $l=1$ ($r_1=1$) and $j=N$ ($p_N=0$, and $l\le N$ always) are trivial and agree with the claim.
* $1=r_1>r_2>\dots>r_N$, all $r_l\to1$; the $p_j$ are distinct integers and only $p_N$ is $0$. So $\widetilde T_j(k)\to T_j(k)$.
* The $T_j(k)$ are real because each $\Lambda_l$ is invariant under conjugation. A nonzero limit fixes the sign for large $a$; there are finitely many $k$.
* Existence of $c_j(k)>0$: put all $c_j=1$; if the sum $S$ of the $\widetilde T_j(k)$ is $>0$, replace the coefficient of a negative
  $\widetilde T_j(k)$ by $1+S/|\widetilde T_j(k)|$; similarly for $S<0$.
* $g_k$ has nonnegative coefficients, $g_k(0)=c_N(k)>0$; it is in the class of the theorem.
* $\mathcal E_k(x)=\sum_lr_l^kg_k(r_l^2)s_l(k)=\sum_jc_j(k)\widetilde T_j(k)$: correct (interchange of two finite sums).
* $x$ is not a regular $n$-gon since $N\ge2$, the sets are nonempty and $r_1\ne r_2$. Correct.

## 2. Odd $n\ge5$

* $T_l(k)=\sin(2l\kappa)/\sin\kappa$ (telescoping sum; checked as Laurent polynomial identity for $l<200$).
  $T_{M+1}(k)=0$ since $2M\kappa=k\pi-\kappa$ (checked exactly in the cyclotomic ring for $n\le33$, all $k$).
* $T_l(n-k)=-T_l(k)$ for $l\le M$: exact, also for $k=1$, where the draft uses it.
* Progression for $2\le k<n/2$: difference $2\kappa<\pi$; first member in $(0,\pi)$; last member $k\pi-\kappa>\pi$, which uses $k\ge2$.
  The member before the first one above $\pi$ is $\le\pi$, so that one is $<2\pi$. Integer arithmetic confirms all this for $5\le n\le400$.
* **What survives the change of $\theta_1,\theta_2$.** The inequalities used are: for each $2\le k\le n-2$ one $T_l(k)>0$ and one $T_l(k)<0$ with $l\le M$
  (for $k>n/2$ with the signs reversed); $T_1(1)>0$; $T_1(n-1)<0$. These are finitely many strict inequalities between continuous functions of
  $\theta_1,\theta_2$, so they survive for small $\epsilon$. The equalities $T_{M+1}(k)=0$ and the symmetry $k\leftrightarrow n-k$ do not survive, and they are not
  used afterwards: the reduction to $k<n/2$ is made before the change. The order of the argument is right.
* Expansion with $t_1=\epsilon\sin\theta_2$, $t_2=-\epsilon\sin\theta_1$: the first-order terms are multiples of $\sin\theta_1t_1+\sin\theta_2t_2=0$ for $k=1$ and for $k=n-1$;
  second order $-\epsilon^2Q$ for $k=1$ and $+(n-1)^2\epsilon^2Q$ for $k=n-1$, because $(n-1)\theta_l=(2l-1)\pi-\theta_l$. Signs correct.
* $Q=2\sin^2\frac\pi n\cos\frac\pi n\cos\frac{2\pi}n(3+2\cos\frac{2\pi}n)$: with $C=\cos\frac\pi n$ both sides are $2(1-C^2)C(2C^2-1)(4C^2+1)$. Positive iff $n>4$ (it is $0$ for $n=4$).
  The identity is really needed for $n=5$, where $\cos\theta_2<0$.

## 3. Even $n\ge8$

* $T_l(k)=\sin((2l+1)\kappa)/\sin\kappa$, $T_M(k)=0$, $T_l(n-k)=T_l(k)$ for $l\le M-1$: exact.
* End points: $k=n/2$ gives $\kappa=\frac\pi2$, difference exactly $\pi$, first member exactly $\frac\pi2$, and the first member above $\pi$ is $\frac{3\pi}2$. The value $2\pi$
  would need the previous member to be $\pi$ and $2\kappa=\pi$, which is impossible as the draft says. A member equal to $\pi$ does occur (for example $n=12$, $k=4$) and does no harm.
* $\Lambda_0$ is not changed, so $T_0(k)=1$ stays exact; $T_l(k)<0$ survives as before.
* $T_M(1)=-\epsilon^2Q+O(\epsilon^3)$ and $T_M(n-1)=-(n-1)^2\epsilon^2Q+O(\epsilon^3)$, because $(n-1)\theta_l=2\pi l-\theta_l$. Signs correct.
* $\theta_2=4\pi/n\le\frac\pi2$ iff $n\ge8$; at the end point $n=8$ we have $\cos\theta_2=0$ and $Q=\frac{\sqrt2}2>0$. For $n=6$ this family has $Q=0$, so the separate case is needed.

With the explicit value $\epsilon=\frac1{10n}$ all sign conditions hold after the change for $5\le n\le200$, $n\ne6$ (smallest margin $6.3\cdot10^{-10}$, evaluated without cancellation).

## 4. $n=6$

$2+2+1+1=6$ elements. All ten closed forms are exact identities in $\epsilon$ (all five $k$), and the ten signs are correct. They hold for $0<\epsilon<\frac15\arcsin(1-\frac{\sqrt2}2)=0.05945\dots$; the strictest condition is $T_4(5)>0$.

## 5. My own reconstruction

$x$, $a$, $c_j(k)\ge1$ explicit; signs of the $\widetilde T_j(k)$ certified by interval arithmetic, so exact positive $c_j(k)$ exist; $\mathcal E_k(x)$ evaluated from the $n$ coordinates with 160 digits.
($a$ is the smallest value that worked on a grid of $\epsilon$.)

| $n$ | sets | $\epsilon$ | $a$ | degree of $g_k$ | certified margin | $\max_k\lvert\mathcal E_k(x)\rvert/\sum\lvert\text{terms}\rvert$ |
|---|---|---|---|---|---|---|
| 5 | 3 | 23/200 | 9 | $9^5$ | 1.9e-3 | 1.3e-159 |
| 6 | 4 | 59/1000 | 36 | $36^7$ | 6.5e-4 | 3.6e-152 |
| 7 | 4 | 14/200 | 11 | $11^7$ | 2.0e-4 | 1.4e-158 |
| 8 | 5 | 9/200 | 19 | $19^9$ | 3.1e-5 | 3.7e-154 |
| 9 | 5 | 15/200 | 12 | $12^9$ | 7.6e-4 | 3.3e-155 |
| 10 | 6 | 12/200 | 13 | $13^{11}$ | 1.3e-5 | 3.3e-152 |
| 11 | 6 | 13/200 | 15 | $15^{11}$ | 2.9e-4 | 7.2e-153 |
| 12 | 7 | 9/200 | 18 | $18^{13}$ | 1.1e-5 | 5.9e-149 |

Independently of the construction with powers of $a$, there is a counterexample for $n=5$ in exact rational arithmetic:
$x=\bigl(\frac{55\pm48i}{73},\ \frac{1499}{1500}\cdot\frac{-60\pm221i}{229},\ -\frac{99}{100}\bigr)$, $g_k(\tau)=c_1(k)\tau^{1400}+c_2(k)\tau^{90}+c_3(k)$.
The sums $\sum_jx_j^k|x_j|^{2p}$ for $p=1400,90,0$ have the signs $(+,+,-)$, $(+,-,-)$, $(-,+,-)$, $(-,-,+)$ for $k=1,2,3,4$, and with the resulting positive rational $c_j(k)$ all $\mathcal E_k(x)$ are exactly $0$.

## 6. The paragraph before the proof

* Section of $\mathcal L$; the regular $n$-gons are nondegenerate zeros: Lemma `lem:nondeg` applies ($C^1$, $g_k'\ge0$, positive on $(0,\infty)$), and the derivative of the section is the restriction to $(\mathbb Cx^*)^\perp$. Correct.
* Index $+1$: the homotopy $(1-t)g_k+t$ stays in the class, and for $t=1$ the system consists of the power sums. Correct. A direct confirmation without homotopy: with $a_k=kg_k+\tau g_k'$, $b_k=\tau g_k'$, $\tau=R^2$, the real determinant on $(\mathbb Cx^*)^\perp$ is
  $\prod_{k=1}^{n-1}nR^{2k-2}\cdot\prod_{k<n/2}(a_ka_{n-k}-b_kb_{n-k})^2\cdot(a_{n/2}^2-b_{n/2}^2)$, the last factor only for even $n$; this is $>0$.
  Compared with finite differences of $\mathcal E$ for 320 random systems, $2\le n\le9$: relative error at most $4\cdot10^{-10}$.
* Number: $n!$ labellings, rotations identify them in groups of $n$: $(n-1)!$ (enumerated for $n\le8$); it equals $c_{n-1}(\mathcal L)=\prod_kk$. Correct.
* "Their indices add up to $0$": correct (sum of the local indices = Euler number). Illustration with a system of the class for $n=5$ ($C^1$ steps between the radii $1>0.995>0.99$): 120000 starts of a Newton-type method found
  exactly three classes: 24 regular pentagons (index $+1$), 120 zeros of index $+1$ (the constructed one and its permutations) and 120 zeros of index $-1$. Sum over the further zeros $0$, total $24=4!$. (A search, not a proof that the list is complete.)

## 7. The paragraph after the proof

* "Arbitrarily close" for $n\ne6$: correct ($\epsilon\to0$, then $a\to\infty$). For $n=5,7,\dots,12$ and $\epsilon=10^{-2},10^{-3},10^{-4}$ the relative distance to the regular $n$-gons is proportional to $\epsilon$ (between $0.34\epsilon$ and $0.71\epsilon$), with certified signs.
* No contradiction to Lemma `lem:nondeg`: correct; the neighbourhood in the lemma depends on the system.
* "Degree at most $n-1-k$": correct, the degree is exactly $n-1-k$, with leading coefficient $\binom{n-1}k$ and $g_k(0)=\binom{n-1}k(H+1)^{n-1-k}$ (symbolically for $n\le9$; the formula also reproduces the Fourier coefficients numerically).
* "We do not know ...": see M2.

## 8. Minor points

**M1 (introduction, Part A).** "For every system of this form with nondecreasing functions $g_k$ that are positive on $(0,\infty)$, the regular $n$-gons are nondegenerate zeros ..." The hypothesis $C^1$ is missing. Without it the differential, hence "nondegenerate", is not defined; Lemma `lem:nondeg` and Theorem `thm:limits` both assume $C^1$.
Fix: "with nondecreasing $C^1$ functions $g_k$ that are positive on $(0,\infty)$".

**M2 (after the proof).** "we do not know whether part (ii) remains true with this bound on the degrees." Part (ii) is a statement for every $n\ge5$, and for $n=5$ it is false with this bound, by Proposition `prop:criterion`. Let $\deg g_k\le4-k$, $f_k(r)=r^kg_k(r^2)$, $w(r)=r^4$, $r>s$, $\tau=\log\frac rs$. Nonnegative coefficients give $1\le g_k(r^2)/g_k(s^2)\le(r/s)^{2(4-k)}$, hence $|L_k|\le(4-k)\tau$. Since $\cosh j\tau-1\le\frac{j^2}{16}(\cosh4\tau-1)$ for $0\le j\le4$,
$$V(r,s,\theta)\ \ge\ F_5(\theta)+(\cosh4\tau-1)\Bigl(1-\tfrac9{10}[\cos\theta]_--\tfrac3{10}[\cos2\theta]_--\tfrac1{20}[\cos3\theta]_-\Bigr),\qquad[u]_-=\max(0,-u).$$
If $\cos2\theta\ge0$ the bracket is at least $\frac1{20}$; if $\cos2\theta<0$ then $|\cos\theta|<\frac1{\sqrt2}$ and it is larger than $1-\frac9{10\sqrt2}-\frac7{20}>0$. So $V>0$ for $r\ne s$, and all zeros are regular 5-gons.
For $n=6$ the same estimate fails at $\theta=\pi$ ($1.2267>1$ while $F_6(\pi)=0$). For $n\ge6$ I do not know the answer either; a search with free positive coefficients within the bound (script 5, $n\le8$; further runs with $n\le20$ whose code was not kept) found only regular $n$-gons, which proves nothing.

Suggested text: "For $n=5$ it does not: if $\deg g_k\le4-k$, then Proposition~\ref{prop:criterion} with $f_k(r)=r^kg_k(r^2)$ and $w(r)=r^4$ shows that all zeros are regular $5$-gons [estimate above]. For $n\ge6$ we do not know whether there are further zeros under this bound."

## 9. Optional (no errors)

* **O1.** $n=6$ is not exceptional for closeness. The criterion also applies to $\Lambda_1=\{e^{\pm i(2\pi/3+\phi_2)}\}$, $\Lambda_2=\{1\}$, $\Lambda_3=\{e^{\pm i(\pi/3+\phi_1)}\}$, $\Lambda_4=\{-1\}$ with $\phi_1=\epsilon$, $\phi_2=\epsilon+\epsilon^2$, which tends to a regular hexagon:
  $T_1(k)\to-1,-1,2,-1,-1$ for $k=1,\dots,5$; $T_3(1),T_3(5)\to1$; $T_4(2)=(2-\cos2\phi_1-\cos2\phi_2)+\sqrt3(\sin2\phi_2-\sin2\phi_1)>0$; $T_4(3)=2\cos3\phi_2-2\cos3\phi_1<0$; $T_4(4)=(16-4\sqrt3)\epsilon^2+O(\epsilon^3)>0$.
  With this choice the restriction "For $n\ne6$" could be dropped. Verified symbolically and by direct evaluation down to $\epsilon=10^{-4}$.
* **O2.** "have $n$ elements altogether; they need not be disjoint" means $|\Lambda_1|+\dots+|\Lambda_N|=n$ (for $n=6$ the union has only 5 elements); the formula would be clearer.
* **O3.** The estimate in M2 uses only $0\le L_k\le(m-k)\tau$, so it also gives Theorem `thm:kernelneg` for $n=5$ by hand, without the computation in exact arithmetic.
