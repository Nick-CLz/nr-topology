#!/usr/bin/env python3
"""R12-cold-reader: line-broken replacements for the displays of paper/main.tex that are wider than the text block, and a test of them.

    python3 R12-cold-reader_displays.py                                      # print the replacements
    python3 R12-cold-reader_displays.py <katex dist folder> <browser>        # typeset a copy with the replacements and measure it

The paper is not changed: the copy is written to a temporary folder.  Each replacement starts at the given line of paper/main.tex
(version of 27 December 2026, 1497 lines) and replaces the display that begins there.  The formulas are the same; only the line breaks
are new, except that line 736 uses q in place of the index i, which stands next to the imaginary unit i in e^{ik theta}."""
import html, json, os, re, shutil, subprocess, sys, tempfile
root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R = {}
R[248] = r'''\begin{equation}\label{eq:fk}
\begin{aligned}
  f_k(r)&=r^p\,h_k(Y(r))=\frac{(-1)^k}{2\pi}\int_0^{2\pi}(H+1+r^2-2r\cos\psi)^p\cos k\psi\,d\psi\quad(r\in\mathcal A),\\
  f_k(0)&=0\quad(k\ge1).
\end{aligned}
\end{equation}'''
R[412] = r'''\[
\begin{aligned}
  \cos k\theta&=\sum_{s=0}^k\frac{(-k)_s(k)_s}{(\frac12)_s\,s!}\,t^s,\qquad (-k)_s(k)_s=(-1)^s\,k\,P_s(k),\\
  P_s(k)&:=\frac{(k+s-1)!}{(k-s)!}\quad(k\ge s),
\end{aligned}
\]'''
R[419] = r'''\begin{align*}
  &h(k)(k-s)P_s(k)-h(k+1)(k+1-s)P_s(k+1)\\
  &\qquad=g(k)P_s(k)\bigl[(N+k)(N-k+\lambda)(k-s)-(N-k)(N+k+\lambda)(k+s)\bigr]\\
  &\qquad=g(k)P_s(k)\bigl[2(\lambda+s)k^2-2sN(N+\lambda)\bigr].
\end{align*}'''
R[435] = r'''\begin{equation}\label{eq:Tt}
\begin{aligned}
  T=\frac{(\lambda)_N(\lambda+N)}{\lambda\,N!}\Bigl\{&\frac{(\lambda+\frac12)_N}{(\frac12)_N}\,\FF21\Bigl({-N},N+\lambda;\lambda+\tfrac12;t\Bigr)\\
  &-q_{N-1}\,\FF32\Bigl({-N},N+\lambda,1;\tfrac12,\lambda+1;t\Bigr)\Bigr\}.
\end{aligned}
\end{equation}'''
R[462] = r'''\[
\begin{aligned}
  &\frac1{r!}\sum_{i=r}^s(-1)^{i+r}\frac{s!}{(s-i)!\,(i-r)!}\,\frac{(\gamma+2i)\,\Gamma(\gamma+i+r)}{\Gamma(\gamma+i+s+1)}\\
  &\qquad=\frac{s!}{r!\,d!}\sum_{l=0}^d(-1)^l\binom dl\frac{a+2l}{(a+l)_{d+1}},\qquad d=s-r,\ a=\gamma+2r .
\end{aligned}
\]'''
R[506] = r'''\begin{equation}\label{eq:kappa2}
\begin{gathered}
  \kappa_i=K_i\,(q_i-q_{N-1})\,\Phi_1,\\
  K_i=\frac{(\lambda)_N(\lambda+N)}{\lambda N!}\cdot\frac{(-1)^i(-N)_i(N+\lambda)_i(\frac\lambda2+1)_i}{(\lambda+1+i)_i(\frac{\lambda+1}2)_i}\cdot
  \frac{(\lambda+\frac12+i)_M}{(\frac12)_N}>0 .
\end{gathered}
\end{equation}'''
R[564] = r'''\[
\begin{aligned}
  \sum_{k=0}^Ng_k\bigl(\cos k\theta-\cos(k+1)\theta\bigr)&=g_0-\sum_{k=1}^N(g_{k-1}-g_k)\cos k\theta-g_N\cos(N+1)\theta\\
  &\ge g_0-\sum_{k=1}^N(g_{k-1}-g_k)-g_N=0 .
\end{aligned}
\]'''
R[633] = r'''\begin{equation}\label{eq:Qnu}
\begin{aligned}
  \partial_\nu \chi(y;\nu)&=-\frac{W(y)}{\psi(y;\sqrt\nu)^2}=\int_y^\infty\Bigl(\frac{\psi(v;\sqrt\nu)}{\psi(y;\sqrt\nu)}\Bigr)^2dv
  =\int_y^\infty e^{G(v;\nu)}\,dv,\\
  G(v;\nu)&=-2\int_y^v\chi(\eta;\nu)\,d\eta .
\end{aligned}
\end{equation}'''
R[736] = r'''\[
\begin{gathered}
  \sum_{|k|\le m}c_{|k|}\bigl(\cosh L_{|k|}-1\bigr)e^{ik\theta}=\sum_{q\ge1}\frac1{(2q)!}\,\bigl(S_{2q}*g*\dots*g\bigr)(\theta),\\
  S_q(\theta)=\sum_{|k|\le m}c_{|k|}(p^2-k^2)^{q}e^{ik\theta},
\end{gathered}
\]'''
R[754] = r'''\[
\begin{aligned}
  V(r,s,\theta)&=\cosh\bigl(p\log\tfrac rs\bigr)+2\sum_{k=1}^mc_k\cosh(L_k)\cos k\theta\\
  &\ge\cosh\bigl(p\log\tfrac rs\bigr)-\cosh(L_0)+F_n(\theta),\qquad L_0=\log\frac{r^{-p}f_0(r)}{s^{-p}f_0(s)} .
\end{aligned}
\]'''
R[784] = r'''\[
\begin{gathered}
  d\mathcal E_k(x^*)[\dot x]=R^k\sum_j\omega^{jk}\bigl(a_k\xi_j+b_k\bar\xi_j\bigr)=nR^k\bigl(a_k\hat\xi_{-k}+b_k\overline{\hat\xi_k}\bigr),\\
  \text{where}\quad\hat\xi_l=\frac1n\sum_j\xi_j\omega^{-jl}\quad(l\in\ZZ/n\ZZ).
\end{gathered}
\]'''
R[796] = r'''\begin{equation}\label{eq:Phi}
  \Phi_k(a;\alpha,\beta)=\sum_{j=1}^na_j^{\,k}\sum_{l=0}^{\lfloor(m-k)/2\rfloor}\gamma_{k,l}\,\alpha^l\bigl[\beta(1-\beta)\bigr]^l|a_j|^{2l}\bigl(\beta+(1-\beta)|a_j|^2\bigr)^{m-2l-k}.
\end{equation}'''
R[882] = r'''\begin{equation}\label{eq:calV}
\begin{gathered}
  \mathcal V(C_1,C_2,\theta)=\cosh(m\tau)+2\sum_{k=1}^mc_k\cosh(L_k)\cos k\theta,\\
  \tau=\log\frac{C_1}{C_2},\qquad L_k=\log\frac{g_k(C_1)}{g_k(C_2)}=\int_{C_2}^{C_1}\beta_k(C)\,\frac{dC}C\quad(0\le k\le m).
\end{gathered}
\end{equation}'''
R[943] = r'''\[
\begin{aligned}
  \mathcal V(C_1,C_2,\theta)&\ge F_n(\theta)+(\cosh m\tau-1)-2\sum_{k=1}^{m-1}c_k(\cosh L_k-1)\\
  &\ge F_n(\theta)+(\cosh m\tau-1)\Bigl(1-2\sum_{k=1}^{m-1}c_k\frac{(m-k)^2}{m^2}\Bigr).
\end{aligned}
\]'''
R[976] = r'''\[
\begin{aligned}
  g_{\mathrm e}(C;\nu)&=\sum_{s\ge0}\frac{z^s}{(2s)!}\prod_{i=0}^{s-1}\bigl((m-2i)^2-\nu\bigr),\\
  g_{\mathrm o}(C;\nu)&=C\sum_{s\ge0}\frac{z^s}{(2s+1)!}\prod_{i=0}^{s-1}\bigl((m-1-2i)^2-\nu\bigr).
\end{aligned}
\]'''
R[1052] = r'''\[
\begin{aligned}
  \rho\,\dot f_1&=\frac{2v\rho(\rho+1)}{(\rho+c_0)^2}-v+\frac{\rho v^2}{(\rho+c_0)^2}+\frac{(2m-1-\rho)\,v}{\rho+c_0}\\
  &=\frac{v\,\bigl[\rho\,(v+2m+1-3c_0)+c_0(2m-1-c_0)\bigr]}{(\rho+c_0)^2}=\frac{v\,\bigl[\rho\,v+c_0(4m-4)/3\bigr]}{(\rho+c_0)^2}>0 .
\end{aligned}
\]'''
R[1076] = r'''\[
\begin{aligned}
  \rho\,\frac d{d\log C}(\varpi-\varepsilon)&=\sqrt{\rho v}\,(1-\varpi^2)-2m\,\varpi-(1+\varpi)\bigl(\varpi\sqrt{\rho v}-\sqrt{\rho v}\bigr)\\
  &=2\sqrt{\rho v}\,(1-\varpi^2)-2m\,\varpi=2\sqrt{\rho/v}\;f_2>0
\end{aligned}
\]'''
R[1114] = r'''\begin{equation}\label{eq:tildebeta}
\begin{aligned}
  &\tilde\beta_k=\beta_k\quad\text{if $m-k$ is even},\qquad0<\beta_k-\tilde\beta_k<1\ \text{ on }(0,2)\quad\text{if $m-k$ is odd},\\
  &0\le\tilde\beta_k\le\beta_k\le m-k .
\end{aligned}
\end{equation}'''
R[1152] = r'''\[
\begin{gathered}
  \bar\beta_k=\beta_k(2)=\frac{m^2-k^2}{2m-1},\qquad B_k=\bar\beta_k\,\tau_1+(m-k)\,\tau_2,\qquad B=B_0,\\
  h=(m-\bar\beta_0)\,\tau_1=\frac{m(m-1)}{2m-1}\,\tau_1
\end{gathered}
\]'''
R[1164] = r'''\[
\begin{gathered}
  S\ \ge\ \frac{\tau_1\sinh B}B\,\Bigl[\tau_1\Bigl(\frac{m^2-\bar\beta_0^2}2-2\Sigma_1\Bigr)+\tau_2\Bigl(m(m-\bar\beta_0)-2\Sigma_2\Bigr)\Bigr],\\
  \Sigma_1=\sum\nolimits'c_k\,\bar\beta_k,\qquad\Sigma_2=\sum\nolimits'c_k\,(m-k).
\end{gathered}
\]'''
R[1291] = r'''\[
\begin{gathered}
  \sigma\bigl[a(1+2x^2)-x\bigr]-2xD\Bigl[2\sigma-\sum_j\sigma_j^2-x^2\sigma^2\Bigr]\ \ge\ \sigma\,E,\\
  E:=a(1+2x^2)-x-2xD\bigl[2-s_*(1+2x^2)\bigr].
\end{gathered}
\]'''
R[1297] = r'''\[
\begin{gathered}
  tE=(1-x)\,P(x)-\delta\,R(x),\\
  P(x)=1-3x+x^2+4x^3,\qquad R(x)=1+4x^2-4x^4=2-(2x^2-1)^2 .
\end{gathered}
\]'''
R[1317] = r'''\[
\begin{gathered}
  A_j(x)=b_{\mathrm e}(\zeta_j;m^2x^2)\quad(j\in I_<),\qquad A_j(x)=1-x^2\quad(j\notin I_<),\\
  A=\prod_{j=1}^JA_j,\qquad\omega(x)=(1-ax)\,A(x).
\end{gathered}
\]'''
R[1333] = r'''\[
\begin{gathered}
  \sigma^0=\sum_{j=1}^J\sigma_j(0),\qquad\lambda=2\sigma^0,\qquad G=-\omega'-\lambda x\,\omega,\\
  \mu_j=\sigma_j(0)+\frac{\sigma_j-\sigma_j(0)}{x^2},\qquad d_j=\frac{t\,\sigma_j'}{2x}.
\end{gathered}
\]'''
R[1373] = r'''\[
\begin{gathered}
  a=\frac x{\|x\|}\in S,\qquad D=1+H+\|x\|^2,\qquad\beta=\frac{1+H}D\in[0,1),\\
  c=\frac{\|x\|^2}{D^2}\in(0,\infty),\qquad s=\frac c{1+c}\in(0,1).
\end{gathered}
\]'''
R[1400] = r'''\[
\begin{aligned}
  V(r,r',\theta)&=\cosh(m\ell)-1+F_n(\theta)+2\,(\cosh\tau-1)\sum_{m-k\ \mathrm{odd}}c_k\cos k\theta\\
  &\ge\cosh(m\ell)-1-m\,(\cosh\ell-1)\ \ge\ (m^2-m)(\cosh\ell-1)>0 ;
\end{aligned}
\]'''
if __name__ == '__main__':
    if len(sys.argv) < 3:
        for l, t in R.items(): print(f'%% ---- line {l}\n{t}\n')
        sys.exit()
    lines = open(os.path.join(root, 'paper', 'main.tex'), encoding='utf-8').read().split('\n')
    for l in sorted(R, reverse=True):
        first = lines[l-1].strip(); m = re.match(r'\\\[|\\begin\{(\w+\*?)\}', first); assert m, (l, first)
        end = '\\]' if first.startswith('\\[') else '\\end{%s}' % m.group(1)
        e = next(i for i in range(l-1, l+12) if lines[i].strip().startswith(end)); tail = lines[e].strip()[len(end):]
        lines[l-1:e+1] = (R[l]+tail).split('\n')
    tmp = tempfile.mkdtemp()
    try:
        for d in ('paper', 'code/referee'): os.makedirs(os.path.join(tmp, d))
        open(os.path.join(tmp, 'paper', 'main.tex'), 'w', encoding='utf-8').write('\n'.join(lines))
        print(subprocess.run(['node', os.path.join(root, 'code', 'render_paper.js'), sys.argv[1], os.path.join(tmp, 'paper', 'main.tex'), os.path.join(tmp, 'paper', 'main.html')], capture_output=True, text=True).stdout.replace(tmp, '<tmp>'))
        w = 'R12-cold-reader_widths.py'
        shutil.copy(os.path.join(root, 'code', 'referee', w), os.path.join(tmp, 'code', 'referee', w))
        print(subprocess.run([sys.executable, os.path.join(tmp, 'code', 'referee', w), sys.argv[2]], capture_output=True, text=True).stdout)
    finally: shutil.rmtree(tmp, ignore_errors=True)
