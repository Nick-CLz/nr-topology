# L6-sceptic, script 2: the construction in the draft's proof of Theorem thm:limits(ii), n = 5,...,16.
# For each n: build the sets Lambda_l with a concrete epsilon, take the smallest integer a >= 2 that works,
# build the polynomials g_k(tau) = sum_j c_j(k) tau^{p_j}, and evaluate E_k(x) = sum_i x_i^k g_k(|x_i|^2)
# directly on the n complex numbers x_i with 60 digits.  Also: are the x_i distinct? distance to a regular n-gon?
import mpmath as mp
mp.mp.dps = 60

def sets(n, eps):
    pi = mp.pi
    if n % 2 == 1:
        M = (n-1)//2; th = [(2*l-1)*pi/n for l in range(1, M+1)]
        t1, t2 = th[0], th[1]; th[0] = t1 + eps*mp.sin(t2); th[1] = t2 - eps*mp.sin(t1)
        return [[t, -t] for t in th] + [[pi]]
    if n >= 8:
        M = n//2; th = [2*pi*l/n for l in range(1, M)]
        t1, t2 = th[0], th[1]; th[0] = t1 + eps*mp.sin(t2); th[1] = t2 - eps*mp.sin(t1)
        return [[mp.mpf(0)]] + [[t, -t] for t in th] + [[pi]]
    if n == 6:
        return [[pi/2+eps, -pi/2-eps], [pi/4, -pi/4], [mp.mpf(0)], [mp.mpf(0)]]

def run(n, eps):
    L = sets(n, eps); N = len(L)
    assert sum(len(z) for z in L) == n
    s = lambda l, k: sum(mp.cos(k*t) for t in L[l-1])
    # criterion on the limits T_l(k)
    for k in range(1, n):
        T = [mp.fsum(s(i, k) for i in range(1, l+1)) for l in range(1, N+1)]
        if not (max(T) > 0 and min(T) < 0): return None
    for a in list(range(2, 60)) + list(range(60, 1000, 20)):
        logr = [mp.mpf(0)] + [-mp.mpf(1)/2*mp.mpf(a)**(-2*(N-l+1)) for l in range(2, N+1)]
        p = [a**(2*(N-j)+1) for j in range(1, N)] + [0]
        ok = True; C = {}
        for k in range(1, n):
            Tt = [mp.fsum(mp.exp((k+2*p[j])*logr[l])*s(l+1, k) for l in range(N)) for j in range(N)]
            if not (max(Tt) > 0 and min(Tt) < 0): ok = False; break
            c = [mp.mpf(1)]*N; S = mp.fsum(Tt)
            j = Tt.index(min(Tt)) if S > 0 else Tt.index(max(Tt))
            c[j] += -S/Tt[j]
            assert min(c) > 0
            C[k] = c
        if ok: break
    else: return None
    pts = [(logr[l], t) for l in range(N) for t in L[l]]
    res = 0
    for k in range(1, n):
        val = mp.mpc(0); size = mp.mpf(0)
        for lr, t in pts:
            g = mp.fsum(C[k][j]*mp.exp(2*p[j]*lr) for j in range(N))
            w = mp.exp(k*lr)*g; val += w*mp.expj(k*t); size += w
        res = max(res, abs(val)/size)
    xs = [mp.exp(lr)*mp.expj(t) for lr, t in pts]
    dmin = min(abs(xs[i]-xs[j]) for i in range(n) for j in range(i))
    # distance to the regular n-gon z^n = (-1)^n ... (odd n: z^n=-1, even n: z^n=1), Hausdorff type
    c0 = -1 if n % 2 else 1
    poly = [mp.expj((mp.pi*(1 if c0 == -1 else 0) + 2*mp.pi*i)/n) for i in range(n)]
    dist = max(min(abs(x-z) for z in poly) for x in xs)
    return a, N, p[0], res, dmin, dist

for n in range(5, 17):
    best = None
    for eps in (mp.mpf(1)/2, mp.mpf(1)/4, mp.mpf(1)/8, mp.mpf(1)/16, mp.mpf('0.055'), mp.mpf(1)/50):
        r = run(n, eps)
        if r and (best is None or r[2] < best[1][2]): best = (eps, r)
    eps, (a, N, deg, res, dmin, dist) = best
    print(f"n={n:2d}: eps={mp.nstr(eps,3)}, N={N}, a={a}, degree p_1={deg} (natural bound n-1-k <= {n-2}), "
          f"max|E_k|/sum|terms|={mp.nstr(res,3)}, min distance of the x_i={mp.nstr(dmin,3)}, dist to polygon={mp.nstr(dist,3)}")

# closed form of Q and its sign: Q = 2 sin^2(t) cos(t) cos(2t) (3+2cos 2t), t = pi/n (odd n)
import sympy as sp
t = sp.symbols('t')
Q = sp.sin(3*t)**2*sp.cos(t) + sp.sin(t)**2*sp.cos(3*t)
print("Q identity (odd n):", sp.simplify(sp.expand_trig(Q) - sp.expand_trig(2*sp.sin(t)**2*sp.cos(t)*sp.cos(2*t)*(3+2*sp.cos(2*t)))) == 0)
Q6 = lambda n: float(sp.sin(4*sp.pi/n)**2*sp.cos(2*sp.pi/n) + sp.sin(2*sp.pi/n)**2*sp.cos(4*sp.pi/n))
print("Q for even n:", {n: round(Q6(n), 6) for n in (6, 8, 10, 12)}, " -> zero for n=6, which is why this case is separate")
