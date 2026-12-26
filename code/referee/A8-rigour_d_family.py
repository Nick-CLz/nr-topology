# Referee A8-rigour (d): explicit non-polygonal solutions for every n when the power p is below (n-1)/2, and what the note's
# argument does with them.
#   D1  Limit system at infinity F_k(r) = r^{2p-k}, k=1..n-1: (n-1) outer points close to a regular (n-1)-gon + 1 inner point.
#       Mode n-1:  (n-1) R^{2p-n+1} = r_in^{2p-n+1}, so r_in/R = (n-1)^{-1/(n-1-2p)} -> 0 as p -> (n-1)/2 from below.
#       Newton's method (60 digits) from this ansatz; the residual and the distance from the polygons are printed.
#   D2  the same for the genuine H=0 radial functions at finite radius R (so: a FALSE statement, "modes 1..n-1 at power p force a
#       regular n-gon", for p < (n-1)/2), and the sign pattern of the note's Newton coefficients a_j for the pair (outer, inner).
#   D3  the same Newton search started above (n-1)/2: no solution of this type.
#   D4  where the argument starts to work: sign of L(m^2) and of a_0..a_m as a function of p for sample pairs (y1,y2).
# Usage: python3 A8-rigour_d_family.py D1|D2|D3|D4
import sys, time
import mpmath as mp
mp.mp.dps = 60


def F_inf(p, k, s):
    return mp.exp((2 * p - k) * s)


def u(p, kap, y):
    return mp.exp((p - kap) * y) * mp.hyp2f1(-p, kap - p, kap + 1, mp.exp(-2 * y))


def F_fin(p, k, s):
    return mp.exp(p * s) * u(p, k, abs(s))


def solve(n, p, FF, S0, iters=40):
    """unknowns: symmetric configuration x_0 = inner point at angle pi (or 0), outer points in conjugate pairs / on the axis.
       We keep the reflection symmetry, so E_k is real; unknowns = log radii and angles of the representatives, outer scale fixed by one point."""
    reps, unk = S0
    def build(v):
        pts = []
        it = iter(v)
        for kind, s, t in reps:
            s2 = next(it) if s is None else s
            if kind == 'axis':
                pts.append((s2, t))
            else:
                t2 = next(it)
                pts.append((s2, t2)); pts.append((s2, -t2))
        return pts
    def G(*v):
        pts = build(v)
        out = []
        for k in range(1, n):
            f = [FF(p, k, s) for s, _ in pts]
            out.append(mp.fsum(fi * mp.cos(k * t) for fi, (_, t) in zip(f, pts)) / mp.fsum(f))
        return out
    sol = mp.findroot(G, unk, tol=1e-50, maxsteps=iters)
    v = [sol[i] for i in range(len(unk))]
    pts = build(v)
    res = max(abs(mp.fsum(FF(p, k, s) * mp.expj(k * t) for s, t in pts)) / mp.fsum(FF(p, k, s) for s, _ in pts) for k in range(1, n))
    return pts, res


def ansatz(n, p, logR):
    """regular (n-1)-gon with a vertex on the positive axis (scale fixed there) plus the inner point on the axis."""
    N = n - 1
    lam = -mp.log(N) / (n - 1 - 2 * p)               # log(r_in/R)
    reps, unk = [('axis', logR, mp.mpf(0))], []
    for j in range(1, N // 2 + 1):
        if 2 * j == N:
            reps.append(('axis', None, mp.pi)); unk.append(logR)
        else:
            reps.append(('pair', None, None)); unk += [logR, 2 * mp.pi * j / N]
    # inner point: need N R^{..} + r_in^{..} e^{i(n-1)t} = 0 -> e^{i N t} = -1, t = pi/N; on the axis only if N odd (t = pi).
    return reps, unk, lam


def run(n, p, FF, logR):
    N = n - 1
    if N % 2 == 1:                                   # inner point at angle pi
        reps, unk, lam = ansatz(n, p, logR)
        reps = reps + [('axis', None, mp.pi)]
        unk = unk + [logR + lam]
    else:                                            # rotate: outer (n-1)-gon without vertex on the axis, inner point at angle 0
        lam = -mp.log(N) / (n - 1 - 2 * p)
        reps, unk = [], []
        for j in range(N // 2):
            if j == 0:
                reps.append(('pair', logR, None)); unk += [mp.pi / N]
            else:
                reps.append(('pair', None, None)); unk += [logR, mp.pi * (2 * j + 1) / N]
        reps.append(('axis', None, mp.mpf(0))); unk.append(logR + lam)
    return solve(n, p, FF, (reps, unk))


def show(tag, n, p, pts, res):
    s = [x for x, _ in pts]
    print(f"{tag} n={n}, p={mp.nstr(p,5)} ((n-1)/2={(n-1)/2}): |E|/scale={mp.nstr(res,2)}; radii/largest: "
          f"{[mp.nstr(mp.exp(x-max(s)),4) for x in s]}")


def D1():
    for n in range(3, 10):
        for d in ('0.3', '0.1', '0.03'):
            p = mp.mpf(n - 1) / 2 - mp.mpf(d)
            try:
                pts, res = run(n, p, F_inf, mp.mpf(0))
                show("D1", n, p, pts, res)
            except Exception as e:
                print("D1", n, d, "no convergence:", str(e)[:60].replace("\n", " "))


def newton_signs(p, n, y1, y2):
    m = n - 1
    L = [mp.log(u(p, mp.mpf(k), y1) / u(p, mp.mpf(k), y2)) for k in range(m + 1)]
    d = [mp.cosh(L[m - i]) - 1 for i in range(m + 1)]
    nodes = [mp.mpf((m - i) ** 2) for i in range(m + 1)]
    sg = "+" if d[0] > 0 else "0"
    for j in range(1, m + 1):
        d = [(d[i + 1] - d[i]) / (nodes[i + j] - nodes[i]) for i in range(len(d) - 1)]
        sg += "+" if (-1) ** j * d[0] > 0 else "-"
    return L, sg


def D2():
    for n in range(3, 8):
        p = mp.mpf(n - 1) / 2 - mp.mpf('0.1')
        logR = mp.mpf(40)
        try:
            pts, res = run(n, p, F_fin, logR)
        except Exception as e:
            print("D2", n, "no convergence", str(e)[:60].replace("\n", " ")); continue
        show("D2", n, p, pts, res)
        s = sorted(set(x for x, _ in pts))
        y1, y2 = max(abs(s[0]), abs(s[-1])), min(abs(s[0]), abs(s[-1]))
        L, sg = newton_signs(p, n, y1, y2)
        print(f"      pair (outer,inner): L(m^2) = {mp.nstr(L[-1],4)} (<0: hypothesis L>=0 of Step 1 fails since p<m), signs of a_0..a_m: {sg}")


def D3():
    for n in range(3, 9):
        for d in ('0.05', '0.3'):
            p = mp.mpf(n - 1) / 2 + mp.mpf(d)
            hit = []
            for lr in ('-0.5', '-1.5', '-4'):
                N = n - 1
                try:
                    global_l = mp.mpf(lr)
                    # same ansatz with prescribed inner radius
                    def FF(pp, k, s): return F_inf(pp, k, s)
                    if N % 2 == 1:
                        reps, unk, _ = ansatz(n, p, mp.mpf(0)); reps = reps + [('axis', None, mp.pi)]; unk = unk + [global_l]
                    else:
                        reps, unk = [], []
                        for j in range(N // 2):
                            if j == 0: reps.append(('pair', mp.mpf(0), None)); unk += [mp.pi / N]
                            else: reps.append(('pair', None, None)); unk += [mp.mpf(0), mp.pi * (2 * j + 1) / N]
                        reps.append(('axis', None, mp.mpf(0))); unk.append(global_l)
                    pts, res = solve(n, p, FF, (reps, unk))
                    sp = max(x for x, _ in pts) - min(x for x, _ in pts)
                    hit.append("polygon" if sp < mp.mpf(10) ** -20 else f"NON-POLYGON spread {mp.nstr(sp,3)}")
                except Exception:
                    hit.append("diverges")
            print(f"D3 n={n}, p=(n-1)/2+{d}: Newton from inner log-radius -0.5,-1.5,-4: {hit}")


def D4():
    mp.mp.dps = 80
    for n in (4, 7, 12):
        m = n - 1
        for (y1, y2) in ((mp.mpf('0.6'), mp.mpf('0.5')), (mp.mpf(3), mp.mpf('2.9')), (mp.mpf(9), mp.mpf('8.99')), (mp.mpf(9), mp.mpf(2))):
            row = []
            for dp in ('-1', '-0.7', '-0.45', '-0.1', '0', '0.3', '2.5'):
                p = m + mp.mpf(dp)
                L, sg = newton_signs(p, n, y1, y2)
                row.append(f"p=m{dp if dp[0]=='-' else '+'+dp}:{'ok' if '-' not in sg else 'NEG at j='+','.join(str(i) for i,c in enumerate(sg) if c=='-')[:12]}")
            print(f"D4 n={n} y=({mp.nstr(y1,4)},{mp.nstr(y2,4)}):", "  ".join(row))


if __name__ == "__main__":
    t0 = time.time()
    globals()[sys.argv[1]]()
    print(f"   [{sys.argv[1]}: {time.time()-t0:.1f}s]")
