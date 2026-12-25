"""A02_identities.py -- adversarial checks of the exact identities behind Theorem C (mpmath, 60 digits).

Everything here is computed WITHOUT nrcore.py, by routes that are independent of each other:
  R1  f_k(r) := [w^k] (A + r w + r/w)^m,  A = H+1+r^2   (iterated convolution; only positive terms, no cancellation)
  R2  f_k(r)  = r^k G_k(r^2)                              (closed multinomial formula of the brief)
  R3  f_k(r)  = r^m h_k(Y_H(r)),  cosh Y_H(r) = (H+1+r^2)/(2r),  h_k(y) = sum_b C(m,b) C(m,b+k) e^{(2b+k-m)y}
  R4  f_k(r)  = (1/N) sum_p g(phi_p) cos(k phi_p), g(phi) = (H+1+r^2+2 r cos phi)^m, N = 2m+2   (exact DFT, small m only)
Sections:
  (a) R1 = R2 = R3 (= R4)                                   -> the reduction identity
  (b) |Y_H(r) - Y_H(s)| <= |log(r/s)|, the Lagrange identity behind it, equality cases
  (c) V_H from its definition = cosh formula = V_0(e^{Y_r}, e^{Y_s}) + bracket
  (d) the pair identity for arbitrary configurations (with points at 0), and E_k <-> Fourier coefficients of f on |z|=1
All numbers printed are mpmath results at mp.dps = 60 (not float).
"""
import random
import mpmath as mp

mp.mp.dps = 60
rnd = random.Random(20261225)
mpf = mp.mpf


def f_conv(m, H, r):
    A = H + 1 + r * r
    poly = [mpf(1)]
    for _ in range(m):
        new = [mpf(0)] * (len(poly) + 2)
        for i, c in enumerate(poly):
            new[i] += c * r
            new[i + 1] += c * A
            new[i + 2] += c * r
        poly = new
    return [poly[m + k] for k in range(m + 1)]


def f_multi(m, H, r):
    t = r * r
    A = H + 1 + t
    fm = mp.factorial(m)
    out = []
    for k in range(m + 1):
        s = mpf(0)
        for b in range((m - k) // 2 + 1):
            s += fm / (mp.factorial(b + k) * mp.factorial(b) * mp.factorial(m - 2 * b - k)) * t ** b * A ** (m - 2 * b - k)
        out.append(r ** k * s)
    return out


def Ymap(H, r):
    return mp.acosh((H + 1 + r * r) / (2 * r))


def h_all(m, y):
    out = []
    for k in range(m + 1):
        s = mpf(0)
        for b in range(m - k + 1):
            s += mp.binomial(m, b) * mp.binomial(m, b + k) * mp.exp((2 * b + k - m) * y)
        out.append(s)
    return out


def f_dft(m, H, r):
    N = 2 * m + 2
    g = [(H + 1 + r * r + 2 * r * mp.cos(2 * mp.pi * p / N)) ** m for p in range(N)]
    return [sum(g[p] * mp.cos(2 * mp.pi * k * p / N) for p in range(N)) / N for k in range(m + 1)]


def rand_H():
    return mpf(0) if rnd.random() < 0.25 else mpf(10) ** mpf(rnd.uniform(-6, 6))


def rand_r(lo=-3, hi=3):
    return mpf(10) ** mpf(rnd.uniform(lo, hi))


def c_k(n, k):
    return 1 - mpf(k) / n


def fejer(n, th):
    return 1 + 2 * sum(c_k(n, k) * mp.cos(k * th) for k in range(1, n))


def V_def(n, fr, fs, r, s, th):
    """[s^{2m} K(r,s,th) + r^{2m} K(s,r,th)] / (2 (rs)^m), K(r,R,th) = 1 + 2 sum c_k f_k(r)/f_k(R) cos k th."""
    m = n - 1
    Krs = 1 + 2 * sum(c_k(n, k) * fr[k] / fs[k] * mp.cos(k * th) for k in range(1, n))
    Ksr = 1 + 2 * sum(c_k(n, k) * fs[k] / fr[k] * mp.cos(k * th) for k in range(1, n))
    return (s ** (2 * m) * Krs + r ** (2 * m) * Ksr) / (2 * (r * s) ** m)


print("== (a) reduction identity: R1 (convolution) = R2 (multinomial) = R3 (r^m h_k(Y_H(r))) [= R4 (DFT), m <= 12] ==")
w12 = w13 = w14 = mpf(0)
cnt = 0
for trial in range(240):
    n = rnd.choice([3, 4, 5, 6, 8, 11, 13, 17, 19, 24, 31, 45])
    m = n - 1
    H = rand_H()
    r = rand_r()
    f1 = f_conv(m, H, r)
    f2 = f_multi(m, H, r)
    Y = Ymap(H, r)
    hk = h_all(m, Y)
    f3 = [r ** m * hk[k] for k in range(m + 1)]
    w12 = max(w12, max(abs(f1[k] - f2[k]) / f1[k] for k in range(m + 1)))
    w13 = max(w13, max(abs(f1[k] - f3[k]) / f1[k] for k in range(m + 1)))
    if m <= 12 and trial % 3 == 0 and abs(mp.log10(r)) < 1.2 and H < 100:
        f4 = f_dft(m, H, r)
        w14 = max(w14, max(abs(f1[k] - f4[k]) / f1[k] for k in range(m + 1)))
        cnt += 1
print("   240 random (n, H, r), n in 3..45, H in {0} u 10^[-6,6], r in 10^[-3,3]")
print("   max rel |R1-R2| =", mp.nstr(w12, 5), "  max rel |R1-R3| =", mp.nstr(w13, 5),
      f"  max rel |R1-R4| ({cnt} cases) =", mp.nstr(w14, 5))
# h_k elementary facts
worst = mpf(0)
for m in (2, 5, 9, 20):
    y = mpf(rnd.uniform(0.01, 3))
    hp, hm, h0 = h_all(m, y), h_all(m, -y), h_all(m, mpf(0))
    worst = max(worst, max(abs(hp[k] - hm[k]) / hp[k] for k in range(m + 1)))
    worst = max(worst, max(abs(h0[k] - mp.binomial(2 * m, m - k)) for k in range(m + 1)))
    worst = max(worst, abs(hp[m] - 1))
print("   h_k even, h_k(0) = C(2m,m-k), h_m = 1: max deviation =", mp.nstr(worst, 5))

print("== (b) contraction |Y_H(r)-Y_H(s)| <= |log(r/s)| and the Lagrange identity ==")
# with kappa^2 = H+1, r = kappa e^u, s = kappa e^v:
#   (kappa^2 cosh^2 u - 1)(kappa^2 cosh^2 v - 1) - (H cosh u cosh v + sinh u sinh v)^2 = H sinh^2(u-v)
#   cosh(u-v) - cosh(Y_r - Y_s) = sinh Y_r sinh Y_s - (H cosh u cosh v + sinh u sinh v)
minslack = mp.inf
minrel_pos = mp.inf
wid1 = wid2 = mpf(0)
nviol = 0
for trial in range(20000):
    H = rand_H()
    kap = mp.sqrt(H + 1)
    u = mpf(rnd.uniform(-7, 7))
    v = mpf(rnd.uniform(-7, 7))
    if trial % 4 == 0:
        v = u + mpf(rnd.uniform(-1, 1)) * mpf(10) ** rnd.uniform(-8, 0)      # near-diagonal pairs
    r, s = kap * mp.exp(u), kap * mp.exp(v)
    Yr, Ys = Ymap(H, r), Ymap(H, s)
    slack = abs(u - v) - abs(Yr - Ys)
    if slack < -mpf(10) ** (-45):
        nviol += 1
    minslack = min(minslack, slack)
    if H > 0 and u != v:
        minrel_pos = min(minrel_pos, slack / abs(u - v))
    lhs = (kap ** 2 * mp.cosh(u) ** 2 - 1) * (kap ** 2 * mp.cosh(v) ** 2 - 1) - (H * mp.cosh(u) * mp.cosh(v) + mp.sinh(u) * mp.sinh(v)) ** 2
    rhs = H * mp.sinh(u - v) ** 2
    scale = (kap ** 2 * mp.cosh(u) ** 2) * (kap ** 2 * mp.cosh(v) ** 2)
    wid1 = max(wid1, abs(lhs - rhs) / scale)
    g1 = mp.cosh(u - v) - mp.cosh(Yr - Ys)
    g2 = mp.sinh(Yr) * mp.sinh(Ys) - (H * mp.cosh(u) * mp.cosh(v) + mp.sinh(u) * mp.sinh(v))
    wid2 = max(wid2, abs(g1 - g2) / mp.cosh(u - v))
print("   20000 random (H, u, v): violations (slack < -1e-45):", nviol, "  min slack |u-v|-|dY| =", mp.nstr(minslack, 5))
print("   H > 0 only: min of slack/|u-v| =", mp.nstr(minrel_pos, 5), " (strictly positive expected)")
print("   Lagrange identity, max normalised error =", mp.nstr(wid1, 5), ";  gain formula, max normalised error =", mp.nstr(wid2, 5))
# equality cases at H = 0
e_same = e_opp = mpf(0)
for trial in range(2000):
    a, b = mpf(rnd.uniform(0, 5)), mpf(rnd.uniform(0, 5))
    for (u, v, same) in ((a, b, True), (-a, -b, True), (a, -b, False)):
        r, s = mp.exp(u), mp.exp(v)
        slack = abs(u - v) - abs(Ymap(0, r) - Ymap(0, s))
        if same:
            e_same = max(e_same, abs(slack))
        else:
            e_opp = max(e_opp, abs(slack - 2 * min(a, b)))
print("   H = 0: same side: max |slack| =", mp.nstr(e_same, 5), ";  opposite sides: max |slack - 2 min(|u|,|v|)| =", mp.nstr(e_opp, 5))
# special radii for H > 0: r = sqrt(H+1) (minimum of Y), and r s = H+1 (Y_r = Y_s, r != s)
w1 = w2 = mpf(0)
for trial in range(500):
    H = mpf(10) ** mpf(rnd.uniform(-6, 6))
    kap = mp.sqrt(H + 1)
    w1 = max(w1, abs(Ymap(H, kap) - mp.acosh(kap)) / mp.acosh(kap))
    u = mpf(rnd.uniform(0.01, 6))
    w2 = max(w2, abs(Ymap(H, kap * mp.exp(u)) - Ymap(H, kap * mp.exp(-u))))
print("   Y_H(sqrt(H+1)) = arccosh sqrt(H+1): max rel err =", mp.nstr(w1, 5), ";  Y_H(r) = Y_H((H+1)/r): max err =", mp.nstr(w2, 5))

print("== (c) pair term: definition = cosh formula = V_0(e^{Y_r}, e^{Y_s}, th) + bracket ==")
wA = wB = wC = mpf(0)
minbr = mp.inf
for trial in range(150):
    n = rnd.choice([3, 4, 5, 7, 10, 14, 19, 25, 33])
    m = n - 1
    H = rand_H()
    kap = mp.sqrt(H + 1)
    u, v = mpf(rnd.uniform(-4, 4)), mpf(rnd.uniform(-4, 4))
    kind = trial % 5
    if kind == 1:
        v = mpf(0)                      # s = sqrt(H+1)
    elif kind == 2:
        v = -u                          # Y_r = Y_s, r != s
    elif kind == 3:
        v = u + mpf(rnd.uniform(-1, 1)) * mpf('1e-3')
    r, s = kap * mp.exp(u), kap * mp.exp(v)
    th = mpf(rnd.uniform(0, 2 * 3.141592653589793)) if trial % 2 else 2 * mp.pi * rnd.randrange(1, n) / n
    fr, fs = f_conv(m, H, r), f_conv(m, H, s)
    Vd = V_def(n, fr, fs, r, s, th)
    Yr, Ys = Ymap(H, r), Ymap(H, s)
    hr, hs = h_all(m, Yr), h_all(m, Ys)
    terms = [c_k(n, k) * mp.cosh(mp.log(hr[k]) - mp.log(hs[k])) for k in range(1, n)]
    Vc = mp.cosh(m * mp.log(r / s)) + 2 * sum(terms[k - 1] * mp.cos(k * th) for k in range(1, n))
    a, b = mp.exp(Yr), mp.exp(Ys)
    V0 = V_def(n, f_conv(m, 0, a), f_conv(m, 0, b), a, b, th)
    br = mp.cosh(m * mp.log(r / s)) - mp.cosh(m * (Yr - Ys))
    scale = mp.cosh(m * mp.log(r / s)) + 2 * sum(terms)
    wA = max(wA, abs(Vd - Vc) / scale)
    wB = max(wB, abs(Vd - V0 - br) / scale)
    minbr = min(minbr, br / mp.cosh(m * mp.log(r / s)))
    if kind == 2:                       # then L_k = 0 and V_H = F_n(th) + cosh(m log(r/s)) - 1
        wC = max(wC, abs(Vd - fejer(n, th) - (mp.cosh(m * mp.log(r / s)) - 1)) / scale)
print("   150 random (n<=33, H, r, s, th) incl. s = sqrt(H+1), r s = H+1, near-diagonal, Fejer-zero angles")
print("   max |V_def - V_cosh|/scale =", mp.nstr(wA, 5), ";  max |V_def - V_0(mapped) - bracket|/scale =", mp.nstr(wB, 5))
print("   min bracket/cosh(m log(r/s)) =", mp.nstr(minbr, 5), ";  case r s = H+1: max |V_H - F_n - (cosh(m log(r/s)) - 1)|/scale =", mp.nstr(wC, 5))

print("== (d) pair identity on arbitrary configurations; E_k versus f on the circle ==")
wP = wF = wPoly = mpf(0)
for trial in range(40):
    n = rnd.choice([3, 4, 5, 6, 8, 11])
    m = n - 1
    H = rand_H() if trial % 3 else mpf(rnd.uniform(0, 3))
    nz = rnd.choice([0, 0, 1, 2]) if n > 3 else rnd.choice([0, 1])
    rs = [mpf(0)] * nz + [mpf(10) ** mpf(rnd.uniform(-0.7, 0.7)) for _ in range(n - nz)]
    ths = [mpf(rnd.uniform(0, 6.283185307179586)) for _ in range(n)]
    if trial % 7 == 3 and n - nz >= 2:                       # a coincident nonzero pair
        rs[-1], ths[-1] = rs[-2], ths[-2]
    P = [i for i in range(n) if rs[i] > 0]
    fs = {i: f_conv(m, H, rs[i]) for i in P}
    E = [sum(fs[i][k] * mp.expj(k * ths[i]) for i in P) for k in range(m + 1)]
    E[0] += nz * (H + 1) ** m
    lhs = mpf(0)
    for ii in range(len(P)):
        for jj in range(ii + 1, len(P)):
            i, j = P[ii], P[jj]
            lhs += 2 * (rs[i] * rs[j]) ** m * V_def(n, fs[i], fs[j], rs[i], rs[j], ths[i] - ths[j])
    rhs = mpf(0)
    for i in P:
        Ri = 2 * sum(c_k(n, k) * (mp.expj(-k * ths[i]) * E[k]).real / fs[i][k] for k in range(1, n))
        rhs += rs[i] ** (2 * m) * (Ri - nz)
    scale = sum(rs[i] ** (2 * m) for i in P) * n
    wP = max(wP, abs(lhs - rhs) / scale)
    phi = mpf(rnd.uniform(0, 6.283185307179586))
    z = mp.expj(phi)
    fdir = sum((H + abs(z - rs[i] * mp.expj(ths[i])) ** 2) ** m for i in range(n))
    ffou = E[0].real + 2 * sum((-1) ** k * (mp.expj(-k * phi) * E[k]).real for k in range(1, n))
    wF = max(wF, abs(fdir - ffou) / abs(fdir))
print("   40 random multisets (n<=11; points at 0 and coincident points included):")
print("   max |sum_{i<j} P_ij - sum_i r_i^{2m} (R_i - #zeros)| / scale =", mp.nstr(wP, 5))
print("   max rel |f(e^{i phi}) - (E_0 + 2 sum (-1)^k Re(e^{-ik phi} E_k))| =", mp.nstr(wF, 5))
for n in (3, 4, 7, 12):
    m = n - 1
    for H in (mpf(0), mpf('0.37'), mpf(25)):
        R = mpf(10) ** mpf(rnd.uniform(-1, 1))
        f = f_conv(m, H, R)
        for l in range(1, n):
            wPoly = max(wPoly, abs(V_def(n, f, f, R, R, 2 * mp.pi * l / n)))
print("   regular polygons: max |V_H(R,R,2 pi l/n)| over n in {3,4,7,12}, 3 shifts, all l =", mp.nstr(wPoly, 5))
