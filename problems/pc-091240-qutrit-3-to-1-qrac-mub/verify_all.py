#!/usr/bin/env python3
"""Verifier for proof.md (PC-91240): F = sum_x lambda_max(S_x) <= T = 36+18r for every triple of qutrit POVMs.

Needs numpy and mpmath.  One thread, < 1 GiB.  Exit code 0 only if every check passes AND every negative control fails
as it must.   python verify_all.py            full run (the 8-dimensional search [G] dominates the time)
              python verify_all.py --no-global   everything except [G]; exit code 2, because the proof is then incomplete
"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import sys, time, itertools
import numpy as np, mpmath as mp

mp.mp.dps = 50
R_ = mp.findroot(lambda x: 3*x**3-3*x-1, mp.mpf("1.137"))
D_ = 3*R_**2-1; M_ = 3-3*(1+R_)/D_
r, m = float(R_), float(M_); T0 = 3+6*r; T = 36+18*r
RHO0 = .006; ALOW = -.38; AMP = m*(2/3-ALOW)/2; JMAX = 5.27; KAPPA = .3235; SMAX = .045; DEV = .18
C1 = (1.49935, -.0417, .0769); C2 = (1.73483, -.0596, .0601)                                  # crude (c0,c1,c3)
N1 = (1.72755, .0487, -.1727, .1277, .3098); N2 = (2.6652, .1566, -.3356, .1415, 3.5329)  # near fixed trace (c0..c4)
fails = []; t00 = time.time()
def check(name, ok, info=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}  {info}", flush=True)
    if not ok: fails.append(name)
def control(name, claim_holds, info=""):
    """A negative control passes when the false claim is rejected."""
    print(f"[{'PASS' if not claim_holds else 'FAIL'}] NEGATIVE CONTROL {name}: false claim {'rejected' if not claim_holds else 'ACCEPTED'}  {info}", flush=True)
    if claim_holds: fails.append("control "+name)

# ---------------------------------------------------------------- A. benchmark
def lam(S): return np.linalg.eigvalsh(S)[..., -1]
def score(P): return lam(P[0][:, None, None]+P[1][None, :, None]+P[2][None, None]).sum()
def basis_povm(V): return np.einsum('ib,jb->bij', V, V.conj())
def part_A():
    w = np.exp(2j*np.pi/3); j = np.arange(3)
    P = [np.eye(3)[:, :, None]*np.eye(3)[:, None, :]+0j]+[basis_povm(np.array([w**((a*j*j+b*j) % 3) for b in j]).T/3**.5) for a in (0, 1)]
    F = score(P); check("A1 MUB score equals T=36+18r", abs(F-T) < 1e-12*100, f"F={F:.12f} T={T:.12f} p={F/81:.11f}")
    control("p <= p_MUB - 1e-6", F/81 <= T/81-1e-6)
    check("A2 0<m<1 and constants", .7733 < m < .7734 and 1.13715 < r < 1.13717, f"r={r:.12f} m={m:.12f} T0={T0:.12f}")

# ---------------------------------------------------------------- B. local lemma at the maximum (50 digits)
def local_data():
    s3 = mp.sqrt(3); z = mp.mpc(s3/2, -.5)
    U = mp.matrix(3, 3)
    for a in range(3):
        for b in range(3): U[a, b] = (mp.mpc(0, 1) if a == b else z)/s3
    n = mp.matrix([1/s3]*3); f1 = mp.matrix([-1/mp.sqrt(2), 1/mp.sqrt(2), 0]); f2 = mp.matrix([-1/mp.sqrt(6), -1/mp.sqrt(6), 2/mp.sqrt(6)])
    wedge = lambda a: a*n.T-n*a.T
    ops = [0]*4; Z = mp.zeros(3)
    # orthonormal basis for rho^2 = 4(theta^2+phi^2)+|X|_F^2
    B = [(wedge(f1)/2, Z, Z), (wedge(f2)/2, Z, Z), (Z, wedge(f1)/2, Z), (Z, wedge(f2)/2, Z),
         (Z, Z, f1*f1.T), (Z, Z, f2*f2.T), (Z, Z, (f1*f2.T+f2*f1.T)/mp.sqrt(2)), (Z, Z, mp.mpc(0, 1)*(f1*f2.T-f2*f1.T)/mp.sqrt(2))]
    K0 = {}
    for b in range(3):
        for c in range(3):
            K = mp.matrix(3, 3); K[0, 1] = K[1, 0] = n[b]; K[0, 2] = K[2, 0] = n[c]; K[1, 2] = U[b, c]; K[2, 1] = mp.conj(U[b, c])
            E, Q = mp.eighe(K); K0[b, c] = (E, Q)
    def coef(A, F, X):
        """tau- and tau^2-coefficients of Phi along the path; also the positive (level-repulsion) part."""
        i = mp.mpc(0, 1)
        U1 = A*U+i*U*X-U*F; U2 = (A*A*U+U*F*F-2*A*U*F+2*i*A*U*X-2*i*U*X*F-U*X*X)/2
        g1, g2, f1_, f2_ = A*n, A*A*n/2, F*n, F*F*n/2
        lin = quad = pos = mp.mpf(0)
        for b in range(3):
            for c in range(3):
                E, Q = K0[b, c]; Ks = []
                for g, f, u in ((g1, f1_, U1), (g2, f2_, U2)):
                    K = mp.matrix(3, 3); K[0, 1] = K[1, 0] = g[b]; K[0, 2] = K[2, 0] = f[c]; K[1, 2] = u[b, c]; K[2, 1] = mp.conj(u[b, c]); Ks.append(Q.H*K*Q)
                lin += mp.re(Ks[0][2, 2]); quad += mp.re(Ks[1][2, 2])
                pos += sum(abs(Ks[0][k, 2])**2/(E[2]-E[k]) for k in (0, 1))
                u0, u1, u2 = U[b, c], U1[b, c], U2[b, c]
                B0 = abs(u0)**2; B1 = 2*mp.re(mp.conj(u0)*u1); B2 = 2*mp.re(mp.conj(u0)*u2)+abs(u1)**2
                q0 = n[b]*n[c]; q1 = g1[b]*n[c]+n[b]*f1_[c]; q2 = g2[b]*n[c]+n[b]*f2_[c]+g1[b]*f1_[c]
                v0, v1, v2 = 2*q0*mp.re(u0), 2*(q0*mp.re(u1)+q1*mp.re(u0)), 2*(q0*mp.re(u2)+q1*mp.re(u1)+q2*mp.re(u0))
                lin += M_*(B0*v1+B1*v0-mp.mpf(4)/3*B0*B1); quad += M_*(B0*v2+B1*v1+B2*v0-mp.mpf(2)/3*(B1*B1+2*B0*B2))
        return lin, quad+pos, pos
    d = [coef(*v) for v in B]; H = mp.matrix(8, 8); P = mp.matrix(8, 8)
    for a in range(8):
        H[a, a] = d[a][1]; P[a, a] = d[a][2]
        for b in range(a):
            e = coef(*[x+y for x, y in zip(B[a], B[b])])
            H[a, b] = H[b, a] = (e[1]-d[a][1]-d[b][1])/2; P[a, b] = P[b, a] = (e[2]-d[a][2]-d[b][2])/2
    top = sum(K0[k][0][2] for k in K0); gap = min(K0[k][0][2]-K0[k][0][1] for k in K0)
    return top, gap, max(abs(x[0]) for x in d), mp.eigsy(H, eigvals_only=True), max(mp.eigsy(P, eigvals_only=True))
def part_B():
    top, gap, lin, ev, P = local_data()
    check("B1 Phi(M)=T0, gradient 0 (50 digits; exact proof in text)", abs(top-3-6*R_) < 1e-40 and lin < 1e-40, f"|grad|<{mp.nstr(lin+1e-45, 2)}")
    h = -max(ev); check("B2 Phi''/2 at M is negative definite", h > .0614, "eigenvalues of Phi''/2: "+" ".join(mp.nstr(x, 5) for x in ev))
    check("B3 smallest eigenvalue gap of K at M is 1", abs(gap-1) < 1e-40)
    h, P = float(h)-1e-9, float(P)+1e-9; q = RHO0
    third = 64*AMP/6+12**.5*(3/64+3*1.5**3)**.5/6
    d = (4/3*(1/4+3/2))**.5*q; amp = 1/(1-2*d)
    val = -h+third*q+P*(amp-1)+amp*(2*(P/3)**.5*q+q*q/3)
    check("B4 local lemma: Phi<=T0 within rho0=%g of M" % q, val < 0, f"P={P:.4f} cubic={third:.4f} coefficient={val:.5f}<0")
    q = .02; d = (4/3*(1/4+3/2))**.5*q; amp = 1/(1-2*d)
    control("local estimate at rho0=0.02", -h+third*q+P*(amp-1)+amp*(2*(P/3)**.5*q+q*q/3) < 0)

# ---------------------------------------------------------------- C. range of R and the function J (4-dim search over unitaries)
def ckm(t12, t13, t23, d):
    c12, s12, c13, s13, c23, s23 = np.cos(t12), np.sin(t12), np.cos(t13), np.sin(t13), np.cos(t23), np.sin(t23); e = np.exp(1j*d)
    U = np.empty((len(t12), 3, 3), complex)
    U[:, 0, 0] = c12*c13; U[:, 0, 1] = s12*c13; U[:, 0, 2] = s13/e
    U[:, 1, 0] = -s12*c23-c12*s23*s13*e; U[:, 1, 1] = c12*c23-s12*s23*s13*e; U[:, 1, 2] = s23*c13
    U[:, 2, 0] = s12*s23-c12*c23*s13*e; U[:, 2, 1] = -c12*s23-s12*c23*s13*e; U[:, 2, 2] = c23*c13
    return U
def low(U):
    B = abs(U)**2; G = np.einsum('nbi,nbj->nij', U.conj()*B, U); H = G+np.conj(np.swapaxes(G, 1, 2))
    return np.linalg.eigvalsh(H)[:, 0]-2/3*(B*B).sum((1, 2)), np.sqrt(B).sum((1, 2))
def search4(test, cap=6e6, stop=None):
    """True iff every box passes the test. stop(l,sq): a value at a centre that disproves the claim."""
    n = 8; g = (np.arange(n)+.5)*np.pi/2/n
    C = np.stack([x.ravel() for x in np.meshgrid(g, g, g, (np.arange(16)+.5)*np.pi/16, indexing='ij')], 1); H = np.tile([np.pi/4/n]*3+[np.pi/32], (len(C), 1)); tot = 0
    while len(C):
        tot += len(C); l, sq = low(ckm(*C.T))
        if stop is not None and stop(l, sq).any(): return False, tot
        sm = np.sin(np.minimum(C[:, 1]+H[:, 1], np.pi/2)); ex = np.stack([H[:, 0], H[:, 1], H[:, 2], sm*H[:, 3]], 1)*2**.5; rho = ex.sum(1)*(1+1e-9)+1e-10
        bad = ~test(l, sq, rho); C = C[bad]; H = H[bad].copy(); ax = ex[bad].argmax(1); i = np.arange(len(C))
        H[i, ax] /= 2; C2 = C.copy(); C[i, ax] -= H[i, ax]; C2[i, ax] += H[i, ax]; C = np.r_[C, C2]; H = np.r_[H, H]
        if tot > cap: return False, tot
    return True, tot
def part_C():
    a0 = -4.
    for a1 in (-1., -.6, -.45, -.40, ALOW):
        ok, n = search4(lambda l, s, rho: l-4*(2/3-a0)/2*rho**2 >= a1+1e-9); check(f"C1 R/m >= {a1} (from R/m >= {a0})", ok, f"{n} boxes"); a0 = a1
        if not ok: break
    ok, n = search4(lambda l, s, rho: s-m*l+.5*(3+8*AMP)*rho**2 <= JMAX-1e-9); check(f"C2 J <= {JMAX}", ok, f"{n} boxes")
    control("R/m >= -0.36", search4(lambda l, s, rho: l-4*(2/3-ALOW)/2*rho**2 >= -.36, stop=lambda l, s: l < -.36)[0])
    control("J <= 5.2", search4(lambda l, s, rho: s-m*l+.5*(3+8*AMP)*rho**2 <= 5.2, stop=lambda l, s: s-m*l > 5.2)[0])

# ---------------------------------------------------------------- D. class inequalities and trace budgets
def crude_ok(c, k):
    c0, c1, c3 = c; q = lambda a, lo: min([c3*lo**3-a*lo, 27*c3-3*a]+([c3*s**3-a*s] if (s := (a/(3*c3))**.5) > lo else []))
    return c0+q(1-c1, 1.)+(q(-c1, 1.) if k == 2 else q(-c1, 0.))+q(-c1, 0.) > 1e-6
def crude_sum(c, k): return 9*c[0]+c[1]*(9*k+18)+c[2]*(36+51*k)
def near_ok(cf, k, cap=3e6):
    """phi(l1,l2,l3)>=0 on l1>=l2>=l3>=0, l1<=3, l_k>=1, |tr-(2+k)|<=DEV, by box search with first-order bounds."""
    t0 = 2+k; c0, c1, c2, c3, c4 = cf; n = 30; g = (np.arange(n)+.5)*3/n
    C = np.stack([x.ravel() for x in np.meshgrid(g, g, g, indexing='ij')]); H = np.full(C.shape, 1.5/n); tot = 0; e = 1e-12
    while C.shape[1]:
        (a, b, c), (ha, hb, hc) = C, H; s = a+b+c; hs = ha+hb+hc+e
        q = (a+ha >= b-hb-e) & (b+hb >= c-hc-e) & (s+hs >= t0-DEV) & (s-hs <= t0+DEV) & (a+ha >= 1-e) & ((k == 1) | (b+hb >= 1-e)); C = C[:, q]; H = H[:, q]; tot += C.shape[1]
        d = C.sum(0)-t0; f = c0+c1*d+c4*d*d+c2*(C*C).sum(0)+c3*(C**3).sum(0)-C[0]; G = c1+2*c4*d+2*c2*C+3*c3*C*C; G[0] -= 1
        rem = np.minimum(c2+3*c3*(C-H), 0); bad = f-(np.abs(G)*H).sum(0)+(rem*H*H).sum(0) < 1e-9
        C = C[:, bad]; H = H[:, bad].copy(); G = G[:, bad]; rem = rem[:, bad]; ax = (np.abs(G)*H+(1e-3-rem)*H*H).argmax(0); i = np.arange(C.shape[1])
        H[ax, i] /= 2; C2 = C.copy(); C[ax, i] -= H[ax, i]; C2[ax, i] += H[ax, i]; C = np.c_[C, C2]; H = np.c_[H, H]
        if tot > cap: return False, tot
    return True, tot
def near_sum(c, k): p2 = 9*(2+k)+2*(3+6*k); p3 = 36+51*k; return 9*c[0]+c[2]*p2+c[3]*p3
def part_D():
    G2 = 9+3*3**.5; a1, a2 = crude_sum(C1, 1), crude_sum(C2, 2)
    check("D1 crude class inequalities", crude_ok(C1, 1) and crude_ok(C2, 2), f"sums {a1:.4f} (class 1), {a2:.4f} (class 2)")
    control("crude class 1 with c0 lowered by 0.01", crude_ok((C1[0]-.01, *C1[1:]), 1))
    check("D2 effects {I,0,0} are not optimal", 9+3*G2 < T, f"{9+3*G2:.4f} < T")
    check("D3 a projective (2,1,0) member is not optimal", a1+a2+G2 < T-1.4, f"{a1+a2+G2:.4f} < T-1.4")
    slope = 3*a1-(a2+G2+a1); s1 = (3*a1-T)/slope
    check("D4 first bound on sigma", 0 < s1 < .3275, f"sigma <= {s1:.5f}")
    # second bound: 9 D3 + 18 D >= 63 s - 63 s^2 - 9 s^3 ; correction from a decomposed member is paid by its own slope
    c3, c3b = C1[2], C2[2]; s = .3275; red = (6*c3-3*c3b)*(2*s+s)+(15*c3-3*c3b-9*c3b)*2*s
    check("D5 slope pays the class change", 2*red < slope, f"{2*red:.4f} < {slope:.4f}")
    h = lambda s: 63*s-63*s*s-9*s**3; bud = (3*a1-T)/c3; s2 = .179
    check("D6 second bound: sigma_M+sigma_O <= %.4f < %.2f" % (s2, DEV), h(s2) > bud and h(2*.3275) > bud and s2 < DEV, f"h={h(s2):.3f} > budget {bud:.3f}")
    for k, c in ((1, N1), (2, N2)):
        ok, n = near_ok(c, k); check(f"D7 near-fixed-trace inequality, class {k}", ok, f"sum {near_sum(c, k):.4f}, {n} boxes")
        control(f"near-fixed-trace class {k} with c0 lowered by 0.004", near_ok((c[0]-.004, *c[1:]), k, 3e5)[0])
    b1, b2 = near_sum(N1, 1), near_sum(N2, 2)
    # effect of one R4 member M on one class sum (without the -9 c3 Tr(M-M^2)N term) as a cubic in s=sigma, for z=x^2+y^2=th*s^2;
    # the bound is linear in z, so th in {1/2,1} suffices.  D=2s-(1+th)s^2, D3>=3s-3th s^2-s^3, sum d^2=(1+th)s^2.
    Dp = lambda th: np.array([2, -(1+th), 0.]); D3p = lambda th: np.array([3, -3*th, -1.])
    Xp = lambda c, th: -3*c[2]*Dp(th)-3*c[3]*(D3p(th)+Dp(th))+3*c[4]*np.array([0, 1+th, 0.])
    def ratio_max(p, hi):
        """upper bound of (p1 s+p2 s^2+p3 s^3)/s on [0,hi]"""
        return max(p[0], p[0]+p[1]*hi+p[2]*hi*hi)+max(0., -p[2])*hi*hi
    q = lambda s: 4.9*s-10.7*s*s
    w8 = max(ratio_max(3*Xp(N1, th)-9*N1[3]*Dp(th)+np.array([4.9, -10.7, 0]), DEV) for th in (.5, 1))
    check("D8 loss of an R4 member with projective A is >= q(s)=4.9s-10.7s^2", w8 < 0, f"max ratio {w8:.4f}")
    slope2 = 2*b1-b2-G2
    e = max(ratio_max(-2*Xp(N1, th)+Xp(N2, th)+9*N1[3]*Dp(th), DEV) for th in (.5, 1))
    check("D9 slope of a decomposed R4 member stays positive", slope2-e*s2 > 0, f"{slope2:.4f} - {e:.4f}*{s2}")
    base = 3*b1-T; s3 = .0435
    check("D10 third bound: sigma_M+sigma_O < %.4f for every pair" % s3, q(s3) > base and q(s2) > base and s3 < SMAX, f"q={q(s3):.4f}, {q(s2):.4f} > {base:.4f}")
    corr = max(0., max(ratio_max(Xp(N1, th)+Xp(N2, th), s3) for th in (.5, 1)))*s3; gapg = T-(b1+b2+G2+corr)
    check("D11 gap g of a (2,1,0) member against members with sigma_M+sigma_O<%.4f" % s3, gapg > 1.9, f"g={gapg:.4f}")
    c1 = 2*T/3-b2-9-JMAX; check("D12 one R4 member and two bases: F <= T-c1*sigma", c1 > 1.9, f"c1={c1:.4f}")
    z_ = 9*KAPPA-gapg; mar = c1*(1-s3)-2*z_
    check("D13 chain: c1(1-s)-2(9 kappa-g) > 0", mar > 0, f"margin={mar:.4f}")
    control("chain with kappa=0.34", c1*(1-s3)-2*(9*.34-gapg) > 0)

# ---------------------------------------------------------------- E. mixture inequality constant kappa
DG = np.array([0, .1, .2, .3, .4, .5, .6, .7, .8, .9, .97, 1.])
B2 = np.array([-.597, -.66, -.726, -.793, -.863, -.937, -1.016, -1.103, -1.2, -1.32, -1.44, -np.pi/2])
B3 = np.array([.597, .535, .474, .414, .354, .294, .235, .176, .116, .057, .016, 0.])
NU = np.array([0, -.033, -.066, -.097, -.126, -.151, -.172, -.185, -.185, -.161, -.105, 0.])
def imul(a, b): p = np.stack([a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1]]); return p.min(0), p.max(0)
def iadd(*xs): return sum(x[0] for x in xs), sum(x[1] for x in xs)
def iabs(a): return np.maximum(abs(a[0]), abs(a[1]))
def kappa_upper(n=4000, ns=18):
    """interval upper bound of |v1|+|v2|+|v3| over delta=sin(omega) in [0,1], sigma in [0,SMAX]; trial angles constant on each cell"""
    om = np.linspace(0, np.pi/2, n+1); sg = np.linspace(0, SMAX, ns+1); e = 1e-12
    o0, s0 = [x.ravel() for x in np.meshgrid(om[:-1], sg[:-1], indexing='ij')]; o1, s1 = [x.ravel() for x in np.meshgrid(om[1:], sg[1:], indexing='ij')]
    d0, d1 = np.sin(o0), np.sin(o1); c0, c1 = np.cos(o1), np.cos(o0); dm = np.sin((o0+o1)/2)
    b2, b3, nu = np.interp(dm, DG, B2), np.interp(dm, DG, B3), np.interp(dm, DG, NU)
    q = ((1-d1)/2, (1-d0)/2); q_ = ((1+d0)/2, (1+d1)/2)
    H = (np.sqrt(1-s1+s1**2*d0**2/4)-e, np.sqrt(1-s0+s1**2*d1**2/4)+e)                      # |H|
    A = ((1-d1**2*s1/4)/(1+H[1]), 1/(1+H[0]))                                                  # (1-|H|)/sigma
    vers = (0*s0, s1*nu**2/2); an = np.abs(nu); sn = (an*(1-s1**2*nu**2/6), an); sn = tuple(np.sort(np.stack([np.sign(nu)*sn[0], np.sign(nu)*sn[1]]), 0))
    one = (1-s1, 1-s0); par = iadd((1-A[1], 1-A[0]), imul(one, vers)); par = (par[0]/2, par[1]/2)     # component of w along Hhat
    per = imul(one, sn); per = (-per[1]/2, -per[0]/2)                                                   # component along Hhat-perp
    ch = (c0*np.sqrt(1-s1)/H[1], c1*np.sqrt(1-s0)/H[0]); sh = (d0*(1-s1/2)/H[1], d1*(1-s0/2)/H[0])      # Hhat=(ch,sh)
    neg = lambda a: (-a[1], -a[0]); k = lambda x: (x, x)
    w = (iadd(imul(par, ch), neg(imul(per, sh))), iadd(imul(par, sh), imul(per, ch)))
    tot = 0
    u2, u3 = (np.sin(b2), np.cos(b2)), (np.sin(b3), np.cos(b3)); hq, hq_ = (q[0]/2, q[1]/2), (q_[0]/2, q_[1]/2)
    g = (0., 1.)
    for V in ([iadd(k(g[i]/2), neg(imul(hq, k(u2[i]))), neg(imul(hq_, k(u3[i])))) for i in (0, 1)],
              [iadd(w[i], k(-g[i]/4), imul(hq, k(u2[i]))) for i in (0, 1)],
              [iadd(neg(w[i]), k(-g[i]/4), imul(hq_, k(u3[i]))) for i in (0, 1)]): tot = tot+np.hypot(iabs(V[0]), iabs(V[1]))
    return float(tot.max())+1e-9
def part_E():
    k = kappa_upper(); check(f"E1 kappa <= {KAPPA} for |delta|<=1, sigma<={SMAX}", k <= KAPPA, f"certified upper bound {k:.5f}"); control("kappa <= 0.31", k <= .31)
    # floating-point spot check of the full inequality (not part of the proof)
    rng = np.random.default_rng(5); worst = 9.; pr = lambda th: np.array([[np.cos(th/2)**2, np.sin(th/2)*np.cos(th/2)], [np.sin(th/2)*np.cos(th/2), np.sin(th/2)**2]])
    emb = lambda Q, a=0.: np.block([[np.array([[a]]), np.zeros((1, 2))], [np.zeros((2, 1)), Q]])
    for _ in range(3000):
        s = SMAX*rng.random(); d = rng.uniform(-1, 1); x, y = s*(1+d)/2, s*(1-d)/2; q = (1-d)/2; sgn = 1 if d >= 0 else -1; ad = abs(d)
        i = lambda t: np.interp(ad, DG, t)
        b2, b3, nu = (i(B2), i(B3), i(NU)) if sgn > 0 else (-i(B3), -i(B2), -i(NU))
        Hh, Hg = np.sqrt((1-s)*(1-d*d)), d*(1-s/2); ah = np.arctan2(Hg, Hh)+s*nu
        ang = lambda h, g: np.arctan2(h, g); bl = lambda h, g: pr(ang(h, g))    # Bloch vector with g along z
        v = bl(Hh, Hg-s/2); w_ = bl(-Hh, -Hg-s/2); N = [emb(s*pr(0.), 1.), emb((1-x)*v), emb((1-y)*w_)]
        assert abs(sum(N)-np.eye(3)).max() < 1e-12
        u = lambda b, sg=1: emb(bl(sg*np.sin(b), sg*np.cos(b))); E0 = np.diag([1., 0, 0]); n = bl(np.cos(ah), np.sin(ah)); n_ = bl(-np.cos(ah), -np.sin(ah))
        G = rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3)); K = (G+G.conj().T)*rng.exponential()
        L = lambda S: np.linalg.eigvalsh(K+S)[-1]
        rhs = (1-s)*(L(E0)+L(emb(n))+L(emb(n_)))+s*(q*(L(E0+u(b2))+L(u(b2, -1))+L(0*K))+(1-q)*(L(E0+u(b3))+L(u(b3, -1))+L(0*K)))+KAPPA*s
        worst = min(worst, rhs-sum(L(Q) for Q in N))
    check("E2 random test of the mixture inequality", worst > 0, f"smallest slack {worst:.2e}")

# ---------------------------------------------------------------- G. global 8-dimensional search for the plane lemma
Q3 = 3**-.5; HP = np.pi/2
NF = np.array([[-2**-.5, -6**-.5], [2**-.5, -6**-.5], [0, 2*6**-.5]])
def frame(t, p):
    """unit vector g(t,p) and the frame NF carried from n=(1,1,1)/sqrt3 to g along the great circle; angle(n,g)"""
    s = np.sin(t); g = np.stack([s*np.cos(p), s*np.sin(p), np.cos(t)]); c = (g[0]+g[1]+g[2])*Q3; q = 1/(1+c); G = []
    for k in range(2):
        gx = (g[0]*NF[0, k]+g[1]*NF[1, k]+g[2]*NF[2, k])*q; G.append([NF[i, k]-gx*(Q3+g[i]) for i in range(3)])
    return g, G, np.arccos(np.minimum(c, 1))
def maxima():
    z = np.exp(-1j*np.pi/6); o = []
    for q in itertools.permutations(range(3)):
        X = np.full((3, 3), z); X[range(3), q] = 1j; X = X*Q3; o += [NF.T@X@NF, NF.T@X.conj()@NF]
    return np.array(o)
WM = maxima()
def Wmat(a):
    ce, se = np.cos(a[5]), np.sin(a[5]); e = lambda x: np.exp(1j*x)
    return np.moveaxis(np.array([[ce*e(a[4]+a[6]), -se*e(a[4]-a[7])], [se*e(a[4]+a[7]), ce*e(a[4]-a[6])]]), 2, 0)
def radii(C, H):
    """dg,df,rw,x: bounds for angle(g_c,g_p), angle(f_c,f_p), dist(W_c,W_p), |X|_F for every p in the box"""
    s1 = np.sin(np.minimum(C[0]+H[0], HP)); s2 = np.sin(np.minimum(C[2]+H[2], HP)); cm = np.cos(np.maximum(C[5]-H[5], 0)); sm = np.sin(np.minimum(C[5]+H[5], HP))
    E = np.stack([H[0], s1*H[1], H[2], s2*H[3], 2**.5*H[4], 2**.5*H[5], 2**.5*cm*H[6], 2**.5*sm*H[7]])**2
    dg = np.sqrt(E[0]+E[1])+1e-10; df = np.sqrt(E[2]+E[3])+1e-10; rw = np.sqrt(E[4]+E[5]+E[6]+E[7])+1e-10
    g, G, ag = frame(C[0], C[1]); f, F, af = frame(C[2], C[3])
    x = rw+8**.5*(np.arcsin(np.minimum(np.tan(ag/2)*np.tan(dg/2), 1))+np.arcsin(np.minimum(np.tan(af/2)*np.tan(df/2), 1)))+1e-10
    E[:4] *= 4
    return E, dg, df, rw, x, g, G, ag, f, F, af
def curvature(dg, df, x):
    th = dg+df; th2 = th*th; x2 = x*x; S = dg*dg+df*df
    return .5*(12**.5*np.sqrt(3*(dg**4+df**4)+th2*th2+4*S*x2+(th2+x2)**2)+AMP*(4*th+8**.5*x)**2)
def Phi_upper(a, g, G, f, F, mm=m):
    """Phi at the points a (upper bound: Newton steps from above for the largest root of t^3-s t-u)"""
    ce, se = np.cos(a[5]), np.sin(a[5]); p1 = a[4]+a[6]; p2 = a[4]-a[6]; p3 = a[4]+a[7]; p4 = a[4]-a[7]
    W11r, W11i, W22r, W22i = ce*np.cos(p1), ce*np.sin(p1), ce*np.cos(p2), ce*np.sin(p2); W21r, W21i, W12r, W12i = se*np.cos(p3), se*np.sin(p3), -se*np.cos(p4), -se*np.sin(p4)
    tot = np.zeros(a.shape[1]); g2 = g*g; f2 = f*f
    for b in range(3):
        A, D = G[0][b], G[1][b]; L1r = A*W11r+D*W21r; L1i = A*W11i+D*W21i; L2r = A*W12r+D*W22r; L2i = A*W12i+D*W22i
        for c in range(3):
            gf = g[b]*f[c]; X = gf+L1r*F[0][c]+L2r*F[1][c]; Y = L1i*F[0][c]+L2i*F[1][c]; Bz = X*X+Y*Y; u = 2*gf*X; s = g2[b]+f2[c]+Bz; y = np.sqrt(s*(4/3))
            for _ in range(4): y2 = y*y; y = (2*y*y2+u)/(3*y2-s+1e-300)
            tot += y+mm*Bz*(u-(2/3)*Bz)
    return tot
def step(C, H, rho0, target=T0, tol=1e-9):
    """drop boxes outside the fundamental domain, boxes passing the curvature test, boxes inside a ball of radius rho0 about a maximum"""
    t1 = C[0]+H[0]+1e-9; t2 = C[2]+H[2]+1e-9
    keep = ((t1 >= HP-1e-6) | (np.tan(t1)*np.sin(C[1]+H[1]+1e-9) >= 1-1e-8)) & ((t2 >= HP-1e-6) | (np.tan(t2)*np.sin(C[3]+H[3]+1e-9) >= 1-1e-8)) & (C[0]-H[0] <= C[2]+H[2]+1e-9)
    if not keep.all(): C = C[:, keep]; H = H[:, keep]
    if C.shape[1] == 0: return C, H, None, 0
    ex, dg, df, rw, x, g, G, ag, f, F, af = radii(C, H); B = curvature(dg, df, x)
    bad = np.ones(C.shape[1], bool); i = np.nonzero(B < 1.6)[0]; near = 0
    if len(i):
        a = C[:, i]; tot = Phi_upper(a, g[:, i], [[y[i] for y in z] for z in G], f[:, i], [[y[i] for y in z] for z in F]); ok = tot+B[i]+tol < target
        nr = np.nonzero(~ok)[0]; j = i[nr]; nr = nr[4*((ag[j]+dg[j])**2+(af[j]+df[j])**2) < rho0**2]
        if len(nr):
            j = i[nr]; Q = np.einsum('kab,nac->nkbc', WM.conj(), Wmat(C[:, j])); tr = Q[..., 0, 0]+Q[..., 1, 1]; de = Q[..., 0, 0]*Q[..., 1, 1]-Q[..., 0, 1]*Q[..., 1, 0]; sq = np.sqrt(tr*tr-4*de)
            d = np.sqrt(np.angle((tr+sq)/2)**2+np.angle((tr-sq)/2)**2).min(1)+rw[j]+1e-7
            q = 4*((ag[j]+dg[j]+1e-7)**2+(af[j]+df[j]+1e-7)**2)+d*d < rho0**2; ok[nr[q]] = True; near = int(q.sum())
        bad[i[ok]] = False
    return C[:, bad], H[:, bad], ex[:, bad], near
LO = .9553  # < arccos(1/sqrt3)
def search8(rho0, CH=1 << 14, limit=1e99):
    hA = (HP-LO)/2; A = LO+hA; P = np.pi
    C = np.array([[A, P/8, A, P/8, P/4, P/4, P/4*(2*i+1), P/4*(2*j+1)] for i in range(4) for j in range(4)]).T; H = np.tile(np.array([hA, P/8, hA, P/8, P/4, P/4, P/4, P/4])[:, None], (1, 16))
    vol0 = 16*H[:, 0].prod(); st = [(C, H)]; ev = near = 0; t0 = last = time.time()
    while st and ev < limit:
        C, H = st.pop()
        while st and C.shape[1] < CH//2: c, h = st.pop(); C = np.concatenate([C, c], 1); H = np.concatenate([H, h], 1)
        if C.shape[1] > CH: st.append((C[:, CH:], H[:, CH:])); C = C[:, :CH]; H = H[:, :CH]
        ev += C.shape[1]; C, H, ex, n = step(C, H, rho0); near += n
        if time.time()-last > 60: last = time.time(); print(f"   ... {ev:.3e} boxes, {last-t0:.0f} s, open volume {sum(h.prod(0).sum() for c, h in st)/vol0:.4f}", file=sys.stderr, flush=True)
        if C.shape[1] == 0: continue
        ax = ex.argmax(0); i = np.arange(C.shape[1]); H = H.copy(); H[ax, i] /= 2; C1 = C.copy(); C1[ax, i] -= H[ax, i]; C2 = C.copy(); C2[ax, i] += H[ax, i]
        st.append((np.concatenate([C1, C2], 1), np.concatenate([H, H], 1)))
    return not st, ev, near, time.time()-t0
def config(a):
    g, G, _ = frame(a[0], a[1]); f, F, _ = frame(a[2], a[3]); G = np.array(G); F = np.array(F)     # G[k][i][n]
    U = np.einsum('bn,cn->nbc', g, f)+np.einsum('kbn,nkl,lcn->nbc', G, Wmat(a), F); return g.T, f.T, U
def Phi_direct(a, mm=m):
    g, f, U = config(a); n = len(g); K = np.zeros((n, 3, 3, 3, 3), complex)
    K[..., 0, 1] = K[..., 1, 0] = g[:, :, None]; K[..., 0, 2] = K[..., 2, 0] = f[:, None]; K[..., 1, 2] = U; K[..., 2, 1] = U.conj(); B = abs(U)**2
    return np.linalg.eigvalsh(K)[..., -1].sum((1, 2))+mm*(B*2*g[:, :, None]*f[:, None]*U.real-2/3*B*B).sum((1, 2))
def rot(a, b):
    c = a@b; w = np.outer(b, a)-np.outer(a, b); return np.eye(3)+w+w@w/(1+c)
def part_G(full):
    rng = np.random.default_rng(1); n = 20000; lo = np.array([LO, 0, LO, 0, 0, 0, 0, 0]); hi = np.array([HP, HP/2, HP, HP/2, HP, HP, 4*HP, 4*HP])
    a = lo[:, None]+(hi-lo)[:, None]*rng.random((8, n)); g, G, _ = frame(a[0], a[1]); f, F, _ = frame(a[2], a[3]); u = Phi_upper(a, g, G, f, F); d = Phi_direct(a)
    gg, ff, U = config(a); uni = abs(np.einsum('nbc,nbd->ncd', U.conj(), U)-np.eye(3)).max()+abs(np.einsum('nbc,nc->nb', U, ff)-gg).max()
    check("G1 kernel: U unitary, U f=g, value is an upper bound of a direct eigenvalue evaluation", uni < 1e-13 and (u-d).min() > -1e-12 and (u-d).max() < .2, f"0<=diff<={(u-d).max():.1e}, max Phi={d.max():.4f}")
    # geometry: p in box -> actual (theta,phi,|X|) never exceeds the radii
    w = -9.
    for _ in range(3000):
        h = (hi-lo)*rng.random(8)*10**rng.uniform(-3, -.7); c = lo+h+(hi-lo-2*h)*rng.random(8); p = c+h*rng.choice([-1., 1., rng.uniform(-1, 1)], 8)
        _, dg, df, rw, x, *_ = radii(c[:, None], h[:, None]); (g1, g2), (f1, f2), (U1, U2) = config(np.stack([p, c], 1))
        Y = U1.conj().T@rot(g1, g2).T@U2@rot(f1, f2); xa = np.linalg.norm(np.angle(np.linalg.eigvals(Y)))
        w = max(w, np.arccos(min(1, g1@g2))-dg[0]-2e-8, np.arccos(min(1, f1@f2))-df[0]-2e-8, (xa-x[0]) if x[0] < 2 else -9)
    check("G2 box radii bound the true displacements (random test)", w <= 1e-7, f"largest excess {w:.2e}")
    # controls at the maximum M
    th = np.arccos(Q3); W = WM[0]; al = np.angle(np.linalg.det(W))/2; V = W*np.exp(-1j*al)
    if al < 0: al += np.pi; V = -V
    if al > HP: W = W.conj(); al = np.pi-al; V = W*np.exp(-1j*al)
    cM = np.array([th, HP/2, th, HP/2, al, np.arctan2(abs(V[1, 0]), abs(V[0, 0])), np.angle(V[0, 0]) % (4*HP), np.angle(V[1, 0]) % (4*HP)])[:, None]; hM = np.full((8, 1), 1e-5)
    v = Phi_direct(cM)[0]; check("G3 Phi(M)=T0 in the search coordinates", abs(v-T0) < 1e-12*100, f"{v:.12f}")
    control("a box at M passes the curvature test", step(cM, hM, 0.)[0].shape[1] == 0); control("Phi <= T0-0.001", v <= T0-.001)
    check("G4 the same box is removed by the local lemma", step(cM, hM, RHO0)[0].shape[1] == 0)
    s = np.linspace(-.1, .1, 2001); line = lambda mm: max(Phi_line(t, mm) for t in s)
    check("G5 Phi<=T0 on a line through M (the direction that fixes m)", line(m) <= T0+1e-12); control("Phi <= T0 with m=0.70", line(.70) <= T0+1e-9, f"max {line(.70):.6f}")
    if full:
        ok, ev, near, sec = search8(RHO0); check("G6 GLOBAL SEARCH: Phi<=T0 on the whole 8-dimensional domain", ok, f"{ev} boxes, {near} local boxes, {sec:.0f} s")
def Phi_line(t, mm):
    z = np.exp(-1j*np.pi/6); U = (np.full((3, 3), z)+(1j-z)*np.eye(3))*Q3; J = np.full((3, 3), 1/3); U = J+np.exp(1j*t)*(U-J); B = abs(U)**2; K = np.zeros((3, 3, 3, 3), complex)
    K[..., 0, 1] = K[..., 1, 0] = K[..., 0, 2] = K[..., 2, 0] = Q3; K[..., 1, 2] = U; K[..., 2, 1] = U.conj()
    return np.linalg.eigvalsh(K)[..., -1].sum()+mm*(B*2/3*U.real-2/3*B*B).sum()

# ---------------------------------------------------------------- main
if __name__ == "__main__":
    full = "--no-global" not in sys.argv
    print("PC-91240 verifier; numpy", np.__version__, "mpmath", mp.__version__, "one thread")
    part_A(); part_B(); part_C(); part_D(); part_E(); part_G(full)
    print(f"time {time.time()-t00:.0f} s")
    if fails: print("RESULT: FAILED:", fails); sys.exit(1)
    if not full: print("RESULT: INCOMPLETE (global search [G6] skipped)"); sys.exit(2)
    print("RESULT: ALL CHECKS PASSED"); sys.exit(0)
