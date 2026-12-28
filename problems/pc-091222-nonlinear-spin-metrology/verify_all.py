#!/usr/bin/env python3
"""Certified verifier for OP-0045: N_* = 7.   Companion to proof.md.

Single-threaded, Python standard library only.  Exit code 0 iff every check passes.

Arithmetic used
  * Fraction / int            exact.
  * scaled integers (2^-100)  every sum carries an explicit error bound (class Dist).
  * Decimal, 50 digits        + - * / exp ln are correctly rounded (rel. error 1e-49 each).
                              Fewer than 1000 operations enter one inequality, no
                              cancellation loses more than 10 digits, and each strict
                              inequality is required to hold with margin >= 1e-9.
Binary floating point only proposes test points; no certified claim depends on it.
"""
import math, random, sys
from decimal import Decimal, getcontext
from fractions import Fraction as Fr
from math import comb
from operator import mul
getcontext().prec = 50
RESULTS = []
def report(name, ok, info=""):
    RESULTS.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + (("  | " + info) if info else ""), flush=True)

# ---------------------------------------------------------------------------
# Part A.  Finite range.  V_k = max_q Var_q(sgn(y)|y|^k), y = 1-2j/N, j~Bin(N,q).
#   Fixed point: value = integer / 2^P.  Tables carry error <= 4*(2*(N+1)+1) ulp < ERR.
#   Dist.ex returns an interval for E h, |h|<=1:  floors of the probabilities are
#   exact floors of rationals; `rem` = 1 - sum(floors) covers all rounding and the tail.
# ---------------------------------------------------------------------------
P = 100; ONE = 1 << P; S = 24; Q1 = 1 << S; ERR = 1 << 14
class Dist:
    def __init__(s,N):
        s.N=N; s.c={}
        g=[0]; x=0.05/N
        while x<0.5: g.append(int(x*Q1)); x*=1.15
        g.append(Q1//2)
        s.grid=g
        assert all(b>a for a,b in zip(g,g[1:]))
    def B(s,a,n):
        r=s.c.get((a,n))
        if r is None:
            b=Q1-a; out=[]; tot=0; sh=S*n-P; t=b**n; j=0
            while True:
                v=t>>sh if sh>=0 else t<<-sh
                out.append(v); tot+=v
                if ONE-tot < (1<<34) or j==n: break
                t=t*a*(n-j)//(b*(j+1)); j+=1
            r=(out,ONE-tot); s.c[(a,n)]=r
        return r
    def ex(s,L,a,n):
        B,rem=s.B(a,n); t=sum(map(mul,B,L))>>P; e=rem+ERR
        return t-e,t+e
class Fk:
    def __init__(s,N,k,f):
        s.N=N; s.k=k; s.f=f; s.g=g=[x*x>>P for x in f]
        s.df=df=[x-y for x,y in zip(f,f[1:])]; s.dg=dg=[x-y for x,y in zip(g,g[1:])]
        s.d2f=[x-y for x,y in zip(df,df[1:])]; s.d2g=[x-y for x,y in zip(dg,dg[1:])]
        s.c={}
    def at(s,D,a):
        r=s.c.get(a)
        if r is None:
            N=s.N
            m=D.ex(s.f,a,N); G=D.ex(s.g,a,N); r=s.c[a]=[m,G,None]
        return r
    def der(s,D,a):
        r=s.at(D,a)
        if r[2] is None:
            N=s.N; e=D.ex
            r[2]=(e(s.df,a,N-1),e(s.dg,a,N-1),e(s.d2f,a,N-2),e(s.d2g,a,N-2))
        return r
def vlo(m,G):
    M=max(abs(m[0]),abs(m[1])); return G[0]-(M*M>>P)-1
def check(D,F,T,stats=None,depthmax=12):
    """certify Var_q(f)<T/2^P for all q in [0,1/2]"""
    N=F.N; g=D.grid
    lo,hi=0,len(g)-1
    # left: V<=1-mu(q)^2 on [0,q]
    def left(i):
        m=F.at(D,g[i])[0][0]
        return m>0 and ONE-(m*m>>P)<T
    a,b=0,len(g)-1
    while b-a>1:
        c=(a+b)//2
        if left(c): a=c
        else: b=c
    lo=a
    a,b=0,len(g)-1
    def right(i): return F.at(D,g[i])[1][1]<T
    if right(b):
        while b-a>1:
            c=(a+b)//2
            if right(c): b=c
            else: a=c
        hi=b
    else: hi=len(g)-1
    st=[(g[i],g[i+1],0) for i in range(lo,hi)]
    n=0
    while st:
        x,y,d=st.pop(); n+=1
        L=F.at(D,x); R=F.at(D,y)
        mR=max(0,R[0][0])
        if L[1][1]-(mR*mR>>P)<T: continue
        c=(x+y)//2; h=max(c-x,y-c)
        C=F.der(D,c); m,G,(d1,e1,_,_)=C
        V=G[1]-((max(0,m[0])**2)>>P)+1
        if V<T:
            # V' = -N(E dg) + 2 N mu E df
            lo1=-e1[1]+((2*max(0,m[0])*max(0,d1[0]))>>P)-1
            hi1=-e1[0]+((2*m[1]*d1[1])>>P)+1
            s1=N*max(abs(lo1),abs(hi1))
            LL=F.der(D,x)[2]; RR=F.der(D,y)[2]
            d1R=max(0,RR[0][0]); d2R=max(0,RR[2][0])
            M=N*(N-1)*(LL[3][1]) - 2*(N*N*(d1R*d1R)>>P) - 2*(N*(N-1)*(mR*d2R)>>P)+4
            M=max(M,0)
            ub=V+(s1*h>>S)+(M*h*h>>(2*S+1))+2
            if ub<T: continue
        if d>=depthmax or y-x<2: return False,n
        st+= [(x,c,d+1),(c,y,d+1)]
    return True,n
def fopt(N,k,q0):
    # float optimum for V_k by golden section in log q
    ys=[(1-2*j/N) for j in range(N+1)]
    f=[abs(y)**k*(1 if y>=0 else -1) for y in ys]
    def V(q):
        r=q/(1-q);p=(1-q)**N;m=s=0;j=0
        acc=0
        while j<=N and 1-acc>1e-13:
            m+=p*f[j];s+=p*f[j]*f[j];acc+=p;p*=r*(N-j)/(j+1);j+=1
        return s-m*m
    a,b=q0*.6,min(.5,q0*1.4)
    G=(5**.5-1)/2; c=b-G*(b-a);d=a+G*(b-a);vc=V(c);vd=V(d)
    for _ in range(18):
        if vc>vd: b,d,vd=d,c,vc;c=b-G*(b-a);vc=V(c)
        else: a,c,vc=c,d,vd;d=a+G*(b-a);vd=V(d)
    return (a+b)/2

def sgn_table(N, mag): return [x if 2*j <= N else -x for j, x in enumerate(mag)]
def power_tables(N, kmax):
    mag = [ONE]*(N+1); ab = [abs(N-2*j) for j in range(N+1)]; tab = [mag]
    for _ in range(kmax):
        mag = [x*a//N for x, a in zip(mag, ab)]; tab.append(mag)
    return tab
def finite_range(N0, N1):
    """for N0<=N<N1, 1<=k<=N-1 certify R_k(N) < R_{k+2}(N) on the full separable class"""
    fails = []; pairs = cells = 0; slack = None
    for N in range(N0, N1):
        D = Dist(N); tab = power_tables(N, N+1); q = .3; qs = [0]*(N+2)
        for k in range(2, N+2): q = fopt(N, k, q); qs[k] = q
        for k in range(1, N):
            a = int(qs[k+2]*Q1); t2 = tab[k+2]
            h = sgn_table(N, t2) if k % 2 else t2          # true generator of power k+2
            T = vlo(D.ex(h, a, N), D.ex([x*x >> P for x in t2], a, N))
            if k % 2 == 0 and N % 2:                       # spectral widths, N odd, k even
                T = T*((N**k-1)*N*N)**2 // (N**(k+2)-1)**2
            if k == 1: ok, n = T*N > ONE, 0                # V_1 = 1/N exactly
            else:      ok, n = check(D, Fk(N, k, sgn_table(N, tab[k])), T-1)
            pairs += 1; cells += n
            if not ok: fails.append((N, k))
    return fails, pairs, cells

# ---------------------------------------------------------------------------
# Part B.  Decimal interval covers for N>=400 (Sections 6 and 7 of proof.md)
# ---------------------------------------------------------------------------
De = Decimal; MARG = De(10)**-9
def dexp(x): return x.exp()
def nb(k1, N0): return max(De(N0), (De("1.6")/k1)**2)      # least N allowed in a kappa box
def vbar(k0, N): return dexp(-2*k0 + 4/N)
def low(k1, N): return dexp(-1 - k1*N/(N-1))/2             # lower bound for V_k/kappa
def excluded(k0, k1, l0, l1, N0):
    """V(q) < V_k for every lambda in [l0,l1] (l1 <= N/10)"""
    N = nb(k1, N0); v = vbar(k0, N); c = (1-1/N)*(1-v)
    e2 = dexp(-De("0.9")*(N-1)*(1-v))
    return k1*l1*(1+v)/2*(dexp(-c*l0) + e2) < low(k1, N) - MARG
def step_ok(i, N, k1, l0):
    y = lambda s: 1 - 2*De(s)/N
    if y(i+2) <= 0: return False
    t = 1 - 2*De(i)/N/y(i+2)
    if t <= 0: return False
    G = dexp(k1/y(i+1))/(y(i-1)*y(i+1)) - y(i)*y(i+1)/2
    return i*(i+1)*G <= l0*(N-i)/2*(1-dexp(-k1))/k1*y(i)*t - MARG
def star(k0, k1, l0, l1, N0):
    """single-crossing range [0,I] and tail estimate (*)"""
    N = nb(k1, N0); I = 1
    while step_ok(I, N, k1, l0): I += 1
    if I < l1 + 1: return False
    u = dexp(-k0); L = l1/(1-l1/N); x = De(1)
    if I + 1 <= L*u: return False
    for s in range(1, I+1): x = x*L*u/s
    return x < De("0.24")*(1-u)*(dexp(l0*(1-u))-1) - MARG*x
def cover_A(N0, kstart=De("0.03"), kend=De("0.92"), depth=12):
    """every box: excluded, or lambda<0.89 with kappa>=0.1 (Lemma 6.1), or (*)"""
    st = []; k = kstart
    while k < kend:
        k2 = min(kend, k*De("1.1")); l = De(0); top = 1/k + 6
        while l < top:
            l2 = min(top, l + De("0.5")); st.append((k, k2, l, l2, 0)); l = l2
        k = k2
    cnt = [0, 0, 0]; minl = De(99)
    while st:
        k0, k1, l0, l1, d = st.pop()
        if excluded(k0, k1, l0, l1, N0): cnt[0] += 1; continue
        if k0 >= De("0.1") and l1 <= De("0.89"): cnt[1] += 1; continue
        if l0 > 0 and star(k0, k1, l0, l1, N0):
            cnt[2] += 1; minl = min(minl, l0); continue
        if d >= depth: return False, cnt, minl
        km = (k0+k1)/2; lm = (l0+l1)/2
        if d % 2: st += [(k0, km, l0, l1, d+1), (km, k1, l0, l1, d+1)]
        else:
            if k0 >= De("0.1") and l0 < De("0.89") < l1: lm = De("0.89")
            st += [(k0, k1, l0, lm, d+1), (k0, k1, lm, l1, d+1)]
    return True, cnt, minl
def cover_E(N0):
    """Lemma 5.1: lambda >= 1/kappa+6 is never optimal, kappa in [0.03,2]"""
    n = 200; r = (De(2)/De("0.03")).ln()/n
    for s in range(n):
        k0 = De("0.03")*dexp(r*s); k1 = De("0.03")*dexp(r*(s+1)); N = nb(k1, N0)
        v = vbar(k0, N); c = (1-1/N)*(1-v); l = 1/k1 + 6
        if not (c*l > 1 and De("0.9")*N*(1-v) > 1 and De("0.1")*N*(1-v) > De("1.01")): return False
        e2 = dexp(-De("0.9")*(N-1)*(1-v))
        a = k1*(1+v)/2*(l*dexp(-c*l) + N/10*e2)            # 1/kappa+6 <= lambda <= N/10
        b = k1*(1+v)*N/10*dexp(-c*N/10)                    # N/10 <= lambda <= N/2
        if not (a < low(k1, N) - MARG and b < low(k1, N) - MARG): return False
    return True
def cover_u(N0):
    """Lemma 6.2: mu <= 1.01 u impossible for u in [0.134,0.3990]"""
    n = 400; w = (De("0.3990")-De("0.134"))/n; N = De(N0); worst = De(9)
    for s in range(n):
        u0 = De("0.134")+w*s; u1 = u0+w; um = (u0+u1)/2
        kap = -u0.ln()                                     # u <= exp(-kappa)
        l = (2/(1+um)).ln()/(1-um)**2
        w1 = u1/(1-2/N); c = (1-2/N)*(1-w1)
        err = kap*w1**2*4*dexp(De(-2))/(c*c*N) + De(10)**-30
        X = De("1.01")*u1 + err
        if not X.ln()*(1-u1) < ((1+u0)/2).ln(): return False
        up = dexp(X.ln()*(1+u0)) - X*X + 2*err + De(10)**-30
        lo = dexp(-l*(1-u0**2) - l*l*(1-u0**2)**2/N) - dexp(-2*l*(1-u1)) \
             - 2*kap*l*l*(u1*u1/(1-2/N))**2/N
        worst = min(worst, lo-up)
    return worst > MARG, worst

# ---------------------------------------------------------------------------
# Part C.  Exact independent checks (Fractions)
# ---------------------------------------------------------------------------
def pb(ps):
    d = [Fr(1)]
    for p in ps:
        n = [Fr(0)]*(len(d)+1)
        for j, x in enumerate(d): n[j] += x*(1-p); n[j+1] += x*p
        d = n
    return d
def var_exact(d, f):
    m = sum(a*b for a, b in zip(d, f)); return sum(a*b*b for a, b in zip(d, f)) - m*m
def sgnpow(N, k): return [Fr(N-2*j, N)**k if k % 2 else abs(Fr(N-2*j, N))**k*(1 if 2*j <= N else -1) for j in range(N+1)]
def bern_max_lt(f, a, m, target):
    """exact: max_p Var f(a+Bin(m,p)) < target by rational Bernstein subdivision"""
    n = 2*m
    if m == 0: return Fr(0) < target
    A = [f[a+i] for i in range(m+1)]
    c = [Fr(0)]*(n+1)
    for i in range(m+1):
        for l in range(m+1):
            w = Fr(comb(m, i)*comb(m, l), comb(n, i+l))
            c[i+l] += w*(A[i]*A[i] + A[l]*A[l])/2 - w*A[i]*A[l]
    st = [(c, 0)]
    while st:
        b, d = st.pop()
        if max(b) < target: continue
        if d > 25 or max(b[0], b[-1]) >= target: return False
        L = [b[0]]; R = [b[-1]]; r = b
        while len(r) > 1:
            r = [(x+y)/2 for x, y in zip(r, r[1:])]; L.append(r[0]); R.append(r[-1])
        st += [(L, d+1), (R[::-1], d+1)]
    return True

def part_A():
    print("== A. finite range")
    fails, pairs, cells = finite_range(7, 400)
    report("A1 s_k(N)>s_{k+2}(N) for 7<=N<=399, 1<=k<=N-1 (all product states)", not fails,
           "pairs=%d cells=%d failures=%s" % (pairs, cells, fails[:3]))
    # failure at N=6
    D = Dist(6); tab = power_tables(6, 8)
    ok, n = check(D, Fk(6, 3, sgn_table(6, tab[3])), ONE//6)
    report("A2 V_3(6) < 1/6 = V_1(6), hence s_1(6) < s_3(6)", ok, "cells=%d" % n)
    f = [Fr(6-2*j, 6)**3 for j in range(7)]
    ok = all(bern_max_lt(f, a, m, Fr(1, 6)) for a in range(7) for m in range(7-a))
    report("A3 same, exact Bernstein over X=a+Bin(m,p), a+m<=6 (independent of Theorem 2)", ok)
    v = var_exact(pb([Fr(1386, 10000)]*6), f)
    report("A4 V_3(6) >= 0.1614 (so the ratio is resolved on both sides)", v > Fr(1614, 10000), "Var=%.8f" % float(v))
    # independent exact cross-check of the fixed-point engine
    good = True
    for N in (7, 8):
        for k in (1, 2, 3, 4):
            g = [Fr(N-2*j)**(k+2) for j in range(N+1)]; f = [Fr(N-2*j)**k for j in range(N+1)]
            w = lambda h: (max(h)-min(h))**2
            q = Fr(fopt(N, k+2, .15)).limit_denominator(1000)
            T = var_exact(pb([q]*N), g)/w(g)*w(f)
            good &= all(bern_max_lt(f, a, m, T) for a in range(N+1) for m in range(N+1-a))
    report("A5 exact rational re-proof of N=7,8, k=1..4 over all X=a+Bin(m,p)", good)

def part_B():
    print("== B. infinite range N>=400, 0.8 sqrt(N) <= k <= N   (kappa=2k/N, lambda=Nq)")
    report("B1 Lemma 5.1 cover: optimum has lambda < 1/kappa+6, kappa in [0.03,2]", cover_E(400))
    ok, cnt, ml = cover_A(400)
    report("B2 Section 6 cover, kappa in [0.03,0.92]", ok and ml >= De("0.5"),
           "boxes excluded=%d lemma6.1=%d star=%d, least lambda in (*)=%.3f" % (*cnt, ml))
    ok, w = cover_u(400)
    report("B3 Lemma 6.2 cover, kappa in [0.92,2]", ok, "least margin=%.5f" % w)
    # hand-made constants for kappa <= 0.03
    E = dexp; k = De("0.03"); N = (De("1.6")/k)**2
    h = (1-1/N)*(1-De("1.78125")*k); rhs = E(-1-k*N/(N-1))
    z1 = De(2)/3; z2 = De("1.6")
    e2 = E(-De("0.9")*De("0.94")*De("3.2")*N.sqrt())
    report("B4 kappa<=0.03: z<=2/3 and z>=1.6 excluded", h*z2 > 1 and
           z1*(E(-h*z1)+e2) < rhs-MARG and z2*E(-h*z2) + N*e2 < rhs-MARG and
           De("0.4")*(k*N)*E(1+k*N/(N-1))*E(-De("0.2")*De("0.946")*k*N) < De("0.001"))
    y = 1-2*(De("0.0338")+2/N)
    G = E(k/y)/y**2 - y**2/2
    lhs = De("0.25")*(1+1/De(96))*G
    r = De("2.56")/6*(1-De("0.0338"))*(1-k/2)*y*(1-2*De("0.0338")/y)
    report("B5 kappa<=0.03: single crossing up to I=floor(kappa^-1.5/2)+1", lhs < r-MARG,
           "%.4f < %.4f" % (lhs, r))
    ratio = E(De(1))*De("0.8")/(1-De("0.8")*k/De("2.56"))*2*k.sqrt()
    I0 = De("0.5")/(k*k.sqrt())
    report("B6 kappa<=0.03: tail estimate (*)", ratio < De("0.77") and
           E(ratio.ln()*I0) < De("0.24")*(1-E(-k))**2*z1/(2*k) - MARG, "ratio=%.4f I>=%.1f" % (ratio, I0))
    N = De(400); s = N.sqrt(); lam = De("0.625")*s+6
    q = lam/N; tau = (4*q)**(N/2); pi1 = De("0.006")*E(-De("1.05")*lam)
    report("B7 N=400: q<0.0463, far tail and even-power corrections negligible", q <= De("0.04625") and
           2*N**2*tau < De("0.0005")*pi1/N and
           4*tau + E(-De("0.8")*s*N.ln()) < De("0.001")*De("0.2")*pi1/N**3)

def part_C():
    print("== C. small powers k<=0.8 sqrt(N), N>=400, and large powers")
    E = dexp; N = De(400)
    # e N (V_{k+2} lower - V_k upper), worst case bounded monotonically (Section 4)
    d1 = De("2.5")-De("0.786")-De("0.5")-De("0.4725")
    d2 = De("2.5")-De("0.786")-De("0.0857")-(De("1.28")+De("5.6")/N.sqrt()+5/N)
    small = E(De(1))*De("0.64")*N*E(-De("0.045")*(N-1)) + De("2.01")*18/N**2 + E(De(1))*4*N*De(2)**(-400)
    report("C1 Section 4 budget 2<=k<=8 and 8<=k<=0.8 sqrt N", min(d1, d2) - small > De("0.05"),
           "%.4f %.4f minus %.6f" % (d1, d2, small))
    ok = True
    for N_ in (400, 1000, 10**4, 10**6):                   # direct evaluation as cross-check
        for k in range(2, int(.8*N_**.5)+1):
            k_ = De(k); M = De(N_); x = (2*k_-2)*(-(1-2/M).ln()); v = E(-x)
            up = 4*k_*k_/(E(De(1))*((M-1)*(1-v)+1))*(1+v)/2 + k_*k_*E(-De("0.045")*(M-1))
            n = k_+2; lo = n*E((n-1)*(1-1/n).ln())*E((2*k_+2)*(1-1/M).ln()) - 4*M*De(2)**(-N_)
            ok &= up*(1+De("2.01")/M**2) < lo
    report("C2 Section 4 inequality evaluated directly for N=400,1e3,1e4,1e6, all k", ok)
    report("C3 q in [0.35,0.5] excluded (Section 4)", 1 + De("0.64")*N*2*E(-De("0.02")*N) < De("1.66"))
    report("C4 k=1: (4/3)(1-1/N)^4 > 1 at N=400", Fr(4, 3)*Fr(399, 400)**4 > 1)
    u = E(De(-2)); v0 = (1-2*u-u*u)/4; v = E(De(-4)); q = De("0.225")
    a = (1-q+q*v)**7 + (q+(1-q)*v)**7; tau = (q+(1-q)*u)**7
    mu = (1-(1-4*(v0-2*tau)).sqrt())/2
    om = q/(1-q)
    report("C5 Section 7, odd powers k>=N>=7", a < v0-MARG and mu > De("1.01")*u and
           om**2*(mu+u)/(mu-u) < De("0.5") and om*(mu+De(7)**-7)/(mu-De(7)**-7) < De("0.5"),
           "%.5f<%.5f, mu>%.4f, u<%.4f" % (a, v0, mu, u))
    report("C6 Section 7, even powers k>=0.85N", E(De("-1.7")) < 1-(De(2)/3).sqrt()-MARG)

def part_D():
    print("== D. exact spot checks of the structural lemmas")
    rng = random.Random(45); ok1 = ok2 = ok3 = ok4 = ok5 = True
    for _ in range(300):
        N = rng.randint(3, 8); k = rng.randint(1, 7)
        f = sgnpow(N, k); ps = [Fr(rng.randint(0, 20), 20) for _ in range(N)]
        d = pb(ps); m = sum(a*b for a, b in zip(d, f))
        i, l = rng.sample(range(N), 2)
        if ps[i] > ps[l]: i, l = l, i
        T = pb([p for s, p in enumerate(ps) if s not in (i, l)])
        dpsi = [(f[t+1]-f[t])*(f[t+1]+f[t]-2*m) for t in range(N)]
        a = sum(x*dpsi[t] for t, x in enumerate(T)); b = sum(x*dpsi[t+1] for t, x in enumerate(T))
        ok1 &= (a < 0 or b > 0)                            # one-crossing step
        if ps[i] < ps[l]: ok1 &= not (a+ps[l]*(b-a) <= 0 <= a+ps[i]*(b-a))
        ok2 &= var_exact(d, [abs(x) for x in f]) <= var_exact(d, f)
        # thinning identity: d/dt E h = E[j(h(j-1)-h(j))] equals the sum of partials
        q = Fr(rng.randint(1, 9), 20); w = q/(1-q); d = pb([q]*N)
        W = [Fr(0)]*(N+2); U = [Fr(0)]*(N+2)
        for s in range(1, N+1): U[s] = s*d[s]*(f[s-1]-f[s])
        for s in range(N+1): W[s] = (U[s]+U[s+1])/2
        lhs = sum(s*d[s]*(f[s-1]**2-f[s]**2) for s in range(1, N+1))/2
        ok3 &= sum(W) == sum(U) and lhs == sum(W[s]*f[s] for s in range(N+1))
        for s in range(1, N):
            ok3 &= (s+1)*d[s+1] == (N-s)*w*d[s]
        e = pb([q]*(N-1)); df = [f[s]-f[s+1] for s in range(N)]
        lo = N*q*(1-q)*sum(x*y for x, y in zip(e, df))**2; hi = N*q*(1-q)*sum(x*y*y for x, y in zip(e, df))
        ok4 &= lo <= var_exact(d, f) <= hi
        M = (N-1)*(1-2*q)/N
        ok5 &= k < 2 or lo >= 4*Fr(k*k, N)*q*(1-q)*M**(2*k-2)
    report("D1 Theorem 2 (equal qubits optimal for monotone f): exchange step", ok1)
    report("D2 Var|f| <= Var f", ok2); report("D3 stationarity weights W_i", ok3)
    report("D4 projection and Efron-Stein bounds", ok4); report("D5 Jensen lower bound", ok5)
    # single crossing W_i/D_i, exact monotonicity on samples (float logs, illustrative only)
    bad = 0
    for N, k, lam in ((400, 16, 5), (400, 60, 2), (400, 180, 1), (3000, 60, 14)):
        w = lam/N/(1-lam/N); y = lambda i: 1-2*i/N; dd = lambda i: math.log(y(i-1)/y(i))
        I = 1
        while step_ok(I, De(N), De(2*k)/N, De(lam)): I += 1
        Psi = [(i*math.expm1(k*dd(i)) - (N-i)*w*math.expm1(-k*dd(i+1)))/-math.log(y(i)) for i in range(1, I+1)]
        bad += any(Psi[i] < Psi[i+1] for i in range(I-1))
    report("D6 Psi_i decreasing up to the certified I (illustration, floating point)", bad == 0)

def part_N():
    print("== N. negative controls (each corrupted input must be rejected)")
    report("N1 engine rejects the claim at N=6 and only for k=1", finite_range(6, 7)[0] == [(6, 1)])
    N = 50; k = 9; D = Dist(N); tab = power_tables(N, k); f = sgn_table(N, tab[k])
    a = int(fopt(N, k, .04)*Q1); T = vlo(D.ex(f, a, N), D.ex([x*x >> P for x in f], a, N))
    report("N2 upper bound below an attained variance is rejected", not check(D, Fk(N, k, f), T-1)[0])
    report("N3 upper bound 0.2% above the maximum is accepted", check(D, Fk(N, k, f), T*1002//1000)[0])
    report("N4 cover B2 fails when run with N>=60", not cover_A(60, depth=8)[0])
    report("N5 cover B3 fails when run with N>=20", not cover_u(20)[0])
    report("N6 crude even bound fails at k=0.8N", not dexp(De("-1.6")) < 1-(De(2)/3).sqrt())
    f = [Fr(0), Fr(0), Fr(1), Fr(0)]
    best = var_exact(pb([Fr(1), Fr(1, 2), Fr(1, 2)]), f)
    report("N7 Theorem 2 needs monotone f: unequal state beats every equal state",
           best == Fr(1, 4) and bern_max_lt(f, 0, 3, Fr(1, 4)))
    f = [Fr(6-2*j, 6)**3 for j in range(7)]
    report("N8 exact Bernstein test rejects target 0.1614", not bern_max_lt(f, 0, 6, Fr(1614, 10000)))
    fl = [Fr(7-2*j, 7) for j in range(8)]
    report("N9 reversed inequality R_3(7)<R_1(7) is refuted",
           var_exact(pb([Fr(13, 100)]*7), [x**3 for x in fl]) > Fr(1, 7))

if __name__ == "__main__":
    parts = dict(A=part_A, B=part_B, C=part_C, D=part_D, N=part_N)   # default: all
    sel = [a for a in sys.argv[1:] if a in parts] or list(parts)
    for a in sel: parts[a]()
    print("checks passed: %d/%d" % (sum(RESULTS), len(RESULTS)))
    print("RESULT: " + ("FAILURE" if not all(RESULTS) else "N_* = 7 certified (with proof.md)" if len(sel) == len(parts) else "partial run"))
    sys.exit(0 if all(RESULTS) else 1)
