#!/usr/bin/env python3
"""PC-4498 verifier. Standard library only, no network, one thread, deterministic.
Rigorous parts: fixed-point integers with explicit error bounds (comb-folded O-centre
spectrum), exact rationals (aliasing, least squares), rational enclosures of exp (LIQ).
Floating point is used only in items marked [float]."""
import cmath, math, sys
from fractions import Fraction as F
from math import isqrt

# ------------------------------------------------------------------ inputs
FCEO7   = F(-56_000_000)            # 7 f_CEO, f_CEO = -8 MHz              [Zhang24]
F0      = F(75_054_000)             # origin of the published f_rep axis   [Zhang24 Fig.2]
NU0     = F(2_020_407_000_000_000)  # Hz
LINES150 = {'a':F('283.847'),'b':F('298.727'),'c':F('446.895'),'d':F('530.918'),'e':F('693.98')} # MHz [Higgins25]
LINES293 = {'a':F('285.662'),'b':F('298.784'),'c':F('444.551'),'d':F('529.021'),'e':F('687.910')}
O_RT, T_RT, O_SLOPE = F('387.532'), F('294.7'), F('-0.00687')   # MHz, K, MHz/K [Morawetz26, Pimon26]
NG_MHZ, RATIO = F('-580.54'), F('0.57003')   # e Q_g V_zz/h for 3.11 b, -77.2 V/A^2; Q_e/Q_g
EA_EV, ATT, KB = 0.1319, 2.6e12, 8.617333e-5 # hop law k = ATT exp(-EA/kT)     [Pimon26]
TAU_J   = F(641)                    # s, comb-measured lifetime at 150 K   [Zhang24]
T_ON, T_CYC = F(400), F(600)        # s
S_O, S_D = F('34.8'), F('58.6')     # site shares in crystal X2, %         [Hiraki25 Table 1]
RHO_CW  = F('0.18')*1062/(F('0.14')*382)   # area(O)/area(d), CW absorption [Morawetz26 Table I]
TQ_O, TQ_D = F(107), F(394)         # s, site-resolved quenched lifetimes  [Hiraki25 Fig.3b, digitised]
TAU0    = F(618)                    # s                                     [Schaden25]
C10_148 = (F(402), F(52))           # s, C10, 148 nm, 0.2 mW, 148 K        [Schaden25 Fig.5, digitised]
X2_223  = (F(583), F(52))           # s, X2,  148 nm, 0.2 mW, 223 K        [same]
C10_293 = (F(207), F(52)); X2_293 = (F(553), F(51))
INT_RATIO = F(5,2)**2               # equal power 0.2 mW; spots 0.5 mm -> 0.2 mm
# Published full-range comb scan at 150(1) K, digitised from vector graphics of Zhang24 Fig.2:
# (f_rep - 75 054 000 Hz, mean counts/s)
SURVEY_D = [(F('7.9635'),['409.35','405.61']),(F('7.9724'),['412.78','411.73']),
            (F('7.9814'),['418.56','412.95']),(F('7.9903'),['441.36','436.02']),
            (F('7.9992'),['447.99','439.91']),(F('8.0081'),['414.03','409.89'])]
SURVEY_B = [(F('7.7228'),'413.7'),(F('7.7317'),'447.2'),(F('7.7407'),'429.5')]   # weakest pass over line b
RHO_CW_B = F('0.18')*1062/(F('0.36')*343)  # area(O)/area(b), CW absorption [Morawetz26 Table I]
SCAN_O = """8.0349 403.43 8.0438 403.82 8.0527 401.59 8.0616 405.07 8.0706 404.21 8.0795 405.24 8.0884 407.42
8.0974 404.24 8.1062 400.78 8.1151 403.04 8.1241 403.57 8.1330 400.34 8.1419 402.67 8.1508 405.46 8.1598 403.80
8.1686 401.47 8.1775 402.01 8.1865 403.87 8.1954 401.81 8.2043 402.94 8.2132 404.46 8.2221 403.99 8.2311 404.63
8.2399 403.40 8.2489 403.40 8.2577 403.09 8.2667 402.11 8.2756 402.13 8.2846 405.48 8.2935 404.65 8.3023 406.07
8.3112 408.67 8.3202 405.53 8.3291 402.28 8.3380 404.90 8.3470 408.62 8.3559 404.41 8.3648 404.87""".split()
SCAN_O = [(F(SCAN_O[i]),F(SCAN_O[i+1])) for i in range(0,len(SCAN_O),2)]
PEAKS_SEEN = {'a':F('7.1790'),'c':F('7.6575'),'b':F('7.7363'),'d':F('7.9986')}  # highest point of each strong peak

# ------------------------------------------------------------------ bookkeeping
FAILS=[]
def check(name, ok, detail=''):
    print(('PASS ' if ok else 'FAIL ')+name+(('  | '+detail) if detail else ''))
    if not ok: FAILS.append(name)
NEG=[]
def control(name, claim_survives, detail=''):
    """A mutation is caught if the claim no longer holds."""
    NEG.append(not claim_survives)
    print(('CAUGHT ' if not claim_survives else 'MISSED ')+name+(('  | '+detail) if detail else ''))

# ------------------------------------------------------------------ rational exp enclosure
def exp_iv(x):
    """lo<=exp(x)<=hi for rational x (Taylor after halving, outward rounding)."""
    x=F(x); n=0
    while abs(x)>F(1,2): x/=2; n+=1
    s=t=F(1)
    for j in range(1,31): t=t*x/j; s+=t
    r=F(1,2**90); lo,hi=s-r,s+r
    D=2**140
    for _ in range(n):
        lo,hi=F((lo*lo*D).__floor__(),D),F((hi*hi*D).__ceil__(),D)
    return lo,hi

# ------------------------------------------------------------------ A. comb aliasing (exact)
def frep_pos(nu_mhz, lo=F('5.65'), hi=F('8.40'), fceo7=FCEO7):
    nu=NU0+nu_mhz*10**6-fceo7; n0=round(nu/F0); out=[]
    for n in range(n0-4,n0+5):
        x=nu/n-F0
        if lo<=x<=hi: out.append(x)
    return out
def alias_ok(fceo7):
    return all(any(abs(x-PEAKS_SEEN[k])<F('0.006') for x in frep_pos(LINES150[k],fceo7=fceo7)) for k in 'abcd')

# ------------------------------------------------------------------ B. stochastic Liouville operator
P=160; ONE=1<<P
def pi_frac():
    def at(n):
        s=F(0); t=F(1,n); j=0
        while t>F(1,2**210): s+=(-1)**j*t/(2*j+1); t/=n*n; j+=1
        return s
    return 4*(4*at(5)-at(239))
PI=pi_frac()
def rsqrt(n): return F(isqrt(n<<420),1<<210)
def cm(a,b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def h111(twoI, nu):
    """nu/(4I(2I-1)) [3 (n.I)^2 - I(I+1)], n=(1,1,1)/sqrt3; exact up to 2^-200 sqrt errors."""
    I=F(twoI,2); N=twoI+1; m=[I-i for i in range(N)]
    S=[[(F(0),F(0))]*N for _ in range(N)]
    for i in range(N): S[i][i]=(m[i],F(0))
    for i in range(1,N):
        p2=I*(I+1)-m[i]*(m[i]+1); p=rsqrt(int(p2))/2
        S[i-1][i]=(p,-p); S[i][i-1]=(p,p)      # (Ix+Iy)_{+} = (1-i)/2 I+ , (1+i)/2 I-
    c=nu/(4*I*(2*I-1)); H=[]
    for i in range(N):
        row=[]
        for j in range(N):
            re=im=F(0)
            for l in range(max(0,i-1),min(N,i+2)):
                z=cm(S[i][l],S[l][j]); re+=z[0]; im+=z[1]
            row.append((c*(re-(I*(I+1) if i==j else 0)), c*im))
        H.append(row)
    return H
IDX=[(i,j) for i in range(4) for j in range(6)]
def generator(k, ng=NG_MHZ*10**6, tau=1/F(75_054_007), chi=(-1,-1,1)):
    """tau*M reduced to one orientation by the D2 symmetry (24x24), q=0 drive. Fractions (re,im)."""
    Hg=h111(5,ng); He=h111(3,ng*RATIO); M=[[(F(0),F(0))]*24 for _ in range(24)]
    for a,(i,j) in enumerate(IDX):
        for b,(p,q) in enumerate(IDX):
            re=im=F(0)
            if j==q: re+=He[i][p][0]; im+=He[i][p][1]
            if i==p: re-=Hg[q][j][0]; im-=Hg[q][j][1]
            x,y=2*PI*im*tau, -2*PI*re*tau                 # -2 pi i * (re+i im)
            if a==b: x-=3*k*tau
            if p==3-i and q==5-j: x+=k*tau*(chi[0]*(-1)+chi[1]*(-1)**(p+q))   # C2x: phase -1 ; C2y
            if p==i and q==j:                                                 # C2z: exp(-i pi(m_e-m_g))
                x+=k*tau*chi[2]*(-1)**int((F(3,2)-i)-(F(5,2)-j))
            M[a][b]=(x,y)
    return M
def t_vec():
    w=[ (F(25,4)-(F(5,2)-j)**2) if F(5,2)-j==F(3,2)-i else F(0) for i,j in IDX]
    s=sum(w); return [F(isqrt(int(x/s*(1<<420))),1<<210) for x in w]     # unit vector

class Fix:
    """Sparse tau*M in fixed point. Every stored entry has error <= 2 ulp."""
    def __init__(s,M):
        s.rows=[]; R=0
        for r in M:
            row=[(b,round(z[0]*ONE),round(z[1]*ONE)) for b,z in enumerate(r) if abs(z[0])+abs(z[1])>F(1,2**150)]
            s.rows.append(row); R=max(R,sum(abs(x)+abs(y)+4 for _,x,y in row))
        s.R=(R>>P)+1; s.nnz=max(map(len,s.rows))+24
    def exp(s,v,ev):
        """exp(tau M) v ; v fixed-point complex list with sup error ev (ulp). Returns vector, error."""
        w=list(v); u=list(v); e=0; tot=0; j=0
        while True:
            j+=1; mx=max(abs(a)+abs(b) for a,b in u); nu=[]
            for row in s.rows:
                x=y=0
                for b,c,d in row:
                    p,q=u[b]; x+=c*p-d*q; y+=c*q+d*p
                nu.append(((x>>P)//j,(y>>P)//j))
            e=(s.R*e+((s.nnz*4*mx)>>P)+1)//j+6; tot+=e; u=nu
            w=[(a+c,b+d) for (a,b),(c,d) in zip(w,u)]
            mx=max(abs(a)+abs(b) for a,b in u)
            if j>2*s.R and mx<1000: tot+=2*(mx+e)+2; break
        return w, 5*ev+tot                                 # contraction: sup error grows by <= sqrt(24)<5
def fold_bound(k, m0=10, **kw):
    """Rigorous upper bound on 2*sum_{m>=1}|C(m tau)| >= max|S_fold/mean-1|. None if tail not certified."""
    fx=Fix(generator(k,**kw)); t=[(round(x*ONE),0) for x in t_vec()]; v,e=t,2; tot=F(0); C=[]
    for m in range(m0):
        v,e=fx.exp(v,e)
        re=sum(a[0]*b[0] for a,b in zip(t,v)); im=sum(a[0]*b[1] for a,b in zip(t,v))
        err=F(24*(e+4),ONE)
        mod=F(isqrt(re*re+im*im)+1,ONE*ONE)+err; C.append(mod); tot+=2*mod
    vn=F(isqrt(sum(a*a+b*b for a,b in v))+1,ONE)+F(5*e,ONE)
    cols=[]; ee=0
    for c in range(24):
        x,er=fx.exp([(ONE if r==c else 0,0) for r in range(24)],0); cols.append(x); ee=max(ee,er)
    for _ in range(3):                                      # A -> A^2 -> A^4 -> A^8 (cols[c][r])
        new=[]
        for c in range(24):
            col=[]
            for r in range(24):
                x=y=0
                for l in range(24):
                    a,b=cols[l][r]; p,q=cols[c][l]; x+=a*p-b*q; y+=a*q+b*p
                col.append((x>>P,y>>P))
            new.append(col)
        cols=new; ee=24*2*(2*ee+1)+ee*ee//ONE*24+2          # |entries|<=1 (contraction)
    g=F(isqrt(sum(a*a+b*b for col in cols for a,b in col))+1,ONE)+F(24*ee,ONE)
    if g>=1: return None,C,g
    tail=2*8*vn/(1-g)
    return tot+tail,C,g

# ---- [float] helpers: full 96-dimensional operator and line widths
def fl_reduced(k,tau=1.0,**kw):
    M=generator(F(k),tau=F(tau),**kw); return [[complex(float(a),float(b)) for a,b in r] for r in M]
def solve(A,b):
    n=len(b); A=[list(r)+[b[i]] for i,r in enumerate(A)]
    for i in range(n):
        p=max(range(i,n),key=lambda r:abs(A[r][i])); A[i],A[p]=A[p],A[i]
        for r in range(i+1,n):
            f=A[r][i]/A[i][i]
            if f:
                for c in range(i,n+1): A[r][c]-=f*A[i][c]
    x=[0]*n
    for i in reversed(range(n)): x[i]=(A[i][n]-sum(A[i][c]*x[c] for c in range(i+1,n)))/A[i][i]
    return x
TF=[float(x) for x in t_vec()]
def spec(M,nu,t=TF,norm=1.0):
    n=len(t); A=[[-M[a][b]-(2j*math.pi*nu if a==b else 0) for b in range(n)] for a in range(n)]
    return 2*sum(x*y for x,y in zip(t,solve(A,t))).real/norm
def full96(k):
    """Independent construction: H for the four axes from Cartesian spin matrices, explicit hops."""
    def cart(I):
        n=int(2*I+1); m=[I-i for i in range(n)]; Pm=[[0]*n for _ in range(n)]
        for i in range(1,n): Pm[i-1][i]=math.sqrt(I*(I+1)-m[i]*(m[i]+1))
        X=[[(Pm[i][j]+Pm[j][i])/2 for j in range(n)] for i in range(n)]
        Y=[[(Pm[i][j]-Pm[j][i])/2j for j in range(n)] for i in range(n)]
        Z=[[m[i] if i==j else 0 for j in range(n)] for i in range(n)]; return X,Y,Z
    def H(I,nu,d):
        X,Y,Z=cart(I); n=len(X); A=[[(d[0]*X[i][j]+d[1]*Y[i][j]+d[2]*Z[i][j])/math.sqrt(3) for j in range(n)] for i in range(n)]
        return [[nu/(4*I*(2*I-1))*(3*sum(A[i][l]*A[l][j] for l in range(n))-(I*(I+1) if i==j else 0)) for j in range(n)] for i in range(n)]
    ng=float(NG_MHZ)*1e6; M=[[0j]*96 for _ in range(96)]
    for o,d in enumerate(((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))):
        Hg,He=H(2.5,ng,d),H(1.5,ng*float(RATIO),d)
        for a,(i,j) in enumerate(IDX):
            for b,(p,q) in enumerate(IDX):
                v=(He[i][p] if j==q else 0)-(Hg[q][j] if i==p else 0); M[24*o+a][24*o+b]+=-2j*math.pi*v
            M[24*o+a][24*o+a]-=3*k
            for o2 in range(4):
                if o2!=o: M[24*o+a][24*o2+a]+=k
    return M
def hop(T): return ATT*math.exp(-EA_EV/KB/T)
def fwhm(k):
    M=fl_reduced(k); p=spec(M,0.0); lo,hi=0.0,6e7
    for _ in range(26):
        mid=(lo+hi)/2
        if spec(M,mid)>p/2: lo=mid
        else: hi=mid
    return 2*lo/1e6

# ------------------------------------------------------------------ C. exact least squares on the published scan
NM=F('26.91938')     # MHz of VUV shift per Hz of f_rep (mode number / 1e6)
STEP=F('0.0089')
def template(x,xc,W,r):
    s=F(0)
    for p in range(10):
        d=(x-p*STEP-xc)*NM; s+=r**p*(W/2)/(d*d+W*W/4)
    return F(round(s/PI*10**12),10**12)
def lsq(data,xc,W,r):
    """amplitude (counts/s MHz) and its variance; model: a + b x + A * Lorentzian with carry-over."""
    R=[(F(1),x-F('8.2'),template(x,xc,W,r),y) for x,y in data]
    A=[[sum(q[i]*q[j] for q in R) for j in range(3)] for i in range(3)]; b=[sum(q[i]*q[3] for q in R) for i in range(3)]
    p=solve(A,b); s2=sum((q[3]-sum(p[i]*q[i] for i in range(3)))**2 for q in R)/(len(R)-3)
    return p[2], s2*solve(A,[F(0),F(0),F(1)])[2], s2
W_STAT=F('1.36')     # MHz: 1.06 (static O line) + 0.30 (comb-limited resolution), Lorentzian sum
def upper95(data):
    """largest 95% one-sided limit over centre +-1.1 MHz and both carry-over extremes"""
    best=None
    for r in (F(0),F('0.392')):
        for d in range(-4,5):
            a,v,_=lsq(data,XO+d*F('0.01'),W_STAT,r); z=max(a,F(0))+F('1.645')*F(math.sqrt(float(v))).limit_denominator(10**9)
            if best is None or z>best: best=z
    return best
XO=frep_pos(O_RT+O_SLOPE*(150-T_RT))[-1]

# ------------------------------------------------------------------ D. LIQ rate equation
G=1/TAU_J
def yield_rel(q):
    """enclosure of F(q)=Y(q)/Y(0); Y=(1-exp(-(g+q)T))/(g+q)"""
    q=F(q)
    def Y(q):
        lo,hi=exp_iv(-(G+q)*T_ON); return (1-hi)/(G+q),(1-lo)/(G+q)
    a,b=Y(q),Y(F(0)); return a[0]/b[1],a[1]/b[0]
def q_mix(tau): return 1/tau-1/TAU0
def q_site_O(tau, frac_D, dt=200):
    """Upper-side solution q_O of f_O' e^{-q_O dt}+f_D e^{-q_O dt/R}=e^{-q_mix dt}; sites 3,4 treated as O-like."""
    R=(1/TQ_O-F(1,630))/(1/TQ_D-F(1,630)); tgt=math.exp(-float(q_mix(tau))*dt); lo,hi=0.0,1.0
    for _ in range(60):
        m=(lo+hi)/2
        if (1-frac_D)*math.exp(-m*dt)+frac_D*math.exp(-m*dt/float(R))>tgt: lo=m
        else: hi=m
    return F(hi).limit_denominator(10**9)
def predicted(q,rho=None,area=None):
    f=yield_rel(q)[0]; return (rho or RHO_CW)*(area or AREA_D)*f
def d_area(base=F(405)):
    """Drive-weighted area of line d in the weaker survey pass (minimum of the two passes)."""
    raw=sum(min(map(F,c))-base for _,c in SURVEY_D)*STEP*NM
    return raw*(1-exp_iv(-G*T_CYC)[1])                # remove carry-over sum 1/(1-r)
AREA_D=d_area()
def weak_expect(q):
    """expected O amplitude if the O window had the lowest sensitivity seen in any pass (line b, weak pass)"""
    raw=sum(F(c)-408 for _,c in SURVEY_B)*STEP*NM*(1-exp_iv(-G*T_CYC)[1])
    return RHO_CW_B*raw*yield_rel(q)[0]
def worst_z(pr,r):
    """smallest exclusion significance over a centre window of +-1.1 MHz"""
    out=[]
    for d in range(-4,5):
        a,v,_=lsq(SCAN_O,XO+d*F('0.01'),W_STAT,r); out.append(float(pr-a)/math.sqrt(v))
    return min(out)

def main():
    print('PC-4498 verification: LIQ versus motional collapse for the comb-dark O-centre'); print()
    print('A. Aliasing of the published 150 K comb scan (exact rationals)')
    pos={k:frep_pos(v) for k,v in LINES150.items()}
    print('   predicted f_rep-75054000 (Hz):',{k:[round(float(x),4) for x in v] for k,v in pos.items()})
    check('A1 lines a-d reproduce the four strong peaks within 6 mHz',alias_ok(FCEO7))
    check('A2 a narrow O line would lie inside the scan, >=6 MHz from every D line inside the scan',
          len(frep_pos(O_RT+O_SLOPE*(150-T_RT)))==1 and min(abs(XO-x) for v in pos.values() for x in v)*NM>6,
          'x_O=%.4f Hz'%float(XO))
    def gaps(o,lines):
        fr=F0+7; out={}
        for k,v in lines.items():
            d=((o-v)*10**6)%fr; out[k]=min(d,fr-d)/10**6
        return out
    g293=gaps(O_RT,LINES293); mn=min(g293[k] for k in 'abcd')
    check('A3 293 K: O is >=8 MHz (mod f_rep) from each scanned line a-d; published windows are 3 MHz wide',mn>8,'min %.3f MHz'%float(mn))
    check('A4 293 K: O aliases onto the unscanned line e within 0.2 MHz',g293['e']<F('0.2'),'%.3f MHz'%float(g293['e']))
    print()
    print('B. O-centre spectrum with fluorine hopping, folded by the comb')
    M0=fl_reduced(0.0); u=[sum(M0[a][b]*TF[b] for b in range(24)) for a in range(24)]
    rms=math.sqrt(sum(abs(x)**2 for x in u))/2/math.pi/1e6
    check('B1 [float] rms quadrupole spread = 72.1 MHz (published 72.10)',abs(rms-72.10)<0.1,'%.3f'%rms)
    k150=hop(150.0); M=fl_reduced(k150); MF=full96(k150); tf=TF*4
    dv=max(abs(spec(M,x)-spec(MF,x,tf,4.0))/spec(M,x) for x in (0.0,-3.1e7))
    check('B2 [float] 24-dim symmetry reduction equals the full 96-dim operator',dv<1e-9,'rel. diff < 1e-9')
    w293,w196,w473=fwhm(hop(293.0)),fwhm(hop(196.0)),fwhm(hop(473.0))
    check('B3 [float] widths: ~1.1 MHz at 293 K, ~15 MHz at 196 K, 0.16 MHz at 473 K (published)',
          1.0<w293<1.2 and 13<w196<17 and 0.14<w473<0.17,'%.2f / %.1f / %.3f MHz'%(w293,w196,w473))
    print('   Certified bound B(k) >= max |S_fold/mean - 1| :')
    B={}
    for T in (140,143,146,150,153,157,160,165,170):
        k=F(round(hop(float(T))/1e4)*10**4); b,C,g=fold_bound(k); B[T]=b
        print('   T=%d K  k=%.3e /s  B=%s  |C(tau)|<=%.4f  tail norm g=%.1e'%(T,float(k),'n/a' if b is None else '%.4f'%float(b),float(C[0]),float(g)))
    check('B4 rigorous: contrast at the 150 K hop rate < 0.19',B[150] is not None and B[150]<F('0.19'))
    check('B5 rigorous: contrast < 0.64 at all nine rates of the law between 140 and 170 K',all(b is not None and b<F('0.64') for b in B.values()))
    print()
    print('C. What the published scan allows at the O position')
    a,v,s2=lsq(SCAN_O,XO,W_STAT,F('0.392')); sg=math.sqrt(v); UL=upper95(SCAN_O)
    print('   line-d drive-weighted area %.2f ; area ratio O/d: CW %.2f, FWM %.2f'%(float(AREA_D),float(RHO_CW),float(S_O/(S_D*F('0.1481')))))
    print('   fitted O amplitude %.2f +- %.2f (counts/s MHz), point scatter %.2f counts/s, 95%% limit %.2f'%(float(a),sg,math.sqrt(s2),float(UL)))
    A0=predicted(0); check('C1 an unquenched static 1.06 MHz line is excluded by >15 sigma',(A0-a)>15*F(sg),'expected %.1f'%float(A0))
    zw=worst_z(weak_expect(0),F('0.392'))
    check('C1b stress: lowest pass sensitivity and centre free within 1.1 MHz still exclude it at >3 sigma',zw>3,'expected %.1f, %.1f sigma'%(float(weak_expect(0)),zw))
    raw=A0/(1-exp_iv(-G*T_CYC)[0]); ped=raw/(F0/10**6)
    check('C2 collapse alone: pedestal < 1.3 counts/s and structure < 0.25 counts/s at 150 K (<0.85 for 140-170 K)',
          ped<F('1.3') and ped*B[150]<F('0.25') and all(ped*b<F('0.85') for b in B.values()),
          'pedestal %.2f, structure <= %.2f'%(float(ped),float(ped*B[150])))
    print()
    print('D. What LIQ alone would do to a static 1.06 MHz O line')
    fD10,fDX=F('0.264'),S_D/100
    q={'X2 223 K (same crystal, warmer)':q_site_O(X2_223[0],float(fDX)),
       'C10 148 K central':q_site_O(C10_148[0],float(fD10)),
       'C10 148 K, lifetime -1 sigma':q_site_O(C10_148[0]-C10_148[1],float(fD10))}
    z={}; zw={}; zs={}; al,vl,_=lsq(SCAN_O,XO,W_STAT,F(0))
    print('   scenario                          q_O (1/s)  F(q)   expected | sigma: nominal, centre free, weakest pass')
    for n,qq in q.items():
        Q=qq*INT_RATIO; pr=predicted(Q); z[n]=float(pr-al)/math.sqrt(vl); zw[n]=worst_z(pr,F(0)); zs[n]=float(weak_expect(Q)-al)/math.sqrt(vl)
        print('   %-33s %.2e  %.3f  %5.1f    | %.1f  %.1f  %.1f'%(n,float(Q),float(yield_rel(Q)[0]),float(pr),z[n],zw[n],zs[n]))
    same='X2 223 K (same crystal, warmer)'
    check('D1 nominal sensitivity: LIQ alone leaves a >4 sigma line in all three scenarios',min(z.values())>4)
    check('D2 same-crystal LIQ rate: line still expected at >4 sigma under each single stress',min(z[same],zw[same],zs[same])>4)
    def hide(limit):
        lo,hi=F(0),F(1,2)
        for _ in range(40):
            m=(lo+hi)/2
            if predicted(m)>limit: lo=m
            else: hi=m
        return lo
    qh=hide(UL); qc=q['C10 148 K central']*INT_RATIO; qx=q[same]*INT_RATIO
    q0=hide(max(al,F(0))+F('1.645')*F(math.sqrt(vl)))
    print('   rate that hides the line: %.4f /s at the predicted centre, %.4f /s with the centre free'%(float(q0),float(qh)))
    check('D3 the centre-free hiding rate exceeds the C10-scaled rate >1.4x and the X2-scaled rate >8x',qh>F('1.4')*qc and qh>8*qx,
          'ratios %.1f and %.1f (predicted centre: %.1f and %.0f)'%(float(qh/qc),float(qh/qx),float(q0/qc),float(q0/qx)))
    z3=float(predicted(3*qc)-al)/math.sqrt(vl)
    print('   DECLARED GAP: C10-scaled LIQ is not excluded as sufficient under stress: weakest pass %.1f sigma, 3x intensity %.1f sigma'%(zs['C10 148 K central'],z3))
    print()
    print('E. Discriminating predictions (peak O / peak b in a comb scan at f_rep = 75.054 MHz) [float]')
    f=75.054; sb=0.3279; rat=float(S_O)/(float(S_D)*sb); pb=2/(math.pi*0.31)
    def foldpk(W): return 1/f/math.tanh(math.pi*W/2/f)
    qO={150:(float(qx),float(qc)),293:tuple(float(q_site_O(t[0],float(fr))*INT_RATIO) for t,fr in ((X2_293,fDX),(C10_293,fD10)))}
    r=[]
    for T in (229,260,293,350):
        W=0.958*math.pi*72.1e6**2/hop(float(T))/1e6+0.30; r.append(rat*foldpk(W)/pb); print('   T=%d K  O width %.2f MHz  ratio without LIQ %.3f'%(T,W,r[-1]))
    RQ=float((1/TQ_O-F(1,630))/(1/TQ_D-F(1,630)))
    def liq_ratio(q): 
        r0=lambda x: math.exp(-(600/641+400*x)); return float(yield_rel(F(q).limit_denominator(10**9))[0]/yield_rel(F(q/RQ).limit_denominator(10**9))[0])*(1-r0(q/RQ))/(1-r0(q))
    fac=[liq_ratio(x) for x in qO[293]]
    print('   LIQ factor on that ratio at 293 K: %.2f (X2-scaled) to %.2f (C10-scaled)'%tuple(fac))
    check('E1 collapse: O signal grows with temperature; LIQ: falls with temperature (opposite signs)',
          r==sorted(r) and qO[293][0]>qO[150][0] and qO[293][1]>qO[150][1])
    check('E2 at 293 K the O line survives LIQ at >0.03 of line b in both scalings',min(fac)*r[2]>0.03,'%.3f to %.3f'%(min(fac)*r[2],max(fac)*r[2]))
    print()
    print('F. Negative controls (each mutation must break a claim)')
    b,_,_=fold_bound(F(10**5)); control('N1 freeze the hops (k=1e5/s): contrast claim',b is not None and b<F('0.64'),'no certified bound' if b is None else 'B=%.2f'%float(b))
    b,_,_=fold_bound(F(14_000_000_000)); control('N2 use the 293 K hop rate: contrast claim',b is not None and b<F('0.64'),'no certified bound' if b is None else 'B=%.2f'%float(b))
    b,_,_=fold_bound(F(round(k150)),ng=F(-1_000_000)); control('N3 remove the field gradient: contrast claim',b is not None and b<F('0.64'),'no certified bound' if b is None else 'B=%.2f'%float(b))
    b,_,_=fold_bound(F(round(k150)),tau=1/F(750_540_070)); control('N4 ten times larger f_rep: contrast claim',b is not None and b<F('0.64'),'no certified bound' if b is None else 'B=%.2f'%float(b))
    control('N5 set f_CEO to zero: alias claim A1',alias_ok(F(0)))
    fake=[(x,y+A0*template(x,XO,W_STAT,F('0.392'))) for x,y in SCAN_O]; a2,v2,_=lsq(fake,XO,W_STAT,F('0.392'))
    control('N6 inject the unquenched line into the data: exclusion C1',(A0-a2)>15*F(math.sqrt(v2)),'fit %.1f'%float(a2))
    control('N7 raise the LIQ rate tenfold: insufficiency D1',float(predicted(10*qc)-al)/math.sqrt(vl)>4,'%.1f sigma'%(float(predicted(10*qc)-al)/math.sqrt(vl)))
    MW=fl_reduced(k150,chi=(1,1,1)); control('N8 wrong symmetry character: agreement B2',max(abs(spec(MW,x)-spec(MF,x,tf,4.0))/spec(MF,x,tf,4.0) for x in (0.0,-3.1e7))<1e-9)
    print()
    ok=not FAILS and all(NEG)
    print('checks failed: %d ; negative controls caught: %d/%d'%(len(FAILS),sum(NEG),len(NEG)))
    print('OVERALL: '+('PASS' if ok else 'FAIL')); return 0 if ok else 1
if __name__=='__main__': sys.exit(main())
