#!/usr/bin/env python3
"""Independent verifier for:  an exact equal-weight qubit 3-design has at least 23 gates.

    python -I -B verify_all.py          (Python >= 3.9 and numpy; no other package)

All decisive steps use exact rationals or int64 fixed-point arithmetic (unit 2^-28)
with every rounding error bounded outward.  numpy is used only as a container for
int64 vectors.  Floating point occurs in two places that carry no proof weight:
a starting guess for each root (then certified by an exact sign change) and the
random cross-check in part 5.  Section numbers refer to proof.md.
"""
import base64, itertools, json, math, sys, time, zlib
from fractions import Fraction as F
import numpy as np

COUNT = [0, 0]
def check(name, ok):
    COUNT[0 if ok else 1] += 1
    print(("PASS  " if ok else "FAIL  ") + name, flush=True)
def reject(name, accepted):
    check("negative control rejected: " + name, not accepted)

UN = 11520              # angle unit: pi/UN = 1/64 degree
DEG = 64
Q = 28
ONE = 1 << Q            # fixed point: integer X stands for X / 2^28
M2 = [e for e in itertools.product(range(7), repeat=2) if sum(e) <= 6 and sum(e) % 2 == 0]
M3 = [e for e in itertools.product(range(7), repeat=3) if sum(e) <= 6 and sum(e) % 2 == 0]
ALL = [e for e in itertools.product(range(7), repeat=3) if sum(e) <= 6]
IX = {e: i for i, e in enumerate(ALL)}
# ---------- rigorous tables
def pi_bounds(bits=120):
    one=1<<bits
    def atan_inv(n):
        s=0;t=one//n;k=0
        while t: s+=(-1)**k*(t//(2*k+1)); t//=n*n; k+=1
        return s,2*k+3     # value, error bound in ulps
    a,ea=atan_inv(5);b,eb=atan_inv(239)
    v=16*a-4*b;e=16*ea+4*eb
    return v-e,v+e
def cos_table(bits=120):
    lo,hi=pi_bounds(bits); one=1<<bits; out=[]
    for m in range(UN//2+1):
        x=lo*m//UN     # |x - true| <= (hi-lo)+1 ulps
        x2=x*x>>bits; t=one; s=0;k=0
        while t:
            s+=t if k%2==0 else -t
            t=(t*x2>>bits)//((2*k+1)*(2*k+2)); k+=1
        out.append(s)
    # total error far below 2^-100 (each step <=4 ulps, k<40, argument error<2^-110)
    return out+[-c for c in out[:-1][::-1]],bits
def K_int(X,q): # 32x^3-12x scaled by 2^(3q), x=X/2^q
    return 32*X**3-(12*X<<(2*q))
def rho_table():
    C,bits=cos_table(); T=np.zeros((3,UN+1),dtype=np.int64)
    # branch intervals: 0: x>=1/2-, increasing; 1: |x|<1/4 decreasing; 2: x<=-1/2+ increasing (K'=96x^2-12)
    for m in range(UN+1):
        c=C[m]/(1<<bits); f=math.acos(max(-1,min(1,-c/math.sqrt(2))))/3
        for i,sh in enumerate((0,1,-1)):
            X=round(math.cos(f-2*math.pi*sh/3)/math.sqrt(2)*ONE)
            tgt=-2*C[m]                       # scaled 2^bits
            v=[(K_int(X+d,Q)<<(bits-3*Q)) - tgt for d in (-1,1)]
            err=1<<20
            inc=i!=1
            if not (v[0]<-err and v[1]>err if inc else v[0]>err and v[1]<-err): raise ValueError('root not isolated')
            lo,hi={0:(4*ONE//10,7*ONE//10),1:(-ONE//4,ONE//4),2:(-7*ONE//10,-4*ONE//10)}[i]
            if not lo<X-1<X+1<hi: raise ValueError('wrong branch')
            T[i,m]=X
    return T
# ---------- polynomials : integer coefficient vectors over ALL
def dmat():
    n=len(ALL); D=[]
    for k in range(3):
        d=np.zeros((n,n),dtype=np.int64)
        for e,i in IX.items():
            if e[k]: f=list(e);f[k]-=1; d[IX[tuple(f)],i]=e[k]
        D.append(d)
    return D
DM=dmat()
PAIRS=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
class Poly:
    def __init__(s,c,big=False):         # value = sum c x^e
        # big=True: evaluate with unbounded Python integers
        s.c=np.asarray(c,dtype=np.int64); s.big=big
        g=[D@s.c for D in DM]; h=[DM[a]@g[b] for a,b in PAIRS]
        s.mat=np.stack([s.c]+g+h,1)
        # sup of third partial derivatives on |x|<=3/4
        s.T3=0
        for e,i in IX.items():
            d=sum(e)
            if d>=3 and s.c[i]:
                s.T3+=abs(int(s.c[i]))*max(math.prod(math.perm(e[k],q[k]) for k in range(3)) for q in itertools.product(range(4),repeat=3) if sum(q)==3)*F(3,4)**(d-3)
        s.T3=int(s.T3)+1
        if int(np.abs(s.mat).sum(0).max())>=2**(55 if big else 34): raise OverflowError
        if big: s.mat=s.mat.astype(object)
def monos(X):   # X int64 (n,3) scale 2^Q, |x|<=3/4 -> (n,84); error of each entry <=8 ulps
    pw=[]
    for k in range(3):
        p=[np.full(len(X),ONE,dtype=np.int64),X[:,k]]
        for _ in range(5): p.append(p[-1]*X[:,k]>>Q)
        pw.append(p)
    out=np.empty((len(X),len(ALL)),dtype=np.int64)
    xy={}
    for i,e in enumerate(ALL):
        if e[:2] not in xy: xy[e[:2]]=pw[0][e[0]]*pw[1][e[1]]>>Q
        out[:,i]=xy[e[:2]]*pw[2][e[2]]>>Q
    return out
def lower(P,X,R):
    """lower bound (units 2^-Q) of P on boxes centre X radius R (ints 2^-Q)"""
    if len(X)==0: return np.zeros(0,dtype=np.int64)
    if int((np.abs(X)+R).max())>3*ONE//4: raise ValueError("box leaves |x| <= 3/4")
    V=monos(X)
    if P.big: V=V.astype(object);R=R.astype(object)
    V=V@P.mat           # error of column k <= 8 * (l1 norm of column k)
    er=8*np.abs(P.mat).sum(0)
    if not P.big and (int(np.abs(V).max())//65536+int(er.max())+2)*int(R.max())>=1<<62: raise OverflowError
    if not P.big and P.T3*(int(R.sum(1).max())**3//ONE**2+3)>=1<<62: raise OverflowError
    r=[R[:,k] for k in range(3)]
    lo=V[:,0]-er[0]
    for k in range(3): lo=lo-(((np.abs(V[:,1+k])+er[1+k])>>16)+1)*r[k]//(ONE>>16)-1
    for j,(a,b) in enumerate(PAIRS):
        rr=(r[a]*r[b]>>Q)+1
        if a==b: # second-order term |h| r^2 / 2
            lo=lo-(((np.abs(V[:,4+j])+er[4+j])>>16)+1)*rr//(ONE>>16)//2-1
        else: lo=lo-(((np.abs(V[:,4+j])+er[4+j])>>16)+1)*rr//(ONE>>16)-1
    s=r[0]+r[1]+r[2]; s3=((s*s>>Q)+1)*s//ONE+1     # (sum r)^3
    return lo-(P.T3*s3)//6-1
def g3up(a,b,c,ra,rb,rc):   # upper bound of 1+2abc-a^2-b^2-c^2
    f=lambda x,y:x*y>>Q
    v=ONE+2*f(f(a,b),c)-f(a,a)-f(b,b)-f(c,c)
    g=f(np.abs(2*f(b,c)-2*a)+8,ra)+f(np.abs(2*f(a,c)-2*b)+8,rb)+f(np.abs(2*f(a,b)-2*c)+8,rc)
    s=ra+rb+rc
    return v+g+f(s,s)+24
def g4up(x,r):  # x: list of 6 arrays t=12,y=13,z=23,b=14,c=24,d=34
    f=lambda x,y:x*y>>Q
    t,y,z,b,c,d=x
    tri=[(0,1,2),(0,3,4),(1,3,5),(2,4,5)]; opp=[(0,5),(1,4),(2,3)]
    v=ONE-sum(f(q,q) for q in x)
    g=[-2*q for q in x]
    for (i,j,k) in tri:
        v=v+2*f(f(x[i],x[j]),x[k]); g[i]=g[i]+2*f(x[j],x[k]);g[j]=g[j]+2*f(x[i],x[k]);g[k]=g[k]+2*f(x[i],x[j])
    pr=[f(x[i],x[j]) for i,j in opp]
    for m,(i,j) in enumerate(opp):
        o=[pr[n] for n in range(3) if n!=m]
        v=v+f(pr[m],pr[m])-2*f(o[0],o[1])
        # d/dx_i of pr_m^2 = 2 pr_m x_j ; of -2 sum_{pairs} pr_m pr_n = -2 x_j (o0+o1)
        w=2*pr[m]-2*(o[0]+o[1]); g[i]=g[i]+f(w,x[j]); g[j]=g[j]+f(w,x[i])
    s=sum(r)
    return v+sum(f(np.abs(a)+32,q) for a,q in zip(g,r))+ (5*f(s,s)>>1)+64
# radii: |rho_1'|<=1/6, |rho_0'|,|rho_2'|<=3/32 per radian ; unit angle = pi/UN < 22/7/UN
LIP=[math.ceil(F(22,7)/UN*q*ONE)+1 for q in (F(3,32),F(1,6),F(3,32))]
LIPA=np.array(LIP,dtype=np.int64)

# ---- exact right-hand sides as integer polynomials
def pairings(idx):
    if not idx: yield []; return
    for k in range(1,len(idx)):
        for r in pairings(idx[1:k]+idx[k+1:]): yield [(idx[0],idx[k])]+r
SC=192
def rhs_matrix(M,n,Nn):
    """rows ALL, columns M : SC*( Nn*E[prod (r.r_i)^e_i] - sum_j prod G_ij^e_i ), G_12=v0,G_13=v1,G_23=v2"""
    var={(0,1):0,(0,2):1,(1,2):2}; B=np.zeros((len(ALL),len(M)),dtype=np.int64)
    for col,e in enumerate(M):
        idx=[i for i in range(n) for _ in range(e[i])]; m=len(idx)//2
        den=math.prod(4+2*k for k in range(m)); w=F(Nn*SC,den); 
        for P in pairings(idx):
            f=[0,0,0]
            for a,b in P:
                if a!=b: f[var[(a,b)]]+=1
            if w.denominator!=1: raise ValueError
            B[IX[tuple(f)],col]+=int(w)
        for j in range(n):
            f=[0,0,0]
            for i in range(n):
                if i!=j: f[var[(min(i,j),max(i,j))]]+=e[i]
            B[IX[tuple(f)],col]-=SC
    return B
def embed(c,M):
    v=np.zeros(len(ALL),dtype=np.int64)
    for x,e in zip(c,M): v[IX[tuple(e)+(0,)*(3-len(e))]]=x
    return v
def minus_rhs(B,c):
    """the polynomial -rhs (exact integer coefficients, scale SC)"""
    return Poly(-(B@c),True)
class Checker:
    def __init__(s,T): s.T=T
    def rho(s,br,ang): return s.T[br,np.abs(ang)]
    def split(s,C,H,rest,mask):
        """split selected cells along widest halvable axis; returns None if impossible"""
        C=C[mask];H=H[mask];R=[r[mask] for r in rest]
        Hh=np.where(H%2==0,H,0); ax=Hh.argmax(1); n=np.arange(len(H))
        if len(H) and Hh[n,ax].min()==0: return None,(C,H,R)
        h=H[n,ax]//2; H2=H.copy();H2[n,ax]=h; C1=C.copy();C1[n,ax]-=h;C2=C.copy();C2[n,ax]+=h
        return (np.r_[C1,C2],np.r_[H2,H2],[np.r_[r,r] for r in R]),None
    def neg_rhs(s,P,phi,th=None,i=0,j=0,depth=8):
        """P is minus the right-hand side; certify P > 0 at (t,y,z) for phi (and theta) in the given interval"""
        C=np.array([[sum(phi)//2,(sum(th)//2 if th else 0)]]);H=np.array([[(phi[1]-phi[0])//2,(th[1]-th[0])//2 if th else 0]])
        for _ in range(depth):
            t=s.rho(0,C[:,0]);z0=np.zeros_like(t)
            X=np.stack([t,s.rho(i,C[:,1]) if th else z0,s.rho(j,C[:,1]-C[:,0]) if th else z0],1)
            R=np.stack([H[:,0]*LIP[0]+1,H[:,1]*LIP[i]+1 if th else z0,(H[:,0]+H[:,1])*LIP[j]+1 if th else z0],1)
            s.n+=len(C)
            bad=lower(P,X,R)<=0
            if not bad.any(): return True
            r,_=s.split(C,H,[],bad)
            if r is None: return False
            C,H,_=r
        return False
    n=0
    def nonneg2(s,P,phi,i,j,th,depth=30):
        """certify q>0 for admissible third points in branch (i,j), theta in th"""
        w=th[1]-th[0]; C=np.array([[sum(phi)//2,sum(th)//2]]);H=np.array([[(phi[1]-phi[0])//2,w//2]]); tm=int(s.T[0,phi[1]])+1
        for _ in range(depth):
            t,y,z=s.rho(0,C[:,0]),s.rho(i,C[:,1]),s.rho(j,C[:,1]-C[:,0]); s.n+=len(C)
            r0,r1,r2=H[:,0]*LIP[0]+1,H[:,1]*LIP[i]+1,(H[:,0]+H[:,1])*LIP[j]+1
            k=(np.abs(y)-r1<=tm)&(np.abs(z)-r2<=tm); k&=g3up(t,y,z,r0,r1,r2)>=0
            C,H,y,z,r1,r2=[q[k] for q in (C,H,y,z,r1,r2)]
            if not len(C): return True,None
            z0=np.zeros_like(y); bad=lower(P,np.stack([y,z,z0],1),np.stack([r1,r2,z0],1))<=0
            if not bad.any(): return True,None
            r,f=s.split(C,H,[],bad)
            if r is None: return False,f
            C,H,_=r
        return False,(C,H,[])
    def nonneg3(s,P,phi,i,j,th,depth=30,wdeg=4):
        g=np.arange(wdeg*DEG//2,UN,wdeg*DEG); g4=np.tile(g,27); br=np.repeat(np.array(list(itertools.product(range(3),repeat=3))),len(g),0)
        n=len(g4); C=np.stack([np.full(n,sum(phi)//2),np.full(n,sum(th)//2),g4],1)
        H=np.stack([np.full(n,(phi[1]-phi[0])//2),np.full(n,(th[1]-th[0])//2),np.full(n,wdeg*DEG//2)],1); a,bb,c=br.T
        tm=int(s.T[0,phi[1]])+1
        for _ in range(depth):
            f,h,w=C.T; t,y,z=s.rho(0,f),s.rho(i,h),s.rho(j,h-f); b,cc,d=s.rho(a,w),s.rho(bb,w-f),s.rho(c,w-h); s.n+=len(C)
            Hf,Hh,Hw=H.T; rt,ry,rz=Hf*LIP[0]+1,Hh*LIP[i]+1,(Hf+Hh)*LIP[j]+1
            rb,rc,rd=Hw*LIPA[a]+1,(Hw+Hf)*LIPA[bb]+1,(Hw+Hh)*LIPA[c]+1
            k=(np.abs(b)-rb<=tm)&(np.abs(cc)-rc<=tm)&(np.abs(d)-rd<=tm)&(np.abs(y)-ry<=tm)&(np.abs(z)-rz<=tm)
            k&=(g3up(t,y,z,rt,ry,rz)>=0)&(g3up(t,b,cc,rt,rb,rc)>=0)&(g3up(y,b,d,ry,rb,rd)>=0)&(g3up(z,cc,d,rz,rc,rd)>=0)
            k&=g4up([t,y,z,b,cc,d],[rt,ry,rz,rb,rc,rd])>=0
            C,H,a,bb,c,b,cc,d,rb,rc,rd=[q[k] for q in (C,H,a,bb,c,b,cc,d,rb,rc,rd)]
            if not len(C): return True,None
            bad=lower(P,np.stack([b,cc,d],1),np.stack([rb,rc,rd],1))<=0
            if not bad.any(): return True,None
            r,fl=s.split(C,H,[a,bb,c],bad)
            if r is None: return False,fl
            C,H,(a,bb,c)=r
            if len(C)>400000: return False,(C,H,[a,bb,c])
        return False,(C,H,[a,bb,c])
CERT = (
    "c-qvx3z8%)jy1ZW2s0!Qg0+nO``^aZ5fKjIIG*m2S>1idZ0f77s*DE?LXY$KzyJF`B6<+<|9kvjvj406pb%mqPLC&LRb|S<?}$WLlOF%&`zH_n"
    "?iatakM{rU|Lv37hofY_jU`a3_I^~dP+fgeCe4e#eE;OX`lPl7{y!s04EUrmmK?(3lcqv7uGaMRlmF_I;{A*LmW47$d%sjvYFvHN6l<o%Cw=|o"
    "zxt%*K^*M2Pgeh=B}lX_@vM?+R{H=f_5otT-$bsqo>5~?#a@hSReAjkYk9<+V<vkX%Ef+9_@|U|EW?MlmlZ06e-k6#@EJoA`-XTU#Y^L3@q-_d"
    "AK4y|1p8gK55&nH`y&R<SVp!#d_?=q<?$?bL>_qBk7p7)MeUErU!Tl1@%w+oWT)x%d$QfU{RKs>*j9D>qxVnD|KsyN_BBI%#A>_pDU8n$>@@6t"
    "P=o5{A02$slXs+CYC8N#ITt*~6!gI{sbc5Z659IZ^k6^BYLB57wS`nIj4z%wK3LfIR<&Q1Z5ize*qXC_kDnIc{h@4w+Ut<uoe-*QJJgbnew-tf"
    "Y2hrK;Ms;?Ph1k>V`BABgb!J;(cUj*`|ro)WBZP_KkQW#?Us)--s|(vY|GW%C$gO)`Tw=k!L|VzQT$n}eO8LWHtN$Bt@w}GX11k_qFB9LbMl?Z"
    "If$)wDhX#qYGI2)cF0Ar@V2&z$1`c~sUGEXs)CKf90adpQ9<$E{}&zzRQAaqob6*UCzjKV@>*J9v16O;+#YY*v;UA3-v1cc;m((j#BNpX>Dj|A"
    "Ne-W(ZO0Vk_(xN%+p%E@*rZ4AV;h<1^5?R3#j@I(Ci~YZ2K$7fd}&$n{OnhYOt+WS!dBgXO)B=F9$f6d_m?$f+f(+8`S`1gWWDk_QtS|?Auj$L"
    "jn<25D{8?YVY6^7Nv|xb1%8|s#G`&V`Pve%_HVtuSF?!pH4WkPEq37|;$D0InZ#j7TIRQX8(!}3tIKL@T5QJ_yF@I;<o&C$B9!k>UCjGGQ%~Q%"
    "TUA>cOBf>ARk8SI7RGRhsOoO@NhsQ}$s8^$>h)vANKI}Z!;f{fMYU@wieSAgf1QpjzVm(^aMN4Jy0(;8_P^hsc8eY_ti2WEwoaL*WwlF<Vv<Gd"
    "v)dwmv8)L<%`ey0E<w8;?MPr<iKeipI^DfifV7;T|Bc<`iN0Rf%y_I;E*vk9<%RYj*{;Yut*d9BmZToPer3-0*Y#Kbv2~>fzwRu{^^mx6%xA0d"
    "@%fVHRJU@@@mEHoR%Cj^%jv7e#a-~j8~^kp*M5BX^|g@gp0Zl-fm~~U_gi6{#CGry&@I=^di2_4$<h}=)e_2n$~0X4TK16;L{sc{d$y9xwy_me"
    "hlzJ6`u-y;(HU=TiNTd@>HGt|7SdL+CD?Y9Ql64iJ6?D%)KxMRGdbzw;`{IZN>%oW3YU!4uw$!qZ;#n04%4%blKAKctuB$>r?xi?*e#`mdz;rP"
    "ZmqmuPs`>|`dTWA)wGKg)l3!6XA5IH)ha{cvXAwV5+4Kz>bC`HV9&gUEXKYiPAaQV=;?)}uJ1jR`1l)H$&u^h$~pbv%$}vZ)pEP-XYjy}mgKdP"
    "wv4#jvHdLpqj({7Aw>zdFB-cq^>|5?INl0j*LIIZQ;y$s6E0pB2aAawL$HIFtWeqhnrrU6u-5eR1H>lL%V&Q4)w@ksKe;_e`o(wt+toyPpwHFB"
    "Qlj}9llPoF@w7iX>v25qeU9yfXCC`4J=$3e)_nbIr^?@~*MDYnwmx=79xo589PLXcrSf-+NhFB#C9Nvzh)nhBXD2I+->E!$XY#+Yny<zeqn(Jx"
    "SBwF{pH$J<t(LOjqn3zftkok4WxJq(5+0ZgBwGS2qP#i6LBtY9+uUpyNk!AwD#y>3yxNzyzo{t})Q6Uit9Oni+fFT8_lqrw!11@dyU=#`TN!2#"
    "n{4$GE=eA4HG93qjp<#|vt^>GZRtNiA)ej<2Y;j3G0b6KEwh%&XM2O<wNlt_!a7&P_JN0j939TFEVG5gGb(5&vhuZN3X&_zw)wwkd8JDG4@os("
    "wxLDu*HE_06uC~^=dZ~}K{{N-`;{qyd8oK;JK2^gf70?wXtrCa8_<Bybg4A;jwqqm-b*Ac*Lnz4rewyJv!bIJbNHe?n{vF|^C~igMUgnP4J-m&"
    "t|~6Hyu!nFNW|S}1=h6JkGDq*2c=lZ-?tD#(zEsynrwR9waK;3UJ}XAt7`YlaDRBO{qRH9R90W6rkXA+tF0;GPw>u+R-R5QO`Cy(M|S(G_(vVD"
    "ie48NTb$$72#kV?s7{?3ZF9liTiq@C7eU2t4^{eQ!^_9~_I%LcuR(@6h25H#oDj|iQ5ud&E&EKEf|h>4#k$B0FbkXp3FLc*i`GSXW@|beR=a@h"
    "_Qd=zp+K@f3_qse@9=Xw@3?vLTTRXOp)d;z7)igsL=pRX88N{&L7xy<A-kIl*^bq*jku_xF}|Ko4Fw;<S*=4;{!okeTBg+5)0&FrL3Nx*iSpxm"
    "_FFssCX;)frN`duvJ;FxsONPF$7>!7#?ZqQRp#(rqmKo!i;sNAvO4~<YxpOn#=f~7Zx^6B)$m$MTNm#Z_m(jd-uTDm<ML%>9{v3DwX{H_{8`#t"
    "Fq<YhtcvorB#A$LnRhQcTdnpG2OUJDK9&ykLyHz{Z;(;NiL($F^<?i`L17=%UPKNC#5L>!;%kt<JNi+>k84U&Io(^!dncOMZu7%FyoEJBYQx$}"
    "dWA2zt#QfN-QK^R{W;=MP1LSc|4){ffBe9h-P477nOc!pQsRr%>ihMJPcDayo>CyXHyzNz`%HpG+WinR-D_x<hX<@+VbikDd1}#yxfF+WVJr5I"
    "8``Xa7D-N0K!UPTT!0!5ATvKs2fXyPYpS=BEH4iTT*7*5TJrhA66<N?!K5@E_Osi@1RelI3RaHlS>wsRHu6l;dIb`}x%OAHcR?A*p3HD4SPKG%"
    "(sqdS0Xb<DU_K&h<y@#9@911p_{aThtA)eQ)xm2eQGBI`Ak!oU(5Z;`Q)2WlO}dq{>itFA`FeU}Q%U`r7jNnmfQC}8`@~eL@OQ}xMbcfEu_|5f"
    "5AKfssK|u$`e_yM4UsIyo@v`r=ewO(+n=H|<b_C|n5NBi^r|t%Ta&i`nMQW4yzjgMM@x3LbB7NxE|`Av0G@QO_sW&?Dab9NfisNxDS!2~Q3Tch"
    "=7Ju!vH`obtH)xL6_s|M*I0PKqbU8sSRi^I?Q)T}?pD@q=-lw7|5JTz#6Uobp8}wq<b>fB4sO*pLoX%9ho%y}u@Moe^ihND3(G@AL&AI!=)`J2"
    "ueRs1cVE!<+QHz9B?^c~_CEpTD<tZTG7Fqm(|@+I8R@CLXAiRY*N;r%f4;?Rt@iXaVPwPhAs6|X>Xv!1;P-a-<Jei<)mJ6YGjsb=+dB!)+wlq?"
    "{V~;IcP<BxyNMq=Hav&ki)UN9Rny28mibbHGNweI9c+~hV3F2~9c-Y_F236y0mf6dV)+Yzm!*a;u&|(eU;<R~KEnb^Du?BVw349Dra{F>-qfK#"
    "Y+=WYUTaSIQfm}&dn>tyzNM8d^gU`*{a)sw5qf=9qtIy!n`syjS>iV!((<@N(OMsFaFY5bO>A*IN39o|*mCfi`Fk9k=z==1jnXof0R32<`l*iI"
    "DN^fQ<fhc}1=@|!FS^{u=4zP+0I@T0Qzsw?P&yHXP?S5Li+P)(&2hl{;x!+msk9)aMkT+GN9YtvS)~3J>g5|SEJ^ySCbm878fi$7F%+Ost*m(3"
    "FWbtdIHAVL0Y<$ll;cK;o%X4RN<`xOkmG_Vz@Gyra5~zQIiUfNHOSQ_w(i;}|E`J6j_n8?kq)LzeRwCkiVh90A`@#Rc=I~=*gVu#51Z$P7x}-o"
    "G+@Dtz&td}H4XX(7JuZ$R=eE9qPjREf6~GR1;$BeNZG+P^HyLusoA)C4AoS>I7wv%H9G&X5cAg{Uy4D$jqe*{qK|OEW*gGA@QJp3HM*QwWJfJO"
    "#7}&xDnHz^tJL6&R<<SEq5h*@HY4r)EoQjq2X$*~)tF=pU@H1r$wttMp+`)rs`_uH0(MPH*foWv{>P^Rl;VyliNb0>L}aTF>&1=n0dbENF(@UC"
    "m-7z(0o!w_OJ|i~_!i?{xtx{2R^a8s*R=d0{|&-jtfcw?xW@p7Sn?#!?#SV)P2MBbzLzY^<I0bFN#5abBo)WDG_+TBM)8fWW#P&S*esp+VaqDv"
    "-q|fN?6zWcY&w#;lgCe`L&rM49gPiY<jV<$VriUz&~e*X8dHDf(AEJMGKB3kw81j+Elc08OkfWCTc|ZL=$W1X=66TexMkmal95Wj$rX44T2_x{"
    "D~h4Me>10BO-(+_Fk6FVK#kdF<ps(&Vy1D70|A%WzB!sK#ACuw4h*oEp6@Q^Os8u!5e_AV??)>XO9<zqmBL{?S}9mdiShKg5M~+d<aZk8@u$dP"
    ">CMp!iWzX6_ycK#4$r^p0JvfAS)wSi<<_{up{OwZYnnhD%8qMe6%3YhK)<g-7s0+?X+-R8=`FpoP%sydI}*e&ZhV5*%$8kQ)|7MH7aTtM`zl)&"
    "3vauB8?@Bl&Q#EXa*BHm<;$sx@bE1Y(fz4P;oL8z89ln@2V6k2cc{*HX!d_HREc%V6sMs|C(<%k8mfgpG`>DmDd$y<h5p`oqmr(}(myv*(3Jld"
    "hbq84Q*w9#+8crMZ}<V9L~#zR`SDfVcHEGYt<JEsPQVJtVRCC*gbt}^x#ak7rYe|EVPT&Ik`~B$Tgp@l=-9bNL{VGhlo3reDEYOJQ=noos#-4R"
    "A|G13NV9@IdflLbQ&w$AqU1d$D-nG}&8b?t%3Vq(I``{6R%xItXB3y=$V74t4-N5AV^0)p4-8!SssofuhLZGX9g@HIXQGijWZJD5?-B%ny0!#7"
    "$E&r;`<l%IC;fw~o$4^qkL2yTeKRv0CmU}~498?ye&#v@@zNkbP)b-i$oj>2r6ituw}dvscbWi%RLC|2)z##<4EHlgv#W6nHf;VKoSiJy3a^E2"
    "xmrYp$SI~vb1U_cs@=-NQ^kh+e!`+PUS3!`bRAU1kPN!a5!f%K3^O8#;`DV59Ql_M7Ej+St<Nt){}m+*^16t4_)hHk-Ra6gk?2@}#(r2%7X(@;"
    "E98F_+)lNm#pEg#zTd<|iMMK0=2+;8hC|Eg$fcKR?kH?-tY^DN*-KU$#x7HqYxPzgLDG3K4=5D(8_eFN<+h6!LP~kRGPa!%^Ci17NRD(bw*J9H"
    "z&2G`O$6Fhz_E%}OI7VvgW3(~*lgAT`DwR)qe;|(88J)&K91;aIrB6v;GbrsR^ZJYiG=Eu($KrIMeY^(5j(m1B#Kk%o1s*eza9zT*eK@kC~XO8"
    "PzsZ-0W)v9Rk@-;8$ueOrgW|Ej_0NEdNck)P_$g;oK9m0uYNyK=<gH5Vr~>Vo$_O0eNoXa@M#<YC0VuAa$s^EJ*%4i=d^qislI7aBN%h|+czNB"
    "BE0;JZA+wK*1NU*7@D1{c?;Sj4@tc#UNj9ipmyLJM3c~hkRs)~jrZ|ukdXh;kl-1oiS;dsL&__@$#O{Wmc)zKt1hlp^vjV;z*+rhw5O2%(<2v>"
    "u#<Q}o<8B;1BLL-#6=hzQ`_A%C}C-peM{K8iBG$<^36d3dGLKFHkg+Yct=#U-o167l?wl!g8}+ZU9??g^&}xx7nY(zP&y)X^0AWA+ft>t+@%&8"
    "MlM8$cut^3ct{af$=t_}79T|*;KzFtmx7DYzHOIU%*RdIv)Z^KyFep)xb(@jTT=?_&r|A_5%!6T-9CzTO~AeYU408L7AnB~s|{`Ds=D=**|25k"
    "L<g0IY;BvIFc`Ab*!vBf?=2xXQiw{m&@V9EmMc@eJ#2|uk6N;?&4{w7fqkj!abN%@5yDc?Q_xbbNyc?ni-x9Q>U)n}-#3sC7bUG`$9g>R1dz7m"
    "o$^@Ra549%18mv2%y_tRopjNJ7u87@(FY%M%D6>i@<PT+QKcAGjB#DmbN1Dpw-q`xsRkdV%1}JA@3Hp?VbWrB=sjjP@$Y9WM7eKol6nCX_#O|0"
    "husxoaVewu2as6b=#HY>CYH$HOO<o7Q6A+kp`5s#0F{*XWODzv$GkMOBV>^tlj{Q~=yCj#rgE#iS(W5i$C@2ewj>Or3&$7cV+B0*PL7syfw4N^"
    ">g-=%!uf|m;PHKs&*j-l&fz~k7XT&ND^>;Uay!?qx%SOi;8Vxp@MlK=0tDE;`pyu_wtS;!e<^l0Qq6JEtAiqY`Zr67WwftOP&L4vj87K(3<+EA"
    "E^{Txs8~?TqWSjKh(&li0f0yBn#f^$D`<BgjvKc$rydWI?zIKptB4f@KR}T(6)+dKF(DXM<a-qSstwi>()~iD4qV70=UR}T(Xvc~^=;z=hakt9"
    "r(J3>^RI*D)wO&LsvK46?gl8<EHMedHxh-Sb~|Rkl*lR`=P*5^Xd<5?sQ|pf#V0c{WbkL5EpA7rDaqCfK>fh}LGRe_U1&!FL1W3JV!y*AA=5Ue"
    "a_)+!K4m1gzXjI4YgUFHw*ARs1d}M9t&}C><VF{@Pn*1#6o~IOJ4H^}10DUkhl1DClROYzb&(Kd?t2P%%^BF~ldpm{B(mFUiuk29tvUToyNDz7"
    "iZ9>hwo}S5UdQtTC;NC!Lmi40jI5S@z@Qv|H>GmnLHgvYI9)r%s@M1`^CQ#vJr5|Sy_m~BgRb>BWKr>sspWJ`7u4JBLK!q-IMi?GVey<*wxg>M"
    "=qfS^HE~HYPY)rV&mrG}l{Yo;<L6Z9R23fta<3C}-p3|HNnB3+r~2(Nly7FnGi4<_TGrt{65FmOD2r5aSik^cB#mK0?#7QcuxMHp%99F04)F}d"
    "1t%hxix3`e!=SD&?jl#ZBD@`z$6%uV!IUcJJqP{W{7-GN;+3TWdtz5$pV?8ZQ^sm}O6<$dalufwdltj5{<aydzn`~`yQqww7qXhR=gvXNV8T92"
    "$v+DX6v?O5mB6KbvpYX#RIXL&GJA>kldxxorwjP0!J7<X(L%q_?YAwKuJHjckzy?V>yJaRLG9<99Aif;tTZr~t|9lP`IN&W^rifGhBZtttF8as"
    "c*?d7)vw=xYd)HIQMxmo8jvE|r}q}aG%VRb!P^HTiMM}=M54RFDPSRgF`J_NuO!0kQlJ`sF`UvQ^}E>=U7t-^8dtxi16lR)8RRUL2>*&$WfAqT"
    "{=>XOew@F+h^%}yn?j=|#5^+=g=WHn({S82@m`h!*d-4zRs!M=S)s)_)!PFqz!~ND6Ds?H$5PhA{2N2RYmOHXuBiTPQtp*Qu8?xJG;hG9WDLWP"
    "l58EQahHyuIMo*{wR~@=5~8IGb?CQq)|79~RD!z>QPOT2$OXty{HGkNtPuoHYZra~m`u4@Psr^BdKx7_+;EnrdE{O0Qje#5d#*}6b%*lN(o?(%"
    "%aX@&C274dnab<}ndvu^DW%(!DG*zZNI=D*Wyl8+yuz$DEB<h#j_AB7$Mymz{3_>G+s&Vy%MwQIQ;OdassfbhFk<fsDev7vxJ_$-J1W;du}HiJ"
    "hWeQD*`7dup;4<oz8qSpuQTqRkI@<4S;94)+@W2RF_+5DrD6;VQA9+?d4*&22PmQo(;=#<@V_SkRk}OobI>m4T4fem=8Vw?CrAgtqcXXSOIndZ"
    "CsOA&F0IY&u6H?V%VbAf@aI9ARE@LKU8ra*f4_{iKhK86zBT2;9YUe-?D-|qgHrbNkyGU#XWNTO#xU@BC#dKLK1*J;s3Q-O0cHDf#J23{iS$1="
    "=(D?FAw5!ZxMKgoB@di*zOM5Q$%>z|mlF0IFRoF}<sCEAe`(HVmrZbL)4&rJ{%+70eh~Aqw5>OWEELuH<)9Be41fR^n_7|A93K(e*!3R|``{Vw"
    "X2(>byI4oiLb+(ryM(Ho&hfQeLW$oE`_R!Fz}AxY*dRDB^ye0iKj8rJq)e=TJN0u534Xxn05GD#kPGsZE^4|Z=a!2B7#?#8mm7av-AWh!!8?Er"
    "gv=gR*wwKgN<OsH^M*r~rEc7f6`?v=B=lbPJ#re3cXZEYavp%K8Ini^6e(cP3pEN$B^`oe1&Kff-!3dS<gu#`We`B6eua?jltigja=E?UW?d7C"
    "v+{|Og;gt*lI8kp`!m~b#GRYHRR!Bq%yS*j0<+kUX-Q;M(>n0;vnP!qET(%@!ph;qUyI_P)=W_jkV<(aH@t~t;r`}2Dx3$DN#xY2H`#WK;i&`A"
    "tRUGEPH3RW^>X<_GZlFkM&1OPgeCZ8kU^~T5GqLwXVA}@YF&0V^XBzO14R%ci~Pli4O{M3_i5h`)P1iU6>apv>!KwC&GSK2yEKL(Mmd|NlKX=_"
    "T<!Ad^_@jE^cZcgCpwg$2UvHon`I4G8^D@1-0wYw?={Ul;fY`Ob6*>sM|DHs2!85K=T~n!xYD{CTL*Z2gKie<v8*nr`w$6uI<e}X_oe}F`Mx(@"
    ")6`yMguxq1RRc|jVwBT0ee))8MbqfkDKe^84+Cdv#RV18`uKfsTJ;=@xMc2K$$177>2HV=9OSFsbab6>T8+{m?K<#4^M0ayS*a@QV5pXo=6}|k"
    "wm`_o9QjK5=eLnqzw1py+ta-kavf4wtDiLPz1`k^kTek|<lMN(LUgwbj2Is~22|>e<?I*73JCsZ?iEtvy`}VZbY`SoFX-NL@#cez)9v91uo4W;"
    "Q8>nlfSDRro(gq;kJenTkSmVfs8IZib(CXz>obL8Ho*>7TVs5ifVg)sP#Ov`LLM#e90i>RnMO=xfBvYJ4cAqaU^I%zOXw#DzObjP1fji`6*FH{"
    "2Okp9PqZ5<IvlugU_0Js4qa`#zg9XlOKPscmaKy^GVP4g^e7ypm)ueUGFCr#rqQqJU4FD6s?UgJP|bJg@9JC)$Y;bJfMfYNenFn94wur#dbRQ~"
    "9crCr*eCDtQ%fvpy4{&}j2>_g#f^5XJ{j6icJ;}i)B$Q9a7XbRpfuYbJ-33yqlS(Wm=4ylD{}A9X9cHK?;2!9{EDeR(O7@kRYebu4n&3f<!g0r"
    "%*V0Od(#ddOSU@{qV5zY7yw7Wkx776My~^_D7?5(NJ?+))!y9&Ee(BT8MGTu8+9$qiacq{+u2h2qAeYC?+P#8g-<%c1ME#TT<uFY@Es;BesMfu"
    "Wa#F1z~Pl%=~94hpFjOmLz6g2T5^Q_SMk0Ar26-^$>B>uT-^55yJ$P@<P?72kp>`k)k_GSU-NEAH)&`FkOY3AcU!of)SL!`o%ln>#T_XbmFqQ_"
    "&;kaMG=I}?{wMuYAdzA60WqGje~W}izUfD&8qTr0LxILQ=kFZrnBq(3U!u#3${yxl7J3vIT!-+Fn$fAD79nD96(V&$UHz`NuTg$fdadEhR<u&5"
    "4&%nh#_YVKI50l)inI1HfQgIl&oR*+2luQI-5`qvGjkX@%AoZQ?)E^Dam#v1Np7B&z{zP2aR<%Zy8I>GPy}MoH^5Qna8*9b(&d%)joqI*@fy5Y"
    "VfVF!yKVg!_>;X?>f^j162=LU-?C}TO@Z0d0m2IVbS(o4!o9c`<0fdPvgJV=b4kN&i;%)77p5yR2*rh*`+YHW8em5Dta^GuG4ajrKD6oGnBJZt"
    "denset=+$PY)PviqYUi8EvTfy9L4_FfgpC{NBfWE4Z+FDga@ms2__`cGBo$IHUU~&(-NK5BDV6DPnA^d^?Gw3+RC2bJ-nhOmoQ>+eR}v!)+htS"
    "O2MT$R_mKITY%98{7Ebwsqh|(LnY@pOt|Rf>qUQIpMfIZV+)Mi$4X%nanSr(>BX_fwP8j9O{Kr=>L;gsJc@Ufvj77P9}>(uFiMPR^5}XBd?McR"
    "i2Ix|hMJa^LrNn<AWHuqAHs0g8~bUnPQsF1zH!_e<4nqXQWQLUF-^idtAsYT$ki1TV3L7^zIKKDtu=>237eU|z?@qyq2IRczVGXkUYj}qpLekC"
    "C`T>AjlLt4E;XUS<-qKB=sOPy{$~@qx)F3KM89uBQ#duM0|j2bZ9>NpSNly9I+X7K(&9FEbV<9Xzzr0NVx#z3JmtcyO_U{+f7FA{F)Sw5-NbzT"
    "8dCK;<sPhqYvC0gr6Pmu-N7ii=sHEJd{??hx@8W5n}*N~T}vwWJJ7jS`kM~)afV#7(l-rgG<y=dy3{KGHy^P4&D;5CS2jV8p9TK&Y;XcG&mCm<"
    "nP&#~(52p*y!&K{iXcae{H=*7+L6V5WQBW&ok#fG9ouAZ#w>^;F$)r3*X#BWvN+_oAm>xh2%DMc&nPq+q^Rr^>2c3ablOlBT8Mu{^g`DU?=l#`"
    "2GVp79nH~Ad5N!<m>Usmi@YBQb7Y?cKR`-#XniTl#nRht&4KX84t^CLm(a(RoOSD^Bhvy@jpTxE_iSffIUkN$!CUxD&7h{gfQ6OnUv`o;kq{Pw"
    "0t1_RLYLc@2DE(gA}q~GtB$I__UXe`f5B_xI0)9DgO&v+*ShK$k?o&}7XqpS*Sn@uvG(q>&I=O6ZgzpX2800GcgulEq`UG_%L84VT#JUYHbA@O"
    "O#}36-?6s)SXqwWR)3n12VhF95bM|>J(xDR#j?f;zL#{{Xtsw#gIvsj%~b0x8Q7FM+Mu*0prYy6{w(WaI|8rtP+%nkh8MPXdZ%t`NjjTx5k+`R"
    "Sx=K*?s%m<p`v2&egv1QyS}}24`<uJ(Vh6>{`=Yr<aBEp$?BXuG$2Y-TF-|gE&K5MGOUl2z;(bl$;k_FsgT)|bQ}EI2gTzfh|fhgf+71lqYkz1"
    "+n4WA(tfZe3%Re@HxwsS{W0W07Shty{p7kedn`SfY|B%b9b90cbbL&u@~yn-gDe7;u-&~N$Bgt{&S~1#F_u$`HhqXqQjNV7$Xpu6j(VokChas#"
    "LU$T6el`;C-A!QBo&S#KV87J4kk8B~xngcs(w!@UrL&|)9v>~WO+FFxOo9g-_N1P!VL{XH{a3wSMR^2-?Ql)&X=YYDHKn=_bNE61X89~+?ha{o"
    "Rq^JavG-fmn>-PK;!@tz2O3eW3r)KOZZ1EF9Hp{I_jMK|hi(g=${;$UlrOY9sR@EYl`{W#h$66<q=h0JNJ)u8_;N0nI#JAG(G8x6u53y7ihT>J"
    "r6qlIESyp0zo!RhZ#|60(W{pF%`7SA9~=pI5Jrdj+IK7wZldOv+%M)aK}c7;fSBdqvP9HvkO#s9P_+QL-{y$KpEx3vGkrOjD|I7*z#fWp@Tarf"
    "v!j$OAt>=@Tvkez|C}OHV1#JFs?-nT;K4+LT}F(g?D`Bq$e;HRBRdPR^yd05HBI+i$DPz@C6Zj8%*`SQXNqI&?qHV9B)+?vxuM^y<%89)T&jcO"
    "FGtFguBzK>@5`3sn|;rw3=8TO9eAHm2ury!Bx|MY?Zla?#JiK2W4>6u6!+moJuPS(gJF9<U4zsvk<!cRve)CPRU5;Gd%9jO?Jf@B+1vgur=b`l"
    "kAC53l;tFUFClNq8`WQ}=R)SD4`0$gtEN<x-&0P|c#vy8y=V#9=^6H!Ksn12qCF(oe!22sO%_Kn<|%eK@vjA0APZY2{t`d2QktBP923U++mus)"
    "VrVuvz;)P%gJ>~q5T(=*_Y@{*6tPS7*iUa8&T=B3B~lLKZJCwsB|01&(xhPz5@E@cO-6P@Rt-*-D{1Mz#I7D5;EQb+B*v(8rWDT2eSt|g(ygU>"
    "dVO$nox%h!T4{1bM4NO6)4`WP4c15cC8z!5XIAOM@Y#DM#FT!{TA(R$KKf%$IW^hto~M_1IlC<Gn+tEA=`?FTEozX`3<Cyrv3`*9b{r<JjZy<r"
    "yZy$~9bgZ1TOB9bL^_g#ZMa??b*9As@lj`zTz?sW;=mnt+Znw|Vgd-6$^cmqI&=kaZBa~=(|tq$@g*}f7@rLqemRBT5W{$OGrLI)gRzi~NmnVC"
    "CddevEii2*^#JEh0~pY%?4~_Lr~0ecW}ZOooeGTDikA581o_Ia=$yv1`ZoMI2>To$Gny=M1eK@UG2PIZ7;;Ojxg{dyhJ@O3ZbLErJH4{7!1Y{v"
    "A7GchnIR{;=Ttf-y|@pAr5CeI@d9{VM9vvZd1LxzcKntF_DV^=7$0XZttj$w8#L7ND*}^dm9NIfmiBOQP*Dd+>nEbwRT5+`J8|?bGA#{+cf#Za"
    "J$u6>DnCv>n_CwRowEo-6<CEIs|s*QbJtq%J(auA6PGxWqTJ)>&iq)=YV|eZPGAseGfT#RDLAQ@T%GI3@o}m;*H|IwRNGEXEHtA(dnq;S!IzA5"
    "8)G;5jkXq7B)w&%tVud+eX+}er>@M?hsRF;$`65ETN=FC3C{1&GBEYgOT4M5b@YiUw6sP+tdky~>viuy3>d;#l#dfFETy<Fmus#IyJYw`AZ_p4"
    "klo4+zP!is{fee(-Gmng@>c*C`%#>FkVYA9fW#8wWCgYpZ?VgyFjU*SF2^>k-Cl!vFQcYSmR|CAe%k<=9?usnv8Weskc4vF>YvGB0T!IHh>^G~"
    "YS*>-P<QjTpOg2krs>6ZYF;dXbpV{Cv=GYVn&V1diw2OVfX=-6Iuu>F9mbp|rO2-LNZ6dPL<HKdTm*nXVJEH#7d8Ie9YX!{;XzCJy^aa9V}}<z"
    "A&J9>?!q+a=fX9vQs-q?lrSdkgo&YSr?k2Pbq~9Pdih{}i0KHZcPzbHg?q=z^c^O#t0x`dcVxu{ooR{0Pn^8fcJFDOxc9PKTjB0RQ9O~CyhR5&"
    "c#P?xp6Zya4eK_{Az0;@gW9SXpU-qU+gA`b(9>*h!wt6gp96;7n0!xjsx+%pllI`bBP<U!)K8y=;Y`^F$F>NVn-%wQfK=Tyd?z0y5V^}Glr>vE"
    "@$M51d8w`9%*glIukJT$4&N?f+(R50+K5ow-qT)PD>=;WtBdKo5X<FHgLMAA6FtcR#YV|1yXKSo+1ly?AhsUSVes48vRE_DL8*s5yLcM)px~_F"
    "p0waeUDPURIj_^g$^?eT3G~O$qzQd%ci60XZD;XVh}WXVUi?Cfq=mbPR(UUDBf0zJ9b-Bf^_eMk0+p>60o<<n9KzsIEfB#8lM{f?Q%jGlUT@e%"
    "k@k5Yicl+`EN$qLYgP#a58Qj{((_+2XQ?*_!~n6y(_xA2IepV%TasgGNfY==G@7YZpC%ycZC?%spi;E{Ak$y=eTwXaF|H#nY_L38$l1jTW#hc<"
    "5?2^RyD{&;lT2Uu0<z=}18p7IN%;<h0k^ZWg#<Jeixva%(1IU)=q!Zd<s~M*oL1M-9?;EdbQIiyeJIXe7zDdG|5)r|UC|$<t5ConohWkR2?WPW"
    "xh0E9vO_LF&nE!XW!Fm`tVg})00I^bN)_&|lpPHU6{dxgLs|{nYuKxVvsl2aq4)6YwB~pL1d>xcvpwXj<&<?jTz!A07K(L56Af+1M;V~+O#4~Z"
    "RU$){Qvki)T%#voDBl$?7D*N4<rf4bO}MXG(_Mr0-@_K(LobJ057VbaA$>(C=D~>T=#!^m+#EvUQw4tc=sR~KM+}OpGtxQ^-GZcEmH_SDSdM?T"
    "n4171SlZsNL+{-&(hfz;`*a##@U&B%H0B?KLgP6Z>hreco<Gpw#_Z(IK*u+6)fG7}<P;y@G*T|miC?qB0>T1z4AdaEr>`<mUY@n=)sF0Tsb`Xi"
    "6n(7h`1Q}0s{8vQm$@^5vWyT-Dk9FkHA6Y{+=6DMCUTPqsrl~7r`kaQ$4rP%yh3)Wilr%gGCwkN8l`*iC2FXXv#jpxEV~{i&0S2@K{yPoSDM?*"
    "wXV$5(SWq&E0b;yh!tEir*9z(RjXVN5dx-0iEbO`>-m}(;?hp8Bnfg@9!#O^BeSJLoeF|!fGz(hhRP}zJ}L+?$m)@KL2f)nyyu9!&ZOz*P1Cex"
    "VotQe4@CXKo$N3osg|RmtL^mno_K>lGX4<Y4~ry^+JX~=KC3>EU>9hDS8W`Jkbo|X_S$G$K|~(Nkkq0U&YbX@453g4+MpjPC3i!&uUJ|dT{)p{"
    "msqpP2K{)+LAXMWhZkGgE$OD#fVPJ=pz7@f$7DVu@wLEpro*T%Luk8)FDRcdyMh=Orc*Q6XC=NYO+322LxP1a<H>M=l|?Y(J}BF{fw|WMA@c#1"
    "nVm{t@sX8hB{~Xqs3?QR{BsNuAH_kXr&m2;2*4kXW-RF^1Gdx@4IKZl!G$-P3Lfui*pYZ0o_2PZKtR<eI=V9gBd^fokQOL~LwgC29TGymjZ?7T"
    "s`t?!oN5T);}lQ}(eH2yX>?GaDx{ZS3J_YQGPLYc9KOhF{<`6`n`A{QzbCqf%BS;S>|OqE!4ztUUlH9A%4t+0V9t54G?Y(gc6}5M-@p{o{&txG"
    "rhf-hNRvn5EtrBN{R*aFtD{3hUIV-IW2Sv>R(Qdd%ekCF#4VZXAVk7Q1j$8-R}6aQaed{#;kl2Zx?4Ze&UW~g=5B`=dRa9LO)r;Mwr@Mwq(GyD"
    "N@Fe#9v1s4`^1sM42__rhkkUV2K580IfUz#Bz^=K@`+gu?Ye!x699fht`&v%8z4y0-E49PR=}hPC6;#GDDm=@+&`!fV)eKg6bH9!;ZHTE1~4b@"
    ">~QYd+4X{U8-`pHR>93s1C`0Rf>^F%6`D0J^9rSIS61O&qgK)Lwa+8*i0ckYc7(GB1}-1F8Oz@}s+RlkzEz+sdmwcj6qYP;4z)R7^irgFa^$!b"
    "tILAioVF)SScU<+c2ahT7Xx7-r0Y}RYp+&3DeuIXXHLBgwvZO+aM%vrJC{|1X52t)L;b=Uc{ILT(u=J+prsmEXAec}fEZlITUG`klxT0JWGBCN"
    ")dh$Fz5v8jFV5Nvui83Rs9d4sHIh`X5>xn?wIh>^F7pP<(4o7zcd>wUlLH(^(0gz7ErjBpnf+OM29qFt2^g4oUa^2INIsLbvjsuf?eft_snmjh"
    "WZx%+B^A{<q?yl{OSm9p=vP>kI*f^(@{YpRac-`)2HSHVoT0pBKwQacJ|K1k<4QDqy0rPo@EU5LQd~|c756>U{a2$H<;y{FfShX?99K9y%Zjoa"
    "p$y0{DDNH=Xz|#4GgZ3$SuCFB`Y|SU)2H0dbeV5?kOr6`;A$~J+(gnA)E<RHVn^!YCnpWd4w#8+tb3A4*zxb^UelM0h~5*Ly&WvngmEqQz;%#w"
    "ADP=;m}Y>0aLHklpvbAQ^PVeEQ=by&;KTOJ(N}TU)SLVQ3PA!65?6F}<xe{}xQF1~IqO5p$oTgyERA;=hR&PF8P5(Q$FKx`WImQsDQO<ICpkzs"
    "Ly?QqCF=Ob6JJEjaG->NOUAAT)dBWl;jCvz)!CkaXrAp8tA>Zjp#$}on$m!6z~tn+l<J~D$Uw)~lWwkRad10pF0)k9H&Ov1T%N@J^gke1@LoU2"
    "Dn6ngXjpdXbYTM2!?;ib=6CS>gVy8<N=<|Evi;-$CM0L*wDIr;YMnN4?&2K~L>8B*<_+NL=071HvOK=Qw+5{r%0v0;5+W{@+V#8fObetJP?~)R"
    "pcBNVFo6VQ3jThWDZn5q65k%a6t3@X_2A4pDX8=c494?yf37e{_PaFfMt8Y>fmncv!Ki^n1IZs2)8#T|Awkf`dtfd-NmbGaHg{|v4*^bnKquk;"
    "GGddaajU1M2*$lOv#;T~hJ$I>Up}L8T@nT#wtnIFz=e*Q;1frq9;0}&=4?vn$-<#Xm%HYiTp==ac_Jbwq@injR<qGeMtT<tHSZ@q72<R$^pj*o"
    "5Yq+Rf~MjAvoNw}`@jQHzT&HIe-t&`M=rdT(5p{4WfU!OMT(H(P3QvEQ}TwTuLH54F4fbA&;_3n;>x?+5c&^b7hYQEu*Tu=p)9ZEE9}Atd+_K-"
    "Edr(ihRZ*oUIz#gY|=YN+`X(U*7e;C6mPtXUa&9ycgy)2fRXbt-0c)b<bBv%>b~*9eCmVqOhx3}Q!|#!((?9dl#kB<T4A9KRV>%R0yPx=J6W2W"
    "a_ETY?3gv!h;OD=StmKK)+p(~M3fjDPOpnTppJXoOz@=&vF4R-+Q66TzP-t3se@TJEG%5Cu7&$3Kd3x2$KRa)9ehK!<y3w_7*w3x5XX|%mN*BR"
    "4o8$Q*l%E{><o`Qi*8O3X{+smPqIV28$pf>-hG1z>YmJ326J_3UQaTk(ktsi?qYMoeGlKAblcoxfuqX+%O|u0)T;6dg*J=!)m@(gxqCyjoJ8!b"
    "6@^fMt7`f*+qOuoO@07PkU9?EW2?`hPmo<qPo*M#6+kNMe)tYUP6G1|txHWGP1T7k9(k}i#({_T5}jt-$&=NrI}H(*7+1DvfztU!uW?05(k}7X"
    "{TPP(y5y3s<9*5m>wF_{y+lBX%)8mUqr8E-!0ppf#+-SU-wPZ@b<0XWZ%)p!K`xphMK`yEkD4#^AohkG-&8v0!!XIrZ_lTu?Qo`*!FO*tqK}kn"
    "N?#633ycV`ox$e;qG3OJhgxuq!)UzfQSs=;8k8i_{mFX`Dg38(7jQw<<=@G<RKCKAO*niAUhlB2tHC>3tMuVWIC`G(&|9(qL>_7==f4=d$0M*!"
    "cMDA84B#IO-no>8rTT#?%C)&WaB?z2d&<xlMKgD_MDlxn9*=w@50Jw@6PQO#`wfU87yeFS9^GY^^=2QcZB(eZ2S75#l|@Z{jfrDE4oA2VxwChm"
    "^;*%@s?67C@9eHO$bC<BWh&9nB`s7vbfw*uz8k%ZyX=899VHD-@dOJSH<wg^bi`rc+PY8nW-BBj)I;k$d&ezW)3DBH$dq)q)P;)9bRcrnUsVO0"
    "m-ql1beoK4t<t>^cI>;)$$Nl)XsJ+{<pI7>@nG{{ajM5!2398z9knzf>O*v`fr`0><;w$fG0(o&nZs-z$+Jp8b%m>a-=8fvJ*42<-Lu!-NFks1"
    ";VK8(!GB)b2U}hBArpXfBti2f4|Bq2v&IOGY>JJ=oMQM{XF*5MKFDJ-p)-<8%uD)?<*udDu{`=t+7<-1LpXz-F7VRpTz0s12GuUaMZrZ))h!28"
    "7l7_60cc5kQH{}U9R;qdI`(p~7GiPPd#iZ#M#@5CmQi43g-XUdq9Ly&<o8s~ESnxE+&r;T5Ly==lmSvcoiPt8n9w^MPfFHsvu^+qN_wwi_KCYU"
    "06iAeG}yv7>|x+OoU~;GpR<%CH<q!C^V@)~Cz1bAbMHOGE^s+fuj9bp5n{Jk(##jp3#qO|)-0<Aur(}%aJN41cy(h6P(MH*psr9;X4ZjBPsy8r"
    "R_u4hg@kz&$1u$)?Gda>>zq952M{LgtzBf$@y)5R4=L@&Aa2ThvacXfQ;MU>yY%o+<W1n3&Iu>y+}RHTHT2-=0|7!7>ay#>RhJu3u)jF$pNlgQ"
    "-9UDlv)k@iJ?7@P0+(mt9|Va7!&A|@@BC4D;I&in8g(!PoWE5CWQQaiD!Q=~-H$~p_Rhzy!ZA*E-HRIj*T)SR`x_nFps{{T-N{X0oCcC<bZn}*"
    "?VjqABajnt9Tt1BEgq4kg$Yvj?un)C-e8HXDvG_Uo$`0s1yH^Ln$Uj1T9|?*T8?gWI=Tkr*;_8^@kY<#GH}5*#Ww8BenHzl_Lg{bmdl*uVtOU5"
    "$&Z_taGubQ2E@{`zhMPK??LRKd~N)eQ%4yDT3js1AwW+^D+~?5685S3jm0ki3;HBY>s^9e&l%y%xA%Y{D)ka{0i!y0vJt!b(bOGOpB^K8xw$Ps"
    "T^7&S^#MuhdEH_61Vm9&o0^YJmeop9b1#8<&0;0}p&tDtX$oJGyS9RNN<f*8)tMVivilu0ng{L}+%Gv#y+>OsU^y}1rdr+V6hDw%ayFFHv-y0{"
    "?J(~Hl4xrnrL#&Hlhzepu>v*>71}+o&t+8hjqL**&3X}2Il$Fk*o+Ma0u~ok9fei^e*xf=oY@vf0>=Kp`2-m1puru)@-XM|@;6}0Lhk99R%UDb"
    "3L3>L&Bu_}wG{T2=Y|D|tTzWpP;IT}lGJ$wfdqiF>_5RTf>9TkFqW`yJ*cO^P?TqG=M2%`%fYB?^x3zu>>t0nzi>UB>WSY?FodeT3{lUuIz`vg"
    "=bXL<)9{Eid8R~z!BpkbRkRJjgKkB7v>;^bmuW101t}YxJSrOEK)1PG5T$9;UpOvReN2)@97~!#+S1_1Drk#<0J|3lf^YTC1B*F+fu+F|bi|jI"
    "0ZQ|Og364faiuYV42Bg|11u}dIAx&{E|3X>qabK-J8@lE<R)oQ``-uOEUuUl_E#-f;_qXfo$YGhG5LcoH^;v>C@-O`XQ4UqA(%!SP*bKGD|g~Y"
    "iLRL>QqNrs%A%}$s!Uyr#x7a;C_^)4agC>XY8I5@If)|C<-!?RSDewZC9ZHZcCie=D?8*~Vr9MQwV@*&<q+f5Bcg>+`mU|R*~cuL3+2cE9Eb)t"
    "4C#>Y3w;TqA&uv#4@)G|&}SjKZjV~Gr6YDSyWKfM3shx+$~s9DCoAY*IhVYKuUyc&?Xa`lQgf<PHh2z0e^yz26oLW@8d}%)2bFQU1k=sD)o)<n"
    "mrc_g{t5RM@)rOaE1xJF<7ceg2bv&zPjzE%K@ojw=P1Wv0zgjVPvI15T0FPPv3|x2j`3y0HaCqj^inNhSP6EJJ8pHaQ7fu(?+46^RTpVlEZ!}t"
    "T*{xJXV9+a9ef7bW;)QAfSm#Cm8Rl?;zTlnb8gt*DS5B&1QjNiNiIQt1D)XnPyzDuGS$?a_(DudG5${Dz3bwA0B3N-T`LmUd#%lp!Y*QWQ;z5`"
    "aL%o&ur-9NAw)evBrDWhz*9*L2_a}YHMvtK^$xh1Aa4I{``E4<aM}tw9d1Fbktf`Y1Ba<`#=Ff-_Fg^LkGXJ4{hU~7?rxox^Uo-CD9G+?mZSt;"
    ";bu}k$6;vF`nWYk>nGiB42Kf)vL4t#uM%k?TG0^jA|X$}87SE~Vhnt)!M10D3Dto$3zr#)R;4Qu(4N<>=45ucE68l*51tHp#G`Z6Ozhxc3f)ut"
    "*<kahKPsS@*}L!Cug`ReR4=GU0Y-%`kMgTmKjLOuw`h2&c!Zl_M0hY|Li_?a6HEC|182Y{UP)GfuY1bLNZ7?Pv~B#G(<R^x#<rZsv91gX(bR$Z"
    "V2C?aCYRr1J?!gFq7W3i+7E>k<?moKhx4dhR#FP}E=FMk&Lp2e3<U=dijzD{i2#SpO*WM7u4c%g?isE0&yX{}l>ex?#;=ewt^?q{SyBfBg|d$<"
    "H7$JX&>zLz6~u6KX5u77(+o-8g|c&QiCrhjt{l2v!@t~_$vIVLNpp-f{=74bt}ISc)~~=b7#w(Hwj!aAq7g3!9oHgb0AXE9=-A~o<Au4YC~|C9"
    "aRTlMZCF{2-A~q2Cr@{3viXFv>^JC{{f8Fu*&}s2WZ^RajorwP1Q+QNhbB4b7|%iG2>=?d3%kq@X%iY)3(rc;JRESZQiq&poTROlWp#23gwF<a"
    "L?)GL3x4VF^Vxz-D&LiG!0cSe%5MN!-)BGyf^kslelVXH8e|ce9@aQWC6Slk5GX<AqfP%qjz49|0}E}KO_$=+NJ;~ugWUfyeCH4gv4G>;GL;_*"
    "vzzi>!^4EBz>(U7vT1yZZb28C&Yx~i{sTjUJg&HDBqtrVv*)iN4;UH<{G)x#bO-#=MyLMn;BNc;9eXH|9*4yo^vtH9BJROd#ASqbi1||aaN?_Z"
    "<h}C9ag$(QQAOhA#sOOL@e@IVFBb^&c%Ln8CW*-bG=q9v1cnMujd~#79Tvm1(psGa6ojq6W%k^FaJsl7Q0bj5VRBM_ajhOclp}i{DkZMq$IL!y"
    "*P^HBnHWA?KPi2pXV3;vCqVWNl_ffdI_el3%Yo@qm9-!(0#6`^6guI85>X=nOpA!f#o<gPnjDP-gSaD5Iov<xI8~HM!3ng_0sfabpXLbzxc6yy"
    "&K^Dk_P%$foLNjhrLqipYNaH!2*{CCJN5IFSKJ;S!~y>7BX?I2c1$78-H^dRq{?!8t!p)cSDFC#Uq%jaIL)l}a18;|T5UucL6A%fMFAvbL+`x!"
    "aUQ@k$s$6<A`U`UPtZr4<^^yn)S)o&0UgK|L3=SiYg~L>9tq9`It`U6Q2bUr1sM*s?aHTswH1NTCP{Ui)`T<*suqna+z0DruM$jZ2G|FrrUhsP"
    "br9F&`A1EWU!coZtDSm|IEdtG-!-o&tmKd04i|R>QW#(vrPgodQv!yud0!njze0@Zhs+@5c*oN@=?xfC<~`^mIT$vfkux1uDv|*tv^xwSImJ;|"
    "2dnx|h0~Ea3s~{(0O#&N&s4s(&Eedpr(;43U#paPl4Q;Ui2cGU3P`JnG$CD3p|KM=z&?C5i(rRb#J==oG?Q_6XZ)jPp$Z{152k?875%{<SK#&Y"
    "%-$J}l?E8c=?_|c(-h|BLc~5r@S$GVZ^s;Fyi(+Y=2<;%tyD>qSVlf`H|>rkXuYF1h<2lL{jhx5-VAlAtEgo3?kcAXt%5>>#(VIt9dZ;50=yVl"
    "fP~eF2N;#Pih1X;rv`j*LgD6UQR^>6RNk=Apm&Qz3m;iN@iT<*2=+-89Zh)EVVfc!YJrxxl>CG13kdzBsbdsfQ0AGC1r}V^&!mg#F#B3b^h}7l"
    "=t_fwv%4nzjSkHTUo&SpT|%@(KEX548;5GM$S69l&<7^s-um-Qx6!3;&H!IscsJRK{BjXG$357FblG*$(iJ_LGOw21Fb_?L_>B-v8Rehg_B5o*"
    "CEOIE@#|fHgSIu&feBTI8w(>&poptnZZ2X9J~#qY_+Zx2s>HD*akx-XS>$+<DY~~0D`so}F<1EocxEJP#{)w1b?uZlb|wPHwXc3^D)Qk@g;vIS"
    "Q_ptYO6fy%woG$z$q@9g?BW%`5p>n_n3c<U4Z`V+o&o5i^7+Z9m}mi?@!yPYrgrYs5xa6z_P`b>obCWiQDwByN#E(vSXS-*6Fbt!R1}gF|9cP`"
    "yWMHTqvtN%e-lCz=v;@!-6pTPzLXT#eKOqNG6)s0-p3n6{uc-uCp=Og=cCpY*$Wded}z<MW;%5vvRJ~`C1_+6wBeMt=BfpC%;vWi1^LwWuK+aA"
    "<qRhaS#wIq_?ZSt*QR>0g?&(ZK7{whrHx|P-^|BAPDl}o(~lg&swwX0*zUXuM+}{({y;6!EKCCl(&YJQZ-m<ZL}JDeq+!V`_)N&n3rd9k4nAY$"
    "Zy4b-wiK1*A-Z>O=9tGWXTrY(B|A-Enf-hOfbBH3JS(oaT+{E+Grp_sSnnzR3W&Drww&D>MPgoAWS$?lN!ak+aeAX?;53DHB+@<GAh?{8ErZqG"
    "BF_3_DeSt$)$%*cQ&2Lp+CK)Ii^1RxO;M(1Pna+sgP6{Uo{9dLh~Q1{uaOm(ngBQKmM<1%9+u(yG!eQ9Y3hA;4z6AA#R=OJ6bZV+`=#eNS$2`a"
    "A{gE@ejcQT@1!<c84FGkAIND3<Qr#G{wfzt&@arJfwj=bhuMo8h=HRQP)oCi<*g=cJ~<d`&{#J|P5ZueIQ{%RD#$M2Xs+Sxj98(faU~m*YxoX_"
    "lvmZxG5w>)u&}yvWo(dv;(I-l_q`vE&ML0QR`Moy1i`Oaz=wklg&bJeP$9pvo|$%7Jv(6H_3qdKhj$J;HgW|-YL;C(cwuqLX;8T1*^Ic<A=Ake"
    "8zB>@#2i@frftA5g+aFB)w6d9QiCGFY(#3ubr$NAW4pG(0Gr~bDwp>5hVB-L5m8*ano)^Y&J!Ta=WQEumLb(Z`Wu+i$7DFJFnd0Yz62Wi03$KN"
    "G7WS?_q^+i(VKv<H&1ON&>x_Y5{Cm}h`}O~_}`+DlCD@_bGW$#Mshw}7(sW$O)3&|lzyskK|)@l4&7<x3(Xd4WWl;C@RZM4s%N<==?`WxVTJYi"
    "ES34#Vn=fM28q;UoyGYUqs~#-n{L}(dd^d_OTSQ=p)-S38AV6ox9z}%<9#ZTWv}O~J1bQ3g=NgVXxOBf`5PFLx1TlfM7N6WroDk*f%_cPC21i%"
    "`IIyr4Wc}X10j>K)phOuRO$^xmwKL&MP{Km2SIkA|27-rbiw})Mu7`yM;eN%ypzWqKuF=?*G0*)$4F)WXc1!(cGVUg?Krcpgb5-3Fy)!4IZ?Q%"
    "5}F9M5Xh{VbfKb>HLnCls_xZ3Em7dRNz$!g^2V<Yiv(E08;0b=PF8&+DD0Kt9wVo$GMGem8%b*+>m=vk;)}2j9%jvP;1fTU+%lrJ`E%+Bv)G7;"
    "6hpj8`U*`$G|EIglF1D?<l_YW`I0vRAYf(NO}t~h*{RwkobPqaKJ82qcsPf+560kBUD0t+w`OV^A&=;dP?#=dI2B~pW+Y^}3=W%&@UcD8az?R*"
    "-eg5I_fZtQWX>9EgGx9|JnK-@4~!nRJM$|lQ-{T2B3v?1+?K0zCn6A9VhjcZ&WtN1$Dd0tcJ0c3Bd9i$Wp%06p?eT(`Hq1Y1S9q;`#S>A!mF(*"
    "adST_?9YubKVRP09U3D$U|jH#v26}TZAjcx337uh*3_{<woe-#De@g{DL7kWCt?K8#K7DXZ<x7}((~BOM)$3-Zg4=(<O25zC<;Aua{U;rlmi`%"
    "kjGSSPv1XFyP}o+?~UlFVDvYva7wPRB)z^#?$b0N;~*;yEKs?#idMV(1SbF#2p3cf#?i+fva-ce3Hy6kx}Y+927yu*bh<ODsjYYJ;~nisB;tnK"
    "W2z#>uTFCtyL)+vV8x?8c1Z`4&W*AcZ>*s@&J~(Rz&b>CHP>bn&kMKBO6d%unbl=fQMTFsPIOUOs!$#37MF<<Ed!fGDV^FQz<OoG0MmvrY?F5="
    "1xiNj9>rmZ%H(5M)glAyfw$ONHzxZm31A8oJ{}A$X>{|g5EqHs==^jvB!D*|`2_XGkQmZY-Cd!&UM;$kBYDep1vMW_GoqI@1T(9S`4g#$))Y9J"
    "qx%g7<>}iYwaqk1&mj8Af(Dt2e_p%F1rvnWaP-c=ns%dIsJ6$dhEu%>xNF--IaL4U5_tiV9Xwvpt<8;>SPyW!wAhZSBiP=)*bX0;AkhJzs~6kS"
    "RZ~lHIxNB(u7!rrK?n%l_B%@8Rk8wfPKD1O^Mo{|8_@MVo(NzXy9+w#77!zM#*F9z*Uy!i#@Nco<NbS|CbK(Fe@Y_7{DzYD*$YIHR9&r1v6C<b"
    "McUKF${KFy*xt(08hc3DmB$=*K%I%2@>xM_d#y!*ILU&O>y%I<B5zBGT+Ianuk^^OE`VAX>|BNzTDr0+`m{_3!xzQF%p+tV;H$8EeW5u9IksAy"
    "k_lCQH=s^(ZnXhQL2ORNo^EbKG$J`&##HK>iRDs@vZp@{rN+?73^&+4h~0eI>CU#l3>d@kN*EozFaWz?ed-R2z>HS7{#h7tU@mBB!tDAHE4VB6"
    "E-3$Kwig6gp#9!EE1kkSL7d_>W;k0?vezKwvL6OQFec_31gYR6xpwV`cwq?#d|`4jifxeEq`TvI`MOr4<+d(?9gr|X8A1fOVMa0uX<xb2lW}AL"
    "cjh0*a`uB(b-RZ|$x|7~uCHjvdcPAb2$b}-P@LF{=IM5{ND(iAG_e+97l<>U$0*zuPaE~YS1!0p9Ec|mS8^L={+`D;me^_*ZJLceYd&??;*?aE"
    "cBigKS@srZmNv??6+^nU6$jnfpRYN)$KI>xKD3BcewtN3`Wa9LbxbC^kUO-NAY&23xyTu1;aRacfO%A%x8S9pF1*Ugl_Fi3@F}#l5y<t$0n^+<"
    "AGui3-@r7Xq{`Qku8@xJNLS~I!NSF#S!0_9XE`)8a)j&X2EMI+B6nKGpP<WQxpzrFpJ(i6myho7@|-W}TOSBPKz%YeWOH};REWPk&ROfihJ`zv"
    "4S%yM?LXkI=s#qTzY>kGxQYaZs2en)+)xPi|A4x-C_7Q?5;&>AGq~pr4T=2*%*J?(9N+%*ymen!w~W8+RBPaO{mo7csV;biu<Hyr9Tx%IR-wI9"
    "LL7We#C?r5pXz_?;ym|@o&Y-{AVJ&RN3LjIy4)K2JFSh`VQrat0*&@TL{g65!Cae2=*ifhV!4HKMFoO9K#{MYz~o_AF<n*}ENBXv!_85-1wbc="
    "hLQ(#i7T-W>)1F35dx`GM|wl{*xBiIy``Rd*2QXq6erZ(aSk|n6a|qRi|MMu4@^ldf2p(Xmv+ra2av%*=@k7J^9oCd{kE&FXTIO(X^ji90#J~`"
    "dGf5PzcH`0CzM>QBQH&V%GNZ0W8gr-0}lWVC*Yb#6pUT2MfdZ{9Dm?Ml~rk-^FEZb(hu<C)pbsT*EuGOQv-^o=H6wZRC3QrIPYA5OY3%JyLmKf"
    "WCBwr3<({b^^#APGG{r38x)~@H9lAXSXheMkw-JHQdb7Et(a~K?pZ|?{!(zyYiSI-pz+X)Y8Wu9*N55(U5*x%SWoL0&I|2}ub`z?Uk@!w8f{~{"
    "0ibQn7KZc!W|#yTIINPx`G7#HT%5wb7ZVF<4>$RU%|XLj>#%;4SiRj+LwzT>CKRHaD0TJ~uf=t4^jk+GheEr4j?a}Kk~xtEE4s)aP}LO+hCBJ0"
    "95}{h>FzM~+sg4eaS+uTaG3Chifypr++f4@u_f$P$~Z|1Q%^Ccxl21$GghD;z;e9=m1F;!%edjDIs(y$FtJD}U654;@O`!JLC5K<#9B|G!*!>-"
    "2bKl;KxpnMH!I@mVn7lVbYy$Ux4TV23&&P7Vti;D&ym9zRe4Pw?Z56gQECAt{zG@q?`^y8pg|AbG>onD1M?9rpUB}P_FQL?0U0z`V0%fPNA2Yl"
    "IZdh@wqZsC2~F5Q6@YE1ALvc2+zztu5NE(GcS*N5`JCZ&DiB6)cKjFM;jSWRtBJ)#g$iJrJ*XkVz%t!Ul)RIU0(lrXsrSf3O2fFAu0SrWlnb5d"
    "7V3A4`95>viX>%%875}_Jq6+T&r+!?$W|Cq3n=2Z9#Y~mU{0Jj8OEX$Ei`#dMA3AKajQFuc!=jcOlW{Cf!HM-qe5-N$SEaK=K<|WMdmgw$F&;d"
    "S{qq^17f%Q0<(VXLEnin3}Ztd?=g=~J4!qXY@(kkm)29mqzGA3ljqMLJz6=}Rt?SuFGO)6vz@0qB@H5HR=?MmnVLVbM0au6V6rk42{50pMK*oS"
    "SB60lsL4a>YazKh>Tlmj#CpSk8sLp*(l}KaO9j$r8wvk`BBZ4zEg1@&e<(jeZCnLD`2UPnHMBtX<r+I;$z$9Z3Oj6h24zRA_lrW0Ipt4vK0)tZ"
    "+KtC3;ke$1lm7=aHc#%7Aap7?X-5?_!ZJ$LOc&V_*N)6!wC|x|Ci~fpK-N>6{&@TYVEchsXxeZfx@r~w8LYjov<x{1`3BaGtdzpw&;^2ud%9pw"
    "yocoK$K;!?NSC-wB&c_v`#qPHg4zXvm9Y<YIHH-XnhvGBD2C(yPm-^2?EqZ6q>?4TL+wTT!XcOCCM4$)RM$tNNnnQ}m%*mQeUx&hcz1sdL@zln"
    "xI?Vz=Uo|D7nXr^mu&GC*mNurW^1GPS@ynNN?jUX$|zv9xB_Gv%+*0A5)dhnr^;d(QFtwNN?p!M6vL>H({MQ4XM7Nr-P-n9uQOqfdyvNp%}2O)"
    "?2nRb-Iq79H37*X+qRlghlZyFU0gQ61%?A$dv3KraxsbQOkux`DdhWGGK4*XfnyBEVbu=6qLc6iw%ty>4AHd84%;5!g`5B=9-vo<6czV6TJ*Ie"
    "vJa4w)Ej|iOgHQtdm>pdj;_PRS6s)7T|r~Z{wd@OSmMyU1NQI{;HUCsrJtF7Q*xva7oDS?D5UfC7}jn#q_gD*&=IvXeFXGdwGZTgTYUDwSSepZ"
    "wHHW$TD5?5wrNJ@u;^yzFbTI)s@*y(NTUuRiF2OwyOQe6!#@An!0@W|dOrXx%y19Yj;U7hl7L2or_#*Qc<@&ZGFw124VlBzqlSUegPn%x(N(#c"
    "p7XIR*`##BZd|&xP=UcI7##pPS}!Y#1Sm3<vXCg==O%-$zP;Dj^r4;TYjeTFV+C6!CD&mO5G_pgm0@%)8oC`gd1dC4M+XX9F~9OtaAQ<<xt>_t"
    "&(8pPH1CtERLe=W;(Cvk^J=^5(!~*S9*PdQj_oZ(!I?dk5lTJebB=M;d`*wy9+glT&P~Sx8*WY+FqI+~nwhQ?E=xP&=(9_RjbrB8#PU-kMa4oN"
    "gM9S}QGZ&E>MD^na=0^wuR7Qm>j%2J0wf7X-N5IeH18Tw9lr@D9e4@St0@#AWcHNCX7UUbbZdU88A|FSS{-SL>>=UZ<kC%$BNfMgR_zmg4yQJl"
    "DW`UXCW}f<u!#?p`Qw`bQC0V>VL+Jqa%TT&@BO0{nT7QaMLskRlM9xPg6_~N#r_PgbnbpA@D*b0W9RMH?3^b)m-_*n#5<T63+Dl}?#G#q1$H0?"
    "oR&VnXa-oqu&<B3$GUIH&iufWe5bHnh7l7aJU-A~$Stx0s5vk>5V^#8Vz5ifEsJPLUbH7%F_>pKSi8VVKARtk8}e9Q(wlsmCx=?D9VLDI_}vKG"
    "N|ShabEZW4gYFiUB@$0l{DwdI3HeIsV0-Ug(}(VC%5OdcY=vBsI0GqybPdQWS2~P89~<&6pe6EML?TnY;tN1!I;qThtYn7z@RHZBeVn}~S+3zY"
    "ui>(6eKOZi$QL`42@^w2ABsyTS!Bp+Jv0jaz!smhxX~CYDK%6rqHbPrnyHaYsoC8g7Ro{s-m_kG2IW9Qx)QnShscBuF*VaU`Y>+FNX4~pA5M4|"
    "=*5Brvu!Qs18jGiTTP@CFONLz>t^}r7&)N3#Q+Op*=KJkkGe?M491$S{z58?LXY>#i(E@RN*QpT?sVY>Vbe|+vhUI*`5eLkA)<%-*lks`<GZl+"
    "yA!lSm3|UksA~{InOJ$@wABTu((xSJv+Xmak_*tB&IzQPsFtVLB^JVg#19WW>kX%rn;H?!O!9!&f=mg0gRV&;=UTLVaAL7C=y%NA3}HJ5Uf)y<"
    "{DrU~2AK5>T=P<OB1S$lG%}x(<5xhX^ph}7DwlyuyvA_1NlS@cY1<-3N;iQ@s-k;du;g!XN=?v-K<>#jIvk^1uzkD}D}eX<^j;x$X{C}^1bjPl"
    "au=l}A7!~)MZb@rx9Rn=Lgz+;perp%i}C5)f<C6b`|nH22{0{6-ViKZbK1(oDKgsiD<d4d!ovo7<2A%dqC2?)gv&JBZJ*)9)1@5kvT?!8yz-2)"
    "{76;}40p!Z^7CdKl9(=ml(I-(v?MOqKaG;|0jUA91hZMF1x9s;XglXnA+oEm_=OvrPq~%?k?aU479e7F2|CGz9C`?DqEv4eiDiv&PuU<fkn?KD"
    "FD=#S90k1vMaSG;vO#KsLu#OS=Cux07k-TKH6(Hlr?Z2!dKhv6<^sDs)Hw0cl{cXV*~iMk)e1pe@;gL2>k4o(MZk$oklX$vKtS6Dz_c&{6agY("
    "5AMQ95aAZ-maZ7E*MXD^@O^L+0+?qqobe+ufIPO)x^p>nfL66wb8>lL$wA+b;f0@R(@M8TiOumm_m(64)psq6Ec=<;Q)Y!&6!4?f2-G*|#kr(`"
    ")y=sG-2~9sm!y~G_tewV-lRR%4CmApK05mjuDANlh??H3NvQNeI6x~t4Ez@#0};2fw3)JO&m}mCf6P`7#L0G3wix#@IG-ZppAa$3i<I06xKKyV"
    "aBwU72guc(>Rl{+YY6fNC%kau<jze#+GQ$R=Lj=f=OLut^tTfrvtxKXLsTU%%j{N|HR4<=l%s@|T@mNHWC8PKWk`6!>7>G%bW!pSG(H06aA837"
    "0mI(`yrNIXn~_`W2P?GOWiZ1e$x~g!wO%2b)ev<L@HzmvP-omRuMsd7nCpVkP{OGopk_+f0bWWAl_UZ=*x^)Cb^x!&N}<=?pSp%%@#bh6%Vio$"
    "D2TRH;F+>qSWoFh8oRcNTVHwO{zKD-nd>>!Hn=)TL6h|2{`3JypMSPnkF)d6HQg>F098Y^@A5K*U$PY=z{_^76diUsAe+c4ruWj}xKsC2>w^n9"
    "ndANuAc<X}%Hd@3dpwebv5#AyWpNZrm7xs~!&QWr=sSpRvuQmV(l|aOaNoxT8jRp}$^XwFUZexJ`uNEKG@VI5x(ZjNOTjVD<wI6UK76rz153!I"
    "6$Zhl>ku#5;W`h4lf(@?#+=hX#dw{}B2xYi<CUBkHq7pusgsX3dFa0iijJmfTu0HNpU2qXydcp{pNpv^<x7+oF3NMKnNs;@l$Wy&j{gzsS12zl"
    "suIS_E}$oa=7a1z;Bm20q*`86Q#yvY<Jsgv02<H1YN~L3gF$jJj|x1>=RBxH7hIHu(;-~Ws=x3J#tR;RPpyN7oK-6x9E+33pdnJox9-5@wx8l_"
    "ff6CYT}k^*myy1zro47!sqjIqtA9`?nbHEYH<YhA-<%r(u^BG64=pE2VeO;bAVlOgmt%P|aY~*!^g)HjD~)nM<G>t84}#I&ZnGMFBtTB<2c*}B"
    "%~qx(eVV~y_$z>ZT`a_cd*#QyT8KwUa;vjpEzo>tG;O}`G4|XG((dm_z?|DAI~3itLL0S8et$3kxdOUM`Qhfsz)B(_Ht*UWh=@7%J!XLyKc8Ss"
    "pUA6GaxGJ<tF+0CwGy*L_tHFWCIJZkh=T10qew*a{k<ji97z;(fKXX@Eo~T`CbP%7bMQfuoqGPVg@O0_$)iyq9#*;Zo(#G7X?7rF^Qol}sZ9&<"
    "+}zXrxE+@fAj?1>fHFvPei-y3f+Ho=4TkM_ylP>L0<)aj!oMKSB%v`Ec9)hc1|Qv5t|MxKl(?!VbO*I7gMSYVa<v1x3r9=5g5;r3hND(oE*s7q"
    "Pw23vCad5tv65^JHD*V`4OsXJC<|*>00ZdW3zpymPA8#(r%A4QHMH2M_BzWF1s9`B0(;XM5O7i?+9@ES>^>{YQygBthoyaMH0Q8Wr7NkP$wj)J"
    "*ApKnJ1i-=tDpe<grqVwBBi%^p6*6MkrxWzz`<b^Kg?Tm!`f9ZOG@@f;{0ZHq#-bNp|#KmW~#ChKXt81hg4E*6Kpw_=hGCHJ^G%4L&_BsL#S_*"
    "E$+i_X3@iFl6%rM;6Fr5p-=7KEpfEd2)78g+EzFBwn`hDL(%6gv}!YAAe~(cbL^KRmvI>bbrY$VrA0>iiB`OCM2%U`In-d<5;-IXxN!Wg9y%!N"
    "YH$T%v29O__nIiFYlrr<1k&V(>!;5D%1pG|elFq#CXcr2J(La)M1XXSTA(gmz8!dBeA~Em5oGk1h84C$irw0R9K2TD@}l~dA3M|-XkqTob8N!P"
    "ML=Y^K;{-oiqsr^KFB5j;I)cvK|C$}I=1}KOX@89)2a)@By!2)mEbFK8Vf=Ajuk{*_}Dr04<XH`A;D9x1SvEOaMCIaiXZw+^T^*ZI_x+|i)9F^"
    "uDj$Wn(8r}fLaPm6+UbeyWE_7h_MKHEBas)W?q%bREA16`AGrT*irhitJp2hFdjiTUPD)VMQg#EGzl=aOvpHj3!ZsSjU9s6jY%KpyyCsE`*ma<"
    "c!(}^<(CW)*6zJlJQO<qdPIhVW)z-g1;*TsR+F~Rn0*W@d-(wjaA>ln?w_Uh){tlYQm}LF8jHJEN)l)Nc0S&P4TSUrnyevFJ#B-3k0UBE*Zjz}"
    "sblk30Bf9E4DkkCS<o{$HKk$DmP%*_0b#(I+J#^7>%Kt;HX;L**F`%mPp}g!M;HJ!+{47*b>CULe|nWv+&Gs()wfucc&9;<CSbw~5ZL7|`Hd0="
    "MA#ll(_4QkMpVTmtsInT1@wT-XG-yO`Eq`H2@kFSt}98gwgZR{+&J?*h=diG7CAU*NT*RT0l~OCR~h(ta-)YMVbgkGTJK03YNF^HncGtgE3Bb<"
    "8Fu+JLVun?cpsxSE#VWJnSmDey*M<1>~6DE2uDUeM+weK1q2H4IOvr^jznofuGhko2i{9#sw*TMF#MuxmR@k4k;Obr!%yJMumWf1Nl>!O@#lIG"
    "n~7<(LnU28bEu6VNmJoaY|+rQG}XOBVQtugtbHZAMzD4w5bL1p9_5OuYM@EC9|}e&XzE_tHZ4hMd-aipx;9WMvPVb=Ev7)07QG?Y#gDb^19Z4>"
    "d9;KrH|9jd9<AJ5)v$KO+jy4Y*acn7MqNV-f$EtGn#+KI(l3McYLwZVlFp~2?gMB~Jj}iUUPi^Va!mtSW$c_u`pz5>Pj)9CG~is>eNZ*HJxuEb"
    "<oGJnlC4=)r%3=(Q<1Xa2t^C43uvz0rMy@8YhP4rpXO+ox}WU8j+2#4u6Jl@S3E9xVFvl7LZpRVS)AZd`?bKF(n{da!LCSPGJJ;Nt-Kw%I)ErG"
    "d?9TYX1xw})$x{h2_tlXuy;Um$OBGlG!%8m^G!!8<=t+tT*8X^lK1YeG$@}B4NkY{6#nI~Ct6~%N4r+E6$k2%YSS_;{dRCmt)^XiqFJ^y`AxHs"
    "QEMxl@Qh_qXu4F;S+7-xVZ!m<Lg5tb+Na8&`rvC=;T!D=q_xuMB@*j*XxA7|5t@U(u$_~y(XOtfVbvV{=g_W}Asx%B&1hF7-2<mQfvyrmr+i#?"
    "MNg;5sG9XM+O-bkt{q~rwtjLCm@v23n_$-@`#@p$Nl3p%yIN?H(t}d<;w$L>Ha!|2vC{{((zgDcCLcAMug)S3oz#YECsKK<Owm=qtA!1{z!G;9"
    "<QX~(7QTE8cm;JE>V;m;_tsIKl?R?BcC<5l6Rm*f4Y>Ut@G9;O9^FqK{563Z!X{t@?7xe$>!S5xhh>`Kf|KugM(RCoTk+t<SiJ^#6$uMfK9cLA"
    "e71+)C4w&|Z%_)m&r(C}k!u$O6lu;35ynWN%}5&CBIBk^4mnL>^kLxvIUw<6LaxZTs15o$-U;R<-sUWzzu~1^Ca&Mc<D~-;Iz$f?2NjPe4JF~T"
    "xK4V?Fs7^^cjnV-C#CHs&_UWBnnrPI9^?(5B%tS!i{8D!!cHr*-vYgt$UB0uFjT0)2y{I*)C=xJ%--v<>>oKs^5n8=ZCG;K9^PAo)qC}(>KiHy"
    "+q9Zr6eH|7Xhu3cELy0n9V(3EA-E@<7iIz7O-D!*)cczBNvR&bd`jKcI^$A}aT|PF-BTO)5aTxI+}ei0hb;K0aGY~Vz&2TPR|)D0hG=<Zuhv0a"
    "97xZo$OR8bfJ;V_okjwpau40n`&!2rE?2ObYU(+I#jOF@3%9s&{ytQHRu)2L0@wgXuyttb+ojt|Q-&Lc(@h549r=oHC1C}B6vKsQNqS7){y@QV"
    "Ktl);YOR0bE@6(g6K(V`c>!nH0c@VRY@~a*xu;JueR8?AMDCmEjvoM5b3*A(<nsguBbXY4-)im=$Fq&w>@(2uEsW~94^WHt>i6Zo^O`i;XO8a`"
    "OwF6y_C@jw*|snPFpMh%eac?tf!pkb68iU{9#dBBrvB{GM&DQ7BtdYoKpNZAzzevkw<}iwaR`wMz-PDfI;Hb2-u;ZOQ&cKiQSJ<9<ue{=MHjka"
    "t|~5L3}Wq2z;yHWx-gEla@R#%P@q`MABf_1{h-C+;nbo)sUuPyW7p{7XPCMTKy@v<S*Frdex{jT0devVL=O(Ly}mk_JP*}H$mwPhQK<<647Qsu"
    "#tIK2tS6AA+{FUXMvLF7W`5#ZUO06-&aU1<9#=(%3{Yez{brB5F0P3h>o5q8BMa82)J<_=`yqsSj@}=&sG6>?B|5$=s}fvdIMdpcJW0@R#L`f2"
    "tfXa7Z&dbcB^%@l^nT<y<QaAF2{=0O$Oek&Fhq_xLN6X?@cjYM2W%$191oMOD_G=!RN%D--4<`<TYklpo12qX&%Q*O+t?-HCMM_$LA@!iRS1t;"
    "I^ub!<uqWINIvCl(qQ`dTEv&6mbxIk8#u=S6Ne#i8UDa7HH`iv5BOk&_1MCltKB^ht$`7*1_{)f_9n%kcU4ESXajDqWTs?xC8<43r@X@Mf-5pK"
    "$A!jgc(9(~fh1!Uh45+f7{T#nSm3VZg2@**r7Nq%B9b?Rv^@5QvreQ&7cAT~e|drZV$1p;IzYqJonX=sNNe_zqvS>Ghby6vjX}T;KGp8PSfIE|"
    "jvolvj`s$&%MDf*0>Q3STtlEMeI?8^Xh$|F<xN_2Y4EL7k{n;6<}PxL$|aVgdD<0y2HUJVhiP05d2@sR?1Q^#1+;t`jI+*BIBR<RqQV6tWK{*x"
    "sHrZ;!WZoFdUkkt;+jAst27{2rq0~Se!a7dXgLY{ECiq_zM_4b%MKZ!mE=@QSjtL56=DSP-D)aFy}an`Dy|Ev$*aB26V(Lin}hgKJM{JB7+VuD"
    "kM5m)J*hZcJw?h_s3vurI&y)nt);5Cpcq8W(F2?FsWVloI83GVJ}S&OPS3~S1_pqV-zybNSE~w@Z};#p9Y!YSRYKSiO`-=DpDvee13{WI&Fmv~"
    "NfghL@YA_Y_TQmSFbqqjIPNfKKGj3ZY)qn1tkWc=J&-{>9J$8FW@=RQx;`U%8OIGsmd{3G<U=eBtDv7H?=Zb5m%vCDt+Bp^Q`;NS)B7#EbjKsA"
    "ymeC>Fzws9z<-rpk~!<S^fOGXHP%rtU3R1P6}!Z8$H&0yDrHplieaSjxX=?NP5KM@V2eg!L45Pz@=lqqan8Tj4=$3!u|aSN-%(2}n+QFqSaI*Y"
    "n!INZYw)Cv%K7|%p9(>ow4+(TR7HcNe#t4Rdg@zCNq@Fw$uc_%lXqLt6%1cdN}x<so3Ux{9%Hb+&!6>FQX6*73@!Xvrz=kfqEB)SNMKHHC<p84"
    "NoBW8I`8ABntv7!2IAqc`=T}6*9`{i5p@VK2>=Y@k}nQ`qlT0OE#c`Zlv)S76T5xgkEq$Avis83E>mft7L^K~4|)b@8MQgMh2w-iFcKtJBp6IG"
    "En<)E>bW=+TbmsoOboYZpztq<flD}N*$yNdFyZ7;g+FwHfJD@$K-5Y#agh{DV`h6V+vuO<2jn2gyxlIL+GS~9EqL$LHw-#}Pxs41>3z<gA1m@_"
    "^mejCU2|%hP|-)@?m%W6uz@pxcQ0`vOJbQ8(gWmJ5BF@1O0t*oK22ni5KJYD>K>8_tM)zfzsBe;M*;v)&U~cE`b6dHhsk~s<WflLfPs;gIC6D@"
    "6?zxo$jJ{>x<0i@-nghpMlkp)Z7}P&7-u{N7g+(k2sY~dK4Z6L*tJxX`wrj-a?xE2D#du}_-HHqF$E0aaJ^aferqnQ*3}^D4y5V|j-cL@VYF|{"
    "<vZ8+ym&@OZK_eQ1!bvf0l|y>fT=}i^VWuvtq8MCImWfgYVnhseK!igB2aK%oj&B~R>VbD9zvd94gr=`^CCb?9K^wEo5d7F6HARZeH@q4UQ8yX"
    "F1ZdqXt6lr0wcLpOcor<tKQZR)YKYXdID%g+g8krb}Q5ePy%UZ1Xi~tCP3re=-yREoXF!!J!orqS0I3o4|P9U3<vGx7M!N!P?8k#5efosNVF25"
    ">X;>qYEDy47}-2a7XutPnftz+!}2Q2A=}}JJ|QYow^Ir)f|Ub{qe_!d_1hgFFi^TyTQEV51D>kGTerQ9D>M51iGe7@WY=w!G<!olCWt#%jbS;S"
    "#&pkuKOh0wrRVgTj%^254k#oiONo!J(moJMO>}HE?3J3`6+D@4yInL?%gM4rB!QwXR@A1~P5#CWtzP;)l7<O=8W=7}r|hNLb&-d#!)R{{jmR}W"
    "z7{dXwGQ?+SR6g;WXE-G#eXxo^NIH;qeC@ZYElzzy(Nn!`=S(L3Vs@Dl?KvtV6*zITWBUXl}}uy<ykMr0f5fH1q2MUGG>j!&K1gF;E6lR6d43T"
    "YH!(QjfY~$;M}5i{P4Au#$NX8D|gO8prps8LPP!oi6FJtO%y7fBhgCk3jlQJVa8)mWt!vX%ySzFokY8b^aD!y#0<j)YY5yZJnm*Y=XYaqUX~+_"
    "!5)9qUXCL&3`DuCTgwkR_q`WRj;kJKE9hB<rb_FFDIKpoOl|uDT8vgV2ks3zTkUeb0YQ1{IF>L#@z&D-hTxZTuJS}P$EHlII|wC~Nb}GW_Vxla"
    "ba-Iyp=DYW=P~ohFA92mvDBuy<v#an&sV_wqUM5BMtwU9ZNlnGUjzU_7btYjZQLRgQ9ADsP^>Xs=va`@H4LRK<{-D32H*`Q^kIjgM080WnLu5T"
    "POt51`4B(yEA$*7UTC4Eon|>Ep&Cw+f2;hR(m7|ACa;Z29!&J4^}uDTc|=yz58!<>?;w;InBrC*|5bdr{mpJ<A0nMqr6uJBZChk-yB2delb_JA"
    "D1d9}Fe+}__%qWEywKYxN%RMh%8uCG&i00%3<WZN!xwV_MF?%tJ^Z8;)$=Nl!}WGD4-WJ@-DNcKC3aOjAU^o&iddZWnReQ%h1x|L^|t^@d$ckD"
    "Sjava`ph})^+L5yx-FarKapC)Um_^e$_Xq(anbVH1+teyjEl!pE&(Vd<a+YYQeNqW0-r)J&`#JYNC-~J>>McLm=8h?_~76`m8s!GVCgyxBgeG&"
    "G=|KhJ4!Dswd;Tf=-P%pMP%&+bdoGLMg{hj(?a7q1j&~>n$&Zb9efhmoeqh`i&2#@Lf|3Q2ay{+qpr{SZ07EXT~2ag>6HNN0^`ng7UJuv@3vqZ"
    "&}W$zqU9yVa6Ug4mk3SAqZl}{xU*auBB;uhc?D=){be-J8%GIxC)Tr}%E>WuQBm_J0F9C-hTaQ<Avm^Fkl=v6fKz1wKmuw#VCF3Ty67r0gEES)"
    "LTR~q9b2}9p;Qoo#2K_vVjV?S@xrc`Om60moY`64KEY^}I5%jRdh-rCKDBi@sgqX*t21gMd!<2@Lnk7jwsJHp7|$TDp`92VY8gGJE6~>ZP~GAh"
    "OY3Yf5cupQia}I<198Zs@+q$)*ZzbNYj_mp8_iWe?57A&-Nx}{SOvXsfNoigZlI$=nY)A=q%Pcw(>v|S$Gi<_9K9wK7o;3U7xuEP6!HFJt^;zX"
    "#?em&qvB_y2ZHm{#BKb60mxfX7on{@6hCepga?UA#CJ^4Jm?g4xMwVOg_Rj`@sS^<zGkIsa5>IGmc&2+ffcC%L)&HtM75YE(3M4(K!Nrp|HPpW"
    "I-eLB<G>)NlA&S0zjKDhb$}QXwr>6Zs5{r>$aQ2%Z%8sj1m64K*uXuQL?l5_nRR;1X6}#fb5EC45|aeu;r=<v2DqcTdt2pZoh2_jq+XRp^l8~}"
    "63&8kaAx*gf>i~gn8Xc8`7!@o$wwqCa2T}n*XVcyq*_efde~$lJD2D<y62)xsN)^=lZ`ZU)T<74R9Yn(?2qvtO65y%Zf$$!l(RJ7WL_~Y)!+5l"
    "3XRhznm>`UKw@J86++{#Hljvl$xOoPv`UojGP0<aJJh<7p>{++k9)FEMc8cS1nuv5?0T{xnX^bt6@!>&`PPFVUTWkbs5|eNad``s6)~OHkKgZy"
    ">F{2<-GN!K+eI_Su#olF+`geg%8|0gS1rLH&Bw*GUiK5UQJ-G{BZRwD+<)V$VUR1NbyPilf1v6y_OV=6jc%J(vurk+=xD;ntNJ%7FOF_7(lK0{"
    "1qxgPS1E5>4E=r0Zqi8Z;rMxY8y9H5Aq?-YXYqVzr~IuSNQl3I(L!AaAaCCB|Kty}ys=L$Zx1Q|ueH3w^$~7n%4X&&e|+rM>Zc0P2Hpaowz;KL"
    "{z=gQ&K8^7MRz)GsPKF}X&pY#Hjb6&OJp=FVuAA-KL94@8I%5<<l*{`QBEm~vJ-s?dhv`?k86H}oP04I!xb`{wQu~{h9%p8kqX9xrK}}&5PK&|"
    "`4+{U;&tnV8SV4bq%i>sP1hW*x2f4yHjTfuSlmzjYb|BxGo`wBRQzB^A$B3T2~9XGJ$a4^#~ZX-k9DL7)K!7Kji<$5pwe{}9cXX=*1l@ECUqgB"
    "y?^;#u1p>lTe*I&6nv+6bJYjIFFH#q>HC~GR6H0GyKDO4JzMU*=Vj`IWA)jIE7xw+8jZhk^I(>|Lq_5ef9yj)_<3T@pZwfO&k8xEn;}`7Dpk~z"
    "Xe6rTp5a7jZhK-ng;L*Ss`DiPfiQv_9x-w-WE+r2>j#cyP!jvouUDYNgAM}k&u7By?RRNpA!(CoiWm<_$lp%!Wb}s2GwF2p@p|G~W~_;D3CZhE"
    "Q@lQ2qD9TrQ~i2p{?*v^AnR<dnIBIs^>=6BTb9Lc2)?8reO~$?*SR<S$Gg*S8)1<8o`_!QD-84<jUM^DJrM>%kp-)0lLO>w-o249BZFr4eKe7e"
    "uAuf0E@z2)5v?@rLDBHW^v!KS?_JYL5E|X&tl*SI-_s|NJGYVO@uBr^`P<9c3RS;Y2!Wn>s(zb|plrM79<m^}I4Yz`BX_;K*MAA}QQ%;tjKMhy"
    "YyMZdys|+-VsQF*v1*lEJ}8I;4e)$*bo~@A4}X?8&a%N%Ulq3tjNq^{yF-EY+DVm4{~zgpYk1s;w((y-HF*(N`bhhWB}h(Q@S7bh24Qr;=X%S}"
    "a(Df$Tur&9zp?Uh26T^?cZmO2wZFe5<YmT<ZS}aZr2d=u7gy7n<Qn^XkX0|@-`LmhoUN{n8<+qpX6pT}{JALqsQxWg`(tQb_!}pm(oW$u-UCto"
    "Mg0q{;5d{qnF(Pg`M`f$W`V4r8tGxV&fN%%3vR*9%3piB<1{|S7E)EWBSECrj04<t935kg&VWZP3(bJ5g;~09lwVDjGHR5&5Hl6|!XJ88jiJ7S"
    "<k3vl7}p<;ENDU-F@Ncj$`=P$!(wE7dB>Ej`#m2Hp4`@pe|=NO-G#2s&hH3CxZ3gCz6Z19M?E}9YtGBBu5L)=KD{XNxI-ZRs49#46D_7?mVgWe"
    "8Ch{q>Ax-oRtWP<P3{LCpHZjy)A5l)?0Mm7)$QNW1C-g_1#$n{U|O@K<dy!fw!PvqLqB3Ey(ER<hyMdZb$?8@W8tvy$m2DfY{`NRa$yvOPXL06"
    "6*<jB!KO2t83_z|d}9CsxvDLVaMfhoR!37u1f3esW4==k4|JcWlp6CE4p@$4F0)U`J^ulDbofqa`3nbx^O=@rhF{DZAh_ZQc0kL=FVK>v+soIW"
    "C!|)Z!i&t=o9)i1>(73p1yX!<x6f#TX6J>gSP`b`^#uaEJt*K<fs$bs&5O(t*|EmS0Md=4*<G#thB6Co7(@~bysPyVK<y@?ON!X~>>};Lh2|kl"
    "bX+aW6x+nfotUbCpHfr0V^GKZ(}a{&O7Lk>hJ*ZAC;&bI1|&YRXEBEcM;Yj_LkMp-Nr`uza4L}v9}-^X65OU*`z_ob5Zv>WNw^utJu7-kt=;(o"
    "(EYyM^ogUi6s|7OC?K1Rdg5xRNn~`Cb2<6CdJz|J{8&GUlAO^B3pn>SwZu|qRBqfZc0PJ-6y~WsqYlPL=o*Z~k%f{nT^Kmmh&5q?C8eC417Y!^"
    "vFz9sIZbW^avO0c+@={}NxZoQfmBpabyjZ5$WR#H4qljoI~@eyihFr6^`kHm(Usthbuw>G^hc=GqgaMIT5mh9gv}rA^f`a7$EoCU3LQSwTjPG?"
    ";)~w~QRMa@;ps?m?vT|dRQwifVaE+iB{?Si(rUQNY=_S>Z9@v(ih3M%92urmy=Vk0>IBaPj=$?83`KR1F)e~>Xm02l;=?t*nuZ<~lb~=YQaH9q"
    "km6#V?Y03fH5AHyOyQxFfMGnl!3Zfye!s|9%DCORlTN9Wl~GGCx~93xQU;~q?+CrQ!EkhG=`n4y9Py%AG_z@q*((&DbOLgE>pNclxG<CWi!KZ`"
    "4J4=3ijR*RCmx?<VTfq&MGkGSlrRy)8g*96S_5H1c+=$OaiFLY@g}#~A`a5p{Wv--<1wL33RT%0i{$aU)g`NEoLixNDoU@!sH38wB`wVah)N|l"
    "3`A23p{_I-kNdgAO1+eeA{e5M>PFg1mM-{4-D!+4`Q${2n<i<K<#k)d2X2fD=0pksHSi?baIdEuy2Lm>0uJRl=&01a2yd%5W&cCFom$Hu$$`^n"
    "R~_6mM;Vv-bLWt=R|7+-f;S=c^5b)Fp6atSz=bOOusyTyUeUaZ&6d;p^n;g0*g)?{4ih72@da;s95%VycL0TP%V#%{r6KkW=X|~zY7T#_9Cpgj"
    "%PQ8cB&Rb!;1rcOT_7L>K`iVfyj6(^tU;b+Gcm`_{V<-RYd5LoF*SNLiZ$*8!KByq5I0=qjVJrlxz68XrlW#L>2)QEHmBH!{g}%OtMX55+EKhc"
    "K3YjXRs(C;eJn>3sJbOFw6*11Hm!0GvSC>j`C1T6YbZ8{@OO2Wh|*z+YL}7%@7PDRKR1rgwCtQeUV^-(I9(9(Y#$w)g9XN?+Un5b=epNhIdHsQ"
    "$xJ;e&CwjjjnbmKxldpBF~LF0pn$+ToZH4AOV)+GEJmNff{_s+?@w@d%hg;Z{{3iKR%V#4DZE%AJg__(tjibbL+EyNWyVH~`{naZb;LM-7hC;e"
    "2fZ$4RqhTTE6hDyj(Fu1+y!{xksC$C5<oC@(^o(vTO=|RM}2$6Ep;E%clY(OJ_DMpb*wXCWPHA%eIc$6dm~S1&vBv`1#@`S=~s0%WNFnM5}`Ab"
    "9(B4CA6NSEOUMpR=%#Qv-80-WP<x|eVVF}#cbFwzPlwVR);Fh3cU)Vmf2gam)J+m^Kj6sZL~-za$n5nab#(<<b@X=BL3PoWx|*}X@sEW@$nj^f"
    "0F3ad1dhs5CyW!t9wBrUUO;v{_9uW@XvD}x`-3k{^{65;bKK5<QA2C&5l2Tos#|#N#;2!rytP_bolTjw;0q2bbH>Aqt{yqi;KYb&VCg;M&kX}l"
    "<8pqQ1QDF)={yXmDqJ%4><lX*5KoavDbm7<CZIhOM&VFXF2;2_QyK8RQjD(@os!+Ork@iu29=1mry?bHai)%(#bFKoJ~c+~y3NJDH4o2H;}lwt"
    "LUJ4~%;g>}&;;HwstIBhVJnL9SEA#&2WCQ&v6l3Fe?VM#By4of(em3wVs<UU-F2quYCJ{7_h*d#YcyTWCtc{O9wjkc?L6{IjgD3`N8Jf1h1MUV"
    "a=YW`VWyO(;O=d}=+-zeYJky(31b;G;7jE?-Vq7Htz0Z{42{st<HcFyRWVA7PzG`k6VFQ0biXT@#xL*cP}C&BX{K?aB<9Y+u3vq^YcMHZW;zkK"
    "J)@pa!uy`MT;i6iBUTxD3K@3jd{mxmZMff2>QXFzzGi6Bb&!eX@r_VSz(-)p@l&CGu<ynNO(u~EfP$#8GJtwWcxpIq=ZGC|e73*wx=CX4rFe$~"
    "^mdpP=9Wwm6=|9vM}=O5%sHPW6`yks+{dse_v#E49ooanafxlzGC0r)#xu2PlX51a1i5m#U!A}lQmHtRj%mYqk3<@Qn86;zS(ue^E#t@PUNCsD"
    "?y^-`wY-~m(O9weq#j0itBj_6o0qI*c_j!HI@&Q?A^2Ki<P%JaPEn0pg>@?FcC|8|ZG<z0Q^^R^Po05ekv-03;r@FFh)0>%SPpI^8Kfxui^3Z7"
    "ym3=;TsEovSXo>%#Tpz{SD9jMo0FzSgEEja&uluBk<L@P`qKUkkFG`z5SL>Tg+p5`>m3GpJ6>>k3qhY{%>N{?<|08jKSR}@-K(T74m4KSsd>ga"
    "BSbYOeRhO5x;7x&O)ER5=rgvlxEJQ=JCdof7B}imNZjpKyxr$wetSt9g!$vgc}FJO_N)Mk5RKi0+X{*bsUH6T5%3Y7{89{n4<GR>l(4uu5UZ3Z"
    "a-`!@odPQIFkkMBR(Jim#lDIYD4l+Y$uF#HGViOvg@FeIj=ZLfyJN71$LY$QqS|=LEbw>+hdzO78N|Dir&J_aSf?AJkqOTgN2kwhBMYejoFwP@"
    "w8i(8+ctx7dhI*tYFfn)jYpo+#ag#X^O!=rS8j;&H&w1k&tQvr&^z<w{vw*7fU%hnIgQiK6d9Nt8?zjbZ|6idReOySppl!o0`L%#p+Cx@&ZvyU"
    "H@Wk#vcqjOs}`2Xs13($1>MZ0?RNW$bIRLEKZS`gRR)B#60Z~27B-WXQCXdvoQ9pcwm`H`tmk=(KNEMd{+KyCrF40`!ulckW3oW{VMH=mN%Y`Z"
    "5R5?cm-#JCA#Tr{(qo2DW@!CicS~w+9|;Zto_>snQ8c$i3=eN7lvB8Bm{MO&2<WH#1<c1nglisU=vH1B!eF87_|RR*!+^@a&kF_oOq#xHfc)|@"
    "s)v{XwlF5c<RXh=UrFZT{%@{Q3RZ>cOx_}`ucm=g!bggInL}LY)*1AM`&jzM)ZO=OxKLI7>5E)yUoL9vAL&?na_J$u_~p99yeRgO@{#(HcyrcW"
    "V(Y<i!{@h*-?KIlDSy7xlF)fC^#Y-b=8L}WSX7Lvv=#I-<h>xsSlK3j?HJ(!?UaUeV113<Xms(R$!b@<KJG?FFT-1Zo(`G`SIjO517?PjU0047"
    "L{6XS_2ptuRAr(Q0;1eeF#4DLiC(|UBS>1}HdQ_L=z{2a`C4GEQ2vgC3C$2-SBqZ1@+mg=-CT7!Uhuq}ExHMuJ+UE%PxSgBzL#ehjtcKvXK>UW"
    "Q+U?vv)yj)?h;1qo!=mb^886;gL<MiMj;=+#=`LR1cLD>T&6ka)a#@CR=3bYw87b4Hg%wUENf#;?joi9_`|1I^?#}@7eAN(cWrqqpKz9u3^Ct`"
    "A=dJ-USFA2;yGM%<S{;o?5J(j?wnaquu`jg#r!dH{eMZYUxPkwds88q#4*fj=^xU%$F1umHNS7scH<Q>4>&NvM!}nV+2k$M+Be+Ql*0#-{j-$^"
    "=^_8$RqSITbIaV4{)gObE7>>DjME<|49x6^-@ij?53uQtRUz`8hy3c~jYl$CivFu+Kli7B_L~M}`-kdIKnN^Q|98zklBcyf#0KIJ+=;2g04KxF"
    "Dql|`LDsO~_ZKo(K6o+oX@uN0!N`F^I$|!a{}e;^1>qJVUcHAH%)5ljdtn<Q4VDoJZS1LO{0Gr~zL2_wjec-1La1(H%;v_zPe`h^jk`ZSy)ZJ9"
    "pMq^DQed1>5wrVIs+PyE_s{fIw2zf0z{*F$UnXlMvIPwgxW&(P=E#@Qk2mEu3_Q#2rl(N4{+OTuFBL*$P+0)_2nsS{4YGM|Ifum*b^LnrhjGc}"
    "Rq)a?MJ65m0BQ+@SyHMN<dz%FX)Z_aor8>rA7p)uy<u_=MdC$W8DjeR`ZXo_@>HW_yU)+*Ol%Ul%A^55$IV4C0_TF@h|7U(?d&O!O$5IZ(MkHO"
    "Aw!uE-H-s%Uiwg~@@knqnDz<Hp&8;9egQYt)f!x=8K=hpZZr(%lhLa#sSc0%L=Yk753EU9+LeAT^Iu^roo?yp3EE0wTaWR~_)jsG?2iSnDhxni"
    "RE<u!=yG_BOQODCm{n84(e~RRmlUebVXG#hnN2L(eCrmJba{uGPS^Slg)9`7X!TOO(hgN0TLNZ>eIQTPcI^emEq4w!VA+&QY<<DJCsIQ$*IB?Q"
    "Cg&~D4Lu^rC>Xzse8E;^`Xhgi-#Sqn#cZ!?cnW42;Z)<Z+VqLAXey!CIJ7J}57<UNc|pMYa4jP!mHxK$oN`s7X~qdy>8DY07coJl0(ksV%JCt?"
    "aDNIyPo28u<z+bPt9%bY85h1e63g$A%o&OtlLVRMsCLWwgtP?UBR*J;bPQhcGj_rC0^_(x;A$@}i$vm8Kg`V-+zTrNY&;Fbro9w_4PFwM6qr^x"
    "$px&sp_uX(Lotm876+0)(5T{l6fA%P>$*V2=6UG20|B}TeuOj$RX1nO?MiEb&TAeUIWO|^5}y5--{C>-BA?u@wknfUaVdMTktF7RO`U``;AceF"
    "Fs+0E)1Kc0VyCHm(A#qoRuUs)VGR;fPL0AWAEN!-qbI&+3RR}CZ#)ncvj2E;;t)zN&&ui4KT%FM>H77hM9<)A)A3xMdS4stvTaQ6^_UBF5K|fT"
    "TbpICuO@>xU31-F-Y6`&GO)^{lt#-A*_;<S?-Kdf9;Jm+Q+WU>w|;U?MD~V$#XkSk``R!vbN}a(Hn=#zy5!273+)+2nm3$pgc;BA1!B-s*XN)h"
    "4fpG8Ik5R<zE!V9bkn|J;JOdze}Gc%nK_n*Qns0{prlG}4+y$_MF}AJJLz;1eU|nIcVhhY&3bRUs|h#fZ=NCw2+2OaAmg+xo5UBE%8p?7scia~"
    "<|1hPmlOw~Z0u|p>pIPaZFItc6?sqMWfY-%ps7v=3M6OmrI}cY41#6z$M=Jh(OJ+Vj(5}%$_a%KUxN~3S`u#^$_)>8*3WOtu#jBN-&6HsjW~w6"
    "xPUoc8&S=Dr3m6ocLDPROEDej?&fLs4QLCgE#9hhwDrDw|Cgk@gExi=`!?lJ3!jYDvgZ4zqPR>k^jP%?WrrVHFS==);Ud2)mAqIG>XcGr0b1<5"
    "UZ&s+RPkl4LFL1%5n`ZXHGYg<H_83xI<_dT!X#O>*#*|;A$Je|5j^txThICFBAFiVZ)e!k4uBdyB?;;=n84@)pYFsz(XAfy{ST4pF|Sm-#ER*~"
    "XlAZ`SXDPjFQMP>u2^wCYo=kQPBF;-{p|K5QCj#6NZo3fqwrD3yd=|9xIi);P%}U@FiM}%zgp#=#--F^$hZnsxQ-(T@*ZTCFxaI+q6g3S_&PdM"
    "UkYg^4Z_KMN~XsNpocSJ^zDLDRWQ&+@&*ydQ!+jN_~?~V;!2Zh8>|{F>5NwqK`eZ&r9i0xV|YeqHk!rKPMxrt>PyKnpkD*?VhgK+*_bZc#07dH"
    "RjP$qOdz8OV%11%cb`+M@jc9^jVU7w>);|n`#EuBl-F<G(hEnGNj`G_c?&%}kI&$+T^N78xfRibqBv0Cao#n*qfjSS4(+LT2hf4yTb4?N3_7Cm"
    ">rsZ@&*cLwOj9^i{96zcP)KtF;|xu}UZMfN^P6Q;*bGCBqv7c4%D71w#Vr)dDOIp-9;g|F7~r-kCmD}X&&$pp{>InOnW@N*jiL>iobOs45q$KQ"
    "o_{flc)$+$jUh>{Uido>1j3amA;^pg4)pCnJ>_~Fp=%Z6qwI2>!u0oA5*KcNYL95P%+XSiP%gLTB7`$3!>CW3PVSt-wQ`kTjn;+Nj6=N+q2DNX"
    "P~7k|=It@=JP>{;$;QUS$;ax+n^HMq%lj2XqA(jf*t)uZ#;;Q3g!r6f??UY_>egUx2dILu5#xPUToe*oXCdJR?u^@Gw;M*T5JEKWMko~uH-Lfx"
    "$@rVZhNyhXtj}$c!u<e$g*&8M&6n=0!Km;{Zwg|)<k0t8_*bHbUm<MnmfapSy|pWKs>@|plDJ}J^yG7UG9IR6SZL~?TZ)TrI*e!gdR6?bAq|+9"
    "rmgSsbxQya0&c)rhwOe_$ijOc#X2V@zYGA_38zcE#Xi6Wo0u9qz540YA&hsTaP#kM=q#O5j&?kO4zR{!Oejb%|0bNq1c=sqID3K@PG2wpEw7v;"
    "p9B7`rz94}SZ<xV^l=%d5N*6wc@RkI`stp=fuzc!uS|~J);9Lm(TJX3sT526D@nP^>x{YRrVU9g=5?A{TNHs8f<nRoew=i!wFkk69FEeSb<@>6"
    "6t#Jf8-*!&DLpzEyEa#c5$ZR7xJ9rE^;iDxgZVGAX)!lPkou;ZuIO!e8er{}r~GwE?;bBx2!Cr|6dKL*tHuN58ir(x*-`(uK7l6<ei(_LWb9lc"
    "+@ySq3#%+EFmA>+6EkI?!{dJw^k4PU*bGHZ7(gG%?1x}y5Mw&UgPQ?I9T$}KHJZR>jm&?>v%~RDP6RPC=QhwY3(1wyJYF7Ra_;#O&~nvK_poG<"
    "^G71RHF4gY;tloM#dvk+9Tiq@=W9Ojf4&Z<bIW<hEP~^yB|`<DYOI&+w;);s#wPl`$nQt-H_Giqv??8;KSpgG#TkN+l1x-e>hB__VmL8`ei7h?"
    "ZCyUXHBgtMO3`|yU35&Bfm=B>xrys)`>6!mliyO7iD`5RCW}zj2vH5~QIuOs7FiAJ`x>Mun2<=8Y@<=S$bKP<MfrgnAe>Iil*esTv^ZjFkwqil"
    "+egt&o?R>%DXgOmDI{IyU54|{Zv?kEJZU{j`uuShFZao+AK}GYZqqxUc^&HaB3Iq7vR_xjfA|G~Nm3jJk=eU*)Qe{#$fHnI#1gDsWYgJ-#PyBW"
    "*vN{?GtRgmI#%H}{+jY9S{4&fZ0Xw}u`&b|fluWk{H+AySOoZt<r&Wv!_PJO4l<<TgNkUsYo&g2qQ^Ez&XD|$vX@HLcQjRur9V!Z#By||m;YWD"
    ")ORV_qX~5z$}UO1oVusZYs6jjsDsN@_salkrdU@wwc{{7rd9XroS37ig-L`knh$ip5-*eDQLoYiF7D%ktuQ|8epz62QNQYl@e!z4TS%9nVZaHA"
    "cG^YoJ%PHh?&%=2wDHj_x?eHb&Mc7U<Z8U7rht;cR}jU_;xf(DliR1Vi*Dsjx;2M9V*9Jgf0w9+9mee%X))U~<=OYC?w2gQ7<@d$DWHkdG4#tt"
    "<#=*Wpd&Oo4hhs!_<u?Ft1XAL)%{j|9@uxh@v38R=4+?775<K5r{p*0Xr0Sb#Mxv=Il@pX#e3g^rj1w^i}3!Z?srrk&iq+x`QNj;A-)lx8G5@U"
    "jv>c?gLN|p%|R-}eBJpf_G!iXuvF_>yGq!}1~Fx>vl0yk7s>r!g}*I4ZlHJS<m=w+$$s}w!e5NG@lXRX;5hLZ<)%3G*}yJ{MMZYCsaL!)noE2i"
    "++_AV*j;v4Eo^z+Jj`=+Q)6L01aXJGg!n?8gPN4ibA8;<yYe;56@G-$8#+JD-%Ed!UZlSy?-n<$?P&5MgIPwW;Z@IWT;1|s3aV`5PzN;z>2U1q"
    "3|`~Iu>C~cdT5cw7`GN2OYp0PCn8{xQngWtz>HLD|2!vVT=!k3+jO%}52-pPQ)-OKdr4Q(@Uig3Cq|)wC4z!~!6}ah^p1od0FjfO4HL&XwChxd"
    "qB-nozKaSls6<>O^UD_uyOVG4gq@niuEp=?%}U^ji(;!zij2<FK{SNF&j9IV(bym*?z+7juS+E{JMvr4dv}zH_kd{=uHwil92!P=hmpjBKZp>-"
    "8i->j)33-ngrowg)t;Z`QW$?geU~QFpE5Y^8q^+3ki5g399h9`5ZMl*Vy73LGbFK7=4A(E8D9He!qvJq)XuR04{9GhG;F>Bd+E$skj9el@#Y>3"
    "O2#@<An-_A_JbwcHqKb3GB?a+cSqh$&|{+<YUWOCdL<+1PcNqBr0hIFp4)_TU&O(^l~s^1;W`%=Z9J!&5MC#zO!uVq%~`^%3aAT}B|B!OotX(X"
    "=@f1pe{;7}0NQQoWv464<+aVe;y~Htz%u~nsk1Moh5FgJdFZu$K0Q8CnYeTxwWPE2l^aJL<SePW6@ptQz9y6gRPM|x&5QR4`>v_a^Av&m1FrX7"
    "V2?1Q{IN{xAzq1~SVYFT<pnS${J23~r7TMP&g`}jshf3CT=o!6TX=+6#*M7aP~79I^}ZJbs3ZRu(^!*IK2Vg1mMaZ3k#g=56LI2%f5L&r@c09l"
    "+&@;ZV`s2g;`PkgvP?+<(R^RxKp(X8d8ZWl2nULQ6StVGu$7DtK7A<=jLsjiVH?f@5DB!8y44oLeGO-GlrqEpvc~@NRq_7xCTgnswM5W(pg6Ty"
    "LPu8?=bNl|kr}gzh&1>{FhkRF<-KB;-}(z)3|H|boUKH+_-wKEzaPm&#c(f-g=gRik|6m=aZwifb<O?zW_Q72Bld6Z)O2tAfqNm`!$1-1o${*B"
    "6R*Y~opRJ!)zuc@;*JY?duEMumFs;90YbhutdW-@@9sOjfpa;V@41vHIeskG@A6T94*$XvgK5+qum0?+X&awtb9WU?-JDL2V#;L&{Bno&CZ3hr"
    "W^KRV-B0=~mL!26OK#NGw!CQC#Jyt5&V22a^E*wOAXX;bdzv~`*iszCQbR7EOq-O<y{PBB|4_AM&UD8=Vky{<fZT$FgE%UKM70NZsH1<7N_j#k"
    "Xg!6FITX&(d=s$XQhJ*(^X^m4h81%)DOp4WH%X+5^+g=b8fiNx{u3krn&Z+`Bm>IwFT_ZsK(wLm41xnV81_FB<bHqfW)&AAgAAYFdVNYpLv*$("
    "-3wUXZ|jsE8RU$Tgi17T=Xf{?+7zDstvO}dwc(V{)ZQ#FO$_=vDvC0dd?`4LB~s-OAkRXVhks{XnW&|Ts8DrgyMmBlny!W^ffKZKS1OG!z)mzX"
    "7F{SD0zm~5HpPBpd>8bZ%{5iy%HsH~*(ME~UPqV0n4Fk1G2B99diE?hn3Uvr9+S#}ikKSXsr;3cCPX!mWJ&z1W!<<`LMUXj1&Z*^P^(q!nRX&-"
    "I?nN(zN-5Gb*=5V&-JULfVPNjb*4H=0dYh20v83DtVOJZ)o1Pq%{7^7Pdp{1Ow&n;4uZ<<McIN4&!)`D@?*|U0_j0y8=ibj(oa1gGNK>?<+h<S"
    "7)!0Z#&6$+xm*0{lL=WZ&Icy~rgd&I9|&B=!!EwN$>2MhW5!CkaRAv3Fg4ToS;2Y7I2Cfe>SEMU@G<feLh{mlzvOb*=*(!koYUh6qFD|MQILb@"
    "7fjY}jEB{6ZMo3ADoxkP+}fuQFuin?k?IwNd3^?J;3Y5Sj;QgV9MawE5)RaPttFzvgap~S?Ug}7NthOA)HchR0k9o!hB+CAY|uH2u2QRb#9N_$"
    "(C&qf&<Z0$s8DCj$wKG{(RJ2)lcHdTT3r=jDug6r4~-w!4VW-M!Q1L8rHs6acy_3q8h72?-nw8Hj5qjJ5IU8mbRQ>HrVtu87nCK-he%^1&bDBt"
    "ORB!3#YQ;yXbp2n1<mjE61HxWLiy1tWr3as_phO+vEMsJn-27?jx(&0dX&<yek8EXU2m71ZHTT`4c>WgS5SEsF?XtV67?y!^7t0O<f=tj(vUuX"
    ">G7(_{tDu*_J*vpGQw=nltSZ7#mgsA5q^+4&Y7pU5ang@9w;hTN~1kEnLuky0<k$aKBR>ZCHMY0uV6&#<!C3ai7Qx9`}!j|U@2#Y`E<#?sd@SC"
    "$h^Aaej+H9%2eSqGqD|w3tUEG-CO38@_9_Y`440$1Dp>uAVk8Mn~coxL5O+PWnxZtK)Cw#H1RijWlbN+aTr@CX-<2A*II4lVP}W5PIF0u3DgdR"
    "Z1Hn~u(Hu?&f}$#cBAQBU7dPfYt+GQMu(E{R?n;u@YgfF=EzS)@>DN#Fjth1E=EAnvksN9i-}li7&Ic?3^|!zIa;P0?m3RC6)7IJMG~hq6z&<u"
    "Z^{#mdoHcS0Ao04kJoruz!N9QjM;@v9Ia(~{I&tB*n|_Iupmbbu23>*HK{QT>Xhz6J6Oq+t@B*?wS(&{aPgoJhPNP(?F!WE>Q3lofCPz%D2OZO"
    "RsmULeBQ!gPPq<vMrSFTQbWYS^h#JlFv5-uG)~YQ{uglG@#*$*quXtqx$$MyOPUk%*ynyu=z>S&{5VxyM%#GK>oZ_M8$y|_r$Co9D=WyS59SC7"
    "B+i2J-nz|-QEejLYt|)(ul;?IMq_Y}R-*p90Q%JSz3Fv@v9D(0Bb@X1m^Y-ECV5uD0grR_kstz~i|&@hg1Zqo4461{>Te))3dZ^WR&&;STvb1s"
    "J`wwNZMU-u)E@2Itt`zrlc0(smr;Z4emdr}ofdfHT~G~(I8;%(vc@@Rg4pqs2fqAe&Mh)whX;J0p9e$R(3=N_BtR#}gL+w+GV$O<rlaqs2={9C"
    "Q+jU+&M(y26}N{6vVI#VpGPgy;p+sb`Yx&!3`q-D+^rx2?ZUOoDMQ6|Lovh9bGDbQ$n;w<GDIk$a`v#R4h%f0^vUWt&2}#UEQxf`?BmpEh3e3!"
    "DAvf>_SGBBq_71PlH{^{dlw%up%;O`?Bzezzl`ddK8^8I=qa5ff#!!?=V&2H6O`U*gM1J2>obG=T%zTaKau*?Q~9Gk5M9*O778AbPLIV&6TU8x"
    "a^%e(7M<$ndxse7e}NT571w;2UzC>;=Oftg<F4c$esl?Q_Lw=djgpJJop{~n40XPe^^-euT6IAb)Pv*9kel+kmKM5Ac5q>in(YPj@FVyo%lPQ3"
    "sjT4&4lVXCuV#Vo&oYunU7z|Xn@lG0gC{MgDc%-l65XRPGDBzTbOyWM2`~S?+HQL5D}JH|{bzNbq^kdcm@3_)K3d(0aI#$W>>ug-gk-e8?|x%S"
    "jSr!1bf=}r{X;Zbu{?u`0va=ryKko8`f(h?Kk55K;#{Wg9;Vddzli(r3aqh|)mGlu)Cr25U2I;d@^=R3PdSGg7>ZlacKKG^C$_3gYoyHk&O!gC"
    "dX_CFV)RzwAH;nDX563JuX_|JOLTxsdcFJoOA6uY1H>7uF0Q-be8Mm^wtrMeLYMxu4fw4)#mEI{ai5O?Q`DDN5#tEMng05y-kFq4C~`qC9?<8)"
    "i9Lz*b-IdgjIonSat<6F2OuEu3h!S&|I)Wck+6M^D-6k_yyh<0WPX?U^!T}12a3J;sECX<Jq{cljGN*#Az>T+CY9v1Z0=er=RxD%C+)N8jP48$"
    "u#s$*E-L|T)aDaU8@Zh9Zq(AiQ@81u<ho<=3HdWy{;Iq&c;*~Tu^ET`DQvv5i;eE@Q&(vuwpcMJXHI!Q8-KS``{7W5fekcZI*%zYX6n}XvCKq{"
    "HV7w&7B8Xb-LZEuj#1)7PHPq3Fa3vo4+b>CXlmxYuRbA1r39LGbde5OPn{MfjOb6OTF}fPgx2)QX~59JWRF2exi6YtET|jJdl=DK42MfN$F6mb"
    "3^l%<YUb+k@?pSV!4UhkP#r;n->95<`D&n>JTL^JhPPgU^CDh2i-Dif<VomIw-1ALa6*(uT{mbT!&UF1Ly}Bz<G@;NKxan~Q1uDy9|W@KC)bb6"
    "RVpDdKcUjE>Y`O(YuF&HL%OFp_3&f>5n1-S`PvWngUmV~%>r*G%lAaylyVmfp#$noa#+L%1}WncEEpZi42<(y2~%bda}d`Sn06f>P5fzVR)}~g"
    "DtIbXX{F+~RpcQFqt+4w_2SRg=(Jou!&_U@YybcO`<8N@bK9n^A=i^=QkO6`In|1d<m>iJKXA2Y%S(Z8nu6@kl`c+gv8e)X|GHRGi;dWDJ9VsO"
    "TbV~h0kBBRQ6!V6LvMv-T?!l3?i@`N{-W8Y7p(`Hl^OKMEII<)v}MYFr|9SD@{Jc)BJbenfigbA=mt(W4{}2Q5PaLM%wQqt!^bP@Y{*~Njh9Xh"
    "4g|&qI-&6ma3?~|-uO3;vjy*ytBM#EBEuB9y&4B2EUS}BXp6~6HpDTg#(l!1JFleWTdGC3)vDMlS`h2`F2P(kVZ1iFPaw7v_6y@|Z1p3FI5sU*"
    "9Rb`jJ~?l{S3|IKSqW|%1U${%^CFjYvO_Obu{PkvLo!3+#)nZ;J#&B44Yo}iCjmVSp2N^oO=fEEih}$~JNQCmMm^1M8tA5C{40j_G=mmGXBOL>"
    ")|r3zYsy?W5F$pxQ$U3mgcmKq*Y}art)LLslo`&-ahhCXE+8}#F3r}&=8P4Q&>0ELNO)a7Yzls8R>$Vt>QGRcCE8y^&TO^PmktFQRjf2PqPsy}"
    "p?sdTJmMY_$JwK_VX6(earXT*qmUF`FJ7D#65N&OHpkfuj~*8CN=~qbE6oe<nif9F-V;mN!+;p@|M4+jA9r93D&)3{o<Z<uh375;SYM*%hJ3Cc"
    "l5fW6Q9u~@O*lo2w=U7B*i<wpV4=qgQ$WJv>{7Wa%22rA{wlUR6xbMDtufv-h*2g>yK|VWDLhMIwQ>K>iN*MusoTID3CnChgGuqT(L^_C0+LcY"
    "7JqO8mAOa6W$i~W^KK*yZVpb4_>wa>UP4^I9C`Ecjm!6NW&$x83mj_Op#v)HI65dpE5xah{WM-qd>eFdl>sNQDvJ`IiW9VSIv$k4V>vH3U)L+0"
    "Lyauo!?fC@419q)3v=$$KfCvM?iRwNkhcmQi@20d?pZ6T(JgK^Mv8nn$Twfm-3F(H%_ndU&;`L=Ajv?KWud|0siE|b;P&l>%7Bowy(_VUEqpN("
    "#x@RlPR5T?k>sa9xRcPRge~`S^_m|iCnhSgu>x%Lyn2OuA2*bh;L@KTy9hIcb)MA)0A!7mR5Oo0)Oegg-(9|r%{nmJI;}DIY`K7<{5x@eSuxkn"
    "_G(C6a^o~0FgAeb2X3Dw5Sk+k|AQuRIs*pGsd32qu{y7>SSXY%L`w2qqa4{?xCY#<j3){oT+MCDeel}qe!J*u!l&y;_Sy-sp=SyPebb)<KG$uY"
    "%-X=EjGWzGB?J$o$}+Ca3!bgykQ4SdiI$KR7s}Gycq~z+oPh8c_d)uAU^8AFC`%(AuwyA-rY9}GEmGLYz3649R*NZfm+4TSy9gNguZ4H=^uhl<"
    "hFnYY=1;?wc?`L2)0}WSK*ENloil-P)B|T7<Yt~U5Xwf)cfQ0Z(5E>+rBm5A3W{W0KYqqewFRKuRK7JR8X`hm=UU<~`s*^4sucQ;o8O!EwLPB#"
    "Z{6Dl-4(@?$c2>`Q#apwYkBd1UpjT%55+CRaDRuV4_z7lp^5fQ+;Q00laM-|&aONCHY%!lDFuxYM$CP}iB#+`x&PZ?WOGD|ai>K808ANVd3L*x"
    "Uaa#){V>OWT}aLd7%~io-nG=2A$gTbq`czIuOWSVvshS6o9W5?)tlb`&#6(`T%EM}9jqO~W0+yyLAnsr6c)Vjs@;a_ue@JIrBiTxFv^VZ305d<"
    "T~ofaPU8*!I4UmNd=ow<ld95)E((uh=d>B_CqlehF87zCwtM2iZ>pb|ViXFn4^{1_RVxuYizg@7dB2ah7p5u<PC3<Oe3lrUu>altE9B4o@4Di$"
    "-Yl1!lr7Y$WrlN(ib4NgZHkFvzI)X?o%*Gp*#gD*CotbDV~S}zof!9Jh|FZ_^9REqHlqJTXrf-9E%ZIrlyD`L%Nk&G%gGAx`zIH;!d=%OWx}yw"
    "OU6$mA$`=gl-R#86v|Fxg<)vCWsd`gYfsC?is9m3%-zy(>Q0GN1K9Z<)c*^18ic~8zQMffD`O`b%OwpyGmc3$T)JN9WNm(=_2-Z5kN=jTcs`${"
    "-Ws)le&QnjeCeTQNc2efo|Synw`^!yg3jr#3rG>r0<|&FH@Q3oA;tndd0PA;uBB_`zP@fM&#Z9df46td>}~c%lFtjs^9exF7XgTdL$&soQw!08"
    "@Tzch7I^xNwvNxN3X7D)Oe(-f8Lt~-Xei;v(>%Ud3(#(QC`*cYx;oi`&Z>n!#NlzOnZ|IC$?<un(QW59t5!wbut1!IWkA7;2X_Jk);i(f(WUOr"
    "9t3!>rK}B5w5C4Q2&1&do3-?d2O3k+GEs?b>(!D+uU4l7xajkT-X(qR)ly(OB+h)eaU|q0twxGD`e8tiE^rLY=utZmq-ULdv7?zS>G%OkpC>w9"
    "AmfoA7ph34Hqc-OLcn!;Gb`I66$rJ791CPU`TnA=Z9~Q0e=J$v(#ZS?*u6HeSybQhDjxqadyC|H9unYRiNtuydU__Xlq~tpWfakuaso2GQ)W&%"
    "G)ml|{-}|zIUeO04e0FhlTw;#B@6{>=-fvK6b)u72EXSD5{G^w^Ez-#8(cyw1T4s#!Xp^wJ96CWm3k#Ulo+%+b!$tfs+jjW0`&5tQ#g-`HZRsR"
    ")3;(G;dStfsuoiVI}pYvHN8d6YzgBt<^{3rud_77D_lq)AFl`-KOS?Ixn%`;^xQNgtdmQ0`z*YzF<*h^1^yByu^!QF_#7n6J_eNA$z1EvnG@dx"
    "3P5@`4neqs!=mk+Zzkks+9`nfjSGpJj6tbMHsu;T=~N|So!`qF*tAqvGJ0bN5-HPoOIdwWrj&WK2bhwYh&$RUJ8{X=o#kQtBihdp89Yg1N_4dY"
    "teHxqf{?7pJ%<?#%Ml&r7Bppoq~YP(p+`Z1NjbQE-kI_Co6y(+F>m6{xn7gx-C2p`nI%dHpXgk)azA|5AMl_^4CTh!f!i2OM<AAll%(F+scLqq"
    "vnUW~SuDkw#wARQT&hOx$<E#;6n)~Sha-utLFUQDKyM9PGEsRa6Wk7uPMi$IJZI>UhZ!CT#0xSwnBhd6V&ehIoPsA$V=pz$eO%o*R+UD>bHyLr"
    "ND(n3)Pzz7I$miP&V3{=;5t`J&RndN<Mp<Eg@JOL7tR(HK$S&%CUOGz#kgenK}u|U%zc{*g$w2$L-aC3JR!uG&gz~hJ}DEmNOn&yv#%^o_L%$d"
    "CFcGhmf|KGe?xyev02vmygQDIT1wx<yu)UV{X?@f(@J;7eDCeqirl|m{&lp~sPV(*YaS+(sV!1wL%K=?6<l-fnGz-JxN3c$6Ck;`yUFNgr`ZTw"
    "X{Fs;=~kM-RoO|Ya2oWi3!mSPlktdNSw>hnKo)`_Nu|{u%-8A;n5l6EK<(!`G-KdJP1k7yDVKMFvFF=j7ycEd>F26rU+=xq4ew-G<K#?tUL#B|"
    "nV*Am!uibF^!TXRqp4)bZze!l9Au+%&pxvg)F9!pfYQ^2l3?2R3xT1DH}c<_{81+f87jI)wU_v}D6*Cb6O*L!k8YzixWe2<Fuo=;g4QxEqT{1I"
    "yFftrENpueZH>YAqo!{017=dARsmIr%NQFUfU9#$?)NSOt$B&XTE>pO{w+lr1<pJuOX-ihpc2BaSCuowW~Kt*r4kvN-e)1!;ciE>oo3oOz!8yN"
    "X`CJ`>@A)ss-;I<fwL$XvDR%Y<k+@})osUp5u!5`(hLEjO<yt+Usu=igU0bx7D-WPt$&B)x;)g_c&2w|^`imgjWm2v@45Ak?1Yt`sB@iL=wF$4"
    "j9z)T@Oy`AAi^TJMoXA!dp3K#{B*aO!O9{Tv;uU9jV52H;X$etG8}*-FzI>x`KQ&_gilBP)Xjlx*_j5^O1}W_Ay^Xn(xm&EA(_HmT+xi)>vG-N"
    "b8!86(Dv*?$1sE|lmX>#soQiTjC*a84<yQF?M9u#xKC63+O!qAetyj{A1IsLZh;=4gxoH;d#IOQSj6+L8xN)>jr$r0SQv-1z)~EZymZYsDN&YB"
    "f1(4&odj7xt!_is`qk2Vd#6~>B$L0rAu>l7E9WyE##>K}%YwI`#aoPiY|X^j-k91amQh=1SJ*vN0fwMVA-mAhm32SLw)raRSRf&sPChYhP5AR{"
    "X>Hx^Ak)AmJtFJIkA-%n_2}{@9<MCe3r-Ty#JDWL@8I6iFFjjm?d!=23k&K#CaS6DJ1#hP^NbRJFs(vPl^-2%;jI?xDenl2rOQ9tw%}&gf3|H="
    "V)OUkg1NoJ2E^O;>K1fwV)D77!t&SwZ5(bW;-jTb<_yb9@#o*J3IHa5bYVgMi`(rvf@`W|@Wu|?V5!)@cEVM5fevm{dZX6BQ9=dW7a_A*8QL>("
    "^iE$fj$64;55KZJvn*ceuIU5pLEFipW*E$dzlX+rmVSAoG-5aUFD|(8eyh4TKGmW7UmybNbW5HiD&(^)^42ad%=#?v&n^aAVzkaxzjnc83!Uzd"
    "q%3J6ec*!I5c%o*{3jP2MoGm~lVJv)id+xH{%F?8?TU3y(4n+BfWW?z;g<OZ+ViOg?k0ZiecqA#2OhYla_@mVhWh{Dfr}JETo1Z7o(p=|0RgAs"
    "BN#MuR^$+4Egg57j1YKJF!OAaD9{pUXZ39Yy~f%?^qah)A^M*S3<n7ZM!&}EdbP#RApv-!)<*-JCuhE+5_@o20oh(QSoq8(cgM!qKz*YY7T2nZ"
    "Q>`V_7Oqhlr-r}~FUm#u47nfAWiCcvm*ZGig}oYe3z<m8r_OtAAZ4Jx`f>Oq$PK%}su&G@{1==eyobUC*?wHcTo}24xo^u3n%>af88f}svv?Zc"
    "(6P^2jenFNiq$q#S%ARP<g67TT0|rxHyK{7-?-K@SYuLG6ef0S0jsOzG>GL<A=EVK#}XIBAyiN0oG!w{1_#eXp@qe4Cy=qzr(s(?b41`lP3cXo"
    ">g1)BhEf&U4OQtw5+Zw!n`rz9N+W<<+E`+7Oioe5>}}*WxmMnSq7jx07znUOQ01n&anoq<A16n4shDvXN@|!0vU{*lAU7WaG9HwPq193x`)<4|"
    "gL5NcIghzi99NHAEW$PfiJ(9nRJz@etU^h7_F}49t8q;_bEGTbgjmSLz%9yX&3OhGYh`@ei2-Vkb%*{Qe|=J?mrX(eozp0l#PtRwp2{5R@vg=X"
    "-jnpdUq|D#i1ejJA1~zTRQMQ1g-GKN6GU*{yNybU4xk#w0WcjkOq8KYxBT>EE;znSX>n_qR8tR?aDG`_z^Dwx@-^`=QEpz13DqItP)p8!{SJ(c"
    "XZk}SZVn1q_rAdH3UzOFbY!LM8?&{ZeH;fI0q%=y`pnW$8nq$@L&b%f(M%0wl2H$H?-tjc4BQCmr_;C*N(;`;kj#lR{yWpjkl;}iP6x5=#gEy|"
    "QUudyZ-)5ewQkfgGl6nci?oLFK?Y*cd@!6NjHd|ur(*AN;x*k5sLU9LDt{qc5|fW*)%0;kW_$YwOsjl!WQx&<D=SjPy5B5Mr=3Pka(z@8n;IT("
    "F!~A0yQKjs@&Ws5D%{}!8IKq5U)qS0p#u|$r)YtoFxTTfDrNz|RckH_mv2_c12~GI55-dGI}t9$y?jQ~cqKuNZ-wez#IWOYDukJkHqS%VkUkQb"
    "jg!M1#N!dkP;ueCR_9on=!}@?*DG<E!~kJQo&hXb<G`4f2BxLp!)d-VW->i0KtCH+6GT1kO6D7(Q_>gDjb9=|(czD@bR$4oE{n7DOPI=DA@K0B"
    "uF~p0tGc$kCTaOV|5zr5V%!F4MV!|3_>EFb;hLU88>TqMAbuUZnWi|P0q8k?XKWD1xn)Zzk~u^dJBq4Hq`-n;yu}E7%;7xnsu+UQ`>0PPzL&HD"
    "$yI|VX~?6nbljiI!-xW%e_eDq)#O46?iGR?B8c-tzGbHfO}E5#WOrW%n%`Yg4)r&63UD#gZ~ScK(cHp-8@#e;HqSir3et{S{h;Gh);h4e&YnAp"
    "<pSyb&H>@FvPDxgw+n9hdCJJuYkwS>pQZ*wz~T6<tu1=(^VZ;L3`ep4o2jAnva$p7lZL#c`#vkufeT|nzGwYhN3fsj!!^itF0g4FVz_9Z5AYlG"
    "5ZzT|V1!4S<<i{a;I*0KvpEEy!Hv4lUq~iN^->={lB63PIgeUG*QUQ}T3AOV7|QKnA*+1kX{f1x>uE6P8@Lgu#uv`;*)rF7^dL)@DXfrQ|GXZS"
    "4+l&y`H}XPa@|7l10n7gDZ~edMEztJcD`&v+zj{SjAuQa4TgM62c?g-&MCzkuju9Bg0uIWC>9j2wUC}1ucrdG$UiR{3L_ie2PAw=j;hBRg>)U1"
    "3enfQaDn2S4Yl^4FS_o$0UcrcRX-nak`#U`$A_a$iU%}|%7QtrBF=+UC|V3o_1iT}Ile~MlQMv=B;Hsq%t4Lgk!qDI7C1YUbKTh1+B*2T%3#>#"
    "m+&aZFD-td#t%#t(_Bx9!FYyqeW~#w%p(_tEkRCrm@!14kQO-n1mrZS8{_@PDlkJ!gFkGZ_3^ONmMyePafTE-DV(PsAGk%zwqZJk@-mKwA|3ph"
    "(ST1qKK?M+O6=UhJWZ6|SB799#p4K}RHJ2B@zh~$IXAsv_C|a7X;aUZ5W#<kLpiZfRb~;OK=TU5q^CHGiLCFhut25B=mkb4)+eQqt5WpJi9Hr%"
    "fq5;*=8u=>ENHr>3w_Ay$+MGH4nwn|J{`rmz662zuH$C^F;R-DqZ2D&AQ@j_j(&kB*~KjvNz>A42#DUQUGr=ak61%M`82+*MU`{jr<H`4)VwN}"
    "nF#?3?2K}*(?*!Ao6ANKB8}hm{-b4_X?^2KWs*QEeJQ<Q=+u%qfl3o816tPf_m0nap;ZSa-ih=jt@F6eaQzZEEH+|u(Xmhj71$R@Jx9A)Il$sa"
    "+v5*MJf|j!Z#<B`eoP}&xq_;cIs|2-S{b-9ir~x%vbbwEyRwEo8IT%39kcGr1V{R#K(q6)4C>h4od1@P*DI$aR)`6?qq}l(J}Jpz@~)DkQtq$Z"
    "A<P)>E}IQtRHKzHJ%}~1DXc)GAd&!6xjwVZ&U-!6ryua)7KZtltLv9?>1-5zlFSt(`aUhii8dhtdP1_{eX5gL_H@uSuxCrw&}YW*zG|z=j~mE$"
    "N+hE5zP+A^95%h91dhmHPU6bmU3Bu^3gZIMa91zd#fo$sV#WtKTMFD>X?DO$2y83;n@#gLJ}N*dnLHN&FY3&yOL7rnT#D*=uY1PadmK>=oP#UI"
    "0CW>?l@DgrjC_ngJ<m&#t8V(RQJTnyzm{r#iwL0Spjt2BG6K@1ILr8C4Hr_%nyhQU?3n6R;)fIl16_^!o$`BElZ@~00PV~C<jD3#Q++9@d#%+6"
    "FJH|EK{kFp=sRw~eB#qB&kb8DeRrvwgd5o|2!Y48e;iH0RWB2;SnNc@FNL9D@V&0(GrLYIJL4SAWYUU^Au`pG<AHIha@FPRUiPY2T5i`ES4(zs"
    "&*O$7FwVuflxyLc0r|CPmvsA#eXBu?qAOBe<lX2xGqv=uA@PL9$45-W!DBjdJw(*qlG!+6y~*>ww3c%+Txc9YoXYaMmiS2nmNfMLL2$+EPL_D#"
    "+=B)V@jDX)&bzWReX!>ICOo~!`A~KLy*v(+!;C?{wE@lCHqLh4r>{%eZU`k9xM<5?Gug*;w@|4OI^8#l$Y~Y6DoEHQjxw}e`1UyFgs;$1^_*9#"
    "GNc_f*nG9nRs8;4i(F0rrR7yA8Rv-$p9j{N^Sm#TK8P8X#(c4gIhcBq-{lb&55Y-u%Ku6cQo{F;Xc@lL_UWwl1Wn!rZVzf?H#S3bT&QE|klvA@"
    "$;ZEfE*IzK<!r&yLe6`8ca0LLP{C`C?>9znN{`9QXgm+*LH_hsgf>KcteOOqoknK4$d^|WU?aXu8{bnYUh($meX7ify)bam0?IB^v_y-)S5&0g"
    "?1IC8D?ycdv(oPp|5+)S!p_Y5k*cqGnG{uwo8?e0-vjR9$8K#(6|mW1JeR0b%P~(;B(J89()t_L{C;#*u8H5J=BHuJ!=-hTrrTj#(@lgAGEL?m"
    "OL4QOu=VplNc%<?XDqf0IqCW&sg2YiADEACu(TR^)W1)d(s&1v#ujS-R+m=0t<qC|#O;*7m3`HLuC5xR{5Fl2oIX_cWqey%QUa1*uVH%LI0Nf)"
    "`=i%BvsgwmLVJVUAYeX~_ho5+aBZaj?Y}`l?>(<)mr4C7?@RO-|JK+}`t|D>U;|G9-<kPv9ZW&|Q*<G!my2uj@D#lNv}{>p+o_q5Q@UM#@ot8="
    "epBiNi62`^@HS6BuXXueC){toFuw#<2~#h=cz&Bt%p^!G24)vc<3qPmTS#6Wv*>5V1uF|u(5U8jW;)E(nqR;nc5-18Mkl#gM3jaGp#E$;dEvTY"
    "i7oVxC4ND7U174ZOw(hNwL}tx@`?(``r_L|!ozS=Vg9i|{Hl?ju<@MGADMpMvvtQ?N63Wi#CnLCHDQ9CAW?clDZinFBr^Kd&=ApNFaYc{=jdpd"
    "*#M^M1aQWB4OG`asSS+;lo~PR`;#C#aT3^sYKsNpi?m$NeSm!!HR~>@xO5FbR^J-^;t1`95+SIhN;AeExz}ig;q+7nF95YmB~MD)-W;;Q#6ui*"
    "2NT7FL>wfj1EgO{q1dZbbeMFV1&32Y3RC*&ULn{6B`5Bg<P(4j9xOU8@6nHld=d{Z`d_?GQuF`-N5=xS2NhuVx}{JZJD?wV$<go!?M9h~y$<ni"
    "=vnZKb0S;uJktUQW=Dlg2C}i-j&Ui3Xuyv^n#QFU;1-x>sGAUwZA&u0WTPay!oEV*g1b^2t(bfgTV&L(jwga&+@n5&md~hPXhg8bfb$UpEQRLw"
    "^ipt|8K4CF&9&W^UyLP(u6LEELBCX~EUAb_)`K$~qjfHkaC#{Gu!$aJWIdS8<2Zx<3c|c-D*=pqOK_Tx#DHu%ML952Pn5(ETd0_JGxa`QC;0gK"
    "2|I#$boPMH3W|B*$p1#JHVR^Zc5|5vbY3g7OB1QSLAfchm|fzVD$QK$b$l0AHJE90VkUa5F^JTJx=-m?#Xz1y(r7AB@H@K8F~SVZ23Ll!#g$Fe"
    "6dnJ{9oMjx^sD5+N3~?QkrAIeJ|jF1QRgI4UB>Sp>0QDASU3@>gc#4qd7tac)=xk?<mT(korL$q-((zNdKIM+HZ;RR#xqMLx2tMKOJv`?$OoHb"
    "(XJNC^E#CZ%l2GnWI0b|B-!w;cC>z(K?Jf)3Pve7ub;V`uAN|7G19r_#}aRxE%92O)>s~!6y!(Ot0E1bXPZVzyd^Qf?T$LyYN}^_7_w;{L%HAT"
    "2vhWCS2NxO$&zr(*#^G#c^X`?thJsa@Z71I4wL8M&Oa#f7ObDH%YK{+%!*HK%Kk?E6CcO55<_`3&_Mm1u8K5#V%*D)=QEna9m5)_%`b8j5jd{P"
    "6HR}QIWyVP$_U=GVQrqP^Muwj+E+e{kKWkMkK1;m?8_RqR*~3!`y3t_yG>aM#GF2tqm7!e_F5KF;>p<MjwRio@GdEtn_&WX`By0Tv!$(wZrHID"
    ")z%Fgpk)dFrbipaks5;iepmA#q&fz*V4bu$vEN{@S7xXr=Z=EsI>yKAm?dx8rBts(iC&)Afhl`e8bU=J8==0_JtZa=={equ{r*CRw$Vsm4R;}z"
    "e^aD^pTL*kmF|_#UGwo_#k^c83H|gFf@oGgm!!3lo^NnR7rSI}GMc@__N63kypMbQg0v8~e)Evpy(A6m=@g8s<7m6OOxMQSefHKBXG2Mhdd{op"
    "vk`jCLafLYwp-bNL2Xwyuw5taU!;9gsjZ2qnovIrdlN77{I_)6m--@<cS%~bZ46CFprloEy#ycw1&=qVs1%8?x`MVkS0{?^$I*_3cNPc59z8gV"
    "@mdUv56PP~hhm1;(NJb*zx2s0F&H&b49gZ^ir|k0>4wn|&%?GQbB~O7a5jcWqU%GQ`=qlmfd!9GRzsk<Tt%rh@8WLY<hCR)Yjw50uAb$GS-=!7"
    "P$hg4axO}?A^8*DN!_}-3e4Vo$th)OXg(+x=-z3>JRNP^GFJTcfd?M^6|B4A|8v6g9{j%6<}x{jALh3pO{(+NZR}Df12HEQ)L=iA%{9C~IIrAB"
    ";9%aKJ8onZ6_2Xy<0I-}x7C8m4!>Ws{<w8HZ$70u2W#m>o{ENiTB92jC*ulZ08(+JQ|J8x@YyU#99A&A%?aM0ysO%(#!DPtZ%*tT!e+%cIt4$j"
    "2%DAb*>%X~Xp|(f8!A)NIvTKfGa@=cJSL=XRHXrr*esU`Tuu=_2ASUts?y9=y~}7m)gR!f1fQ)y0rl&*cKWx#NycSfi{ETIiA&$aZ?zo%Qk8;J"
    "3^al~L7p|%&t;{E80EBXnlrVi>PuFNQ5_}{$pTtg(gWh$e=vANh*D>`SVqtwHJdH+al-k8bCGF$<55Y8)QS{R;(Gf<cphh$na=`5104d&l&Mz|"
    "ES29BrI?^p%R_=NVz$=hAc&6U6h&mFeY+ro4<CtTnNxX~s6yHltv-tc0uadm$`y>!CP~uQMe}^uWWG^(OfgR7gU<;0U!Ud{U~)=NYMJEO*jk@L"
    "NxX~3%LShn8I6&z*^JVZfp#V^t(+YZtcWH&PIH|Qm0s8}HXePpUQLvkBG0@Aj6*58kUqyDsXBy#<K5v+#?1szz@k?b0^D>^erM8Iq2ONmEu;9$"
    "ei@H37-y>80V|a%Xh5bNrHrUIjW{>PtBZ)j-gCalBY~TvHJN8QZeVsPfi_X{Yew&x$Nv<(h%n9Wv6WXsq$O)(OMu@ORX}ExXzIZ*>#!`kVSeV|"
    "6SE8gHv#tQt~WM&`MAo7CR@BNISo2Dek5SwV-&qQuU>y7rG9^#(m%(R0biSZ>L{A;LWd|K+WS=@nQ@((Pp9IiF{^fnX<6|v-jT<1s$zf#(?9N6"
    "n)Y?>dveu18aCColSrD14wh(Kh&D;r7^`9s(@&wocyB0*wd^nkVGH`%XLnC~7N%HObey+bF|7r(z!KaW1FX-CEu7OALW|LS{P4%A$kF0VD^rB0"
    "1Ub)ah`X0c)Z1&w*>*D}GqPC5v#$=8z~Dx8eL@2s!Erz}hs`#vq`cF8AZleEBIACHZ)jL(ij}gT=160xkEdUkkIZ<0mnj9_;U=iKN)oj}`T`Oy"
    "GKk3mDV~L$@?70Yzs{Qw;z=&|e0jeLM<>`CcVk-2wq5cLHWqK!V_>W-GrAh=J8N4<da<`Vktr%#E-}Y1?nI`cO;-A`;i7UMnab{bO=M8JWkbNG"
    "60yvXY-jA#h!|;g?(&)^uK19*E41nQTC9DevU@T8HoPPlH}qpoB#kI2JvP&vQEKEjC@eadXt0<V=O72S>`wuKMugQ<0r$KZqoTU;KQyn)Z{NB8"
    "!zmFhWwuP4QgU=H=nwuzP@aT`6s~uX&T6IIi#~8K)X52+*9CLrWp$p@PL0)KlPeMSh-N3)1nD2VYtZ5{zZQiioQ&h9Mjw_5?1&6DgNY~{eCO=$"
    "KA{Z*F}CQ^D!cOHvIW>(dfv}Oy5+L59@+{nT}P9?llm2jpJHIq%b5c!TV=tyO5wX63-xX(+%)*~+V}G20x1JE6qX1JW*0sa777t!oXmGHdY-^8"
    "xDeYA5H!(*79vJX{+@Vs(tz+CJD%VYnft3w<EVz63Yp-6ob;MNG7WfIZA!&_Gzwd<gDEGf{6G+O{|<hmL{wV#u|+I@io>ybZ3afFuoJ@U7Uv^2"
    ">W+-nSpq=?6k^;ckPF#H1H1~9#LkA9=^tXzTmz|-nbDl`rpp(7;*pv1H)8v}H1b!}EGpsYr5cAtiT`vBwFSKqJ;FVRS9jUNh)p@c<nhF?^Ukfz"
    "IMA43VNz9n3l|l=HxyjcMWii8Yy1T;7>@SAo)k;&=x)M3&8|x^q0@XKQO{`7tHugP^RoNGJdL+kWbR%yQqC2qG@h95I6gQ`Lh@M^I-8glf*cod"
    "T)}Yw;9`eLN)|6EG9_qu`F$I;RIJbczI-JwYdP#We^^r&lW;o78ysOAwdwu$!%g}6)H<z?8Q&wPH7ZeM7o%V?wP*&FLbl6rdA2<b(iapDPEpS3"
    "+^91YSC+0yTskhX;ZU>YiIe;aS@U?d3!l%N-1fJresb?gS!rT;@LM9I)9S3b$PerSO1uOs;BL7F5kpr>m=#7Jp`<04z_l9CoJaSFa&c@SCbAq3"
    "!9`irut10lQ-f3EepShoGL|?s+eC&%hH)ZF#trJt^6L)&a799o>N_vc<}_>MagHTR_6m$!tUR(4hVFC2HJ){Rli+@>b-^QarjOSwCmd9%MMgb;"
    "i4r$T()l*)^>gWb@27zUeL_7^;wA{iNhG0LPjZfa7%`7`vwMi!;!YE}&hu)jam_4rm<iBfyeS_h%xY%Zxw%P8D#z#pGT-twK`YqWuIAfW3y@~O"
    "V%)`R_1#ccOS#tU;%3t0d&O`XIs!9OKqg_V*eLCE`fUTHWW@>ZnmWA~P+AasEMb^h79URv(-KTAu4sANw}$?FKtNhC-fQL9cZ7%AZoCU;zhsd="
    "^FlU*%+r*c%+jrEowRqx)IN(X<Wrpp@xsC$3BKkik8R@EOIYQ@(7??~qFd9_KVp66RO)5N-zYB=%0}Vm<Xze7<B-!DqE==+NuN1!=Sx-Gj}D8v"
    "o9x$iP|Yy!t2utTC4`4UCX=A(3B1+=cn#sO-rpF-8PaK&8OO03)w|HAaUJv%ve$T9)235PeIECCxYp#gCoAgXAK8LW|5c-#lULnMaH6EE3J`SH"
    "{D&<DiB^5V+KDt-E(oU!<Fz!WSQ@;_MEGmodNIy<1}bI!$u<6?D<(Sq$E_{K006gs%;}G+Eo@faT6+B_S4_j!dI?NdNtd^Y@DE9gQ=f*mL_Om_"
    "-CxD=qML4p6v8Po`ELDQm}RE&s1GX79)$DNw?kfQ_Zbs4_VR%-1}PxpWmwZ9fYBxL8;^SWgUMGnWUO=d)>ystRpdgI`zM&umL6F=xuo)4D>zXk"
    "oSCM#zaW(Ux522;YJITe;?k*(;;l~abwOQ%87!(`%H>xRM%9`x%&chJ1cZvBO32Qo7*^!8w!CzAm{e!W26FtBc0~ZaVXXdUp7pdg(CT9o>r-O-"
    "yR!(>sS5sO6qmD3r@BmQ7&?>+T@vD<Y<Rme<D#QVF{;-;@dY6l>fCre^cAM(h#=4e`#HwkK{3O$eroEvy@Dn7M~|3MGyb}QiMSwqas_%qL`!*E"
    "Q|Ev@onm%Q+G1u_WasKQXl^SDt-B(N`Wd$b$Z&qEHh*Pg^|!kIOx`waqe`kyd|kWzm+Ls5v-~V%^$j|}1oiGZHZx{nB!Ffiir-E!=q=BjY$?g{"
    "J#%EnbB~L~O=Y%<V3q(hRrL*(lSkn+S0ex`<aLd)%L@24_ghri#2&!T@-f6d=8bH(zDce#&N`TD;@ySJY6yF>O0T5FoJa<kE$k@e<|rHXY0FGr"
    "rcvUECCzx*X+n2|qu*Q{(IeHm2Dj^uzzIiK!!}+w;0x*Li!gu~wsD26c+f_pTWIt_LAMxt4)R-e2<nc4zbSVE#l;yqfF%?NRN6~?tXD`V(Cm-_"
    "*s*1V+(j2=xzG}0sJh=`F7uIVsn)%oQsPn~YH!&oE4FHKtxH*?TJqg}X(;=s7HyljXibHq+Z+t(L#8s4`Ghg<p?URJWK`=oUJXt|L6jIMS8S96"
    "eZ6tX$?8OXMY@**;KLsh#4p-;z^ZSwO;<q)2h*O@oHKl&ROVS%4@ZB#*Hhsa7QfH*o(oJ%N9S=^DOKNC_S`ICOTf!#`KOdu!y0P!9@Z~VtAM$k"
    "ys7!{Q*_hNV2Re{Y*v($d~={j?9r(j>HRI@2bibi_7w)|4}Rszwj$WTl%eqPa_M#qQkXQ+K&P+)k1H)x$h>ZEn%8;hN}OYUFy~&jqt;$5aV08("
    "za%uRjUN?L0T}M6NK=NH5`kbu`eGkUs9qyrj{zSIW!!jc^AoBDHU#MlCY8wH0|004C`a1Cb)6pSoNB@*31SRx3L(c{T@}WE^ND6T%IwKfApE_a"
    "^7Zkc((Dk}jzaphi~5Vy*Y=z)rY*bzTlAJ`?DfF5_INeZard}OTNKBN?vw;$N?T@=QplHjeYvf-&aLw;3j>7Z>q5}8L|AbAE(+tF{vKyzb;qm|"
    "JOGTlHJ|IIi-f@Iog@xzF3Up2XH@0`AwItVyA!qT1rCJtY#5b96}}4y&fHN0M|u|I4v+y~#BKGQ%Qeby91>2NRMJxEw6?r$EA^c4ZC0mT3H|w3"
    "SnKiY-c|E?CDY-6Gusw;eq{pBA?uw|Z9a@<=KgaE2HGVq*oo+g#kM>;D{>b>M~>DlN#l_7IlzY+-ZIdL-D_GmetBuxeht)yDN1u1h}<79CGtPQ"
    "vAEkH*=u++z#UA40ve)rUlXPno#u|o)hceAQFC}qrX45gjFBR9v9(jiEZ#hdeMH{zY)8ouPRD3(7KcopajrMFjnth6aGcu?jpKQW8@N4IqavH("
    "F36+(^uXx>x6fp|MNCTF(;Yq4tr_>!Gbm!J@>sU%q}@RWNH^bvZMnE-bUhnwKA6Q2V4bTXL)VbkYOapO%e%8FzN)bEo@<X&Dj}X%Q{H;M#zW@q"
    "gi2)z4oWmSl4lPzZWKDLJNs)I`OyMT1iFRHoCR)sj5^L%BhKT_p$KbF8%u%7dnYZVkYWJl85SUMwIu~j+d8_tg$>yK&w&dO_Ikw8>^dTu_EvrE"
    "3ZcYd-gU5ax`26|;pH5r9I=_%?-9C-ZMH?@z6b^qjb8W3q4Brm=HZ6XHnE_ZT!RY8>bM6IabJ)mIc;}!`d;LjxZrsIg8l@{o_Bw&#QyGqd+l2*"
    "qR+0c$ls!2YU2wfQO`L67;0}y2^zqzsIvMTeVJV6UHf@DYg)+a>WY3?pk%jO2=#LVoN;~cNoTp0i!;-fg;-A4vH}l7oB*DVms0jw^tYE%`o?Xa"
    "7d$A6nJ2HX>~<o`^lb2+_2>R0khDpJXyqf5YY}~P3j?ryxs=Dw6`sHv^XfhfC!$SZfPj$X54*6o&0RTq)N6iwcn)M8hqMPF7IpAU#=EJ`xXw>="
    "7qTY#2&Fk=Fz;{;@L1*dYkBNkAp$v0ojRin?|@B=SU;f%_Aip&3+zC_qA(t+u#2`D-AZ`&--vFyHB?OJ!Godl_^19E<3nTIsR#NxM{S}T#X$&{"
    "&;|N|AV5h*Z5M}%qq656Ipx^9=!6$VQ()Q*NK%&uh;lF>qXP`y&^pgXa?>H_Yc2%<EkAk6s5<0>v^(tw;@R}}1$WA6>Dnl9QKQCBmpaD<RG^8>"
    "AdG@3GxyjStuO}mmMoR<^^EadGp)DBkuKx@uj-`I@Bv4pjpIf~(HAZMydKwgoFT=l`wL}+2!XYIEZ^sIE88Fg#q5fh#A&UX<@DhcHcj07Z`-}N"
    "_ZaBWq*BopjhX{`{_gA?B|3WAcz9vzFVofdx^jsZPffP>Q|Rd=rUpr~<}br|mFr}PlC#TbD@2SaogKCMty7JMApz1B47$x~h6ps?-?)V`Ut|K@"
    "&nUAfoJ;JeMkm&phgn?0GC#oaRHQNo;(d-K6GVT%JuZc}x^?kyH!m}OQ$Xh`Z5w>4yRS>h-vR|wukj{33&*P~JsqyI67U{quv<xIbzQ<s(gR@v"
    "^zaTSXtuswG7qb_scp~n{i*473pFjur7yQraQ^yORab8#!I0Y}vh)#eNS>5n{y8o#ubl9xO2x#r_>;XH;G}UUba5dR8mDMG0zy)%kEo#SsmV?&"
    "(V``+@-o2Gb?ZnUk9y@&56nN<z!|J3l;_3H7c?Ln02R3ht(hjC#9MI#rco(%V;13}V7`moLE8ZF0fPCx94{sSg!^m(lUef>kAN^@GEzpN*xVu;"
    "j-L^MRLKC62*AX^myUg0n(A7Ex2u;iWGe1oU=09YZEmvF4q$*9Ex$6C(7huaudVSvkKdNWps6?HOd1a9PL&qcsk67B#txcH$Jdh(Hl@f_n}YPL"
    "_cx8DYM!3JP0)Dq`y3pp`D1a9%ohgQ@C|_pxshCijIu!Hp+4Km6kd?4*EQrW83W{E&Q`3(&vuqECp8_TB-G+=NKP@sn}BgVLz^fy^_Zy>yhAJF"
    "ncLNzY#i_8O)ut#_ISU`<297r??)Lu)Lqj7?mwMT^R+DM3L}iu;>FZ&<)2w3qr3AnMpTjEqJC(eF&An&7pxNIQoT3=lG-djk)&T;_C(-|yrl4M"
    "F#T=K1(xV;TGA!_;pwj?d0i|VZ`%2ozi{-&*KGLI7GepV4@W;urWoKv@<qqFghxzaF+DVOO5F`otkJWN^94?;(K<7~2&h5OuG2V62ppMC{_)=e"
    "V#gU4m2kZIKT`0PvIeZz%;e6)+@EM1_GEpe1Yyy{JZG8R=5I!CIL<~4lM{CAqG{FvH7}?o+*0`sT&#^2zQr}%N}h2_H_jJ$8sm6(g{MBhp)3O7"
    "?GJ2ukx%3MFx~5nz?HdZ&$9T25wTMp2d^QBL!z6B2E6LJw(^y27zh)!Kmr;>7`}7js$1MUucO?$h6^<Cu+71F&6KG=v$T@5OX6KY-+;!fIK{v2"
    "tk<LD*-k>c%*GjcW94P|B9`z6Ss>g@CyclOXfY%Y;)x4q?{J108wTy(XfkltG>XKux-wN<nlCtu)NCOg!;58+m%;R;ihh8d#6*+Bwo;r33UB<*"
    "?3~y*qwhX}JDu9V*4n>Wz4Cg(gW$gblYz}wUv^=XedF`!WHz$K8;5v8QBw#s5XNCKpTKH%%XL9t#2rn5EhIXV8p7o+hRenPv1&Y~jw`8L2qX6g"
    "A;GDur<SW5cedheU|j3<uwAR_$6if!JmGq?5~6Ud1=|3$vw77_Uqg6}eF>UC)>b)^fW}Who+*P3BQ+iu7o~Hh&lh5tPN8ddlV&Hg8vpnH{3K{x"
    "G8qwqio<kLBm|H9&8nCgJw1x?v-GGAo14HmMYSN_rQp_P`nK3g{qfS(of+(^XCiVeJNiITeO*0LugJYcm<pM$i7!*Q8%jQSad4(bjMSS`G2(1="
    "%d>t(-(ijzX@49wG<h-NX^q4eCp^~BZ(<tXTwr!Mjd;=e1)?qp*}hJ9()o;!x2?N}a<1jmC-?EcYM_!t$~j^kA9g*B{)em->D94VLivn^&z*9M"
    "#E>NR@zskyqw}2ugx1+wm+nL);S}}SPR;*@@XB`cG6%k!VXa6m(JNi^B^n=REV`5;LymLNf;ZiIMeir)n=6*K(2mjGDD*t%={!!A^Y}a7zYsR%"
    "9P`U;d}@`+E6O#HkpbzSff&{AY`pWVh7fKc9K`fj=YAAn<hA*@JKxZeudBdu3ZP{)1x8x$-o}d8K_OifABR6lu6eW5_5^7J9^VT%#z(`QS2@#<"
    "EX)z>dxmVm<>@jtDJpX>&z^Z48Gl)3B;kga9}b~a2?nYKD+iukq`2cA5<Su}6GaFTgZw${F3sVIBc>|9J*qyZ{1hh{8n;v+-@Lnzo_jK}i4*)m"
    "_f2ZQEEUhF9!}SAC{iS*U?HCukpnGXmx8%f|F*rJLZEK=v~d}^W<j?EVmI?LNhP;rf+M3!9HVQ06>G7L2xMcRcNr``MHhy=jP$$nwFuK(%}_s4"
    "mh}^hTqMtllsAM=9oLX&5Mbt5@zxhR`6Uc*%mQGgBF)B3s5ddC{p1?ja0Q$Ic(~0)8yFry{aEHGg)Ka_6XUPA6vLZ5OJkgYk7Zu+-|Q+$&%rn&"
    "?z_7WF)bO_zB{Z>&YuKE!Of-Y(#L0ZnhcG7!UwAIxrIU(>Z90=N@;o7knw@Oiw#--BybGrHuxqPTl`4j<#@TJOkpM2DJ>9a-*q!zvNMjTv6p0<"
    "v%h+rqtLt-IqxK`OQ&?8{--?4rtf;qk!~_?TOgMh3iI$XIxd}YPhdH+CIiX}H9#h0@rL$~=Ccn}-}d;)l{<YJfvtRJAYULin>`3mR>D+LY~|q_"
    "_UY7Vgm@Na(R2p+fN&Pv@ND@hOghh16HHDOncsTdB+X$vBSbK1yP}vFayN?NR9?6VlPy!M%ymgaQwN3Uc=2JMB93I<tEP`ny?5_VP@_#S>1CW9"
    "%lf@k(S_-Pn{^z@aR$NA^Z`XT3#=Hdh3jrc+E!Ad!7UnH(6|#Y)wvc);}P>xOl)Xs+*rZ7ye^-~mO0g~k*&D8UbZAg`{wGFtC)H};U<o8_}zhz"
    "aUbqz8||p8y~n%IP_!}Rd)h>DanY%AMHGO3h;3=ywCO?+Lkg2S_u>U)eB9Um64J7BksekTU5noJ&3B1eKrKsx10!gzic_k;LT~prfZvwey%aLd"
    "v`HMDN{Z%n&X}}^Kc(<epH&+<J_<};-z28A+wkX9zO%1d9$7Pw!sv@ZzsJA{4*4IM454x6;=O6n-ZdZ5I(ZG}i<c0b#$+!Ih8-#N*SaY_8nv_>"
    "oW(ajjI;()22h_ll*4a(EuwV=$zA>*(fY}B_ao_r^9vp?;G`r^c3W;iRgw9-wlo7;ZRNycpU32QKgeBF%f+TY9>%%I5iqOXRPcROBwE`0x%7OG"
    "+98WvsPa1)SMO}K(7uRjy%BaztvKra)U^J69UDzrconxdzb{_<mHgk_&pvg$`&djgG!G(n$H*ENmcn_^=Z5!~A1!DG2qiUNJ){MtHYx(I$W_(!"
    "HnXcw)ncyYV*_jMvh&pCoc_-4n-(p+o&k#;r&Z#lFByMAZ9da1d<d>0thQ8q8pQaMT!9sWouD;gCo>~el|%^RdxPGDq9OjI?zOg^?d2>kQY1^L"
    "x$_AoOV%gc;ll-Bd1fEFiW<<nzehtO81;e(nB2>Ui+X34faxT=CQ=Z@61esqbx?oB;k{Va%C3R?x-j1j(BfIr)!cGv+P+kr&JFhD;xMBeNRw+l"
    "{SxHF@%^7>a>Q?+I{UjiNl=Alv3IgVYR4m!C_IMTjz+}gwd({Yo-0ct-;2A?Ym>jzCd^^P%LgY9M~1Mk($QYAVnJyL1q2q|z}sVXcPMM{r2f(`"
    "HU45Vabf7ItOjO(55|7r=yn`2v;;W6!>=;q?Y%Ha;*)Xb>JigLu#Ell7hH11&dp2GsgE_hsP}|EC)f|w#Nm{G)q0hM3!LPm6pQs@F~Ut!`&4m9"
    "8#5Je5?7LQ$0rS)^*G?}4xu^iuhH_3rp#U-+p(;+vxsqum89vuNy$qci0;WtxciEgmAV**0g2Zyf`-o-Zhej?Mz7tMcqqmv;-En;sw+LGP-OJS"
    "mhFtk4oRI$OpGJJ6_-TuQcd9Q9nalq=}69WQoEE7F%Vc+^Xq^<j%#;ZT}Hs;l}b51JEbb`cAWJaa;q-cP@LvvZki4o9a>B&*;~mOv<6lfL(j@%"
    "OdXzzeoe78$zPdDG4H(bhWC5tX_*^lS}@J$81e$*h6`s8j}AThCCPIpuPS-nU1ei5$|b}%PseDdk9W#X!nB0R5?zf8ni`u|yl;M+%O@HSmzGcC"
    "m*8yR5Un~ii8I2cx@jy!zes{An#pW>ONJ0!^$;y=6I+YK;wi7s0GEV22|K2xyQ})9uRWXy*qCq-YKB(45(~T++*N63UCC7KQr+^h7MJBMvb+Ba"
    "uD=la?&v8_`%;!=<{qwtu{iSP=#4SZf;iJSQWSPNmgFS$*!%r)D?(s$$-Th3?l)_b`;e`U;!&;-Dg*Og^aj*wIqBofax`bMF_V^Z^>X|{bsBe#"
    "cZN%JRvgRPOec71e9*HNQw<x-*LSSKCuiijz`G`)jM}8T#Q_i-6)ILb;O6Ivc@fD`hIIcmw9`xTn%x-={T9Id27Phl1vsC6OTNyoTTqt|sJ(17"
    "Q}LN>h5>K>>z3Bm<r~qIoj1~_*B()%FVPgm9}rD(;5%N%ct$~Mc@bSWm4mjOgTY!03TFhVSjJ`=FGh%_>iEL+E}ANswL8%iJn!m7Q{#ISd#c85"
    "%B>^UjtAlN7o%sUP$>aM@u=1@kj1TsH4{`T?8ebZ#UF~Ne_OZET;F^KEP268q<t10FH{vrdBlNkj)%H;RDp@AhZN2Z7>@X>*iVqph$KO*)0+c;"
    "S8-s-_POrj@`m<--RCpdbYq}_s`XT@7~<64CV2he$QGuTlgZGr<HTa=rxI~7t`2bwB(_JUfWdFH5jtR)nt)m%5)xLI2392qPLRcq1D})C8LvwH"
    "%jLCfZwkQc#kNIv2SZ!L7W<2b3@oRB%1aUs##)U22pkBFm;IE)jWe;F$`v!(VO7PRy2plR1l@d9rfPBDIxaG2%iZ4G<&Z6(M}MDH=;*j{0fL_G"
    "P$I3Jjl>bri?<65oUmL_T0J{nnG}x-=?8+G1C`trHi!*J0M5#f^-|+rcmw?O^_&`K+PE5x?)xO?_I5l$=aow@3a6cyROOsYkWp6h6Xyt`!utuG"
    "q&<BwTSQmN#$_V*&dXyMw&C8yMm{i=R1y$`aH?PKGf%hr9H&%xoJYM_xH@U+m6V78Zqyq|=YBRtPakoSy8lVH(s<gGcFH2g$y`sx1!JiaBZ?zk"
    "7yuv9GcoSJQjUZ@M(N@Xt&8h#F_NB|r*V|m$*jh`=J9E190EU-u<-^oyTA!Hu?_%|9`U;eahaQ^`V)^~UqTn|r4qev(xN;TY7wY|*X%j)qgHHk"
    "YF2Qh5E%9H6Uh`tS8+b)j!r!FmBJsgc;DsypiD8)9ZgR0t`15p-NAwpKiI+L$7I~cjL8kEFyg#iLcj7@k%E13<;T9k5U1p=ZF!>&6b7V^X0pUL"
    "!3steROBcRwwKRPEtN<~qKS-Pz;3#9OYG1`@h>zDJoxIkApC-eAM%LB&UM^+ofBduZ2`Dr{aa`eytulUc0nI?F1WuPV}fDP7|zW~Z&c2S1s@GD"
    "l3V=w)I=w*OgDmvl@X#s7jC5KG2?}&-d$B;PlDX!Bc(+EvkMWEI=UjR=^2zhUhoH7iC#>sp!pYfx!$>^1%i8Yss(He4Tf+>Z3XCo8+tAVXK`Kx"
    "1(iFeNz3myy9r{oYVp+&6v++VdqkDVo5aF$@693vjU6u?%R<JVkV(uz+W6-tA6&GAPLkqh^VtbQ`y!&EBHkD54KNe$8)I_2jz4NOVWuUrgvuz0"
    "NeBd6jOc(oAHwKBTa5vfut>k(;CA1C)*p@kOzBNuAxQOv+?Kb<D0BhfB{hmpf^kfmxR?)od+eeY=5oLuqT02}2c17L?W0HXAY-f>=0}(J@q5cA"
    "PO)480)1VUTX{k_Q)1X){E@ExD#CaC5b$D;T&jLe)kqwXX?)XI{F+*cL^A}(fZ~mWP1;|B8>F%b`WKajK;>>y3j<2Bo<!u?Ssy1^WFsw^3ooC4"
    "YP117Q&OX6fzoCdV^z}%HPuSn`QdzpXmuQIVb%7y6oXFDD9GmbV1bhBn?3*;!YEpd!8Tn#;A1UpTzU_l#wn%t4VpQhD;Bgv6s4}eZjSW{%xnbH"
    "8lD*$K8EgJ2-=$RCWY`1jR3bSB>lsek$7QI?t#So`kXT|sS&!6%m!`3Bv~l|6`K~-spCdx&M{r4T8fXNPEAt^OOGkFF9aLIFVq%X9)Vm}Em~`R"
    "1fq=l@|umaIe(<~uS5dfw&iH4C}&8tZg6{^;`y#(uxCrOVx>Z@T+fS20-=HziGZ-%Fr_UY<}!ELZDoZ^RyU80jGl(y1Jz)P@@1~~<$%a8XuKtP"
    "<doyK>YwTZ81h0VLh8}L!3vug6`W2d1>6^{8_6(QyeE6DH=(98Bm~ZCh`XKTS}G_D<1Y56P*^!->g>yqW%~&U-bim-go|oLTX>`it4wvai*#MM"
    "GSAG6RU=@*5aD=`+4W-$L5Cu*ts?zEm=hC{8(Y3ZQ4pZUA%sj3R7lj8p!;ah$f6GHUO1uG?14nrPKe?g5n%z(^i1%6F(4|JaNoRvNdT`x*uGR="
    "7r+Out8b;ozs2sC^g;b3zBse5l&eNS;C<nNO7GCi1Jo^IH@WPIP<N$sDsSLfhiOb)rZ9f$k_lltjX8AfcyH__0s+qmjXjqu#lsoutoZa$hd37!"
    "67>?#2clBou{j6Dx%{mV81+IY*8@XuCP-Ti{6jfprPS2|hEnDX2WtXpH5$3Fsl}>8BS3MJR=hDZ^zg?0jpXRENw=|V@y}+RJ@EO4oPH8`Do)uV"
    "<wGesdY#V?mAqxbf%)oW%;mz<H#!8CrD8ja&FGO0Va(_9kP(6}7IS#-xH10~w}Ht7{EbVvBpxNya2h51g=cPgX~+Yq(EWTdWT(<gMeiq3vS<fJ"
    "z31NLU8UTR-@>B7N}5)MtNgWSC^gq-i9pJwdVVH&g^>eldnr=Ah%GGUfwSeTfv8(e94yOK77jzV8|pCs0P>&tswM^l+P^ZX<6gWJw_vX;&tbgi"
    "kO9ZuO<P`tz#;5&kxO*JRW<xk0FUE1JPJ&~_Rb#tI9iv+zFwKhg_<TMW(M1SFw_8*7T?jq4qI8{KXlzlzE59ybBA8T%&2yeL?LgkWy9o$Xy=zD"
    "9S^sX-6L;rqQ3{L@9_80Rrlwwf{&+5U08HAy@Xb8xI)YcdBa6oaDNH}Lyg>SEa@@x;<m8%xm{I^89$Z?&@7eOd{2qv-ARyLV}9ltpVlYp;2Bb3"
    "psTB#GW9K{Jw@jkPvM!K$vqF;lC5_C%FZVJxn4$Yl7Fg&T*0d#<J~<jWu_7j7%tPc37z+Di|pUsBAX9Zxn7dO=P3q1bD6jV{Zu1Bbt{5U178VN"
    "2DSMX#)N2hCw3<gM+n0+`)u@`S*}lU6nh|Byr=}s1T29ba2|(Y+JylsuTGzv-Y1H;?QGh?^~U4e^0MA6`YBrmTO4uLff(YGNjetUNd+85cK;Cl"
    ">7{xj)Es8uWU(f1IhN-dLg$-7irFQjuA7@_HO?)@kEIRcqz+Hq!_mcyOTAH-njYK78{-Qf*3TWcKUt6WdV{+{@(>Jgy@CtNk;8bw0J%1fkEnM0"
    "MTYi{w$Vb;s?tVSq!q48Qi{MdrHX3tow9<S$O{G#+Q{kF6by{Y%1mkz*$8if0YHd;$Y~uF6+UmAe9$fsCe;ct%I1s+c=a3rF_x9E#X1%jBbQ2L"
    "i2^x<<@6OFt6Kg~Y3G{cIF1A13zZ{Ckl^Dmd;e=JGhvg^gDO|gkKLHv>8_Gxi6nr`FU8@o&2m51IF~)Nx^-v{gUC+@K__=V6jy_{Wy^c{{E^>>"
    "whlxq*=)WU=n)KSYyGA?4Nk3@$k77V2=20CocPw>d}B2Hp|atKOPL8AiR+C?-d#QiEoy{2D0XS|Q`kAizcmJLq$0Um0D46PdxW<C$7u*}ZLO8+"
    "D4e%zI&iz2gJM+uItC2nobz&ncu@D|M;9s#lxhyQchGd2_^>S-{UE*H`f;ZW4JkGPd=F{p2OCeQA)CdBAHlhD;9>_Eaa_;1O^VU&D<`qq7~6eD"
    "+#((xt{*_U>q=o8Kfu}U$AgPP8Sj!}i^8mLC%Gv3>rnD2WfwV#p4834yuzRlx9=^?1nq+Qs_`CSC>UA%2CgCj>Fp@RTcxuwB>Fv@vBN9d(ZSt6"
    "oHjebR|SJ4&8E5S<c*<_crle32(iNUCaT@Fy9!<Ai<A{UdCaPIzjbr}YDj;Otke*{*I;9)d1S|U$qEn+36AG(naM=Wh`dcvF=00!D^vs_Fsuwy"
    "4mk@vmrjoli_f_K%p0+nRT+q5x(oVOvcWs?a6{JBfn-<+>Rwz&GVye3*D=mN>E5>e>8i465TgE-@zeV=l?wf}DO{|hAeyWdBiKP)t+v|$y?~B-"
    "MHqQ7A|CT>#*)qmVH{I4?%0~wc9#<;j<g5<*?4`4ip$>bkEM?65(pX4Y+Dl($lbad?-#NCJW)=ICYo&0QyRN(W5vb7Q8z^B+qt~Df@-HIZVqA6"
    "yy%ByNV4Ae+lk_7P!v}#eqs+_L*>w#+c&c_S|L3xo;ztc6GJ41veOb#*O#18WGLRuUP0v4B}zhQ^*Se$bZD+qpbt<6Z#v_yVGVa%ecC$OA%iw;"
    "BWs1R0A~K4PhXu+-#fdH*Um**nC3f$4b}8MOQi2W^sN_1rEfku9`)r|N`=Gu@tbSHu9F>c^u?kUJqEMMv#O2ZWE+m%>3Hl9#X#^-tKP;|)^dq1"
    "p6||=`(k#Zp}vylSN#d3D7i2*W}O^QubbkK$dIooPxWSDi8YEwC`u!G&c(&E0J-awgXWPYYT<LGGHcS@*bZ=mAzB`Zhy<I9$3V&IDvOO>A`~`I"
    "wE0bwqO5!#d}7LU7Gq+AEjxgx#%;}CP{iw!G$W7hAe{n-5-JJW#Zp)?&dqHQc(f2L9Ne`160h(=I2*`tl^tiDA(Ss5qGNMMT`|OJT9UK56IY#G"
    ")ap`~F=@#C(qLpe(bSAbC4Rq>b&KBPJ0X<yXFl18>mdoujJYgRH$~6N*i~)VzJ~G&SIw(<LQO2`etyu(C7GvV)r<`d!NR7^c&k?4EJNr-D9`5e"
    "W(eZ?n2S@>nZw15wr9~)cZEG>&0GiIoGadRJn9|m(dNw%K7`Zb{JwvUx-)#=+4SGb5K}DV*hx&#G(_rIllF~y0IwTxC79~5L#*zES76gas;qS<"
    "s*N{m`GWD|K&y>oIK0{GV~2LlJ8sFPY_)|3o=<TpCcti<9}&X29CAniEY$UYN{Tp6B;p$>JNXa-a6Ys__wuJJc3J&Se1;=AnO>EC!*R+Gexscg"
    "G7adN!zHm;S!ii~y^X!N+DE}3Ui=SpT3#b2vv(I$79E!ZmAz%?)1wQ-Oyx{`;n<Y1cVlzu2TT%{b$m4tG0#1)lFAi5I+8;bNK*4RcW<q0g_y_j"
    "gu^Pw2*np6?aWK_$-uwfyGGbZ<snG$kuYSRR~!i#D?WAvF{{pnT#$Y<{@$W0WdpmpY$Z#JuI}vzjfs#7%nIkdGx-XFbQ{rv2`5=Jbrk_2g|3Xs"
    "uD@vvDSg-Ss6!ju2<}E*^i-v|K7wqFgEI~oO1nZttrxFJ;7?B;8yZb`O6RaBt-_h{?TEVSKH|E2{t*|yo=&0Nu2nRi!ulpdu16%&WeTPS+N>WP"
    "nh96Xo3bT{9W=PR68MCb3B*)*60TlIzmxp@-rA%XlD|1Ir*eg<XwewD+87;$lMljdz9w_@lnhr;08qr?eof((@yYN~dJ2JQ5mV+yh!i&=r|LN2"
    "b_(-Oh6y^?#kq$;6bHEx{-Gs*gm3$YjstA2c&Tf{Nd^aqS4|dvg4Xa$anKlFbg7SbF3_wWi_D{Y0*32V8#g3enSn9r4S>RDH~UKU^qV>-iwK>_"
    "ql|>uqUEK78b|rOufoQ{S6QLTxmy+;J#M_R7XVHJynyu&UY*abYbnDo3vs0^sU&n?c=L#4ZP9vG#4$i8&hF|Ck5rARPzq<*c>%=OePQtKsNL|`"
    "F&zqP;^%OK17|&Nhd#G#V&OO-N8}sQ0PvD5G(T#NZTjA*>)1TQC#+|p6+XXP#`6WPk4Y7pE0xW*ew2^mtYW2y<XOTgD{^I@aU2jRwtyi|jDmX`"
    "eMPeHSTir;LlnCSt*T1dZDsT+&{Ej+d1!EOJcpk-2WrwfLdSM~7v$1b(UE)GHlj>BJxY|j+$6*b*I%+NaRZ@QAJ4lU8C{G4MBwo#Bq*F73reRw"
    "uxH2XkF3VTIvuw$0gP!CW4s^!fGK$(m2U(CWhWzxW6z@vD4y`lqbgx>SJCiV9$9WSC|03#3TCfZ1F(F3bf!22E~?V+EF}^g)OD=Jn|U&@jgVev"
    "4IhOR`Yj-Bk1d7U{kRq<zpZj9ltja&T5H}LleFFgx>8+qmSW2C`1PD{Hl%4NX%Zi^wsMm8U*xxA)#~YQ@>^C<KMY)jQ-cIXCVixAu)QT<!W$EX"
    "8@(8MM!d0nHVD$`T`4AW2@v`*5lEc1{XH2%uhA9T@iJD{&IALI@bd)qlklt@?NQ>_gf0oW$6v*c3GrnH2S7|=gg8^7V%F5&DY!Fck-6*qB*;57"
    "D#}H9#B`@4<&56K1S5L32Cd^riJ9(^2vdz#34Qt%<CYbdQ+v?=qP;~r>C!)|i#yx|sp;=`a9k>OG<F?uM0zKs6)gP9_A?QjpE825OIX6uJ!6B8"
    "^Ut$5tL3wPxtYVC53os|4;XQ$vziM}y3BiUamI>mOleE;-)`i}!-I4wUjr)IXZGc?0cak=Vejan`N(eN2mEThNW@v<`K^YfRfZ`9<J!fQ<Bb`m"
    "1;UL}uoXL3S`Hve%NNesUz1gekJFR>L^lg1Oa9D~c4>027JOT%bJ8L?{L_u(d1Jv@>yADj^jq~Z%28@yaB>N5xqu%S3m}D*dBt3m%sZQ%u95He"
    "(<_$Y1$!d}-Xaho`#*()d*{;CQSVjoeLFbz>@nW#PVwsg*l#aA>_R!Zm*0v(Pqw!b4Wl1poubJVE!5Ux6e8*wGS*`>!vMOmsUDD%@<sr@iQblW"
    "upF16+IGb3v}pX_pOy}IbToJ+E#0*<`px&8M<EVhDCv*vogkKbMvzOWJCADPIlo)gTNZZWq;Yi}S?CpfKR&n;94SRp2yPikOmB6F{`o3WP~W|("
    "NyD_uAHO`^rmT!ZHZ;E4t3wN*NuzjWYhFtY4}PV}EiD$Cfr6Uv0f>B5swrDF>Z1(2t#<oZUL1-D@*2)jF&BUbnS~(Aa32lEV4-^<I9X?`pO^~G"
    "%@lApeCwUPN#-AA;syzvibBzMETCXOuA8~KWT#g!0eR%#Mtu`4o}u%-XBvc4XyYh7etL0apd}|oFN$_T_CnBH%WF(nUGn_cZnpl6aTMbmCnU}W"
    "g*i2O&T+;|N7_f_S_O&H=AfvMzC-6&&ulaPc!lmFTd<>$t5~Z0QCI}+EQwp*LhFwRtxQAyxR|`I6LfLh*jX`nQbURNepL|V&Z6>6BO`hu<dEuS"
    "3VIPOGulFuYw%-f@@<lG-QK7)^yyV6JDIX}@r*OJVxj8kyfPwa(LPist0zGpCxCIfJKJ%`=Ti$9ApU{r40NV{Fmse_OIcI1Sdt?|CixZ=7f8tx"
    "E57qD6kx~H;G&8+H>Vp5`b$7~NgrRvV`{5QtjC*H)Kq3`L3n$n=j_~2ap?ROxd_qSXBs;!ZO%cbHA98Y{5Bubvi9IeYw<l-O3u7FoT6v|8XKBb"
    "7NPgA<loFwnY&eKk185A_@R%xRJ;jfE-0n?Ij!D~q?Esi69tg0>Ja&CuOM(El?(Do9p`mU(EEg7LI+7w@Z3*ai?d7JbT^7vmQ9{H#*`(FH;NOp"
    "{I+<A=C4ASyNk>mPtGs$WeOwj-7<WVGUN9qB#t%&er#%Q1D!Vli#_fg%bQB}D~gZSWM|0h`AHK@N)vSkK1STlH!d0UYuw48s3p8%o%(uD1UPaZ"
    "pDBL#NT#w*8JPM#N6r9Mx^X7Al5e#1C<u8M)V!qqgN*ONxYB55M@|Hr=8bc@r1T{26Fi;cyL8mn61)dkH~sAjIb2N37N4nZs+^uwf(XU5cT*yw"
    "eXE!8koxRSL3e+=gs}Oj{p{?(Erg`rdZvYD6tk;Bo7s}NGWi;DSk^@2=4ZG5r13KfE$C<KOZ5dqsXKi>@a^VS`cy>#R4Q*{<DNUJQODhAwaNC)"
    "b~d>2cb?51sm9G`O>>z)*b;(OxJ(O!REEz@L=suFBxcf(iwzGB*|$C}x9QW1jbtjGao697t6?j##=e<Au)!SqN{d4ua9l>TX}H-i9p7yH4&A}P"
    "@v;SH;L~3m9#C}MTP)_knXZJlbPo14ZC9Us$x9K4!I>1f>}^ehdk<@FTZ6|XtTwt|`Kv%ny84jboE{AxO~VGt5>m~-+Y<63Hf^S0SBnSN#ql3L"
    ">C_W|;d3{q_&fsX*27&qlv}<xc>v!1)cn%8!L1-0>W?N547jYvQsWo)6A9Y?=<*;$6Ze)OZ(~V<+z-uzH*$7Vg;)f~=E<H!1?DFH01^!M0R93R"
    "2N@)}dcZ=qvGrr@y<8sSC)R_@BX@nPeIjzaJ}!@sOdOe|>@Y!lLbnDgv`Fy20Et#X?z03cbbpKW%8hLnd;*H1^+GTMw9=^7Ib`R<joECmPtKRO"
    "FjEL75@+o|>`?M}TW;5+NfM~rL&=*LG9~?5DDKbhD_5_#y|FK*2c0-?KiP5tWg;Tk%FmnR1E*+5bWu0hCZ)UY*!d>!uhQ9v;JFDr0Yk;CmTYW2"
    "1v|}KbAs}WQSn0oTxY*Zyo)qaA8jy5ZIn6ZodLF)&aa2?g~=l&{fo-JtIFNYd+Wq?>cq7%-~sSiWn5BZ&kdzF@J==f#^Ax=DPT2?JLJ?Oh>!u9"
    "1?Jsxf*L<U`Hu$!3KH3P=u0>UfNd|%HMZ=hBzT!H94``t5Mjf4&n9c>vGl*G>{HmwbC-YQ)}rv<>u}s>>nhR_gQU&+Q`J=BnQ6>00`<fk0wj0i"
    "RrWIV1)zZBtux06Y6ZwAcy^A-yRxwuh*F@BN3|^~WS5obrC39hf~N-V9S-pKYkAfW<(BH+EZ-~agZ`qhFS*^mwjYgnFoG@JLmc_yBQ+8+upR^G"
    "fj)H?mpfI`fsI#PkEWAi3d9LK1|NeOWuvqIAXHfK%siF}Gi=X+mlTuK$vUBR2G5V>((Dw6L;{%ua!BeNSzG&a8nHS;0koytjPJmeJ4?QG8GR(;"
    "g7bw%=r&!bbv9Icn^XSUe5|?)R~TEOqX*!{#p6e5IZa88vjXpbDyV(znU2PH8#~w9kxRU197e|HjJxm5T9M&HcYk_3Jn>S`?I@h+xX3SlkL6BJ"
    "P{y7`;^TIznm-}WlXh(ey#w(V+)JcAyEd_v2d5KZn<C#)ZLfGV2zoU4?!zqjMnkt2n07V}+Y^F=p+(r-#(HkGzY4G;%+NizJHxpLBGmA1a56pY"
    "Zy$~w(GgD3nbgl+tZ%LjsKVu<4wK^CsG;D`6kiluyqx&ib>{ILIwP$7x<>r`5$@<2vza*7!A0Y&qA}^2K9yWu_jN3*;c~aAQ;hjM0g-Yp5Awns"
    "o(lM@6Y=)IOA`>Jfd{R9foL<B;$_Z{6^ohc01@d_@1^$n!onJF8_Echjw*#mLZvfUwYXA7>Lhq-7>I~x04fK4)Y`j&d<w+XF<$S{3S-ogxkexk"
    "zT|#prH!M-(@bG(wog)fycfmbQ!9S3G88d;g4Q@FD&y$CisYoA53@+d8&JybY(xx+zy$K$&Y&1Z!|z2;bE0TudFQtsZZ6SR2iy44)R~f_oTTWP"
    ")o5%^Ln}$nIJU6~Qp?Cl4+yR0sI<qv%>2@^IMe!u$@m*elKk+MO04l(wepQte6c<N$ES1}zpxPVpy;PZAYf30<^HW?cbsuVd^SKw_hT+mv0sI2"
    "<I8tGv&LwITxO5aQaGc=SUfP}^ulGj=>r0=al(^>)*eG~wl2m>jXR_`gDF0nxM(E6fJtC_mhH|7?^Ht8WE5k}Z6F}QW74^Cz!~fubzkV6sZ}CR"
    "f^9=6Zx)7)W58N>=R7;<0F$~T8rWo`H#SLnC-yqyxfpDf<Sqn}9K`lGS+g@6X&T4MH41U|&Y}tQl*>Qy3(y(pFLH4lBgS()Razz_h-j0e9jIi5"
    "8`78@r}(|to(&hI$pKr6bu*-8Q?CS6H@!M$#wTddlvV5l<+#hkSQZ>!nyRnr!ETJDV=D+NKtF2jh562Sw(xu=7Ey{bYz6<EL{uKvFpZSBo61xc"
    "^O4mC3eLFXI0l@^W07r?S}Ap=YFhiEn-*r$ei7{^j^I1gZwc8%VE-4#526;T$4lYDg^O-I>cCFfsplBw3rwz~wStfa9HGbKeh}Qh@QTv)I94a2"
    "Xmy-`E8Tq7KxpI&kwFSxk8Z|V!Ja5i<sp5ZqHzjpv{=wK2lA1?4xF5#?9$Rk<&iGd@?xqYh2q%K>~yJQd+b}JoJ8}`qXjlL!jovcUC_{Hy%?Ni"
    "KvwmiQFH5p=5k0jo~#@$9Dqnn@Wp#|@mP*+cC`RU?N<AJE4|L~EoLgX-X8v_+MQ(nKPR}ZarPG!b&alProHxGHM`tHZ2L*fpr}k9%TORCmLD-M"
    "TBZOXQMxNE#_M~-OpW<u>It5#s>N{k$w{W!RYr)i^ZAqu&m}Tz>s3pBIx<>V!+ktl!kfnMzxg9;(`V?bKE>W2*u!+DfT@O@M%y>xN+Thc-KfvV"
    "2z{F1j@gpyMKYSsz_ON%gK9ge9j4P|?2Nf^xvjUSLV;^E8m@xOqJI;eVlSO5K+h^q_Yk_g`Xzgq>jj!y<LJgt2PW%^_^MZJGi+FU;(qVL$8UxR"
    "QCv3{wE51U)bV9BHr$f^u16(FG&|Px3883EViOzAsbg8!`j7Xpxcu){;-)zx#v@#oK5k}7yYA`3+!7!RO^tC}$c%}!cS)V1`kKfU>`pHm{ek#X"
    "XZGoa#+%IvK_vo}z0laZEv5&t^Z9vzh{jtaI6h$hK*#eszNg;*?Jo9}(^hi1hWfGT9;Lb77y4-s?5XHIbGY!3%0ydi$zVXxIm8<n`#ST(TG-tg"
    "f4o;$?RQy}Y6uPq)8g0$5eC#7mTCh2b+@i6W6ACo#RIej02#{$$zN<QfFfV*3@dNk9{^l`kVBb^IgARS8@VohU1a)I+9#vq*1he1kSwpXm;Md`"
    "e#kGl`9PhEm>9Oy%6YU@#n+DJYB&uX4?Kb9p)jKg!L)$*iF+?cs$Z+0CG8S<-(~oOe(8Q;G?N!QML$Mo;Q)$BkIfR?aKME$G#*Gfa7C$~{93rS"
    "#8rS2MS|yZ><jPKn2@FBYFPN7;T2xz+I-F)!V%HjB$WYk!XnR-pjLKXh&u#!qdUA8Don1J=W*O;t!D2_GrVF@k8R0IhB5v}XlLQ`cq$nFbXq*H"
    "ftZ@f5z%<X>3qnGaTh&kWX_)2flme10lxiGQa`JHF74B!&B=AlH8CRSn_)HD-K%yBHM;pKRrv2%m8v`>nS580e_qn5b~+-Q@l<@emM<}`HKT`w"
    "mNTxljc-?H)n&LbvFJE7--YqEFEsMtrlp8Q6m=EQd641}X`7=Vb=H+NjE`~UOX|!`?e@Til`8o@a0y;uR(FO32&j@vHiE4-#ijlLe2a?|^@lOO"
    "*ZpvAAvK{(Gvsh4He(^8D*(44SGquqq!1g&vekSx5#N*;y!nK6ss}CSsH*$Q4rWO={wq5Dy?Y{B(r<;jLS<l&@_ep47t1^cjx}eEf6&W!dvd;P"
    "E#q>P46Jr<iV#E{oKVdm^5b)r&Sa!!okX+F;O%{pX+KUDY)8L~qS9Q<iygNEqA4s4{gqeJoyn*nhgp(M*M=VVG~JfYHJtO%df?<tLiodNTt_kA"
    "Zj8TxnlmZLv0tKgWliPJq-LCCO<9VmcYyk$MJhfp5+3JU)YgrjZI1}Nr^r$JSr!?nP$H<QMF&%KorTiUE;{C{PAe@^uhrx3Hp(^?yY;mN!d(0;"
    "E)_Ua`;|qk>9dBPG0hlnP&_}XfR2b1HA_QRJc5-?*cxaTDVIWHTu^+HvS_kXQJp3DD~F{`7@ONJ!3#haq3+=`d<Q|=A9}j0l97$NRh4>PuMi~p"
    "SS`s$R=P4zPLyWQJn^Jw>>ZKh%1qhEcmv+O|6&6RXvz=lC4NznnZge$XFh3=7_Ha26_@^=!lo+@CpY{#eU9SrJp^x+vr2MG9NU&<ms69klbi+G"
    "T@cXHRpZ?1J)l`=Y)7>hIPC?Eo9zp?hIfikTDY9AY9IkKw<qwiQ9p1%O5RfC7~X03O6S7V+<EF5Uvj64*qysIy63Fy^|_)BHaH##mB&}Qt_tOn"
    "WEGCmJ)11!<jBszSOl?OL5LJt42)+llfKayYCkFq4j~G>yV~t96r^W^ix&>ky-YZ|lkS03bx3p`Kg5zM#)C4>X5%W}7X`>FzHJWN1n2+^g2vXx"
    "PDw=aqcCxqjG>;W>cJ%@vqT1vSCW>*Sq8e@g|K&+%!w!dT*7!oBV)VbICK{58U-#di~GRb%3T!Qe&ZjD;UEG#c%$@677u~Y4I)cI?~Dr{9|~QJ"
    "nyWpXicD)o_;s($o}IS}5gw2bt$WqR>42*J&;L`$W^F;Btp(M_%lhB{0Rwo-V*"
)

# =====================================================================  the N = 22 certificate
def load_cert():
    return json.loads(zlib.decompress(base64.b85decode("".join(CERT))))

def unit_poly(c, M):
    return Poly(embed(c, M))

def check_triples(ck, B3, phi, boxes, only=None):
    ph = (phi[0] * DEG, phi[1] * DEG)
    for n, b in enumerate(boxes):
        if only is not None and n not in only: continue
        i, j, h0, h1 = b[:4]; c = np.array(b[4:], dtype=np.int64)
        if len(c) != len(M3) or not 0 <= h0 < h1 <= 180: return False
        th = (h0 * DEG, h1 * DEG)
        if not ck.neg_rhs(minus_rhs(B3, c), ph, th, i, j): return False
        if not ck.nonneg3(unit_poly(c, M3), ph, i, j, th)[0]: return False
    return True

def check_slice(ck, B2, B3, sl, only=None):
    """sl = [phi range, q, triple boxes].  True = no design with closest pair in this slice."""
    phi, q, boxes = sl
    ph = (phi[0] * DEG, phi[1] * DEG); q = np.array(q, dtype=np.int64)
    if len(q) != len(M2) or not ck.neg_rhs(minus_rhs(B2, q), ph): return False
    covered = {(b[0], b[1], h) for b in boxes for h in range(b[2], b[3])}
    P = unit_poly(q, M2)
    for i, j in itertools.product(range(3), repeat=2):
        for h in range(0, 180, 4):
            if all((i, j, h + d) in covered for d in range(4)): continue
            if not ck.nonneg2(P, ph, i, j, (h * DEG, (h + 4) * DEG))[0]: return False
    return check_triples(ck, B3, phi, boxes, only)

def covers(ck, cert):
    """slices are contiguous, end at 180 degrees, start at or below the forced angle"""
    s = [c[0] for c in cert]
    if s[-1][1] != 180 or any(a[1] != b[0] for a, b in zip(s, s[1:])) or any(a >= b for a, b in s): return False
    x = int(ck.T[0, s[0][0] * DEG]) + 1
    return 56 * x * x < 23 * ONE * ONE         # rho_0(start)^2 < 23/56

# =====================================================================  small exact helpers
def pmul(p, q):
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q): r[i + j] += a * b
    return r
def padd(p, q):
    n = max(len(p), len(q)); return [(p[i] if i < len(p) else F(0)) + (q[i] if i < len(q) else F(0)) for i in range(n)]
def trim(p):
    p = list(p)
    while p and p[-1] == 0: p.pop()
    return p
KP = [F(0), F(-12), F(0), F(32)]
def Kq(x): return 32 * x**3 - 12 * x
def sph(e):
    if any(a % 2 for a in e): return F(0)
    df = lambda n: 1 if n <= 0 else n * df(n - 2)
    return F(math.prod(df(a - 1) for a in e), math.prod(4 + 2 * i for i in range(sum(e) // 2)))
def pos_on(p, lo, hi, depth=40):
    """exact proof of p > 0 on [lo,hi] by interval bisection (lo >= 0)"""
    v = sum(c * (lo if c > 0 else hi)**k for k, c in enumerate(p))
    if v > 0: return True
    if depth == 0: return False
    m = (lo + hi) / 2
    return pos_on(p, lo, m, depth - 1) and pos_on(p, m, hi, depth - 1)

def clifford():
    """24 Clifford gates as (integer vector, squared length)"""
    P = [(tuple(int(i == k) for i in range(4)), 1) for k in range(4)]
    P += [((1, a, b, c), 4) for a, b, c in itertools.product((1, -1), repeat=3)]
    for i, j in itertools.combinations(range(4), 2):
        for s in (1, -1):
            v = [0] * 4; v[i] = 1; v[j] = s; P.append((tuple(v), 2))
    return P

def identity_test(B, M, n, pts, trip):
    """SC*sum_{j not in trip} prod (r_j.r_i)^e_i  ==  rhs polynomial at the Gram entries (exact)"""
    R = [pts[i] for i in trip]; G = lambda a, b: sum(x * y for x, y in zip(a[0], b[0]))
    v = [F(0)] * 3
    for (a, b), k in {(0, 1): 0, (0, 2): 1, (1, 2): 2}.items():
        if b < n: v[k] = F(G(R[a], R[b]), math.isqrt(R[a][1] * R[b][1]))
    for col, e in enumerate(M):
        lhs = sum(math.prod(F(G(p, R[i]))**e[i] for i in range(n)) / F(p[1])**(sum(e) // 2) / math.prod(F(math.isqrt(R[i][1]))**e[i] for i in range(n))
                  for k, p in enumerate(pts) if k not in trip[:n])
        rhs = sum(int(B[r, col]) * v[0]**f[0] * v[1]**f[1] * v[2]**f[2] for f, r in IX.items() if B[r, col])
        if SC * lhs != rhs: return False
    return True

def excl_small(N, verbose=False):
    """exact exclusion of N = 20 and N = 21 (Sections 2, 3); False when the argument does not apply"""
    S = F(N, 4) - 1                      # sum over j != i of x_ij^2
    if N == 20:                          # K(x)=0: x^2 in {0, 3/8}
        return (S / F(3, 8)).denominator != 1
    if N == 21:                          # K(x)=-1: x in a Galois orbit; trace of x^2 is 3/4
        p = [F(1), F(-6), F(0), F(4)]    # 4y^3-6y+1, y=2x
        irreducible = all(sum(c * F(a, b)**k for k, c in enumerate(p)) != 0 for a in (1, -1) for b in (1, 2, 4))
        e1, e2 = F(0), F(-12, 32)
        return irreducible and (N - 1) * (e1**2 - 2 * e2) != 3 * S
    return False

# =====================================================================  floating cross-check (no proof weight)
def float_cross(ck, cert, rng, n=60000):
    def rho(i, w):
        f = np.arccos(np.clip(-np.cos(w) / math.sqrt(2), -1, 1)) / 3
        return np.cos(f - 2 * np.pi * np.array([0, 1, -1])[i] / 3) / math.sqrt(2)
    adm = 0; worst = np.inf
    for phi, q, boxes in cert:
        for b in boxes[::7]:
            i, j, h0, h1 = b[:4]; c = np.array(b[4:]) / 2**15; m = n // 100
            f = np.radians(rng.uniform(*phi, m)); h = np.radians(rng.uniform(h0, h1, m)); w = rng.uniform(0, np.pi, m)
            br = rng.integers(0, 3, (3, m)); t, y, z = rho(0, f), rho(i, h), rho(j, h - f)
            x = [rho(br[0], w), rho(br[1], w - f), rho(br[2], w - h)]
            G = np.empty((m, 4, 4)); G[:] = np.eye(4)
            for (a, d), v in zip([(0, 1), (0, 2), (1, 2), (0, 3), (1, 3), (2, 3)], [t, y, z] + x): G[:, a, d] = G[:, d, a] = v
            ok = (np.abs(G - np.eye(4)).max((1, 2)) <= t) & (np.linalg.eigvalsh(G)[:, 0] >= 0)
            v = sum(k * x[0]**e[0] * x[1]**e[1] * x[2]**e[2] for k, e in zip(c, M3))
            if ok.any(): adm += int(ok.sum()); worst = min(worst, float(v[ok].min()))
    return adm, worst

def main():
    t0 = time.time()
    print("1. Kernel, moments and sum rules (Sections 2, 4)")
    U = [[F(1)], [F(0), F(2)]]
    for _ in range(2): U.append(padd(pmul([F(0), F(2)], U[-1]), [-c for c in U[-2]]))
    check("reproducing kernel of cubic forms: 2U_1 + 4U_3 = 32x^3 - 12x, value 20 at x = 1",
          trim(padd([2 * c for c in U[1]], [4 * c for c in U[3]])) == KP and Kq(F(1)) == 20)
    check("averages of s, s^2, s^3 over S^3 are 1/4, 1/8, 5/64",
          [sph((2 * k, 0, 0, 0)) for k in (1, 2, 3)] == [F(1, 4), F(1, 8), F(5, 64)])
    check("K has mean square 20: 1024 m6 - 768 m4 + 144 m2", 1024 * F(5, 64) - 768 * F(1, 8) + 144 * F(1, 4) == 20)
    C = clifford(); idt = [k for k, p in enumerate(C) if math.isqrt(p[1])**2 == p[1]]
    B24 = rhs_matrix(M2, 2, 24), rhs_matrix(M3, 3, 24)
    check("positive control: the two- and three-point sum rules hold exactly on the 24 Clifford gates (6 triples)",
          len(C) == 24 and all(identity_test(B24[0], M2, 2, C, t) and identity_test(B24[1], M3, 3, C, t)
          for t in [idt[:3], idt[2:5], idt[4:7], (0, 5, 9), (3, 7, 10), (1, 2, 11)]))
    reject("the same sum rules with N = 23 on the Clifford gates", identity_test(rhs_matrix(M3, 3, 23), M3, 3, C, idt[2:5]))

    print("2. N <= 20 and N = 21 (Sections 2, 3)")
    check("rank bound gives N >= 20; N = 20 needs 32/3 neighbours, impossible", excl_small(20))
    check("N = 21: 4y^3-6y+1 is irreducible and 20*(3/4) = 15 differs from 3*(17/4) = 51/4", excl_small(21))
    reject("the N = 20, 21 argument applied to N = 24", excl_small(24))

    print("3. Tables for N = 22 (Section 5)")
    T = rho_table(); ck = Checker(T)
    check("3 x 11521 roots of 32x^3-12x = -2cos(w) isolated by exact sign changes to 2^-28", T.shape == (3, UN + 1))
    s = [F(0), F(1)]; sm3 = [F(-3), F(8)]; K2 = [F(0)] + [16 * c for c in pmul(sm3, sm3)]    # K^2 = 16 s (8s-3)^2
    d = pmul([F(-12), F(96)], [F(-12), F(96)])                                             # K'^2
    lhs = padd([c * F(1, 36) for c in d], padd([F(-4)], K2))
    check("|rho'| <= 1/6: K'^2/36 - (4-K^2) = 16s((8s-2)^2+1)", trim(lhs) == trim([F(0)] + [16 * c for c in padd(pmul([F(-2), F(8)], [F(-2), F(8)]), [F(1)])]))
    check("|rho'| <= 3/32 on the outer branches (s in [1/4, 0.467])",
          pos_on(padd([c * F(9, 1024) for c in d], padd([F(-4)], K2)), F(1, 4), F(467, 1000)) and Kq(F(6833, 10000)) > 2 and F(6833, 10000)**2 < F(467, 1000))
    N = 22; S2, S3 = F(N, 8) - 1, F(5 * N, 64) - 1
    check("closest pair has s >= 23/56 (ratio of third to second moment)", S3 / S2 == F(23, 56))

    print("4. N = 22: exhaustive certificate (Sections 6, 7)")
    cert = load_cert(); B2, B3 = rhs_matrix(M2, 2, 22), rhs_matrix(M3, 3, 22)
    check("slices cover the closest-pair angle from below the forced value to 180 degrees", covers(ck, cert))
    for sl in cert:
        n0 = ck.n; ok = check_slice(ck, B2, B3, sl)
        check("closest-pair angle %d-%d deg excluded (%d triple certificates, %d boxes)" % (*sl[0], len(sl[2]), ck.n - n0), ok)
    print("      total: %d slices, %d triple certificates, %d interval boxes" % (len(cert), sum(len(c[2]) for c in cert), ck.n))

    print("5. Floating cross-check (no proof weight)")
    adm, worst = float_cross(ck, cert, np.random.default_rng(1))
    check("random admissible fourth points exist (%d) and all give p > 0" % adm, adm > 1000 and worst > 0)

    print("6. Negative controls")
    big = [c for c in cert if c[2]]; one = min(big, key=lambda c: len(c[2]))
    cp = lambda x: json.loads(json.dumps(x))
    reject("a slice is removed", covers(ck, cert[:10] + cert[11:]))
    reject("first slices removed (start above the forced angle)", covers(ck, cert[1:]))
    x = cp(one); x[2] = x[2][1:]; reject("one triple box is removed", check_slice(ck, B2, B3, x))
    x = cp(one); x[2][0][4:] = [-c for c in x[2][0][4:]]; reject("a triple polynomial changes sign", check_slice(ck, B2, B3, x))
    x = cp(one); x[2][0][4:] = [0] * len(M3); reject("a triple polynomial is zero", check_slice(ck, B2, B3, x))
    k = max(range(4, 4 + len(M3)), key=lambda k: abs(one[2][0][k])); x = cp(one); x[2][0][k] = 0
    reject("the largest coefficient of a triple polynomial is erased", check_slice(ck, B2, B3, x))
    x = cp(one); x[1] = [-c for c in x[1]]; reject("a pair polynomial changes sign", check_slice(ck, B2, B3, x))
    x = cp(big[5]); x[2] = []; reject("a slice that needs triples is claimed from the pair polynomial alone", check_slice(ck, B2, B3, x))
    for Nn in (23, 24):
        BB = rhs_matrix(M2, 2, Nn), rhs_matrix(M3, 3, Nn)
        reject("the same certificate with sum rules for N = %d" % Nn, all(check_slice(ck, *BB, c) for c in cert))

    print("7. N = 23: necessary conditions only (Section 8)")
    S2, S3 = F(23, 8) - 1, F(115, 64) - 1
    check("closest pair of a 23-gate design has 17/40 <= s < (717/1000)^2", S3 / S2 == F(17, 40) and Kq(F(717, 1000)) > 3)
    print("      time %.0f s" % (time.time() - t0) if "--time" in sys.argv else "      N = 23 is NOT decided here.")
    print("SUMMARY: %d checks passed, %d failed." % tuple(COUNT))
    if COUNT[1]:
        print("RESULT: FAILED"); return 1
    print("RESULT: PROVED  N >= 23 for exact equal-weight qubit 3-designs (N = 21 and N = 22 excluded). PARTIAL RESULT: N = 23 stays open.")
    return 0

if __name__ == "__main__":
    sys.exit(main())
