#!/usr/bin/env python3
"""Offline, standard library only. See proof.md for the inequalities proved.
Fig. 3b numeric data by D. C. Glattli et al., CC BY 4.0,
https://doi.org/10.5281/zenodo.16745945 (one member, losslessly encoded).
"""
import base64
import hashlib
import sys
import zlib
from decimal import Decimal, getcontext
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, comb, isqrt

if not __debug__:
    raise SystemExit("Please run without -O")
getcontext().prec = 65
S = 10**38

def check(condition, message):
    if not condition:
        raise ArithmeticError(message)

def ceildiv(a, b):
    return -((-a)//b)

class I:
    """Outward interval in integer multiples of 1/S."""
    __slots__ = ('l','h')
    def __init__(self, l, h):
        self.l, self.h = l, h
    def __add__(x, y):
        y = iv(y)
        return I(x.l+y.l, x.h+y.h)
    __radd__ = __add__
    def __neg__(x):
        return I(-x.h,-x.l)
    def __sub__(x,y):
        return x + (-iv(y))
    def __rsub__(x,y):
        return iv(y) + (-x)
    def __mul__(x, y):
        if isinstance(y,int):
            return I(x.l*y,x.h*y) if y>=0 else I(x.h*y,x.l*y)
        y = iv(y)
        if x.l >= 0 and y.l >= 0:
            return I(x.l*y.l//S,ceildiv(x.h*y.h,S))
        p = (x.l*y.l, x.l*y.h, x.h*y.l, x.h*y.h)
        return I(min(p)//S,ceildiv(max(p),S))
    __rmul__ = __mul__
    def __truediv__(x, y):
        if isinstance(y,int) and y>0:
            return I(x.l//y,ceildiv(x.h,y))
        y = iv(y)
        check(y.l>0 or y.h<0, 'division through zero')
        return x*I(S*S//y.h,ceildiv(S*S,y.l))
    def __rtruediv__(x,y):
        return iv(y)/x
    def __pow__(x,n):
        check(n>=0,'bad exponent')
        v = ONE
        while n:
            if n%2:
                v = v*x
            x = x*x
            n //= 2
        return v
    def pad(x, r):
        e = iv(r).h
        return I(x.l-e,x.h+e)
    def mag(x):
        return I(0,max(abs(x.l),abs(x.h)))
    def __repr__(x):
        return '[%.12g,%.12g]' % (x.l/S,x.h/S)

def iv(x):
    if isinstance(x,I):
        return x
    if isinstance(x,int):
        return I(x*S,x*S)
    r = Q(x)*S
    return I(r.numerator//r.denominator,ceildiv(r.numerator,r.denominator))

def mid(x):
    # Display only. All comparisons are on interval endpoints.
    return (x.l+x.h)/(2*S)

def inside(x,lo,hi):
    check(iv(lo).h<=x.l<=x.h<=iv(hi).l, 'out of range %s for %s .. %s'%(x,lo,hi))

def hull(x,y):
    return I(min(x.l,y.l),max(x.h,y.h))

ZERO,ONE = iv(0),iv(1)

def transc(x,op):
    # Correctly rounded Decimal ln and exp, two fixed-point units of slack.
    def endpoint(v):
        y = op(Decimal(v).scaleb(-38))
        check(abs(y)<10**20, 'transcendental outside rounding budget')
        return int(y.scaleb(38))
    return I(endpoint(x.l)-2,endpoint(x.h)+2)

def sqrt_iv(x):
    return I(isqrt(x.l*S),isqrt(x.h*S)+1)

def bessel(l,x):
    t = (x/2)**l/factorial(l)
    acc = t
    for k in range(1,22):
        t = -t*x*x/(4*k*(k+l))
        acc += t
    return acc.pad((t*x*x/(4*22*(22+l))).mag())

def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),ZERO)

def rowscaled(a,c):
    return [x*c for x in a]

def diff(a,b):
    return [x-y for x,y in zip(a,b)]

def data():
    raw = zlib.decompress(base64.b85decode(b''.join(PAYLOAD.split())))
    sha = hashlib.sha256(raw).hexdigest()
    check(sha=='ab6bf3d8d4c64e6ed5c906d7a158a5b86ecaea07441653912d2cf91249e2440f','Fig. 3b digest')
    print('Fig. 3b member SHA-256',sha)
    lines = raw.decode('ascii').replace(',','.').splitlines()
    check(lines[0].split()==['V-ds','VuV','RE-pasn','RE-dcsn'],'header')
    volt, obs = [],[]
    for line in lines[1:]:
        v,_,p,d = map(Q,line.split())
        volt.append(v*10**6)
        obs.append((p-d)*10**30)
    check(len(obs)==501 and volt==[-v for v in volt[::-1]],'voltage symmetry')
    bins = [[i for i,v in enumerate(volt) if lo<=abs(v)<hi]
            for lo,hi in zip([0,H/4,H,2*H],[H/4,H,2*H,1000])]
    sizes = [len(b) for b in bins]
    check(sizes==[47,142,190,122],'entries per band')
    Y = [iv(sum(obs[i] for i in b)/len(b)) for b in bins]
    odd = [iv(sum(obs[i]*(1 if volt[i]>0 else -1 if volt[i]<0 else 0) for i in b)/len(b)) for b in bins]
    print('Counts',sizes)
    print('Even means',*[f'{mid(x):.10f}' for x in Y])
    print('Signed means',*[f'{mid(x):.10f}' for x in odd])
    pos = [[(iv(volt[i]),1 if volt[i]==0 else 2) for i in b if volt[i]>=0] for b in bins]
    return Y,pos,sizes

H = 3*Q('6.62607015')/Q('1.602176634')*Q('15.3')
TEMP = 6*Q('1.380649')/Q('1.602176634')/10
L = 10
SMALL = iv('1e-10')

def therm(x,t):
    if x.h<0:
        x = -x
    if x.l<=0:
        check(x.l==x.h==0,'ambiguous voltage')
        return t,ONE
    u = x/t
    e = transc(-2*u,Decimal.exp)
    v = ONE-e
    return x*(ONE+e)/v,4*u*u*e/(v*v)

def sidebands(n,T,cap):
    scale = iv(TEMP/n)
    t = scale*iv(T)
    f,dt = [],[]
    for l in range(cap+1):
        shift = iv(H*l/n)
        a,b = [],[]
        for band,count in zip(POS,SIZES):
            m,k = ZERO,ZERO
            for x,w in band:
                p,q = therm(x+shift,t)
                if l:
                    pp,qq = therm(x-shift,t)
                    p,q = p+pp,q+qq
                m += p*w
                k += q*w
            a.append(m/count)
            b.append(scale*k/count)
        f.append(a)
        dt.append(b)
    return f,dt

def prof(n,A):
    return [bessel(l,iv(n*A/H)) for l in range(L+2)]

def curve(n,T,A,U):
    f,_ = sidebands(n,T,L)
    dc = sidebands(n,U,0)[0][0]
    amps = prof(n,A)
    return [ (dot([x*x for x in amps[:L+1]],col)-v).pad(SMALL)
             for col,v in zip(zip(*f),dc)]

def contrast(v,c):
    return v[1]-c*v[0]-(1-c)*v[3]

def positive(v):
    check(v.l>0,'positive lower bound required, got '+str(v))

def certify_box(n):
    # Monotone at both endpoints of the range of chord slopes.
    cs = [iv('.30'),iv('.464')]
    minima = [10*S]*3
    def record(k,x):
        minima[k] = min(minima[k],x.l)
    us = [sidebands(n,t,0)[1][0] for t in [Q('27.5'),Q('30.5')]]
    for c in cs:
        record(2,-contrast([hull(i,j) for i,j in zip(*us)],c))
    aa = [prof(n,Q(140)+Q(j,2)) for j in range(13)]
    left = sidebands(n,174,L+1)
    for k in range(1,19):
        right = sidebands(n,174+k,L+1)
        f,dt = [[[hull(a,b) for a,b in zip(u,v)] for u,v in zip(r,s)]
                for r,s in zip(left,right)]
        for c in cs:
            z = [contrast(row,c) for row in dt]
            delta = [contrast(diff(f[l+1],f[l] if l else rowscaled(f[l],2)),c) for l in range(L+1)]
            for lo,hi in zip(aa,aa[1:]):
                j = [hull(a,b) for a,b in zip(lo,hi)]
                record(0,dot(z[:L+1],[x*x for x in j[:L+1]]).pad(SMALL))
                record(1,(dot(delta,[x*y for x,y in zip(j,j[1:])])*iv(n/H)).pad(SMALL))
        left = right
    print('n =',n,'derivative lower bounds (T,A,U)',*[f'{u/S:.8f}' for u in minima])
    check(min(minima)>0,'continuous-box monotonicity')

def endfit(v):
    g = v[0]-v[3]
    positive(g)
    c = (v[1]-v[3])/g
    inside(c,'.30','.464')
    e = contrast(Y,c)/2
    gain = (Y[0]-Y[3])/g
    baseline = Y[3]-gain*v[3]+e
    positive(e-(Y[2]-gain*v[2]-baseline).mag())
    return c,e

def analyze_data():
    global POS,SIZES,Y
    Y,POS,SIZES = data()
    for n in (1,2):
        certify_box(n)
    for T,A,U in [(183,143,29),(192,146,Q('30.5'))]:
        a,b = (curve(n,T,A,U) for n in [1,2])
        print('T,A,U =',T,A,str(U))
        for model in [a,b]:
            print('  band vector',*[f'{mid(v):.9f}' for v in model])
        ca,ea = endfit(a)
        cb,eb = endfit(b)
        positive(ca-cb)
        print('  ratios, endpoint errors',*[f'{mid(v):.10f}' for v in [ca,cb,ea,eb]])
        for e in ['.18','.20','.22','.25','.30','.40']:
            if iv(e).h<ea.l:
                print('  budget',e,'infeasible')
                continue
            c = (Y[1]-Y[3]-2*iv(e))/(Y[0]-Y[3])
            u,v = contrast(a,c),contrast(b,c)
            w = u/(u-v)
            inside(w,0,1)
            print('  budget',e,'w_max %.9f  current share %.9f  mu(delta=1) %.9f' %
                  tuple(mid(x) for x in [w,w/(2-w),w/(8-7*w)]))
            if T==192 and e=='.20':
                inside(w,'.1588611','.1588612')
                negative(lambda: positive(u*(ONE-iv('.16'))+v*iv('.16')), 'w=0.16 at budget 0.20')
        for weight in [Q(1,20),Q(8,27)]:
            e = endfit([x*(1-weight)+y*weight for x,y in zip(a,b)])[1]
            print('  budget needed for w =',str(weight),'%.9f'%mid(e))

def negative(fn,label):
    try:
        fn()
    except ArithmeticError:
        print('Expected rejection:',label)
        return
    raise ArithmeticError('negative control accepted: '+label)

PAYLOAD = b'''
c-mc@OO9Z@jitvCYsmy8QO^bR25R7Wqs!Am14i$^&qqD3^uv|6(#{hKQliL1iqgOS{`Y@={`LR<_48l<>+k>l-~ag^{{Mgfpa1;N
@89qzgpfz?rNx~1{`}Q{{iDDA#6PW<WdHt~27fPYv=S}$k@%m!pN%8rR`o6OXXAvY{e!)XmU^#c*z<$cdKmfz-G68O!(RlCq3xe+
Ipt7=itn$?{6Gc~YONccx}~0j#Ze!00-c1Y(zBnjqyEQ~dyM@-0}ei1+ZqTX<wuc<&&a(CtdGDs)_6wlX;=y2A0zh)y1E>ppV_G;
k0CKeDi0bRyX$D0f-`mqDaBr-%7aG7o*dodHzSN)B$~Ac4cK+eb^ccWd&&BNT0?mRX`ox5OB#<LbyyuTnec+qu~q-w<BV+8g4LAQ
j2<v5HdL&=?={z7EtjBge>7}p*j&SCwl&o12P;ETm+_zhyM{pvy}?=kv7BWlk0Dkxtlbx;<$Tals}!Tuc~q>ZSY5?X#zBwRvt~MI
N*^>jR@bp*+cQ#IvL+jmojgibl&o&5RsXorrSzcxs{IomG~nRFeb!fNs>NDw{RJ14EUsh;V{hu3dMrU(F1%Ax7`wQwrhKFhy<~y)
OCKEzIu_S4)^w&Xg_K9p(mab^P_dw5Ddkvd=_dQ*7lc=8z^GW{3HE#xNiF+t+P#k)Zr9mWlm+YwDa}gm5=4&cL8D@J6)l#nBU4xO
1Df$?WimSExsKu3NYUif9_4vn%g!j7eI0QINA8|dD*A2Xu_zzf*D-%yvvkcy%~@;zC}}8ZuB060F~49!_Y~qYvZ13@pM|iuu8g)M
IZnLt14a(ZzB0|u?8(-(?DDMd$Y^N3j9P|oK0=bbTB`U84HymOcH-XYC8Ror$@uKCy@ZAd4P`!c3!){Ij-}`L+I2$3go;^?ciWRZ
Mav;rD({3ObWGV1+9n4bWY;nSd4>m#lF5~fR{B9}rbj`L$E!NnZB+*G2~wKuI<fLMIHF{9CA<E!(PPNND=hZ>3>{H2x{_MyBS;-7
YH3;xFB&DIE2+(Q&{~(6<cZ6>HW9g_E2;f<7AJ;SWjghrXu!UbqkV!X>IT{081JSDC>iETUOLKP<VSi=&wdQ(7+lA0XUimFY0zT6
yC9%qa1||$&!YMeNs+C-78Ou2BuDo%w1T2YiREWq0J?g$9n&i@2f2`B<q0x2q#hquSrPn9Mr=$@tF1lg3flE6qaV}LE|x>+qt*wU
0na6Daf_^dTU#-U3a1Y`fp-03KCUb$98+h0@`DD9j#foc7TDzUBtzH#-Aiat9CM0e`HQ3`-c&}=(mWf+pg86f$E1HhXhl-(wqpI6
5h#v1#W4x87tu_%H=^`u<w2vQQyiIayX0=7XCh`TK4`!wnMVHv(LQ&7^N$&U;+Rt$O+q_cH;C?tBx(b{Xq0r0qkx`{SxY&&oFS_C
Odur3+OpK+-9?3}$%lxmJu3;zF=shhuDE=XSWH1~;h|>M0K2t@YG+2|ZDN)2tuVF0upD!i<6~`fkmVNb^7MphgXNgB9IZ_|Ya<6C
XUkrAb^<KN>Rd_jrZe4QPu3J~(u+pPI#)7SK5`G3oTBw>fi8%ftGtw*WtRtWmi;(NgXNgB9J6cPC32C4jm6gvnz74La$%F^BQq;u
yd$Hclbm$%7DYRpL)20}D+9|hXF0^fJ$)(1C?Y2>5MDU|yRr6k{G^;D+e=>fkpq%rPI6Ko<47%o(y;Q_PjY6E9LsY<rVlNTmK5~T
8#oLmVoq}8V-D3%o)tuq`1EWs0-oi$j5(GwwuY4;<0XmaL(dKQZ38g}d6f~B;yi-*_H~k@mHQ@}q)HL5j{2fe(pio+?Aeg8LpgEr
278vqC9%1X>Ck3PMM&bd@n!o4&oSpY3gF|LlF~(}G^OR4ZUgK}icywNNs=o0>{m&6jycbXtse@Nf-*KT@t&Ve1J5z%IZ+&U3!-16
h?e1C&!&OrnDZQ&XV{WN5r6;-DDO(bbIf^;=I^95q>XZ~aeIq{2JA{6FQP24DXCDF(w~80Ip!=Ug_WT(@Q~#yH5IvgW)GHQ&T@o^
-#WI~ac6I?WUw4_mZN`8?TjsFOYYfUrwz+7XE|}i!^oAdb)`#6&DuLQU{}%V;eAm#l}vAFX&#>q%ds$xH61sMAaWr=S;sRpG{>Cg
$eu1il$wq~NPWQQ=rkwcH4Zq98a-M+whGO$FqbhL1{x!qITVG9$NazsH;{VLY0U;Hucq%FI6-uh6CH8h!$yK6kdsxSYV|=^&}bMm
1A7_e_oyBv%kf2L(0QUyEl0_%II~z^%nvvLMnjoX`G!`enX$n7q5%g7+cA(J5|@zciC_tylbq+s@r6%Ct+jYmf46Re=OpJjXk=%m
qo<nrq527$lbq&+ej=%?S>!^=VTvyp4V~r0oq{^LchOoosPRe-*cY*W9z@LDiuQ}B%QMrkoa8J=F7(v4l=>^aho;!{3=PXkZK`M~
9RrcK7H5g$)e)AHoaMyu6%2yNfC!c7LVnRG=`1Il`rRPaOrnDoclmD_=RpGw0_b0w|BL>ve;~7JP@NkL%i+Ut1x`89N|EHahSfG6
G)n3-pozEuM{B<*CW{gUg6V}uNqvSKX*rTu7f{PtJu$t|D5=j7l^fXVL=S99vnTk22JA{|zQzKR9>+xG<B<cB!)N^IiYsY>N5ive
E2Z8aG(#73Y!q)6S`1ENX&sGP#Dzx3f{t4BBeh(xIC;t0!|R1c$AXTDOwG~#kKCBdF%^ZYR}#Pu=$=VUFvS9mT>mlI@Ekr`NI72H
Gm@2J>YrtSk09_IKAHv*y(x&SD^ZT41oPBC6Fi5{pnhn3Yzd|8N>rxx$4KBge3+6^_S#4`rDCJG55B-)`FHKHx^?UW7iBn>XVIZK
eEOf(WUUJwhS<`O&+%&Wg+@nxn7`T<7^k2Z0|#vn7(p!i%G716LJK)M{_D|@kj_UNMbyI<ICiQWN|r?8A2eW}g6?s`!6k|WXYDU9
W_)0GQHf<#@)GyZ>~yMwvcJbdd>bTG)P@}!t<b1lu7H>8v%`F{_0a^&)%7jOkaHr0rSK>T$>HP6(a!uy>PkYB{vkKuCF)#;pZ2FI
v!@s@LwN*&=I~+Yw5+cwDO2K15y|7hg+|HfN=Em?juu6fPtb<9_Dl&hhfk;MxxorcieC`v@(zvI5gnCAo!OSR(&Uk){X=ZPJ_&mj
m4<7pD_3gqF+C^_pDv11TUk;RBBS_1v-pS%#o;44+urD!jw(l1ou)kI1jpgi{!l=QdpeXBRBEv`KdT7G;Ule@M=VEcnib-^7{oI)
P}I^MD|-#e(q#Z5Q2oY6I1Zmq{0wcO#X*{B2aFe6!McKyWg1@nLv36<a>x|NgU+B?!Kj#Yp+%QVsG&dL1UNAR3M+Ym3Ab%<BvRg?
0sG|UeB>~Ne@&Zm?|i$a2*u%3<^1Ea>8f8NKhtn#PuPf196pt@|J+IXy8>{P5^@RSMWdrWLW`-Eg;sK|gkCdJp3M~@IeeOeXNU`&
G|8Oh2>wjAOYLg`>D?pCCnXL7<8A*Dio-{?DQaqa_9!^YML18rz-ZW5MQx?A=Y#D%I{xXgr3k~}BRNu-!RM!FBg#=XQi6BQVK{u6
##?(-X!*t{8f^NXUNm4-lv#$dz(piZYoq+w9vxvgd?bj%PuxRi<uT%NEv08@7!IFC$*FHaYAi~a6_G-F(I{C_GS;$(*1n1yM#!~2
GXlZkQ#mZQJtIm}lz7Tbh7lh$U^h5%fV#oTbCm>9)P77AhQp^4&PP0Gkx7XsTJe|@42O>vQg%5OTA_@z$I9BF2aS#;`)rTJ5c8kG
X^Y^p?8iu8IDG0Kudgh0r)*w12}+NW1+edv-rF8pZcT)*w`7kT5F9?*uvqc}D|OXBRRY?xG7ua-6<)iTYS!O}A8}ZJCmVvpM@s`^
UucC?_HFB}y=ZjI=%~21!dG^8rp#cZT3)#Uy9X;N#|>7Rr1>fG;Lp;)aQJ9nnJpX1e>krWSqYql_MlNxpW;W2bNiZpPw%z&u6+7M
BZ)pTeyvPd=m=ZXgv9a>Nl;QBjh$*<U|5BAg>39y8w2YbMMktIJ8^`q`Jg~^gP}NliY7ZOrmBTx*Kk&v^CLABhfnc?#4~?#A^Pvs
!``vcF`*+>va-?g5(?Bq+CO5$TKLE>1q*v@7|zHPD&PI<U{_K}T3s_DCmA`ZpG_1W*xhjKK7DZ-z0jg`5m8bp&(OZxBT6=ri9Oq`
C`lhVDC9gI%}pwz<Peoedu=qQf&P>J?sk_uVy&Uaa%{x>Y&!kJq9Ry#)OiPL`;)1Ina|)eeXtxp@-*FSEHvfM!68B%&(N?OKJqlF
l`Tl1mm@{Z-jfYRSPma~8rjH3Cq*%NN<Ywg(C8Rg$Y9>PF_qLh2KnXI`eP(u-9J*x`Zf)11NsGJt)mj0fB&ULXSjyB?fpdoQIV}l
khr0BK~b+j)X!v;(){S6pJDUD`c4ch`}|3w@LKRlI<_~LQig?{s!cTn)m|C0f6DnAx`6ILTOE7Q9yK3|Ac~Dk*uM1=wb9l{Wkac*
n>gect!(JhOT0$=!a`09tHi)l3=yrqu}iPcqA8hO-b+|_(Bg6{ivYXy5~s<3C_uK2?V0iz1(xN`x3DNi*Uy$Vi)7)O<y+Uxwyju0
F{rdHY;A*NL98Zi=u)hqm{>;Kic!apUf=8oyA*3EW_8p(ERm!Ir9y3I`E4uKP%O^Fd&eqCC2(t6j<^enVn&&MBjs-89}-ecWZjBY
6eE(_O4wyEoiax4Z9|u06~(-mw4m7tdbLxE+SsL7MKQL?#u~LY$*x)3(4|-P1+%*HX+K!1bbtg~Q?P%(M}S_Jb^FmeX`sZ|ZlP?o
imR2|E<>ayubz$eIor@RY(cGRIqYFMCy3f(N>9$POReID*vIC;m|*p`Js&m#U1}B7(!95w$0!ylw;bePWnmZ6?GOTX5_y`3lzes1
HigVvuZ&)t9_-~(%%5jNr&5u(VxlSvCfW*HF&jNmdXRyQja`am6bqW4a^^N;irSR6p-VBb6h$5R`LXAV#yKU}G3-2X59;yB{19~J
w%IsV88!`GirH371VzG*Z@S13bJkXzJIt|5F=NFPlX^T7;2)E?WLYa_TQTz$%ZrJu3bFFZB950fc4=nG7s9q;Nj{GZIE1~)Z2{d9
(~3rLO{H(Lgq*!s6JgU<EcuGb2gL1VsyC^T8@7#IiX~Spr6qy(ek;o2Wg0!YvI+3gEV*WNtbz3p8dknj8=^UJ@R65l$*nPkRSNh^
3!j*8K{fX@fEUyWOW2%2Ms9>VQGhA1WQbe2$f}7Nwj+Z_5zk$1X&1M45$(cG&1D|+Fer@B9U1BdFYTfmWE#tO<u0g_7mjtk<!XYL
$Ptrl2b%~%a5eg|wiFBLCMj-z1lGpk#6a0oU3P|UA{MBY@k@Kgh!jcOvv|WM^H3+UdIax%r;Xb5of7HXl4<S-T5FI}J}K=HIT#e%
DtN|k4Jh3>XDn&kjBz9%0v(0ZzQT|DcxcgPJz4~@z}Bbz#@{*A3>sSrqXACpiayLDVf>x4xoBZ?sK1nUw83K-G|D(`>WZpj2&rrX
6}_OJt_?r56mHI5cV=(P|7!JUB~fm&-CX>g3lcpS32l{G{+gFwJM^_Jo7k)Di#%ij$ApWARQ>cUK>(fB6Hy1heAG^4t(rf@)wz$h
RYun+=eB(br3Y~kIhVEsUB*6bJ@`52EJaeH0Go3^GhTjDm~MAvIKt72r{tCc(TQ6c`KA;_TC7-P0|Me@k-pY&Ddc-yOV)R_P5GD?
6Ujgpa_ZwQgfp1K;YX6orD~q`m{T8jOrfq!%1yW?I)X!}bJI+3H=Uh+(+)X>gh~t{#^q+V12vBfF)k#2O}k1#Oyicmpi?263hksv
$l_hn7D~tqITdneuP9)9HY-g90}=LbpZXa3*oY~gqX*-R$61oQ@A<2<>!WSB!=jSoo;b!?wW%HHGRsqTecZ!LASQ`N&WQHA!>312
(UyLeTt>tJR_uKWxr1`9p4O)m68+rINSMb0PHi$70=17FkQE0>esLEw7)|z2yv`zCbE0u2<B(nC$-RCzBXL3ktJw3COr(r06!RK!
spBlCD=Y73#haLnG#@L%Z}Q~aiKE53X@jCR8PZs17{8m5IUy7MiyN5~S!I(Nc4eY-L??M-UuQ(EROGNkdQI-SiKFvIZI!%vqtwvq
N6yJ?A*Vidk{gTm5h0B_8qGQjxqiDFTWW_5m#QDrGHL@YDVILZo2d>S)+%11{8!Ozt<NOmZI+*UIV3DL&iyhSHWRn>X(VL&r?f|`
-XT=vX6gb?b(&{+TFJeTjXM>xqnuX4yK|A|sc~Hixpo<S1vI0Gh1x<+bv(bJXcNC|j0PIHgta^q*QYbchx`qW{54*V>+owQVxEVI
?ys_%ez#H@MGDb~zL8TO&+ZhW>d6|}+wwA0{TFiT<2fT4+Rg)w+@q4+t|P#miFzU`!P-v3GKVn~Yj*{8X1AW)4pQ&!hm;6tzLd7F
lG{$0JztJxn>su$a*V;*=0;9^JPR*n)IBDB<g($^#wxMy<lb}pYFkE*`lMT*4Zn_?+KfKy?P-@GBK_@3RQo;*UR8)$gisQ@y+0ic
EVoqe7myAWuWd9dW!HwhCEZ(1rUU;yWfT6$<YEiy6d`CeQZ`!SEdWh5UXM}Ad*VvsW{&2#+p4FYQqQdPKts1;9PG(`!Modqm1bT-
YIRj7oJqkY{i47<EDc66ts>d3nKbIZ3e_SY^~OrIIIEZ2PL2B*asXWm7N2pYnwQgZ7+(=fa}x7t>7Fo}t-MS}`@@z%sX^d8HMV*$
goO3_pD*PWHYjbjo|M?$b4znrqUI)l6xu0>8fQT{rtx5<Sjv7775c_%mgz`MZTrVl4V}eMIpc$+?T23STvnm=)LB=VRr7POiZ+$)
8{$2#{ls~i)6S?>Ys<OU?C|@L(#*@kBh^#iFZ98ABYC+ejIKd*%|_2hvqWN9IsU$vmwrU^<FnawK1;E5mCMF0g+~Ty=0$Rt%`WmL
v2$wE@*4NJ5+ToXyKoBoN(LiNu$IRf>CIea{Z)G*z$j7Gh<VpS&Vj)^FQ62@XQ4*Od!cjt8CIIjlZd<>k{msRN1jX6<DM}ZRsD=(
C^c*w%iMD4Qyv==%Pn532&3=QB$_T0jy&aidFiYz$<G8!+Xp_96pN$j?!ij6dE8^Y@0^()sXn+8QSPlyFYr7_lE2v4q-;b4H0~~*
-*ZOAAI@HP_Eo7+c~G!*p!mBFzc~9+yi<_dr;=D>m(6K!-r~|1UH$x*OK=-28XY(ikB?`f<JwQ_M0pODgQ+h6B&Packpa~TM~E9+
J%dW6)Y}^96895EO;6tEvosK!HgtU!xc$tNOZnJyq-->PY7#<R{RZbubRLO*K35aw{o(YhKhn}l=7+7O?0nCdyeO8+1(HVuY1Xhu
r8)6nW#pOm#C<Yx4v6`qe{W@MY_-9igPKOVccq|y?i_dQ@Z&Tq?6N){uS>(8pJ$8z9=p*pXh81sJfVk9z>aF#Ds$Emr$dF4IEUSK
LyKYeJ_F0UA~MS4q#|LDw213#7A$QM8nSBRjYWNbciX`18W3mPtDCudMn6g|4^oPGH$sW$?7dO(qu-*od&%hG^ezYe{?jiY8*ZEg
k5y{_Jq;B6=`_#9Z8n|FGqm07v)Ac6^}dYSwrkQ}X1(MW#E-9W)6eYp5HSlo8#0B-MD4fUhL9YaysM_4QMEa(1k~&G#^xXXbV??t
<zx^#lxUmXj+C|+{&>^PX=dTdAB~e@weiOGpVd?Y_1cXu0T*gYjna*cKeJUw48?X005i;NpBirw6xU}DkaataES-|uC^S=#8!Odj
b5YqfXxdcZ-eHV(?=xDKR@>4EClZ}%A}1HClj-+#M9qe%5qjC_CeECT&33P^SOtw%gUL^)PffcvLxbzh9Ft>dQ)`M8yJtxzL-muK
^Oisigg=b?X-02{;$|qT5%Tx6o$*JEH}7*l8WSl1cFH2{#!55qXM@(AZq&p%NcOJB3u`~KQI5MOyA{=gy27%xM+8xj*@4HI`0g>J
BtE>4GCWwR=B<73xjinVw;5%cd#BMa$RCYW@`_U4zDf;;qtyp1)y!4nX2Vvka#xg_7x^|EiI8WVquFlY<$Q=f3Qh4n3!)&&uZie4
teYS7h{ooZiT2^(>C8-i0fh@;dt6$Vse|Ww2VmMgXUk_xF`ZUR4j4pYa3eQXs(CZ1wUtb}46}Ba`ps`r`Jqd7P+dH|p^0MyxgWE8
Aw)q^nQhFgai1UST)V+<-NK52q_PxS4da7bk(Dmbn4gU%29o?%5)I1b3@fKrc&*?SR*Lz3CvIEjjV%hB*%aN!z0)+TU!)?4rUj*+
CJ?4p-T(JAFDJjD6~5a`xOhc5E$_Pbdb*;MU;UD3`Cw&kq;#6Hd}9&8d&)yQ*BOXi9GbWF%)#&J<W7EFE%bd!Y|y=zc(j1ub&1=4
lHY@aGH<KtyiO2hxa08)Vj!#aeC{g84lZ`kosjPAlZN)$)E;U(SI+{S-r}yUtZNUaUw*aA$940`e~w!%ITj1|G>Cz$Mtm`(gVl^>
XF}@^$Zqjp9scoqJ|KukibG*(_ezL?%&P;Tej?DftvTmr_&vK~AnQ&76MF6k6{>t%V0%Q6YJS<l&j1d#a;Q6?PB#{LUA1(s2Sc{G
S31IDIOAvD&LBLW3l}YM9g}nDTLMv#dF_L?zwa&rC*ZYc1Em`)&HO%z;&Zm|VhfpP5ACr>agcdaMcKf?Ms{n5jjSv0=Mv1i1Cy^w
;1;wZPmlIN?PuMr>7n)O&JMJ<cstfXih`^gJENSNL(O<;Lvf<tgNlKyt3c7t^;gk!BpaN&-ProG?ik7XkFc_=MlrtFBSQaKx0md@
7^NkVV<L;O%W5qC>}yf|+!^wA0r4h{UT&x~^ZQoGQayLMj5~I6IK8ABE7kla7h&|f_eJxs0^GhKb1sR^J7Sch?O?e87nDl1dSj*9
ynSZ*yHBR*FOy5v$~_GdcV23%;k-X1OIGmYp6<QRxG6Vp%ZUNkGh<pc_RqMt16T0oH9YQOA8Dbj+QBW4dvfKU=LJ8}gZ|x>^K<(?
`%gZsH1n&2sdys47g&BZ^?BrWurfzmmrKu!2a#(co;8en5|{;B7jw^xENO7`S@G!4uu{#hQ5qTNcQF!v!}ANbYGNSsf~G9(T#KyU
42E;O?S`}XdGk{Y;Y_ZGTczxn?Y0F;;3Pyu{JZu^J3`8X#>g8g&E{Rzw4CNV1_*R_Y4_ffn;F+NOZ~cN&cisOt~KAgl0JudzqaPH
d*tmBO{%p#<|qO(Z|;hO<UL~?;_<votB;wNpLrwLduhMx>-6SxRpAy_3}jw4rWJHU2Nhb%!|k30F_3kKxsP)RSDI;ulE=JQY33|M
9^<=7%{5u=2IXJ3nTvs}Ti5Axc}CB5G^$efxEgj|=WgfeA)<r4UT)!W3nC!vn)qn>NUKmr(+O>dH&&WC3(2W{?|N`atSWPTH(Esm
zrW8=-yQqP`BdDOi_fk3b!onTPifeot%^56;yrHrnYZyd&Hpa?D>{ib_Rw!r5CfUl{8|3<gaBqk1ufNkQ;LDC2L!l7`Mv$olRuIa
AFNcHPZQ+tO&bm~STQm7+jPZ1=A#F>#6!ju^<<k`@%>iQeokS&roaK@5w}qoQ$ScZ{(sLq4fC0X9IbzEriehxLFRT-03Lss4?s}r
J*&oRSlq-a;htSFkomNP%<p@+MPyJbr|om^h>p0f*%wZ@*2SIe{Mya<nQvjRua7wnnun<-K7LdLWIeKB`P^lumz1QkFE{*q-tSn?
ca-p9=~d(DlX??f-UONNf>10ub|an;20e)nvk(E9FOHP(F-Nb*DDLEXWAo2^$;2P_I7r&dlu6WaBgH`G^C+A&o_CYzVHbmG_1+NK
$IVNE@0pfB+eA6flAR}A=8G;G_lUsdc1=QA&s+SSr()(yG4$Vkj}H}P$vB*J4;z2x6Es2|V=R<LIezu})d!Vk&O++B1YbxGB|whP
9MJRQ9E7-h9+W8|ado-`djybP&Ou7w37XFVZ&*Q|(~Xs4aX!}+k0+<JVcI<k!8caIItL+cocFxsL5Y$%-W#1)iRQ~hmEP`y^_Ij|
a=0gf1`a17c(-rD$k52V(mf5daHOT$F<k8~Q9%ovm;9cGn&vxAg@(b;#0I@<+=;!g_A?)VQW|@ymT65BeZ4a&UX_|JOV!yYv7R;K
@wvdgfqNxr<!};GM>zMe<-QWHD)CUqjg@LnLU_;Wd$&z|N&7+c?6z|HIp!l<^<$ah+T8XYJa2JfCBl5YtCnvi=y58%k#kQ13p`&1
vyTn(3ZiH_RkT|(AJ#RScQV$aYVsxqNqQE7#*X=tS*`VZHI5rQee`^r7(JZxiL~~;L0G*NBJeE8y%6PRzP%==@xA*O;MrUOfA$&u
9c8YW9k$Pn^<HQIf2^DikNH}h0^WID(qC9i+`hfnj2@3N-`Wf3Wt0|&_pQvv?hh-~oP^LAab{r<Q(??^Fk!;#eB`m8_kQF&L=hFz
W4V`?R*(54-;Uufj)0A%(H^W+n~(jC-jA7cAl3W<hkF`m_n6NJ?l(u~N|0WLw!-1>d7*GVP^fTs2sG7tt{GAPys+(Oy?j`{m**Pq
esQ#%A4f`8_k2<@_wxXb7`%uZ*H`X^pjq5Wh@?HKUn8^(k?-|3#qW6pa=igru3<%9A|3wynFV@3=Hrs1kI%?T(aMMp-BvE7a}eIP
I1+IF&9P2=OpN{y=O8^^5_oq%-EiYxGde(=gY@{lJSv|+7k_H6YoZ6lIY?_?B13Paj8p#n@w#+@%(p>DIzg4U0*nn^Z+ex-&wO*V
U#S#FO)V%}&o^7(A=CMo>Ge_zcN@it#h@P-A_6jBN#*|gdCL?N<Hq8Xp*@eWes8gMZVB!m>>QtSxBsSa@AI$U>#ySwFK$a$-t)5O
r>+NQulHuhI9q`h>nvMqJNW;9fi=4*
'''

# Real-axis Gamma product, with periodic Bernoulli tail correction.
def atan_small(d):
    v = sum(Q((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(34))
    return iv(v).pad(Q(1,69*d**69))

PI = 16*atan_small(5)-4*atan_small(239)
N,ORDER = 64,20
BERN = [Q(1)]
for k in range(1,ORDER+1):
    BERN.append(-sum(comb(k+1,j)*BERN[j] for j in range(k))/(k+1))

def bp(k,x):
    return sum(comb(k,i)*BERN[i]*x**(k-i) for i in range(k+1))

COEFF = [iv((bp(k,Q(2,3))-bp(k,Q(1,2)))/factorial(k))
         for k in range(ORDER+1)]
PREF = [(iv((Q(1,2)+k)**2),iv((Q(2,3)+k)**2)) for k in range(N)]

@lru_cache(None)
def kernel(j,t):
    # F(j/8) with theta=.03*t, normalized by F(0).
    if j==0:
        return ONE
    y = iv(Q(abs(j),8))/(2*PI*iv(Q('.03')*t))
    y2 = y*y
    pr = ONE
    for a,b in PREF:
        pr = pr*((a+y2)*b/((b+y2)*a))
    logtail = COEFF[1]*transc(ONE+y2/(N*N),Decimal.ln)
    re,im = N/(N*N+y2),-y/(N*N+y2)
    r,i,d = ONE,ZERO,ONE
    for k in range(2,ORDER+1):
        r,i,d = r*re-i*im,r*im+i*re,d/N
        logtail += COEFF[k]*(r-d)*(2*(-1)**(k-2)*factorial(k-2))
    err = Q(32*factorial(ORDER-2),6**ORDER*N**(ORDER-1))
    return pr*transc(logtail.pad(err),Decimal.exp)

# Map equally spaced samples to Bernstein coefficients of their interpolant.
@lru_cache(None)
def bernmap(m):
    mat = []
    for i in range(m+1):
        p = [Q(1)]
        for k in range(m+1):
            if k==i:
                continue
            # Multiply the homogeneous polynomial by ((m-k)u-k(1-u))/(i-k).
            p = [((m-k)*a-k*b)/(i-k) for a,b in zip([Q(0)]+p,p+[Q(0)])]
        mat.append([iv(x/comb(m,k)) for k,x in enumerate(p)])
    return list(zip(*mat))

def bern(seq):
    return [dot(r,seq) for r in bernmap(len(seq)-1)]

# Entries at j = 0,1,...,16. The contrasts are even.
WIDE = (
 [100563682,124720481,102992766,-66076246,-456770721,-108144580,15646814,
  -15157011,-117447833,59692172,186031237,221169725,192246891,140670856,
  41951256,-99021569,-272786079],
 [-215492104,-144655077,84010891,105316435,169971205,97871666,75864421,
  -133279399,-459469146,-129316582,96460183,176949514,163692660,160624243,
  91626026,-35793380,-212127608])
WEAK = (
 [41226154,174163151,89088067,-64853501,-447133922,-107089046,9530352,
  -25735481,-113595023,48371263,178659850,221059661,205082612,143130498,
  40682314,-99061725,-272912147],
 [40723156,-178355748,88286530,252203823,-205312238,245754334,112241903,
  -110814517,-414064297,-149566550,36152416,119157618,142487069,124606186,
  69675647,-17894146,-134919608])

def full(half):
    return half[:0:-1]+half

def weights(half):
    z = full(half)
    check(len(z)==33 and all(sum(v*j**k for j,v in zip(range(-16,17),z))==0
                          for k in range(3)), 'nonzero polynomial response')
    check(sum(map(abs,z))<5*10**9, 'one-norm')
    v = [iv(Q(w,10**9)) for w in z]
    inside(sqrt_iv(dot(v,v)),'.99999','1.00001')
    return v

M,KA,KT = 16,10,18
GRID = range(-16,17)
TS = [Q('.9')+Q(k,5*KT) for k in range(KT+1)]

def interpolation_budget():
    def bound(m,length,radius,sup):
        return sup*factorial(m+1)*(length/(radius*m))**(m+1)
    ef = bound(KT,Q('0.2'),Q('0.5'),300001)
    ep = bound(KA,Q('0.054'),Q(1),60)
    check(ef<Q('2e-9') and ep<Q('3e-16'),'interpolation remainder')
    # Real omitted sidebands, ratio between successive bounds < 1/100.
    tail = 2*Q(100,99)*Q(1,factorial(M+1)**2)*10**6
    check(5*(ef+(M+1)*2*ep*300002+tail)<Q('1e-7'),'filtered remainder')

def response_coeffs(w,n,a0):
    # Factor the tensor product into photon probabilities and shifted shapes.
    # Evenness allows the +l and -l terms to share one coefficient.
    tden = bern([kernel(8,t)-1 for t in TS])
    for x in tden:
        positive(x)
    cp = [[ZERO]*(KT+1) for _ in range(KA+1)]
    for l in range(M+1):
        p = bern([bessel(l,iv(n*a0*(Q('.97')+Q(6*i,100*KA))))**2
                  for i in range(KA+1)])
        h = bern([dot(w,[kernel(abs(n*j+8*l),t) for j in GRID]) for t in TS])
        for i,v in enumerate(p):
            for k,u in enumerate(h):
                cp[i][k] += v*u*(1 if l==0 else 2)
    return [(x.pad('1e-7'),y.pad('2e-9')) for row in cp for x,y in zip(row,tden)]

def enclosure(p,q=None,f=None):
    if q is not None:
        p = [(x+f*z,y) for (x,y),(z,_) in zip(p,q)]
    ratios = [x/y for x,y in p]
    return I(min(x.l for x in ratios),max(x.h for x in ratios))

def normal_tail(z):
    x = iv(z)
    t,area = x,x
    for k in range(1,90):
        t = -t*x*x/(2*k)
        area += t/(2*k+1)
    return ONE/2-area.pad((t*x*x/(180*181)).mag())/sqrt_iv(2*PI)

def nominal(n,a,t):
    probs = [bessel(l,iv(n*a))**2 for l in range(M+1)]
    return [sum((probs[abs(l)]*kernel(abs(n*j+8*l),t)
                 for l in range(-M,M+1)),ZERO).pad('1e-18')/(kernel(8,t)-1)
            for j in GRID]

def residual(v,basis):
    for x in basis:
        v = diff(v,rowscaled(x,dot(v,x)/dot(x,x)))
    return v

def pair_bound():
    one = [ONE for j in GRID]
    quad = residual([iv(j*j) for j in GRID],[one])
    mix1 = nominal(1,Q('.927'),Q('.92'))
    mix2 = nominal(2,Q('.927'),Q('.92'))
    pure = nominal(1,Q('.915166'),Q('.908226'))
    d = residual([x+y/25-iv('.987745')*z for x,y,z in zip(mix1,mix2,pure)],[one,quad])
    dist = sqrt_iv(dot(d,d))
    print('Simple-pair separation %.10f. Necessary sigma/B1 <= %.10f' %
           (mid(dist),mid(dist/iv('3.28970'))))
    inside(dist,'.0149','.0151')
    return dist/iv('3.28970')

def weak_pair():
    one = [ONE]*33
    quad = residual([iv(j*j) for j in GRID],[one])
    m = residual(nominal(1,Q(1,3),Q(1)),[one,quad])
    n = residual(nominal(2,Q(1,3),Q(1)),[one,quad])
    positive(ONE+dot(n,m)/dot(m,m)/25)
    r = residual(n,[m])
    upper = sqrt_iv(dot(r,r))/25/iv('3.28970')
    print('Weak-drive necessary bound at r=.1: %.10f'%mid(upper))
    inside(upper,'.0018489','.0018490')

def point(x):
    return I(x,x)

def interval_mu(z2,z1,sigma,a,b,c,d):
    # z2 is for detecting 2e/3. This routine assumes the e/3 contrast
    # is significantly positive, and returns a conservative interval.
    margin = iv('2.242')*iv('1.00001')*sigma
    if z1.l<=margin.h:
        return ZERO,ONE
    q = (z2+margin)/(z1-margin)
    qu = point(max(q.h,0))
    upper = (qu*point(c.h)-point(a.l))/(point(b.l)-qu*point(d.h))
    lower = ZERO
    if z2.l>margin.h:
        ql = point(((z2-margin)/(z1+margin)).l)
        lower = (ql*point(c.l)-point(a.h))/(point(b.h)-ql*point(d.l))
    return lower/(4+lower),upper/(4+upper)

def illustrate(c1,c2,a,b,c,d):
    check(4*normal_tail('2.242').h<iv('.05').l,'joint coverage')
    m,n = [nominal(k,Q('.90'),Q(1)) for k in (1,2)]
    for f in [Q(0),Q('.04')]:
        y = [x+f*z for x,z in zip(m,n)]
        lo,hi = interval_mu(dot(c1,y),dot(c2,y),iv('.004'),a,b,c,d)
        truth = iv(f/(4+f))
        check(lo.h<=truth.l and hi.l>=truth.h,'interval misses noiseless example')
        print('  Synthetic mean, 4r^2 =',str(f),'mu interval %.9f .. %.9f'%(mid(lo),mid(hi)))

def sine(x):
    s = t = x
    for k in range(1,20):
        t = -t*x*x/(2*k*(2*k+1))
        s += t
    return s.pad((t*x*x/(40*41)).mag())

def lattice():
    k0,k1 = iv('1.9402468'),iv('1.9402469')
    z0,z1 = iv('2.4048255'),iv('2.4048256')
    positive(sine(k0)-2*sine(k0/4))
    positive(2*sine(k1/4)-sine(k1))
    positive(bessel(0,z0))
    positive(-bessel(0,z1))
    k = hull(k0,k1)
    drive = hull(z0,z1)/(2*sine(k))
    u = bessel(0,2*drive*sine(k/2))
    v = bessel(0,4*drive*sine(k/2))
    print('Lattice drive and nonzero multipliers',drive,u,v)
    inside(drive,'1.2894','1.2895')
    inside(u,'.1510','.1511')
    inside(v,'-.3685','-.3684')

def design():
    interpolation_budget()
    weak_pair()
    check(normal_tail('1.64486').h<iv('.05').l and normal_tail('1.64485').l>iv('.05').h,
          'normal size calibration')
    check((normal_tail('1.64486')+normal_tail('5')).h<iv('.05').l,
          'normal power calibration')
    for a0,hw in [(Q(1,3),WEAK),(Q('.90'),WIDE)]:
        print('Drive a0 =',a0)
        c1,c2 = map(weights,hw)
        coeffs = [response_coeffs(w,n,a0) for w in [c1,c2] for n in (1,2)]
        a,b,c,d = map(enclosure,coeffs)
        print('  Response matrix (each entry encloses the entire box)')
        print(' ',a,b)
        print(' ',c,d)
        check(a.h<0 and d.h<0 and b.l>0 and c.l>0,'sign separation')
        positive(b*c-a*d)
        if a0==Q('.90'):
            inside(a,'-.00028','0')
            inside(b,'.373','.379')
            inside(c,'.222','.229')
            inside(d,'-.0008','0')
            illustrate(c1,c2,a,b,c,d)
        for r in [Q('0.05'),Q('0.10'),Q('0.15'),Q('0.20'),Q('0.25')]:
            f = 4*r*r
            s2 = enclosure(coeffs[0],coeffs[1],f)/iv('3.28972')/iv('1.00001')
            s1 = enclosure(coeffs[2],coeffs[3],f)/iv('6.64486')/iv('1.00001')
            limit = min(s1.l,s2.l)
            check(limit>0,'power condition')
            print('  r %.2f  mu %.6f  sufficient sigma/B1 = %.7f' %
                  (float(r),float(r*r/(1+r*r)),(limit*10**7//S)/10**7))
            if a0==Q('.90') and r==Q('.10'):
                upper = pair_bound()
                check(limit*100 >= 99*upper.h,'99 percent efficiency')
        f = Q(4,19)
        s2 = enclosure(coeffs[0],coeffs[1],f)/iv('3.28972')/iv('1.00001')
        s1 = enclosure(coeffs[2],coeffs[3],f)/iv('6.64486')/iv('1.00001')
        print('  mu=5 percent, sufficient sigma/B1 = %.7f' %
              ((min(s1.l,s2.l)*10**7//S)/10**7))
    bad = WIDE[0][:]
    bad[4] += 1
    negative(lambda:weights(bad),'one corrupted weight')

if __name__=='__main__':
    analyze_data()
    design()
    lattice()
    print('All checks passed.')
