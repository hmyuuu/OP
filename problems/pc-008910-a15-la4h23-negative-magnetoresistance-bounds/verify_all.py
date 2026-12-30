#!/usr/bin/env python3
"""PC-008910. Exact arithmetic on digitized observations, no network or third-party modules.
Optional source audits read one explicitly supplied public document on standard input.
The numeric extracts at the end derive from doi:10.1093/nsr/nwae149 (CC BY 4.0).
"""
import base64
import hashlib
import io
import re
import struct
import sys
import zipfile
import zlib
from fractions import Fraction as F
from math import comb
from statistics import median

COUNTS = (2302, 2187, 2102, 2067, 2120, 2031, 1997)
TEMPS = ("4.5", "15.3", "29.5", "40", "50.9", "78.6", "101.8")
PI_L, PI_H = F("3.14159"), F("3.14160")
W_BOUND = F("0.506")


def check(ok,msg):
    if not ok:
        raise ValueError(msg)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def decimal(x,n=5):
    # Display only. All decisions below use fractions or outward bounds.
    q=round(x*10**n)
    return ("-" if q<0 else "") + str(abs(q)//10**n) + "." + str(abs(q)%10**n).zfill(n)


def read_points(payload):
    raw=zlib.decompress(base64.b64decode(payload))
    check(digest(raw)=="06eeb70494e3566c5a7539c494ea1dc3c9280ac8e1dcb2b50aa2284b9ca0d20d", "marker payload")
    rows=[]
    pos=0
    for length in COUNTS:
        x,y=struct.unpack_from(">ii",raw,pos)
        pos+=8
        row=[(x,y)]
        for _ in range(1,length):
            u,v=struct.unpack_from(">hh",raw,pos)
            pos+=4
            x+=u
            y+=v
            row.append((x,y))
        rows.append(row)
    check(pos==len(raw), "payload length")
    return rows


def sample(row,b,width=12):
    # Field in T, half width in hundredths of a tesla. Median R in milliohms.
    hits=[y for x,y in row if 100*abs(70*x-419000*b)<=width*419000]
    check(len(hits)>0, "empty sample")
    return median([F(y*200,172532) for y in hits])


def milli(s):
    t = F(s)*1000
    check(abs(t-round(t)) <= F(1,1000), "PDF precision")
    return round(t)


def pdf_rows(pdf):
    # The journal's PDF is version-pinned. Never interpret commands in it.
    check(digest(pdf) == "7ab8de750491fc987665d2264846410a4203d41ac291597c820ce426e47f04e7", "PDF digest")
    for m in re.finditer(rb"\bstream[\r\n]+",pdf):
        try:
            stream = zlib.decompress(pdf[m.end():])
        except zlib.error:
            continue
        if digest(stream) == "50d587c7629c54cc20f1cf238bc14503a1c994e77624f6ef55ae75ae245b69da":
            break
    else:
        raise ValueError("Fig. 3 stream missing")
    v = stream.decode("latin1")
    p = v.index("1 0 0 1 171.433 537.903 cm")
    stop = v.index("1 0 0 1 -59.01 59.489 cm",p)
    X = Y = 0
    rows = []
    for line in v[p:stop].splitlines():
        if line.endswith(" cm"):
            a,b,c,d,x,y,_ = line.split()
            check((a,b,c,d)==("1","0","0","1"), "translation")
            X += milli(x)
            Y += milli(y)
        if line.endswith((" sc"," K")):
            rows.append([])
        if line.endswith(" 0 c") and not line.endswith(" 0 0 c"):
            width = milli(line.split()[-3])
        if line == "f*":
            check(width in (1270,1271,1411,1412), "marker width")
            rows[-1].append((2*(X-171433)+width, Y-537903))
    return rows


def png_rows(blob):
    data = bytearray()
    pos = 8
    while pos < len(blob):
        n,tag = struct.unpack_from(">I4s", blob, pos)
        block = blob[pos+8:pos+8+n]
        if tag == b"IHDR":
            w,h,depth,col,c,f,it = struct.unpack(">IIBBBBB", block)
            check((w,h,depth,col,c,f,it)==(5401,2271,8,6,0,0,0),"PNG format")
        if tag == b"IDAT":
            data.extend(block)
        pos += n+12
    width=w*4
    raw=zlib.decompress(data)
    last=bytearray(width+4)
    for off in range(0,len(raw),width+1):
        filt = raw[off]
        row=bytearray(4)+raw[off+1:off+width+1]
        if filt:
            for k in range(4,len(row)):
                a,b,c=row[k-4],last[k],last[k-4]
                if filt==1: pred=a
                elif filt==2: pred=b
                elif filt==3: pred=(a+b)//2
                else:
                    check(filt==4,"PNG filter")
                    i,j,t=abs(b-c),abs(a-c),abs(a+b-2*c)
                    pred=a if i<=j and i<=t else b if j<=t else c
                row[k]=(row[k]+pred)%256
        yield row[4:]
        last=row


def black_runs(blob):
    # Crop within panel b, away from axes and legend.
    hit={x:[] for x in range(4350,5260)}
    for y,row in enumerate(png_rows(blob)):
        if y>=780: break
        if y<140: continue
        for x,ys in hit.items():
            if row[4*x:4*x+4]==b"\x00\x00\x00\xff":
                ys.append(y)
    return hit

def raster_table(blob):
    hit=black_runs(blob)
    return [(x,min(ys),max(ys),len(ys)) for x,ys in hit.items()
            if any(a*2194 <= (x-3129)*70 <= b*2194 for a,b in [(50,55),(64,67)])]


def audit(args,rows,tab):
    document = sys.stdin.buffer.read()
    if args==["--audit-pdf"]:
        check(pdf_rows(document)==rows,"PDF marker mismatch")
        print("PASS published Fig. 3a matches every embedded marker")
    elif args==["--audit-supplement"]:
        check(digest(document)=="f98b6494c6d9b05a3fc8964a0134e4ec767cf72e45dc2b4bc8386eeae2b9480f","DOCX digest")
        with zipfile.ZipFile(io.BytesIO(document)) as archive:
            blob=archive.read("word/media/image10.png")
        check(digest(blob)=="c32d9b337ab6f7ea55fc5c6dee7b7299fca6656bb509e0bb1628e540715a3ab0","S10 digest")
        check(raster_table(blob)==tab,"PNG column mismatch")
        print("PASS published Fig. S10b matches every embedded black run")
    else:
        raise ValueError("expected no options or an audit option")


def raw_bounds(tab,lo,hi):
    group=[(x,y,z,n) for x,y,z,n in tab if lo*2194<=(x-3129)*70<=hi*2194]
    check([p[0] for p in group]==[x for x in range(4350,5260) if lo*2194<=(x-3129)*70<=hi*2194],"S10 missing column")
    check(all(140<y<=z<779 and z-y+1==n for x,y,z,n in group),"S10 split or clipped run")
    return len(group),min(p[1] for p in group),max(p[2] for p in group)


def down_drop(tab,wide=False):
    early=raw_bounds(tab,50,55) if wide else raw_bounds(tab,52,54)
    late=raw_bounds(tab,64,67)
    # +/- 3 pixels independent shifts of vertical coordinates and zero intercept
    # (the common positive vertical scale cancels).
    z=1863+3
    return early,late,F(late[1]-3-early[2]-3,z-early[2]-3)


def pi_bounds():
    def atan(z):
        s=sum((-1)**k*z**(2*k+1)/(2*k+1) for k in range(12))
        return s,s+z**25/25
    a,b=atan(F(1,5))
    c,d=atan(F(1,239))
    check(PI_L<16*a-4*d<16*b-4*c<PI_H,"Machin interval")


def walk_certificate(bound):
    # Integral of 1/S. S = sum(1-cos theta_i).
    partial=F(0)
    for n in range(257):
        a=sum(comb(n,k)**2*comb(2*k,k) for k in range(n+1))
        partial+=F(comb(2*n,n)*a,3*36**n)
    c=F(49,100)
    l=F(12,25)
    check(F(1,2)-l*l/24>=c,"local cosine bound")
    t=2*c*l*l/3
    r=F(93,100)
    check(1/(1+t+t*t/2)<r,"exponential majorant")
    g=F(3,8)/(c*PI_L)
    root=F(494,1000)
    check(root**2>g,"Gaussian square root")
    tail=F(4,3)*g*root/16+F(2,3)*r**257/(1-r)
    check(partial+tail<bound,"walk tail bound")
    return partial,tail


def log_bounds(x):
    # 2 atanh((x-1)/(x+1)) for x>=1.
    check(x>=1,"log domain")
    z=(x-1)/(x+1)
    a=2*sum(z**(2*i+1)/(2*i+1) for i in range(48))
    return a,a+2*z**97/(97*(1-z*z))


def reduced_size(r,t,L=1):
    w=3*PI_H*W_BOUND/8
    return 2*r/PI_L*log_bounds(1+L*w/r)[1]+4*t*w


def grain_size(field,critical):
    gap=F("6.1")
    hbar_ev=F("6.58211")/10**16
    d3=8*3*gap*hbar_ev*10**27/(400*critical**2*300000)
    delta=F("13.606")/(F("0.182")*PI_L/6*d3)
    ratio=F(field,critical)**2
    def upper(m,e):
        return delta/e*(2/PI_L*log_bounds(1+1/m)[1]+4*F("0.388")/(e*m))
    return d3,delta,upper(2*(F(field,critical)-1),gap),upper(log_bounds(ratio)[0],gap*ratio)


class Box:
    """Closed rational intervals. Only divide by strictly positive boxes."""
    def __init__(self,lo,hi=None):
        self.l=F(lo)
        self.h=self.l if hi is None else F(hi)
        check(self.l<=self.h,"box ordering")

    def __add__(self,b):
        b=box(b)
        return Box(self.l+b.l,self.h+b.h)
    __radd__=__add__

    def __neg__(self):
        return Box(-self.h,-self.l)

    def __sub__(self,b):
        return self+(-box(b))

    def __rsub__(self,b):
        return box(b)+(-self)

    def __mul__(self,b):
        b=box(b)
        v=[p*q for p in (self.l,self.h) for q in (b.l,b.h)]
        return Box(min(v),max(v))
    __rmul__=__mul__

    def __truediv__(self,b):
        b=box(b)
        check(b.l>0,"division interval")
        return self*Box(1/b.h,1/b.l)

    def show(self,n=5):
        check(decimal(self.l,n)==decimal(self.h,n),"undecided rounding")
        return decimal(self.l,n)


def box(x):
    return x if isinstance(x,Box) else Box(x)


def cosh_box(x):
    s=u=F(1)
    for j in range(1,41):
        u*=x*x/((2*j-1)*(2*j))
        s+=u
    r=x*x/(81*82)
    check(r<1,"Taylor ratio")
    k=10**18
    return Box(F(s*k//1,k),F((s+u*r/(1-r))*k//1+1,k))


def zeeman(t,fields,values,g=2):
    a,b,c=fields
    u,v,w=values
    A,B,C=[cosh_box(F("0.336")*g*x/F(t)) for x in fields]
    s=C*(B-A)/(B*(C-A))
    r=A/B
    k=(1-s)*a*a+s*c*c-b*b
    lam=k/(b*b-r*a*a)
    p=1-s+lam*r
    q=1+lam
    check(0<s.l<=s.h<1 and 0<r.l<=r.h<1 and lam.l>=0 and p.l>0,"positive witness")
    H=p*u+s*w-q*v
    err=H/(p+s+q)
    def need(eps):
        return 1-q*(v+eps)/(p*(u-eps)+s*(w-eps))
    return H,err,need,p,s,q


def minimal_fit(t,fields,values):
    # Equality cone: R=alpha sech(k B)+beta B^2 at the minimax corner.
    H,eps,need,p,s,q=zeeman(t,fields,values)
    a,b,c=fields
    u,v,w=values
    A,B,C=[cosh_box(F("0.336")*2*x/F(t)) for x in fields]
    beta=((v+eps)-(u-eps)*A/B)/(b*b-A/B*a*a)
    alpha=(u-eps-beta*a*a)*A
    residual=alpha/C+beta*c*c-(w-eps)
    check(H.l>0 and beta.l>0 and alpha.l>0 and residual.l<=0<=residual.h and
          residual.h-residual.l<F(1,10**10),"sharp interpolation witness")
    return alpha,beta


def adjacent_grid(grid):
    """Alternating arms z,w,z,w around A,B,V,U with AB=VU=z."""
    z={}
    w={}
    for i,line in enumerate(grid):
        for j,r in enumerate(line):
            pred=[p for p in ((i-1,j),(i,j-1)) if p in z]
            a=max([r*F(21,10)]+[z[u,v]*max(F(1),r/grid[u][v]) for u,v in pred])
            b=a*a/(2*r)-a
            z[i,j]=a
            w[i,j]=b
            check(min(a,b)>0 and all(a>=z[p] and b>=w[p] for p in pred),"planar arm order")
            check(a*a/(2*(a+b))==r and a*(a+2*b)/(2*(a+b))==a-r,"planar grid responses")
    return z[i,j],w[i,j],z[i,j]-grid[i][j]-z[0,0]+grid[0][0]


def grid_witness(grid,e):
    """Exact minimization over the initial transfer z using max of two affine functions."""
    costs=[]
    for i,row in enumerate(grid):
        costs.append([])
        for j,r in enumerate(row):
            if not (i or j):
                # At source the initial z is feasible, so closing both inequalities does nothing.
                X,Y=(F(0),-2*(r+e)),(2*(r-e),F(0))
            else:
                pred=[]
                if i:
                    pred.append(costs[i-1][j])
                if j:
                    pred.append(costs[i][j-1])
                a,b=[tuple(max(t[k][s] for t in pred) for s in (0,1)) for k in (0,1)]
                X=tuple(max(m,n-2*(r+e)) for m,n in zip(a,b))
                Y=tuple(max(n,m+2*(r-e)) for m,n in zip(a,b))
            costs[i].append((X,Y))

    def value(pair,z):
        return max(pair[0]-z,pair[1]+z)
    def average(pair,z):
        return (value(pair[0],z)+value(pair[1],z))/2
    a=grid[0][0]-e
    b=grid[0][0]+e
    final=costs[-1][-1]
    candidates=[a,b]+[max(a,min(b,(u-v)/2)) for u,v in final]
    optimum,z=min((average(final,s),s) for s in candidates)
    arms=[]
    for i,row in enumerate(costs):
        arms.append([])
        for j,pair in enumerate(row):
            x,y=[250+value(f,z) for f in pair]
            check(min(x,y)>0 and abs((y-x)/2-grid[i][j])<=e,"grid realization")
            if i:
                a,b=arms[i-1][j]
                check(a<=x and b<=y,"temperature order")
            if j:
                a,b=arms[i][j-1]
                check(a<=x and b<=y,"field order")
            arms[i].append((x,y))
    check(sum(arms[0][0])/2==250 and sum(arms[-1][-1])/2-250==optimum,"grid optimum")
    return optimum


def tv_witness(seq,e):
    # Lower certificate via disjoint time intervals, constructive upper via clipping.
    best=[F(0)]
    for j in range(1,len(seq)):
        best.append(max([best[-1]]+[best[i]+abs(seq[j]-seq[i])-2*e for i in range(j)]))
    x=seq[-1]
    for a in reversed(seq):
        x=max(a-e,min(x,a+e))
    fit=[x]
    for a in seq[1:]:
        fit.append(max(a-e,min(fit[-1],a+e)))
    check(all(abs(x-y)<=e for x,y in zip(seq,fit)),"TV feasibility")
    D=F(250)
    prev=None
    for i,t in enumerate(fit):
        if i:
            D+=abs(t-fit[i-1])
        x,y=D-t,D+t
        check(min(x,y)>0 and (prev is None or x>=prev[0] and y>=prev[1]),"bridge monotonicity")
        den=2*(x+y)
        check((y*y-x*x)/den==t and (x+y)**2/den==D,"bridge response")
        prev=x,y
    check(D-250==best[-1],"TV dual equality")
    check(grid_witness([seq],e)==best[-1],"order and variation methods disagree")
    return best[-1]


def planar_ring(seq,scale=F(400)):
    w=[scale**2/(2*t)-scale for t in seq]
    check(all(x>0 for x in w) and all(x<=y for x,y in zip(w,w[1:])),"ring monotonicity")
    for t,x in zip(seq,w):
        check(scale*scale/(2*(scale+x))==t and
              scale*(scale+2*x)/(2*(scale+x))==scale-t, "ring response")
    return w[0],w[-1]


def main():
    rows=read_points(MARKERS)
    tab=list(struct.iter_unpack(">4H",zlib.decompress(base64.b64decode(RUNS))))
    if len(sys.argv)>1:
        audit(sys.argv[1:],rows,tab)
        return
    print("PC-008910 | PARTIAL RESULT | exact rational and outward interval checks")
    print("Fig. 3a extracted marker counts", *map(len,rows))
    print("Fields in T, resistances in mOhm, displayed decimals rounded to nearest")
    def values(i,fields,width=12):
        return tuple(sample(rows[i],b,width) for b in fields)
    print("isotherm K | interval | left right | fractional drop | drop allowing +/-5 mOhm")
    def drop(x,y,e=0):
        return 1-(y+e)/(x-e)
    for i,(a,b) in enumerate([(49,67),(46,67),(37,60),(29,42),(29,42),(29,42),(29,42)]):
        u,w=values(i,(a,b))
        print(TEMPS[i],a,b,decimal(u,3),decimal(w,3),decimal(drop(u,w)),decimal(drop(u,w,5)))
    u,w=values(0,(49,67))
    print("4.5 K 49-67 endpoint slope",decimal((w-u)/18),"mOhm/T")
    for wide in [False,True]:
        early,late,d=down_drop(tab,wide)
        check(d>(F(".16") if wide else F(".20")),"raw window bound")
        print("S10b (count, y_min, y_max)",early,late,"lower drop",decimal(d))
    print("FOUR PROBES | exact minimum port cost on 25:1:67 | errors 0 2 5 10 mOhm")
    for i,t in enumerate(TEMPS):
        seq=values(i,range(25,68))
        print(t,*(decimal(tv_witness(seq,e)) for e in (0,2,5,10)))
    tail=values(0,range(49,68))
    print("4.5 K 49:1:67",*(decimal(tv_witness(tail,e)) for e in (0,2,5,10)))
    print("adjacent ring w endpoints",*(decimal(x) for x in planar_ring(tail)))
    check(tv_witness(values(0,range(25,68)),5)>127,"TV margin")
    print("Simultaneous nondecreasing field and temperature | errors 0 2 5 10 mOhm")
    for i,j,l,h in [(0,6,25,67),(0,3,25,67),(1,3,25,67),(0,3,49,67),(1,2,40,64),(0,6,49,49)]:
        grid=[values(k,range(l,h+1)) for k in range(i,j+1)]
        print(TEMPS[i],TEMPS[j],l,h,*(decimal(grid_witness(grid,e)) for e in (0,2,5,10)))
    grid=[values(i,range(25,68)) for i in range(7)]
    print("adjacent exact grid max z, max w, change in each diagonal",*(decimal(x) for x in adjacent_grid(grid)))
    path=[(0,25),(0,50),(2,66),(4,66),(5,66),(6,67)]
    chain=[grid[t][b-25] for t,b in path]
    dual=sum(max(F(0),abs(a-b)-10) for a,b in zip(chain,chain[1:]))
    check(dual==grid_witness(grid,5),"six-point chain")
    print("six-point chain at +/-5",*(decimal(x,4) for x in chain),"bound",decimal(dual))
    print("GRAIN DOS | finite-T cap")
    pi_bounds()
    part,remainder=walk_certificate(W_BOUND)
    print("cubic integral partial / upper tail / sum",decimal(part,8),decimal(remainder,8),decimal(part+remainder,8))
    print("J times fractional deficit bound (0.064 thermal ratio)")
    for L in (1,2):
        for r in (F(1,10),F(1,4),None):
            val=reduced_size(r,F(".064"),L) if r else 3*W_BOUND*L/4+4*F(".064")*3*PI_H*W_BOUND/8
            print("cutoff",L,"r max",str(r) if r else "any",decimal(val,7))
    cap=reduced_size(F("0.1"),F(".064"),1)/5
    check(cap<F(".056"),"controlled-sector cap")
    check(3*cap<F(".166"),"threefold stress")
    def radius(x,y,d):
        return ((1-d)*x-y)/(2-d)
    print("J>=5 cap",decimal(cap,7),"49-67 error radius",decimal(radius(u,w,cap)))
    print("3x cap",decimal(3*cap,7),"49-67 error radius",decimal(radius(u,w,3*cap)))
    print("relative conductance factor needed beyond cap at +/-5",decimal((u-5)*(1-cap)/(w+5)))
    print("4-probe PSD off-diagonal deficit at +/-5",decimal((u-5)*(1-cap)-(w+5)))
    print("4.5 K drop on 55-67 T")
    U,V=values(0,(55,67))
    print(decimal(drop(U,V)),decimal(drop(U,V,5)))
    print("orbital consistency | Bc B | d_min^3 | delta_max | linear cap | log-mass cap")
    for bc,b in [(32,49),(40,49),(49,55),(49,60)]:
        d3,delta,lin,logm=grain_size(b,bc)
        print(bc,b,decimal(d3,4),decimal(delta),decimal(lin),decimal(logm))
    d3,delta,lin,logm=grain_size(55,49)
    check(d3>F("6.94")**3 and lin<F(".146") and logm<F(".108"),"diffusive size envelope")
    check(drop(U,V,5)>lin,"independent orbital test")
    print("55-67 T linear envelope radius",decimal(radius(U,V,lin)))
    print("55-67 T required ell/radius for central values, best other inputs",decimal(drop(U,V)/lin))
    print("55-67 T maximum diameter cubed for central fit (nm^3)",decimal(d3*lin/drop(U,V)))
    m=log_bounds(F(55,49)**2)[0]
    e1cap=delta/(3*F("6.1")*F(55,49)**2*m)
    check(e1cap<F(".081"),"zero-temperature tail bound")
    print("55 T independent-grain E1 cap (T=0 only)",decimal(e1cap))
    print("shape | T | fields | exponent | chord gap | minimum error")
    def chord(fields,vs,exp):
        a,b,c=[F(h)**exp for h in fields]
        l,m,r=vs
        return m-((c-b)*l+(b-a)*r)/(c-a)
    for i,tr,e in [(0,(49,59,66),1),(0,(49,58,67),-2),(0,(55,61,66),1),
                   (0,(55,61,66),-2),(1,(46,51,59),1),(2,(37,41,47),1)]:
        gap=chord(tr,values(i,tr),e)
        check(gap>0,"wrong shape sign")
        print(TEMPS[i],tr,e,decimal(gap),decimal(gap/2))
    print("ZEEMAN | T | fields | g cap | R | gap | minimum error | required fractional change at +/-2")
    cases=[(2,(40,49,64),2),(2,(40,49,64),3),(2,(40,49,64),4),
           (2,(40,48,60),2),(2,(40,48,55),2),(1,(50,59,64),2),(3,(31,37,42),2)]
    for i,tr,g in cases:
        vals=values(i,tr)
        H,eps,need,p,s,q=zeeman(TEMPS[i],tr,vals,g)
        print(TEMPS[i],tr,g,*(decimal(x,3) for x in vals),H.show(),eps.show(),need(2).show())
        if g==2:
            alpha,beta=minimal_fit(TEMPS[i],tr,vals)
            print("  minimax alpha, beta",alpha.show(),beta.show(8))
    print("29.5 K sensitivity | half-bin | p s q | radius | factor missing at +/-3")
    tr=(40,49,64)
    for width in (12,50,100):
        vals=values(2,tr,width)
        H,eps,need,p,s,q=zeeman("29.5",tr,vals)
        check(eps.l>F("4.4"),"Zeeman sensitivity")
        print(width, p.show(7),s.show(7),q.show(7),eps.show(),need(3).show())
    check(zeeman("29.5",tr,values(2,tr))[1].l>F("4.748"),"29.5 K quantitative threshold")
    print("NEGATIVE CONTROLS (must reject every mutation)")
    def reject(name,test):
        try:
            test()
        except ValueError as exc:
            print("REJECT",name,"|",exc)
            return
        raise ValueError("mutation survived: "+name)
    reject("walk cap 0.49",lambda:walk_certificate(F(".49")))
    reject("delete raw column",lambda:down_drop(tab[1:],True))
    reject("flatten 4.5 K tail",lambda:check(drop(u,u,5)>cap,"no downturn"))
    reject("extrapolate to J=1",lambda:check(5*cap<drop(u,w,5),"sector exclusion lost"))
    reject("diameter 5.5 nm at 49 T",lambda:check(F("5.5")**3>=d3,"orbital minimum"))
    reject("reverse chord sign",lambda:check(chord((49,58,67),values(0,(49,58,67)),-2)<0,"convexity sign"))
    vals=values(2,tr)
    reject("fill 29.5 K trough",lambda:check(zeeman("29.5",tr,(vals[0],vals[1]+12,vals[2]))[0].l>0,"separator gone"))
    reject("raise g cap to 4 at 3 mOhm",lambda:check(zeeman("29.5",tr,vals,4)[1].l>3,"g sensitivity"))
    reject("blanket 5 mOhm Zeeman exclusion",lambda:check(zeeman("29.5",tr,vals)[1].l>5,"overstated precision"))
    reject("undersized ring arm",lambda:planar_ring(tail,F(300)))
    reject("extend monotone tail to 68 T",lambda:planar_ring(values(0,range(49,69))))
    print("PASS | conditional model tests only | 11/11 mutations rejected")


# zlib + base64. Signed big endian first x,y (32-bit), then differences (16-bit).
MARKERS=b"""
eNrtXTuOJElyteobUKyIWALUqHNmVqZSCd5gRaqkmHkDagTavW6x1SVTqr4Fgb4ABZ5iATYzI/zznn0iIrOyugdczmAwWZGR
4ebm5uYe9p6Zi/zLf4n83d8+vEg6/5sfJpGHQRL8d/k7i0j69Jtc/rlcy+X6fI88nz+/XL4533d+SnnW/Lvz8+ZnzFeW76S0
k+AZy/N/Kc+fyvPH8+fHy5NEzt9d2smXOy/Xyu8O56uH+bmvvU1oZ2nz8qypyDPA82T5G/qc56vYh2l53vz5pT0vlz6n9h20
e+lbebaQnuq1qeu2/D5XeeffpqKj3p6c2+P76u/PzzyPy9yn2tZ87dd2LZ31aPs1LM+bP7+2dro+l99J+W39TdPTRWfFFsw4
1j6ivK0ftb+vvR9NjvL9RZ7aN+jnxf5y69NAOu76qHoaWn+FxugZbGLg5zdbvejvF9Bf7dfUbFLIVsocmD+f9VW+r7ZxmPX6
rOy/6Hd+7tjmWLXLhGOJc+j8e9tuntusNor6zk2ugfs8920qtiF9TsFca3JCe7nNg2e2exjfPv9y61vVZYbPdZ53/Q+tPZp7
MM8OxUZTmStom+33Zf6Va4uWyc/U+TI2vaG+oC8PI+gTZcvFvtPijy5WsehFjVn3MWP5PNvG+d+p2ci3pV/lju4DqM0y7tzv
PNti1WkC/dY+ZjVX3Gc3exyMDnBsUxvbqbU+LD77rKfZtoqup0sP2/Wn83/fSJbn7tvmti89/7xIef5t0cPyzNoyylL8QGKf
M7fZr0/qnqUXi5yLfL0/+vNzGc+haXbU9yy2S/2U9tdU7sc+F30tPmp+frtOuhjq3Gpt0vj0cax27cvw6belDW+cwY6+Lf4e
2srlnuzcPyo7WXxX+by0fH4Sy5VRx0WvYxvjxWLq9aFZA+n+vJb1tWb02nLmWh2rMRhn2+5g/NnIn2mejcpHj02G9j35xQxt
ebKN1c9WuzftHs6fn8ifjWTjUjVC4z2qsc/ky5OjIy1re0733VXzxhYERlTIp7FNSZUG5vii+wy+p83s2e8/Uf/EkamuI6PV
YV8nqtaK9aW2bms99fUNbAPGGPVfbRFtoo9d16GgH6K+VvlG0tkyP6V6j6Zrgb7z+tL2FWWODLBW4J6leiiyi1BvZBehzVlZ
pM90M6ZZ6T6bPWLTxLzmPyl5ch9vY4OD0z7Zf7NAMzYkTzSXaJzUOitKnj5mQ529sO9ZpFj2NWLakhVbsT5MlE0ObdSsTao5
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
"""
# Big endian unsigned 16-bit (x, first y, last y, count), Fig. S10b.
RUNS=b"""
eNot1HVcVncUx/FzzpwKPA/x46oo4DCQWbNdb3aigk2qiIDYObtmr7u7u7u7uzdjFoqIiAK27rPX6/fX+3W4955zft/nXlyW
lGm0tHXZUqFxkuZypEoDaeNypUYTJNXlyTFNlNYuX05psrR0E1Q0RVq4iVpPW0mKm6QNNVWauwINaZokuckao+2wUAPtIE3d
FG2sHSXBFWlT7SRNXLEmaWdp5Eq0uXbFqdpCu0m8K9VW2l2cm6ZtMMZN1zTtgTO0LYbdTG2vPSXkZmkHjHKztSNGujneud55
/r752g7DboF/fqHvd5Wm0j/WLWJeV1ysKdqFuUvYp4sEbqkmsl9jt8zvu9zvv0LjtT3nWamx2laauVUa5ryJbrVGcv4kt0Yb
aEu8mlxSJNmtVSWvZLdOzmgzXE9+CbhBjmsj3Ch16nATOcfw3Gap1hBeQ/4R9L1WKrU+c67jdzmHuddLuQp73CB75QzeKHvk
JPvdJLvlGDneLDulDm+RHXKEPG+Vf6Wac90m26VK4tztWMn575BtUiHR7k7cTy53yVbZR153415yvUe2SBnei3vI8z7v/bhb
ItwDvn7Q+5C//2GeL6N+xPd5lP778DEsp//jzC+nfgL3Uz/JfhX4FB5gj6fZuxKf4RwH8VnZhSH3HFZRP8/0Q/gCU6vxRaZV
c/0lph3Gl5l2mP6v4BHqV5l2hPo1ptXg60yrYb83sJb6TabWUr/lfZvptZzvHayjftf7nvd9tqnj+gfeD70feT/2fuL91PuZ
93PvF94vvV95v/ZzvvF+6/3O7/W99wfvj96fvD/7+3/x/ur9zff/3fuH9088yvW/SPco9d/ef/AYf9/i3YrHyWsb6R+n3o4n
qP9/u07iDu9O0j+Fu/A0+e8m/TO4x1tG+mdxr9TyHofcPlR+x3K+A8P9cpT3POwq+H9TDw/gubynlXwv9fGgnNAGWCUntSEe
4nuKwGo5rZF4mO8sCo/IWb6jaFfD/6mwRAcxlm6jJSKI9cbZUIwMnDfehmBUENhgG4WNbBCGgsY4krqJDcRQkGADLBObWn8M
B80wgzrR+tkITLK+NhyTvc2tjw3D8zCdPinW24ZiC29LHML8VtbLBmNrb6q3DQ5i3zRfn+9t623nn2/v+3XAdOZ19HMvwOHs
2Yl9RmBnzCCPLuybiV3ZfyR241yjJSbozjnHYA/OPRZ7ksc4vJB8siQ2uIi8svFicszBS2y45XL9UhtheXiZZVg+Xm6ZNgGv
sFE2kf5X2mibhL1sjBVgbxtrk7GPjbNC7GvjMRz0syybgv0t24pwgOVYMQ60XCvBQZZnU3Gw5VspDsHpzBlqE2wGpttEm4nD
bJLNZr/hVmBzcIRNtnkSF2RYoS0QF2RakS2kHmnFtoh6lJXYEokPRlupLcMxNs2W41ibYStxnM2y1TjeZtsazLK5thazbb6t
4/kcW2jr6Zdri2wD8/JssW3EfFtqm9hngi3D6GCirbDN7D3JVmIoKLBVGBVMttUYGRTaGowIpvi6yFvs7yvxz02lzyYsteUY
DqbRfyNOxw0S+g8vtLAK
"""

if __name__=="__main__":
    main()
