#!/usr/bin/env python3
"""Independent audit for issue 4124. No downloads or file writes.
Default: standard library, exact checks and parity controls.
--full: interval energies and head diagnostics (python-flint 0.9.0, numpy).
--pinned-dir DIR: also validate original data and hashes read-only.
--probe: explicitly run hash-checked submitted routines from that disposable copy.
A successful exit means that the audit, including detection of defects, worked.
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
import math
from math import comb, factorial as fac, prod
from pathlib import Path
import sys

N = 1001
D = 10**10
WG = Q(9995720673, D)
A = tuple(Q(v, 10**6) for v in (-150764, 85334, -37869, 15835))
B = tuple(Q(v, 10**6) for v in (-1836359, 416675, -142450, 49247, -15376, 3844))
ELL = Q(863567, 10**6)
WB, WU = Q(3, 4), Q(37, 20)
GRAPH = [(Q(9706023121, D), Q(1811, 2000)), (Q(289697552, D), Q(1813, 2000))]
HASHES = {
    'certificate_params.json': 'c07a269889d1e1a1e74af50598950455a2aa6963bd30359b9805bb1ee345f050',
    'verify.py': '1826605933bb09473a1959cf5e9ebb1587906f63546048f75f457d11ac02a68f',
    'verify.sh': 'db668f213c42fc6ca020031819937f11ca8f7a51ca3be1097f0655403bc5ff85',
    'proof.md': '4319b829a2c144a7e7143ba112f07257f4f43d4b7fd2dd86e25021ea10ba08ea',
    'candidate.json': 'a014273fd878654895d857c66ce9a40b7359899f0aec3c4c4e66f6d519e63636',
    'check_output.txt': 'f197023cfe5e33cc62bd2688beba46708fd2acc2d5e738868763daf16d0b5c67',
}

def require(test, message):
    if not test:
        raise ValueError(message)

def reject(name, test):
    try:
        test()
    except ValueError as exc:
        print('CONTROL REJECTED', name, '-', exc)
    else:
        raise RuntimeError('mutation survived: ' + name)

def partitions(word):
    """Unlabelled set partitions of labelled derivative slots."""
    if not word:
        yield ()
        return
    for blocks in partitions(word[1:]):
        yield ((word[0],),) + blocks
        for j, block in enumerate(blocks):
            yield blocks[:j] + ((word[0],) + block,) + blocks[j+1:]

def terms(word):
    # First group by derivatives falling on the same B, then on the same U.
    out = Counter()
    for inner in partitions(word):
        if any(len(set(block)) != 1 for block in inner):
            continue
        local = tuple(tuple(sorted(len(b) for b in inner if b[0] == j)) for j in range(4))
        for outer in partitions(tuple(range(len(inner)))):
            out[(tuple(sorted(map(len, outer))), local)] += 1
    return out

def bell_table():
    rows = {}
    for s in range(5):
        counts = Counter(tuple(sorted(Counter(w).values(), reverse=True))
                         for w in product(range(4), repeat=s))
        require(sum(counts.values()) == 4**s, 'multiplicities')
        rows[s] = [(alpha, k, terms(tuple(j for j,m in enumerate(alpha) for _ in range(m))))
                   for alpha,k in sorted(counts.items(), reverse=True)]
    return rows

def parity(ds):
    return sum(d-1 for d in ds) % 2

def check_fold(ds, h, flag):
    require((parity(ds)+h)%2 == flag, 'reflection law violated')

def check_weights(ws):
    require(all(w > 0 for w in ws) and sum(ws)==1, 'invalid probability measure')

def check_poly(P):
    require(all(d >= 1 and d%2 for d in P) and sum(map(abs,P.values()))<=1, 'odd contraction required')

def check_data(path):
    for name, digest in HASHES.items():
        f = path/name
        require(not f.is_symlink() and sha256(f.read_bytes()).hexdigest()==digest, name+' digest')
    print('Pinned hashes match',len(HASHES),'files')
    data=json.loads((path/'certificate_params.json').read_text())
    require((data['N'],data['k'],data['weight_den'])==(N,4,D), 'setup')
    require(tuple(Q(data[k]) for k in ('wB','wU','ell'))==(WB,WU,ELL), 'frequencies')
    require(tuple(map(Q,data['bs']))==B and tuple(map(Q,data['as']))==A, 'harmonics')
    def read(kind):
        out=[]
        for row in data[kind+'_components']:
            P={int(k):Q(v) for k,v in row['P'].items()}
            check_poly(P)
            out.append((Q(row['weight_num'],D),P))
        return out
    G,L=read('graph'),read('linear')
    require(G==[(w,{1:p,3:p-1}) for w,p in GRAPH] and len(L)==30,'mixture')
    check_weights([w for w,_ in G+L])
    c1=sum(w*P.get(1,0) for w,P in L)
    print('Mixture 2 + 30, linear weight',1-WG,'linear c1',c1, float(c1))
    print('Linear sizes',dict(Counter(len(P) for w,P in L)),'largest trinomial degree',
          max(max(P) for w,P in L if len(P)==3),'monomials',[(max(P),str(P[max(P)])) for w,P in L if len(P)==1])
    return L

def atan_box(d):
    x=sum(Q((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(48))
    return x,x+Q(1,97*d**97)

def budget():
    a,b=atan_box(5)
    c,d=atan_box(239)
    lo,hi=16*a-4*d,16*b-4*c
    target=Q(35593,20000)
    g=Q('.88265293563334')-sum(map(Q,['.00000501932268','.00000005750582','.00000055390623','.00000373732175']))
    def margin(x):
        require(2*target*x>hi,'rational comparison failed')
    margin(g)
    print('Conditional displayed budget Gamma',float(g),'margin',float(2*target*g-hi),'quotient',float(hi/(2*g)))
    print('Allowed increase in total loss',float(g-hi/(2*target)))
    require(lo/(2*Q('.88264356757687'))>Q('1.77964966210223'),'rounding dependency')
    print('Using the rounded Gamma row alone gives', float(hi/(2*Q('.88264356757687'))))
    reject('increase tail by 0.00000017', lambda:margin(g-Q('0.00000017')))
    h=Q(1)/Q('0.561892708849972858')
    print('Henry reciprocal',format(float(h),'.16f'),'Correia ratio',float(Q(10**12,563515105477)))
    require(h<Q('1.779699192122820700') and Q(10**12,563515105477)>Q('1.774575322437057')
            and Q(10**14,56394851756937)>Q('1.77321150574'),'literature arithmetic')
    for upper in ('1.779893','1.77987164','1.779706143292','1.77966027','1.779699192122820700','1.779666475'):
        print(upper,'minus claimed fine and rational ceilings',float(Q(upper)-Q('1.77964966210223')),float(Q(upper)-target))
    return g,hi

def basic():
    check_weights([w for w,p in GRAPH]+[1-WG])
    for w,p in GRAPH:
        check_poly({1:p,3:p-1})
    print('A*, D, sigma^2',sum(map(abs,A)),4*sum(map(abs,B)),4*ELL**2)
    reject('add one weight unit',lambda:check_weights([WG+Q(1,D),1-WG]))
    reject('even power',lambda:check_poly({2:Q(1,2)}))
    reject('excess norm',lambda:check_poly({1:Q(1811,2000),3:-Q(190,2000)}))
    check_fold((1,1,2),0,1)
    check_fold((1,1,1),1,1)
    reject('submitted B parity',lambda:check_fold((1,1,2),0,4%2))
    reject('submitted U parity',lambda:check_fold((1,1,1),1,(1+3)%2))
    rows=bell_table()
    print('Multinomial counts',[[v for _,v,_ in rows[s]] for s in rows])
    print('Independent Bell terms',[[sum(t.values()) for _,v,t in rows[s]] for s in rows])
    return budget()

# Independent interval quadrature. Different period, nodes and energy algebra.
def real(q):
    q=Q(q)
    return arb(q.numerator)/q.denominator

def density(m,n,r):
    """4 times differentiated bivariate normal density at (U,U),
    with 2/(pi sqrt(1-r^2)) and exp(-U^2/(1+r)) factored out.
    Expand exp[-U(x+y)/a - (x+y)^2/(4a) - (x-y)^2/(4v)]."""
    a,v=1+r,1-r
    i,j=m-1,n-1
    out=defaultdict(Q)
    for k in range((i+j)//2+1):
        for l in range((i+j)//2+1-k):
            h=i+j-2*k-2*l
            value=Q(fac(i)*fac(j),fac(h)*fac(k)*fac(l))*(-1/a)**h*(-1/(4*a))**k*(-1/(4*v))**l
            out[h]+=value*sum((-1)**d*comb(2*l,d)*comb(h+2*k,j-d)
                              for d in range(min(j,2*l)+1))
    return out

def layout(rows,r):
    result={}
    for s in rows:
        for p in range(5-s):
            if p+s==0:
                continue
            items=defaultdict(Q)
            for _,mult,mon in rows[s]:
                for (u,b),c in mon.items():
                    for (w,y),e in mon.items():
                        loc=tuple(sorted(tuple(sorted(x+z)) for x,z in zip(b,y)))
                        for h,co in density(p+len(u),p+len(w),r).items():
                            items[(h,tuple(sorted(u+w)),loc)] += mult*c*e*co
            result[p,s]={k:c for k,c in items.items() if c}
    return result

def profile(x,slope,coeff,freq):
    res=[x*slope,slope,arb(0),arb(0),arb(0)]
    for i,c in enumerate(coeff,1):
        v=freq*i
        s,t=(x*v).sin_cos()
        for d,a in enumerate((s,t,-s,-t,s)):
            res[d]+=c*v**d*a
    return res

def envelope(slope,coeff,freq,y):
    b=[(real(abs(c)),real(freq*i)) for i,c in enumerate(coeff,1)]
    return [real(slope)*y+sum(c*(v*y).sinh() for c,v in b)]+[
        real(slope)*(d==1)+sum(c*v**d*(v*y).cosh() for c,v in b) for d in range(1,5)]

def factors(a,ds):
    return prod((a[j] for j in ds),start=arb(1))

def transform(grid, weights, keys, odd, step, nodes):
    """Real amplitudes. Signs of imaginary products are handled at assembly."""
    out={}
    # Work in blocks to bound live memory, including all native ball matrices.
    rows={t:[i for i,k in enumerate(keys) if odd(k)==t] for t in (0,1)}
    mats={t:arb_mat([weights[i] for i in idx]) for t,idx in rows.items() if idx}
    for k in keys:
        out[k]=[]
    for first in range(0,nodes+1,64):
        count=min(nodes+1-first,64)
        angles=[[(step*n*x).sin_cos() for x in grid] for n in range(first,first+count)]
        for t,mat in mats.items():
            trig=arb_mat([[v[1-t] for v in row] for row in angles])
            block=mat*trig.transpose()
            for j,i in enumerate(rows[t]):
                out[keys[i]].extend(block[j,l] for l in range(count))
    return out

def moment(k):
    return (arb(2)**k).sqrt()*(arb(k+1)/2).gamma()/arb.pi().sqrt()

def energies():
    pi=arb.pi()
    rows=bell_table()
    rs=[Q(i,100) for i in range(81,98,2)]
    groups={r:layout(rows,r) for r in rs}
    pairs=set(k for g in groups.values() for a in g.values() for k in a)
    local=sorted({d for h,u,b in pairs for d in b})
    scalars=sorted({(h,u) for h,u,b in pairs})
    print('Fourier signatures local/scalar',len(local),len(scalars),'wrong flags',
          sum(len(d)%2 for d in local),sum(len(u)%2 for h,u in scalars))
    require(all((h+parity(u)+sum(map(parity,b)))%2==0 for h,u,b in pairs),'overall parity')
    period,nf=48,1200
    step=2*pi/period
    T=step*nf
    hx,hs=160,64
    y,z=arb(1)/8,arb(2)/5
    bgrid=[profile(arb(i)/hx,real(ELL),list(map(real,B)),real(WB)) for i in range(11*hx+1)]
    weight=[(1+(i>0))*(-(arb(i)/hx)**2/2).exp()/(hx*(2*pi).sqrt()) for i in range(len(bgrid))]
    phi=transform([b[0] for b in bgrid],[[w*factors(b,ds) for b,w in zip(bgrid,weight)] for ds in local],
                  local,parity,step,nf)
    b0=envelope(ELL,B,WB,arb(0))
    by=envelope(ELL,B,WB,y)
    norm={d:factors(b0,d) for d in local}
    for d in local:
        err=2*factors(by,d)*(y*y/2+T*by[0]).exp()/((2*pi*y*hx).exp()-1)
        err+=norm[d]*(arb(11)/arb(2).sqrt()).erfc()
        phi[d]=[x+arb(0,err.upper()) for x in phi[d]]
    ug=[arb(i)/hs for i in range(12*hs+1)]
    us=[profile(x,arb(1),list(map(real,A)),real(WU)) for x in ug]
    u0=envelope(1,A,WU,arb(0))
    uz=envelope(1,A,WU,z)
    az=sum(real(abs(c))*(real(WU*i)*z).cosh() for i,c in enumerate(A,1))
    a0=real(sum(map(abs,A)))
    dist=real(4*sum(map(abs,B)))+a0
    sigma2=real(4*ELL**2)
    # Save each product of four local transforms once.
    bs={}
    for b in sorted(set(b for h,u,b in pairs)):
        bs[b]=[prod(vals)*(1+(n!=0)) for n,vals in enumerate(zip(*(phi[d] for d in b)))]
    ans={}
    for r in rs:
        a=real(1+r)
        expw=[(-u[0]**2/a).exp()*(1+(i>0))/(2*pi*hs) for i,u in enumerate(us)]
        weights=[[w*u[0]**h*factors(u,ds) for u,w in zip(us,expw)] for h,ds in scalars]
        ghat=transform(ug,weights,scalars,lambda k:(k[0]+parity(k[1]))%2,step,nf)
        decay=(-(arb(period)**2)/(4*a+2*sigma2)).exp()
        shift=2*(dist**2/(2*a)).exp()*decay/(1-decay)
        omissions={}
        for h,ds in scalars:
            # Strip L1 bound including Fourier normalization. On the real tail
            # exp(-U^2/a) <= exp(-(.97 x)^2/a), x >=12, |U|<=1.03x.
            M=sum(comb(h,i)*(az+z)**(h-i)*a.sqrt()**i*moment(i) for i in range(h+1))
            C=factors(uz,ds)*((uz[0]**2+az**2)/a).exp()*(a/(2*pi)).sqrt()*M
            lam=real('0.97')**2/a
            # Log derivative of x^h exp(-lam*x^2) decreases for x>=12.
            spatial=factors(u0,ds)/pi*(12*real('1.03'))**h*(-144*lam).exp()/(24*lam-arb(h)/12)
            quadrature=2*C*(T*z).exp()/((2*pi*z*hs).exp()-1)+spatial
            omitted=2*step*C*(-z*(T+step)).exp()/(1-(-z*step).exp())
            omitted+=shift*factors(u0,ds)*((a*h)**(arb(h)/2) if h else 1)
            omissions[h,ds]=omitted+(2*nf+1)*step*quadrature
        integrals={}
        for h,u,b in sorted(pairs):
            # product of local factors i^j and scalar factor (-i)^k
            angle=sum(map(parity,b))-(h+parity(u))%2
            sign=(-1)**((angle//2)%2)
            val=sign*step*sum(x*y for x,y in zip(bs[b],ghat[h,u]))
            error=omissions[h,u]*prod(norm[d] for d in b)
            integrals[h,u,b]=val+arb(0,error.upper())
        pref=2/(pi*(1-real(r)**2).sqrt())
        ans[r]={key:pref*sum(real(c)*integrals[t] for t,c in group.items())
                for key,group in groups[r].items()}
        print('r',r,' '.join('S%d%d=%s'%(p,s,v.str(11)) for (p,s),v in sorted(ans[r].items())),flush=True)
    return ans

def majorants(z, copies):
    """Integrated absolute Bell polynomial bound via its generating function."""
    x=z.real
    if not (x > -1 and x < 1):
        return None
    m=((1-z*z).abs_upper()/(1-x*x)).sqrt().upper()**copies
    factors_=[]
    for w in (z,-z):
        f=(1/(1+w).abs_lower()+1/(1+w.real)).upper()
        row=[arb(1)]
        for k in range(1,5):
            row.append(row[-1]*f*(copies+2*k-2)/(2*k))
        factors_.append(row)
    return [(fac(j)*m*sum(factors_[0][k]*factors_[1][j-k] for k in range(j+1))).upper()
            for j in range(5)]

def circle(S, panels=2048):
    # Distribute four labelled derivatives between the two arguments.
    chain=Counter()
    for blocks in partitions((0,1,2,3)):
        for bits in product((0,1),repeat=len(blocks)):
            lengths=tuple(sorted(len(v) for v,w in zip(blocks,bits) if w))
            chain[lengths,bits.count(0)]+=1
    rs=sorted(S)
    rho=real('.99999999').union(arb(1))
    total=arb(0)
    for weight,P in GRAPH:
        p=real(P)
        sum2=arb(0)
        for k in range(panels):
            th=arb(k).union(arb(k+1))*arb.pi()/(2*panels)
            sn,cs=th.sin_cos()
            z=acb(cs,sn)*rho
            h=(p-1)*z**3
            args=[p*z+3**j*h for j in range(5)]
            b=-z
            coeff=defaultdict(lambda:acb(0))
            for (ds,s),cnt in chain.items():
                coeff[len(ds),s]+=cnt*b**s*prod(args[j] for j in ds)
            Da,Db=majorants(args[0],1),majorants(b,4)
            u=args[0].abs_upper()
            ix=next((i for i,r in enumerate(rs) if u<=real(r)),None)
            bounds=[]
            for (j,s),c in coeff.items():
                choices=[]
                if ix is not None:
                    e=S[rs[ix]][j,s]
                    if ix:
                        t=(u-real(rs[ix-1]))/real(rs[ix]-rs[ix-1])
                        require(t>=0 and t<=1,'invalid interpolation')
                        e=t*e+(1-t)*S[rs[ix-1]][j,s]
                    choices.append(e.upper())
                if Da is not None and Db is not None:
                    choices.append((Da[j]*Db[s]).upper())
                require(choices,'uncovered panel')
                bounds.append(c.abs_upper()*min(choices))
            sum2+=(sum(bounds)*arb.pi()/2)**2
        val=(sum2/panels).sqrt().upper()
        print('Independent C4 component',P,val.str(16))
        total+=real(weight)*val
    tail=total/(14*arb(N)**7).sqrt()
    print('Independent weighted C4 and graph tail allowances',total.str(18),tail.str(18))
    return tail.upper()

def linear(L):
    """Sparse differential recurrence instead of Newton, and alternate Cauchy check."""
    H=[arb(0) for _ in range(N+1)]
    loss=arb(0)
    radii=[]
    for w,P in L:
        q=defaultdict(Q)
        for i,x in P.items():
            for j,y in P.items():
                q[i+j]-=x*y
        seq=[arb(1)]
        # 2 q y' + q' y = 0 for y=q^(-1/2), q=1-P^2.
        terms=[(i,real(c)) for i,c in q.items()]
        for n in range(1,N//2+1):
            seq.append(-sum((4*n-i)*c*seq[n-i//2] for i,c in terms if i<=2*n)/(4*n))
        for n in range(1,N+1,2):
            H[n]+=real(w)*sum(real(i*c)*seq[(n-i)//2] for i,c in P.items() if i<=n)/n
        if len(P)==1:
            d=max(P)
            a=real(abs(P[d]))
            K=(N//d+1)//2
            tail=a.asin()-sum(real(Q(comb(2*j,j),4**j*(2*j+1)))*a**(2*j+1) for j in range(K))
            radii.append(float(1/abs(P[d]))**(1/d))
        else:
            # Direct annulus test on a finer quadrant grid, with the
            # derivative maximum on the boundary evaluated separately.
            d=max(P)
            for mil in (80,50,30,20,15,12,10,8,7,6,5,4,3,2,1):
                R=1+Q(mil,1000)
                if R**d>3:
                    continue
                r=real(R)
                inside=arb(1).union(r)
                # exploit oddness and conjugation
                count=max(256,32*d)
                M=arb(0)
                for j in range(count):
                    angle=arb(j).union(arb(j+1))*arb.pi()/(2*count)
                    v=acb(0)
                    u=acb(0)
                    der=acb(0)
                    for i,c in P.items():
                        si,co=(angle*i).sin_cos()
                        a=real(c)*acb(co,si)
                        v+=a*inside**i
                        u+=a*r**i
                        der+=i*a*r**(i-1)
                    if not (1-v*v).abs_lower()>0 or not (1-u*u).abs_lower()>0:
                        break
                    M=max(M,(der.abs_upper()/(1-u*u).abs_lower().sqrt()).upper())
                else:
                    tail=M*r**(1-N)/((N+2)*(r*r-1))
                    radii.append(float(R))
                    break
            else:
                raise ValueError('independent annulus failed')
        loss+=real(w)*tail
    print('Independent linear c1, tail allowance, min radius diagnostic',H[1].str(17),loss.str(16),min(radii))
    require(all(h.is_finite() and h.rad()<real('1e-18') for h in H),'linear enclosure too wide')
    return H,loss

def recurrence():
    # Compare every weighted binary64 recurrence entry against unnormalized
    # probabilists' Hermites evaluated in high precision, with all endpoints.
    x=np.arange(2561,dtype=float)/128
    w=np.exp(-x*x/2)/(64*math.sqrt(2*math.pi))
    w[0]/=2
    mat=np.empty((N+1,len(x)))
    mat[0]=w
    mat[1]=x*w
    for k in range(2,N+1):
        mat[k]=(x*mat[k-1]-math.sqrt(k-1)*mat[k-2])/math.sqrt(k)
    with ctx.workprec(1536):
        inv=[arb(1)]
        for k in range(1,N+1):
            inv.append(inv[-1]/arb(k).sqrt())
        h=(2*arb.pi()).rsqrt()/64
        mx=arb(0)
        for i in range(len(x)):
            a=arb(i)/128
            g=h*(-a*a/2).exp()/(1+(i==0))
            prev,cur=arb(0),arb(1)
            for j in range(N+1):
                err=(g*cur*inv[j]-arb(float(mat[j,i]))).abs_upper()
                mx=max(mx,err)
                prev,cur=cur,a*cur-j*prev
        print('All',mat.size,'weighted Hermite entries, largest absolute error <=',mx.str(9))
        require(mx<real('1e-15'),'recurrence error')
    return x,mat

def head_numeric(x,mat,H):
    """Independent diagnostic. Transform q_j(U(s)) directly without Laurent
    coefficients, integrate the origin with the other frequencies when j>0,
    keep all pairs and use NumPy's real transforms for the convolutions."""
    pi=math.pi
    ngrid=5120
    ds=40/ngrid
    du=pi/20
    freq=np.arange(1,769)*du
    s=np.fft.fftfreq(ngrid)*40
    U=s+sum(float(a)*np.sin(float(WU*i)*s) for i,a in enumerate(A,1))
    b=float(ELL)*x+sum(float(a)*np.sin(float(WB*i)*x) for i,a in enumerate(B,1))
    W=np.zeros((N+1,len(freq)+1))
    rem=np.array([math.erf(t/math.sqrt(2))-math.erf(v/math.sqrt(2)) for t,v in zip(U,s)])
    W[0,1:]=2*du*(np.exp(-freq**2/2)/(math.sqrt(2*pi)*freq)-
                       math.sqrt(pi/2)*np.fft.rfft(rem)[1:769].imag*ds/(2*pi))
    prev=np.zeros_like(U)
    cur=np.exp(-U**2/2)
    for j in range(1,N+1):
        W[j,:]=2*np.real((1j)**((1-j)%4)*np.fft.rfft(cur)[:769])/ngrid
        prev,cur=cur,(-U*cur-(j-1)*prev/math.sqrt(j))/math.sqrt(j+1)
    W[:,0]*=.5
    P=np.zeros_like(W)
    P[0,0]=1
    for i in range(0,768,64):
        ph=np.outer(b,freq[i:i+64])
        P[::2,i+1:i+65]=mat[::2]@np.cos(ph)
        P[1::2,i+1:i+65]=mat[1::2]@np.sin(ph)
    # i^(-k) phase signs cancel between the two copies.
    C=np.zeros((N+1,N+1))
    left,right=np.triu_indices(W.shape[1])
    for offset in range(0,len(left),256):
        ii,jj=left[offset:offset+256],right[offset:offset+256]
        K=(P[:,ii]*P[:,jj]).T
        for _ in range(2):
            K=np.fft.irfft(np.fft.rfft(K,n=2048,axis=1)**2,n=2048,axis=1)[:,:N+1]
        C+=(W[:,ii]*W[:,jj]*(1+(ii!=jj)))@K
    t=du/math.sqrt(2*pi)*(mat[1::2]@b)
    cross=(P[1::2,1:]@(W[0,1:]*P[0,1:]**3))
    C[0,1::2]+=4*t*(2*cross+t)
    C[:,1::2]*=-1
    C[::2,::2]=C[1::2,1::2]=0
    print('Diagnostic direct s grid, all pairs C10 C30 signed C03',C[1,0],C[3,0],C[0,3])
    for value,ref in zip((C[1,0],C[3,0],C[0,3]),(.9748862287,.1555977083,-.0239085950)):
        require(abs(value-ref)<5e-11,'independent low head')
    if H is not None:
        out=np.array([float(z) for z in H])
        for w,p in GRAPH:
            # Horner in the first argument.
            vec=np.zeros(N+1)
            for j in range(N,-1,-1):
                v=C[j].copy()
                v[1:]+=float(p)*vec[:-1]
                v[3:]+=float(p-1)*vec[:-3]
                vec=v
            out+=float(w)*vec
        mag=math.fsum(abs(v) for v in out[3::2])
        print('Diagnostic independent head c1, absolute odd sum',out[1],mag)
        require(abs(out[1]-.88265293563334)<1e-12 and abs(mag-.00000501932268)<1e-12,'head mismatch')

def compare_profiles(V,R,P):
    """Bounds on all stored p vs finite x grid and V vs the shifted sum.
    Use raw Hermite recurrence and an integer Laurent expansion."""
    pi=arb.pi()
    with ctx.workprec(1536):
        root=(2*arb.pi()).rsqrt()
        scale=[root/128]
        for j in range(1,N+1):
            scale.append(scale[-1]/arb(j).sqrt())
        # Maximize over all degrees and frequencies via an arb matrix product.
        # Narrow to 104-bit balls after the unnormalized recurrence.
        def column(i):
            x=arb(i)/128
            g=(-x*x/2).exp()*(1+(i>0))
            p,q=arb(0),arb(1)
            out=[]
            for j in range(N+1):
                out.append(g*q*scale[j])
                p,q=q,x*q-j*p
            with ctx.workprec(104):
                return [b+arb(0) for b in out]
        cols=[column(i) for i in range(2561)]
    grid=[profile(arb(i)/128,real(ELL),list(map(real,B)),real(WB))[0] for i in range(2561)]
    maxerr=arb(0)
    for t in (0,1):
        m=arb_mat([c[t::2] for c in cols]).transpose()
        for i in range(0,768,64):
            Qmat=arb_mat([[(pi*(n+1)*a/20).sin_cos()[1-t] for a in grid] for n in range(i,i+64)])
            values=m*Qmat.transpose()
            for k in range((N+1)//2):
                for n in range(64):
                    e=(values[k,n]*(-1)**(k%2)-arb(float(P[2*k+t,i+n]))).abs_upper()
                    maxerr=max(maxerr,e)
    del cols,m
    print('All p entries vs independent finite ball grid, maximum error <=',maxerr.str(10),flush=True)
    require(maxerr<real('5.52524e-11'),'p error')
    coeff={0:1}
    poly=defaultdict(list)
    for j in range(50):
        for k,v in coeff.items():
            if v:
                poly[k].append((j,arb(v)/((2*10**6)**j*fac(j))))
        following=Counter()
        for k,v in coeff.items():
            for l,a in enumerate(A,1):
                w=int(a*10**6)*v
                following[k+l]+=w
                following[k-l]-=w
        coeff=following
    # If |x|>50 then |x|^(j-1)/sqrt(j!) is maximal at N and
    # exp(-x^2/2 + A*|x|)|x|^(N-1) decreases. Bound all shifts at once.
    big=(arb(-1250)+50*real(sum(map(abs,A)))).exp()*50**(N-1)/(2*pi*fac(N)).sqrt()
    big*=len(poly)
    sq=arb(0)
    mx=arb(0)
    maxratio=arb(0)
    root=(2*pi).rsqrt()
    divide=[1/arb(j).sqrt() for j in range(1,N+1)]
    violations=0
    for n in range(1,769):
        a=[arb(0) for _ in range(N+1)]
        for k,items in poly.items():
            x=(n*pi-37*k)/20
            if abs(x)>50:
                continue
            base=(-x*x/2).exp()*root*sum(c*x**d for d,c in items)/x
            a[0]+=base
            for j,q in enumerate(divide,1):
                base*=x*q
                a[j]+=base
        for j,y in enumerate(a):
            e=(y-arb(float(V[j,n-1]))).abs_upper()+big
            sq+=e*e
            mx=max(mx,e.upper())
            rad=arb(float(R[j,n-1]))
            if not e<=rad:
                violations+=1
            if rad>0:
                maxratio=max(maxratio,(e/rad).upper())
    print('All V entries, omitted per-entry allowance',big.str(6),'Frobenius <=',sq.sqrt().str(9),
          'max <=',mx.str(9),'unresolved radii',violations,'max ratio bound',maxratio.str(7))
    require(sq.sqrt()<real('2.008831e-10'),'V Frobenius error')
    return maxerr,sq.sqrt().upper()

def check_budget(err,V,Z,t,ep,ev,chunks):
    # Conditional on the replay's elementary operation and floating point
    # assumptions. Use outward mass bounds instead of floating point reductions.
    pi=arb.pi()
    c=(2/pi).sqrt()
    d=pi/20
    mass=(2*d)**2*sum(sum(arb(abs(float(x))) for x in row)**2 for row in V)
    z=d*sum(q*q for q in Z).sqrt()
    t1=sum(abs(q) for q in t)
    print('Scaled pair mass, origin norm, derivative l1',mass.str(11),z.str(11),t1.str(11))
    require(mass<8 and z<1 and t1<1,'zero correction or mass')
    eta=arb(N+1).sqrt()*(ep+err['ex_N']+err['tx_N'])
    aliases=sum((a+b)**2 for a,b in zip(err['alpha'],err['varrho'])).sqrt()
    delta=err['delta_ph']+aliases+c*(2*d*arb(768).sqrt()*ev+mass.sqrt()*((1+eta)**4-1))
    analytic=pi/2*delta*(2+delta)
    require(eta<real('1e-9'),'column norm')
    u=arb(2)**(-53)
    f=1100*u
    require((1+82*u)**11-1 < f,'stage induction')
    m=(1+eta)**2
    e=u*m+real('1e-290')
    for _ in range(2):
        # Relative to sqrt(2048) in the frequency domain.
        b=e+f*(m+e)
        sq=2*m*b+arb(2048).sqrt()*b*b+8*u*(m+arb(2048).sqrt()*b)*(m+b)
        e=sq+f*(m*m+sq)+real('1e-290')
        m=m*m
    def gamma(k):
        return k*u/(1-k*u)
    require(chunks<=5000,'chunk count')
    active=mass*(501*e+gamma(5200)*(m+1002*e))
    prune=2*(2*d)**2*11554*real('1.00001e-16')*m
    origin=100*gamma(2000)
    evaluate=100*gamma(20000)
    total=analytic+active+prune+origin+evaluate+real('1e-200')
    print('Alternative allowances conditional on operation model, analytic, R, active, prune, zero, eval, total',
          *(x.str(9) for x in (analytic,e,active,prune,origin,evaluate,total)))
    require(total<real('.000000057530438'),'head budget')
    return total

def probe(path, S, L, H, g, hi):
    # Executing the original is opt-in and separate from the independent checks.
    # Only known source text is compiled. No package imports from the pin.
    program=(path/'verify.py').read_bytes()
    require(sha256(program).hexdigest()==HASHES['verify.py'],'refuse unknown source')
    env={'__name__':'pinned_probe','__file__':str(path/'verify.py')}
    exec(compile(program,str(path/'verify.py'),'exec'),env)
    ctx.prec=256
    params=env['step1_check_params'](path/'certificate_params.json')
    bell=env['build_bell_terms']()
    for s,rows in bell_table().items():
        for (_,count,expected),(mult,terms_) in zip(rows,bell[s],strict=True):
            seen=Counter()
            for k,ls in terms_.items():
                for c,u,b in ls:
                    ds=tuple(i for i,n in u for _ in range(n))
                    bs=tuple(tuple(d for (i,d),n in b if i==j for _ in range(n)) for j in range(4))
                    require(k==len(ds),'chain order')
                    seen[ds,bs]+=c
            require(count==mult and seen==expected,'Bell mismatch')
    print('All 12 patterns including s=0 agree symbolically')
    pi=arb.pi()
    h,l,r=env['step2_linear_components'](params,pi)
    require(all(a.overlaps(b) for a,b in zip(H,h)),'linear coefficient mismatch')
    print('All linear coefficients overlap. Submitted tail expression',l.str(24))
    # Capture the hidden bounds and count which panels explicitly use one
    # contradicted at the first radius. Do not write any file in the pin.
    src=program.decode()
    st=src[src.index('def step4_tail_C4'):src.index('def self_test_bells')]
    st=st.replace('return C4_tot, tail_G, info','return C4_tot, tail_G, S_upper, hits')
    st=st.replace('C4_per_G = []','C4_per_G = []\n    hits = {}')
    st=st.replace('                    Mk = (Mk +', '''                    if (p,s) in [(0,3),(1,3)] and ub_s is not None and (ub_d is None or ub_s < ub_d) and abs_a_hi <= rs_a[1]:
                        hits[(str(Pd[1]),p,s)] = hits.get((str(Pd[1]),p,s),0)+1
                    Mk = (Mk +''')
    require(st.count('par += d * e')==2,'folding sites')
    for fixed in (False,True):
        code=st.replace('par += d * e','par += (d - 1) * e') if fixed else st
        exec(code,env)
        c,t,table,hits=env['step4_tail_C4'](params,pi)
        print('Step 4',('parity changed only' if fixed else 'as submitted'),'C4, tail',c.str(19),t.str(19))
        print('First interpolation interval uses',hits)
        fails=[]
        for (ri,p,s),ub in table.items():
            r=sorted(S)[ri]
            if S[r][p,s]>ub:
                fails.append((str(r),p,s))
            elif not S[r][p,s]<ub:
                raise ValueError('inconclusive upper bound')
        print('Disproved entries out of 126',len(fails),fails)
        for key in [(0,3),(1,3),(0,4)]:
            print('At 0.81',key,'upper',table[(0,)+key].str(16),'actual',S[Q(81,100)][key].str(16))
        if not fixed:
            require(fails,'failed to reproduce defect')
            reject('original S13 ceiling',lambda:require(S[Q(81,100)][1,3]<=table[0,1,3],'independent lower endpoint exceeds upper'))
        else:
            require(not fails,'changed parity failed')
            adjusted=real(g)+real('.00000373732175')-t
            print('Conditional quotient using only corrected Step 4 and printed head', (real(hi)/(2*adjusted)).str(18))
    coeff=env['exact_laurent_r_mk'](params['as'],49)
    err=env['step3a_analytic_head_errors'](params,coeff,pi)
    print('Submitted analytic phase, alias N, cutoff N, lattice, x-tail',
          *(x.str(9) for x in (err['delta_ph'],err['alpha'][N],err['varrho'][N],err['ex_N'],err['tx_N'])))
    V,R,Z,_,_=env['compute_certified_V'](params,coeff,pi)
    P,t,*_=env['compute_certified_p'](params,pi)
    norms=np.sqrt(np.sum(V**2,axis=0))
    chunks=sum((np.sum(a*norms[j:]>=1e-16)+63)//64 for j,a in enumerate(norms))
    print('Chunk count',chunks,'vs gamma index 770')
    reject('under-counted accumulation',lambda:require(770>=chunks,'too few additions'))
    ctx.prec=112
    ep,ev=compare_profiles(V,R,P)
    check_budget(err,V,Z,t,ep,ev,chunks)

def main():
    global np, arb, acb, arb_mat, ctx
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--pinned-dir',type=Path)
    ap.add_argument('--probe',action='store_true',help='opt in to running hash-pinned routines in memory, implies --full')
    ap.add_argument('--full',action='store_true')
    args=ap.parse_args()
    if args.probe and (not args.pinned_dir or not __debug__):
        ap.error('--probe needs a disposable --pinned-dir and assertions enabled')
    g,hi=basic()
    L=check_data(args.pinned_dir) if args.pinned_dir else None
    if args.full or args.probe:
        import numpy as np
        from flint import arb,acb,arb_mat,ctx
        ctx.prec=128
        H,loss=linear(L) if L else (None,None)
        S=energies()
        require(S[Q(81,100)][0,3]>108 and S[Q(81,100)][1,3]>1003,'energy check')
        reject('S03 <= 105.05',lambda:require(S[Q(81,100)][0,3]<=real('105.05'),'false S03 ceiling'))
        reject('S13 <= 986.23',lambda:require(S[Q(81,100)][1,3]<=real('986.23'),'false S13 ceiling'))
        tail=circle(S)
        if loss is not None:
            new=real(g)+real('.00000373732175')+real('.00000055390623')-loss-tail
            print('Conditional quotient using independent tails and printed head',(real(hi)/(2*new)).str(19))
        head_numeric(*recurrence(),H)
        if args.probe:
            probe(args.pinned_dir,S,L,H,g,hi)
    print('Audit controls passed. The submitted parity tests fail. This is not a certificate for K_G.')

if __name__=='__main__':
    main()
