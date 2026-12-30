"""PC-10314 finite certificates. Run with python3 -I -B verify_all.py."""
from functools import lru_cache
from itertools import product
from math import gcd
from collections import Counter

cache = lru_cache(None)
INF=1000  # impossible component, larger than any needed bound

def require(ok,msg):
    if not ok:
        raise ArithmeticError(msg)

I = tuple(tuple(int(i==j) for i in range(7)) for j in range(3))
O = tuple(tuple(int(i==j) for i in range(7)) for j in range(3,6))
J = (0,)*6+(1,)
full = (1,)*7
def zero():
    return (0,)*7
def add(a,b):
    return tuple(x+y for x,y in zip(a,b))
def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))
def flux(v):
    return sum(v[:3])-sum(v[3:6])
def orient(v):
    return sub(full,v) if v[-1] else v

@cache
def parts(v):
    return tuple(u for u in product(*(range(n+1) for n in v)) if any(u))

@cache
def splits(v,n):
    if n==1:
        return ((v,),) if any(v) else ()
    return tuple((u,)+rest for u in parts(v)
                 for rest in splits(sub(v,u),n-1) if u<=rest[0])

@cache
def trees(v):
    """Non-scaleless rooted trees. Each composite root includes its bridge."""
    if sum(v)==1:
        return ((str(4+I.index(v)) if v in I else 'j' if v==J else str(O.index(v)+1)),)
    w=orient(v)
    if abs(flux(v))>1 or not any(w[:3]) or not any(w[3:6]):
        return ()
    found=set()
    for n in (2,3):
        for pp in splits(v,n):
            q=sum(abs(flux(t)) for t in pp)+abs(flux(v))
            if q not in ((0,2) if n==2 else (0,)) or J in pp and q!=2:
                continue
            for kids in product(*(trees(t) for t in pp)):
                found.add('('+''.join(sorted(kids))+')')
    return tuple(sorted(found))

@cache
def bundles(v):
    res=[(t,) for t in trees(v)]
    for a,b in splits(v,2):
        if not flux(a) and not flux(b) and J not in (a,b):
            res.extend(tuple(sorted(p)) for p in product(trees(a),trees(b)))
    return tuple(sorted(set(res)))

def cycles(left):
    if not any(left):
        yield ()
    for u in parts(left):
        for b in bundles(u):
            for tail in cycles(sub(left,u)):
                yield ((u,b),)+tail

def graphs():
    """Root at the current's bundle. Identify the two cycle orientations."""
    for v in parts(full):
        if not v[-1]:
            continue
        for b in bundles(v):
            for tail in cycles(sub(full,v)):
                if not tail or tail>tail[::-1]:
                    continue
                path=((v,b),)+tail
                for a in (-1,0,1):
                    # loop edge h enters vertex h
                    charges=[]
                    cur=a
                    for u,kids in path:
                        charges.append(cur)
                        nxt=cur+flux(u)
                        if (abs(nxt)>1 or len(kids)==2 and cur or
                            'j' in kids and not cur):
                            break
                        cur=nxt
                    else:
                        f=tuple(charges)
                        if tail==tail[::-1] and f>tuple(-t for t in (f[1],f[0])+f[:1:-1]):
                            continue
                        yield path,f

# extreme rays of f <= w_i + w_j + g_ij, all variables >=0.
# Coordinates after the k loop weights are b,d,a,e,f.
# Outgoing weights b+d,b,0. Incoming weights a+e,a,0.
# R maps a primitive ray to its mask of active inequalities.
@cache
def rays(blocks):
    k=len(blocks)+1
    n=k+5
    R={tuple(int(i==j) for i in range(n)): (1<<n)-1-(1<<j)
       for j in range(n)}
    bit=1<<n
    for i in range(k):
        u=zero()
        for j in range(i+1,k):
            u=add(u,blocks[j-1])
            if not any(u[:3]) or not any(u[3:6]):
                continue
            def height(r):
                return r[i]+r[j]+(0 if u[5] else r[k]+(0 if u[4] else r[k+1]))+(0 if u[2] else r[k+2]+(0 if u[1] else r[k+3]))-r[-1]
            keep={}
            pos=[]
            neg=[]
            for r,m in R.items():
                h=height(r)
                if h>=0:
                    keep[r]=m if h else m|bit
                if h:
                    (pos if h>0 else neg).append((r,m,abs(h)))
            # Only adjacent positive/negative pairs produce new rays.
            for x,p,a in pos:
                for y,q,d in neg:
                    common=p&q
                    if common.bit_count()<n-2:
                        continue
                    if any(m!=p and m!=q and common&m==common for m in R.values()):
                        continue
                    z=tuple(d*l+a*h for l,h in zip(x,y))
                    g=gcd(*z)
                    keep[tuple(t//g for t in z)]=common|bit
            bit*=2
            R=keep
    result=[]
    for r in R:
        h=heightmod(r,blocks)
        require(h < INF and r[-1]<=h, 'polyhedral feasibility')
        if not min(r[:k]) and r[-1]==h:
            require(max(r)==1 and sum(r[-5:-1])<=1, 'ray structure')
            result.append(r)
    return tuple(result)

# monomial coded as tuple of factors (component, choices of momenta)
P,B,T=0,1,2
dual=(1,0,2)
states=((0,1,2),(0,1))
def vertex(kinds,mom,ports):
    """Local mask for slash chains or gluon vertices (also bounds ghosts)."""
    # a list of alternatives for the local numerator
    require(len(kinds) in (3,4) and
            sum(kinds) in ((0,2) if len(kinds)==3 else (0,)), 'vertex type')
    if sum(kinds):
        s,t=(p for p,q in zip(ports,kinds) if q)
        g=ports[kinds.index(0)]
        if g==(T if s!=t else s):
            yield ()
    elif len(kinds)==3:
        for j in range(3):
            if dual[ports[j-1]]==ports[j-2]:
                yield ((dual[ports[j]],(mom[j-1],mom[j-2])),)
    elif all(ports.count(s)==ports.count(dual[s]) for s in ports):
        yield ()

def edge(q,a,b,h):
    if q and a==b:
        yield ((dual[a],(h,)),)
    elif dual[a]==b:
        yield ((T,(h,)),) if q else ()

def parse(s):
    if s[0]!='(':
        return s[0],s[1:]
    ss=s[1:]
    kids=[]
    while ss[0]!=')':
        kid,ss=parse(ss)
        kids.append(kid)
    return tuple(kids),ss[1:]

@cache
def tree(t):
    if isinstance(t,str):
        v,p={'4':(I[0],B),'5':(I[1],B),'6':(I[2],B),'j':(J,T),'1':(O[0],P),'2':(O[1],P),'3':(O[2],P)}[t]
        return v,(),((p,()),)
    data=[tree(z) for z in t]
    v=zero()
    for u,_,_ in data:
        v=add(u,v)
    q=abs(flux(v))
    kinds=(q,)+tuple(abs(flux(u)) for u,_,_ in data)
    mom=(v,)+tuple(u for u,_,_ in data)
    terms=set()
    for comb in product(*(d[2] for d in data)):
        pp=tuple(p for p,_ in comb)
        fac=sum((f for p,f in comb),())
        for a,b in product(states[q],repeat=2):
            for f in vertex(kinds,mom,(a,)+pp):
                for e in edge(q,a,b,v):
                    if not any(d==T for d,_ in f+e):
                        terms.add((b,fac+f+e))
    return v,(v,)+sum((d[1] for d in data),()),tuple(sorted(terms))

def terms(path,charges):
    k=len(path)
    # state = port label on first vertex, port label on next vertex, factors
    seq={(a,a,()) for a in states[abs(charges[0])]}
    bridges=()
    for i,(u,kids) in enumerate(path):
        nxt=(i+1)%k
        q=abs(charges[nxt])
        data=[tree(parse(t)[0]) for t in kids]
        bridges+=sum((d[1] for d in data),())
        kinds=(abs(charges[i]),q)+tuple(abs(flux(d[0])) for d in data)
        mom=(i,nxt)+tuple(d[0] for d in data)
        out=set()
        for comb in product(*(d[2] for d in data)):
            pp=tuple(p for p,_ in comb)
            fac=sum((f for p,f in comb),())
            for start,a,h in seq:
                for b,c in product(states[q],repeat=2):
                    for f in vertex(kinds,mom,(a,b)+pp):
                        for e in edge(q,b,c,nxt):
                            out.add((start,c,h+fac+f+e))
        seq=out
    return bridges,{f for start,c,f in seq if c==start}

def yw(u,b,c):
    w=orient(u)
    return 0 if w[5] else b if w[4] else c if w[3] else INF

def xw(u,a,z):
    w=orient(u)
    return 0 if w[2] else a if w[1] else z if w[0] else INF

@lru_cache(8192)
def values(r,blocks):
    k=len(blocks)+1
    b,d,ax,dx,f=r[-5:]
    c=b+d
    @cache
    def val(dir,h):
        if type(h)==tuple:
            return INF if dir==T else yw(h,b,c) if dir==B else xw(h,ax,ax+dx)
        if dir==T:
            return INF
        # Edge h enters vertex h. Slot 0 is the edge LEAVING vertex 0.
        h=(h-1)%k
        w=INF
        for j in range(k):
            u=zero()
            for a in blocks[min(j,h):max(j,h)]:
                u=add(a,u)
            w=min(w,r[j]+(yw(u,b,c) if dir==B else xw(u,ax,ax+dx)))
        return w
    return val

def cost(fac,r,blocks,wick=True):
    val=values(r,blocks)
    k=len(blocks)+1
    b,d,ax,dx,f=r[-5:]
    c=b+d
    # allow contractions among momentum factors with a loop source
    fixed=0
    costs=[[],[],[]]
    for dir,options in fac:
        v=min(val(dir,h) for h in options)
        if any(type(h)==int for h in options):
            costs[dir].append(v)
        else:
            fixed+=v
    if len(costs[T])%2:
        return INF
    if not wick:
        f=0
    fixed+=f*(len(costs[T])//2)
    p,z=sorted(costs[P],reverse=True),sorted(costs[B],reverse=True)
    return fixed+min(j*f+sum(p[j:])+sum(z[j:]) for j in range(min(len(p),len(z))+1))

def heightmod(r,blocks):
    k=len(blocks)+1
    b,d,ax,dx,f=r[-5:]
    w=INF
    for i in range(k):
        v=zero()
        for j in range(i+1,k):
            v=add(v,blocks[j-1])
            if any(v[:3]) and any(v[3:6]):
                w=min(w,r[i]+r[j]+yw(v,b,b+d)+xw(v,ax,ax+dx))
    return w


def slash_check():
    # P maps bottom to top, B maps top to bottom, transverse is diagonal.
    # Track exact supports of the nonzero matrix entries with binary indices.
    entries=({(0,1)}, {(1,0)}, {(0,0),(1,1)})
    def support(a,s,t):
        return (s,t) in entries[a]
    for s,t,a in product(range(2),range(2),range(3)):
        vs=bool(list(vertex((1,1,0),(None,)*3,(s,t,a))))
        require(vs==support(a,s,1-t),'vertex Clifford mask')
        ps=any(w[0][0]==a for w in edge(1,s,t,0))
        require(ps==support(a,1-s,t),'propagator Clifford mask')
    require(all(support(a,s,t)==support(a,1-t,1-s)
                for a,s,t in product(range(3),range(2),range(2))),
            'reversal')
    print('PASS  Clifford masks and reversal, both longitudinal directions and transverse')


def born():
    tally=Counter()
    minima=[INF]*4
    for pp in splits(sub(full,J),2):
        if any(abs(flux(a))!=1 for a in pp):
            continue
        for left,right in product(*(trees(a) for a in pp)):
            x,y=(tree(parse(t)[0]) for t in (left,right))
            mon=[h+m for a,h in x[2] for b,m in y[2] if a!=b]
            tally[len(mon)]+=1
            br=x[1]+y[1]
            for h in mon:
                for i in range(4):
                    r=tuple(int(i==j) for j in range(5))
                    b,d,a,e,_=r
                    den=sum(yw(v,b,b+d)+xw(v,a,a+e) for v in br)
                    num=cost(h,(0,)+r,())
                    n=2*(2*b+d+2*a+e)-den+num
                    require(n>=1,'Born endpoint margin')
                    minima[i]=min(n,minima[i])
    require(tally=={0:72,1:216} and minima==[1]*4,'Born census')
    print('PASS  Born | 288 labeled trees, 216 with surviving mask')
    print('      minimum weighted degrees (y pair, y single, x pair, x single)',*minima)


def loop():
    census=Counter()
    counts=Counter()
    total=zero_mask=used=log=0
    minima=[INF]*5
    mutants=Counter()
    for path,charges in graphs():
        k=len(path)
        census[k]+=1
        br,mon=terms(path,charges)
        blocks=tuple(x for x,b in path[1:])
        rr=rays(blocks)
        total+=len(rr)
        require(all(any(orient(t)[:3]) and any(orient(t)[3:6]) for t in br) and k+len(br)<=7,
                'edge count')
        require(all(len(h)<=k+len(br) for h in mon),'numerator rank')
        if not mon:
            zero_mask+=1
            continue
        for r in rr:
            used+=1
            b,d,a,e,f=r[-5:]
            ext=2*b+d+2*a+e
            slot=next((i for i,v in enumerate(r[-5:-1]) if v),4)
            den=sum(yw(u,b,b+d)+xw(u,a,a+e) for u in br)
            raw=sum(r[:k])+2*ext-(k-2)*f-den
            bound=int(ext>0)
            # A positive raw margin already proves the bound. Evaluate the
            # exact minimum wherever it might affect a check or a mutation.
            num=min(cost(h,r,blocks) for h in mon) if raw<=2 else 0
            n=raw+num
            require(n>=bound and (n!=0 or f==1), 'one-loop ray degree')
            minima[slot]=min(minima[slot],n)
            counts[slot]+=1
            if n==0:
                log+=1
            if raw<bound:
                mutants['drop numerator powers']+=1
                wrong=min(cost(h,r,blocks,False) for h in mon)
                if raw+wrong<bound:
                    mutants['omit F from Wick pairs']+=1
            if n-f<bound:
                mutants['increase loop denominator power by one']+=1
            if ext and n<=2*b+d:
                mutants['flat outgoing weight']+=1
            if ext and n<=2*a+e:
                mutants['flat incoming positive weight']+=1
            if ext and 2*n<=2*b+d:
                mutants['square-root outgoing weight, strict margin']+=1
            if ext and 2*n<=2*a+e:
                mutants['square-root incoming weight, strict margin']+=1
    hist=[census[k] for k in range(2,8)]
    require(hist==[2256,2916,2196,1368,648,144], 'one-loop census')

    require(minima==[1,1,1,1,0], 'minimum degrees')
    print('PASS  One loop |',sum(hist),'labeled cases by cycle length 2..7 |',*hist)
    print('      empty masks',zero_mask,'| ray instances',total,'| nonempty-mask tests',used)
    print('      ray counts (y pair, y single, x pair, x single, internal)',*[counts[i] for i in range(5)])
    print('      minimum weighted degrees',*minima,'| zero-degree internal tests',log)
    require((total,zero_mask,used,log)==(101208,864,94608,9504),'ray census')
    require(len(mutants)==7 and min(mutants.values())>0,'surviving mutation')
    for name,v in sorted(mutants.items()):
        print('REJECT',name,'| failed inequalities',v)


if __name__=='__main__':
    print('PC-10314 | exact integer verification of the finite power-counting lemmas')
    slash_check()
    born()
    loop()
    print('PASS  All finite checks, including seven negative controls.')
    print('Scope excludes the imported pole identity and physical factorization.')
