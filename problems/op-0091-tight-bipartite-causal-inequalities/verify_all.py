#!/usr/bin/env python3
"""Exact checks for OP-0091. Python standard library only."""
from fractions import Fraction as F
from itertools import product, permutations
from collections import Counter
from functools import lru_cache
import sys

def require(test, label):
    if not test:
        raise AssertionError(label)

# A graph edge is (u, v, weight). A bare cycle or two cycles joined
# at a point or by a path. Loops are forbidden, digons allowed.
def shapes(n):
    def circle(nodes):
        return [(i,j,1) for i,j in zip(nodes, nodes[1:]+nodes[:1])]
    yield circle(list(range(n)))
    for i in range(2,n+1):
        for j in range(2,i+1):
            k = n+1-i-j
            if k < 0:
                continue
            end = i-1+k
            yield (circle(list(range(i))) +
                   [(h,h+1,2) for h in range(i-1,end)] +
                   circle(list(range(end,n))))

def skeletons(limit):
    # Color 0 = Alice, 1 = Bob, special hub H has neither color.
    for n in range(2,limit+1):
        for edges in shapes(n):
            inc = [[] for i in range(n)]
            for i,(u,v,w) in enumerate(edges):
                inc[u].append(i)
                inc[v].append(i)
            for H in range(-1,n):
                ends = [[u for u in (a,b) if u!=H] for a,b,w in edges]
                joints = [tuple(sorted(e)) for e in ends if len(e)==2]
                if len(set(joints)) < len(joints):
                    continue
                # Proper two-colorings of the ordinary graph, modulo exchange.
                color = {}
                components = []
                for v in range(n):
                    if v==H or v in color:
                        continue
                    group = [v]
                    color[v]=0
                    for u in group:
                        for i in inc[u]:
                            for z in ends[i]:
                                if z not in color:
                                    color[z]=1-color[u]
                                    group.append(z)
                    components.append(group)
                if any(color[u]==color[v] for u,v in joints):
                    continue
                for flip in product((0,1),repeat=len(components)-1):
                    side={v: color[v]^f for g,f in zip(components,(0,)+flip) for v in g}
                    spoke={i:ends[i][0] for i in (inc[H] if H>=0 else [])}
                    if sum(edges[i][2]*(1-2*side[v]) for i,v in spoke.items()):
                        continue
                    # Ordinary signs, up to complementing each local output.
                    opts={v:[] for v in side}
                    for v in side:
                        indices=inc[v]
                        for rest in product((0,1),repeat=len(indices)-1):
                            z=(0,)+rest
                            if sum(edges[i][2]*(1-2*b) for i,b in zip(indices,z))==0:
                                opts[v].append(dict(zip(indices,z)))
                    for entries in product(*opts.values()):
                        signs=dict(zip(opts,entries))
                        rows = [[(1-2*signs[v][i]) if i in signs[v] else 0
                                 for i in range(len(edges))] for v in side]
                        if H>=0:
                            rows.append([1-2*side[spoke[i]] if i in spoke else 0
                                         for i in range(len(edges))])
                        if rank(rows)==len(edges)-1:
                            yield edges, inc, H, side, signs, spoke

def rank(rows):
    pivots={}
    for row in rows:
        r=list(map(F,row))
        for i in range(len(r)):
            if r[i]:
                if i not in pivots:
                    pivots[i]=[x/r[i] for x in r]
                    break
                r=[x-r[i]*y for x,y in zip(r,pivots[i])]
    return len(pivots)

def attachments(spoke,side):
    # A spoke can land on any opposite vertex, or on an unused
    # setting. Enumerate partitions into unused settings by first use.
    labels={}
    def visit():
        k=len(labels)
        if k==len(spoke):
            yield dict(labels)
            return
        i=list(spoke)[k]
        v=spoke[i]
        new= -2-k
        for z in sorted(set(side)|set(labels.values())|{new}):
            if z in side and side[z]==side[v]:
                continue
            if any(t==z and (side[spoke[j]]!=side[v] or spoke[j]==v)
                   for j,t in labels.items()):
                continue
            labels[i]=z
            yield from visit()
            del labels[i]
    yield from visit()

# A block is (x,y, Alice bad bit, weight, Bob bad bit, weight).
# Absent tests carry weight zero and bit -1.
def blocks(skel,labels):
    edges,inc,H,side,signs,spoke=skel
    d={}
    for i,(u,v,w) in enumerate(edges):
        pair=[u,v] if i not in spoke else [spoke[i],labels[i]]
        if side[pair[0]]:
            pair.reverse()
        t=d.setdefault(tuple(pair),[-1,0,-1,0])
        for k,z in enumerate(pair):
            if z!=labels.get(i):
                if t[2*k+1]:
                    return None
                t[2*k:2*k+2]=[signs[z][i],w]
        if i in spoke and t[1]==t[3]:
            return None
    return tuple(key+tuple(v) for key,v in d.items())

def transpose(T):
    return tuple((y,x,b,s,a,r) for x,y,a,r,b,s in T)

def choice(T):
    # Pick a return signal and a constant answer at its source.
    # Remaining receiver answers are complementary functions of the bit.
    X=sorted({t[0] for t in T})
    Y=sorted({t[1] for t in T})
    for u,v,c,r,d,s in T:
        if not r:
            continue
        for ans in (0,1):
            if ans==d:
                continue
            for z in product((0,1),repeat=len(Y)-1):
                B=dict(zip([y for y in Y if y!=v],z))
                def options(x,a):
                    return [m for m in (0,1) if all(
                        S*((ans if y==v else B[y]^m)==b)<=R*(a==h)
                        for i,y,h,R,b,S in T if i==x)]
                A={}
                for x in X:
                    opt=[(a,m) for a in (0,1) for m in options(x,a)]
                    if not opt or (x==u and opt[0][0]==opt[-1][0]):
                        break
                    A[x]=[opt[0],opt[-1]] if x==u else [opt[0]]
                else:
                    return u,v,ans,A,B
    return None

def easy(skel,labels):
    edges,inc,H,side,signs,spoke=skel
    for c in (0,1):
        if any(len(inc[x])==4 for x in side if side[x]==c):
            continue
        if sum(len(inc[x])>2 for x in side if side[x]==c)>1:
            continue
        if sum(side[x]!=c for x in spoke.values())>(2 if len(spoke)==4 else 1):
            continue
        bad={labels[i] for i,v in spoke.items() if side[v]!=c}
        for x,y,w in edges:
            if H in (x,y):
                continue
            if side[x]!=c:
                x,y=y,x
            if len(inc[x])==len(inc[y])==2 and x not in bad and y not in spoke.values():
                return True
    return False



# Real Choi matrices. Store W multiplied by 4(D^2+1), Choi operators
# multiplied by 2. The trace-and-replace checks use exact fractions.
I=((1,0),(0,1))
Z=((1,0),(0,-1))
Xop=((0,1),(1,0))

def kron(*ops):
    out=[[1]]
    for op in ops:
        out=[[a*b for a in r for b in s] for r in out for s in op]
    return out

def lin(*terms):
    n=len(terms[0][1])
    return [[sum(k*A[i][j] for k,A in terms) for j in range(n)] for i in range(n)]

def psd(A):
    n=len(A)
    if any(A[i][j]!=A[j][i] for i in range(n) for j in range(n)):
        return False
    S=[list(map(F,r)) for r in A]
    for i in range(n):
        if S[i][i]<0:
            return False
        if not S[i][i]:
            if any(S[i][j] for j in range(i+1,n)):
                return False
        else:
            for j in range(i+1,n):
                if S[j][i]:
                    z=S[j][i]/S[i][i]
                    for k in range(i+1,n):
                        S[j][k]-=z*S[i][k]
    return True

def replace(A,bit):
    h=8>>bit
    return [[0 if (i^j)&h else F(A[i&~h][j&~h]+A[i|h][j|h],2)
             for j in range(16)] for i in range(16)]

def valid(W,scale):
    ao,bo=replace(W,1),replace(W,3)
    ab=replace(ao,3)
    return (sum(W[i][i] for i in range(16))==4*scale
            and replace(bo,2)==replace(ab,2)
            and replace(ao,0)==replace(ab,0)
            and W==lin((1,ao),(1,bo),(-1,ab))
            and psd(W))

def pm(D):
    return lin((D*D+1,kron(I,I,I,I)),(D*D-1,kron(I,Z,Z,I)),
               (2*D,kron(Z,I,Xop,Z)))

def swap(W):
    order=[4*(i%4)+i//4 for i in range(16)]
    return [[W[i][j] for j in order] for i in order]

def inst(axis,bits):
    return [kron(lin((1,I),((-1)**i,axis)),
                 ((1,0),(0,0)) if bit==0 else ((0,0),(0,1)))
            for i,bit in enumerate(bits)]

def instrument_ok(pair):
    S=lin(*[(1,M) for M in pair])
    return (all(psd(M) for M in pair) and
            all(sum(S[2*i+k][2*j+k] for k in (0,1))==2*(i==j)
                for i,j in product((0,1),repeat=2)))

def trace_product(A,B):
    return sum(v*B[j][i] for i,row in enumerate(A) for j,v in enumerate(row) if v)

@lru_cache(None)
def tables(D):
    W=pm(D)
    scale=4*(D*D+1)
    require(valid(W,scale) and valid(swap(W),scale),"process constraints")
    data={}
    for bits in product((0,1),repeat=2):
        for back in (False,True):
            M=inst(Z,bits)
            N=inst(Xop,(0,1)) if back else inst(Z,(0,0))
            require(instrument_ok(M) and instrument_ok(N),"instrument constraints")
            p={}
            for i,j in product((0,1),repeat=2):
                z=F(trace_product(W,kron(M[i],N[j])),4*scale)
                t=2*D*(-1)**i if back else (D*D-1)*(-1)**(bits[i]+j)
                require(z==F(D*D+1+t,scale) and z>=0,"Born rule")
                p[i,j]=z
            require(sum(p.values())==1,"normalization")
            data[bits,back]=p
    return data

# Independent behavioral checks. L[x,y][a][b] is a nonnegative loss.
def orders(L):
    Xs=sorted(set(x for x,y in L))
    result={}
    for x in Xs:
        keys=sorted(k for k in L if k[0]==x)
        totals=[sum(min(L[k][a]) for k in keys) for a in range(len(L[keys[0]]))]
        result[x]=totals
    return result

def flip_loss(L):
    return {(y,x):list(zip(*m)) for (x,y),m in L.items()}

def causal(L):
    return min(sum(min(v) for v in orders(T).values()) for T in (L,flip_loss(L)))

def algebraic(L):
    return sum(min(map(min,M)) for M in L.values())

def full(T,extraX=(),extraY=()):
    Xs=sorted(set(x for x,y,*_ in T)|set(extraX))
    Ys=sorted(set(y for x,y,*_ in T)|set(extraY))
    L={(x,y):[[0,0],[0,0]] for x in Xs for y in Ys}
    for x,y,h,r,k,s in T:
        L[x,y]=[[max(r*(a==h),s*(b==k)) for b in (0,1)] for a in (0,1)]
    return L

def saturators(L,bound):
    # Enumerate one baseline and single-row changes for each order.
    # Their affine span contains every deterministic minimizer.
    for rev,T in enumerate((L,flip_loss(L))):
        rows=orders(T)
        if sum(min(v) for v in rows.values())!=bound:
            continue
        def replies(k,a):
            row=T[k][a]
            return [b for b,v in enumerate(row) if v==min(row)]
        def pack(k,a,b):
            return (k[::-1],(b,a)) if rev else (k,(a,b))
        base={}
        for k in T:
            v=rows[k[0]]
            a=v.index(min(v))
            base.update([pack(k,a,replies(k,a)[0])])
        yield base
        for x,V in rows.items():
            ks=[k for k in T if k[0]==x]
            for a,cost in enumerate(V):
                if cost!=min(V):
                    continue
                opt=base.copy()
                for k in ks:
                    opt.update([pack(k,a,replies(k,a)[0])])
                yield opt
                for k in ks:
                    for b in replies(k,a)[1:]:
                        p=opt.copy()
                        p.update([pack(k,a,b)])
                        yield p

def facet(L,bound):
    if not algebraic(L)<bound==causal(L):
        return False
    coords=[(k,(a,b)) for k,M in L.items() for a,row in enumerate(M)
            for b in range(len(row)) if (a,b)!=(0,0)]
    def rows():
        for p in saturators(L,bound):
            require(sum(L[k][a][b] for k,(a,b) in p.items())==bound,"saturation")
            yield [1]+[int(p[k]==o) for k,o in coords]
    return rank(rows())==len(coords)

def score(L,recipe,D):
    u,v,ans,A,B=recipe
    raw=tables(D)
    value=F(0)
    for (x,y),M in L.items():
        out=A[x]
        bits=(out[0][1],out[-1][1])
        for (i,j),p in raw[bits,y==v].items():
            a=out[i%len(out)][0]
            b=ans if y==v else B[y][j]
            value+=p*M[a][b]
    return value

def verify_witness(L,recipe):
    u,v,ans,A,B=recipe
    require(all(len(z)==1+(x==u) for x,z in A.items()),"sender choices")
    require(all(len(set(z))==1 for z in orders(L).values()),"balanced rows")
    for (x,y),M in L.items():
        for a,i in A[x]:
            b=ans if y==v else B[y][i]
            require(M[a][b]==min(M[a]),"perfect bit condition")
    delta=min(L[u,v][A[u][1][0]])-min(L[u,v][A[u][0][0]])
    K=sum(max(map(max,M)) for M in L.values())
    D=K+1
    gap=causal(L)-score(L,recipe,D)
    require(delta>0 and gap>=F(D*delta-K,D*D+1)>0,"strict violation")
    return gap

def binary_check(T):
    if not choice(T):
        T=transpose(T)
    sol=choice(T)
    require(sol is not None,"no bit strategy")
    u,v,ans,A,B=sol
    h=next(h for x,y,h,r,b,s in T if x==u and y==v)
    if h==0:
        A[u].reverse()
    recipe=(u,v,ans,A,{y:(b,1-b) for y,b in B.items()})
    L=full(T)
    require(facet(L,causal(L)),"saturating dimension")
    return verify_witness(L,recipe)

def exceptional():
    stats=Counter()
    gaps=[]
    for sk in skeletons(10):
        for lab in attachments(sk[-1],sk[3]):
            T=blocks(sk,lab)
            if T is None or easy(sk,lab):
                continue
            stats[len(T),len(lab)]+=1
            gaps.append(binary_check(T))
    require(stats==Counter({(3,2):3,(4,4):5,(6,4):4,(8,3):13,(8,4):2})
            and min(gaps)==F(15,244),"exceptional records changed")
    print('Exceptional records (blocks, spokes), multiplicities:',sorted(stats.items()))
    print('Ranks and Born scores verified:',len(gaps),'minimum gap',min(gaps))


def orbit(T,m,n):
    Xs=sorted({z[0] for z in T})
    Ys=sorted({z[1] for z in T})
    if len(Xs)>m or len(Ys)>n:
        return
    for perm in permutations(range(m),len(Xs)):
        for other in permutations(range(n),len(Ys)):
            pos={(x,y):perm[i]*n+other[j] for i,x in enumerate(Xs)
                 for j,y in enumerate(Ys)}
            for fx in product((0,1),repeat=len(Xs)):
                f=dict(zip(Xs,fx))
                for fy in product((0,1),repeat=len(Ys)):
                    g=dict(zip(Ys,fy))
                    key=[0]*(m*n)
                    for x,y,h,r,k,s in T:
                        # Pack the two signed nonzero magnitudes in base 5.
                        key[pos[x,y]]=5*(2+r*(-1 if (h^f[x]) else 1))+2+s*(-1 if (k^g[y]) else 1)
                    # 12 encodes (0,0) and never occurs in a supported block.
                    yield bytes(key)

def labelled(m,n):
    seen=set()
    sizes=[]
    for sk in skeletons(m+n+1):
        for lab in attachments(sk[-1],sk[3]):
            T=blocks(sk,lab)
            if T is None:
                continue
            for U in (T,transpose(T)):
                first=next(orbit(U,m,n),None)
                if first is None or first in seen:
                    continue
                V=full(U)
                padded=full(U,range(-100,-100+m-len(orders(V))),
                            range(-100,-100+n-len(orders(flip_loss(V)))))
                require(facet(padded,causal(padded)),"labelled facet rank")
                binary_check(U)
                before=len(seen)
                seen.update(orbit(U,m,n))
                sizes.append(len(seen)-before)
    print('%d x %d binary:'%(m,n),len(seen),'nontrivial,',len(sizes),
          'orbits excluding party swap, orbit sizes',sorted(sizes))
    if (m,n)==(2,3):
        require(direct_23()==seen,"direct 2 x 3 comparison")
        print("Independent balanced block search agrees on the full 2 x 3 set")
    return len(seen)

def direct_23():
    """Cross-check the 2 x 3 count independently of graph shape generation.
    A local pattern of weighted bad answers must balance. Generate all such
    patterns, then test facet dimension using saturating strategies.
    """
    def patterns(k):
        return [r for r in product(range(-2,3),repeat=k) if sum(r)==0]
    def normalize(z):
        for i in z:
            if i:
                return i>0
        return True
    def total(z):
        return sum(max(v,0) for r in z for v in r)
    keys=set()
    for rows in product(filter(normalize,patterns(3)),repeat=2):
        s=total(rows)
        if s==0:
            continue
        for cols in product(filter(normalize,patterns(2)),repeat=3):
            if total(cols)!=s:
                continue
            pairs=[(rows[x][y],cols[y][x]) for x,y in product(range(2),range(3))]
            if all(a%2==b%2==0 for a,b in pairs):
                continue
            L={(x,y):[[max(0,(-1)**i*rows[x][y],(-1)**j*cols[y][x])
                       for j in (0,1)] for i in (0,1)]
               for x,y in product(range(2),range(3))}
            if not facet(L,s):
                continue
            for f in product((1,-1),repeat=2):
                for g in product((1,-1),repeat=3):
                    keys.add(bytes(5*(2+f[k//3]*a)+2+g[k%3]*b if a or b else 0
                                   for k,(a,b) in enumerate(pairs)))
    return keys



def two_settings(L):
    require(set(orders(L))=={0,1},"two settings")
    for v,ts in orders(flip_loss(L)).items():
        R=[list(map(min,L[x,v])) for x in (0,1)]
        if sum(max(z) for z in R)<=ts[0]:
            continue
        for b in range(len(ts)):
            C=[min(row[b] for row in L[x,v]) for x in (0,1)]
            if not all(C[x] in R[x] for x in (0,1)):
                continue
            u=next(x for x in (0,1) if max(R[x])>C[x])
            A={x:[(R[x].index(C[x]),x)] for x in (0,1)}
            A[u].append((R[u].index(max(R[u])),u))
            B={y:tuple(next(j for j,col in enumerate(zip(*L[x,y])) if min(col)==0)
                       for x in (0,1)) for y in orders(flip_loss(L)) if y!=v}
            return u,v,b,A,B
    raise AssertionError("pinned column not found")

def single_receiver(L,v):
    # L is oriented with the sole active profile at receiver setting v.
    xs=orders(L)
    ys=orders(flip_loss(L))
    (u,w)=next((x,y) for (x,y),M in L.items() if y!=v and max(map(min,M))>0)
    a0=next(j for j,col in enumerate(zip(*L[u,v])) if min(col)==0)
    def fails(x,a):
        M=L[x,v]
        return min(row[a] for row in M)>max(map(min,M))
    bad=[x for x in xs if fails(x,a0)]
    require(len(bad)<=1,"unmatched positive entry")
    a1=next(j for j,col in enumerate(zip(*L[bad[0],v])) if min(col)==0) if bad else a0
    A={}
    for x in xs:
        if x==u:
            z=list(map(min,L[u,w]))
            A[u]=[(z.index(0),0),(z.index(max(z)),0)]
        else:
            z=list(map(min,L[x,v]))
            A[x]=[(z.index(max(z)),int(fails(x,a0)))]
    return u,w,0,A,{y:(a0,a1) if y==v else (0,0) for y in ys if y!=w}

def cyclic(n,k):
    # Identity ordering in the cyclic construction, with a local saturator.
    return {(x,y):[[int((y-a)%n<k or (x-b)%n<k) for b in range(n)]
                    for a in range(n)] for x in range(n) for y in range(n)}

def local_cover(L,f,g):
    xs=orders(L)
    ys=orders(flip_loss(L))
    u,v=next((x,y) for (x,y),M in L.items() if max(map(min,M))>min(M[f[x]]))
    R=list(map(min,L[u,v]))
    A={x:[(f[x],0)] for x in xs}
    A[u].append((R.index(max(R)),1))
    B={y:(g[y],next(j for j,col in enumerate(zip(*L[u,y])) if min(col)==0))
       for y in ys if y!=v}
    return u,v,g[v],A,B

def examples():
    # A ternary setting at each party. Both profiles really have three values
    # as vectors indexed by remote settings.
    L={}
    for x,y in product(range(2),range(3)):
        C=([0,1,2] if x==0 else [2,1,0]) if y==0 else [x,1-x]
        L[x,y]=[[max(int(a!=y),b) for b in C] for a in range(3)]
    require(facet(L,4),"two-setting facet")
    print('Two settings (3,3 | 3,2,2), bound 4, gap',verify_witness(L,two_settings(L)))
    # The receiver has one active setting with three distinct profiles.
    T={(x,y):[[max(int(x==a) if y==0 else 0,int(x==0 and b==y))
               for a in range(3 if y==0 else 1)] for b in range(2 if x==0 else 1)]
       for x,y in product(range(3),range(2))}
    require(facet(T,1),"single receiver facet")
    print('One active receiver (2,1,1 | 3,1), bound 1, gap',
          verify_witness(T,single_receiver(T,0)))
    G=cyclic(3,1)
    f={x:(-x)%3 for x in range(3)}
    require(facet(G,3),"three-outcome cyclic facet")
    print('Cyclic n=3 k=1, bound 3, gap',verify_witness(G,local_cover(G,f,f)))
    n,k=101,50
    require((2*n**(3*n)*2**n)**2*(n-k)**(n*(n-k))<n**(n*(n-k)),"cover obstruction")
    print('Two-list obstruction: exact union bound < 1 at n=101, k=50')

def negative(name):
    G=cyclic(2,1)
    if name=='psd':
        W=lin((1,kron(I,I,I,I)),(1,kron(I,Z,Z,I)),(1,kron(Z,I,Xop,Z)))
        require(valid(W,4),"nonpositive process")
    elif name=='loop':
        W=lin((1,kron(I,I,I,I)),(1,kron(Z,Z,Z,Z)))
        require(psd(W),"control setup")
        require(valid(W,4),"forbidden two-output term")
    elif name=='choi':
        M=inst(Z,(0,1))
        require(instrument_ok([M[0],M[0]]),"non-normalized instrument")
    elif name=='bound':
        require(facet(G,3),"invalid causal bound")
    elif name=='rank':
        # Biased lazy game as loss with integer weights 2,9,9.
        L={(0,0):[[2,2],[2,0]],(0,1):[[0],[9]],(1,0):[[0,9]],(1,1):[[0]]}
        require(causal(L)==2 and algebraic(L)==0,"control setup")
        require(facet(L,2),"valid nonfacet")
    elif name=='message':
        u,v,ans,A,B=two_settings(G)
        A[u][1]=(A[u][1][0],1-u)
        verify_witness(G,(u,v,ans,A,B))
    elif name=='gap':
        recipe=two_settings(G)
        require(score(G,recipe,1)<causal(G),"no strict gap")
    else:
        raise ValueError("unknown control")

controls={'psd':'nonpositive process','loop':'forbidden two-output term',
          'choi':'non-normalized instrument','bound':'invalid causal bound',
          'rank':'valid nonfacet','message':'perfect bit condition','gap':'no strict gap'}

def main():
    if len(sys.argv)>1:
        if len(sys.argv)!=3 or sys.argv[1]!='--negative' or sys.argv[2] not in controls:
            raise SystemExit('Usage: python3 verify_all.py [--negative NAME]')
        negative(sys.argv[2])
        return
    exceptional()
    for m,n,expected in ((2,2,32),(2,3,600),(3,3,46932)):
        require(labelled(m,n)==expected,"unexpected labelled count")
    examples()
    for name,reason in controls.items():
        try:
            negative(name)
        except AssertionError as err:
            if str(err)!=reason:
                raise
            print('Rejected',name,'-',err)
        else:
            raise AssertionError("bad control accepted: "+name)
    print("PASS: exact finite checks for the partial result")

if __name__=='__main__':
    main()

