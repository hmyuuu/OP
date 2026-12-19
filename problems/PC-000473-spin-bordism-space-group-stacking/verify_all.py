#!/usr/bin/env python3
"""Exact verification for PC-473. No files or dependencies required."""
import os
for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'RAYON_NUM_THREADS'):
    os.environ[key] = '1'
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd
from collections import Counter, defaultdict

def check(test, msg):
    if not test:
        raise ValueError(msg)

# Hall generators in conventional cells, ignoring overall origin conjugations.
# Numbers 3-5 use unique axis c (B centering in 5).  R uses hexagonal axes.
HALL = {}
for start, words in [
 (1, 'P'),
 (3, 'P2 P2c B2'),
 (16, 'P2,2 P2c,2 P2,2ab P2ac,2ab C2c,2 C2,2 F2,2 I2,2 I2b,2c'),
 (75, 'P4 P4w P4c P4cw I4 I4bw'),
 (89, 'P4,2 P4ab,2ab P4w,2c P4abw,2nw P4c,2 P4n,2n P4cw,2c P4nw,2abw I4,2 I4bw,2bw'),
 (143, 'P3 P31 P32 R3'),
 (149, 'P3,2 P3,2" P31,2c P31,2" P32,2c P32,2" R3,2"'),
 (168, 'P6 P61 P65 P62 P64 P6c'),
 (177, 'P6,2 P61,2 P65,2 P62,2c P64,2c P6c,2c'),
 (195, 'P2,2,3 F2,2,3 I2,2,3 P2ac,2ab,3 I2b,2c,3'),
 (207, 'P4,2,3 P4n,2,3 F4,2,3 F4d,2,3 I4,2,3 P4acd,2ab,3 P4bd,2ab,3 I4bd,2c,3')]:
    HALL.update(enumerate(words.split(), start))

# Twenty additional Hall inputs. Improper operations are checked to act
# without fixed points on the torus. Use unique axis b in 7 and 9.
GLIDE = {7:'P-2yc',9:'C-2yc',27:'P2,-2c',29:'P2c,-2ac',30:'P2,-2bc',
         32:'P2,-2ab',33:'P2c,-2n',34:'P2,-2n',37:'C2,-2c',41:'A2,-2ac',
         43:'F2,-2d',45:'I2,-2c',103:'P4,-2c',104:'P4,-2n',
         106:'P4c,-2ab',110:'I4bw,-2c',158:'P3,-2"c',159:'P3,-2c',
         161:'R3,-2"c',184:'P6,-2c'}

XYZ = range(3)
I = ((1,0,0),(0,1,0),(0,0,1))
O = (0,0,0)
unit = 12
center = {'P':(), 'A':((0,6,6),), 'B':((6,0,6),), 'C':((6,6,0),), 'I':((6,6,6),),
          'F':((0,6,6),(6,0,6)), 'R':((8,4,4),)}
offset = dict(a=(6,0,0), b=(0,6,0), c=(0,0,6), n=(6,6,6),
              w=(0,0,3), d=(3,3,3))
rots = {'2':((-1,0,0),(0,-1,0),(0,0,1)),
        '3':((0,-1,0),(1,-1,0),(0,0,1)),
        '4':((0,-1,0),(1,0,0),(0,0,1)),
        '6':((1,-1,0),(1,0,0),(0,0,1))}
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def sub(x,y): return tuple(a-b for a,b in zip(x,y))
def mul(c,x): return tuple(c*a for a in x)
def mod(x): return tuple(a%unit for a in x)
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def mat(A,x): return tuple(dot(r,x) for r in A)
def mm(A,B): return tuple(tuple(dot(r,c) for c in zip(*B)) for r in A)
def act(g,x): return add(mat(g[0],x),g[1])
def cross(x,y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in XYZ)

def generators(word):
    gs = [(I,t) for t in center[word[0]]]
    if len(word)==1: return gs
    for i,s in enumerate(word[1:].split(',')):
        improper=s.startswith('-')
        s=s.lstrip('-')
        if 'y' in s:
            A=((-1,0,0),(0,1,0),(0,0,-1))
            s=s.replace('y','')
        elif i==0: A=rots[s[0]]
        elif i==2: A=(I[2],I[0],I[1])
        elif word[1] in '36':
            z=1 if '"' in s else -1
            A=((0,z,0),(z,0,0),(0,0,-1))
        else: A=((1,0,0),(0,-1,0),(0,0,-1))
        if improper: A=tuple(mul(-1,r) for r in A)
        t=O
        for c in s[1:].replace('"',''):
            t=add(t,(0,0,unit*int(c)//int(s[0])) if c.isdigit() else offset[c])
        gs.append((A,mod(t)))
    return gs

def group(gs):
    G=[(I,O)]
    ids={G[0]:0}
    rules=[]
    for g in G:
        for h in gs:
            t=act(g,h[1])
            k=mm(g[0],h[0]),mod(t)
            if k not in ids:
                ids[k]=len(G)
                G.append(k)
                check(len(G)<=96, 'bad group closure')
            rules.append((g,h,k,sub(t,k[1])))
    return G,ids,rules

def solve2(rows, rhs):
    """All solutions modulo unit of a rank two, three-row congruence."""
    for i,j in combinations(XYZ,2):
        a,b=rows[i]
        c,d=rows[j]
        det=a*d-b*c
        if det: break
    else: raise ValueError('rank')
    out=set()
    for u,v in product(range(abs(det)),repeat=2):
        r,s=rhs[i]+unit*u, rhs[j]+unit*v
        t=mod((Q(d*r-b*s,det), Q(a*s-c*r,det)))
        if mod(mat(rows,t))==mod(rhs): out.add(t)
    return out

def direction(v):
    g=gcd(*v)
    v=tuple(x//g for x in v)
    k=next(i for i in XYZ if abs(v[i])==1)
    return k,mul(v[k],v)

def line(x,v):
    k,v=direction(v)
    y=sub(x,mul(x[k],v))
    return (mod(y),v),sub(y,mod(y))

def det(A):
    return dot(A[0],cross(A[1],A[2]))

def fixed_lines(g):
    A,t=g
    if A==I: return []
    B=tuple(sub(x,y) for x,y in zip(I,A))
    if det(A)==-1:
        cols=list(zip(*B))
        v=next(r for r in cols if r!=O)
        check(all(cross(v,w)==O for w in cols),'expected reflection')
        k,v=direction(v)
        check(mod(sub(t,mul(t[k],v)))!=O,('improper stabilizer',g))
        return []
    v=next(cross(r,s) for r,s in combinations(B,2) if cross(r,s)!=O)
    k,v=direction(v)
    rows=[r[:k]+r[k+1:] for r in B]
    return [(x[:k]+(0,)+x[k:],v) for x in solve2(rows,t)]

def intersections(L,K):
    x,v=L
    y,w=K
    if v==w: return
    for a,b in solve2(list(zip(v,mul(-1,w))), sub(y,x)):
        p=add(x,mul(a,v))
        yield mod(p),sub(p,add(y,mul(b,w)))

def grid_check(G,axes,vertices):
    """Compare nonidentity stabilizer counts on the 24^3 torus grid."""
    N=24
    def scaled(p):
        q=mul(2,p)
        check(all(int(x)==x for x in q),'off-grid')
        return tuple(map(int,q))
    predicted=Counter()
    for (p,v),mult in axes.items():
        a=scaled(p)
        for k in range(N):
            predicted[tuple((x+k*y)%N for x,y in zip(a,v))]+=mult
    pts=Counter()
    # Test matrix congruences directly. Filter by the first nonzero row,
    # then test the other two. No nullspace or line solver in this count.
    for A,t in G:
        if A==I: continue
        rows=[(*sub(I[i],A[i]),2*t[i]) for i in XYZ]
        rows.sort(key=lambda r: r[:3]==O)
        (a,b,c,d),(e,f,g,h),(j,k,l,m)=rows
        for x in range(N):
            for y in range(N):
                u=a*x+b*y-d
                if c==0 and u%N: continue
                for z in range(N):
                    if ((u+c*z)%N==0 and (e*x+f*y+g*z-h)%N==0
                        and (j*x+k*y+l*z-m)%N==0):
                        pts[x,y,z]+=1
    check(predicted==pts,'grid fixed-point multiplicities')
    for p,star in vertices.items():
        check(pts[scaled(p)]==sum(axes[L] for L in star),'grid vertex')

def rank(rows):
    piv={}
    for r in rows:
        while r:
            i=r.bit_length()
            if i not in piv:
                piv[i]=r
                break
            r^=piv[i]
    return len(piv)

def mask(x):
    check(mod(x)==O,'nonintegral lattice translation')
    return sum(((v//unit)%2)<<i for i,v in enumerate(x))

# Identify noncyclic vertices by the orders of their incident, unoriented axes.
types = {(2,2,2):'D2',(2,2,2,3):'D3',(2,2,2,2,4):'D4',
         (2,2,2,2,2,2,6):'D6',(2,2,2,3,3,3,3):'T',
         (2,2,2,2,2,2,3,3,3,3,4,4,4):'O'}
def geometry(n,word):
    gs=generators(word)
    G,ids,rules=group(gs)
    order=1 if n==1 else 2 if n<=5 else 4 if n<=80 else 8 if n<=98 else (
        3 if n<=146 else 6 if n<=173 else 12 if n<=199 else 24)
    if n in GLIDE:
        order=2 if n<10 else 4 if n<100 else 8 if n<150 else 6 if n<180 else 12
    check(len(G)==order*(2**len(center[word[0]]) if word[0]!='R' else 3),
          ('point order',n,len(G)))
    check({det(A) for A,t in G}==({1,-1} if n in GLIDE else {1}), 'orientation')
    axes=Counter(L for g in G for L in fixed_lines(g))
    labels={L:k+1 for L,k in axes.items()}
    check(set(labels.values())<={2,3,4,6},'axis order')
    vertices=defaultdict(set)
    joins=[]
    for L,K in combinations(axes,2):
        for p,t in intersections(L,K):
            vertices[p].update((L,K))
            joins.append((L,K,t))
    grid_check(G,axes,vertices)
    kind={p:types[tuple(sorted(labels[L] for L in star))] for p,star in vertices.items()}
    counts=Counter()
    left=set(vertices)
    while left:
        p=min(left)
        orbit={mod(act(g,p)) for g in G}
        check(orbit<=left and all(kind[q]==kind[p] for q in orbit),'vertex orbit')
        check(len(orbit)*(1+sum(axes[L] for L in vertices[p]))==len(G),'stabilizer')
        counts[kind[p]]+=1
        left-=orbit
    nvars=3+len(G)
    def bit(g): return 1<<(3+ids[g])
    equations=[bit((I,O))]+[bit(g)^bit(h)^bit(k)^mask(t) for g,h,k,t in rules]
    for A,t in gs:
        for j in XYZ: equations.append(mask(mul(unit,sub(mat(A,I[j]),I[j]))))
    flipped_meridians=[]
    def components(prime):
        lines=[L for L in axes if labels[L]%prime==0]
        adj={L:set() for L in lines}
        var={L:1<<(nvars+i) for i,L in enumerate(lines)}
        eq=list(equations)
        for L in lines:
            x,v=L
            eq.append(mask(mul(unit,v)))
            for g in gs:
                K,t=line(act(g,x),mat(g[0],v))
                check(labels[K]==labels[L],'axis action')
                adj[L].add(K)
                adj[K].add(L)
                eq.append(var[L]^var[K]^bit(g)^mask(t))
        for L,K,t in joins:
            if L in var and K in var:
                adj[L].add(K)
                adj[K].add(L)
                eq.append(var[L]^var[K]^mask(t))
        unseen=set(lines)
        result=Counter()
        while unseen:
            visit=[unseen.pop()]
            for L in visit:
                fresh=adj[L]&unseen
                visit.extend(fresh)
                unseen-=fresh
            block=set(visit)
            nodes={kind[p] for p,star in vertices.items() if star&block}
            if n in GLIDE:
                check(not nodes,'unexpected intersection')
                x,v=visit[0]
                flip=any(det(g[0])<0 and line(act(g,x),mat(g[0],v))[0]==visit[0]
                         for g in G)
                if flip:
                    if prime==2 and labels[L]!=4:
                        # restriction of an arbitrary character to this meridian
                        g=next(g for g in G if visit[0] in fixed_lines(g)
                               and mm(g[0],g[0])==I)
                        flipped_meridians.append(bit(g)^mask(sub(act(g,x),x)))
                    result['flip4' if prime==2 and labels[L]==4 else 'flip']+=1
                    continue
            if prime==2:
                heavy=nodes-{'D3'}
                result['N' if heavy else ('Q' if labels[L]==4 else 'R')]+=1
                if not heavy: check(len({labels[K] for K in block})==1,'circle type')
            else:
                result['end' if nodes-{'T'} else 'loop']+=1
        b=nvars+len(lines)-rank(eq)-sum(result.values())
        check(b>=0,'character dimension')
        return result,b
    even,b=components(2)
    three,_=components(3)
    h=2*sum(counts[x] for x in ('D2','D4','D6'))+counts['O']
    free=sum(det(A)*A[i][i] for A,t in G for i in XYZ)
    check(free%len(G)==0,'invariant rank')
    if n in GLIDE:
        # The relations among meridian forms are W-perp. Take its orthogonal.
        f=len(flipped_meridians)
        ann=[]
        for j in range(1<<f):
            form=0
            for i,x in enumerate(flipped_meridians):
                if (j>>i)&1: form^=x
            if rank(equations+[form])==rank(equations): ann.append(j)
        W=tuple(k for k in range(1<<f) if all(bin(k&j).count('1')%2==0 for j in ann))
        check(len(W)*len(ann)==1<<f,'meridian duality')
        return (free//len(G),b,even['R'],even['Q'],even['flip'],even['flip4'],
                three['loop'],three['flip'],W)
    return (free//len(G),b,even['R'],even['Q'],even['N'],h,three['loop'])


# Manually tabulated targets for the grouped result in proof.md.
# z,a,d,e,t denote multiplicities for Z,C2,C4,C8,C3.
TARGETS = [
 ('1',              (3,4,0,0,0)),
 ('3',              (1,0,1,3,0)),
 ('4',              (1,4,0,0,0)),
 ('5',              (1,1,1,1,0)),
 ('16',             (0,16,0,0,0)),
 ('17',             (0,0,1,3,0)),
 ('18 20',          (0,1,1,1,0)),
 ('19',             (0,3,0,0,0)),
 ('21',             (0,8,0,1,0)),
 ('22',             (0,9,0,0,0)),
 ('23 97 177 180 181',(0,8,0,0,0)),
 ('24 91 95',       (0,0,1,2,0)),
 ('75',             (1,1,0,3,0)),
 ('76 78',          (1,3,0,0,0)),
 ('77',             (1,0,1,2,0)),
 ('79',             (1,0,0,2,0)),
 ('80',             (1,1,1,0,0)),
 ('89 93',          (0,12,0,0,0)),
 ('90',             (0,5,0,1,0)),
 ('92 96',          (0,1,1,0,0)),
 ('94 98',          (0,4,0,1,0)),
 ('143',            (1,2,0,0,3)),
 ('144 145 169 170',(1,2,0,0,0)),
 ('146',            (1,2,0,0,1)),
 ('149 151 152 153 154 155 178 179 182',(0,0,1,1,0)),
 ('150',            (0,0,1,1,1)),
 ('168',            (1,0,1,1,2)),
 ('171 172',        (1,0,1,1,0)),
 ('173',            (1,2,0,0,2)),
 ('195',            (0,4,0,0,1)),
 ('196',            (0,1,0,0,1)),
 ('197',            (0,2,0,0,1)),
 ('198',            (0,1,0,0,1)),
 ('199',            (0,0,1,0,1)),
 ('207 208',        (0,6,0,0,0)),
 ('209 214',        (0,4,0,0,0)),
 ('210',            (0,0,0,1,0)),
 ('211',            (0,5,0,0,0)),
 ('212 213',        (0,0,1,0,0)),
]

def verify_target(data,target):
    z,b,r,q,n,h,t=data
    # R: one mod 8 coordinate. Q: mod 8 and a separate KC bit.
    # N: one KC bit. The total KC parity is even.
    moduli=[8]*(r+q)+[2]*(q+n)
    sizes=Counter()
    layers=Counter()
    for x in product(*(range(m) for m in moduli)):
        kc=tuple(a%2 for a in x[:r])+x[r+q:]
        if sum(kc)%2: continue
        cf=tuple((a//2)%2 for a in x[:r])+tuple(a%2 for a in x[r:r+q])
        layers['all']+=1
        if not any(kc):
            layers['cf+b']+=1
            if not any(cf): layers['b']+=1
        for k in (1,2,4,8):
            if all((k*a)%m==0 for a,m in zip(x,moduli)): sizes[k]+=1
    check(layers['b']==2**r*4**q and layers['cf+b']==layers['b']*2**(r+q)
          and layers['all']==layers['cf+b']*2**max(0,r+q+n-1), 'layer orders')
    extra=b+h+int(not moduli)
    free,c2,c4,c8,c3=target
    check((free,c3)==(z,t),'free or 3-primary discrepancy')
    for k in (1,2,4,8):
        have=sizes[k]*gcd(k,2)**extra
        want=gcd(k,2)**c2*gcd(k,4)**c4*gcd(k,8)**c8
        check(have==want, f'{k}-torsion count {have} != {want}')
    return (b+max(0,r+q+n-1), r+q+int(not moduli), h+r,q,t)

def describe(mult):
    return ' x '.join(s+(f'^{i}' if i>1 else '') for s,i in
                      zip(('Z','C2','C4','C8','C3'),mult) if i) or '0'

def inversion_check():
    # Relative RP powers, dimensions 2,3,4,6. Check the first killing
    # differentials as well as the integral degree of the attaching map.
    from math import comb
    def sq(i,j): return comb(j,i)%2
    def boundary(j): return 1+(-1)**j
    def survivors(k):
        # d2 = Sq2 rho, Sq2. d3 = beta Sq2 out of CF.
        first=0 if k>2 else (int(sq(2,2)==0) if k<2 else boundary(2))
        kc=int(k<=3 and not sq(2,3))
        cf=int(k<=4 and not (k<=2 and sq(2,2)) and not (sq(2,4)*sq(1,6)))
        bos=int(not (k<=3 and sq(2,3)*sq(1,5)))
        return first,kc,cf,bos
    rows=[survivors(k) for k in range(1,5)]
    check(rows==[(0,0,0,0),(2,0,0,0),(0,0,1,0),(0,0,1,1)],'RP calculation')
    check(sq(2,4)==0 and boundary(4)==2,'last carry or incidence')
    check(sum(comb(3,i)*(rows[i][2]+rows[i][3]) for i in range(4))==5,
          'inversion torsion count')
    print('  2  P-1  RP relative checks passed; Z^3 x C2^5')


GLIDE_TARGETS = {
    7:(1,5,0,0,0), 9:(1,4,0,0,0), 27:(0,5,0,0,0), 29:(0,5,0,0,0),
    30:(0,2,1,1,0), 32:(0,2,1,1,0), 33:(0,4,0,0,0), 34:(0,2,1,1,0),
    37:(0,3,0,1,0), 41:(0,3,1,0,0), 43:(0,2,1,0,0), 45:(0,4,0,0,0),
    103:(0,5,0,0,0), 104:(0,1,1,1,0), 106:(0,2,0,1,0), 110:(0,3,0,0,0),
    158:(0,3,0,0,0), 159:(0,3,0,0,1), 161:(0,3,0,0,0), 184:(0,3,0,0,0)
}

def glide_check():
    check(set(GLIDE)==set(GLIDE_TARGETS) and len(GLIDE)==20,'glide coverage')
    print('Glide cases. Chiral layer contains an additional C2 in every row.')
    print('No.   z b r q f g t o  W masks  | KC CF B2 B4 B3 | group')
    for i,w in GLIDE.items():
        z,b,r,q,f,g,t,o,W=geometry(i,w)
        check(W==tuple(j for j in range(1<<f)
                       if i==103 or bin(j).count('1')%2==0),'unexpected W')
        # coordinates x,y,a,u,v,d as in the filtered quotient
        mods=[8]*(r+q)+[4]*f+[2]*(q+2*g)
        off=r+q+f
        sizes=Counter()
        layers=Counter()
        for X in product(*(range(m) for m in mods)):
            x,y=X[:r],X[r:r+q]
            a=X[r+q:off]
            bits=X[off:]
            kc=x+a+bits[:q+g]
            if sum(kc)%2: continue
            def halfmask(k):
                return sum(((k*d//2)%2)<<l for l,d in enumerate(a))
            layers['all']+=1
            if not any(d%2 for d in kc):
                layers['cf+b']+=1
                if (not any(d%4 for d in x) and not any(d%2 for d in y)
                    and not any(bits[q+g:]) and halfmask(1) in W):
                    layers['b']+=1
            for k in (1,2,4,8):
                if (all(k*d%8==0 for d in x+y) and all(k*d%2==0 for d in a+bits)
                    and halfmask(k) in W):
                    sizes[k]+=1
        c=r+q+f+g
        residual=f-(len(W).bit_length()-1)
        check(layers['b']==len(W)*2**(r+2*q) and
              layers['cf+b']==layers['b']*2**(r+q+g+residual) and
              layers['all']==layers['cf+b']*2**max(0,c-1),'glide layers')
        extra=1+b+int(c==0)
        target=GLIDE_TARGETS[i]
        free,c2,c4,c8,c3=target
        check((free,c3)==(z,t),'glide free or odd')
        for k in (1,2,4,8):
            have=sizes[k]*gcd(k,2)**extra
            want=len(W)*gcd(k,2)**c2*gcd(k,4)**c4*gcd(k,8)**c8
            check(have==want, ('glide count',i,k,have,want))
        graded=b+max(0,c-1),r+q+g+residual+int(c==0),r,q,t
        print(f'{i:3}  ',*map(str,(z,b,r,q,f,g,t,o)),','.join(map(str,W)),
              ' | ',*(f'{v:2}' for v in graded),' |',describe(target))
    print('20/20 glide rows passed.')

def main():
    exp={}
    for ids,target in TARGETS:
        for n in map(int,ids.split()):
            check(n not in exp,'duplicate target')
            exp[n]=target
    check(set(exp)==set(HALL) and len(exp)==65,'coverage')
    print('No.   z b r q n h t   |  KC CF B2 B4 B3   |  group')
    data={}
    for i,w in HALL.items():
        data[i]=geometry(i,w)
        layers=verify_target(data[i],exp[i])
        print(f'{i:3}  ',*(f'{v:2}' for v in data[i]),'  | ',
              *(f'{v:2}' for v in layers),'    | ',describe(exp[i]))
    check(data[210]==(0,0,1,0,1,0,0), 'F4132 geometry')
    print('65/65 orientation-preserving rows passed.')
    inversion_check()
    glide_check()
    # Same layer size and total order as SG 210. Must be rejected.
    try:
        verify_target(data[210], (0,3,0,0,0))
    except ValueError as err:
        check(str(err)=='2-torsion count 2 != 8','unexpected control failure')
        print('Negative control rejected SG 210 = C2^3:',err)
    else:
        raise ValueError('false group passed')
    print('85/85 affine actions passed fixed-point counts on the 24^3 grid.')
    print('PASS (affine geometry and finite arithmetic, conditional on proof lemmas)')

if __name__=='__main__':
    main()
