"""Exact, offline genus-two vertex superalgebra calculation. Python stdlib only."""
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import comb, factorial, gcd, lcm
from fractions import Fraction as F

def check(ok, message):
    if not ok:
        raise AssertionError(message)

def add(v, w, a=1):
    if a:
        for k,b in w.items():
            c = v.get(k,0)+a*b
            if c:
                v[k]=c
            else:
                v.pop(k,None)
    return v

def linear(*terms):
    v={}
    for a,w in terms:
        add(v,w,a)
    return v

def integral(v):
    d=lcm(*(a.denominator for a in v.values()))
    if d==1:
        return {k:int(a) for k,a in v.items()}
    return {k:a.numerator*(d//a.denominator) for k,a in v.items()}

def primitive(v):
    if not v:
        return v
    g=gcd(*v.values())
    return v if g==1 else {k:a//g for k,a in v.items()}

class Rows:
    """Sparse rational row space. Clear denominators, then use integer operations."""
    def __init__(self):
        self.base={}
    def reduce(self, v):
        v=integral(v)
        while v:
            i=max(v)
            u=self.base.get(i)
            if u is None:
                break
            a,b=v[i],u[i]
            g=gcd(a,b)
            if b!=g:
                v={k:x*(b//g) for k,x in v.items()}
            add(v,u,-a//g)
            if abs(b)>1:
                v=primitive(v)
        return v
    def insert(self,v):
        w=self.reduce(v)
        if w:
            self.base[max(w)]=primitive(w)
        return bool(w)

# Oscillator labels 6n+i encode mode -n. 0=d, 1=Z, 2..5=eta_1..eta_4.
def osc(i,n=1):
    return n*6+i

def odd(i):
    return i%6>=2

@lru_cache(maxsize=100000)
def merge(a,b):
    sign=1
    for i in a:
        if odd(i):
            if i in b:
                return 0,()
            if sum(j<i and odd(j) for j in b)%2:
                sign=-sign
    return sign,tuple(sorted(a+b))

def times(v,w):
    out={}
    for i,a in v.items():
        for j,b in w.items():
            s,k=merge(i,j)
            if s:
                out[k]=out.get(k,0)+s*a*b
    return {k:a for k,a in out.items() if a}

one={():1}
def mono(*xs):
    v=one
    for x in xs:
        v=times(v,{(x,):1})
    return v

@lru_cache(None)
def expterm(q,k):
    # Coefficient of u^k in the creation part of E_q(u).
    if k==0:
        return one
    v={}
    if q:
        for n in range(1,k+1):
            add(v,times({(6*n,):1,(6*n+1,):-1},expterm(q,k-n)),F(q,2*k))
    return v

@lru_cache(maxsize=30000)
def creation(a,q,k):
    if k<0:
        return {}
    if not a:
        return expterm(q,k)
    i,r=a[0]%6,a[0]//6
    v={}
    for j in range(k+1):
        w=creation(a[1:],q,k-j)
        if w:
            add(v,times({(osc(i,r+j),):1},w),comb(r+j-1,r-1))
    return v

def annihilate(a,b,h):
    # Branch on each current in reverse order. Yield remaining creators,
    # remaining target, total pole order, and coefficient.
    if not a:
        yield (),b,0,1
        return
    i,r=a[-1]%6,a[-1]//6
    for rest,c,k,x in annihilate(a[:-1],b,h):
        # The retained creator crosses exactly the earlier odd annihilators.
        if i>=2 and (sum(map(odd,b))-sum(map(odd,c)))%2:
            x=-x
        yield rest+(a[-1],),c,k,x
    sign=(-1)**(r-1)
    if i<2 and h:
        for rest,c,k,x in annihilate(a[:-1],b,h):
            yield rest,c,k+r,sign*h*x
    partner=(0,1,4,5,2,3)[i]
    metric=(2,-2,1,1,-1,-1)[i]
    for j,y in enumerate(b):
        if y%6==partner:
            n=y//6
            mult=sign*metric*n*comb(n+r-1,r-1)
            for rest,c,k,x in annihilate(a[:-1],b[:j]+b[j+1:],h):
                yield rest,c,k+n+r,mult*x
        if i>=2 and odd(y):
            sign=-sign

@lru_cache(maxsize=25000)
def shift(b,q):
    if not b or q==0:
        return ((b,0,1),)
    v=[]
    for c,k,x in shift(b[1:],q):
        v.append(((b[0],)+c,k,x))
        if b[0]%6<2:
            v.append((c,k+b[0]//6,-q*x))
    return tuple(v)

def mode(v,q,m,w,h):
    # v in charge q, w in charge h. Extract u^(-1-m) of Y(v,u) w.
    buckets={}
    for a,x in v.items():
        for b,y in w.items():
            for rest,c,k,z in annihilate(a,b,h):
                for f,l,t in shift(c,q):
                    j=k+l-1-m
                    if j>=0:
                        col=buckets.setdefault((rest,j),{})
                        col[f]=col.get(f,0)+x*y*z*t
    out={}
    for (rest,j),col in buckets.items():
        add(out,times(creation(rest,q,j),col))
    return out

def setup():
    states={}
    info={}
    def register(g,wt,q,v):
        weights=set()
        for a in v:
            cnt=[sum(x%6==j for x in a) for j in range(2,6)]
            weights.add((q+sum(x//6 for x in a),q,cnt[0]-cnt[2],cnt[1]-cnt[3]))
        check(len(weights)==1 and next(iter(weights))[:2]==(wt,q), 'grading '+g)
        states[g]=v
        info[g]=weights.pop()
    d,z=6,7
    e=(0,8,9,10,11)
    tau={(8,10):-1,(9,11):-1}
    register('z',1,0,mono(z))
    register('t',2,0,linear((1,tau),(F(1,4),mono(d,d)),(-F(1,4),mono(z,z)),(-1,mono(d+6))))
    register('x',2,2,one)
    for i in '1234':
        register('p'+i,2,1,mono(e[int(i)]))
    def omega(i,j):
        a,b=e[i],e[j]
        return linear((1,mono(d,a,b)),(-1,mono(a+6,b)),(-1,mono(a,b+6)))
    for i,j in ((1,2),(1,4),(2,3),(3,4)):
        register('w'+str(i)+str(j),3,0,omega(i,j))
    register('w0',3,0,linear((1,omega(1,3)),(-1,omega(2,4))))
    for i in '1234':
        a=e[int(i)]
        register('q'+i,2,-1,linear((1,mono(d,d,a)),(-1,mono(d+6,a)),
                          (-2,times(mono(a),tau)),(-2,mono(d,a+6)),(2,mono(a+12))))
    register('y',2,-2,mode(states['q1'],-1,1,states['q3'],-1))
    return states,info

S,I=setup()
G=tuple(S)
def parity(g):
    return g[0] in 'pq'
def plus(a,b):
    return tuple(i+j for i,j in zip(a,b))

@lru_cache(None)
def words(n,first=0,der=0):
    # Sorted strong words. Each factor is (generator, derivative count).
    if n==0:
        return (((),(0,0,0,0)),)
    out=[]
    for i in range(first,len(G)):
        g=G[i]
        wt,q,a,b=I[g]
        for k in range(der if i==first else 0,n-wt+1):
            for tail,deg in words(n-wt-k,i,k+parity(g)):
                out.append((((g,k),)+tail,(n,q+deg[1],a+deg[2],b+deg[3])))
    return tuple(out)

@lru_cache(maxsize=6000)
def vector(word):
    if not word:
        return one
    (g,k),tail=word[0],word[1:]
    return mode(S[g],I[g][1],-1-k,vector(tail),sum(I[u][1] for u,j in tail))

def closure():
    basis={}
    for n in range(6):
        for word,deg in words(n):
            basis.setdefault(deg,Rows()).insert(vector(word))
    num=0
    for a,b in product(G,repeat=2):
        n,q,i,j=plus(I[a],I[b])
        # Ambient energy is unbounded below. In charge q its minimum is q.
        for m in range(n-q):
            v=mode(S[a],I[a][1],m,S[b],I[b][1])
            if v:
                deg=n-1-m,q,i,j
                check(deg in basis and not basis[deg].reduce(v),f'closure {a} {b} {m} {deg}')
            num+=1
    print('Singular products checked:',num)

# A small syntax for right-nested products with derivatives.
@lru_cache(None)
def val(expr):
    factors=expr.split()
    w=one
    h=0
    for a in reversed(factors):
        k=a.count("'")
        g=a.strip("'")
        w=mode(S[g],I[g][1],-1-k,w,h)
        if k>=2:
            w=linear((factorial(k),w))
        h+=I[g][1]
    return w

def expr(*args):
    return linear(*[(a,val(s)) for a,s in args])

def nulls():
    r4=expr((1,"x y"),(-1,"z z z z"),(4,"p1 q3"),(4,"p2 q4"),
            (-4,"t t"),(6,"t''"),(8,"z z t"),(-12,"z' t"),
            (-12,"z t'"),(12,"z z z'"),(-9,"z' z'"),(-14,"z z''"),
            (5,"z'''"))
    r5=expr((1,"z z z t"),(3,"z z' z'"),(-2,"z t t"),(-1,"z z' t"),
            (-1,"z z t'"),(1,"z p1 q3"),(1,"z p2 q4"),(1,"q1' p3"),
            (1,"q2' p4"),(-1,"p1' q3"),(-1,"p2' q4"),(1,"z t''"),
            (-1,"z' t'"),(-F(5,6),"z z'''"),(-4,"z' z''"),(F(1,4),"x y'"),
            (-F(1,4),"x' y"),(F(1,3),"t'''"),(F(1,4),"z''''"))
    check(not r4 and not r5, 'low nulls B.4 and B.10')
    print('Null identities B.4 and B.10: exact zero in Fock space')

def singular_table():
    # Check arXiv:2009.11629 (4.21)-(4.36) after changing basis.
    # Output vectors ordered from simple to higher pole.
    seen=set()
    def test(a,b,*coeffs):
        i,j=I[a][1],I[b][1]
        n=I[a][0]+I[b][0]
        n=max(n,n-i-j)
        check(len(coeffs)<=n,'pole order')
        for k in range(n):
            v=mode(S[a],i,k,S[b],j)
            expected=coeffs[k] if k<len(coeffs) else {}
            check(v==expected,f'singular table {a} {b} pole {k+1}')
        seen.add(frozenset([a,b]))
    def scale(c,v):
        return linear((c,v))
    def matrix(i,j):
        return { (1,1):(-2,'w0'), (2,2):(2,'w0'),
                 (1,2):(-4,'w14'), (2,1):(-4,'w23') }[i,j]
    def eps(i,j):
        return j-i  # lower indices
    test('t','t',val("t'"),scale(2,S['t']),{},scale(-13,one))
    test('z','z',{},scale(-2,one))
    for g in G:
        if g!='t':
            test('t',g,val(g+"'"),scale(I[g][0],S[g]))
        if g not in ('z','t'):
            test('z',g,scale(I[g][1],S[g]))
    test('x','y',expr((-20,"z''"),(-8,"z z z"),(32,"z z'"),(-8,"t'"),(16,"t z")),
         expr((-16,"t"),(-36,"z'"),(32,"z z")),scale(-72,S['z']),scale(72,one))
    for r,u,f,b in [(1,'x','p','q'),(-1,'y','q','p')]:
        test(u,u)
        for i in range(1,5):
            g=f+str(i)
            test(u,g)
            test(u,b+str(i),scale(-4*r,val(g+' z')),scale(6,S[g]))
            for j in range(1,5):
                s=int(j==i+2)-int(i==j+2)
                test(g,f+str(j),scale(F(s,2),val(u+"'")),scale(s,S[u]))
        for i,j in product((1,2),repeat=2):
            c,w=matrix(i,j)
            d=int(i==j)
            test(f+str(i),b+str(j+2),
                 expr((d,"z z'"),(-d,"t'"),(d*r,"t z"),(-F(3*d*r,2),"z''"),(F(r*c,2),w)),
                 expr((d,"z z"),(-2*d,"t"),(-3*r*d,"z'")),
                 scale(-6*r*d,S['z']),scale(12*d,one))
            if r==1:
                test('p'+str(i),'q'+str(j),scale(-2*eps(i,j),S['w12']))
                test('p'+str(i+2),'q'+str(j+2),scale(-2*eps(i,j),S['w34']))
        # (4.31)-(4.32). X_KN=-2w12, bar X_KN=2w34.
        test(u,'w12',expr((-r,f+'1 '+f+'2'),(r,f+'2 '+f+'1')))
        test(u,'w34',expr((-r,f+'3 '+f+'4'),(r,f+'4 '+f+'3')))
        for i,j in product((1,2),repeat=2):
            c,w=matrix(i,j)
            raw=expr((2,f+str(i)+' '+f+str(j+2)),(-int(i==j),f+'1 '+f+'3'),
                     (-int(i==j),f+'2 '+f+'4'))
            test(u,w,scale(F(4*r,c),raw))
        # (4.33)-(4.36). Each row of the action is a multiple of one triple.
        def act(w,g,h,s):
            test(w,g,expr((2*s,'z '+h+"'"),(2*r*s,h+"''"),(-2*r*s,'t '+h)),
                 expr((2*s,'z '+h),(4*r*s,h+"'")),scale(6*r*s,S[h]))
        for k in (1,2):
            a1,a2=f+str(k),f+str(k+2)
            test('w12',a1)
            test('w34',a2)
            act('w12',a2,f+str(3-k),F(-eps(k,3-k),2))
            act('w34',a1,f+str(5-k),F(eps(k,3-k),2))
            for i,j in product((1,2),repeat=2):
                c,w=matrix(i,j)
                act(w,a1,f+str(i if k==j else k),F(2*(k==j)-(i==j),c))
                act(w,a2,f+str(2+(j if k==i else k)),F(2*(k==i)-(i==j),c))
    want={frozenset([a,b]) for a,b in product(G,repeat=2)
          if not (a.startswith('w') and b.startswith('w'))}
    check(want==seen,'incomplete table')
    print('Matched (4.21)-(4.36) including regular pairs:',len(seen),'unordered pairs')


# Polynomials for the C2 identities, using tuples in generator order.
def mon(*factors):
    s=1
    for j,g in enumerate(factors):
        if parity(g):
            if g in factors[:j]:
                return {}
            if sum(parity(u) and G.index(u)>G.index(g) for u in factors[:j])%2:
                s=-s
    return {tuple(sorted(factors,key=G.index)):s}

def prod(*args):
    v=one
    for a in args:
        w={}
        for m,x in v.items():
            for n,y in a.items():
                add(w,mon(*(m+n)),x*y)
        v=w
    return v

def lift(poly):
    return linear(*[(c,vector(tuple((g,0) for g in word))) for word,c in poly.items()])

def degree(word):
    deg=(0,0,0,0)
    for g in word:
        deg=plus(deg,I[g])
    return deg

@lru_cache(None)
def derivs(deg):
    r=Rows()
    for w,d in words(deg[0]):
        if d==deg and any(k for g,k in w):
            r.insert(vector(w))
    return r

def vanishes(poly):
    if not poly:
        return True
    degs=set(map(degree,poly))
    check(len(degs)==1,'inhomogeneous relation')
    return not derivs(degs.pop()).reduce(lift(poly))

Z,T,X,Y=map(mon,('z','t','x','y'))
B=linear((-1,mon('p1','q3')),(-1,mon('p2','q4')))
D=linear((1,B),(-1,mon('z','z','t')),(2,mon('t','t')))
T3=mon('t','t','t')
XY=linear((1,mon('x','y')),(-1,mon('z','z','z','z')),
          (4,mon('z','z','t')),(4,mon('t','t')),(-4,D))
U=linear((1,mon('z','z')),(-2,T))
A=('12','14','23','34','0')
def alpha(label,f):
    if label=='0':
        return linear((1,mon(f+'1',f+'3')),(-1,mon(f+'2',f+'4')))
    return mon(f+label[0],f+label[1])

def theta_constants():
    # Use the exterior subalgebra on the four p symbols for this step alone.
    tau=linear((-1,mon('p1','p3')),(-1,mon('p2','p4')))
    cubic={i:prod(tau,mon('p'+i)) for i in '1234'}
    top=prod(tau,tau)
    def ratio(v,basis):
        if not v:
            return {}
        for k,w in basis.items():
            a=next(iter(w))
            s=F(v.get(a,0),w[a])
            if not linear((1,v),(-s,w)):
                return {k:s}
        raise AssertionError('exterior coefficients')
    c={(a,i):ratio(prod(alpha(a,'p'),mon('p'+i)),cubic)
       for a,i in product(A,'1234')}
    k={(a,b):ratio(prod(alpha(a,'p'),alpha(b,'p')),{0:top}).get(0,0)
       for a,b in combinations_with_replacement(A,2)}
    return tau,c,k

def relations():
    _,c,k=theta_constants()
    yield XY
    yield prod(Z,D)
    yield linear((3,prod(T,D)),(-4,T3))
    for i,j in product('1234',repeat=2):
        sign=1 if i<j else -1
        pair=''.join(sorted(i+j))
        trace=sign if pair in ('13','24') else 0
        w={}
        if pair in A:
            w=mon('w'+pair)
        if trace:
            w=linear((F(1 if pair=='13' else -1,2),mon('w0')))
        yield linear((1,mon('p'+i,'q'+j)),(-sign,prod(Z,w)),(F(trace,2),B))
    for f,g,u in [('p','q',X),('q','p',Y)]:
        yield linear((1,prod(u,T)),(1,mon(f+'1',f+'3')),(1,mon(f+'2',f+'4')))
        for i in '1234':
            yield linear((1,prod(u,mon(g+i))),(-1,prod(U,mon(f+i))))
            yield mon('t','t',f+i)
        for a in A:
            yield linear((1,prod(u,mon('w'+a))),(-1,prod(Z,alpha(a,f))))
            yield prod(T,alpha(a,f))
            for i in '1234':
                yield linear((1,mon('w'+a,f+i)),
                             *((-s,mon('z','t',f+j)) for j,s in c[a,i].items()))
    for a in A:
        yield mon('t','w'+a)
    for (a,b),s in k.items():
        yield linear((1,mon('w'+a,'w'+b)),(-s,mon('z','z','t','t')))

def check_relations():
    counts={}
    for p in relations():
        check(vanishes(p),'failed C2 relation '+str(p))
        n=degree(next(iter(p)))[0]
        counts[n]=counts.get(n,0)+1
    print('C2 identities by weight:',sorted(counts.items()))

@lru_cache(None)
def direct_c2(n):
    rows=Rows()
    count=0
    for k in range(1,n):
        for a,(_,q,i,j) in words(k):
            for b,(_,r,f,g) in words(n-k-1):
                if (q+r,i+f,j+g)==(0,0,0):
                    rows.insert(mode(vector(a),q,-2,vector(b),r))
                    count+=1
    return rows,count

def lower_bound():
    # All charge-zero and Cartan-weight-zero u_(-2)v, including b=vacuum.
    for n,p,N,r in [(4,D,12,8),(6,T3,146,49)]:
        rows,count=direct_c2(n)
        check((count,len(rows.base))==(N,r),'C2 direct rank')
        check(rows.reduce(lift(p)),'torsion class lost')
        print(f'Weight {n}: {count} direct C2 columns, rank {r}, augmented rank {r+1}')


def powers_of_relations():
    # Independent consequences in the free supercommutative presentation.
    # Use multidegrees to test the Hilbert function through weight eight.
    pol=[[] for _ in range(9)]
    for n in range(9):
        pol[n]=[tuple(g for g,j in w) for w,d in words(n) if all(j==0 for g,j in w)]
    basis={}
    for p in relations():
        n=degree(next(iter(p)))[0]
        for k in range(9-n):
            for w in pol[k]:
                v=prod(p,{w:1})
                if v:
                    deg=degree(next(iter(v)))
                    basis.setdefault(deg,Rows()).insert(v)
    dims=[]
    for n in range(9):
        want=sum(k<=n for k in [0,2,3,3,3,3,3,4])+int(n in (4,6))
        for m in range(1,1+n//2):
            want+=2*(5+10*(2*m+2<=n)+(2*m+4<=n))
        actual=len(pol[n])-sum(len(v.base) for d,v in basis.items() if d[0]==n)
        check(want==actual,'Hilbert coefficient '+str(n))
        dims.append(actual)
    for g in G:
        p=prod(mon(g),D)
        if g=='t':
            add(p,T3,-F(4,3))
        check(not basis[degree(next(iter(p)))].reduce(p),'D action '+g)
    check(not basis[8,0,0,0].reduce(mon('t','t','t','t')),'fourth power')
    check(basis[6,0,0,0].reduce(T3),'third power in presentation')
    print('Presentation dimensions in weights 0 to 8:',*dims)

def chart(v):
    # In one charge sector set d_1=Z_1, discard higher oscillators.
    out={}
    for m,c in v.items():
        if all(j<12 for j in m):
            add(out,{tuple(7 if j==6 else j for j in m):c})
    return out

def chart_checks():
    tau,c,_=theta_constants()
    def ext(poly):
        return linear(*[(a,mono(*(7+int(g[1]) for g in w))) for w,a in poly.items()])
    t=ext(tau)
    z=mono(7)
    z2=times(z,z)
    ans={'t':t,'x':one,'z':z,
         'y':linear((1,times(z2,z2)),(-4,times(z2,t)),(-4,times(t,t)))}
    for i in '1234':
        ans['p'+i]=mono(7+int(i))
        ans['q'+i]=times(ans['p'+i],linear((1,z2),(-2,t)))
    for a in A:
        ans['w'+a]=times(z,ext(alpha(a,'p')))
        check(sum(c[a,i].get(i,0) for i in '1234')==0,'traceless action')
    check(all(ans[g]==chart(S[g]) for g in G),'chart map')
    check(not chart(lift(D)) and not chart(lift(T3)),'chart kernel')
    check(chart(lift(mon('p1','p2','p3','p4')))==mono(8,9,10,11),'N^4')
    def bracket(a,b):
        return chart(mode(S[a],I[a][1],0,S[b],I[b][1]))
    for a,b in product(G,repeat=2):
        # Move z derivatives onto the symbols in the product rule.
        def dz(v):
            return {m[1:]:x*m.count(7) for m,x in v.items() if 7 in m}
        target=linear((I[b][1],times(dz(ans[a]),ans[b])),
                      (-I[a][1],times(ans[a],dz(ans[b]))))
        check(bracket(a,b)==target,'Poisson '+a+' '+b)
    print('Chart: 17 symbols and 289 Poisson brackets, fourth odd product survives')


# Exact interpolation on a grid. Formulae have degree at most six in
# either variable (the raw eliminant has degree six as well).
def top(l,h):
    # Zero modes of x_(0)y and the two half-traces (and reverse double pole).
    a=-40*l-8*l**3-32*l**2+16*h+16*(h+1)*l
    p=-2*l*l+4*h+2*(h+1)*l-6*l
    q=-2*l*l+4*h-2*(h+1)*l+6*l
    q1=2*l*l-4*h-6*l
    # (B.4), then (B.10), with all terms on the left.
    r4=(-a-l**4-4*p-4*h*(h+2)+36*h+8*l*l*h+36*l*h
        -12*l**3-9*l*l-28*l*l-30*l)
    r5=(l**3*h+3*l**3-2*l*h*(h+2)+3*l*l*h-l*p+3*q+2*q1-p
        +6*l*h-2*l*h+5*l*l+8*l*l+F(a,2)-8*h+6*l)
    return r4,r5

def lowest_weights():
    for l in range(-4,5):
        u=l**3+3*l**2-4*l-4
        v=6*l+4
        for h in range(-4,5):
            r,s=top(l,h)
            check(r==-4*h*h+(8*l*l+12*l-4)*h-l**4-4*l**3+3*l*l+10*l,'R')
            check(s==l*(l*l*h+l*l-2*h*h+l*h-4*h+l-2),'S')
            check(l*r-2*s==l*(l+1)*(v*h-u),'linear step')
            check(top(0,h)[0]==-4*h*(h+1) and top(-1,h)[0]==-4*(h+1)**2,
                  'exceptional charges')
        check(v*v*top(l,F(u,v))[0]==8*l**3*(l+1)**2*(l+2),'elimination')
    l=F(-2,3)
    check(l**3+3*l*l-4*l-4!=0,'denominator')
    check(top(-2,-1)==(0,0),'charge -2')
    print('Lowest-weight elimination: (charge, weight) in {(0,0), (0,-1), (-1,-1), (-2,-1)}')

def top_in_fock_space():
    """Second proof of the two constraints, by inhomogeneous state elimination."""
    def embed(v,n):
        return {(n,m):a for m,a in v.items()}
    def star(g,w):
        # On a homogeneous neutral vector sum, apply the Zhu star product.
        wt=I[g][0]
        v={}
        for (n,m),a in w.items():
            for i in range(wt+1):
                add(v,embed(mode(S[g],0,i-1,{m:a},0),wt+n-i),comb(wt,i))
        return v

    rows=Rows()
    # Residues a_(i-k-1)b weighted by binom(wt(a),i). For k>0
    # their sum is in O(V). For k=0 choose b of strictly positive charge.
    for n in range(1,6):
        for a in ('z','t','y','q1','q2','q3','q4'):
            wt,q,i,j=I[a]
            for k in range(0 if q<0 else 1,n-wt+1):
                r=n-wt-k
                for word,deg in words(r):
                    if deg!=(r,-q,-i,-j) or any(g.startswith('w') for g,_ in word):
                        continue
                    v={}
                    for l in range(wt+1):
                        add(v,embed(mode(S[a],q,l-k-1,vector(word),-q),n-l),comb(wt,l))
                    rows.insert(v)

    @lru_cache(None)
    def powers(i,j):
        if i:
            return star('z',powers(i-1,j))
        if j:
            return star('t',powers(0,j-1))
        return embed(one,0)
    r4=linear((-4,powers(0,2)),(8,powers(2,1)),(12,powers(1,1)),(-4,powers(0,1)),
              (-1,powers(4,0)),(-4,powers(3,0)),(3,powers(2,0)),(10,powers(1,0)))
    r5=linear((1,powers(3,1)),(1,powers(3,0)),(-2,powers(1,2)),(1,powers(2,1)),
              (-4,powers(1,1)),(1,powers(2,0)),(-2,powers(1,0)))
    check(len(rows.base)==37 and not rows.reduce(r4) and not rows.reduce(r5),
          'direct top-space relations')
    check(rows.reduce(powers(0,0)),'vacuum lost in top-space calculation')
    print('Independent Zhu calculation: both constraints in the rank-37 span')

def quiver():
    # Each single variable has degree at most two in the determinant.
    for a,b,u,v,w,r in product((-1,0,1),repeat=6):
        det=(a*a+2*u*w)*(b*b+2*v*r)-(a*b+u*r+v*w)**2
        check(det==2*(a*v-b*u)*(a*r-b*w)-(u*r-v*w)**2,'moment determinant')
    print('Higgs quotient determinant: exact on a unisolvent 3^6 grid')

def negative_controls():
    def reject(label,accepted):
        check(not accepted,'mutation survived: '+label)
        print('REJECTED:',label)
    # Test mutated data against the same exact equations as the positive run.
    bad=linear((1,S['q1']),(1,mono(20)))
    reject('change q1 second-derivative coefficient',
           mode(S['p3'],1,3,bad,-1)==mode(S['p3'],1,3,S['q1'],-1))
    reject('replace central charge -26 by -24',mode(S['t'],0,3,S['t'],0)=={():-12})
    reject('omit the chart-kernel correction to xy',vanishes(linear((1,XY),(4,D))))
    reject('change 3tD=4t^3 to 3tD=5t^3',vanishes(linear((3,prod(T,D)),(-5,T3))))
    reject('force t^3 into C2',not direct_c2(6)[0].reduce(lift(T3)))
    reject('erase weight-four torsion',not direct_c2(4)[0].reduce(lift(D)))
    reject('halve the reduced xy bracket',
           chart(mode(S['x'],2,0,S['y'],-2)).get((7,7,7))==-4)
    reject('admit positive top at (0,1)',top(0,1)==(0,0))

if __name__=='__main__':
    print('PC-13563 / genus two, type A1 / exact arithmetic')
    closure()
    singular_table()
    nulls()
    lowest_weights()
    top_in_fock_space()
    check_relations()
    lower_bound()
    powers_of_relations()
    chart_checks()
    quiver()
    negative_controls()
    print('PASS: all finite checks, including 8 rejected mutations')

