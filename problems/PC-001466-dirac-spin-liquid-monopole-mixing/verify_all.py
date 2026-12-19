#!/usr/bin/env python3
"""PC-1466. Pure Python, one process, no data files."""
import sys
from operator import mul
import math
import random
import itertools
from fractions import Fraction

if not __debug__:
    raise SystemExit("Run without -O or -OO.")


def check(cond, what):
    if not cond:
        raise ValueError(what)


def geom(w, h):
    """Periodic spin graph. Hopping twists +x,-y. Faces CCW."""
    check(w % 2 == 0 and w >= 2 and h >= 2, 'bad torus')
    def site(x, y, a):
        return 3 * ((y % h)*w + x % w) + a
    tri, hexagons, links = [], [], []
    for y in range(h):
        for x in range(w):
            a, b, c = [site(x, y, k) for k in range(3)]
            up = (a, b, c)
            dn = (a, site(x-1, y, 1), site(x, y-1, 2))
            tri.extend((up, dn))
            for t, s in ((up, 1), (dn, (-1)**(x+(y == 0)))):
                i, j, k = t
                links.extend(((i,j,1), (j,k,s), (k,i,s)))
            hexagons.append((b, site(x+1,y,0), site(x+1,y,2),
                             site(x,y+1,1), site(x,y+1,0), c))
    return links, tri, hexagons


def cycle(t):
    return list(zip(t, t[1:]+t[:1]))


def core(hexagon, parity):
    return cycle(hexagon)[parity::2]


def profile(w,h,p=0,q=None,parity=1,angles=None):
    if q is None:
        q = w*(h//2)+w//2
    if angles is None:
        angles = [1j]*6
    _, _, faces = geom(w,h)
    edges = core(faces[p],parity) + core(faces[q],1-parity)
    return dict(zip(edges, list(angles[:3])+[z.conjugate() for z in angles[3:]]))


def hopping(w,h,z):
    n = 3*w*h
    a = [[0]*n for _ in range(n)]
    for i,j,s in geom(w,h)[0]:
        a[i][j] = s*z.get((i,j),z.get((j,i),1).conjugate())
        a[j][i] = a[i][j].conjugate()
    return a


def eigh(a):
    """Floating cyclic Jacobi, for exploratory sampling only."""
    n = len(a)
    a = [row[:] for row in a]
    v = [[float(i == j) for j in range(n)] for i in range(n)]
    for sweep in range(60):
        peak = 0
        for i in range(n):
            ai = a[i]
            for j in range(i+1,n):
                x = ai[j]
                r = abs(x)
                if r < 5e-16:
                    continue
                peak = max(peak,r)
                aj = a[j]
                d = (aj[j]-ai[i])/2
                t = r/(d + math.copysign(math.hypot(d,r),d))
                c = 1/math.sqrt(1+t*t)
                s = c*t*(x/r)
                b = s.conjugate()
                ai[i] -= t*r
                aj[j] += t*r
                ai[j] = aj[i] = 0.
                for k,row in enumerate(a):
                    if k == i or k == j:
                        continue
                    l, m = row[i],row[j]
                    row[i], row[j] = c*l-b*m, s*l+c*m
                    ai[k],aj[k] = row[i].conjugate(),row[j].conjugate()
                for row in v:
                    l,m = row[i],row[j]
                    row[i], row[j] = c*l-b*m, s*l+c*m
        if peak < 2e-15:
            break
    else:
        raise ValueError('Jacobi convergence')
    order = sorted(range(n),key=lambda i:a[i][i])
    return [a[i][i] for i in order], [[row[i] for i in order] for row in v]


def gauss(rows):
    n = len(rows)
    a = [list(row)+[float(i == j) for j in range(n)] for i,row in enumerate(rows)]
    det = 1.
    for i in range(n):
        p = max(range(i,n),key=lambda k:abs(a[k][i]))
        if p != i:
            a[p], a[i] = a[i], a[p]
            det = -det
        t = a[i][i]
        if abs(t) < 1e-9:
            return 0., None
        det *= t
        z = a[i] = [x/t for x in a[i]]
        for j,row in enumerate(a):
            if j != i:
                t = row[i]
                a[j] = [x-t*y for x,y in zip(row,z)]
    inv=list(zip(*(row[n:] for row in a)))
    # Some exact Dirac nodes can leave a spurious nonzero last pivot.
    if max(map(abs,itertools.chain.from_iterable(inv)))>1e8:
        return 0., None
    return det,inv


def start(v,up,dn):
    a,b = [v[i] for i in up], [v[i] for i in dn]
    l,c = gauss(a)
    r,d = gauss(b)
    if c is None or d is None:
        return (0., None, None)
    return (l*r, [[sum(map(mul,row,col)) for col in c] for row in b],
            [[sum(map(mul,row,col)) for col in d] for row in a])


def change(x,p,q):
    row = x[q]
    z = 1/row[p]
    row[p] -= 1
    for k,a in enumerate(x):
        t = z*(a[p] if k != q else 1)
        if k != q:
            x[k] = [u-t*v for u,v in zip(a,row)]
        else:
            r = [-t*v for v in row]
            r[p] += 1
            x[k] = r


def orbitals(w,h,z):
    a = hopping(w,h,z)
    n = len(a)
    m = n//2
    e,v = eigh(a)
    check(e[m]-e[m-1] > 1e-5,'open shell')
    v = [row[:m] for row in v]
    err = max(abs(sum(row[k]*col[k] for k in range(n) if row[k])-l*col[i])
              for i,row in enumerate(a) for l,col in zip(e,zip(*v)))
    check(err < 2e-12, 'eigen residual')
    return v


def swapped(up,dn,p,q):
    a,b=up[:],dn[:]
    a[p],b[q]=b[q],a[p]
    return a,b


def proposed(v,state,up,dn,p,q):
    amp,x,y=state
    if x is None:
        a,b=swapped(up,dn,p,q)
        return gauss([v[i] for i in a])[0]*gauss([v[i] for i in b])[0]
    return amp*x[q][p]*y[p][q]


def advance(v,state,up,dn,p,q,new):
    _,x,y=state
    if (x is None or min(abs(x[q][p]),abs(y[p][q])) < 1e-5 or
        min(abs(x[q][p]),abs(y[p][q])) < 1e-3 and
        max(max(map(abs,x[q])),max(map(abs,y[p])))>50):
        return start(v,up,dn)
    change(x,p,q)
    change(y,q,p)
    return new,x,y


def energy(v,state,up,dn,pairs):
    a,x,y=state
    if x is None:
        return -0.5*sum(proposed(v,state,up,dn,i,j) for i,j in pairs)
    return a*(len(up)-0.5*(len(pairs)+sum(x[j][i]*y[i][j] for i,j in pairs)))


def stats(w,h,vs,seed,burn,count,stride):
    links=geom(w,h)[0]
    n=3*w*h
    m=n//2
    rng=random.Random(seed)
    s=list(range(n))
    while True:
        rng.shuffle(s)
        up,dn=s[:m],s[m:]
        ds,ms=[start(v,up,dn) for v in vs]
        d,a=ds[0],ms[0]
        if d and a: break
    pos={x:i for i,x in enumerate(up+dn)}
    total=abs(d)**2+abs(a)**2
    acc=0
    since=0
    worst=0.
    nodes=0
    sums=[0.]*11
    for step in range(1,burn+count*stride+1):
        if rng.random()<0.25:
            p,q=rng.randrange(m),rng.randrange(m)
        else:
            i,j,_=rng.choice(links)
            p,q=pos[i],pos[j]
            if p>=m:
                p,q=q,p
            if p>=m or q<m:
                p=-1
            q-=m
        if p>=0:
            newd=proposed(vs[0],ds,up,dn,p,q)
            newa=proposed(vs[1],ms,up,dn,p,q)
            norm=abs(newd)**2+abs(newa)**2
            if norm>rng.random()*total:
                i,j=up[p],dn[q]
                up[p],dn[q]=j,i
                pos[i],pos[j]=q+m,p
                ds=advance(vs[0],ds,up,dn,p,q,newd)
                ms=advance(vs[1],ms,up,dn,p,q,newa)
                total=abs(ds[0])**2+abs(ms[0])**2
                check(total>0 and abs(total-norm)<1e-6*total,'singular update discrepancy')
                acc+=1
                since+=1
                if since>=80:
                    nd,na=[start(v,up,dn) for v in vs]
                    drift=(abs(nd[0]-ds[0])+abs(na[0]-ms[0]))/math.sqrt(total)
                    worst=max(worst,drift)
                    check(drift<1e-6,('determinant drift',seed,step,drift))
                    ds,ms=nd,na
                    total=abs(ds[0])**2+abs(ms[0])**2
                    since=0
        if step>burn and (step-burn)%stride==0:
            pairs=[]
            for i,j,_ in links:
                p,q=pos[i],pos[j]
                if p>=m:
                    p,q=q,p
                if p<m<=q:
                    pairs.append((p,q-m))
            d,a=ds[0],ms[0]
            nodes+=int(d==0 or a==0)
            b=energy(vs[0],ds,up,dn,pairs)+n*0.43*d
            c=energy(vs[1],ms,up,dn,pairs)+n*0.43*a
            z0=d*a
            z1=b*a
            z2=d*c
            vals=[d*d,z0.real,z0.imag,d*b,(a.conjugate()*c).real,z1.real,z1.imag,
                  z2.real,z2.imag,b*b,(a.conjugate()*c).imag]
            for k,val in enumerate(vals):
                sums[k]+=val/total
    return [x/count for x in sums],acc/(burn+count*stride),worst,nodes


def metrics(n,s):
    d=s[0]
    a=1-d
    scale=math.sqrt(d*a)
    z=complex(*s[1:3])/scale
    ed=s[3]/d
    ea=s[4]/a
    cross1=complex(*s[5:7])/scale-ed*z
    cross2=complex(*s[7:9])/scale-ed*z
    c=(cross1+cross2)/2
    diff=ea-ed
    g=1-abs(z)**2
    check(g>0,'Gram')
    B=diff-2*(z.conjugate()*c).real
    low=(B-math.sqrt(B*B+4*g*abs(c)**2))/(2*g)
    lam=0.03
    fixed=(2*lam*c.real*scale+lam**2*diff*a)/(d+2*lam*z.real*scale+lam**2*a)
    return [ed/n-0.43,diff,z.real,z.imag,c.real,c.imag,fixed,low,
            cross1.real-cross2.real,cross1.imag-cross2.imag,s[10]/a,a/d]

# The remainder of the certificates uses integer arithmetic.
def halfcut(w,h,z):
    """Represent the complex Hermitian hopping as a real symmetric matrix."""
    a=hopping(w,h,z)
    if not z:
        return a
    re=[[int(v.real) for v in r] for r in a]
    im=[[int(v.imag) for v in r] for r in a]
    return [r+[-x for x in s] for r,s in zip(re,im)]+[s+r for r,s in zip(re,im)]


def imat(a,b):
    cols=list(zip(*b))
    return [[sum(map(mul,r,c)) for c in cols] for r in a]


def project(w,h,z,cut8,bits=164):
    """Approximate the projector below cut8/8 with a certified operator error."""
    B=1<<bits
    a=halfcut(w,h,z)
    n=len(a)
    X=[[(cut8*(i==j)-8*v)*(B//64) for j,v in enumerate(row)] for i,row in enumerate(a)]
    check(all(sum(map(abs,row))<=B for row in X),'initial scaling')
    # Signed translation of six representative rows for the real Dirac matrix.
    moves=[]
    if not z:
        for dy in range(h):
            for dx in range(0,w,2):
                inds=[(3*(((y+dy)%h)*w+(x+dx)%w)+t,1 if y+dy<h else -1)
                    for y in range(h) for x in range(w) for t in range(3)]
                moves.append(inds)
                check(all(a[i][j]==s*t*a[p][q] for i,(p,s) in enumerate(inds)
                          for j,(q,t) in enumerate(inds) if a[i][j]),'signed translations')
    def prod(A,C):
        rows=imat(A[:6] if moves else A,C)
        small=[[(v>>bits) if v>=0 else -((-v)>>bits) for v in r] for r in rows]
        if not moves:
            return small
        ans=[[0]*n for _ in range(n)]
        for ind in moves:
            for i,row in enumerate(small):
                target=ans[ind[i][0]]
                for value,(j,s) in zip(row,ind):
                    target[j]=s*value
        return ans
    # Units of errors are 1/B.
    err=0
    for step in range(40):
        Y=prod(X,X)
        defect=max(sum(abs(v-B*(i==j)) for j,v in enumerate(r)) for i,r in enumerate(Y))
        # Use the larger of the row/column residual norms. X need not be symmetric.
        defect=max(defect,max(sum(abs(v-B*(i==j)) for j,v in enumerate(r))
                              for i,r in enumerate(zip(*Y))))
        if defect < 10*n:
            break
        Z=prod(X,Y)
        X=[[(3*x-v+(3*x<v))//2 for x,v in zip(r,s)] for r,s in zip(X,Z)]
        # Rounding toward zero preserves the signed translations.
        err=9*err+3*n
        check(err*10<B,'rounding stability')
    else:
        raise ValueError('unresolved spectral gap')
    error=4*err+defect+n
    check(error*n<B//4,'rank precision')
    check(abs(sum(X[i][i] for i in range(n)))<=n*error,'occupied count')
    P=[[(v+B*(i==j))//2 for j,v in enumerate(r)] for i,r in enumerate(X)]
    return P,B,error+1,step


def inverse(a,b):
    """Candidate dyadic inverse. Only its checked residual is trusted."""
    n=len(a)
    rows=[r+[b*(i==j) for j in range(n)] for i,r in enumerate(a)]
    for i in range(n):
        k=max(range(i,n),key=lambda t:abs(rows[t][i]))
        rows[i],rows[k]=rows[k],rows[i]
        t=rows[i][i]
        check(t!=0,'zero pivot')
        z=rows[i]=[b*x//t for x in rows[i]]
        for k,row in enumerate(rows):
            if k!=i:
                t=row[i]
                rows[k]=[x-t*y//b for x,y in zip(row,z)]
    return [r[n:] for r in rows]


def bareiss(a):
    a=[row[:] for row in a]
    s=1
    d=1
    for i in range(len(a)-1):
        if a[i][i]==0:
            j=next(j for j in range(i+1,len(a)) if a[j][i])
            a[i],a[j]=a[j],a[i]
            s=-s
        x=a[i][i]
        z=a[i][i+1:]
        for r in a[i+1:]:
            t=r[i]
            r[i+1:]=[(x*u-t*v)//d for u,v in zip(r[i+1:],z)]
        d=x
    return s*a[-1][-1]


WITNESSES={
  4: (0xd19d99492d36, 0x76a2933b34c9),
  6: (0x8e6da38968edb5924c766b1398c, 0x3a694edab4954a6ab69525aa9a6),
  8: (0xd1da99cd24d96b66994c926176db6a4d325369cc5a51cc53,
      0x5a2492b6d9ad24c789b6256c32ca659a6b6d96d24ba93b4b)
}


def local(l,P,B,err,mask):
    n=len(P)
    m=n//2
    check(mask>>n==0 and bin(mask).count('1')==m,'spin count')
    a=[i for i in range(n) if mask>>i&1]
    b=[i for i in range(n) if not (mask>>i&1)]
    def submat(r,c):
        return [[P[i][j] for j in c] for i in r]
    A=submat(a,b)
    V=inverse(A,B)
    # Spectral norm of a square matrix <= dimension times largest entry.
    def norm(M):
        return m*max(map(abs,itertools.chain.from_iterable(M)))
    iv=norm(V)
    check(iv<=B*(1<<14),'ill conditioned minor')
    E=imat(A,V)
    for i in range(m):
        E[i][i]-=B*B
    check((norm(E)+m*err*iv)*(1<<74)<B*B,'inverse residual')
    X=imat(submat(b,b),V)
    Y=imat(submat(a,a),list(zip(*V)))
    # Certify det(P_ab) independently with a short dyadic truncation.
    scale=1<<48
    short=[[v*scale//B for v in r] for r in A]
    check(2*m*m*(1<<15)<scale//2 and err*scale<B,'short determinant')
    amp=Fraction(abs(bareiss(short)),2*scale**m)
    check(amp>0,'amplitude')
    pos={site:i for i,site in enumerate(a+b)}
    den=B**4
    total=n*den
    for i,j,_ in geom(l,l)[0]:
        p,q=sorted((pos[i],pos[j]))
        if p<m<=q:
            total-=den+X[q-m][p]*Y[p][q-m]
    return Fraction(total,2*den),amp


def large(l):
    P,B,err,it=project(l,l,{},-6)
    check(err*(1<<100)<B and len(P)<=192,'projector tolerance')
    e,u=local(l,P,B,err,WITNESSES[l][0])
    f,v=local(l,P,B,err,WITNESSES[l][1])
    diff=abs(e-f)-Fraction(2,10**8)
    check(diff>Fraction(1,10),'local energy separation')
    n=len(P)
    var=2**(n//2)*diff**2*u*u*v*v/(u*u+v*v)
    k=0
    check(0<var<1,'variance floor range')
    while var*10**k <= n+1:
        k+=1
    print('N=%d sign_steps=%d local=(%.9f, %.9f) +/- 1e-8, rounded amplitude floors (%.4g, %.4g)' %
          (n,it,e,f,u,v))
    check(k<={4:18,6:34,8:58}[l],'gain bound')
    print('  certified gain in full pulse span > 1e-%d J'%k)


def times(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,a*d+b*c


def minors(p,cols):
    """All maximal minors by Laplace expansion with shared subproblems."""
    n=len(p)
    table={0:(1,0)}
    for k,c in enumerate(cols):
        new={}
        for row in itertools.combinations(range(n),k+1):
            mask=sum(1<<j for j in row)
            a=b=0
            for i,j in enumerate(row):
                x,y=times(table[mask^(1<<j)],p[j][c])
                if (k-i)%2==0:
                    a+=x
                    b+=y
                else:
                    a-=x
                    b-=y
            new[mask]=(a,b)
        table=new
    return table


def amplitudes(w,h,z,cut8):
    n=3*w*h
    m=n//2
    U,B,err,_=project(w,h,z,cut8)
    check(B==1<<164 and err*(1<<96)<B,'static projector enclosure')
    p=[[(U[i][j]>>(164-96),U[i+n][j]>>(164-96) if z else 0)
        for j in range(n)] for i in range(n)]
    cols={(2,False):[0,6,3,9,1,4], (2,True):[0,9,3,6,1,4],
          (3,False):[2,5,8,11,14,17,3,6,12], (3,True):[9,17,14,6,5,11,1,16,2]}[h,bool(z)]
    check(len(set(cols))==m,'anchor')
    det=minors(p,cols)
    allmask=(1<<n)-1
    psi={}
    for mask,u in det.items():
        x,y=times(u,det[mask^allmask])
        # Shuffle up sites to the front (drop the configuration-independent sign).
        if sum(i for i in range(n) if mask>>i&1)%2:
            x,y=-x,-y
        psi[mask]=(x>>(96*n-88),y>>(96*n-88))
    return psi


def spin_h(links,psi):
    """Twice the total Heisenberg Hamiltonian in integer units."""
    edges=[(1<<i,1<<j) for i,j,_ in links]
    output={}
    for s,(x,y) in psi.items():
        k=len(edges)//2
        a=b=0
        for i,j in edges:
            if bool(s&i)!=bool(s&j):
                k-=1
                t,u=psi[s^i^j]
                a+=t
                b+=u
        output[s]=(a+k*x,b+k*y)
    return output


def dot(p,q):
    a=b=0
    for mask,(x,y) in p.items():
        t,u=q[mask]
        a+=x*t+y*u
        b+=x*u-y*t
    return a,b


def exact_static(h):
    w=2
    n=w*h*3
    d=amplitudes(w,h,{},-6)
    a=amplitudes(w,h,profile(w,h),1 if h==2 else -2)
    links=geom(w,h)[0]
    b=spin_h(links,d)
    c=spin_h(links,a)
    check(dot(b,a)==dot(d,c),'Hermitian contraction')
    D=dot(d,d)[0]
    A=dot(a,a)[0]
    S=dot(d,a)
    H=dot(d,b)[0]
    K=dot(a,c)[0]
    T=dot(b,a)
    ed=Fraction(H,2*D)
    diff=Fraction(K,2*A)-ed
    scale=1<<88
    print('Static pair N=%d configurations=%d'% (n,len(a)))
    print('  anchor norms %.7g %.7g'%(math.sqrt(D)/scale,math.sqrt(A)/scale))
    g=D*A-S[0]**2-S[1]**2
    check(g>0,'independent projected states')
    r=tuple(D*x-H*y for x,y in zip(T,S))
    f=K*D-H*A
    u=sum(x*x for x in r)
    # det of 2D pencil for a shift t from ed, times (2D)^2.
    def pencil(t):
        return 4*D*D*g*t*t-2*D*t*(D*f-2*sum(map(mul,S,r)))-u
    check(u>0,'mixing term')
    lo,hi=Fraction(-n),Fraction(0)
    check(pencil(lo)>0,'lower bracket')
    for _ in range(64):
        mid=(lo+hi)/2
        if pencil(mid)>0:
            lo=mid
        else:
            hi=mid
    print('  D total %.12f   pair-D %+.12f   Ritz-D %+.12f'%(ed,diff,hi))
    print('  |overlap| %.10f |residual element| %.10f'%(math.hypot(*S)/math.sqrt(D*A),
           math.sqrt(u/(D*A))/(2*D)))
    check(g*10**12 > (D+A)*scale**2,'Gram floor')
    check(diff > Fraction(1,10) and hi < -Fraction(1,10**5),'static signs')
    check(hi-lo<Fraction(1,10**15),'bracket width')
    print('  certified total energy and shifts within 1e-10')
    if h==2:
        validate_estimators(links,ed,diff,hi)


def verify_field(w,h,field):
    links,tri,faces=geom(w,h)
    n=w*h*3
    edges={tuple(sorted((i,j))) for i,j,s in links}
    check(len(edges)==2*n and all(i!=j for i,j in edges),'edge count')
    check(all(sum(k in e for e in edges)==4 for k in range(n)),'degree')
    a=hopping(w,h,{})
    b=hopping(w,h,field)
    used=set()
    excess=[]
    for polygon in tri+faces:
        prod=z=1
        for i,j in cycle(polygon):
            check(a[i][j] and (i,j) not in used,'oriented faces')
            used.add((i,j))
            prod*=a[i][j]
            z*=b[i][j]
        check(prod==(1 if len(polygon)==3 else -1),'bare flux')
        excess.append(z*prod)
    check(len(used)==4*n,'face coverage')
    check(len(field)==6 and set(field.values())=={1j,-1j},'six directed links')
    check(excess[-len(faces)]==-1j and excess[-len(faces)+w*(h//2)+w//2]==1j,
          'centres')
    check(excess.count(1j)==4 and excess.count(-1j)==4 and
          excess.count(1)==n-8,'relative flux counts')
    touched=[]
    for j in (0,w*(h//2)+w//2):
        k=0 if not j else 1
        core_edges=core(faces[j],1-k)
        check(all(field[p]==(1j if not k else -1j) for p in core_edges),'profile')
        tris=[i for i,t in enumerate(tri) if any((b,a) in cycle(t) for a,b in core_edges)]
        check(len(tris)==3 and all(excess[i]==(-1j if not k else 1j) for i in tris),
              'three neighbours')
        touched.extend(tris)
    check(len(set(touched))==6,'disjoint flux cores')
    if w==h and w>=4:
        delta=w*(h//2)+w//2
        all_changed=[]
        for i in range(w*h):
            x,y=i%w,i//w
            q=(x+w//2)%w+w*((y+h//2)%h)
            all_changed.extend(tuple(sorted(e)) for e in core(faces[i],1)+core(faces[q],0))
        check(set(all_changed)==edges and len(all_changed)==len(edges),'bond partition')
        check(set(faces[0]).isdisjoint(faces[delta]),'site support')
        # Translation by +x flips signs to/from C in the down triangles.
        for k in (1,w):
            move=[]
            for i in range(n):
                x,y=(i//3)%w,i//(3*w)
                s=(-1)**(y if k==1 else (y==h-1))
                move.append((3*(((y+(k==w))%h)*w+(x+(k==1))%w)+i%3,s))
            check(all(a[move[i][0]][move[j][0]]==v*move[i][1]*move[j][1]
                      for i,j,v in links),'one-step signed translation')


def stencil():
    def L(k):
        if k==0: return 1
        return 0 if 6<=abs(k)<=11 else -1
    ex=(6,9,10,-7,-8,-11)
    for a in ex:
        for b in ex:
            for i,j in itertools.product((a,-a),(b,-b)):
                if a==b and i==j:
                    continue
                check(L(i+j)-L(i)-L(j)+1==2*(a==b),'pulse functional')
    for l,p in [(4,53),(6,109),(8,193)]:
        check(p>max(44,3*l*l) and all(p%j for j in range(2,p)),'degree')
        check((11**p)>2*10**p,'root enclosure')


def control():
    z=profile(4,4)
    z[next(iter(z))]=1
    try:
        verify_field(4,4,z)
    except ValueError as exc:
        print('Negative control rejected a missing phase:',exc)
    else:
        raise ValueError('lost negative control')


def validate_estimators(links,ed,diff,shift):
    # Exhaustive test of the floating local estimator against integer spin sums.
    vs=[orbitals(2,2,z) for z in ({},profile(2,2))]
    sums=[0.]*11
    den=0
    for row in itertools.combinations(range(12),6):
        up=list(row)
        dn=[k for k in range(12) if k not in up]
        pairs=[(up.index(i),dn.index(j)) for p,q,_ in links
               for i,j in ((p,q),(q,p)) if i in up and j in dn]
        ds,ms=[start(v,up,dn) for v in vs]
        d,a=ds[0],ms[0]
        b=energy(vs[0],ds,up,dn,pairs)+12*0.43*d
        c=energy(vs[1],ms,up,dn,pairs)+12*0.43*a
        z=d*a
        den+=d*d+abs(a)**2
        vals=[d*d,z.real,z.imag,d*b,(a.conjugate()*c).real,(b*a).real,
              (b*a).imag,(d*c).real,(d*c).imag,b*b,(a.conjugate()*c).imag]
        for i,t in enumerate(vals):
            sums[i]+=t
    est=metrics(12,[x/den for x in sums])
    check(max(abs(12*est[0]-ed),abs(est[1]-diff),abs(est[7]-shift),
              abs(est[8]),abs(est[9]))<1e-10,'floating estimator benchmark')
    print('  exhaustive floating estimator agrees with integer contraction')


def simulation():
    w=h=4
    d=orbitals(w,h,{})
    a=orbitals(w,h,profile(w,h))
    ov=gauss([[sum(map(mul,x,y)) for y in zip(*a)] for x in zip(*d)])[0]**2
    check(abs(ov)>0.1,'phase anchor')
    phase=ov.conjugate()/abs(ov)
    # Rotation of the measured matrix elements to <Phi_D|Phi_M> positive.
    results=[]
    worst=nodes=accept=0
    nr,burn,count,stride=24,4800,18000,8
    print('48-site static VMC. Independent chains, burn, measurements, stride:',
          nr,burn,count,stride,flush=True)
    for k in range(nr):
        s,r,t,j=stats(w,h,(d,a),3203107+101*k,burn,count,stride)
        for i in (1,5,7):
            zz=complex(s[i],s[i+1])*phase
            s[i],s[i+1]=zz.real,zz.imag
        results.append(s)
        accept+=r/nr
        worst=max(worst,t)
        nodes+=j
        if (k+1)%6==0:
            print('  finished %d chains, maximum discrepancy %.3g'%(k+1,worst),flush=True)
    def estimate(sub):
        return metrics(48,[sum(c)/len(c) for c in zip(*sub)])
    est=estimate(results)
    loo=[estimate(results[:i]+results[i+1:]) for i in range(nr)]
    print('  acceptance %.5f   max refreshed relative discrepancy %.2g   node visits %d'%
          (accept,worst,nodes))
    print('  point estimates and chain jackknife standard errors (not bounds)')
    names=['E_D/N','E_M-E_D','Re S','Im S','Re C','Im C','fixed-D','Ritz-D',
           'Re cross mismatch','Im cross mismatch','Im E_M','norm^2 ratio']
    for name,value,col in zip(names,est,zip(*loo)):
        mid=sum(col)/nr
        se=math.sqrt((nr-1)/nr*sum((t-mid)**2 for t in col))
        print('  %-19s % .9f   %.9f'%(name,value,se))
    for sub in [results[:nr//2],results[nr//2:]]:
        e=estimate(sub)
        print('  half chains: pair-D %+.7f  Re C %+.7f  fixed-D %+.7f'%(e[1],e[4],e[6]))


def main():
    check(sys.argv[1:] in ([],['--exact-only']),'usage: verify_all.py [--exact-only]')
    for w,h in [(2,2),(2,3),(4,4),(6,6),(8,8)]:
        verify_field(w,h,profile(w,h))
    stencil()
    print('Geometry, flux cores, signed translations, Fourier functional: OK')
    control()
    for h in (2,3):
        exact_static(h)
    for l in WITNESSES:
        large(l)
    print('All rigorous checks passed.',flush=True)
    if len(sys.argv)==1:
        simulation()


if __name__=='__main__':
    main()
