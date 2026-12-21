"""Offline exact finite checks for the directional error proof, Python 3.9+."""
import os
import sys
if sys.flags.optimize or not __debug__:
    raise SystemExit("REFUSED: optimized Python (-O or -OO) is unsupported")
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"
if len(sys.argv) != 1:
    raise SystemExit("This verifier takes no arguments")

from fractions import Fraction as Q
from itertools import product
from math import factorial


class Rejected(Exception):
    pass


def require(ok, message):
    if not ok:
        raise Rejected(message)


negatives = []


def reject(label, test, *args):
    try:
        test(*args)
    except Rejected as exc:
        negatives.append(label)
        print("REJECTED", label, "|", exc)
        return
    raise Rejected("negative control escaped: "+label)


def poly(seq):
    p = [Q(t) for t in seq]
    while p and not p[-1]:
        p.pop()
    return tuple(p) or (Q(0),)


one, t = poly([1]), poly([0,1])


def plus(*parts):
    v = [Q(0)] * max(map(len,parts))
    for p in parts:
        for i,z in enumerate(p):
            v[i] += z
    return poly(v)


def times(*parts):
    v = one
    for p in parts:
        w = [Q(0)]*(len(v)+len(p)-1)
        for i,x in enumerate(v):
            for j,y in enumerate(p):
                w[i+j] += x*y
        v = poly(w)
    return v


def scale(p,q):
    return poly(q*z for z in p)


def powp(p,k):
    require(k>=0,"nonnegative polynomial exponent")
    return times(*([p]*k))


def value(p,x):
    y = 0
    for a in reversed(p):
        y=y*x+a
    return y


def cheb(d):
    a,b = one,t
    for _ in range(d):
        a,b=b,plus(times(poly([0,2]),b),scale(a,-1))
    return a


def real_dd(nodes,values):
    for step in range(1,len(nodes)):
        values=[(values[i+1]-values[i])/(nodes[i+step]-nodes[i])
                for i in range(len(values)-1)]
    return values[0]


def test_dd(d,lam,nodes,extra=False):
    # Independently sum the Chebyshev generating function and an arbitrary
    # short-layer polynomial, then difference it by the Newton recurrence.
    den=lambda x: 1-2*lam*x+lam**2
    low=poly([(-1)**i*(i+1) for i in range(d)] + ([1] if extra else []))
    vals=[value(low,c)+2*(value(cheb(d),c)-lam*value(cheb(d-1),c))/den(c)
          for c in nodes]
    diff=real_dd(nodes,vals)
    rhs=2**d*(1-lam**2)
    for c in nodes:
        rhs/=den(c)
    require(rhs==diff and diff>0, "divided difference (8)")


def test_residues():
    total=0
    for d in range(2,13,2):
        # (2 lambda)^d T_d((1+lambda^2)/(2 lambda)) as a polynomial.
        def pole(k):
            return plus(*(scale(times(powp(poly([1,0,1]),j),powp(poly([0,2]),k-j)),a)
                          for j,a in enumerate(cheb(k))))
        lhs=scale(plus(pole(d),scale(times(poly([0,0,2]),pole(d-1)),-1)),2)
        require(lhs==scale(poly([1,0,-1]),2**d),"Chebyshev pole residue")
        nodes=[Q(2*i-d,d+2) for i in range(d+1)]
        for lam in (Q(-99,100),Q(-2,3),Q(0),Q(4,5),Q(99,100)):
            test_dd(d,lam,nodes)
            total+=1
    # General recursion for C_d = (2 lambda)^d T_d(c_pole).
    # C_d = 2(1+lambda^2) C_{d-1} - 4 lambda^2 C_{d-2}.
    # Equivalently use T_d = (lambda^d + lambda^(-d))/2 at c_pole.
    require(cheb(1)==t and cheb(2)==poly([-1,0,2]),"Chebyshev recurrence starts")
    print("PASS transfer pole and divided differences",total,"including both eigenvalue signs")
    reject("leave a degree-d short-distance term",test_dd,4,Q(1,2),
           [Q(i,3) for i in range(-2,3)],True)


def check_sector(a,b,x,y):
    # |a+bz^2|^2 |z|^2 - (a+b|z|^2)^2 (Re z)^2
    q=x*x+y*y
    lhs=((a+b*(x*x-y*y))**2+4*b*b*x*x*y*y)*q-(a+b*q)**2*x*x
    require(lhs==y*y*(a-b*q)**2 and lhs>=0,"complex sector inequality")


def determinant(rows):
    a,b,c=rows
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3])
               for i in range(3))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def check_normals():
    cnt=0
    for p in product(range(-3,4),repeat=3):
        if not any(p):
            continue
        i=max(range(3),key=lambda j:abs(p[j]))
        rows=[tuple(int(k==i) for k in range(3))]
        for j in range(3):
            if i==j:
                continue
            s=1 if p[i]*p[j]>=0 else -1
            rows.append(tuple(int(k==i)+s*int(k==j) for k in range(3)))
        require(abs(determinant(rows))==1,"basis determinant")
        for v in rows:
            require(6*dot(p,v)**2>=dot(p,p)*dot(v,v),"normal projection")
        cnt+=1
    for args in product(range(4),range(4),range(-4,5),range(-4,5)):
        check_sector(*args)
    print("PASS spanning projections",cnt,"and sector inequality",4*4*9*9)
    reject("omit a spanning normal",require,determinant(((1,0,0),(1,1,0),(1,-1,0)))!=0,
           "coplanar triple")


def budget(margin,eta,gamma,rho,d,eps,j,target,harmonic=4):
    # margin and rho are measured in units of pi.
    width=Q(1,4)-2*margin
    require(0<margin and 0<eta<width,"overlap height")
    require(0<gamma<(harmonic-2)*eta,"angular decay")
    require(0<rho<Q(1,2),"one-coordinate strip")
    freq=2*gamma/(1+rho)
    low=gamma-freq/2
    high=rho*freq/2
    require(0<target<d<low==high,"radial inversion margin")
    require(j>3 and 0<eps<1 and d-(3+d)*eps>target and
            eps*(j-3)>target,"spatial inversion margin")
    return eta/width,low,d-(3+d)*eps,eps*(j-3)


def family():
    # Identities in the integer parameter N, using positive denominators.
    # width/pi = (2N-1)/(8N). 1-kappa*eta = 1/(2N-1).
    require(plus(poly([-1,2]),scale(poly([-2,2]),-1))==one,"overlap margin family")
    # 6N(3N-1) times (gamma*rho/(1+rho)-d) = 10N.
    r=plus(scale(times(poly([-2,1]),poly([-1,1])),3),
           scale(times(poly([-6,1]),poly([-1,3])),-1))
    require(r==poly([0,10]),"family radial gap")
    # 24N^2 times the excess of d-(3+d)/(4N) over delta.
    l=plus(scale(t,24),scale(plus(scale(t,18),poly([-6,1])),-1))
    require(l==poly([6,5]), "family low frequency gap")
    require(plus(scale(t,3),scale(poly([-12,1]),-2))==poly([24,1]),
            "family high frequency gap")
    for n in list(range(13,90))+[10**6,10**30]:
        d=Q(1,6)-Q(1,n)
        delta=Q(1,6)-Q(2,n)
        k,r0,l0,h0=budget(Q(1,16*n),Q(n-1,4*n),Q(n-2,2*n),Q(n-1,2*n),
                          d,Q(1,4*n),3+n,delta)
        require((k,r0-d,l0-delta,h0)==(Q(2*n-2,2*n-1),Q(5,3*(3*n-1)),
                                         (1-d)/(4*n),Q(1,4)),"family evaluation")
    args=[Q(1,512),Q(15,64),Q(9,20),Q(15,32),Q(7,50),Q(1,320),48,Q(1,8)]
    rates=budget(*args)
    require(rates==(Q(20,21),Q(27,188),Q(2083,16000),Q(9,64)),"fixed exponents")
    print("PASS exponent family N>=13 and delta=1/8, overlap/radial/low/high",*[str(x) for x in rates])
    reject("replace angular frequency four by two",budget,*args,2)
    reject("use limiting rectangle height",budget,args[0],Q(1,4),*args[2:])
    reject("claim the endpoint 1/6",budget,*args[:-1],Q(1,6))
    reject("cut the logarithmic strip at pi/2",budget,*args[:3],Q(1,2),*args[4:])
    reject("insufficient integrations by parts",budget,*args[:6],40,args[7])



def gram_check(A):
    # Exact symmetric elimination. A zero diagonal forces the whole row zero.
    require(all(A[i][j]==A[j][i] for i in range(len(A)) for j in range(i)),
            "symmetric reflection matrix")
    b=[list(map(Q,row)) for row in A]
    rank=0
    while b:
        row=b[0]
        pivot=row[0]
        require(pivot>=0,"nonnegative reflection pivot")
        if not pivot:
            require(not any(row),"zero pivot with nonzero row")
            b=[r[1:] for r in b[1:]]
            continue
        rank+=1
        b=[[r[j]-r[0]*row[j]/pivot for j in range(1,len(r))] for r in b[1:]]
    return rank


def free_spin_moments(dims):
    sites=list(product(*(range(i) for i in dims)))
    masks={p:1<<i for i,p in enumerate(sites)}
    edges=[]
    for x in sites:
        for i in range(3):
            y=list(x)
            y[i]+=1
            if tuple(y) in masks:
                edges.append(masks[x] | masks[tuple(y)])
    # Weight 2^(number aligned), i.e. exp(2 beta)=2. Walsh transform
    # produces all unnormalized monomial expectations.
    def aligned(c,e):
        k=c & e
        return k==0 or k==e
    w=[1<<sum(aligned(c,e) for e in edges) for c in range(1<<len(sites))]
    for i in range(len(sites)):
        h=1<<i
        for a in range(0,len(w),2*h):
            for j in range(a,a+h):
                u,v=w[j],w[j+h]
                w[j],w[j+h]=u+v,u-v
    require(w[0]>0 and min(w)>=0,"ferromagnetic moments")
    require(all(w[x]==0 for x in range(len(w)) if bin(x).count('1')%2),
            "spin inversion")
    return sites,masks,edges,w


def reflected_case(data,normal,side,mirror):
    sites,masks,edges,w=data
    right=[p for p in sites if side(*p)]
    marks=[masks[x] for x in right]
    image={masks[x]:masks[mirror(*x)] for x in sites}
    require(all(image[image[b]]==b for b in image),"reflection involution")
    def reflect(m):
        return sum(v for u,v in image.items() if m & u)
    require(sorted(map(reflect,edges))==sorted(edges),"reflection isometry")
    side_mask=sum(marks)
    marks += [e for e in edges if e & side_mask==e]
    require(all(w[x]==w[reflect(x)] for x in marks),"reflected moments")
    def cov(x,y):
        return w[x^y]*w[0]-w[x]*w[y]
    require(all(cov(x,y)>=0 for x in marks for y in marks),"monomial covariance")
    A=[[cov(x,reflect(y)) for y in marks] for x in marks]
    rank=gram_check(A)
    require(rank>0,"nonzero mirror form")
    print("PASS exact centered spin and bond Gram matrix",normal,
          "size",len(A),"rank",rank,"states",len(w))


def check_boxes():
    box=free_spin_moments((3,3,2))
    reflected_case(box,"axial site",lambda x,y,z:x>=1,lambda x,y,z:(2-x,y,z))
    reflected_case(box,"diagonal site",lambda x,y,z:x>=y,lambda x,y,z:(y,x,z))
    reflected_case(box,"axial bond",lambda x,y,z:z>0,lambda x,y,z:(x,y,1-z))
    # Independent spins and sum of nearest neighbors. Full transverse sums
    # count pairs of offsets with a specified axial separation.
    steps=[tuple(s*(k==j) for k in range(3)) for j in range(3) for s in (-1,1)]
    a=[sum(u[0]-v[0]==i for u in steps for v in steps) for i in range(10)]
    require(a==[18,8,1]+[0]*7,"independent neighbor autocorrelation")
    require(a[0]*a[2]-a[1]**2==-46,"negative undelayed determinant")
    gram_check([[a[i+j+4] for i in range(3)] for j in range(3)])
    reject("ignore support delay for the neighbor sum",
           gram_check,[[a[i+j] for i in range(2)] for j in range(2)])
    print("PASS independent-spin support-delay witness, determinant -46")


def check_direction_test():
    # r^2 coefficient is one in either direction, r^4 coefficient differs.
    def coeff(n,k):
        return 2*Q((-1)**(k+1),factorial(2*k)*n**(k-1))
    require(coeff(1,1)==coeff(2,1)==1,"lattice dispersion quadratic")
    require(coeff(1,2)==Q(-1,12) and coeff(2,2)==Q(-1,24),"lattice dispersion quartic")
    reject("exact finite-scale isotropy of cubic dispersion",require,
           coeff(1,2)==coeff(2,2),"quartic coefficients differ")
    print("PASS axis/diagonal lattice dispersion test")


if __name__=="__main__":
    print("Block 9 | exact integer and rational checks | serial")
    test_residues()
    check_normals()
    family()
    check_boxes()
    check_direction_test()
    require(len(negatives)==9,"negative control count")
    print("PASS",len(negatives),"negative controls rejected")
    print("Scope: finite examples and algebra. The analytic estimates require review.")

