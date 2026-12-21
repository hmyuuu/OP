"""Exact certificates for the two magnetic-response bounds. No dependencies."""
import os
import sys

if not __debug__ or sys.flags.optimize:
    raise SystemExit("REFUSED: optimized Python (-O or -OO) is unsupported")
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"
if len(sys.argv) != 1:
    raise SystemExit("This verifier takes no arguments")

from fractions import Fraction as Q
from math import comb, factorial
from itertools import product


class Failure(Exception):
    pass


def check(test, label):
    if not test:
        raise Failure(label)


controls = []


def reject(label, test, *args):
    try:
        test(*args)
    except Failure as exc:
        print("REJECTED", label, "|", exc)
        controls.append(label)
    else:
        raise Failure("negative control escaped: " + label)


# Polynomials over the rationals, constant coefficient first.
def poly(seq):
    seq = list(map(Q, seq))
    while len(seq) > 1 and seq[-1] == 0:
        seq.pop()
    return tuple(seq) or (Q(0),)


one, X = poly([1]), poly([0, 1])


def add(*args):
    d = [Q(0)] * max(map(len, args))
    for p in args:
        for i, c in enumerate(p):
            d[i] += c
    return poly(d)


def scale(p, a):
    return poly(x*a for x in p)


def mul(*args):
    ans = one
    for p in args:
        new = [Q(0)]*(len(ans)+len(p)-1)
        for i, x in enumerate(ans):
            for j, y in enumerate(p):
                new[i+j] += x*y
        ans = poly(new)
    return ans


def power(p, n):
    check(n >= 0, "polynomial exponent")
    return mul(*([p]*n))


def deriv(p):
    return poly(i*p[i] for i in range(1, len(p)))


def value(p, x):
    t = Q(0)
    for c in reversed(p):
        t = t*x + c
    return t


def shift(p, x):
    return poly(sum(p[i]*comb(i,j)*x**(i-j) for i in range(j,len(p)))
                for j in range(len(p)))


def equal(p,q,label):
    check(poly(p) == poly(q),label)


# P and N use the positive powers of the reciprocal variable and of t.
P = {4:poly([0,0,Q(1,3),0,-1]),
     6:poly([0,0,Q(2,15),0,Q(-4,5),0,1])}
N = {4:poly([0,0,Q(1,3),0,Q(-1,6)]),
     6:poly([0,0,Q(2,15),0,Q(-2,15),0,Q(1,120)])}
D = {4:poly([3,21,21,3]), 6:poly([6,90,264,264,90,6])}
E = {4:poly([5,9,-9,-5]), 6:poly([12,78,66,-66,-78,-12])}
C = {4:Q(4,3), 6:Q(8,15)}


def laplace(j, n):
    check(n[0] == n[1] == 0 and all(x==0 for x in n[1::2]), "removable even kernel")
    equal([0]+[n[k]*factorial(k-1) for k in range(1,len(n))],P[j],"Laplace image")


def geometric_numerator(f, d):
    # Sum f(n)q^n = q A(q)/(1-q)^d. The tail vanishes by d-th differences.
    check(len(f) <= d and f[0] == 0, "finite-difference assumptions")
    coeff = [sum((-1)**i*comb(d,i)*value(f,k-i) for i in range(min(k,d)+1))
             for k in range(d+4)]
    check(not coeff[0] and not any(coeff[d:]), "Euler numerator degree")
    return poly(coeff[1:d])


def residues(j, d_poly, e_poly):
    # N(2in) is real. d/dn N(2in)=2iN'(2in).
    a = poly((-4)**(k//2)*v*(-1/C[j]) for k,v in enumerate(N[j]))
    b = scale(deriv(a),Q(1,2))
    equal(geometric_numerator(a,j+1), d_poly, "residue D")
    equal(geometric_numerator(b,j+1), e_poly, "residue E")
    check(min(d_poly)>0 and value(e_poly,1)==0, "initial ratio")
    lhs = add(mul(d_poly,d_poly),scale(mul(X,deriv(e_poly),d_poly),2),
              scale(mul(X,e_poly,deriv(d_poly)),-2))
    pos = poly([9,6,9] if j==4 else [36,72,72,72,36])
    check(min(pos)>0, "positive derivative factor")
    equal(lhs,mul(power(poly([1,-1]),j),pos), "positive kernel identity (7)")


H = poly([1,0,1])
L = {4:poly([0,0,-1,0,-1]),6:poly([0,0,Q(1,5),0,Q(6,5),0,1])}
M = {4:poly([0,Q(-2,3),0,-1]),6:poly([0,0,0,Q(13,15),0,1])}


def cotangent(j, l, m):
    moments = [None, X]
    for k in range(1,6):
        moments.append(scale(mul(H,deriv(moments[-1])),Q(1,k)))
    for offset, target in ((0,l),(1,m)):
        got = add(*(scale(moments[k-offset],P[j][k]) for k in range(2,j+1)))
        equal(got,target,"cotangent partial fractions")
    check(l[0]==m[0]==0, "residue vanishes at half shift")
    if j == 6:
        check(min(l+m)>=0, "positive cotangent region")
    # Substitute u=-1/z and multiply by z^j.
    def reverse(p):
        return poly(((-1)**k*p[k] if k<len(p) else 0) for k in range(j,-1,-1))
    r,s = reverse(l),reverse(m)
    a = poly([0,3,0,2] if j==4 else [0,15,0,13])
    b = poly([3,0,3] if j==4 else [15,0,18,0,3])
    check(b[0]>0 and min(b)>=0,"positive denominator")
    equal(mul(s,b),scale(mul(r,a),-1),"rational comparator")
    check(min(scale(r,-1 if j==4 else 1))>=0 and r[0]!=0,"sign of L")
    # Numerator over (1+z^2)*b^2 of derivative of signed difference.
    diff = add(mul(deriv(a),b),scale(mul(a,deriv(b)),-1))
    lhs = scale(add(mul(H,diff),scale(mul(b,b),-1)), 1 if j==4 else -1)
    rhs = scale(mul(power(X,j),H), 6 if j==4 else 48)
    equal(lhs,rhs,"arctangent derivative")
    check(min(rhs)>=0 and a[0]==0,"arctangent initial value and sign")


def shift_coefficients():
    # In the first quadrant 0<y<pi the reindexed terms have weights k+1.
    # Verify the affine interior weights symbolically and audit boundary terms.
    equal(add(scale(X,2),scale(poly([-1,1]),-1)),poly([1,1]),"positive shifts")
    equal(scale(poly([-1,1]),-1),poly([1,-1]),"negative shifts")
    for n in (1,2,5,29):
        c = {0:1}
        for i in range(1,n+1):
            for k,u in ((i,2*i),(i+1,-i),(-i-1,-i)):
                c[k] = c.get(k,0)+u
        check(all(c.get(k,0)==k+1 for k in range(-n,n+1)),"symmetric sum")
        check(c[n+1]==c[-n-1]==-n,"two vanishing boundary terms")


def ratio_constants(r, edge):
    # s6*s2 >= k*s4^2 from the minimum of c2*b^2 + c4*b + 1
    k = P[6][4]**2/(4*P[6][2])
    d = -P[6][4]/(2*P[6][2])
    check(d == 3 and k==Q(6,5),"scale minimum")
    check(k*2*240/12**2==r, "sixth derivative conversion")
    check(-P[4][2]/P[4][4]/4==edge, "edge conversion in units of pi squared")
    # At a6^2 = 2*chi2/(-chi4), the two lower-order terms give -4*chi4^2/chi2.
    check(240*(P[6][4]/24+P[6][2]/8)==-4, "sixth-order defect")
    check(P[4][2]/2==Q(1,6) and 4*6*6*P[4][4]/12==-12, "edge defect")


def symbolic():
    for j in (4,6):
        laplace(j,N[j])
        residues(j,D[j],E[j])
        cotangent(j,L[j],M[j])
    shift_coefficients()
    ratio_constants(4,Q(1,12))
    print("PASS two Laplace images, residue sums, factored kernel signs")
    print("PASS image shifts, cotangent and arctangent identities, ratio constants")
    reject("wrong sixth Laplace coefficient",laplace,6,add(N[6],power(X,4)))
    reject("lost double-pole derivative",residues,4,D[4],scale(E[4],Q(1,2)))
    reject("wrong odd partial fraction",cotangent,6,L[6],scale(M[6],-1))
    reject("sixth ratio 401/100",ratio_constants,Q(401,100),Q(1,12))
    reject("edge factor 1/13",ratio_constants,4,Q(1,13))



def atan_bounds(m,b):
    a = sum(Q((-1)**k,(2*k+1)*b**(2*k+1)) for k in range(m))
    c = a + Q((-1)**m,(2*m+1)*b**(2*m+1))
    return min(a,c), max(a,c)


def pi_bounds():
    def double(t):
        return 2*t/(1-t*t)
    # tan(4 atan(1/5) - atan(1/239)) = 1 on the principal branch.
    t = double(double(Q(1,5)))
    s = Q(1,239)
    check((t-s)/(1+t*s)==1 and 4*Q(1,5)<1,"Machin identity")
    m = 16
    a,b = atan_bounds(m,5)
    c,d = atan_bounds(m,239)
    lo,hi = 16*a-4*d,16*b-4*c
    err = Q(16,33*5**33)+Q(4,33*239**33)
    check(hi-lo==err and 3<lo<hi<4, "arctangent brackets")
    return lo,hi


def decimals(x,y,k=12):
    def make(n):
        i,j = divmod(n,10**k)
        return str(i)+"."+str(j).zfill(k)
    a,b = x*10**k,y*10**k
    return "["+make(a.numerator//a.denominator)+", "+make(-(-b.numerator//b.denominator))+"]"


def chebyshev(counts):
    check(len(counts)==9 and counts==counts[::-1], "spin inversion")
    # Z(ih) = counts[4]+2 sum counts[4-j] T_j(cos(2h)).
    T = [one,X]
    for i in range(2,5):
        T.append(add(scale(mul(X,T[-1]),2),scale(T[-2],-1)))
    p = add(poly([counts[4]]),*(scale(T[j],2*counts[4-j]) for j in range(1,5)))
    check(value(p,1)==sum(counts) and len(p)==5, "partition polynomial")
    return p


def root_certificate(p,l,r):
    check(-1<l<r<1, "root bracket endpoints")
    check(value(p,l)<0<value(p,r),"sign change")
    check(min(shift(p,l)[1:])>0,"increasing to right of lower endpoint")


def isolate(p):
    # For a real-rooted polynomial with positive leading coefficient,
    # all shifted coefficients are positive iff the point exceeds the top root.
    # The output bracket is independently checked by root_certificate.
    l,r = Q(-1),Q(1)
    for _ in range(80):
        x = (l+r)/2
        if min(shift(p,x))>0:
            r=x
        else:
            l=x
    if value(p,l)==0:
        l -= Q(1,2**79)
    root_certificate(p,l,r)
    return l,r


def cos_bounds(t):
    check(0 <= t <= 3,"cosine range")
    # The tail is alternating and decreasing from the first omitted term.
    s = Q(1)
    term = Q(1)
    for k in range(1,17):
        term *= -t*t/((2*k-1)*(2*k))
        s += term
    return s-term*t*t/(33*34),s


def angle(l,r):
    a,b = Q(0),Q(3,2)
    check(cos_bounds(2*b)[1] < l, "initial angle")
    for _ in range(36):
        t = (a+b)/2
        lo,hi = cos_bounds(2*t)
        if lo > r:
            a=t
        elif hi < l:
            b=t
        else:
            break
    check(cos_bounds(2*a)[0] > r and cos_bounds(2*b)[1] < l and
          b-a < Q(1,10**10),"certified first-zero angle")
    return a,b


def cube_counts(w):
    edges = [(a,a ^ (1<<i)) for i in range(3) for a in range(8) if not (a & (1<<i))]
    check(len(edges)==12 and len(set(edges))==12,"cubic cell edges")
    c = [0]*9
    for spins in product((-1,1),repeat=8):
        aligned = sum(spins[a]==spins[b] for a,b in edges)
        c[spins.count(1)] += w**aligned
    # Independent two-layer enumeration using the square transfer factor.
    ring = list(product((-1,1),repeat=4))
    def score(s):
        return sum(s[i]==s[(i+1)%4] for i in range(4))
    d = [0]*9
    for a,b in product(ring,repeat=2):
        n = score(a)+score(b)+sum(u==v for u,v in zip(a,b))
        d[a.count(1)+b.count(1)] += w**n
    check(c==d, "independent face transfer")
    return c


def cumulants(c):
    def moment(k):
        return Q(sum(w*(2*i-8)**k for i,w in enumerate(c)),sum(c))
    v,f,s = moment(2),moment(4),moment(6)
    a,b,d = v,f-3*v*v,s-15*f*v+30*v**3
    # Independent log derivatives from moment recursion.
    cumul = [0]
    for n in range(1,7):
        cumul.append(moment(n)-sum(comb(n-1,k-1)*cumul[k]*moment(n-k)
                                   for k in range(1,n)))
    check(cumul[2::2]==[a,b,d],"moment-cumulant recursion")
    return a/8,b/8,d/8


def sixth_endpoint(R,lower):
    check(R>=lower,"independent-spin sixth ratio")


def edge_endpoint(B,upper):
    check(B<=upper,"independent-spin edge")


def finite_tests():
    pl,ph=pi_bounds()
    bound_l,bound_h=pl**2/12,ph**2/12
    check(bound_h < Q(822468,10**6), "outward rounding")
    print("PASS pi^2/12 in",decimals(bound_l,bound_h,17))
    for w in (1,2,3,5,9):
        c = cube_counts(w)
        u,v,z = cumulants(c)
        p = chebyshev(c)
        check(u>=1+3*Q(w-1,w+1) and -v>=2*u*u,"susceptibility and repeated-mark bound")
        check(v<0 and z>0,"magnetic signs")
        A=v*v/(u*z)
        if w==1:
            equal(p,scale(power(poly([1,1]),4),16),"independent polynomial")
            check((u,v,z)==(1,-2,16) and A==Q(1,4),"independent-spin test")
            print("PASS cube exp(2 beta)=1 exact A=1/4, theta=pi/2, B=pi^2/12")
            reject("improve R lower endpoint past 4",sixth_endpoint,1/A,Q(4001,1000))
            reject("improve B upper endpoint below 0.822",edge_endpoint,bound_l,Q(822,1000))
            continue
        l,r = isolate(p)
        a,b = angle(l,r)
        Bl,Bh = a*a*(-v)/(6*u),b*b*(-v)/(6*u)
        check(0<A<Q(1,4) and 0<Bl<Bh<bound_l,"strict coupled bounds")
        check(4*b*b/(pl*pl) < -2*u/v < 1,"scale order")
        print("PASS cube exp(2 beta)="+str(w),"A",decimals(A,A),
              "theta",decimals(a,b),"B",decimals(Bl,Bh))
        if w==2:
            reject("wrong largest-root bracket",root_certificate,p,(l+r*3)/4,r)
            corrupted = list(c)
            corrupted[1] += 1
            reject("broken spin inversion",chebyshev,corrupted)


if __name__ == "__main__":
    print("Block 8 | serial | exact integers and rational arithmetic")
    symbolic()
    finite_tests()
    check(len(controls)==9,"negative control count")
    print("PASS",len(controls),"negative controls rejected")
    print("Scope: exact algebra and finite spin checks. Analytic steps require review.")

