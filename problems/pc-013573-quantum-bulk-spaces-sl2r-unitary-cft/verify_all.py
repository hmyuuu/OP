"""Exact finite certificates for PC-13573. No file, network, or subprocess I/O."""
from fractions import Fraction as Q
from itertools import product, combinations


class Failed(Exception):
    pass


def check(condition, message):
    if not condition:
        raise Failed(message)


def rejects(name, operation, target):
    try:
        operation()
    except Failed as err:
        check(str(err) == target, "unexpected rejection")
        print("REJECTED  " + name + " [" + target + "]")
        return
    raise Failed("negative control accepted: " + name)


def phase(change=0, residue=0):
    # B is the formal variable i*A. A^2 = -B^2. A homogeneous quadratic
    # is determined by its values on basis vectors and their pair sums.
    basis = [tuple(Q(i == j) for j in range(6)) for i in range(6)]
    points = basis + [tuple(x+y for x, y in zip(u, v))
                      for u, v in combinations(basis, 2)]
    for m, a, d, e, ell, B in points:
        c, r = (a+d)/2, ell-e
        raw = (-(-2*m+r-c+B)**2 + (-m+r+c)**2
               + (m+e-a/2+d)**2 + (-m+ell-a+(d/2)+change*d)**2)
        K = (e-a/2+d)**2 - (4*c-2*B)*e
        L = (ell-a+d/2)**2 + (4*c-2*B)*ell
        split = -m*m + (-2*(a+d)+4*B)*m - B*B + 2*c*B + K + L
        check(raw == split, "phase")
        # Log moduli in units pi*A, evaluated at the two poles.
        check(-c - (-a/2) + d/2 + residue*a == 0, "residues")
    return len(points)


def endpoint(shift=0):
    # Row arguments in (21) are affine in U,V,z,a,d,B=iA,T=iq.
    # Verify on a spanning set, independently starting from (12).
    for k in range(7):
        U,V,z,a,d,B,T = (Q(k == j) for j in range(7))
        u,v,m,c = U-B/2,V+B/2,B-T,(a+d)/2
        raw = (u-v-m-c+B,u-v+c,z-u+m/2-a/2+d,
               z-u-m/2+a/2-B,z-v+m/2-d/2+B,z-v-m/2-a+d/2)

        def rows(X,Y):
            return (X-Y-c-B+T,X-Y+c-B,z-X-a/2+d+B-T/2,
                    z-X+a/2-B+T/2,z-Y-d/2+B-T/2,z-Y-a+d/2-B+T/2)
        check(raw == rows(U,V), "endpoint substitution")
        us = z+a/2+T/2
        vs = z-d/2-T/2 + shift*T
        _,den1,num2,den2,num3,den3 = rows(us,vs)
        check(den2 == -B and num3 == B, "crossed poles")
        check((num2-B,den3+B,den1+B) == (d-a-T,d-a+T,a+d+T), "pinches")
    # q/h is in (0,1/4). Affine inequalities on its closed hull
    # plus strictness in the interior put both poles inside the moves.
    for r in (Q(0), Q(1,4), Q(1,8)):
        chain = [-1,-r/2,-r/4,0,r/4,r/2,1]
        check(chain == sorted(chain) and (not r or len(set(chain)) == 7),
              "contour order")


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def reversal(wrong=False):
    # Affine exponents in (h1,h2,h3,h4,A^2); use the five directions.
    for k in range(5):
        a,b,c,d,L = [int(i == k) for i in range(5)]

        def powers(x,y,z,w):
            return L-z-w,L-y-z,12*L-4*(x+y+z+w)

        def delta(x,y):
            return tuple(i-j for i,j in zip(powers(*x),powers(*y)))

        shift = c+d-a-b
        check(delta((d,c,b,a),(a,b,c,d)) == (shift,0,0), "s reversal")
        other = (d,a,b,c) if not wrong else (d,c,b,a)
        check(delta(other,(a,d,c,b)) == (0,shift,0), "t reversal")


def cross(u, v):
    return tuple(u[i-2]*v[i-1] - u[i-1]*v[i-2] for i in range(3))


def cones(height=4, alter=0):
    # Arrangement in (m,t,E). Includes all breaks of the absolute values
    # and the plane selecting the segment to move. All cones are pointed
    # since m,t >= 0 and E has fixed sign. Each extreme ray lies on two
    # independent boundary planes. Test the rays in both orientations.
    normals = [(1,0,0), (0,1,0), (0,0,1), (1,0,1), (1,-1,1),
               (0,-1,1), (1,-1,0), (1,-1,2)]
    rays = set()
    for u, v in combinations(normals, 2):
        for sign in (-1, 1):
            ray = tuple(sign*x for x in cross(u, v))
            if not any(ray) or min(ray[:2]) < 0:
                continue
            scale = max(map(abs, ray))
            rays.add(tuple(Q(x, scale) for x in ray))
    tests = 0
    for m, t, E in sorted(rays):
        D = m-t
        F = E+D
        H = abs(E)+abs(F)-abs(D)
        U, V = m-abs(E+m)+abs(E), m-abs(F-m)+abs(F)
        check(U == 2*min(m, max(0,-E)), "U")
        check(V == 2*min(m, max(0,F)), "V")
        check(H >= 0, "triangle")
        # Every expression below is homogeneous linear in (A,epsilon)
        # for fixed ray and fixed ratios of contour heights to epsilon.
        for A, eps in [(8,1), (1,0)]:
            def cost(alpha, beta):
                raw = ((A+alpha-beta)*(m+t) + (beta-alpha)*t
                       - alpha*abs(E+m) + (A+alpha)*abs(E)
                       + (A-beta)*abs(F) + beta*abs(F-m) - 2*A*m)
                val = A*(abs(E)+abs(F)-D) + alpha*U - beta*V
                check(raw + alter*eps*m == val, "cost")
                return val
            initial = cost(-eps, eps)
            if D <= 0:
                check(initial >= (A-2*eps)*(abs(E)+abs(F))+A*abs(D), "left tail")
                tests += 1
            if D >= 0:
                check(initial >= (A-2*eps)*H-2*eps*D, "right tail")
                check(-m-t+D/4 <= -3*D/4, "first pole")
                for alpha, beta in product((-4*eps, 4*eps), repeat=2):
                    check(cost(alpha,beta) >= (A-8*eps)*H-8*eps*D, "vertical")
                if 2*E <= -D:
                    check(E+D/8 <= -3*D/8, "second pole")
                    check(cost(height*eps,eps) >= (A-2*eps)*H+2*eps*D, "segment")
                    tests += 1
                if 2*E >= -D:
                    check(F-D/8 >= 3*D/8, "third pole")
                    check(cost(-eps,-height*eps) >= (A-2*eps)*H+2*eps*D, "segment")
                    tests += 1
    return len(rays), tests


def strip(change=0):
    # Vertices for A=1, 0 <= sigma <= 2*eps <= 1. Strict on the
    # interior and on the open sigma=0 edge by affine interpolation.
    rows = []
    for sigma, eps in [(0,Q(0)), (0,Q(1,2)), (1,Q(1,2))]:
        pairs = [(1-2*eps-sigma, -2*eps),
                 (eps+Q(sigma,2), eps-Q(sigma,2)-1),
                 (1+Q(sigma,2)-eps, -eps-Q(sigma,2)+change*sigma)]
        rows.append([h for pair in pairs for h in pair])
        check(all(-1 <= h <= 1 for h in rows[-1]), "strip margin")
        check([u-v for u,v in pairs] == [1-sigma, 1+sigma, 1+sigma], "strip decay")
    for h in zip(*rows):
        check(-1 < (h[0]+h[1])/2 < 1, "open edge")


# A nontracial finite model, only for the algebraic identities. Real M_2
# with theta(x)=Tr(diag(1,4)x)/5 and Hilbert vectors x*sqrt(rho)
# in matrix notation (here * denotes multiplication). Use unscaled
# matrix units as coordinates for elements of the algebra.
indices = range(2)
pairs = tuple(product(indices, repeat=2))
weights = (1, 4)
units = [tuple(Q(u == v) for v in pairs) for u in pairs]


def mul(x,y):
    return tuple(sum(x[2*i+k]*y[2*k+j] for k in indices) for i,j in pairs)


def star(x):
    return tuple(x[2*j+i] for i,j in pairs)


def modular(x):
    return tuple(x[2*i+j]*Q(weights[i],weights[j]) for i,j in pairs)


def ip(x,y):
    return sum(x[2*i+j]*y[2*i+j]*Q(weights[j],5) for i,j in pairs)


def tau(x,y,z):
    return ip(star(x),mul(y,z))


def reflected(untwist=False):
    for x,y,u,v in product(units, repeat=4):
        adj = star(y) if untwist else modular(star(y))
        check(ip(mul(x,y),mul(u,v)) == ip(mul(star(u),x),mul(v,adj)), "reflected")
    for x,y,z in product(units, repeat=3):
        check(tau(x,y,z) == tau(y,z,modular(x)), "modular rotation")


def slices(drop=False, scale=Q(1)):
    # Rotate the group basis of the two actions identity and conjugation
    # by diag(1,-1). On each matrix unit W has a 2 by 2 orthogonal block.
    rot = ((Q(3,5),-Q(4,5)),(Q(4,5),Q(3,5)))
    def block(p,q,k):
        i,j = pairs[k]
        return rot[p][0]*rot[q][0] + (-1)**(i+j)*rot[p][1]*rot[q][1]

    def sl(p,q,x):
        return tuple(block(p,q,k)*x[k] for k in range(4))

    for p,q in pairs:
        for x in units:
            check(star(sl(p,q,x)) == sl(q,p,star(x)), "slice adjoint")
        for h,x,y in product(units, repeat=3):
            result = sum(tau(sl(p,r,h),sl(r,s,x),sl(s,q,y))
                         for r,s in pairs if not drop or s == r)
            check(result == (p == q)*tau(h,x,y), "slice contraction")

    # X for a unitary exchange matrix x. Coordinates normalized by
    # 1/sqrt(weight) (the common normalization sqrt(5) cancels).
    x = (Q(0),Q(1),Q(1),Q(0))
    norms = (1,2,1,2)
    coords = list(product(indices,range(4)))
    mat = [[5*tau(star(units[k]),sl(p,q,x),units[l])/(norms[k]*norms[l])
            for q,l in coords] for p,k in coords]
    cols = list(zip(*mat))
    for i,u in enumerate(cols):
        for j,v in enumerate(cols):
            check(dot(u,v) == (i == j), "unitary compression")
        check(dot(u,u) <= scale*scale, "finite bound")


def main():
    print("PC-13573 | exact finite certificates")
    print("PASS  phase and pole exponents: %d quadratic interpolation points" % phase())
    print("PASS  localization: %d extreme directions, %d branch checks" % cones())
    strip()
    print("PASS  complementary contours: 3 vertices and open boundary edge")
    endpoint()
    print("PASS  endpoint: 6 affine arguments, 2 crossed poles, 3 possible pinches")
    reflected()
    print("PASS  modular rotation and reflected contraction: 64 triples, 256 quadruples")
    slices()
    print("PASS  slice identities and sharp norm in an 8 by 8 compression")
    reversal()
    print("PASS  right-sector reversal: both sets of elliptic prefactor exponents")
    controls = [
        ("change kernel shift",lambda: phase(change=1),"phase"),
        ("change pole weight",lambda: phase(residue=1),"residues"),
        ("omit contour gain",lambda: cones(height=1),"segment"),
        ("alter exponential cost",lambda: cones(alter=1),"cost"),
        ("alter complementary height",lambda: strip(change=1),"strip decay"),
        ("reverse endpoint pole shift",lambda: endpoint(shift=1),"crossed poles"),
        ("drop modular twist",lambda: reflected(True),"reflected"),
        ("discard off-diagonal slices",lambda: slices(drop=True),"slice contraction"),
        ("underestimate matrix norm",lambda: slices(scale=Q(99,100)),"finite bound"),
        ("use s ordering for t",lambda: reversal(True),"t reversal"),
    ]
    for name, op, diagnostic in controls:
        rejects(name,op,diagnostic)
    print("PASS  %d/%d negative controls rejected" % (len(controls),len(controls)))
    print("Scope: exact algebra and inequalities only. Analytic arguments are in proof.md.")


if __name__ == "__main__":
    main()

