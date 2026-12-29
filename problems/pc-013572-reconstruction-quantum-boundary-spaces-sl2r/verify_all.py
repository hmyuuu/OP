#!/usr/bin/env python3
"""Exact finite checks for PC-13572. No files, network, threads, or dependencies."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import gcd


class Failure(Exception):
    pass


def check(condition, reason):
    if not condition:
        raise Failure(reason)


def phase(mutation=""):
    # Equality of homogeneous quadratic forms follows on e_i and e_i + e_j.
    tests = 0
    for n in (1, 2):
        for indices in combinations(range(6), n):
            s, u, v, w, d, t = (int(i in indices) for i in range(6))
            squares = (w+d-2*s+t, s-w-d-u-v, s-w-u+v,
                       s-d+u-v, u-v-s, u-v+s)
            signs = [-1, 1, 1, 1, -1, -1]
            if mutation == "ratio":
                signs[-1] = 1
            actual = sum(sign*x*x for sign, x in zip(signs, squares))
            expected = (-3*s*s + 4*t*s - 2*s*(u+v) + (u+v)**2 - t*t
                        + w*w + 4*u*w - 2*t*w + d*d + 4*v*d - 2*t*d)
            if mutation == "mixed":
                expected -= 2*u*v
            check(actual == expected and sum(signs) == 0, "phase identity (23)")
            tests += 1
    # x+R/2-u/2 and y-R/2+v/2 after the change in (14)
    for idx in range(7):
        R, lam, z, u, v, w, d = (F(i == idx) for i in range(7))
        s = R + lam
        x = z + (u-s)/2 + w
        y = z - (v-s)/2 - d
        check(x+R/2-u/2 == z+w-lam/2 and y-R/2+v/2 == z-d+lam/2,
              "profile centers (22)")
        check(x-y-(u+v)/2-s == w+d-2*s and
              z-x-u/2+v+s/2 == s-w-u+v and
              -x+y-(u+v)/2 == s-w-d-u-v and
              -z+y+u-v/2+s/2 == s-d+u-v, "product coordinates (14)")
    check(F(1, 2) - F(-1, 2) == 1, "relative-coordinate Jacobian")
    # Isolate the second moments in the two reversed ordered columns.
    # Full basis and polarization for the quadratic map c = x + i y.
    for x,y in ((1,0), (0,1), (1,1)):
        diag = x*x+y*y
        real, imag = x*x-y*y, -2*x*y
        check((diag+real, diag-real, -imag) == (2*x*x,2*y*y,2*x*y),
              "reversed column covariance")
    return f"{tests} phase polarizations, 7 coordinate tests and 3 covariance tests"


class Lin(tuple):
    """Linear forms in independent formal variables."""
    def __add__(self, other):
        return Lin(x+y for x, y in zip(self, other))

    def __neg__(self):
        return Lin(-x for x in self)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, n):
        return Lin(n*x for x in self)

    __rmul__ = __mul__

    def __truediv__(self, n):
        return self * F(1, n)


def basis(n):
    return [Lin(int(i == j) for i in range(n)) for j in range(n)]


def beta(mutation=""):
    # Compare multisets of S arguments modulo S(t) S(-t) = 1.
    t, s, u, v, h, x, y = basis(7)  # t = ia; h is position x_0
    zero = t*0

    def factors(args):
        out = Counter()
        for arg in args:
            check(arg != zero, "nonconstant sine argument")
            key = max(arg, -arg)
            out[key] += 1 if key == arg else -1
        return {k: v for k, v in out.items() if v}

    def integral(A, B):
        check(sum(A+B, zero) == 4*t, "beta balance")
        return [a+b-t for a in A for b in B]

    def vertex(r, U=u, V=v, H=h, X=x, Y=y):
        return [H-X-(r+U)/2+V+t, H-Y-(r+V)/2+2*t, X-Y-(U+V)/2+r+t,
                -H+X-(r+U)/2, -H+Y-(r+V)/2+U-t, -X+Y-(U+V)/2]

    A = [-x-u/2+v+s/2, -y-v/2+s/2+t, -h-s]
    B = [x-u/2+s/2+t, y+u-v/2+s/2, h-s+2*t]
    # Opposite slopes in (14) pair up. These sums give the three
    # absolute rates at an imaginary output and real input labels.
    w, d = x-u/2+s/2, -y-v/2+s/2
    m = w+d
    pairs = ((w+t,s-w-u+v), (d+t,s-d+u-v), (m-2*s+t,s-m-u-v))
    check([(p+r)[:2] for p,r in pairs] == [(1,1),(1,1),(1,-1)],
          "pairing decay rates")
    ext = [u-v-s, -u+v-s, 2*s-t, x-y-(u+v)/2-s+t, -x+y-(u+v)/2]
    if mutation == "pairing":
        ext[2] = -ext[2]
    check(factors(integral(A, B) + ext) == factors(vertex(s)), "beta pairing")
    A = [-x-(s+u)/2+v+t, -y-(s+v)/2+2*t, -h+t+s]
    B = [x-(s+u)/2, y-(s+v)/2+u-t, h+t+s]
    ext = [-t-2*s, x-y-(u+v)/2+s+t, -x+y-(u+v)/2]
    ratio = [v-u-s, u-v-s]
    if mutation == "reflection":
        ratio[0] = -ratio[0]
    check(factors(integral(A, B) + ext) == factors(vertex(-s)+ratio),
          "beta reflection")
    shift = t if mutation == "kms" else 2*t
    check(factors(vertex(v, s, u, y-shift, h, x)) == factors(vertex(s)),
          "cyclic shift")
    # Reversal after complex conjugation changes labels to their negatives
    # in the barred variables and sends each S argument z to -bar(z).
    reverse = [Lin(c if i == 0 else -c for i, c in enumerate(arg))
               for arg in vertex(s)]
    check(factors(reverse) == factors(vertex(-v, -u, -s, y, x, h)), "reality")
    return "2 balanced beta substitutions, 3 decay rates, cyclic shift and reversal"


def compact(mutation=""):
    # Verify affine inequalities on all corners of the closed parameter cube.
    # Strictness for the half-open cube follows by positive weight at the origin.
    for alpha, beta, gamma in product((0, 1), repeat=3):
        A = 1+alpha+beta-gamma
        B = 1+gamma+beta-alpha
        T, L = alpha+gamma-beta-1, -1-beta
        rates = [1-alpha-beta+gamma, 1-beta-gamma+alpha, 1-alpha-gamma+beta]
        gaps = [A, B, 2+L, -L, L+A+B, B-T]
        gaps.extend(x+y for x, y in combinations(rates, 2))
        check(min(gaps) >= 0 and L <= T and -A-B == 2*L, "compact contours")
        if alpha == beta == gamma == 0:
            check(min(gaps) > 0, "strict contour margin")
        for sign, target in ((1, L), (-1, T)):
            height2 = 2*target+2*beta-alpha-gamma
            if mutation == "endpoint" and sign < 0:
                height2 = -2-alpha-gamma
            check(2*sign+alpha+gamma+sign*height2 == 0, "frequency cancellation")
    # Coincident periods. Group representations by their exact integer sum.
    count = 0
    for r, s in product(range(1, 6), repeat=2):
        if gcd(r, s) != 1:
            continue
        number = [sum((n-r*j) % s == 0 for j in range(n//r+1))
                  for n in range(61)]
        for n, m in product(range(31), repeat=2):
            if number[n] and number[m]:
                check(number[n+m] >= number[n]+number[m]-1, "residue cancellation")
                count += 1
    return f"8 affine corners, both frequency signs, {count} pole multiplicity cases"


def envelope(mutation=""):
    # Enumerate every finite intersection and every recession direction.
    lines = [(1, 0, 0), (1, 0, 1), (0, 1, 0), (0, 1, 1), (1, 1, 1), (1, 1, 2)]
    vertices = set()
    for (a,b,c), (r,s,t) in combinations(lines, 2):
        det = a*s-b*r
        if det:
            vertices.add((F(c*s-b*t, det), F(a*t-c*r, det)))
    check(len(vertices) == 6 and all(min(w,d) >= 0 and w+d <= 2
                                     for w,d in vertices), "triangle subdivision")
    for L, B, G, h in basis(4):
        def cost(w, d, s):
            m = w+d
            return (L*abs(w)+(L-h)*(abs(d)+abs(m-2*s))
                    +(-B-G+h)*abs(s-m)+(G-B)*abs(s-w)+(B-G+h)*abs(s-d)
                    -(2*L-B-G)*s + (h*s if mutation == "height" else 0))
        expected = {(0,0):0, (0,1):2*(G-h), (1,0):2*B, (1,1):0,
                    (0,2):0, (2,0):2*h}
        for w, d in vertices:
            check(cost(w,d,1) == expected[w,d], "vertex weights")
        for (x,y), val in zip(((1,0),(0,1),(1,-1)), (2*(L-B),2*(L-G),2*L)):
            for sign in (1,-1):
                check(cost(sign*x,sign*y,0) == val, "recession rates")
    return "6 vertices and 6 oriented rays as identities in 4 parameters"

def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def det3(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0])
            + a[2]*(b[0]*c[1]-b[1]*c[0]))


@lru_cache(None)
def line(rows):
    # Null direction of three homogeneous equalities in four variables.
    ray = Lin((-1)**j * det3(*(r[:j]+r[j+1:] for r in rows)) for j in range(4))
    div = gcd(*ray)
    if not div:
        return None
    check(all(dot(r,ray) == 0 for r in rows), "cofactor direction")
    return Lin(x//div for x in ray)


def rays(inequalities):
    # Every cone here is pointed since s,w,d >= 0 and the sign of q is fixed.
    rows = sorted(set(row for row in inequalities if any(row)))
    result = set()
    for triple in combinations(rows, 3):
        v = line(triple)
        if v is not None:
            for r in (v,-v):
                if all(dot(row,r) >= 0 for row in rows):
                    result.add(r)
    return result


def stationary(mutation=""):
    # Exhaust all closed sign regions and active subsets, including s=0.
    w,d,s,q = basis(4)
    m = w+d
    faces = (w,d,2*s-m)
    normals = ((1,0),(0,1),(1,1))
    zero = w*0
    cones = nonzero = nrays = 0
    for ew,ed,em in product((-1,1), repeat=3):
        signs = [ew*(s-w), ed*(s-d), em*(s-m)]
        W = w+2*s-m-signs[2]-signs[0]
        D = d+2*s-m-signs[2]-signs[1]
        # Twice each phase gradient on the triangle.
        g = W
        h = D + (2*q if mutation == "carrier" else -2*q)
        for mask in range(8):
            active = [j for j in range(3) if mask & (1 << j)]
            if len(active) == 3:
                # All face equations force w=d=s=0. The normal cone is
                # the positive quadrant, as for active set {0,1}.
                continue
            conditions = [s, *faces, *signs] + [-faces[j] for j in active]
            if not active:
                conditions.extend([g,-g,h,-h])
            elif len(active) == 1:
                a, b = normals[active[0]]
                conditions.extend([a*h-b*g,b*g-a*h,a*g+b*h])
            else:
                (a,b),(c,e) = [normals[j] for j in active]
                det = a*e-b*c
                check(abs(det) == 1, "transverse face normals")
                conditions.extend([det*(e*g-c*h),det*(a*h-b*g)])
            for extra, qp, sp in (([q], q, s+q), ([-q,s+q], zero, s+q),
                                  ([-s-q,-q], zero, zero)):
                cones += 1
                extreme = rays(conditions+extra)
                if not extreme:
                    continue
                nonzero += 1
                nrays += len(extreme)
                Y, Z2 = s-w-d, s-2*w
                graphs = [(s-Y-qp, Z2-s),
                          (s-q+Y, Z2-s-2*Y),
                          (s+Y, Z2-2*sp+(2 if mutation == "third" else 3)*s)]
                # Both defining linear equations of ONE graph must vanish
                # on ALL rays of this cone. This certifies its whole span.
                check(any(all(dot(r,u) == dot(r,v) == 0 for r in extreme)
                          for u,v in graphs), "stationary graph inclusion")
    check(cones == 168 and nonzero > 0, "cone enumeration")
    return f"{cones} sign/face cones, {nonzero} nonzero, {nrays} ray incidences"


def main():
    print("PC-13572 | exact finite certificates")
    for test in (phase, beta, compact, envelope, stationary):
        print(f"PASS {test.__name__} | {test()}")
    controls = [
        (phase, "ratio", "phase identity (23)"),
        (phase, "mixed", "phase identity (23)"),
        (beta, "pairing", "beta pairing"),
        (beta, "reflection", "beta reflection"),
        (beta, "kms", "cyclic shift"),
        (compact, "endpoint", "frequency cancellation"),
        (envelope, "height", "vertex weights"),
        (stationary, "carrier", "stationary graph inclusion"),
        (stationary, "third", "stationary graph inclusion"),
    ]
    for test, change, expected in controls:
        try:
            test(change)
        except Failure as error:
            check(str(error) == expected, "unexpected reason for rejection")
            print(f"EXPECTED FAIL {test.__name__}/{change} | {error}")
        else:
            raise Failure(f"undetected mutation {change}")
    print(f"PASS | {len(controls)} of {len(controls)} negative controls rejected")
    print("Scope | finite identities and polyhedral cases only")


if __name__ == "__main__":
    main()
