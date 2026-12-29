"""Exact finite checks for PC-015752. No files, network, floats or random inputs.

The universal and measure-theoretic arguments are in proof.md.
Matrices are tuples of rows, with column vectors represented by one-column
matrices. All division in the calculation is over the rationals.
"""

from fractions import Fraction as Q
from itertools import product


class Rejected(Exception):
    pass


def require(ok, key):
    if not ok:
        raise Rejected(key)


def mat(n, m, fun):
    return tuple(tuple(Q(fun(i, j)) for j in range(m)) for i in range(n))


def eye(n):
    return mat(n, n, lambda i, j: i == j)


def scale(t, a):
    return tuple(tuple(t * v for v in row) for row in a)


def tr(a):
    return tuple(zip(*a))


def add(a, b, t=1):
    require((len(a), len(a[0])) == (len(b), len(b[0])), "shape")
    return tuple(tuple(x + t*y for x, y in zip(u, v)) for u, v in zip(a, b))


def mul(a, *args):
    for b in args:
        require(len(a[0]) == len(b), "product shape")
        cols = tr(b)
        a = tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in cols)
                  for row in a)
    return a


def block(a, b, c, d):
    return tuple(x+y for x, y in zip(a, b)) + tuple(x+y for x, y in zip(c, d))


def eliminate(a):
    n = len(a)
    m = [list(row + r) for row, r in zip(a, eye(n))]
    det = Q(1)
    for j in range(n):
        k = next((i for i in range(j, n) if m[i][j]), None)
        if k is None:
            return Q(0), None
        if k != j:
            m[j], m[k] = m[k], m[j]
            det = -det
        pivot = m[j][j]
        det *= pivot
        m[j] = [x/pivot for x in m[j]]
        for i in range(n):
            if i != j and m[i][j]:
                v = m[i][j]
                m[i] = [x-v*y for x, y in zip(m[i], m[j])]
    return det, tuple(tuple(row[n:]) for row in m)


def det(a):
    return eliminate(a)[0]


def inv(a):
    value, b = eliminate(a)
    require(value != 0, "invertibility")
    return b


def psd(a):
    """Schur complement with exact handling of a zero pivot."""
    if a != tr(a):
        return False
    while a:
        p = a[0][0]
        if p < 0 or (not p and any(a[0])):
            return False
        if p:
            a = tuple(tuple(row[j] - row[0]*a[0][j]/p
                            for j in range(1, len(a))) for row in a[1:])
        else:
            a = tuple(row[1:] for row in a[1:])
    return True


def ge(a, b):
    return psd(add(a, b, -1))


def riccati(a, t):
    return mul(a, inv(add(eye(len(a)), a, t)))


def interface(m, k, mutation=""):
    """m=d-1. Local incidence in a frame with incoming velocity e_0."""
    d = m+1
    I = eye(d)
    u = mat(d, 1, lambda i, j: i == 0)
    E = mat(d, m, lambda i, j: i == j+1)
    z = (1, 4, 23, 2, 9, 1009, 7)[k % 7]
    c, s = Q(2*z, z*z+1), Q(z*z-1, z*z+1)
    n = mat(d, 1, lambda i, j: -c if i == 0 else s if i == 1+k % m else 0)
    proj = add(I, mul(n, tr(n)), -1)
    R = add(I, mul(n, tr(n)), -2)
    a = mat(d, 1, lambda i, j: Q((3*i + k) % 7 - 3, 3))
    K = mul(proj, add(I, mul(a, tr(a))), proj)
    P = mul(add(I, mul(u, tr(n)), 1/c), E)
    require(mul(tr(n), P) == mat(1, m, lambda i, j: 0), "impact plane")
    require(mul(tr(E), P) == eye(m), "impact projection")
    require(mul(R, R) == I and mul(tr(n), n) == eye(1), "reflection")
    factor = 1 if mutation == "lost cosine" else c
    S = scale(2*factor, mul(tr(P), K, P))
    # Differentiate specular reflection in ambient coordinates independently.
    dn = mul(K, P)
    dvel = add(scale(2*c, dn), mul(n, tr(u), dn), -2)
    require(dvel == mul(R, E, S), "ambient reflection derivative")
    require(ge(S, scale(2*c, eye(m))), "positive jump")
    # A nontrivial orthogonal change from the reflected to the next frame.
    w = mat(m, 1, lambda i, j: 1 + (i+k) % 3)
    O = add(eye(m), mul(w, tr(w)), -2/mul(tr(w), w)[0][0])
    require(mul(tr(O), O) == eye(m), "orthogonal frame")
    return Q(3+k % 4, 3), c, S, O


def backward(data, terminal, mutation=""):
    B = terminal
    for t, c, S, O in reversed(data):
        D = add(mul(tr(O), B, O), S, -1 if mutation == "wrong sign" else 1)
        require(ge(D, scale(2*c, eye(len(S)))), "reverse addition")
        B = riccati(D, t)
        require(psd(B) and ge(scale(1/t, eye(len(B))), B), "reverse slope")
    return B


def path(m, count, offset, mutation=""):
    data = [interface(m, offset+i, mutation) for i in range(count)]
    I = eye(m)
    Z = scale(0, I)
    # Full derivative in (transverse position, velocity) coordinates.
    F = eye(2*m)
    sym = block(Z, I, scale(-1, I), Z)
    C = None
    prod_det = Q(1)
    geom = Q(1)
    elapsed = Q(0)
    for t, c, S, O in data:
        elapsed += t
        flight = block(I, scale(t, I), Z, I)
        kick = block(O, Z, mul(O, S), O)
        F = mul(kick, flight, F)
        require(mul(tr(F), sym, F) == sym, "flux form")
        C = scale(1/t, I) if C is None else riccati(C, t)
        require(ge(C, scale(1/elapsed, I)), "incoming curvature")
        prod_det *= det(add(C, S)) / (1 if mutation == "missing denominator" else det(C))
        C = mul(O, add(C, S), tr(O))
        geom *= 1 + 2*c
    A = tuple(row[:m] for row in F[:m])
    B = tuple(row[m:] for row in F[:m])
    G = tuple(row[:m] for row in F[m:])
    D = tuple(row[m:] for row in F[m:])
    require(abs(det(D)) == prod_det, "pencil determinant")
    require(det(B) != 0, "point source has full position rank")
    slope = backward(data, Z, mutation)
    require(mul(D, slope) == G, "terminal direction constraint")
    J = add(A, mul(B, slope), -1)
    # Reverse position growth with minimum flight 1, curvature 1.
    W = max(geom, 1 + 2*count*data[-1][1])
    require(ge(I, scale(W*W, mul(tr(J), J))), "two expansion bounds")
    other = backward(data, add(I, data[0][2]))
    gap = add(other, slope, -1)
    require(psd(gap) and ge(scale(1/elapsed, I), gap), "prefix squeeze")
    require(det(add(A, mul(B, other))) != 0, "sheet transversality")
    # Oblique plane with |v.e|=3/5. Velocity derivative is P0^{-t}.
    P0 = mat(m, m, lambda i, j: (Q(3, 5) if i == 0 else 1) if i == j else 0)
    pblock = mul(D, inv(tr(P0)))
    qblock = mul(G, P0)
    plane = mul(tr(P0), slope, P0)
    require(abs(det(pblock)) == prod_det * Q(5, 3), "oblique area")
    require(mul(pblock, plane) == qblock, "oblique slope")
    return pblock, qblock, plane


def pair(m, count, mutation=""):
    # Two different central pencils and independent center derivatives.
    D, G, U = path(m, count, 0)
    H, K, minus_T = path(m, count, 2)
    X, _, _ = path(m, count, 1)
    Y, _, _ = path(m, count, 3)
    # Negative orientation has derivative -D in original p coordinates.
    direct = abs(det(block(mul(inv(X), G), scale(-1, mul(inv(X), D)),
                           mul(inv(Y), K), mul(inv(Y), H))))
    angle = add(U, minus_T, -1 if mutation == "slope difference" else 1)
    predicted = abs(det(D)*det(H)*det(angle)/(det(X)*det(Y)))
    require(direct == predicted and direct > 0, "intersection Jacobian")
    # Exact affine intersection inside an asymmetric disk.
    v = mat(m, 1, lambda i, j: Q((-1)**i, 3+i))
    residual = scale(Q(1, 37), mul(angle, v))
    displacement = mul(inv(angle), residual)
    require(displacement == scale(Q(1, 37), v), "asymmetric intersection")



def differential(m, mutation=""):
    I = eye(m)
    _, _, A, _ = interface(m, 1)
    _, _, B, _ = interface(m, 2)
    require(mul(A, B) != mul(B, A), "noncommuting data")
    t = Q(7, 5)
    W = inv(add(I, A, t))
    # Differentiate (I+tA)L=A in two independent directions.
    dA = mul(W, B) if mutation == "one inverse" else mul(W, B, W)
    L = riccati(A, t)
    require(add(mul(add(I, A, t), dA), mul(B, L), t) == B, "slope differential")
    require(mul(add(I, A, t), L, L) == mul(A, L), "time differential")
    require(ge(scale(1/(1+2*Q(8, 17)*t)**2, I), mul(W, W)), "forcing multiplier")


def grazing(m, mutation=""):
    I = eye(m)
    # For J=0 at a tangent line, solve n.V + II(u,u) a'=0.
    K = Q(7, 3)
    nrow = mat(1, m, lambda i, j: j == 0)
    shift = scale((1 if mutation == "tangent sign" else -1)/K, nrow)
    require(add(nrow, shift, K) == scale(0, nrow), "grazing pencil")
    for left, right in product((Q(1, 19), Q(3), Q(127, 11)), repeat=2):
        a = -left
        b = right
        F = block(I, scale(a, I), I, scale(b, I))
        require(det(F) == (b-a)**m > 0, "two-sided times")
    # Exact sphere sections. Closest approach offset is quadratic in cosine.
    for k in (2, 3, 29, 1000003):
        c = Q(2*k, k*k+1)
        impact = Q(k*k-1, k*k+1)
        require(c*c + impact*impact == 1 and
                c*c/2 <= 1-impact <= c*c, "stationary offset")


class Poly(dict):
    """Integer polynomials in commuting indeterminates, indexed by sorted letters."""
    def __add__(self, other):
        result = Poly(self)
        for key, value in other.items():
            result[key] = result.get(key, 0) + value
            if not result[key]:
                del result[key]
        return result

    def __sub__(self, other):
        return self + Poly({k: -v for k, v in other.items()})

    def __mul__(self, other):
        result = Poly()
        for k, v in self.items():
            for j, w in other.items():
                key = "".join(sorted(k+j))
                result = result + Poly({key: v*w})
        return result


def scalar_identities(mutation=""):
    # Clear positive denominators. Each indeterminate is nonnegative.
    one = Poly({"": 1})
    a, b, t, s, z = [Poly({key: 1}) for key in "abtsz"]
    # L_t(a+b)-L_t(a) = b/[(1+ta)(1+t(a+b))] <= L_t(b).
    left = (a+b)*(one+t*a)-a*(one+t*(a+b))
    require(left == b, "slope increment")
    slack = b*(one+t*a)*(one+t*(a+b))-left*(one+t*b)
    require(slack and all(v > 0 for v in slack.values()), "slope increment bound")
    # A flight by t after distance s, with scalar curvature b at the origin.
    # This is the induction step for both the prefix error and linear growth.
    denominator = one+s*b+t*b
    if mutation == "reset distance":
        denominator = one+t*b
    require(denominator == one+(s+t)*b, "distance telescope")
    # Starting the next step with extra slope a cannot reduce the lower bound.
    num = b+a*(one+s*b)
    den = one+s*b+t*num
    require(num*denominator-b*den == a*(one+s*b)*(one+s*b), "order step")
    # Geometric summation: z encodes the partial sum weight (1+b)^(-n).
    # (1-z)/(1-1/(1+b)) increases by z at the next step.
    require((one+b-z)-(one-z)*(one+b) == b*z, "geometric induction")


def recurrence(mutation=""):
    # Each bit is one visited free interval, numbered from the mark backwards.
    # Put the certified hits on exits or entries. Extra hits have tiny cosines.
    n = 9
    alpha, cstar = Q(1, 3), Q(3, 5)
    ratio = 1+alpha*cstar
    examined = 0
    for bits in product((0, 1), repeat=n):
        for side in (0, 1):
            hits = [cstar if bits[j+side] else Q(1, 1000+j)
                    for j in range(n-1)]
            rank = 0
            geometric = Q(1)
            mass = Q(0)
            weights = []
            for j, visit in enumerate(bits):
                if j:
                    geometric *= 1+alpha*hits[j-1]
                linear = 1+alpha*j*hits[0] if j else Q(1)
                if visit:
                    rank += 1
                    W = max(geometric, linear)
                    exponent = rank if mutation == "extra return" else rank-1
                    require(W >= ratio**exponent, "return exponent")
                    mass += 1/W
                    weights.append(W)
            require(mass <= ratio/(ratio-1)*(1-ratio**(-rank)), "rank integral")
            # Integrate the actual counting step function over |t|<=1.
            breaks = sorted({Q(0), Q(1)} | {1/w for w in weights})
            integral = sum((b-a)*sum(b*w <= 1 for w in weights)
                           for a, b in zip(breaks, breaks[1:]))
            require(integral == mass, "rescaled tube integral")
            examined += 1
    # Rank alone need not control the time index. A fixed earlier reflection
    # forces linear growth in arbitrarily long gaps with small other cosines.
    for j in (10, 100, 1000, 10**7):
        c = Q(1, 7)
        W = 1+alpha*j*c
        if mutation == "lost linear term":
            W = 1+alpha*c
        require(Q(1, 2)*W > 1 or j <= 1/(alpha*c), "index cutoff")
    return examined


def reject(label, expected, fn):
    try:
        fn(label)
    except Rejected as e:
        require(str(e) == expected, "wrong rejection for "+label)
        print("REJECTED | "+label+" | "+str(e))
    else:
        raise RuntimeError("undetected mutation "+label)


def main():
    print("PC-015752 | exact finite checks | rational arithmetic")
    print("The analytic proof requires independent review.")
    scalar_identities()
    print("PASS | polynomial identities | slope increments, distance, order, geometric sum")
    cases = 0
    for m in (2, 3, 4):
        grazing(m)
        differential(m)
        for steps in (1, 3, 6, 9):
            pair(m, steps)
            cases += 4
        print("PASS | d="+str(m+1)+" | grazing, optics, slopes, angular and pair Jacobians")
    print("PASS | "+str(cases)+" pencils | lengths 1,3,6,9 | oblique sections")
    print("PASS | "+str(recurrence())+" return patterns with side | tube integrals and index cutoffs")
    tests = [
        ("lost cosine", "ambient reflection derivative", lambda s: interface(2, 1, s)),
        ("wrong sign", "reverse addition", lambda s: path(2, 3, 0, s)),
        ("missing denominator", "pencil determinant", lambda s: path(2, 3, 0, s)),
        ("slope difference", "intersection Jacobian", lambda s: pair(2, 3, s)),
        ("one inverse", "slope differential", lambda s: differential(2, s)),
        ("tangent sign", "grazing pencil", lambda s: grazing(3, s)),
        ("reset distance", "distance telescope", scalar_identities),
        ("extra return", "return exponent", recurrence),
        ("lost linear term", "index cutoff", recurrence),
    ]
    for test in tests:
        reject(*test)
    print("PASS | all positive checks | "+str(len(tests))+" of "+str(len(tests))+" negative controls rejected")


if __name__ == "__main__":
    main()

