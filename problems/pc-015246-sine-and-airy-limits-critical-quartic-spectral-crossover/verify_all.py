"""Exact algebra checks for PC-015246. Standard library only, no input or I/O
other than deterministic text on stdout. See proof.md for the analytic proof.
"""
from fractions import Fraction as Q
from itertools import combinations


class FailedCheck(Exception):
    pass


def require(condition, label):
    if not condition:
        raise FailedCheck(label)


# Sparse Laurent polynomials over Q[a]/(a^3-2). Allow division only by a
# nonzero monomial. Tuples store the exponent of a first, reduced to 0,1,2.
symbols = "a w x p d y v z t q l s u h k j m A B C D r".split()
zero_power = (0,) * len(symbols)


class Poly:
    def __init__(self, c=0):
        if isinstance(c, dict):
            self.data = {key: value for key, value in c.items() if value}
        elif isinstance(c, Poly):
            self.data = c.data
        else:
            self.data = {zero_power: Q(c)} if c else {}

    def __add__(self, other):
        res = self.data.copy()
        for key, val in Poly(other).data.items():
            res[key] = res.get(key, 0) + val
        return Poly(res)

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -v for key, v in self.data.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __eq__(self, other):
        return self.data == Poly(other).data

    def __mul__(self, other):
        res = {}
        right = Poly(other).data
        for i, v in self.data.items():
            for j, u in right.items():
                key = tuple(a + b for a, b in zip(i, j))
                coeff = v * u
                if key[0] >= 3:
                    key = (key[0] - 3,) + key[1:]
                    coeff *= 2
                res[key] = res.get(key, 0) + coeff
        return Poly(res)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            if len(self.data) != 1:
                raise ArithmeticError("Expected one invertible monomial")
            (key, c), = self.data.items()
            q, r = divmod(key[0] * n, 3)
            return Poly({(r,) + tuple(i*n for i in key[1:]): c**n * Q(2)**q})
        if n == 0:
            return Poly(1)
        if n == 1:
            return self
        half = self ** (n // 2)
        return half * half * (self if n % 2 else 1)

    def __truediv__(self, other):
        return self * Poly(other)**-1

    def __rtruediv__(self, other):
        return self**-1 * other

    def diff(self, name):
        pos = symbols.index(name)
        if pos == 0:
            raise ValueError("a is algebraic")
        return Poly({k[:pos]+(k[pos]-1,)+k[pos+1:]: c*k[pos]
                     for k, c in self.data.items() if k[pos]})

    def coeff(self, name, power):
        pos = symbols.index(name)
        return Poly({k[:pos]+(0,)+k[pos+1:]: c
                     for k, c in self.data.items() if k[pos] == power})

    def through(self, name, power):
        pos = symbols.index(name)
        return Poly({k: c for k, c in self.data.items() if k[pos] <= power})


def var(name):
    i = symbols.index(name)
    return Poly({zero_power[:i]+(1,)+zero_power[i+1:]: Q(1)})


a, w, x, p, d, y, v, z, t, q, l, s, u, h, k, j, m, A, B, C, D, r = map(var, symbols)


def equal(actual, expected, label):
    require(actual == expected, label)


def mat(aa, ab, ba, bb):
    return ((Poly(aa), Poly(ab)), (Poly(ba), Poly(bb)))


def scale(c, M):
    return tuple(tuple(c*b for b in row) for row in M)


def add(*matrices):
    return tuple(tuple(sum(row) for row in zip(*rows)) for rows in zip(*matrices))


def product(M, N):
    return tuple(tuple(sum(xi*yi for xi, yi in zip(row, col)) for col in zip(*N))
                 for row in M)


def act(M, V):
    return tuple(sum(a*b for a, b in zip(row, V)) for row in M)


def derivative(M, op):
    return tuple(tuple(op(b) for b in row) for row in M)


def scales(bulk=2, edge=1):
    # c_n = 1+s*r/2 with r = n^(-2/3). CK constants use a^3=2.
    equal(a**3, 2, "cubic constant")
    equal((a**-2)**3, Q(1, 4), "CK spatial scale")
    cn = 1 + s*r/2
    equal((1-cn**2).coeff("r", 1), -s, "temperature shift")
    equal(-s/(2*a**-2), -s/a, "CK deformation")
    # l carries the factor pi/L. Use q as a formal copy of pi.
    zz = bulk*q*u*l/a**2
    phase = 4*zz**3/3 + zz/(a*l)
    equal(phase, q*u + 8*q**3*u**3*l**3/3, "bulk phase")
    # Here t represents sqrt(T), positive. Both signs give the same y.
    wy = t - y/(2*t)
    equal(edge*a*(a*t)*(a*t-a*wy), y, "edge reflection and scale")
    equal(t**2-wy**2, y-y**2/(4*t**2), "parabolic offset")
    equal(-wy.diff("y"), 1/(2*t), "edge Jacobian")


def pair(r_sign=1, speed=2):
    J, Z, X = mat(0, 1, -1, 0), mat(1, 0, 0, -1), mat(0, 1, 1, 0)
    O, L = mat(0, 0, 0, 0), mat(1, -1, 1, 1)
    Linv = scale(Q(1, 2), mat(1, 1, -1, 1))
    # d denotes q'(t) here. Check curvature before any substitution.
    def original(zz, tt, qq, dd):
        return (add(scale(4*zz*qq, Z), scale(4*zz**2+tt+2*qq**2, J),
                    scale(2*r_sign*dd, X)), add(scale(qq, Z), scale(zz, J)))

    P, R = original(z, t, q, d)

    def dt(b):
        return b.diff("t") + d*b.diff("q") + (t*q+2*q**3)*b.diff("d")

    equal(add(derivative(P, dt), scale(-1, derivative(R, lambda b: b.diff("z"))),
              product(P, R), scale(-1, product(R, P))), O, "Lax curvature")
    U = w**2 + x
    # p=a q(-aU), d now denotes p'(U).
    equal(a**3*((-a*U)*(p/a)+2*(p/a)**3), 2*(p**2-U)*p, "scaled PII")
    P, R = original(w/a, -a*U, p/a, -d/a**2)

    def rotate(M):
        return product(product(L, M), Linv)

    W = rotate(add(scale(1/a, P), scale(-speed*a*w, R)))
    Y = rotate(scale(-a, R))
    H = p**2-U
    equal(W, mat(d, H, -H, -d), "parabolic cancellation")
    equal(Y, mat(0, -p-w, w-p, 0), "transverse system")
    # g and f have a relative scaling -2w, and logarithmic derivatives
    # +/- 1/(2w) of their scalar multipliers.
    def gauge(M):
        return mat(M[0][0], -M[0][1]/(2*w), -2*w*M[1][0], M[1][1])

    M = add(gauge(W), mat(-1/(2*w), 0, 0, 1/(2*w)))
    N = gauge(Y)
    equal(M, mat(d-1/(2*w), -H/(2*w), 2*w*H, -d+1/(2*w)), "w gauge")
    equal(N, mat(0, (p+w)/(2*w), 2*w*(p-w), 0), "x gauge")

    def dx(b):
        return b.diff("x")+d*b.diff("p")+2*H*p*b.diff("d")

    def dw(b):
        return b.diff("w")+2*w*(d*b.diff("p")+2*H*p*b.diff("d"))

    equal(add(derivative(M, dx), scale(-1, derivative(N, dw)),
              product(M, N), scale(-1, product(N, M))), O, "scaled curvature")


def painleve(order, bias=0):
    cs = [Q(1)]
    for n in range(1, order+1):
        power = Q(1, 2)-3*(n-1)
        cubic = sum(cs[i]*cs[j]*cs[n-i-j] for i in range(n) for j in range(n)
                    if 0 <= n-i-j < n)
        cs.append((power*(power-1)*cs[-1] - 2*cubic)/4 + (bias if n == 1 else 0))
    # With w=sqrt(U), compute the unscaled ODE residual by differentiation.
    P = sum(c*w**(1-6*i) for i, c in enumerate(cs))
    P1 = P.diff("w")/(2*w)
    P2 = P1.diff("w")/(2*w)
    res = P2-2*(P**2-w**2)*P
    require(bool(res.data) and all(e[symbols.index("w")] <= 3-6*(order+1)
                                  for e in res.data), "PII residual order")
    equal(cs[1], Q(-1, 16), "first PII correction")
    equal(cs[2], Q(-73, 512), "second PII correction")
    equal((P**2-w**2).coeff("w", -4), Q(-1, 8), "H leading coefficient")
    return cs


def binomial(alpha, n):
    ans = Q(1)
    for i in range(n):
        ans = ans*(alpha-i)/(i+1)
    return ans


def airy_dx(poly):
    return poly.diff("x")+B*poly.diff("A")+x*A*poly.diff("B")


def transport(order, perturbation=0):
    # r=w^-2. S = p(w^2+x)/w. Independent termwise derivative for wp'.
    top = order+2
    cs = painleve(top//3)
    S, wp = Poly(), Poly()
    for i, c in enumerate(cs):
        alpha = Q(1, 2)-3*i
        for n in range(top-3*i+1):
            basis = c*x**n*r**(3*i+n)
            S += binomial(alpha, n)*basis
            wp += alpha*binomial(alpha-1, n)*basis
    equal((S.diff("x")/r-wp).through("r", top-1), 0, "derivative of p series")
    H = ((S**2-1)/r-x).through("r", order+1)
    wM = mat(wp-Q(1, 2), -H/2, 2*H/r, Q(1, 2)-wp)
    N = mat(0, (S+1)/2, 2*(S-1)/r, 0)
    equal(derivative(wM, lambda e: e.through("r", 0)), mat(0, 0, 0, 0),
          "integrable transport")
    equal(derivative(wM, lambda e: e.coeff("r", 1)),
          mat(-x/4, 0, Q(-1, 4), x/4), "M1")
    equal(derivative(N, lambda e: e.through("r", 0)), mat(0, 1, x, 0),
          "Airy orientation")
    series = (A, B)
    for n in range(1, order+1):
        rhs = act(wM, series)
        series = tuple(col - val.coeff("r", n)*r**n/(2*n)
                       for col, val in zip(series, rhs))
    f, g = series
    equal((f.coeff("r", 1), g.coeff("r", 1)), (x*A/8, (A-x*B)/8), "V1")
    # Check transverse Airy identities, independently of the recursion.
    f += perturbation*r**order*B
    for col, val in zip((f, g), act(N, (f, g))):
        equal((airy_dx(col)-val).through("r", order), 0, "transverse residual")
    for col, val in zip((f, g), act(wM, (f, g))):
        equal((-2*r*col.diff("r")-val).through("r", order), 0, "transport residual")
    # A,B are independent formal generators. Extract the transport matrix.
    unit = f.diff("A")*g.diff("B") - f.diff("B")*g.diff("A")
    equal(unit.through("r", order), 1, "transport determinant")

def blocks(mirror=1, shift=Q(1, 4), coupling=Q(1, 2)):
    # Let t = sqrt(T), suppress a common sqrt(pi/(2t)).
    # F_y=2t*h, G_y=-k, F_v=2t*j, G_v=-m in these units.
    wy, wv = t-y/(2*t), t-v/(2*t)
    Fy, Gy, Fv, Gv = 2*t*h, -k, 2*t*j, -m
    # Use the original two components, multiplied by sqrt(2).
    det = ((Fy+Gy)*(Gv-Fv) - (Gy-Fy)*(Fv+Gv))/2
    cross = ((Fy+Gy)*(-mirror)*(Gv-Fv) - (Gy-Fy)*(Fv+Gv))/2
    equal(det*(y-v), (4*t**2)*(wy-wv)*(h*m-k*j), "diagonal Jacobian")
    equal(cross, 4*t**2*(h*j-k*m/(4*t**2)), "reflected numerator")
    equal(coupling*(wy+wv), t*(1-(y+v)/(4*t**2)), "cross amplitude")
    # r = 1/T. First-order pullback of V0 and V1 using the Airy equation.
    def jet(y, A, B):
        offset = -shift*y**2*r
        f = A+offset*B+r*y*A/8
        g = B+offset*y*A+r*(A-y*B)/8
        return ((f*(1-y*r/4)).through("r", 1),
                (g*(1+y*r/4)).through("r", 1))

    hy, ky = jet(y, A, B)
    hv, kv = jet(v, C, D)
    numerator = hy*kv-ky*hv
    equal(numerator.coeff("r", 0), A*D-B*C, "Airy determinant")
    D1 = ((y*y+y*v+v*v)*A*C/4 - (y+v)*B*D/4 - (A*D+B*C)/8)
    equal(numerator.coeff("r", 1), (y-v)*D1, "edge correction D1")

    def dy(P):
        return P.diff("y")+B*P.diff("A")+y*A*P.diff("B")

    def dv(P):
        return P.diff("v")+D*P.diff("C")+v*C*P.diff("D")

    num = A*D-B*C
    equal(dy(num)+dv(num), -(y-v)*A*C, "translation derivative")
    equal(dy(-A*C)+dv(-A*C), -B*C-A*D, "second translation derivative")
    by, bv = -y**2/4, -v**2/4
    equal((by.diff("y")+bv.diff("v"))*(y-v)/2, by-bv, "pullback cancellation")
    equal(by*dy(num)+bv*dv(num)-(y-v)*(B*C+A*D)/8, (y-v)*D1,
          "marginal correction decomposition")


def bounds(upper=Q(1)):
    # Uniform Taylor remainder in (15). b=sqrt(1+x/w^2) in [2/3,3/2].
    # Enclose (b+2)/(2b(b+1)^2) by rational endpoint intervals.
    lo, hi = Q(2, 3), Q(3, 2)
    require(lo**2 <= Q(1, 2) and hi**2 >= 2, "root enclosure")
    equal(2*w*(1/w-1+(w*w-1)/2), (w-1)**2*(w+2), "inverse root remainder")
    require(0 < (lo+2)/(2*hi*(hi+1)**2)
            <= (hi+2)/(2*lo*(lo+1)**2) <= upper, "inverse root interval")
    # Algebraic domination for the integrable conjugation in (14).
    # sqrt(1+r^2) <= 1+r, 1+r^2 >= (1+r)^2/2, r>=0.
    equal((1+r)**2-(1+r*r), 2*r, "arsinh upper bound")
    equal(2*(1+r*r)-(1+r)**2, (r-1)**2, "integrable tail bound")
    # After writing r=y/T in [0,1/2], both statements are uniform:
    # (w_y^2-x_y)/T >= 1/8 and x_y/T >= 7r/8.
    equal((1-r/2)**2-(r-r*r/4)-Q(1, 8), (Q(1, 2)-r)*(7-2*r)/4,
          "transport range")
    equal(r-r*r/4-7*r/8, r*(Q(1, 2)-r)/4, "Airy decay range")
    equal(r-r*r/4-Q(7, 16), (r-Q(1, 2))*(Q(7, 2)-r)/4, "center range")


def determinant(rows):
    # Division-free subset dynamic programming, including singular matrices.
    n = len(rows)
    states = {0: 1}
    for row in rows:
        nxt = {}
        for mask, partial in states.items():
            for col in range(n):
                if mask & (1 << col):
                    continue
                sign = (-1)**bin(mask >> (col+1)).count("1")
                idx = mask | (1 << col)
                nxt[idx] = nxt.get(idx, 0) + sign*partial*row[col]
        states = nxt
    return states[(1 << n)-1]


def determinant_checks(sign=-1):
    # Formal 2+2 test with arbitrary entries (including nonsymmetric blocks).
    P = [[A, B], [C, D]]
    R = [[h, k], [j, m]]
    U, V = [x, y], [z, w]
    mixed = [P[i]+[r*U[i]*el for el in V] for i in range(2)]
    mixed += [[r*V[i]*el for el in U]+R[i] for i in range(2)]

    def rank_jet(M, u):
        return determinant([[e-r*u[i]*u[j] for j, e in enumerate(row)]
                           for i, row in enumerate(M)])

    left, right = rank_jet(P, U), rank_jet(R, V)
    equal(left.through("r", 1), left, "left rank-one affinity")
    equal(right.through("r", 1), right, "right rank-one affinity")
    equal(determinant(mixed), determinant(P)*determinant(R)
          + sign*r*r*left.coeff("r", 1)*right.coeff("r", 1), "mixed determinant")


def subsets(items):
    for n in range(len(items)+1):
        yield from combinations(items, n)


def finite_laws(factor=Q(-1, 4)):
    # Two nontrivial finite windows. Enumerate every configuration and use
    # exact inclusion-exclusion on every minor, with r formal. The test
    # includes empty blocks, distinct sizes and a singular principal minor.
    blocks = (((3, 1, -1), (1, 4, 0), (-1, 0, 2)), ((2, 2), (2, 2)))
    vals = (1, -2, 3, 2, -1)
    one, two = (0, 1, 2), (3, 4)

    def entries(i, j, joint):
        if (i < 3) != (j < 3):
            return r*vals[i]*vals[j]/2
        c = 0 if i < 3 else 1
        base = Q(blocks[c][i-3*c][j-3*c], 10)
        return Poly(base) if joint else base-r*vals[i]*vals[j]

    def law(window, joint):
        masses = {key: Poly() for key in subsets(window)}
        for inds in subsets(window):
            rho = determinant([[entries(i, j, joint) for j in inds] for i in inds])
            for key in subsets(inds):
                masses[key] += (-1)**(len(inds)-len(key))*rho
        equal(sum(masses.values()), 1, "total signed mass")
        return masses

    first, second = law(one, False), law(two, False)
    both = law(one+two, True)
    nonzero = 0
    for I, J in ((I, J) for I in first for J in second):
        conn = first[I].coeff("r", 1)*second[J].coeff("r", 1)
        nonzero += int(conn != 0)
        equal(both[I+J], first[I].coeff("r", 0)*second[J].coeff("r", 0)
              + factor*r**2*conn, "signed-law factor")
    require(nonzero >= 8, "nondegenerate signed-law test")
    return len(both), nonzero


def main():
    print("PC-015246 | beta = 2 | exact algebra verification")
    scales()
    print("PASS  quartic scaling, bulk phase, reflection, Jacobian")
    pair()
    print("PASS  both curvatures, parabolic transport, Airy gauge")
    painleve(10)
    print("PASS  Painleve II recurrence and ODE residual through c[10]")
    transport(10)
    print("PASS  both transport equations and unit determinant through w^(-20)")
    blocks()
    print("PASS  two kernel blocks, D1 and marginal correction")
    bounds()
    print("PASS  rational enclosures and uniform tail inequalities")
    determinant_checks()
    print("PASS  symbolic 2+2 determinant and rank-one affinity")
    count, effective = finite_laws()
    print(f"PASS  signed laws on {count} configurations ({effective} nonzero corrections)")
    controls = [
        ("halve bulk scale", lambda: scales(bulk=1), "bulk phase"),
        ("reverse edge orientation", lambda: scales(edge=-1), "edge reflection and scale"),
        ("flip q-prime sign", lambda: pair(r_sign=-1), "Lax curvature"),
        ("halve parabolic speed", lambda: pair(speed=1), "parabolic cancellation"),
        ("alter first PII coefficient", lambda: painleve(5, Q(1, 64)), "PII residual order"),
        ("perturb tenth vector", lambda: transport(10, 1), "transverse residual"),
        ("omit parity flip", lambda: blocks(mirror=-1), "reflected numerator"),
        ("double cross amplitude", lambda: blocks(coupling=1), "cross amplitude"),
        ("omit quadratic edge shift", lambda: blocks(shift=0), "edge correction D1"),
        ("shrink certified enclosure", lambda: bounds(Q(1, 2)), "inverse root interval"),
        ("flip determinant sign", lambda: determinant_checks(1), "mixed determinant"),
        ("double dependence term", lambda: finite_laws(Q(-1, 2)), "signed-law factor"),
    ]
    for name, test, expected in controls:
        try:
            test()
        except FailedCheck as exc:
            require(str(exc) == expected, "unexpected failure in " + name)
            print(f"REJECT  {name} [{expected}]")
        else:
            raise FailedCheck("negative control was accepted: " + name)
    print(f"PASS  all {len(controls)} negative controls rejected at the intended checks")
    print("Analytic estimates and limiting arguments are given in proof.md.")


if __name__ == "__main__":
    main()

