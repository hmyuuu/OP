"""Exact supplementary checks for PC-4740. No data files or network."""
from fractions import Fraction as Q
from itertools import product
from math import comb


class Poly:
    """Sparse multivariate polynomials over Z. Monomials are sorted tuples."""
    def __init__(self, c):
        if isinstance(c, dict):
            self.t = {m: v for m, v in c.items() if v}
        elif isinstance(c, str):
            self.t = {(c,): 1}
        else:
            self.t = {(): c} if c else {}

    def __add__(self, other):
        t = self.t.copy()
        for m, c in poly(other).t.items():
            t[m] = t.get(m, 0) + c
        return Poly(t)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.t.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        t = {}
        other = poly(other)
        for m, a in self.t.items():
            for n, b0 in other.t.items():
                k = tuple(sorted(m+n))
                t[k] = t.get(k, 0) + a*b0
        return Poly(t)

    __rmul__ = __mul__

    def __eq__(self, other):
        return self.t == poly(other).t


def poly(x):
    return x if isinstance(x, Poly) else Poly(x)


I = range(3)


def vec(name):
    return tuple(Poly(name+str(i)) for i in I)


def mat(name):
    return tuple(vec(name+str(j)) for j in I)


def add(*xs):
    return tuple(map(sum, zip(*xs)))


def mul(c, x):
    return tuple(c*a for a in x)


def sub(x, y):
    return add(x, mul(-1, y))


def dot(x, y):
    return sum(a*b0 for a, b0 in zip(x, y))


def cross(x, y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in I)


def transpose(a):
    return tuple(zip(*a))


def mv(a, x):
    return tuple(dot(r, x) for r in a)


def trace(a):
    return sum(r[i] for i, r in enumerate(a))


def curl(a):
    # a[component][direction]
    return tuple(a[i-1][i-2]-a[i-2][i-1] for i in I)


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def defects(mut=""):
    # Independent formal fields and independent first spatial derivatives.
    v, d, b, k, dtau = map(vec, ("v", "d", "b", "k", "T"))
    dv, dd, db = map(mat, ("V", "D", "B"))
    t = Poly("t")
    l, kd, kb = dot(k, v), dot(k, d), dot(k, b)
    xx = dot(v, v)+dot(d, d)+dot(b, b)+t*t-1  # twice S
    h, j = dot(d, v), dot(b, v)
    g = sub(mul(t, v), cross(d, b))
    vt = add(mv(dd, d), mv(db, b), mul(t, dtau), mul(kd, d),
             mul(kb, b), mul(t*t-(0 if mut == "gravity" else 1), k), mul(l, v))
    dt = add(mv(dv, d), mul(t, curl(db)), mul(kd, v), mul(t, cross(k, b)), mul(l, d))
    bt = add(mv(dv, b), mul(t if mut == "curl" else -t, curl(dd)),
             mul(kb, v), mul(-t, cross(k, d)), mul(l, b))
    tt = t*trace(dv)+(1 if mut == "lapse" else 2)*t*l
    ds = add(mv(transpose(dv), v), mv(transpose(dd), d),
             mv(transpose(db), b), mul(t, dtau))
    dh = add(mv(transpose(dd), v), mv(transpose(dv), d))
    dj = add(mv(transpose(db), v), mv(transpose(dv), b))
    dg = tuple(sub(add(mul(dtau[i], v), mul(t, vi)),
                   add(cross(di, b), cross(d, bi)))
               for i, (vi, di, bi) in enumerate(zip(transpose(dv), transpose(dd), transpose(db))))
    check(dot(v, vt)+dot(d, dt)+dot(b, bt)+t*tt ==
          dot(d, dh)+dot(b, dj)+t*trace(dg)+xx*l+2*(kd*h+kb*j+t*dot(k, g)), "S")
    check(dot(dt, v)+dot(d, vt) ==
          dot(d, ds)+dot(g, add(curl(db), cross(k, b)))+xx*kd+2*l*h, "H")
    check(dot(bt, v)+dot(b, vt) ==
          dot(b, ds)-dot(g, add(curl(dd), cross(k, d)))+xx*kb+2*l*j, "K")
    check(add(mul(t, vt), mul(tt, v), mul(-1, cross(dt, b)), mul(-1, cross(d, bt))) ==
          add(mul(t, ds), mul(trace(dv)+(2 if mut == "transport" else 3)*l, g),
              mul(-1, mv(transpose(dv), g)), mul(t*xx-dot(v, g), k)), "G")


def symbol(mut=""):
    a, b = Poly("a"), Poly("b")
    c = vec("c")
    r2 = a*a+b*b+dot(c, c)

    def op(x):
        v, d, h, t = x[:3], x[3:6], x[6:9], x[9]
        return (add(mul(a, d), mul(b, h), mul(t, c))
                + add(mul(a, v), cross(c, h))
                + add(mul(b, v), mul(1 if mut == "symbol" else -1, cross(c, d)))
                + (dot(c, v),))

    cols = tuple(op(tuple(int(i == j) for i in range(10))) for j in range(10))
    check(cols == transpose(cols), "symmetry")
    check(trace(cols) == 0, "trace")
    square = tuple(map(op, cols))
    check(trace(square) == 6*r2, "multiplicity")
    for x, y in zip(cols, square):
        check(op(y) == mul(r2, x), "cubic")


def constitutive(mut=""):
    # Numerators E W and H W, reducing W^2 before comparing.
    d, b = vec("D"), vec("B")
    p = cross(d, b)
    d2, b2, p2 = dot(d, d), dot(b, b), dot(p, p)
    w2 = 1+d2+b2+p2
    e = sub(mul(1+b2, d), mul(dot(d, b), b))
    h = sub(mul(1+d2, b), mul(dot(d, b), d))
    check(e == sub(d, cross(p, b)), "E")
    check(h == add(b, mul(-1 if mut == "Hsign" else 1, cross(p, d))), "H")
    check(cross(e, h) == mul(w2, p), "Poynting")
    check((1+b2)*w2-dot(e, e)-dot(e, b)*dot(e, b) == (1+b2)*(1+b2), "root")
    for i, j in product(I, repeat=2):
        delta = int(i == j)
        check(-e[i]*d[j]-b[j]*h[i]+(dot(b, h)-1-b2)*delta ==
              p[i]*p[j]-d[i]*d[j]-b[i]*b[j]-delta, "stress")


def material(mut=""):
    f, df, y = mat("f"), mat("df"), vec("Y")
    cof = tuple(cross(f[i-2], f[i-1]) for i in I)
    det = dot(f[0], cof[0])
    for i, j in product(I, repeat=2):
        check(dot(f[i], cof[j]) == int(i == j)*det, "cofactor")
    for j in I:
        # epsilon^{ijh} F_i (F_h . Y)
        u, w = f[j-1], f[j-2]
        lhs = sub(mul(dot(w, y), u), mul(dot(u, y), w))
        check(lhs == mul(-1 if mut == "pullback" else 1, cross(cof[j], y)), "curl pullback")
    a, v, n = vec("a"), vec("v"), Poly("N")
    ft = tuple(add(mul(n, df[i]), mul(dot(a, f[i]), v)) for i in I)
    jt = sum(dot(cof[i], ft[i]) for i in I)
    check(jt == n*sum(dot(cof[i], df[i]) for i in I)+det*dot(a, v), "Jacobian")
    d, b = vec("d"), vec("b")
    for col in f:
        check(dot(d, cross(col, v))-dot(col, cross(v, d)) == 0, "electric flux")
        check(dot(b, cross(col, v))-dot(col, cross(v, b)) == 0, "magnetic flux")


def surface(mut=""):
    # Multiply time and space fluxes by tau; use tau W=1.
    d, b, c, v = map(vec, ("d", "b", "c", "v"))
    t = Poly("tau")
    speed = dot(v, c)
    normal_time = speed if mut == "normal" else -speed
    check((1-t)*normal_time+speed == t*speed, "surface time")
    space = add(mul(normal_time, v), mul(speed, v), mul(-dot(d, c), d),
                mul(-dot(b, c), b), mul(t-t*t, c))
    expected = add(mul(-dot(d, c), d), mul(-dot(b, c), b), mul(t*(1-t), c))
    check(space == expected, "surface space")


def boosts(mut=""):
    # Rational velocities and directions on the sphere. B and E at
    # leading order are multiplied by sqrt(1-|V cross omega|^2).
    for a, b, h in product(range(-2, 3), range(-2, 3), range(4)):
        rr = a*a+b*b
        omega = (Q(2*a, 1+rr), Q(2*b, 1+rr), Q(1-rr, 1+rr))
        u = Q(h, 5)
        gamma = (1+u*u)/(1-u*u)
        v = mul(2*u/(1+u*u), (Q(2, 3), Q(-1, 3), Q(2, 3)))
        check(dot(omega, omega) == 1 and gamma*gamma*(1-dot(v, v)) == 1, "unit boost")
        scale = gamma*gamma/(1+gamma)
        m = add(omega, mul(scale*dot(v, omega), v))
        ht = -gamma*dot(v, omega)
        check(dot(m, m)-ht*ht == 1, "noncharacteristic")
        hh = cross(v, omega)
        lead = sub(mul(gamma, add(omega, mul(-1 if mut == "boost" else 1, cross(v, hh)))),
                   mul(scale*dot(v, omega), v))
        check(lead == mul(1/gamma, m), "boost D")
        bp = sub(mul(gamma, sub(hh, cross(v, omega))), mul(scale*dot(v, hh), v))
        check(bp == (0, 0, 0), "boost B")
        check(gamma*gamma*(1-dot(hh, hh)) == dot(m, m), "angular scale")
        check(sub(m, mul(gamma/(1+gamma)*dot(v, m), v)) == omega, "lab projection")


def wedge(mut=""):
    # Coefficients indexed by exponent of p in degree j+1.
    # Integral of (u+r+c(p-u))^j after expanding first in (r+c(p-u)).
    for j in range(25):
        for c in (Q(0), Q(3, 4) if mut == "slope" else Q(1, 2)):
            v = [Q(0)]*(j+2)
            for i in range(j+1):
                for k in range(j-i+1):
                    beta = Q(1, (i+k+1)*comb(i+k, i))
                    v[i+k+1] += comb(j, i)*comb(j-i, k)*c**k*beta
            for i, x in enumerate(v):
                cap = Q(comb(j+1, i), j+1)
                check(x == cap*(1-c**i)/(1-c), "integral identity")
                check(0 <= x <= 2*cap, "integral bound")
                # In K_c = partial_p - c partial_r the output is x^j.
                if i <= j:
                    check((i+1)*v[i+1]-c*(j+1-i)*v[i] == comb(j, i), "wedge equation")
            check(v[0] == 0, "wedge trace")


def corner(mut=""):
    # At rest average a quadratic by the six signed axes, exact by
    # reflection, coordinate permutation, and sum omega_i^2 = 1.
    a = vec("acc")
    gsum = (0, 0, 0)
    fsum = (0, 0, 0)
    eta = Poly("eta")
    e = (0, 0, 1)
    for i, sign in product(I, (-1, 1)):
        w = tuple(sign*int(i == j) for j in I)
        g = sub(mul(dot(w, a), w), a)
        # Incoming component satisfies i_t-i_r=g, i_t+i_r=g.
        twice_it = add(g, mul(-1 if mut == "match" else 1, g))
        twice_ir = sub(twice_it, mul(2, g))
        check(twice_ir == (0, 0, 0), "front match")
        gsum = add(gsum, twice_it)
        fsum = add(fsum, mul(1+eta*dot(w, e), w))
    check(gsum == mul(-8, a), "force derivative")
    check(fsum == mul(2*eta, e), "force")


def compatibility(mut=""):
    # Degree-j homogeneous polynomials in t,r, indexed by power of t.
    # Test that S_t=H_r, H_t=S_r with S+H on t=r and H on r=0
    # have no kernel. A condition on S+H at the wall instead leaves
    # an undetermined outgoing polynomial proportional to (t-r)^j.
    for j in range(1, 33):
        width = 2*(j+1)
        rows = []
        for i in range(j):
            for a, b in ((0, j+1), (j+1, 0)):
                rows.append({a+i+1: Q(i+1), b+i: Q(i-j)})
        rows.append({k: Q(1) for k in range(width)})
        wall = {width-1: Q(1)}
        if mut == "wall":
            wall[j] = Q(1)
        rows.append(wall)
        pivots = {}
        for row in rows:
            while row:
                k = min(row)
                if k not in pivots:
                    pivots[k] = {h: x/row[k] for h, x in row.items()}
                    break
                c = row[k]
                for h, x in pivots[k].items():
                    row[h] = row.get(h, 0)-x*c
                    if not row[h]:
                        del row[h]
        check(len(pivots) == width, "wall rank")


def main():
    checks = (constitutive, material, symbol, defects, surface, boosts, wedge,
              corner, compatibility)
    for fn in checks:
        fn()
        print("PASS", fn.__name__)
    controls = (
        (constitutive, "Hsign", "H"),
        (material, "pullback", "curl pullback"),
        (symbol, "symbol", "symmetry"),
        (defects, "gravity", "S"),
        (defects, "lapse", "S"),
        (defects, "curl", "S"),
        (defects, "transport", "G"),
        (surface, "normal", "surface time"),
        (boosts, "boost", "boost D"),
        (wedge, "slope", "integral bound"),
        (corner, "match", "front match"),
        (compatibility, "wall", "wall rank"),
    )
    for fn, change, expected in controls:
        try:
            fn(change)
        except AssertionError as err:
            check(str(err) == expected, "unexpected failure: " + str(err))
            print("REJECTED", change, "|", str(err))
        else:
            raise AssertionError("mutation survived: " + change)
    print(len(checks), "groups passed,", len(controls), "mutations rejected")
    print("Exact algebra and finite checks only. Analytic proof in proof.md.")


if __name__ == "__main__":
    main()

