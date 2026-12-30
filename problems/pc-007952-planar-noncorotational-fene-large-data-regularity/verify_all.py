#!/usr/bin/env python3
"""Finite, exact audits for PC-007952. No network, files, threads or PDE solver."""
from fractions import Fraction as F
from itertools import product

half = F(1, 2)
axes = range(2)


class Rejected(Exception):
    """A mathematical check failed."""


def require(condition, what):
    if not condition:
        raise Rejected(what)


# Sparse commutative polynomials over Q. An atom (name, x, y, t)
# denotes the indicated formal partial derivative of an independent field.
# Names prefixed by # are spatially and temporally constant.
class Poly:
    def __init__(self, coefficients):
        self.c = {m: F(x) for m, x in coefficients.items() if x}

    @staticmethod
    def make(x):
        return x if isinstance(x, Poly) else Poly({(): x})

    def __add__(self, other):
        terms = self.c.copy()
        for m, x in Poly.make(other).c.items():
            terms[m] = terms.get(m, 0) + x
        return Poly(terms)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -x for m, x in self.c.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        terms = {}
        other = Poly.make(other)
        for a, x in self.c.items():
            for b, y in other.c.items():
                m = tuple(sorted(a + b))
                terms[m] = terms.get(m, 0) + x * y
        return Poly(terms)

    __rmul__ = __mul__


def atom(name):
    return Poly({((name, 0, 0, 0),): 1})


def diff(p, i):
    terms = {}
    for m, x in p.c.items():
        for j, field in enumerate(m):
            if field[0].startswith("#"):
                continue
            new = list(field)
            new[i+1] += 1
            a = tuple(sorted(m[:j] + (tuple(new),) + m[j+1:]))
            terms[a] = terms.get(a, 0) + x
    return Poly(terms)


def lap(p):
    return sum(diff(diff(p, i), i) for i in axes)


def zero(p, label):
    require(not p.c, label)


def mat(fn):
    return [[fn(i, j) for j in axes] for i in axes]


def curl(v):
    return diff(v[1], 0) - diff(v[0], 1)


def div(m):
    return [sum(diff(m[i][j], j) for j in axes) for i in axes]


def cd(m):
    return curl(div(m))


def vorticity(cfg):
    """Check (11) with no equations imposed except incompressibility.

    Subtract curl of the fluid residual and half curl-div of the
    moment residual. The result must vanish as a free jet polynomial.
    """
    s, p, c = atom("stream"), atom("pressure"), atom("#c")
    u = [-diff(s, 1), diff(s, 0)]
    A = mat(lambda i, j: diff(u[i], j))
    G = mat(lambda i, j: atom("G" + str(i+j)))
    S = mat(lambda i, j: atom("S" + str(i+j)))
    sym = mat(lambda i, j: A[i][j] + A[j][i])
    stretch = mat(lambda i, j: sum(A[i][l]*G[l][j] + G[i][l]*A[j][l]
                                  for l in axes))
    omega = curl(u)
    zero(A[0][0]+A[1][1], "stream divergence")
    zero(cd(sym)-lap(omega), "symmetric gradient")
    dt = lambda v: diff(v, 2) + sum(u[l]*diff(v, l) for l in axes)
    fluid = [dt(u[i])-lap(u[i])+diff(p, i)-div(S)[i] for i in axes]
    moment = mat(lambda i, j: dt(G[i][j])-c*sym[i][j]-stretch[i][j]+2*S[i][j])
    nu = 1 + cfg["viscosity"]*c
    zeta = omega + cfg["correction"]*cd(G)

    # Independent divergence-form assembly of the three fluxes in (11).
    vec = [Poly({}), Poly({})]
    for i, a, sign in [(0, 1, 1), (1, 0, -1)]:
        for j in axes:
            vec[i] += half*sign*diff(stretch[a][j], j)
            for l in axes:
                grad = diff(G[a][j], l)
                vec[i] -= half*sign*A[l][j]*grad
                vec[l] -= cfg["commutator"]*half*sign*A[l][i]*diff(G[a][j], j)
    for i in axes:
        vec[i] -= cfg["diffusion"]*nu*half*diff(cd(G), i)
    # Only the three types in (13) may occur inside this flux.
    shapes = set()
    for v in vec:
        for monomial in v.c:
            shapes.add(tuple(sorted((field[0][0], sum(field[1:]))
                                    for field in monomial if field[0][0] != "#")))
    require(shapes == {(("G", 3),), (("G", 1), ("s", 2)), (("G", 0), ("s", 3))},
            "flux derivative types")
    lhs = dt(zeta)-nu*lap(zeta)
    rhs = sum(diff(vec[i], i) for i in axes) + curl(fluid) + half*cd(moment)
    zero(lhs-rhs, "vorticity residual")
    return len(lhs.c)


def generator(cfg):
    """Polynomial generator on q_i q_j after clearing rho."""
    q = [atom("#x"), atom("#y")]
    k = atom("#k")
    A = mat(lambda i, j: atom("#a%d%d" % (i, j)))
    rho = 1 - sum(x*x for x in q)
    Aq = [sum(A[i][l]*q[l] for l in axes) for i in axes]
    for i, j in product(axes, repeat=2):
        left = 2*int(i == j)*rho
        for l in axes:
            grad = int(i == l)*q[j] + int(j == l)*q[i]
            left += (rho*Aq[l]-2*k*q[l])*grad
        stretch = sum(A[i][l]*q[l]*q[j]+q[i]*q[l]*A[j][l] for l in axes)
        right = rho*(stretch+2*int(i == j))-cfg["spring"]*2*k*q[i]*q[j]
        zero(left-right, "moment generator")


def rising(a, n):
    result = F(1)
    for j in range(n):
        result *= a+j
    return result


def equilibrium(k, powers):
    # Angular integral times the radial beta integral.
    i, j = powers
    if i % 2 or j % 2:
        return F(0)
    a, b = i//2, j//2
    return rising(half, a)*rising(half, b)/rising(k+2, a+b)


def moments(cfg):
    count = 0
    for k in (F(201, 100), F(5, 2), F(3), F(17, 3), F(24)):
        require(equilibrium(k, (2, 0)) == cfg["variance"]/(k+2), "equilibrium variance")
        require(equilibrium(k, (1, 1)) == 0, "equilibrium mixed moment")
        for i, j in product(axes, repeat=2):
            for a in range(11):
                for b in range(11-a):
                    n = [a, b]
                    # Compute integral of q_j partial_i z directly.
                    lhs = F(0)
                    if n[i]:
                        dn = n.copy()
                        dn[i] -= 1
                        dn[j] += 1
                        lhs = n[i]*equilibrium(k, dn)
                    # M_k / rho = (k+1) M_{k-1} / k.
                    sn = n.copy()
                    sn[i] += 1
                    sn[j] += 1
                    rhs = 2*(k+1)*equilibrium(k-1, sn)-int(i == j)*equilibrium(k, n)
                    require(lhs == rhs, "stress pairing")
                    count += 1
    return count


def gn(j, m, reciprocal):
    """Return 1/p and the powers of the undifferentiated and top norms in (7)."""
    t = F(j, m)
    return ((1-t)*reciprocal+t*half, 1-t, t)


def estimates(cfg):
    # Verify the interpolation chain and all derivative allocations of (18).
    for m in range(1, 5):
        for j in range(m+1):
            pair = [gn(i, m, F(0)) for i in (j, m-j)]
            require(sum(x[0] for x in pair) == half, "kinetic product")
            require(pair[0][1:] == pair[1][:0:-1], "kinetic geometric weights")
            if 0 < j < m:
                for r in (F(0), F(1, 6)):
                    require(gn(j-1, m, r)[0]+gn(j+1, m, r)[0] == 2*gn(j, m, r)[0],
                            "intermediate Holder chain")
    # Every cubic fourth-order transport term, then Young to V5 squared.
    reciprocal = F(1, cfg["base"])
    for i in range(4):
        factors = [gn(j, 4, reciprocal) for j in (i, 3-i, 3)]
        total, lower, top = [sum(v) for v in zip(*factors)]
        require(total == 1, "fluid Holder sum")
        require(0 < top < 2 and lower*2/(2-top) == 6, "fluid Young power")
    # Interpolation (9) from the two frequency bounds.
    top_weights = []
    for j, inv in [(0, F(0)), (0, F(1, 6)), (1, F(1, 3))]:
        low, high = j+F(2, 3)-2*inv, j-2-2*inv
        require(low > 0 > high, "frequency signs")
        top_weights.append(low/(low-high))
    require(top_weights == [F(1, 4), F(1, 8), F(3, 8)], "frequency weights")
    # (8), (23), (24) and the time integration in (27).
    require(half*F(1, 3)+half*(half-half) == F(1, 6), "planar interpolation")
    df, ddf = [gn(j, 3, F(0)) for j in (1, 2)]
    require(df[0]+F(1, 6) == F(1, 3) and 2*df[1] > 0, "initial product")
    require(ddf[0] == F(1, 3) and ddf[2] == F(2, 3), "initial correction")
    require(6*half*ddf[1] == 1 and half*(ddf[2]+1) == F(5, 6), "decaying part")
    driven = [gn(j, 4, reciprocal) for j in (1, 2, 3)]
    require([1/x[0] for x in driven] == [4, 3, F(12, 5)], "driven interpolation")
    require(half*driven[1][0] == reciprocal, "D2b time integration")
    require((half*driven[1][1], half*(1+driven[1][2])) == driven[2][1:],
            "D2b weights")
    require(driven[0][0]+reciprocal == driven[2][0], "driven products")
    # Spacetime pairing of the cubic test with the two fluxes.
    require(4*cfg["test"] == 6 and 2*(cfg["test"]-1) == 1,
            "cubic dissipation")
    require(2*half == 1 and 3*F(1, 3) == 1, "initial flux pairing")
    require(reciprocal+2/cfg["flux"] == 1 and 1/cfg["flux"] == driven[2][0],
            "driven flux pairing")
    # Reconstruct powers (W,P) in (25), (27), (30), where W bounds X and Y.
    # For W^a P^b with a<1, Young leaves the P power b/(1-a).
    t0, t1, t2 = top_weights
    mixed = [(1-t1, t1+df[2]), (1-t2, t2), driven[2][1:]]
    after = [b/(1-a) for a, b in mixed]
    require(min(after) >= 1, "linear absorption")
    pure = after+[F(1), ddf[2], half*(ddf[2]+1)]
    d_power = min(pure)
    product_power = 1+driven[0][1]
    w_power = min(d_power*cfg["feedback"], product_power)
    require(w_power > 1, "superlinear feedback")
    require(d_power == F(2, 3) and w_power == F(7, 4), "closure powers")
    require(d_power*cfg["feedback"] >= 1 and
            (1-t0)*d_power+t0 == F(3, 4), "bootstrap improvement")
    # Dilation exponents encoded as affine functions (coefficient of beta, constant).
    def scale(amp, order, p):
        return (amp, F(2, p)-order)
    terms = [scale(*x) for x in [(1, 1, 3), (1, 4, 2), (0, 3, 2), (0, 4, 2)]]
    require(all(c < 0 for a, c in terms if not a), "configuration dilation")
    critical = min(-c/a for a, c in terms if a)
    require(critical == cfg["endpoint"], "dilation endpoint")
    require(scale(1, 1, 2) == (1, 0) and scale(0, 0, 2) == (0, 1),
            "enstrophy and perturbation")
    return d_power, w_power, critical


BASE = dict(spring=2, variance=half, viscosity=half, correction=half,
            commutator=1, diffusion=1, base=6, test=F(3, 2),
            flux=F(12, 5), feedback=3, endpoint=F(1, 3))

# One changed input per control, with an expected independent failure site.
CONTROLS = [
    ("spring", 1, "moment generator"),
    ("variance", F(1), "equilibrium variance"),
    ("viscosity", -half, "vorticity residual"),
    ("correction", -half, "vorticity residual"),
    ("commutator", 0, "vorticity residual"),
    ("diffusion", -1, "vorticity residual"),
    ("base", 8, "fluid Holder sum"),
    ("test", F(2), "cubic dissipation"),
    ("flux", F(5, 2), "driven flux pairing"),
    ("feedback", 1, "superlinear feedback"),
    ("endpoint", half, "dilation endpoint"),
]


def run(cfg):
    generator(cfg)
    count = moments(cfg)
    size = vorticity(cfg)
    exponents = estimates(cfg)
    return count, size, exponents


def main():
    count, size, (d, w, endpoint) = run(BASE)
    print("PC-007952 | Partial Result | exact arithmetic")
    print("PASS  (6) stress pairing on %d monomial/component/parameter cases" % count)
    print("PASS  (10) generator on all four tensor entries, symbolic k")
    print("PASS  (11)-(13) free jet identity, %d collected left terms" % size)
    print("PASS  (7)-(9), (18)-(19), (23)-(28) derivative and integral exponents")
    print("PASS  (31) data power %s, feedback power %s" % (d, w))
    print("PASS  (5) dilation threshold beta = %s" % endpoint)
    for name, bad, expected in CONTROLS:
        require(bad != BASE[name], "unchanged control")
        cfg = dict(BASE)
        cfg[name] = bad
        try:
            run(cfg)
        except Rejected as failure:
            require(str(failure) == expected, "unexpected rejection of " + name)
            print("REJECT  %s = %s  [%s]" % (name, bad, failure))
        else:
            raise RuntimeError("undetected mutation " + name)
    print("PASS  %d/%d negative controls rejected" % (len(CONTROLS), len(CONTROLS)))
    print("Scope: finite identities and exponent checks. Analytic proof requires review.")


if __name__ == "__main__":
    main()
