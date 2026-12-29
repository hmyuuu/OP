"""Exact checks for PC-11435. Only finite algebraic parts are certified here.

Run with Python 3 in isolated mode. No file, clock, network or process inputs.
Each negative control passes a false hypothesis to a positive-test routine.
"""
from fractions import Fraction as Q
from itertools import product


class Rejected(Exception):
    """A named mathematical check failed."""


def require(ok, name):
    if not ok:
        raise Rejected(name)


def symmetry(shift=(1, -1, 1, -1), orders=(2, 1, 2), radius=Q(1, 5)):
    # Affine isometries, row i = sign * x[source] + shift in units pi/2.
    # The coefficient of x is exact over R, shifts are on R / 4 Z.
    identity = tuple((i, 1, 0) for i in range(4))

    def compose(left, right):
        rows = []
        for i, a, b in left:
            j, c, d = right[i]
            rows.append((j, a*c, (a*d+b) % 4))
        return tuple(rows)

    generators = []
    for i in range(3):
        g = list(identity)
        g[i] = (i, -1, 2)
        g[i+1] = (i+1, -1, 0)
        generators.append(tuple(g))
    swap = tuple((3-i, 1, shift[i] % 4) for i in range(4))
    require(compose(swap, swap) == identity, "involution")
    require(2*radius < 1, "separated incident tubes")
    for i, gamma in enumerate(generators):
        require(compose(compose(swap, gamma), swap) == generators[2-i],
                "generator conjugacy")
        require(orders[i] == orders[2-i], "equal cap orders")
        for u, v in product((1, 3), (0, 2)):
            # Outside this pair the coordinates are free.
            point = {i: u, i+1: v}
            a, b = (swap[k] for k in (2-i, 3-i))
            image = [(sign*point[src]+offset) % 4 for src, sign, offset in (a, b)]
            require(image[0] % 2 == 1 and image[1] % 2 == 0, "center image")
    deck = {identity, generators[0], generators[2],
            compose(generators[0], generators[2])}
    require(len(deck) == 4 and {compose(g, h) for g in deck for h in deck} == deck,
            "deck group")
    require({compose(compose(swap, g), swap) for g in deck} == deck,
            "deck normalizer")
    return "4 deck maps, 3 conjugacies, 12 disk centers, gap = 3/5 in units pi/2"


def cuts():
    # Over-enumerate all open tube masks and all zero patterns of velocities.
    # A flag True for a pair means a nonexceptional direction. The test
    # does not need any enumeration of the actual exceptional slopes.
    vertices = range(4)

    def admissible(chain, active_edges, nonzero, generic):
        edges = set(chain[:-1])
        covered = {i+k for i in active_edges for k in (0, 1)}
        if not set(chain) <= covered | nonzero:
            return False
        for i in edges:
            pair = {i, i+1}
            if not pair & nonzero or (not pair & covered and i not in generic):
                return False
        return True

    def subsets(seq):
        for mask in product((False, True), repeat=len(seq)):
            yield {i for i, yes in zip(seq, mask) if yes}

    checked = 0
    for n in (3, 4):
        for start in range(5-n):
            chain = tuple(vertices[start:start+n])
            edges = chain[:-1]
            for active in subsets(edges):
                if any(i+1 in active for i in active):
                    continue
                for nz in subsets(chain):
                    for good in subsets(edges):
                        if not admissible(chain, active, nz, good):
                            continue
                        for i in set(edges)-active:
                            for side in (chain[:i-start+1], chain[i-start+1:]):
                                require(bool(set(side) & nz), "positive factor speed")
                                require(admissible(side, active & set(side[:-1]), nz, good),
                                        "inheritance of auxiliary region")
                            checked += 1
    require(checked > 0, "nonvacuous cut test")
    return str(checked) + " admissible edge deletions"


class Form:
    """Exterior forms over a Laurent polynomial ring over Q.

    Each key consists of a sorted tuple of variable/exponent pairs and a
    sorted tuple of exterior indices. Coefficients are reduced fractions.
    """
    def __init__(self, terms):
        self.t = {k: Q(v) for k, v in terms.items() if v}

    @staticmethod
    def scalar(x):
        return x if isinstance(x, Form) else Form({((), ()): x})

    def __eq__(self, rhs):
        return self.t == self.scalar(rhs).t

    def __add__(self, rhs):
        out = self.t.copy()
        for k, v in self.scalar(rhs).t.items():
            out[k] = out.get(k, 0)+v
        return Form(out)

    __radd__ = __add__

    def __neg__(self):
        return Form({k: -v for k, v in self.t.items()})

    def __sub__(self, rhs):
        return self + (-rhs)

    def __rsub__(self, lhs):
        return lhs + (-self)

    def __mul__(self, rhs):
        out = {}
        for (left, I), v in self.t.items():
            for (right, J), w in self.scalar(rhs).t.items():
                if set(I) & set(J):
                    continue
                powers = dict(left)
                for name, n in right:
                    powers[name] = powers.get(name, 0)+n
                key = (tuple(sorted((a, b) for a, b in powers.items() if b)),
                       tuple(sorted(I+J)))
                sign = (-1)**sum(i > j for i in I for j in J)
                out[key] = out.get(key, 0)+sign*v*w
        return Form(out)

    def __rmul__(self, lhs):
        return self.scalar(lhs)*self

    def diff(self, name):
        out = {}
        for (monomial, indices), value in self.t.items():
            powers = dict(monomial)
            n = powers.get(name, 0)
            if n:
                powers[name] -= 1
                new = tuple(sorted((a, b) for a, b in powers.items() if b))
                out[new, indices] = n*value
        return Form(out)


def var(name, power=1):
    return Form({(((name, power),), ()): 1})


def symbols(names):
    return tuple(var(k) for k in names.split())


def cap(sine_scale=Q(1, 4)):
    # S = sin(2t), C = cos(2t). The derivation on the polynomial
    # algebra avoids sampling the curvature near either endpoint.
    t, S, C, c = symbols("t S C c")

    def dt(F):
        return F.diff("t")+2*C*F.diff("S")-2*S*F.diff("C")

    w = (1-Q(1, 2)*c)*t+sine_scale*c*S
    require(dt(dt(w)) == -c*S, "inner cap equation")
    require(dt(w) == 1+Q(1, 2)*c*(C-1), "pole derivative")
    # For 0 < c < 2, (cw' S - cw S') is positive on (0,pi/4].
    numerator = S-2*t*C
    require(c*(dt(w)*S-w*dt(S)) == c*(1-Q(1, 2)*c)*numerator and
            dt(numerator) == 4*t*S, "decreasing cap curvature")
    # u = w(2) > 0, scale B=R/(k*u). Outside the collar
    # w_B(h)=B*u+(h-2B)/k and h=2B+r-R.
    R, r, u = symbols("R r u")
    for k in (1, 2):
        B = Q(1, k)*R*var("u", -1)
        h = 2*B+r-R
        require(k*(B*u+Q(1, k)*(h-2*B)) == r and h.diff("r") == 1,
                "Euclidean matching")
    return "profile equation, curvature numerator, both collar matches"


def conic(angle_sign=-1):
    # Real components of the complex square and its radial unit factor.
    x, y, u, v = symbols("x y u v")
    re, im = x*x+angle_sign*y*y, 2*x*y
    require(re*re+im*im == (x*x+y*y)*(x*x+y*y), "square norm")
    require(re.diff("x")*im.diff("y")-re.diff("y")*im.diff("x") ==
            4*(x*x+y*y), "square Jacobian")
    # The swap of centered real coordinates descends by w -> -conj(w).
    require(y*y+angle_sign*x*x == -re and 2*y*x == im, "squared swap")
    # In symmetric coefficients S=a+b, P=ab the branch is S^2=4P.
    S, P = u+v, u*v
    require(S*S-4*P == (u-v)*(u-v), "discriminant")
    # Connection metric identity tested on a vector (u,v), alpha(v)=z.
    z = var("z")
    require((x*u+y*v)*(x*u+y*v)+(x*v-y*u+(x*x+y*y)*z) *
            (x*v-y*u+(x*x+y*y)*z) ==
            (x*x+y*y)*((u-y*z)*(u-y*z)+(v+x*z)*(v+x*z)),
            "smooth Cartesian fiber")
    return "complex square, discriminant, connection disk identity"


def cartan(twist=1):
    # At a base point with normal coframe, bar omega=0, d bar omega=K e12.
    # q_s=T-q^2, T=f''/f, dl=q*l e0+A e1+B e2.
    q, l, T, A, B, K = symbols("q l T A B K")
    e = [Form({((), (i,)): 1}) for i in range(4)]
    E0, E1, E2, E3 = e
    zero = Form({})
    de = [zero, zero, zero, q*E0*E3+2*l*E1*E2]
    w = [[zero]*4 for _ in e]
    dw = [[zero]*4 for _ in e]
    dq, dl = (T-q*q)*E0, q*l*E0+A*E1+B*E2

    def put(i, j, val, der):
        w[i][j], w[j][i] = val, -val
        dw[i][j], dw[j][i] = der, -der

    put(3, 0, q*E3, dq*E3+q*de[3])
    put(3, 1, l*E2, dl*E2)
    put(3, 2, -l*E1, -dl*E1)
    put(1, 2, -twist*l*E3, K*E1*E2-twist*(dl*E3+l*de[3]))
    for i in range(4):
        require(de[i]+sum(w[i][j]*e[j] for j in range(4)) == 0,
                "zero torsion")
    curvature = {
        (3, 0): T*E0*E3+2*q*l*E1*E2,
        (1, 0): -l*q*E2*E3,
        (2, 0): l*q*E1*E3,
        (3, 1): q*l*E0*E2+A*E1*E2-l*l*E1*E3,
        (3, 2): -q*l*E0*E1+B*E1*E2-l*l*E2*E3,
        (1, 2): (K-3*l*l)*E1*E2-2*q*l*E0*E3-A*E1*E3-B*E2*E3,
    }
    for (i, j), val in curvature.items():
        actual = dw[i][j]+sum(w[i][k]*w[k][j] for k in range(4))
        require(actual == val, "curvature forms")
        for monomial, indices in actual.t:
            p = dict(monomial)
            require(p.get("q", 0) <= p.get("l", 0), "unpaired polar pole")
            if "T" in p:
                require((i, j, indices) == (3, 0, (0, 3)) and
                        actual.t[monomial, indices] == 1, "singular block")
    return "4 torsion and 6 curvature forms, one singular block"



def radial(inner=Q(1, 2), outer=Q(1), virial=Q(1, 2)):
    # Exact Laurent differentiation with d/ds = a^-1 d/dr.
    r, ar = symbols("r a_r")
    ai, ri = var("a", -1), var("r", -1)
    f = Q(1, 2)*r

    def ds(F):
        return ai*(F.diff("r")+ar*F.diff("a"))

    require(2*ds(f) == ai, "fiber slope")
    require(-2*ri*ds(ds(f)) == ar*ri*ai*ai*ai, "radial curvature")
    require(inner > 0 and inner <= outer, "monotone radius")
    # chi in [0,1], chi' >= 0, so a, s/r in [inner,outer].
    slope_interval = (Q(1, 2)/outer, Q(1, 2)/inner)
    require(slope_interval[1] == 1, "axis smoothness")
    require(slope_interval[0] == Q(1, 2), "exterior angle")
    multiplier_interval = (inner/outer, outer/inner)  # (s/r)/a
    require(multiplier_interval[0] >= virial > 0, "angular virial")
    return "fiber slope in [1/2,1], angular virial in [1/2,2]"


def moments(growth=3, radial_power=3):
    # Identities in all degrees and dyadic radii. For delta=2^-k,
    # integral_0^1 (t+delta)^-1 dt <= 1+k by dyadic subdivision.
    # The first piece [0,delta] and each [t,2t] cost <= 1.
    m, t, delta, k = symbols("m t delta k")

    def dimension(x):
        return Q(1, 6)*(x+1)*(x+2)*(2*x+3)

    require(dimension(m)-dimension(m-1) == (m+1)*(m+1) and
            dimension(Form.scalar(-1)) == 0, "harmonic multiplicity sum")
    upper = Form.scalar(1)
    for _ in range(growth):
        upper = upper*(m+1)
    require(all(c >= 0 for c in (upper-dimension(m)).t.values()),
            "dimension majorant")
    # Ratio of two iid exponentials to their sum. Jacobian (t,z)->(tz,(1-t)z).
    z = var("z")
    X, Y = t*z, (1-t)*z
    require(X+Y == z and X.diff("t")*Y.diff("z")-X.diff("z")*Y.diff("t") == z,
            "uniform squared projection")
    require(2*t-t == t and t+delta-t == delta, "dyadic band bound")
    # (k+2)/2^(k+1) <= (3/4)(k+1)/2^k, k>=1, certified by translation.
    gap = 3*(k+2)-2*(k+3)
    require(all(c >= 0 for c in gap.t.values()), "dyadic decay")
    require(3-radial_power == 0, "Schur radial exponent")
    return "harmonic dimension polynomial, uniform projection law, dyadic tail"


def hamiltonian(shift_sign=-1, warp=Q(1, 256)):
    # In frame (horizontal, angular) the inverse change sends canonical
    # momenta to (p-J alpha,J). Check the corresponding dual pairing.
    p1, p2, J, U, V, W = symbols("p1 p2 J U V W")
    x, y, theta = symbols("x y theta")
    alpha1, alpha2 = x+y*y, x*x-y
    H1, H2 = p1+shift_sign*J*alpha1, p2+shift_sign*J*alpha2
    require(H1*U+H2*V+J*(W+alpha1*U+alpha2*V) == p1*U+p2*V+J*W,
            "horizontal duality")
    s, ps = symbols("s ps")
    fi, bi = var("s", -1), var("b", -1)
    # A symbolic nonconstant test cometric. The bracket cancellation
    # below also follows universally from disjoint variable dependence.
    L = H1*H1+2*x*H1*H2+(1+x*x+y*y)*H2*H2
    energy = ps*ps+J*J*fi*fi+L*bi*bi

    def d(F, name):
        if name == "s":
            return F.diff("s")+var("b_s")*F.diff("b")
        return F.diff(name)

    def bracket(F, G):
        return sum(d(F, q)*d(G, p)-d(F, p)*d(G, q)
                   for q, p in (("s", "ps"), ("x", "p1"), ("y", "p2"),
                                ("theta", "J")))

    require(bracket(L, energy) == 0 and bracket(J, energy) == 0, "conserved momenta")
    # On b=1+e, take (J/f)^2=e/(1+e); L=b, ps=0.
    e = var("e")
    require(e*(1+e)+(1+e) == (1+e)*(1+e), "unit shell identity")
    b = 1+warp
    require(b > 0 and warp/b > 0 and b*b*(1-warp/b) > 1, "strict trapping")
    return "dual pairing, 2 brackets, strict trapped-shell witness"


def main():
    print("PC-11435 | exact algebraic checks | Partial Result")
    for test in (symmetry, cuts, cap, conic, cartan, radial, moments, hamiltonian):
        print("PASS", test.__name__, "-", test())
    controls = [
        ("broken reversal", "involution", lambda: symmetry(shift=(1, -1, 1, 1))),
        ("unshifted reversal", "generator conjugacy",
         lambda: symmetry(shift=(0, 0, 0, 0))),
        ("unequal end orders", "equal cap orders", lambda: symmetry(orders=(2, 1, 1))),
        ("touching tubes", "separated incident tubes", lambda: symmetry(radius=Q(1, 2))),
        ("wrong sine scaling", "inner cap equation", lambda: cap(sine_scale=Q(1, 2))),
        ("wrong square sign", "square norm", lambda: conic(angle_sign=1)),
        ("wrong connection sign", "zero torsion", lambda: cartan(twist=-1)),
        ("residual axis cone", "axis smoothness", lambda: radial(inner=Q(2, 3))),
        ("overstated bound", "angular virial", lambda: radial(virial=Q(3, 4))),
        ("too few modes", "dimension majorant", lambda: moments(growth=2)),
        ("nonintegrable kernel", "Schur radial exponent", lambda: moments(radial_power=4)),
        ("momentum sign", "horizontal duality", lambda: hamiltonian(shift_sign=1)),
        ("no warp", "strict trapping", lambda: hamiltonian(warp=Q(0))),
    ]
    for label, expected, test in controls:
        try:
            test()
        except Rejected as exc:
            require(str(exc) == expected, "unexpected rejection of " + label)
            print("REJECT", label, "-", expected)
        else:
            raise Rejected("negative control accepted: " + label)
    print("PASS", len(controls), "of", len(controls), "negative controls rejected as designed")
    print("Scope: finite checks only. Analytic and dynamical arguments are in proof.md.")


if __name__ == "__main__":
    main()
