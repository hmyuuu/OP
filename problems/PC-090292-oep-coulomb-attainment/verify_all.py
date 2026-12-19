#!/usr/bin/env python3
"""Exact finite checks for the three- and four-electron OEP construction.

No packages or files required. A polynomial is a finite real sum of
r^i exp(-a r/2). Radial integration has measure r^2 dr. Factors sqrt(2)
are removed from v, t, K, nu and the second residual as in the proof.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial

if not __debug__:
    raise SystemExit("Run without -O or -OO")


class Invalid(Exception):
    pass


def check(condition, label):
    if not condition:
        raise Invalid(label)


@lru_cache(None)
def moment(a, i):
    check(a > 0 and i >= -2, "nonintegrable term")
    return factorial(i + 2) * Q(2, a)**(i + 3)


class Poly(dict):
    def __add__(self, other):
        out = Poly(self)
        for key, value in other.items():
            out[key] = out.get(key, 0) + value
            if not out[key]:
                del out[key]
        return out

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if not isinstance(other, Poly):
            return Poly((k, c*other) for k, c in self.items() if c*other)
        out = Poly()
        for (a, i), x in self.items():
            for (b, j), y in other.items():
                key = (a+b, i+j)
                out[key] = out.get(key, 0) + x*y
        return Poly((k, c) for k, c in out.items() if c)

    __rmul__ = __mul__

    def dr(self):
        out = Poly()
        for (a, i), x in self.items():
            out += term(a, i, -x*Q(a, 2)) + term(a, i-1, x*i)
        return out

    def integral(self):
        return sum((c*moment(a, i) for (a, i), c in self.items()), Q(0))

    def potential(self):
        # Newton formula. Integrate the full interior moment, then
        # subtract the tail and add the exterior integral.
        out = Poly()
        for (a, i), c in self.items():
            out += term(0, -1, c*moment(a, i))
            for j in (1, 2):
                factor = (-1)**(j+1)*c*factorial(i+j)*Q(2, a)**(i+j+1)
                for n in range(i+j+1):
                    out += term(a, n+1-j, factor*Q(a, 2)**n/factorial(n))
        return out


def term(a, i=0, c=1):
    return Poly({(a, i): Q(c)}) if c else Poly()


def dot(x, y):
    return (x*y).integral()


def slater(product, ell):
    """Integral of product(r) product(s) r_<^ell / r_>^(ell+1)."""
    total = Q(0)
    for (a, i), x in product.items():
        for (b, j), y in product.items():
            n = j+1-ell
            check(n >= 0, "tail degree")
            tail = sum(Q(b, 2)**k * moment(a+b, i+ell+k) / factorial(k)
                       for k in range(n+1))
            total += 2*x*y*factorial(n)*Q(2, b)**(n+1)*tail
    return total


half = Q(1, 2)
one = term(0)
u = 2*term(2)
V = term(1) - half*term(1, 1)  # sqrt(2) v
u2, v2, p2 = u*u, half*V*V, Q(1, 24)*term(2, 2)
P = u*V  # sqrt(2) uv
Ju, Jv, K = u2.potential(), v2.potential(), P.potential()


def shifted(x, eigenvalue):
    return -half*x.dr().dr() - term(0, -1)*(x.dr()+x) - eigenvalue*x


def shell_checks():
    check(all(a.integral() == 1 for a in (u2, v2, p2)), "normalizations")
    check(P.integral() == 0, "orthogonality")
    check(not shifted(u, -half) and not shifted(V, -Q(1, 8)), "1s and 2s")
    p = term(1, 1)  # sqrt(24) p
    check(not (shifted(p, -Q(1, 8)) + term(0, -2)*p), "2p")
    check(K == Q(8, 27)*term(3) + Q(4, 9)*term(3, 1), "transition potential")
    check(dot(u2, Ju) == Q(5, 8), "1s direct")
    check(dot(P, K) == slater(P, 0), "independent monopole check")
    js, jp = dot(Ju, v2), dot(Ju, p2)
    ks, kp = half*dot(P, K), slater(u*p, 1)/72
    gap = 2*(jp-js) + ks-kp
    check((js, jp, ks, kp) == (Q(17, 81), Q(59, 243), Q(16, 729),
                                Q(112, 6561)), "core-shell integrals")
    check(gap == Q(464, 6561), "core splitting")
    check(dot(term(0, -1), p2-v2) == 0, "control preserves trial splitting")
    ss, sp, exchange = dot(v2, Jv), dot(p2, Jv), slater(V*p, 1)/144
    pp0, pp2 = slater(p2, 0), slater(p2, 2)
    check((ss, sp, exchange, pp0, pp2) ==
          tuple(Q(i, 512) for i in (77, 83, 15, 93, 45)), "valence integrals")
    check(sp-ss+2*exchange > 0, "shell orientation derivative")
    loss = Q(9, 512)
    check(sp-exchange >= ss-loss and pp0-pp2/2 >= ss-2*loss,
          "pair lower bounds")
    check(gap - loss - exchange > Q(23, 1000), "four-electron shell margin")
    print("Hydrogen orbitals, Coulomb integrals and shell inequalities passed")
    print("Core gap =", gap, "  Four-electron shell margin =", gap-loss-exchange)


def bounds(theta):
    D = u2 + theta*v2
    M = u2 - theta*v2
    f, g = term(2), term(2, 3)
    for x, norm, derivative in [(f, Q(4, 10), Q(4, 10)),
                                (g, Q(11, 10), Q(7, 10))]:
        check(dot(x*x, D) < norm**2 and dot(x.dr()*x.dr(), D) < derivative**2,
              "test norms")
    m1, m2, p1, p3 = dot(f, M), dot(g, M), dot(f, P), dot(g, P)
    check(abs(m1) < Q(281, 1000) and abs(m2) < Q(366, 1000), "M bounds")
    check(p1**2/2 < Q(73, 1000)**2 and p3**2/2 < Q(14, 100)**2, "P bounds")
    check((m1*p3 - m2*p1)**2/2 > Q(4, 100)**2, "dual determinant")
    check(Q(72, 5) < 15 and 2*(15+Q(3, 8)*225) < 225, "coercivity bounds")
    check((1+15*Q(3, 8))*4+Q(15, 2)*4 < 60, "first right side")
    check((1+15*Q(3, 8))*11+Q(15, 2)*7 < 130, "second right side")
    check(366*6+281*13 < 150*40 and 140*6+73*13 < 46*40, "Cramer bounds")
    check(1+150+Q(3, 2)*46+Q(3, 8)*15+2*15 < 260, "w error factor")
    # e < 11/4 by the series through k=3 and a geometric tail.
    check(sum(Q(1, factorial(k)) for k in range(4))+Q(5, 96) < Q(11, 4),
          "exponential bound")
    check(16*Q(11, 4)**4/96 < 10 and Q(4, 3)/theta < 10
          and 10+1/theta < 25, "splitting test norm")
    check(9*Q(11, 4)**3 < 4*128 and Q(3, 2) < 2, "Wronskian bound")


# Entries are 10^7 times the coefficients, grouped exactly as in the proof.
DATA = {
    1: (
        [-2746091, -9016],
        [0, -383685389, 365346189, -282405875, 165316275, -65122850, 13104423],
        [-326269144, -271720233, -225790155, -187195748, -154542175, -130236784,
         -81863529, -250560286, 901801199, -4869866297, 20141133344,
         -72253779855, 221274752364, -582306623267, 1315987526271,
         -2551318689294, 4228985415553, -5961828516786, 7093102116840,
         -7046308646518, 5759606169725, -3796345128288, 1960935984390,
         -760679666352, 206862111245, -34711676011, 2628221642],
        [9006838, 338673],
        [-39616348568, 24722835432, -13250704007, 7931230296, -4298437476,
         1886782370, -585291555, 97807430],
        [39607341692, 212930000048, 87888754718, 48278078477, 29730000353,
         19891315198, 10702623145, 25863886389, -81881143338, 411728705722,
         -1611693118971, 5564199868944, -16660019499510, 43501584084442,
         -98999011595832, 196221545879265, -337936499719633, 503852715690437,
         -646888722448002, 709968328688105, -659570303901452, 511870965050171,
         -325914739410569, 165977179954343, -65099309774115, 18499963514046,
         -3400170194391, 304871246665],
    ),
    2: (
        [-3199076, 12042],
        [0, 0, -478353537, 376950526, -222771761, 88125630, -17750189],
        [413081499, 344089906, 286101317, 237470762, 196353493, 166442695,
         101056204, 343810026, -1263954835, 6662790194, -27022724762,
         94796673900, -283147164880, 724556656255, -1586497592634, 2967310199207,
         -4720519214244, 6346237176791, -7142473828169, 6641468848837,
         -5008285870073, 2981484860390, -1344295989040, 427704219098,
         -82860845835, 5852389670, 571271377],
        [42538339, -384855],
        [50310442336, -31192929928, 16594585811, -9854840579, 5298299057,
         -2306372362, 709343910, -117391098],
        [-50352980572, -270929813317, -111925364394, -61541198626, -37878318681,
         -25851465164, -10386410375, -53365295392, 210862061225, -1002593678597,
         3900806016604, -13269611274150, 39170892816247, -100705745282091,
         225438689934963, -439050925617121, 742167121324133, -1084908477253434,
         1364222033256633, -1464995676841755, 1330545795607467,
         -1008789330431161, 627189318113827, -311792713662771, 119360152935813,
         -33106142415504, 5938649814201, -519586274399],
    ),
}


def basis(a, i):
    return term(a, i, Q(a, 2)**i/factorial(i) if i > 0 else 1)


def series(a, first, numbers):
    return sum((Q(n, 10**7)*basis(a, i) for i, n in enumerate(numbers, first)),
               Poly())


def verify_pair(m, corrupt=False):
    theta = Q(m, 2)
    bounds(theta)
    params, t1, t13, w0, w1, w13 = DATA[m]
    check(list(map(len, DATA[m])) == [2, 7, 27, 2, 8, 28], "witness shape")
    A, N = (Q(n, 10**7)*one for n in params)
    t = series(1, 0, t1) + series(13, 0, t13)
    w = series(0, -1, w0) + series(1, -1, w1) + series(13, -1, w13)
    M = u2 - theta*v2
    x, y = basis(1, 0), basis(1, 1)
    if m == 1:
        t -= x*(dot(t, P)/dot(x, P))
    else:
        a, b, c, d = dot(x, P), dot(y, P), dot(x, M), dot(y, M)
        e, f = dot(t, P), dot(t, M)
        det = a*d-b*c
        check(det != 0, "moment matrix")
        t -= x*((d*e-b*f)/det) + y*((a*f-c*e)/det)
    check(dot(t, P) == 0 and (m == 1 or dot(t, M) == 0), "moment conditions")
    # Enforce every gauge condition from the proof. Scale both t and nu
    # by sqrt(2), so a gauge shift still changes N by -d times the shift.
    D = u2 + theta*v2
    test = M if m == 1 else D
    shift = -dot(t, test)/test.integral()
    t += shift*one
    N -= Q(3, 8)*shift*one
    check(dot(t, P) == dot(t, M) == 0 and (m != 2 or dot(t, D) == 0),
          "adjusted moment conditions")
    if corrupt:
        w += term(0, -1)  # nonconstant perturbation with zero splitting
    # G1 and sqrt(2) G2. A is twice the multiplier alpha.
    g1 = ((Ju+m*Jv-w-half*A)*u
          - theta*half*((K+N)*V + shifted(t*V, -half)))
    g2 = ((2*Ju+(m-1)*Jv-w)*V - (K+N)*u + shifted(t*u, -Q(1, 8)))
    # Independent product-rule check of (7)-(8) with the residual terms.
    # First projection is multiplied by sqrt(2), second is unscaled.
    flux = D*t.dr()
    d0 = Q(3, 8)
    Lt = -half*flux.dr() - term(0, -1)*flux - d0*M*t
    check(u*g2-V*g1 == Lt-(K+N)*M+(Ju-Jv+half*A)*P, "projection (7)")
    rhs = ((Ju+m*Jv-half*A)*u2 + theta*(2*Ju+(m-1)*Jv)*v2
           - theta*(K+N+d0*t)*P + half*theta*(u*V.dr()-V*u.dr())*t.dr())
    check(u*g1+half*theta*V*g2 == rhs-D*w, "projection (8)")
    residual2 = dot(g1, g1)/theta + half*dot(g2, g2)
    gap = dot(w, p2-v2)
    lo, hi, tol = {1: (72558, 72559, 7), 2: (88096, 88097, 13)}[m]
    check(Q(lo, 10**6) < gap < Q(hi, 10**6), "trial splitting")
    check(0 < residual2 < Q(tol, 10**6)**2, "residual bound")
    check(Q(lo-1300*tol, 10**6) > Q(6, 100), "certified splitting")
    print(f"N={m+2}  exact trial splitting in ({lo}, {hi}) x 10^-6")
    print(f"     residual < {tol} x 10^-6, exact OEP linear splitting"
          f" > {lo-1300*tol} x 10^-6")


if __name__ == "__main__":
    shell_checks()
    for count in (1, 2):
        verify_pair(count)
        try:
            verify_pair(count, corrupt=True)
        except Invalid as exc:
            check(str(exc) == "residual bound", "unexpected control failure")
            print(f"     negative control rejected (w + 1/r, {exc})")
        else:
            raise Invalid("corrupted witness accepted")
    print("PASS: finite rational checks only. Analytic arguments are in the proof.")
