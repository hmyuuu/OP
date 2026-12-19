#!/usr/bin/env python3
"""Exact algebra and bound checks for PC-90310. No PDE solver or external input."""

from fractions import Fraction as Q
from itertools import product
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def reject(label, test, reason):
    try:
        test()
    except ValueError as exc:
        if str(exc) != reason:
            raise
        print("EXPECTED FAIL  {} ({})".format(label, exc))
    else:
        raise RuntimeError("negative control passed: " + label)


# A polynomial is a dict from sorted tuples of indeterminate names to rationals.
# No evaluation at sample points is used.
class Poly(dict):
    def __add__(self, other):
        result = Poly(self)
        for key, value in poly(other).items():
            result[key] = result.get(key, 0) + value
            if not result[key]:
                del result[key]
        return result

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -value for key, value in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        result = Poly()
        other = poly(other)
        for a, x in self.items():
            for b, y in other.items():
                key = tuple(sorted(a + b))
                result[key] = result.get(key, 0) + x * y
                if not result[key]:
                    del result[key]
        return result

    __rmul__ = __mul__

    def __pow__(self, exponent):
        require(isinstance(exponent, int) and exponent >= 0, "bad exponent")
        result = poly(1)
        for _ in range(exponent):
            result *= self
        return result

    def deriv(self, rule):
        result = Poly()
        for key, value in self.items():
            for i, var in enumerate(key):
                result += Poly({key[:i] + key[i + 1:]: value}) * rule[var]
        return result


def poly(value):
    if isinstance(value, Poly):
        return value
    require(isinstance(value, (int, Q)), "nonrational input")
    return Poly({(): Q(value)}) if value else Poly()


def variable(name):
    return Poly({(name,): Q(1)})


def symbols(text):
    return tuple(map(variable, text.split()))


def same(a, b, message):
    require(not (poly(a) - b), message)


def radial(jump_sign=1):
    # L = a d/da, R = 4 pi a rho, S = 4 pi a^2 rho_a.
    z, R, S, j = symbols("z R S j")
    Lz = R - 2*z
    LLz = R + S - 2*Lz
    same(-LLz - Lz + 2*z, -S, "mass supersolution identity")
    for power in (j, -j-1):
        same(-power**2-power+j*(j+1), 0, "homogeneous radial powers")
    same(jump_sign*(j-(-j-1)), 2*j+1, "Green kernel jump")
    # The radial square completion after multiplying by w^2.
    r, g, dg, w, dw, ddw = symbols("r g dg w dw ddw")
    left = (r*w*dg)**2 + (r*r*ddw+2*r*dw)*w*g*g
    boundary = (2*r*dw*w+r*r*(ddw*w-dw*dw))*g*g + 2*r*r*dw*w*g*dg
    same(left, (r*(w*dg-dw*g))**2 + boundary, "ground state square")


I = range(3)
pairs = tuple(product(I, repeat=2))
triples = tuple(product(I, repeat=3))
half = Q(1, 2)


def delta(i, j):
    return int(i == j)


def vector(name):
    return [variable(name + str(i)) for i in I]


def matrix(name, symmetric=False):
    return {(i, j): variable(name + "".join(map(str, sorted((i, j))
                                              if symmetric else (i, j))))
            for i, j in pairs}


def dot(x, y):
    return sum(x[i]*y[i] for i in I)


def quadratic(x, H):
    return sum(x[i]*H[i, j]*x[j] for i, j in pairs)


def gauge_and_particles():
    x, p, xi = map(vector, ["X", "p", "xi"])
    c, g, dtau = map(vector, ["c", "g", "d"])
    N, W, a = symbols("N W a")  # a = psi^{-4} in this routine
    J = matrix("J")
    gauge_h = {(i, j): J[i, j]+J[j, i]+4*delta(i, j)*dot(x, g)
               for i, j in pairs}
    # 2 W times {tau E - X.p, E}, with c = grad N and g = grad log psi.
    bracket = (2*N*a*(N*W*dot(p, dtau)-quadratic(p, J))
               + 2*W*W*dot(x, c) - 4*N*a*dot(p, p)*dot(x, g))
    energy = 2*W*W*dot(x, c)-N*a*quadratic(p, gauge_h)+2*W*N*N*a*dot(p, dtau)
    same(bracket, energy, "stationary particle gauge cancellation")
    tr = sum(gauge_h[i, i] for i in I)
    rule = {"J{}{}".format(i, j): xi[i]*x[j] for i, j in pairs}
    for i in I:
        tf = [gauge_h[i, j]-Q(1, 3)*delta(i, j)*tr for j in I]
        # Only J remains. Replace J by the rank-one symbol xi tensor X.
        require(all(len(key) == 1 and key[0] in rule for t in tf for key in t),
                "trace-free gauge contains a lower-order term")
        symbol = sum(xi[j]*tf[j].deriv(rule) for j in I)
        same(symbol, dot(xi, xi)*x[i]+Q(1, 3)*xi[i]*dot(xi, x),
             "spatial gauge symbol")

    H = matrix("h", True)
    Hp = [sum(H[i, j]*p[j] for j in I) for i in I]
    H2 = {(i, j): sum(H[i, k]*H[k, j] for k in I) for i, j in pairs}
    # W(t)^2 = 1 + p^T (I + tH)^{-1} p in orthonormal coordinates.
    # Check the second derivative after clearing 4 W^2.
    twice_Wprime = -quadratic(p, H)  # 2 W W'
    four_W3_Wsecond = 4*W*W*dot(Hp, Hp)-quadratic(p, H)**2
    same(2*twice_Wprime**2+2*four_W3_Wsecond, 8*W*W*quadratic(p, H2),
         "one-particle second variation")


def trace_and_slicing():
    # The trace of 16 pi C^*(n,0)_h divided by the background volume.
    # rho and pressure have absorbed the factor 16 pi.
    n, lap_n, rho, pressure = symbols("n lap_n rho pressure")
    curv = rho
    field_trace = n*(curv-3*half*curv)-lap_n+3*lap_n
    particle_trace = -Q(3, 2)*n*pressure
    same(field_trace+particle_trace, 2*lap_n-half*(rho+3*pressure)*n,
         "lapse potential and pressure sign")
    # Check the conformal coordinate expansion of tr_q k from (10).
    # Factor N psi^{-4} out. b = grad log psi, c = grad log N.
    b, c, v, H = vector("b"), vector("c"), vector("v"), matrix("u", True)
    gamma = {(k, i, j): 2*(delta(k, i)*b[j]+delta(k, j)*b[i]-delta(i, j)*b[k])
             for k, i, j in triples}
    ktrace = sum(H[i, i]+2*c[i]*v[i] for i in I)
    ktrace -= sum(gamma[k, i, i]*v[k] for k, i in pairs)
    same(ktrace, sum(H[i, i] for i in I)+2*dot(b, v)+2*dot(c, v),
         "slicing gauge drift")
    # In orthonormal components the DeWitt inverse recovers k from
    # 16 pi P / sqrt(q) = k - I tr(k).
    trace = sum(H[i, i] for i in I)
    P = {(i, j): H[i, j]-delta(i, j)*trace for i, j in pairs}
    tr_P = sum(P[i, i] for i in I)
    for i, j in pairs:
        same(P[i, j]-half*delta(i, j)*tr_P, H[i, j], "momentum inverse")


def ricci_product(G, i, j):
    return sum(G[k, k, l]*G[l, i, j] - G[k, j, l]*G[l, i, k] for k, l in pairs)


def conformal():
    # At a normal-coordinate point of g use b = grad log psi and
    # U = Hess log psi. Check the exact difference of the Ricci traces.
    b = vector("b")
    U = matrix("u", True)
    C = {(k, i, j): 2*(delta(k, i)*b[j]+delta(k, j)*b[i]-delta(i, j)*b[k])
         for k, i, j in triples}

    def derivative(k, val):
        return val.deriv({"b"+str(i): U[i, k] for i in I})

    trace = sum(derivative(k, C[k, i, i])-derivative(i, C[k, i, k])
                for i, k in pairs) + sum(ricci_product(C, i, i) for i in I)
    same(trace, -8*(sum(U[i, i] for i in I)+dot(b, b)), "conformal curvature")


def metric_jets():
    # General symmetric H and arbitrary spatial jets up to order two.
    # Direct Christoffel expansion of sqrt(det g) R(I + t H) versus (21).
    H = matrix("h", True)
    rules = [{} for _ in I]
    for i, j in pairs:
        name = "h{}{}".format(min(i, j), max(i, j))
        for k in I:
            rules[k][name] = variable(name+str(k))
            for l in I:
                rules[l][name+str(k)] = variable(name+str(min(k, l))+str(max(k, l)))

    def d(k, val):
        return val.deriv(rules[k])

    sig = sum(H[i, i] for i in I)
    v = [sum(d(i, H[i, j]) for i in I) for j in I]
    ds = [d(i, sig) for i in I]
    M1 = {(i, j): half*sig*delta(i, j)-H[i, j] for i, j in pairs}
    G1 = {(k, i, j): half*(d(i, H[k, j])+d(j, H[k, i])-d(k, H[i, j]))
          for k, i, j in triples}
    G2 = {(k, i, j): -sum(H[k, l]*G1[l, i, j] for l in I)
          for k, i, j in triples}

    def linear_ricci(G, i, j):
        return sum(d(k, G[k, i, j])-d(j, G[k, i, k]) for k in I)

    Ric1 = {(i, j): linear_ricci(G1, i, j) for i, j in pairs}
    Sc1 = sum(Ric1[i, i] for i in I)
    same(Sc1, sum(d(i, v[i]-ds[i]) for i in I), "linear scalar curvature")
    Sc2 = 2*(sum(M1[ij]*Ric1[ij] for ij in pairs)
             + sum(linear_ricci(G2, i, i)+ricci_product(G1, i, i) for i in I))
    Ein = {(i, j): Ric1[i, j]-half*delta(i, j)*Sc1 for i, j in pairs}
    flux = {(k, i, j): half*(delta(k, i)*v[j]+delta(k, j)*v[i]-d(k, H[i, j])
                             -delta(k, i)*ds[j]-delta(i, j)*(v[k]-ds[k]))
            for k, i, j in triples}
    for i, j in pairs:
        same(sum(d(k, flux[k, i, j]) for k in I), Ein[i, j], "Einstein divergence")

    # Z^k = M^{ij} Gamma'^k_ij - M^{ki} Gamma'^j_ij along this path.
    Z1 = [sum(M1[i, j]*G1[k, i, j]-M1[k, i]*G1[j, i, j] for i, j in pairs)
          + 2*sum(G2[k, i, i]-G2[i, k, i] for i in I) for k in I]
    same(Sc2, -sum(H[ij]*Ein[ij] for ij in pairs) + sum(d(k, Z1[k]) for k in I),
         "full weighted curvature Hessian")
    flat_energy = -sum(d(k, H[i, j])*flux[k, i, j] for k, i, j in triples)
    norm_gradient = sum(d(k, H[i, j])**2 for k, i, j in triples)
    same(flat_energy, half*norm_gradient-dot(v, v)+dot(v, ds)-half*dot(ds, ds),
         "flat integrated energy density")
    return len(Sc2), len(flat_energy)


def flat_split(scalar_sign=-1):
    # Units here are |grad u|^2 and |grad t|^2 before dividing by 16 pi.
    U2, T2 = symbols("U2 T2")
    same(-2-(-6), 4, "scalar constraint coefficient")
    same(half*(12*U2+T2) - 4*U2 + 12*U2 - half*36*U2,
         scalar_sign*4*U2 + half*T2, "conformal energy sign")


K = Q(1, 10000)


def angular(min_degree):
    # Ratio G_j/G_1 = 3/(2j+1) times a power of a number in [0,1].
    require(min_degree >= 1, "kernel comparison range")
    factor = (1+5*K)**2 / ((1-4*K)*(1-3*K)**2)
    require(Q(3, 2*min_degree+1)*factor <= Q(39, 50)**2,
            "angular gap insufficient")
    require((1+2*2**2)*factor <= 10, "unrestricted Hardy constant")
    return factor


def background():
    # Endpoint checks for coefficients normalized by kappa. In each upper
    # bound increasing factors are maximized, decreasing divisors minimized.
    d, N, psi = 1-3*K, 1-4*K, 1+5*K
    require(0 < d and 6-9*K >= 4 and N > 0, "lower bounds on d and N")
    require(3/d <= 4 and 4/(1-4*K) <= 5, "log psi and psi via exp(t) <= 1/(1-t)")
    require(2/(1-2*K) <= 3, "velocity bound")
    require(2*psi/(1+d) <= 2 and 8/d <= 10, "first background derivatives")
    require(10+25*K <= 12 and 10*psi**2+4*psi <= 16, "B estimates")
    require(10*psi+2 <= 14 and 2*14*2/N <= 60 and 60*K < 1,
            "time gauge inverse")
    require(4*6 > 2**2, "lapse growth contradiction")


def constants():
    sqrt3_upper = Q(7, 4)
    require(sqrt3_upper**2 >= 3, "square root bound")
    require(half*(3+3+1+3+3+3) <= 8, "Einstein flux bound")
    require(3+(4+6)*sqrt3_upper <= 22, "curvature boundary vector")
    require((Q(3, 4)+half)*sqrt3_upper+sqrt3_upper+2 <= 8, "M Hessian")
    require(8*(1+4*K)+36*K <= 9, "scalar constraint errors")
    require(12 <= 4**2 and 8 <= 3**2, "D triangle inequality")
    a, b = Q(79, 100), Q(3, 1000)
    require(1-36*K > 0 and a*(1-36*K) >= Q(39, 50)
            and b*(1-36*K) >= 27*K, "absorbing U")
    require(a*a/Q(16, 25)+b*b/Q(1, 100) <= 1, "squared U estimate")
    curvature = (12*8+2*16*(8+22)+8*8*14*2*4*K)/4
    require(curvature <= 270, "metric error allowance")
    require(3**2*10 <= 10**2 and 270+5 == 275, "combined metric and matter errors")
    return curvature


def coercivity(k):
    # Both coefficients decrease linearly, so their minima are at k.
    penalty = 275*k
    matter = 1-5*k-(1+12*penalty)*Q(16, 25)
    tensor = 1-8*penalty-(1+12*penalty)*Q(1, 100)
    require(matter >= Q(1, 8) and tensor >= Q(3, 4), "claimed lower bounds fail")
    return matter, tensor


def main():
    if not __debug__ or sys.flags.optimize:
        raise SystemExit("Run without -O or -OO.")
    print("PC-90310 | exact polynomial identities and rational bounds")
    radial()
    print("PASS  mass derivative, radial powers, Green jump, ground state square")
    gauge_and_particles()
    print("PASS  gauge symbol, cotangent lift, particle energy Hessian")
    trace_and_slicing()
    print("PASS  lapse potential, slicing drift and momentum inverse")
    conformal()
    print("PASS  conformal curvature in normal coordinates")
    n, m = metric_jets()
    flat_split()
    print("PASS  general symmetric metric jets, curvature Hessian ({} terms),".format(n))
    print("      Einstein divergence, flat energy ({} terms), TT and trace split".format(m))
    background()
    print("PASS  background and gauge bounds for 0 < kappa <= {}".format(K))
    factor = angular(2)
    print("PASS  all degrees >= 2, angular coefficient <= {} <= (39/50)^2".format(
        Q(3, 5)*factor))
    curvature = constants()
    print("PASS  constraint absorption and metric error coefficient {} <= 270".format(curvature))
    matter, tensor = coercivity(K)
    print("PASS  matter coefficient >= {} >= 1/8".format(matter))
    print("PASS  tensor coefficient >= {} >= 3/4".format(tensor))
    reject("reversed jump", lambda: radial(-1), "Green kernel jump")
    reject("reversed scalar sign", lambda: flat_split(1), "conformal energy sign")
    reject("include degree one", lambda: angular(1), "angular gap insufficient")
    reject("double the endpoint in (23)", lambda: coercivity(2*K),
           "claimed lower bounds fail")
    print("PASS  all algebra checks, including rejection of four negative controls")
    print("Scope limited to algebra and bounds. Analytic arguments require review.")


if __name__ == "__main__":
    main()

