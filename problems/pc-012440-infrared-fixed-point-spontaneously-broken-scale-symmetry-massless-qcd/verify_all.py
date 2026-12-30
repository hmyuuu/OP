#!/usr/bin/env python3
"""Exact checks for PC-12440. No network, file I/O, random inputs, or workers.

This checks finite algebra and rational bounds. It does not test QCD, infer
a spectral density from data, or replace the limit proofs in proof.md.
"""
from fractions import Fraction as Q
from math import prod


class Failure(Exception):
    """A failed certificate, with a label for the negative controls."""


def require(value, label):
    if not value:
        raise Failure(label)


def linear_product(nodes):
    """Low-to-high coefficients of prod(s + node)."""
    coeff = [Q(1)]
    for z in nodes:
        out = [Q(0)] * (len(coeff) + 1)
        for j, q in enumerate(coeff):
            out[j] += z * q
            out[j + 1] += q
        coeff = out
    return coeff


def recipe(name, u, t, change=""):
    # H=1 throughout. Row P also serves R and the UU moment.
    hard = [Q(1), Q(2), Q(3)]
    if name == "D":
        mid = -2 if change == "contact" else -3
        return [Q(0)] + hard, [Q(1), Q(mid), Q(3), Q(-1)]
    twice = 3 if change == "sixth_node" else 2
    nodes = {"P": [t], "X": [u, t], "L": [u, t],
             "N": [u, twice * u, t]}[name] + hard
    weights = []
    for i, z in enumerate(nodes):
        p = 6 * (Q(1) if name == "P" and change == "omit_t" else t)
        if name == "X":
            p *= z if change == "wrong_sign" else -z
        if name == "L" and change == "half_cross":
            p /= 2
        weights.append(p / prod(x - z for j, x in enumerate(nodes) if j != i))
    return nodes, weights


def certify_recipe(name, u, t, change=""):
    nodes, weights = recipe(name, u, t, change)
    n = len(nodes)
    require(len(set(nodes)) == n, "distinct nodes")
    for power in range(3):
        require(sum(w * z**power for z, w in zip(nodes, weights)) == 0,
                name + " contact")
    # Recombine all fractions as a polynomial in s. Compare with the
    # target from the spectral definitions, independently of the recipe.
    num = [Q(0)] * n
    for i, w in enumerate(weights):
        for j, v in enumerate(linear_product(nodes[:i] + nodes[i+1:])):
            num[j] += w * v
    target = [Q(0)] * n
    target[int(name == "X")] = Q(6) if name == "D" else 6*t
    require(num == target, name + " numerator")
    soft = {"D": [Q(0)], "P": [t], "X": [t, u],
            "L": [t, u], "N": [t, u, 2*u]}[name]
    require(linear_product(nodes) == linear_product([1, 2, 3] + soft),
            name + " denominator")


def interpolation_certificate():
    # All variables s,t,u are squared masses in units H. For each s
    # coefficient or contact identity multiply through by the node
    # Vandermonde. A weight denominator cancels its incident factors.
    # At most 4 remaining factors involve t, at most 7 involve u (two
    # u-nodes among five remaining nodes). p(-z_i) adds at most (2,1)
    # in (t,u), and either a contact power or the other linear factors
    # add at most (2,2). The RHS has degrees <= (6,9). Thus degrees
    # <= (8,10) suffice, so 12 distinct values on each axis certify
    # the identities by univariate interpolation twice, without fitting.
    for i in range(1, 13):
        for j in range(1, 13):
            t, u = Q(i, 13), Q(j, 400)
            require(0 < 2*u < t < 1, "grid order")
            for name in ("D", "P", "X", "L", "N"):
                certify_recipe(name, u, t)


def h(s):
    return 6 / ((s+1)*(s+2)*(s+3))


def W(s, t):
    return h(s)*t/(s+t)


def local_algebra(change=""):
    # Universal homogeneous one-variable identities, after clearing
    # denominators. The first two have degree at most two in s/u.
    for x in map(Q, (1, 2, 3)):
        d = 5 if change == "stronger_cs" else 4
        require((x+1)**2 - d*x == (x-1)**2, "CS constant")
        require((x+2) == 2*(x+1)-x, "Gram factor")
    # Tensor check at k^2=1. The numerator of the trace is affine in s.
    for s in (Q(0), Q(2)):
        divisor = 4 if change == "tensor" else 3
        T00 = (s-(1+s))/divisor
        spatial_trace = (-3*s-1)/divisor
        require(T00-spatial_trace == s and -3*T00 == 1, "tensor normalization")
    # Let a=s_D F_D^2/(m Sigma), b=s_D F_D/(m g_D).
    # The normalized inverse moment is a/b^2.
    a = Q(3 if change == "mass_formula" else 4)
    b = Q(2)
    require(a/b**2 == 1, "dilaton normalization")
    # For s_D=C m f(x), x=log(m0/m), m s_D'=C m (f-f').
    # Compare coefficients of (2s_D-2m s_D')/(2 C m) with f'.
    sub = 1 if change == "forward" else 2
    for power in range(1, 7):
        f = linear_product([Q(1)] * power)
        df = [i * f[i] for i in range(1, power + 1)] + [Q(0)]
        residual = [(2*v - sub*(v-d))/2 for v, d in zip(f, df)]
        require(residual == df and
                linear_product([Q(1)] * (power-1)) == [d/power for d in df[:-1]],
                "forward fraction")
    # log(2) = 2 sum_{j>=0} (1/3)^(2j+1)/(2j+1). Bound the remainder
    # by holding its first denominator fixed in a geometric series.
    z, n = Q(1, 3), 16
    lo = 2*sum(z**(2*j+1)/(2*j+1) for j in range(n))
    hi = lo + 2*z**(2*n+1)/((2*n+1)*(1-z*z))
    require(Q(693147180559945, 10**15) < lo < hi <
            Q(693147180559946, 10**15), "log interval")


def spectral_checks(change=""):
    # Exact finite positive matrix measures with signed mixed residues.
    # Averages here are discrete tests of the inequalities, not quadrature
    # approximations to any physical mass integral.
    t, u, a = Q(2, 5), Q(1, 100), Q(1, 100)
    for y in (Q(-1), Q(0), Q(2)):
        means = {key: Q(0) for key in ("P", "X", "L", "N", "R", "D")}
        K = Q(0)
        for i in range(5):
            m = a*(1+Q(i, 4))
            # Each line gives invariant squared mass, S and U amplitudes.
            states = [(m/2, Q(2), Q(1)), (7*m, Q(-1), Q(3)),
                      (Q(1, 5), Q(1, 2), Q(-2)), (Q(3), Q(3), Q(0))]
            data = {name: [] for name in ("D", "P", "X", "L", "N")}
            for s, g, f in states:
                residual = s*f - y*m*g
                if change == "trace_sign":
                    residual = s*f + y*m*g
                for name, weight in (("D", g*g), ("P", g*g), ("X", g*g),
                                     ("L", residual*g), ("N", residual**2)):
                    data[name].append((s, weight))

            def read(name):
                nodes, weights = recipe(name, u, t)

                def correlator(z):
                    return (17-23*z+51*z*z +
                            sum(v/(s+z) for s, v in data[name]))

                return sum(w*correlator(z) for z, w in zip(nodes, weights))

            D, P, X, L, N = (read(k) for k in ("D", "P", "X", "L", "N"))
            R = sum(W(s, t)*g*f for s, g, f in states)
            K = max(K, sum(W(s, t)*f*f for s, g, f in states))
            require(D == sum(h(s)*g*g/s for s, g, f in states), "D spectrum")
            window = sum(g*g for s, g, f in states if s <= 7*m)
            require(h(7*m)*window <= 7*m*D, "window")
            mixed = sum(g*f for s, g, f in states if s <= 7*m)
            trace = sum(s*f*f for s, g, f in states if s <= 7*m)
            require(h(7*m)*mixed**2 <= trace*D, "inclusive trace")
            require(0 <= P-X <= u*D, "scalar bound")
            explicit = y*m*sum(W(s, t)*g*g/(s+u) for s, g, f in states)
            Ru = sum(W(s, u)*g*f for s, g, f in states)
            Pu = sum(W(s, u)*g*g for s, g, f in states)
            require(L+explicit == t*(R-Ru)/(t-u), "mixed identity")
            require(X == t*(P-Pu)/(t-u), "scalar identity")
            require(4*(L+explicit-R)**2 <= K*u*D, "mixed bound")
            require(0 <= L*L <= N*(2*P-X), "Gram")
            for key, val in zip(("D", "P", "X", "L", "N", "R"), (D,P,X,L,N,R)):
                means[key] += val/5
        I = a*means["D"]
        require(0 <= means["P"]-means["X"] <= I, "average X")
        err = max(Q(0), abs(means["L"]-means["R"]) - 2*abs(y)*I)
        require(4*err**2 <= K*I, "average L")
        require(means["L"]**2 <= means["N"]*(2*means["P"]-means["X"]),
                "average Gram")


def continuum_checks(change=""):
    # d lambda = c r dr, 1 <= r <= 2. Integrate the two needed monomials.
    c = Q(1, 2) if change == "density" else Q(2, 3)
    require(c*(2**2-1)/2 == 1 and c*(2-1) == Q(2, 3), "continuum measure")
    # Enclose X,L,N for the WHOLE continuum and mass window, g=2,F=3,
    # |y|<=2, t=1/2, u=a=e^2, e<=s<=3e. Then m/s<=2e, u/s<=e.
    # Endpoints use monotonicity of W and nonnegative factors.
    last = None
    for n in (4, 8, 12, 16, 20):
        e = Q(1, 2**n)
        wt = W(3*e, Q(1, 2))
        low, high = 3-8*e, 3+8*e
        require(0 < wt < 1 and low > 0, "endpoint signs")
        intervals = [(4*wt/(1+e), Q(4)), (2*wt*low/(1+e), 2*high),
                     (wt*low**2/((1+e)*(1+2*e)), high**2)]
        for j, ((l, r), limit) in enumerate(zip(intervals, (4, 6, 9))):
            require(l <= limit <= r, "continuum limit")
            if last is not None:
                require(last[j][0] <= l < r <= last[j][1], "nested enclosure")
            if n == 20:
                require(r-l < Q(1, 1000), "enclosure width")
        last = intervals


def controls():
    mutants = [
        ("contact", "D contact", "D"), ("omit_t", "P numerator", "P"),
        ("wrong_sign", "X numerator", "X"), ("half_cross", "L numerator", "L"),
        ("sixth_node", "N denominator", "N"),
        ("stronger_cs", "CS constant", local_algebra),
        ("tensor", "tensor normalization", local_algebra),
        ("mass_formula", "dilaton normalization", local_algebra),
        ("forward", "forward fraction", local_algebra),
        ("trace_sign", "mixed identity", spectral_checks),
        ("density", "continuum measure", continuum_checks),
    ]
    for change, expected, test in mutants:
        try:
            if isinstance(test, str):
                certify_recipe(test, Q(1, 10), Q(1, 2), change)
            else:
                test(change)
        except Failure as exc:
            require(str(exc) == expected, "unintended failure for " + change)
            print("REJECT", change, "-", expected)
        else:
            raise Failure("surviving mutation: " + change)
    return len(mutants)


def main():
    print("PC-12440 | Partial Result | exact rational checks")
    interpolation_certificate()
    print("PASS 5 kernels, contacts of degrees 0-2, 12 x 12 interpolation grid")
    local_algebra()
    print("PASS tensor, CS, Gram, mass normalization and forward fraction (p=1..6)")
    print("PASS 0.693147180559945 < log(2) < 0.693147180559946")
    spectral_checks()
    print("PASS 15 matrix spectra with contacts and inclusive trace, 3 discrete mass averages")
    continuum_checks()
    print("PASS continuum enclosures for X,L,N at a=2^-40: widths < 1/1000")
    count = controls()
    print("PASS", count, "negative controls rejected for the intended reasons")
    print("Scope: algebra and examples only. QCD hypotheses remain unverified.")


if __name__ == "__main__":
    main()
