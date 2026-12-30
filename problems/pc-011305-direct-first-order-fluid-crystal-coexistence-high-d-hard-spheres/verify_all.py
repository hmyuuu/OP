#!/usr/bin/env python3
"""Exact arithmetic companion to PC-11305. No arguments, files or network.

Finite verification of constants and identities, not a proof assistant.
All decimal inputs are ratios of integers. The checks survive python -O.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import factorial


class FailedCheck(Exception):
    pass


def require(ok, label):
    if not ok:
        raise FailedCheck(label)


def small_log(x):
    """Bound log(x), 1 <= x <= 2, using the positive atanh series."""
    require(1 <= x <= 2, "log reduction")
    t = (x - 1) / (x + 1)
    y = t * t
    power, total = t, F(0)
    n = 32
    for i in range(n):
        total += 2 * power / (2 * i + 1)
        power *= y
    # Every omitted denominator is >= 2n+1.
    return total, total + 2 * power / ((2 * n + 1) * (1 - y))


LOG2 = small_log(F(2))


def log_interval(x):
    """Range reduction for positive rationals >= 1."""
    x = F(x)
    require(x >= 1, "positive log argument >= 1")
    k = 0
    while x >= 2:
        x /= 2
        k += 1
    lo, hi = small_log(x)
    return lo + k * LOG2[0], hi + k * LOG2[1]


def rates(target=F("0.273"), gamma=F("0.001"), beta=F("0.154")):
    """Check all exponential slacks before polynomial losses."""
    eta = {3: F("0.1438"), 4: F("0.2616"), 6: F("0.439")}
    for n in eta:
        # H_n = exp(-d * log((n-1)^(n-1)/n^(n-2))/2).
        x = F((n-1)**(n-1), n**(n-2))
        lo, hi = log_interval(x)
        require(hi - lo < F(1, 10**28), "interval width")
        require(lo / 2 > eta[n], "Young exponent")
    old = log_interval(F(4, 3))
    require(old[1]/2 < (1-LOG2[1])/2, "canonical improvement")
    require(F("0.15342") < (1-LOG2[1])/2 <= (1-LOG2[0])/2
            < F("0.15343") < beta < F("0.155"), "spectral window")
    require(eta[4] - 3*beta/2 - gamma > F("0.029"), "variance bootstrap")
    require(eta[3] - 2*beta/3 > F("0.029"), "conflict bootstrap")
    require(F("0.029") - 2*F("0.01") > F("0.008"), "growing tuples")
    require(F("0.0009") < gamma, "endpoint margin")
    require(log_interval(F(16, 15))[0]/2 > F("0.032"), "lens exponent")
    require(LOG2[0] - F("0.155") > F("0.53"), "bad step exponent")
    require(old[0] > F("0.287"), "diamond bound")
    require(F("0.53") > max(eta.values()), "bad vs cycle")
    p = F("0.028")
    require(p < min(F("0.032"), F("0.029")), "good step")
    count = eta[4] - gamma
    refined = F("0.143")
    require(min(eta[3], count) > refined, "second void bound")
    conflict = min(F("0.287"), eta[3] + refined, F("0.53"))
    require(conflict >= F("0.286"), "triangle remainder")
    resid = eta[4] + p - gamma
    require(resid >= F("0.2886"), "residual rate")
    require(eta[4]+p > F("0.287"), "weighted count error")
    covariance = (count + eta[6] - gamma) / 2
    require(covariance >= F("0.3493"), "six-cycle covariance")
    propagated = min((resid + count) / 2, covariance, F("0.287"), conflict)
    require(propagated >= F("0.2746") and propagated > target,
            "final remainder")
    require(log_interval(F(27, 16))[1]/2 < target, "resolved four-cycle")
    # Optimized Young coefficient. Cross multiplication leaves a polynomial
    # of degree <= 4, checked at 5 distinct rational A.
    for A in (F(1), F(5, 4), F(3, 2), F(7, 4), F(15, 8)):
        t = (2-A)/(4-A)
        require(0 < t <= F(1, 3), "Young admissibility")
        require(A*(1-t) == 2*(1-2*t), "Young stationarity")
        require((1-2*t)/(1-t)**2 == A*(1-A/4) < 1, "optimized base")
    require(F(1, 2)-F(2, 3) == -F(1, 6)
            and F(1, 6)-1 == -F(5, 6), "log dimension coefficient")


def obstruction(b=F("0.1825"), compatibility_power=2):
    """Section 4.1. Input exponent and conditional cancellation."""
    u, v = 13, 11
    require(2*u+2*v == 3*16, "Young reciprocal exponents")
    inv = F(u**u*v**v, (16-u)**(16-u)*(16-v)**(16-v)*16**(2*u+2*v-32))
    decay = F("0.251")
    require(log_interval(inv)[0] > 16*decay, "nonuniform Young rate")
    require(decay > (3-F(2*u, 16))*b, "untilted obstruction window")
    require(F(1, 2)-2+F(2*u, 16)*b < 0, "exterior tail")
    require(F(8**2, 128) == F(1, 2) and F(1, 2*16**2*2) == F(1, 1024),
            "variance constant")
    # With x = exp(-Delta/2), clear x^2 in the exterior identity.
    # Both sides are polynomials of degree at most 4 for powers 1 and 2.
    require(compatibility_power in (1, 2), "degree bound")
    for k in range(1, 6):
        x = F(k, 6)
        require(x**compatibility_power*(1-x)**2 == x**2*(1-x)**2,
                "exterior acceptance cancellation")
    # Independently enumerate every graph on four sites and every
    # partition into interior and exterior. For each admissible exterior
    # birth compare the conditional probability to the Z ratio.
    z = F(3, 2)
    pairs = tuple(combinations(range(4), 2))
    cases = 0
    for mask in range(64):
        forbidden = [2**i+2**j for q, (i, j) in enumerate(pairs) if mask & 2**q]
        valid = {m for m in range(16) if all(m & p != p for p in forbidden)}
        for B in range(1, 15):
            inside = [m for m in sorted(valid) if m & B == m]
            def allowed(X):
                return [i for i in range(4) if B & 2**i and X+2**i in valid]
            def partition(sites):
                return sum((z**bin(m).count("1") for m in inside
                            if m & sites == m), F(0))
            for X in sorted(valid):
                if X & B:
                    continue
                weights = {m:z**bin(m).count("1") for m in inside if X+m in valid}
                Z = partition(sum(2**i for i in allowed(X)))
                require(sum(weights.values()) == Z, "conditional partition")
                for y in range(4):
                    Y = 2**y
                    if Y & (B|X) or X+Y not in valid:
                        continue
                    after = partition(sum(2**i for i in allowed(X+Y)))
                    accept = sum(w for m, w in weights.items() if X+m+Y in valid)
                    require(accept/Z == after/Z <= 1, "conditional acceptance")
                    require(Z <= after*(1+z)**(len(allowed(X))-len(allowed(X+Y))),
                            "removed sites bound")
                    cases += 1
    return cases


def finite_certificate(num=233, left=3046, right=3047):
    d, den = 20000, 200
    nu = d//2
    # z/S <= z * nu! * (2/(nu-1))^nu. No special function evaluation.
    require(2*num**d * factorial(nu) * 2**nu < den**d * (nu-1)**nu,
            "finite spectral inequality")
    # g=2. Cube C0 to clear the fractional power of z.
    require(2 * 10**278 * 16**nu * num**(3*nu)
            < 27**nu * den**(3*nu), "finite A0")
    require(10**(3*278) * 3**(3*nu) * num**(2*d)
            < 4**(3*nu) * den**(2*d), "finite C0")
    eps = F(1, 10**278)
    B = F(1, 10**277)
    require(2*eps/(1-eps) < B and B*(1+right) < F(1, 2), "finite B0")
    loglo, loghi = log_interval(F(num, den))
    upper = (1+left)/(1-B*(1+left))-1
    lower = (1+right)/(1+B*(1+right))-1
    require(upper < d*loglo-log_interval(left)[1], "left density bracket")
    require(lower > d*loghi-log_interval(right)[0], "right density bracket")
    require(2*B*(1+right)**2 < F(1, 10**260), "finite log error")


def coefficients(pressure_ring=F(-3, 8)):
    # Columns label r^k in mu - log r. Triangle and ring are independent.
    chemical = {1: F(1), 2: F(1, 2), 3: F(-1, 2)}
    free = {2: F(1, 2), 3: F(1, 6), 4: F(-1, 8)}
    pressure = {2: F(1, 2), 3: F(1, 3), 4: pressure_ring}
    for k, c in chemical.items():
        require((k+1)*free[k+1] == c, "free-energy integration")
        require(pressure[k+1] == c-free[k+1], "pressure transform")
    # Check the radial stationary point for R and the endpoint for T.
    s = F(4, 3)  # squared radius
    require(1 - 3*s/4 == 0 and s*(1-s/4)**2 == F(16, 27), "ring saddle")
    require(1-F(1, 4) == F(3, 4) and 1-F(3, 4) > 0, "triangle endpoint")


def forest_check():
    """Enumerate bad-predecessor assignments in the paths and cycles used."""
    count = 0
    # Labels 0..m-1 denote integrated vertices. Negative labels are anchors.
    for path, observed in (
        ((-1, 0, 1, -1), 2), ((-1, 0, 1, -2), 2),
        ((-1, 1, 0, 2, -1), 1), ((-1, 1, 0, 2, -1), 2),
        ((-1, 1, 0, 2, -1), 3), ((-1, 1, 0, 2, -2), 3),
        ((-1, 3, 1, 0, 2, 4, -1), 3),
    ):
        anchors = sorted({i for i in path if i < 0})
        m = max(path)+1
        choices = [[None] + anchors + list(range(i)) for i in range(observed)]
        for parents in product(*choices):
            leader = list(range(m+1))
            def root(v):
                v = m if v < 0 else v
                while leader[v] != v:
                    v = leader[v]
                return v
            def join(a, b):
                a, b = root(a), root(b)
                if a == b:
                    return False
                leader[a] = b
                return True
            for child, parent in enumerate(parents):
                if parent is not None:
                    require(join(child, parent), "witness forest")
            for i, j in zip(path, path[1:]):
                join(i, j)
            require(all(root(i)==root(m) for i in range(m)), "rooted extension")
            count += 1
    return count


def finite_identities(variance_sign=-1, cross=-2, diagonal=True, cov_sign=1):
    """All graphs on four labeled sites, with one unit of volume per site.

    An occupied site blocks itself. This finite model tests algebra only.
    The derivative is computed by the product rule on configuration weights,
    including at s=1. The second route uses sums over insertions.
    """
    I = range(4)
    edges = tuple(combinations(I, 2))
    z, scale = F(7, 5), F(11, 9)
    count = 0
    for mask in range(2**len(edges)):
        K = [[int(i == j) for j in I] for i in I]
        for bit, (i, j) in enumerate(edges):
            if mask & (1 << bit):
                K[i][j] = K[j][i] = 1
        states = []
        for bits in range(16):
            X = tuple(i for i in I if bits & (1 << i))
            if any(K[i][j] for i, j in combinations(X, 2)):
                continue
            A = tuple(int(not any(K[i][j] for j in X)) for i in I)
            states.append((X, A))
        for h in (tuple(map(F, K[0])), (F(1), F(2, 3), F(1, 4), F(0))):
            v = [sum(h[i]*K[i][y] for i in I) for y in I]
            l = [scale*a for a in v]
            for s in (F(0), F(1, 3), F(2, 3), F(1)):
                w = [1-s*a for a in h]
                Z = dZ = N = dN = Q2 = C = F(0)
                Y1 = Y2 = U = YU = DY = Dsum = expansion = F(0)
                for X, A in states:
                    weight, dw = F(1), F(0)
                    for i in X:
                        dw, weight = z*(dw*w[i]-weight*h[i]), z*weight*w[i]
                    Q = z*sum(h[i]*A[i] for i in I)
                    Y = sum((l[i] for i in X), F(0))
                    rate = [z*w[i]*A[i] for i in I]
                    Ul = sum(rate[i]*l[i] for i in I)
                    Z += weight
                    dZ += dw
                    N += weight*Q
                    dN += dw*Q
                    Q2 += weight*Q*Q
                    Y1 += weight*Y
                    Y2 += weight*Y*Y
                    U += weight*Ul
                    YU += weight*Y*Ul
                    active = tuple(i for i in I if A[i] and h[i])
                    C += weight*z*z*sum(h[i]*h[j]*K[i][j] for i in active
                                        for j in active if diagonal or i != j)
                    for y in I:
                        mass = weight*rate[y]
                        if not mass:
                            continue
                        DY += mass*l[y]**2
                        after = z*sum(h[i] for i in active if not K[i][y])
                        Dsum += mass*(after-Q+l[y])**2
                        # Expanded Dirichlet square in (24), undoing M_k scales.
                        delta = z*sum(h[i]*K[i][y] for i in active)
                        expansion += mass*(delta**2+cross*delta*l[y]+scale**2*v[y]**2)
                require(Z > 0 and -dZ == N, "log partition derivative")
                require(dN*Z-N*dZ == C*Z+variance_sign*(Q2*Z-N*N),
                        "tilted variance identity")
                require(Dsum == expansion, "Dirichlet cancellation")
                require(Y1 == U and Y2*Z-Y1**2 == DY*Z+cov_sign*(YU*Z-Y1*U),
                        "weighted count covariance")
                count += 1
    return count


def negative_controls():
    # Re-run the actual tests with bad inputs. A different failure or an
    # accepted mutation makes the whole verifier fail, including under -O.
    tests = (
        ("reverse variance sign", finite_identities, {"variance_sign": 1},
         "tilted variance identity"),
        ("drop self-exclusion", finite_identities, {"diagonal": False},
         "tilted variance identity"),
        ("halve square cross term", finite_identities, {"cross": -1},
         "Dirichlet cancellation"),
        ("reverse covariance sign", finite_identities, {"cov_sign": -1},
         "weighted count covariance"),
        ("flip pressure ring sign", coefficients, {"pressure_ring": F(3, 8)},
         "pressure transform"),
        ("overstate remainder exponent", rates, {"target": F("0.275")},
         "final remainder"),
        ("weaken gap input", rates, {"gamma": F("0.01")},
         "variance bootstrap"),
        ("overextend local obstruction", obstruction, {"b": F("0.183")},
         "untilted obstruction window"),
        ("halve acceptance exponent", obstruction, {"compatibility_power": 1},
         "exterior acceptance cancellation"),
        ("increase witness activity", finite_certificate, {"num": 234},
         "finite spectral inequality"),
        ("move lower endpoint up", finite_certificate, {"left": 3047},
         "left density bracket"),
        ("move upper endpoint down", finite_certificate, {"right": 3046},
         "right density bracket"),
    )
    for label, test, changes, expected in tests:
        try:
            test(**changes)
        except FailedCheck as exc:
            require(str(exc) == expected, "unexpected failure for " + label)
            print("REJECT  " + label + "  [" + expected + "]")
        else:
            raise FailedCheck("surviving mutation " + label)
    return len(tests)


def main():
    print("PC-11305 | exact arithmetic companion | Partial Result")
    rates()
    print("PASS  rational log intervals, Young factors and propagated exponents")
    coefficients()
    print("PASS  geometric bases, free energy and pressure coefficients")
    finite_certificate()
    print("PASS  d=20000, z=(233/200)^d, z/S < 1/2")
    print("PASS  3046 < r < 3047, abs(log(z/r)-r) < 10^-260")
    print("PASS  exterior conditioning and admissible birth cases =", obstruction())
    print("PASS  rooted forest extensions =", forest_check())
    cases = finite_identities()
    require(cases == 64*2*4, "finite case count")
    print("PASS  four-site graph, field and tilt cases =", cases)
    failed = negative_controls()
    require(failed >= 5, "control count")
    print("PASS  all", failed, "negative controls rejected as expected")
    print("Scope excludes the continuum proof and external theorems.")


if __name__ == "__main__":
    main()
