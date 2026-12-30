"""Finite exact certificates for proof.md. Python 3, standard library only."""
from fractions import Fraction as F
from itertools import product


class Rejected(Exception):
    pass


def require(ok, reason):
    if not ok:
        raise Rejected(reason)


class Box:
    """Closed real interval with rational endpoints."""
    def __init__(self, a, b=None):
        self.lo, self.hi = F(a), F(a if b is None else b)
        require(self.lo <= self.hi, "interval order")

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, other):
        o = box(other)
        return Box(self.lo + o.lo, self.hi + o.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        o = box(other)
        p = [x*y for x in (self.lo, self.hi) for y in (o.lo, o.hi)]
        return Box(min(p), max(p))

    __rmul__ = __mul__

    def inv(self):
        require(self.lo*self.hi > 0, "interval denominator")
        return Box(1/self.hi, 1/self.lo)

    def __truediv__(self, other):
        return self * box(other).inv()

    def __rtruediv__(self, other):
        return self.inv()*other

    def inside(self, a, b):
        return a < self.lo and self.hi < b

    def overlaps(self, other):
        return self.lo <= other.hi and other.lo <= self.hi


def box(x):
    return x if isinstance(x, Box) else Box(x)


def exp_pos(x):
    # Sum through degree 12, then bound the positive tail geometrically.
    require(isinstance(x, F) and 0 <= x < 1, "exponential domain")
    s = term = F(1)
    for i in range(1, 13):
        term *= x/i
        s += term
    return Box(s, s + (term*x/13)/(1-x/14))


R, SMALL = F(2, 5), F(13, 50)


def geometry(mutation):
    small = F(9, 100) if mutation == "corridor" else SMALL
    require(2*max(R, small) < 1 and (R+small)**2 < F(1, 2), "separation")
    # Irrational slopes are dense. Primitive integer direction (a,b)
    # gives large-disk rows spaced 1/sqrt(a^2+b^2).
    require(2*(2*R)**2 > 1, "nonaxial rows")
    require(R+small > F(1, 2), "axial coverage")
    gap = 1-2*R
    # Entire horizontal segment y=1 misses every small disk.
    require(small < F(1, 2) and gap == F(1, 5), "axial orbit")
    # At every |E_x| <= 1/100, exp(x) <= 1/(1-x), x=|E_x|*gap.
    # Hence 1/gap-|E_x| <= a,b <= 1/gap+|E_x| on both directions.
    Emax = F(1, 100)
    low, high = 1/gap-Emax, 1/gap+Emax
    require(0 < low and Emax*gap < 1, "flight ratios")
    kmin = 1/R-Emax
    rho = 2*high/(2*kmin+2*high)
    require(rho < F(7, 10), "axial column norm")
    return rho


def grazing(mutation):
    # From big disk (0,1) to (1,1), tangent to small disk (1/2,1/2).
    # The interior chord lies in this unit cell, so the listed centers
    # and the two lower corners exhaust all possible obstructions.
    y, x = F(19, 25), F(8, 25)
    require(x*x+(y-1)**2 == R*R and y > R, "grazing endpoints")
    require(y-F(1, 2) == SMALL and 0 < x < F(1, 2), "upper tangency")
    t, c, E = F(1, 2)-x, x/R, F(1, 100)
    z, z2 = exp_pos(E*t), exp_pos(2*E*t)
    a, b, at = E/(z2-1), E*z2/(z2-1), E/(z-1)
    if mutation == "reversed scales":
        a, b = b, a
    ratio = (at-a)/b  # (16) with c(y)=c(x)
    require(ratio.overlaps(1/z) and ratio.inside(F("0.998"), F("0.999")),
            "arrival Jacobian")
    # Compare both slopes with the independent reverse tangent construction.
    k0, k1 = 1/R+E*c, 1/R-E*c
    dep = -k0-at*c
    arr = k1+b*c+a*c/ratio
    require(dep.hi < 0 and arr.lo > 0 and arr.overlaps(k1+c*E*z/(z-1)),
            "graph slopes")
    # Fixed endpoints: vertical variation solves Y''+E Y'=1.
    Hprime = (t-2*t*(1-1/z)/(1-1/z2))/E
    if mutation == "wrong miss side":
        Hprime = -Hprime
    require(Hprime.inside(F("-0.016201"), F("-0.016199")), "miss derivative")
    Hphi = (z-1)/(E*z)
    # Alternative formula uses the midpoint solution -t/E*tanh(Et/2).
    require(Hprime.overlaps(-t*(z-1)/(E*(z+1))), "midpoint solution")
    raw = c*Hprime/Hphi
    converted = c*Hprime*b/(Hphi*(at-a))
    if mutation == "missing Jacobian":
        converted = raw
    require((converted*ratio).overlaps(raw), "surface change of variables")
    require(raw.overlaps(-c*t*z/(z+1)) and raw.inside(F("-0.07207"), F("-0.07206")),
            "flux enclosure")


class Jet:
    """A + t*B modulo t^2, with rational A and B."""
    def __init__(self, a, b=0):
        self.a, self.b = F(a), F(b)

    def __neg__(self):
        return Jet(-self.a, -self.b)

    def __add__(self, x):
        x = jet(x)
        return Jet(self.a+x.a, self.b+x.b)

    __radd__ = __add__

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        x = jet(x)
        return Jet(self.a*x.a, self.a*x.b+self.b*x.a)

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = jet(x)
        return self * Jet(1/x.a, -x.b/(x.a*x.a))

    def __rtruediv__(self, x):
        return jet(x)/self


def jet(x):
    return x if isinstance(x, Jet) else Jet(x)


def inverse_det(matrix):
    n = len(matrix)
    rows = [list(row)+[F(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    det = F(1)
    for i in range(n):
        p = rows[i][i]
        require(p > 0, "positive pivots")
        det *= p
        rows[i] = [v/p for v in rows[i]]
        for j in range(n):
            if i != j:
                q = rows[j][i]
                rows[j] = [a-q*b for a, b in zip(rows[j], rows[i])]
    return [row[n:] for row in rows], det


def endpoint(n, seed, mutation):
    # Independent local coefficients exercise the identities in an
    # enlarged algebraic class. They need not be simultaneous orbits.
    def coef(i, j, d):
        return Jet(F(1+(13*i+11*j+7*seed) % 17, d),
                   F((3*i+5*j+seed) % 13-6, 23))
    c = [coef(i, 0, 19) for i in range(n+1)]
    if seed == 2 and n >= 3:
        c[n//2] = Jet(F(1, 10**12), F(2, 7))
    k = [coef(i, 1, 9) for i in range(n+1)]
    a = [coef(i, 2, 7) for i in range(n)]
    b = [coef(i, 3, 8) for i in range(n)]
    # Direct first variation of a ray with dr_0=0 and dphi_0=-1.
    # d(alpha_i)=k_i*dr_i+dphi_i, then reflection at the next hit.
    r, angle = Jet(0), Jet(-1)
    positions = [r]
    for i in range(n):
        direction = k[i]*r+angle
        r = -(direction+a[i]*c[i]*r)/(b[i]*c[i+1])
        angle = k[i+1]*r-direction
        positions.append(r)
    signed = (-1)**(n-1)*r
    require(signed.a > 0, "shooting orientation")
    shooting = c[0]/signed

    m = n-1
    A = [[Jet(0) for _ in range(m)] for _ in range(m)]
    for i in range(1, n):
        A[i-1][i-1] = 2*k[i]+(b[i-1]+a[i])*c[i]
        if i > 1:
            A[i-1][i-2] = a[i-1]*c[i-1]
        if i < m:
            A[i-1][i] = b[i]*c[i+1 if mutation != "shifted cosine" else i]
    mat = [[z.a for z in row] for row in A]
    inv, det = inverse_det(mat)
    if m:
        rho = max(sum(abs(mat[i][j]) for i in range(m) if i != j)/mat[j][j]
                  for j in range(m))
        require(rho < 1, "column contraction")
        for i, j in product(range(m), repeat=2):
            require(abs(inv[i][j]) <= rho**abs(i-j)/(mat[i][i]*(1-rho)),
                    "inverse decay")
        for i in range(m):
            residual = sum(mat[i][j]*positions[j+1].a for j in range(m))
            if i == m-1:
                residual += b[-1].a*c[-1].a*positions[-1].a
            require(residual == 0, "reflection recurrence")
        corner = 1
        for i in range(m-1):
            corner *= mat[i][i+1]
        require((-1)**(m-1)*inv[0][-1]*det == corner, "corner cofactor")

    # (13) and (14), with the common normalizer Z suppressed.
    factors = c+b
    if mutation == "omitted initial cosine":
        factors = c[1:]+b
    if mutation == "wrong end scale":
        factors = c+a
    W = 1/det
    for z in factors:
        W *= z.a
    require(W == shooting.a, "endpoint density")
    trace = sum(inv[j][i]*A[i][j].b for i, j in product(range(m), repeat=2))
    sign = 1 if mutation == "trace sign" else -1
    score = sum(v.b/v.a for v in factors)+sign*trace
    require(score*W == shooting.b, "log derivative")


def telescope(mutation):
    # Check equality as linear forms in independent Q, P symbols.
    # The finite triangle is j+d<N. Check the split before taking limits.
    for N in range(1, 33):
        coeff = {}
        def add(label, j, d, factor):
            key = label, j, d
            coeff[key] = coeff.get(key, 0) + factor
        for d in range(N):
            add('Q', N-1-d, d, -1)
            add('Q', 0, d, 1)
            for j in range(1, N-d):
                add('Q', j, d, 1)
                add('Q', j-1, d, -1)
                add('P', j, d, -1)
        for j in range(1, N):
            for d in range(N-j):
                # Three disjoint ranges, using K=3 for the test.
                if j >= 3*(d+1):
                    add('P', j, d, 1)
                elif d >= 3*(j+1):
                    add('P', j, d, 1)
                elif mutation != "lost diagonal" or j+d != N-1:
                    add('P', j, d, 1)
        require(not any(coeff.values()), "triangular identity")


def kawasaki(mutation):
    # Test the algebra on reversible cycles. T(i)=i+1, I(i)=-i.
    # The reference weight 2^u gives exp(-E.Delta) exactly for
    # E=(log(2),0), Delta_x=u_i-u_{i+1}. No log is evaluated.
    for size in (5, 6, 11):
        u = [min(i, size-i)**2 % 7 for i in range(size)]
        weights = [F(2)**v for v in u]
        mass = [w/sum(weights) for w in weights]
        J = [weights[(i+1) % size]/weights[i] for i in range(size)]
        dx = [u[i]-u[(i+1) % size] for i in range(size)]
        dy = [2*i+1-size for i in range(size)]
        for D in (dx, dy):
            require(all(D[-i-1] == -D[i] for i in range(size)), "reversal")
            require(all(J[i] == F(2)**(-dx[i]) for i in range(size)), "Jacobian")
            total = F(0)
            for n in range(2*size+1):
                values = [mass[i]*D[(i+n) % size] for i in range(size)]
                factor = F(1, 2) if n == 0 and mutation != "missing half" else F(1)
                total += factor*sum((1-J[i])*values[i] for i in range(size))
                require(total == sum(values), "finite Kawasaki identity")


def main():
    rho = geometry(None)
    print("PASS  square table, strict horizon and axial column ratio <= %s" % rho)
    grazing(None)
    print("PASS  nonzero axial field 1/100, skipped upper tangency")
    print("      -0.016201 < dH/dE_y < -0.016199 at fixed endpoints")
    print("      -0.07207 < cos(phi)*(dH/dE_y)/abs(H_phi) < -0.07206")
    Ns = (1, 2, 3, 4, 5, 7, 9, 12, 16)
    for n, s in product(Ns, range(4)):
        endpoint(n, s, None)
    print("PASS  36 exact shooting / matrix / score comparisons, N = 1..16 sampled")
    telescope(None)
    print("PASS  independent-symbol triangular identities, N = 1..32")
    kawasaki(None)
    print("PASS  finite Kawasaki identity on 3 reversible cycles, both components")
    controls = [
        (geometry, "corridor", "axial coverage"),
        (grazing, "reversed scales", "arrival Jacobian"),
        (grazing, "wrong miss side", "miss derivative"),
        (grazing, "missing Jacobian", "surface change of variables"),
        (lambda m: endpoint(5, 0, m), "shifted cosine", "reflection recurrence"),
        (lambda m: endpoint(5, 0, m), "omitted initial cosine", "endpoint density"),
        (lambda m: endpoint(5, 0, m), "wrong end scale", "endpoint density"),
        (lambda m: endpoint(5, 0, m), "trace sign", "log derivative"),
        (telescope, "lost diagonal", "triangular identity"),
        (kawasaki, "missing half", "finite Kawasaki identity"),
    ]
    for check, mutation, expected in controls:
        try:
            check(mutation)
        except Rejected as exc:
            if str(exc) != expected:
                raise
            print("REJECT  %s  [%s]" % (mutation, expected))
        else:
            raise Rejected("mutation survived: " + mutation)
    print("PASS  %d/%d negative controls rejected for the expected reason" %
          (len(controls), len(controls)))
    print("Finite checks only. Nonzero-field differentiability remains open.")


if __name__ == "__main__":
    main()

