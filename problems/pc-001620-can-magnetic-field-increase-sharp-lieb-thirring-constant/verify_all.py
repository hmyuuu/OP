"""Arithmetic companion to PC-1620, proof.md. Standard library only.

No file I/O, numerical libraries, randomness or dependence on system settings.
The analytic inequalities are proved in the note. This program checks their
constant budgets and selected algebra, not the analysis of the operator.
"""

from fractions import Fraction as Q
from math import factorial


class Failed(Exception):
    pass


def require(test, name):
    if not test:
        raise Failed(name)


def exp_minus(x, depth=32):
    """Closed rational bounds for exp(-x), 0 <= x <= 1."""
    x = Q(x)
    require(0 <= x <= 1 and depth % 2 == 0, "alternating range")
    high = sum((-x)**i / factorial(i) for i in range(depth + 1))
    return high - x**(depth + 1) / factorial(depth + 1), high


def weight(x):
    x = Q(x)
    require(x >= 0, "nonnegative mass")
    if x <= 1:
        lo, hi = exp_minus(1)
        return x * lo, x * hi
    return exp_minus(1 / x)


def local_constants(rank_cut=2**10, overlap=25):
    # Equations (2)-(5). Weak (1,1) gives a factor 8*9 by layer cake.
    maximal = 2**10
    require(8 * 9 <= maximal and 4 * 2 * 2 <= 16, "maximal constants")
    dev = Q(8, rank_cut)
    # For mean <= 2, E|v^2 - E v^2| <= dev*(4+dev)+dev^2.
    require(dev * (4 + 2*dev) < Q(1, 16), "polarization error")
    require(1 - dev**2 > Q(3, 16), "orthogonality contradiction")
    require(rank_cut + 16 <= 2**11, "pointwise bound")
    require(Q(4, 3) * (2**11)**2 * maximal <= 2**34, "nesting cost")
    require(2 * (16 + Q(16, 3)) + 1 <= 2**8, "circle conversion")
    require(overlap <= 5**2, "annular overlap")
    require(2 * (2 + 16 * 32) <= 2**12, "Taylor errors")
    # Bounds on the constant and the log coefficient in (5).
    require(2 * maximal * (17 * 6 + Q(8, 3)) <= 2**20, "active cells")
    require(2 * maximal * 17 <= 2**20, "active slope")
    high = 3
    middle = 5 * (2 * 2**8 + 1)
    low = 16 * (2**6 + 2**10)
    require(high + middle + low <= 2**26, "change of scale")
    require((2**26)**2 * 27 * 16 <= (2**31)**2, "interior error")
    require((2**26)**2 * 3 <= 2**58, "unrestricted error")
    require(8 * 2 * (4 * 2**34 + 2**58) <= 2**63, "removal cost")
    require(2 * 16**2 * maximal <= 2**20, "allocation error")


# Polynomials in t, with rational coefficients stored in ascending order.
class Poly:
    def __init__(self, *coeffs):
        self.c = tuple(map(Q, coeffs))

    def __add__(self, other):
        other = poly(other)
        a, b = self.c, other.c
        n = max(len(a), len(b))
        return Poly(*(x+y for x, y in zip(a+(0,)*(n-len(a)),
                                         b+(0,)*(n-len(b)))))

    __radd__ = __add__

    def __neg__(self):
        return Poly(*(-x for x in self.c))

    def __sub__(self, other):
        return self + (-poly(other))

    def __rsub__(self, other):
        return poly(other) + (-self)

    def __mul__(self, other):
        b = poly(other).c
        out = [Q(0)] * (len(self.c) + len(b) - 1)
        for i, x in enumerate(self.c):
            for j, y in enumerate(b):
                out[i+j] += x*y
        return Poly(*out)

    __rmul__ = __mul__

    def __pow__(self, power):
        require(type(power) is int and power >= 0, "polynomial degree")
        out = Poly(1)
        for _ in range(power):
            out = out * self
        return out


def poly(x):
    return x if isinstance(x, Poly) else Poly(x)


T = Q(1, 2**128)
D = 2**76


def positive(expr, label):
    """Factor out the lowest power. Bound all negative terms on (0,T]."""
    c = poly(expr).c
    for i, a in enumerate(c):
        if a:
            floor = a + sum(min(Q(0), b) * T**j
                            for j, b in enumerate(c[i+1:], 1))
            require(floor > 0, label)
            return
    raise Failed(label)


def budgets(transfer=16, strip_power=16, final=32):
    # For all integers p >= 128, p*t and p^2*t decrease by these ratios
    # or smaller. Thus 256*p*t <= 1 and p^2*t <= 1 throughout.
    require(Q(129, 128)**2 / 2 < 1, "monotone envelopes")
    require(256 * 128 * T <= 1 and 128**2 * T <= 1, "p envelopes")
    require(D*T <= Q(1, 2**52), "rho size")
    t = Poly(0, 1)
    r = D*t
    # gamma > t^6/(256 p^2). With h >= p/(2t^2), a >= t^5.
    require(64 * 4 == 256 and T**2 <= Q(1, 16), "allocation scales")
    positive(t - 2*t**4, "upper a")
    positive(r*t**5 - 4*t**10, "discount slack")
    # beta/gamma = 4*pi*(1-r)/(1+transfer*r), with 3<pi<4.
    positive(12*(1-r) - 8*(1+transfer*r), "lower beta")
    positive(16*(1+transfer*r) - 16*(1-r), "upper beta")
    positive(6 - (1+transfer*r), "H below h")
    # HB <= 32*t^3/p <= 32*t^3. B >= t^6/8 using p^2*t <= 1.
    positive(2*(1-32*t**3) - (1+t**10)**2, "carry size")
    positive(t**6 - 8*(1+t)*t**16, "fresh below threshold")
    positive(t**7 - 32*(1+t)*t**16, "fresh on linear branch")
    positive(1 - 8*32*t**5, "terminal coefficient")
    # a + 16 p gamma log 2 <= 2t; exp(x) <= 1/(1-x) on [0,1).
    positive(2*t - (2*t**4 + 16*t**6), "geometric discount")
    positive((1+4*t)*(1-2*t)-1, "allocation discount")
    positive((1+t)*(1-t*Q(1, 2))-1, "constraint price")
    positive(r - (2**32*t + 2**62*t**2), "square of interior error")
    # 1-exp(-x) >= x/2 on [0,1] by the quadratic upper bound.
    positive(1-r*t, "summable discount")
    # (12)-(14), with delta=t^strip_power, a>=t^5, rho=D*t.
    require(8*16*4 == 512, "boundary product")
    positive(2**12 - 1024*(1+t)*(1+4*t), "residual constant")
    positive(t**8 * t*r*t**5 - 2**12*t**strip_power, "residual integral")
    positive(t*r-2*t**8, "finite rank absorption")
    # B*n^2 <= 32 t. Clear the denominator of (16).
    positive((1-r-2**68*t-2**20*t**15)*(1+transfer*r)
             - (1+r), "kinetic reserve")
    positive((1+final*r)*(1-r)*(1-t)
             - (1+transfer*r)*(1+t)**2*(1+4*t), "moment prefactor")
    # log(1/gamma) <= 6p log 2 + log 256 + 2 log p <= 8p+8.
    positive(t - 18*t**6, "disk exponent")
    positive((1+64*r)*(1-t) - (1+final*r), "ratio prefactor")


def identities():
    # On the upper branch F''/F = (1-2x)/x^4, and x^2 F'/F = 1.
    # Polynomial tests use y=1/x. Differentiation in x is -y^2 d/dy.
    y = Poly(0, 1)
    logprime = y**2
    relative_second = logprime**2 - 2*y**3
    require(relative_second.c == (0, 0, 0, -2, 1), "curvature")
    require(sum(logprime.c) == 1, "matching slope at one")
    # On x<=1 the differential bound reduces to x<=1.
    # Cauchy transfer gap after multiplying by H*(1-Hb), s=Hb:
    # s*y^2 + (1-s)*d^2 - s*(1-s)*(y+d)^2 = [s*y-(1-s)*d]^2.
    # Compare coefficients of y^2, yd, d^2 as polynomials of s.
    s = Poly(0, 1)
    pairs = [(s-s*(1-s), s*s), (-2*s*(1-s), -2*s*(1-s)),
             ((1-s)-s*(1-s), (1-s)**2)]
    for lhs, rhs in pairs:
        require(not any((lhs-rhs).c), "transfer square")
    # Disk trial after dividing kinetic and potential by 4*pi*gamma.
    g = Poly(0, 1)
    require(not any(((1+2*g)-1-2*g).c), "disk gain")
    require(Q(1, 3) < exp_minus(1)[0] < exp_minus(1)[1] < Q(1, 2), "e bound")

def replay(discount=Q(1, 16), growth=1, price=Q(1, 4)):
    """Independent dimensionless example using rational beta-scaled masses.

    Use exactly one block of four siblings at each node, no boundary dump.
    A separate example from the extreme parameters of (6). The inequalities
    (8) and (13) themselves only need the one-step growth and discount.
    """
    a = Q(1, 16)
    slack = Q(1, 32)
    eta = Q(1, 4096)
    s = (1-slack)*a
    r_hi = exp_minus(discount)[1]
    slack_lo = exp_minus(slack*a/2)[0]
    threshold = 4
    # Test both branches, including transitions through 1 and a near-pole case
    # for the separate Riccati comparison below.
    for x in [Q(1, 7), Q(3, 4), Q(19, 20), Q(1), Q(3), Q(399, 100)]:
        carry = growth * (1+eta)**2*x/(1-s*x)
        require(r_hi*weight(carry)[1] < slack_lo*weight(x)[0],
                "discounted transfer")
    for x in [Q(3, 4), Q(19, 20), Q(9, 8), Q(16)]:
        z = x/(1-s*x)
        lo, hi = weight(x)
        left, right = weight(z)
        require(exp_minus(s)[0]*left <= hi, "flow enclosure lower")
        if x >= 1:
            require(exp_minus(s)[1]*right >= lo, "flow equality upper")
        else:
            require(exp_minus(s)[1]*right < lo, "flow strict")
    require(price >= Q(1, threshold),
            "removal price")
    masses = [Q(x, 20) for x in
              (20, 20, 20, 20, 15, 10, 5, 10, 3, 8, 6, 7, 15, 14, 17, 18)]
    # Several small starting masses continue through more than two steps.
    masses.extend([Q(1, 16)]*6 + [Q(1, 12)]*4 + [Q(1, 4)]*6)
    budget = sum(weight(x)[0] for x in masses)
    total_cost = Q(0)
    steps = 0
    removals = []
    while masses:
        require(steps < 100, "replay termination")
        before = sum(weight(x)[0] for x in masses)
        masses += [Q(0)]*((-len(masses)) % 4)
        after = []
        count = 0
        for start in range(0, len(masses), 4):
            group = masses[start:start+4]
            count += sum(x >= threshold for x in group)
            b = sum(x for x in group if x < threshold)
            if b >= threshold:
                count += 1
            elif b:
                after.append(growth*(1+eta)**2*b/(1-s*b))
        removal_cost = count*exp_minus(price)[1]
        future = r_hi*sum(weight(x)[1] for x in after)
        require(removal_cost+future < before, "local aggregation")
        total_cost += r_hi**steps * removal_cost
        masses = after
        removals.append(count)
        steps += 1
    require(total_cost < budget and sum(removals) >= 2, "global aggregation")
    return steps, sum(removals)


def boundary_offsets():
    # Finite cross-check of the offset rule for all center positions.
    # In each dimension the shift permutes the R residue classes.
    cases = 0
    for n in range(2, 9):
        side = 2**n
        for power in range(2, n+1):
            delta = Q(1, 2**power)
            distances = [Q(2*i+1, 2*side) for i in range(side)]
            good = sum(delta <= x <= 1-delta for x in distances)
            prob = 1-Q(good**2, side**2)
            require(prob <= 4*(delta+Q(1, side)) <= 8*delta,
                    "center probability")
            cases += 1
    return cases



def stability_constants(allowance=32):
    # Section 8, (20). e < 3 and 2 < e bound the maximum of D^2 exp(-D/2).
    t = Poly(0, 1)
    r = D*t
    positive(1-r, "exponential decay")
    require(16 * Q(1, 4) * Q(3, 2) <= 6, "age envelope")
    positive((1+6*t)*(1-2*t)-(1+t), "initial scale error")
    excess = (1+6*t)*(Q(3, 2)*t+(1+16*r)*(1+6*r))-1
    positive(allowance*r-excess, "path envelope")
    positive(t*r-2*t**8*(1+32*r), "layer residual")
    positive(64*r-32*r-2*t, "variation slack")
    # When Delta <= 1, use t <= Delta and sqrt(6) < 5/2.
    require(4+2+2*Q(5, 2) <= 12 and 6 < Q(5, 2)**2,
            "bounded Lipschitz distance")


def path_audit(duplicate=False):
    """Track every entry time in a merging chain. Verify (19) exactly."""
    H = Q(1, 8)
    B = 4
    r0 = (1+Q(1, 512))**2
    chains = [
        (Q(4),),
        (Q(3, 2), Q(1, 3), Q(1, 7), Q(1, 5), Q(2)),
        (Q(1, 2), Q(1, 12), Q(1, 5), Q(1, 6),
         Q(1, 3), Q(1, 4), Q(1, 3), Q(1, 2), Q(3)),
    ]
    checked = 0
    for arrivals in chains:
        carried, trace, parts = Q(0), [], []
        for fresh in arrivals:
            b = carried + fresh
            parts.append(fresh)
            require(sum(parts) == b, "input conservation")
            if b >= B:
                break
            g = r0/(1-H*b)
            carried = b*g
            trace.append((g, carried))
            parts = [x*g for x in parts]
        require(B <= b <= 4*B, "recorded group size")
        shares = [x/b for x in parts]
        if duplicate and len(parts) > 1:
            shares[-1] += shares[0]
        require(sum(shares) == 1, "unit charge conservation")
        for i in range(len(parts)):
            path = trace[i:]
            product, tail = Q(1), Q(0)
            for k in reversed(range(len(path))):
                g, c = path[k]
                require(c*product <= b, "descendant mass")
                tail += r0**k * c * product / b
                product *= g
            power = r0**len(path)
            require(product/b == power/b + H*tail, "path telescoping")
            require(product/b <= power*(Q(1, B)+H*len(path)), "path bound")
            require(arrivals[i]*product/b == shares[i], "path allocation")
            checked += 1
    return checked


def main():
    print("PC-1620 | planar small-moment bound | exact arithmetic")
    local_constants()
    print("PASS  local constraint, annuli, frequency and nesting constants")
    identities()
    print("PASS  mass curvature, transfer square and disk algebra")
    budgets()
    print("PASS  uniform polynomial bounds for p >= 128")
    print("PASS  boundary offset cases =", boundary_offsets())
    steps, count = replay()
    print("PASS  normalized aggregation replay | steps =", steps,
          "| removals =", count)
    stability_constants()
    print("PASS  stability constants and charge paths =", path_audit())
    controls = [
        ("overstate path accuracy", lambda: stability_constants(16),
         "path envelope"),
        ("duplicate an input charge", lambda: path_audit(duplicate=True),
         "unit charge conservation"),
        ("weaken local constraint test", lambda: local_constants(rank_cut=64),
         "polarization error"),
        ("underbudget annulus overlap", lambda: local_constants(overlap=36),
         "annular overlap"),
        ("shrink kinetic reserve", lambda: budgets(transfer=1),
         "kinetic reserve"),
        ("widen boundary strip", lambda: budgets(strip_power=12),
         "residual integral"),
        ("claim smaller prefactor", lambda: budgets(final=12),
         "moment prefactor"),
        ("erase spectral discount", lambda: replay(discount=Q(0)),
         "discounted transfer"),
        ("inflate carried mass", lambda: replay(growth=Q(11, 10)),
         "discounted transfer"),
        ("underprice removals", lambda: replay(price=Q(1, 8)),
         "removal price"),
    ]
    for label, mutation, target in controls:
        try:
            mutation()
        except Failed as exc:
            require(str(exc) == target, "unexpected negative-control failure")
            print("REJECT", label, "|", target)
        else:
            raise Failed("undetected mutation: " + label)
    print("PASS  rejected", len(controls), "of", len(controls), "mutations")
    print("Scope: arithmetic and finite checks only. Analytic proof in proof.md.")


if __name__ == "__main__":
    main()
