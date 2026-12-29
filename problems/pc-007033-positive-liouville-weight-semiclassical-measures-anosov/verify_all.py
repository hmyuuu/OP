"""PC-7033. Exact finite checks accompanying proof.md, Python standard library only."""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod


class WrongIdentity(Exception):
    pass


def check(ok, label):
    if not ok:
        raise WrongIdentity(label)


# A polynomial is a dict of exponent tuples. No numerical quadrature is used.
def add(a, b, k=1):
    c = dict(a)
    for e, v in b.items():
        c[e] = c.get(e, 0) + k*v
    return {e: v for e, v in c.items() if v}


def mul(a, b):
    c = {}
    for e, v in a.items():
        for f, w in b.items():
            g = tuple(i+j for i, j in zip(e, f))
            c[g] = c.get(g, 0) + v*w
    return {e: v for e, v in c.items() if v}


def walks(p, depth):
    # Aggregate counts of paths ending on each distance sphere.
    layer = [1] + [0]*depth
    out = [1]
    for _ in range(depth):
        nxt = [0]*(depth+1)
        for i, paths in enumerate(layer[:-1]):
            if i:
                nxt[i-1] += paths
            nxt[i+1] += paths*(p + int(i == 0))
        layer = nxt
        out.append(layer[0])
    return out


def density_moments(p, depth, numerator_shift=0):
    # (d^2-x^2) pi_p is d*p times the semicircle probability of variance p.
    # Its even moments follow by the beta integral. Start at total mass one.
    d = p+1
    out = [1, 0]
    for n in range(depth-1):
        k = n//2
        catalan = comb(2*k, k)//(k+1)
        rhs = 0 if n % 2 else (d+numerator_shift)*p**(k+1)*catalan
        out.append(d*d*out[n] - rhs)
    return out


def spheres(p, depth, change=0):
    x = {(1,): 1}
    pol = [{(0,): 1}, x]
    for i in range(1, depth):
        branch = p + (1+change if i == 1 else 0)
        pol.append(add(mul(x, pol[i]), pol[i-1], -branch))
    return pol


def d(p, n):
    return 1 if n == 0 else (p+1)*p**(n-1)


def integral(pol, moments):
    return sum(c*prod(m[i] for i, m in zip(e, moments)) for e, c in pol.items())


def tree_checks(change=0, density_shift=0):
    count = 0
    for p in (2, 3, 5, 7, 17):
        m = walks(p, 24)
        check(m == density_moments(p, 24, density_shift), "tree density")
        basis = spheres(p, 12, change)
        for i, j in product(range(13), repeat=2):
            obs = integral(mul(basis[i], basis[j]), [m])
            check(obs == (d(p, i) if i == j else 0), "sphere Gram")
            count += 1
    return count


def product_checks(drop_factor=False, omit_square=False):
    p, q = 3, 5
    moments = [walks(p, 20), walks(q, 20)]
    one, x, y = {(0, 0): 1}, {(1, 0): 1}, {(0, 1): 1}
    basis = {}
    for i, a in enumerate(spheres(p, 5)):
        for j, b in enumerate(spheres(q, 5)):
            basis[i, j] = {(n, m): v*w for (n,), v in a.items() for (m,), w in b.items()}
    for (i, j), a in basis.items():
        den = d(p, i)*(1 if drop_factor else d(q, j))
        for key, b in basis.items():
            check(integral(mul(a, b), moments) == (den if key == (i, j) else 0),
                  "product normalization")
    # The polynomial q*x^2 - p*y^2 vanishes on the normalized diagonal.
    rel = add(mul(x, x), mul(y, y), -Q(p, q))
    rel2 = mul(rel, rel)
    check(integral(rel2, moments) > 0, "diagonal separates product")
    for t in range(1, 10):
        value = sum(c*(p*t)**(i//2)*(q*t)**(j//2) for (i, j), c in rel2.items())
        check(value == 0, "diagonal vanishing")
    # Compare filtered moments with the same vector in the tree product.
    filt = add(add(one, x, 2), mul(x, y), -3)
    weight = filt if omit_square else mul(filt, filt)
    norm = 1 + 4*(p+1) + 9*(p+1)*(q+1)
    check(integral(weight, moments) == norm, "filter norm")
    # Root, distance (1,0), distance (1,1) have amplitudes 1, 2, -3.
    # x adjacency pairs the first two and y adjacency the last two.
    check(integral(mul(x, weight), moments) == 4*(p+1), "x filter moment")
    check(integral(mul(y, weight), moments) == -12*(p+1)*(q+1), "y filter moment")
    # Parseval for the polynomial density weight/norm.
    energy = sum(Q(integral(mul(a, weight), moments)**2, d(p, i)*d(q, j))
                 for (i, j), a in basis.items())
    check(energy == integral(mul(weight, weight), moments), "product Parseval")
    return len(basis)**2, norm


def localization_checks(erase_complement=False):
    # Test (4) on the product of complete graphs K5 and K7, only radii 0,1.
    # On K_n the projections are averaging and identity minus averaging.
    # Clear the common denominator 5*7 in the tensor product projectors.
    pts = list(product(range(5), range(7)))
    choices = list(product(range(2), repeat=2))
    def kernel(x, y, ab):
        return prod((n*int(i == j)-1 if bit else 1)
                    for n, i, j, bit in zip((5, 7), x, y, ab))

    def projections(v, u):
        return [sum(v[x]*u[y]*kernel(x, y, ab) for x in v for y in u)
                for ab in choices]

    u = {x: (3*x[0]-5*x[1]+4) % 11 - 4 for x in pts}
    sig = projections(u, u)
    count = 0
    for cutoff in (1, 2, 4, 7, 10, 11):
        v = {x: u[x] for x in pts if (x[0]+3*x[1]) % 11 < cutoff}
        tau, cross = projections(v, v), projections(u, v)
        mass = 35*sum(t*t for t in v.values())
        check(sum(cross) == sum(tau) == mass, "localized mass")
        for a, b in choices:
            # P_1(A) on K_n has eigenvalues n-1 and -1.
            moment = sum(t*((4, -1)[i]**a)*((6, -1)[j]**b)
                         for t, (i, j) in zip(tau, choices))
            hits = max(sum((x[0] != y[0], x[1] != y[1]) == (a, b) for y in v)
                       for x in pts)
            check(abs(moment) <= mass*hits, "localized sphere moment")
        for mask in range(16):
            def piece(law):
                return sum(t for k, t in enumerate(law) if mask & (1 << k))
            s, t, c = map(piece, (sig, tau, cross))
            check(c*c <= s*t, "spectral cross measure")
            # mass <= sqrt(first) + sqrt(second), squared with a sign test.
            first = s*t
            second = 0 if erase_complement else (sum(sig)-s)*(mass-t)
            gap = mass*mass-first-second
            check(gap <= 0 or gap*gap <= 4*first*second, "spectral split")
            count += 1
    return count


def mm(a, b):
    return tuple(sum(a[2*i+k]*b[2*k+j] for k in range(2))
                 for i, j in product(range(2), repeat=2))


def tube_checks(exponent=2):
    # With |diagonal| <= 2, |off diagonal| <= eps <= 1 and det 1,
    # v1^{-1} vi has |diagonal| <= 5 and |off diagonal| <= 4 eps.
    # Its pairwise commutators have entries <= max(32 eps^2, 80 eps).
    tested = 0
    for m in (1, 3, 5, 9, 15, 125, 3**6*5**3):
        eps = Q(1, 256*m**exponent)
        vs = []
        for a, b, c in product((Q(7, 8), Q(9, 8)), (-eps, eps), (-eps, eps)):
            u = (1+b*c)/a
            check(a*u-b*c == 1 and abs(u) <= 2, "tube determinant")
            vs.append((a, b, c, u))
        for a, b, c, u in vs:
            ratios = [mm((u, -b, -c, a), v) for v in vs]
            for r, s in product(ratios, repeat=2):
                comm = [m*m*(x-y) for x, y in zip(mm(r, s), mm(s, r))]
                check(max(map(abs, comm)) <= Q(80, 256), "commutator scale")
                tested += 1
    return tested


def type_checks(shrink=False):
    # exp(k*H) = k^k / product n_i^n_i. Include empty letters.
    tested = 0
    for a, b, c in product(range(13), repeat=3):
        k = a+b+c
        if k == 0:
            continue
        strings = factorial(k)//prod(factorial(t) for t in (a, b, c))
        den = prod(t**t for t in (a, b, c) if t)
        check(strings*den <= (k-int(shrink))**k, "type count")
        tested += 1
    return tested


def tail_checks(weight=6):
    # t=p^(-1/2) <= 3/4, since p>=2.  (1-t)^3 times the series
    # sum (2n+1)^2 t^n equals 1+6t+t^2. Check finite differences
    # and a rigorous enclosure at the majorizing rational argument.
    t = Q(3, 4)
    check(2*t*t >= 1, "tail argument")
    seq = [(2*n+1)**2 for n in range(81)]
    for n in range(81):
        coeff = sum((-1)**j*comb(3, j)*seq[n-j] for j in range(min(n, 3)+1))
        check(coeff == {0: 1, 1: weight, 2: 1}.get(n, 0), "tail numerator")
    ratio = t*Q(43, 41)**2   # successive ratios decrease from n=20 onwards
    check(ratio < Q(5, 6), "geometric tail")
    lower = sum(v*t**n for n, v in enumerate(seq[:20]))
    upper = lower + seq[20]*t**20/(1-ratio)
    total = (1+weight*t+t*t)/(1-t)**3
    check(lower < total < upper, "tail enclosure")
    return total


def transport_checks(drift=1):
    # Exact complex pairs for -d_t^2 + drift*d_t on exp(lambda*t) chi.
    # Compare the coefficients of chi, chi' and chi'' after energy subtraction.
    for r in (Q(1, 3), Q(1), Q(19, 2), Q(10**6)):
        a = Q(1, 2)
        energy = Q(1, 4) + r*r
        for t in (1, 3, 17, 100):
            zeroth = (-a*a+r*r+drift*a-energy, -2*a*r+drift*r)
            first = ((drift-2*a)/t, -2*r/t)
            second = (-Q(1, t*t), 0)
            check(zeroth == (0, 0) and first == (0, -2*r/t)
                  and second == (-Q(1, t*t), 0), "transport cancellation")
    return 16


def main():
    print("PC-7033 | exact finite checks")
    print("PASS tree density, walks through 24 and sphere Gram entries =", tree_checks())
    entries, norm = product_checks()
    print("PASS product Gram entries =", entries, "| filter norm squared =", norm)
    print("PASS diagonal relation, filtered moments and product Parseval")
    print("PASS finite localization and spectral splits =", localization_checks())
    print("PASS scaled matrix commutators =", tube_checks())
    print("PASS multinomial types =", type_checks())
    print("PASS rational majorant of each series in (9) =", tail_checks())
    print("PASS hyperbolic transport identities =", transport_checks())
    controls = [
        ("tree density", lambda: tree_checks(density_shift=1)),
        ("sphere Gram", lambda: tree_checks(change=-1)),
        ("product normalization", lambda: product_checks(drop_factor=True)),
        ("filter norm", lambda: product_checks(omit_square=True)),
        ("spectral split", lambda: localization_checks(erase_complement=True)),
        ("commutator scale", lambda: tube_checks(exponent=1)),
        ("type count", lambda: type_checks(shrink=True)),
        ("tail numerator", lambda: tail_checks(weight=5)),
        ("transport cancellation", lambda: transport_checks(drift=0)),
    ]
    for expected, trial in controls:
        try:
            trial()
        except WrongIdentity as error:
            if str(error) != expected:
                raise
            print("EXPECTED FAIL |", expected)
        else:
            raise WrongIdentity("negative control survived: "+expected)
    print("PASS all positive checks and", len(controls), "rejected mutations")
    print("Scope: finite identities only. The general results require the written proof.")


if __name__ == "__main__":
    main()

