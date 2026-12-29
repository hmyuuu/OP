"""PC-11303. Finite exact audits for the analytic proof, standard library only."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import factorial, prod, comb


class Rejected(Exception):
    pass


def require(ok, detail):
    if not ok:
        raise Rejected(detail)


def bits(k):
    return product((0, 1), repeat=k)


# Low-degree polynomials in t = i sin(alpha), in increasing order.
def trim(p):
    p = list(p)
    while len(p) > 1 and not p[-1]:
        p.pop()
    return tuple(p)


def add(p, q, scale=1):
    a = list(p) + [0] * max(0, len(q) - len(p))
    for i, val in enumerate(q):
        a[i] += val * scale
    return trim(a)


def mul(p, q):
    a = [0] * (len(p) + len(q) - 1)
    for i, v in enumerate(p):
        for j, w in enumerate(q):
            a[i + j] += v * w
    return trim(a)


def linear_product(slopes):
    p = (1,)
    for val in slopes:
        if val:
            p = add(p, (0,) + p, val)
    return p


def inv_sinh(x, y):
    # sinh(log y - log x)^{-1}, extended algebraically to signed nodes
    return Q(2*x*y, y*y-x*x)


def weight(ell):
    return (-1)**sum(ell) * (len(ell) - 2*sum(ell))


@lru_cache(None)
def bit_sum(nodes, pole=None, bit_sign=1):
    """Rational part in (2). For a pole, include c^2 and strip i/(2 pi)
    as well as the spectator minimal factors from its residue."""
    k = len(nodes)
    edges = [(i, j, inv_sinh(nodes[i], nodes[j]))
             for i, j in combinations(range(k), 2) if (i, j) != pole]
    total = (0,)
    for ell in bits(k):
        w = weight(ell)
        if pole is not None:
            i, j = pole
            w *= -(ell[j] - ell[i])
        if w:
            term = linear_product(bit_sign * (ell[i]-ell[j]) * h
                                  for i, j, h in edges if ell[i] != ell[j])
            total = add(total, term, w)
    return total


def bootstrap(change=""):
    # Treat t/h as a formal variable. After the shift identity the common
    # denominator is 1-t/h for a spectator following the annihilating pair.
    for first, spectator in bits(2):
        second = 1-first
        p = linear_product([first-spectator, spectator-second])
        require(p == (1, 2*first-1), "single spectator numerator")
    count = 0
    for k in range(1, 9):
        nodes = tuple(range(2, k+2))
        base = bit_sum(nodes)
        require((base == (0,)) == (k % 2 == 0), "elementary parity")
        require(base == bit_sum(nodes[::-1]), "rational permutation")
        require(all(c == 0 for c in base[1::2]), "real rational part")
        for ell in bits(k):
            reflected = tuple(1-b for b in ell[::-1])
            require(weight(reflected) == (-1)**(k+1)*weight(ell), "adjoint sign")
        if k > 7:
            continue
        for i, j in combinations(range(k), 2):
            xs = list(nodes)
            xs[j] = -xs[i]
            others = tuple(x for a, x in enumerate(xs) if a not in (i, j))
            # Common denominator of the spectator minimal factors:
            # 1+t/h for intervening slots, 1-t/h otherwise.
            # Clearing this denominator in FD4 gives the difference below.
            h = [inv_sinh(xs[i], x) for x in others]
            rhs = mul(bit_sum(others),
                      add(linear_product(-v for v in h), linear_product(h), -1))
            lhs = bit_sum(tuple(xs), (i, j), -1 if change == "orientation" else 1)
            if change == "residue":
                lhs = mul((-1,), lhs)
            if change == "exchange":
                # Deliberately drop the intervening S product on the RHS.
                g = [inv_sinh(xs[i], x) for x in xs[i+1:j]]
                lhs = mul(lhs, linear_product(-v for v in g))
                rhs = mul(rhs, linear_product(g))
            require(lhs == rhs, "residue k={} slots={},{}".format(k, i+1, j+1))
            count += 1
    return count


# Boundary powers at z=0 or i*pi, independent of the rapidity samples.
def orders(flip=True):
    for cross, left, right in bits(3):
        same = left == (right ^ (cross if flip else 0))
        order_w = (int(left == right) if not cross else -int(left != right))
        extracted = (1 - 2*cross) * int(same)
        require(order_w - extracted == 0, "uncancelled edge divisor")


def pfaffians(change=""):
    """Fixed-side Laplace expansion with signs, dummies and untouched product."""
    cases = leaves = 0
    for k in range(1, 10):
        for cut in range(k+1):
            small = set(range(cut)) if cut <= k-cut else set(range(cut, k))
            n = len(small)
            # X=exp(z) includes the minus sign at the upper node.
            xs = tuple((a+2) * (1 if a < cut else -1) for a in range(k))
            values = {(a, b): Q(xs[b]-xs[a], xs[b]+xs[a])
                      for a, b in combinations(range(k), 2)}
            values.update({(a, k): Q(1) for a in range(k)})  # k is dummy

            @lru_cache(None)
            def direct(ids):
                return prod((values[p] for p in combinations(ids, 2)), start=Q(1))

            @lru_cache(None)
            def expand(ids):
                a = next((i for i, v in enumerate(ids) if v in small), None)
                if a is None:
                    val = direct(ids)
                    if change == "rest" and len([w for w in ids if w != k]) >= 2:
                        val = Q(1)
                    return ((val, (), tuple(w for w in ids if w != k)),)
                ans = []
                for b in range(len(ids)):
                    if b == a:
                        continue
                    i, j = sorted((a, b))
                    pair = ids[i], ids[j]
                    sign = 1 if change == "pf-sign" else (-1)**(j-i-1)
                    factor = sign * values[pair]
                    rest = ids[:i]+ids[i+1:j]+ids[j+1:]
                    crossing = pair[0] < cut <= pair[1] < k
                    for v, used, kept in expand(rest):
                        ans.append((factor*v, (pair if crossing else ())+used, kept))
                return tuple(ans)

            for ell in bits(k):
                colors = tuple(e ^ int(i >= cut) for i, e in enumerate(ell))
                groups = [tuple(i for i in range(k) if colors[i] == c) for c in (0, 1)]
                one, two = [expand(ids + ((k,) if len(ids) % 2 else ())) for ids in groups]
                require(len(one)*len(two) <= (k+1)**n, "partial expansion count")
                value = Q(0)
                for (v, used, kept), (w, more, rest) in product(one, two):
                    pairs = used + more
                    retained = kept + rest
                    l = len(pairs)//2
                    require(len(set(pairs)) == 2*l <= 2*n, "disjointness")
                    require(not set(retained).intersection(pairs), "differentiated remainder")
                    require(len(retained) == k-n-l, "restored block size")
                    require(comb(k, 2)-comb(len(retained), 2) <= 2*n*k, "edge count")
                    value += v*w
                    leaves += 1
                require(value == prod(direct(ids) for ids in groups),
                        "two-color product k={} cut={}".format(k, cut))
                cases += 1
            direct.cache_clear()
            expand.cache_clear()
    return cases, leaves


# Rational enclosures. All intervals below are endpoint pairs. Multiplication
# and division are used only for nonnegative intervals with positive divisors.
def atan_reciprocal(d):
    # Alternating series at 1/d.
    total = sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(12))
    return total, total + Q(1, 25*d**25)


def pi_bounds():
    a, b = atan_reciprocal(5)
    c, d = atan_reciprocal(239)
    lo, hi = 16*a-4*d, 16*b-4*c
    scale = 10**15
    return (lo*scale//1)*Q(1, scale), (hi*scale//1+1)*Q(1, scale)


def times(*args):
    require(all(0 <= a <= b for a, b in args), "interval positivity")
    return prod(a for a, _ in args), prod(b for _, b in args)


def ratio(x, y):
    require(y[0] > 0, "positive denominator")
    return times(x, (1/y[1], 1/y[0]))


def scale(x, r):
    return times(x, (Q(r), Q(r)))


@lru_cache(None)
def hyperbolic(arg, odd):
    # Series of cosh (odd=0) or sinh (odd=1), with a geometric upper tail.
    def bound(t, upper):
        term, total = Q(1) if not odd else t, Q(0)
        for j in range(odd, 48, 2):
            total += term
            term *= t*t/Q((j+1)*(j+2))
        r = t*t/Q(49*50)
        require(0 <= r < 1, "Taylor remainder ratio")
        return total + term/(1-r) if upper else total
    return bound(arg[0], False), bound(arg[1], True)


# Tables for cos(2*j*alpha) starting at j=0, alpha = pi/d.
cos_tables = {2: (1, -1), 3: (1, Q(-1, 2), Q(-1, 2)),
              4: (1, 0, -1, 0), 6: (1, Q(1, 2), Q(-1, 2), -1, Q(-1, 2), Q(1, 2))}


def fourier(change=""):
    pi = pi_bounds()
    require(3 < pi[0] < pi[1] < Q(22, 7), "pi interval")
    count = 0
    for d, table in cos_tables.items():
        s2 = Q(1-table[1])/2
        for lam in (Q(1, 16), Q(1, 3), Q(1), Q(3, 2), Q(3)):
            # Compare independent series and hyperbolic representations of D-hat.
            t = scale(pi, lam/2)
            sh = hyperbolic(t, 1)
            ch = hyperbolic(t, 0)
            a = hyperbolic(scale(t, Q(1, d)), 1)
            b = hyperbolic(scale(t, Q(d-1, d)), 1)
            closed = scale(ratio(times(pi, a, b), sh), 2/lam)
            if change == "factor":
                closed = scale(closed, 2)
            cutoff = 128
            trunc = sum(4*(1-table[j % d])/(4*j*j+lam*lam)
                        for j in range(1, cutoff+1))
            tail = Q(0) if change == "tail" else Q(2, cutoff)
            require(trunc <= closed[0] <= closed[1] <= trunc+tail, "D transform")
            # Shift in (5). Intersect independently enclosed expressions.
            h = scale(ratio(closed, times(ch, ch)), Q(1, 2))
            shifted = scale(times(ch, h), 2)
            co = hyperbolic(scale(t, Q(d-2, d)), 0)
            diff = ch[0]-co[1], ch[1]-co[0]
            log_transform = scale(ratio(times(pi, diff),
                                        hyperbolic(scale(t, 2), 1)), 2/lam)
            lo = max(shifted[0], log_transform[0])
            hi = min(shifted[1], log_transform[1])
            require(lo <= hi and max(shifted[1]-shifted[0],
                                      log_transform[1]-log_transform[0]) < Q(1, 10**10),
                    "shift identity intervals")
            symbol = h[1] - trunc/2
            if lam <= 1:
                require(closed[0] >= 8*s2/5, "low-frequency mass")
                require(symbol <= Q(1, cutoff) - s2*lam**2/5, "quadratic loss")
            else:
                require(symbol <= Q(1, cutoff), "high-frequency error")
            count += 1
    return count


def diagonal(change=""):
    # x_i=i*log(2)/2 gives rational exponentials. The identity (13)
    # before truncation loss is linear in any even H, so use a rational probe.
    count = 0
    for k in range(1, 8):
        for d, table in cos_tables.items():
            jmax = (k+1)**2
            D = [sum(Q(1-table[j % d], j*2**(j*r)) for j in range(1, jmax+1))
                 for r in range(k)]
            H = [Q(2, 3+r*r) for r in range(k)]
            for ell in bits(k):
                signs = tuple(1-2*b for b in ell)
                lhs = sum(H[j-i] - (ell[i] == ell[j])*D[j-i]
                          for i, j in combinations(range(k), 2))
                charge = sum(D[abs(i-j)]*signs[i]*signs[j]
                             for i in range(k) for j in range(k))
                total = sum(H[abs(i-j)] - D[abs(i-j)]/2
                            for i in range(k) for j in range(k))
                require(charge >= 0, "positive charge channel")
                rhs = total/2 + (1 if change == "charge" else -1)*charge/4
                if change != "diagonal":
                    rhs += k*(D[0]-H[0])/2
                require(lhs == rhs, "channel decomposition")
                count += 1
    # The coefficient of s^2/pi after integration, including 1/(2*pi).
    require(Q(1, 2)*Q(1, 2)*Q(1, 2)*Q(1, 4)*Q(8, 5)*Q(2, 3)*Q(1, 4)
            == Q(1, 120), "coercivity coefficient")
    # Positive truncation error relative to q at J=(q+1)^2. We use
    # q/(q+1)<1, pi>3, exp(-pi*sqrt(J)) <= 1/(pi*sqrt(J)).
    require((2 + Q(16, 9))/12 < Q(1, 3), "integrated truncation error")
    # log(q+2) >= log(3) >= 2/3 by integrating 1/x on [1,3].
    require(Q(4, 3) <= (4-2)*Q(2, 3), "positive constant in (12)")
    return count


def differences(change=""):
    # Audit the substitution / difference expansion in (15) on a coupled
    # coefficient, allowing exact equality of individual paired arguments.
    count = 0
    for l in range(1, 7):
        for equal in bits(l):
            v = tuple(Q(j+1, 3) for j in range(l))
            u = tuple(v[j] + Q(1-equal[j], 2) for j in range(l))

            def coeff(y):
                return (1 + sum((i+1)*z for i, z in enumerate(y)))**(l+1)

            substituted = {mask: coeff(tuple(u[j] if b else v[j]
                                             for j, b in enumerate(mask)))
                           for mask in bits(l)}
            total = 0
            for mask in bits(l):
                axes = [i for i, b in enumerate(mask) if b]
                term = 0
                for subset in bits(len(axes)):
                    keep = [0]*l
                    for i, val in zip(axes, subset):
                        keep[i] = val
                    sign = 1 if change == "minus" else (-1)**(len(axes)-sum(subset))
                    term += sign * substituted[tuple(keep)]
                if any(equal[j] for j in axes):
                    require(term == 0, "coincidence cancellation")
                total += term
            require(total == coeff(u), "mixed difference identity")
            count += 1
    return count


def sectors(change=""):
    count = 0
    for k in range(25):
        for j in range(61):
            require(factorial(k+j) <= factorial(k)*factorial(j)*2**(k+j),
                    "entire-vector coefficient")
        for n in range(k+1):
            for m in range(31):
                # Sequentially square each creation/annihilation coefficient.
                direct = prod(range(k-n+1, k+1))*prod(range(k-n+1, k-n+m+1))
                direct = Q(direct, (factorial(m)*factorial(n))**2)
                denominator = factorial(m)*factorial(n)
                if change != "spectator":
                    denominator *= factorial(k-n)
                formula = Q(factorial(k)*factorial(k-n+m), denominator**2)
                require(direct == formula, "normal monomial spectator factorial")
                count += 1
    return count


def main():
    print("PC-11303 | exact finite audits for proof.md")
    print("Residue polynomials through k=7, all slot pairs:", bootstrap())
    print("Parity, reflection signs and reversal through k=8: PASS")
    orders()
    print("Boundary orders for all 8 edge types: PASS")
    cases, leaves = pfaffians()
    print("Two-color Pfaffians through k=9:", cases, "splits and bit strings,", leaves, "terms")
    print("Fourier intervals and symbol bounds:", fourier(), "cases")
    print("Quadratic channel identities:", diagonal(), "cases")
    print("Mixed differences with and without coincidences:", differences(), "cases")
    print("Squared monomial factors:", sectors(), "cases | entire-vector bound: PASS")
    controls = [
        ("reverse rational orientation", bootstrap, "orientation"),
        ("reverse residue sign", bootstrap, "residue"),
        ("omit intervening exchanges", bootstrap, "exchange"),
        ("omit color flip", orders, False),
        ("erase Pfaffian signs", pfaffians, "pf-sign"),
        ("drop untouched product", pfaffians, "rest"),
        ("double Fourier symbol", fourier, "factor"),
        ("erase truncation tail", fourier, "tail"),
        ("omit self interaction correction", diagonal, "diagonal"),
        ("reverse charge sign", diagonal, "charge"),
        ("erase difference signs", differences, "minus"),
        ("omit spectator factorial", sectors, "spectator"),
    ]
    for label, test, arg in controls:
        try:
            test(arg)
        except Rejected as error:
            print("REJECTED |", label, "|", error)
        else:
            raise RuntimeError("negative control survived: " + label)
    print("PASS | all positive audits and", len(controls), "expected rejections")
    print("Analytic estimates and operator-domain arguments require the written proof.")


if __name__ == "__main__":
    main()
