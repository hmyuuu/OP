"""Offline exact checks for PC-15464. All vector arithmetic is mod 2 or 3."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product


class Rejected(Exception):
    pass


def require(ok, why):
    if not ok:
        raise Rejected(why)


def words(p, n):
    return tuple(product(range(p), repeat=n))


def add(x, y, p, sign=1):
    return tuple((a + sign*b) % p for a, b in zip(x, y))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def gram(p):
    # For fixed shift, the Gram entries are character sums over one digit.
    # Different shifts have disjoint ket support. Reduce w^(p-1) by
    # 1+w+...+w^(p-1)=0, exactly for both primes.
    for z, t in words(p, 2):
        counts = Counter((z-t)*x % p for x in range(p))
        coeff = tuple(counts[i] - counts[p-1] for i in range(p-1))
        require(coeff == (p*int(z == t),) + (0,)*(p-2), "Bell Gram")


def mix(x, fault):
    a, b = x
    if fault == "parallel rows":
        return ((a+b) % 3, (2*a+2*b) % 3)
    if fault == "two matched Bell pairs":
        return x
    if fault == "unmixed first digit":
        return (a, (a+2*b) % 3)
    return ((a+b) % 3, (a+2*b) % 3)


def marginals(resource):
    # Each ket has amplitude 1/3. Trace on equal complementary labels,
    # retaining every matrix entry, in units of 1/9.
    kets = [a+b for a, b in resource.items()]
    expected = Counter({(x, x): 1 for x in words(3, 2)})
    for keep in combinations(range(4), 2):
        drop = tuple(i for i in range(4) if i not in keep)

        def cut(x, idx):
            return tuple(x[i] for i in idx)

        reduced = Counter((cut(x, keep), cut(y, keep))
                          for x in kets for y in kets
                          if cut(x, drop) == cut(y, drop))
        require(reduced == expected, "two-body marginal")


def four_bits(x):
    return tuple(bit for digit in x for bit in divmod(digit, 2))


def verify(p, fault=""):
    n = 4 if p == 2 else 2
    space = words(p, n)
    logical = words(3, 2)
    d = len(space)
    gram(p)
    encoding = {x: four_bits(x) if p == 2 else x for x in logical}
    if fault == "encoding collision":
        encoding[2, 2] = encoding[0, 0]
    require(len(set(encoding.values())) == 9 and
            set(encoding.values()) <= set(space), "encoding")
    # Independent decoder, defined on the valid subspace only.
    decode = {four_bits(x) if p == 2 else x: x for x in logical}
    if fault == "swap outputs":
        decode = {k: v[::-1] for k, v in decode.items()}

    resource = {a: a if p == 2 else mix(a, fault) for a in space}
    if fault == "flip one Bell pair":
        resource = {a: add(b, (1, 0, 0, 0), p) for a, b in resource.items()}
    require(set(resource.values()) == set(space), "Schmidt spectrum")
    if p == 3:
        marginals(resource)

    outcomes = list(product(space, repeat=2))
    if fault == "drop last outcome":
        outcomes.pop()
    if fault == "repeat first outcome":
        outcomes[-1] = outcomes[0]
    require(len(set(outcomes)) == d*d, "outcome coverage")
    # Contract a normalized resource and a normalized Bell bra. Each
    # nonzero coefficient has modulus 1/d and a phase given by an exponent.
    amplitude = Fraction(1, d + int(fault == "wrong normalization"))
    total = Fraction(0)
    overlap = Fraction(0)
    for shift, phase in outcomes:
        common = None
        diagonal = 0
        for x, code in encoding.items():
            # Bra support on (code, code+shift), contracted with resource.
            a = add(code, shift, p)
            b = resource[a]
            exponent = -dot(phase, code)
            if fault == "phase on resource" and a == space[-1]:
                exponent += 1
            if p == 3 and fault != "omit inverse":
                u, v = b
                b = ((2*u-v) % 3, (v-u) % 3)
            if fault != "omit shift":
                b = add(b, shift, p, 1 if fault == "wrong shift sign" else -1)
            if fault != "omit phase":
                exponent += (-1 if fault == "wrong phase sign" else 1)*dot(phase, b)
            require(b in decode, "code leakage")
            require(decode[b] == x, "wrong output")
            if common is None:
                common = exponent % p
            require(exponent % p == common, "relative phase")
            diagonal += 1
        # A common phase is allowed. Each corrected Kraus operator is
        # scalar times I_9, hence its action on all 81 matrix units is known.
        total += amplitude**2
        overlap += (diagonal*amplitude/len(logical))**2
    require(total == 1, "trace preservation")
    require(overlap == 1 and overlap > Fraction(8, 9), "Choi overlap")
    return len(outcomes), amplitude**2


def main():
    for p, name in [(2, "four binary links"), (3, "two qutrits per photon")]:
        count, weight = verify(p)
        print(f"PASS {name}: {count} branches, weight {weight} each, total 1")
        print("  Bell Gram = I; all 81 matrix units preserved; no leakage")
        if p == 3:
            print("  6/6 two-qutrit reductions = I_9/9 (all entries checked)")
    print("PASS ideal normalized Choi overlap 1 > 8/9 for Schmidt number <= 8")
    tests = [
        (2, "encoding collision", "encoding"),
        (2, "swap outputs", "wrong output"),
        (2, "flip one Bell pair", "wrong output"),
        (2, "omit shift", "wrong output"),
        (2, "omit phase", "relative phase"),
        (2, "phase on resource", "relative phase"),
        (2, "drop last outcome", "outcome coverage"),
        (2, "repeat first outcome", "outcome coverage"),
        (2, "wrong normalization", "trace preservation"),
        (3, "parallel rows", "Schmidt spectrum"),
        (3, "two matched Bell pairs", "two-body marginal"),
        (3, "unmixed first digit", "two-body marginal"),
        (3, "omit inverse", "wrong output"),
        (3, "wrong shift sign", "wrong output"),
        (3, "wrong phase sign", "relative phase"),
        (3, "phase on resource", "relative phase"),
    ]
    for i, (p, fault, expected) in enumerate(tests, 1):
        try:
            verify(p, fault)
        except Rejected as err:
            if str(err) != expected:
                raise
            print(f"REJECT {i:02d} p={p} {fault} [{err}]")
        else:
            raise RuntimeError("mutation survived: " + fault)
    print(f"PASS {len(tests)}/{len(tests)} negative controls rejected as expected")


if __name__ == "__main__":
    main()
