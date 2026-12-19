#!/usr/bin/env python3
"""Exact finite-algebra and scaling checks for the dilute-gas estimates."""
import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

if not __debug__ or sys.flags.optimize:
    raise SystemExit("Optimized Python is disabled for this verifier.")


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def add(*args):
    out = {}
    for a in args:
        for w, c in a.items():
            out[w] = out.get(w, 0) + c
    return {w: c for w, c in out.items() if c}


def scale(x, a):
    return {w: x*c for w, c in a.items() if x*c}


@lru_cache(None)
def normal(w):
    # Positive letters create. Sort descending with CAR contractions.
    for j, (a, b) in enumerate(zip(w, w[1:])):
        if a == b:
            return {}
        if a < b:
            t = scale(-1, normal(w[:j]+(b, a)+w[j+2:]))
            if a == -b:
                return add(t, normal(w[:j]+w[j+2:]))
            return t
    return {w: 1}


def mul(*args):
    out = {(): 1}
    for a in args:
        out = add(*(scale(c*d, normal(u+v)) for u, c in out.items()
                    for v, d in a.items()))
    return out


def op(*w):
    return normal(w)


def adj(a):
    return add(*(scale(c, op(*(-i for i in reversed(w)))) for w, c in a.items()))


def anti(a, b):
    return add(mul(a, b), mul(b, a))


def comm(a, b):
    return add(mul(a, b), scale(-1, mul(b, a)))


def square(a):
    return mul(adj(a), a)


def vacuum(a):
    return {w: c for w, c in a.items() if all(i > 0 for i in w)}


def check_triples(sign=1):
    # Identity with arbitrary coincident/noncoincident labels in three bands.
    for i, j in product(product((1, 2), (3, 4), (5, 6)), repeat=2):
        a = op(*i)
        b = op(*j)
        number = [op(y, -x) for x, y in zip(i, j)]
        delta = [scale(int(x == y), op()) for x, y in zip(i, j)]
        terms = []
        for mask in range(7):
            r = bin(mask).count("1")
            terms.append(scale([1, -1, sign][r],
                               mul(*(number[l] if mask & (1 << l) else delta[l]
                                     for l in range(3)))))
        check(anti(adj(a), b) == add(*terms), "triple contraction signs")


def check_high(sign=1):
    # Each low spin has a particle and a hole. The third pair of modes is high.
    # Non-diagonal high indices exercise the exchange term.
    X = [add(op(3, 1), scale(2, op(-4, 1)), scale(-3, op(3, -2))),
         add(scale(-2, op(3, 1)), op(3, -2), op(-4, 1))]
    z = add(*(mul(op(5+i), x) for i, x in enumerate(X)))
    exchange = add(*(mul(op(5+j), comm(y, adj(x)), op(-5-i))
                     for i, x in enumerate(X) for j, y in enumerate(X)))
    check(exchange != {}, "degenerate high test")
    check(anti(adj(z), z) == add(*(square(x) for x in X), scale(sign, exchange)),
          "high commutator sign")
    for i, j, a, b in product((1, -2), (3, -4), (1, -2), (3, -4)):
        rhs = add(scale(int(i == a), op(j, -b)), scale(int(j == b), op(i, -a)),
                  scale(-int(i == a and j == b), op()))
        check(comm(op(j, i), adj(op(b, a))) == rhs, "physical pair commutator")


def check_trial(sign=-1):
    # Two possible momenta per spin and per side. Enforce conservation of
    # total momentum, with differently weighted overlapping monomials.
    d = {i: F(i*i+1, 5) for i in range(1, 9)}
    eta = F(1, 11)
    b, w = {}, {}
    for i, j, v, u in product((1, 2), (3, 4), (5, 6), (7, 8)):
        if i+j+8 != u+v:
            continue
        a = scale(F(i+2*j-u, 7), op(i, j, v, u))
        w = add(w, a)
        b = add(b, scale(1/(d[i]+d[j]+d[v]+d[u]+eta), a))
    check(bool(mul(b, b)) and not mul(b, b, b), "trial degree")
    psi = add(op(), scale(sign, b), scale(F(1, 2), mul(b, b)))
    t = {i: comm(op(-i), b) for i in d}
    check(add(*(scale(d[i]+eta/4, mul(op(i), t[i])) for i in d)) == w,
          "four-leg energy split")
    for i in d:
        check(not vacuum(mul(add(op(-i), t[i]), psi)), "trial first derivative")
        for j in d:
            c = anti(op(-j), t[i])
            diff = add(op(-j, -i), c, mul(t[i], t[j]))
            check(not vacuum(mul(diff, psi)), "trial second derivative")
    h = add(*(scale(d[i], op(i, -i)) for i in d), w, adj(w))
    rhs = add(*(scale(-d[i]-eta/2, square(t[i])) for i in d))
    check(not mul(adj(psi), add(h, scale(-1, rhs)), psi).get((), 0),
          "trial kinetic plus interaction")
    check(sum(F(1) for _ in psi) > 2, "nontrivial trial")


    # A two-slot shell, one hole pair. The creation polynomial shares
    # individual and paired labels with the seed.
    jp = add(op(7, 5), op(8, 6))
    jm = adj(jp)
    dressed = vacuum(mul(psi, jp))
    check(dressed != jp, "seed dressing is trivial")
    jm_tilde = add(*(mul(add(op(-j), t[j]), add(op(-i), t[i]))
                     for i, j in [(7, 5), (8, 6)]))
    check(vacuum(mul(jp, jm_tilde, dressed)) == scale(2, dressed),
          "dressed shell conjugation")


def check_powers(t=F(1, 2)):
    # Exponents in k. m, D, f and b are the targets for excitation count,
    # kinetic square, far-shell count and high-particle count per volume.
    m, D = F(9, 2), F(8)
    f = min(5, D-2-t)
    b = min(5, D-2)
    check(min(3+F(3, 2), 5, D-2-F(3, 2)) == m, "shell closure")
    check((D-3)*F(1, 2)+2 == m, "balanced shell power")
    errors = {
        "quartic all near": 3+t+m,
        "two far endpoints": 3+f,
        "mixed": 3+(t+m+f)/2,
        "far residual": 3+(m+D-2-t)/2,
        "far S": 3+(m+2+m)/2,
        "low weighted contractions": 4+m,
        "high commutator": 3+b,
        "hole regularizer": 5+(5+m)/2,
        "trial reversed products": 4+5,
        "trial pair derivative": 2*(6-2),
        "trial cubic product": 5+5,
        "same-spin free pair": 2*(3+1),
    }
    check(min(errors.values()) >= D, "error power below eight")
    check(4+m > D and 4+5 > D, "logarithm slack")
    # Pair-block geometry with |Q|/k = k^a. At the endpoints and all
    # intermediate a, the two affine powers agree.
    for a in (F(0), F(1, 3), F(3, 2)):
        s = 1+a/3
        check(3+2*s-a == D-2-s == 5-a/3, "two-shell balance")
    check(2*m-1 == D and m+F(7, 2) == D, "seed energy costs")
    check((5-m)/2 == F(1, 4), "relative error for shell coherence")
    check((m-3)/3 == F(1, 2), "density exponent")


def check_pairs():
    # Uniform hard-core pairs on four edges with two occupied.
    from itertools import combinations
    pairs = [op(2*i+1, 2*i+2) for i in range(4)]
    psi = add(*(mul(a, b) for a, b in combinations(pairs, 2)))
    norm = mul(adj(psi), psi)[()]
    gram = [[F(2*mul(adj(psi), x, adj(y), psi).get((), 0), norm)
             for y in pairs] for x in pairs]
    check(all(sum(row) == 3 for row in gram), "pair normalization")
    check(all(gram[i][i] == 1 for i in range(4)), "pair diagonal")
    check(all(gram[i][j] == F(2, 3) for i in range(4)
              for j in range(4) if i != j), "pair off-diagonal")


def main():
    print("Scope: exact finite CAR tests, trial identities, power counting and pair normalization.")
    print("The analytic estimates and limiting arguments require the written proof.")
    for name, fn in (("triple contractions", check_triples),
                     ("high commutator", check_high),
                     ("quartic exponential and dressed shell", check_trial),
                     ("exponent closure", check_powers),
                     ("pair density", check_pairs)):
        fn()
        print("PASS", name)
    for fn, arg, expected in ((check_triples, -1, "triple contraction signs"),
                              (check_high, -1, "high commutator sign"),
                              (check_trial, 1, "trial first derivative"),
                              (check_powers, F(1, 4), "error power below eight")):
        try:
            fn(arg)
        except ArithmeticError as exc:
            check(str(exc) == expected, "wrong control failure")
            print("REJECTED mutation:", expected)
        else:
            raise ArithmeticError("negative control survived")
    print("PASS all checks")


if __name__ == "__main__":
    main()
