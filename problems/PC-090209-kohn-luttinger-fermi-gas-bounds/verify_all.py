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


def check_psd(matrix, message):
    """Exact Schur complements, including singular positive semidefinite forms."""
    check(all(matrix.get((j, i), 0) == x for (i, j), x in matrix.items()),
          "asymmetric Gram matrix")
    for i in range(64):
        pivot = matrix.get((i, i), 0)
        row = [(j, matrix[i, j]) for j in range(i+1, 64) if matrix.get((i, j))]
        check(pivot >= 0 and (pivot > 0 or not row), message)
        for j, x in row:
            for k, y in row:
                matrix[j, k] = matrix.get((j, k), 0) - F(x*y, pivot)


def contraction_gram(q, external, weights, volume, free, create=False, fault=None):
    # Independent occupation-basis implementation. One row per external
    # momentum, contracted tuple and final configuration. Sum amplitudes
    # before squaring so the Gram matrix includes interference.
    rows = {}
    for p in product((0, 1), repeat=3):
        r = p[0] + p[1] - p[2]
        fixed = tuple(p[j] for j in range(3) if j not in free)
        coeff = F(external[r], volume)
        for j in range(3):
            if fault != "drop" or j not in free:
                coeff *= q[j][p[j]]
        bits = [1 << (2*j+p[j]) for j in free]
        if create:
            bits.reverse()
        for initial in range(64):
            state, amp = initial, coeff
            for bit in bits:
                if bool(state & bit) == create:
                    break
                if bin(state & (bit-1)).count("1") % 2:
                    amp = -amp
                state ^= bit
            else:
                row = rows.setdefault((r, fixed, state), {})
                row[initial] = row.get(initial, 0) + amp

    gram = {}
    for (r, _, _), row in rows.items():
        factor = F(weights[r], volume)
        if fault == "volume" and len(free) == 3:
            factor *= volume
        for i, x in row.items():
            for j, y in row.items():
                gram[i, j] = gram.get((i, j), 0) + factor*x*y
    return {key: val for key, val in gram.items() if val}


def check_multipliers(fault=None):
    # Two momenta in each of three distinct classes. Check the bounds
    # for every vector in this Fock space, for two volumes and both weights.
    q = ((F(1, 4), F(-1, 8)), (F(1), F(-1, 2)), (F(1), F(1, 3)))
    legs = (0, 1, 2)
    for V, lam in product((5, 11), (0, 1)):
        ext = {-1: F(1), 0: F(-1), 1: F(1), 2: F(-1, 2) if lam else F(-1)}
        weights = {r: abs(r*r-1)**lam for r in ext}
        E = sum(weights[r]*ext[r]**2 for r in ext)/V
        mass = [sum(x*x for x in leg)/V for leg in q]
        signed = {}
        # The vacuum and the three two-body terms bound both orientations
        # together. Compare this scalar bound with the two direct matrices.
        ceiling = E*mass[0]*mass[1]
        for mask in range(8):
            free = tuple(j for j in legs if mask & (1 << j))
            fixed = tuple(j for j in legs if j not in free)
            gram = contraction_gram(q, ext, weights, V, free, fault=fault)
            if len(free) >= 2:
                check(any(i != j and x for (i, j), x in gram.items()),
                      "missing interference terms")
            signed = add(signed, scale((-1)**len(free), gram))
            if not free:
                check(len(gram) == 64 and all(i == j and x <= ceiling
                          for (i, j), x in gram.items()), "vacuum mass bound")
                continue
            if len(free) == 2:
                ceiling += E*mass[free[0]]*mass[free[1]]
            if len(free) == 3:
                reverse = gram
            for c in free:
                if len(free) == 1:
                    prefactor = E*mass[fixed[0]]
                elif len(free) == 2:
                    b, = (j for j in free if j != c)
                    prefactor = E*mass[b]
                else:
                    a, b = (j for j in free if j != c)
                    prefactor = max(weights.values())*mass[a]*mass[b]
                bound = {}
                for state in range(64):
                    H = sum((q[c][p]**2 for p in (0, 1)
                             if state & (1 << (2*c+p))), F(0))/V
                    m = F(bin(state).count("1"), V)
                    check(0 <= H <= min(m, mass[c]), "CAR occupation bound")
                    bound[state, state] = prefactor*H
                check_psd(add(bound, scale(-1, gram)),
                          "free-leg bound for %d free mode%s"
                          % (len(free), "" if len(free) == 1 else "s"))
        direct = contraction_gram(q, ext, weights, V, legs, create=True)
        check(direct == signed, "signed contractions versus direct triple creation")
        check(direct[(0, 0)] > 0 and reverse[(63, 63)] > 0, "empty cubic test")
        check_psd(add({(i, i): ceiling for i in range(64)},
                      scale(-1, direct), scale(-1, reverse)),
                  "uniform cubic bound in both orientations")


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
    check(not anti(op(-2), t[1]) and bool(vacuum(mul(t[1], t[2], psi))),
          "same-spin product must survive the zero anticommutator")
    h = add(*(scale(d[i], op(i, -i)) for i in d), w, adj(w))
    rhs = add(*(scale(-d[i]-eta/2, square(t[i])) for i in d))
    check(not mul(adj(psi), add(h, scale(-1, rhs)), psi).get((), 0),
          "trial kinetic plus interaction")
    check(len(psi) > 2, "nontrivial trial")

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

    # Test both orientations of the cubic leg in the duality argument (35).
    def norm_sq(state):
        return sum((x*x for x in state.values()), F(0))

    def shell_cost(state):
        check(norm_sq(state) > 0, "zero shell test")
        return sum(norm_sq(vacuum(mul(x, state))) for i in (5, 6, 7, 8)
                   for x in (t[i], adj(t[i]))) / norm_sq(state)

    diff = vacuum(mul(add(jm_tilde, scale(-1, jm)), dressed))
    right, left = shell_cost(dressed), shell_cost(diff)
    check(norm_sq(diff) <= 3*(2*right+2*left+left*right)*norm_sq(dressed),
          "dressed shell Cauchy-Schwarz")


def check_time_bounds(fault=None):
    # Each mass contains exp(-2*share*epsilon*t). For x = epsilon*t,
    # x*exp(-2*share*x) <= 1/(2*share) follows from exp(y) >= y.
    share, spare = F(1, 8), F(1, 2)
    eps, size = 5, (3 if fault == "size" else 4)  # L >= k^(-size)
    check(4*share+spare == 1 and 2*share > 0, "damping split")
    check(min(2+size, 3*size) >= 1+eps, "lattice remainder exceeds k epsilon")
    check(eps-2 == 3, "logarithmic split scale")
    uniform = []
    for lam in (0, 1):
        # Short-time integrands have one t^(-3/2) in the squared norm.
        short = F(3, 2)/2
        check(short < 1 and 1/(1-short) == 4, "short-time integral")
        cost = -2*(1-short)
        vacuum = F(3+3+2*lam, 2)+cost
        counted = F(3+2*lam, 2)+cost  # sqrt(m) factored out
        check(2*vacuum == 5+2*lam == 2*counted+3, "short-time powers")
        for free in range(4):
            # Counts of decaying leg masses from E, operator norms, and H.
            external = int(free < 3)
            operator = (2, 1, 1, 2)[free]
            retained = int(free > 0 and fault != "discard")
            p = F(external+operator+retained, 2)
            check(p > 1, "nonintegrable long-time norm")
            # Squared integral of (1+u)^(-p) from 1 to infinity.
            integral_sq = F(2)**(2-2*p)/(p-1)**2
            check(integral_sq == 2, "long-time integral constant")
            power = 2*(lam+3*p-2)  # dt = k^(-2) du
            check(power == 2*vacuum, "long-time k power")
            if free:
                coarse = F(external+operator, 2)
                check(coarse == 1 and 2*(lam+3*coarse-2) == 2*counted,
                      "state-dependent logarithmic estimate")
        uniform.append(power)
    return tuple(uniform)


def check_powers(t=F(1, 2), uniform_logs=0):
    # An exponent at the target order has no room for a logarithm.
    low, weighted = check_time_bounds()
    high = min(6, 3+3)-1  # (k^6 + k^3 b)/k, before any energy estimate
    cubic = min(low, high)
    check(cubic == 5 and weighted == 7, "uniform cubic powers")
    mixed_power = 3-1  # k^3 m times the first integral in (13)
    check(mixed_power == 2 and 5+(3+cubic)/2 == 9, "mixed field and regularizer")
    # Closure before assuming the target sizes of m or the kinetic square.
    target = F(7, 2)
    D = F(8)
    check(3+cubic > D or (3+cubic == D and not uniform_logs),
          "logarithmic loss in far and high errors")
    check(1-t > 0 and min(3+t, 4-t, 4) >= target, "error power below eight")
    check(4 > target and 4 > 3 and 2*cubic > D, "logarithm slack")
    width = target-2
    check(target+3+width == D and target+cubic >= D,
          "absorption of excitation error")
    m = min(3+width, cubic, D-2-width)
    check(m == F(9, 2) and 2*m-1 == D, "shell closure")
    f = min(cubic, D-2-t)
    b = min(cubic, D-2)
    errors = {
        "quartic all near": 3+t+m,
        "two far endpoints": 3+f,
        "mixed": 3+(t+m+f)/2,
        "far residual": 3+(m+D-2-t)/2,
        "far S": 3+(m+mixed_power+m)/2,
        "high commutator": 3+b,
        "trial vacuum comparison": 3+cubic,
        "trial pair derivative": 2*(6-2),
        "same-spin free pair": 2*(3+1),
        "seed square": target+m,
        "seed contracted inner pair": 3+cubic,
        "seed shell pair": 2*m,
        "seed replacement of m_h by twice delta": 3+cubic,
    }
    check(min(errors.values()) >= D, "error power below eight")
    check(min(4+m, 4+cubic, 2*cubic) > D, "weighted and field logarithms")
    # The two powers are affine in a with theta=k^a. Verify both endpoints.
    for a in (F(0), width):
        s = 1+a/3
        check(1 <= s <= width and 3+2*s-a == D-2-s == cubic-a/3,
              "two-shell balance")
    check(D-2-1 == cubic and m-3 == 2-width/3, "outer momentum ranges")
    check((cubic-m)/2 == F(1, 4) and cubic >= (m+cubic)/2,
          "relative error for shell coherence")
    check((m-3)/3 == F(1, 2), "density exponent")


def check_log_loss(logs):
    check_powers(uniform_logs=logs)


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
    print("Scope: exact finite CAR and matrix inequalities, trial identities and scaling.")
    print("The analytic estimates and limiting arguments require the written proof.")
    for name, fn in (("triple contractions", check_triples),
                     ("free-leg bounds and cubic adjoints on a 64-dimensional Fock space",
                      check_multipliers),
                     ("lattice damping and both time integrals", check_time_bounds),
                     ("high commutator", check_high),
                     ("quartic exponential and dressed shell", check_trial),
                     ("exponent closure", check_powers),
                     ("pair density", check_pairs)):
        fn()
        print("PASS", name)
    for fn, arg, expected in ((check_triples, -1, "triple contraction signs"),
                              (check_multipliers, "drop",
                               "free-leg bound for 1 free mode"),
                              (check_multipliers, "volume",
                               "free-leg bound for 3 free modes"),
                              (check_time_bounds, "size",
                               "lattice remainder exceeds k epsilon"),
                              (check_time_bounds, "discard",
                               "nonintegrable long-time norm"),
                              (check_log_loss, 2,
                               "logarithmic loss in far and high errors"),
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
