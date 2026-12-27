#!/usr/bin/env python3
"""PC-11630. Offline, single-threaded, exact Bell-swap and witness checks."""

import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Run without -O or -OO so all checks are enabled.")


def matrix(n, entry):
    return tuple(tuple(entry(i, j) for j in range(n)) for i in range(n))


def scale(c, a):
    return matrix(len(a), lambda i, j: c * a[i][j])


def add(a, b):
    return matrix(len(a), lambda i, j: a[i][j] + b[i][j])


def tensor(a, b):
    n = len(b)
    return matrix(len(a) * n, lambda i, j: a[i//n][j//n] * b[i % n][j % n])


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def mean(rho, observable):
    return sum(rho[i][j] * observable[j][i] for i, j in product(range(4), repeat=2))


Z = ((1, 0), (0, -1))
X = ((0, 1), (1, 0))
ID = ((1, 0), (0, 1))
ZZ, XX = tensor(Z, Z), tensor(X, X)
W = matrix(4, lambda i, j: F(i == j, 4))
# Order Phi+, Phi-, Psi+, Psi-. Squared norm 2 avoids irrational amplitudes.
VECTORS = ((1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 1, 0), (0, 1, -1, 0))
P = tuple(matrix(4, lambda i, j: F(u[i]*u[j], 2)) for u in VECTORS)
SIGNS = tuple((mean(p, ZZ), mean(p, XX)) for p in P)
SINGLET = 3
BITS = (0, 1)
PM = (-1, 1)
AXES = (add(Z, X), add(Z, scale(-1, X)))  # divide each by sqrt(2)


def noisy(bell, v):
    return add(scale(v, P[bell]), scale(1-v, W))


def swap(left, right, outcome):
    """Unnormalized AC state from the Born rule on AB and B'C."""
    joint = tensor(left, right)
    effect = P[outcome]

    def entry(i, j):
        a, c = divmod(i, 2)
        aa, cc = divmod(j, 2)
        # k,l index the middle pair BB'. All four Bell projectors are real.
        return sum(effect[l][k] * joint[8*a + 2*k + c][8*aa + 2*l + cc]
                   for k, l in product(range(4), repeat=2))

    return matrix(4, entry)


def swap_identity():
    assert SIGNS == ((1, 1), (1, -1), (-1, 1), (-1, -1))
    assert all(sum(p[i][j] for p in P) == (i == j)
               for i, j in product(range(4), repeat=2))
    assert all(mean(p, q) == (i == j)
               for i, p in enumerate(P) for j, q in enumerate(P))
    count = 0
    for a, b, k in product(range(4), repeat=3):
        out = SIGNS.index(tuple(SIGNS[a][t]*SIGNS[b][t]*SIGNS[k][t] for t in BITS))
        # Both sides are separately affine in u,v. Four corners suffice identically.
        for u, v in product(BITS, repeat=2):
            actual = swap(noisy(a, u), noisy(b, v), k)
            assert actual == scale(F(1, 4), noisy(out, u*v))
            count += 1
    print(f"Bell swap identity: {count} exact matrix equalities, all input labels and outcomes.")


def branches(visibilities):
    """Keep each record and its subnormalized end state, with no discarded events."""
    states = {(): noisy(SINGLET, visibilities[0])}
    for v in visibilities[1:]:
        link = noisy(SINGLET, v)
        states = {r + (k,): swap(rho, link, k)
                  for r, rho in states.items() for k in range(4)}
    assert sum(map(trace, states.values())) == 1
    return states


def parity(record, axis):
    s = 1
    for k in record:
        s *= SIGNS[k][axis]
    return s


def local_table(v, sz, sx):
    """Conditional on a preset relay record, mix deterministic endpoint tables.

    This is an ordinary shared-variable model with no independence imposed.
    Its existence separates linear Bell tests from the nonlinear chain test.
    """
    table = {key: F(0) for key in product(BITS, BITS, PM, PM)}

    def insert(weight, a, c):
        for x, y in product(BITS, repeat=2):
            table[x, y, a[x], c[y]] += weight

    for r in PM:
        insert(v/4, (r, r), (r*sz, r*sz))
        insert(v/4, (r, -r), (r*sx, -r*sx))
        for s in PM:
            insert((1-v)/4, (r, r), (s, s))
    return table


def audit(visibilities):
    m = len(visibilities)
    v = F(1)
    for u in visibilities:
        v *= u
    states = branches(visibilities)
    i_score = j_score = chsh_scaled = F(0)
    cells = 0
    for record, rho in states.items():
        prob = trace(rho)
        assert prob == F(1, 4**(m-1))
        rz, rx = parity(record, 0), parity(record, 1)
        sz, sx = (-1)**m * rz, (-1)**m * rx
        assert rho == scale(prob, noisy(SIGNS.index((sz, sx)), v))
        table = local_table(v, sz, sx)
        for axis in (X, Z):
            assert mean(rho, tensor(axis, ID)) == mean(rho, tensor(ID, axis)) == 0
        # After a frame correction take Z,X on the left and (Z +/- X)/sqrt(2)
        # on the right. Equivalently change signs of the left outcomes.
        for x, y in product(BITS, repeat=2):
            op = tensor((Z, X)[x], AXES[y])
            chsh_scaled += (-1)**(x*y) * (sz, sx)[x] * mean(rho, op)

            # Chain settings instead use (Z +/- X)/sqrt(2) at *both* ends.
            corr = mean(rho, tensor(AXES[x], AXES[y])) / 2
            i_score += rz * corr / 4
            j_score += rx * (-1)**(x+y) * corr / 4
            # The one-body marginals are unbiased, so the full probabilities
            # are rational even though each endpoint axis has a sqrt(2).
            for a, c in product(PM, repeat=2):
                born = (prob + a*c*corr) / 4
                assert born >= 0 and born == prob * table[x, y, a, c]
                cells += 1
    assert chsh_scaled == 4*v  # sqrt(2) times CHSH
    assert i_score == j_score == (-1)**m * v/2
    chsh_sq = chsh_scaled**2 / 8  # (CHSH/2)^2 for the spin optimum
    network_sq = 4*abs(i_score)  # (sqrt(|I|) + sqrt(|J|))^2 since I=J
    assert (chsh_sq, network_sq) == (2*v*v, 2*v)
    return v, chsh_sq, network_sq, cells


def reject(label, actual, wrong):
    try:
        assert actual == wrong
    except AssertionError:
        print(f"REJECTED: {label}")
    else:
        raise AssertionError(f"undetected mutation: {label}")


def main():
    print("Scope: ideal complete Bell swaps on independent noisy singlets.")
    print("Checks strategy (a) only. No claim of relay certification.")
    swap_identity()
    v = F(4, 5)
    print("v=4/5. Strict pass iff the corresponding column exceeds 1.")
    print("m  V      quoted 2v^(m+1)  CHSH (S/2)^2  chain B^2  local-table cells")
    results = {}
    for m in (2, 3):
        V, spin, chain, cells = audit((v,)*m)
        quote = 2*v**(m+1)
        print(f"{m}  {str(V):<6} {str(quote):<16} {str(spin):<13} {str(chain):<10} {cells}")
        results[m] = (quote > 1, spin > 1, chain > 1)
    assert results == {2: (True, False, True), 3: (False, False, True)}
    assert audit((F(1), F(1)))[1:3] == (2, 2)
    assert audit((F(1), F(0), F(1)))[1:3] == (0, 0)
    assert audit((F(1), F(1, 2)))[1:3] == (F(1, 2), 1)
    print("Controls passed: ideal links, one fully mixed link, chain equality at V=1/2.")
    reject("quoted cutoff used for two-link CHSH", results[2][1], results[2][0])
    reject("quoted cutoff used for three-link chain test", results[3][2], results[3][0])
    states = branches((v, v, v))
    summed = matrix(4, lambda i, j: sum(r[i][j] for r in states.values()))
    assert summed == W
    reject("ignore the relay record but retain the swapped visibility", summed,
           noisy(SINGLET, v**3))
    reject("reverse a Bell outcome's X parity", states[0, 0],
           scale(F(1, 16), noisy(2, v**3)))
    print("PASS: exact rational arithmetic, no numerical thresholds or sampling.")


if __name__ == "__main__":
    main()
