#!/usr/bin/env python3
"""Exact, finite sanity checks for the universal Pauli tomography question.

Use Python 3.8+ with no third-party packages. Default exit status 0 means the
benchmarks behaved as expected. --negative-control tests a false claim and
must exit 1. No finite test here establishes the implication for general n.
"""
from itertools import combinations, permutations, product
import sys


def require(ok, message):
    if not ok:
        raise ValueError(message)


def paulis(n):
    """Unsigned Hermitian tensor Paulis, excluding identity."""
    return ["".join(p) for p in product("IXYZ", repeat=n) if any(c != "I" for c in p)]


def commute(p, q):
    return sum(a != b and "I" not in (a, b) for a, b in zip(p, q)) % 2 == 0


def multiply(p, q):
    """Commuting words only. XY=iZ, YZ=iX, ZX=iY, with reversed signs on reversal."""
    phase, letters = 0, []
    for a, b in zip(p, q):
        if a == b:
            letters.append("I")
        elif "I" in (a, b):
            letters.append(b if a == "I" else a)
        else:
            phase += 1 if a + b in ("XY", "YZ", "ZX") else -1
            letters.append(next(c for c in "XYZ" if c != a and c != b))
    require(len(p) == len(q) and phase % 2 == 0, "invalid commuting product")
    return (1 if phase % 4 == 0 else -1), "".join(letters)


def times(left, right):
    """Integer Pauli expansions in a commuting algebra."""
    out = {}
    for p, a in left.items():
        for q, b in right.items():
            sign, word = multiply(p, q)
            out[word] = out.get(word, 0) + sign * a * b
    return {p: a for p, a in out.items() if a}


def check_rank_two(w, scale):
    # Hermitian W^3 = scale^2 W gives spectrum in {-scale,0,scale}.
    # Trace zero and tr(W^2)=2 scale^2 force exactly one of each nonzero sign.
    n = len(next(iter(w)))
    identity = "I" * n
    square = times(w, w)
    require(w.get(identity, 0) == 0, "trace mismatch")
    require((1 << n) * square[identity] == 2 * scale**2, "wrong second moment")
    require(times(square, w) == {p: scale**2 * a for p, a in w.items()}, "wrong cubic")


def two_qubits():
    words = paulis(2)
    pairs = [(1 << i) | (1 << j) for i, j in combinations(range(15), 2)
             if commute(words[i], words[j])]
    for mask in pairs:
        check_rank_two({p: 1 for i, p in enumerate(words) if mask >> i & 1}, 2)
    # Without a commuting pair, H^2 = sum(a_P^2) I for every real combination.
    # Every nonzero H then has inertia (2,2). The empty omission is vacuous.
    counts = [0] * 16
    for mask in range(1 << 15):
        if not any(mask & pair == pair for pair in pairs):
            counts[bin(mask).count("1")] += 1
    require(len(pairs) == 45 and counts == [1, 15, 60, 80, 30, 6] + [0]*10,
            "two-qubit census mismatch")
    good = sum(counts)
    print(f"PASS  n=2  all 32768 omissions: {good} UDP and UDA, {32768-good} neither")
    print(f"PASS  n=2  rank-two witnesses for all {len(pairs)} commuting pairs")


def three_qubits():
    # Choose the first three members in lexical order. The fourth is fixed
    # up to sign by PQR. Requiring it to be last counts each support once.
    supports = set()
    minus = 0
    for p, q, r in combinations(paulis(3), 3):
        if not (commute(p, q) and commute(p, r) and commute(q, r)):
            continue
        a, pq = multiply(p, q)
        b, s = multiply(pq, r)
        if s <= r:
            continue
        w = {p: 1, q: 1, r: 1, s: a*b}  # W=P+Q+R+PQR, including product sign
        check_rank_two(w, 4)
        supports.add((p, q, r, s))
        minus += a*b == -1
    require(len(supports) == 945 and 0 < minus < 945, "four-set census mismatch")
    print(f"PASS  n=3  {len(supports)} commuting four-sets, each with rank-two witness")
    print(f"           products +I: {945-minus}, -I: {minus}")


def diagonal(p):
    require(set(p) <= set("IZ"), "expected diagonal string")
    return tuple((-1)**sum(c == "Z" and b for c, b in zip(p, bits))
                 for bits in product((0, 1), repeat=len(p)))


def add_diagonals(words):
    return tuple(map(sum, zip(*(diagonal(p) for p in words))))


F0 = ("IIZ", "IZI", "ZII", "ZZZ")
T4 = tuple(p + "I" for p in F0)
T8 = T4 + tuple(p + "Z" for p in F0)


def four_qubits():
    # Li, Sun and Zeng, Eqs. (66)-(69).
    d4, d8 = add_diagonals(T4), add_diagonals(T8)
    require(d4 == (4, 4) + (0,)*12 + (-4, -4), "T4 multiplicity mismatch")
    require(d8 == (8,) + (0,)*13 + (-8, 0), "T8 multiplicity mismatch")
    check_rank_two(dict.fromkeys(T8, 1), 8)
    # A nonzero combination on T4 is traceless and has the form C tensor I.
    # Thus each sign occurs at least twice. Add a noncommuting omitted XXXX.
    # For H = D + t XXXX, the identities below give H^2 = D^2 + t^2 I
    # and (YXXX) H (YXXX) = -H. For t != 0 the inertia is exactly (8,8).
    flip, symmetry = "XXXX", "YXXX"
    require(all(p[-1] == "I" for p in T4), "lost tensor multiplicity")
    require(all(not commute(p, flip) for p in T4), "cross terms do not vanish")
    require(all(not commute(p, symmetry) for p in T4 + (flip,)), "lost sign symmetry")
    print("PASS  n=4  T4 has minimum inertia (2,2), also after adjoining XXXX")
    print("PASS  n=4  T8 hides |0000> vs |1110>, also after adjoining XXXX")


def determinant(matrix):
    n = len(matrix)
    total = 0
    for order in permutations(range(n)):
        term = (-1)**sum(i > j for i, j in combinations(order, 2))
        for i, j in enumerate(order):
            term *= matrix[i][j]
        total += term
    return total


def state_specific_trap():
    # Retain all two-qubit off-diagonal Paulis. These span the 12 real
    # dimensions of Hermitian off-diagonal data. With all amplitudes nonzero,
    # rho_ij rho_ki / rho_kj fixes rho_ii for distinct i,j,k and pure rho.
    # Entries below are numerators with common denominator 19.
    v, shift = (4, 1, 1, 1), (-3, 1, 1, 1)
    pure = [[a*b for b in v] for a in v]
    mixed = [row[:] for row in pure]
    for i, change in enumerate(shift):
        mixed[i][i] += change
    require(len([p for p in paulis(2) if set(p) & set("XY")]) == 12, "data dimension")
    require(sum(x*x for x in v) == 19 and sum(shift) == 0, "normalization")
    for i, j, k in permutations(range(4), 3):
        require(pure[i][j] == mixed[i][j] != 0, "off-diagonal mismatch")
        require(pure[i][j]*pure[k][i] == pure[i][i]*pure[k][j], "pure diagonal")
    minors = [determinant([r[:m] for r in mixed[:m]]) for m in range(1, 5)]
    require(all(x > 0 for x in minors), "mixed state not positive definite")
    # Yet the data of |00> and |11> coincide, so this scheme fails universal UDP.
    check_rank_two({"ZI": 1, "IZ": 1}, 2)
    print(f"PASS  n=2  single-target separation only, mixed numerator minors {minors}")


def demand_distinct_data(omitted):
    # A Pauli containing X or Y has zero expectation in every basis state.
    for p in paulis(4):
        if p not in omitted and set(p) <= set("IZ"):
            values = diagonal(p)
            if values[0] != values[14]:
                return
    raise ValueError("retained data coincide for |0000> and |1110>")


def main(args):
    if args == ["--negative-control"]:
        demand_distinct_data(T8 + ("XXXX",))
        return
    require(not args, "usage: python3 verify_proposal.py [--negative-control]")
    two_qubits()
    three_qubits()
    four_qubits()
    state_specific_trap()
    demand_distinct_data(T4 + ("XXXX",))
    try:
        demand_distinct_data(T8 + ("XXXX",))
    except ValueError as exc:
        require(str(exc).startswith("retained data coincide"), "unexpected failure")
        print(f"EXPECTED FAIL  negative control: {exc}")
    else:
        raise ValueError("negative control unexpectedly accepted")
    print("PASS  finite benchmarks only. These tests do not decide the general implication.")


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except ValueError as error:
        print(f"FAIL  {error}", file=sys.stderr)
        sys.exit(1)
