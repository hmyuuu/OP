"""Exact, offline witness for the product-signal condition in PC-90313.

Requires Python 3.9+ and the standard library. Run with or without -O.
The dimension bound for every encoder is proved in challenge.md.
"""
from fractions import Fraction as Q
from itertools import product


def require(condition, name):
    if not condition:
        raise ValueError(name)


def projector(v):
    """Project onto a nonzero real ray without introducing square roots."""
    norm2 = sum(x * x for x in v)
    return tuple(tuple(Q(x * y, norm2) for y in v) for x in v)


def reduce_pair(rho, keep):
    """Trace out the other qubit in the ordered basis 00, 01, 10, 11."""
    def index(i, k):
        return 2 * i + k if keep == "A" else 2 * k + i
    return tuple(tuple(sum(rho[index(i, k)][index(j, k)] for k in (0, 1))
                       for j in (0, 1)) for i in (0, 1))


def average(pair):
    return tuple(tuple((x + y) / 2 for x, y in zip(u, v))
                 for u, v in zip(*pair))


def flat_entropy(rho):
    """Entropy in bits for a diagonal state uniform on a power-of-two support."""
    require(all(x == 0 for i, row in enumerate(rho)
                for j, x in enumerate(row) if i != j), "not diagonal")
    weights = [row[i] for i, row in enumerate(rho) if row[i]]
    rank = len(weights)
    require(rank > 0 and rank & (rank - 1) == 0, "support size")
    require(weights == [Q(1, rank)] * rank, "weights not uniform")
    return rank.bit_length() - 1


def check_two_copy_protocol():
    """Check the achievable corner using two sign-labelled Bell pairs.

    Both sides apply H to their second qubit and CNOT from second to first.
    For each side, the unnormalized local map from |i,j> to |i xor k,k>
    has coefficient (-1)^(j*k). The omitted normalizations are common.
    Sending the first pair suffices if it factors off with both labels.
    """
    bits = (0, 1)
    received = set()
    for x, y in product(bits, repeat=2):
        # Rows are the sent pair AB, columns are the discarded pair AB.
        out = [[0] * 4 for _ in range(4)]
        for i, j, a, b in product(bits, repeat=4):
            out[2 * (i ^ a) + (i ^ b)][2 * a + b] += (-1)**(x*i + y*j + j*(a+b))
        bell = tuple((-1)**(x*u) if u ^ v == y else 0
                     for u, v in product(bits, repeat=2))
        require(all(out[r][c] == 2 * bell[r] * bell[c]
                    for r, c in product(range(4), repeat=2)), "factorization")
        for other in received:
            require(sum(a*b for a, b in zip(other, bell)) == 0, "Bell orthogonality")
        received.add(bell)
    require(len(received) == 4, "four messages")
    print("Two-copy check: 4/4 sign words give orthogonal sent Bell rays at (1/2, 1/2).")


def main():
    phi = (projector((1, 0, 0, 1)), projector((1, 0, 0, -1)))
    classical = (projector((1, 0, 0, 0)), projector((0, 0, 0, 1)))
    mixed = ((Q(1, 2), Q(0)), (Q(0), Q(1, 2)))
    for side in ("A", "B"):
        require(all(reduce_pair(p, side) == mixed for p in phi), "mixed marginals")
        require([reduce_pair(p, side) for p in classical] ==
                [projector((1, 0)), projector((0, 1))], "classical control")
    require(average(phi) == average(classical), "same average state")
    print("Both Bell labels have identical marginals I/2 on A and B (rank 2).")
    print("The equiprobable product signals |00>, |11> give the same average state.")
    rho = average(phi)
    sa, sb = (flat_entropy(reduce_pair(rho, side)) for side in ("A", "B"))
    sab = flat_entropy(rho)
    require((sa, sb, sab) == (1, 1, 1), "average entropies")
    print(f"Average entropies in bits: S(A)={sa}, S(B)={sb}, S(AB)={sab}.")
    ra, rb = Q(0), Q(1)
    slack = (ra - (sab - sb), rb - (sab - sa), ra + rb - sab)
    require(min(slack) >= 0, "classical region test")
    h = flat_entropy(mixed)  # label probabilities (1/2, 1/2)
    require(ra < Q(h, 2) and rb >= Q(h, 2), "Bell region test")
    print("At (0, 1) the three classical slacks (A, B, sum) are",
          tuple(int(x) for x in slack))
    print(f"Bell converse: each rate >= {Q(h,2)}. Alice's shortfall = {Q(h,2)-ra}.")
    check_two_copy_protocol()
    print("Finite-block converse examples, F_n <= d_A^2 / 2^n:")
    for m in (3, 4, 6, 8):
        n, dim = m*m, 2**m
        bound = Q(dim*dim, 2**n)
        require(bound == Q(1, 2**(m*m-2*m)), "sublinear-rate example")
        print(f"  n={n:2}, Alice sends {m} qubits, F_n <= {bound}")
    print("PASS. The universal bound and limiting argument are in challenge.md.")


if __name__ == "__main__":
    main()
