"""Exact finite checks for PC-9168. Only Python's standard library is used."""
from fractions import Fraction as F
from itertools import product
from math import isqrt


class Rejected(Exception):
    pass


def require(condition, detail):
    if not condition:
        raise Rejected(detail)


negatives = []


def negative(name, test, *args):
    try:
        test(*args)
    except Rejected as exc:
        negatives.append(name)
        print("REJECT", name, "-", exc)
        return
    raise RuntimeError("negative control passed: " + name)


# Integers in Z[sqrt(2)] as (rational part, radical coefficient).
# Matrices have an external positive integer denominator.
ZERO = (0, 0)
ONE = (1, 0)


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def scale(n, x):
    return (n * x[0], n * x[1])


def mul(x, y):
    a, b = x
    c, d = y
    return (a*c + 2*b*d, a*d + b*c)


def dot(u, v):
    a = b = 0
    for (r, s), (t, w) in zip(u, v):
        a += r*t + 2*s*w
        b += r*w + s*t
    return a, b


def tr(A):
    return tuple(zip(*A))


def mm(A, B):
    BT = tr(B)
    return tuple(tuple(dot(r, c) for c in BT) for r in A)


def sm(k, A):
    return tuple(tuple(scale(k, z) for z in r) for r in A)


def mat(d, f):
    return tuple(tuple(f(i, j) for j in range(d)) for i in range(d))


def perm(d, f):
    return mat(d, lambda i, j: (int(i == f(j)), 0))


def sign(n):
    return 1 - 2 * (bin(n).count("1") % 2)


def P(d, p):
    x, z = p % d, p // d
    return mat(d, lambda i, j: (sign(j & z), 0) if i == j ^ x else ZERO)


def same_ray(A, B):
    return A == B or A == sm(-1, B)


def gate_set():
    H = (((0, 1), (0, 1)), ((0, 1), (0, -1)))
    CH = mat(4, lambda i, j: H[i-2][j-2] if i >= 2 and j >= 2
             else (2 * int(i == j), 0))
    return [
        ("I", P(2, 0), 1), ("X", P(2, 1), 1), ("Z", P(2, 2), 1),
        ("H", H, 2), ("CH", CH, 2),
        ("CX", perm(4, lambda i: i ^ int(i >= 2)), 1),
        ("CCX", perm(8, lambda i: i ^ int(i >= 6)), 1)
    ]


def choi_tomography(A, den):
    d = len(A)
    v = tuple(A[j][i] for i in range(d) for j in range(d))
    size = d*d
    norm = d * den**2
    require(dot(v, v) == (norm, 0), "Choi normalization")
    energy = ZERO
    # Walsh transform of v[i] v[i xor x] gives the X^x Z^z moments.
    for x in range(size):
        w = [mul(v[i], v[i ^ x]) for i in range(size)]
        h = 1
        while h < size:
            for j in range(0, size, 2*h):
                for k in range(j, j+h):
                    a, b = w[k], w[k+h]
                    w[k], w[k+h] = add(a, b), add(a, scale(-1, b))
            h *= 2
        for z, moment in enumerate(w):
            if sign(x & z) < 0:
                require(moment == ZERO, "odd-Y moment")
            else:
                energy = add(energy, mul(moment, moment))
    require(energy == (size * norm**2, 0), "real Pauli expansion")


def bell_contraction(A, p, t, wrong=False):
    d = len(A)
    U = mm(P(d, t), A)
    # Remove common factor 1/(d den) from the two Bell tensors.
    bra = P(d, p)
    contracted = mat(d, lambda i, j: dot(U[i], tuple(bra[k][j] for k in range(d))))
    expected = mm(U, P(d, p ^ int(wrong)))
    require(same_ray(contracted, expected), "Bell contraction")


def corrected(A, den, v, omit=False):
    d = len(A)
    W = mm(A, P(d, v))
    K = mm(A, tr(W))
    out = sm(den**2, W) if omit else mm(K, W)
    require(same_ray(out, sm(den**2, A)), "uncorrected gate")
    return K


def check_gates():
    total = 0
    for name, A, den in gate_set():
        d = len(A)
        require(mm(A, tr(A)) == sm(den**2, P(d, 0)), "gate unitarity")
        paulis = [P(d, p) for p in range(d*d)]
        basis = [tuple(z for row in mm(B, A) for z in row) for B in paulis]
        for i in range(d*d):
            for j in range(i+1):
                require(dot(basis[i], basis[j]) == (d * den**2 * int(i == j), 0),
                        "label basis")
        choi_tomography(A, den)
        targets = {sm(s * den**4, B) for s in (-1, 1) for B in paulis}
        generators = [paulis[1 << i] for i in range((d*d).bit_length()-1)]
        for v in range(d*d):
            bell_contraction(A, v, (3*v + 1) % (d*d))
            K = corrected(A, den, v)
            for B in generators:
                require(mm(mm(K, B), tr(K)) in targets, "bank is Clifford")
            choi_tomography(K, den**2)
            total += 1
    print("PASS gate teleportation, label bases, tomography and Clifford banks",
          len(gate_set()), "gates,", total, "indices")


def square(last=-1):
    a, b, c, d = (P(4, p) for p in (1, 2, 8, 4))
    g, h = mm(a, c), mm(b, d)
    S = ((a, b, mm(a, b)), (c, d, mm(c, d)), (g, h, mm(g, h)))
    for i, (x, y, z) in enumerate(S + tr(S)):
        require(mm(x, y) == mm(y, x), "square commutation")
        require(mm(mm(x, y), z) == sm(last if i == 5 else 1, P(4, 0)),
                "square parity")


def twisted():
    for d in (2, 4, 8):
        # Verify the cocycle for canonical right multiplication.
        B = [P(d, p) for p in range(d*d)]
        for g in range(d*d):
            for h in range(d*d):
                require(mm(B[g], B[h]) == sm(sign((g//d) & (h%d)), B[g ^ h]),
                        "Pauli sorting sign")
        generators = [1 << i for i in range((d*d).bit_length()-1)]
        for a, b, t in product(generators, generators, range(d*d)):
            # L_a L_b acting on |t>.
            f = sign(((t ^ b)//d) & (b%d)) * sign(((t ^ a ^ b)//d) & (a%d))
            target = sign((a//d) & (b%d)) * sign(((t ^ a ^ b)//d) & ((a ^ b)%d))
            require(f == target, "regular representation")
    print("PASS magic square and twisted shifts on 1, 2 and 3 qubits")


def flatten(A):
    return tuple(z for row in A for z in row)


def mixed_choi(maps, den, d):
    # Sum outer products of unnormalized maximally entangled vectors.
    # d^2 pure maps of norm^2 d*den^2 must give d*den^2 I.
    require(len(maps) == d*d, "prefix weight")
    vectors = tuple(flatten(A) for A in maps)
    require(mm(tr(vectors), vectors) == sm(d * den**2, P(d*d, 0)),
            "prefix joint density with reference")


def prefix(mode="honest"):
    # Fixed raw results.  Keep a full d-dimensional reference.
    # Enumerate every incoming frame and every fresh gate mask.
    _, A, den = gate_set()[4]
    d = len(A)
    idx = range(d*d)
    pauli = [P(d, p) for p in idx]
    mixed_choi(pauli, 1, d)
    for o in idx:
        by_v = [[] for _ in idx]
        for p in idx:
            W = mm(mm(A, pauli[o]), pauli[p])
            for t in idx:
                v = p ^ o
                if mode == "leak":
                    v ^= t
                if mode == "freeze":
                    v = o
                by_v[v].append(mm(pauli[t], W))
        for block in by_v:
            mixed_choi(block, den, d)
    # Check a full correction including prior, Bell and fresh masks.
    # After the request v, the physical intermediate action is P_t U P_v.
    # All bank outcomes and gate masks occur.  Test every new frame distribution.
    targets = {flatten(sm(s * den**4, B)): j
               for s in (-1, 1) for j, B in enumerate(pauli)}
    for v in idx:
        K = corrected(A, den, v)
        for o2 in idx:
            counts = [0] * (d*d)
            for t in idx:
                W = mm(K, mm(pauli[o2 ^ t], mm(A, pauli[v])))
                residual = mm(W, tr(A))
                key = flatten(residual)
                require(key in targets, "after-bank Pauli frame")
                for t2 in idx:
                    counts[t2 ^ targets[key]] += 1
            require(counts == [d*d] * (d*d), "refreshed frame count")
    print("PASS controlled-H prefixes with entangled reference, 4096 incoming triples")
    print("PASS 65536 bank frame updates and uniform conditional counts")


def readout(retain_all_keys=True):
    # Matrix units |i><j| on the measured wire suffice by linearity even
    # with an arbitrary reference operator multiplying each matrix unit.
    for raw, decoded, i, j in product(range(2), repeat=4):
        value = 0
        for p in range(4):
            if not retain_all_keys and p % 2:
                continue
            if (p % 2) ^ decoded != raw:
                continue
            m = P(2, p)
            value += m[raw][i][0] * m[raw][j][0]
        require(F(value, 4) == F(int(i == j == decoded), 2),
                "retiring-wire instrument")
    # Two bits are read with a logical X injection on the second wire
    # equal to the first decoded bit. The reference coefficient for
    # every computational matrix unit is tested at each raw transcript.
    for r, s, i, j in product(range(2), range(2), range(4), range(4)):
        total = 0
        for p, q in product(range(4), repeat=2):
            a = r ^ (p % 2)
            b = s ^ (q % 2) ^ a
            require((a ^ b) == (s ^ (q % 2)), "adaptive question update")
            x = P(2, p)[r]
            y = mm(P(2, q ^ a), P(2, a))[s]
            total += x[i//2][0]*x[j//2][0]*y[i%2][0]*y[j%2][0]
        require(F(total, 16) == F(int(i == j), 4), "adaptive reference marginal")
    print("PASS retiring-wire identity and adaptive reference marginal on matrix units")


def projector_tree(omit_complement=False):
    # All projectors below are scaled by four.  On two qubits compare
    # an X-first tree with the ideal Z-first tree. The second basis of
    # the actual strategy depends on both the prior outcome and the setting.
    I = P(4, 0)

    def plus(A, B, k=1):
        return mat(4, lambda i, j: add(A[i][j], scale(k, B[i][j])))

    def twice(pauli, bit):
        return plus(I, P(4, pauli), (-1)**bit)

    def trace(A):
        return sum(A[i][i][0] for i in range(4))

    for setting in range(2):
        distance = mismatch = 0
        for h in range(2):
            D = sm(2, twice(1, h))
            E = sm(2, twice(4, h))
            children = sm(0, I)
            for o in range(2):
                child = mm(twice(1, h), twice(2 if h ^ setting else 8, o))
                ideal = mm(twice(4, h), twice(8, o))
                Q = child
                if o == 0 and not omit_complement:
                    Q = plus(Q, plus(sm(4, I), D, -1))
                children = plus(children, Q)
                require(mm(Q, Q) == sm(4, Q), "step is a projector")
                left = mm(plus(Q, sm(2, twice(8, o)), -1), E)
                right = plus(mm(Q, plus(E, D, -1)), sm(4, plus(child, ideal, -1)))
                require(left == right, "hybrid projector identity")
                diff = plus(child, ideal, -1)
                distance += trace(mm(tr(diff), diff))
                mismatch += trace(mm(child, plus(sm(4, I), ideal, -1)))
            require(children == sm(4, I), "missing off-branch subspace")
        require(0 < distance == 2*mismatch, "prefix mirror norm")
    print("PASS noncommuting projector trees and prefix mirror norm")


def dihedral(length, wrong=False):
    # Two noncommuting involutions generate a rotation of order 7.
    # Sum squared Gram matrices over index slots, using only integer entries.
    d = 7
    A = [perm(d, lambda j: (-j) % d), perm(d, lambda j: (1-j) % d)]
    R = mm(A[0], A[1])
    W = []
    T = P(d, 0)
    for _ in range(length):
        W.extend([T, mm(T, A[0])])
        T = mm(T, R)
    for question in range(2):
        gram = [[0]*d for _ in range(d)]
        bad = 0
        for j, b in product(range(length), range(2)):
            step = (2*b-1) * (-1 if wrong else 1)
            new = (j + question*step) % length
            left = W[2*new + 1-b]
            right = mm(W[2*j + b], A[question])
            if left != right:
                bad += 1
                diff = mat(d, lambda i, k: add(left[i][k], scale(-1, right[i][k])))
                term = mm(tr(diff), diff)
                for i, k in product(range(d), repeat=2):
                    gram[i][k] += term[i][k][0]
        require(bad <= 2 * question, "interior intertwining")
        # Infinity norm of the symmetric Gram matrix bounds its spectral norm.
        require(max(sum(map(abs, row)) for row in gram) <= 8 * question,
                "cyclic operator bound")


def port_test(dim, ports, wrong=False):
    # Remove the normalization d^(-ports/2) of Bell ports.
    # Coordinates are input, first halves, second halves.
    vectors = []
    for selected in range(ports):
        w = {}
        for halves in product(range(dim), repeat=ports):
            if halves[selected] != 0:
                continue
            for a in range(dim):
                output = list(halves)
                output[selected] = a
                key = (a, tuple(output), halves)
                w[key] = w.get(key, 0) + F(1, dim)
        vectors.append(w)
    total = F(0)
    for i, j in product(range(ports), repeat=2):
        inner = sum(vectors[j].get(k, 0)*z for k, z in vectors[i].items()) / dim**ports
        expected = F(1, dim**(2 if i == j or wrong else 4))
        require(inner == expected, "port projector overlap")
        total += inner
    lam2 = F(1, dim**2)
    require(total / ports**2 - lam2**2 == lam2 * (1-lam2) / ports,
            "port variance")


def arctan_interval(x, pairs=10):
    # Alternating series at positive x < 1, with directed exact endpoints.
    lower = sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(2*pairs))
    return lower, lower + x**(4*pairs+1)/(4*pairs+1)


def ports_angle():
    a, b = arctan_interval(F(1, 5))
    c, e = arctan_interval(F(1, 239))
    lo, hi = 16*a - 4*e, 16*b - 4*c
    require(F(333, 106) < lo < hi < F(355, 113), "Machin enclosure")
    for k, D in product((3, 8, 31), (F(1), F(1, 4), F(1, 64))):
        d = 1 << (int(256*k / D)-1).bit_length()
        ports = 1 << (int((256*d*k/D)**2)-1).bit_length()
        r = int(lo*d/4 + F(1, 2))
        require(r <= d and hi*d/4-1 <= r <= lo*d/4+1, "rounding the iteration")
        angle_min = F(2*r+1, d) - hi/2
        angle_max = (2*r+1)*(F(1, d) + F(1, d**3)) - lo/2
        require(-F(6, d) <= angle_min <= angle_max <= F(6, d), "port angle")
        require(F(6, d) + F(4*d, isqrt(ports)) < D/(8*k), "port budget")
    print("PASS cyclic isometries, port overlaps and rational angle enclosures")


def scores(N, D, wrong=False):
    K = 2**64 * N**12
    tau = (D / (16*K*K))**8
    a = tau * D / (4096*K*K)
    eta = tau * D / 4096
    beta = a * tau / 4
    if wrong:
        a = F(1)
    loss = a*a*K*K/2 + a*eta
    require(loss <= beta*D/64, "signed loss calibration")
    require(a*tau-loss >= beta, "bad branch penalty")
    require(2**44 * N**9 * 4 * 2*66 <= K, "tomography error budget")
    require((2+19*N*N)*K <= K*K, "eighth-root coefficient")
    require((D/16)**8 == K**16 * tau, "root scaling")
    require((4*66*2) < 2**15, "conditional coin range")
    require(a*eta <= beta*D/8, "honest rounding")
    g = beta*D/(8 * 2**16)
    require(beta*(D-D/4-D/2-D/16)/2**16 >= g, "yes margin")
    require(beta*(D/2-D/8-D/16)/2**16 >= g, "no margin")
    trials = 4/(g*g)
    require(trials.denominator == 1 and trials*g*g >= 4, "sequential variance")
    for x in (tau, a, eta, beta, g):
        require(x > 0 and x.denominator & (x.denominator-1) == 0, "dyadic score")


def calibration_bounds():
    # Polynomial coefficient comparisons with nonnegative N exponents.
    # Bound 2N+1 by 3N and all lower powers by the displayed upper power.
    require(6*3**6*7 + 12 + 6*6 <= 2**24, "context count")
    require(9*(84+6) <= 2**12, "sorting estimate")
    require(11*(13+24) + 12*(2**12+24) <= 2**17, "word estimate")
    require((2**17+4*(2**13+1))*2**13 <= 2**44, "isometry error")
    require(2+19 <= 2**64, "K slack")
    for N in (2, 4, 256, 2**16):
        for D in (F(1), F(1, 2), F(1, 1024)):
            scores(N, D)
    print("PASS calibration constants, dyadic scores and repetition, 12 parameter pairs")


def main():
    print("PC-9168 | exact finite checks | integers, Q and Q(sqrt(2))")
    square()
    twisted()
    check_gates()
    prefix()
    readout()
    projector_tree()
    for length in (4, 8, 16, 32):
        dihedral(length)
    for dim, count in ((2, 4), (3, 3), (4, 3)):
        port_test(dim, count)
    ports_angle()
    calibration_bounds()
    _, A, den = gate_set()[4]
    negative("reverse last column", square, 1)
    negative("flip Bell bit", bell_contraction, A, 3, 2, True)
    negative("omit correction", corrected, A, den, 2, True)
    negative("freeze incoming key", prefix, "freeze")
    negative("mix fresh mask into index", prefix, "leak")
    negative("drop X-mask branches", readout, False)
    negative("omit projector completion", projector_tree, True)
    negative("reverse cyclic shift", dihedral, 16, True)
    negative("identify different ports", port_test, 2, 4, True)
    negative("overweight signed test", scores, 4, F(1, 2), True)
    require(len(negatives) == 10, "missing negative controls")
    print("PASS all checks and", len(negatives), "expected rejections")


if __name__ == "__main__":
    main()

