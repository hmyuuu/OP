#!/usr/bin/env python3
"""Exact sanity checks for the two-qubit metrology problem. Python 3 stdlib.

No optimization is used here. The input gates are fixed. The bounds on the
limiting protocol also require the convergence argument in sources.md.
"""
from fractions import Fraction as Q
from math import factorial


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rejected(test):
    try:
        test()
    except ValueError as error:
        print("Expected rejection:", error)
    else:
        raise RuntimeError("negative control passed unexpectedly")


def bracket(x, places=8):
    d = 10**places
    k = (d*x).__floor__()
    def fmt(a):
        return f"{a // d}.{a % d:0{places}d}"
    require(k >= 0, "expected a nonnegative quantity")
    return f"[{fmt(k)}, {fmt(k+1)})"


def baseline():
    # Sign S_j = 1 + epsilon_j S_(j-1) in the nearly unbiased protocol.
    eta = Q(4, 5)
    mean = second = 0
    for n in range(1, 101):
        mean, second = 1 + eta*mean, 1 + 2*eta*mean + second
        require(second == 9*n - 40*(1 - eta**n), "sign moment mismatch")
    require(mean**2 < second < 900, "rank boundary or normalization error")
    print("No memory, N=100, zero-bias SLD QFI per call", bracket(mean**2/100))
    print("No memory, N=100, nonzero-bias limit per call", bracket(second/100))
    # Coefficients (constant, linear, quadratic) in the upper-bound proof.
    gap = (8 - eta, -2 - 2*eta, 1/eta - eta)
    require(gap == tuple(Q(9, 20)*x for x in (16, -8, 1)), "wrong square")
    print("Square in the upper bound verified. Its zero is r=4.")


# A complex matrix C is stored as [[Re C, -Im C], [Im C, Re C]].
# Indices 0,1,2,3 are 00,01,10,11 with the sensing qubit first.
def zeros():
    return [[0]*8 for _ in range(8)]


def eye():
    return [[int(i == j) for j in range(8)] for i in range(8)]


def mul(a, b):
    columns = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in columns] for row in a]


def lin(*terms):
    return [[sum(c*m[i][j] for c, m in terms) for j in range(8)] for i in range(8)]


def equivalent_real_matrix(a):
    return all(a[i][j] == a[i+4][j+4] and a[i+4][j] == -a[i][j+4]
               for i in range(4) for j in range(4))


def planes(*terms):
    g = zeros()
    for i, j, v in terms:
        g[j][i] += v
        g[i][j] -= v
    return g


def real_turn(i, j):
    return planes((i, j, 1), (i+4, j+4, 1))


def comm(a, b):
    return lin((1, mul(a, b)), (-1, mul(b, a)))


J = lin((1, real_turn(0, 2)), (1, real_turn(1, 3)))  # -iY tensor I
# Real rotation parameters on 12 and 03, then phases on 2 and 3.
BLOCKS = ((-56, -14, 4, 14), (-3, -30, -25, 30), (29, -65, -71, 50))


def validate_gate(a, d):
    require(equivalent_real_matrix(a), "gate is not complex-linear")
    require(mul(a, list(zip(*a))) == lin((d*d, eye())), "gate fails unitarity")


def gate(block, bias):
    # Each plane rotation has tan(angle/2)=v/2000.
    a, d = eye(), 1
    for i, j, v in [(0, 2, bias), (1, 3, bias), (1, 2, block[0]),
                    (0, 3, block[1]), (2, 6, block[2]), (3, 7, block[3])]:
        c, s, b = 2000**2 - v*v, 4000*v, 2000**2 + v*v
        m = lin((b, eye()))
        for u, w in ([(i, j), (i+4, j+4)] if j < 4 else [(i, j)]):
            m[u][u] = m[w][w] = c
            m[u][w], m[w][u] = -s, s
        a, d = mul(m, a), d*b
    validate_gate(a, d)
    return a, d


def finite(bias):
    # Common integer denominator for rho and twice its theta derivative.
    rho, tangent, den = zeros(), zeros(), 1
    rho[0][0] = rho[4][4] = 1

    def noise(m):
        return [[x * (4 if (i ^ j) & 2 else 5) for j, x in enumerate(row)]
                for i, row in enumerate(m)]

    for block, count in zip(BLOCKS, (34, 33, 33)):
        u, d = gate(block, bias)
        ut = list(zip(*u))
        for _ in range(count):
            rho = noise(rho)
            tangent = lin((1, noise(tangent)), (1, comm(J, rho)))
            rho = mul(mul(u, rho), ut)
            tangent = mul(mul(u, tangent), ut)
            den *= 5*d*d
            require(sum(rho[i][i] for i in range(4)) == den, "trace drift")
            require(sum(tangent[i][i] for i in range(4)) == 0, "tangent trace")
    return Q(rho[1][1] + rho[2][2], den), Q(tangent[1][1] + tangent[2][2], 2*den)


def information(p, dp):
    require(0 < p < 1, "singular Bernoulli readout cannot certify regular FI")
    return dp*dp/(p*(1-p))


# Limiting protocol. Each Hermitian block-diagonal matrix has 8 coordinates.
def expand(x):
    a = zeros()
    for i in range(4):
        a[i][i] = a[i+4][i+4] = x[i]
    for i in (0, 2):
        r, t = x[4+i:6+i]
        a[i][i+1] = a[i+1][i] = a[i+4][i+5] = a[i+5][i+4] = r
        a[i+4][i+1] = a[i+1][i+4] = t
        a[i][i+5] = a[i+5][i] = -t
    return a


def pack(a):
    x = [a[i][i] for i in range(4)] + [a[0][1], a[4][1], a[2][3], a[6][3]]
    require(expand(x) == a, "slow subspace is not invariant")
    return x


DEN = 60000  # 3 equal durations, 2 in BCH, 100^2 for generator scale


def generator(block):
    v, w, y, z = block
    b = lin((v, real_turn(1, 2)), (w, real_turn(0, 3)))
    d = planes((2, 6, 10*y), (3, 7, 10*z))
    a = lin((1, b), (1, J))
    da = lin((50, J))   # derivative with respect to local u = theta sqrt(N)
    h = lin((200, d), (1, comm(b, J)))
    dh = comm(b, da)

    def action(x):
        return pack(lin((1, comm(h, x)), (9, comm(a, comm(a, x)))))

    def derivative(x):
        return pack(lin((1, comm(dh, x)), (9, comm(da, comm(a, x))),
                        (9, comm(a, comm(da, x)))))

    columns = []
    for basis in eye():
        x = expand(basis)
        columns.append(action(x) + derivative(x))
    for col in columns[:8]:
        columns.append([0]*8 + col[:8])
    return list(zip(*columns))


def matvec(m, v):
    return [sum(a*b for a, b in zip(row, v)) for row in m]


def limit_bound():
    # Evaluate three exponentials on (rho, d rho/du) by integer Taylor sums.
    # All terms omitted from the product have total degree > order.
    order = 160
    vector = [1] + [0]*15
    scale, norm = 1, Q(0)
    for block in BLOCKS:
        m = generator(block)
        norm += Q(max(sum(map(abs, row)) for row in m), DEN)
        term = result = vector
        for j in range(1, order+1):
            term = matvec(m, term)
            result = [j*DEN*a + b for a, b in zip(result, term)]
            scale *= j*DEN
        vector = result
    require(norm < order+2, "increase Taylor order")
    tail = norm**(order+1)/factorial(order+1)/(1 - norm/(order+2))
    require(tail < Q(1, 10**20), "insufficient precision")
    p = Q(vector[1]+vector[2], scale)
    dp = Q(vector[9]+vector[10], scale)
    require(0 < p-2*tail < p+2*tail < Q(1, 2) and dp > 2*tail, "bad interval")
    lo = information(p+2*tail, dp-2*tail)
    hi = information(p-2*tail, dp+2*tail)
    require(bracket(lo) == bracket(hi), "increase printed interval")
    print("Taylor order", order, "sum of norm bounds", norm, "tail per coordinate < 1e-20")
    print("Limiting parity FI per call", bracket(lo))
    require(lo > 10, "limiting lower bound missed")


if __name__ == "__main__":
    baseline()
    p, dp = finite(1)
    f = information(p, dp)/100
    print("N=100, odd probability", bracket(p), "derivative", bracket(dp))
    print("Exact rational parity FI per call enclosed in", bracket(f))
    require(f > 10, "finite witness missed")
    limit_bound()
    a, d = gate(BLOCKS[0], 1)
    a[0][0] += 1
    a[4][4] += 1
    rejected(lambda: validate_gate(a, d))
    p0, dp0 = finite(0)
    require(p0 == dp0 == 0, "zero bias should preserve parity at the operating point")
    rejected(lambda: information(p0, dp0))
    print("PASS. Only benchmarks and certificates checked. The optimum remains undetermined.")
