"""Exact finite certificates for PC-9567. No files, subprocesses, or network."""
from fractions import Fraction as F
from itertools import product
from math import gcd


class Failed(Exception):
    """A mathematical check failed. Programming exceptions are never caught."""


def require(condition, label):
    if not condition:
        raise Failed(label)


# Gaussian rationals. Only integers and Fractions occur in either coordinate.
def add(z, w):
    return (z[0] + w[0], z[1] + w[1])


def conj(z):
    return (z[0], -z[1])


def mul(z, w):
    return (z[0]*w[0] - z[1]*w[1], z[0]*w[1] + z[1]*w[0])


def scale(x, z):
    return (x*z[0], x*z[1])


def inner(u, v):
    ans = (0, 0)
    for z, w in zip(u, v):
        ans = add(ans, mul(conj(z), w))
    return ans


def action(mat, col):
    return tuple(inner(tuple(map(conj, row)), col) for row in mat)


def check_branches(mutation=""):
    # Compute H from the actual two one-particle vectors. Use gamma=2^-k.
    count = 0
    for a, c, k in product((F(1, 5), F(4, 3), F(7, 2)), (1, 2, 3), range(1, 8)):
        p, q = a*a, c*c
        gamma = F(1, 2**k)
        B = 1/(1+gamma)
        r = (1-gamma)/(1+gamma)
        u = (((a, 0), (c, 0)), ((0, a), (0, -c)))
        H = [[inner(v, w) for w in u] for v in u]
        require(H == [[(p+q, 0), (0, p-q)], [(0, q-p), (p+q, 0)]],
                "one-particle Gram")
        for row in H:
            for z in row:
                positive = scale(B, z)
                negative = scale(1-B, z if mutation == "reflection" else conj(z))
                require(add(positive, conj(negative)) == z, "reflected branch")
                require(add(positive, negative) == (z[0], r*z[1]), "thermal form")
        for sign in (-1, 1):
            col = ((1, 0), (0, sign))
            lam = 2*(p if sign == -1 else q)
            if mutation == "polarization":
                lam = 2*(q if sign == -1 else p)
            require(action(H, col) == tuple(scale(lam, z) for z in col),
                    "circular eigenchannel")
        for m, n in product(range(-2, 3), repeat=2):
            col = ((m, 0), (n, 0))
            require(inner(col, action(H, col)) == ((p+q)*(m*m+n*n), 0),
                    "real autocorrelation")
        count += 1
    return "thermal branches, circular eigenvectors and real probes: %d Gram tests" % count


def check_schmidt(mutation=""):
    # lambda_i proportional to 4^-i gives log ratios k*log(4).
    # With eta=1/2 the exponential cost is exactly 2^|k|.
    # Pick a shift whose phase at log(4) is i. Compare (2a) with a
    # direct histogram of A sqrt(rho) and the reflected A* sqrt(rho).
    count = 0
    for dim in (3, 5, 7):
        weights = [F(1, 4**i) for i in range(dim)]
        lam = [w/sum(weights) for w in weights]
        A = [[(2*i+j, i-3*j+1) for j in range(dim)] for i in range(dim)]
        freq = range(1-dim, dim)
        hist = dict.fromkeys(freq, F(0))
        for i, j in product(range(dim), repeat=2):
            k = i-j
            a, adj = A[i][j], conj(A[j][i])
            hist[k] += lam[j]*mul(a, conj(a))[0]
            hist[-k] += lam[j]*mul(adj, conj(adj))[0]
        for side in (-1, 1):
            # |i^k-1|^2 from squared coordinates.
            cost = sum(hist[k]*2**abs(k)*(0, 2, 4, 2)[k % 4]
                       for k in freq if side*k > 0)
            direct = F(0)
            for i, j in product(range(dim), repeat=2):
                if side*(lam[j]-lam[i]) <= 0:
                    continue
                k = i-j
                ratio = (lam[j]/lam[i])**side
                require(ratio == (2**abs(k))**2, "modular sign")
                phase = ((1, 0), (0, 1), (-1, 0), (0, -1))[k % 4]
                filtered = mul(add(phase, (-1, 0)), A[i][j])
                weight = lam[j] if mutation == "drop_adjoint" else lam[i]+lam[j]
                direct += weight * 2**abs(k)*mul(filtered, conj(filtered))[0]
            require(cost == direct > 0, "Schmidt identity")
            count += 1
    return "Schmidt formula: %d signed sums with exact phase and exponential cost" % count


def rank(rows):
    mat = [[F(x) for x in row] for row in rows]
    pivots = 0
    for j in range(len(mat[0])):
        pivot = next((i for i in range(pivots, len(mat)) if mat[i][j]), None)
        if pivot is None:
            continue
        mat[pivots], mat[pivot] = mat[pivot], mat[pivots]
        r = mat[pivots]
        divisor = r[j]
        r[:] = [x/divisor for x in r]
        for row in mat[pivots+1:]:
            factor = row[j]
            row[:] = [x-factor*y for x, y in zip(row, r)]
        pivots += 1
    return pivots


def check_orbit(mutation=""):
    # Rational points on the unit circle stand for exp(i b s), near time 0.
    # Two modes per frequency give 4m real coordinates. At each k the
    # asymmetry reverses when the weights are interchanged.
    m = 4
    ranks = []
    for swapped in (False, True):
        rows = [[], []]
        for t in range(-m, m):
            v = F(t, 100)
            z = ((1-v*v)/(1+v*v), 2*v/(1+v*v))
            require(mul(z, conj(z)) == (1, 0), "unit circle")
            for j in (0, 1):
                row = []
                phase = (1, 0)
                for k in range(1, m+1):
                    phase = mul(phase, z)
                    a, c = (k+1, 1) if swapped and k % 2 else (1, k+1)
                    if j == 0 or mutation == "duplicate":
                        gen = ((a, 0), (c, 0))
                    else:
                        gen = ((0, a), (0, -c))
                    for coeff in gen:
                        row.extend(mul(phase, coeff))
                rows[j].append(row)
        ranks.append((rank(rows[0]), rank(rows[1]), rank(rows[0]+rows[1])))
    require(ranks == [(8, 8, 16)]*2, "joint orbit rank")
    return "finite real orbit ranks: 8, 8, joint 16 (both orientations)"


def atan_bounds(q, pairs=12):
    # Alternating series at 1/q, 2*pairs terms end with a negative term.
    lo = sum(F((-1)**n, (2*n+1)*q**(2*n+1)) for n in range(2*pairs))
    return lo, lo + F(1, (4*pairs+1)*q**(4*pairs+1))


def pi_bounds():
    # tan(4 atan(1/5)) = 120/119; subtract atan(1/239) to get tan = 1.
    # The difference is in (0,pi/2), since 0<4 atan(1/5)<4/5.
    t = F(1, 5)
    for _ in range(2):
        t = 2*t/(1-t*t)
    require(t == F(120, 119) and (t-F(1, 239))/(1+t/239) == 1, "Machin")
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    lo, hi = 16*a-4*d, 16*b-4*c
    require(F(314159, 100000) < lo < hi < F(314160, 100000) and
            hi-lo < F(1, 10**32), "pi interval")
    return lo, hi


def check_packets(mutation=""):
    # Bounds hold for every n>=1. Work in units epsilon_n near n.
    scale_den = 16 if mutation == "width" else 128
    lo, hi = pi_bounds()
    eps_max = F(1, 2*scale_den)
    margin = F(1, 16)
    flip_right = F(-3, 2) if mutation == "switch" else F(-1, 2)
    require(-3+margin < -2 < -1 < flip_right-margin < 0 and
            0 < margin < 1 < 2 and (3+margin)*eps_max < F(1, 8),
            "switch clearance")
    # Sum over nonzero n of (2 pi epsilon_|n|)^2.
    rho = F(1, 4)
    geom = 2*rho/(1-rho)
    lower, upper = (geom*(2*x/scale_den)**2 for x in (lo, hi))
    require(0 < lower < upper < F(1, 512), "packet contraction")
    # Relative to e^(lambda n) <= (sqrt(2))^n, both costs sum.
    # The unfiltered packet would instead have ratio sqrt(2)>1
    # before its subexponential weight. Compare squares to avoid radicals.
    switch_cost = F(2, 2**2)
    gain_power = 0 if mutation == "no_filter" else 2
    packet_cost = F(2, 2**(2*gain_power))
    require(0 < packet_cost < switch_cost < 1, "geometric leakage")
    # Cauchy lower bound Re(1/z)>=2/(9t) on |z-t|=t/2 and decay
    # after choosing k^2<=|xi|/(4A) in the derivative estimate.
    require(F(1, 2) / F(3, 2)**2 == F(2, 9), "window constant")
    return "packet geometry and leakage: squared norm < 1/512 (rational pi enclosure)"


# Z[z]/(z^(Q/2)+1), Q a power of two. This is the primitive Q-th
# cyclotomic quotient. Multiplication by z^k uses signed rotations.
def shift(a, k):
    size = len(a)
    out = [0]*size
    for j, value in enumerate(a):
        cycles, pos = divmod(j+k, size)
        out[pos] = -value if cycles % 2 else value
    return out


def plus(a, b):
    return [x+y for x, y in zip(a, b)]


def alias_poly(M, Q, omit=False):
    size = Q//2
    zero = [0]*size
    poly = [[1]+[0]*(size-1)]
    for k in range(-M, M+1):
        if omit and k == -M:
            continue
        out = [zero for _ in range(len(poly)+1)]
        for j, a in enumerate(poly):
            out[j+1] = plus(out[j+1], a)
            out[j] = plus(out[j], [-x for x in shift(a, k)])
        poly = out
    return poly


def check_aliases(mutation=""):
    cases = [(0, 32), (2, 64), (5, 128), (10, 256)]
    count = 0
    for M, Q in cases:
        poly = alias_poly(M, Q, omit=mutation == "omit_root" and M == 5)
        require(Q & (Q-1) == 0 and 8*len(poly) < Q, "strip support")
        for m in range(-M-1, M+2):
            # Independent direct evaluation, including the offset Q/8.
            value = [0]*(Q//2)
            for j, a in enumerate(poly):
                value = plus(value, shift(a, m*(Q//8+j)))
            require(any(value) == (abs(m) == M+1), "alias cancellation")
            count += 1
    return "cyclotomic strip cancellation: %d exact evaluations, including outside modes" % count


def solve(A, rhs):
    """Gauss-Jordan elimination over Q."""
    n = len(rhs)
    rows = [list(map(F, a))+[F(b)] for a, b in zip(A, rhs)]
    for i in range(n):
        pivot = next((k for k in range(i, n) if rows[k][i]), None)
        require(pivot is not None, "steering basis")
        rows[i], rows[pivot] = rows[pivot], rows[i]
        divisor = rows[i][i]
        rows[i] = [x/divisor for x in rows[i]]
        for k in range(n):
            if k != i:
                mult = rows[k][i]
                rows[k] = [x-mult*y for x, y in zip(rows[k], rows[i])]
    return [row[-1] for row in rows]


def check_matching(mutation=""):
    # Finite test of the linear correction scheme with polynomial moments.
    # These rational boxes test the linear algebra, not the existence proof
    # for the analytic KMS sampling functions.
    signs = [[1, 1, 1], [1, -1, 1], [1, 1, -1]]
    if mutation == "signs":
        signs[2] = signs[1][:]
    m = 4
    R = [[F((-1)**(j+k)*(2*j+k+1), 10**10) for k in range(3)]
         for j in range(m)]
    target = [solve(signs, [-x for x in row]) for row in R]
    residual = [row[:] for row in R]
    for j in range(3):
        # Unit-mass boxes length 1/2 on disjoint subintervals of [1,13].
        left = [F(1+j*m+i) for i in range(m)]
        A = [[2*((a+F(1, 2))**(k+1)-a**(k+1))/(k+1)
              for a in left] for k in range(m)]
        c = solve(A, [row[j] for row in target])
        for i in range(m):
            d = [c[i]*signs[t][j] for t in range(3)]
            require(len(set(map(abs, d))) == 1 and 2*abs(c[i]) < F(1, 10),
                    "same pointwise modulus")
            for k, t in product(range(m), range(3)):
                residual[k][t] += d[t]*A[k][i]
    require(all(x == 0 for row in residual for x in row), "steering residual")
    return "compact corrections: 12 exact moment equations, common pointwise modulus"


def check_clock(mutation=""):
    # b=L0 log(2) in each finite test, so gamma_k=2^-k. The entropy of
    # one unreturned pair is log(M/(M-1)) + log(M)/(M-1), M=2^k.
    # For L0=2 compute exact common powers of its exponential; for the
    # other sizes use positivity of both rational log arguments.
    for L0 in (2, 3, 5, 9):
        groups = [[(k, a, k) for k in range(j, L0**2+1, L0) for a in (1, 2)]
                  for j in range(1, L0+1)]
        labels = {(k, a) for group in groups for k, a, _ in group}
        require(labels == set(product(range(1, L0**2+1), (1, 2))), "mode grid")
        groups.append([(0, a, L0) for a in (1, 2)])
        history = groups + groups[::-1]
        if mutation == "return":
            history = history[:-1]
        active = set()
        heights = [F(1)]
        common = 1
        if L0 == 2:
            for k in range(1, L0**2+1):
                den = 2**k-1
                common = common*den//gcd(common, den)
        for step, group in enumerate(history, 1):
            rising = step <= L0+1
            score = heights[-1]
            require(len(group) > 0, "strict entropy step")
            for k, a, frequency in group:
                key = (k, a)
                require((key not in active) == rising, "partner order")
                if rising:
                    active.add(key)
                else:
                    active.remove(key)
                M = 2**frequency
                require(F(M, M-1) > 1 and M > 1, "positive pair entropy")
                if L0 == 2:
                    require(common % (M-1) == 0, "entropy power")
                    power = F(M, M-1)**common * M**(common//(M-1))
                    score = score*power if rising else score/power
            heights.append(score)
            if step == L0:
                require(active == labels, "snapshot at peak minus one")
        require(not active, "complete returns")
        if L0 == 2:
            require(heights[-1] == 1 and heights.count(max(heights)) == 1
                    and heights.index(max(heights)) == L0+1, "entropy maximum")
    return "pair protocol: 4 grids, full snapshot, unique peak and complete returns"


CHECKS = (check_branches, check_schmidt, check_orbit, check_packets, check_aliases,
          check_matching, check_clock)
CONTROLS = (
    (check_branches, "reflection", "reflected branch"),
    (check_branches, "polarization", "circular eigenchannel"),
    (check_schmidt, "drop_adjoint", "Schmidt identity"),
    (check_orbit, "duplicate", "joint orbit rank"),
    (check_packets, "width", "packet contraction"),
    (check_packets, "switch", "switch clearance"),
    (check_packets, "no_filter", "geometric leakage"),
    (check_aliases, "omit_root", "alias cancellation"),
    (check_matching, "signs", "steering basis"),
    (check_clock, "return", "complete returns"),
)


def main():
    print("PC-9567 | exact finite certificates | Partial Result")
    for test in CHECKS:
        print("PASS", test())
    for test, mutation, expected in CONTROLS:
        try:
            test(mutation)
        except Failed as exc:
            require(str(exc) == expected, "unexpected failure: " + mutation)
            print("REJECT", mutation, "|", expected)
        else:
            raise Failed("surviving negative control: " + mutation)
    print("PASS %d groups, %d/%d mutations rejected" %
          (len(CHECKS), len(CONTROLS), len(CONTROLS)))
    print("Scope: finite checks only; no gravitational spectral input certified.")


if __name__ == "__main__":
    main()
