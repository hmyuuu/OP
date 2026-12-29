"""Finite exact checks for PC-013300. Python 3.9+, standard library only."""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, isqrt


class Rejected(Exception):
    pass


def require(ok, reason):
    if not ok:
        raise Rejected(reason)


def negative(label, expected, test):
    try:
        test()
    except Rejected as error:
        require(str(error) == expected, "unexpected reason for rejection")
        print("REJECT", label, "-", error)
        return
    raise Rejected("undetected mutation " + label)


def exponent_region():
    # The closed triangle has vertices (0,1/2), (1/4,0), (1/2,0).
    # Check affine inequalities at all vertices, including limiting cases.
    for gamma, delta in [(Q(0), Q(1, 2)), (Q(1, 4), Q(0)), (Q(1, 2), Q(0))]:
        b, r = 1 + gamma, 1 - 2 * delta
        z, h = b - r, b - delta
        eps = Q(1, 2) - gamma - delta
        d = gamma - eps
        require(0 <= eps <= gamma and 0 <= r <= 1, "triangle")
        require(Q(1, 4) <= z <= 1 and h - d == Q(3, 2) - z, "convolution orders")
        require(Q(2, 5) <= b / (2 + delta) <= Q(3, 4), "smoothing powers")
        require(r / 2 == gamma + eps and b + delta >= 2 * gamma, "multiplier orders")
        require((r - b) / 2 == gamma / 2 + eps - Q(1, 2) < 0, "far modes")
    # 2^(-1/4) < 7/8 and (5/2)^(5/2) < 15.
    require(2 * 7**4 > 8**4 and 24 * 8 <= 2**8, "dyadic convolution")
    require(5**5 < 15**2 * 2**5 and 3 * 2**23 <= 2**25, "energy constants")
    require(8 * 2**8 == 2**11 and 2 * (2**11)**2 == 2**23, "squared bound")
    require(12 * 2 + 1 <= 64, "radius prefactor")
    print("PASS Sobolev, energy, smoothing and spectral exponents on all 3 vertices")


def strip(eps, log_m=465):
    gamma = Q(1, 4)
    delta, d0 = Q(1, 4) - eps, Q(1, 8)
    K, F = 2, 256
    G = 2**25 * K**4 * F**2
    M = 2**log_m
    require(0 < eps and 0 < delta and gamma - eps >= d0, "power parameters")
    require((2 + delta) / (2 * (gamma - eps)) <= Q(5, 4) / d0 == 10, "polynomial radius")
    require(M >= 64 * K * F * G**10, "insufficient radius")
    T = (2**24 * K * M)**2
    L = (2 * T - 1).bit_length()
    require(T == 2**980 and L == 981, "cut scale")
    require(2**17 * T * L**3 * eps <= 1, "deficit exceeds certified width")
    q = Q(2**18 * K * M * 2, isqrt(T))
    require(q <= Q(1, 32) and 1 + q / (2 * (1 - q)) <= 2, "tracking constant")
    require((4 * 64)**2 <= 2 * F**2, "forced shear norm")
    return L, q


def boundary(log_inverse_eps):
    # Symbolic powers at d=0, K=2, F=1. No expansion of 2^log_T.
    G = 2**25 * 2**4
    log_M = 6 + 1 + 2 * G
    log_T = 2 * (24 + 1 + log_M)
    L = log_T + 1
    power = log_inverse_eps - log_T
    require(log_inverse_eps > 2 and 0 <= power <= 256, "symbolic exponent range")
    require(2**17 * L**3 <= 2**power, "boundary width")
    return log_T


def truncated(n, r):
    return sum((-1)**j * comb(n, j) for j in range(min(n, r) + 1))


def sieve_checks():
    # Sum_i (256+2i) 2^(-i), and a geometric relative error bound.
    require(256 * 2 + 2 * 2 == 516, "sieve count exponent")
    require(Q(16 * 3, 256) < Q(1, 4), "factorial majorant")
    require(Q(16**256, factorial(256)) < Q(1, 4**256), "first sieve error")
    require(Q(2**64, 4**256) / (1 - Q(1, 4**2)) < Q(1, 2), "total sieve error")
    require(522 - 1 > 518 and 2**(522 - 1 - 518) > 2, "positive count")
    require(6 * 522 + 4 <= 3200 and 2 * 3200 * 16 == 102400 < 2**17, "bit budget")
    # Counts of excluded residues in three small groups test the product inequality.
    count = 0
    for hits in product(range(10), repeat=3):
        orders = (2, 4, 6)
        up = [truncated(n, r) for n, r in zip(hits, orders)]
        lo = [truncated(n, r - 1) for n, r in zip(hits, orders)]
        for n, a, b in zip(hits, up, lo):
            require(b <= int(n == 0) <= a, "Bonferroni signs")
        lower = up[0] * up[1] * up[2]
        for i in range(3):
            lower -= (up[i] - lo[i]) * up[(i+1) % 3] * up[(i+2) % 3]
        require(lower <= int(not any(hits)), "product lower bound")
        count += 1
    print("PASS elementary sieve constants and", count, "Bonferroni patterns")


def prime(p):
    return p >= 2 and all(p % j for j in range(2, isqrt(p) + 1))


def inert(p, m):
    return p > 2 and prime(p) and pow(-m, (p - 1) // 2, p) == p - 1


def indices(d):
    return (-(d // 2), 1 + d // 2)


def certificates(T):
    # Enumerate odd sizes, then signs, then shifts.
    rows = []
    p = 3
    for a in range(1, T + 1, 2):
        for b in range(1, T // a + 1, 2):
            for i, j in product(indices(a), indices(b)):
                for m in range(1, T // (a * b) + 1):
                    while not inert(p, m):
                        p += 2
                    rows.append((m, i, j, p))
                    p += 2
    return rows


def build_cut(T, rows):
    n, period = 0, 1
    for m, i, j, p in rows:
        mod = p * p
        a = ((j - i - m)**2 + p) * pow(4 * m, -1, mod) - i
        n += period * (((a - n) * pow(period, -1, mod)) % mod)
        period *= mod
    start = (100 * T)**8
    return start + (n - start) % period


def check_cut(T, n, rows):
    # Independent enumeration in the signed offset variables.
    wanted = set()
    for i in range(-T, T + 1):
        for j in range(-T, T + 1):
            for m in range(1, 1 + T // abs((2*i - 1)*(2*j - 1))):
                wanted.add((m, i, j))
    require(len(rows) == len(wanted) and {r[:3] for r in rows} == wanted, "missing triple")
    L = (2*T - 1).bit_length()
    J = len(rows)
    require(J <= 16 * T * L**2 and J+2 <= 2**(6*L), "triple bound")
    seen = set()
    period = 1
    for m, i, j, p in rows:
        require(p not in seen, "repeated prime")
        seen.add(p)
        require(inert(p, m), "non-inert modulus")
        require(p <= 8 * m * (J + 2)**522 and p.bit_length() <= 3200*L, "prime budget")
        # Expanded symmetric version of the determinant.
        gram4 = 2*m*(2*n + i + j) - m*m - (j - i)**2
        require(gram4 % (p*p) == p, "determinant residue")
        period *= p*p
    require((100*T)**8 <= n < (100*T)**8 + period, "CRT representative")
    require(n.bit_length() <= 2**17 * T * L**3, "cut bit bound")
    return max(seen)


def finite_planes():
    # Check all vectors modulo each of four small odd primes, for all
    # anisotropic normal lengths and all perpendicular test vectors.
    tested = 0
    for p in (3, 5, 7, 11):
        vectors = list(product(range(p), repeat=3))
        for x, y, z in vectors:
            m = (x*x + y*y + z*z) % p
            if not inert(p, m):
                continue
            for a, b, c in vectors:
                t = (x*a + y*b + z*c) % p
                gram = m * (a*a + b*b + c*c) - t*t
                if gram % p == 0:
                    require((x*b-y*a) % p == (y*c-z*b) % p == (z*a-x*c) % p == 0,
                            "finite field anisotropy")
                    exact = (x*x+y*y+z*z)*(a*a+b*b+c*c) - (x*a+y*b+z*c)**2
                    require(exact % (p*p) == 0, "valuation lift")
                    tested += 1
    print("PASS", tested, "singular Gram pairs lifted modulo prime squares")


def planar_rows():
    # Planar model for the retained part of a row in section 4.
    # For each polynomial use the largest admissible T up to 256 on
    # this sample, so that every included point passes (9).
    require(6 * 384 * 9 < 2**16 and 2**21 * (2*5 + 2) + 500 < 2**30, "row constants")
    counts = 0
    kept = 0
    for a, v in product((-513, -7, -1, 1, 11, 513), (0, 3, 40, 1000)):
        data = []
        T = 256
        for i, j in product(range(-31, 32), repeat=2):
            m = i*i + j*j
            if 0 < m < 32**2:
                dl = abs(a + 4*v*i + 2*m)
                T = min(T, m * abs(a) * dl - 1)
                data.append((m, dl))
        if T < 2:
            continue
        total = Q(0)
        for R in (1, 2, 4, 8, 16):
            H = max(abs(a), R*R, v*R)
            D = Q(T, 4 * abs(a) * R*R)
            values = sorted(dl for m, dl in data if R*R <= m < 4*R*R)
            for rank, dl in enumerate(values, 1):
                require(D < dl <= 17 * H, "annulus bounds")
                require(rank <= 2**16 * R*R * (min(1, Q(dl, H)) + Q(1, R)), "disk count")
            inv = sum((Q(1, value) for value in values), Q(0))
            excess = inv * D / (2**19 * R*R) - Q(1, R)
            require(excess <= 0 or excess**2 <= D/H, "annulus sum")
            total += inv / (abs(a) * R**4)
            counts += 1
            kept += len(values)
        require(T * total < 2**30, "row sum")
    require(counts >= 60, "too few sample annuli")
    print("PASS", counts, "planar annuli and", kept, "weighted summands")


def cut_metrics():
    # For the test values below 4*gamma, 4*r and 8*eps are integers.
    # Use D >= max(lambda,N)^gamma d/2 in the squared output inequality
    # and raise both sides to the fourth power to remove radicals.
    tested = 0
    for N in (2, 7, 64, 257):
        for lam in range(1, 8*N + 1):
            d = abs(2*(lam-N) - 1)
            c = min(N, d)
            # gamma=1/4, delta=1/8, eps=1/8, r=3/4.
            require(lam**3 * c**4 <= (2*d)**4 * max(lam, N) * N**2,
                    "capped multiplier")
            tested += 1
    # Manufacture exact projected data by taking a boundary point w of
    # sum lambda_i^2 w_i^2 <= 1 and moving along the metric outer normal.
    lam = (1, 5, 6, 11)
    c = tuple(min(5, abs(2*(k-5)-1)) for k in lam)
    sample = []
    for vec in [(1, 0, 0, 0), (0, 0, -1, 0), (1, 1, -1, 1), (2, -1, 2, 0)]:
        length = isqrt(sum(t*t for t in vec))
        require(length**2 == sum(t*t for t in vec), "rational direction")
        w = tuple(Q(t, length*k) for t, k in zip(vec, lam))
        for step in (0, Q(1, 7), 2):
            u = tuple(t * (1 + step * Q(k*k, weight)) for t, k, weight in zip(w, lam, c))
            sample.append((u, w))
    for (u, w), (v, z) in product(sample, repeat=2):
        rhs = sum(weight*(a-b)**2 for weight, a, b in zip(c, u, v))
        lhs = sum(weight*(a-b)**2 for weight, a, b in zip(c, w, z))
        require(lhs <= rhs, "metric projection")
    print("PASS", tested, "spectral multipliers and", len(sample)**2, "projection comparisons")


def shear_margin(t):
    # Uniform enclosures for every admissible filter and each truncation.
    require(Q(4**2, 5) > Q(7,4)**2 and Q(1,6) > Q(2,5)**2, "filter bounds")
    lower = 2 * (Q(7,4)-1) * Q(2,5) / 5
    upper = Q(9,17) * Q(17,5)
    require(5**3 < 12**2 and lower == Q(3,25) and upper == Q(9,5), "chain bounds")
    s = Q(1,100)
    margin = t*t * lower - (1+s) * (s + 12 + t*t * upper / 17)
    require(margin > 0, "insufficient instability margin")
    return margin


def shear_projection():
    # Reconstruct the coefficient pair multiplying rho(lambda_n), rho(4)
    # by separately projecting the two transport terms.
    for n, sign in product(range(-64, 65), (-1, 1)):
        m = n + sign
        w = (-1, 2*n)
        out = (-1, 2*m)
        norm = sum(t*t for t in out)
        dot = sum(t*s for t, s in zip(out, w))
        first = Q(dot, norm)
        second = Q(w[0] * 2 * sign * out[1], norm)
        require(first == Q(1+4*m*n, 1+4*m*m) and second == Q(-4*sign*m, 1+4*m*m),
                "shear matrix")
        if sign == 1 and n >= 1:
            require(Q(5, 2+4*n*n) >= Q(4, 1+4*n*n), "outward ratio")
            require(first**2 * Q(4, 1+4*n*n) > second**2, "outward sign")
    print("PASS 258 projected links and uniform instability margin", shear_margin(32))


def cone_pair(N, g, y, z):
    n = isqrt(g)
    low, high = n*n + y*y + z*z, (n+1)**2 + y*y + z*z
    require(4*y*y >= N and g**4 <= 81*N, "transverse gap")
    require(low <= N < high <= 2*N, "pair misses cut")
    require((high-low)**2 <= 9*(1+g), "crossing width")
    require((-z)*y + y*z == 0 and y > 0, "common polarization")


def cones():
    limit = 4096
    sums = {}
    for y in range(isqrt(limit) + 1):
        for z in range(y + 1):
            sums[y*y + z*z] = (y, z)
    greatest = 0
    for N in range(limit + 1):
        if N in sums:
            greatest = N
        if N >= 16:
            cone_pair(N, N-greatest, *sums[greatest])
    print("PASS", limit - 15, "consecutive cuts for the shear cone test")


def main():
    exponent_region()
    L, q = strip(Q(1, 2**1027))
    print("PASS unstable example gamma=1/4, deficit=2^-1027, L=%d, q<=%s" % (L, q))
    print("PASS d=0 symbolic width 2^-2147483825, log2(T)=%d" % boundary(2147483825))
    sieve_checks()
    T = 48
    rows = certificates(T)
    n = build_cut(T, rows)
    largest = check_cut(T, n, rows)
    print("PASS CRT T=%d, triples=%d, largest prime=%d, cut bits=%d" %
          (T, len(rows), largest, n.bit_length()))
    finite_planes()
    planar_rows()
    cut_metrics()
    shear_projection()
    cones()
    negative("offset deletion", "missing triple", lambda: check_cut(T, n, rows[1:]))
    negative("cut shifted by one", "determinant residue", lambda: check_cut(T, n+1, rows))
    bad_prime = [(*rows[0][:3], 5)] + rows[1:]
    negative("split prime for m=1", "non-inert modulus", lambda: check_cut(T, n, bad_prime))
    repeated = [rows[0], (*rows[1][:3], rows[0][-1])] + rows[2:]
    negative("reuse modulus", "repeated prime", lambda: check_cut(T, n, repeated))
    negative("double deficit", "deficit exceeds certified width", lambda: strip(Q(1, 2**1026)))
    negative("halve M", "insufficient radius", lambda: strip(Q(1, 2**1027), 464))
    negative("boundary overreach", "boundary width", lambda: boundary(2147483800))
    negative("weaken shear", "insufficient instability margin", lambda: shear_margin(16))
    negative("wrong low mode", "pair misses cut", lambda: cone_pair(64, 1, 8, 0))
    print("PASS all finite exact checks; 9 negative controls rejected")


if __name__ == "__main__":
    main()

