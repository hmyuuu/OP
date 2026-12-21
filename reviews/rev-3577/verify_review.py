#!/usr/bin/env python3
"""Independent, offline audit of selected claims in PC-90388 #3577.

Python 3.9+ standard library. No submitted code is imported or executed.
An optional --pinned-dir is the PC-90388 directory, or its submission/
subdirectory. Checks use explicit exceptions, so -O does not disable them.
By default, run the corrected tests and require each negative control to fail.
Use --mutate NAME to run just one counterfactual, with nonzero exit on rejection.
"""
import argparse
import cmath
import hashlib
import itertools
import math
import sys
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from pathlib import Path

PIN = "f8d96f085aa4a47e3246238c176c7d30b3ae8617"
HASHES = {
    "README.md": "6159dc5e958c4d6d1e355f2966f4e60f76a0d5b0141e2dc656c0d1879d4cdb07",
    "check_output.txt": "d99174a9dea871bc80877606d1adfc26db5904b9b23efd215993265bce492342",
    "log.md": "76ba87d75fa4f457ba0118e61d8284e6925c64eecbf1fc96abacc64e4c3c8b60",
    "submission/solution.md": "d70ddeb8c0e12d8eeb4d5752145f7dcfb966d57ce2703828fb7fb8b08246a451",
    "submission/verify.py": "d7f5a8acd9ef2aee325e9bdbe524c71539a1ccba56a483d281646212e4682caa",
}
ROOT2 = math.sqrt(2)
PI = math.pi


class Rejected(Exception):
    pass


def require(ok, message):
    if not ok:
        raise Rejected(message)


def check_pin(root):
    only_submission = (root / "solution.md").is_file()
    print("Authenticated file checks for commit", PIN)
    for rel, expected in HASHES.items():
        if only_submission and "/" not in rel:
            continue
        p = root / (Path(rel).name if only_submission else rel)
        require(not p.is_symlink() and not p.parent.is_symlink(), f"symlink {p}")
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        require(h == expected, "SHA-256 mismatch for " + rel)
        print("  SHA-256", h, rel)


def inner(a, b):
    return sum(x.conjugate()*y for x, y in zip(a, b))


def norm(x):
    return math.sqrt(sum(abs(a)**2 for a in x))


def scale(x, c):
    return [t*c for t in x]


def add(x, y, c=1):
    return [a+c*b for a, b in zip(x, y)]


def adj(M):
    return [[z.conjugate() for z in row] for row in zip(*M)]


def mv(M, x):
    return [sum(a*b for a, b in zip(row, x)) for row in M]


def unitary(M):
    for i, a in enumerate(M):
        for j, b in enumerate(M):
            require(abs(inner(a, b)-(i == j)) < 2e-11, "nonunitary fixture")


def orth(x, y):
    require(max(abs(norm(x)-1), abs(norm(y)-1), abs(inner(x, y))) < 2e-11,
            "unit or orthogonality check failed")


def gap(x, y):
    return norm([abs(a)-abs(b) for a, b in zip(x, y)])


def pair(a, b):
    return scale(add(a, b), 1/ROOT2), scale(add(a, b, -1), 1/ROOT2)


def phase(t):
    return cmath.exp(1j*t)


def isotropy(m):
    # A plane not invariant under J. Solve a nontrivial restricted quadratic,
    # then check the antilinear form on the ambient space independently.
    a = [.5, .5, .5, .5]
    b = [.5, -.5, .5j, -.5j]
    orth(a, b)
    def J(x):
        return [v.conjugate()*phase(t) for v, t in zip(x, (.3, 1.7, 2.2, 4.5))]
    require(norm(add(J(J(a)), a, -1)) < 1e-12, "J involution")
    A, B, C = inner(J(a), a), inner(J(a), b), inner(J(b), b)
    require(abs(B-inner(J(b), a)) < 1e-12 and min(abs(A), abs(B), abs(C)) > .01,
            "degenerate plane")
    for sign in (-1, 1):
        z = (-B+sign*cmath.sqrt(B*B-A*C))/C
        x = scale(add(a, b, z), 1/math.hypot(1, abs(z)))
        orth(x, J(x) if m != "phase-copy" else scale(x, phase(.6)))
    x = [1/ROOT2, 1j/ROOT2]
    orth(x, [v.conjugate() for v in x])  # zero leading coefficient
    return "Lemma 3.1 non-invariant plane, both roots and isotropic first vector"


def gauge(m):
    # Build a known defect spectrum in a rotated gauge, including a wraparound gap.
    for n in (2, 3, 6, 9):
        O = [[(1 if i == j else 0)-2/n for j in range(n)] for i in range(n)]
        beta = [phase(.37*(k+1)) for k in range(n)]
        alpha = [phase(.23*k*k) for k in range(n)]
        angles = [2*PI*(k+.4)/n for k in range(n)]
        B = [[alpha[i]*z*beta[k] for k, z in enumerate(row)] for i, row in enumerate(O)]
        A = [[sum(O[i][a]*phase(-angles[a]/2)*O[a][k] for a in range(n))*beta[k]
              for k in range(n)] for i in range(n)]
        unitary(B)
        unitary(A)
        x = [z/b for z, b in zip(pair(O[0], scale(O[-1], 1j))[0], beta)]
        y = [z.conjugate() / b**(1 if m == "input-phase" else 2)
             for z, b in zip(x, beta)]
        orth(x, y)
        require(gap(mv(B, x), mv(B, y)) < 1e-11, "real gauge")
        R = mv(adj(A), [v.conjugate() for v in mv(A, y)])
        residual = norm(add(R, x, -phase((angles[0]+angles[-1]-2*PI)/2)))
        bound = 2*math.sin(PI/(2*n))
        require(abs(residual-bound) < 1e-11 and
                gap(mv(A, x), mv(A, y)) <= bound+1e-11 and bound < PI/n, "arc bound")
    # Stronger n=3 construction with a zero output coordinate for one real vector.
    # The two real orthonormal directions can have overlapping complex outputs.
    a, b = [1, 0, 0], [0, 1, 0]
    A = [[0, 1/ROOT2, 1j/ROOT2], [1/ROOT2, .5, -.5j], [1j/ROOT2, -.5j, -.5]]
    unitary(A)
    x, y = pair(a, scale(b, 1j))
    orth(x, y)
    require(gap(mv(A, x), mv(A, y)) < 1e-12, "exact n=3 collision")
    return "1A wraparound midpoints n=2,3,6,9 and exact n=3 collision"


def sparse(n, a, b, m):
    x = [0j]*n
    x[a] = x[-a] = .5
    x[b] = x[-b] = .5 if m == "sparse-phase" else .5j
    y = [v.conjugate() for v in x]
    orth(x, y)
    return x, y


def diffraction(x, mask):
    n = len(x)
    terms = [(k, v*mask[k]) for k, v in enumerate(x) if v != 0]
    return [sum(v*phase(-2*PI*(j*k % n)/n) for k, v in terms)/math.sqrt(n)
            for j in range(n)]


def masks(m):
    # Choose bins by exact integer arithmetic, use a direct sparse DFT, no FFT.
    for n, r in ((5, 1), (10, 1), (35, 2), (130, 3), (257, 4)):
        K = (n-1)//2
        L = max(j for j in range(1, K) if j**r < K)
        q = 1009
        codes = [[(k**(j+2)+29*(j+1)*k*k+5*j) % q for k in range(n)] for j in range(r)]
        bins = [tuple(((-v[k]-v[-k]) % q)*L//q for v in codes) for k in range(1, K+1)]
        a, b = next((i+1, j+1) for i, j in itertools.combinations(range(K), 2)
                    if bins[i] == bins[j])
        x, y = sparse(n, a, b, m)
        for v in codes:
            mask = [phase(2*PI*z/q) for z in v]
            require(gap(diffraction(x, mask), diffraction(y, mask))
                    <= 2*math.sin(PI/(2*L))+1e-11, "coded mask bound")
    return "1B integer bins, 4-point DFT, n=5,10,35,130,257"


def mub(m):
    primes = [p for p in range(7, 200) if all(p % k for k in range(2, math.isqrt(p)+1))]
    for p in primes:
        roots = {k*k % p: k for k in range(1, (p+1)//2)}
        pairs = [(v, roots[r+1]) for r, v in roots.items() if r+1 in roots]
        require(4*len(pairs) == p-4-(-1)**((p-1)//2), "Jacobi count")
        x, y = sparse(p, *pairs[0], m)
        for a in (0, 1, 2, (p-1)//2):
            mask = [phase(2*PI*(a*k*k % p)/p) for k in range(p)]
            require(gap(diffraction(x, mask), diffraction(y, mask))
                    <= 2*math.sin(PI*a/p)+1e-11, "restricted prime bound")
    # p=41. Check bijectivity of all nonzero derivative maps of quadratic
    # phases (Gauss-sum cancellation) and the off-diagonal frequency map.
    p = 41
    residues = set(range(p))
    for a in range(1, p):
        for h in range(1, p):
            require({(a*((k+h)**2-k*k)) % p for k in residues} == residues, "Gauss sum")
    freq = {((k-l) % p, (k*k-l*l) % p) for k in residues for l in residues if k != l}
    require(len(freq) == p*(p-1), "collision in two-variable Parseval certificate")
    # Complete system lower bound vs (6), using pi < 22/7.
    require(F(44, 7*p)**2 < F(1, p+1), "exact separation failed")
    lower, proposed = 1/math.sqrt(p+1), 2*math.sin(PI*40/p)
    if m == "all-indices":
        require(lower <= proposed, f"complete p=41 requires D>={lower:.9f} > {proposed:.9f}")
    # Explicit pair from a missing quadratic basis for a proper subfamily.
    p, c = 7, 5
    x, y = [[phase(-2*PI*(c*k*k+j*k)/p)/math.sqrt(p) for k in range(p)] for j in (0, 1)]
    orth(x, y)
    for a in range(p):
        if a != c:
            mask = [phase(2*PI*a*k*k/p) for k in range(p)]
            require(gap(diffraction(x, mask), diffraction(y, mask)) < 1e-11, "omitted basis")
    return (f"1B count and restricted witnesses on {len(primes)} primes. Proper subset D=0. "
            f"Complete p=41, A=40: lower={lower:.9f}, claimed upper={proposed:.9f}")


def time_test(m):
    n = 33
    times = [1.3, 2.1, 5.7]
    energy = [i**2*.101 for i in range(n)]
    L = math.isqrt(n-1)
    def box(e):
        return tuple(int(L*(((t-times[0])*e/PI) % 1)) for t in times[1:])
    a, b = next((a, b) for a, b in itertools.combinations(range(n), 2)
                if box(energy[a]) == box(energy[b]))
    O = [[math.sqrt(2/(n+1))*math.sin((j+1)*(k+1)*PI/(n+1))
          for k in range(n)] for j in range(n)]
    unitary(O)
    def state(t, sign):
        return scale(add(scale(O[a], phase(-t*energy[a])),
                         O[b], sign*1j*phase(-t*energy[b])), 1/ROOT2)
    orth(state(-times[0], 1), state(-times[0], -1))
    for t in times:
        s = t-times[0]
        require(gap(state(s, 1), state(s, -1)) <= 2*math.sin(PI/(2*L))+1e-11, "time bound")
    # A general conjugation can mix position coordinates.
    z = [1, 0]
    Jz = [1/ROOT2, 1/ROOT2]
    if m == "arbitrary-J":
        require(gap(z, Jz) < 1e-12, "Hadamard times conjugation changes moduli")
    return "1C time shift and real eigenbasis, n=33. Arbitrary J need not preserve moduli"


def real(m):
    # Net radius and probability with small-ball bound 2^n(4t)^(n-2).
    t = F(1, 2**(14 if m == "coarse-net" else 17))
    require((7-t)**2 >= 32 and t <= F(1, 12), "net bound")
    n = 45
    prob = (7/t)**(2*n) * (2**n*(4*t)**(n-2))**3
    ratio = 49*2**9*t
    require(prob < F(1, 2**17) and ratio < 1, f"probability bound {float(prob):.6g}")
    require(prob == 49**n * 2**(9*n-12)*t**(n-6) and 2/t == 262144, "net algebra")
    require(49**2500 < 2**14037, "log2(49) < 5.6148")
    # Compute ALL entries of Ric on the skew basis, not just E12.
    for dim in (3, 4, 5, 7):
        indices = list(itertools.combinations(range(dim), 2))
        def skew(i, j):
            return {(i, j): 1, (j, i): -1}
        def comm(X, Y):
            out = {}
            for (a, b), x in X.items():
                for (c, d), y in Y.items():
                    if b == c:
                        out[a, d] = out.get((a, d), 0) + x*y
                    if d == a:
                        out[c, b] = out.get((c, b), 0) - x*y
            return out
        B = [skew(*ij) for ij in indices]
        lists = [[comm(X, Y) for Y in B] for X in B]
        for i, row in enumerate(lists):
            for j, col in enumerate(lists):
                total = sum(v*y.get(k, 0) for x, y in zip(row, col) for k, v in x.items())
                require(F(total, 16) == F((dim-2)*(i == j), 4), "Ricci tensor")
    require(8*2*16**2 == 4096, "fourth moment")
    # Dimension m'=n-1: for a cap of chord 2r the proof uses sin(alpha)
    # <= 2r and cos(alpha) >= 1/2. Check the endpoint and the event radius.
    for r in (F(1, 4), F(1, 6), 2*t):
        require(1-2*r*r >= F(1, 2) and 4*r*r*(1-r*r) <= (2*r)**2, "cap")
    # Two-basis disjointization in a real sine basis.
    for dim in (4, 9, 25, 49):
        V = [[math.sqrt(2/(dim+1))*math.sin((a+1)*(b+1)*PI/(dim+1))
              for b in range(dim)] for a in range(dim)]
        unitary(V)
        N0 = math.isqrt(dim)
        i = min(range(dim), key=lambda l: sum(row[l]**2 for row in V[:N0]))
        k = min(range(N0), key=lambda l: abs(V[l][i]))
        a = [int(j == i) for j in range(dim)]
        b = add(V[k], a, -V[k][i])
        x, y = pair(a, scale(b, 1/norm(b)))
        orth(x, y)
        require(gap(x, y) < 1e-12 and gap(mv(V, x), mv(V, y))**2 <= 6/N0+1e-12,
                "two-setting upper bound")
    # Orthogonal reduction on unequal lengths, including opposite signs.
    for x in ((-2, 3), (1, 1), (0, 0)):
        for y in ((1, 2), (-2, -3), (1, 0)):
            if inner(x, y) < 0:
                y = scale(y, -1)
            s, h = add(x, y), add(x, y, -1)
            a = scale(s, norm(h)/norm(s))
            u, v = scale(add(a, h), .5), scale(add(a, h, -1), .5)
            require(abs(inner(u, v)) < 1e-12 and abs(norm(add(u, v))-norm(h)) < 1e-12
                    and gap(u, v) <= gap(x, y)+1e-12, "orthogonal reduction")
    return (f"real net log2(bound at 45)={math.log2(float(prob)):.9f}, "
            f"ratio={ratio}, C={int(2/t)}. Full Ricci n=3,4,5,7. Tail integral=512 L^4")


def radial(z, w):
    return z*(z.conjugate()*w).real/abs(z)**2 if z else 0


def proj(U, u, w):
    return mv(adj(U), [radial(z, v) for z, v in zip(mv(U, u), mv(U, w))])


def tangent(m):
    points = [complex(a, b) for a, b in itertools.product(range(-2, 3), repeat=2)]
    for z, w in itertools.product(points, repeat=2):
        lhs = abs(abs(z+w)-abs(z-w))
        rhs = (1 if m == "half-tangent" else 2)*abs(radial(z, w))
        require(lhs <= rhs+1e-12, f"scalar bound z={z} w={w}")
    # H diag(1,exp(-i theta/2)) vs H. Check the spectrum via a real
    # 2x2 characteristic polynomial, including the repeated angle endpoint.
    u = [1, 0]
    for t in (-PI, -1.7, 0., .4, 2.3, PI):
        A = [[1/ROOT2, s*phase(-t/2)/ROOT2] for s in (1, -1)]
        B = [[1/ROOT2, s/ROOT2] for s in (1, -1)]
        unitary(A)
        unitary(B)
        def J(U, x):
            return add(scale(proj(U, u, x), 2), x, -1)
        require(abs(J(A, J(B, [0, 1]))[1]-phase(t)) < 1e-12, "W")
        a, b = [sum(proj(U, u, [0, z])[1] for U in (A, B)) for z in (1, 1j)]
        minimum = (a.real+b.imag-math.hypot(a.real-b.imag, a.imag+b.real))/2
        require(abs(minimum-2*math.sin(t/4)**2) < 1e-11, "spectral bottom")
        for balanced in (False, True):
            w = [0, 1j*phase(t/4 if balanced else 0)]
            x, y = pair(u, w)
            orth(x, y)
            t0 = abs(t)/(4 if balanced else 2)
            for U in (A, B):
                h = t0 if balanced or U is A else 0
                d = gap(mv(U, x), mv(U, y))
                require(abs(norm(proj(U, u, w))-math.sin(h)) < 1e-11, "projector witness")
                require(d <= 2*math.sin(h/2)+1e-11, "projective witness")
    return "625 scalar pairs incl. zeros, spectral identity, balanced and setting-3-zero witnesses"


def localization(m):
    s = .1
    c, r = math.sqrt(1-s*s), 1/ROOT2
    a, b = [r, 0, r], [0, 1, 0]
    z, w, d = [1j*s*r, -1j*s*r, c], [r, r, 0], [c*r, -c*r, 1j*s]
    U = list(zip(*[scale(add(z, d), r), w, scale(add(z, d, -1), r)]))
    unitary(U)
    u, v = pair(a, b)
    v = scale(v, 1j)
    orth(u, v)
    Qv = proj(U, u, v)
    def split(y):
        return norm(y[:2])+norm(y[2:])
    output, raw = split(mv(U, Qv)), split(Qv)
    require(output <= ROOT2*s+1e-12 and raw > ROOT2*s+.01, "bad counterexample")
    if m == "input-cut":
        require(raw <= ROOT2*s+1e-12, f"line 307 input split {raw:.9f} > {ROOT2*s:.9f}")
    return f"line 307 output split={output:.9f} <= {ROOT2*s:.9f} < input split={raw:.9f}"


def kernels(m):
    # U = P diag(phases) Q with distinct left and right null spaces.
    U = [[0, 0, 1], [.6j, .8j, 0], [.8, -.6, 0]]
    unitary(U)
    R, J = ([[f(z) for z in row] for row in U] for f in (lambda z: z.real, lambda z: z.imag))
    for A, B, basis in ((R, J, [[1, 0, 0], [0, 0, 1]]), (J, R, [[0, 1, 0]])):
        for v in basis:
            require(norm(mv(adj(B), v)) < 1e-12, "left kernel")
            u = mv(A if m == "transpose" else adj(A), v)
            require(norm(mv(B, u)) < 1e-12 and abs(norm(u)-1) < 1e-12
                    and norm(add(mv(A, u), v, -1)) < 1e-12, "kernel inverse")
    return "Prop. 5.1 both kernel bijections with unequal left/right subspaces"


# Exact polynomials modulo delta^6, with nonnegative square-root branch at 0.
N = 6
ONE = [F(1)]+[F(0)]*(N-1)
DELTA = [F(0), F(1)]+[F(0)]*(N-2)


def mul(a, b):
    return [sum(a[j]*b[k-j] for j in range(k+1)) for k in range(N)]


def sqroot(a):
    require(a[0] == 1, "wrong branch")
    b = ONE[:]
    for k in range(1, N):
        b[k] = (a[k]-sum(b[j]*b[k-j] for j in range(1, k)))/2
    require(mul(b, b) == a, "formal square root")
    return b


def formal_edge():
    # x=1/t. Solve 2*r*s*F'(x) = r*(s-1-x+delta)-2*x*s = 0 by degree.
    x = [F(0)]*N
    for k in range(1, N+1):
        y = add(ONE, x)
        r = sqroot(add(ONE, mul(x, x)))
        s = sqroot(add(mul(y, y), mul(x, DELTA), -2))
        h = add(mul(r, add(add(s, y, -1), DELTA)), mul(x, s), -2)
        require(not any(h[:k]), "stationarity")
        if k < N:
            x[k] = h[k]/2  # linearization -2*x
    f = add(add(ONE, r, -1), add(y, s, -1), F(1, 2))
    return x, f


def numeric_edge(delta):
    # Monotone bisection of the derivative, separate from formal arithmetic.
    lo, hi = D(0), D(1)
    for _ in range(240):
        x = (lo+hi)/2
        r, s = (1+x*x).sqrt(), ((1+x)**2-2*x*delta).sqrt()
        slope = (1-(1+x-delta)/s)/2-x/r
        if slope > 0:
            lo = x
        else:
            hi = x
    return 1-r+(1+x-s)/2


def edge(m):
    x, f = formal_edge()
    cubic = F(0) if m == "eq17" else -F(1, 8)
    quartic = F(1, 4) if m == "readme" else F(33, 128)
    require(f[2] == F(1, 8) and f[3] == cubic, f"cubic is {f[3]}, tested {cubic}")
    require(f[4] == quartic, f"quartic is {f[4]}, tested {quartic}")
    rows = [f"free model x* coefficients 1..3 = {', '.join(map(str,x[1:4]))}",
            f"  edge coefficients 2..5 = {', '.join(map(str,f[2:]))}",
            "  delta      edge (bisection)       scaled quartic   rel.error(1/4)/delta^3"]
    with localcontext() as ctx:
        ctx.prec = 80
        for string in (".2", ".1", ".05", ".02", ".005", ".001", ".000001"):
            t = D(string)
            val = numeric_edge(t)
            base = (t**2-t**3)/8
            q = (val-base)/t**4
            ratio = abs(val-base-t**4/4)/val/t**3
            rows.append(f"  {t:<9} {val:.14E}  {q:.10f}    {ratio:.8f}")
            if t >= D(".02"):
                require(abs(val-base)/val < D("2.5")*t*t and ratio < 5, "original test range")
            else:
                require(ratio > 5, "expected extended test failure")
            require(abs(q-D(33)/128) < t, "bisection/series mismatch")
    return "\n".join(rows)


TESTS = (isotropy, gauge, masks, mub, time_test, real, tangent, localization, kernels, edge)
MUTATIONS = {
    "phase-copy": isotropy,
    "input-phase": gauge, "sparse-phase": masks, "all-indices": mub,
    "arbitrary-J": time_test, "coarse-net": real, "half-tangent": tangent,
    "input-cut": localization, "transpose": kernels, "eq17": edge, "readme": edge,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned-dir", type=Path)
    parser.add_argument("--mutate", choices=tuple(MUTATIONS))
    args = parser.parse_args()
    if args.pinned_dir:
        check_pin(args.pinned_dir)
    if args.mutate:
        MUTATIONS[args.mutate](args.mutate)
        print("UNEXPECTED SURVIVAL", args.mutate)
        return 0
    for test in TESTS:
        print("PASS", test(None))
    for key, test in MUTATIONS.items():
        try:
            test(key)
        except Rejected as exc:
            print(f"EXPECTED FAIL {key}: {exc}")
        else:
            raise Rejected(f"undetected mutation {key}")
    print(f"PASS {len(TESTS)} independent checks, {len(MUTATIONS)} controls rejected.")
    print("These checks include counterexamples. A pass is not acceptance of the submission.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (Rejected, OSError) as exc:
        print("FAIL", exc)
        sys.exit(1)
