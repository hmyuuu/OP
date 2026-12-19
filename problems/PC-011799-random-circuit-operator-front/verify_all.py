#!/usr/bin/env python3
"""Deterministic finite checks for PC-11799. Python >= 3.8, standard library only."""
import sys
from fractions import Fraction as Q
from itertools import permutations, product
from math import factorial, comb


def check(value, label):
    if not value:
        raise AssertionError(label)


def negative_control(test, label):
    try:
        test()
    except AssertionError:
        print("Negative control rejected:", label)
        return
    raise RuntimeError("Negative control unexpectedly passed: " + label)


# The Fourier expansion has half-integer frequencies. Store twice each
# frequency and an overall power of i. All other coefficients are rational.
def simplex_term(forms, length, degree):
    """Integral of a product of sines/cosines over x+y+z <= length."""
    nsin = sum(kind == "s" for kind, vec in forms)
    terms = {}
    for signs in product((-1, 1), repeat=len(forms)):
        k = tuple(sum(s * u[1][i] for s, u in zip(signs, forms)) for i in range(3))
        sign = 1
        for s, (kind, vec) in zip(signs, forms):
            if kind == "s":
                sign *= s
        terms[k] = terms.get(k, 0) + sign
    coeff = [0] * (degree + 1)
    for triple, weight in terms.items():
        # Coefficients of product_j (1-k_j z)^(-1).
        h = [1] + [0] * degree
        for k in triple:
            for j in range(1, degree + 1):
                h[j] += k * h[j-1]
        for j in range(nsin % 2, degree + 1, 2):
            coeff[j] += (1 if (j-nsin) % 4 == 0 else -1) * weight * h[j]
    return sum(Q(c, (2 ** (len(forms)+j)) * factorial(j+3)) * length**(j+3)
               for j, c in enumerate(coeff) if c)


def check_qubit_bound():
    # a=x+(y+z)/2, b=(y+z)/2, c=z/2
    w = (2, 2, 2)
    roots = [w, (2,0,0), (2,1,2), (2,1,0), (0,1,2), (0,1,0)]
    density = [("s", v) for v in roots]
    length, degree = Q(38,25), 68
    r, upper_sqrt = Q(1,20), Q(799,800)
    check(upper_sqrt**2 >= 1-r*r, "square root bound")
    # Machin's formula. Alternating-series partial sums.
    def atan_part(m, n):
        return sum(Q((-1)**j, (2*j+1)*m**(2*j+1)) for j in range(n))
    pi_min = 16*atan_part(5, 10)-4*atan_part(239, 3)
    pi_max = 16*atan_part(5, 11)-4*atan_part(239, 2)
    check(2*length < pi_min and pi_max < Q(355,113), "pi bounds")
    check(sum((-1)**j * length**(2*j) / factorial(2*j)
              for j in range(8)) > r, "cutoff exceeds cosine threshold")
    approx = (simplex_term(density, length, degree)
              - upper_sqrt * simplex_term(density+[("s", w)], length, degree)
              - r * simplex_term(density+[("c", w)], length, degree))
    err = ((1+upper_sqrt+r)*length**3/6
           * (7*length)**(degree+1) / factorial(degree+1))
    check(err < Q(1,10**24), "Taylor remainder")
    gain = 24*(approx-err)/pi_max
    print("Certified lower bound on 1 - F(1/20) (rounded down to 1e-10):",
          f"0.{int(gain*10**10):010d}")
    cap = Q(998426,10**6)
    def cap_test(candidate):
        check(1-gain < candidate, "F upper certificate")
    cap_test(cap)
    negative_control(lambda: cap_test(Q(9984,10**4)), "overstated qubit integral gain")
    # mu/lambda < n/d iff cap^(n+d) < r^(d-n).
    n, d = 19979, 20000
    check(r < cap < 1 and cap**(n+d) < r**(d-n), "velocity exponent")
    print("F(1/20) < 998426/1000000, speed bound < 19979/20000 = 0.99895")


def check_strings(q, steps):
    # Occupancy version of the annealed string chain, starting at site zero.
    D = q*q
    p, rho = Q(D, D+1), Q(D-1, D)
    law = {frozenset([0]): Q(1)}
    for t in range(1, steps+1):
        new = {}
        for occ, mass in law.items():
            lefts = sorted({i-(i-(t-1))%2 for i in occ})
            for choices in product((1,2,3), repeat=len(lefts)):
                out, prob = set(), mass
                for i, choice in zip(lefts, choices):
                    if choice & 1:
                        out.add(i)
                    if choice & 2:
                        out.add(i+1)
                    prob *= (D-1 if choice == 3 else 1)*Q(1, D+1)
                key = frozenset(out)
                new[key] = new.get(key, Q(0))+prob
        law = new
        check(sum(law.values()) == 1, "total string probability")
        edges, centers = {}, {}
        for occ, prob in law.items():
            pair = min(occ), max(occ)
            edges[pair] = edges.get(pair, Q(0))+prob
            c2 = 2*(max(occ)-(max(occ)-t)%2)+1
            centers[c2] = centers.get(c2, Q(0))+prob
        for (l, u), prob in edges.items():
            for bits in product((0,1), repeat=max(0,u-l-1)):
                occ = frozenset({l,u} | {l+1+j for j,b in enumerate(bits) if b})
                check(law.get(occ, Q(0)) == prob * rho**sum(bits)
                      * (1-rho)**(len(bits)-sum(bits)), "conditional interior law")
        check(centers == {1+2*(2*k-t): comb(t,k)*p**k*(1-p)**(t-k)
                          for k in range(t+1)}, "walk parity and bias")
    print(f"q={q}, depths 1..{steps}: endpoint walk and interior Bernoulli law verified")


def multiply(a, b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def filter_matrix(q, projector):
    # Off-diagonal component P Z (I-P)+(I-P) Z P of the second filter.
    identity = [[int(i == j) for j in range(q)] for i in range(q)]
    z = [[(2*int(i==0)-Q(2,q))*identity[i][j] for j in range(q)] for i in range(q)]
    other = [[identity[i][j]-projector[i][j] for j in range(q)] for i in range(q)]
    check(multiply(projector, projector) == projector, "projection")
    m = multiply(multiply(projector,z),other)
    return [[m[i][j]+m[j][i] for j in range(q)] for i in range(q)]


def check_filters():
    for q in range(3, 11):
        p = [[Q(int(i<2 and j<2),2) for j in range(q)] for i in range(q)]
        m = filter_matrix(q,p)
        check([sum(x*x for x in row) for row in m] == [1,1]+[0]*(q-2),
              "deficient two-level row law")
    # Real rotation on |01>,|10> by pi/4. On that subspace use sqrt(2) times
    # the rotation, then divide its conjugation by two.
    rotation = [[1,-1],[1,1]]
    z = [[1,0],[0,-1]]
    block = multiply(multiply(rotation,z),list(zip(*rotation)))
    conjugate = [[int(i == j == 0)-int(i == j == 3) for j in range(4)] for i in range(4)]
    for i,j in product(range(2), repeat=2):
        conjugate[i+1][j+1] = Q(block[i][j],2)
    def row_test(a):
        filtered = [[v if i%2 != j%2 else 0 for j,v in enumerate(row)]
                    for i,row in enumerate(a)]
        check([sum(v*v for v in row) for row in filtered] == [0,1,1,0],
              "qubit filter row law")
    row_test(conjugate)
    negative_control(lambda: row_test([[int(i==j) for i in range(4)] for j in range(4)]),
                     "missing qubit mixing rotation")
    print("Block witness row supports verified for q=2..10")


def buffer_rank(q, start, depth):
    """Rank of iterated commutators, retaining shorter words via the identity."""
    rows = {}

    def insert(v):
        v = list(map(Q, v))
        check(sum(v[i*q+i] for i in range(q)) == 0, "traceless orbit")
        for i, entry in enumerate(v):
            if not entry:
                continue
            if i not in rows:
                rows[i] = [x/entry for x in v]
                return
            v[:] = [x-entry*y for x, y in zip(v, rows[i])]

    insert(start)
    for _ in range(depth):
        old = list(rows.values())
        for v in old:
            for a, b in product(range(q), repeat=2):
                # [E_ab, v]. These span the same actions as traceless generators.
                out = [0] * (q*q)
                for i in range(q):
                    out[a*q+i] += v[b*q+i]
                    out[i*q+b] -= v[i*q+a]
                if any(out):
                    insert(out)
        if len(old) == len(rows) or len(rows) == q*q-1:
            break
    return len(rows)


def check_buffers():
    for q in range(2, 7):
        d = q*q-1
        # A row of the first filter reads v_01 = Tr(E_10 v).
        # Trace duality changes the commutator by a sign on the left.
        left = [int(i == 1 and j == 0) for i,j in product(range(q), repeat=2)]
        # Right factor is Z rescaled by q/2.
        right = [q*int(i == j == 0)-int(i == j) for i,j in product(range(q), repeat=2)]
        check(buffer_rank(q, left, d) == d, "left buffer failed")
        check(buffer_rank(q, right, d) == d, "right buffer failed")
    print("Exact left and right buffer ranks q^2-1 verified for q=2..6")


def check_twirl():
    # In a matrix-unit orthonormal basis sqrt(q) E_ij the complete
    # sandwich sum is q Tr(X) I. Subtract the identity direction.
    for q in range(2, 8):
        for a,b in product(range(q), repeat=2):
            x = [[int(i==a and j==b)-Q(int(a==b and i==j),q)
                  for j in range(q)] for i in range(q)]
            out = [[0 for _ in range(q)] for _ in range(q)]
            for i,j in product(range(q), repeat=2):
                out[i][i] += q*x[j][j]
            check(all((out[i][j]-x[i][j]) == -x[i][j]
                      for i,j in product(range(q), repeat=2)), "twirl on traceless space")
    print("Local traceless sandwich factor -1/(q^2-1) verified for q=2..7")

    # Exhaust one qubit of (13) using the 24 proper signed permutations
    # of the three axes. Their first and second moments equal the Haar ones.
    rotations = []
    for perm in permutations((1,2,3)):
        inversions = sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])
        for a,b in product((-1,1), repeat=2):
            rotations.append(((0,)+perm, (1,a,b,(-1)**inversions*a*b)))
    check(len(rotations) == 24, "axis rotation count")
    for i,j,k,l in product(range(1,4), repeat=4):
        total = sum(s[i]*s[k] for p,s in rotations if p[i]==j and p[k]==l)
        check(total == 8*int(i==k and j==l), "rotation second moment")

    def pauli_trace_phase(word):
        # 0=I, 1=X, 2=Z, 3=Y=iXZ. None denotes a zero trace.
        x = z = phase = 0
        for index in word:
            phase += int(index == 3) + 2*z*(index & 1)
            x ^= index & 1
            z ^= index >> 1
        return None if x or z else phase % 4

    for i,j,k,l in product(range(4), repeat=4):
        count = [0]*4
        for perm, signs in rotations:
            phase = pauli_trace_phase((i,perm[j],k,perm[l]))
            if phase is not None:
                count[phase] += signs[j]*signs[l]
        target = (24 if i*j == 0 else -8) if i == k and j == l else 0
        check((count[0]-count[2], count[1]-count[3]) == (target,0), "twirl (13)")
    print("Equation (13) verified for all 256 one-qubit label tuples")


def main():
    if sys.flags.optimize:
        raise SystemExit("Run without -O or -OO.")
    check_qubit_bound()
    for q in (2,3,5):
        check_strings(q,6)
    check_twirl()
    check_filters()
    check_buffers()
    print("All finite checks passed. The general proofs are analytic.")


if __name__ == "__main__":
    main()
