#!/usr/bin/env python3
"""Exact checks for single-mode phase and transmissivity QFIs at eta=9/10.

Run with Python 3 (standard library). --negative-control must exit 1.
Only small real probes are passed to the SLD solver. The 4096-photon
example uses integer bounds, never a large density matrix. See sources.md
for the proof of the bounds. No optimization or asymptotic inference.
"""
import sys
from fractions import Fraction as Q
from math import comb, factorial

ETA = Q(9, 10)


def require(condition, reason):
    if not condition:
        raise AssertionError(reason)


def solve(rows):
    """Exact Gaussian elimination of an augmented full-rank rational system."""
    n = len(rows)
    for i in range(n):
        pivot = next(j for j in range(i, n) if rows[j][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        a = rows[i][i]
        rows[i] = [x / a for x in rows[i]]
        for j in range(n):
            b = rows[j][i]
            if j != i and b:
                rows[j] = [x - b*y for x, y in zip(rows[j], rows[i])]
    return [row[-1] for row in rows]


def qfis(a):
    """Input amplitudes proportional to real a[n]/sqrt(n!), a[-1] != 0.

    At phase zero rho = D R D with D[j]^2 = t[j]. The phase derivative
    and its SLD have a common i removed. X below gives the SLD as D X D
    (times i for phase). Full rank follows from the nonzero top amplitude
    and eta strictly between 0 and 1.
    """
    require(a and a[-1] and len(a) <= 8, "small probe with occupied top level required")
    e = ETA
    m = len(a)
    u = range(m)
    z = sum(Q(x*x, factorial(j)) for j, x in enumerate(a))
    t = [e**j / factorial(j) for j in u]
    R = [[sum(a[i+l]*a[j+l]*(1-e)**l / factorial(l)
              for l in range(m-max(i, j))) / z for j in u] for i in u]
    require(sum(t[i]*R[i][i] for i in u) == 1, "trace")
    # The shifted R is the negative derivative of the lost-photon weights.
    phase = [[(i-j)*R[i][j] for j in u] for i in u]
    loss = [[(i+j)*R[i][j]/(2*e) -
             (R[i+1][j+1] if max(i, j)+1 < m else 0) for j in u] for i in u]

    def fisher(B, sign):
        require(sum(t[i]*B[i][i] for i in u) == 0, "derivative trace")
        # R T X + X T R = 2 B, T = D^2
        rows = []
        for i in u:
            for j in u:
                row = [Q(0)]*(m*m)
                for k in u:
                    row[k*m+j] += R[i][k]*t[k]
                    row[i*m+k] += t[k]*R[k][j]
                rows.append(row + [2*B[i][j]])
        v = solve(rows)
        X = [v[j*m:(j+1)*m] for j in u]
        for i in u:
            for j in u:
                require(X[i][j] == sign*X[j][i], "SLD symmetry")
                residual = sum((R[i][k]*X[k][j]+X[i][k]*R[k][j])*t[k]
                               for k in u) - 2*B[i][j]
                require(residual == 0, "SLD residual")
        # Hilbert-Schmidt inner product. The two phase factors cancel.
        return sum(t[i]*t[j]*X[i][j]*B[i][j] for i in u for j in u)

    return fisher(phase, -1), fisher(loss, 1)


def normalized(pair, n):
    return pair[0]/(36*n), pair[1]*Q(9, 100*n)


def small_tests():
    for n in (0, 1, 2, 5):
        got = qfis([0]*n+[1])
        require(got == (0, n/(ETA*(1-ETA))), "Fock state")
    print("PASS vacuum and Fock n=1,2,5: F_phi=0, F_eta=100n/9")
    for a, b in ((1, 1), (2, -1), (3, 4)):
        p = Q(b*b, a*a+b*b)
        expected = (4*ETA*p*(1-p), p*(1-p)/ETA + p*p/(ETA*(1-ETA)))
        require(qfis([a, b]) == expected, "vacuum plus one photon")
    print("PASS three qubit probes, including equal amplitudes: F_phi=9/10, F_eta=55/18")
    for m in range(1, 7):
        # For support {0,m}, only one two-by-two block carries phase.
        p = Q(4, 4+factorial(m))
        block = 1-p+p*((1-ETA)**m+ETA**m)
        expected = 4*m*m*p*(1-p)*ETA**m/block
        require(qfis([1]+[0]*(m-1)+[2])[0] == expected, "two-number phase block")
    print("PASS closed-form phase QFI on supports {0,m}, m=1,...,6")
    for coeffs in ([1, -2, 3], [2, 0, 1, 3], [0, 1, 0, -2, 0, 6]):
        n = len(coeffs)-1
        w = [Q(x*x, factorial(j)) for j, x in enumerate(coeffs)]
        mu = sum(j*p for j, p in enumerate(w))/sum(w)
        var = sum((j-mu)**2*p for j, p in enumerate(w))/sum(w)
        x, y = normalized(qfis(coeffs), n)
        require(0 < x <= (mu/n)*var/(var+9*mu), "phase bound")
        require(0 < y <= mu/n, "transmissivity bound")
        print("PASS a={}  phase ratio={}  transmission ratio={}".format(coeffs, x, y))


def floor_decimal(x, places=9):
    scale = 10**places
    n = (x.numerator*scale)//x.denominator
    return "{}.{}".format(n//scale, str(n % scale).zfill(places))


def comb_certificate():
    """Uniform five-tooth state. All binomial masses use denominator 10^N."""
    N, d = 4096, 256
    ns = list(range(3072, N+1, d))
    W, K = N-ns[0], len(ns)
    first = 230
    band = range(first, first+d)
    require(band[-1] <= ns[0] and len(band) == d, "one loss per residue")
    D = 10**N
    total = K*D
    rows = []
    missed = total
    for n in ns:
        # Probability numerator for losing l photons from |n>.
        mass = 9**n * 10**(N-n)
        row = []
        for l in range(n+1):
            row.append(mass)
            # Count decoding succeeds if |r - 0.9n| < 0.45d, r = n-l.
            if 2*abs(n-10*l) < 9*d:
                missed -= mass
            if l < n:
                mass, rem = divmod(mass*(n-l), 9*(l+1))
                require(rem == 0, "binomial recurrence")
        require(sum(row) == D, "mass normalization")
        require(row[first] == comb(n, first)*9**(n-first)*10**(N-n), "binomial check")
        rows.append(row[first:first+d])

    tail = total
    variance_units = 0
    for col in zip(*rows):
        s0, s1, s2 = [sum(p*(n-N)**j for n, p in zip(ns, col)) for j in range(3)]
        tail -= s0
        # Weighted conditional variance, rounded down by < 1 numerator unit.
        variance_units += (s0*s2-s1*s1)//s0
    require(0 <= tail <= total and 0 <= missed <= total, "tail masses")
    phase = Q(4*variance_units - 3*W*W*tail, 36*N*total)
    transmission = Q(sum(ns), K*N) - Q(9*W*W*missed, N*total)
    score = (phase+transmission)/2
    require(Q(6304, 10000) < phase <= 1, "phase certificate")
    require(Q(8749, 10000) < transmission <= 1, "transmission certificate")
    require(Q(3, 4) < score <= 1, "joint certificate")
    print("PASS equal superposition n={} at eta=9/10".format(ns))
    print("Certified lower bounds rounded down to 9 decimals")
    print("F_phi/(36N) >= {}, 9 F_eta/(100N) >= {}, score >= {}".format(
        *map(floor_decimal, (phase, transmission, score))))


def negative_control():
    # Attaching the lost-photon count lets one reconstruct the input
    # number from (remaining, lost). For the equal 0/1 probe this gives
    # classical information E[n]/(eta*(1-eta)), inaccessible in the model.
    flagged = Q(1, 2)/(ETA*(1-ETA))
    actual = qfis([1, 1])[1]
    require(flagged == actual,
            "lost-photon flag gives {}, actual single-mode F_eta is {}".format(flagged, actual))


def main():
    if sys.argv[1:] == ["--negative-control"]:
        try:
            negative_control()
        except AssertionError as exc:
            print("FAIL:", exc)
            return 1
        return 0
    if sys.argv[1:]:
        raise SystemExit("usage: python3 verify_proposal.py [--negative-control]")
    small_tests()
    comb_certificate()
    try:
        negative_control()
    except AssertionError as exc:
        require(str(exc) == "lost-photon flag gives 50/9, actual single-mode F_eta is 55/18",
                "unexpected control failure")
        print("PASS negative control rejected:", exc)
    else:
        raise AssertionError("negative control was accepted")
    print("Finite checks only. The asymptotic question remains undecided by this script.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
