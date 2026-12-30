"""Exact checks for the conditional spectral test in proof.md. Python standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt, prod

K = 4096
DEN = 10**38
A = {-1: F(1, 2), 1: F(1, 2)}
B = {-2: F(1, 8), 0: F(3, 4), 2: F(1, 8)}
HALF = F(1, 2)


class Failed(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Failed(label)


def mix(a, b, t):
    return {x: (1-t)*a.get(x, 0)+t*b.get(x, 0) for x in a.keys() | b.keys()}


def moment(a, p):
    return sum(w*x**p for x, w in a.items())


def differences(a, b):
    out = Counter()
    for x, wx in a.items():
        for y, wy in b.items():
            out[x-y] += wx*wy
    return out


def charge_list(a, n):
    out = []
    for x, w in sorted(a.items(), reverse=True):
        check((n*w).denominator == 1 and w >= 0, "integral multiplicities")
        out.extend([n*x]*int(n*w))
    check(len(out) == n and all(x % 2 == 0 for x in out), "even charge lattice")
    check(out == [-x for x in reversed(out)], "paired charges")
    return out


def canonical(mutation):
    # A finite positive integration rule with complex Fourier coefficients.
    # Products of conjugate pairs for a profile have no complex phase.
    def weight(profile, j):
        q = charge_list(profile, 16)
        counts = Counter(q)
        check(counts[0] % 2 == 0, "zero pairing")
        value = (j+2)**counts[0]
        for p in (16, 32):
            a, b = j+1+p//16, 2*j-p//16
            value *= (a*a+b*b)**counts[p]
        return value
    rows = []
    for j in range(4):
        u, v, w = [weight(d, j) for d in (A, mix(A, B, HALF), B)]
        if mutation == "unpaired weight" and j == 2:
            v += 1
        check(v*v == u*w, "pointwise affinity")
        rows.append((u, v, w))
    m = (3, 1, 4, 2)
    x, y, z = [sum(mu*row[i] for mu, row in zip(m, rows)) for i in range(3)]
    gram = sum(m[i]*m[j]*(rows[i][0]*rows[j][2]+rows[i][2]*rows[j][0]
                          -2*rows[i][1]*rows[j][1])
               for i in range(4) for j in range(i))
    check(gram == x*z-y*y > 0, "strict Gram example")


# A word in H (chemical potential), X (pion), D (pion time derivative).
# Use exp(iX) through second order. Divide the covariant velocity by i,
# tracking real and imaginary parts separately as rational coefficients.
def trace_hessian(mutation):
    sign = -1 if mutation == "wrong rotating frame" else 1
    velocity = [(1+sign, 0, 'H'), (1, 0, 'D'),
                (0, 1, 'HX'), (0, sign, 'XH'),
                (0, HALF, 'DX'), (0, HALF, 'XD'),
                (-HALF, 0, 'HXX'), (-sign*HALF, 0, 'XXH')]
    def cyclic(w):
        return min(w[i:]+w[:i] for i in range(len(w)))
    re, im = Counter(), Counter()
    for (a, b, u), (c, d, v) in product(velocity, repeat=2):
        word = u[::-1]+v
        if len(word)-word.count('H') <= 2:
            w = cyclic(word)
            re[w] += a*c+b*d
            im[w] += a*d-b*c
    expected = {'HH': 4, 'DH': 4, 'DD': 1, 'HHXX': -2, 'HXHX': 2}
    check({w: a for w, a in re.items() if a} == expected and not any(im.values()),
          "cyclic Hessian")
    factor = 2 if mutation == "double root mass" else 1
    for i, j in product(range(-3, 4), repeat=2):
        check(re['HHXX']*(i*i+j*j)+2*re['HXHX']*i*j == -2*factor*(i-j)**2,
              "root Hessian")
    # Coefficients of det in omega^2 for radial and parallel modes.
    for k in range(1, 9):
        p2 = k*k-1
        a, b = (k-1)**2, (k+1)**2
        check((p2**2, -2*p2-4, 1) == (a*b, -a-b, 1), "radial determinant")


def rotor(mutation):
    for n in (16, 32, 48):
        for a in (A, B, mix(A, B, HALF)):
            q = charge_list(a, n)
            lam = [F(x, 2) for x in q]
            rho = [F(n-1-2*i, 2) for i in range(n)]
            norm2 = sum(x*x for x in q)
            check(norm2 == n**3, "charge norm")
            c2 = sum(x*(x+2*y) for x, y in zip(lam, rho))
            roots = sum(x-y for i, x in enumerate(q) for y in q[i+1:])
            check(2*(c2-F(norm2, 4)) == roots, "Weyl shift")
            for s in (F(1, 2), F(1), F(2)):
                b2 = 1/(4*n*s*s)
                h = [s*x/n for x in q]
                r2V = n*n*s
                check(4*b2*sum(x*x for x in h) == 1, "radial stationarity")
                check([4*b2*r2V*x for x in h] == q, "charge matching")
                factor = HALF if mutation == "half rotor" else 1
                check((c2-norm2*F(1, 4))/b2/(2*r2V) ==
                      factor*sum(x-y for i, x in enumerate(h) for y in h[i+1:]),
                      "rotor versus k=1")
                # Exact finite-n trace of the squared frequency shifts.
                tot = n-2+sum(((x-y)**2-1)**2 for i, x in enumerate(h)
                              for j, y in enumerate(h) if i != j)
                rhs = n*n*(1-4*s*s+2*s**4*(moment(a, 4)+3))-2
                check(tot == rhs, "finite-rank mode count")


def quartic(mutation):
    for n, s, length in product((16, 32), (HALF, F(2)), (1, 5)):
        for p in (A, B, mix(A, B, HALF)):
            q = [length*x for x in charge_list(p, n)]
            pair_dist = sum(w*abs(x) for x, w in differences(p, p).items())
            cas = sum(F(x*x, 4)+F((n-1-2*i)*x, 2) for i, x in enumerate(q))
            b2 = 1/(4*n*s*s)
            dim = n*n
            shift = F(dim-1, 2)
            # Direct differentiation of a^(-shift) times a radial test function.
            barrier = shift*(dim-1)-shift*(shift+1)
            if mutation == "omit radial barrier":
                barrier = 0
            scaled = (barrier+cas/b2)/n**4
            target = F((dim-1)*(dim-3), 4*n**4)+s*s*(length**2+length*pair_dist)
            check(scaled == target, "homogeneous potential")
    # Choose B by the stationary equation and verify the global minimum
    # identity f(y)-f(z)=(y-z)^2 [1/(2y)+lambda/V*(y+2z)/y].
    for z, g, y in product((HALF, F(2), F(7, 3)), (F(0), F(2, 5)), (F(1), F(5))):
        b = z*z+4*g*z**3
        def f(x):
            return b/(2*x)+x/2+g*x*x
        check(f(y)-f(z) == (y-z)**2*(HALF+g*(y+2*z))/y >= 0,
              "quartic minimum")


def kernel_data(mutation):
    eta = mix(A, B, F(0))
    for x, w in B.items():
        eta[x] -= w
    check([moment(eta, p) for p in range(4)] == [0]*4, "moment nulls")
    c = differences(eta, eta)
    if mutation == "drop diagonal":
        c[0] = 0
    check([moment(c, p) for p in range(9)] == [0]*8+[630], "eighth difference")
    check(all(64*c[j] == (-1)**(4+j)*comb(8, 4+j) for j in range(-4, 5)),
          "stencil coefficients")
    folded = [int(64*(c[j] if j == 0 else c[j]+c[-j])) for j in range(5)]
    check(folded == [70, -112, 56, -16, 2], "folded stencil")
    check(-sum(j*w for j, w in enumerate(folded))*F(1, 512) == F(5, 64),
          "zero harmonic bound")
    m8 = sum(abs(w)*j**8 for j, w in c.items())
    check(m8 == 3914, "absolute moment")
    return folded, m8


def locals_and_logs(mutation):
    # sqrt(1+x) coefficients by squaring, also used in the remainder bound.
    taylor = [F(1)]
    for i in range(1, 5):
        taylor.append((int(i == 1)-sum(taylor[j]*taylor[i-j] for j in range(1, i)))*HALF)
    check(taylor == [1, HALF, -F(1, 8), F(1, 16), -F(5, 128)], "Taylor recurrence")
    scale = 1 if mutation == "linear matching scale" else HALF
    logfactor = HALF*taylor[2]*scale
    check(logfactor == -F(1, 32), "log normalization")
    for s in (F(1, 2), F(1), F(2), F(3, 7)):
        for t in (F(0), F(1, 5), HALF, F(2, 3), F(1)):
            a = mix(A, B, t)
            check([moment(a, p) for p in range(5)] == [1, 0, 1, 0, 1+3*t],
                  "profile moments")
            raw = sum(w*((s*d)**2-1)**2 for d, w in differences(a, a).items())
            sq = HALF+8*(s*s-F(1, 4))**2+2*s**4*(moment(a, 4)-1)
            check(raw == sq >= HALF, "log bound identity")
            if s == HALF and t == HALF:
                check(logfactor*raw == -F(11, 512), "midpoint log")
            def basis(u):
                m2, m4 = moment(u, 2), moment(u, 4)
                return [F(1), m2, m2*m2, m4]
            for r, x, y in zip(basis(a), basis(A), basis(B)):
                check(r == (1-t)*x+t*y, "local cancellation")
            # Check the whole bilinear kernel identity coefficient by coefficient.
            aa, bb, mm = (differences(p, p) for p in (A, B, a))
            cc = differences({x: A.get(x, 0)-B.get(x, 0) for x in a.keys()},
                             {x: A.get(x, 0)-B.get(x, 0) for x in a.keys()})
            for j in range(-4, 5):
                check(mm[j]-(1-t)*aa[j]-t*bb[j] == -t*(1-t)*cc[j],
                      "mixture identity")
    return abs(taylor[4])


def interval(s, folded, m8, coeff, mutation):
    # Endpoints stored as integers in units 1/(512*DEN).
    lo = hi = 0
    check(DEN % s.denominator == 0, "exact scaled radicands")
    sd = DEN*s.numerator//s.denominator
    for k in range(1, K+1):
        a = DEN*DEN*(k*k-1)
        low = high = 0
        for j, w in enumerate(folded):
            x = a+(sd*j)**2
            r = isqrt(x)
            check(r*r <= x < (r+1)**2, "root bracket")
            u = r+int(r*r < x)
            low += min(-w*r, -w*u)
            high += max(-w*r, -w*u)
        check(low > 0, "positive shell lower endpoint")
        lo += k*k*low
        hi += k*k*high
    # Tail majorant from Taylor's theorem and integral comparison.
    if mutation == "undersized remainder":
        coeff /= 2
    derivative = abs(prod(HALF-i for i in range(4)))/24
    check(coeff >= derivative, "Taylor tail certificate")
    tail = coeff*m8*F(1, 8)*s**8*F(4, 3)**4/(4*K**4)
    divisor = (256 if mutation == "twice gap" else 512)*DEN
    return F(lo, divisor), F(hi, divisor)+tail


def suite(mutation=None):
    canonical(mutation)
    trace_hessian(mutation)
    rotor(mutation)
    quartic(mutation)
    folded, m8 = kernel_data(mutation)
    coeff = locals_and_logs(mutation)
    results = []
    for s, d in [(HALF, "039406535967"), (F(1), "094090102180"), (F(2), "5104318979")]:
        lo, hi = interval(s, folded, m8, coeff, mutation)
        den = 10**len(d)
        check(F(5, 64)*s < lo <= hi, "strict rotor improvement")
        check(F(int(d), den) < lo and hi < F(int(d)+1, den), "benchmark interval")
        results.append((s, d))
    return results


def main():
    results = suite()
    print("PC-14061 | exact checks of the conditional chiral-cone calculation")
    print("PASS paired weights and Gram identity on a finite quadrature")
    print("PASS cyclic Hessian, roots, radial pair, rotor and finite-rank trace")
    print("PASS homogeneous quantum potential and quartic minimum identities")
    print("PASS mixture, local cancellation, log bound, stencil and Taylor identities")
    print("PASS G(s) > 5s/64 in benchmark enclosures, K = 4096 plus bounded tail")
    for s, d in results:
        print("  0."+d+" < G("+str(s)+") < 0."+str(int(d)+1).zfill(len(d)))
    controls = [
        ("unpaired weight", "pointwise affinity"),
        ("wrong rotating frame", "cyclic Hessian"),
        ("double root mass", "root Hessian"),
        ("half rotor", "rotor versus k=1"),
        ("omit radial barrier", "homogeneous potential"),
        ("drop diagonal", "eighth difference"),
        ("linear matching scale", "log normalization"),
        ("undersized remainder", "Taylor tail certificate"),
        ("twice gap", "benchmark interval"),
    ]
    for mutation, expected in controls:
        try:
            suite(mutation)
        except Failed as exc:
            check(str(exc) == expected, "unexpected failure for "+mutation)
            print("REJECT "+mutation+" ("+expected+")")
        else:
            raise Failed("mutation survived: "+mutation)
    print("PASS all "+str(len(controls))+" negative controls rejected as expected")
    print("Scope: algebra and enclosures only. No QCD spectrum or modulus inferred.")


if __name__ == "__main__":
    main()
