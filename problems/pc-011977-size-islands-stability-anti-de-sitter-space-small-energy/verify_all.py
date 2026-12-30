"""Exact finite certificates for proof.md. No numerical evolution or network."""
from fractions import Fraction as F
from math import comb


class Mismatch(Exception):
    pass


def check(value, expected, name):
    if value != expected:
        raise Mismatch(f"{name}: {value} != {expected}")


# Polynomials in z, low degree first. A density is z(1-z) times its stored part.
def poly(*a):
    a = list(map(F, a))
    while a and not a[-1]:
        a.pop()
    return tuple(a)


one = poly(1)
z = poly(0, 1)
y = poly(1, -1)


def scale(c, p):
    return poly(*(c * x for x in p))


def add(p, q):
    return poly(*(a + b for a, b in zip(p + (0,) * len(q), q + (0,) * len(p))))


def mul(*args):
    p = one
    for q in args:
        a = [F(0)] * (len(p) + len(q))
        for i, b in enumerate(p):
            for j, c in enumerate(q):
                a[i + j] += b * c
        p = poly(*a)
    return p


def derivative(p):
    return poly(*(i * p[i] for i in range(1, len(p))))


def eigen(n, defect=0):
    k = 2*n + 3
    a = [F(0)] * n + [F(1)]
    for j in range(n-1, -1, -1):
        a[j] = a[j+1] * F(-2*(j+1)*(2*j+3), k*k-(2*j+3)**2)
    u = poly(*a)
    v = scale(F(1, k), add(scale(3, u), scale(-2, mul(y, derivative(u)))))
    if defect:
        v = add(v, poly(defect))
    check(add(scale(3, v), scale(2, mul(z, derivative(v)))), scale(k, u), "eigenpair")
    check((u[-1], v[-1]), (1, 1), "monic")
    if n:
        check(u[-2] + v[-2], -n, "subleading")
    return u, v


def density(i, j, sign=1):
    u, v = eigen(i)
    a, b = eigen(j)
    return add(mul(y, u, a), scale(sign, mul(z, v, b)))


def moment(k):
    return F(comb(2*k, k), 4**k)


def integral(p):
    return sum((a*(moment(k+1)-moment(k+2)) for k, a in enumerate(p)), F(0))


def outer(p, power=2):
    # Integrate (t^power / 2) p(t) from 0 to z.
    return poly(*([0]*(power+1) + [a/(2*(j+power+1)) for j, a in enumerate(p)]))


def pairing(p, q, power=2):
    return integral(add(mul(outer(p, power), q), mul(outer(q, power), p)))


def detunings(power=2, multiplicity=1, wrong_harmonic=0):
    p, q = density(0, 0), density(0, 0, -1)
    pp, qq = pairing(p, p, power), pairing(q, q, power)
    check((pp, qq), (F(7, 768), F(1, 768)), "kernel")
    sigma = -3*(pp/2+qq/4)/integral(p)
    check(sigma, F(-15, 128), "ground frequency")
    report = []
    for n, norm, slope, gap in [
        (3, F(5, 262144), F(-419, 10080), F(-101, 4480)),
        (6, F(1, 234881024), F(-64613, 1647360), F(-263, 109824))
    ]:
        w, a, b = density(n, n), density(0, n), density(0, n, -1)
        check(integral(w), norm, "mode norm")
        j = -(pairing(p, w) + multiplicity*(pairing(a, a)+pairing(b, b)))/(2*norm)
        check(j, slope, "Hessian")
        m = (2*n+3)//3 + wrong_harmonic
        delta = (2*n+3)*j - m*sigma
        check(delta, gap, "detuning")
        check(delta != 0, True, "invertibility")
        report.append(f"m={m}  N={norm}  J={j}  detuning={delta}")
    return [f"B++={pp}  B--={qq}  sigma={sigma}"] + report


def selection(shift=3):
    # Affine polynomials in (i,j,k), stored as (constant,i,j,k).
    # f_D - g_D + 4*(u_sub[D+1]+v_sub[D+1]).
    constant = (16, 0, 0, 0)
    y_sub = (0, -1, -1, 0)
    uv_sub = (0, 0, 0, -1)
    high_sub = (-shift-1, -1, -1, -1)
    coeff = tuple(a-4*b-4*c+4*d for a, b, c, d in
                  zip(constant, y_sub, uv_sub, high_sub))
    check(coeff, (0,)*4, "universal selection")
    count = 0
    for i in range(5):
        for j in range(i+1):
            for k in range(5):
                d = i+j+k+shift
                # Direct kernel integral for one partition of +++-.
                check(pairing(density(i, j, -1), density(k, d)), 0, "top channel")
                count += 1
    return count


def multiplier(bad=0):
    # h_c'(z) = z^2(3-2z)/12. Test its cosine coefficient and
    # reconstruct the local homological solution mode by mode.
    p = poly(0, 0, 0, F(1, 12), F(-1, 24)+bad)
    check(derivative(p), scale(F(1, 12), mul(z, z, poly(3, -2))), "lapse derivative")
    cosine = [sum(2*p[k]*F(comb(2*k, k-r), 4**k) for k in range(r, len(p)))
              for r in range(1, len(p))]
    check(cosine[2], 0, "ray resonance")
    for r, f in enumerate(cosine, 1):
        l = 2*r
        a = 7*l*l*f/(l*l-36) if l != 6 else F(0)
        b = -6*a/l
        check((-6*a-l*b, 6*b+l*a), (0, 7*l*f), "local correction")
    return cosine


def matrices(sign=1):
    def mm(a, b):
        return tuple(sum(a[2*i+k]*b[2*k+j] for k in range(2))
                     for i in range(2) for j in range(2))
    def combine(a, b, s):
        return tuple(x+s*y for x, y in zip(a, b))
    s, j, d = (0, 1, 1, 0), (0, -1, 1, 0), (1, 0, 0, -sign)
    check(combine(mm(s, j), mm(j, s), -1), tuple(2*x for x in d), "matrix commutator")
    for x in (s, j):
        check(combine(mm(d, x), mm(x, d), 1), (0,)*4, "anticommutator")


def commutator(transport=4):
    # A key (f_order, tuple_of_V_orders, W_order) denotes a product of
    # formal spatial derivatives. P = d^2 - V acts on either component.
    def collect(*terms):
        total = {}
        for weight, expr in terms:
            for key, coeff in expr.items():
                total[key] = total.get(key, 0) + weight*coeff
        return {key: value for key, value in total.items() if value}

    def diff(expr):
        terms = []
        for (i, vs, k), coeff in expr.items():
            terms.append((coeff, {(i+1, vs, k): 1}))
            terms.append((coeff, {(i, vs, k+1): 1}))
            for pos in range(len(vs)):
                shifted = list(vs)
                shifted[pos] += 1
                terms.append((coeff, {(i, tuple(sorted(shifted)), k): 1}))
        return collect(*terms)

    def P(expr):
        potential = {(i, (0,)+vs, k): a for (i, vs, k), a in expr.items()}
        return collect((1, diff(diff(expr))), (-1, potential))

    # Subtract f P^2 W by discarding the undifferentiated-f terms.
    lhs = {key: a for key, a in P(P({(0, (), 0): 1})).items() if key[0]}
    f1_dPW = {(1, (), 3): 1, (1, (1,), 0): -1, (1, (0,), 1): -1}
    f2_PW = {(2, (), 2): 1, (2, (0,), 0): -1}
    lower = {(2, (), 2): 4, (3, (), 1): 4, (4, (), 0): 1, (1, (1,), 0): 2}
    check(lhs, collect((transport, f1_dPW), (2, f2_PW), (1, lower)), "fourth derivative")
    check(2*transport-1, 7, "energy coefficient")


def lifetime(forcing=7, time_powers=(2, 1)):
    # For y <= K e eta and 0 < e^2 <= eta <= 1, bound every monomial
    # of (22) by const * e^3 eta^2. Exponents of e and eta after
    # division are tested at eta=1 and eta=e^2 (monotone in eta).
    target_e, target_eta = (1+t for t in time_powers)
    powers = []
    for e_power, y_power in [(forcing, 0), (4, 1), (1, 2)]:
        a, b = e_power + y_power - target_e, y_power - target_eta
        check(min(a, a+2*b) >= 0, True, "bootstrap scaling")
        powers.append((a+2*b, a))
    return powers


def main():
    for n in range(15):
        u, v = eigen(n)
        for j in range(n+1):
            a, b = eigen(j)
            norm = integral(mul(y, u, a))
            check(norm, integral(mul(z, v, b)), "paired norms")
            check(norm > 0 if j == n else norm == 0, True, "orthogonality")
    print("PASS eigenpairs and two component Gram matrices through n=14")
    count = selection()
    print(f"PASS affine selection identity and {count} direct kernel partitions")
    for line in detunings():
        print("PASS", line)
    print("PASS oscillatory lapse cos(2rx), r=1..4:", " ".join(map(str, multiplier())))
    matrices()
    print("PASS local correction and matrix identities")
    commutator()
    print("PASS fourth derivative commutator and transport energy coefficient 7")
    print("PASS bootstrap exponent margins at eta=e^2 and eta=1:", lifetime())
    controls = [
        ("change velocity polynomial", lambda: eigen(3, 1), "eigenpair"),
        ("shift output index", lambda: selection(2), "universal selection"),
        ("change radial kernel power", lambda: detunings(power=1), "kernel"),
        ("drop Hessian cross terms", lambda: detunings(multiplicity=0), "Hessian"),
        ("shift temporal harmonic", lambda: detunings(wrong_harmonic=1), "detuning"),
        ("alter lapse coefficient", lambda: multiplier(F(1, 240)), "lapse derivative"),
        ("break anticommuting matrix", lambda: matrices(-1), "matrix commutator"),
        ("alter transport coefficient", lambda: commutator(3), "fourth derivative"),
        ("retain fifth order forcing", lambda: lifetime(5), "bootstrap scaling"),
    ]
    for name, change, label in controls:
        try:
            change()
        except Mismatch as e:
            if not str(e).startswith(label + ":"):
                raise
            print("REJECT", name, "at", label)
        else:
            raise Mismatch("mutation survived: " + name)
    print(f"PASS {len(controls)}/{len(controls)} negative controls rejected")
    print("All finite certificates passed. Analytic estimates are in proof.md.")


if __name__ == "__main__":
    main()
