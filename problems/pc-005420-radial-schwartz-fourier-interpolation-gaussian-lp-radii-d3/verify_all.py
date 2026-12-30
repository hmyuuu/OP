#!/usr/bin/env python3
"""Exact finite checks for PC-5420. No files, network, or subprocesses."""
from fractions import Fraction as F
from math import factorial


class CheckFailure(Exception):
    pass


def require(condition, label):
    if not condition:
        raise CheckFailure(label)


# Group elements are integral matrices modulo their common sign.
ONE = (1, 0, 0, 1)
S = (0, 1, -1, 0)
T = (1, 1, 0, 1)
TI = (1, -1, 0, 1)


def product(x, y):
    a, b, c, d = x
    e, f, g, h = y
    z = (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h)
    return z if next(t for t in z if t) > 0 else tuple(-t for t in z)


# Z[u,u^-1][PSL2(Z)]. A term (p,g) in an affine offset represents
# u**p times the formal probe transformed by g. Matrix entries use g=1.
class Ring(dict):
    def __add__(self, other):
        ans = Ring(self)
        for key, value in other.items():
            ans[key] = ans.get(key, 0) + value
            if not ans[key]:
                del ans[key]
        return ans

    def __mul__(self, other):
        ans = Ring()
        for (a, g), v in self.items():
            for (b, h), w in other.items():
                key = (a + b, product(g, h))
                ans[key] = ans.get(key, 0) + v*w
                if not ans[key]:
                    del ans[key]
        return ans


def term(c=1, p=0, g=ONE):
    return Ring({(p, g): c}) if c else Ring()


Z, U = term(0), term()
ID = [[term(int(i == j)) for j in range(3)] for i in range(3)]


def mul(a, b):
    return [[sum((x*y for x, y in zip(row, col)), Z)
             for col in zip(*b)] for row in a]


def compose(left, right):
    # V|g = A V+a, V|h = B V+b, hence V|gh = A B V + A b + a|h.
    g, A, a = left
    h, B, b = right
    Ab = mul(A, [[x] for x in b])
    return (product(g, h), mul(A, B),
            [y[0]+x*term(g=h) for x, y in zip(a, Ab)])


def det(a):
    x, y, z = a
    return sum((x[i]*y[(i+1) % 3]*z[(i+2) % 3] +
                term(-1)*x[i]*y[(i+2) % 3]*z[(i+1) % 3]
                for i in range(3)), Z)


def affine(mutation=""):
    require(product(product(T, S), T) == product(product(S, TI), S),
            "modular word")
    for eps in (1, -1):
        G = term(g=S) + term(eps if mutation == "G" else -eps)
        Q = term((1 if mutation == "Q" else 2)*eps, -1)*G
        Q = Q + G*term(g=product(S, TI) if mutation == "order"
                       else product(TI, S))
        A = [[term(eps), Z, Z], [Z, Z, U], [Z, U, Z]]
        B = [[Z, U, Z],
             [term(1 if mutation == "jet" else -1, 2), term(2, 1), Z],
             [term(2, -1), Z, term(-eps, -1 if mutation == "phase" else -2)]]
        s = (S, A, [G, Z, Z])
        t = (T, B, [Z, Z, Q])
        square = compose(s, s)
        st = compose(s, t)
        cube = compose(compose(st, st), st)
        require(square == (ONE, ID, [Z, Z, Z]), "affine square")
        require(cube[0] == ONE and cube[1] == ID, "linear cube")
        require(cube[2] == [Z, Z, Z], "affine cube")
        require(det(A) == det(B) == term(-eps), "determinants")
        require(sum((st[1][i][i] for i in range(3)), Z) == Z,
                "elliptic trace")
        # Two independent top germs (A, linear coefficient) under translation.
        # Remove a common 2*pi*i in the second jet coordinate.
        J = [[U, Z], [term(1, 1), term(1, 1)]]
        require(mul([row[:2] for row in B[:2]], J) ==
                [[term(1, 1), term(1, 1)], [term(1, 2), term(2, 2)]],
                "jet transport")
    # Dimension-40 defect identity expanded as terms in Theta|g.
    # Theta|S = Theta, so fold each left S-coset to a single key.
    defect = term(g=T)+term(-1)
    raw = defect*(U+term(g=product(S, T))+term(g=product(TI, S)))
    folded = {}
    for (_, g), c in raw.items():
        key = min(g, product(S, g))
        folded[key] = folded.get(key, 0)+c
    require(not any(folded.values()), "defect word")


def frac(x):
    return x - (x // 1)


def parameters(mutation=""):
    count = 0
    # Increasing d by 16 increases k by 8 and b by 1 on either family.
    # The origin exception uses a separate base check.
    for d in range(1, 49):
        k = F(d, 2)
        star = (k+4)/8
        require(frac(2*star) == frac(k/4), "phase at one")
        require((frac(star) == 0) == (d % 16 == 8), "model residue")
        require((frac(k/4) == 0) == (d % 8 == 0), "vacuum residue")
        if d in (8, 24, 40):
            require(star == {8: 1, 24: 2, 40: 3}[d], "reference shifts")
        for eps in (1, -1):
            delta = F(1, 2) if eps == 1 else F(0)
            elliptic = 1-delta
            total = 1 + int(k/4 + delta)
            bint, hint = divmod(total, 2)
            require(divmod(1+int((k+8)/4+delta), 2) == (bint+1, hint),
                    "integer shift recurrence")
            require(((k+8)+4)/8 == star+1, "model shift recurrence")
            if d % 8 == 0:
                require((bint, hint) == ((d+15)//16, int(d % 16 == 0)),
                        "integer LP reference")
            for b, h in ((star, 0), (F(bint), hint)):
                if mutation == "flag" and h == 1:
                    h = 0
                nu = frac(k/4-2*b+delta)
                # Phase of -eps/(theta*u^2), u=theta*e(b).
                require(nu == frac(delta+k/12-2*(b-k/12)), "third phase")
                cusp = 2*b+h+nu
                degree = 3*k/12-cusp-elliptic-1
                require(degree == -3, "degree")
                require(cusp > (3*k+6)/12, "rank three")
                require(2*b+h > (2*k+2)/12, "rank two")
                if b == 0:
                    require(h == 1 and k < 4, "origin")
                    if frac(k/4) == (0 if eps == 1 else F(1, 2)):
                        require(k == 2 and eps == -1 and F(1, 2) > k/12,
                                "origin elliptic zero")
                else:
                    require(b > k/12, "rank one")
                # Slacks after increasing the dimension by 16.
                require(2*(b+1)+h+nu-(3*(k+8)+6)/12 ==
                        cusp-(3*k+6)/12, "rank three recurrence")
                require(2*(b+1)+h-(2*(k+8)+2)/12 >
                        2*b+h-(2*k+2)/12, "rank two recurrence")
                require(b+1 > (k+8)/12, "rank one recurrence")
                count += 1
    return count


def index_tests(mutation=""):
    count = 0
    for d in range(8, 129, 8):
        b = (d+15)//16
        h = int(d % 16 == 0)
        for shift in range(-7, 8):
            B = b + shift
            for start in (11, 28):
                # Explicit unmatched input and output coordinates.
                head_in = [(j, p) for j in range(start-1+shift)
                           for p in (0, 1) if not (h and j == 0 and p == 1)]
                head_out = [(n, p) for n in range(1, start) for p in (0, 1)]
                actual = len(head_in)-len(head_out)
                formula = 2*(B-b) + (h if mutation == "index" else -h)
                require(actual == formula, "index")
                require((actual == 0) == (d % 16 == 8 and B == (d+8)//16),
                        "zero index")
                count += 1
    return count


def grid_shifts(mutation=""):
    # Check both sides of shift thresholds, including exact endpoints.
    cases = 0
    for d in range(24, 40):
        k = F(d, 2)
        star = (k+4)/8
        for tick in range(1, 113):
            first = F(tick, 16)
            counts = []
            for delta in (F(1, 2), F(0)):
                c = 1 + ((k/4-2*first+delta) // 1)
                offset, h = divmod(c, 2)
                b = first+offset
                nu = frac(k/4-2*b+delta)
                require(b > k/12 and 2*b+h > (2*k+2)/12, "shift orders")
                require(2*b+h+nu == k/4+1+delta, "shift degree")
                # Match samples through a common last shell.
                old_size = 2*12
                new_size = 2*(12-offset)-h
                require(old_size-new_size == c, "shift count")
                counts.append(c)
            free = (star-F(1, 4) < first <= star)
            if mutation == "endpoint_inclusion":
                free = (star-F(1, 4) <= first <= star)
            require((counts == [0, 0]) == free, "free interval")
            require((min(counts) >= 0) == (first <= star), "uniqueness interval")
            cases += 1
    return cases


def convolution(a, b):
    return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(len(a))]


def sigma(p, n):
    return sum(m**p for m in range(1, n+1) if n % m == 0)


def forms(mutation=""):
    size = 16
    a = F(13200, 174611)
    W = 66000
    E4 = [1] + [240*sigma(3, n) for n in range(1, size)]
    E6 = [1] + [-504*sigma(5, n) for n in range(1, size)]
    E8 = convolution(E4, E4)
    numerators = [x-y for x, y in
                  zip(convolution(E8, E4), convolution(E6, E6))]
    delta = [F(t, 1728) for t in numerators]
    independent = [0, 1]+[0]*(size-2)
    for j in range(1, size):
        for _ in range(23 if mutation == "Delta" else 24):
            for n in range(size-1, j-1, -1):
                independent[n] -= independent[n-j]
    require(independent == delta, "discriminant")
    C = convolution(E8, delta)
    E4_5 = convolution(convolution(E8, E8), E4)
    base = [1]+[a*(sigma(19, n)-C[n]) for n in range(1, size)]
    require(all(base[j] == E4_5[j]-1200*C[j] for j in range(size)),
            "weight 20 basis")
    require(C[4] == -316352 and base[4] == 20779902000, "fourth shell")
    require(base[4] > 0 > base[4]+W*C[4], "fourth shell bound")
    if mutation == "endpoint":
        W = 700000
    endpoints = [base[n]+w*C[n] for n in range(2, size) if n != 4
                 for w in (0, W)]
    require(min(endpoints) == 39600, "endpoint positivity")
    # Elementary bounds: pi > 3*(sqrt(6)-sqrt(2)) > 31/10
    # by an inscribed dodecagon, pi < 2*sqrt(3) < 7/2 by a hexagon.
    require(F(24494, 10000)**2 < 6 and F(14143, 10000)**2 > 2 and
            3*F(24494-14143, 10000) > F(31, 10), "lower pi bound")
    require(F(173, 100)**2 < 3 < F(7, 4)**2, "sqrt three")
    x = F(31, 10)*F(173, 100)
    require(sum(x**j/factorial(j) for j in range(16)) > 200, "cusp q")
    r = F(1, 200)
    require(1+240*r*(1+11*r+11*r*r+r**3)/(1-r)**5 < 4, "E4 envelope")
    require(24*r/(1-r) < F(1, 2), "discriminant envelope")
    # 2 < exp(1) < 3, hence exp(1/2) < 2 and 10/(2*pi*exp(1)) < 1.
    require(10 < 2*F(31, 10)*2 and 32*3**7 < 70000, "Cauchy envelope")
    start = 15 if mutation == "tail" else 16
    require(a > F(3, 40) and F(3, 40)*start**9 > W*70000, "tail threshold")
    return len(endpoints), min(endpoints)


def main():
    affine()
    print("PASS  symbolic PSL2 affine square and cube for both signs")
    print("PASS  formal translation jets, determinants, defect identity")
    print("PASS  parameter and Wronskian checks:", parameters(),
          "cases with dimension-step identities")
    print("PASS  Fredholm head counts:", index_tests(), "cases")
    print("PASS  shifted-grid count and endpoint checks:", grid_shifts(), "cases")
    tests, least = forms()
    print("PASS  weight 20 identities through q^15 using two expansions")
    print("PASS  fourth coefficient = 20779902000 - 316352 W")
    print("PASS  remaining endpoint tests:", tests, "minimum:", least)
    print("PASS  rational envelopes and n >= 16 tail comparison")
    mutants = [
        (affine, "G", "affine square"),
        (affine, "Q", "affine cube"),
        (affine, "order", "affine cube"),
        (affine, "jet", "linear cube"),
        (affine, "phase", "linear cube"),
        (parameters, "flag", "degree"),
        (index_tests, "index", "index"),
        (grid_shifts, "endpoint_inclusion", "free interval"),
        (forms, "Delta", "discriminant"),
        (forms, "endpoint", "endpoint positivity"),
        (forms, "tail", "tail threshold"),
    ]
    for verify, change, expected in mutants:
        try:
            verify(change)
        except CheckFailure as failure:
            require(str(failure) == expected, "unexpected failure: " + change)
            print("REJECT", change, "at", expected)
        else:
            raise CheckFailure("mutation survived: " + change)
    print("PASS  negative controls rejected:", len(mutants))
    print("Finite checks only. Analytic proof and LP tail hypothesis require review.")


if __name__ == "__main__":
    main()
