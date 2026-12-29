"""Exact arithmetic checks for PC-13195. No files, network or external packages.

Run with OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
The geometric and Floer inputs are mathematical hypotheses/results in proof.md.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial


class Rejected(Exception):
    """A failed check. A control has to fail its designated check."""


def require(condition, label):
    if not condition:
        raise Rejected(label)


class Poly:
    """Sparse Z[variables] for exact identities. A monomial is a sorted tuple."""
    def __init__(self, obj):
        if isinstance(obj, str):
            self.terms = {(obj,): 1}
        elif isinstance(obj, int):
            self.terms = {(): obj} if obj else {}
        elif isinstance(obj, Poly):
            self.terms = obj.terms
        else:
            self.terms = {mon: c for mon, c in obj.items() if c}

    def __add__(self, other):
        d = self.terms.copy()
        for m, c in Poly(other).terms.items():
            d[m] = d.get(m, 0) + c
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        d = {}
        for i, a in self.terms.items():
            for j, b in Poly(other).terms.items():
                m = tuple(sorted(i + j))
                d[m] = d.get(m, 0) + a*b
        return Poly(d)

    __rmul__ = __mul__


def variables(names):
    return [Poly(name) for name in names.split()]


def certificates(fault=""):
    """Expand equalities of slacks. Nonnegativity premises are in proof.md."""
    count = 0

    def identity(left, right, label):
        nonlocal count
        require(not Poly(left - right).terms, label)
        count += 1

    m, n, k, ell, r, deficit = variables("m n k ell r deficit")
    # Twice the sum of residues 0,...,m-1 starts at 0 and increases by 2m.
    identity((m+1)*m - m*(m-1), 2*m, "residue induction")
    identity(n*(k-ell) + n*(m-1), n*((k+m)-(ell+1)), "adjoin cycle")
    D = 2*n*k
    dual_r = 2*n*ell - r
    identity(r+n*(k-ell) + dual_r+n*(k-ell), D, "sector pairing")
    # r >= 0, n >= 2 and deficit = k-ell >= 1 on nonidentity sectors.
    identity(r+n*deficit-2, r+(n-2)*deficit+2*(deficit-1), "bulk threshold")
    s, E, c, U, h, B = variables("s E c U h sum_bulk_degrees")
    a, b, d = variables("input_i input_j output")
    ai, aj, al, ab = variables("age_i age_j age_dual age_bulk_total")
    ordinary = (a-2*ai)+(b-2*aj)+(D-d-2*al)+(B-2*ab)
    virtual = 2*(n*k+c+h-ai-aj-al-ab)
    identity(ordinary-virtual, a+b-d+B-2*c-2*h, "shifted dimension")
    # vdim relation (8) has zero residual, even for varying h and sectors.
    extra = 1 if fault == "mark" else 2
    residual = a+b+(D-d)+B - (D+2*c+extra*h)
    exponent = E-U if fault == "bulk_sign" else E+U
    support = s*exponent+d-a-b
    identity(support, (s*E-2*c)+s*U+(B-2*h)-residual, "product support")
    E1, E2, c1, c2 = variables("E1 E2 c1 c2")
    identity(s*(E1+E2)-2*(c1+c2), (s*E1-2*c1)+(s*E2-2*c2), "area sum")
    x, z, v, wx, wz = variables("vx vz vm wx wz")
    term = s*(x+z+v)+d
    identity(term-wx-wz, (s*x+a-wx)+(s*z+b-wz)+(s*v+d-a-b), "weight sum")
    lam, dual, vp, vt, ve, vh = variables("lam dual vp vt ve vh")
    identity((s*lam+wz)-(a+wz), s*lam-a, "eigenvalue cancellation")
    dual_degree = D+a if fault == "dual" else D-a
    identity(s*(lam+dual)-D, (s*lam-a)+(s*dual-dual_degree), "dual contraction")
    # vp >= lam+dual for a minimizing pair, and vt+vp=0 from tau P=1.
    identity(s*vp-D, s*(vp-lam-dual)+(s*lam-a)+(s*dual-(D-a)), "sum bound")
    identity(-s*ve-D, s*(vt-ve)+(s*vp-D)-s*(vt+vp), "trace bound")
    # ve >= -vh and -s ve >= D imply s vh >= D.
    correction = vh-ve if fault == "bridge" else vh+ve
    identity(s*vh-D, s*correction+(-s*ve-D), "Hessian bridge")
    return count


def cover_examples(fault=""):
    """Rational area/Chern data, including sharp and negative Chern values."""
    count = 0
    for k in range(1, 14):
        for C in (F(2, 3), F(7, 2), F(1)):
            for slack in (0, 1, 5):
                # Synthetic data upstairs. The overall covering degree is k!.
                A = [F(j*j+1, j+2) for j in range(k)]
                c = [C*x-slack*(j+1) for j, x in enumerate(A)]
                energy = sum(A)/factorial(k)
                chern = sum(c)/factorial(k)
                if fault == "average":
                    energy /= k
                require(chern <= C*energy, "fixed area coefficient")
                require((chern == C*energy) == (slack == 0), "area equality case")
                count += 1
    return count


def partitions(total, ceiling):
    if total == 0:
        yield ()
    for m in range(min(ceiling, total), 0, -1):
        for tail in partitions(total-m, m):
            yield (m,) + tail


def sectors(fault=""):
    count = 0
    comparisons = 0
    below = set()
    # Enumerate cycle types. Recompute the tangent weights in both directions.
    for k in range(1, 13):
        for lengths in partitions(k, k):
            count += 1
            ell = len(lengths)
            for n in (1, 2, 3, 4, 7):
                shifts = []
                for sign in (1, -1):
                    age = sum(F((sign*j) % m, m) for m in lengths for j in range(m))
                    multiplicity = 1 if fault == "age" else n
                    shifts.append(2*multiplicity*age)
                require(shifts == [n*(k-ell)]*2, "age multiplicity")
                for r in range(2*n*ell+1):
                    d = shifts[0]+r
                    dual = shifts[1]+2*n*ell-r
                    require(d+dual == 2*n*k, "inverse sectors")
                    comparisons += 1
                    if r % 2 == 0 and (ell < k or r > 0) and d < 2:
                        below.add((n, k-ell, r))
    require(below == {(1, 1, 0)}, "surface exception")
    return count, comparisons


# Exact Z[t]. Tuples list coefficients from the constant term upwards.
# Only nonnegative coefficient polynomials are used in these examples.
def add(u, v):
    out = [0]*max(len(u), len(v))
    for w in (u, v):
        for i, x in enumerate(w):
            out[i] += x
    return tuple(out)


def multiply(u, v):
    if not u or not v:
        return ()
    out = [0]*(len(u)+len(v)-1)
    for i, a in enumerate(u):
        if a:
            for j, b in enumerate(v):
                if b:
                    out[i+j] += a*b
    return tuple(out)


def order(u):
    return next(i for i, a in enumerate(u) if a)


def model(n, k, p, f, gap, fault=""):
    """Check the full multiplication table and eigenline in proof.md section 7."""
    q = F(p, f)
    s = 2/q
    top = (n,)*k
    basis = list(product(range(n+1), repeat=k))
    size = (n+1)**k
    require(len(basis) == size, "basis count")
    R = (0,)*p + (1,) + (0,)*(gap-1) + (1,)
    powers = [(1,)]
    for _ in range((n+1)*k):
        powers.append(multiply(powers[-1], R))

    def binomial(power):
        out = [0]*((p+gap)*power+1)
        for j in range(power+1):
            out[p*power + gap*j] = comb(power, j)
        return tuple(out)

    y = {i: powers[n*k-sum(i)] for i in basis}
    if fault == "vector":
        y[top] = (2,)
    for i in basis:
        image = {}
        for j in basis:
            divs = [divmod(a+b, n+1) for a, b in zip(i, j)]
            wraps = sum(h for h, _ in divs)
            slot = tuple(d for _, d in divs)
            coeff = powers[((n+1) - int(fault == "wrap"))*wraps]
            require(s*F(order(coeff), f)+2*sum(slot) >= 2*(sum(i)+sum(j)),
                    "wrap cost")
            require((slot == top) == all(a+b == n for a, b in zip(i, j)),
                    "top coefficient")
            image[slot] = add(image.get(slot, ()), multiply(coeff, y[j]))
        eigenvalue = binomial(sum(i))
        require(all(image[j] == multiply(eigenvalue, y[j]) for j in basis),
                "eigenline")
        require(s*F(order(eigenvalue), f) >= 2*sum(i), "eigenvalue weight")

    pairing = ()
    y_squared = {}
    for i in basis:
        dual = tuple(n-a for a in i)
        pairing = add(pairing, multiply(y[i], y[dual]))
        for j in basis:
            # Separate reduction of monomial exponents for the square.
            exps = tuple(a+b for a, b in zip(i, j))
            slot = tuple(e % (n+1) for e in exps)
            scalar = powers[sum(exps)-sum(slot)]
            term = multiply(multiply(y[i], y[j]), scalar)
            y_squared[slot] = add(y_squared.get(slot, ()), term)
    Z = tuple((size+int(fault == "trace"))*a for a in binomial(n*k))
    require(pairing == Z, "trace polynomial")
    require(all(y_squared[i] == multiply(Z, y[i]) for i in basis), "scaled idempotent")
    vz = F(order(Z), f)
    ve = min(F(order(u), f) for u in y.values())-vz
    require(vz == n*k*q and ve == -vz, "sharp valuations")
    return size, vz, ve


def main():
    print("PC-13195 | exact arithmetic checks")
    print("Symbolic identities:", certificates())
    print("Rational cover normalizations:", cover_examples())
    types, degrees = sectors()
    print("Cycle types (k=1..12):", types, "| complementary degree checks:", degrees)
    print("Below degree 2 after omitting untwisted units: n=1 transposition only (even bulk)")
    pairs = 0
    for data in [(2, 1, 1, 3, 2), (2, 2, 2, 5, 1), (2, 4, 1, 7, 2),
                 (3, 3, 2, 9, 2), (4, 2, 3, 2, 1)]:
        n, k, p, f, gap = data
        size, vz, ve = model(*data)
        pairs += size*size
        print(f"Tensor n={n} k={k} q={F(p,f)} dim={size} val(Z)={vz} val(e)={ve}")
    print("Ordered basis pairs checked:", pairs)

    def small(fault):
        return model(2, 2, 2, 5, 1, fault)

    controls = [
        (sectors, "age", "age multiplicity"),
        (certificates, "mark", "product support"),
        (certificates, "bulk_sign", "product support"),
        (cover_examples, "average", "fixed area coefficient"),
        (certificates, "dual", "dual contraction"),
        (certificates, "bridge", "Hessian bridge"),
        (small, "wrap", "wrap cost"),
        (small, "vector", "eigenline"),
        (small, "trace", "trace polynomial"),
    ]
    for check, fault, expected in controls:
        try:
            check(fault)
        except Rejected as exc:
            if str(exc) != expected:
                raise
            print(f"REJECTED {fault} | {expected}")
        else:
            raise RuntimeError("Undetected mutation: "+fault)
    print(f"PASS | {len(controls)} of {len(controls)} negative controls rejected")
    print("Scope: identities and finite algebra tests. Geometry and Floer inputs are in proof.md.")


if __name__ == "__main__":
    main()
