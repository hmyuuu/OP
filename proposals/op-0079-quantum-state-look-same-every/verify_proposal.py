#!/usr/bin/env python3
"""Checks for the MUB-balanced state problem (primes p = 1 mod 4).

  python3 -I -B verify_proposal.py                    default checks (about 10 s)
  python3 -I -B verify_proposal.py --candidate FILE   exact check of a proposed state (JSON, see sources.md)
  python3 -I -B verify_proposal.py --search P N       N numerical starts in dimension P (evidence only)

Only the Python standard library is used. Algebraic numbers are handled exactly, as polynomials
modulo a rational polynomial f. Floating point is used only where a line says so.
"""
import cmath, itertools, json, math, random, sys
from fractions import Fraction as Fr

COUNT = 0


def check(name, ok, info=""):
    global COUNT
    COUNT += 1
    print(f"[{'PASS' if ok else 'FAIL'}] {COUNT:2d}. {name}" + (f": {info}" if info else ""))
    if not ok:
        sys.exit(1)


def is_prime(n):
    return n > 1 and all(n % k for k in range(2, math.isqrt(n) + 1))


def chi(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


# ---------------------------------------------------------------- exact ring Q[x]/(f)
class Ring:
    def __init__(self, f):
        f = [Fr(c) for c in f]
        while f and f[-1] == 0:
            f.pop()
        if len(f) < 2:
            raise ValueError("modulus must have positive degree")
        self.f = [c / f[-1] for c in f]
        self.n = len(f) - 1
        self.low = [(i, c) for i, c in enumerate(self.f[:-1]) if c]

    def el(self, c):
        c = [Fr(v) for v in c]
        for k in range(len(c) - 1, self.n - 1, -1):
            t = c[k]
            if t:
                for i, a in self.low:
                    c[k - self.n + i] -= t * a
        c = c[: self.n]
        return tuple(c + [Fr(0)] * (self.n - len(c)))

    def const(self, v):
        return self.el([v])

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def scale(self, a, s):
        return tuple(x * s for x in a)

    def mul(self, a, b):
        out = [Fr(0)] * (2 * self.n - 1)
        nb = [(j, y) for j, y in enumerate(b) if y]
        for i, x in enumerate(a):
            if x:
                for j, y in nb:
                    out[i + j] += x * y
        return self.el(out)

    def powers(self, a, k):
        out = [self.const(1)]
        for _ in range(k - 1):
            out.append(self.mul(out[-1], a))
        return out


def apply_map(R, pw, a):
    """Substitute x -> t, where pw lists the powers of t."""
    s = R.const(0)
    for c, t in zip(a, pw):
        if c:
            s = R.add(s, R.scale(t, c))
    return s


def ev(c, z):
    s = 0
    for a in reversed(c):
        s = s * z + float(a)
    return s


def locate_root(R, conj, z):
    """Newton, then Smale's alpha test: conj(x) must equal the complex conjugate at the chosen root."""
    f = R.f
    df = [k * c for k, c in enumerate(f)][1:]
    for _ in range(60):
        d = ev(df, z)
        if abs(d) < 1e-12:
            raise ValueError("root is not simple")
        z -= ev(f, z) / d
    w = z.conjugate()
    der, g = f, []
    for k in range(1, R.n + 1):
        der = [j * c / k for j, c in enumerate(der)][1:]
        g.append(abs(ev(der, w)))
    beta = abs(ev(f, w)) / g[0]
    gamma = max([(g[k - 1] / g[0]) ** (1 / (k - 1)) for k in range(2, R.n + 1)] or [1e-9])
    if beta * gamma > 1e-6:
        raise ValueError("root was not located accurately")
    if abs(ev(conj, z) - w) > 0.01 / gamma:
        raise ValueError("the map 'conjugate' is not complex conjugation at the given root")
    return z


def prob_lists(R, p, omega, conj, psi):
    """p*|<b_{m,j}|psi>|^2 for every basis, exactly (psi need not be normalized)."""
    cp = R.powers(conj, R.n)
    wp = R.powers(omega, p)
    sq = lambda a: R.mul(a, apply_map(R, cp, a))
    lists = [[R.scale(sq(a), p) for a in psi]]
    wpsi = [[R.mul(wp[k], a) for k in range(p)] for a in psi]
    for m in range(p):
        row = []
        for j in range(p):
            s = R.const(0)
            for x in range(p):
                s = R.add(s, wpsi[x][-(m * x * x + j * x) % p])
            row.append(sq(s))
        lists.append(row)
    return lists


def verify_state(p, modulus, omega, conjugate, root, psi, target=True):
    """Return the ring and the probability lists, or raise ValueError."""
    if not is_prime(p) or p == 2:
        raise ValueError("p must be an odd prime")
    if target and p % 4 != 1:
        raise ValueError("p is not 1 modulo 4")
    if len(psi) != p:
        raise ValueError("psi must have p entries")
    R = Ring(modulus)
    om, cj = R.el(omega), R.el(conjugate)
    psi = [R.el(a) for a in psi]
    wp = R.powers(om, p + 1)
    if wp[p] != R.const(1):
        raise ValueError("omega^p is not 1")
    s = R.const(0)
    for t in wp[:p]:
        s = R.add(s, t)
    if any(s):
        raise ValueError("omega is not a primitive p-th root of unity")
    cp = R.powers(cj, R.n + 1)
    s = R.const(0)
    for c, t in zip(R.f, cp):
        s = R.add(s, R.scale(t, c))
    if any(s):
        raise ValueError("conjugate does not define a ring map")
    x = R.el([0, 1])
    if apply_map(R, cp, cj) != x:
        raise ValueError("conjugate is not an involution")
    if apply_map(R, cp, om) != wp[p - 1]:
        raise ValueError("conjugate does not invert omega")
    z = locate_root(R, cj, complex(*root))
    if sum(abs(ev(a, z)) ** 2 for a in psi) < 1e-9:
        raise ValueError("psi is zero at the given root")
    lists = prob_lists(R, p, om, cj, psi)
    ref = sorted(lists[0])
    for m, row in enumerate(lists):
        if sorted(row) != ref:
            raise ValueError(f"basis number {m} has a different probability list")
    vals = sorted(ev(a, z).real for a in lists[0])
    tot = sum(vals)
    return [v / tot for v in vals]


def rejected(*a, **k):
    try:
        verify_state(*a, **k)
    except ValueError as e:
        return str(e)
    return None


# ---------------------------------------------------------------- data over Q(zeta_p)
def cyclo(p):
    z = cmath.exp(2j * math.pi / p)
    return dict(modulus=[1] * p, omega=[0, 1], conjugate=[0] * (p - 1) + [1], root=(z.real, z.imag))


def known_state(p, k=1):
    """Column k of Eq. (49) of Amburg et al. for a prime p = 3 mod 4, as elements of Q(zeta_p)."""
    R = Ring([1] * p)
    gauss = R.el([chi(a, p) for a in range(p)])          # equals i*sqrt(p)
    q = pow(4, -1, p)
    psi = []
    for j in range(p):
        c = [0] * p
        for x in range(1, p):
            e = q * (x * (j + k) ** 2 - pow(x, -1, p) * (j - k) ** 2) % p
            c[e] += chi(x, p) * chi(x * x + 1, p)
        v = R.scale(R.mul(gauss, R.el(c)), Fr(1, p))
        psi.append(R.add(v, R.const((j == k) - ((j + k) % p == 0))))
    return psi


def torus_state(p):
    """Fixed vector of a Clifford unitary of order p+1, p = 1 mod 4, over Q(zeta_p)."""
    R = Ring([1] * p)
    root_p = R.el([chi(a, p) for a in range(p)])         # equals sqrt(p)
    g = next(a for a in range(2, p) if chi(a, p) == -1)

    def mm(A, B):
        return tuple(tuple(sum(A[i][k] * B[k][j] for k in (0, 1)) % p for j in (0, 1)) for i in (0, 1))
    for a in range(p):
        for c in range(1, p):
            if (a * a - g * c * c) % p == 1:
                G = ((a, g * c % p), (c, a))
                H, n = G, 1
                while H != ((1, 0), (0, 1)):
                    H, n = mm(H, G), n + 1
                if n == p + 1:
                    break
        else:
            continue
        break
    (a, b), (_, d) = G
    h = pow(2 * b, -1, p)
    f = R.scale(root_p, Fr(chi(2 * b, p), p))
    z = R.powers(R.el([0, 1]), p)

    def U(v):
        out = []
        for y in range(p):
            s = R.const(0)
            for x in range(p):
                if any(v[x]):
                    s = R.add(s, R.mul(z[h * (a * x * x - 2 * x * y + d * y * y) % p], v[x]))
            out.append(R.mul(f, s))
        return out
    e = [R.const(int(x == 1)) for x in range(p)]
    v, tot = e, [R.const(0)] * p
    for _ in range(p + 1):
        tot = [R.add(t, w) for t, w in zip(tot, v)]
        v = U(v)
    assert v == e                                        # U^(p+1) = 1 on this vector
    assert any(any(t) for t in tot)
    assert U(tot) == tot
    return R, tot


# ---------------------------------------------------------------- dimension nine, Eisenstein integers
def emul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0] - a[1] * b[1])


W3 = [(1, 0), (0, 1), (-1, -1)]


def enorm(a):
    return a[0] ** 2 - a[0] * a[1] + a[1] ** 2


F9 = [(a, b) for b in range(3) for a in range(3)]        # a + b*i with i^2 = -1


def fmul(x, y):
    return ((x[0] * y[0] - x[1] * y[1]) % 3, (x[0] * y[1] + x[1] * y[0]) % 3)


def fadd(x, y):
    return ((x[0] + y[0]) % 3, (x[1] + y[1]) % 3)


def fneg(x):
    return (-x[0] % 3, -x[1] % 3)


def tr9(x):
    return 2 * x[0] % 3


PSI9 = {(0, 0): (1, 0), (1, 0): (0, -1), (2, 0): (0, -1), (0, 1): (1, 1), (0, 2): (1, 1)}


def lists9(psi):
    """9*|<b|psi>|^2 (unnormalized psi) for the ten bases."""
    out = [[9 * enorm(psi.get(x, (0, 0))) for x in F9]]
    for m in F9:
        row = []
        for j in F9:
            s = (0, 0)
            for x, v in psi.items():
                t = emul(W3[-tr9(fadd(fmul(m, fmul(x, x)), fmul(j, x))) % 3], v)
                s = (s[0] + t[0], s[1] + t[1])
            row.append(enorm(s))
        out.append(row)
    return out


def mub9_ok():
    for m in F9:
        for m2 in F9:
            for j in F9:
                s = (0, 0)
                for x in F9:
                    t = W3[tr9(fadd(fmul(fadd(m2, fneg(m)), fmul(x, x)), fmul(j, x)))]
                    s = (s[0] + t[0], s[1] + t[1])
                want = 9 if m != m2 else (81 if j == (0, 0) else 0)
                if enorm(s) != want:
                    return False
    return True


def stabilizer9():
    """All G in SL(2,9) whose Clifford unitary maps PSI9 to a multiple of itself; orbit of one basis."""
    zero, one = (0, 0), (1, 0)
    inv = {x: y for x in F9 for y in F9 if fmul(x, y) == one}
    psi = [PSI9.get(x, zero) for x in F9]
    quad = lambda c, x: tr9(fmul(c, fmul(x, x)))
    stab, total = [], 0
    for a, b, c, d in itertools.product(F9, repeat=4):
        if fadd(fmul(a, d), fneg(fmul(b, c))) != one:
            continue
        total += 1
        if b != zero:
            h = inv[fmul((2, 0), b)]
            phi = []
            for y in F9:
                s = zero
                for x, v in PSI9.items():
                    e = fadd(fadd(fmul(a, fmul(x, x)), fmul(x, y)), fmul(d, fmul(y, y)))   # -2 = 1 mod 3
                    t = emul(W3[tr9(fmul(h, e))], v)
                    s = (s[0] + t[0], s[1] + t[1])
                phi.append(s)
        else:                                            # |x> -> phase |a x>
            phi = [zero] * 9
            for x, v in PSI9.items():
                y = fmul(a, x)
                phi[F9.index(y)] = emul(W3[tr9(fmul(fmul(c, inv[a]), fmul((2, 0), fmul(y, y))))], v)
        if all(emul(phi[i], psi[j]) == emul(phi[j], psi[i]) for i in range(9) for j in range(i)):
            stab.append((a, b, c, d))

    def line(v):
        return (one, fmul(inv[v[0]], v[1])) if v[0] != zero else (zero, one)
    orb, todo = {(zero, one)}, [(zero, one)]
    while todo:
        v = todo.pop()
        for a, b, c, d in stab:
            u = line((fadd(fmul(a, v[0]), fmul(b, v[1])), fadd(fmul(c, v[0]), fmul(d, v[1]))))
            if u not in orb:
                orb.add(u)
                todo.append(u)
    return total, len(stab), len(orb)


# ---------------------------------------------------------------- Weil character (floating point test)
def weil(G, p):
    (a, b), (c, d) = G
    if b % p == 0:                                       # x -> a x, then a quadratic phase
        M = [[0] * p for _ in range(p)]
        for x in range(p):
            y = a * x % p
            M[y][x] = chi(a, p) * cmath.exp(2j * math.pi * (c * pow(2 * a, -1, p) * y * y % p) / p)
        return M
    h = pow(2 * b, -1, p)
    s = chi(2 * b, p) / math.sqrt(p)
    w = [s * cmath.exp(2j * math.pi * k / p) for k in range(p)]
    return [[w[h * (a * x * x - 2 * x * y + d * y * y) % p] for x in range(p)] for y in range(p)]


def sl2(p):
    return [((a, b), (c, d)) for a, b, c, d in itertools.product(range(p), repeat=4) if (a * d - b * c) % p == 1]


def weil_defect(p, pairs):
    worst = 0
    for G, H in pairs:
        K = tuple(tuple(sum(G[i][k] * H[k][j] for k in (0, 1)) % p for j in (0, 1)) for i in (0, 1))
        A, B, C = weil(G, p), weil(H, p), weil(K, p)
        for i in range(p):
            for j in range(p):
                worst = max(worst, abs(sum(A[i][k] * B[k][j] for k in range(p)) - C[i][j]))
    return worst


def rand_sl2(p, rng):
    while True:
        a, b, c = (rng.randrange(p) for _ in range(3))
        if a:
            return ((a, b), (c, (1 + b * c) * pow(a, -1, p) % p))


# ---------------------------------------------------------------- numerical search (evidence only)
def search(p, starts, seed=1, odd=False, iters=60):
    """Levenberg-Marquardt on the sorted probability lists. Returns hits and the smallest residual."""
    rng = random.Random(seed)
    w = [cmath.exp(2j * math.pi * k / p) for k in range(p)]
    C = [[complex(x == j) for x in range(p)] for j in range(p)]
    C += [[w[-(m * x * x + j * x) % p] / math.sqrt(p) for x in range(p)] for m in range(p) for j in range(p)]
    if odd:
        C = [[(r[x] - r[p - x]) / math.sqrt(2) for x in range(1, (p + 1) // 2)] for r in C]
    r = len(C[0])

    def model(X):
        z = [complex(X[k], X[r + k]) for k in range(r)]
        R, J = [], []
        for m in range(p + 1):
            rows = []
            for j in range(p):
                c = C[m * p + j]
                a = sum(u * v for u, v in zip(c, z))
                g = [a.conjugate() * u for u in c]
                rows.append((abs(a) ** 2, [2 * t.real for t in g] + [-2 * t.imag for t in g]))
            rows.sort(key=lambda t: t[0])
            R.append([t[0] for t in rows])
            J.append([t[1] for t in rows])
        res, jac = [], []
        for j in range(p):
            mean = sum(R[m][j] for m in range(p + 1)) / (p + 1)
            jm = [sum(J[m][j][k] for m in range(p + 1)) / (p + 1) for k in range(2 * r)]
            for m in range(p + 1):
                res.append(R[m][j] - mean)
                jac.append([u - v for u, v in zip(J[m][j], jm)])
        res.append(sum(t * t for t in X) - 1)
        jac.append([2 * t for t in X])
        return sum(t * t for t in res), res, jac

    def solve(A, b):
        n = len(b)
        A = [row[:] + [b[i]] for i, row in enumerate(A)]
        for i in range(n):
            q = max(range(i, n), key=lambda k: abs(A[k][i]))
            A[i], A[q] = A[q], A[i]
            for k in range(i + 1, n):
                t = A[k][i] / A[i][i]
                if t:
                    A[k] = [u - t * v for u, v in zip(A[k], A[i])]
        x = [0.0] * n
        for i in reversed(range(n)):
            x[i] = (A[i][n] - sum(A[i][k] * x[k] for k in range(i + 1, n))) / A[i][i]
        return x
    hits, best = 0, 9.0
    for _ in range(starts):
        X = [rng.gauss(0, 1) for _ in range(2 * r)]
        s = math.sqrt(sum(t * t for t in X))
        X = [t / s for t in X]
        lam, (c, res, jac) = 1e-2, model(X)
        for _ in range(iters):
            H = [[sum(row[i] * row[j] for row in jac) for j in range(2 * r)] for i in range(2 * r)]
            g = [-sum(row[i] * t for row, t in zip(jac, res)) for i in range(2 * r)]
            for i in range(2 * r):
                H[i][i] += lam
            Y = [u + v for u, v in zip(X, solve(H, g))]
            c2, r2, j2 = model(Y)
            if c2 < c:
                small = c - c2 < 1e-10 * c
                X, c, res, jac, lam = Y, c2, r2, j2, max(lam / 4, 1e-12)
                if c < 1e-24 or small:
                    break
            else:
                lam *= 4
                if lam > 1e8:
                    break
        hits += c < 1e-20
        best = min(best, c)
    return hits, best


# ---------------------------------------------------------------- default run
def fmt(v):
    return "(" + ", ".join(f"{t:.5f}" for t in v) + ")"


def main():
    print("A. Known states, primes p = 3 mod 4 (exact)")
    for p in (3, 7, 11, 19):
        v = verify_state(p, **cyclo(p), psi=known_state(p), target=False)
        ok = abs(sum(t * t for t in v) - 2 / (p + 1)) < 1e-12
        check(f"published state is balanced in all {p + 1} bases, p = {p}", ok, fmt(v) if p < 11 else "")

    print("B. New state in dimension 9 = 1 mod 4 (exact)")
    check("the ten bases in dimension 9 are orthonormal and mutually unbiased", mub9_ok())
    L = lists9(PSI9)
    check("|0> - w(|1>+|-1>) - w^2(|i>+|-i>) has probabilities (0^4, (1/5)^5) in all ten bases",
          len(L) == 10 and all(sorted(r) == [0] * 4 + [9] * 5 for r in L))
    total, stab, orbit = stabilizer9()
    check("its stabilizer in SL(2,9) is transitive on the ten bases", (total, stab, orbit) == (720, 120, 10),
          f"order {stab} of {total}, orbit {orbit}")

    print("C. Known candidates fail for p = 1 mod 4 (exact)")
    for p in (5, 13, 17):
        R, psi = torus_state(p)
        c = cyclo(p)
        lists = prob_lists(R, p, R.el(c["omega"]), R.el(c["conjugate"]), psi)
        kinds = {}
        for r in lists:
            kinds[tuple(sorted(r))] = kinds.get(tuple(sorted(r)), 0) + 1
        check(f"fixed vector of an order-{p + 1} Clifford unitary, p = {p}: two different lists occur",
              sorted(kinds.values()) == [(p + 1) // 2] * 2, "bases per list " + str(sorted(kinds.values())))

    print("D. Arithmetic used in the symmetry theorem")
    G5 = sl2(5)
    rng = random.Random(7)
    check("Weil matrices multiply correctly, p = 5, all 14400 pairs (floating point)",
          weil_defect(5, itertools.product(G5, G5)) < 1e-9)
    check("Weil matrices multiply correctly, p = 29, 12 random pairs (floating point)",
          weil_defect(29, [(rand_sl2(29, rng), rand_sl2(29, rng)) for _ in range(12)]) < 1e-9)
    worst = 0
    for p, Gs in ((5, G5), (29, [rand_sl2(29, rng) for _ in range(400)])):
        for G in Gs:
            t = (G[0][0] + G[1][1]) % p
            if t != 2:
                M = weil(G, p)
                worst = max(worst, abs(sum(M[i][i] for i in range(p)) - chi(2 - t, p)))
    check("trace of the Weil matrix is the Legendre symbol of 2 - tr G (floating point)", worst < 1e-9)
    small = {n: [p for p in range(5, n) if is_prime(p) and p % 4 == 1 and n % (p + 1) == 0] for n in (12, 24, 60)}
    check("primes p = 1 mod 4 with p+1 dividing 12, 24, 60", small == {12: [5], 24: [5], 60: [5, 29]}, str(small))
    q8 = 5 + 1 + 6 * chi(2, 5)
    check("no vector is fixed by Q8 in SL(2,5)", q8 == 0, f"character sum {q8}")
    p = 29
    t5 = [t for t in range(p) if (t * t + t - 1) % p == 0]   # traces of elements of order 5
    parts = [(1, p), (1, chi(4, p)), (30, chi(2, p)), (20, chi(3, p)), (20, chi(1, p))]
    parts += [(12, chi(2 - t, p)) for t in t5] + [(12, chi(2 + t, p)) for t in t5]
    s = sum(a * b for a, b in parts)
    check("no vector is fixed by SL(2,5) in SL(2,29)", len(t5) == 2 and sum(a for a, _ in parts) == 120 and s == 0,
          f"character sum {s}")

    print("E. Candidate checker rejects wrong input")
    c7, k7 = cyclo(7), known_state(7)
    bad = list(k7)
    bad[2] = tuple(Fr(t) + (i == 0) * Fr(1, 10 ** 6) for i, t in enumerate(bad[2]))
    c5 = cyclo(5)
    R5, t5v = torus_state(5)
    basis = [[int(x == 0)] for x in range(5)]
    cases = [
        ("correct state for p = 7, submitted as an answer", dict(p=7, **c7, psi=k7)),
        ("p = 7 state with one entry changed by 1e-6", dict(p=7, **c7, psi=bad, target=False)),
        ("p = 5 fixed vector of an order-6 Clifford unitary", dict(p=5, **c5, psi=t5v)),
        ("p = 5 basis vector", dict(p=5, **c5, psi=basis)),
        ("p = 5 zero vector", dict(p=5, **c5, psi=[[0]] * 5)),
        ("p = 5 with omega = 1", dict(p=5, **{**c5, "omega": [1]}, psi=basis)),
        ("p = 5 with the identity in place of conjugation", dict(p=5, **{**c5, "conjugate": [0, 1]}, psi=basis)),
        ("p = 7 with a ring map that is not conjugation", dict(p=7, **{**c7, "conjugate": [0, 0, 1]}, psi=k7,
                                                              target=False)),
        ("dimension 9 submitted as a prime", dict(p=9, **cyclo(9), psi=[[1]] * 9)),
    ]
    for name, a in cases:
        why = rejected(**a)
        check("rejected: " + name, why is not None, why or "")
    wrong9 = dict(PSI9)
    wrong9[(0, 1)] = (0, 1)
    check("rejected: dimension 9 state with one phase changed", len({tuple(sorted(r)) for r in lists9(wrong9)}) > 1)

    print("F. Small numerical search (floating point, evidence only)")
    h7, b7 = search(7, 24, odd=True)
    check("control p = 7, odd vectors: search finds balanced states", h7 > 0, f"{h7} of 24 starts")
    h5, b5 = search(5, 40)
    check("p = 5, all vectors: no start finds one", h5 == 0, f"0 of 40 starts, smallest residual {b5:.6f}")
    print(f"\nAll {COUNT} checks passed. The question for primes p = 1 mod 4 is not decided here.")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--candidate":
        with open(sys.argv[2]) as fh:
            D = json.load(fh)
        why = "missing or malformed field"
        try:
            v = verify_state(int(D["p"]), D["modulus"], D["omega"], D["conjugate"], D["root"], D["psi"])
        except (ValueError, KeyError, TypeError, ZeroDivisionError, OverflowError) as e:
            print("REJECTED:", e or why)
            sys.exit(1)
        print("ACCEPTED: balanced state for p =", D["p"], fmt(v))
    elif len(sys.argv) == 4 and sys.argv[1] == "--search":
        print("hits, smallest residual:", *search(int(sys.argv[2]), int(sys.argv[3])))
    elif len(sys.argv) == 1:
        main()
    else:
        print(__doc__)
        sys.exit(2)
