"""Offline reproduction and independent checks for #3287. Run with assertions on."""

import os

THREADS = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "RAYON_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
)
for name in THREADS:
    os.environ[name] = "1"

import datetime
import hashlib
import json
import re
import subprocess
import sys
import tarfile
from itertools import combinations, product
from pathlib import Path

import mpmath
import numpy as np
import sympy as sp

import argparse

ROOT = Path(__file__).resolve().parent
PINNED = None
SHA = "f9a323bc58a308ca440eab1bb053a2c298c798dc"
EXPECTED_SHA256 = {
    'README.md': '0634eda14213cdf95b4dcefb6c02ada92f88d7e03448687952db34a9ac1dc648',
    'check_output.txt': '6c583a266bfb2cb3760c2745a45212a82b051b8d471e36cefeaef216ca26ce80',
    'log.md': '3f2dda00ba365077fba78d81e0c428aa8889393d37e32ea888c1e1fef2304fef',
    'proof.pdf': 'ec720188f31cdf8c843d43863c3886367b53ec4821b0e7d5aa7ce884d90dc3fe',
    'style.tex': 'c1116711c288730c1b1c17de23c74443f68591ceb14595e4d98ebfcba0101220',
    'submission/certify.py': '6f2bc877d82635ca567e1f42ecfb7b2bf008f405d7bab1ad5a1404a3eac7faab',
    'submission/proof.md': '74e4e991c1c8836b175b41b7a0889e9c6037d981558968d0f33bd99d84c3e276',
    'submission/recompute.py': '2871497d39082443f19e449e6eccfc8b58bf6b075d99a7286687aecb380074d9',
    'submission/trees.py': 'ffcba249eaf31f82d5e5a975f78f8a4930a692bdc7b31bde777fa60ec43734d6',
    'trace/actions.jsonl': '4d28b15345b329e53ad76d3e1ed732b32120d086404becff4a1e7963674fc31d',
}
PINNED_PROOF_TABLE = [
    (0, "0.560", [354, -1166, 269444, 153938, -102438]),
    (1, "0.860", [9403, 1839, 1211403, -1119969, 303708]),
    (2, "0.893", [366, -2830, 2780102, -2840209, 774162]),
]


def git_oid(kind, body):
    return hashlib.sha1(f"{kind} {len(body)}\0".encode() + body).hexdigest()


def integrity():
    """Verify all 10 pinned files against the recorded SHA-256 digests for commit f9a323bc."""
    assert PINNED is not None
    found = sorted(
        p.relative_to(PINNED).as_posix() for p in PINNED.rglob("*") if p.is_file()
    )
    assert found == sorted(EXPECTED_SHA256), (found, sorted(EXPECTED_SHA256))
    for rel, expected in sorted(EXPECTED_SHA256.items()):
        digest = hashlib.sha256((PINNED / rel).read_bytes()).hexdigest()
        assert digest == expected, (rel, digest, expected)
        print(f"SHA256 OK {digest}  {rel}")
    print("Commit pin OK", SHA)


def reproduce():
    print("Submitted programs in README order (certify.py, trees.py, recompute.py)")
    output = b""
    for name in ("certify.py", "trees.py", "recompute.py"):
        run = subprocess.run(
            [sys.executable, "-IB", "submission/" + name],
            cwd=PINNED,
            check=False,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
        sys.stdout.flush()
        sys.stdout.buffer.write(run.stdout)
        sys.stdout.buffer.flush()
        run.check_returncode()
        output += run.stdout
    expected_output = (ROOT / "pinned_check_output.txt").read_bytes()
    assert output == (PINNED / "check_output.txt").read_bytes() == expected_output
    print("Byte match with check_output.txt:", len(output), "bytes")


Q = sp.Rational
b, alpha, ell, A, t = map(Q, ("1.11", ".0732", ".1845", ".771", ".625"))
g = sp.sqrt(5)


def exact_state_and_moments():
    v = sp.Symbol("v", real=True)
    psi = sp.Matrix([0, 1, -1, 0])
    rho = (1 - v) * sp.eye(4) / 4 + v * psi * psi.T / 2
    pt = sp.Matrix(4, 4, lambda i, j: rho[2 * (i // 2) + j % 2, 2 * (j // 2) + i % 2])
    sx, sy, sz = map(sp.Matrix, ([[0, 1], [1, 0]], [[0, -sp.I], [sp.I, 0]], [[1, 0], [0, -1]]))
    terms = sum((sp.kronecker_product(s, s) for s in (sx, sy, sz)), sp.zeros(4))
    assert (4 * rho - sp.eye(4) + v * terms).expand() == sp.zeros(4)
    for a, h, l, label in [
        (rho, (1 + 3 * v) / 4, (1 - v) / 4, "rho"),
        (pt, (1 - 3 * v) / 4, (1 + v) / 4, "partial transpose"),
    ]:
        z = sp.Symbol("z")
        assert sp.expand(a.charpoly(z).as_expr() - (z - h) * (z - l) ** 3) == 0
        print(label, "at v=37/100:", h.subs(v, b / 3), "once,", l.subs(v, b / 3), "three times")
    assert b / 3 == Q(37, 100) and (1 - b) / 4 < 0
    # Work modulo Phi_5, with the inverse of z represented by z^4.
    z = sp.Symbol("z")
    phi = sp.cyclotomic_poly(5, z)

    def circle(j):
        p, q = z ** (j % 5), z ** (-j % 5)
        return sp.Matrix([(p + q) / 2, (p - q) / (2 * sp.I)])

    def vanishes(M):
        return all(sp.rem(sp.expand(u), phi, z) == 0 for u in M)

    n = sp.Matrix.hstack(*(circle(j) for j in range(5)))
    aux = sp.Matrix.hstack(*(circle(2 * j) for j in range(5)))
    assert vanishes(n * sp.ones(5, 1)) and vanishes(aux * sp.ones(5, 1))
    assert vanishes(n * aux.T) and vanishes(2 * n * n.T - 5 * sp.eye(2))
    axes = list(combinations(range(3), 2))
    projections = [sp.eye(3)[:, list(ij)] for ij in axes]
    assert sum((B * B.T for B in projections), sp.zeros(3)) == 2 * sp.eye(3)
    # Single-angle mutation puts T in the first harmonic, changing the moment.
    assert not vanishes(n * n.T) and alpha - ell < 0
    # Enumerate all extreme points of [0,1]^3 intersected with sum <= 2.
    M = sp.eye(3).col_join(-sp.eye(3)).col_join(sp.ones(1, 3))
    rhs = sp.Matrix([1, 1, 1, 0, 0, 0, 2])
    verts = set()
    for rows in combinations(range(7), 3):
        face = M[list(rows), :]
        if face.det():
            vertex = face.inv() * rhs[list(rows), :]
            if all(u <= 0 for u in M * vertex - rhs):
                verts.add(tuple(vertex))
    assert verts == {v for v in product([0, 1], repeat=3) if sum(v) <= 2}
    for vertex in verts:
        B = next(P for P in projections if P * P.T * sp.Matrix(vertex) == sp.Matrix(vertex))
        # Average both signs on unused axes to cancel the associated correlation.
        maps = []
        for signs in product((-1, 1), repeat=2):
            if all(s == -1 or not a for s, a in zip(signs, B.T * sp.Matrix(vertex))):
                maps.append(-b * B * sp.diag(*signs) * B.T / 2)
        assert sum(maps, sp.zeros(3)) / len(maps) == b * sp.diag(*vertex) / 2
    print("Exact Pauli identity, 5th-root moments, plane average and all 7 vertices of (9) OK")
    print("REJECT single-angle auxiliary normals: mixed moment would be I/2 instead of zero")


def rational_parts(expr):
    u = sp.expand(expr)
    B = u.coeff(g)
    A0 = sp.expand(u - g * B)
    return A0, B


def table_ok(p, shift, bins):
    # The paper's two rational endpoints are checked independently of Sturm below.
    x = p.gens[0]
    low, high = Q(22360679774, 10**10), Q(22360679775, 10**10)
    assert low**2 < 5 < high**2
    shifted = sp.Poly(10**6 * p.as_expr().subs(x, x - shift), x)
    for i, L in enumerate(bins):
        c, d = rational_parts(shifted.nth(i))
        assert c.is_Rational and d.is_Rational
        if not all(L <= c + d * j < L + 1 for j in (low, high)):
            return False
    return True


def exact_disk():
    x, y, s, r = sp.symbols("x y s r")
    den = 1 + t * x
    assert 1 - t == Q(3, 8)
    H = sp.Poly((1 - b * x - alpha + ell * x) * den - A * (1 - x * x), x)
    assert H.all_coeffs() == [Q(3081, 16000), -Q(277, 800), Q(779, 5000)]
    assert H.discriminant() == -Q(9271, 80000000)
    bound = -H.discriminant() / (4 * H.LC() * (1 + t))
    assert bound > Q(9, 100000)
    print("Density gap >= ", bound, " > 9/100000", sep="")
    d, kappa = -(1 + g) / 4, (g - 1) / 2
    assert sp.cos(4 * sp.pi / 5) == d and 2 * sp.cos(2 * sp.pi / 5) == kappa
    assert kappa - 2 * d == g
    # Rotate both ways, form the three numerators with common denominator.
    # Reduce even powers only after the reflection symmetry has been checked.
    X = [x, d * x + s * y, d * x - s * y]
    Y = [y, d * y - s * x, d * y + s * x]
    D = [1 + t * u for u in X]
    hnum = [(alpha - ell * u) * di + A * v * v for u, v, di in zip(X, Y, D)]
    num = sum(c * hnum[i] * D[(i + 1) % 3] * D[(i + 2) % 3] for i, c in enumerate([-kappa, 1, 1]))
    e = 1 - d * d
    w = sp.Symbol("w")
    reduced = 0
    for (i, j), coeff in sp.Poly(num, s, y).terms():
        assert i % 2 == j % 2 == 0
        reduced += coeff * e ** (i // 2) * w ** (j // 2)
    U = 1 + t * d * x
    prod = U**2 - t**2 * e * w
    cross = 4 * t * d * e * x * w
    printed = (
        den * (((2 - kappa) * alpha + g * ell * x) * prod + A * (2 * U * (d * d * w + e * x * x) + cross))
        - kappa * A * w * prod
    )
    assert sp.expand(reduced - printed) == 0
    assert sp.expand(reduced - (printed - 2 * A * den * cross)) != 0
    G = sp.Poly(reduced.subs(w, (1 - x * x) * r), r)
    assert G.degree() == 2
    P = [G.eval(0), 2 * G.eval(Q(1, 2)) - (G.eval(0) + G.eval(1)) / 2, G.eval(1)]
    assert sp.expand(G.as_expr() - P[0] * (1 - r) ** 2 - 2 * P[1] * r * (1 - r) - P[2] * r**2) == 0
    print("Both rotated supports give (10) exactly; degree in r = 2")
    # Independent positivity proof on the original x interval. For P=a+sqrt(5)*c
    # use a rational midpoint m with error < eps and |c(x)| <= sum |c_i|.
    m, eps = Q(223606797749979, 10**14), Q(1, 10**14)
    assert (m - eps) ** 2 < 5 < (m + eps) ** 2
    for j, row in enumerate(P):
        a, c = [sp.Poly(u, x, domain=sp.QQ) for u in rational_parts(row)]
        lower = sp.Poly(
            a.as_expr() + m * c.as_expr() - eps * sum(map(abs, c.all_coeffs())) - Q(1, 3000), x, domain=sp.QQ
        )
        assert lower.degree() == 4 and lower.eval(-1) > 0 and lower.eval(1) > 0
        roots = lower.count_roots(-1, 1)
        assert roots == 0
        print(f"P{j}: Sturm roots of rational minorant minus 1/3000 on [-1,1] = {roots}, endpoints positive")
    print("F > 1/3000 throughout disk, second gap >", Q(1, 3000) / (1 + t) ** 3)
    if PINNED is not None:
        proof = (PINNED / "submission/proof.md").read_text()
        parsed = re.findall(r"^\s*([012])&(0\.\d{3})&([-0-9&]+)", proof, re.MULTILINE)
        assert len(parsed) == 3
        for (idx, sh, vals), (ei, esh, ebins) in zip(parsed, PINNED_PROOF_TABLE):
            assert int(idx) == ei and sh == esh and list(map(int, vals.split("&"))) == ebins
    for j, (idx, shift, bins) in enumerate(PINNED_PROOF_TABLE):
        shift = Q(shift)
        bins = list(bins)
        poly = sp.Poly(P[j], x)
        assert int(idx) == j and len(bins) == 5 and poly.degree() == 4
        assert table_ok(poly, shift, bins)
        for i in range(5):
            mutant = bins.copy()
            mutant[i] += 1
            assert not table_ok(poly, shift, mutant)
        L0, L1, L2, L3, L4 = bins
        margin = 4 * L0 * 100000 - (abs(L1) + 1) ** 2
        assert margin > 0
        if j:
            slack = 4 * L4 * (L2 - 100000) - (abs(L3) + 1) ** 2
            assert L4 > 0 and slack > 0
            print(f"Row {j}: discriminant margins {margin}, {slack}")
        else:
            vals = [L2 - 100000 + L3 * q - abs(q) + L4 * q * q for q in (shift - 1, shift + 1)]
            assert L4 < 0 and min(vals) > 0
            print(f"Row 0: discriminant margin {margin}, endpoint lower bounds {vals}")
    # Two explicit counterexamples for perturbed parameters or physical ordering.
    gap = H.eval(Q(9, 10)) / (1 + t * Q(9, 10))
    bad = gap - Q(9, 10000)
    assert bad < 0 < gap
    cosine = kappa / 2
    wrong = sp.radsimp(2 * alpha + 2 * A * cosine**2 / (1 - t * t * (1 - cosine**2)) - kappa * (alpha + A))
    assert sp.expand(wrong) < 0
    print("REJECT all 15 individual table +1 mutations and cross-term sign reversal in (10)")
    print(f"REJECT b=1.111 at rim x=0.9: density gap {gap} -> {bad}")
    print(f"REJECT j+/-1 at (0,1): second gap {float(wrong):.9f} < 0")


# Independent numerical lift, using a ray from the barycenter instead of a
# search over triples. The normals are sorted by their actual azimuth.
TOL = 2e-10
theta = 2 * np.pi * np.arange(5) / 5
circle = np.exp(1j * theta)
z = np.column_stack(((circle**2).real, (circle**2).imag))
order = np.argsort((2 * np.arange(5)) % 5)
assert order.tolist() == [0, 3, 1, 4, 2]
normals = z[order]
Vmat = np.linalg.inv(np.stack((normals, np.roll(normals, -1, axis=0)), axis=1))
planes = np.eye(3)[[[0, 1], [1, 2], [2, 0]]]
N = np.column_stack((circle.real, circle.imag)) @ planes
M = np.column_stack((-circle.imag, circle.real)) @ planes
labels = N.reshape(15, 3)


def check(a, b, tol=TOL):
    err = np.max(np.abs(np.asarray(a) - b))
    assert err < tol, err
    return float(err)


def support(u):
    # Shape (..., 3 planes, 5 normals), in counterclockwise order.
    x0 = np.einsum("pji,...i->...pj", N, u)
    y0 = np.einsum("pji,...i->...pj", M, u)
    assert np.min(1 + 0.625 * x0) >= 0.375 - TOL
    return (0.0732 - 0.1845 * x0 + 0.771 * y0**2 / (1 + 0.625 * x0))[..., order]


def corners(H):
    pairs = np.stack([H, np.roll(H, -1, axis=-1)], axis=-1)
    v = np.einsum("rij,...rj->...ri", Vmat, pairs)
    slack = H[..., None, :] - v @ normals.T
    assert slack.min() > -TOL
    check(slack.min(axis=-2), 0.0)
    tangent = np.column_stack((-normals[:, 1], normals[:, 0]))
    edges = v - np.roll(v, 1, axis=-2)
    lengths = np.sum(edges * tangent, axis=-1)
    formula = (np.roll(H, 1, axis=-1) + np.roll(H, -1, axis=-1) - 2 * np.cos(theta[1]) * H) / np.sin(theta[1])
    check(lengths, formula)
    assert lengths.min() > 0
    return v


def density(u, T):
    f = 1 - 1.11 * (N @ u) - T @ z.T
    assert f.min() > 0.00009
    check(f.mean(axis=1), 1.0)
    check(f.ravel() @ labels / 15, -0.37 * u)
    return f.ravel()


def lift(u, T, p, children):
    assert np.all(p > 0) and np.max(np.linalg.norm(children, axis=1)) <= 1 + TOL
    check(p.sum(), 1.0)
    check(p @ children, u)
    H = support(children)
    avg = np.einsum("i,ipj->pj", p, H)
    assert (support(u) - avg).max() < TOL
    assert (T @ normals.T - support(u)).max() < TOL
    V = corners(H)
    vertices = corners(avg)
    check(np.einsum("i,ipjk->pjk", p, V), vertices)
    weights = np.full((3, 5), 0.2)
    for plane in range(3):
        poly = vertices[plane]
        center = poly.mean(axis=0)
        delta = T[plane] - center
        slack = avg[plane] - normals @ center
        assert slack.min() > 0
        ratio = (normals @ delta) / slack
        j = int(np.argmax(ratio))
        amount = ratio[j]
        assert 0 <= amount <= 1 + TOL
        if amount > 1e-13:
            boundary = center + delta / amount
            edge = poly[j] - poly[j - 1]
            beta = (boundary - poly[j - 1]) @ edge / (edge @ edge)
            assert -TOL <= beta <= 1 + TOL
            weights[plane] *= 1 - amount
            weights[plane, j - 1] += amount * (1 - beta)
            weights[plane, j] += amount * beta
    out = np.einsum("pj,ipjk->ipk", weights, V)
    check(np.einsum("i,ipk->pk", p, out), T)
    assert (out @ normals.T - H).max() < TOL
    return out


def geometry():
    o, zero = np.zeros(3), np.zeros((3, 2))
    # Strict example of (7): support in direction z_0 for the xy plane.
    Y = np.array([[0.0, 1.0, 0.0], [0.0, -1.0, 0.0]])
    v = corners(support(Y))[:, 0, 0].mean(axis=0)
    check(normals[0] @ v, 0.8442)
    assert normals[0] @ v > support(o)[0, 0]
    print("REJECT reverse inclusion (7): split +/-y, support 0.8442 > parent 0.0732")
    # Verify the necessity of label-by-label normalization, even when all
    # averaged moments and hence all individual branch traces are correct.
    bad = np.array([[0.01, 0], [0.0, 0.0], [0.0, 0.0]])
    assert np.all(bad @ normals.T < support(o))
    wrong_sum = 0.5 * density(o, bad) + 0.5 * density(o, bad)
    check(np.max(abs(wrong_sum - density(o, zero))), 0.01)
    print("REJECT future-dependent parent: both child moments pass, per-label conservation misses by 0.01")
    rng = np.random.default_rng(7280)
    cases = [(np.array([0.5, 0.5]), Y)]
    for x in [1.0, -1.0, 0.9, -0.56, -0.86, -0.893]:
        u = np.array([x, np.sqrt(1 - x * x), 0.0])
        cases.append((np.array([1.0]), u[None, :]))
        cases.append((np.array([1e-12, 0.5, 0.5 - 1e-12]), np.tile(u, (3, 1))))
    for n in [2, 3, 5, 12, 32]:
        for _ in range(10):
            U = rng.normal(size=(n, 3))
            U /= np.linalg.norm(U, axis=1, keepdims=True)
            U[::2] *= rng.random((len(U[::2]), 1))
            cases.append((rng.dirichlet(np.ones(n)), U))
    for p, U in cases:
        u = p @ U
        V = corners(support(u))
        for T in [*V.transpose(1, 0, 2), V.mean(axis=1), (V[:, 2] + V[:, 3]) / 2]:
            children = lift(u, T, p, U)
            check(p @ np.stack([density(q, B) for q, B in zip(U, children)]), density(u, T))
    # Follow a long weak-measurement path with a different current split each time.
    u, T = o, zero
    for _ in range(512):
        delta = rng.normal(size=3)
        delta *= 0.06 * (1 - np.linalg.norm(u)) / np.linalg.norm(delta)
        U = np.array([u + delta, u - delta])
        kids = lift(u, T, np.array([0.5, 0.5]), U)
        check((density(U[0], kids[0]) + density(U[1], kids[1])) / 2, density(u, T))
        j = rng.integers(2)
        u, T = U[j], kids[j]
    print(
        f"{len(cases) * 7} lifts from vertices, centers and edges incl. pure/repeated/tiny branches; 512-step path OK"
    )


# Both sides propagate the Choi state FORWARD. For the hidden Bob and for the
# two-party quantum benchmark we instead propagate normalized physical states.
I2 = np.eye(2)
sigma = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
omega = np.outer([1, 0, 0, 1], [1, 0, 0, 1]) / 2


def werner(v):
    singlet = np.array([0, 1, -1, 0])
    return v * np.outer(singlet, singlet) / 2 + (1 - v) * np.eye(4) / 4


def trace(a):
    q = np.trace(a, axis1=-2, axis2=-1)
    assert np.max(abs(q.imag)) < TOL
    return q.real


def step(ops, state):
    return sum(K @ state @ K.conj().T for K in ops)


def reduced(state, d1, d2):
    return np.trace(state.reshape(d1, d2, d1, d2), axis1=0, axis2=2)


def bloch(choi):
    # Reference marginal of (Phi x id)(Omega) is Phi*(I)^T / 2.
    ref = reduced(choi, len(choi) // 2, 2)
    check(trace(ref), 1.0)
    return trace(sigma @ ref.T)


def random_instrument(rng, din, dout, n):
    # Trace-preserving instrument, two unresolved Kraus indices per outcome.
    shape = (2 * n * dout, din)
    q, _ = np.linalg.qr(rng.normal(size=shape) + 1j * rng.normal(size=shape))
    return q.reshape(n, 2, dout, din)


def menu(history, d, rng):
    if not history:
        # The first two instruments have identical POVMs. Outcome 0 in the
        # second applies a bit flip, changing all subsequent z statistics.
        success = np.diag(np.sqrt([0.83, 0.20]))
        failure = np.diag(np.sqrt([0.17, 0.80]))
        for name, op in [("hold", success), ("flip", sigma[0] @ success)]:
            yield name, [[op], [failure], [np.zeros((2, 2))]]
        yield "X", [[(I2 + sign * sigma[0]) / 2] for sign in [1, -1]]
        yield "grow", random_instrument(rng, 2, 3, 3)
    elif len(history) == 1:
        if history[0][0] == "X":
            yield "read", [[(I2 + sign * sigma[0]) / 2] for sign in [1, -1]]
        else:
            yield "read", [[np.outer(row, row)] for row in np.eye(d)]
        yield "mix", random_instrument(rng, d, 2 + 2 * (history[0][1] % 2), 2)
    elif len(history) == 2:
        if history[0][0] == "X" and history[1][0] == "read":
            return  # local stopping at a branch-dependent depth
        if sum(a for _, a in history) % 2:
            yield "finish", random_instrument(rng, d, 2, 3)
        else:
            yield "finish", [[np.outer(row, row)] for row in np.eye(d)]


class Node:
    def __init__(self, ops, choi, mass, law, memory):
        self.ops, self.choi, self.mass = ops, choi, mass
        self.law, self.memory = law, memory
        self.d = len(choi) // 2
        self.u = bloch(choi)
        self.leaf = True


def local_model(alice, v):
    rng = np.random.default_rng(3287 if alice else 7280)
    spin = labels * (v / 0.37)
    hidden = (I2 + np.einsum("ja,axy->jxy", spin, sigma)) / 2
    initial = np.zeros((3, 2)) if alice else hidden
    nodes = {(): Node(None, omega, 1.0, np.ones(15), initial)}
    null_effects = impossible = 0

    def visit(path):
        nonlocal null_effects, impossible
        node = nodes[path]
        for setting, instrument in menu(path, node.d, rng):
            node.leaf = False
            check(sum(k.conj().T @ k for ops in instrument for k in ops), np.eye(node.d))
            parts = [step(np.kron(ops, I2), node.choi) for ops in instrument]
            ref = np.array([trace(part) for part in parts])
            check(ref.sum(), 1.0)
            # Positive maps of trace zero have vanished on every input.
            active = np.where(ref > 1e-14)[0]
            for i in np.where(ref <= 1e-14)[0]:
                check(parts[i], 0.0)
                if not alice:
                    check(step(instrument[i], node.memory), 0.0)
                null_effects += 1
            p = ref[active]
            chosen = [parts[i] / ref[i] for i in active]
            U = np.stack([bloch(c) for c in chosen])
            check(p @ U, node.u)
            if alice:
                newT = lift(node.u, node.memory, p, U)
            total = np.zeros(15)
            for j, i in enumerate(active):
                ops = np.array(instrument[i])
                dout = ops.shape[1]
                if alice:
                    mem = newT[j]
                    kernel = p[j] * density(U[j], mem) / density(node.u, node.memory)
                else:
                    updated = step(ops, node.memory)
                    kernel = trace(updated)
                    dead = kernel < 1e-14
                    if np.any(dead):
                        check(updated[dead], 0.0)
                    impossible += np.count_nonzero(dead & (node.law > 0))
                    kernel[dead] = 0
                    # On a zero-likelihood hidden history use the normalized
                    # reference output, which also vanishes on future null effects.
                    default = np.trace(chosen[j].reshape(dout, 2, dout, 2), axis1=1, axis2=3)
                    mem = np.repeat(default.astype(complex)[None], 15, axis=0)
                    mem[~dead] = updated[~dead] / kernel[~dead, None, None]
                    check(trace(mem), 1.0)
                assert np.min(kernel) >= 0 and np.max(kernel) <= 1 + TOL
                total += kernel
                mass, law = node.mass * p[j], node.law * kernel
                factor = density(U[j], mem) if alice else 1 + spin @ U[j]
                check(law, mass * factor)
                child = path + ((setting, int(i)),)
                nodes[child] = Node(ops, chosen[j], mass, law, mem)
                visit(child)
            # Separate check for every possible next choice at this exact node.
            check(total, 1.0)

    visit(())
    assert null_effects >= 4
    if v == 0.37 and not alice:
        assert impossible > 0
    return nodes, null_effects, impossible


def postselect(Alice, Bob, direct):
    # Condition on a fixed success set of first outcomes. Retain the complete
    # first histories in the mixture and vary the later measurements freely.
    for success in [(0,), (0, 1)]:
        records = [((("grow", i),), (("grow", j),)) for i, j in product(success, repeat=2)]
        prior = np.array([Alice[a].law * Bob[b].law for a, b in records]) / 15
        mass = sum(direct[a, b] for a, b in records)
        assert 0 < mass < 1
        check(prior.sum(), mass)
        posterior = prior / mass
        for sa, sb in product(("read", "mix"), repeat=2):
            model = target = 0.0
            for weights, (a, b) in zip(posterior, records):
                aa, bb = a + ((sa, 0),), b + ((sb, 0),)
                alive = weights > 0
                pa = Alice[aa].law[alive] / Alice[a].law[alive]
                pb = Bob[bb].law[alive] / Bob[b].law[alive]
                model += weights[alive] @ (pa * pb)
                target += direct[aa, bb] / mass
            check(model, target)


def policy_leaves(nodes, side):
    # A recorded outcome chooses the subsequent local measurement.
    def follows(path):
        root = "grow" if side == 0 else "X"
        if path[0][0] != root:
            return False
        choice = ("mix", "read")[(path[0][1] + side) % 2]
        return path[1][0] == choice

    leaves = [h for h, n in nodes.items() if n.leaf and follows(h)]
    check(sum(nodes[h].law for h in leaves), np.ones(15))
    return leaves


def run_trees(v, Alice):
    Bob, nulls, impossible = local_model(False, v)
    direct, states = {}, {}
    worst = cond = reduced_err = shifted = 0.0
    for a, L in Alice.items():
        for bpath, R in Bob.items():
            key = a, bpath
            model = L.law @ R.law / 15
            if not a and not bpath:
                joint, out = 1.0, werner(v)
            else:
                # The benchmark never uses prefix effects or the singlet trace
                # formula. Propagate joint density matrices in both local orders.
                answers = []
                if a:
                    prev = (a[:-1], bpath)
                    answers.append((prev, step(np.kron(L.ops, np.eye(R.d)), states[prev])))
                if bpath:
                    prev = (a, bpath[:-1])
                    answers.append((prev, step(np.kron(np.eye(L.d), R.ops), states[prev])))
                for prev, updated in answers:
                    prob = trace(updated)
                    assert 0 < prob <= 1 + TOL
                    prev_law = Alice[prev[0]].law @ Bob[prev[1]].law / 15
                    cond = max(cond, check(model / prev_law, prob))
                prev, updated = answers[0]
                joint, out = direct[prev] * trace(updated), updated / trace(updated)
                if len(answers) == 2:
                    other, second = answers[1]
                    check(joint, direct[other] * trace(second))
                    check(out, second / trace(second))
            direct[key], states[key] = joint, out
            worst = max(worst, check(joint, model))
            check(joint, L.mass * R.mass * (1 - v * (L.u @ R.u)))
            # Compare the actual conditional reduced Bob memory with the
            # posterior mixture, including all previous disturbances.
            weights = L.law * R.law / (15 * model)
            averaged = np.einsum("i,ijk->jk", weights, R.memory)
            reduced_err = max(reduced_err, check(averaged, reduced(out, L.d, R.d)))
            shifted = max(shifted, abs(joint - L.law @ np.roll(R.law, 1) / 15))
    postselect(Alice, Bob, direct)
    A, B = policy_leaves(Alice, 0), policy_leaves(Bob, 1)
    assert len({len(h) for h in B}) > 1
    check(sum(direct[a, b] for a in A for b in B), 1.0)
    if v == 0.37:
        print(f"Bob: {nulls} zero-effect branches, {impossible} zero transitions from live hidden states")
        hold, flip = (("hold", 0),), (("flip", 0),)
        check(Alice[hold].law, Alice[flip].law)
        check(Alice[hold].u, Alice[flip].u)
        a0, a1 = hold + (("read", 0),), flip + (("read", 0),)
        loss = abs(direct[a0, ()] - direct[a1, ()])
        check(loss, 0.315)
        print(f"REJECT dropping post-measurement flip: same POVM, different next joint prefix by {loss:.3f}")
        assert shifted > 0.01
        print(f"REJECT shifted Bob labels: max error {shifted:.6g}")
    print(
        f"v={v:.8g}: {len(Alice)} x {len(Bob)} = {len(direct)} pairs, max absolute errors"
        f" joint {worst:.2e}, conditional {cond:.2e}, Bob memory {reduced_err:.2e}"
    )
    return len(direct)


def test_instruments():
    Alice, zeros, _ = local_model(True, 0.37)
    dims = sorted({n.d for n in Alice.values()})
    print(f"Alice: {zeros} zero-effect branches; memory dimensions {dims}")
    count = sum(run_trees(v, Alice) for v in (0.37, 0.0, 1 / 3, 0.3656))
    print(f"{count} comparisons OK incl. feedback, stopping, coarse/fine filters and both update orders")


def exact_geometry():
    """Local formulas that make the construction work for arbitrary depth."""
    x, y, q = sp.symbols("x y q", real=True)
    D = 1 + t * x
    assert sp.cancel(y * y / D - (2 * q * y - q * q * D) - (y - q * D) ** 2 / D) == 0
    # The residual is nonnegative and is zero at q=y/D. Taking weighted
    # averages at the parent's q proves Jensen for any finite split or law.
    c, sn = sp.cos(2 * sp.pi / 5), sp.sin(2 * sp.pi / 5)
    left, h, right = sp.symbols("Hminus H Hplus")
    prior = sp.Matrix([[1, 0], [c, -sn]]).inv() * sp.Matrix([h, left])
    following = sp.Matrix([[1, 0], [c, sn]]).inv() * sp.Matrix([h, right])
    diff = following - prior
    assert diff[0] == 0 and sp.simplify(sn * diff[1] - (left + right - 2 * c * h)) == 0
    assert [sp.sign(-sp.sin(2 * j * sp.pi / 5)) for j in range(1, 5)] == [-1, -1, 1, 1]
    assert sp.simplify(sn**2 + c**2 - 1) == 0 and sn > 0
    print("Exact perspective square, tangent lengths and projection signs (-,-,+,+) OK")


def continuous_outcome():
    """Quadrature check only. The measurable-kernel argument is reviewed in README."""
    # Relative to uniform azimuth, K(theta)^2=I+0.8*(cos(theta) X+sin(theta) Y).
    # Integrate the two semicircles separately to test a coarse event exactly
    # known from the first Fourier harmonic. Bob reads X, Alice uses feedback.
    Bob = (I2 + sigma[0]) / 2
    plus = (1 + labels[:, 0]) / 2
    expected = 0.25 - 0.37 * 0.8 / (2 * np.pi)
    for size in [32, 64]:
        nodes, weights = np.polynomial.legendre.leggauss(size)
        angles = np.concatenate((nodes * np.pi / 2, nodes * np.pi / 2 + np.pi))
        p = np.tile(weights / 4, 2)
        states, maps, directions = [], [], []
        for a in angles:
            S = np.cos(a) * sigma[0] + np.sin(a) * sigma[1]
            K = (np.sqrt(1.8) * (I2 + S) + np.sqrt(0.2) * (I2 - S)) / 2
            check(K @ K, I2 + 0.8 * S)
            choi = step([np.kron(K, I2)], omega)
            check(trace(choi), 1.0)
            u = bloch(choi)
            check(u, 0.8 * np.array([np.cos(a), np.sin(a), 0]))
            states.append(choi)
            maps.append(K)
            directions.append(u)
        points = lift(np.zeros(3), np.zeros((3, 2)), p, np.array(directions))
        raw = np.stack([density(u, T) for u, T in zip(directions, points)])
        check(p @ raw, 1.0)
        coarse = p[:size] @ raw[:size] @ plus / 15
        check(coarse, expected)
        error = 0.0
        for i, a in enumerate(angles):
            S = np.sin(2 * a) * sigma[1] + np.cos(2 * a) * sigma[2]
            projectors = [(I2 + sign * S) / 2 for sign in (1, -1)]
            branches = [step([np.kron(P, I2)], states[i]) for P in projectors]
            prob = trace(np.stack(branches))
            U = np.stack([bloch(part / w) for part, w in zip(branches, prob)])
            T = lift(directions[i], points[i], prob, U)
            kernel = prob[:, None] * np.stack([density(u, v) for u, v in zip(U, T)]) / raw[i]
            check(kernel.sum(axis=0), 1.0)
            for j, P in enumerate(projectors):
                model = (raw[i] * kernel[j]) @ plus / 15
                target = trace(step([np.kron(P @ maps[i], Bob)], werner(0.37)))
                error = max(error, check(model, target))
        print(
            f"Azimuth quadrature ({2 * size} nodes): semicircle and Bob +X = {coarse:.12f},"
            f" max feedback density error {error:.2e}"
        )


def mutation_tests():
    """Run mutants as isolated child processes. Leave all submitted files untouched."""
    # Only count an actual failure at the intended assertion as a rejection.
    cases = [
        ("certify", "+ 4 * t * d * e", "- 4 * t * d * e", 39, "reverse (10) cross term"),
        ("certify", "b = Q(111, 100)", "b = Q(1111, 1000)", 40, "increase b"),
        ("trees", "np.cos(2 * a), np.sin(2 * a)", "np.cos(a), np.sin(a)", 53, "single angles"),
        ("trees", "lambda q: pull(adj(br[idx], q))", "lambda q: pull(q)", 105, "drop previous map"),
        ("recompute", ".read_text()", '.read_text().replace("269444", "269445")', 40, "alter paper bin"),
    ]
    for stem, old, new, line, label in cases:
        name = f"submission/{stem}.py"
        src = (PINNED / name).read_text()
        assert src.count(old) == 1
        mutated = src.replace(old, new)
        code = f"__file__={name!r}; exec(compile({mutated!r}, __file__, 'exec'))"
        result = subprocess.run(
            [sys.executable, "-IB", "-c", code], cwd=PINNED, check=False, capture_output=True, text=True
        )
        assert result.returncode == 1 and "AssertionError" in result.stderr.splitlines()[-1], result
        assert f'File "{name}", line {line},' in result.stderr, result.stderr
        print(f"REJECT in-memory mutation ({label}) at {stem}.py:{line}")


def main():
    global PINNED
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser = argparse.ArgumentParser(description="Independent review checks for #3287 (PC-7280).")
    parser.add_argument(
        "--pinned-dir",
        type=Path,
        default=None,
        help="Optional local checkout of DelicateNorman/pc-281-pentagon at commit f9a323bc to verify hashes, replay submitted scripts, and run mutations.",
    )
    args = parser.parse_args()
    if args.pinned_dir is not None:
        PINNED = args.pinned_dir.resolve()
    print(
        "Python",
        sys.version.split()[0],
        "NumPy",
        np.__version__,
        "SymPy",
        sp.__version__,
        "mpmath",
        mpmath.__version__,
    )
    print(" ".join(k + "=" + os.environ[k] for k in THREADS))
    if PINNED is not None:
        integrity()
        reproduce()
    print("Independent exact checks")
    exact_state_and_moments()
    exact_disk()
    exact_geometry()
    print("Independent geometry and causal checks")
    geometry()
    print("Independent adaptive instrument checks")
    test_instruments()
    continuous_outcome()
    if PINNED is not None:
        print("Mutation tests against submitted programs")
        mutation_tests()
    print("PASS: all checks completed")


if __name__ == "__main__":
    main()
