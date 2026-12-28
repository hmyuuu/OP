#!/usr/bin/env python3
"""Photon budgets behind the success probabilities quoted on PC-15463.

Standard library only, one thread, no network, no file access.
Run:  python3 -IBS verify_challenge.py

Exact part (Gaussian / Eisenstein integers and Fractions)
  A. Protocol III.3 of arXiv:2505.16816 for (d, D) = (3,4), (4,4), (5,6):
     every accepted record is a known unitary times a scalar, the total success
     is 2/(dD), and the ancilla holds D-2 photons.
  B. The one-photon qutrit scheme of arXiv:1906.09697: 1/81 and 1/9.
Numerical part
  C. The qutrit row of Table IV of arXiv:2505.16816.
Part C uses double precision and is a cross-check, not a certificate.
"""
if not __debug__:
    raise SystemExit("Run without -O: the checks are assert statements.")

import cmath
import math
from fractions import Fraction as F
from itertools import combinations_with_replacement, product


class Ring:
    """Z[z] with z = i (n=4) or z = exp(i pi/3) (n=6); elements are (a, b) = a + b z."""

    def __init__(self, n):
        assert n in (4, 6)
        self.n, self.t = n, (0 if n == 4 else 1)      # z^2 = t z - 1
        self.pw = [(1, 0)]
        for _ in range(n - 1):
            self.pw.append(self.mul(self.pw[-1], (0, 1)))
        assert self.mul(self.pw[-1], (0, 1)) == (1, 0)

    def mul(self, x, y):
        a, b = x
        c, d = y
        return (a * c - b * d, a * d + b * c + self.t * b * d)

    def conj(self, x):                                # conj(z) = t - z
        return (x[0] + self.t * x[1], -x[1])

    def gram(self, m):
        """m m^dagger, exactly."""
        out = []
        for r in m:
            row = []
            for s in m:
                a = b = 0
                for x, y in zip(r, s):
                    if x != (0, 0) and y != (0, 0):
                        u, v = self.mul(x, self.conj(y))
                        a, b = a + u, b + v
                row.append((a, b))
            out.append(row)
        return out


def ancilla(D):
    """Terms of |A_D>: ports 2..D-1 carry bins 2r, 2r+1, ..., 2r+D-3 (mod D)."""
    return [tuple((j + 2 * r) % D for j in range(D - 2)) for r in range(D // 2)]


def fourier_scheme(d, D, terms):
    """D-port Fourier projection with the given ancilla terms (equal weights).

    Accepted record q: exactly one photon in each time bin b, at output port q[b].
    Returns (exact success probability, photons per term, all records valid).
    Success requires the d x d effect matrix M_q to satisfy M_q M_q^dag = c I.
    Then Bob's state is a known unitary acting on the unknown input, and the
    record has input-independent probability c/d.
    """
    ring = Ring(D)
    photons = {len(t) for t in terms}
    assert len(photons) == 1
    good, paths = True, []
    for t in terms:
        for k0 in range(d):
            for k1 in range(d):
                bins = (k0, k1 ^ 1) + t           # step 2: swap bins (01)(23)... of qudit 1
                if len(bins) == D and len(set(bins)) == D:
                    port = [0] * D
                    for p, b in enumerate(bins):
                        port[b] = p
                    paths.append((k0, k1, port))
    if not paths:
        return F(0), photons.pop(), False
    norm = F(1, len(terms) * D ** D)                  # |ancilla weight|^2 |1/sqrt D|^(2D)
    total = F(0)
    for q in product(range(D), repeat=D):
        m = [[(0, 0)] * d for _ in range(d)]
        for k0, k1, port in paths:
            z = ring.pw[sum(p * x for p, x in zip(port, q)) % D]
            m[k0][k1] = (m[k0][k1][0] + z[0], m[k0][k1][1] + z[1])
        g = ring.gram(m)
        c = g[0][0][0]
        if c > 0 and all(g[i][j] == ((c, 0) if i == j else (0, 0))
                         for i in range(d) for j in range(d)):
            total += norm * c / d
        else:
            good = False
    return total, photons.pop(), good


def luo_qutrit():
    """One ancilla photon in (|0>+|1>+|2>)/sqrt3, three-port Fourier transform.

    M M^dag has eigenvalues (1,1,4)*scale.  Filtering to the smallest one with one
    extra vacuum mode leaves a maximally entangled projection, so the heralded
    probability of a record is scale/3.
    """
    ring, scale = Ring(6), F(1, 3 * 27)
    all_ports = same_port = F(0)
    for q in product(range(3), repeat=3):
        m = [[(0, 0)] * 3 for _ in range(3)]
        for k0, k1, kx in product(range(3), repeat=3):
            if len({k0, k1, kx}) == 3:
                m[k0][k1] = ring.pw[2 * (q[k1] + 2 * q[kx]) % 6]
        g = ring.gram(m)
        # shift by 1: rank one with trace 3  <=>  eigenvalues 1, 1, 4
        h = [[(g[i][j][0] - (i == j), g[i][j][1]) for j in range(3)] for i in range(3)]
        assert sum(h[i][i][0] for i in range(3)) == 3
        for i, j, k, l in product(range(3), repeat=4):
            assert ring.mul(h[i][j], h[k][l]) == ring.mul(h[i][l], h[k][j])
        all_ports += scale / 3
        if len(set(q)) == 1:
            same_port += scale / 3
    return same_port, all_ports


def permanent(a):
    n, cur = len(a), {0: 1 + 0j}
    for row in a:
        nxt = {}
        for mask, v in cur.items():
            for j in range(n):
                if not mask >> j & 1:
                    nxt[mask | 1 << j] = nxt.get(mask | 1 << j, 0) + v * row[j]
        cur = nxt
    return cur[(1 << n) - 1]


def smallest_eig(m):
    """Smallest eigenvalue of the 3x3 Hermitian matrix m m^dag (trigonometric formula)."""
    g = [[sum(m[i][k] * m[j][k].conjugate() for k in range(3)) for j in range(3)] for i in range(3)]
    q = sum(g[i][i].real for i in range(3)) / 3
    b = [[g[i][j] - (q if i == j else 0) for j in range(3)] for i in range(3)]
    p2 = sum(abs(b[i][j]) ** 2 for i in range(3) for j in range(3))
    if p2 < 1e-28:
        return max(q, 0.0)
    p = math.sqrt(p2 / 6)
    det = (b[0][0] * (b[1][1] * b[2][2] - b[1][2] * b[2][1])
           - b[0][1] * (b[1][0] * b[2][2] - b[1][2] * b[2][0])
           + b[0][2] * (b[1][0] * b[2][1] - b[1][1] * b[2][0])).real
    phi = math.acos(max(-1.0, min(1.0, det / (2 * p ** 3)))) / 3
    return max(q + 2 * p * math.cos(phi + 2 * math.pi / 3), 0.0)


def ztl_qutrit(r):
    """Fig. 10 circuit: r photons in mode 0, two qutrits in modes 1-3 and 4-6 (reversed), F_7."""
    u = [[cmath.exp(2j * math.pi * a * b / 7) / math.sqrt(7) for b in range(7)] for a in range(7)]
    total = weight = 0.0
    for out in combinations_with_replacement(range(7), r + 2):
        occ = math.factorial(r) * math.prod(math.factorial(out.count(x)) for x in set(out))
        m = [[permanent([[u[o][c] for c in [0] * r + [1 + i, 6 - j]] for o in out]) / math.sqrt(occ)
              for j in range(3)] for i in range(3)]
        total += smallest_eig(m) / 3
        weight += sum(abs(x) ** 2 for row in m for x in row) / 9
    assert abs(weight - 1) < 1e-10                    # all records sum to probability one
    return total


def reaches_minimum(d, photons):
    return photons == d - 2


def main():
    print("A. Protocol III.3 of arXiv:2505.16816, exact")
    got = {}
    for d, D in ((3, 4), (4, 4), (5, 6)):
        p, k, good = fourier_scheme(d, D, ancilla(D))
        assert good and p == F(2, d * D) and k == D - 2
        got[d] = (p, k)
        print(f"   d={d}: success {p}, ancilla photons {k}, minimum d-2 = {d - 2}, "
              f"at minimum: {reaches_minimum(d, k)}")
    assert {d: p for d, (p, _) in got.items()} == {3: F(1, 6), 4: F(1, 8), 5: F(1, 15)}
    assert [reaches_minimum(d, got[d][1]) for d in (3, 4, 5)] == [False, True, False]

    print("B. One-photon qutrit scheme of arXiv:1906.09697, exact")
    same, full = luo_qutrit()
    assert (same, full) == (F(1, 81), F(1, 9))
    print(f"   same-port records {same}; all records with feed-forward {full}")

    print("C. Qutrit row of Table IV of arXiv:2505.16816, double precision")
    table = {1: "0.116", 2: "0.116", 3: "0.109", 4: "0.140", 5: "0.136"}
    val = {r: ztl_qutrit(r) for r in table}
    for r in table:
        print(f"   r={r}: computed {val[r]:.6f}, printed {table[r]}")
        assert abs(val[r] - float(table[r])) < 0.001
    assert F(1, 9) < val[1] < F(1, 6)
    print(f"   listed two-photon value / best cited one-photon value = {1 / 6 / val[1]:.3f}")

    print("D. Negative controls (each must fail)")
    # one ancilla term removed: the qutrit effect loses rank, no record is accepted
    p, _, good = fourier_scheme(3, 4, ancilla(4)[:1])
    assert not good and p == 0
    print("   qutrit ancilla with one term removed: rejected, success", p)
    # ancilla photon of the last port removed: k = d-2 in the same circuit
    for d, D in ((3, 4), (5, 6)):
        p, k, good = fourier_scheme(d, D, [t[:-1] for t in ancilla(D)])
        assert k == d - 2 and not good and p == 0
        print(f"   d={d}, same circuit with only d-2 = {k} photons: rejected, success {p}")
    # the card's reading, taken literally
    try:
        assert all(reaches_minimum(d, got[d][1]) for d in (3, 4, 5))
    except AssertionError:
        print("   'the listed values for d = 3, 4, 5 all use d-2 photons': false")
    else:
        raise SystemExit("negative control did not fail")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
