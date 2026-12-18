#!/usr/bin/env python3
"""PC-11808: check every design in submission/, the negative control in controls/, and the comparison
with the 2p+1 construction of Physics Commons issue #2999.

Standard library only. Run from any directory:

    python3 -IS verify_all.py           # about 20 seconds

A map f: A -> B (A, B finite abelian groups, given as lists of cyclic orders) defines n + 1 bases of C^A,
d = |A|, n = |B| (Roy-Scott 2007, Theorem 4.2):
    basis 0:    the standard basis, probability 1/(d+1);
    basis beta: v_{beta,alpha}(x) = alpha(x) beta(f(x)) / sqrt(d), alpha in the dual of A,
                one basis for each character beta of B, probability d/((d+1) n) each.
Each vector gets weight (basis probability)/d. The weights sum to 1.

Stages for each map (proof.md, Sections 2-3):
  1 EXACT  d1u: for every a != 0, x -> f(x+a) - f(x) is injective.
  2 EXACT  additive energy E of the graph of f, then the frame potential
           Phi = (3d + E) / (d^2 (d+1)^2) as a Fraction. The design equation holds if and only if
           Phi = 2/(d(d+1)) (Roy-Scott Theorem 2.3). This is the case if and only if E = 2d^2 - d.
  3 FLOAT  character sums S(gamma, delta) = sum_x gamma(x) delta(f(x)): checks sum |S|^4 = d n E,
           Parseval, and that the n + 1 bases are pairwise different (|S| < d whenever delta != 0).
  4 FLOAT  frame potential and orthonormality computed directly from all (n+1) d vectors.
Comparison stage: the 2p+1 construction of #2999 (floating-point frame potential).
"""
import cmath
import itertools
import json
import math
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent

# Expected outcome for every input file: (valid, number of bases).
EXPECTED = {
    "submission/d14_Z20.json": (True, 21),
    "submission/d20_F31_cyclotomic.json": (True, 32),
    "submission/d20_Z31_antiperiodic.json": (True, 32),
    "submission/d20_Z31_v2.json": (True, 32),
    "submission/d21_Z31_even.json": (True, 32),
    "submission/d33_F61_cyclotomic.json": (True, 62),
    "submission/d34_F79_cyclotomic.json": (True, 80),
    "submission/d38_F97_cyclotomic.json": (True, 98),
    "controls/d14_Z20_one_value_changed.json": (False, 21),
}
# #2999 construction: (d, p) -> (valid, number of bases). p = d - 1 is the reviewer's extension.
EXPECTED_2999 = {
    (20, 23): (True, 47), (20, 19): (True, 39), (21, 23): (True, 47), (33, 37): (True, 75),
    (34, 37): (True, 75), (38, 41): (True, 83), (38, 37): (True, 75),
    (33, 31): (False, 63),  # negative control: p < d
}
FLOAT_TOL = 1e-10


def is_prime_power(m):
    if m < 2:
        return False
    for p in range(2, m + 1):
        if m % p == 0:
            while m % p == 0:
                m //= p
            return m == 1
    return False


def elements(ns):
    return [tuple(t) for t in itertools.product(*[range(n) for n in ns])]


def add(x, y, ns):
    return tuple((a + b) % n for a, b, n in zip(x, y, ns))


def sub(x, y, ns):
    return tuple((a - b) % n for a, b, n in zip(x, y, ns))


def character_table(ns):
    """Pairing <k, x> = sum k_i x_i / n_i = t / L (mod 1), L = lcm(ns). Returns (L, scale, roots)."""
    L = 1
    for n in ns:
        L = L * n // math.gcd(L, n)
    scale = [L // n for n in ns]
    roots = [cmath.exp(2j * math.pi * t / L) for t in range(L)]
    return L, scale, roots


def pairing(k, x, L, scale):
    return sum(a * b * s for a, b, s in zip(k, x, scale)) % L


def stage1_d1u(EA, A, B, F):
    idx = {e: i for i, e in enumerate(EA)}
    for a in EA[1:]:
        seen = set()
        for x in EA:
            v = sub(F[idx[add(x, a, A)]], F[idx[x]], B)
            if v in seen:
                return False
            seen.add(v)
    return True


def stage2_energy(EA, A, B, F):
    r = Counter()
    for i, x in enumerate(EA):
        for j, y in enumerate(EA):
            r[(add(x, y, A), add(F[i], F[j], B))] += 1
    return sum(v * v for v in r.values())


def stage3_character_sums(EA, EB, A, B, F):
    d, n = len(EA), len(EB)
    LA, sA, rA = character_table(A)
    LB, sB, rB = character_table(B)
    gam = [[rA[pairing(g, x, LA, sA)] for x in EA] for g in EA]  # gam[g][x] = gamma_g(x)
    S4, parseval_err, max_off = 0.0, 0.0, 0.0
    for di, delta in enumerate(EB):
        u = [rB[pairing(delta, fx, LB, sB)] for fx in F]  # delta(f(x))
        p2 = 0.0
        for g in range(d):
            s = sum(a * b for a, b in zip(gam[g], u))
            m2 = (s * s.conjugate()).real
            p2 += m2
            S4 += m2 * m2
            if di > 0:
                max_off = max(max_off, math.sqrt(m2) / d)
        parseval_err = max(parseval_err, abs(p2 - d * d) / (d * d))
    return S4, parseval_err, max_off


def stage4_direct(EA, EB, A, B, F):
    """Frame potential sum_{k,l} w_k w_l |<v_k, v_l>|^4 from the explicit vectors."""
    d, n = len(EA), len(EB)
    LA, sA, rA = character_table(A)
    LB, sB, rB = character_table(B)
    inv = 1 / math.sqrt(d)
    vecs, wts, basis_of = [], [], []
    for x in range(d):
        vecs.append([1.0 + 0j if y == x else 0j for y in range(d)])
        wts.append(1 / (d * (d + 1)))
        basis_of.append(0)
    for bi, beta in enumerate(EB):
        bf = [rB[pairing(beta, fx, LB, sB)] for fx in F]
        for alpha in EA:
            vecs.append([rA[pairing(alpha, x, LA, sA)] * bf[i] * inv for i, x in enumerate(EA)])
            wts.append(1 / ((d + 1) * n))
            basis_of.append(bi + 1)
    conj = [[z.conjugate() for z in v] for v in vecs]
    N = len(vecs)
    phi, ortho = 0.0, 0.0
    for k in range(N):
        ck, wk = conj[k], wts[k]
        for l in range(k, N):
            ip = sum(a * b for a, b in zip(ck, vecs[l]))
            m2 = (ip * ip.conjugate()).real
            term = wk * wts[l] * m2 * m2
            phi += term if l == k else 2 * term
            if basis_of[k] == basis_of[l]:
                ortho = max(ortho, abs(ip - (1.0 if k == l else 0.0)))
    return phi, ortho, sum(wts)


def check_map(rel):
    data = json.loads((HERE / rel).read_text())
    A, B = list(data["A"]), list(data["B"])
    F = [tuple(v) for v in data["f"]]
    EA, EB = elements(A), elements(B)
    d, n = len(EA), len(EB)
    assert len(F) == d and all(len(v) == len(B) and all(0 <= c < m for c, m in zip(v, B)) for v in F)
    t0 = time.time()
    out = {"file": rel, "d": d, "A": A, "B": B, "bases": n + 1,
           "d_prime_power": is_prime_power(d), "d+1_prime_power": is_prime_power(d + 1)}
    out["d1u"] = stage1_d1u(EA, A, B, F)
    E = stage2_energy(EA, A, B, F)
    phi = Fraction(3 * d + E, d * d * (d + 1) ** 2)
    target = Fraction(2, d * (d + 1))
    out["energy"] = E
    out["energy_trivial"] = 2 * d * d - d
    out["frame_potential_minus_bound"] = str(phi - target)
    out["design_exact"] = phi == target
    S4, parseval_err, max_off = stage3_character_sums(EA, EB, A, B, F)
    out["charsum_rel_err"] = abs(S4 - d * n * E) / (d * n * E)
    out["parseval_rel_err"] = parseval_err
    out["max_overlap_between_twisted_bases"] = round(max_off, 6)  # < 1: all bases different
    out["bases_distinct"] = max_off < 1 - 1e-6
    phi_num, ortho, wsum = stage4_direct(EA, EB, A, B, F)
    out["direct_frame_potential_rel_gap"] = (phi_num - float(target)) / float(target)
    out["direct_orthonormality_err"] = ortho
    out["weights_sum"] = wsum
    direct_ok = abs(out["direct_frame_potential_rel_gap"]) < FLOAT_TOL and ortho < 1e-9
    floats_ok = out["charsum_rel_err"] < FLOAT_TOL and parseval_err < FLOAT_TOL
    out["valid"] = out["d1u"] and out["design_exact"] and floats_ok and out["bases_distinct"] and direct_ok
    # The exact stages must agree with each other (Sidon graph <=> E = 2d^2 - d <=> d1u).
    assert out["d1u"] == (E == 2 * d * d - d) == out["design_exact"], "exact stages disagree"
    assert direct_ok == out["design_exact"], "direct check disagrees with the exact check"
    out["seconds"] = round(time.time() - t0, 2)
    return out


def check_2999(d, p):
    """Standard basis (prob. 1/(d+1)) plus 2p bases U_t(j,l) = exp(2 pi i (jl/d + t j^2/p + t j/(2d)))/sqrt(d)."""
    L = 2 * d * p
    roots = [cmath.exp(2j * math.pi * t / L) for t in range(L)]
    w0, w1 = Fraction(1, d * (d + 1)), Fraction(1, (d + 1) * 2 * p)
    exact_part = d * w0 * w0 + 2 * (d * 2 * p * d) * w0 * w1 / (d * d)  # std-std and std-Fourier terms
    ff = 0.0
    for k in range(-(2 * p - 1), 2 * p):  # k = s - t, multiplicity 2p - |k|
        for delta in range(d):            # delta = l' - l (mod d)
            s = sum(roots[(2 * p * j * delta + 2 * d * k * j * j + p * k * j) % L] for j in range(d)) / d
            m2 = (s * s.conjugate()).real
            ff += (2 * p - abs(k)) * d * m2 * m2
    phi = float(exact_part) + float(w1 * w1) * ff
    target = 2 / (d * (d + 1))
    gap = (phi - target) / target
    return {"d": d, "p": p, "bases": 2 * p + 1, "frame_potential_rel_gap": gap, "valid": abs(gap) < FLOAT_TOL}


def main():
    print("PC-11808 verify_all.py  (python %s)" % sys.version.split()[0])
    failures = []
    print("\n## Designs from d1u maps (Roy-Scott Theorem 4.2)")
    for rel, (want_valid, want_bases) in EXPECTED.items():
        r = check_map(rel)
        print(json.dumps(r))
        if r["valid"] != want_valid or r["bases"] != want_bases:
            failures.append(rel)
    print("\n## Comparison: 2p+1 construction of Physics Commons #2999")
    for (d, p), (want_valid, want_bases) in EXPECTED_2999.items():
        r = check_2999(d, p)
        print(json.dumps(r))
        if r["valid"] != want_valid or r["bases"] != want_bases:
            failures.append("2999 d=%d p=%d" % (d, p))
    print("\n## Summary")
    print("new upper bounds: m(20) <= 32, m(21) <= 32, m(33) <= 62 (neither d nor d+1 a prime power)")
    if failures:
        print("FAIL:", failures)
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
