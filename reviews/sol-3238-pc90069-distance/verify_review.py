#!/usr/bin/env python3
"""Offline exact checks for Physics Commons #3238. Python 3.10+, stdlib only."""

from collections import Counter
from functools import reduce
from hashlib import sha256
from itertools import combinations
import json
from operator import xor
from pathlib import Path

BASE = Path(__file__).resolve().parent
P, N, M = 127, 1270, 508
MATRIX_SHA = "704e0604304a228f094e4881c16c3303ffa275f77415e6c0a5045543457b3bc5"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def frozen(filename, digest):
    data = (BASE / "inputs" / filename).read_bytes()
    require(sha256(data).hexdigest() == digest, f"changed input {filename}")
    return json.loads(data)


def read_inputs():
    code = frozen("code7.json", "4b2165611b7dbd049880c12cfea8dc6622e4179a0fedd2d9f777569ab8b3a4a2")
    original = frozen("cpm-P127.json", "a0b3657138b9619e3e2927d9b449b61fc0f0a28872a9c3e2f4f289ea4be62580")
    result = frozen("agentqed-result-code7.json", "1defb0ec72ccb4f0f63d6d313ddfedf849a1cf55ec5fd2d4ac714c05cbb3a9da")
    cert = json.loads((BASE / "pinned/submission/certificate.json").read_bytes())
    require(code["name"] == result["label"] == cert["code_name"] == "code7", "wrong code")
    require(cert["problem"] == "PC-90069" and cert["circulant_size_P"] == P, "wrong problem")
    require(cert["n"] == code["n"] == original["n"] == N and cert["m_checks"] == M, "shape")
    checks = {key: code[key] for key in ("hx", "hz")}
    encoded = json.dumps(checks, separators=(",", ":")).encode("ascii")
    require(sha256(encoded).hexdigest() == MATRIX_SHA == cert["canonical_hx_hz_sha256"], "matrix hash")
    for key, side in (("hx", "X"), ("hz", "Z")):
        rows = code[key]
        require(rows == original[key] and len(rows) == M, f"frozen {key} differs")
        # Recover all shifts from the frozen supports, independently of the certificate.
        exponents = []
        for start in range(0, M, P):
            exponents.append([q % P for q in rows[start]])
            for i, row in enumerate(rows[start:start+P]):
                require([q // P for q in row] == list(range(10)), "column blocks")
                require([(q - i) % P for q in row] == exponents[-1], "circulant")
        require(exponents == cert["exponents_" + side], f"{key} exponent mismatch")
    for x in cert["exponents_X"]:
        for z in cert["exponents_Z"]:
            counts = Counter((a - b) % P for a, b in zip(x, z))
            require(sorted(counts.values()) == [2] * 5, "pair partition")
    return code, cert, result


def bits(support):
    return sum(1 << q for q in support)  # caller checks distinct coordinates


def rank(rows):
    """Insert rows into a triangular binary basis, pivoting at the highest set bit."""
    basis = {}
    for v in rows:
        while v:
            pivot = v.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = v
                break
            v ^= basis[pivot]
    return len(basis)


def syndrome_weight(v, checks):
    return sum((v & row).bit_count() % 2 for row in checks)


def inspect_matrix(rows, cycle):
    # A pair of qubits repeated across rows is precisely a 4-cycle.
    pairs = set()
    for row in rows:
        for pair in combinations(row, 2):
            require(pair not in pairs, "4-cycle")
            pairs.add(pair)
    # Alternating check, qubit, check, qubit, check, qubit, then back to start.
    rs, qs = cycle[::2], cycle[1::2]
    require(len(set(rs)) == len(set(qs)) == 3, "degenerate cycle")
    for i, r in enumerate(rs):
        require(qs[i-1] in rows[r] and qs[i] in rows[r], "missing cycle edge")
    masks = list(map(bits, rows))
    for start in range(0, M, P):
        require(reduce(xor, masks[start:start+P]) == (1 << N) - 1, "all-ones sum")
    return masks


def symmetry(code, iso):
    def expand(blocks, offsets):
        return [P * b + (iso["m"] * i + shift) % P
                for b, shift in zip(blocks, offsets, strict=True) for i in range(P)]

    r = expand(iso["row_perm"], [-t for t in iso["t_r"]])
    q = expand(iso["col_perm"], iso["s_c"])
    require(sorted(r) == list(range(M)) and sorted(q) == list(range(N)), "bijections")
    require(all(q[q[j]] == j for j in range(N)), "qubit involution")
    for i, row in enumerate(code["hz"]):
        require(sorted(q[j] for j in row) == code["hx"][r[i]], f"row relation at {i}")
    return q


class Rejected(ValueError):
    """A witness failed one specific test."""


def logical(support, weight, checks, stabilizers):
    if any(type(q) is not int or not 0 <= q < N for q in support):
        raise Rejected("index")
    if len(set(support)) != len(support):
        raise Rejected("duplicate")
    v = bits(support)
    if v.bit_count() != weight:
        raise Rejected("weight")
    if syndrome_weight(v, checks):
        raise Rejected("syndrome")
    augmented = rank([*stabilizers, v])
    if augmented != rank(stabilizers) + 1:
        raise Rejected("stabilizer")
    return augmented


def negative_controls(support, checks, stabilizers, rows):
    # Each block consists of disjoint rows. The sum of five is a weight-50
    # stabilizer that passes both the weight and the opposite-syndrome tests.
    new = next(q for q in range(N) if q not in support)
    cases = [
        ("syndrome", [new, *support[1:]]),
        ("stabilizer", [q for row in rows[:5] for q in row]),
        ("weight", support[1:]),
        ("duplicate", [support[1], *support[1:]]),
        ("index", [N, *support[1:]]),
    ]
    for reason, bad in cases:
        try:
            logical(bad, 50, checks, stabilizers)
        except Rejected as exc:
            require(str(exc) == reason, f"expected {reason}, got {exc}")
        else:
            raise ValueError(f"accepted bad witness ({reason})")


def shift(support):
    return {q // P * P + (q + 1) % P for q in support}


def main():
    code, cert, result = read_inputs()
    print(f"Frozen 508x1270 checks agree with both exponent arrays. SHA-256 {MATRIX_SHA}")
    hx = inspect_matrix(code["hx"], (0, 0, 127, 1128, 284, 127))
    hz = inspect_matrix(code["hz"], (0, 0, 127, 743, 269, 870))
    require(all(syndrome_weight(row, hz) == 0 for row in hx), "CSS commutation")
    rx, rz = rank(hx), rank(hz)
    require(rx == rz == 505 and N - rx - rz == cert["k"] == 260, "CSS dimension")
    print("HX HZ^T = 0, ranks (505, 505), k = 260, both kernels even, girths (6, 6)")
    q = symmetry(code, cert["x_z_isomorphism"])
    x, z = cert["x_logical_witness_50"], cert["z_logical_witness_50"]
    alt = cert["x_logical_witness_52_alt"]
    w = result["witness"]
    require(w["sector"] == "Z" and w["weight"] == result["agent_result"]["d_upper"] == 48,
            "wrong prior result")
    prior = w["support"]
    old = code["meta"]["witnesses"]["X"][0]
    for label, support, weight, checks, stabs in [
        ("submission X", x, 50, hz, hx),
        ("submission Z", z, 50, hx, hz),
        ("alternative X", alt, 52, hz, hx),
        ("Kasai input X", old, 70, hz, hx),
        ("AgentQED result Z", prior, 48, hx, hz),
        ("permuted AgentQED X", [q[j] for j in prior], 48, hz, hx),
    ]:
        augmented = logical(support, weight, checks, stabs)
        print(f"{label}: weight {weight}, syndrome weight 0, rank 505 -> {augmented}")
    require({q[j] for j in x} == set(z), "witness map")
    print("HX[r,q] = HZ, q^2 = id, q(v_X) = v_Z")
    # A single shared qubit with an opposite kernel vector also rules out row membership.
    require(shift(prior).intersection(x) == {631} and shift(z).intersection(alt) == {418},
            "odd-overlap checks")
    print("Odd overlaps: X50 with shifted Z48 at 631, X52 with shifted Z50 at 418")
    negative_controls(x, hz, hx, code["hx"])
    negative_controls(z, hx, hz, code["hz"])
    print("Rejected 5/5 controls on each side (syndrome, stabilizer, weight, duplicate, index)")
    print("PASS")


if __name__ == "__main__":
    main()
