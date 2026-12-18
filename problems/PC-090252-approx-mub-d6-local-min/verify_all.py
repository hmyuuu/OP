#!/usr/bin/env python3
"""Independent PC-90252 verifier. Default needs only Python, mpmath and the JSON.

--proof runs the accompanying exact arithmetic checks.
--official also runs the unchanged pinned checker, which requires NumPy.
--require-record exits nonzero unless the strict decimal cutoff is beaten.
"""

import argparse
import copy
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
BENCH = "approx-mub-coherence-v1"
ID = "easy_d6_k4"
REF = HERE / "orbit_reference.json"
PIN = "7890cdfa42bc554f8d438a0cc832273fa0311e89"
REPO = HERE / "approx-mub-coherence"
TIERS = [
    "submissions/" + x + ".json"
    for x in ("L0_haar", "L1_baseline", "L2_challenger", "L3_challenger")
]


def need(test, why):
    if not test:
        raise ValueError(why)


def reject(s):
    raise ValueError("forbidden JSON number " + s)


def unique(items):
    obj = dict(items)
    need(len(obj) == len(items), "duplicate JSON key")
    return obj


def read(path):
    need(path.is_file() and not path.is_symlink(), "regular file required")
    need(path.stat().st_size <= 10 * 2**20, "too large")
    return json.loads(
        path.read_text("utf-8"),
        parse_float=mp.mpf,
        parse_constant=reject,
        object_pairs_hook=unique,
    )


def unpack(data):
    need(data["benchmark"] == BENCH, "benchmark")
    ins = data["instances"]
    need(set(ins) == {ID, "med_d10_k4", "hard_d12_k6"}, "instance keys")
    u = ins[ID]
    need((u["dimension"], u["num_bases"]) == (6, 4), "dimension")
    need(type(u["include_standard_basis"]) is bool, "standard basis flag")
    U = [mp.eye(6)] if u["include_standard_basis"] else []

    def size(a, n):
        need(type(a) is list and len(a) == n, "shape")
        return a

    for b in size(u["bases"], 4 - len(U)):
        M = mp.matrix(6)
        for j, col in enumerate(size(b, 6)):
            for i, p in enumerate(size(col, 6)):
                x, y = size(p, 2)
                need(
                    all(type(h) in (int, mp.mpf) and mp.isfinite(h) for h in (x, y)),
                    "finite numeric entries",
                )
                M[i, j] = mp.mpc(x, y)
        U.append(M)
    return U


def exact_c():
    return (1 + mp.sqrt(33)) / 16


def construct():
    c = exact_c()
    a = mp.sqrt(3)
    s = (1 - c) / a
    w = (-1 + 1j * a) / 2

    def gram(j):
        M = mp.matrix(6)
        D = ((c, s), (-s, c))
        for p in range(6):
            for q in range(6):
                i, l = p % 2, q % 2
                d = (q // 2 - p // 2) % 3
                z = c * w**j * ((1, -1j), (-1j, -1))[i][l]
                M[p, q] = (D[i][l], z, -mp.conj(z))[d]
        return M

    B, G, Cstar = map(gram, (1, 2, 3))
    H = mp.matrix(6)
    eta0 = (-2 * c + 1j * s) / mp.sqrt(1 - c * c)
    eta1 = (a * s - c - 1j * (s + a * c)) / (2 * mp.sqrt(s * s + c * c))
    for j in range(3):
        for k in range(3):
            for p in range(2):
                for q in range(2):
                    H[2 * j + p, 2 * k + q] = (
                        w ** (j * k)
                        * ((-1) ** q * (eta0, eta1, eta0)[k]) ** p
                        / mp.sqrt(6)
                    )
    need(max(map(abs, B * G * Cstar - mp.eye(6))) < 1000 * mp.eps, "cyclic product")
    return [mp.eye(6), B, Cstar.H, H]


def evaluate(U):
    err = mp.mpf(0)
    vals = []
    for a, A in enumerate(U):
        for b in range(a, len(U)):
            B = U[b]
            for j in range(6):
                for k in range(6):
                    z = mp.fsum(mp.conj(A[i, j]) * B[i, k] for i in range(6))
                    if a == b:
                        err = max(err, abs(z - int(j == k)))
                    else:
                        vals.append(abs(z))
    need(err <= mp.mpf("1e-14"), "unitarity limit exceeded")
    return max(vals), err, vals


def record(mu):
    need(mu < mp.mpf("0.421535"), "strict cutoff not beaten")


def reference(data):
    mu, err, vals = evaluate(unpack(data))
    c = exact_c()
    targets = sorted([(1 - c) / mp.sqrt(3)] * 18 + [1 / mp.sqrt(6)] * 108 + [c] * 90)
    need(
        max(abs(x - y) for x, y in zip(sorted(vals), targets)) < mp.mpf("1e-45"),
        "unexpected overlap spectrum",
    )
    return mu, err


def controls(data, mu):
    def rejected(name, expected, action):
        try:
            action()
        except ValueError as e:
            need(expected in str(e), "wrong rejection reason")
            print("Negative control rejected:", name, "-", e)
        else:
            raise ValueError("control should fail: " + name)

    d = copy.deepcopy(data)
    b = d["instances"][ID]["bases"]
    b[0][0][0][0] += mp.mpf("1e-6")
    rejected("corrupted entry", "unitarity", lambda: reference(d))
    b[0] = b[1]
    rejected("repeated unitary basis", "spectrum", lambda: reference(d))
    b[0] = []
    rejected("missing columns", "shape", lambda: reference(d))
    with tempfile.TemporaryDirectory() as td:
        dup_path = Path(td) / "dup.json"
        dup_path.write_text('{"a":1,"a":2}', encoding="utf-8")
        rejected("duplicate key", "duplicate", lambda: read(dup_path))
        nan_path = Path(td) / "nan.json"
        nan_path.write_text("[NaN]", encoding="utf-8")
        rejected("non-finite", "forbidden", lambda: read(nan_path))
    rejected("rounding to 6 decimals", "strict cutoff", lambda: record(mu))


def official(path):
    need(
        subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=REPO, text=True
        ).strip()
        == PIN,
        "commit",
    )
    for line in (REPO / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split()
        need(
            hashlib.sha256((REPO / name).read_bytes()).hexdigest() == digest,
            "checksum " + name,
        )
    print("Pinned repository", PIN, "manifest OK")
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
    )

    def run(*files, expect=True):
        args = [sys.executable, "check.py", *files, "--mpmath", "--tol", "1e-14"]
        p = subprocess.run(
            args, check=False, cwd=REPO, env=env, text=True, capture_output=True
        )
        need(p.returncode == (0 if expect else 1), p.stderr or p.stdout[:1000])
        r = json.loads(p.stdout)
        need(r["valid"] is expect, "unexpected checker verdict")
        return r

    ladder = run("--ladder", *TIERS)
    need(ladder["strictly_monotonic"], "failed ladder")
    print("Official L0–L3 ladder strictly monotone on all three instances")
    trial = run(str(path.resolve()))
    for row in ladder["tiers"] + [trial]:
        d = row["instances"][ID]
        mpd = d["mpmath"]
        print(
            Path(row["file"]).name,
            "numpy mu",
            d["mu"],
            "err",
            d["max_unitarity_err"],
            "mpmath",
            mpd["dps"],
            "mu",
            mpd["mpmath_mu"],
            "err",
            mpd["mpmath_max_unitarity_err"],
        )
    need(
        abs(trial["instances"][ID]["mu"] - float(exact_c())) < 1e-14,
        "official disagreement",
    )
    # A deliberate ladder negative control. The checker demands decreases even
    # in the two auxiliary instances, which are outside PC-90252.
    old = read(REPO / TIERS[-1])["instances"]
    new = read(path)["instances"]
    need(all(new[k] == old[k] for k in old if k != ID), "auxiliary changes")
    combined = run("--ladder", *TIERS, str(path.resolve()), expect=False)
    table = combined["monotonic_details"]
    need(all(t["valid"] for t in combined["tiers"]), "invalid individual tier")
    need(
        all(v["strictly_decreasing"] == (k == ID) for k, v in table.items()),
        "unexpected five-file comparison",
    )
    print(
        "Five-file ladder negative control rejected as expected. All files valid. Only d=6 decreases at the last step."
    )
    print("Both auxiliaries are unchanged from L3.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", nargs="?", type=Path, default=REF)
    parser.add_argument("--proof", action="store_true")
    parser.add_argument("--official", action="store_true")
    parser.add_argument("--require-record", action="store_true")
    a = parser.parse_args()
    mp.mp.dps = 50
    print("Independent recomputation, decimal input, mpmath dps =", mp.mp.dps)
    data = read(a.file)
    mu, err, _vals = evaluate(unpack(data))
    print("mu =", mp.nstr(mu, 50), "max Gram error =", mp.nstr(err, 10))
    if a.require_record:
        record(mu)
        print(
            "Numerical cutoff passed. Check an exact-unitary construction before claiming a bound."
        )
        return
    reference(data)
    mp.mp.dps = 90
    full = read(a.file)
    mu, err = reference(full)
    print(
        "90 dps decimal recheck =",
        mp.nstr(mu, 70),
        "max Gram error =",
        mp.nstr(err, 12),
    )
    matrices = construct()
    model, exact_err, _ = evaluate(matrices)
    delta = max(max(map(abs, M - V)) for M, V in zip(matrices, unpack(full)))
    need(
        delta < mp.mpf("1e-70") and exact_err < mp.mpf("1e-85"),
        "wrong reference matrices",
    )
    need(
        abs(model - exact_c()) < mp.mpf("1e-85") and abs(mu - model) < mp.mpf("1e-68"),
        "model mismatch",
    )
    print("Analytic c = (1+sqrt(33))/16 =", mp.nstr(exact_c(), 70))
    print("Excess over cutoff =", mp.nstr(exact_c() - mp.mpf("0.421535"), 25))
    print("Overlap multiplicities: 18 small, 108 unbiased, 90 tight")
    controls(data, mu)
    if a.proof:
        import align_l3
        import exact_local
        import exact_phase
        import exact_tube

        exact_local.verify()
        exact_phase.verify()
        exact_tube.verify()
        # Subtract 33*N^4 I (shift 33/96 = 11/32 = 0.34375, bound 1.09375 vs true
        # minimum ~1.0833) at k=0. The stronger claim must fail positivity.
        P = exact_tube.numerator(0)
        from exact_local import one, scale, sub

        k = 0
        for j in range(60):
            P[k] = sub(P[k], scale(one, 33 * (96 * 144) ** 4))
            k += 60 - j
        need(not exact_tube.positive(P), "bad quadratic negative control")
        print("Negative control rejected: inflated quadratic lower bound")
        align_l3.verify()
    if a.official:
        official(a.file)
    print("STATUS: ALGEBRAIC_INSIGHT")
    print("PASS")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, TypeError, ArithmeticError) as e:
        sys.exit("FAIL: " + str(e))
