"""Standalone stdlib verifier for PC-5143 (dimension-12 strong unextendibility).

Run with:
    OMP_NUM_THREADS=1 python3 -IS -W error verify_all.py
Optional reconstruction check:
    OMP_NUM_THREADS=1 python3 -IS -W error verify_all.py --rebuild
"""

if not __debug__:
    raise RuntimeError("run without -O")

import json
import sys
from pathlib import Path

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from check_obstruction import CERTIFICATE, POWERS, add, verify as verify_obstruction
from check_witness import check, require
from enumerate12 import REPRESENTATIVES, enumerate_families
from rank12 import certify as rank_certify, matched_rows
from witnesses import HERE, W12, generate_d12, phased_fourier


def expect_error(label, fn, pattern):
    try:
        fn()
    except ValueError as exc:
        if pattern not in str(exc):
            raise RuntimeError(
                f"control {label!r} raised unexpected error: {exc!r} (expected {pattern!r})"
            ) from exc
        print(f"control[{label}]: REJECTED as expected ({pattern})")
        return
    raise RuntimeError(f"control {label!r} unexpectedly passed")


def positive_soundness_control(witness):
    """A column of A(w_3) satisfies all 396 equations of the first 4 bases and fails A(w_3)."""
    x = witness["columns"][3][0]
    first_four_ok = 0
    fifth_nonzero = 0
    for a in range(4):
        w = W12[a]
        for t in range(1, 12):
            real = imag = 0
            for k in range(12):
                kt = add(k, t)
                exp = (w[k] - w[kt] + x[kt] - x[k]) % 6
                u, v = POWERS[exp]
                real += u
                imag += v
            for _j in range(12):
                if a < 3:
                    require((real, imag) == (0, 0), "soundness control failed on first 4 bases")
                    first_four_ok += 1
                else:
                    require((real, imag) != (0, 0), "soundness control vanished on 5th basis")
                    fifth_nonzero += 1
    return first_four_ok, fifth_nonzero


def main(argv):
    rebuild = "--rebuild" in argv
    unknown = [arg for arg in argv if arg != "--rebuild"]
    if unknown:
        raise ValueError(f"unexpected arguments: {unknown}")

    # 1. Exact witness regeneration and cyclotomic MUB check
    w = generate_d12()
    saved = json.loads((HERE / "d12.json").read_text())
    require(w == saved, "d12.json does not match generate_d12()")
    w_res = check(saved)
    require(w_res == {"d": 12, "count": 5, "orthogonality": 264, "cross": 864}, f"bad witness: {w_res}")
    print(f"witness: {json.dumps(w_res, sort_keys=True)}")

    # 2. Exhaustive twelfth-root classification and orbit coverage
    cls = enumerate_families()
    expected_cls = {
        "dephased_12": 5136,
        "dephased_6": 3840,
        "classes": 428,
        "edges": 702,
        "triangles": 576,
        "four_cliques": 0,
        "orbits": [288, 288],
    }
    require(cls == expected_cls, f"classification mismatch: {cls}")
    print(f"classification: {json.dumps(cls, sort_keys=True)}")

    # 3. Six independent row-pair deformations keep five valid MUBs
    for idx, rep in enumerate(REPRESENTATIVES):
        basis = phased_fourier((6, 2), 6, rep)
        for power, (i, j) in zip((1, 2, 3, 4, 5, 1), matched_rows(rep), strict=True):
            for matrix in basis["columns"]:
                for col in matrix:
                    require((col[i] - col[j]) % 6 in (0, 3), "pair ratio is not +/-1")
                    if col[i] != col[j]:
                        col[i] = (col[i] + power) % 6
                        col[j] = (col[j] + power) % 6
        require(check(basis)["count"] == 5, f"deformed rep {idx} failed MUB check")
    print("six_pair_deformations: representatives A and B remain 5 MUBs")

    # 4. Exact 18-dim Z[zeta_6] kernel + modular rank transfer at two primes
    for prime, root in ((31, 6), (7, 3)):
        res = rank_certify(prime, root)
        summary = [
            {
                "linear_rank": r["linear_rank"],
                "kernel": r["kernel"],
                "symmetric": r["symmetric"],
                "restricted_rank": r["restricted_rank"],
                "remaining": r["remaining"],
            }
            for r in res
        ]
        require([r["remaining"] for r in res] == [18, 18], f"unexpected remaining at p={prime}")
        print(f"rank12[p={prime},z={root}]: {json.dumps(summary, sort_keys=True)}")

    # 5. Direct exact Z[zeta_6] replay of 434-term certificate for the published theta-family
    cert = json.loads(CERTIFICATE.read_text())
    obs = verify_obstruction(cert)
    require(obs["nonzero_weights"] == 434, f"unexpected weight count: {obs}")
    print(
        f"obstruction12: nonzero_weights={obs['nonzero_weights']} "
        f"scale_bits={obs['scale'].bit_length()} target={obs['surviving_monomial']}"
    )

    # 6. Positive soundness control (non-vacuity of linear equations)
    ok4, fail5 = positive_soundness_control(saved)
    require((ok4, fail5) == (396, 132), f"unexpected soundness counts: {(ok4, fail5)}")
    print(f"soundness_control: column of A(w_3) satisfies {ok4}/396 eqs on first 4 bases, fails {fail5}/132 on 5th")

    # 7. Negative-control mutations (all on d=12)
    def mut_repeated():
        bad = generate_d12()
        bad["columns"][0][0] = bad["columns"][0][1]
        check(bad)

    def mut_phase_copy():
        bad = generate_d12()
        bad["columns"][1] = [[(e + 1) % 6 for e in col] for col in bad["columns"][0]]
        check(bad)

    def mut_tampered_cert():
        bad = json.loads(CERTIFICATE.read_text())
        bad["terms"][1][3] += 1
        verify_obstruction(bad)

    expect_error("repeated_column", mut_repeated, "nonorthogonal")
    expect_error("phase_copy", mut_phase_copy, "not unbiased")
    for wrong in (True, 0.0, 6, -1):
        def _bad(val=wrong):
            bad = generate_d12()
            bad["columns"][0][0][0] = val
            check(bad)
        expect_error(f"bad_phase_{wrong!r}", _bad, "phase vector")
    expect_error("tampered_obstruction12", mut_tampered_cert, "identity failed")
    expect_error("invalid_prime_root", lambda: rank_certify(31, 5), "choose a supported prime")

    if rebuild:
        from rebuild_obstruction import restore_identity
        require(restore_identity() == cert, "rebuilt obstruction12 mismatch")
        print("rebuild_obstruction: obstruction12.json reproduced")

    print(
        "Scope: proves strong unextendibility of all 576 twelfth-root F_6 x F_2 five-MUB "
        "quintuples and their 6-parameter matched-pair rotation families (including the "
        "published 1-parameter theta-family); does NOT bound unrestricted N(12) "
        "(5 <= N(12) <= 13 remains open)."
    )
    print("PASS")


if __name__ == "__main__":
    main(sys.argv[1:])
