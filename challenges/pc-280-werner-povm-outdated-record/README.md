# PC-280: the "best listed" all-POVM local model is out of date

[Challenge draft](challenge.md) · [Sources](sources.md) · [Log](log.md) · [Checker](verify_challenge.py) · [Recorded run](verification_output.txt)

**Finding.** PC-280 says the best listed two-sided all-POVM local model reaches v > 0.5751923676. The catalogue accepted 0.625 (#4156, 21 December) and 0.631964 (#5117, 23 December) for the same threshold. Both are filed under PC-1740. PC-280 mentions neither.

**Second finding.** PC-280 cites "PC-104" for #780. PC-104 is a dwarf-galaxy problem. The correct label is the benchmark task "Problem 104".

**Status.** Local draft. Nothing was posted. Three boxes in `challenge.md` are empty (CC BY licence, authorship, name display). Only the contributor can tick them.

## Run the checks

Part A needs only the Python standard library and no network. It takes under one second.

```sh
python3 -I verify_challenge.py
```

Part B checks the 0.631964 certificate. It needs numpy, uses one thread and takes about 20 seconds.

```sh
git clone https://github.com/SamPetkov/werner-povm-locality
git -C werner-povm-locality checkout 3210b9574554181f20e8f144c485ac29ca266852
curl -LO https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/d2075b3a7ff32ed5cfded620a5fcac0de90cac11/data/commons_founding.json
python3 -I verify_challenge.py --card commons_founding.json \
  --cert werner-povm-locality/verification/data
```

`verification_output.txt` is the output of the full run (exit 0, 21 checks, 6 of them negative controls). The times in brackets change from run to run.

## What Part B does

The checker reads the author's three data files as data. It runs none of the author's code.

1. **Geometry, exact.** It checks the 60 rotations, the 122 vertices, the 240 facets and the inscribed ball in Q(√5).
2. **Enumeration.** It finds all extreme points of the measurement polytope. It uses float64 determinants. No nonzero determinant is smaller than 1e-3, so the signs are safe.
3. **Alice.** For each of the 7,971 orbits it computes her responses on 12,000 states. It compares the moments with their targets. The allowed residual is 1.209e-6.
4. **Bob.** For each orbit it checks that every response is positive. It also checks the three rotation-invariant norm caps.
5. **Exact recheck.** It recomputes the tightest cases in Q(√5). The measured float error is 1.9e-13. The smallest margin is 3.8e-10.
6. **Last step, exact.** Part A recomputes the absorption weight and v_cert.

## Limits

- The all-orbit scan uses float64. Only the tightest cases are exact.
- The steps from the finite certificate to all measurements (Lemma 1, Proposition 2, Lemma 2, Theorem 2) were checked by reading, not by a proof assistant.
- The author's own verifier and the Lean build were not run.
- The certificates of #4156 were not replayed. The repair does not need them.
- The K_G(3) interval is quoted. It was not recomputed.
