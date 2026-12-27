# PC-90399 verifier challenge

**Finding.** The [spin-control problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90399) requires improvement over a reference with at least as much duration as the candidate. Its public v1.1 checker accepts a 160-slice `rx90` pulse lasting $44+2^{-21}$ even though the longest reference lasts 44. The input is exactly representable. Rounding to six decimals changes the final decision.

| Pulse | True duration | Hardware and continuum | Required result | v1.1 result |
|---|---|---|---|---|
| Original from [#3580](https://github.com/OpenRSI-Foundation/physics-commons/issues/3580) | 44 | Pass | Pass | Pass |
| Witness | 44.000000476837158203125 | Pass | Fail | **Pass** |
| Longer control | 44.00000095367431640625 | Pass | Fail | Fail |

The same 160 pairs of RF amplitudes are used throughout. A local test with unrounded costs gave the required results in all three cases. The discrepancy is confined to the scoring comparison. No published solution is challenged.

## Reproduce

From this directory, use Python 3.10 or newer. The first command checks the saved reports, reconstructs the three JSON inputs, verifies hashes and tests both inequalities with rational arithmetic. The second writes the exact standalone witness to standard output.

```sh
python3 -B verify_challenge.py
python3 -B verify_challenge.py --emit
```

For a fresh numerical run, use Python with NumPy. The recorded run used Python 3.14.7 and NumPy 2.4.2. With a local copy of the pinned v1.1 release, pass its root to `--upstream`. Only three public files are required. These commands fetch them into a fresh working directory and replay the original CLI.

```sh
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
base='https://raw.githubusercontent.com/JiachenTu/physics-commons-su2-slice-selective/42238be85a8a09bf992f4ee2364ffdc8175ff077'
work=$(mktemp -d ./pc90399.XXXXXXXX)
mkdir "$work/frontier"
for f in checker.py spec.json frontier/frontier_summary.json; do
    curl -q -fsSL "$base/$f" -o "$work/$f"
done
python3 -B verify_challenge.py --upstream "$work"
```

The verifier checks all three file hashes before execution. It runs sequentially, captures exit codes and prints the reports. The expected exit codes are **0, 0, 1**. The audit itself exits 0 only after confirming the mismatch and the two controls. A fresh run can choose the opposite member of a symmetric pair of worst points.

## Materials and scope

- [challenge.md](challenge.md) contains the ten-field issue draft and standalone reproduction steps.
- [sources.md](sources.md) records pins, attribution and duplicate searches. [log.md](log.md) records the redacted investigation.
- [verify_challenge.py](verify_challenge.py) and [verification_output.txt](verification_output.txt) provide the witness, exact audit and captured reports.

No issue, gist or other material was posted. The contributor's publication agreement and optional credit permissions remain unchecked for personal review. The AI record is a redacted tool log, without a full session export.
