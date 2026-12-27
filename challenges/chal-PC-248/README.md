# PC-248 · Exact quantum capacity at low noise

The [Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-000248/) asks for new exact results starting just above total Pauli error 0.04317166. **At 0.044, two earlier preprints already give the same exact answer.** At 0.05, one of them still applies. Both predate the card's 19 December 2026 literature check.

The draft asks for a correction to the reported interval. The full capacity function and exact threshold for positive capacity remain open in this audit.

## Reproduce the calculation

Run from this directory with Python 3.9 or later. The verifier uses integer and rational arithmetic, no network and no third-party packages.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B verify_challenge.py
python3 -B verify_challenge.py | diff -u verification_output.txt -
```

A successful comparison prints no difference. The replay verifies the numerical inputs to the cited theorems. Their proofs provide the all-block-length conclusions.

| File | Purpose |
| --- | --- |
| [challenge.md](challenge.md) | Local draft using all ten issue-form fields |
| [sources.md](sources.md) | Pinned record, primary PDFs, version dates and prior decisions |
| [log.md](log.md) | Redacted account of the audit and duplicate checks |
| [verify_challenge.py](verify_challenge.py) | Standalone arithmetic and matrix certificate checks |
| [verification_output.txt](verification_output.txt) | Reproducible output |

No issue or materials were posted. The licensing and credit choices in the draft are left for the contributor. The action log is a summary, with no private session export included.

STATUS: READY_TO_CHALLENGE
