# CHAL-0022 · PC-15521

**Recommendation — challenge the torque-sensing criterion.** The stated noise budget omits the correlation between readout imprecision and radiation torque. At a fixed signal frequency, two ideal readouts have the same balanced individual noise powers but give different answers to the question of whether the added noise exceeds the standard quantum limit (SQL).

| Readout | Imprecision / SQL | Backaction / SQL | Cross term / SQL | Added power / SQL |
|---|---:|---:|---:|---:|
| Uncorrelated reference | 0.500000 | 0.500000 | 0 | 1.000000 |
| Negative rotation parameter | 0.502506 | 0.502506 | −0.099751 | **0.905262** |
| Positive rotation parameter | 0.502506 | 0.502506 | +0.099751 | **1.104763** |

All entries are power spectral densities referred to the input torque and divided by the conventional added-noise SQL. The two rotated settings have the same measurement strength. The reference uses its own optimal strength. The independent mechanical bath is accounted for separately.

[Read the challenge draft](challenge.md) for the example and proposed fix. [Sources](sources.md) records the original [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015521/), paper equations, publication dates, conventions and duplicate checks. [Audit log](log.md) gives a redacted account of the work.

## Reproduce offline

Run from the directory containing the six files with Python 3.9 or later. Only the standard library is needed.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -IBS verify_challenge.py
python3 -IBS verify_challenge.py | diff -u verification_output.txt -
```

The first command after the export prints the exact checks. The comparison should produce no output. [Saved output](verification_output.txt) includes the uncertainty determinant, individual terms, input-referred cross term and direct vacuum propagation. Every comparison uses fractions. Rounding affects only the displayed decimals.

## Scope and release

This is a local statement challenge about an experimental pass criterion. The witness is a theoretical noise budget. The experimental goal remains open. No submission or hidden test is involved. No issue has been posted. The contributor must personally decide the publication license and optional credit permissions before any submission. The accompanying log is a curated activity record, with no private session export.

STATUS: READY_TO_CHALLENGE
