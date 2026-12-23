# PC-6525 — Electron steering by resolved cathodoluminescence photons

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6525) · Submission #4454 · `pc-intake:revision-1`

**Partial theoretical result.** This package gives a prospective TEM coincidence experiment and an analytic certificate. No experimental steering observation or hardware validation is claimed.

| Quantity | Meaning |
|---|---|
| 0.171436418 | Nominal unclipped residual product for one hypothetical collected pair state |
| 0.24 | LHS floor with a common trusted electron sample and pointwise conclusive-probability ratio at least 2/3 |
| 0.229962 | Conservative upper product limit for a passing run using the specified predictor and confidence rule |
| 0.0092 | Upper bound on false-claim probability for one planned campaign under the restricted iid null, including calibration |

The fixed timing gate and balanced singles cannot establish the loss premise. A constructed LHS example has equal 50% reporting and product $1/24$ before readout. The proposed test uses raw prompt matches. Side-window subtraction is a diagnostic. The confidence argument requires the two common calibrated Gaussian transmission masks and complete trusted electron accounting after transmission.

## Reproduce

Use Python 3.9+ with its standard library. From this directory run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B -IS -W error verify_all.py > replay.txt
cmp verification_output.txt replay.txt
```

The single-threaded verifier reads no data. It checks exact rational bounds, the analytic design's numerical constants, synthetic matching cases and two spectral certificates. Each of five deliberately invalid claims must fail for the expected reason. Optimized modes `-O` and `-OO` must exit nonzero. The fixed $10^{11}$-slot plan enters only as arithmetic. No slots are simulated.

## Files

- [proof.md](proof.md) gives the null, joint state, calibrated measurements, confidence proof and ancillary population bounds.
- [verify_all.py](verify_all.py) and [verification_output.txt](verification_output.txt) give the reproducible checks and captured stdout.
- [log.md](log.md) records revision and replay details.
- [REVISION_NOTES.md](REVISION_NOTES.md) contains draft issue text and a reply to the maintainer.
