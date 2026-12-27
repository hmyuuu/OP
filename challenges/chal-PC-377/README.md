# PC-377 · Which signal couplings must a competitor preserve?

**STATUS: READY_TO_CHALLENGE**

The general sensing question leaves the allowed signal mode unspecified. Holding it fixed makes a particular exceptional point strictly better than every distinct-frequency setting of a passive two-mode device. Allowing another mode to acquire the same frequency shift reverses the comparison, even with identical signal spectra, incident pulse, accessible output, decay rates and loss operators.

The proof adapts the public cascade in [accepted solution #110](https://github.com/OpenRSI-Foundation/physics-commons/issues/110). That work already identifies the problem with an unrestricted signal strength. This example fixes both signal operators to rank-one projectors. The proposed edit asks the card to define the admissible couplings. The scoped two-ring checker and the accepted solutions need no changes.

## Reproduce

From this directory, run the following command with Python 3.9 or later. It uses only the standard library and needs no network connection.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B verify_challenge.py
```

Compare stdout with [verification_output.txt](verification_output.txt). The exact polynomial inequality proves a QFI factor above 49/36 for the rotated mode when using a nonnegative pulse. The independent evolution calculation gives the following values for a flat pulse.

| Device | Detunings | Signal projector | QFI, rounded |
|---|---|---|---:|
| Fixed exceptional point | (0, 0) | P | 0.000692988166 |
| Regular, same signal mode | (1, −1) | P | 0.000672885296 |
| Regular, rotated signal mode | (1, −1) | Q | 0.001442645707 |

[challenge.md](challenge.md) gives the analytic proof for all distinct detunings, including the optimized coherent-pulse comparison. [sources.md](sources.md) records the pinned card, papers and duplicate searches. [log.md](log.md) describes the audit and the error bound used by [verify_challenge.py](verify_challenge.py).

## Draft status

No issue or material was posted. The AI work log is a summary. A full session export was outside the permitted files. Publication, authorship and display consent are left unchecked for the contributor.
