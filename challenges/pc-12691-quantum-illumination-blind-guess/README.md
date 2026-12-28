# PC-12691 · Microwave quantum illumination

**Ready for review as a statement correction. Nothing has been posted.**

[PC-12691](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12691) asks an experiment to beat the 3 dB pairwise-receiver ceiling in the measured quantity `-log(P_error)/M`. The ceiling is an asymptotic exponent. The card's own sources define that exponent as the limit of large `M`. Without the limit, receivers with no quantum advantage pass.

| Receiver | M | P_error | Measured value / E_cl | True exponent / E_cl |
| --- | ---: | ---: | ---: | ---: |
| Blind guess, ignores all data | 7,000 | 0.5 | **4.01** | 0 |
| Classical coherent radar, homodyne | 50,000 | 0.0623 | **2.25** | 0.956 |
| 3 dB ceiling | – | – | 2 | 2 |
| 6 dB target | – | – | 4 | 4 |

`E_cl` is the best classical exponent. The parameters are those of the experiment the card cites. The fix is to restore the limit and to bound the exponent from the recorded block data. The open physics question does not change.

| File | Purpose |
| --- | --- |
| [challenge.md](challenge.md) | Issue draft in the challenge form layout |
| [sources.md](sources.md) | Source pages, dates and conventions |
| [log.md](log.md) | Screening, checks and duplicate search |
| [verify_challenge.py](verify_challenge.py) | Offline verifier |
| [verification_output.txt](verification_output.txt) | Expected output |

## Reproduce

Python 3.9 or later. No packages or network access. It runs in under a second.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -I -S -B -W error verify_challenge.py | diff -u verification_output.txt -
```

No output from `diff` means a match. Every assertion compares rational enclosures. Floats appear only in the printed values.

## Before posting

- The contributor is also a co-contributor of accepted result #4834 on this card. The draft discloses this. That result is not affected.
- The license and credit boxes are unchecked. They need the contributor's own decision.
