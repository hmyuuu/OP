# PC-90460 · Thermal attenuator capacity

**Ready for review as a record correction.** The [accepted proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3600) lists an upper bound of **0.979145** at intensity transmissivity $0.90$, bath mean $2$ and input budget $3$. A [2017 journal result](https://www.nature.com/articles/ncomms15043.pdf#page=7) gives **0.871047**. A [finite-energy preprint cited in the proposal](https://arxiv.org/pdf/2610.08786v2#page=3) gives **0.681967**. These upper endpoints are rounded upward in qubits per use.

The reported inequality holds, but it misses a previously available improvement of more than 0.297178 qubits per use. The exact capacity remains unknown. No challenge has been posted.

| File | Purpose |
| --- | --- |
| [challenge.md](challenge.md) | Ten-field issue draft with the proposed correction |
| [sources.md](sources.md) | Primary PDF locations, dates, notation and scope |
| [log.md](log.md) | Screening, duplicate searches and issue review |
| [verify_challenge.py](verify_challenge.py) | Offline rational arithmetic and certified decimal bounds |
| [verification_output.txt](verification_output.txt) | Expected output of the verifier |

## Reproduce locally

Run in this directory with Python 3.8 or later. No packages or network access are required.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -S -B verify_challenge.py
```

The last line starts with `PASS`. The exact comparison uses integer powers. The decimal intervals use rational bounds on logarithms and round outwards.

The draft leaves license and credit consent unchecked. The audit log is included, with no full AI session export.
