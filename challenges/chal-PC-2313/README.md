# PC-2313 · A four-bit counterexample settles the proposed inequality

**STATUS: READY_TO_CHALLENGE**

The [public card](https://openrsi.foundation/openrsi-physics/commons/p/PC-002313/) still describes the full question as open. A published distribution gives a negative answer for every choice of finite positive coefficients. [Submission #68](https://github.com/OpenRSI-Foundation/physics-commons/issues/68) already made the connection under PC-296. This draft requests correction of PC-2313's status and settled results.

| File | Purpose |
|---|---|
| [challenge.md](challenge.md) | Ten-field issue draft with a self-contained proof |
| [sources.md](sources.md) | Pinned records, primary PDFs, dates and prior credit |
| [log.md](log.md) | Redacted audit record and duplicate checks |
| [verify_challenge.py](verify_challenge.py) | Offline exact series and independent numerical calculation |
| [verification_output.txt](verification_output.txt) | Captured successful run |

## Reproduce

From this directory with Python 3, run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_challenge.py
```

The verifier uses only the standard library. It checks the probability table, the exact leading coefficients of the entropy differences, and five evaluations in bits. The proof in the draft also gives an explicit violating state for any proposed coefficients.

## Submission status

This is a local draft. Nothing was posted. No existing challenge or applied correction to this card's status was found in either issue state. Publication licensing and optional credit permissions are unchecked for the contributor to decide. The included log is a selected technical record. It contains no private session export.
