# PC-90531 · Literature record challenge

**Finding.** A public preprint dated 13 December 2026 already answers the universal full-rank MI–NH gap question in the negative. The card still describes the problem as open after a 21 December literature check. The later six-level submission has a verification note recognizing this earlier result. The proposed correction concerns the pre-existing record and preserves all community credit.

| File | Use |
|---|---|
| [challenge.md](challenge.md) | Issue-form draft, precise replacement text, source quotations, and the analytic proof |
| [verify_challenge.py](verify_challenge.py) | Offline exact-arithmetic certificate checks in Python 3.8 or newer |
| [verification_output.txt](verification_output.txt) | Captured standard output from the default run |
| [sources.md](sources.md) | PDF versions, dates, fingerprints, issue history and direct links |
| [log.md](log.md) | Audit scope, decisions, limitations and test outcomes |

## Reproduce

From this directory run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_challenge.py
python3 -I -B -S verify_challenge.py | diff -u verification_output.txt -
```

The first command running Python should exit 0. The comparison should print nothing. The script uses rational arithmetic and exact sums of square roots. It checks finite algebraic certificates. The proof in the draft supplies the compactness, optimization and normal-dilation arguments covering all measurements.

Each command below must fail with exit status 1.

```sh
python3 -I -B -S -O verify_challenge.py
python3 -I -B -S -OO verify_challenge.py
python3 -I -B -S verify_challenge.py --mutate endpoint
python3 -I -B -S verify_challenge.py --mutate cost
python3 -I -B -S verify_challenge.py --mutate corner
```

## Optional provenance check

With local copies of the [catalogue shard](https://openrsi.foundation/openrsi-physics/data/commons/p/4526.json) and the [13 December first edition](https://raw.githubusercontent.com/gjf-web/Jinfu-Gu-Research/b7acd73c39a88a6e9182a329470eae20f53c1aa6/papers/two-copy-estimation.pdf), run

```sh
python3 -I -B -S verify_challenge.py --card-json 4526.json --paper two-copy-estimation.pdf
```

The verifier reads only the two supplied files. Changes to the audited fields or a different PDF edition require a fresh comparison. A changed snapshot alone says nothing about the validity of the mathematical example.

## Release notes

Local draft only. Nothing was posted. The author’s preprint has no reported peer review. The claim concerns the existence of a public, checkable pre-intake counterexample. The author’s name belongs in the source citation. Huai-Ming Yu is the sole contributor to the challenge and also contributed to the distinct result in #4722.

The publication licence and optional credit checkboxes are intentionally left to the contributor. The condensed log is not a full agent transcript. The requested filesystem boundary excludes the session export. A redacted trajectory still needs to accompany any later public filing under the form’s AI instructions. No private evidence is needed.
