# PC-6810 · Multipass phase estimation

The [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6810) leaves the allowed spatial modes unspecified. A two-pixel example shows why a lossless path outside the specimen matters. At identical expected inelastic-event budgets, it lets a fixed protocol exceed the information available to **any** protocol that sends every path through a pixel on every pass in the model below.

| Allowed paths | Electrons in the example | Passes each | Total Fisher information | Local mean-square error |
|---|---:|---:|---:|---:|
| Specimen only, optimal uniform protocol | 1 | 15 | 46.325505 | 0.0215864 |
| Specimen and one empty path, feasible protocol | 2 | 15 | 56.754800 | 0.0176197 |

Both pixels transmit 90% of incident intensity. Each has an expected damage budget of 0.3970544339526755. The example uses independent electrons, fixed coherent rotations within each probe, uninformative loss flags, and local unbiasedness at zero phase. The restricted bound allows adaptation between probes. The resource charged is damage. The 22.51% information gain is a lower bound on the advantage available with storage.

## Reproduce offline

Run from this directory with Python 3.10 or later. Only the standard library is used.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B verify_challenge.py
```

Compare the output with [verification_output.txt](verification_output.txt). Exact fractions establish the gap. A separate numerical propagation checks the controls, both pixel budgets, port slopes and nuisance response.

## Materials

- [challenge.md](challenge.md) contains the proposed statement correction and its proof.
- [sources.md](sources.md) identifies the card, two primary PDFs, the related public solution and duplicate searches.
- [log.md](log.md) summarizes the audit and verification. It is a redacted activity record. No session export is included.
- [verify_challenge.py](verify_challenge.py) performs the offline checks.

[Solution #6984](https://github.com/OpenRSI-Foundation/physics-commons/issues/6984) already treats the two conventions separately. The proposed change asks the maintainers to make the convention explicit on the card. There is no claim of a new record or of an error in that solution.

This is a local draft. Nothing was submitted. The licensing and credit choices remain unchecked for the contributor.
