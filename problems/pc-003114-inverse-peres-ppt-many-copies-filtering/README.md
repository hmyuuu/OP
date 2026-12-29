# PC-3114 · Inverse Peres conjecture

**Partial Result** · [PC-003114](https://openrsi.foundation/openrsi-physics/commons/p/PC-003114/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Even for two qutrits, the first Bell violation can require arbitrarily many copies despite unrestricted heralded local filtering. The examples are full-dimensional balls of strictly PPT entangled states. Every state in these balls eventually violates a binary Bell inequality without filtering.

For a concrete ball, **all tests through 100 copies are local after filtering**, and 108,000,000 copies suffice without filtering. These are bounds on the first violation. In the family of balls, the lower and upper bounds grow as the reciprocal of distance to separability, up to a logarithmic factor.

[The proof](proof.md) also classifies the entire real three-parameter qutrit slice defined there and extends the delay to any fixed number of parties. In the tree construction every cut is entangled and every proper marginal is fully separable. The general question of eventual activation for every PPT entangled state remains open.

## Reproduce

Use Python 3.9 or newer with the standard library, from this directory.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B verify_all.py
```

[Expected stdout](verification_output.txt) includes seven deliberate rejections. To run one separately, the following command must exit with status 1.

```sh
python3 -B verify_all.py --negative transfer
```

Other controls are `ppt`, `boundary`, `budget`, `decoder`, `copies` and `key`. The [verifier](verify_all.py) uses integer and rational identities, finite phase characters and certified inequalities. It checks the large example through the bounds, without constructing its tensor power. The analytic arguments and dated public-source search are in the proof.
