# PC-14962 · Isotropic CHSH key distillation

**Ready for review as a statement correction. Nothing has been posted.**

[PC-14962](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14962) prints the outcome probabilities as $(3+p)/4$ and $(1-p)/4$. Each value applies to two outcome pairs, so every setting sums to **2**. The printed table gives $S=4+4p$, while the statement says $S=2+2p$.

The [source, Eq. (24)](https://arxiv.org/pdf/quant-ph/0606197#page=7), has $(3+p)/8$ and $(1-p)/8$. Dividing the printed entries by 2 repairs the statement. The open question does not change, so this is a correction and not a solution.

| File | Purpose |
| --- | --- |
| [challenge.md](challenge.md) | Issue draft in the challenge form layout |
| [sources.md](sources.md) | Source pages, dates and notation |
| [log.md](log.md) | Screening, rejected candidates and duplicate search |
| [verify_challenge.py](verify_challenge.py) | Offline exact verifier |
| [verification_output.txt](verification_output.txt) | Expected output |

## Reproduce

Python 3.9 or later. No packages or network access. It runs in under a second.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -I -S -B verify_challenge.py
```

The last line starts with `PASS` and the exit code is 0. Entries are stored as exact affine functions of $p$, so the identities hold for all $p$. The 0.318 benchmark uses integer powers, with no floating point.

The license and credit boxes in the draft are unchecked. They need the contributor's own decision.
