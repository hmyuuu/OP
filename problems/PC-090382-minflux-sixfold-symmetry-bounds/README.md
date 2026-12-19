# PC-90382 · Global comparison 1 ≤ a_* < 1.470656127 and threefold phase instability

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Problem:** [PC-90382](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90382) ([proposal #3403](https://github.com/OpenRSI-Foundation/physics-commons/issues/3403)) — *At what scan radius does sixfold pupil symmetry first cost localization information in MINFLUX?*
- **Status:** Partial result (improves the proposers' `[0.002, 1.6)` bracket to $`1 \le a_\ast < 1.470656127`$, a `500×` increase of the lower bound)
- **Scope:** Dark phase-only pupils vs. sixfold-symmetry sector optimizers at scan radius $a > 0$. The requested width `0.01` for $a_\ast$ remains open within `[1, 1.470656127)`.

## Headline results

```math
1 \le a_\ast < 1.470656127, \qquad 1.470656126 < a_{\mathrm{ph}} < 1.470656127.
```

- **Global lower bound (`a <= 1`):** Exact rational/interval comparison certifies no symmetry-breaking loss through $a = 1$ (every maximizing pupil through radius `1` is one of two sector-1/5 optimizers up to constant phase).
- **Global upper bound (`a < 1.470656127`):** Explicit threefold phase perturbation at $a = 1.470656127$ ($\epsilon = 10^{-14}$) strictly beats every sixfold symmetry sector by more than $4\times 10^{-39}$.
- **Threefold local threshold (`a_ph`):** Encloses the first positive threefold phase second variation inside `(1.470656126, 1.470656127)` (width $10^{-9}$), with failing control at `1.470656126` (negative quadratic coefficient) and an explicit weighted-sphere control at $a = 1.4$ showing why relaxing the phase-only constraint cannot close the remaining gap.

## Reproducing

Python 3.10+ standard library only (single-threaded, offline, outward integer intervals with denominator $10^{40}$):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py > verification_output.txt
```

Output matches [verification_output.txt](verification_output.txt) byte for byte, rejects `-O`, and ends with `PASS: 1 <= a_* < 1.470656127`.

## Files

- [proof.md](proof.md) — full proof, sector support functional, weighted-norm comparison, and threefold variation analysis
- [verify_all.py](verify_all.py) — standalone stdlib exact-rational and outward integer-interval verifier
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — opened primary sources
- [log.md](log.md) — chronological UTC work log
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
