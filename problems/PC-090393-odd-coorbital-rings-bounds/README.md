# PC-90393 · Near-linear sign-change bound, smooth-ring obstruction, and certified N = 9 witness

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Problem:** [PC-90393](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90393) ([proposal #3406](https://github.com/OpenRSI-Foundation/physics-commons/issues/3406)) — *Can arbitrarily large odd coorbital rings hide a 10% mirror imbalance with bounded mass ratios?*
- **Status:** Partial result (reduces the exponent from `201` to near-linear $1 + o(1)$, rules out smoothly parametrized rings even with rapid alternation, and improves the certified $N = 9$ mass-ratio bound from `< 10` to `< 1.951`)
- **Scope:** Positive equilibria $Fm = 0$ on distinct circle sites with reflection symmetry only, $D \ge 1/10$, mass ratio $R$, and cyclic sign-change count $s$. The unbounded-odd-size bounded-ratio question remains open for highly irregular rings with rapidly alternating mass differences.

## Headline results

1. **Near-linear sign-change bound (improves `#3406`'s $N \le C R^{201} s$):**

```math
N \le C\thinspace R\thinspace s\thinspace\frac{T}{\log T}, \qquad T = 10^6 + 2\log R,
```

   yielding $N \le C_\epsilon R^{1+\epsilon} s$ for every $\epsilon > 0$ (and $R = \Omega((N/s)\log\log(N/s)/\log(N/s))$ whenever $N/s \to \infty$), using a local cut-force bound uniform over collision-free spacings.
2. **Odd-size rank & smooth-ring geometric obstruction:** Proves any asymmetric odd equilibrium has nullity 3 and nonzero first Fourier harmonic of the mirror difference, and proves any bounded-ratio family with $D \ge 1/10$ must have increasingly irregular adjacent gaps — excluding smoothly parametrized circle meshes even under rapid sign alternation.
3. **Improved certified $N = 9$ equilibrium:** Contraction-certifies a nine-site equilibrium on radius $10^{-13}$ with $R < 1.951$, $D > 0.10009$, and $s = 2$ (improving `#3406`'s certified $R < 10$).

## Reproducing

Python 3.10+ standard library only (single-threaded, offline):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py > verification_output.txt
```

Output matches [verification_output.txt](verification_output.txt) byte for byte, rejects `-O`, rejects all **8** negative controls, and ends with `PASS | all finite checks completed using exact arithmetic`.

## Files

- [proof.md](proof.md) — full proofs (§§1–7) of the near-linear bound, rank criterion, $N=9$ witness, and smooth-ring obstruction
- [verify_all.py](verify_all.py) — standalone stdlib exact-arithmetic verifier with 8 negative controls
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — opened primary sources and background comparison
- [log.md](log.md) — chronological UTC work log
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
