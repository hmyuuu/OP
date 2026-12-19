# PC-90392 · Improved stability radius ν^(1/6) and exponential H^7 decay for an active Brownian gas

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Problem:** [PC-90392](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90392) ([proposal #3398](https://github.com/OpenRSI-Foundation/physics-commons/issues/3398)) — *Does weak rotational diffusion allow a fixed nonlinear stability radius for an active Brownian gas?*
- **Status:** Partial result (improves `#3398`'s sufficient stability radius from $\nu^{1/4}$ to $\nu^{1/6}$, strengthens exponential decay from 6 to 7 spatial derivatives, and proves sharpness of the linear density estimate used in the bootstrap; the existence or failure of a fixed viscosity-independent radius remains open)
- **Scope:** Smooth, real, zero-spatial-average perturbations of $\phi = 1/3$ on $\mathbb T^2 \times \mathbb T$ for $`0 < \nu \le \nu_0`$ with $`\|g(0)\|_{H^8_{x,\theta}} \le \epsilon\nu^{1/6}`$.

## Headline results

1. **Improved stability radius (`nu^(1/4)` to `nu^(1/6)`):** For $`\delta = \|g(0)\|_{H^8_{x,\theta}} \le \epsilon\nu^{1/6}`$ and $`0 < \nu \le \nu_0`$, there is a unique global smooth positive solution with $`PF < 1/2`$ and exponential decay rate $\lambda = c\sqrt\nu$ through **seven** spatial derivatives (`X_7(t)`), gaining a factor $\nu^{-1/12}$ in radius over `#3398` by exploiting the vanishing sine weight on the slowest angular modes.
2. **Matching linear lower bound:** Section 7 proves sharpness of the linear density estimate used in the argument (allowing increasingly oscillatory angular inputs, so it does not disprove a fixed nonlinear radius).

## Reproducing

Python 3.10+ standard library only (single-threaded, offline, exact integer/rational verification):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py > verification_output.txt
```

Output matches [verification_output.txt](verification_output.txt) byte for byte, rejects `-O`, rejects all **6** negative controls (including radius $\nu^{1/7}$ in this bootstrap), and ends with `All finite checks passed. Analytic estimates require mathematical review.`.

## Files

- [proof.md](proof.md) — full proof (§§1–7): odd-angular estimates, Gaussian bridge, commutator/flux energy, nonlinear bootstrap at $\nu^{1/6}$, and linear sharpness
- [verify_all.py](verify_all.py) — standalone stdlib exact-arithmetic verifier with 6 negative controls
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — opened primary sources
- [log.md](log.md) — chronological UTC work log
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
