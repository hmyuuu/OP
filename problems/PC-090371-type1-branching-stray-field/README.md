# PC-90371 · Cross-branch field limits, nonatomic branch-shape laws, and Hölder pair density

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Problem:** [PC-90371](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90371) ([proposal #3329](https://github.com/OpenRSI-Foundation/physics-commons/issues/3329)) — *Does the normal stray field of a minimizing type-I branching pattern have a leading coefficient?*
- **Status:** Partial result (proves finite unscaled cross-branch field limits, nonatomic limiting branch-shape laws, and a uniform `1/10`-Hölder pair-distance density strengthening the convergence criterion to arbitrarily thin annuli; existence or failure of the leading coefficient $L_\sigma$ remains open)
- **Scope:** Global minimizers of the half-space branched transport model of Cosenza–Goldman–Otto (`arXiv:2605.11834v1`) with `#3329`'s conventions. Does not establish convergence or nonconvergence of $H(h) = h^{2/5} J_{\sigma,\sigma}(2h)$.

## Headline results

1. **Cross-branch field limits & $6/5$-dimensional contact bound:** At every fixed interior cut, ordered branch pairs $(i, j)$ ($i \ne j$) have finite unscaled limits $`\lim_{a \downarrow 0} J_{\nu_i, \nu_j}(a) = c_{ij}`$ and vague planar tangent measures $`r^{-2}\eta_{ij}(r\cdot) \to c_{ij} \mathcal L^2`$, with uniform bound $`\sup_{a > 0} J_\times(a) + \mathrm{Var}_{(0,\infty)} J_\times \le C R^{-2/5}`$ and contact-set Hausdorff dimension $\le 6/5$.
2. **Nonatomic branch-shape laws:** Exchange variations rule out any positive-flux concentration on a single rescaled branch shape along shrinking cuts (both at common scale and in depth-averaged mass-rescaled form), reducing all possible oscillation of $H(h)$ to averages over limiting branch-shape laws.
3. **Uniform $1/10$-Hölder pair-distance density:** Proves the pair-distance distribution has a continuous density at positive radii with uniform $1/10$-Hölder control after rescaling and $O((r/R)^{2/55})$ normalized cross-branch share, strengthening the convergence criterion to arbitrarily thin annuli.

## Reproducing

Python 3.10+ standard library only (single-threaded, offline, exact auxiliary arithmetic):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py > verification_output.txt
```

Output matches [verification_output.txt](verification_output.txt) byte for byte and rejects all **4** negative controls.

## Files

- [proof.md](proof.md) — full derivation of Theorems A–C (cross-branch limits, branch-shape nonconcentration, and $1/10$-Hölder pair-distance density)
- [verify_all.py](verify_all.py) — standalone stdlib exact-arithmetic verifier with 4 negative controls
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — opened primary sources
- [log.md](log.md) — chronological UTC work log
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
