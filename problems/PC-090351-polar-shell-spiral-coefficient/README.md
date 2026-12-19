# PC-90351 · Unrestricted order-ε spiral coefficient equals the axially symmetric minimum

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Problem:** [PC-90351](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90351) ([proposal #3242](https://github.com/OpenRSI-Foundation/physics-commons/issues/3242)) — *Can broken axial symmetry lower the energy at the scale that selects a spiral on a polar shell?*
- **Status:** Full solution (proves $`\lim_{\epsilon\downarrow 0} (m_{\mathrm{ax}}(\epsilon,\lambda) - m(\epsilon,\lambda))/\epsilon = 0`$ for every fixed $`\lambda > 0`$ — i.e., broken axial symmetry cannot lower the energy at the order- $\epsilon$ spiral scale)
- **Scope:** Unrestricted $H^1(\Omega_h; S^2)$ minimizers on the thin screened shell $`1 - h/2 < |x| < 1 + h/2`$ ($h = \lambda\epsilon^3$) with no trace, degree, sign, thickness, or latitude-mean ansatz. Does not imply exact axial symmetry at positive $\epsilon$.

## Headline result

For every fixed $`\lambda > 0`$, both the unrestricted minimum $m(\epsilon,\lambda)$ and the axially symmetric minimum $m_{\mathrm{ax}}(\epsilon,\lambda)$ satisfy

```math
m(\epsilon,\lambda) = m_{\mathrm{ax}}(\epsilon,\lambda) + o(\epsilon)
= 2\pi(\log(2/\epsilon) + \gamma) + \epsilon\min_{0 \le s \le 1}(\lambda B s^2 - A s) + o(\epsilon),
```

removing `#3242`'s §7 latitude-mean hypothesis via a Mironescu-inspired blow-up rigidity identity for two initially independent defect centers and a free-boundary second-variation estimate matching the core to the exterior at a fixed large multiple of $\epsilon$ with exact boundary cancellation.

## Reproducing

Python 3.10+ standard library only (single-threaded, offline, exact Laurent-polynomial verification over $\mathbb Q$):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py > verification_output.txt
```

Output matches [verification_output.txt](verification_output.txt) byte for byte, verifies 30+ exact algebraic identities, rejects all **6** negative controls, and ends with `All algebraic checks passed. Analytic estimates require the proof.`.

## Files

- [proof.md](proof.md) — full analytic proof of the unrestricted lower bound, blow-up rigidity, and free-boundary matching
- [verify_all.py](verify_all.py) — standalone stdlib exact Laurent-polynomial verifier with 6 negative controls
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — opened primary sources
- [log.md](log.md) — chronological UTC work log
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
