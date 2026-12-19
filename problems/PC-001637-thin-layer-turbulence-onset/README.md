# PC-1637 — Inverse-flux onset bounds and two-separation diagnostic in thin-layer turbulence

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-1637
- **Field:** Fluid dynamics / turbulence
- **Claim:** Partial result (proves a uniform positive lower bound ruling out sharp onset $Q = 0$ for a class of stochastic forcings with fixed large-scale drag, establishes conditional exponent bounds $\beta \ge 2\gamma$ and $\beta \ge 4\gamma$ under locality for a receding sink with thermal crossover $`k_t/k_f \asymp \delta^\gamma`$ plus $\beta \ge 3/2$ under Lipschitz octave-averaged compensated energies, and derives a sharp two-separation diagnostic for $Q$; the existence of a finite $H_c$ and universal $\beta$ remain open)

## Main result

For forced 3D incompressible Navier–Stokes turbulence in a periodic thin layer $[0, L]^2 \times [0, H]$ with linear large-scale drag $\mathcal{A}$ on an unforced low band $J$, normalized inverse-flux fraction $`Q_J = \epsilon^{-1}\mathbb{E}(P_J u, \mathcal{A} P_J u)_2`$, and $`\delta = (H_c - H)/\ell_f`$:

1. **No sharp onset under stochastic forcing with fixed drag:** For additive white-in-time forcing with a smooth finite combination $\phi$ satisfying $`\|P_J B(\phi,\phi)\|_2 \ge d > 0`$ and $`\mathcal{A} \ge \alpha_* I`$ on $J$, short forcing bursts drive a positive lower bound on $Q_J$ uniform in $L, \nu$ and Galerkin truncation (whenever rms speed has a bounded quantile, automatic for fixed Rayleigh friction), ruling out a $Q = 0$ side and any onset exponent in this regime. For low-band drag alone, $Q \to 0$ forces the median rms speed to diverge.
2. **Receding-sink exponent & spectral-transfer bounds:** Rules out a continuously varying infrared slope $`m(H) > -5/3`$ persisting to arbitrarily large scales at $`Q > 0`$ with bounded normalized third moments; proves $\beta \ge 3/2$ under Lipschitz octave-averaged compensated energies (8a); and for a thermal crossover $`k_t/k_f \asymp \delta^\gamma`$, proves $\beta \ge 2\gamma$ under explicit moment envelopes and $\beta \ge 4\gamma$ if a fixed fraction is supplied by comparable or lower wavenumbers (with sharpness triads attaining the kinematic powers).
3. **Two-separation inverse-flux diagnostic:** For single-shell horizontal forcing and a separated drag band, velocity increments at two fixed horizontal separations give sharp two-sided bounds on $Q$ (including 3D stress and viscous corrections), precluding differentiability across a putative linear onset threshold in a specified combination of viscosity-corrected third moments.

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact rational arithmetic, rejects `-O`): verifies 9 same-shell 3D forcing pairs and exact residuals (1)–(6), 3 purely horizontal narrow-band interactions, 8 sharpness triads, octave estimates through $N = 64$, disk constants, 5 lag pairs and 15 two-atom inversions by rational enclosure, and rejects 3 negative controls (purely 2D monochromatic pair; reversed two-point sign; interchanged lag observations). No turbulence DNS is performed.

## Contents

- [proof.md](proof.md) — Self-contained analytic proof and literature comparison
- [verify_all.py](verify_all.py) — Standalone exact-rational verifier with 3 negative controls
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files
