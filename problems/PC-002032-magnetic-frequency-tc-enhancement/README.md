# PC-2032: Frequency-only increase of d-wave transition temperature at equal dressed pair bubble in a microscopic reduced pairing model

- **Problem:** [Physics Commons PC-2032](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2032)
- **Status:** Complete (`full solution`)

## Summary

Answers the question affirmatively within a microscopic reduced d-wave pairing model: shifting only the magnetic tunnelling frequency from $\Omega = 1$ to $\Omega = 8$ — with all momentum transfers, electronic energies, bare magnetic operators, spin-exchange coupling $g$, and pairing constant held fixed — strictly raises $T_c$ while matching the dressed intrinsic pair susceptibility at a common normal temperature.

## Main Results

1. **Frequency-only $T_c$ enhancement at fixed momentum transfers:** In a 32-momentum square-lattice patch model with separable $d$-wave singlet attraction ($`d_k = \cos k_x - \cos k_y`$) and dynamical magnetic Ising variables, raising only $\Omega$ from $1$ to $8$ strictly raises the thermodynamic $d$-wave transition temperature by $`0.0251 g^2 < \Delta T_c < 0.0255 g^2`$ for every $`0 < g \le 10^{-12}`$ (in units $k_B = 1$, uncoupled $T_c = 1$), ruling out any first-order transition above the linearized threshold.
2. **Matched dressed intrinsic pair bubble & equal-area spectral check:** Proves that the dressed normal-state pair bubbles cross between $T = 1.005$ and $1.020$ (strictly above both transitions), verifies both equal-time-moment and equal-area $\chi''$ normalizations, and isolates the mechanism: at $T_c$, one-electron self-energy dressing shifts unfavorably while the magnetic vertex interaction between paired electrons overcompensates.
3. **Scope:** Resolves existence rigorously within the microscopic reduced pairing model; applicability to real cuprates remains open.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest
