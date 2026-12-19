# PC-2607 — Quantitative fragility bounds for SWAP and kinetically constrained dynamics from published glass data

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-2607
- **Field:** Condensed matter physics / supercooled liquids / glass transition
- **Claim:** Partial result (establishes interpolation-free matched-time fragility bounds from published 2D/3D soft-particle, hard-sphere, and kinetically constrained data—proving normalized SWAP fragility is $\le 5/8 = 62.5\%$ of ordinary MC below $`T^*_{\mathrm{swap}}`$ in 2D soft particles even with `0.05`-decade ordinate errors—derives a sharp $`> 22.6\%`$ activation-energy-drop necessary condition for same-temperature catch-up, and confirms reduced normalized fragility under added directional constraints; the decisive same-temperature comparison remains open because ordinary MC does not reach the cold SWAP window)

## Main result

1. **2D soft-particle sub-crossover SWAP fragility (`arXiv:2409.13369v2`, Fig. 2):** Below the fitted crossover $`T^*_S = 0.036`$ ($T \in [0.025, 0.035]$, four measured points; 3D SWAP stops at $`0.056 > T^*_S = 0.055`$), an interpolation-free bracketing bound gives $R_D \le 25/184$ and $`R_m = m_S / m_M \le 5/8 = 62.5\%`$ at matched relaxation times even allowing `0.05`-decade errors on every point (`<= 0.88667` at `0.10` decades). Within SWAP, the cold-vs-warm OLS slope rise (`+6.68%`) can be erased by a `0.01844`-decade perturbation.
2. **Sharp necessary condition for same-temperature catch-up:** With a fixed MC reference time of `100` steps, for SWAP to equal or exceed ordinary MC's slope over $T \in [0.025, 0.035]$, ordinary MC would have to lose **$`> 22.6\%`$** of its effective activation energy somewhere between $T = 0.112$ and $0.025$ (and $`> 22.2\%`$ from the warmer $T = 0.120$ anchor); without losing activation energy, $`D_S / D_M \le 0.2078`$.
3. **Hard spheres & added directional constraints (`arXiv:2308.00196v4`):** Reanalyzes 3D hard-sphere SWAP steepening (strong internal steepening `+64–78%`, but sign-sensitive vs. MC) and confirms reduced normalized fragility when forbidding one translation direction per particle in both 2D and 3D (including a four-marker monotone 3D bound requiring no interpolation).

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact rational arithmetic, rejects `-O`; audited against PDF vector/raster coordinates and runnable offline): verifies all soft-sphere OLS & L1 sensitivity bounds, interpolation-free matched-time ratios across all six cold pairs, sharp activation-energy retention bounds, hard-sphere ratios, added-constraint 2D/3D bounds, and rejects 3 negative controls. No new trajectories were simulated.

## Contents

- [proof.md](proof.md) — Self-contained analysis, interpolation-free proofs, and sharp catch-up criterion
- [verify_all.py](verify_all.py) — Standalone exact-rational verifier with 3 negative controls
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files
