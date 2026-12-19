# PC-2609 — Near-T_g shear-thinning crossover stress and RFOT thinning-law bounds in Vitreloy 1 & 4

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-2609
- **Field:** Condensed matter physics / supercooled liquids / rheology
- **Claim:** Partial result (identifies a factor-of-two discrepancy between the RFOT energy balance and printed thinning exponent, derives conditional bounds on near- $T_g$ crossover stress and thinning shape from published Vitreloy 1 flow curves—excluding the literal RFOT activated thinning branch for $p \ge 0.130$ at 623 K whenever $\eta_m \le 1\text{ Pa}\cdot\text{s}$ and requiring $`>4.10\times`$ stiffening to extrapolate $\dot\gamma_q \propto \tau^{-1.4}$ at $q=0.40$—and evaluates the RFOT scale on Vitreloy 4 using measured ultrasonic moduli; the cooling trend sign remains open within experimental uncertainty)

## Main result

1. **RFOT exponent discrepancy & literal thinning-law exclusion (no plateau, modulus, or entropy needed):** Notes that the RFOT energy balance (`arXiv:0912.2542` Eq. (60)) gives $p = 2\psi/(d-\psi)$ whereas Eq. (61) prints $p = \psi/(d-\psi)$. Testing the literal activated branch $\eta = \eta_m \exp(A\sigma^{-p})$ directly against the padded steady-state Vitreloy 1 flow data at 623 K forces $`p < 0.130`$ for any microscopic prefactor $\eta_m \le 1\text{ Pa}\cdot\text{s}$ (and $p \ge 1/2$ forces $`\eta_m > 3 \times 10^8\text{ Pa}\cdot\text{s}`$; under a 10% plateau allowance, arbitrary positive $p, A, \eta_m$ fail a post-branch convexity test).
2. **Sharp crossover-stress & $\tau^{-1.4}$ stiffening bounds on Vitreloy 1 (`Lu et al.`, `Derlet–Maaß`):** At 40% viscosity with padded stress bars, $\pm 3\%$ rate variation, and $\pm 10\%$ Newtonian plateau variation, the 623/663 K stress ratio has sharp infimum $17/18$, forcing $`G_{623}/G_{663} > 4.10`$ to extrapolate $\dot\gamma_q \propto \tau^{-1.4}$ (`> 2.12` at $q = 0.50$; also gives a plateau-free test requiring `> 1.20` stiffening at $f = 0.76$). Both positive and negative cooling trends remain admissible inside the experimental error boxes.
3. **Thermodynamic scale & Vitreloy 4 ultrasonic $G(T)$:** Direct tracking of the 40% stress by $\sqrt{GT\Sigma}$ requires $`G_{623}/G_{663} > 1.24`$ under calorimetric excess entropy (`> 1.04` under AG+VFT). On Vitreloy 4 with measured ultrasonic $G(T)$ from 633–690 K, $\sqrt{GT\Sigma}$ increases on heating by `1.040–1.076x` (and `>= 1.006x` from monotone entropy alone).

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact/interval arithmetic, rejects `-O`): verifies all 17 Lu/Derlet–Maaß data pairs, central and padded interval brackets at $q = 0.40, 0.45, 0.50$, opposite-sign witness curves, plateau-free half-level bounds, post-crossover $`p < 0.130`$ & convexity bounds, Vitreloy 1 and Vitreloy 4 thermodynamic scales, and rejects 2 negative controls (non-increasing stress; post-branch convexity failure).

## Contents

- [proof.md](proof.md) — Self-contained derivation, RFOT analysis, and Vitreloy 1 & 4 bounds
- [verify_all.py](verify_all.py) — Standalone verifier with 2 negative controls
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature and experimental data references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files
