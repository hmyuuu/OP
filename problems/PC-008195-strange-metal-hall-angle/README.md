# PC-8195 — Quadratic inverse Hall angle and linear resistivity in a controlled large-N Yukawa–SYK extension

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-8195
- **Field:** Condensed matter physics / strongly correlated electrons
- **Claim:** Complete solution (**Yes** — constructs an explicit fixed-coupling normal-state large- $N$ square-lattice Yukawa–SYK extension at 8% hole doping where, across the fourfold temperature window $1/500 \le T \le 1/125$, the local logarithmic slope of longitudinal resistivity stays within `0.015` of `1` and the local logarithmic slope of $`Q_H = |\lim_{B\to 0} B \cot\Theta_H|`$ stays within `0.030` of `2`, with no intercept subtracted)

## Main result

Extending the 2D square-lattice pair-breaking Yukawa–SYK Hamiltonian of Valentinis–Schmalian–Sachdev–Patel (`arXiv:2511.01030v2`, Phys. Rev. Research 8, 013299) with designed fourfold-symmetric further-neighbor hoppings, a narrow smooth flavor-energy distribution ($\delta = 1/25000$), and soft gapped on-site harmonic bosons ($\eta = 1/100000$, retaining full fermion feedback on the bosons), at fixed density `0.46` per spin per flavor (8% holes):

1. **Sustained local scaling exponents across a 4× temperature window:** For all sufficiently small fixed positive Yukawa variances $`\lambda > 0`$ (taking $B \to 0$ at fixed $`\lambda > 0`$ before passing to weak coupling), on the entire interval $1/500 \le T \le 1/125$:

```math
|\dot{\log \rho} - 1| < 0.015, \qquad |\dot{\log Q_H} - 2| < 0.030,
```

   and there exist temperature-independent constants $`a_\rho, a_H > 0`$ with $`|\rho/(a_\rho T) - 1| < 0.015`$ and $`|Q_H/(a_H T^2) - 1| < 0.022`$ (no intercept subtracted).
2. **Physical mechanism:** Near the Fermi energy, energy contours rotate through a small angle as their area grows, preserving the density of states while creating a narrow positive Hall-weight pulse (`integral Y > 49795415839 / 217600000000000000`) with negligible effect on longitudinal weight. Thermal averaging supplies an extra $1/T$ factor to $`|\partial_B \sigma_{xy}(0)| \sim T^{-3}`$ while $\sigma_{xx}(0) \sim T^{-1}$, with fixed Hall sign.
3. **Explicit scope:** Answers the existence question for controlled extensions; leaves open whether second-neighbor hopping $t'$ alone suffices and does not compute a numerical threshold for $\lambda$.

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact rational inequalities, rejects `-O`): certifies the positive Hall-area pulse, fixed-density chemical-potential drift ($|\partial_{\log T}\mu|/T \le 0.000093895$), positive-frequency kernel ($\max \nu/T = 1/100$), weak-coupling exponent deviations (`<= 0.01311` for $\rho$, `<= 0.02424` for $Q_H$ on $[1/500, 1/125]$) with strict margins for the $C^1$ continuation to $`\lambda > 0`$, independent quadrature diagnostics (`n=128` vs `n=512`), and rejects 3 negative controls.

## Contents

- [proof.md](proof.md) — Self-contained microscopic derivation and $C^1$ continuation proof
- [verify_all.py](verify_all.py) — Standalone exact-rational verifier with 3 negative controls
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files
