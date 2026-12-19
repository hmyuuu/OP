# PC-4438 — Certified Floquet–Magnus convergence radii for L = 6..21 and asymptotic bounds

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-4438
- **Field:** Mathematical physics / Floquet many-body quantum systems
- **Claim:** Partial result (certifies two-sided Taylor convergence radii $R_L/\hbar$ for all six requested chain lengths $L = 6, 9, 12, 15, 18, 21$—agreeing with $2\pi\hbar/W_L$ within `0.05%` and resolving half-gaps down to $2.6 \times 10^{-18}$ at $L = 21$—proves an improved asymptotic lower bound $`\rho_L \ge 2\pi/W_L + c/L^3`$ and an unconditional upper bound $\limsup \rho_L \le 1.1928$, and shows any fixed-factor excess over $2\pi/W_L$ forces exponentially many exact real crossing pairs; whether $R_L \to 0$ unconditionally remains open)

## Main result

For the periodic spin- $1/2$ chain of D'Alessio and Rigol ($3 \mid L$, $L/3$ down spins, zero momentum, even reflection parity) driven over two half-periods by $`H_\pm = (1 \pm 0.2)H_{\mathrm{nn}} + 0.8 Z`$, with $`\rho_L = R_L/\hbar`$ and average-Hamiltonian sector bandwidth $`W_L = \lambda_{\max}(H) - \lambda_{\min}(H)`$:

1. **Asymptotic lower & unconditional upper bounds:** For all sufficiently large $3 \mid L$,

```math
\rho_L \ge \frac{2\pi}{W_L} + \frac{10^{-5}}{L^3}, \qquad \limsup_{3 \mid L,\, L \to \infty} \rho_L \le 1.1928
```

   (using exact traced phase-square Taylor coefficients through degree 18).
2. **Exact-crossing dichotomy:** With $`t_* = 2\pi/W_L + \Theta(L^{-3})`$ and $\epsilon_L = \exp(-a L \log L)$, $`\rho_L \ge t_* - \epsilon_L`$, and $`\rho_L > t_* + \epsilon_L`$ forces an exact repeated real eigenvalue within $\epsilon_L$ of $`t_*`$ whose analytic-log phases differ by $2\pi$. More strongly, any fixed-factor excess $`\rho_L > (1+\delta)2\pi/W_L`$ (including an $L^{-1/2}$ scaling) forces exponentially many exact real crossing pairs.
3. **Certified two-sided radii for $L = 6, 9, 12, 15, 18, 21$ (no genericity assumption):** Every nearest singularity is an off-real-axis quartet from the two edge levels, with $`\rho_L W_L / (2\pi) \in [0.9995, 1.0003]`$:
   - $L = 6$ (dim 3): $\rho_6 \in [0.77611364078836, 0.77611364078837]$
   - $L = 9$ (dim 7): $\rho_9 \in [0.45044965119500, 0.45044965119501]$
   - $L = 12$ (dim 29): $\rho_{12} \in [0.28716322990, 0.28716324410]$
   - $L = 15$ (dim 111): $\rho_{15} \in [0.21151936166282, 0.21151936166337]$
   - $L = 18$ (dim 561): $\rho_{18} \in [0.16724271457675615, 0.16724271457675622]$
   - $L = 21$ (dim 2,829): $\rho_{21} \in [0.138278301727941500629, 0.138278301727941500631]$ (half-gap $\approx 2.64 \times 10^{-18}$).

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact rational / fixed-point integer arithmetic, rejects `-O`): verifies all 64 neutral-hop inequalities, exact degree-4..18 phase-square Taylor coefficients yielding $\limsup \rho_L \le 1.1928$, static gaps, isolation, and two-sided complex singularity enclosures for all six sizes $L = 6, 9, 12, 15, 18, 21$ (including the 2,829-dimensional sector), and rejects a zero-potential negative control. The infinite-size analytic proof is not Lean-formalized and requires independent expert review.

## Contents

- [proof.md](proof.md) — Self-contained proof, branch tests, and certified table for $L = 6 \dots 21$
- [verify_all.py](verify_all.py) — Standalone exact/fixed-point verifier with negative control
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files
