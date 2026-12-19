# PC-5459 — Low-temperature spreading lower bound and bounded-energy escape paths in the 2D Ising t–J_z model

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-5459
- **Field:** Condensed matter physics / strongly correlated quantum dynamics
- **Claim:** Partial result (proves for every fixed $`t/J > 0`$ that the time-averaged mean-square hole displacement obeys $`\liminf_{L\to\infty}\inf_{u\ge 0} \frac{1}{L}\int_u^{u+L} M_2(s/J)\,ds \ge c'(\lambda) e^{4\beta J}`$—forcing any eventual rms localization radius to grow at least as $e^{2\beta J}$ upon cooling, uniformly in the small- $t/J$ Trugman regime—and proves almost-sure bounded-energy escape paths via concatenated six-hop loops at every finite temperature; whether $M_2(\tau)$ remains bounded or becomes diffusive at fixed positive $T$ remains open)

## Main result

On the infinite square lattice for the spin- $1/2$ antiferromagnetic Ising `t–Jz` model with $`\lambda = t/J > 0`$, $s = J\tau$, $b = \beta J$, and frustrated-bond probability $\rho \asymp e^{-2b}$:

1. **Ballistic window & arbitrarily late time-averaged lower bound:** For every $`\lambda > 0`$, there exist $`a, c, S_0 > 0`$ such that

```math
c s^2 \le M(s) \le 8\lambda^2 s^2 \quad (S_0 \le s \le a/\rho), \qquad \frac{1}{L}\int_u^{u+L} M(s)\,ds \ge c \min\{L^2, \rho^{-2}\} \quad (u \ge 0, L > 0).
```

   In particular, $`\liminf_{L\to\infty}\inf_{u\ge 0}\frac{1}{L}\int_u^{u+L} M(s)\,ds \ge c'(\lambda) e^{4b}`$, so any uniform-in-time or eventual rms localization radius must grow at least as $e^{2\beta J}$ upon cooling (improving on the naive $\rho s^2$ union bound via an averaged transition-amplitude estimate costing $\rho s$).
2. **Uniform small-hopping Trugman bound:** For sufficiently small $`\lambda > 0`$ with $w = \lambda^6 s$, absolute constants $`C_0, c_0, a_0 > 0`$ give $M(s) \ge c_0 w^2$ ($`C_0 \le w \le a_0/\rho`$) and time-averaged $M(s) \ge c_0 \rho^{-2}$ on windows $L \ge 2a_0/(\lambda^6 \rho)$ (no $\lambda^6$ loss in distance).
3. **Bounded-energy escape paths & spectral criterion:** Proves almost-sure existence of bounded-energy escape paths at **every** finite temperature using only concatenated six-hop diagonal loops (repairing background spins via an explicit 240-hop word), proves existence of $\lim_{s\to\infty} M(s)/s^2$, and gives a fixed- $T$ spectral criterion for boundedness.

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact rational/combinatorial arithmetic, rejects `-O`): verifies all 32,768 local spin-update signs, 256 sector/intertwining checks, 5,460 clean walk prefixes (exactly 8 translating walks at 6 hops), sixth-order dispersion coefficient `-128/675` and mean-square limiting velocity `8192/455625`, the 240-hop repair word across 256 colorings, 12 exact translated-row rational models, two-time separation, and rejects 2 negative controls.

## Contents

- [proof.md](proof.md) — Self-contained proof of thermal spreading bounds, Trugman regime, and escape-path construction
- [verify_all.py](verify_all.py) — Standalone exact-arithmetic verifier with 2 negative controls
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files
