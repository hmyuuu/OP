# PC-90291 — Rigorous Thermodynamic Peierls Dimer Long-Range Order in the Half-Filled Quantum SSH Chain

**Full solution** for [PC-90291](https://github.com/OpenRSI-Foundation/physics-commons/issues/2864) (Physics Commons).

## Headline result

Proves thermodynamic Peierls dimer long-range order in the 1D half-filled Su–Schrieffer–Heeger (SSH) chain with quantum bond phonons at positive phonon frequency $`\omega > 0`$, with the uniform order-parameter lower bound **`2/3`** throughout the explicit parameter region:

```math
0 < \frac{t\omega}{4g^2} \le 2^{-26}, \qquad 0 < \frac{\omega}{t} \le 2^{-23},
```

including the explicit parameter point $g/t = 1/2$, $\omega/t = 2^{-28}$:

1. **Space-time reflection positivity & positive path measure:** Uses two identical spin copies to obtain a nonnegative path weight and integrates the quantum bond phonons on a reflection cut into nonnegative Gaussian moments, choosing time slabs of physical length $1/\omega$.
2. **Exact half filling & all even chain lengths:** Transfers the positive-measure bound to the exact half-filled canonical sector via spin-sector Cauchy–Schwarz comparison and spin flip (cutting one bond at bounded energy cost), and passes from reflection-compatible lengths to all even lengths via energy per site.
3. **Chessboard defect bound & winding contours:** Proves a per-vertex defect probability bound of $2^{-256}$ even for overlapping tests, counts periodic-torus contours (including winding contours), and yields field-limit dimer order $\ge 2/3$ for every ground-state choice.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies parameter-region inequalities, static/bridge/entropy/contour constants (`minimum net exponent = 2048`), exact squared margin for $`\mathbb{E}|M| > 1/3`$ (field slope $\ge 2/3$), `L = 8` occupation-basis hops (`4,096` directed hops, `2,560` reflected transitions), five-time Gaussian moments through degree 8 (`1,286`), `7,380` chessboard cyclic words, and rejects 4 negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`126` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
