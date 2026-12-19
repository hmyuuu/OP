# PC-90292 — Attainment, Global Minimality, and $H^1$ Orbital Stability for Continuum Exchange-Only OEP in 3- and 4-Electron Coulomb Molecules at Large Nuclear Charge

**Partial result** for [PC-90292](https://github.com/OpenRSI-Foundation/physics-commons/issues/2865) (Physics Commons).

## Headline result

Whether the continuum exchange-only optimized effective potential (OEP) attains its Coulomb molecular minimum for general electron counts and arbitrary nuclear charges remains open. We prove a partial attainment theorem for **three- and four-electron Coulomb molecules** with one sufficiently large nuclear charge $Z$ and arbitrary fixed satellite nuclei (no molecular symmetry assumed):

1. **Certified positive linear 2s–2p splitting:** Exact rational radial-integral certificates prove strictly positive linear OEP splitting in scaled units:
   - **$N = 3$:** trial splitting in `(72558, 72559) × 10^{-6}`, residual `< 7 × 10^{-6}`, certified exact OEP splitting $`> 63458 \times 10^{-6}`$ (core gap `464/6561`).
   - **$N = 4$:** trial splitting in `(88096, 88097) × 10^{-6}`, residual `< 13 × 10^{-6}`, certified exact OEP splitting $`> 71196 \times 10^{-6}`$ (four-electron shell margin `10013/419904`).
2. **Admissible local potential without symmetry:** Resolves the 2s–2p degeneracy for arbitrary satellite nuclei using three temporary dipole multipliers that vanish at the fixed point, producing a bounded continuous correction to the nuclear Coulomb potential.
3. **Global minimality, $H^1$ stability, and uniqueness:** Proves a strict energy penalty for any $2p$ occupation (including mixed-spin 4-electron states), shows energy excess controls squared $H^1$ distance to the constructed orbitals (giving compactness of minimizing sequences at each sufficiently large fixed $Z$), and establishes global minimality and uniqueness modulo the stated symmetries.

**What remains open:** General electron counts $N \ge 5$, explicit nuclear-charge thresholds, and small/moderate nuclear charges remain open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies exact hydrogenic orbitals, Coulomb integrals, shell inequalities (`464/6561` core gap, `10013/419904` 4-electron margin), both $N = 3$ and $N = 4$ linear-splitting certificates, and rejects both $w + 1/r$ negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`256` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
