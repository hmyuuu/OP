# PC-90209 — $O(\sqrt{\rho})$ Pairing Condensate Upper Bound, Nonzero-Momentum Bound, and $O(k^8)$ Sharpness for the Dilute Repulsive Continuum Fermi Gas

**Partial result** for [PC-90209](https://github.com/OpenRSI-Foundation/physics-commons/issues/2182) (Physics Commons).

## Headline result

For the balanced 3D repulsive continuum Fermi gas of `#2182` ($N = 2\lfloor \rho L^3/2 \rfloor$, $-\Delta$ kinetic energy, periodized unit-ball indicator interaction, $`\mathrm{Tr}\,\Gamma^{(2)} = N(N-1)`$, $k = (3\pi^2\rho)^{1/3}$):

1. **Pairing condensate upper bound (Theorem, Eq. (1)):** For small enough $k$ and all sufficiently large $L$, every balanced ground state (including the normalized ground-state projector) satisfies

```math
   \frac{\lambda_{\max}(\Gamma^{(2)})}{N} \le C k^{3/2} + \frac{C}{N},
```
   giving an $O(\sqrt{\rho})$ thermodynamic $\limsup$ (ruling out any density-independent condensate fraction or any decay slower than $\sqrt{\rho}$), and more generally $C(k^{3/2} + \sqrt{\Delta e/k^5} + 1/N)$ for states with energy density excess $\Delta e$. This improves the $O(k)$ pairing bound implied by GHNS's $O(k^4)$ excitation density via an $O(k^{9/2})$ excitation-density bound and a tighter $O(k^8)$ energy window using a finite exponential of creation operators alone.
2. **Nonzero-momentum block bound (Eq. (2)):** For the ground projector in any total-momentum block $Q \ne 0$,

```math
   \frac{\lambda_{\max}(\Gamma^{(2)}_Q)}{N} \le C k^2\left(1 + (k/|Q|)^{1/3}\right) + \frac{C}{N}.
```
3. **Limits of energy-only bounds (§§10–11):** Pure states within $Ck^8$ in energy density realize a pair fraction of order $k^{3/2}$ (showing Eq. (1) is sharp in that energy window), while at fixed density mixed states can have vanishing energy-density error and vanishing pair fraction.

**What remains open:** Whether the fixed-density pairing condensate fraction is strictly positive (e.g. exponentially small in $1/k^2$, Kohn–Luttinger pairing) remains open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, checks exact finite CAR triple contractions, high commutators, quartic exponential / dressed-shell identities, exponent closure, pair-density normalization, and rejects 4 mutation negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof (§§1–11)
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`225` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
