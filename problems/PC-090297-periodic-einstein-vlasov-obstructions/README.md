# PC-90297 — Rigidity Obstructions (Local Radial Reflection Symmetry & Kurth-Type Moving Profiles) and Sharp Compactness Gap for Periodic Einstein–Vlasov Stars

**Partial result** for [PC-90297](https://github.com/OpenRSI-Foundation/physics-commons/issues/2870) (Physics Commons).

## Headline result

For classical spherically symmetric time-periodic ($`T > 0`$) 4D Einstein–Vlasov solutions with ADM mass $`M > 0`$, uniform spatial support radius $R$, orthonormal momentum bound $P$, $F = \sup f$, $\Omega = P^2/(1 + P^2)$, $d = 1/(1 + 2\Omega)$, and $B = 1 - d^2 \in (0, 8/9)$, we prove four rigorous obstructions and bounds:

1. **Moving support & infinite-dimensional span in both phase spaces:** If $m_t \not\equiv 0$, in both orthonormal and canonical radial momenta every open subinterval of a suitable time interval has snapshots spanning an infinite-dimensional space, with open phase regions alternating between empty and populated — ruling out weakly time-analytic distributions and convergent amplitude expansions with finite time harmonics at each order.
2. **Rigidity under moving profiles and local radial reflection symmetry:** Excludes carrying a fixed profile by a common radial relabeling and polynomial changes of radial momentum (including Newtonian Kurth-type scaling/shift pulsations), and proves that **local radial momentum reflection symmetry** in any space-time-varying local rest frame (allowing anisotropic radial/tangential pressures) forces rigidity ($m_t \equiv 0$).
3. **Mass-by-mass average compactness bound:** Across arbitrary vacuum gaps, $`2M/R \le \frac{1}{T}\int_0^T (2M / R_M(t))\,dt < B`$, with a weighted version at every enclosed Hawking mass $a \in (0, M]$ and an explicit period bound on brief excursions above $B$.
4. **Quantitative compactness gap with sharp static exponent:** Whenever $x = 2M/R \ge B/2$,

```math
B - x \ge c(P) \min\{1, (F R^2)^{-2/5}\} + \frac{1 + \Omega}{2 L M T} \int_0^T\!\!\int_0^R \frac{1 - z}{z^5} \frac{m_t^2}{m_r}\,dr\,dt,
```
   and we construct classical static massive Einstein–Vlasov shells with $F R^2 \to \infty$ attaining $B - x = \Theta((F R^2)^{-2/5})$, proving sharpness of both $B$ and the $-2/5$ exponent when static solutions are allowed.

Existence of genuinely time-periodic relativistic Einstein–Vlasov stars in the full classical class remains open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, checks all exact formal identities (frozen-field & canonical transport, moving-profile polynomial pair identity, Lorentz moments & boosted Hessian, reflection split & level-graph bracket, curvature reduction, angular divergence, moving flux, motion weight $z^{-5}$, collar power $2/5$, static shell ODE/moments), and rejects **4 negative controls**.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`146` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
