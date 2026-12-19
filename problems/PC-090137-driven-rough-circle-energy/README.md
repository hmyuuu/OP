# PC-90137 — Sharp Quadratic Energy Envelope ($`E(T) \le \frac{3}{4}\kappa^2 e^{-4L/3} T^2 + O(1+T)`$), 31-Period Regularity, and Mean-Growth Criteria for the Driven Rough Circle

**Partial result** for [PC-90137](https://github.com/OpenRSI-Foundation/physics-commons/issues/1702) (Physics Commons).

## Headline result

For the exact elastic first-contact dynamics of a rough disk in the breathing circle $R(t) = 1 + 0.03\cos(20t)$ ($P = \pi/10$, $`R_* = 0.97`$), we prove four rigorous results replacing the proposal's exponential prefix bound:

1. **Sharp quadratic upper envelope:** Uniformly on every regular prefix of every prescribed launch, at physical time $T$,

```math
E(T) \le \tfrac{3}{4}\kappa^2 e^{-4L(T)/3} T^2 + O(1 + T), \qquad 0.02041129 < \kappa < 0.02041130,
```
   giving $`\limsup M(T)/T^2 \le 3\kappa^2/4 < 0.00031247`$ (subject only to almost-everywhere existence) and normal impact speed $O((1+T)^{1/3})$; the leading envelope is asymptotically attained by actual elastic trajectories with other initial data.
2. **Regularity through 31 drive periods & breakdown restrictions:** Every prescribed launch stays transverse and regular through $31 P \approx 9.74$ (certified potential drop $`> 752.948 > 744`$). Over all finite impact indices combined, at most countably many launch angles hit nontransversely. Any finite accumulation of transverse hits must occur within `0.14` rad before/at minimum radius with zero limiting slip and energy $`< 8.81989`$ (and we construct actual accumulating elastic orbits for other initial data).
3. **Sufficient conditions for linear growth of the equal-time mean:** Proves that either a smooth finite-iterate crossing of a high-speed rolling strip, OR a single regular launch with $E(t)/t^{2/3} \to \infty$ and $\limsup E(t)/t = \infty$, forces $M(T) \ge c'' T$ for all large $T$ (subject to almost-everywhere existence).

Almost-everywhere avoidance of finite accumulation and entry into the accelerating regime for the prescribed speed-30 launches remain open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies exact rational/interval bounds (31-period regularity potential drop `> 752.948`, terminal accumulation energy `< 8.81989`, collision exchange & full bracket, leading spectrum `(-3, 1, 0, -1)`, $\kappa \in (0.020411295, 0.020411296)$, $`3\kappa^2/4 < 0.00031247`$), and rejects **2 negative controls** (claiming 32 periods, reversing the averaging bracket).

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`265` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
