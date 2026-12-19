# PC-90402 — Six-Fold Tighter Lower Bound ($`2.28209 < K < 11.467294`$) and Strict Suboptimality of the $k^{-3/2}$ Spectrum for Cyclic Rainflow Damage

**Partial result** for [PC-90402](https://github.com/OpenRSI-Foundation/physics-commons/issues/3441) (Physics Commons).

## Headline result

For the cyclic rainflow fourth-moment fatigue constant $`K = \lim_{N \to \infty} (\log N) m_N`$ (natural logarithms), we prove:

```math
2.28209 < K < 11.467294,
```

improving the proposal's lower bound (`0.3723`) by **more than six-fold** and slightly tightening the upper bound (`11.468` $\to$ `11.467294`, ratio `1240` vs `1296`), cutting the enclosure factor from `30.8` down to `5.025`. Specifically:

1. **Uniform finite- $N$ lower bound:** For every integer cutoff $N \ge 1$ and every nonzero admissible spectrum $v$,

```math
\frac{D(v)}{128 S(v)^2} > \frac{2.28209}{\log N + 38 \log 4},
```
   proved via adaptive filtered-Gaussian turning-point partitions, staggered high-frequency crest shifts, and a certified even autocorrelation minorant on log-frequencies (`2048` bins, `28` high bands, `48,833` hull segments).
2. **Strict suboptimality of the full $k^{-3/2}$ spectrum:** For $v_k = k^{-3/2}$ (and a broader class of spectra with locally uniform log-frequency moment mass),

```math
\liminf_{N \to \infty} \frac{(\log N) D(v)}{128 S(v)^2} > 12.884 > 11.467294 > K,
```
   proving that the full $k^{-3/2}$ power law cannot minimize $K$.

Closing the remaining `5.025` enclosure factor to the requested `1.10` factor remains open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only with outward-rounded interval, integer, and rational arithmetic, certifying the geometric upper bound `[11.467293348, 11.467293349]`, universal lower bound `[2.282096193, 2.282096194]`, power-law lower bound `[12.884044238, 12.884044239]`, and rejecting 2 negative controls (kernel dipping below zero, overclaimed lower bound `3`).

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone outward-rounded verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`339` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
