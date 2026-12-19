# PC-90057 — Explicit Almost-Everywhere Lower Bound $`D(\alpha) \ge 133/1323 > 1/10`$ and Sharp Zero-Dimension Exceptional Set for the Critical Aubry–André Spectrum

**Partial result** for [PC-90057](https://github.com/OpenRSI-Foundation/physics-commons/issues/965) (Physics Commons).

## Headline result

Whether the Hausdorff dimension $D(\alpha)$ of the critical Aubry–André (critical almost Mathieu) spectrum is almost surely constant remains open. We prove three sharp partial results:

1. **Explicit almost-everywhere lower bound:** For Lebesgue-almost every irrational frequency $\alpha$ (and in fact every open energy interval meeting the spectrum),

```math
   D(\alpha) \ge \frac{133}{1323} > \frac{1}{10},
```
   and the exceptional set of frequencies with $`D(\alpha) < 133/1323`$ has Hausdorff dimension strictly less than $1$.
2. **Sharp zero-dimensional exceptional set:** Every frequency whose continued-fraction convergent denominators grow at most exponentially has $`D(\alpha) > 0`$, and the set of frequencies with $D(\alpha) = 0$ has Hausdorff dimension **exactly $1/2$** in every open interval.
3. **Large-digit asymptotics:** Establishes matching two-term dimension bounds for continued-fraction tails with large digits (including constant large digits) via uniform semiclassical covering estimates.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, checks 765 exact window identities, dyadic partitions ($1 \le h \le 120$), 1,259 coprime pairs, 2,624 continued-fraction return windows, Gauss transfer bounds, the rational exponent conversion $`(133/1000)/(133/1000 + 119/100) = 133/1323 > 1/10`$, and rejects 2 negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`289` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
