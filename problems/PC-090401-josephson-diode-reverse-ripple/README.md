# PC-90401 — Uniform Cells Minimize the Reverse Ripple of a Nearly Ballistic Josephson Diode

**Complete solution (Yes)** for [PC-90401](https://github.com/OpenRSI-Foundation/physics-commons/issues/3454) (Physics Commons).

## Headline result

For every fixed $`c, s > 0`$, we prove the proposed exact asymptotic limit for the minimum reverse current $b_N(c, s)$ of a nearly ballistic Josephson diode:

```math
\lim_{N \to \infty} N b_N(c, s) = 1 + R(c, s).
```

Moreover, for every cell size $M$ (with no spacing or lower-weight assumptions), the equally weighted regular $M$-gon is the **unique** minimizer of the cell maximum up to rotation and merging coincident sites.

### Method
Sampling at a common displacement $\phi/M$ from every site turns the one-sided maximum into a pairwise energy bound with kernel $p$, which is a positive mixture of centered Gaussians. We prove an auxiliary Fourier interpolation lemma: for any half-width $`0 < a \le 1/4`$ and $`L > 0`$, the interval-averaged Gaussian $`g(x) = \frac{1}{2a}\int_{-a}^{a} e^{-L(x-t)^2}\,dt`$ admits a continuous even minorant $h \le g$ interpolating at every nonzero integer $h(n) = g(n)$ ($n \ne 0$) with $`\widehat{h}(t) > 0`$ on $`|t| < 1`$ and $\widehat{h}(t) = 0$ on $|t| \ge 1$. Narrow Gaussians use a paired Hermite interpolant; broad Gaussians use dual Fourier reindexing and tail comparison; the two regimes overlap. Equality forces the first $M-1$ Fourier moments to vanish, uniquely characterizing the regular $M$-gon.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies all exact rational identities and finite sign/tail budgets in the cell proof (scale overlap, paired Hermite identity & degree-6 sign certificates, 3 narrow-Gaussian tail budgets, dual Fourier reindexing on 3 exact meshes, 3rd/4th derivative expansions & 6 sign bounds, Fourier positivity budgets on both intervals, 4 integral tail estimates, physical rounding & forward margin exponents), and rejects 2 negative controls (mutated paired Hermite diagonal correction, tightened integral tail allowance).

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`120` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
