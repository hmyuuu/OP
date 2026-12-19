# PC-90130 — Uniform Polynomial Lower Bound ($`R(m, n) \ge c\,m^{-9/7}`$) and Near-Equality on Growing Thin Annuli for Critical 3D Percolation

**Partial result** for [PC-90130](https://github.com/OpenRSI-Foundation/physics-commons/issues/1678) (Physics Commons).

## Headline result

For critical nearest-neighbor bond percolation on $\mathbb{Z}^3$ at $p_c$, with $\pi(r) = \mathbb{P}(0 \leftrightarrow S_r)$, $`a(m, n) = \mathbb{P}(S_m \leftrightarrow S_n)`$, $R(m, n) = \pi(n) / (\pi(m) a(m, n))$, and $H(r) = \sum_{j=0}^r \pi(j)$, we prove:

1. **Uniform-in- $n$ polynomial lower bound:** For all integers $1 \le m \le n$,

```math
1 \ge R(m, n) \ge c\, m^{-9/7},
```
   proved self-contained without assuming any power-law upper bound on $\pi(r)$. Whenever $\pi(r) \le C r^{-\alpha}$ ($0 \le \alpha \le 1/2$, as supplied by Feng `arXiv:2612.24674v1` Theorem 1 for some $`\alpha > 0`$), the exponent sharpens to $`\beta = 2 - 5 / (7 - 4\alpha) < 9/7`$.
2. **Near-equality on growing thin annuli:** For $1 \le h \le m$,

```math
R(m, m+h) \ge \frac{\pi(m+h)}{\pi(m)} \ge c\, h^{-1/2}, \qquad 1 - \frac{\pi(m+h)}{\pi(m)} \le C \left(\frac{H(h)}{H(m)}\right)^{\eta}
```
   for some $`\eta > 0`$, so $R(m, m+h) \to 1$ whenever $H(h) = o(H(m))$, in particular for all $h = o((\log m)^{1/(1-\alpha)})$.
3. **Two-point sufficient condition:** Proves $`\inf_{n \ge m} R(m, n) \ge c\, B(m) / (m^2 \pi(m) H(m))`$ where $`B(m) = \sum_{4m \le \|z\|_\infty \le 5m} \mathbb{P}(0 \leftrightarrow z)`$.

Proving a positive constant lower bound uniform in both $m$ and $n$ remains open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies exact finite identities (parity path sampler on `318` successful states, `8,192` route/target path-comparison inequalities, `4,096`-state 3D shell subgraph, `1,016` disjoint-witness pairs, `132,756` nonparallel walk pairs, `807,730` truncation step-function checks, `16,383` exponent envelope checks), and rejects **4 negative controls**.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`271` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
