# PC-90133 — Certified Denominator Exclusion ($`q > 5.643 \times 10^{2089}`$) and Degree-16 Algebraic Exclusions for the 1+3 Brownian Pursuit Survival Exponent

**Partial result** for [PC-90133](https://github.com/OpenRSI-Foundation/physics-commons/issues/1683) (Physics Commons).

## Headline result

Whether the Brownian survival exponent $\beta$ for one leader and three pursuers is irrational remains open. We prove a 4,180-digit certified enclosure of the ground-state eigenvalue $\lambda_1$ (via Biroli's corner expansion with an independent proof of branch selection and stability across $15/4 \le \lambda_1 \le 6$, requiring neither numerical root-finding trust nor prior published digits), yielding:

1. **Rational denominator exclusion ($`q > 5.643 \times 10^{2089}`$):** If $\beta = p/q$ is rational, then

```math
   q > 5.64392528945 \times 10^{2089},
```
   improving `#1683`'s $4 \times 10^{52}$ bound by more than 2,037 orders of magnitude (together with certified denominator bounds $`> 5.138 \times 10^{2089}`$ for $2\beta$, $`> 3.074 \times 10^{2089}`$ for $2\beta + 3/2$, $`> 1.206 \times 10^{2089}`$ for $\lambda$, and $`> 2.16 \times 10^{2088}`$ for $\kappa$).
2. **Certified algebraic-relation exclusions through degree 16:** Replaces heuristic PSLQ searches with rigorous integer-enclosure exclusions of every nonzero integer polynomial $P(\beta) = 0$ up to:
   - degree $\le 2$, height $\le 10^{1390}$,
   - degree $\le 4$, height $\le 10^{833}$,
   - degree $\le 8$, height $\le 10^{462}$,
   - degree $\le 16$, height $\le 10^{243}$.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, refuses `-O`, checks quartic diagonal identities and rational stability bounds, certifies both infinite residuals $\le 10^{-4180}$ (`N = 5400`, `14,100` fixed-point bits, $|\lambda_1 - L/Q| \le 40 \cdot 10^{-4180}$), computes the exact minimum denominator and degree-2..16 polynomial exclusions, and rejects the shifted-first-row negative control (~18 s single-threaded).

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`151` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
