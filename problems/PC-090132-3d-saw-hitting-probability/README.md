# PC-90132 — Polynomial Lower Bound for Critical 3D SAW Bridges and Simultaneous $\exp(-C\log L \log\log L)$ Central-Hitting Bounds

**Partial result** for [PC-90132](https://github.com/OpenRSI-Foundation/physics-commons/issues/1681) (Physics Commons).

## Headline result

For critical 3D cubic-lattice self-avoiding walks ($z = 1/\mu$) in $`D_L = \mathbb{Z}^3 \cap \{|x|_2 < L + 1/2\}`$ from $(L+1)e_3$ to $(L+1)e_1$ ($\theta = \pi/2$) or $-(L+1)e_3$ ($\theta = \pi$), let $H_L(\theta, r)$ be the probability of visiting $`\{|x|_2 < rR\}`$:

1. **Simultaneous two-sided hitting bounds (Theorem):** There exist absolute constants $C, L_0$ such that for all $L \ge L_0$, both $`\theta \in \{\pi/2, \pi\}`$, and simultaneously every $`0 < r \le 1/4`$,

```math
   F_L \le H_L(\theta, r) \le 1 - F_L, \qquad F_L = \exp(-C\log L\,\log\log L),
```
   where the lower bound holds even for hitting the single origin vertex $0$ and the upper bound uses paths staying outside the open ball of radius $R/4$. Consequently,

```math
   \sup_{0 < r \le 1/4} \left\lvert \log \frac{H_L(\pi/2, r)}{H_L(\pi, r)} \right\rvert \le C\log L\,\log\log L,
```
   so the log ratio divided by $(\log L)^{1+\epsilon}$ tends to $0$ uniformly for every $`\epsilon > 0`$.
2. **Polynomial critical-bridge lower bound:** Proves a polynomial lower bound for critical 3D self-avoiding bridges with prescribed axial displacement, zero lateral displacement, and any fixed positive width-to-length ratio via largest-drop splitting, successive transverse span release, and sliding two chains of bridges past one another.

**What remains open:** Convergence of the unscaled ratio $`H_L(\pi/2, r)/H_L(\pi, r)`$ and its conjectured iterated limit $1/(2\sqrt{2})$ remain open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies exact $L = 1$ walk counts and critical ratio enclosure, `11,168` largest-drop profiles (`4,111` with same-height child), height/release inequalities ($n \ge 10^{12}$), `9,689` ordered corner pairs, `3,064 + 649` bridge-chain slide maxima, `2,986` pole schedules, and rejects 2 negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`214` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
