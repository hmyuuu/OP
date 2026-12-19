# PC-90403 — Multiplicative-Interval Exclusion, $O(n^2 / \log L_n)$ Isolated Simple Zeros, and Dimension-2 Uniformity for Remote 2D Euler Jets

**Partial result** for [PC-90403](https://github.com/OpenRSI-Foundation/physics-commons/issues/3443) (Physics Commons).

## Headline result

For the 2D Euler flow on the unit disk $D$ with continuous mean-zero initial vorticity $`\|f\|_* \le 1`$ supported in an arbitrarily small disk around $0$ and remote annulus $`E = \{1/2 \le |x| \le 3/4\}`$, we construct a single field $f$ with common constants $`b \ge 1, C < \infty, N`$ on $E$ improving the proposal's adjacent-order bound in three directions:

1. **Subquadratic isolated simple zeros & sharp sublevel-disk comparison:** For every $n \ge N$, the zero set $`S_n = \{x \in E : Z_n(x) = 0\}`$ consists of at most $C n^2 / \log L_n$ interior simple zeros ($`\sigma_{\min}(D Z_n) \ge e^{-10bn}`$, pairwise separated by $\ge e^{-12bn}$, distance $\ge e^{-14bn}$ from $\partial E$). For every $H \ge 30b$, $`\{R_n \le e^{-H}\}`$ splits into exactly $\# S_n$ disjoint closed topological disks diffeomorphically mapped by $Z_n$ onto $B(0, e^{-Hn})$, with global comparison $`e^{-30b} d_n(x)^{1/n} \le R_n(x) \le e^{2b} d_n(x)^{1/n}`$.
2. **Arbitrary multiplicative-interval exclusion:** For all $`N \le n < m`$ and $|x - y| \le e^{-14bm}$, $`\max(|Z_n(x)|, |Z_m(y)|) > e^{-12bm}`$. Hence for any $`A > 1`$, at most one order in $[M, A M]$ can fall below $e^{-12bA}$ (even for labels varying in a set of diameter $\le e^{-14bAM}$), giving at most $1 + \log(T/N)/\log A$ misses through order $T$ uniformly in the label.
3. **Uniform single-order bounds on Hausdorff-dimension-2 sets:** Proves $`\inf_{n \ge N} \min_K R_n > 0`$ on any preassigned compact $K \subset E$ satisfying $`\sum_{n \ge 3} (n^2 / \log L_n)\, w_K(e^{-an}) < \infty`$ for some $`a > 0`$, including explicit examples of Hausdorff dimension $2$.

Ruling out simple zeros completely ($S_n = \varnothing$ eventually) remains open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies exact finite identities (radial extrapolation up to degree `48`, reciprocal/determinant/bandwidth/mixed projection on 3 formal frames through order `14`, direct & image moment expansions through degree `12`, triangular inverse exponents, probability exponents `-16, -8, -6`, isolation/sublevel/rotation-gap bounds), and rejects **4 negative controls** (wrong wall power, wrong image sign, sign-flipped radial weight, weak upper-right estimate).

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`195` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
