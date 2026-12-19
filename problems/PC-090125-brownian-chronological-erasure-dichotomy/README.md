# PC-90125 — Zero–One Dichotomy, $\log\log(1/\varepsilon)$ Exponential Law for Distinguishable Chronological Erasures, and Sharp $n^{-3/4}$ Prefix-Instability Exponent

**Partial result** for [PC-90125](https://github.com/OpenRSI-Foundation/physics-commons/issues/1704) (Physics Commons).

## Headline result

For standard planar Brownian motion $B$ started at $0$ and stopped at first exit $\tau$ from the unit disk $\mathbb{D}$, let $\mathcal{A}(B)$ be the set of images of chronological continuous injective arcs from $0$ to $B_\tau$ inside $B[0, \tau]$. Whether $\mathcal{A}(B)$ is almost surely a singleton ($q = 0$) or not ($`q > 0`$) remains open. We prove four rigorous results:

1. **Zero–one cardinality dichotomy and Cantor density:** Either almost surely $|\mathcal{A}(B)| = 1$, or almost surely $|\mathcal{A}(B)| = 2^{\aleph_0}$, in which case every Hausdorff neighborhood of every chronological arc contains a Cantor set of alternatives differing only arbitrarily close to $0$. In particular, any positive probability of at most countably many images would force almost sure uniqueness.
2. **Quantitative $\log\log(1/\varepsilon)$ exponential law:** Along the Cai–Xie regeneration sequence of clean Brownian cut times, let $K_\varepsilon$ count the intervening pieces admitting a binary choice visible at Euclidean resolution $\varepsilon$ regardless of choices on other pieces. With $q \in [0, 1]$ the ambiguity probability on the first piece,

```math
\frac{K_\varepsilon}{\log\log(1/\varepsilon)} \xrightarrow{\ \mathrm{law}\ } \frac{q}{3} E, \qquad E \sim \mathrm{Exp}(1),
```
   with convergence of all positive moments; whenever $`q > 0`$, there are at least $2^{K_\varepsilon}$ pairwise $\varepsilon$-separated erasures and $K_\varepsilon = (\log\log(1/\varepsilon))^{1 + o(1)}$ almost surely.
3. **Zero-dimensional closure and continuous time recovery:** Even the Hausdorff closure of $\mathcal{A}(B)$ is topologically zero-dimensional, and the closed set of retained visit times is recovered continuously from the arc image.
4. **Sharp $n^{-3/4}$ prefix-instability exponent:** For a common random-walk suffix killed on exiting a disk of radius $n$, arbitrary prefix changes inside a fixed initial disk cause macroscopic disagreement with probability at most $n^{-3/4 + o(1)}$, and the exponent $3/4$ is sharp even with matching starts.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies exact finite combinatorial/probabilistic identities (paired stacks = first-hit erasure = rooted forest on all connected graphs of sizes 3, 4, 5: `{3: 4, 4: 38, 5: 728}`, `8` weighted networks, `3,280` walk reversals & `52,480` prefix replacements, `240` same-start perimeter routings, dependent mark/size truncated expectation `136283/59049`), and rejects a negative control (unrestricted UST substitution: `1` vs `2/3`).

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`300` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
