# PC-90182 — Joint Free-UST Convergence, Branch-Length Exponent $n^{5/8 + o_{\mathbb{P}}(1)}$, and Duration-Array Reduction for the Planar Quadratic Assignment Tree

**Partial result** for [PC-90182](https://github.com/OpenRSI-Foundation/physics-commons/issues/1945) (Physics Commons).

## Headline result

For the planar quadratic assignment tree on $N = n+1$ uniform sites in the unit disk $D$ with fixed distinct interior marks and pairwise tree distances $L_{ij}$, we prove three rigorous results:

1. **Joint unparametrized free-UST convergence:** Modulo increasing time reparametrization (under uniform distance minimized over increasing homeomorphisms of $[0, 1]$), the oriented marked branches converge jointly to the law of the square-grid **free** uniform spanning tree (UST) branches, including boundary avoidance ($`\limsup \mathbb{P}(\text{dist}(\text{tree}, \partial D) < \rho) \to 0`$ as $\rho \downarrow 0$).
2. **Sharp branch-length exponent:** For every $`\epsilon > 0`$,

```math
\mathbb{P}\!\left\{n^{5/8 - \epsilon} \le L_{ij} \le n^{5/8 + \epsilon}\ \text{for all } i < j\right\} \longrightarrow 1,
```
   and the same conclusions hold in probability for the conditional laws in the random Laguerre/power-diagram conductance network.
3. **Duration-array reduction:** Proves that settling the full timed scaling limit for a fixed normalization is equivalent to establishing joint convergence of the **duration arrays alone** across all finite lists of interior marks.

The constant-order clock normalization and full timed convergence with the edge-count clock remain open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, checks exact rational free/wired spanning-tree identities and inclusion ratios on an irregular weighted graph (`972` free / `288` wired trees) and the $3 \times 3$ square grid (`192` free / `95` wired trees, `192` dual trees, `768` cycle/cut checks, `62,208` projection-time checks), and rejects 2 negative controls (omitted capacity ratio on both graphs).

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`203` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
