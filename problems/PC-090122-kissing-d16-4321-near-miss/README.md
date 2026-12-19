# PC-90122 — Certified 4,321-Point Near Miss ($`c < 0.5052508703`$) and Sharp Fixed-Shell Insertion Obstructions in Dimension 16

**Partial result** for [PC-90122](https://github.com/OpenRSI-Foundation/physics-commons/issues/1665) (Physics Commons).

## Headline result

The kissing-number question $\tau_{16} \ge 4321$ remains open. We prove three exact results:

1. **Improved 4,321-point integer near miss:** An explicit, optimizer-free coordinate recipe (`vectors.txt`, 4,321 integer vectors in $\mathbb{R}^{16}$) achieves exact maximum squared cosine

```math
   c(X)^2 = \frac{332808514811763493601249082409}{1303707874186124460052667298224},
   \qquad 0.5052508702590439 < c(X) < 0.5052508702590440,
```
   across all $9{,}333{,}360$ unordered pairs (`267,600` pairs $`> 1/2`$, `140,280` pairs $= 1/2$, `240` maximizing pairs, first maximizing pair `(481, 4321)`), reducing the `#1665` baseline excess over $1/2$ (`0.512082`) by **more than 56.5%**. Both our standalone exact-integer verifier and `#1665`'s pinned `check_kissing.py` (`f1e9e3b`) agree on every count and on the maximum cosine.
2. **Sharp insertion obstruction for Takhanov's Latin-cube family:** Proves the exact insertion bound $3/(4\sqrt{2}) \approx 0.530330$ for adding one point to any unchanged configuration in Takhanov's Latin-cube family (including Cohn–Li's odd configuration), and characterizes all equality cases: at most `2,048` directions attain $3/(4\sqrt{2})$, and all `2,048` can coexist at that threshold.
3. **Sharp Barnes–Wall fixed-shell insertion bound:** Proves the exact insertion threshold $1/\sqrt{3} \approx 0.577350$ for the unchanged Barnes–Wall shell via Walsh symmetry (matching `#1665`'s numerical estimate, witnessed at `135` pairs).

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies all `9,333,360` unordered pairs of `vectors.txt` in exact integer arithmetic, checks Walsh symmetry, the `2,048` optimal insertions, and rejects a damaged near-duplicate negative control.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`vectors.txt`](vectors.txt) — exact integer coordinates of the 4,321 vectors in $\mathbb{R}^{16}$
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`171` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
