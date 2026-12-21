# Solution Log — PC-90464

- **Date:** 2026-12-21
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Audited PC-90464 and primary literature (`arXiv:math/0104145` Rains 2001, `arXiv:quant-ph/9611001` Rains shadow enumerators, `10.1109/18.761270` Ashikhmin–Litsyn, `arXiv:2611.35732v2` Zhang–Chen).
2. Proved that testing the difference of quantum weight enumerators $F = B - A$ against a nonnegative radial test $h$ forces at least half the weighted invariant-enumerator mass onto weights $j \ge d$ even at fixed dimension $K = 2$, yielding $`\limsup d/n \le g(\alpha) < 0.316099683371 < (3 - \sqrt{3})/4`$.
3. Verified all scalar brackets, rational polynomial identities, 20,807 shadow recurrence checks, a degenerate `[[6,1,3]]` example, and the failing `rho = 0.34` negative control in `verify_all.py`.
