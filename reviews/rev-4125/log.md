# Review Log — #4125 (PC-1039)

- **Date:** 2026-12-21
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Replayed pinned verifier (`sh verify.sh`) at commit `8e1ee52d5c10a5d35fd20d472654628f88de80c9` in a disposable `/tmp` copy (exited `0` in 239.34 s; every scientific field matched byte-for-byte; 154 formatting calls audited against exact binary endpoints; negative-weight mutation failed as intended) and deleted the copy afterward.
2. Found three substantive proof issues: unphysical branch in the printed Mandelstam domain ($s=12, t=64, a=400, b=5$ counterexample; code avoided it by starting at the larger root), unproved exact even-spin asymptotic rate (Legendre $Q_J$ series does not terminate), and false $`\mu_8/\mu_7 \approx 2.57`$ ratio (independent enclosure `4.875–4.988`), plus missing dispersion/interchange hypotheses.
3. Verified all 8 independent mutation controls (9 total) fail as intended.
