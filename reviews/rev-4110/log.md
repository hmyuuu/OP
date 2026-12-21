# Review Log — #4110 (PC-5034)

- **Date:** 2026-12-21
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Replayed pinned commit `a0ff88106cc5b85e365c59c50dc9b83db80473e2` in a disposable copy (byte-for-byte match) and verified Equations (1)–(21) and Haar twirl invariants independently.
2. Identified the MSE-to-fixed-probability inference gap, the $\delta^{-4}$ vs. $\delta^{-2}$ precision exponent error (`proof.md` L229), the diagonal-input requirement for full-state SSEP propagation, and two audit bugs in issue Notes (mutable-list aliasing at $L = 162$ and mismatched marginals in the correlated-state test).
3. Verified all 8 mutation controls fail with exit code 1 and deleted the disposable replay copy.
