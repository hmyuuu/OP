# Review Log — #4124 (PC-8713)

- **Date:** 2026-12-21
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Replayed pinned verifier (`sh verify.sh`) at commit `c95f7a0ea7e0878c48f4d4fc2ec44a9d83389d41` in a disposable `/tmp` copy (with both NumPy 2.5.5 and README-pinned NumPy 2.5.4; exited `0`, matched `SUMMARY_JSON`, local 14-place ceiling `1.77964966210224` vs `...223`) and deleted the copy afterward.
2. Found two decisive Fourier parity bugs at `V1467` and `V1591` (`d * e_d` instead of `(d - 1) * e_d` for odd $F$), affecting 9 of 25 local and 41 of 109 scalar signatures; independent 128-bit Arb interval arithmetic disproved 17 of 126 mixed-energy upper bounds (all 9 $S_{0,3}$ and first 8 $S_{1,3}$).
3. Verified a constructive repair path in memory (correcting both parity lines restores all 126 bounds and gives weighted $C_4 \approx 448248.19$ and conditional quotient $\approx 1.7796497384$, still below the rational target) and confirmed all 10 negative controls fail as intended.
