# Research and Verification Log — PC-4566

- **Date:** 2026-12-20
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Reviewed PC-4566 and primary sources (`doi:10.1103/yx73-dk86`, `arXiv:2207.00025`, `arXiv:2310.03078`).
2. Constructed an exact $q = 4$ monitored dual-unitary brickwork circuit (`W` = fermionic SWAP on data + ordinary SWAP on flag) with independent Bernoulli($p$) nearest-neighbor pair measurements and unbounded operator spreading of every outcome projector.
3. Proved the exact phase diagram ($p_c = 2c$), with entropy in bits under two-origin averaging: $S_\ell = \ell\, h_2(c/2)$ at $p = 0$, volume-law entropy density $(1-p)\delta^2/a$ for $`0 < p < p_c`$, exact $\sqrt{\ell}$ critical scaling at $p = p_c$, area law for $`p > p_c`$, and length-scale exponent $\nu = 2$, handling crossing signs via Majorana/path analysis and proving equivalence of coherent and refined record averages.
4. Independently replayed `python3 -B -IS -W error verify_all.py` in an isolated temporary directory: exit code `0`, byte-for-byte match against `verification_output.txt`, and confirmed `python3 -O verify_all.py` exits with code `1`.
