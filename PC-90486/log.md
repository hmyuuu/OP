# Solution Log — PC-90486

- **Date:** 2026-12-21
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Audited PC-90486 and primary sources (`arXiv:1406.3681` Egan–Wanless, `10.1016/0012-365X(91)90280-F` Lam–Kolesova–Thiel, `arXiv:1807.00218` Bernal, `arXiv:1504.06982` Kokkala–Östergård, `10.1103/PhysRevA.92.032316` Goyeneche et al.).
2. Proved N(9) = 10 including arbitrary nonlinear arrays by ruling out A(11, 5) over 9 symbols via both published order-9 classifications (15 MOLS(9, 6) paratopism classes and 4 projective planes of order 9).
3. Verified all exact arithmetic checks, exhaustive slice/orbit reductions, and the failing negative control (14 singular projections) in `verify_all.py` (byte-for-byte reproducible, `-O` rejected).
