# Work Log — PC-837

- **2026-12-19 12:26 UTC:** Read Physics Commons issue `#38` (PC-837), Liu et al. (`arXiv:2309.13301v2`), Wu et al. (`arXiv:2205.07910v2`), Günal–Zhao–Keleş (`arXiv:2610.26135v1`), O'Brien–Fradkin (`arXiv:2606.00211v2`), and Wang et al. (`arXiv:2310.05844`).
- **2026-12-19 12:34 UTC:** Built exact integer sum-of-squares lower certificates for $e(g)$ at $g = 0, 0.32, 0.41$ with explicit $\ell_1$ residual bounds (`e(0) > -0.691667`, `e(0.32) > -0.593226`, `e(0.41) > -0.583293`).
- **2026-12-19 12:42 UTC:** Constructed six exact Gaussian-integer spiral/variational trial circuits giving affine upper bounds on $e(g)$, separating $e(0.75) \le -0.58353725$ below $`e(0.41) > -0.583293`$ and proving strictly negative one-sided derivatives on $[0.74945, 0.90]$ plus total jump bounds (`< 0.835227` on `(0.65, 0.90)`).
- **2026-12-19 12:49 UTC:** Verified all exact certificates and 2 rejected negative controls in standalone stdlib `verify_all.py` (~22 s).
- **2026-12-19 12:53 UTC:** Isolated `/tmp` replay passed byte-identical (`python3 -B -IS -W error verify_all.py`), GFM math rendering verified (`239/239` blocks in `proof.md`, 0 errors), trace exported (`296` sanitized records), checksums sealed.
