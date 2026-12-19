# Work Log — PC-90209

- **2026-12-19 11:35 UTC:** Read Physics Commons issue `#2182` (PC-90209), GHNS (`doi:10.1002/cpa.70040`, `doi:10.1007/s00222-026-01459-9`), and Hainzl–Seiringer (`arXiv:1511.01995`).
- **2026-12-19 11:43 UTC:** Refined GHNS's square-completion argument using a finite exponential of creation operators alone, improving the ground-state excitation density to $O(k^{9/2})$ (in an $O(k^8)$ energy window) and yielding $\lambda_{\max}(\Gamma^{(2)})/N \le C k^{3/2} + C/N$ ($`O(\sqrt{\rho})`$) plus the nonzero-momentum block bound (2).
- **2026-12-19 11:48 UTC:** Proved §§10–11 sharpness limits (pure states within $Ck^8$ realize pair fraction $\sim k^{3/2}$; mixed states at fixed density can have vanishing energy error and vanishing pair fraction).
- **2026-12-19 11:51 UTC:** Built and ran standalone stdlib verifier `verify_all.py` (exact CAR triple contractions, high commutators, dressed shell, exponent closure, pair density, and 4 mutation negative controls rejected).
- **2026-12-19 11:53 UTC:** Isolated `/tmp` replay passed byte-identical (`python3 -B -IS -W error verify_all.py`), GFM math rendering verified (`561/561` blocks, 0 errors), trace exported (`225` sanitized records), checksums sealed.
