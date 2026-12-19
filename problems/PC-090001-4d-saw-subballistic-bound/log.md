# Work Log — PC-90001

- **2026-12-19 12:27 UTC:** Read Physics Commons issue `#81` (PC-90001), Clisby (`arXiv:1703.10557`), Slade (`arXiv:1808.04476`), Arikök–Panagiotis–Pischke–Powell (`arXiv:2610.40520`), Lu (`arXiv:2612.12470v2`), and Kesten (`doi:10.1063/1.1704216`).
- **2026-12-19 12:34 UTC:** Adapted the small-descent unfolding and marking argument without planarity so it preserves vertical bridges in $\mathbb{Z}^4$ even for diagonal descents, controlling large descents via two scale changes ($n \to n^{2/3} \to n^{2/9}$).
- **2026-12-19 12:40 UTC:** Proved $`P_n(D_n > C_\gamma n / (\log n)^\alpha) \le \exp(-n^\gamma)`$ with $\alpha = \log 3 / \log(9/2) \approx 0.730$, giving $M_n = O(n^2 / (\log n)^{2\alpha})$, sharpened macroscopic speed tails $T(v) = \exp(C v^{-1/\alpha})$, and bridge average $O((\log n)^{-\alpha})$.
- **2026-12-19 12:44 UTC:** Built and ran standalone stdlib verifier `verify_all.py` checking `113,126` height profiles, all strict $\mathbb{Z}^4$ SAWs through $n=6$ (`127,160` walks, `11,754` bridges, `42,050` swaps), `6,561` variation identities, `750` mark bounds, and 2 rejected negative controls.
- **2026-12-19 12:46 UTC:** Isolated `/tmp` replay passed byte-identical (`python3 -B -IS -W error verify_all.py`), GFM math rendering verified (`425/425` blocks in `proof.md`, 0 errors), trace exported (`167` sanitized records), checksums sealed.
