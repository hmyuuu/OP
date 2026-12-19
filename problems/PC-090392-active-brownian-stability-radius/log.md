# Work log — PC-90392

All timestamps are UTC (2026-12-19).

- **10:18Z–10:23Z:** Read proposal `#3398`, pinned proof `DelicateNorman/rotational-gas-stability@6a96c4db`, and Coti Zelati–Ertzbischoff–Gérard-Varet `arXiv:2512.17649v1`. Identified the $\nu^{-1/4}$ loss in converting $L^2_t$ density bounds to $L^1_t$.
- **10:23Z–10:31Z:** Exploited the vanishing sine weight of the density observation on the slowest angular modes to gain a full spatial derivative on angularly regular input, closing the nonlinear bootstrap at radius $\nu^{1/6}$ with exponential decay through 7 spatial derivatives and proving a matching linear density lower bound.
- **10:31Z–10:34Z:** Built standalone stdlib exact-arithmetic verifier `verify_all.py` checking the even-to-odd map, commutator walls, Gaussian bridge (`128` meshes, `48` polynomial moments), local flux energy (`15` jets), and exponent arithmetic, rejecting `-O` and all 6 negative controls (including $\nu^{1/7}$).
- **10:42Z–10:53Z:** Replayed `verify_all.py` independently in `/tmp` (`-B -IS -W error`, byte-identical), packaged with GitHub GFM-safe MathJax, sanitized trajectory, and sealed `SHA256SUMS`.
