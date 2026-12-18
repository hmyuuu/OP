# Work Log · PC-90252 Exact Algebraic Family and Local-Minimum Theorem

- **2026-12-18 (20:47–21:08 UTC):** Research, search, and exact proof (Codex `gpt-6.3-astra`, `xhigh`).
  - Reproduced `#2439`'s pinned `L3_challenger.json` (`0.4215351654088613`) and ran 59,300 exploratory optimization trials across six batches (summarized in `experiments/results.txt`); none beat the strict cutoff `0.421535`.
  - Identified the exact algebraic 1-parameter circle family achieving $c = (1+\sqrt{33})/16$ (unitarity error 0) and exact 4th basis $H$ at $\phi = 0$; proved minimax optimality inside the Raynal–Lü–Englert family (`arXiv:1103.1025`), separating it from the average-squared-distance optimum.
  - Proved the quantitative local-minimum theorem $\mu^2 > c^2 + d^2/1000$ for $0 < d \le 1/125 = 0.008$ via normal-space quadratic forms, degree-8 integer Bernstein positivity on $60\times 60$ matrices, and floored integer Schur complements over $\mathbb{Q}(\sqrt{3}, \sqrt{11})$.
  - Certified via exact rational arithmetic (`align_l3.py`) that polar-corrected L3 lies within $d < 2.4\times 10^{-6}$ of the family.
- **2026-12-18 (21:08–21:27 UTC):** Independent read-only cross-model audit (Claude Code Opus 5.5, `xhigh`).
  - Verdict: `APPROVE_GRADE_A`, `P0_COUNT: 0`, `P1_COUNT: 0`, `BLOCKERS: none`.
  - Independently verified all exact algebraic identities in SymPy, the 120-digit 4th basis $H$, `arXiv:1103.1025` PDF Eqs. (2)–(3), (5)–(6), (11), (21), all remainder constants, degree $\le 8$ interpolation (0/1830 mismatches), integer Schur sharpness at $k=0$, L3 polar distance ($d \approx 5.3\times 10^{-7}$), perturbation tests (min ratio $0.01876$ vs. theorem $0.001$), and negative controls.
  - Flagged 4 non-blocking polish items (a)–(d).
- **2026-12-19:** Pre-staging polish.
  - (a) Added `sys.path.insert(0, str(HERE))` in `verify_all.py`, `exact_phase.py`, `exact_tube.py`, and `align_l3.py` so isolated mode (`python3 -I` / `-IS`) imports local modules cleanly.
  - (b) Tightened the inflated-quadratic negative control at $k=0$ from `96 * N^4` (`1.0`) to `33 * N^4` (`33/96 = 11/32 = 0.34375`, testing `1.09375` vs. true min eigenvalue $\approx 1.0833$).
  - (c) Wired the duplicate-key and `NaN` negative controls in `verify_all.py` end-to-end through `read(...)` using temporary JSON files.
  - (d) Clarified `-2\pi/3` rephasing sign and `"distance 1/125 from the family for the starting triple"` wording in `proof.md`.
  - Made `align_l3.py` and `make_reference.py` read bundled `inputs/L3_challenger.json` (SHA-256 verified) by default, fixed GitHub MathJax syntax (`\mathrm`, `\Vert`, `\lbrace`/`\rbrace`) across `proof.md` and `literature.md`, added `PASS` line to `verify_all.py`, regenerated `verification_output.txt`, exported allowlist-sanitized `trace/trace.jsonl`, and sealed `SHA256SUMS`.
