# OP-0067 (Staged Solution): Largest Anticoherent Subspace of Spin 11/2 Has Dimension 4

- **Proposal issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/12177
- **Status:** Staged (awaiting Physics Commons `PC-` number assignment)
- **Result:** **Full solution (No — $k_{\max}(11/2) = 4$, plus bonus Theorem 2: $k_{\max}(13/2) \le 5$)** — proves via cubic $6j$/$9j$ spherical-tensor invariants and exact rational arithmetic that no 5-dimensional anticoherent subspace exists at $j=11/2$ (nor 6D at $j=13/2$), with no symmetry assumptions.
- **Verification:** `python3 -I -B verify_all.py` (exact rational arithmetic, stdlib only, independently replayed with exit code 0).
- **AI working time & model:** ~19 min using Claude Code (`claude-opus-5-6`, high reasoning) for derivations, exact rational certificate construction, verifier implementation, and write-up.
- **Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
