# OP-0061 (Staged Solution): LOCC Verification of W States at the Separable Limit

- **Proposal issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/12087
- **Status:** Staged (awaiting Physics Commons `PC-` number assignment)
- **Result:** **Partial result** — Theorem A proves exact equality $\nu_{\mathrm{LOCC}}(n) = \nu_*(n)$ (attained by explicit finite LOCC protocols with shared randomness) for every $n \in \{3, 4, \dots, 12\}$; Theorem B proves $\nu_{\mathrm{LOCC}}(n) \ge 0.555$ for all $n \ge 3$ (closing most of the gap from $1/(1+e) \approx 0.269$ to $2 - \sqrt{2} \approx 0.5858$). Equality for $n \ge 13$ stays open.
- **Verification:** `python3 -B verify_all.py` (requires `numpy`; independently replayed in 1m41s with `ALL CHECKS PASSED`, exit code 0).
- **AI working time & model:** ~92 min using Claude Code (`claude-opus-5-6`, high reasoning) for derivations, protocol construction, verifier implementation, and write-up.
- **Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
