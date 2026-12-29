# OP-0066 (Staged Solution): Thirteen Local Settings Are Necessary and Sufficient for Six-Qubit Dicke Fidelity

- **Proposal issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/12166
- **Status:** Staged (awaiting Physics Commons `PC-` number assignment)
- **Result:** **Full solution (No — exact minimum is 13)** — proves no 10, 11, or 12 local measurement settings (even with distinct per-qubit axes) determine the fidelity $\langle D|\rho|D\rangle$ of the 6-qubit symmetric Dicke state $|D^6_3\rangle$, via Sylvester rank reduction to equal axes + exact integer branch-and-bound + exact integer PSD Gram certificate ($\ge 7$ positive, $\ge 6$ negative terms) + rational interval Newton certification of 13 settings.
- **Verification:** `python3 -I -B verify_all.py` (stdlib exact integer/rational arithmetic, independently replayed with exit code 0).
- **AI working time & model:** ~37 min using Claude Code (`claude-opus-5-6`, high reasoning) for derivations, SOS certificate construction, verifier implementation, and write-up.
- **Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
