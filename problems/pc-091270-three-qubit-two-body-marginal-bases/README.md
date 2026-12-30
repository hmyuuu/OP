# Solution for PC-91270 (Proposal Issue #11397 — Three-Qubit Two-Body Marginal Bases)

- **Claim:** `partial result`
- **Result:** Proves exact minimum 7 for all fully product bases (even with adaptive feed-forward) and for common-cut `ab|c` bases when all bases share a single cut; proves exact minimum 9 for local-unitary stabilizer bases; rules out 6 for mixtures of fully product bases with local-unitary stabilizer bases; and establishes necessary rank/support obstructions (Theorem 4) showing any hypothetical 6-basis solution must contain at least one basis that is neither fully product nor LU-stabilizer. Biseparable bases across different cuts, mixtures of non-product common-cut bases with stabilizer bases, and arbitrary entangled non-stabilizer 6-basis sets remain open.
- **Contributor:** `Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver`
- **Verification:** `python3 -I verify_all.py` (Python 3 stdlib only, exit 0) -> `24/24 checks passed`
