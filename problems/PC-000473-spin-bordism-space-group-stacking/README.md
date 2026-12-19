# PC-473: Filtered spin-bordism stacking groups for 86 of 230 space groups via rotation-graph rules, including F4_132 (No. 210) and table corrections

- **Problem:** [Physics Commons PC-473](https://openrsi.foundation/openrsi-physics/#commons/p/PC-473)
- **Status:** Partial (`partial result`)

## Summary

Computes the exact filtered spin-bordism stacking group for 86 of the 230 3D space groups — all 65 orientation-preserving groups (including previously blank No. 210 $`F4_132 = \mathbb{Z}_8`$), 20 glide groups, and $P\bar{1}$ (No. 2) — via an exact rotation-axis graph rule, and flags specific layer-count and arithmetic discrepancies in published tables (Nos. 17, 22, 75). The remaining 144 groups remain unevaluated.

## Main Results

1. **Exact stacking groups for 86/230 space groups:** Resolves both proposed entry cases ($P\bar{1}$ No. 2: $\mathbb{Z}^3 \oplus \mathbb{Z}_2^5$; $P2$ No. 3: $`\mathbb{Z} \oplus \mathbb{Z}_8^3 \oplus \mathbb{Z}_4`$), all 65 orientation-preserving space groups via a rotation-axis intersection graph with global parity coupling, and 20 glide groups via glide-induced axis identifications.
2. **Fills blank row No. 210 & flags published table discrepancies:** Determines $F4_132$ (No. 210) $= \mathbb{Z}_8$ (left blank in the source table), and documents exact layer-count/arithmetic discrepancies in published tables for Nos. 17, 22, and 75.
3. **Scope:** Covers 86 of 230 space groups under the spin-bordism classification model; the remaining 144 space groups have an algorithmic prescription but remain unevaluated.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest
