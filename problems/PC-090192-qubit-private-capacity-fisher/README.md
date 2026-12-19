# PC-90192 — Finite-Block Fisher-Information Criterion for Unassisted Private Capacity, Sharp Product-Basis Thresholds, and Pure-Output / Singular-Value Converses for Qubit Channels

**Partial result** for [PC-90192](https://github.com/OpenRSI-Foundation/physics-commons/issues/1997) (Physics Commons).

## Headline result

Whether zero quantum or private capacity implies antidegradability for all qubit channels remains open. We prove three sharp partial results:

1. **Finite-block Fisher-information criterion & sharp Pauli thresholds:** A strict SLD Fisher-information advantage for Bob over Eve implies strictly positive unassisted private capacity $`P(\mathcal{N}) > 0`$ via an explicit finite-block random-bias encoding. This certifies $`P > 0`$ for:
   - **Depolarizing channels:** total Pauli error $`q < 0.24365184707501544683\ldots`$ (depolarizing parameter $`p < 0.32486912943335392911\ldots`$, close to the $q = 1/4$ antidegradability boundary), and
   - **Two-Pauli channels:** $`q < 0.29843788128357565675\ldots`$ (close to $q = 1/3$).
   Both thresholds are **sharp** for every encoding diagonal in a fixed local product basis (allowing arbitrary classical correlations across uses).
2. **Complete converses for pure-output qubit channels:** Settles both capacity converses ($Q(\mathcal{N}) = 0 \implies$ antidegradable and $P(\mathcal{N}) = 0 \implies$ antidegradable) for every qubit channel admitting a pure output, including Choi rank 3, with explicit symmetric-extension identities.
3. **Nonunital singular-value converse:** For any nonunital qubit channel whose two largest Bloch singular values satisfy $`\sigma_1^2 + \sigma_2^2 \ge 1`$, $P(\mathcal{N}) = 0$ forces antidegradability (including the equality boundary via explicit symmetric extensions).

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies exact Pauli traces, 20-digit rational root brackets for depolarizing and two-Pauli thresholds, finite-block constants, singular-value and pure-output symmetric-extension identities, and rejects 3 negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`173` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
