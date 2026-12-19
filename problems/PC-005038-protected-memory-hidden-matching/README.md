# PC-5038: Seven protected qubits versus eight classical bits for a one-pass Hidden Matching test

- **Problem:** [Physics Commons PC-5038](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5038)
- **Status:** Partial (`partial result`)

## Summary

Establishes an exact minimum physical-qubit count (7 physical qubits, 4 logical qubits, at most 4 logical / 28 physical CCZ gates, 0 magic states) versus a matching classical lower bound (8 bits) for a classically checkable one-pass Hidden Matching test at a single isolated information bottleneck under a specified protected-memory architecture.

## Main Results

1. **Exact physical-qubit minimum (7 physical qubits vs. 8 classical bits):** For the 16-vertex one-pass Hidden Matching distribution (input dimension 14, 16,384 inputs, 24,696 matchings) at a single isolated information bottleneck, 7 physical qubits (4 logical qubits, worst-case 4 logical / 28 physical CCZ gates, 0 magic states, 26 ticks) suffice for mean one-shot success $\ge 0.999$, while any 7-bit classical memory strategy has acceptance $`< 0.001`$ (minimum classical memory is 8 bits). A complete classically checked run finishes in $\le 5$ seconds under the specified hardware contract (ancilla-free Pauli product measurements, native CCZ, phase-biased noise $\le 10^{-4}$ per location).
2. **Family minimum (Section 3):** Proves that 7 is also the least physical qubit count achieving strict memory advantage at this one-shot target over the entire defined family of distributions and solvers.
3. **Scope:** Solves the restricted single-bottleneck one-pass memory model; leaves open the minimum across other tasks/architectures and does not show speedup over an unrestricted classical computer with repeated input access.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest
