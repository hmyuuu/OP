# PC-90405 — Sixteen CNOTs Suffice for Every Three-Qubit Unitary ($`14 \le k_3^* \le 16`$) and Sharp 8-CNOT Optimality for Block-Diagonal Unitaries

**Improvement of the published record** for [PC-90405](https://github.com/OpenRSI-Foundation/physics-commons/issues/3515) (Physics Commons).

## Headline result

In the single-copy, ancilla-free model on three qubits (arbitrary single-qubit unitaries free, all-to-all CNOTs), we prove:

```math
14 \le k_3^* \le 16,
```

improving the published 19-CNOT upper bound of Krol–Al-Ars (*Phys. Rev. Applied* **22**, 034019, 2024) and Kang–Oh (`arXiv:2611.37362v2`) by **3 CNOTs** (and beating even Kang–Oh's 17-CNOT up-to- $PD$ bound while implementing every $U \in U(8)$ **exactly** up to global phase, with no leftover permutation, diagonal, or basis change). Moreover, a **single fixed ordered 16-CNOT template** suffices for every $U \in U(8)$.

We also prove:
1. **Intermediate 17-CNOT construction via joint pivot frames:** Choosing the input and output bases of the first qubit jointly satisfies two spectral conditions simultaneously (proved by a winding-number contradiction on determinant curves, extended to singular targets by compactness), saving 2 CNOTs in the outer multiplexors.
2. **Sharp 8-CNOT synthesis of all $4+4$ block-diagonal unitaries:** Representing two-qubit gates via $\mathrm{SO}(6)$ rotations and evaluating an explicit mod-2 cohomology / real projective-bundle class (`18` terms, top pairings $xz = 1, xy = 0$) synthesizes every $4+4$ block-diagonal unitary with **8 CNOTs** (lowering the total to **16 CNOTs**), and Section 8 proves that **8 CNOTs is sharp** for $4+4$ block-diagonal targets even when intermediate gates may mix the two branches.

The exact integer value of $`k_3^* \in \{14, 15, 16\}`$ remains open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, performs exact arithmetic over $\mathbb{Z}$ and $\mathbb{Q}(i)$ checking Walsh/Pauli conjugations, odd meridian parity, CSD polar factors, exact dense $8 \times 8$ reconstructions at 17 and 16 CNOTs, the $\mathbb{F}_2$ degree-16 class (`18` terms), all `105` distinct Lie bracket pairs, the 8-CNOT middle circuit, projective differential ranks modulo `1009` (`31` middle / `63` full), and rejects **4 negative controls** (including 15-CNOT truncation).

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`287` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
