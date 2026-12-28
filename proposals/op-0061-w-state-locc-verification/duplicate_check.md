# Duplicate check (28 December 2026)

Result: **no duplicate found.**

## Data searched

| Source | Size | Snapshot |
| --- | --- | --- |
| `data/commons_founding.json` (founding problems and accepted PC-9xxxx proposals) | 11,329 problems | generated 2026-12-24T09:56:37Z |
| `data/commons.json` (own problems) | 85 problems | live file |
| `data/commons_contributions.json` | solutions, revisions and reviews | live file |
| GitHub issues, `state=all` | 11,856 items, numbers 1 to 12055 | downloaded 11:24 UTC |
| GitHub issues 12056 to 12068, titles | 13 items | read 11:51 UTC |
| `hmyuuu/OP` proposals | 38 folders, OP-0008 to op-0060 | live clone |

199 issue numbers up to 12055 are absent from the API (deleted or moved). They could not be searched.

The full text of problems and issue bodies was searched with regular expressions. The DOI, the arXiv number, "W state" with "verification", and "state verification" were repeated with the live GitHub search API at 11:47 UTC.

## Queries

| Query | Catalogs | Issues |
| --- | --- | --- |
| DOI 10.1103/PhysRevA.103.022601, arXiv 2004.06873 | 0 | 0 |
| DOI 10.1103/PhysRevApplied.12.044020, arXiv 1904.01979 | 0 | 0 |
| DOI 10.1002/qute.202100126, arXiv 2109.10805 | 0 | 0 |
| DOI 10.22331/q-2026-03-04-2011, arXiv 2506.19809 | 0 | 0 |
| Zenodo 23453521, "HyunHo" | 0 | 0 |
| Zihao Li, Yun-Guang Han, Hao-Feng Sun, Jiangwei Shang, Huangjun Zhu, Pallister | 0 | 0 |
| "phased Dicke" | 0 | 0 |
| "state verification" | 2, unrelated | 3, unrelated |
| "verif… entangled / W / Dicke state" | 4, see below | 2, unrelated |
| "W state" near "LOCC" | 4, see below | 6, same topics |
| "W state" near "verif" | 0 | 1 (issue 11827, see below) |
| "separable measurements / operations" near "LOCC" | 3, see below | 5, same topics |

Common surnames such as Li, Wang, Hayashi and Zhu also match unrelated authors.

## Nearest neighbours

| Item | Why it is different |
| --- | --- |
| PC-90150 / issue 1680, linear list of Pauli settings for graph states | Stabilizer states, Pauli settings, gap 1/2. No W state, no optimal gap |
| PC-16115 and issue 11827, white-noise tolerance of pseudopure states | Separability of noisy states. Issue 11827, by the same proposer, contains the inequality used here for the upper bound. It has no measurement protocol and no LOCC question |
| PC-90302, PC-90322, PC-90323, distillation rates with W states | Conversion of many copies. Not a pass/fail test |
| PC-2102, separable operations versus LOCC for two-qubit conversion | Same type of gap, but for state conversion of two qubits |
| PC-10280 and PC-1739, Bell locality of noisy W states | Bell inequalities, not verification |
| PC-3083, constant-depth W-state preparation | Preparation circuits |
| op-0053 and op-0054, three-qubit tomography | Number of outcomes or bases for unknown states. Here the target is known and the quantity is the gap |

No topic on the brief's exclusion list asks for the optimal verification gap of a known entangled state.

## Candidates dropped during this search

| Candidate | Reason |
| --- | --- |
| Pauli verification of every stabilizer state at gap 2/3 | arXiv:2612.17315 (December 2026) claims a proof |
| Three orthonormal bases for all pure states in dimension 4 | arXiv:2607.27719 (2026) claims a negative answer |
