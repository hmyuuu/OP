# Duplicate and novelty check

Date: 29 December 2026. Nothing was posted online.

## 1. OpenRSI-Foundation/physics-commons

**Data.** I downloaded the public catalogue `problems/index.json` (11,272 entries) and all issues through the GitHub API, open and closed (12,095 records, pull requests included). I searched titles, summaries and issue bodies locally with regular expressions. I also ran two GitHub issue searches and read the titles of the 15 newest issues.

| Search | Result |
|---|---|
| `overlapping tomography` | PC-90528 (issue #3721) and its solutions #4686, #4691, #4924. Also a mention in #11397. |
| `covering array` | #3721 only |
| `2408.05730`, `t6qb-kdcp` | PC-90528, #3721, #4686, #11397 |
| `2112.03924`, `062441` | None |
| `1901.03594` | PC-90528, #3721, #4691 |
| `bell measurement`, `bell-basis`, `entangled measurement` | Networks, teleportation and linear optics. None on settings for marginals. |
| `commuting (group, family, Pauli)`, `clique cover`, `measurement settings` | No related title except those above |
| `eleven qubit`, `11 qubit` | Error-correcting codes only |

**Closest entries.**

| Entry | Difference |
|---|---|
| PC-90528, issue #3721: local Pauli settings for three- and four-qubit marginals | It allows only one letter for each qubit. It asks about three- and four-body strings at 40 and 100 qubits. Here Bell pairs are allowed and the strings have two letters. The answers differ: 11 against 13 for eight qubits. The entry contains no text on entangled settings. |
| #11397 (OP-0054): six bases for the two-qubit marginals of three qubits | It allows any basis, and a value may be computed from several bases. Here each string must be diagonal in one basis. For three qubits the present problem is closed, with $N(3)=9$. |
| #12249 (OP-0069): six local settings for pure states of three qubits | Whole pure state, not marginals. |
| #10881 (OP-0037): Pauli measurements, pure against mixed states | Uniqueness of a state, not settings. |

## 2. Exclusion list in `BRIEF.md`

I compared the problem with OP-0008 to OP-0070. The tomography proposals are OP-0037, OP-0053, OP-0054, OP-0059, OP-0066, OP-0069 and OP-0070. OP-0054 is the closest and is treated above. OP-0066 counts local settings for one fidelity.

## 3. Literature

| Source | What it settles | What it leaves open |
|---|---|---|
| Hansenne et al. 2025 | Local Pauli settings: equal to covering arrays. Nine tilted product settings for any $n$. | Settings with entangling circuits |
| Araújo et al. 2022 | Local settings for neighbouring qubits | States that entangling measurements reduce the number of settings, and leaves them out |
| Kokkala et al. 2020 | $\phi(n)$ up to $n=20$ | Bell pairs do not occur |
| [arXiv:2601.10059](https://arxiv.org/abs/2601.10059) (2026) | Local settings for qudits | A text search found no entangled settings |
| [arXiv:2608.15795](https://arxiv.org/abs/2608.15795) (2026) | Local settings for qudits, experiment | A text search found no entangled settings |
| [arXiv:2410.13473](https://arxiv.org/abs/2410.13473) (2024) | Local settings, clique cover | A text search found no entangled settings |
| [arXiv:2607.16869](https://arxiv.org/abs/2607.16869) (2026) | Clifford readout for molecular observables. A search summary says that all $n$-qubit Pauli strings need $2^n+1$ settings. | Strings on two qubits only |

I ran five web searches on overlapping tomography, Bell measurements, commuting Pauli groups and covering arrays. I also listed the arXiv papers that contain "overlapping tomography" (13 results) and those with "Pauli" and "covering arrays" in the abstract (2 results). None treats Bell pairs for all two-qubit marginals. A result under other terms, for example in combinatorics, could have been missed.

## 4. Ideas that I dropped

- **Fastest global Rydberg pulse for a three-qubit gate.** Problems 73 and 101 cover this setting, and a paper on [Hamilton–Jacobi–Bellman equations](https://doi.org/10.1103/PhysRevResearch.6.033333) treats a version of the gate.
- **Bell measurement with two helper photons.** Already Problem 80.
- **Most non-projective qutrit measurement.** Already PC-90047.
- **"Can 12 settings read every pair of nine qubits?"** This was my first version. The exhaustive search answered it with no, so the question moved to eleven qubits.
