# Duplicate check (29 December 2026, local time)

Result: **no duplicate found.**

## Data searched

| Source | Size | Snapshot |
|---|---|---|
| `data/commons_founding.json` | 11,347 problems | downloaded 29 December, 01:56 CST |
| `data/commons_contributions.json` | 1,273 problems and 6,766 solutions | downloaded 29 December, 01:56 CST |
| `data/commons.json` | 85 problems | downloaded 29 December, 01:56 CST |
| GitHub issues, open and closed | newest 1,000 titles (11185 to 12186); live search for all issues | 29 December, about 02:00 to 02:45 CST |
| `hmyuuu/OP`, folder `proposals`, and the exclusion list of the brief | local clone | text search |

The catalog files were searched offline with regular expressions. The issues were searched with the live GitHub search. Issue bodies were not downloaded in bulk.

## Queries

| Query | Catalog | Issues |
|---|---|---|
| arXiv number or DOI of [1] | 0 | not searched |
| arXiv number or DOI of [2] | 1, PC-91211 | not searched |
| arXiv numbers of [4], [5] | 1, PC-91211 (cites [4]) | not searched |
| "local settings", "local measurement settings" | 8, Bell tests, Werner states, key distribution | 12166 = op-0066 |
| "product basis", "product bases", "separable bases" | 45 and 1, no tomography of pure states | 11397 = op-0054, others on unextendible bases |
| "Pauli settings" | PC-90150 | 3721 = PC-90528, 1680 = PC-90150 |
| "pure state" near "tomography" | PC-90388 | 11386, 10881 |
| "setting" or "basis" near "identify", "determine", "distinguish" near "pure" | 0 | not searched |
| "distinguish all pure" | PC-91211 | not searched |
| "phase retrieval" | not a match on qubits | 11386, 3706, 4452 and optics |
| "tomography qubits", "Pauli tomography", "marginals three qubits" | not searched | none on this question |
| "GHZ" near "tomography" | 0 | 0 |

## Nearest neighbours

| Item | Why it is different |
|---|---|
| **Issue 11386 = op-0053**, 26 rank-one outcomes for three qubits | It counts outcomes of one global measurement. The vectors may be entangled. Here the count is of local settings, and each setting has 8 outcomes. Neither answer gives the other |
| **Issue 11397 = op-0054**, six bases for the two-qubit marginals | Entangled bases, mixed states, and only the marginals. Solved by linear algebra on a span. Here the state is pure and the full state is wanted |
| **Issue 10881 = PC-91211 = op-0037**, pure against mixed alternatives | It compares two properties of one Pauli scheme. It does not ask for the smallest number of settings, and it has Pauli axes only |
| PC-90388 | Settings for stable identification in $L^2(\mathbb R)$, not qubits or local axes |
| Issue 3721 = PC-90528 | Pauli settings that cover all $k$-body words |
| Issue 12166 = op-0066 | Local settings for one fidelity |
| op-0061, W-state verification | Tests one known target state |

No topic on the exclusion list of the brief asks for the fewest local settings for pure states.

## Literature status

| Search | Outcome |
|---|---|
| Papers that cite [1] (38 records) and [2] (45 records) in OpenAlex, all titles read | [3] is the only title on a number of product bases for two qubits. No title on three qubits |
| Web and arXiv searches on local settings for all pure states of three qubits, to December 2026 | No bound below 19 found |
| arXiv:2607.27719 (2026) | Shows that three general bases fail in dimension 4. It does not treat local settings on three qubits |
| arXiv:2501.17061 and arXiv:2510.16117 (2025) | Few local settings for almost all states or for restricted classes |
| arXiv:2612.01251 (December 2026) | Infinite-dimensional systems |
| arXiv:1411.0828 = *Phys. Rev. A* 91, 042121 (2015) | Products of local measurements, no count of settings found |
| arXiv:2507.02849 (2025) | 17 settings for three qubits, with two-qubit gates |

## Candidates rejected first

| Candidate | Reason |
|---|---|
| Three orthonormal bases for two-qubit pure states | Settled by arXiv:2607.27719 |
| Most non-projective qutrit measurement | Duplicate of PC-90047 |
| Bell measurement with two ancilla photons | Duplicate of Problem 80 |
| Three maximally entangled states and LOCC | Duplicate of PC-90312 |
| Do seven local settings suffice for three qubits? | Answered while drafting: yes, by the certificate in this proposal |

## Limits

This is a dated negative result. A paper that uses other words can be missed. For [3], only the abstract was read. Repeat the issue search immediately before posting.
