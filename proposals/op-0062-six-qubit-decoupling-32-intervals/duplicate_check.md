# Duplicate check (28 December 2026)

Result: **no duplicate found.**

## Data searched

| Source | Size | Snapshot |
| --- | --- | --- |
| `data/commons_founding.json` (founding problems and accepted PC-9xxxx proposals) | 11,344 problems | generated 2026-12-24T09:56:37Z, downloaded about 12:15 UTC |
| `data/commons.json` (own problems) | 85 problems | live file, about 12:15 UTC |
| `data/commons_contributions.json` | full text | live file, about 12:15 UTC |
| GitHub issues, `state=all` | 11,891 items, numbers 1 to 12090 | downloaded about 12:16 UTC |
| GitHub issues 12091 to 12103, titles | 13 items | read at 12:34 UTC |
| `hmyuuu/OP` proposals | 39 folders, OP-0008 to op-0061 | live listing, screened by title against the brief |

199 issue numbers below 12090 are absent from the API (deleted or moved). They could not be searched.

Titles, statements, sources and issue bodies were searched with regular expressions. The main terms were repeated with the live GitHub search API at 12:28 UTC.

## Queries

| Query | Catalog | Issues |
| --- | --- | --- |
| DOI 10.1109/TIT.2006.880059, arXiv quant-ph/0409135 | 0 | 0 |
| DOI 10.1103/PhysRevA.66.042311, arXiv quant-ph/0106085, Janzing | 0 | 0 |
| DOI 10.1109/TIT.2016.2535183, arXiv 1509.00408, Bookatz | 0 | 0 |
| DOI 10.1103/PhysRevA.64.052301, Stollsteimer | 0 | 0 |
| arXiv quant-ph/0107059, Mahler | 1, unrelated | 2, unrelated |
| DOI 10.1103/8q24-zj73, arXiv 2508.08213 | 0 | 0 |
| DOI 10.1103/PhysRevA.65.042309, arXiv quant-ph/0109088 | 0 | 0 |
| DOI 10.1080/09500340110109674, arXiv quant-ph/0107041 | 0 | 0 |
| Rötteler / Roetteler, Wocjan | 3, unrelated | 16, unrelated |
| "orthogonal array" | 5, on entangled states and codes | 11, unrelated |
| "dynamical decoupling", "decoupling scheme/sequence/group" | 3, see below | 2, see below |
| "average Hamiltonian" | 1, unrelated | 0 |
| "Hamiltonian engineering" | 0 | 0 |
| "refocus" | 10, see below | 11, see below |
| "six qubits" | 10, unrelated | 14, unrelated |
| pair interaction or coupling near switch off, cancel or decouple | 2, unrelated | 1, unrelated |
| "2-design", "unitary 1-design" | 17, see below | 20, see below |

## Nearest neighbours

| Item | Why it is different |
| --- | --- |
| Issue 11416 = op-0055, third-order decoupling in fewer than 14 intervals | One qubit, arbitrary bath, **third** order in time. Here: six qubits, **first** order, local control of each qubit |
| Issue 11198, universal dipolar spin echo through fifth order | Known dipolar form of the coupling and extra time at high order. Here the couplings are arbitrary |
| PC-11808, bases in a weighted projective 2-design | Also a design with weights, but it counts bases for one system. Here the unknown is a product design with pairwise conditions |
| PC-90486, PC-90408, Problem 78: AME states and orthogonal arrays | Entangled pure states, equal weights, other parameters |
| PC-90973 / issue 8648, spherical diffusion encoding | Gradient waveforms in diffusion NMR |
| PC-91224 / issue 10960, two-pulse Rydberg echo | Motion of trapped atoms, minimum time |
| PC-90469 / issue 3689, exchange-pulse count for a CNOT | Gate synthesis, not decoupling |
| op-0052, fastest CNOT in an Ising chain; op-0060, robust NOT gate | Gate time, not the number of decoupling intervals |
| op-0054, three-qubit two-body marginals | Measurement bases for tomography |

No topic on the brief's exclusion list asks for the minimum number of intervals that decouple a qubit register.
