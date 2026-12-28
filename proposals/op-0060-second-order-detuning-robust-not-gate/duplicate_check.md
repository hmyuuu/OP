# Duplicate check (28 December 2026)

Result: **no duplicate found.**

## Data searched

| Source | Size | Snapshot |
| --- | --- | --- |
| `data/commons_founding.json` (founding problems and accepted PC-9xxxx proposals) | 11,329 problems | generated 2026-12-24T09:56:37Z |
| `data/commons.json` (own problems) | 85 problems | live file |
| `data/commons_contributions.json` | downloaded; proposals and solutions were searched through their issues | live file |
| GitHub issues, `state=all`, all REST pages | 11,789 items, numbers 1 to 11988 | downloaded before 11:03 UTC |
| GitHub issues after 11988, titles | up to 12031 | read after 11:03 UTC |
| `hmyuuu/OP` proposals | 37 folders, OP-0008 to op-0059 | live clone |

199 issue numbers below 11988 are absent from the API (deleted or moved). They could not be searched.

Full text (title, statement, sources, issue body) was searched with regular expressions. The main terms were repeated with the live GitHub search API at 11:03 UTC.

## Queries

| Query | Catalog | Issues |
| --- | --- | --- |
| DOI 10.1103/PhysRevA.98.012301, arXiv 1802.10241 | 0 | 0 |
| DOI 10.1103/PhysRevA.110.022603, arXiv 2309.05360 | 0 | 0 |
| DOI 10.1103/rn5j-kjq3, arXiv 2503.11830 | 0 | 0 |
| DOI 10.1103/PhysRevA.99.052321, arXiv 1811.04864 | 0 | 0 |
| Junkai Zeng, Edwin Barnes, "Zeng and Barnes" | 0 | 0 |
| Fresse-Colson | 0 | 0 |
| Sugny | 1, unrelated | 4, unrelated |
| "dynamically corrected", "filter function", "CORPSE", "second-order robust" | 0 | 0 |
| "space curve", "Dubins", "curvature bound" | unrelated hits | unrelated hits |
| "composite pulse", "robust control", "time-optimal", "quasistatic noise", "detuning robust" | see below | see below |

Common surnames such as Barnes, Cao and Wu also match unrelated authors in other fields.

## Nearest neighbours

| Item | Why it is different |
| --- | --- |
| PC-91022 / issue 9028, shortest rolling loop for a radius-insensitive half-turn | Error in the drive **strength**, first order only. It asks about point symmetry of a plane track. Here the error is **detuning**, second order, and the question is phase control |
| PC-90399 / issue 1443, broadband and B1-robust pulses | Benchmark over finite detuning and strength ranges. No minimum time at a given order |
| Problem 44 and PC-90121, amplitude-robust Rydberg pulses | Multi-atom gates and states, amplitude error |
| PC-91224 / issue 10960, two-pulse Rydberg echo | Refocusing of motion, not a robust NOT gate |
| Issue 11416 = op-0055, third-order dynamical decoupling | Instantaneous pulses and an arbitrary quantum bath. Here the drive is bounded and the detuning is a constant number |
| Issue 11316 = op-0052, fastest CNOT in an Ising chain | Three qubits, no robustness |

No topic on the brief's exclusion list asks for the minimum time of a robust single-qubit gate with a bounded drive.
