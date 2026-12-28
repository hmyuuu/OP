# Duplicate check (28 December 2026)

Result: **no duplicate found.**

## Data searched

| Source | Size | Snapshot |
| --- | --- | --- |
| `data/commons_founding.json` (founding problems and accepted PC-9xxxx proposals) | 11,347 problems | generated 2026-12-24T09:56:37Z, downloaded 14:24 UTC |
| `data/commons.json` (own problems) | 85 problems | live file, 14:22 UTC |
| `data/commons_contributions.json` | full text, 8,042 entries | live file, 14:24 UTC |
| GitHub issues, open and closed, titles and bodies | 11,946 items, numbers 1 to 12145 | downloaded 14:17 to 14:44 UTC |
| `hmyuuu/OP` proposals, local clone | 42 folders, OP-0008 to op-0064 | searched for "3-design" and "unitary design" |

199 issue numbers up to 12145 are absent from the API (deleted, moved or never public). They could not be searched. Issue comments were not downloaded. At 14:54 UTC the newest issue was still 12145.

All files were searched offline with regular expressions. "unitary design" and "3-design" were repeated with the live GitHub search at 14:54 UTC.

## Queries

Counts are matching records. One problem can match more than once.

| Query | Catalogs | Issues |
| --- | --- | --- |
| DOI 10.1088/1751-8113/41/5/055308, arXiv 0711.1017 (source of the gap) | 0 | 0 |
| DOI 10.1002/jcd.21979, arXiv 2405.19353 | 0 | 1: 11978 |
| DOI 10.1016/j.laa.2020.08.010 | 0 | 1: 11306 |
| Hardin–Sloane DOI, "sixth powers" | 0 | 1: 2473, unrelated |
| DOI 10.1007/s10623-009-9290-2, arXiv 0809.3813 | 0 | 0 |
| DOI 10.1103/PhysRevA.96.062336, arXiv 1510.02619, 1510.02769 | 0 | 0 |
| Waldron | 0 | 3: 11306, 11978, 11461 (unrelated) |
| Reznick | 0 | 0 |
| "unitary design", "unitary t-design" | 21 | 13, circuits and gate counts, see below |
| "3-design" | 2 | 1: 11306 |
| "spherical design", any strength | 9 | 10, see below |
| "half-design", "(t,t)-design", "(3,3)-design" | 0 | 1: 11306 |
| "process tomography" | 3 | 1: 7738 |
| "randomized benchmarking" | 2 | 1: 2949 |
| "24-cell" | 1 | 3, unrelated |
| few or minimum gates or rotations near "design" | 0 | 0 |

## Nearest neighbours

| Item | Why it is different |
| --- | --- |
| Issue 11306 = op-0051, three identical qutrits with 20 outcomes; issue 11978 = op-0059, eleven qubits with 46 outcomes | Weighted **state** designs for optimal estimation: points of $\mathbb{CP}^2$ and of the ordinary sphere, with free weights. Here the objects are **gates**, points of $S^3$, with equal weights |
| Issue 3543 = PC-90413, target group size in the Roy–Scott construction | Weighted projective 2-designs of states from highly nonlinear functions |
| PC-11808 and PC-10476, number of bases in projective 2-designs | Orthonormal bases of states, strength 2 |
| PC-3844, PC-2100, PC-12873, PC-12872, PC-9180, PC-90062 | Depth, gate count or time for random circuits to become approximate or relative designs. No question on the size of an exact set |
| PC-3846 | Moment tests for state designs |
| PC-91068 / issue 9467, tangent Michelsons | Detector geometry on the ordinary sphere |
| PC-90506 / issue 3730, support of $p$-frame energy minimizers | Exponents that are not even. Here the exponent is 6 and the number of points is fixed |
| Issue 11773 = op-0057, spin-9/2 state of order 3 | Anticoherence of one spin state |
| op-0062, six-qubit decoupling in 32 intervals; op-0055 | Pulse schedules that switch off couplings |
| op-0053, op-0054, OP-0037 | Outcomes or bases for state tomography |
| op-0048, transpose of a qutrit gate | Number of calls to an unknown gate |

No topic on the brief's exclusion list asks for the smallest exact unitary design.

## Literature status

| Search | Outcome |
| --- | --- |
| Smallest qubit unitary 3-design, sets that are not groups | Bounds only. No paper that closes the gap 21 to 24 |
| Antipodal spherical 7-designs on $S^3$ with 42, 44 or 46 points | No existence or nonexistence result found |
| Semidefinite bounds for spherical designs, 2024 to 2026 | No result for this case found |
| Unitary design papers of 2025 and 2026 | Circuit depth and approximate designs |

**Closest recent result.** arXiv:2612.03094 (December 2026) proves that 5-designs on $S^3$ have at least 24 points. For gates this is the 2-design case, which was already settled at 12. It does not treat strength 7. A related version of the same method might work for this problem, so its follow-ups should be watched.

**Solved neighbour that was avoided.** The smallest equal-weight qubit 2-design has 12 gates (Scott 2008, using Reznick 1995).

## Limits

This is a dated negative result. A paper that uses other words can be missed. Repeat the check immediately before any submission.
