# Duplicate check for OP-0082

**Result: no duplicate found.** Date of the screen: 29 December 2026.

**Proposed problem:** the shortest exposure time $T(n)$ to find, with certainty and with adaptive control, which half of $n$ spins feels a known field; the limit of $\sqrt n\,(\pi-T(n))$.

## Data searched

| Source | Coverage |
|---|---|
| `problems/index.json` of `OpenRSI-Foundation/physics-commons` | 11,272 entries, generated 2026-12-27T04:24:48Z. All JSON fields searched |
| Issues, open and closed | 13,210 items up to #13409: 2,758 open, 10,452 closed. Titles and full bodies searched. This count includes 10 pull requests |

GitHub stops page-number access after 10,000 items. I read the list from both ends and merged the two parts. In the first snapshot, 199 of the numbers from 1 to 13350 were not returned. I did not check why. They may be deleted issues, transferred issues or discussions.

The catalog index has titles, summaries and source links, but not full statements.

## Search by identifier

No hit in the catalog, in issue titles or in issue bodies for any of these:

- arXiv: 1808.02729, 2312.13020, 2407.20435, 2210.17254, 2306.17401, 2605.04981, 2611.22530, quant-ph/9612026, 1108.2479
- DOI: 10.1103/PhysRevResearch.6.033329, 10.22331/q-2024-08-28-1452, 10.1103/PhysRevA.110.012619, 10.1103/PhysRevA.107.012435, 10.1145/3655028, 10.1103/PhysRevA.57.2403

## Search by author

Names: Skotiniotis, Llorens, Hotz, Calsamiglia, Muñoz-Tapia, Hillery, Farhi, Yonge-Mallo, Szegedy.

- Catalog: 0. Issue titles: 0. Issue bodies: 30.
- Five of the 30 are problem proposals. All concern other topics:

| Issue | Topic |
|---|---|
| #1805 | fractional coloring of Pauli expectations |
| #2695 | collective Clifford control of quantum batteries |
| #2943 | error exponent of state exclusion |
| #3035 | graph states for pairing qubits |
| #12448 | tilted spins for sending a direction (our own) |

## Search by topic

| Keyword group | Catalog | Issue titles | Issue bodies only | Closest hit, and why it differs |
|---|---|---|---|---|
| malfunction, faulty device, anomalous state, anomaly detection, change point, fault sensing | 3 | 1 | 8 | PC-90365: anomaly detection in collider trigger data |
| sensor network, which spin or detector, channel position | 5 | 1 | 6 | None on quantum sensing |
| unitary, channel or oracle discrimination, adversary method, perfect discrimination | 2 | 2 | 17 | PC-90240 and PC-90316: photon cost to distinguish oscillator displacements |
| adaptive versus parallel or fixed probes | 0 | 1 | 4 | #152 on PC-385: quantum illumination, noisy target detection |
| Johnson scheme, half of the spins, marked spins | 0 | 0 | 6 | None on this task |

Earlier, broader screens on quantum metrology, Fisher information, time-optimal control, state discrimination, group testing and fault location gave these nearest entries:

- **PC-384** — estimating and discriminating thermal optical loss. A noisy bosonic channel. No hidden subset.
- **PC-385** — error exponent of adaptive quantum illumination. A noisy asymptotic exponent, not an exact time.
- **PC-90370, Problem 44, Problem 73, Problem 101** — times and exposures for Rydberg gates. Gate synthesis, not identification.

## Our own earlier proposals

I compared the topic with the list in the brief (OP-0008 to OP-0081). The nearest ones differ clearly:

| Proposal | Topic | Difference |
|---|---|---|
| OP-0041 | bit-flip metrology with ancillas | estimates a continuous parameter under noise |
| OP-0045 | nonlinear spin metrology | estimates a continuous parameter |
| OP-0048 | calls to a qutrit gate for its transpose | transforms a gate, no hidden subset |
| OP-0052 | time for a CNOT in an Ising chain | builds a gate |
| OP-0080 | learning a three-outcome measurement | learns a continuous object |
| OP-0081 | Bell pairs for spin correlations | shadow tomography |

## Limits of this check

- The search uses keywords. A duplicate in quite different words could be missed.
- For catalog entries I read titles, summaries and links, not full statements.
