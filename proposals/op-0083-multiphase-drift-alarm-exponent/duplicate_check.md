# Duplicate check for OP-0083

**Result: no duplicate found.** Date of the screen: 29 December 2026.

**Proposed problem:** the decay rate $\kappa_d$ of the missed-alarm probability when $N$ photons watch $d\ge3$ phases at once.

## Data searched

| Source | Coverage |
|---|---|
| `problems/index.json` of `OpenRSI-Foundation/physics-commons` | 11,272 entries, generated 2026-12-27T04:24:48Z. All JSON fields searched |
| Issues, open and closed (`gh issue list --state all`) | 13,237 issues up to #13446: 2,711 open, 10,526 closed. Titles and full bodies searched |

The catalog index has titles, summaries and source links, but not full statements. I read the titles of all issues marked "[New problem]" that contain a quantum, measurement, control or estimation keyword (237 titles). Comments on issues were not searched.

## Search by identifier

No hit in the catalog, in issue titles or in issue bodies for any of these:

- arXiv: 0810.5602, 2107.10863, 1307.7653, math/0504471, 0808.3304, 2203.09541
- DOI: 10.1088/1367-2630/11/4/043034, 10.1103/PhysRevLett.128.040504, 10.1103/PhysRevLett.111.070403, 10.1103/PhysRevA.106.012424, 10.4064/ap86-2-8

## Search by author

Names: Górecki, Humphreys, Imai, Lárusson, Sigurdsson, Slepian.

- Catalog: 0. Issues: 18, of which 5 are problem proposals. All five concern other topics:

| Issue | Topic |
|---|---|
| #13201 | CHSH inequalities and Bell locality of two qubits |
| #12580 | local measurements for two-qutrit Fisher information (our own) |
| #10944 | nonlinear collective-spin metrology (our own) |
| #3778 | Nagaoka–Hayashi gap at finite copy number |
| #2890 | distributed compression of bipartite pure states |

## Search by topic

Case-insensitive regular expressions. Issue counts include solutions and reviews.

| Keywords | Catalog | Issues | Problem proposals among them |
|---|---|---|---|
| multi-phase or multiple-phase interferometry, estimation, sensing; several phases; simultaneous estimation | 0 | 9 | 0 |
| phase estimation; Heisenberg limit | 1 | 15 | 8 |
| missed detection, false alarm, threshold detection, alarm | 4 | 16 | 2 |
| error exponent, tail exponent, large deviation | 14 | 128 | 32 |
| Siciak, pluripotential, plurisubharmonic, analytic disc, prolate, Paley–Wiener | 0 | 35 | 6 |
| sensor network, distributed sensing | 0 | 1 | 1 |

I read the titles of the first 14 catalog hits and the first 16 proposal hits in each row. No row has more than 14 catalog hits. For the error-exponent row I read all 32 proposal titles. Two of the 32 also mention photons, phase shifts, interferometers or metrology in the text: #12138 (photon counting near the Helstrom limit) and #3510 (reliability function of the erasure channel). Neither concerns phase estimation with several phases.

## Closest items

| Item | Why it is different |
|---|---|
| PC-385, adaptive quantum illumination | Error exponent for detecting a target in thermal light. One yes/no channel, no phases and no shared photon budget over arms |
| PC-7824, adaptive linear optics and phase Fisher information | One phase. Fisher information with restricted optics, not rare large errors |
| PC-8890 (solution #4215), adaptive lossy phase estimation | One phase with loss. Average cost at low dose |
| PC-90307 (#2943), quantum state exclusion | Exponent in the number of copies of given states |
| #12138, Helstrom limit with photon counting | Discrimination of displacements with a mean energy budget |
| #3369, homodyne tail rate at a beam splitter | Position and momentum tail probabilities at one balanced beam splitter, for two copies of a state. No unknown phases and no photon budget |
| #11299, stellar interferometry (our own, OP-0049) | Fisher information of two photons with passive optics |
| #13417, half of $n$ spins feels a field (our own, OP-0082) | Which spins feel a **known** field, zero error, shortest time. Here the phases are continuous and unknown, the photon number is the resource, and the question is an exponential rate |

## Our earlier topics

Compared with the list OP-0008 to OP-0082 in the brief. No entry treats several phases with a shared photon number, or the decay rate of large errors. The metrology entries concern Fisher information, Holevo-type bounds, measurement design, tomography, pulse sequences and spin control.
