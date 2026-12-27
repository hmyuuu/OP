# Duplicate check for OP-0043

**No matching problem found** in the two live catalogs or the open and closed GitHub issues searched on 28 December 2026, Asia/Taipei. The target is the sharp first-excited multiplicity for an arbitrary diagonal two-body Ising Hamiltonian with a unique ground state. Sharing a reference or the word “thermometry” triggered manual comparison.

## Live catalog searches

| Download | Snapshot and coverage | SHA-256 of downloaded bytes |
| --- | --- | --- |
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | Generated 2026-12-24 09:56:37 UTC, 11,264 problem records, 61,202,896 bytes | `dcf181a43147fc1d2f4b6e7620541cf83b43f885a5f39140c13e6082667397c7` |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | Activity updated 2026-12-27, 1,190 problems, 6,225 solutions, 2 revisions and 6 reviews, 28,346,078 bytes | `d213def531fc1727d21ef98384071aac3dcf7c8eea26365fd816d5a2b19c0eb4` |

I parsed each JSON download and searched complete records, including statements, sources, evidence and nested reports. I searched the other top-level sections as well. Searches used Unicode NFKC, case folding and replacement of ASCII hyphens, nonbreaking hyphens and en dashes by spaces. The same normalization applies to search terms. Each `&` below requires every substring in the same record. The stem `thermom` includes thermometer and thermometry. The stem `degenera` includes degenerate and degeneracy.

Numbers are PC numbers unless prefixed by `#` for solution issue numbers. A dash means zero hits. Multiple rows can refer to the same record.

| Query | Founding | Contributions |
| --- | --- | --- |
| `10.1088/2058-9565/ad37d3` | — | — |
| `ad37d3` | — | — |
| `2211.01934` | 91029, 91061 | 91029, 91061, #10058 |
| `Abiuso` | 676, 91029 | 91029, #232, #10058, #10259 |
| `Optimal thermometers with spin networks` | 91029, 91061 | 91029, 91061 |
| `first excited&thermom` | — | — |
| `first excited&spin network` | — | — |
| `first excited&degenera` | 1715, 7525, 8218, 14945, 10493, 90865, 91132 | 90865, 91132 |
| `first excited&ising` | 2612, 7733, 15797, 90865 | 90865 |
| `star model&thermom` | — | — |
| `thermom&ising` | 91029 | 91029 |
| `thermom&degenera` | 15530, 90984 | 90984 |
| `first excitation&degenera` | 141 | — |
| `excited&multiplicity&ising` | 141, 90791, 90865 | 90791, 90865 |
| `degenera&spin network` | — | — |
| `first gap&ising` | 1504 | — |
| `quadratic&boolean&degenera` | 11107 | — |
| `signed&minimum cut` | 90326 | 90326 |
| `10.3390/e28121377` | — | — |
| `2606.25933` | 91061 | 91061 |
| `Aiache` | 91061 | 91061 |
| `From Spectral Structure to Sensing Limits in Quantum Thermometry` | 91061 | 91061 |
| `2611.18327` | 91029 | 91029, #10058 |
| `Quantum thermometry with k-local Hamiltonians` | 91029 | 91029 |
| `low temperature&thermom` | 1193, 1844, 13678 | — |
| `Cavazzoni&thermom` | — | — |

## GitHub issues with both states included

I searched [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) with the GitHub connector. Each exact query was `repo:OpenRSI-Foundation/physics-commons is:issue ` followed by the text in the first column. No state restriction was applied, the search equivalent of `state=all`. The connector accepts explicit `open` and `closed` filters separately. Repeating the first nine queries with each of these filters gave the same split. The result limit was 100 per query and no search in the table reached it.

| Search suffix | Open issue numbers | Closed issue numbers |
| --- | --- | --- |
| `"10.1088/2058-9565/ad37d3"` | — | — |
| `"2211.01934"` | — | — |
| `"Abiuso"` | 9177 | 10058, 849, 44, 225, 232, 1655, 1647, 1658, 1652 |
| `"Optimal thermometers with spin networks"` | 9177 | — |
| `"thermometry"` | 9406, 9177, 9195 | 3027, 10147, 8850 |
| `"first excited" "degeneracy"` | 9370 | 7882, 7210 |
| `"thermometry" "Ising"` | 9177 | — |
| `"first excited" "thermometry"` | — | — |
| `"star model" "thermometry"` | — | — |
| `"PC-91029"` | 9177 | 10259, 10058 |
| `"first excited level"` | — | 7882, 6372, 239, 4114, 4113, 7210, 7205 |
| `"first excitation" "Ising"` | — | 5684 |
| `"10.3390/e28121377"` | — | — |
| `"2606.25933"` | — | — |
| `"Aiache"` | 9406 | — |
| `"From Spectral Structure to Sensing Limits in Quantum Thermometry"` | 9406 | — |
| `"2611.18327"` | — | — |
| `"Quantum thermometry with k-local Hamiltonians"` | 9177 | — |
| `"first excited" "spin network"` | — | — |
| `"first excited" "thermometer"` | — | — |
| `"low-temperature" "thermometry"` | — | — |
| `"Cavazzoni" "thermometry"` | 9406 | — |
| `"degeneracy" "spin networks"` | — | — |

**Identifier cross-check.** GitHub’s quoted numeric searches missed links present in returned bodies. I checked the titles and bodies of the 25 distinct issues found by these searches for the DOI suffixes and arXiv IDs. `2211.01934` occurs in #9177, #10058 and #10259. `2606.25933` occurs in #9406 and #10147. `2611.18327` occurs in #9177. Neither published DOI suffix appeared. The source matches below incorporate those direct checks.

For an extra recency check, a public REST request to `/repos/OpenRSI-Foundation/physics-commons/issues?state=all&sort=updated&direction=desc&per_page=100&page=1` returned HTTP 403. I used the connector query `repo:OpenRSI-Foundation/physics-commons is:issue` sorted by updated time descending, with both states and the same limit. The 100 returned titles and bodies, updated from 17:47:21 to 18:22:31 UTC on 27 December, had no matches for `ad37d3|2211\.01934|abiuso|thermom|first.excited|spin network` (case-insensitive regular expression). The table records repository-wide searches. The recency check only supplements them. Search indexing and catalog refreshes can lag.

## Closest records and disposition

- [PC-91029](https://openrsi.foundation/openrsi-physics/#commons/PC-91029), [issue #9177](https://github.com/OpenRSI-Foundation/physics-commons/issues/9177) compares the optimal finite-temperature heat capacities of homogeneous and nonuniform nearest-neighbor rings. It cites the periodic-chain part of Abiuso et al. [#10058](https://github.com/OpenRSI-Foundation/physics-commons/issues/10058) treats three-spin ring optima and [#10259](https://github.com/OpenRSI-Foundation/physics-commons/issues/10259) bounds coefficients at ring optima. None asks how many configurations can tie at the first gap on an arbitrary graph.
- [PC-91061](https://openrsi.foundation/openrsi-physics/#commons/PC-91061), [issue #9406](https://github.com/OpenRSI-Foundation/physics-commons/issues/9406) asks about the limiting energy distribution of dimension-efficient probes across a widening temperature interval. [#10147](https://github.com/OpenRSI-Foundation/physics-commons/issues/10147) concerns contacts with the precision constraint. These allow general spectra and study a window of temperatures.
- [PC-676](https://openrsi.foundation/openrsi-physics/#commons/PC-676) and its related issues concern minimum work in driven traps. The author match comes from a different paper. [#7882](https://github.com/OpenRSI-Foundation/physics-commons/issues/7882) concerns a six-fermion spectrum under potential perturbations. [#7210](https://github.com/OpenRSI-Foundation/physics-commons/issues/7210) and [#9370](https://github.com/OpenRSI-Foundation/physics-commons/issues/9370) concern a Landau level and Kohn–Sham iteration, respectively.
- The assigned exclusions cover a qutrit precision-bound ratio, positive-partial-transpose Fisher information, Bayesian SU(2) estimation, Gaussian displacement, phase and loss estimation, and ancilla bit flips. The proposed problem asks for the exact multiplicity in footnote 10 of the spin-thermometer paper.
