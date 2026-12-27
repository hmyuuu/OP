# OP-0033 · Duplicate search

**Result — zero matching problems found.** Checked 28 December 2026 in Taipei (27 December UTC). A duplicate would ask whether a single local decay jump with arbitrarily fast joint two-qubit control yields precisely the convex hull of permutation velocities at every spectrum. A proof or counterexample to the equivalent four triangular bounds would also count.

## Live catalogs

Fetched both public JSON files by HTTP GET with status 200. The first file reported generation time `2026-12-24T09:56:37Z`. Counts are for the returned snapshots. Community records overlap the founding file.

| File | Records checked | SHA-256 of downloaded bytes |
| --- | --- | --- |
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 11,261 problems | `471883be58ae48c7329a4d5dea15717b94dc34294d2078cd4a5839d886ae473f` |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 1,187 problems, 6,163 solutions, 2 revisions, 6 reviews | `672a5a54855c630932cce01ac2f3d4b8c71b08431d276e3ae6a688ce3d566e7f` |

Each record was serialized with Python `json.dumps(record, ensure_ascii=False)`, including sources and nested fields. The same normalization was applied to each query and record.

```python
def normal(s):
    s = unicodedata.normalize("NFKC", s).casefold()
    return " ".join(re.sub(r"[-‐‑‒–—−]", " ", s).split())
```

Each quoted suffix in the GitHub table below, from the IEEE DOI through `"vom Ende"` inclusive, was a separate **literal substring** search in both catalogs with the surrounding quotes removed. All 21 searches returned zero in each file except `vom Ende`, which returned [PC-90809](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90809) once per file. This is a spectral problem for positive maps and transposition. The same 21 strings yielded no additional matches in top-level metadata.

Additional catalog searches required all listed substrings in one record. Entries identify every match.

| Substrings joined by AND | Founding | Contributions |
| --- | --- | --- |
| `lindblad` AND `permutation` AND `cooling` | PC-5980 | 0 |
| `lindblad` AND `two qubits` AND `control` | 0 | 0 |
| `amplitude damping` AND `permutations` | PC-90327 | PC-90327 |
| `unitary control` AND `lindblad` | 0 | 0 |
| `lindblad` AND `permutation` | PC-5980, PC-12620, PC-6167 | 0 |
| `cooling` AND `permutation` AND `qubit` | PC-415, PC-90901 | Solutions #3067 and #8700 for those two problems |
| `amplitude damping` AND `convex hull` | 0 | 0 |

PC-5980 asks for antiferromagnet trial states, PC-12620 concerns decoherent histories and PC-6167 concerns a collective-spin time crystal. PC-90327 asks for channel capacity. PC-415 and PC-90901 study thermal-machine efficiency and the cost of Landauer erasure.

## GitHub issues, all states

Searched [OpenRSI-Foundation/physics-commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue) with the GitHub issue search connector. The exact query was `repo:OpenRSI-Foundation/physics-commons is:issue in:title,body ` followed by one suffix below, with `topn=100`. For `state=all` the connector uses an omitted state filter, including both open and closed issues. I also ran the IEEE DOI, `2403.05285`, `Malvetti` and `achievable derivatives` queries separately with `state=open` and `state=closed`. All eight returned zero. No targeted result reached the cap.

| Query suffix | Open | Closed | Issue numbers |
| --- | ---: | ---: | --- |
| `"10.1109/CDC56724.2024.10885805"` | 0 | 0 | — |
| `"10885805"` | 0 | 0 | — |
| `"2403.05285"` | 0 | 0 | — |
| `"Malvetti"` | 0 | 0 | — |
| `"Provably Time-Optimal Cooling"` | 0 | 0 | — |
| `"time-optimal cooling"` | 0 | 1 | [#109](https://github.com/OpenRSI-Foundation/physics-commons/issues/109) |
| `"achievable derivatives"` | 0 | 0 | — |
| `"fast unitary control"` | 0 | 1 | [#107](https://github.com/OpenRSI-Foundation/physics-commons/issues/107) |
| `"permutation polytope"` | 0 | 1 | [#3294](https://github.com/OpenRSI-Foundation/physics-commons/issues/3294) |
| `"permutation hull"` | 0 | 1 | [#3788](https://github.com/OpenRSI-Foundation/physics-commons/issues/3788) |
| `"spin-spin system"` | 0 | 8 | [#4941](https://github.com/OpenRSI-Foundation/physics-commons/issues/4941), [#933](https://github.com/OpenRSI-Foundation/physics-commons/issues/933), [#2035](https://github.com/OpenRSI-Foundation/physics-commons/issues/2035), [#5240](https://github.com/OpenRSI-Foundation/physics-commons/issues/5240), [#1756](https://github.com/OpenRSI-Foundation/physics-commons/issues/1756), [#3512](https://github.com/OpenRSI-Foundation/physics-commons/issues/3512), [#5813](https://github.com/OpenRSI-Foundation/physics-commons/issues/5813), [#7225](https://github.com/OpenRSI-Foundation/physics-commons/issues/7225) |
| `"eigenvalue velocities"` | 0 | 2 | [#4227](https://github.com/OpenRSI-Foundation/physics-commons/issues/4227), [#3505](https://github.com/OpenRSI-Foundation/physics-commons/issues/3505) |
| `"spectral velocities"` | 0 | 1 | [#7032](https://github.com/OpenRSI-Foundation/physics-commons/issues/7032) |
| `"two-qubit cooling"` | 0 | 1 | [#8974](https://github.com/OpenRSI-Foundation/physics-commons/issues/8974) |
| `"Lindblad cooling"` | 0 | 0 | — |
| `"10.1137/23M1594467"` | 0 | 0 | — |
| `"2308.00561"` | 0 | 0 | — |
| `"2404.09279"` | 0 | 0 | — |
| `"Dirr"` | 1 | 0 | [#8550](https://github.com/OpenRSI-Foundation/physics-commons/issues/8550) |
| `"Schulte-Herbrüggen"` | 0 | 2 | [#1229](https://github.com/OpenRSI-Foundation/physics-commons/issues/1229), [#1443](https://github.com/OpenRSI-Foundation/physics-commons/issues/1443) |
| `"vom Ende"` | 0 | 3 | [#9021](https://github.com/OpenRSI-Foundation/physics-commons/issues/9021), [#6854](https://github.com/OpenRSI-Foundation/physics-commons/issues/6854), [#6353](https://github.com/OpenRSI-Foundation/physics-commons/issues/6353) |
| `Lindblad permutation cooling` | 0 | 1 | [#3067](https://github.com/OpenRSI-Foundation/physics-commons/issues/3067) |
| `Lindblad "two qubits" control` | 0 | 0 | — |
| `"amplitude damping" "permutations"` | 0 | 1 | [#3031](https://github.com/OpenRSI-Foundation/physics-commons/issues/3031) |
| `"unitary control" Lindblad` | 0 | 0 | — |

GitHub tokenization can return matches without the full literal phrase. I reviewed the hits for their underlying question.

* The closest cooling and purification results are #107 (feedback under matched dissipation), #109 (bounded control with a slew constraint) and #8974 (a controller-noise threshold). The catalog’s PC-3840 and PC-6974 also impose feedback architectures or finite interaction bounds. None asks for the relaxed velocity set under unrestricted, fast joint unitary control.
* #3031 and #3067 are the capacity and thermal-machine problems described above. #1229 and #1443 cite pulse-design work. The three vom Ende hits concern PC-90809. The Dirr match in #8550 is a numerical error field in a crystal-plasticity computation.
* The polytope and velocity hits concern minimum coherence of approximate mutually unbiased bases, Chern numbers, Boltzmann modes, planar spectra or quasiparticle ladders. The eight spin-system hits concern spin chains, gaps, glasses, samplers, impurities or QAOA.

The [live issue template](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) is named `submit-problem.yml`. The draft follows its 12 headings and the title convention requested in the brief. No consent was recorded on the proposer’s behalf.

This review covers the available catalog snapshots and indexed issue titles and bodies. It cannot exclude an unindexed submission, a differently worded match missed by the queries, or a later change.
