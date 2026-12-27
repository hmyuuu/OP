# Duplicate check for the seven-axis cube conjecture

Checked 28 December 2026, Asia/Taipei. **No matching problem found** in either live catalog or in the repository issue searches, including closed issues. The closest match is [PC-12419](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12419). The same 2017 paper appears in that record. The distinction below matters more than a count of identifier hits.

## What would count as a duplicate

The proposed decision is whether the worst common fair-coin visibility over seven **binary** qubit measurements is exactly $3/(4+\sqrt3)$. An equivalent target is $`3\sum_i\|x_i\|\leq(4+\sqrt3)\max_s\|\sum_i s_i x_i\|`$ for seven arbitrary vectors in $\mathbb R^3$. A strict violation suffices to answer it. Searches also covered descriptions using spin axes, joint measurability, steering, cubes and signed sums.

- **PC-12419** minimizes over arbitrary finite outcome counts for each $k,d$ under noise proportional to the trace of each effect. Setting $k=7,d=2$ there still allows trine and tetrahedral POVMs. Here each output is a sign, and the noise is $I/2$ per effect. The noise conventions agree for rank-one projectors. A sharp binary optimizer exists for this proposal. Consequently the unrestricted threshold at $(7,2)$ is at most the proposed binary threshold. A lower unrestricted value could be due to extra outcomes and would not disprove this cube inequality. Proving the cube inequality would leave unrestricted multi-outcome POVMs untreated.
- [#2963](https://github.com/OpenRSI-Foundation/physics-commons/issues/2963) and [#3273](https://github.com/OpenRSI-Foundation/physics-commons/issues/3273) give lower bounds for that unrestricted problem. [#4405](https://github.com/OpenRSI-Foundation/physics-commons/issues/4405) compares its finite-setting gap with the binary-projector gap, without evaluating the seven-setting binary optimum. [#3139](https://github.com/OpenRSI-Foundation/physics-commons/issues/3139) adds a no-click outcome and asks about loss.
- PC-1743 fixes the number of hidden states. PC-1744 asks for separation between measurement classes on asymmetric bipartite states. PC-9505 and [#6992](https://github.com/OpenRSI-Foundation/physics-commons/issues/6992) concern realizing prescribed patterns of jointly measurable subsets. PC-15926 optimizes a sum of standard deviations. PC-11819 and PC-11820 concern Bell locality. None asks for this sharp common-noise value.

## Live catalogs

The two files were downloaded directly by read-only GET. Counts are counts of matching records, including their nested evidence, sources and reviews. Catalog overlap is retained.

| Live export | Records read | SHA-256 |
|---|---|---|
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 11,261 problems, generated 2026-12-24T09:56:37Z | `471883be58ae48c7329a4d5dea15717b94dc34294d2078cd4a5839d886ae473f` |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 1,187 problems, 6,163 solutions, 6 reviews, 2 revisions | `672a5a54855c630932cce01ac2f3d4b8c71b08431d276e3ae6a688ce3d566e7f` |

For each record in `problems`, `solutions`, `reviews` and `revisions` when present, iterate list elements or dictionary values and use the following predicate. An ampersand with spaces means every substring must occur in the same record. Broad substring hits include ordinary words, for instance “nevertheless” matches “Evert”.

```python
s = json.dumps(record, ensure_ascii=False, separators=(',', ':')).casefold()
match = all(w in s for w in query.casefold().split(' & '))
```

F denotes founding problems. P and S denote contributions problems and solutions. No review or revision matched the displayed terms. Each comma-separated entry in a zero row is a separate query.

| Literal query | F | P | S |
|---|---:|---:|---:|
| `10.1103/PhysRevA.96.022110`, `10.1093/imrn/rnag255`, `2612.36545` | 0 | 0 | 0 |
| `10.5281/zenodo.25574378`, `10.5281/zenodo.25576216`, `25574377`, `25574378`, `25576216` | 0 | 0 | 0 |
| `1704.02994` | 1 (PC-12419) | 0 | 1 (#2963) |
| `2512.17706` | 1 (PC-12419) | 0 | 1 (#4405) |
| Bavaresco | 3 | 0 | 2 |
| Quintino | 6 | 2 | 8 |
| Guerini | 2 | 0 | 2 |
| Maciel | 1 | 0 | 1 |
| Cavalcanti | 7 | 1 | 4 |
| Cunha | 4 | 0 | 2 |
| Bluhm | 5 | 1 | 3 |
| Evert | 80 | 19 | 11 |
| Klep | 5 | 0 | 5 |
| Magron | 2 | 0 | 2 |
| Nechita | 7 | 3 | 5 |
| Laurent | 53 | 9 | 31 |
| Maley | 0 | 0 | 0 |
| most incompatible measurements | 1 | 0 | 0 |
| qubit & measurement incompatibility | 10 | 0 | 0 |
| qubit & joint measurability | 7 | 0 | 1 |
| qubit & incompatibility & settings | 7 | 0 | 1 |
| qubit & steering & seven | 1 | 0 | 1 |
| qubit & incompatibility & seven | 1 | 0 | 0 |
| qubit & zonotope | 2 | 0 | 0 |
| qubit & signed sums | 1 | 0 | 1 |
| qubit & cut polytope | 1 | 0 | 0 |
| qubit & seven measurements, qubit & seven settings, qubit & 7 settings | 0 | 0 | 0 |
| qubit & joint measurability & seven, qubit & compatibility degree, qubit & body diagonals, qubit & contact classes | 0 | 0 | 0 |
| dichotomic qubit, extremal binary qubit, qubit & 0.5234, 0.523372, 1.910683 | 0 | 0 | 0 |

Whole-file searches including metadata also gave zero occurrences of `seven binary qubit`, `seven dichotomic qubit`, `seven-setting threshold`, `0.52337289`, `1.91068360`, both December preprint IDs and the revised archive record number.

## GitHub issues in both states

The [repository issue search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22qubit%22%20%22incompatibility%22) used the exact prefix `repo:OpenRSI-Foundation/physics-commons is:issue ` followed by each suffix below. The Search API covers **state=all** by omission of a state restriction. The split checks additionally appended ` is:open` and ` is:closed` separately. No label restriction was applied unless shown. The connector returned up to 100 results per query.

| Search suffix | Open | Closed |
|---|---:|---:|
| `"qubit" "joint measurability"` | 1 | 3 |
| `"qubit" "incompatibility"` | 0 | 11 |
| `"qubit" "incompatible"` | 1 | 25 |
| `"qubit" "steering"` | 1 | 25 |

| Search suffix, each run separately | Results across both states |
|---|---|
| `"10.1103/PhysRevA.96.022110"`, `"10.1093/imrn/rnag255"`, `"1704.02994"`, `"2512.17706"`, `"2612.36545"` | 0 each in search index, see literal re-scan below |
| `"10.5281/zenodo.25574378"`, `"10.5281/zenodo.25576216"`, `"25574377"`, `"25574378"`, `"25576216"` | 0 each |
| `"Bavaresco"`, `"Quintino"`, `"Guerini"`, `"Maciel"`, `"Cavalcanti"`, `"Cunha"` | 9, 32, 5, 1, 5, 3 respectively |
| `"Bluhm"`, `"Evert"`, `"Klep"`, `"Magron"`, `"Nechita"`, `"Maley"` | 11, 0, 2, 3, 12, 0 respectively |
| `"Laurent"`, `"Laurent" "qubit"`, `"Laurent" "Nechita"`, `"Laurent" "measurement incompatibility"` | 100 (cap), 14, 0, 0 respectively |
| `"most incompatible measurements"` | #3273, #2963, #8702 (the last concerns a qutrit pair) |
| `"PC-12419"` | #3273, #4405, #2963, #3139 |
| `"qubit" "body diagonals"`, `"qubit" "0.5234"`, `"qubit" "0.523372"`, `"qubit" "1.910683"`, `"gamma(2,7)" "qubit"` | 0 each |
| `"qubit" "seven settings"`, `"qubit" "seven measurements"`, `"qubit" "seven-setting"`, `"seven" "qubit" "incompatibility"`, `"seven" "qubit" "joint measurability"` | 0 each |
| `"qubit" "contact classes"`, `"qubit" "cut polytope"`, `"qubit" "compatibility degree"`, `"dichotomic qubit"`, `"Extremal binary qubit measurements"` | 0 each |
| `"qubit" "seven" "steering"`, `"qubit" "seven" "jointly measurable"` | #3507 and #2570 respectively, both solution reviews on other topics |
| `in:title measurability`, `in:title dichotomic`, `in:title seven measurements`, `in:title signed sums` | #6992, 0, 0, 0 respectively |

### Independent check of issue text

A search for `"1704.02994"` missed the identifier even in #3273. To account for punctuation and indexing, a second pass read titles and bodies from `GET https://api.github.com/search/issues?per_page=100&q=...` with the prefix above plus `in:title,body ` and each of the following suffixes.

| Exact suffix | Results |
|---|---:|
| `"qubit" "incompatibility"` | 11 |
| `"joint measurability"` | 8 |
| `"Nechita"` | 12 |
| `"Bavaresco"` | 9 |
| `"dichotomic" "measurement"` | 1 |
| `"qubit" "steering"` | 26 |
| `"qubit" "seven" "visibility"` | 2 |
| `"qubit" "measurements" label:new-problem` | 1 |

All eight searches returned `incomplete_results=false`, each on one page. Deduplication by issue number left 60 bodies (3 open, 57 closed). A case-insensitive literal re-scan found `1704.02994` in #306, #2963, #3273 and #4405. #306 concerns Bell locality. No other primary DOI or arXiv identifier above occurred in these bodies. The contributions catalog separately references `2512.17706` in the #4405 record. No body contained `seven settings`, `seven measurements`, `seven binary`, `body diagonals`, `contact classes`, `0.5234` or `0.523372`.

### Latest all-states listing

At 2026-12-27 17:05:21 UTC (28 December in Taipei), [GET the first page with state=all](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100&page=1) returned issues #10720–#10819. All 100 happened to be open. This last pass covers recent submissions that might not yet be indexed. The searches above cover both states across the repository.

Case-insensitive literal checks of each title plus body returned no hits for the two journal DOIs, the three primary arXiv IDs, the three archive numbers, `Bavaresco`, `Bluhm`, `Nechita`, `Maley`, `joint measurability`, `incompatibility`, `body diagonal`, `0.52337`, `1.91068`, `dichotomic`, `seven settings`, `seven measurements`, `signed sums`, `binary measurements` or `contact classes`. The broader terms `qubit`, `steering` or `POVM` matched 18 distinct issues. The two new-problem titles among them concerned spectral control (#10789) and Fisher information (#10817).

These are dated search results. They do not rule out unindexed material, different phrasing or later submissions.
