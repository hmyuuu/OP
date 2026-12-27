# Duplicate check for the four-parameter qutrit ratio

Checked 28 December 2026 (Asia/Taipei). **Zero matching problems found** in either live catalog or the open and closed issues searched. The comparison key was the supremum of the Nagaoka–Hayashi cost divided by the Holevo cost over all faithful three-level states and four independent real local directions. A different bound, a change in the number of copies, or a fixed physical sensor can change the question.

## Public catalog snapshots

Both HTTP transfers completed with status 200 after retrying interrupted transfers. Both JSON documents parsed in full. The SHA-256 values below refer to the decompressed bytes.

| Live file | Problem records searched | SHA-256 |
| --- | ---: | --- |
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 11,261 | `471883be58ae48c7329a4d5dea15717b94dc34294d2078cd4a5839d886ae473f` |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 1,187 | `672a5a54855c630932cce01ac2f3d4b8c71b08431d276e3ae6a688ce3d566e7f` |

The founding file gives `generated=2026-12-24T09:56:37Z`. Contributions gives `activity.updated=2026-12-27`. The lists overlap. The founding count equals the length of its problem array. The contributions count uses all values of the problem dictionary. A separate whole-document search including solutions and activity returned zero occurrences of the primary DOI, arXiv number, distinctive title fragment, `NHCRB` or `collective quantum enhancement` in either file.

For each problem `p`, including its sources, tags, statement and nested fields, the query text was `s = json.dumps(p, ensure_ascii=False).casefold()`. Counts are records with a hit. A literal tests `term.casefold() in s`. Surnames use `re.search(r'\b' + surname.casefold() + r'\b', s)`. An ampersand means all indicated substrings must occur in the same record, in any order. The table gives the exact terms.

| Query | Founding | Contributions |
| --- | ---: | ---: |
| `10.22331/q-2025-09-30-1867` | 0 | 0 |
| `2405.09622` | 0 | 0 |
| `how close can we get without entangling measurements` | 0 | 0 |
| `Das` (surname) | 45 | 5 |
| `Conlon` (surname) | 3 | 1 |
| `Suzuki` (surname) | 14 | 4 |
| `Yung` (surname) | 0 | 0 |
| `Lam` (surname) | 15 | 0 |
| `Assad` (surname) | 0 | 0 |
| `Eriksson` (surname, related preprint) | 20 | 3 |
| `ARR-2026-6X01RG9HCM8SDAQN` | 1 | 1 |
| `NHCRB` | 0 | 0 |
| `collective quantum enhancement` | 0 | 0 |
| `collective enhancement` | 3 | 1 |
| `Nagaoka` | 9 | 5 |
| `Nagaoka` & `Hayashi` | 1 | 1 |
| `Holevo` | 29 | 18 |
| `Holevo` & `estimation` | 2 | 1 |
| `multiparameter estimation` | 4 | 2 |
| `qutrit` | 104 | 24 |
| `qutrit` & `Holevo` | 7 | 3 |
| `qutrit` & `Nagaoka` | 0 | 0 |
| `qutrit` & `multiparameter` | 0 | 0 |
| `qutrit` & `estimation` | 2 | 0 |
| `qutrit` & `metrology` | 2 | 0 |
| `qutrit` & `Fisher` | 2 | 0 |
| `qutrit` & `Cramér` | 0 | 0 |

The related preprint identifier and both spellings of Nagaoka–Hayashi led to PC-90531 in each file. The other literal `collective enhancement` hits were PC-4635 (thorium decay) and PC-15927 (operator growth). The qutrit plus Holevo hits were PC-870, 6847, 11709, 90192, 90193, 90307 and 90484, covering channel simulation, capacity, state exclusion or Werner–Holevo channels. Qutrit plus estimation led to PC-287 and PC-3401, concerning channel resource costs and quantum filtering. The Conlon hits PC-11180, 90424 and 90676 concern atomic energies, droplet ripening and stability of matter. A surname or a shared symbol alone was insufficient evidence of duplication.

## GitHub issues, both states

Repository [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues). GitHub issue search used the exact prefix `repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments ` followed by each suffix below. This is the `state=all` scope. The search connector takes `open` or `closed` as optional filters, so the filter was omitted to include both. Returned states were counted directly. Each search requested up to 100 results, with at most 16 returned. The 33 searches below returned 42 distinct issues, 3 open and 39 closed. The issue numbers are the raw hits, before screening.

| Exact suffix | Open | Closed | Issue numbers |
| --- | ---: | ---: | --- |
| `"10.22331/q-2025-09-30-1867"` | 0 | 0 | — |
| `"2405.09622"` | 0 | 0 | — |
| `"Holevo Cramér-Rao bound"` | 0 | 2 | 3778, 2925 |
| `"Conlon"` | 1 | 12 | 10748, 3778, 6448, 3977, 4782, 5344, 3472, 5287, 5632, 6473, 6893, 5260, 7136 |
| `"Assad" "Holevo"` | 0 | 1 | 3778 |
| `"Das" "Holevo"` | 0 | 2 | 3778, 2888 |
| `"Yung" "Holevo"` | 0 | 1 | 3778 |
| `"Lam" "Holevo"` | 0 | 2 | 3778, 1714 |
| `"Suzuki" "Holevo"` | 0 | 1 | 3778 |
| `"NHCRB"` | 0 | 0 | — |
| `"Nagaoka" "Hayashi"` | 1 | 5 | 10748, 3778, 5344, 4722, 4341, 3523 |
| `"collective quantum enhancement"` | 0 | 0 | — |
| `"qutrit" "Holevo"` | 1 | 15 | 4109, 408, 4157, 608, 5987, 5434, 4288, 440, 442, 1997, 1998, 2003, 2888, 2943, 1714, 3561 |
| `"qutrit" "four-parameter"` | 0 | 1 | 1280 |
| `"qutrit" "multiparameter"` | 0 | 0 | — |
| `"qutrit" "estimation"` | 0 | 2 | 994, 10419 |
| `"collective enhancement" "estimation"` | 0 | 0 | — |
| `"Nagaoka" "qutrit"` | 0 | 0 | — |
| `"quantum estimation" "Holevo"` | 0 | 4 | 3778, 2925, 5344, 868 |
| `"Das" "qutrit"` | 0 | 3 | 3532, 3430, 2888 |
| `"multiparameter estimation"` | 2 | 5 | 10748, 9920, 5344, 4722, 6020, 3778, 2925 |
| `"6X01RG9HCM8SDAQN"` | 0 | 0 | — |
| `"Eriksson" "Holevo"` | 0 | 0 | — |
| `"How close can we get without entangling measurements"` | 0 | 0 | — |
| `"ARR-2026-6X01RG9HCM8SDAQN"` | 0 | 0 | — |
| `"qutrit" "metrology"` | 0 | 0 | — |
| `"Nagaoka" "Holevo"` | 1 | 3 | 10748, 5344, 3778, 3523 |
| `"qutrit" "four parameters"` | 0 | 0 | — |
| `"qutrit" "Cramér-Rao"` | 0 | 0 | — |
| `"2405.09622v2"` | 0 | 0 | — |
| `"Nagaoka" "collective enhancement"` | 0 | 0 | — |
| `"Holevo" "4-parameter"` | 0 | 1 | 2939 |
| `"qutrit" "NHCRB"` | 0 | 0 | — |

## Closest candidates

- [PC-90531](https://openrsi.foundation/openrsi-physics/commons/p/PC-090531/) and [issue 3778](https://github.com/OpenRSI-Foundation/physics-commons/issues/3778) ask about persistence of a strict gap between the most informative cost and NH under tensor powers. [4722](https://github.com/OpenRSI-Foundation/physics-commons/issues/4722), [5344](https://github.com/OpenRSI-Foundation/physics-commons/issues/5344) and [10748](https://github.com/OpenRSI-Foundation/physics-commons/issues/10748) address that gap. Here the numerator is NH, the denominator is Holevo, and the extremum is over four-dimensional tangent spaces with arbitrary coordinates in a single qutrit.
- [2925](https://github.com/OpenRSI-Foundation/physics-commons/issues/2925) is about a specific optical sensor (PC-1086). [6020](https://github.com/OpenRSI-Foundation/physics-commons/issues/6020) treats three-axis homodyne collection. [9920](https://github.com/OpenRSI-Foundation/physics-commons/issues/9920) treats faint-source testing. None asks for this universal ratio.
- [1280](https://github.com/OpenRSI-Foundation/physics-commons/issues/1280) concerns phase families and completion ranks. [994](https://github.com/OpenRSI-Foundation/physics-commons/issues/994) and [10419](https://github.com/OpenRSI-Foundation/physics-commons/issues/10419) address the two qutrit plus estimation records above. The remaining qutrit plus Holevo issue hits concern other information-theoretic tasks.

Search indices and catalog snapshots can lag new submissions. This is a dated search result. No issue, comment or material was posted.
