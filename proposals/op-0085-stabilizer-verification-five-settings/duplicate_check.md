# OP-0085: duplicate screen

Date: 29 December 2026. All access was read-only and without login.

**Result: no duplicate found.** The nearest entry is PC-90150 (issue #1680). It asks a different question about the same kind of measurement.

## 1. What was screened

| Data | Content |
|---|---|
| `problems/index.json` (generated 2026-12-27T04:24:48Z) | all 11,272 catalog problems: title, summary, field, sources |
| GitHub REST list of issues and pull requests, `state=all` | the newest 1,000 entries, #12512 to #13511, with full text |
| GitHub issue search API | all open and closed issues of `OpenRSI-Foundation/physics-commons`, title and body |

The REST list stops at 1,000 entries. Older issues were covered by the server-side search in Section 3.

## 2. Catalog and newest issues (regular expressions, case ignored)

| Pattern | Catalog | Newest issues | Relevant hits |
|---|---|---|---|
| `2612.17315`, `043323`, `Dangniam`, `2007.09713` | 1 | 0 | PC-90150 |
| `Danielsen`, `0504522`, `jcta.2005` | 0 | 0 | none |
| `Theis`, `2412.16690` | 0 | 1 | none (#12724 is about supergravity) |
| `stabilizer state` | 8 | 2 | none; magic states, entropy cones, Bell-pair readout |
| `graph state` | 8 | 0 | PC-90150; the others concern generation, fusion, simulation and pairability |
| state verification | 0 | 1 | #13275 (W states) |
| `measurement setting` | 6 | 4 | PC-90528 (tomography of marginals), #13397 (Dicke state), #13426 (pure-state tomography) |
| `Pauli settings` | 1 | 0 | PC-90150 |
| `local complementation`, `local Clifford` | 1 | 2 | none |
| `chromatic`, `local cover` | 30 | 6 | none; optics, chromatic polynomials |
| `self-dual additive`, `GF(4)` | 0 | 0 | none |
| `quadratic residue`, `dodecacode` | 4 | 0 | none; magic-state codes and mutually unbiased bases |
| `vertex-minor` | 1 | 0 | none (PC-12863, simulation) |

## 3. GitHub issue search, all issues

Each query had the prefix `repo:OpenRSI-Foundation/physics-commons`. The last column lists up to six top hits. The search matches words loosely, so many hits are unrelated.

| Query | Hits | Top hits |
|---|---|---|
| `2612.17315` | 0 |  |
| `2007.09713` | 0 |  |
| `"PhysRevResearch.2.043323"` | 0 |  |
| `Dangniam` | 2 | #2044, #1680 |
| `"stabilizer state" verification` | 59 | #13347, #13420, #10925, #12175, #9351, #13329 |
| `"graph state" verification` | 85 | #8106, #3305, #1680, #7201, #12720, #3800 |
| `"measurement settings" stabilizer` | 5 | #12351, #13347, #11397, #2044, #1680 |
| `"Pauli settings"` | 16 | #3721, #4686, #4691, #1680, #12249, #12329 |
| `"local cover number"` | 1 | #5673 |
| `"local complementation"` | 9 | #3709, #3035, #2883, #1282, #3037, #3636 |
| `"chromatic number" "graph state"` | 0 |  |
| `"minimum number of settings"` | 12 | #13041, #13133, #3386, #3574, #4689, #13397 |
| `"quantum state verification"` | 5 | #12087, #3026, #7499, #3860, #4880 |
| `"spectral gap" "graph state"` | 3 | #10127, #199, #5003 |
| `"Huangjun Zhu"` | 0 |  |
| `Danielsen` | 8 | #3791, #3772, #3425, #11217, #274, #4698 |
| `"Paley graph"` | 1 | #11293 |
| `"quadratic residue" stabilizer` | 10 | #6259, #5157, #4078, #2944, #4092, #11268 |
| `"self-dual additive"` | 2 | #3791, #3425 |
| `"stabilizer group" settings` | 13 | #10722, #4103, #1525, #4086, #2928, #2861 |
| `"PC-90150"` | 3 | #2044, #2277, #1680 |
| `"product measurement" stabilizer settings` | 2 | #12292, #11667 |
| `"five settings"` | 15 | #3655, #11397, #12249, #9171, #4150, #3574 |
| `"commuting Pauli" graph state` | 8 | #2695, #9732, #5473, #2515, #3861, #1751 |
| `Pallister` | 0 |  |
| `math/0504522` | 0 |  |
| `"2305.10811"` | 0 |  |
| `"local Clifford" graph` | 11 | #10736, #3710, #3035, #4322, #2212, #3967 |
| `Theis stabilizer certification` | 0 |  |
| `"stabilizer code" "measurement bases" minimum number` | 0 |  |
| `"Pauli measurement" "graph states" maximum settings` | 0 |  |
| `"vertex-minor"` | 9 | #3305, #3282, #3035, #4592, #3349, #7201 |
| `"worst-case" "Pauli settings"` | 2 | #1680, #2949 |
| `Griesmer` | 2 | #13476, #4492 |
| `"maximum number of settings"` | 0 |  |
| `"number of settings" "stabilizer"` | 1 | #11397 |
| `"independent set" "graph state"` | 1 | #3559 |
| `"fidelity" "minimum number of Pauli"` | 0 |  |
| `"product stabilizer" overlap` | 6 | #12351, #11397, #4586, #1666, #3509, #4160 |
| `"0504522"` | 0 |  |

## 4. Nearest entries

| Entry | Its question | Why this proposal is different |
|---|---|---|
| PC-90150, #1680; solutions #2044, #2277 | Is there a fast algorithm that lists at most $Cn$ settings with gap above $1/2$ for every graph state? | It asks for an algorithm and a large gap, with a number of settings linear in $n$. Here the question is the exact smallest number of settings with any nonzero gap, in the worst case. No answer to one gives the other. I read the full text of #1680 and #2044. |
| PC-90528, #3721 | Fewest Pauli settings that cover every $k$-qubit marginal | The state is unknown and only marginals matter. |
| PC-91311, #12087 | Can local measurements verify W states at the separable limit? | W states are not stabilizer states. The quantity is the gap. |
| PC-91325, #13397 | Fewest settings for the fidelity of a six-photon Dicke state | One fixed state that is not a stabilizer state. |
| #13510 (OP-0084) | Fewest Pauli averages that identify every pure four-qubit state | Unknown state, tomography, and a count of observables. |

## 5. Our own earlier topics

Our earlier proposals (OP-0008 to OP-0084) were compared with this topic. OP-0061 (W-state verification) and OP-0066 (Dicke settings) are the closest. Both concern one family of non-stabilizer states. None asks how many settings stabilizer states need.
