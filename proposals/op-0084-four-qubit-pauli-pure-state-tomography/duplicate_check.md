# Duplicate check for OP-0084

Date: 2026-12-29. Result: **no duplicate found.**

## What was searched

| Source | Size | Snapshot |
|---|---|---|
| `problems/index.json` of `OpenRSI-Foundation/physics-commons` | 11,272 problems, git blob `f302a9e0` | downloaded 15:58 local time; blob hash rechecked at the end, unchanged |
| GitHub issues and pull requests, open and closed (API, `state=all`) | 13,272 items | downloaded 16:00 local time; items changed since 07:50 UTC listed again at the end, up to #13501 |

I searched titles, summaries and source links in the catalog. I searched titles and full bodies of the issues, but not their comments. All patterns ignore case.

## Results

| Pattern | Catalog | Issues | Relevant hits |
|---|---|---|---|
| `1601.05379`, `PhysRevA.93.032140` | 0 | 1 | #12249 |
| `2305.10811`, `PhysRevA.109.022425` | 0 | 2 | #10881, #11451 |
| `2610.12320` | 0 | 2 | #10881, #12249 |
| `2501.00327`, `p7kb-k52j` | 0 | 1 | #10881 |
| `1306.1214`, `PhysRevA.88.012109` | 0 | 1 | #3386 |
| authors: Xuanran Zhu; Zhang, Zhu, Zeng; Bei Zeng | 0 | 11 | #10881, #12249; the others are on codes, channels and turbulence |
| authors: Mazurek, Laflamme | 0 | 30 | titles of the 25 listed hits are on quantum codes and other topics |
| `UDP`, `UDA` as words | 0 | 2 | #10881, #11451 |
| Pauli observable/operator/string/average near "pure state" or "tomograph" | 0 | 1 | #12249 |
| "four-qubit pure", "pure state(s) of four qubits" | 0 | 0 | none |
| "fewest / minimum number of / how many" + Pauli, observables, expectation | 0 | 1 | #3386 |
| "symplectic polar", "polar space", "blocking set" | 0 | 1 | #12351 |
| 88, 105 or 106 + Pauli, observable, string, operator | 0 | 0 | none |
| "informationally complete" | 0 | 6 | none on Pauli averages |
| "pure-state tomography" | 1 | 10 | PC-90388, #12249, #10881, #13426 |

## Closest items

| Item | Its question | Why it is different |
|---|---|---|
| #10881 (PC-91211), our OP-0037 | If a Pauli set separates all pure states, must it also exclude mixed states? | It compares two properties of one set. It does not ask for the smallest set. The answer (#11451, "no" for $n\ge8$) gives no value of $m(4)$. It quotes 106 only as background. |
| #12249 (PC-91329), our OP-0069; solution #13426 | Can six *local settings* identify every three-qubit pure state? | It counts settings with free axes, and each setting gives seven averages. It is about three qubits. Here single Pauli averages are counted for four qubits. |
| OP-0053 (#11386) | Can 26 rank-one outcomes identify every three-qubit pure state? | It counts outcomes of one general measurement. |
| OP-0070 (#12293) | Can twelve expectation values identify every qutrit gate? | It is about gates and free observables. |
| OP-0054 (#11397, PC-91270); #12351 | Can six bases reveal every two-qubit marginal of three qubits? | It is about marginals and bases. |
| OP-0071 (#12329) | Can 13 settings read every two-qubit correlation of eleven qubits? | It covers low-weight strings with local settings. No purity is assumed. |
| PC-90388 (#3386) | Fewest unitary settings for stable pure-state tomography on $L^2(\mathbb R)$ | It is a continuous-variable problem. |
| PC-90299 | Sample-complexity exponent of low-rank tomography with Pauli measurements | It counts copies, not observables. |
| PC-90528 | Pauli settings for $k$-body overlapping tomography | It counts settings for reduced states. |

**Overlap to note.** The proposal shares two references with OP-0037 and two with OP-0069. The question, the unknown number and the answer format are different. The topic is quantum tomography. It is not related to OP-0083 (tail probabilities in multi-phase estimation).

## Ideas dropped during screening

- Optimal linear-optical Bell measurement with two single photons: already Problem 80 (solution #365).
- Three or four orthonormal bases for pure states in dimension four: a 2026 preprint (arXiv:2607.27719) claims the answer is four.

## How to repeat the check

1. `gh api repos/OpenRSI-Foundation/physics-commons/contents/problems/index.json -H "Accept: application/vnd.github.raw"`
2. `gh api --paginate "repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100"`
3. Search both files with the patterns above.
