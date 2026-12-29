# Duplicate check

Date: 29 December 2026. Repository: `OpenRSI-Foundation/physics-commons`.

**Result: no entry asks for the minimum duration of a global Rydberg CCZ gate.** Two solved problems are close relatives and are listed below.

## Data searched

- Catalog `problems/index.json`, generated 2026-12-27: 11,272 problems. The index holds titles, summaries and source links, not full statements.
- All 13,336 issues and pull requests returned by the GitHub API, open and closed: 13,326 issues and 10 pull requests. Titles and bodies were searched, but not comments.
- Issues #13536 and #13537 appeared after that download. Their titles were checked and are unrelated.
- The public task list on the website, for its Rydberg entries.

## Search terms (case-insensitive)

| Term | Issue titles | Titles or bodies | Catalog |
|---|---:|---:|---|
| `rydberg` | 30 | 77 | 48 entries |
| `CCZ`, `C2Z`, `controlled-controlled-Z` | 11 | 39 | PC-90491 |
| Rydberg together with CCZ or C2Z | 3 | 6 | none |
| `time-optimal`, `minimum-time`, `minimal time` | 2 | 26 | PC-90033, PC-90121 |
| `jandura`, `pupillo` | 0 | 18 | none |
| `fromonteil` | 0 | 8 | none |
| `locher` | 0 | 10 | none |
| `evered` | 0 | 3 | none |
| arXiv 2202.00903 or its DOI | 0 | 5 | PC-90121, PC-90370 |
| arXiv 2402.12956 or its DOI | 0 | 1 (#291) | none |
| arXiv 2512.00843 or its DOI | 0 | 10 | none |
| arXiv 2304.05420 or its DOI | 0 | 1 (#944) | none |

GitHub's own search gave the same picture. `Rydberg CCZ duration` returned only #786, and `CCZ time-optimal` returned only #944. Both belong to Problem 73.

## Closest entries

| Entry | Its question | Why this proposal differs |
|---|---|---|
| Problem 101 (#291, #486–#489, #905, #1029) | Minimum duration of the global **two-atom CZ** gate | Different gate. Its answer gives only the lower bound $7.61131$ here, against an upper bound of $10.81435$ |
| Problem 73 (#61, #288, #529, #602, #786, #944) | Minimum Rydberg **exposure** of the same flipped CCZ gate, with no limit on duration | Different objective. Exposure is time spent in the Rydberg state. The best exposure pulse in #602 lasts about $12.93$, so it is not a fast pulse |
| Problem 44 (#90, #153, #600, #7675 and others) | Short **amplitude-robust** CZ gates | Two atoms and a robustness condition |
| PC-90121 | Time-optimal robust GHZ preparation in atom chains | State preparation in a chain, not a CCZ gate |
| PC-90370 (#3314) | Exposure of a CZ gate with **site-resolved** lasers | Two atoms, exposure objective, no global drive |
| PC-91224 (#10960) | Fastest two-pulse Rydberg echo | Motional recovery, not a gate |
| PC-90491 | Physical-qubit overhead of transversal CCZ | Error-correcting codes |

The overlap with Problems 73 and 101 is real: they share the blockade model, and Problem 73 shares the gate. A reviewer may see this as the third member of that family. No solution listed there states a duration bound for three atoms.

## Earlier proposals by the same contributor

- OP-0052 asks for the fastest CNOT across a three-qubit Ising chain. It has local controls of unlimited strength and a fixed coupling.
- OP-0060 asks for a detuning-robust one-qubit NOT gate.
- OP-0064 and OP-0072 concern composite pulses for one qubit.
- OP-0082 concerns adaptive sensing.

None involves Rydberg blockade or a CCZ gate. The topics of OP-0084 and OP-0085 are also avoided.
