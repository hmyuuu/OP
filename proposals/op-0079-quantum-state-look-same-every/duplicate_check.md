# Duplicate check

Repository: `OpenRSI-Foundation/physics-commons`. Snapshot: 29 December 2026, 04:53 UTC.

**Result: no duplicate found.** No catalog entry and no issue asks about MUB-balanced states.

## 1. What was searched

| Corpus | Size | How |
|---|---|---|
| Catalog `problems/index.json` (generated 2026-12-27) | 11,272 problems | title, summary and source fields |
| All GitHub issues and pull requests, open and closed | 12,992 (numbers 1 to 13,191) | title and full body, downloaded through the REST API |
| GitHub search | – | `gh search issues --repo OpenRSI-Foundation/physics-commons` |

The other 199 numbers up to 13,191 return HTTP 404. They were requested one by one. Issue comments were not searched.

## 2. Exact searches (regular expressions, case-insensitive)

| Pattern | Catalog | Issue titles | Issue bodies |
|---|---|---|---|
| `MUB.balanced` | 0 | 0 | 0 |
| `balanced (quantum )?states?\|rotationally (symmetric\|invariant) states?` | 0 | 0 | 4 |
| `look the same` | 2 | 0 | 1 |
| `minimum[- ]uncertainty state` | 0 | 0 | 0 |
| `MUB[- ]cycl` | 0 | 0 | 0 |
| `Galois[- ]unitar\|\bg-unitar` | 0 | 0 | 0 |
| `1407\.4074\|1409\.7987\|1412\.8181\|1508\.02703\|0707\.2071` | 0 | 0 | 0 |
| `10\.1063/1\.4904317\|10\.1063/1\.4916675\|qic15\.15-16-1\|48/34/345301\|s13324-026-01170` | 0 | 0 | 0 |
| `\bAmburg\b\|\bAppleby\b\|\bWootters\b` | 0 | 0 | 44 |
| `mutually unbiased` | 21 | 9 | 58 |

GitHub search:

| Query | Hits |
|---|---|
| `MUB-balanced` | #11121 (bound on the number of MUBs) |
| `"balanced state"` | #7161 (plasma physics) |
| `1407.4074`, `1409.7987`, `Amburg`, `mutually unbiased balanced` | none |

## 3. Hits that were looked at

- **"balanced state(s)", four issues:** #1781 (stacked blocks), #6980 (transfer matrices), #7161 (Maxwell–Lorentz stability), #10687 (spin chain). All unrelated.
- **"look the same":** #7239 (lattice gauge theory), PC-3533 and PC-12559 (statistical physics). Unrelated.
- **Appleby, Wootters, 44 issues (titles and matching text):** SIC measurements, entanglement and concurrence, coding theory, and different people with the same surname. No issue cites Amburg et al.

## 4. Closest existing problems

| Entry | Topic | Why it is different |
|---|---|---|
| PC-259, PC-5142, PC-5143, PC-10471, PC-10474, PC-10488, PC-11804, PC-11810 | how many MUBs exist | The complete set is given here. The question is about a state. |
| PC-6341, PC-6343, PC-11614, PC-11815 to PC-11818, PC-15105 | extending a set of MUBs | Same reason. PC-11816 also has primes 1 mod 4, but asks about unextendible triples. |
| PC-90148 (#1804) | Schmidt spectrum of ten two-qutrit MUBs | About entanglement of the basis vectors, not about outcome lists of one state. |
| PC-90252 | approximate MUBs | Different object. |
| PC-13543, #10913 | incompatibility of MUB measurements | Different quantity. |
| #11052 | MUBs for random access codes | Different task. |
| PC-90002, PC-90950 | SIC measurements and their symmetries | Different states. |

## 5. Topics in `BRIEF.md`

The listed topics from OP-0008 to OP-0078 were compared by title. Three also involve MUBs: OP-0042 (qutrit MUB incompatibility), OP-0050 (random access code with MUBs) and OP-0037 (Pauli tomography). OP-0057 and OP-0067 concern anticoherent spin states, which are defined by spin moments. None asks for a state with equal outcome lists in all MUBs.
