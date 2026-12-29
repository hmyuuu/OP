# Duplicate check

**Result: no duplicate found.** Checked 29 December 2026. The issue list was refreshed at 06:05 UTC.

## What was searched

| Collection | Size | Method |
|---|---|---|
| Physics Commons catalog, `problems/index.json` (generated 2026-12-27T04:24:48Z) | 11,272 entries | regular-expression search over every field, including titles, summaries and source links |
| GitHub issues of `OpenRSI-Foundation/physics-commons`, open and closed | 13,142 items (13,132 issues and 10 pull requests; 2,699 open), highest number 13341 | full download by the REST API, then regular-expression search over title and body |

199 numbers up to 13341 are absent from the API listing. All of them are at or below 2354. Issue comments were not searched. The catalog index holds one-line summaries, not full statements.

## Searches for this proposal

Searches ignore case. Counts are catalog entries / GitHub items. For long hit lists I read the newest titles.

| Pattern | Hits | Reading |
|---|---|---|
| `2305\.10723\|q-2024-03-21-1293` | 0 / 0 | main source |
| `2212\.11963\|PhysRevLett\.130\.230403` | 0 / 0 | shallow-circuit source |
| `2404\.19105\|FOCS61266` | 0 / 1 | #3180: Majorana correlations with quantum memory |
| `2207\.02197\|PhysRevA\.107\.062211` | 0 / 0 | method source |
| `1708\.06298\|aaade5` | 0 / 3 | #10948, #3425, #3218: codes and AME states |
| `2610\.04621\|2511\.14137` | 1 / 7 | PC-90162 and its solutions and reviews, see below |
| `Ippoliti` | 0 / 8 | circuits, thermalization and challenges; none on this question |
| `Khemani\|Rakovszky` | 0 / 36 | newest titles are on many-body dynamics and phases |
| `classical shadow\|shallow shadow\|shadow norm\|shadow tomograph` | 2 / 17 | PC-90162, PC-90304 and related items, see below |
| `locally.entangled\|entangled (measurement\|bas[ie]s)` | 1 / 10 | #11397, #12351 and other tasks |
| `Bell.(pair\|basis\|state).{0,40}measurement\|Bell measurement` | 2 / 15 | linear-optical Bell measurements, and #12329, see below |
| `GHZ.{0,30}(block\|tile\|basis\|measurement)` | 2 / 10 | Bell locality, optics and state preparation |
| `dimer.{0,30}(cover\|measure)` | 6 / 10 | statistical mechanics of dimers |
| `Pauli (string\|observable\|correlat)[a-z]*.{0,60}(measur\|estimat\|learn)` | 0 / 1 | #12329, see below |
| `contiguous\|geometrically local pauli` | 3 / 74 | unrelated uses of "contiguous" among the titles read |
| `sector length\|full.body correlation` | 0 / 0 | name used in the literature for the quantity $A_W$ |
| `Lov[aá]sz\|anti-?commutation graph` | 1 / 14 | graph capacities and other topics |
| `overlapping tomograph` | 1 / 7 | PC-90528 and related items, see below |
| `commuting Pauli\|stabili[sz]er (measurement\|basis)` | 1 / 36 | codes and phases |
| `weight enumerator\|shadow inequalit` | 0 / 24 | code bounds |
| `Bell.pair` | 8 / 84 | distillation, codes and networks among the titles read |
| `spin chain.{0,80}(tomograph\|shadow\|measurement scheme)` | 0 / 0 | |
| `Fisher information.{0,60}(Pauli\|correlat)` | 0 / 0 | |

## Nearest items and why they differ

| Item | Its question | Difference |
|---|---|---|
| PC-90162 / #1833 | Can a non-Clifford gate improve shadows of full strings on **one fixed block**, with random gates before and after it? | One block and a fixed circuit form. Here the scheme must serve every position on a chain, any measurement is allowed, and the answer is a threshold length. |
| #12329 (our OP-0071) | Can 13 settings read every **two-qubit** correlation of eleven qubits? | Counts settings for pairs at any distance. Here the figure of merit is Fisher information for $k$ neighbouring spins. |
| #11397 / PC-91270 (our OP-0054) | Can six bases reveal every two-qubit marginal of three qubits? | Fixed small system, count of bases. |
| PC-90528, #3721 | Fewest **single-qubit** Pauli settings for all $k$-body marginals | Product measurements only. Here entangled measurements are the point. |
| PC-90304 / #2939 | Copy number of general shadow tomography | General scaling, no chain and no Bell-pair threshold. |
| #3516 | Copies needed to test $k$-local Gibbs states | A testing problem. |
| PC-90300 / #2887 | Copies needed for Majorana correlations with limited memory | Other operators, with quantum memory. |

## Topics in `BRIEF.md`

I read the full list, OP-0008 to OP-0080, and the titles of the matching proposals. None asks for the best measurement of $k$-spin strings at all positions. The nearest are OP-0054, OP-0066, OP-0069 and OP-0071. They count measurement settings for a small number of qubits. OP-0080 is about learning an unknown measurement and is a different topic.

## Other versions of this question that I dropped

| Version | Why dropped |
|---|---|
| Exact value of $E_3$ | A numerical linear program on 8 sites already gives $2.0$, equal to the value of a simple state. It is probably easy to prove. |
| Exact value of $E_5$ | The numerical bracket is $5.4$ to $5.68$, and larger programs may close it. |
| Growth of $E_k$ for large $k$ | A clean question, but an answer would be hard to check by program. |
