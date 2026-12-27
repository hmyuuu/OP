# Duplicate check for OP-0040

**Result on 28 December 2026, Taipei time — zero matching problems found.** The test for equivalence was the same control model, worst-case exact permutation time, and an unbounded improvement over graph diameter on some family of simple graphs. Two existing entries cite the source paper for other problems.

## Live catalogs

Fetched the following public URLs by GET. Hashes identify the exact downloaded byte streams. Counts in different catalogs overlap.

| Snapshot | Records | SHA-256 |
| --- | --- | --- |
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), generated 2026-12-24 09:56:37 UTC | 11,261 problems | `4009342c5b0915be77fddf209069291ded6169006e39839b1520ae0ee296f35e` |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json), activity updated 2026-12-27 | 1,187 problems, 6,163 solutions, 6 reviews, 2 revisions | `a50273b7f4687463d1f3a7aa08a91b8fe28dfd33e09abda02a7f42d42be08f07` |
| [commons.json](https://openrsi.foundation/openrsi-physics/data/commons.json), generated 2026-12-02 | 85 benchmark problems | `9a41d9b8ab12f36fe2ea54bf42a312b2081a3ed62946b1062c7992eaa9f09b0f` |

Each row below gives an exact Python regular expression. For each record `p`, including its sources and attached metadata, I used `re.search(pattern, json.dumps(p, ensure_ascii=False).casefold())`. For mappings I counted matching values and retained their outer issue keys. A record is counted once per query. The review and revision collections had no hits. I also checked the surrounding catalog metadata for the source identifiers.

| Pattern | Founding problems | Contributed problems | Contributed solutions | Benchmark |
| --- | ---: | ---: | ---: | ---: |
| `10\.1103/prxquantum\.4\.010313` | 1 | 1 | 0 | 0 |
| `2206\.01766` | 1 | 1 | 0 | 0 |
| `advantages and limitations of quantum routing` | 2 | 2 | 0 | 0 |
| `\bbapat\b` | 2 | 1 | 1 | 0 |
| `\bschoute\b` | 1 | 0 | 1 | 0 |
| `\bchilds\b` | 9 | 1 | 6 | 0 |
| `\bgorshkov\b` | 9 | 2 | 5 | 0 |
| `\bhqrt\b` | 0 | 0 | 0 | 0 |
| `\brouting\b` | 61 | 8 | 44 | 2 |
| `hamiltonian (?:qubit \|quantum )?routing` | 1 | 1 | 0 | 0 |
| `(?:quantum\|qubit) routing` | 6 | 2 | 3 | 0 |
| `routing (?:time\|number)` | 1 | 0 | 1 | 0 |
| `^(?=.*\brouting\b)(?=.*diam(?:eter\|\())` | 3 | 0 | 1 | 0 |
| `^(?=.*hamiltonian)(?=.*permut)(?=.*\brouting\b)` | 3 | 1 | 0 | 0 |
| `^(?=.*qubit)(?=.*diameter)(?=.*permut)` | 1 | 0 | 0 | 0 |
| `\brouting via matchings\b` | 0 | 0 | 0 | 0 |
| `(?:sub.?diameter\|beat the diameter\|faster than (?:the )?(?:graph )?diameter)` | 0 | 0 | 0 | 0 |

In the table source a backslash before a vertical bar is Markdown escaping. In Python the bar is a regex alternation. The DOI identifies PC-90612 / issue 4738. The arXiv ID identifies PC-90546 / issue 3821. The title retrieves both. The routing-plus-diameter pattern hits PC-141, PC-4503, PC-91035 and solution 2682, concerning Yang–Mills theory, passive quantum memories or drainage trees. The qubit-plus-diameter-plus-permutation hit is PC-861, about mixed-state conversion by local operations and classical communication.

## GitHub issues, all states

The target was [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues). The unfiltered repository listing returned HTTP 403 with zero core requests remaining. The issue search API succeeded. I used the following request for each of the four linked searches, URL-encoding the entire value of `q`.

```text
GET https://api.github.com/search/issues?state=all&per_page=100&q=<encoded query>
repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments <terms>
```

No state qualifier was added to `q`, so both open and closed records were eligible. GitHub reported `incomplete_results=false` for each response. The [DOI](https://api.github.com/search/issues?state=all&per_page=100&q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20in%3Atitle%2Cbody%2Ccomments%20%2210.1103%2FPRXQuantum.4.010313%22) and [arXiv](https://api.github.com/search/issues?state=all&per_page=100&q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20in%3Atitle%2Cbody%2Ccomments%20%222206.01766%22) queries each returned 3821. The [Bapat](https://api.github.com/search/issues?state=all&per_page=100&q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20in%3Atitle%2Cbody%2Ccomments%20%22Bapat%22) query returned 3821 and 4738. The [Hamiltonian routing](https://api.github.com/search/issues?state=all&per_page=100&q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20in%3Atitle%2Cbody%2Ccomments%20%22Hamiltonian%20routing%22) query returned 4738, 5235 and 5897.

For an independent check of state coverage I ran the same query prefix with each suffix below using GitHub issue search separately with `state=open` and `state=closed`, limit 100 per call. Cells give counts followed by issue numbers. No result set reached the cap.

| Exact query suffix | Open | Closed |
| --- | --- | --- |
| `"10.1103/PRXQuantum.4.010313"` | 0 | 1 (3821) |
| `"2206.01766"` | 0 | 1 (3821) |
| `"Bapat"` | 0 | 2 (3821, 4738) |
| `"Schoute"` | 0 | 2 (3821, 4738) |
| `"Childs"` | 1 (10749) | 14 (1456, 2309, 2318, 2333, 2345, 2432, 3745, 3792, 3821, 4311, 4738, 4901, 5230, 8345) |
| `"Gorshkov"` | 0 | 13 (1998, 2654, 2756, 2838, 3778, 3821, 3861, 4072, 4329, 4738, 6307, 7170, 7678) |
| `"Hamiltonian routing"` | 0 | 3 (4738, 5235, 5897) |
| `"qubit routing"` | 1 (10816) | 10 (1035, 1532, 3035, 3821, 4360, 4738, 5235, 5897, 6943, 7818) |
| `"quantum routing"` | 1 (10736) | 14 (1003, 1035, 1795, 2113, 3035, 3089, 3821, 3840, 4738, 4897, 6908, 7134, 7818, 10333) |
| `"routing time"` | 2 (9482, 10816) | 7 (1029, 4738, 5235, 5402, 5733, 5897, 6943) |
| `"routing" "diameter"` | 0 | 4 (1909, 2682, 4103, 9765) |
| `"hqrt"` | 0 | 0 |
| `"subdiameter"` | 0 | 0 |
| `"PRXQuantum.4.010313"` | 0 | 1 (3821) |
| `"2509.25345"` | 0 | 1 (4072) |

Additional all-state searches with the same prefix gave `"Advantages and Limitations of Quantum Routing"` (3821, 4738), `"Gorshkov" "routing"` (3821, 4738), `"Childs" "routing"` (3821, 4738), `"permutation" "diameter" "qubit"` (2830, 4103), `"routing" "Lieb-Robinson"` (2682), and `"graph diameter" "qubits"` (zero). The search index missed the DOI link in 4738, which is present in the issue body. Title, author and topic searches plus the catalog caught that record.

## Closest matches

- [PC-90612 / issue 4738](https://github.com/OpenRSI-Foundation/physics-commons/issues/4738) asks for time sublinear in the **leaf count** on a star. Its diameter is always two. [5235](https://github.com/OpenRSI-Foundation/physics-commons/issues/5235) gives a square-root lower bound there. [5897](https://github.com/OpenRSI-Foundation/physics-commons/issues/5897) allows operator-norm error in its fast routing construction. The present question concerns a vanishing ratio to growing diameter with zero error.
- [PC-6178](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6178), [6943](https://github.com/OpenRSI-Foundation/physics-commons/issues/6943) and [10816](https://github.com/OpenRSI-Foundation/physics-commons/issues/10816) concern a prescribed leaf exchange on a star, a lower bound with error tolerance, and a citation challenge.
- [PC-90546 / issue 3821](https://github.com/OpenRSI-Foundation/physics-commons/issues/3821) compares CNOT counts for exposing parities on square grids with freedom to choose the final permutation. Its solutions 4709, 4921 and 5381 study that count ratio. The proposed problem requires each prescribed permutation in continuous time.
- [PC-4230 / 998](https://github.com/OpenRSI-Foundation/physics-commons/issues/998) treats simulation of general circuits with initialized ancillas. [PC-4229 / 2774](https://github.com/OpenRSI-Foundation/physics-commons/issues/2774) treats distributions of unitaries. [PC-3082 / 374](https://github.com/OpenRSI-Foundation/physics-commons/issues/374) concerns preparing specific states. None establishes a fast exact all-input permutation family.
- PC-286, PC-2109, PC-2110 and PC-11620 concern distributed function-dependent routing. PC-8324 concerns scrambling. Neither task requires arbitrary exact register rearrangement subject to the stated per-edge control budget.

The technical exclusion list was checked against the proposal. The target is Hamiltonian control of a register on a graph. It is distinct from all three excluded measurement, tomography and two-qubit Lindblad problems.

## Issue form

The repository's current published-question form is [submit-problem.yml](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml), blob `a53bbbec0db3f14e4cda497fbd47214b9852b8d1`. The draft follows the twelve requested headings and leaves personal attestations and consent choices for the proposer. This audit is a dated search of indexed material. It cannot exclude future submissions or unindexed edits.
