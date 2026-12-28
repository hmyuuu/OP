# Duplicate check (29 December 2026, local time)

Result: **no duplicate found.**

## Data searched

| Source | Size | Snapshot |
|---|---|---|
| `data/commons_founding.json` | 11,347 problems, 11,520 records read | generated 24 December, downloaded 28 December, 17:20 UTC |
| `data/commons_contributions.json` | 1,273 problems and 6,766 solutions | downloaded 28 December, 17:20 UTC |
| `data/commons.json` | 85 problems | downloaded 28 December, 17:20 UTC |
| GitHub issues, open and closed | newest 1,000 titles (up to 12177); live search for the older ones | 28 December, 17:18 to 17:40 UTC |
| `hmyuuu/OP`, folders `proposals`, `research`, `problems` | local clone | text search |

The catalog files were searched offline with regular expressions. The issues were searched with the live GitHub search. Issue bodies were not downloaded in bulk. The GitHub search does not treat symbols as exact text.

## Queries

| Query | Catalog problems | Issues |
|---|---|---|
| DOI or arXiv number of [1], [2], [3] | 0 | 0 (arXiv number of [1]) |
| "unitary 2-design" | 5 | 8, circuits or op-0065 |
| "unitary design" | 19 | 14, see below |
| "Clifford bound" | 1, unrelated | 37, search on single words, none on designs |
| "evenly distributed unitaries", "unitary code", "channel twirl" | 0 | not searched |
| "2-design" with "qutrit" | 0 | 3, state designs or Werner–Holevo channels |
| "smallest", "minimal" or "fewest" near "design" | 8 | 5 for "minimum size design", unrelated |
| "mutually unbiased" near "unitary" or "operator" | 3 | 4, unrelated |
| "randomized benchmarking" | 1 | 1, cross-entropy test |
| "process tomography" with "qutrit" | 0 | 0 |
| "twirling qutrit gates" | 0 | 0 |
| "frame potential" | 3 | 12, state designs and $p$-frame energy |
| "equiangular" with "unitary" | none about gates | 3, SIC measurements and teleportation |

## Nearest neighbours

| Item | Why it is different |
|---|---|
| **Issue 12150 = op-0065**, qubit 3-design with fewer than 24 gates | Closest in form. It is dimension 2 and strength 3. Those designs are point sets on $S^3$. Here the dimension is 3 and the strength is 2. The gap is 65 to 72 and comes from another published conjecture. Issue 12150 lists the qubit 2-design as solved and does not treat qutrits |
| PC-11808, PC-10476, PC-90413 | 2-designs of **states**, built from bases |
| Issue 11306 = op-0051, issue 11978 = op-0059 | Weighted designs of states for optimal estimation |
| PC-3844, PC-2100, PC-9180, PC-4501, PC-12872, PC-12873, PC-90062 | Depth or gate count of random circuits that become designs. No question on the size of an exact set |
| PC-9809, PC-4229 | Non-Clifford cost or time to generate approximate designs |
| op-0062, six-qubit decoupling | Pulse schedules |
| op-0048, transpose of a qutrit gate | Number of calls to an unknown gate |

No topic on the exclusion list of the brief asks for the smallest qutrit 2-design.

## Literature status

| Search | Outcome |
|---|---|
| Proof or disproof of Conjecture 4 of Gross et al. | None found |
| Papers that cite Gross et al. (445 records from Semantic Scholar, titles filtered by keyword) | No title about the minimum size of a 2-design |
| Papers that cite Scott 2008 (154 records, titles since 2009) | Same result |
| Tight unitary 2-designs, 65 equiangular gates | No existence or nonexistence proof found |
| Weighted or minimal designs in dimension 3, 2025 and 2026 | arXiv:2603.02659 constructs qudit designs and quotes only the general bounds |
| Maggi et al., *Phys. Scr.* 101, 305201 (2026) | States the conjecture as a known bound and cites Roy and Scott. The arXiv version of that paper proves only 65. See `sources.md`, Section 1 |
| Zenodo, web search only | No relevant record found |

I also read the titles of 171 papers that cite Roy and Scott (OpenAlex, filtered by keyword). No title is about the minimum size of a 2-design in dimension 3.

## Candidates rejected first

| Candidate | Reason |
|---|---|
| Fewest Pauli settings for overlapping tomography | Duplicate of issue 3721 = PC-90528 |
| Smallest qubit 2-design | Solved: 12 gates |

## Limits

This is a dated negative result. A paper that uses other words can be missed. The printed version of Roy and Scott (2009) could not be opened: the publisher page returned an error. If it proves $d^4-d^2$, the question is solved. This is unlikely because of the 11-gate weighted qubit design, but it should be checked before posting. Repeat the issue search immediately before posting.
