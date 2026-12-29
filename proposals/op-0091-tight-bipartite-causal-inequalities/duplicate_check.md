# Duplicate check — OP-0091

Date: 2026-12-29. Question screened: *does some process matrix violate every tight bipartite causal inequality?*

**Result: no duplicate found.**

## 1. Physics Commons catalog

- File: `https://openrsi.foundation/openrsi-physics/data/commons_founding.json`, generated 2026-12-24, 65,409,041 bytes, parsed in full.
- Problems scanned: 11,426, over every field of each record.
- `data/commons.json` was also scanned. It had 0 hits.
- Patterns: process matri\*, causal inequalit\*, causal game, indefinite causal, causal order, guess your neighbour, GYNI, 2403.02749, 1508.01704.
- Second pattern: "causal polytope", "tight causal", or "facet"/"tight" near "causal inequality". It had **0 hits**.

Closest records:

| Record | Subject | Why it is different |
|---|---|---|
| PC-275 | Can quantum correlations violate every proper bipartite **Bell** facet? | Local polytope, no signalling, shared entanglement. Here: causal polytope, two-way signalling, process matrices |
| PC-5561 | Unviolated multipartite Bell facets and local orthogonality | Bell facets, several parties |
| PC-13369 | Are bipartite process correlations contained in boxworld? | Compares two theories. Does not ask which facets are violated |
| PC-393 | Physical realization of processes that violate causal inequalities | Experimental realization |
| PC-3409 | Certifying causal nonseparability with trusted inputs | Properties of processes, not of facets |
| PC-90314 | Purification of extensibly causal processes | Structure of processes |
| PC-13367, 14018, 14019, 14020, 10979–10982 | Realization, laboratory tests and structure of cyclic processes | Do not ask about facets |

## 2. GitHub issues, `OpenRSI-Foundation/physics-commons`

The repository had about 13,580 issues, open and closed.

**Full-text search on GitHub** (titles and bodies, all issues, `incomplete_results=false`):

| Query | Hits | Relevant duplicate |
|---|---:|---|
| "process matrix" | 14 | none |
| "process matrices" | 4 | none |
| "causal inequality" | 9 | none |
| "causal inequalities" | 2 | none |
| "indefinite causal order" | 8 | none |
| "guess your neighbour" | 1 | none |
| GYNI | 6 | none |
| LGYNI | 0 | – |
| "causal polytope" | 0 | – |
| "tight causal" | 0 | – |
| "causal inequality" facet | 0 | – |
| "OCB inequality" | 0 | – |
| "Tsirelson bounds" causal | 0 | – |
| "2403.02749" | 0 | – |
| "1508.01704" | 0 | – |
| "1608.01528" | 1 | none (#1400) |

**Local scan.** I also downloaded and scanned 6,380 full issue bodies, including the newest 2,000. It gave 11 hits and no duplicate.

**Limit.** The local scan did not cover every issue, because the connection was slow. Issues outside it are covered by the GitHub search only.

Closest issues read:

- **#9192** (PC-13369): a GYNI bound for *boxworld* with bounded alphabets, not for process matrices.
- **#4050** (PC-275): violation of families of Bell facets.
- **#3195** (PC-5561): a five-party Bell facet.

## 3. Our own earlier proposals

I compared the topic with every entry of the do-not-repeat list in the brief. None of them concerns causal order, process matrices or causal inequalities.

I found and dropped one near-repeat during this work. Five-setting qubit incompatibility is a sibling of OP-0035, and a preprint has solved it.

## 4. Literature

I searched the web for a theorem or counterexample on tight causal inequalities and quantum violation. I also searched the text of the 2026 review arXiv:2606.19438 and the 2026 preprint arXiv:2609.31863. I found no answer to the question.
