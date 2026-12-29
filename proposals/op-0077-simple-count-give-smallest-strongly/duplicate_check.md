# Duplicate check

Date: 29 December 2026. Repository: `OpenRSI-Foundation/physics-commons`. All access was read-only. Nothing was posted.

**Result: no duplicate found** in the catalog, in open issues or in closed issues.

## 1. Data screened

| Source | Coverage |
|---|---|
| Catalog `problems/index.json` | 11,272 entries. Repository commit `05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc`, index generated 2026-12-27 |
| GitHub issues, open and closed | 12,609 issues up to number 12811, with title and full body. GitHub search reported 12,517 at the start; 92 newer issues were added in a second download |
| Proposal titles | 1,474 issues with "New problem" or "Newly posed" in the title |
| Own earlier topics | the list OP-0008 to OP-0076 in `BRIEF.md` |

Method: case-insensitive regular expressions on every catalog field and on title plus body of every issue. The 92 newer issues were screened with one combined expression: the topic terms plus the arXiv numbers of sources 1–6. It gave one hit, #12772 (turbulence), which is unrelated. The counts below refer to the catalog and all 12,609 issues.

## 2. Searches by identifier

| Pattern | Catalog | Issues |
|---|---|---|
| `2003.07085` or `042228` (Yuan, Tian, Sun) | 0 | 0 |
| `2205.10813` or `052209` (Zhou, Gao, Yan) | 0 | 0 |
| `2202.09034` or `2023-09-07-1101` (Li, Wang) | 0 | 0 |
| `2101.00735` or `2022-01-05-619` (Shi et al.) | 0 | 0 |
| `2405.15298` or `109.052422` (Zhen, Li, Zuo) | 0 | 0 |
| `1808.00318` or `122.040403` (Halder et al.) | 0 | 0 |
| `2608.12785` (Shi et al. 2026) | 0 | 0 |
| `2106.08699` (Che et al.) | 0 | 0 |
| `2011.00924` or `128673` (Che et al.) | 0 | 3, see note |
| `2201.00085` or `ac3bea` (Shi et al.) | 0 | 0 |
| `2307.08330` or `012418` (Cao et al.) | 1 | 2, see note |
| `2408.02894` (Li et al.) | 0 | 0 |

Note. The five loose hits are false positives. In #2752, #2823 and #2932 the digits `128673` are part of a commit hash. The hits for `012418` are the catalog number PC-12418 (quantum steering), with issues #2996 and #3001.

## 3. Searches by topic and author

| Pattern | Catalog | Issues | Nearest hits |
|---|---|---|---|
| strong / strongly / strongest nonlocal | 0 | 1 | #12772, energy transfer in turbulence |
| nonlocality without entanglement | 0 | 0 | |
| orthogonal product state / set / basis | 0 | 1 | #2054, a review on convex projection |
| unextendible | 1 | 13 | PC-13088 (Bell facets); unbiased-basis issues |
| product basis / bases | 3 | 56 | PC-10473, PC-12182, PC-13088 |
| locally irreducible / locally stable | 0 | 15 | knots, cracks, channels |
| locally indistinguishable, local indistinguishability | 1 | 13 | PC-2704 (topological order) |
| orthogonality-preserving | 0 | 0 | |
| trivial measurement | 0 | 1 | #12159, a different subject |
| state discrimination / LOCC discrimination | 2 | 15 | PC-6808, PC-90339, #2889, #3088 |
| data hiding | 0 | 0 | |
| joint measurement | 7 | 46 | elegant joint measurement, copy tests |
| Halder | 0 | 7 | other physics, or a passing citation |
| Yuan / Tian / Sun (full names) | 0 | 0 | |
| Zhou / Yan / Gao (full names) | 0 | 1 | #12694, quark stars; the pattern matched "complementing Gao" |
| Fei Shi / Mao-Sheng Li / Yan-Ling Wang | 0 | 0 | |

GitHub's own issue search was also run for the DOIs, the arXiv numbers and the main phrases. All DOIs and arXiv numbers gave 0 results. `orthogonality-preserving measurement` gave 0. `"nonlocality without entanglement"` gave 2: #7568 and #3287. Both are solutions about entangled mixed states.

## 4. Nearest items, and why they differ

| Item | Subject | Difference |
|---|---|---|
| PC-90339, #3088, #2889, PC-90312 | Discrimination of three maximally entangled states by LOCC with few messages | Two parties, entangled states, message count. Here: three parties, product states, set size |
| PC-13088 | Qubit unextendible product bases and Bell inequalities | Qubits and Bell facets. Here: $d\ge3$, joint measurements. Unextendibility is not required |
| PC-10473 | Grouping the local states of a bipartite product basis | Complete bases of two parties, no measurement condition |
| PC-12182 | Product bases with flat amplitudes for AME states | Different object |
| PC-11110, PC-90145 | Implementing joint measurements with shared entanglement | Resource cost of one measurement, not a smallest set |
| #12580 (OP-0075) | Local measurements that reach the quantum Fisher information of two qutrits | Estimation of a parameter. No orthogonal set, no size question |
| #12087 (OP-0061) | Verification of W states by local measurements | Verification efficiency |

No topic in `BRIEF.md` treats orthogonality-preserving measurements or nonlocal sets of product states.

## 5. Candidate dropped during this check

The first idea was: "Do three orthonormal bases identify every pure state in dimension four?" (posed in Eur. Phys. J. D, doi:10.1140/epjd/e2015-60230-5). It was dropped. A web search returned the preprint arXiv:2607.27719, which claims that four bases are needed.
