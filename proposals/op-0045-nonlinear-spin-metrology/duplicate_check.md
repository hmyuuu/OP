# Duplicate and open-status checks

**Result on 28 December 2026 (Taipei).** No matching question found in either live catalog or among the open and closed GitHub issues returned by the searches below. No proof or disproof of a common cutoff appeared in the citation and follow-up checks. These are dated searches with finite coverage.

A match would compare the unrestricted versus fully separable maximum quantum Fisher information for ordinary powers $J_z^k$ and $J_z^{k+2}$ over a range of $N$. A change of spin axis, overall normalization, or taking the reciprocal ratio would describe the same problem.

## Live Physics Commons catalogs

Both JSON files were fetched directly from the [Physics Commons site](https://openrsi.foundation/openrsi-physics/commons/) following the [live guide](https://openrsi.foundation/openrsi-physics/join.txt). The hashes identify the downloaded bytes.

| File | Scope | SHA-256 |
|---|---|---|
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 61,203,107 bytes, generated 2026-12-24T09:56:37Z, 11,264 problems | `a85b4b1c86f33fc1f7475d651f135d3507de260e41d381eb5fb96b80d3672a12` |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 28,346,424 bytes, activity updated 2026-12-27, 1,190 problems, 6,225 solutions, 6 reviews, 2 revisions | `a6d87067cbe2cbb112f2122caf13ec168a3f4da64622595f517c9aca2020b16f` |

Each complete record, including source and checker fields, was serialized with `json.dumps(record, ensure_ascii=False)`. The same Python normalization was used for each query and record. It applies `casefold()`, Unicode NFKD, removal of combining marks and whitespace collapse. The literal search pattern was `r'(?<![a-z0-9])' + re.escape(fold(term)) + r'(?![a-z0-9])'`. All other top-level sections were scanned too. The final row requires both `\bqfi\b|metrolog|fisher information` and `non.?linear|separab|collective (?:spin|angular)|smerzi|imai|pezz[eè]|spin power|spin squeezing` in one normalized record.

The first 30 queries cover the source of the conjecture and subject terms. The last nine literal queries cover the earlier asymptotic benchmark. A zero means no hits. Problem numbers are PC numbers. The last column gives solution issue numbers. No reviews or revisions matched. Only the field taxonomy and subfield rules matched the combined scan outside these record groups.

| Query | Founding problems | Contribution problems | Contribution solutions |
|---|---|---|---|
| `10.1103/PhysRevA.111.L020402` | 0 | 0 | 0 |
| `PhysRevA.111.L020402` | 0 | 0 | 0 |
| `2405.15703` | 0 | 0 | 0 |
| `Imai` | 279 | 0 | 1074 |
| `Smerzi` | 391 | 0 | 4383 |
| `Pezzè` | 0 | 0 | 0 |
| `Pezze` | 0 | 0 | 0 |
| `Metrological usefulness of entanglement and nonlinear Hamiltonians` | 0 | 0 | 0 |
| `nonlinear metrology` | 0 | 0 | 0 |
| `nonlinear quantum metrology` | 0 | 0 | 0 |
| `separability bound` | 6807, 10052 | 0 | 2946 |
| `collective spin` | 3842, 5980, 7678, 8228, 10695, 11729, 11736, 13947, 14036, 14073, 14331, 15676, 15817, 90599 | 90599 | 507 |
| `quantum Fisher information` | 287, 377, 384, 1086, 1552, 2577, 2920, 2921, 3627, 5964, 5965, 5966, 6167, 6212, 6348, 6809, 6810, 6934, 6935, 7824, 8213, 90063, 90531, 90916 | 90063, 90531, 90916 | 74, 110, 346, 5512, 6635, 6914, 7144 |
| `nonlinear Hamiltonians` | 0 | 0 | 0 |
| `Poisson-binomial` | 90045 | 0 | 5414 |
| `symmetric product states` | 0 | 0 | 0 |
| `power of collective spin` | 0 | 0 | 0 |
| `spin coherent states` | 12899 | 0 | 0 |
| `nonlinear interferometry` | 0 | 0 | 0 |
| `metrological usefulness` | 0 | 0 | 0 |
| `nonlinear Hamiltonian` | 0 | 0 | 0 |
| `spin powers` | 0 | 0 | 0 |
| `collective angular momentum` | 0 | 0 | 0 |
| `metrological gain` | 0 | 0 | 0 |
| `entanglement advantage` | 2261, 8890 | 0 | 5199 |
| `quantum metrology` | 517, 1086, 1422, 2921, 2923, 3995, 4910, 5430, 5961, 5962, 5963, 5964, 5966, 6213, 6214, 6218, 6807, 6809, 6810, 6934, 7824, 7826, 8890, 11833, 90012, 90477, 90479, 90531, 91081 | 90012, 90477, 90479, 90531, 91081 | 7076 |
| `Imai Smerzi` | 0 | 0 | 0 |
| `Poisson binomial` | 0 | 0 | 0 |
| `J_z^k` | 0 | 0 | 0 |
| `QFI` | 287, 377, 384, 1086, 1552, 5964, 5965, 5966, 6934, 6935, 8213, 8890, 90063, 90599, 90633, 90916 | 90916 | 361, 994, 1084, 2925, 4188, 4215, 4837, 5154, 5199, 5308, 7086, 7124, 8861, 8879, 10220 |
| `10.1103/PhysRevA.77.012317` | 0 | 0 | 0 |
| `0710.0285` | 0 | 0 | 0 |
| `Quantum-limited metrology with product states` | 0 | 0 | 0 |
| `Boixo` | 0 | 0 | 0 |
| `Flammia` | 90002, 90950 | 90002, 90950 | 0 |
| `Animesh Datta` | 0 | 0 | 0 |
| `Anil Shaji` | 0 | 0 | 0 |
| `Emilio Bagan` | 0 | 0 | 0 |
| `Carlton M. Caves` | 0 | 0 | 0 |
| `combined` | 1425, 1429, 1552, 1563, 1642, 2573, 3402, 3407, 3842, 4086, 5961, 5963, 5966, 5980, 6807, 7010, 7824, 10221, 10384, 11596, 90169, 90531, 90599, 90633, 90697, 90786 | 90531 | 361, 5154, 5186, 5308 |

After merging repeated PC numbers, the queries returned 82 distinct problems and 29 contributions reporting solutions. All 10 matching contribution problem numbers also occur in the founding file. The Imai hit in PC-279 and solution #1074 concerns Bell correlation facets. The Smerzi hit in PC-391 and solution #4383 concerns the Born rule. PC-5963 uses spin squeezing to prepare electron probes. PC-90599 asks about thermal separability of an interacting chain. PC-8890 concerns finite-dose optical Bayes risk, PC-90633 bosonic phase diffusion and PC-90531 collective measurement bounds.

## GitHub issues, both states

The [repository](https://github.com/OpenRSI-Foundation/physics-commons/issues) was queried through GitHub issue search. For every term below the exact query was `repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments "<term>"`, with `topn=100` and no state restriction. GitHub issue search includes both open and closed records in this mode, equivalent in scope to `state=all`. For the 30 primary queries I also ran each search with `state=open` and `state=closed` separately. Every union agreed with the unrestricted result. The largest unrestricted result had 27 records. A separate anonymous REST listing request to `GET /repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=1` hit a rate limit (HTTP 403). The successful searches supply the counts and IDs.

There were 126 distinct issue numbers across the 39 queries, 26 open and 100 closed. A zero means no hits. GitHub can return matches on component words of a quoted phrase. The table retains those results.

| Quoted term | Open issue numbers | Closed issue numbers |
|---|---|---|
| `10.1103/PhysRevA.111.L020402` | 0 | 0 |
| `PhysRevA.111.L020402` | 0 | 0 |
| `2405.15703` | 0 | 0 |
| `Imai` | 0 | 187, 1217, 9682 |
| `Smerzi` | 0 | 1938, 3213 |
| `Pezzè` | 0 | 3213 |
| `Pezze` | 0 | 3213 |
| `Metrological usefulness of entanglement and nonlinear Hamiltonians` | 0 | 0 |
| `nonlinear metrology` | 0 | 0 |
| `nonlinear quantum metrology` | 0 | 0 |
| `separability bound` | 8815, 9629 | 1908, 5299 |
| `collective spin` | 9169, 9286, 9756, 10757 | 507, 3109, 4189, 4198, 4312, 4831, 5954, 6878, 7144, 8090, 8651 |
| `quantum Fisher information` | 118, 120, 10766, 10785, 10817, 10882, 10890, 10912, 10928 | 31, 74, 93, 110, 346, 361, 1004, 2925, 3778, 4188, 4215, 6627, 6914, 7124, 7906, 8048, 8861, 8879 |
| `nonlinear Hamiltonians` | 0 | 3054 |
| `Poisson-binomial` | 0 | 3492, 4174, 4303, 6267, 7204 |
| `symmetric product states` | 0 | 3013, 5023, 5795, 6929 |
| `power of collective spin` | 0 | 0 |
| `spin coherent states` | 9169 | 497 |
| `nonlinear interferometry` | 0 | 0 |
| `metrological usefulness` | 0 | 0 |
| `nonlinear Hamiltonian` | 9845, 10788 | 33, 178, 260, 523, 873, 3028, 3054, 3069, 5710, 5820, 6045 |
| `spin powers` | 0 | 357, 993, 1024, 2298, 3187, 3689, 3957, 5098, 6585 |
| `collective angular momentum` | 0 | 0 |
| `metrological gain` | 0 | 0 |
| `entanglement advantage` | 10721 | 1999, 2690, 4058, 4215, 5199, 6623, 6662, 8052 |
| `quantum metrology` | 9374, 9732, 10785, 10787, 10817, 10836, 10880, 10882, 10890, 10912, 10927, 10928 | 361, 422, 2925, 3033, 3565, 3615, 3778, 4215, 4455, 5033, 7738, 7906, 8861 |
| `Imai Smerzi` | 0 | 0 |
| `Poisson binomial` | 0 | 3492, 4174, 4303, 6267, 7204 |
| `J_z^k` | 0 | 3513, 5131, 5422, 5776 |
| `QFI` | 118, 120, 10169, 10817, 10880, 10890 | 31, 74, 93, 110, 343, 361, 483, 994, 1775, 1802, 1832, 4188, 4837, 5308, 7086, 7906, 8048, 8861, 8879 |
| `10.1103/PhysRevA.77.012317` | 0 | 0 |
| `0710.0285` | 0 | 0 |
| `Quantum-limited metrology with product states` | 0 | 0 |
| `Boixo` | 0 | 73 |
| `Flammia` | 9161 | 246, 2885, 3562, 8070, 8419, 10114 |
| `Animesh Datta` | 0 | 0 |
| `Anil Shaji` | 0 | 0 |
| `Emilio Bagan` | 0 | 0 |
| `Carlton M. Caves` | 0 | 0 |

### Closest hits and exclusions

- [#187](https://github.com/OpenRSI-Foundation/physics-commons/issues/187) and [#1217](https://github.com/OpenRSI-Foundation/physics-commons/issues/1217) cite Avis, Imai and Ito for Bell facets. [#9682](https://github.com/OpenRSI-Foundation/physics-commons/issues/9682) concerns kilonova heating. The Smerzi and Pezzè matches are [#1938](https://github.com/OpenRSI-Foundation/physics-commons/issues/1938) on finite clocks and [#3213](https://github.com/OpenRSI-Foundation/physics-commons/issues/3213) on quantum droplets.
- [#9732](https://github.com/OpenRSI-Foundation/physics-commons/issues/9732) varies Ising couplings to optimize spin squeezing. [#9169](https://github.com/OpenRSI-Foundation/physics-commons/issues/9169) optimizes the singlet probability for balanced products. [#9374](https://github.com/OpenRSI-Foundation/physics-commons/issues/9374) asks about temporal modes in a Dicke burst. Their objective functions differ from the QFI ratio.
- The seven excluded subjects were all identifiable among the search results. They cover the [four-parameter qutrit](https://github.com/OpenRSI-Foundation/physics-commons/issues/10787), [PPT probes](https://github.com/OpenRSI-Foundation/physics-commons/issues/10817), [Bayesian qubit rotation](https://github.com/OpenRSI-Foundation/physics-commons/issues/10836), [mixed Gaussian displacement](https://github.com/OpenRSI-Foundation/physics-commons/issues/10882), [phase and loss](https://github.com/OpenRSI-Foundation/physics-commons/issues/10890), [bit-flip noise with one ancilla](https://github.com/OpenRSI-Foundation/physics-commons/issues/10912) and [thermometer degeneracy](https://github.com/OpenRSI-Foundation/physics-commons/issues/10928).

## Citation and follow-up search, 2024–2026

The source first appeared in 2024. Both DOI lookups in OpenAlex identified [W4407319182](https://openalex.org/W4407319182). The [OpenAlex citing-works query](https://api.openalex.org/works?filter=cites:W4407319182) returned 12 records. The [Semantic Scholar citation query](https://api.semanticscholar.org/graph/v1/paper/DOI:10.1103/PhysRevA.111.L020402?fields=title,citations.title,citations.year,citations.externalIds) returned 11. Matching arXiv IDs and journal versions gave 8 overlaps and 15 distinct citing works. The results contained 2025 and 2026 records. Searches by the paper title and preprint identifier also covered 2024. The 2024 conference slides describe the source project.

I screened the citing records by title and available abstracts, then checked the following relevant passages in the PDFs.

| Citing work | What it establishes or uses |
|---|---|
| [Universal Theoretical Framework for Quantum Many-body Metrology](https://arxiv.org/pdf/2612.01163#page=10), pp. 9–11, Eq. (40) and Ref. [43] | Applies an existing cubic benchmark to dynamic sensing with an additional Hamiltonian. It does not prove a comparison at arbitrary powers. |
| [Dicke superposition probes](https://doi.org/10.1103/yk29-vcb8), [author PDF, p. 9 near Eq. (35)](https://arxiv.org/pdf/2601.23043#page=9) | Uses scaling estimates and compares particular one- and two-body encodings with noise. |
| [Many-body k-local ground states](https://arxiv.org/pdf/2512.02976#page=5), p. 5 before Conclusions, Ref. [44] | Focuses on constraints on ground-state preparation and explicitly sets aside nonlinear advantage. |
| [Noise constraints on nonlinear metrology](https://doi.org/10.1103/pwzb-xbzf), [author PDF, pp. 1 and 6](https://arxiv.org/pdf/2504.03638#page=1), Ref. [31] | Investigates noisy sensitivity scaling. The proposed comparison is a noiseless ratio of separate input optima. |

The remaining 11 records concerned [entanglement monotones](https://doi.org/10.1103/54mc-2yl3), [Krylov shadow tomography](https://doi.org/10.1103/PhysRevLett.134.110802), [multiparameter geometry](https://doi.org/10.1103/3bwh-dhmv), [thermal sensing](https://doi.org/10.1103/8sv7-vxz5), [experimental QFI estimation](https://doi.org/10.1126/sciadv.aef4342), [quantum batteries](https://arxiv.org/abs/2503.02667), [Hamiltonian learning](https://arxiv.org/abs/2507.21374), [classification under one-axis twisting](https://doi.org/10.7498/aps.74.20250715), [subsystem QFI](https://doi.org/10.1103/kxxy-llb2), [multiparameter Schmidt rank](https://arxiv.org/abs/2612.13379) and [finite-shot estimation](https://arxiv.org/abs/2606.25920). Their stated results do not decide the proposed ordering.

Additional web searches included these literal queries.

- `"hierarchical order" "metrological usefulness" Imai 2026 "nonlinear" k+2 separability conjecture`
- `"nonlinear Hamiltonians" "metrological usefulness" conjecture hierarchy k+2 2025 2026 Imai Smerzi Pezzè collective angular momentum proof`
- `"L020402" "separability bound" quantum Fisher Imai 2026 proof hierarchy conjecture collective spin`
- `"separability bound" "Imai" powers collective spin 2026 nonlinear Hamiltonians symmetric qubits optimal QFI site:arxiv.org`
- `"variance" "Poisson binomial" "convex order" nonidentical product Bernoulli higher moments powers sum signs symmetric binomial maximum variance distribution`

The older fixed-power asymptotic result and its limitation are derived in `sources.md`. Indexing delays, different terminology and unpublished work could escape these checks.

## Redacted activity log

This is a summary of the AI-assisted work and its public inputs, with private paths omitted.

1. Read the problem brief and [Physics Commons guide](https://openrsi.foundation/openrsi-physics/join.txt). GitHub file lookup returned 404 for `new-problem.yml`. The live [submit-problem.yml](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) contains the requested headings.
2. Used journal, Crossref and author records to identify the paper and its canonical DOI. Read the author PDFs and checked the equations and conjecture cited in `sources.md`.
3. Downloaded the two catalogs by HTTPS GET and ran the Python scans above. Queried GitHub search in both states, examined titles and relevant issue bodies, and screened the two citation lists. No matching problem or resolution was found.
4. Derived the reduction retaining deterministic qubits. A preliminary trial probability of $9/10$ did not certify the seven-qubit crossover. The exact witness $7/8$ did. The final Python run certified 640 inequalities. The separate negative control returned exit code 1 as expected.
5. Prepared a local draft and supporting files. No public submission, public materials link or consent on the proposer's behalf was made.
