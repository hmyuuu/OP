# Research and verification record

**19 December 2026 UTC.** One proposal prepared locally. No posting, pushing, or changes to Commons. This record omits account details, local paths, downloaded third-party material and raw issue bodies.

## Candidate selection

- The Hesse and flagged Hesse optimization questions were already represented by PC-090047 and PC-090053 in the community cache.
- A path-graph incompatibility question had a later solution. McNulty’s [arXiv:2511.15954v1](https://arxiv.org/pdf/2511.15954v1#page=9), 20 November 2025, Conjecture 1 on p. 9, is addressed explicitly by McNulty, Facchi and Pascazio in [arXiv:2611.06592v1](https://arxiv.org/pdf/2611.06592v1#page=18), 4 November 2026, Proposition 7, Eq. (69) on p. 18 and Appendix H.1, pp. 30–31.
- Selected the structural question in [Designolle and Farkas, §VI](https://arxiv.org/pdf/2609.20728v1#page=8). Its algebraic version reduces exactly to four settings by heredity. See [sources.md](sources.md) for the source map and the distinction from the spectral and incompatibility optimization questions.

## Commons overlap check

Scanned full JSON records, including source and result fields, with case-insensitive searches for the paper identifier, surnames, title fragments, variants of fourfold unbiasedness, the abbreviations for algebraic and spectral unbiased measurements, Hadamard–Clifford, quaternionic Hadamard, mutually unbiased bases and measurement incompatibility. Reviewed related titles, problem statements, and the context of citation hits.

| Input | Coverage | Result |
| --- | ---: | --- |
| Local `commons_contributions.json` | 411 problems, 1,706 solutions | No ID or matching fourfold problem. Related PC-090148 and PC-090252 ask about Schmidt spectra and approximate pairwise bases. |
| [Live Founding catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) generated 17 December, 20:44:03 UTC | 5,543 problem records | One source ID hit in PC-012419, a background citation. The feed also contains community entries, so the counts overlap. |
| GitHub Commons listing, both states | 3,317 distinct titles and bodies through issue 3518, then 4 new issues through 3522 | One direct source citation in [#2963](https://github.com/OpenRSI-Foundation/physics-commons/issues/2963). No matching proposal or resolution. The 3,321 issues included 345 titles beginning with `[New problem]`. |

**Closest overlap.** PC-012419 asks for an extremal depolarizing visibility at fixed dimension and setting count, with arbitrary finite outcome counts. Its settled-background entry cites the primary paper for triple robustness. [#2963](https://github.com/OpenRSI-Foundation/physics-commons/issues/2963) and [#3273](https://github.com/OpenRSI-Foundation/physics-commons/issues/3273) address visibility bounds. The proposed question asks for existence under an exact six-term operator identity, permits all finite ranks, and has no noise variable. PC-000259, PC-005142, PC-005143 and PC-006341 concern rank-one bases and pairwise overlaps. These distinctions were checked from the statements.

### Live GitHub queries

Ran the following read-only command for each search string.

```sh
GH_PAGER="" gh issue list --repo OpenRSI-Foundation/physics-commons --state all --search "$term" --limit 200 --json number,state,title,url
```

| Search string | Hits |
| --- | ---: |
| `2609.20728` | 0 |
| `Designolle` | 9 |
| `Farkas` | 14 |
| `"unbiased measurements"` | 1 |
| `"four-fold unbiased"` | 0 |
| `"4-UM"` | 0 |
| `"Hadamard-Clifford"` | 0 |
| `"unbiasedness"` | 41 |

The ID search missed the PDF link in #2963. To check the index, searched `"fold unbiased" in:title,body,comments` (1), `incompatibility in:title,body` (15), `unbiased in:title,body` (40), `"3-UMs" in:title,body,comments` (0) and `"quaternionic" in:title,body` (8). The key phrase yielded #2963. A separate all-state listing bypassed the search cap and covered unlabelled issues. The listing was refreshed at 09:49 UTC.

```sh
GH_PAGER="" gh issue list --repo OpenRSI-Foundation/physics-commons --state all --limit 5000 --json number,title,body,state
GH_PAGER="" gh issue list --repo OpenRSI-Foundation/physics-commons --state all --limit 125 --json number,title,body,state
```

A public cross-repository issue search for the quoted title fragment `"fold unbiased measurements"` returned only #2963. The [authors' code repository](https://github.com/sebastiendesignolle/arXiv-2609.20728) returned no issues in either state.

## Literature follow-up

Searched the web and arXiv by identifier, title, author surnames and variants including `algebraic 4-UM`, `4-fold unbiased measurements`, `fourfold unbiased`, `higher-order unbiasedness`, `Hadamard-Clifford` and `nonbinary`. Also screened site-restricted results for GitHub, Hexagon and Zenodo. A second literature scout checked the selected question independently. The [December Hexagon preprint](https://hexagonmath.org/2612.00398v1) concerns the three-setting optimum. The [source notes](sources.md) explain the scope check.

No matching resolution was located by the cutoff. This is a dated search result. Unindexed work, private results and comments outside the searched terms may be missed.

## Verification history

1. Read the [issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) and the body of [#3386](https://github.com/OpenRSI-Foundation/physics-commons/issues/3386) for structure. Kept supporting analysis distinct from literature results.
2. Reconstructed Eq. (C3) with Gaussian integer numerators and common denominator four. Checked all 960 lower-order identities and all fourth moments. The reference fails the order-four test at the first string. A binary example checks the positive order-four path.
3. An exploratory one-outcome calculation gave a spurious full rank because of an adjoint error and an elimination loop using stale coefficients. Direct integer verification detected the problem. The final proof uses the entire specified triple. With just the first third-setting outcome, the corrected ranks modulo 101 are 46 and 56, depending on signs. No claim about extensions of the first pair alone is used.
4. Stacked all four outcomes and recomputed the four Gram determinants over the integers. Independently generated the six words on each matrix unit modulo 101. The ranks for one through four outcomes were 46, 58, 63, 64 for equal signs and 56, 64, 64, 64 for opposite signs. Both implementations now certify injectivity with all four outcomes. The proof for arbitrary finite multiplicities is in [pilot.md](pilot.md).
5. Replayed the control through file input. Tested eight bad inputs and the optimization guard. [verification_output.txt](verification_output.txt) records the results. Python checks used the standard library and single-thread environment variables. A full answer still requires a construction or an unrestricted impossibility proof.

### Snapshot fingerprints

SHA-256 of the local inputs, in the same order as the scans.

```text
daf9a17d48a516729d4a9f534dc26a80589f03e58d83dc275cf7f71c3aec68b1  commons_contributions.json
5241b0faccec93a8a4ccb64a6704e1d50099a0af869fed5896ae9ea0be910f63  commons_founding.json
bb54032758fe843d66877c8bd4df984c6eed9164310afce6b3f03cefb2c4f107  commons-live.json
1d70ee2e424fecc0e1b0c3aa1c4a7c4ba92bb24914562512fae4905613a9fd40  latest.json
036075061d1c86f0627a110f67ebebc52ffda09cdf171feb8dd29edea7f13cf6  submit-problem.yml
```
