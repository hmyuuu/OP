# OP-0020 research and verification log

21 December 2026, Asia/Taipei (UTC+8). Times below group related actions by approximate minute. This is a redacted record of searches, decisions, tests and results. No material was posted or submitted.

## Research sequence

- **15:49–15:51** · Read the assignment, then the [live issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) and [guide](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt). The first public data fetch failed DNS resolution inside the sandbox. A read-only network retry fetched the three JSON responses into this workspace. No preexisting catalogue copy was used.
- **15:50–15:52** · Screened flat-band locality, graph potentials and interacting spin chains. Rejected the generic-potential flat-band question because [Faust and Kachkovskiy](https://arxiv.org/pdf/2509.01927), p. 4, explicitly identify an affirmative answer. The catalogue already contains a maximum-Chern-number question, [PC-90511](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90511).
- **15:52–15:53** · Read [Ferydouni and Nachtergaele](https://arxiv.org/pdf/2609.38074). The derivative question on p. 33 has a [public record claiming resolution](https://www.trureturing.org/research/ferydouni-nachtergaele-2026-open-spin-one-linear-slopes/). I excluded it without relying on or validating that proof. Page 30 separately conjectures gaplessness at specified momenta throughout the intermediate spin-one region. Selected only this latter question.
- **15:53–15:57** · Searched web and arXiv full text for later resolutions and checked the five primary papers in [the source notes](sources.md). Queries included `"2609.38074" Temperley spin perturbation derivatives`, `"spin-1" "bilinear-biquadratic" "gapless" rigorous proof`, `"Ferydouni" "gapless" "ULS"`, `"period-three" "spin chain" SU(3) soft modes` and `"2π/3" "bilinear-biquadratic" "proof"`. Also checked the gapless-phase, trimer and quadrupolar terminology. An inaccessible older publisher PDF and an inaccessible machine-learning preprint were excluded from the bibliography. None of the claims relies on them.
- **15:53–15:59** · Searched the three JSON datasets and all GitHub issue states. Reviewed related models, the author collisions and the three literal biquadratic issue hits. Rechecked primary author, arXiv ID, main keyword, spin-chain and high-count surname queries separately with explicit open and closed filters. Checked journal metadata against APS. No matching Commons task or subsequent proof or counterexample for the stated limit surfaced.
- **15:56–15:58** · Constructed magnetic-basis and translation-orbit matrices. Preliminary floating-point bisection located candidate energy intervals. The standalone run used only exact integer and rational operations to check the interval endpoints. Both the standalone run and the run against the proposal passed. The deliberately broken cases were rejected.
- **15:59 onward** · Cross-checked raw substrings and near matches, recorded the source map, documented the symmetry reduction and replayed the verification for byte comparison.

## Live dataset audit

The three public responses have the following SHA-256 digests, measured on the uncompressed bytes. The local cache is separate from the six deliverables.

| Response | Coverage | SHA-256 |
|---|---|---|
| [F · founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | Generated 2026-12-17 20:44:03 UTC, 5,661 problems plus metadata and community sections | `5e1514b2cb4f759506ff899b312f22a15f06d695ad73e01d1e6c1d884c319d88` |
| [C · contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 529 problems, 2,047 solutions, 4 revisions, 1 review and activity data. Latest solution date 2026-12-21 | `bea6f6b59ee699d62c5881f0429580089fee50a6bfcf9a5e4fe964549f92832a` |
| [B · benchmark](https://openrsi.foundation/openrsi-physics/data/commons.json) | 85 problems, generated 2026-12-02 12:38 | `24e864158b75bf92f48e86cf171bfe6aa7fff4aec57520cdb3d543bcd0dd0a1f` |

For the counts below, each problem, contribution, revision, review or community entry was serialized with all nested fields. Other top-level metadata values were separate records. I case-folded, applied Unicode NFKD, dropped non-ASCII bytes and collapsed non-alphanumeric runs to spaces. Searches matched token sequences, with “+” requiring both phrases in the same record. These are record counts, including metadata and repeated referrals. I also checked the raw case-folded text for the five numeric identifiers, Ferydouni, biquadratic, Uimin, antiferroquadrupol, 2π/3 and 2pi/3 to catch suffixes and Greek notation.

| Query | F | C | B |
|---|---:|---:|---:|
| 2609.38074, 9605105, 0607173, 2005.03643, 2604.12975 (each) | 0 | 0 | 0 |
| Ferydouni | 0 | 0 | 0 |
| Nachtergaele | 3 | 2 | 0 |
| Itoi | 0 | 0 | 1 |
| Kato | 9 | 2 | 1 |
| Lauchli, Laeuchli, Trebst, Barthel, Starykh, Keselman (each) | 0 | 0 | 0 |
| Schmid | 4 | 1 | 0 |
| Binder | 2 | 0 | 0 |
| Lin | 45 | 29 | 0 |
| bilinear-biquadratic, biquadratic, bi-quadratic, BLBQ (each) | 0 | 0 | 0 |
| Uimin, Lai-Sutherland, ULS + spin (each) | 0 | 0 | 0 |
| spin nematic, period tripling, antiferroquadrupolar (each) | 0 | 0 | 0 |
| Temperley-Lieb | 2 | 1 | 0 |
| spin-1 chain | 3 | 1 | 0 |
| spin-one chain | 0 | 0 | 0 |
| spin-1 + gapless | 7 | 0 | 0 |
| spin chain + gapless, spin chain + bilinear (each) | 0 | 0 | 0 |
| spin chain + spectral gap | 3 | 1 | 0 |
| quadrupolar | 11 | 0 | 0 |
| soft modes | 9 | 1 | 0 |
| Haldane gap | 4 | 2 | 1 |
| period three + spin | 1 | 0 | 0 |
| trimer + spin | 2 | 0 | 0 |
| spin + nematic | 15 | 1 | 0 |
| quadrupolar + chain, spin-1 + quadrupolar (each) | 0 | 0 | 0 |
| Lin + spin chain, Lin + biquadratic (each) | 0 | 0 | 0 |

## Issue search

Searched [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue) with GitHub search. Each row had the fixed selector `repo:OpenRSI-Foundation/physics-commons is:issue`, no state restriction (equivalent to `state=all`), and the query shown. Return limit was 100 per query. The 51 searches returned 209 distinct issue numbers, 123 open and 86 closed. The largest result, Lin, broke down into 58 open and 41 closed in separate queries. The explicit state rechecks also agreed for 2609.38074, Ferydouni, Nachtergaele, biquadratic, bilinear-biquadratic and spin-1 chain.

| Query | Open | Closed | Total |
|---|---:|---:|---:|
| `"2609.38074"` | 0 | 0 | 0 |
| `"Ferydouni"` | 0 | 0 | 0 |
| `"Nachtergaele"` | 6 | 6 | 12 |
| `"biquadratic"` | 3 | 0 | 3 |
| `"bilinear-biquadratic"` | 0 | 0 | 0 |
| `"Uimin"` | 0 | 0 | 0 |
| `"Lai-Sutherland"` | 0 | 0 | 0 |
| `"Temperley-Lieb"` | 0 | 0 | 0 |
| `"spin nematic"` | 0 | 0 | 0 |
| `"period tripling"` | 0 | 0 | 0 |
| `"quadrupolar"` | 2 | 1 | 3 |
| `"soft modes"` | 4 | 0 | 4 |
| `"Haldane gap"` | 1 | 5 | 6 |
| `"trimerized"` | 0 | 0 | 0 |
| `"trimerization"` | 0 | 0 | 0 |
| `"spin-one chain"` | 6 | 5 | 11 |
| `"spin-1 chain"` | 13 | 8 | 21 |
| `"spin-1" "gapless"` | 3 | 0 | 3 |
| `"cond-mat/9605105"` | 0 | 0 | 0 |
| `"cond-mat/0607173"` | 0 | 0 | 0 |
| `"Itoi"` | 1 | 2 | 3 |
| `"Kato"` | 12 | 11 | 23 |
| `"Lauchli"` | 0 | 1 | 1 |
| `"Läuchli"` | 0 | 1 | 1 |
| `"Laeuchli"` | 0 | 0 | 0 |
| `"Schmid"` | 3 | 2 | 5 |
| `"Trebst"` | 1 | 0 | 1 |
| `"9605105"` | 0 | 0 | 0 |
| `"0607173"` | 0 | 0 | 0 |
| `"BLBQ"` | 0 | 0 | 0 |
| `"period three" "spin"` | 2 | 0 | 2 |
| `"trimer" "spin"` | 1 | 0 | 1 |
| `"spin chain" "spectral gap"` | 4 | 6 | 10 |
| `"spin chain" "bilinear"` | 1 | 0 | 1 |
| `"spin chain" "gapless"` | 1 | 0 | 1 |
| `"2pi/3" "spin"` | 0 | 0 | 0 |
| `"2π/3" "spin"` | 0 | 1 | 1 |
| `"Sutherland" "spin"` | 2 | 1 | 3 |
| `"spin-1" "quadrupolar"` | 0 | 0 | 0 |
| `"spin" "nematic"` | 1 | 1 | 2 |
| `"spin-1" "Haldane"` | 2 | 3 | 5 |
| `"period-3" "chain"` | 4 | 3 | 7 |
| `"bi-quadratic"` | 0 | 0 | 0 |
| `"singlet projector" "spin"` | 5 | 1 | 6 |
| `"2005.03643"` | 0 | 0 | 0 |
| `"Binder"` | 2 | 1 | 3 |
| `"Barthel"` | 0 | 1 | 1 |
| `"2604.12975"` | 0 | 0 | 0 |
| `"Starykh"` | 0 | 0 | 0 |
| `"Keselman"` | 0 | 0 | 0 |
| `"Lin"` | 58 | 41 | 99 |

## Closest matches and disposition

- [PC-3072](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3072) and [PC-3073](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3073), with [#438](https://github.com/OpenRSI-Foundation/physics-commons/issues/438) and [#287](https://github.com/OpenRSI-Foundation/physics-commons/issues/287), ask about AKLT scar algebras and tower spacing. [PC-3548](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3548) concerns PXP scarring. [PC-3063](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3063) concerns detecting fragmented sectors.
- The three founding Nachtergaele records concern a bath coupled to topological order (PC-6842) and local topological order conditions (PC-7062 and PC-7064). The two contributions [#2101](https://github.com/OpenRSI-Foundation/physics-commons/issues/2101) and [#2508](https://github.com/OpenRSI-Foundation/physics-commons/issues/2508) refer back to these. The other surname hits reflect unrelated work or names in references.
- [#381](https://github.com/OpenRSI-Foundation/physics-commons/issues/381) classifies integrable interactions. [#2181](https://github.com/OpenRSI-Foundation/physics-commons/issues/2181) assumes a gapped injective matrix product state. [#3827](https://github.com/OpenRSI-Foundation/physics-commons/issues/3827) addresses colored Motzkin chains. [#785](https://github.com/OpenRSI-Foundation/physics-commons/issues/785) concerns benchmark Problem 87, a spin-two Heisenberg gap. [#4198](https://github.com/OpenRSI-Foundation/physics-commons/issues/4198) concerns thermal separability at spin one-half.
- The literal biquadratic hits are [#3778](https://github.com/OpenRSI-Foundation/physics-commons/issues/3778) on estimation bounds, [#2143](https://github.com/OpenRSI-Foundation/physics-commons/issues/2143) on a polynomial minimization in a solution review and [#1313](https://github.com/OpenRSI-Foundation/physics-commons/issues/1313) on a field extension. The only raw 2pi/3 and 2π/3 catalogue hits are charge-density-wave phase slips (PC-2618) and random graph coloring (PC-3575).

**Scope of the conclusion.** I found no duplicate of the momentum-resolved spectral question in these snapshots or the searched issues. The searches depend on public indexing, wording and date. They do not rule out an unindexed result or a later submission.

## Final replay

At 16:01 Taipei time, the final document check passed all three finite cases and rejected twelve controls, including the added coupling-sign and momentum mutations. A second run matched the recorded standard output byte for byte. The isolated run also passed its seven controls. The three cached response digests match the table above. No contributor details or consent were inferred.

STATUS: READY_TO_PROPOSE
