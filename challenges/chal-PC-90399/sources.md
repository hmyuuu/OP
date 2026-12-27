# PC-90399 evidence and source pins

Reviewed 2026-12-28 in Taipei (2026-12-27 UTC). Dates below use UTC. The challenge concerns the decision in a public control-pulse verifier. It makes no literature priority, record or freeze-date claim.

## Rule and provenance

| Source | Date | What was checked |
|---|---|---|
| [Physics Commons card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90399) and [public catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | Card checked 2026-12-19 | Record `no=90399`, ID `PC-090399`. The statement requires both certification and improvement of a same-target reference. The best-known section pins v1.1. The catalogue labels review `expert`. |
| [Proposal #1443](https://github.com/OpenRSI-Foundation/physics-commons/issues/1443) and [acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/1443#issuecomment-7864203942) | 2026-12-16 and 2026-12-19 | The proposer specifies the pulse-plus-frontier invocation and what exit 0 means. |
| [Jiachen Tu, v1.1](https://github.com/JiachenTu/physics-commons-su2-slice-selective/commit/42238be85a8a09bf992f4ee2364ffdc8175ff077) and [decision rule](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/README.md#L28-L33) | 2026-12-19 | The two improvement alternatives have thresholds 0.1 in energy and 0.5 in duration. Each bars any increase in duration. |
| [Denis Titov, #3580](https://github.com/OpenRSI-Foundation/physics-commons/issues/3580), [commit](https://github.com/DTitovAI/physics-commons-research/commit/20d745299608a9bde84f4d3e4b09df959993a3ca), [proof](https://github.com/DTitovAI/physics-commons-research/blob/20d745299608a9bde84f4d3e4b09df959993a3ca/pc-90399-extended-frontier/proof.md) and [checks](https://github.com/DTitovAI/physics-commons-research/blob/20d745299608a9bde84f4d3e4b09df959993a3ca/pc-90399-extended-frontier/checks.txt) | 2026-12-19 | The public 160-slice `rx90` waveform at 44 supplies the positive control. The challenge uses the actual JSON and a fresh v1.1 run. |
| [Issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc/.github/ISSUE_TEMPLATE/challenge-problem.yml) | Repository snapshot 2026-12-27 | Ten field labels and the exact challenge category. |

The catalogue's UTF-8 `statement` field has SHA-256 `66d70b1cba3bffce271aea263769103ff5226262a3d3bd20f146242083098978`. The `best_known` field has SHA-256 `7e306ae4153e58e6d45518bba4328b08e802cf22912fb536e76fdf20001628d4`. These identify the text used even as the full catalogue changes.

## Public input files

| File | SHA-256 |
|---|---|
| [v1.1 checker](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/checker.py) | `9edea30ac1728c48d35248c69b58290d7ac796344c87ac860cc6349bffaa7a31` |
| [v1.1 spec](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/spec.json) | `472a5bc1dbdc98d1386d832924014405bfd09b2b40809dee2649280efd4a1015` |
| [v1.1 frontier](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/frontier/frontier_summary.json) | `632e55a08799b71c9426bb04435cb7b4a67b53694a9ad66322c366816eeb7d15` |
| [Original pulse](https://github.com/DTitovAI/physics-commons-research/blob/20d745299608a9bde84f4d3e4b09df959993a3ca/pc-90399-extended-frontier/rx90_T44_opt.json) | `3b5078c8f90cf550eced30c1664fa594c202068c26d2da8a81455b445ea8a9d3` |
| Witness, only the duration changed to $44+2^{-21}$ | `d67749efbbfa4fccaf98dabefdf98872385cc8b3e9f3ab6c86f3d73010981c2d` |
| Longer control, only the duration changed to $44+2^{-20}$ | `a20f91e7a8adf9962887ff72ed486c471d954102ec7e0901b1c54a50a87569e4` |

The [upstream digests in #3580](https://github.com/DTitovAI/physics-commons-research/blob/20d745299608a9bde84f4d3e4b09df959993a3ca/pc-90399-extended-frontier/verify.py) and [waveform manifest](https://github.com/DTitovAI/physics-commons-research/blob/20d745299608a9bde84f4d3e4b09df959993a3ca/pc-90399-extended-frontier/SHA256SUMS) agree with the four downloaded files. The original data are credited to Denis Titov, adapted from Jiachen Tu's [CC BY 4.0 reference data](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/DATA_LICENSE.md). The reproduction script stores half of each symmetric array and restores the other half by reflection. It checks the exact original bytes before either change. No checker code is bundled.

## Code path

1. [Input and propagation](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/checker.py#L253-L326) use the submitted duration to set the slice width. The [safety margin](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/checker.py#L211) is subtracted from fidelity bounds.
2. [The report constructor](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/checker.py#L350-L360) rounds duration and energy to six decimal places.
3. [The comparison function](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/checker.py#L463-L466) implements the two inequalities. [Its caller](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/checker.py#L504-L520) supplies report fields and uses the resulting list to decide success.

## Duplicate and fix search

On 2026-12-27 UTC the GitHub issues search covered all states in `OpenRSI-Foundation/physics-commons`. The state filter was omitted for the combined search, then set separately to open and closed to verify the union.

| Query | Findings |
|---|---|
| [Exact ID in titles, bodies or comments](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-90399%22%20in%3Atitle%2Cbody%2Ccomments) | Closed proposal [#1443](https://github.com/OpenRSI-Foundation/physics-commons/issues/1443), closed results [#3569](https://github.com/OpenRSI-Foundation/physics-commons/issues/3569) and [#3580](https://github.com/OpenRSI-Foundation/physics-commons/issues/3580), open cross-reference [#9731](https://github.com/OpenRSI-Foundation/physics-commons/issues/9731). Reviewed their discussions. |
| [ID plus challenge label text](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-90399%22%20%22%5BChallenge%5D%22) | Zero open, zero closed. |
| [Padded ID](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-090399%22) | #3569 and [#6665](https://github.com/OpenRSI-Foundation/physics-commons/issues/6665). The latter addresses rendering of math blocks. |
| `"improves_frontier" in:body,comments` and `"[Challenge]" "slice-selective"` | Only #3580 for the first query and no hits for the second. |
| Pull requests and upstream history | No Commons pull request for the ID. The public checker repository returned no issues or pull requests. Its most recent commit matched the card's pin. |

No matching challenge or fix surfaced. The witness is a newly modified input. Neither accepted solution is alleged to have used it.
