# Sources for PC-90313

Accessed 28 December 2026 in Taipei (27 December UTC). The challenge concerns the hypotheses of a published theorem. The card gives 18 December 2026 as the literature check date. No priority or post-cutoff improvement is claimed.

## What the card says

- The [Physics Commons problem page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90313) is backed by the [public card feed](https://openrsi.foundation/openrsi-physics/data/commons_founding.json). In `problems` select `no == 90313`, ID `PC-090313`. The `statement` allows arbitrary pure signals, independent encoders and a joint decoder. The second and third bullets of `best_known` describe the classical and Bell regions. The second bullet lacks the explicit product assumption.
- [Proposal #2890](https://github.com/OpenRSI-Foundation/physics-commons/issues/2890) contains the same wording under “Best known result”. Its [acceptance comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/2890#issuecomment-7842037765) assigns PC-90313. The proposal’s checking instructions ask that a general formula recover both special cases.
- [Solution #3158](https://github.com/OpenRSI-Foundation/physics-commons/issues/3158) addresses the general characterization. The challenge makes no claim about its validity.

The two successful feed reads returned the same snapshot, generated `2026-12-24T09:56:37Z`. The hashes below identify the exact text if the live page changes. Field hashes cover the decoded string encoded in UTF-8 without a trailing newline added.

| Item | SHA-256 |
| --- | --- |
| Feed, 61,020,923 bytes | `4009342c5b0915be77fddf209069291ded6169006e39839b1520ae0ee296f35e` |
| `statement` | `4d661a889c7ddf75511e1e736c4242804dbbc447ec787deeb31be607b6b8e03e` |
| `best_known` | `003703f159498a3570b9622cd4aa14d8b610af5bd4f3e8f01178e9c9e0eefe8f` |

## What the primary paper proves

Charlene Ahn, Andrew Doherty, Patrick Hayden and Andreas Winter, [On the distributed compression of quantum information, version 3](https://arxiv.org/pdf/quant-ph/0403042v3). The [arXiv version history](https://arxiv.org/abs/quant-ph/0403042) dates v1 to 4 March 2004 and v3 to 19 September 2005. [Crossref](https://api.crossref.org/works/10.1109/TIT.2006.881734) records print publication in October 2006, *IEEE Transactions on Information Theory* 52(10), 4349–4357, DOI `10.1109/TIT.2006.881734`. The registry gives month precision.

| Location in v3 PDF | Check |
| --- | --- |
| p. 2, conventions and Eq. (2) | States are identified with density operators. The independent local channels and the average overlap with the pure target agree with the card. Logs are base two. |
| p. 3, Theorem II.1, Eqs. (4)–(6) | The ensemble is a list of product vectors. Each local alphabet consists of rays that are identical or orthogonal pairwise. |
| p. 8, Theorem IV.1, Eqs. (13)–(14) | The two phase-labelled signals are the first two Bell vectors. The entropy of the label distribution bounds each sender’s rate from below by half that entropy. |
| p. 10, Eqs. (21)–(22) | The authors explicitly distinguish the Slepian–Wolf constraints from the individual Bell rate bounds. |

The downloaded v3 PDF has SHA-256 `1d3b6aa7a0893ba0bd6a15326980479470bdbbe975613c0f6c08d0cbcd57ba34`. The finite-block dimension argument in the draft is an independent check. No additional source is needed for it.

## Duplicate and form checks

The [issue template at the reviewed revision](https://github.com/OpenRSI-Foundation/physics-commons/blob/05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc/.github/ISSUE_TEMPLATE/challenge-problem.yml) supplies the title, field order, category and checkbox wording.

The GitHub issue searches covered both open and closed issues in `OpenRSI-Foundation/physics-commons`. Each API request used `state=all` with no restrictive state qualifier. All responses reported complete results.

| Search | Matches |
| --- | --- |
| [Problem number anywhere](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-90313%22) | #2890 and #3158, both closed |
| [Problem number and challenge tag](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-90313%22%20%22%5BChallenge%5D%22) | 0 |
| [Same terms in the title](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-90313%22%20%22%5BChallenge%5D%22%20in%3Atitle) | 0 |
| [Problem number with challenge label](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-90313%22%20label%3Atype%3Achallenge) | 0 |
| [Challenge title with “distributed compression”](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22distributed%20compression%22%20%22%5BChallenge%5D%22%20in%3Atitle) | 0 |
| [“collinear” and “Slepian”](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22collinear%22%20%22Slepian%22) | #2890 only |

The bodies and both comments on each matching issue were checked. No prior challenge or maintainer correction for this condition was found.
