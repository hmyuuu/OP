# Sources and duplicate check for PC-2920

Public sources were consulted on 28 December 2026 in Taipei, 27 December UTC. The challenge concerns the wording of the performance comparison. It does not propose a record change.

## Listing and form

- [Physics Commons public catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), entry `PC-002920`, and [pinned copy of the card](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/b61eb46175a74d6691a3bbbe9541214b521110f5/data/commons/p/146.json) in the site repository, 27 December 2026 UTC. The card's `checked` value is 2026-12-01. The title refers to the standard quantum limit. The statement specifies a coherent-state comparator and matched resources without requiring optimization of its receiver or processing. The entry uses expert review.
- [Challenge form at the version checked](https://github.com/OpenRSI-Foundation/physics-commons/blob/05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc/.github/ISSUE_TEMPLATE/challenge-problem.yml), 27 December 2026 UTC. The ten field labels and the statement challenge category come from this file.

## Physics

1. Ricardo Gallego Torromé and Shabir Barzanjeh, *Advances in Quantum Radar and Quantum LiDAR*, [arXiv record](https://arxiv.org/abs/2310.07198), posted 11 October 2023. The [PDF](https://arxiv.org/pdf/2310.07198) was opened directly. Pages 14–15, Eqs. (15)–(18), describe the local reference, phase-to-range comparison, NOON loss and alternative probes. Page 17 discusses the limitations of NOON ranging and the need to assess alternatives. Equation (15) specifies asymptotic scaling. It does not fix an optimal finite-energy estimator. This is the source marked `posed` on the card.
2. Gerhard Kirchmair et al., *Observation of quantum state collapse and revival due to the single-photon Kerr effect*, [arXiv record](https://arxiv.org/abs/1211.2228), posted 9 November 2012, [Nature 495, 205–209](https://pubmed.ncbi.nlm.nih.gov/23486059/), 14 March 2013. The [PDF](https://arxiv.org/pdf/1211.2228) gives the normally ordered Kerr Hamiltonian on p. 1. Removing the linear rotation leaves $-\hbar K n(n-1)/2$, which gives the stated number phase at $Kt=\pi$. The paper supports the source operation. The two-frequency comparison and error bound are derived in the draft.
3. [Heisenberg-Limited Quantum Lidar for Joint Range and Velocity Estimation](https://arxiv.org/abs/2311.14546), posted 24 November 2023, revised 8 January 2025. The [PDF](https://arxiv.org/pdf/2311.14546), Fig. 2 and Appendices I–J, was checked as a possible earlier result. Figure 2 compares a product of errors. The appendices discuss displacement-dominated and local regimes. No priority claim or numerical bound in this challenge depends on that comparison.

## Issue history

The GitHub issue search covered **all states** in `OpenRSI-Foundation/physics-commons`. The unrestricted query was cross-checked by explicitly searching `open` and `closed` separately. The GitHub connector accepts those two state filters. Their union implements `state=all`.

| Query | Open | Closed |
| --- | --- | --- |
| `"PC-2920"` | 0 | #6635, #2920 |
| `"PC-2920" "[Challenge]"` | 0 | #2920 |
| `"PC-002920"` | 0 | 0 |
| `"[Challenge]" "interferometric radar" in:title` | 0 | 0 |
| `"[Challenge]" "ranging" in:title` | 0 | 0 |

- [#2920](https://github.com/OpenRSI-Foundation/physics-commons/issues/2920), 18 December 2026, identifies PC-4100 in the Problem field. Its issue number caused a false match.
- [#6635](https://github.com/OpenRSI-Foundation/physics-commons/issues/6635), 24 December 2026, is a solution. Its [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6635#issuecomment-8037762694) requests the advantage region and clarification of the role of squeezing. Its [acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/6635#issuecomment-8049201387) records a result. The solution compares against a coherent lower bound. Neither comment changes the general comparator on the card.
- [#4750](https://github.com/OpenRSI-Foundation/physics-commons/issues/4750), 21 December 2026, concerns electron phase imaging on PC-5430. The [22 December outcome](https://github.com/OpenRSI-Foundation/physics-commons/issues/4750#issuecomment-7961661693) discusses gain calibration. The present example keeps both slopes equal to one and proves a strict interval-wide difference from frequency weighting.

No matching challenge or correction was found in the issue history or pinned entry.
