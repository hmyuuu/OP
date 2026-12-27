# Sources and duplicate review for PC-90930

Accessed 28 December 2026 in Asia/Taipei. The challenge concerns the statement and its attribution. It makes no record-priority claim. The card’s `checked` date is 26 December 2026. Both papers below were available before that date.

## Problem text

- [Physics Commons, PC-90930](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90930) and the [public data behind the page](https://openrsi.foundation/openrsi-physics/data/commons_founding.json). Select `no = 90930`, permanent ID `PC-090930`. The listed question incorporates the proposal’s definitions. In `statement`, locate “Setup and pseudomode equivalence class” and the paragraph immediately after the displayed Lindblad equation. The card uses expert review. Its `still_open` field specifically mentions $S=Z/2$.
- [Original proposal #7911](https://github.com/OpenRSI-Foundation/physics-commons/issues/7911), opened 25 December 2026 UTC. The claim that the modes produce exactly the displayed exponential class also appears here. The field `statement` in the downloaded catalogue, decoded as UTF-8 and hashed without a trailing newline, has SHA-256 `a376e8392eb86268b93f172ea3f7a0a4bd57f9f045be30ae9b3b3fb91de43a47`.
- [Challenge form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml). The draft uses its ten labels, in order.

## Primary literature

1. Kai Müller and Walter T. Strunz, [One-to-one correspondence between Hierarchical Equations of Motion and Pseudomodes for Open Quantum System Dynamics](https://arxiv.org/abs/2604.06466v1). The [v1 PDF](https://arxiv.org/pdf/2604.06466v1) is the version cited in the proposal. The submission date is 7 April 2026 and the manuscript header is dated 9 April. On pp. 2–3 compare the two-sided Fourier convention in Eqs. (2)–(3), the scalar sum in Eq. (4), the Lindblad model in Eq. (6) and the vacuum correlation after Eq. (7). The representability proof starts with the scalar sum and positivity, then constructs the model. The damping contribution to the drift is $\Gamma^\dagger\Gamma/2$.
2. Wynter Alford, Laetitia P. Bettmann and Gabriel T. Landi, [Subtleties in the pseudomodes formalism](https://journals.aps.org/prb/abstract/10.1103/79dp-vz29), *Physical Review B* **113**, 205143, published 22 May 2026, DOI 10.1103/79dp-vz29. [Version history](https://arxiv.org/abs/2509.16377) and [full PDF](https://arxiv.org/pdf/2509.16377), Sec. II.C, pp. 5–6. Eqs. (29)–(30) give the polynomial factors. In Eqs. (32)–(33) set the mode energy to $2$, $\eta=\delta=1/2$ and $\zeta=(1,0)^T$. Their drift $W$ then equals $-K$ here. The example uses the matrix formula from the first paper to compute the card’s vacuum correlation directly.

## All-state issue search

Searched [the repository for PC-90930](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-90930%22) and [challenge titles for PC-90930](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20in%3Atitle%20%22%5BChallenge%5D%22%20%22PC-90930%22). Searches covered both open and closed issues. An explicit open/closed split reproduced the combined result. The GitHub Search API reported complete results, four issues for the number and one for the challenge title.

| Issue | Scope checked |
| --- | --- |
| [#7911](https://github.com/OpenRSI-Foundation/physics-commons/issues/7911) | Proposal and revision discussion. The exact exponential characterization remains in the card. |
| [#8854](https://github.com/OpenRSI-Foundation/physics-commons/issues/8854) | Static energy shift for projector coupling. Its [proof](https://github.com/bochencs/pc90930-pseudomode-count-tti-mpo-separation/blob/d6fe3b8650bc32fd74c3bfac176c7bf71e527d1e/PROOF.md) accommodates nondiagonalizable matrices. |
| [#9027](https://github.com/OpenRSI-Foundation/physics-commons/issues/9027) | Band-limited echoes. Its [proof](https://github.com/fykuang02/open-problem/blob/cfe82d7e72035e653ec7e8dd84896043d942925e/problems/PC-90930/README.md) gives the coherence formula and allows Jordan blocks in its rank argument. |
| [#9659](https://github.com/OpenRSI-Foundation/physics-commons/issues/9659) | The [maintainer decision of 27 December](https://github.com/OpenRSI-Foundation/physics-commons/issues/9659#issuecomment-8117018980) addresses a static shift and counterterm policy. The example here has $S^2=I/4$ and a double pole in a decaying correlation. |

No issue or maintainer correction found in this search addresses the false reverse implication. Neither accepted proof needs to be withdrawn.
