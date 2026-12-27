# Sources and duplicate check

All checks were made on 27 December 2026, Asia/Taipei. The card records a literature check on 30 November 2026. No separate freeze date appears in the public card. All physics references used in the draft predate that check.

## Card and report format

- The [public catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) and [pinned site data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/fe62b26d6a46d8b226527ffcfb1542c3a114921c/data/commons/p/71.json) agree on the first entry in `PC-001434.settled`. The relevant assertion ends before the trailing ellipsis. The card's suggested starting point asks whether a small Lie algebra suffices for short pulse descriptions.
- The [problem index](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/problems/index.csv) supplied titles, identifiers and card links. The [challenge form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml) supplied the section names. The draft uses the statement category because the settled text conflates the rank theorem with a parameter threshold.

## Primary papers

1. Kurt Jacobs, *Twenty open problems in quantum control*. [Submission history](https://arxiv.org/abs/1304.0819) gives 3 April 2013 and revision 3 on 27 January 2014. [PDF, p. 7, Problem 18](https://arxiv.org/pdf/1304.0819#page=7) asks how control complexity depends on objectives and available Hamiltonians. The challenge leaves that question in place.
2. Martín Larocca et al., *Theory of overparametrization in quantum neural networks*. [Preprint](https://arxiv.org/abs/2109.11676) submitted 23 September 2021. [PDF, pp. 3–5](https://arxiv.org/pdf/2109.11676#page=3) gives the ordered layer model and total angle count in Eq. (2), the pure-state Fisher matrix with factor four in Eq. (6), saturation in Definition 3, the rank bound in Theorem 1, Eq. (9), and the disputed inference in Eq. (10). The [publisher's abstract](https://doi.org/10.1038/s43588-023-00467-6) also asserts the stronger bound. Published 26 June 2023 in *Nature Computational Science* **3**, 542–551. Equation numbers refer to the open preprint PDF. The journal site supplied metadata and abstract only.
3. Kanta Yamanaka et al., *Symmetries and overparametrization properties of Hamiltonian variational ansatzes for the (1+1)d ℤ₂ lattice gauge theory*. [Preprint](https://arxiv.org/abs/2606.05719) submitted 4 June 2026. [PDF, pp. 4–5](https://arxiv.org/pdf/2606.05719#page=4) distinguishes first saturation from maximum rank in Eqs. (21)–(25) and discusses redundancy alongside Eqs. (26)–(29). This is context for the distinction. The four-level counterexample is derived in this package.

## Open and closed issues

The following GitHub API searches used `state=all`, no state qualifier, and a 100-item page. Each response had `incomplete_results=false` and fit on one page.

| Search in OpenRSI-Foundation/physics-commons | Hits | Review |
| --- | ---: | --- |
| [PC-1434](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20%22PC-1434%22&state=all&per_page=100) | 3 | Two submissions and an unrelated issue-number match |
| [PC-1434 and the challenge marker](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20%22PC-1434%22%20%22%5BChallenge%5D%22&state=all&per_page=100) | 1 | #3011 carries the solution label |
| [Both terms in the title](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20%22PC-1434%22%20%22%5BChallenge%5D%22%20in%3Atitle&state=all&per_page=100) | 0 | No matching challenge title |
| [PC-1434 with the challenge label](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20%22PC-1434%22%20label%3Atype%3Achallenge&state=all&per_page=100) | 0 | No matching labeled challenge |
| [Padded identifier](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20%22PC-001434%22&state=all&per_page=100) | 1 | #3011 |
| [Paper identifier and challenge marker](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20%222109.11676%22%20%22%5BChallenge%5D%22&state=all&per_page=100) | 0 | No matching issue |
| [Overparametrization and challenge marker](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20%22overparametrization%22%20%22%5BChallenge%5D%22&state=all&per_page=100) | 0 | No matching issue |

[Issue #3011](https://github.com/OpenRSI-Foundation/physics-commons/issues/3011) addresses separation of control libraries. [Issue #5515](https://github.com/OpenRSI-Foundation/physics-commons/issues/5515) treats tree libraries and bounded active width. Their discussions contain no correction to this parameter bound. [Issue #1434](https://github.com/OpenRSI-Foundation/physics-commons/issues/1434) reviews a different submission. The pinned and live card checks found the assertion still present.
