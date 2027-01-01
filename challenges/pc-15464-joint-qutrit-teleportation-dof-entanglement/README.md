# CHAL-0077 · PC-15464

[Joint teleportation of several high-dimensional degrees of freedom of one photon](https://openrsi.foundation/openrsi-physics/commons/p/PC-015464/) is open. Its final sentence treats high-dimensional entanglement in each physical degree of freedom (DOF) as necessary. This changes which experiments qualify.

Four separate two-level Bell links with local encoding and decoding give the identity on two photonic qutrits. Even with one photon on each side and two ternary physical DOFs per photon, all individual DOF pairs can have maximally mixed, separable marginals. Both constructions preserve arbitrary reference entanglement. The proposed correction distinguishes aggregate Schmidt number from entanglement between individual physical DOFs. It leaves the experimental task open.

## Public duplicate screen

Checked 2027-01-01 around 08:12 UTC. The [GitHub catalog](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/problems/index.json), [site index](https://openrsi.foundation/openrsi-physics/data/commons/index.json) and [statement data](https://openrsi.foundation/openrsi-physics/data/commons/p/773.json) give open status. The live card records one accepted result and still requires an experiment.

GitHub issue searches used `repo:OpenRSI-Foundation/physics-commons is:issue` across both states. The two main IDs were also queried separately with `is:open` and `is:closed`.

| Query group | Findings |
|---|---|
| [PC-15464, PC-015464, PC-0015464](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%28%22PC-15464%22+OR+%22PC-015464%22+OR+%22PC-0015464%22%29+in%3Atitle%2Cbody%2Ccomments), spaced forms, PC15464, PC015464, bare numbers | Zero open hits on either main ID. Only [#17504](https://github.com/OpenRSI-Foundation/physics-commons/issues/17504) concerns this card. Bare 15464 also returned unrelated #15620, #15806 and #814. |
| arXiv 1911.10006, 1409.7769, 1904.12249, 1906.09697 and corresponding 10.48550/arXiv identifiers | Identifier searches surfaced #7405 on PC-15463. Link text can be missed by search, so #17504 and both comments were read directly. |
| DOI strings 10.1038/s42254-020-0193-5, 10.1038/nature14246, 10.1103/PhysRevLett.125.230501, 10.1103/PhysRevLett.123.070505 | No hits. |
| Teleportation with “degrees of freedom”, “DOF”, “photon” or “Bell pairs”, hyperentanglement variants, and [teleportation challenges](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+label%3Atype%3Achallenge+teleportation) | No challenge on PC-15464. [#11393](https://github.com/OpenRSI-Foundation/physics-commons/issues/11393) addresses a different card's auxiliary photon budget. |

The [pinned proof for #17504](https://github.com/QingyunQian/OpenProblemHunter/blob/bae9d77c8996d02a197281ed1782abc2fe125863/problems/quantum-information/PC-015464-nine-rail-teleportation/submission/solution.md) routes nine rails and explicitly assumes a product of qutrit Bell pairs. It analyzes a particular analyzer. It neither challenges the necessity of that resource nor reports the experiment. No matching challenge or resolution was found in this snapshot.

## Reproduce

Run with Python 3 and the standard library, offline.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

A successful comparison is silent. The exact verifier checks 337 branches, all six two-qutrit reductions in the second example and 16 rejected mutations. See [proof.md](proof.md) for the derivation and assumptions. The verifier checks the mathematics only. The status and issue search are time-dependent.

[ISSUE_BODY.md](ISSUE_BODY.md) follows the [ten-field form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml). The requested role is `challenger`, while the form suggests `red-team`. This is an unpublished AI-assisted draft. No redacted trajectory is attached. The license agreement and optional personal credit choices remain unchecked for the contributor.
