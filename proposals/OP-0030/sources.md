# Publication, open status and duplicate audit

Checked 21 December 2026. The question concerns exact permutation unitaries on a star with one data qubit at every vertex.

## Peer-reviewed primary article

Dhruv Devulapalli, Chao Yin, Andrew Y. Guo, Eddie Schoute, Andrew M. Childs, Alexey V. Gorshkov and Andrew Lucas, [Quantum Routing and Entanglement Dynamics Through Bottlenecks](https://doi.org/10.1103/7b1x-hjcy), *PRX Quantum* **7**(1), 010310 (2026). American Physical Society. DOI **10.1103/7b1x-hjcy**.

The DOI resolved to the [APS article record](https://journals.aps.org/prxquantum/abstract/10.1103/7b1x-hjcy). The [published PDF, p. 010310-1](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=1) gives the authors, volume, article number and DOI. It records receipt on 3 June 2025, acceptance on 2 December 2025 and publication on 15 January 2026. The journal documents its peer-review process in [APS information for authors](https://journals.aps.org/prxquantum/authors).

The [arXiv record](https://arxiv.org/abs/2505.16948v1) identifies the quant-ph posting on 22 May 2025 and links the same journal DOI. The [author manuscript, p. 16](https://arxiv.org/pdf/2505.16948v1#page=16) and the [published version, §VI, p. 010310-16](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=16) both contain the open question. The published version calls the search for sublinear qubit routing a major open question and closes the discussion with this sentence.

> Currently, we do not know of any sublinear-time routing protocol for qubits on the star graph.

The journal article is the source of the claim of openness. The arXiv version has 24 pages and the published version has 25. All locations in the next table refer to the published article.

## Claim checks

| Published PDF location | Scope and use |
| --- | --- |
| [pp. 010310-2–3, Fig. 1 and introduction](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=2) | The star has one central vertex, no leaf–leaf interactions and a linear gate-based routing time. The proposal counts leaves as $n$, so the graph is $K_{1,n}$ with $n+1$ sites. |
| [p. 010310-4, §II, Eqs. (2)–(6)](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=4) | A permutation acts on tensor factors. The generator sums edge and on-site terms, with operator norm at most one on each edge. The propagator is time ordered. The cost optimizes time separately for each permutation, then takes the worst case. |
| [p. 010310-4, Definition 1 and Eqs. (7)–(9)](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=4) | A lower bound on segment duration defines a separate restricted cost. The proposal uses the general cost in Eq. (6). |
| [p. 010310-6, Figs. 3–4](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=6) | The paper uses disjoint leaf exchanges to illustrate the bottleneck. The target in the proposal includes permutations moving the hub. |
| [p. 010310-11, §IV, Eqs. (36)–(37)](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=11) | For the lower-bound argument the Pauli coefficients have magnitude at most one on two sites and at most the square root of the **total** site count on a single site. This is an additional hypothesis, distinct from the per-edge operator norm in §II. |
| [p. 010310-12, Corollary 1](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=12) | With $n$ leaves and minimum segment width $1/\sqrt n$, the corollary gives $\Omega(n^{1/2-\delta})$ for fixed $0<\delta\le1/3$ and sufficiently large $n$. The star result is cited directly from the corollary. |
| [pp. 010310-14–15, §VI and Table I](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=15) | The authors explain the switching and local-field restrictions. Table I lists a linear upper bound for qubits and square-root scaling for free particles. Routing modes and permuting arbitrary unknown tensor factors have different success conditions. |
| [p. 010310-16, §VI, final paragraph](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=16) | The open qubit problem is explicit. The comparison with a vertex barbell uses extra resources, including fast ancillas, unavailable on the specified star. |

### Conventions and independent checks

The paper describes $p(j)$ as a destination but displays the tensor factors in $p$ order in Eq. (2). The proposal follows the destination convention, so output $k$ contains input $p^{-1}(k)$. Inversion permutes the set over which the maximum is taken. The verifier includes an asymmetric cycle to catch a reversal. Replacing a minimum by the infimum of **exact** realization times avoids any assumption of attainment. This change has no effect on existence of a sublinear family, since an additional unit of time in each upper estimate is $o(n)$. Integrability on finite intervals makes the propagator well defined. It imposes no common cap on single-site control strength or minimum pulse length.

For the explicit upper estimate, the serial SWAP count and its conversion into normalized Hamiltonian time are derived in the [verification notes](README.md). For the elementary lower estimate, let $V$ be evolution without the chosen leaf's interaction and $U$ the exact router. The identity $\partial_t(V^\dagger U)=-iV^\dagger h_{0j}U$ holds almost everywhere. Its integral bounds $\|U(T)-V(T)\|_{\rm op}$ by $T$. The operator $V^\dagger Z_jV$ still acts on the isolated leaf alone. The exact router sends the Heisenberg observable to another site. These observables have eigenvalues $1,-1$ on independent factors, so their difference has norm two. The triangle inequality bounds that difference by $2\|U(T)-V(T)\|_{\rm op}$. Thus $T_n\ge1$ for $n\ge1$. This elementary estimate illustrates the general model. It does not extend the restricted corollary.

## Earlier work and search for subsequent resolution

Aniruddha Bapat, Andrew M. Childs, Alexey V. Gorshkov and Eddie Schoute, [Advantages and Limitations of Quantum Routing](https://doi.org/10.1103/PRXQuantum.4.010313), *PRX Quantum* **4**, 010313 (1 February 2023). The [APS record](https://journals.aps.org/prxquantum/abstract/10.1103/PRXQuantum.4.010313) and [arXiv record](https://arxiv.org/abs/2206.01766v1) agree on the publication. The [primary author PDF, p. 12](https://arxiv.org/pdf/2206.01766v1#page=12) gives the $3n/2$ SWAP upper estimate and the linear gate lower bound for $n$ leaves. [Page 14](https://arxiv.org/pdf/2206.01766v1#page=14) distinguishes the Hamiltonian bound. [Page 35](https://arxiv.org/pdf/2206.01766v1#page=35) asks about a superconstant separation on the star.

I searched the web and the arXiv literature index for 2025–2026 work, including searches restricted to dates after 15 January 2026. Queries combined the exact article title, DOI, arXiv number and author names with “Hamiltonian routing”, “star graph”, “vertex bottleneck”, “sublinear”, “permutation”, “continuous-time”, “central spin”, “without ancillas”, “time-dependent”, “Frobenius”, “speed limit” and “lower bound”. I checked whether results applied to arbitrary inputs, the same graph, allowed controls and the exact target. Free-mode permutations, single-excitation transfer, all-to-all interactions, teleportation and ancillary barbell protocols do not supply such a result. No indexed proof of sublinear time or of its impossibility surfaced. The APS citing-articles view was unavailable. The search could miss unindexed or very recent work.

## Physics Commons duplicate checks

I checked the three full public exports at [OpenRSI Physics](https://openrsi.foundation/openrsi-physics/#commons). The [site repository](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/main/data) copies retrieved for this replacement matched the direct site downloads from the same session by uncompressed byte count and SHA-256. The two counts for the main and founding catalogs reflect different collections. The contributions export overlaps the others.

| Export | Records | SHA-256 of the JSON |
| --- | --- | --- |
| [Main](https://openrsi.foundation/openrsi-physics/data/commons.json) | 85 problems | `c79b5448bde1984d156879891964c1e308481d0dbfbea06930f979ae00564026` |
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 5,688 problems | `acad9b080d629030937260840d1526c37c9013bc5c49a68c2d0e2069dda7493a` |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 556 problems, 2,220 solutions, plus revisions, reviews and activity | `bd47796f87c1ef0690650c4b5f5dfaf660a7e2610499922a5a6200c1d57018fd` |

The [live index](https://openrsi.foundation/openrsi-physics/data/commons/index.json) and [summary and tag records](https://openrsi.foundation/openrsi-physics/data/commons/text.json) cover the same 5,688 IDs, with every index title matching the founding export. I also checked the [community records](https://openrsi.foundation/openrsi-physics/data/commons/own.json), [review queue](https://openrsi.foundation/openrsi-physics/data/commons/review.json) and [5,472-entry Physics Commons repository index](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/problems/index.json). The founding export and split index carry generation time 2026-12-17T20:44:03Z. I checked later issues separately.

Across the three full exports, the paper ID, DOI suffix, Devulapalli, Schoute, “vertex bottleneck”, “Hamiltonian routing”, “quantum routing” and “sublinear-time routing” all returned zero hits. I searched all seven surnames and broadened the screen to star graphs, hubs, bottlenecks, permutations, qubit routing, global transpositions, barbells and continuous-time evolution. The broader terms found neighboring problems. Examples include the following.

- [PC-1734](https://openrsi.foundation/openrsi-physics/commons/p/PC-001734/) has a qubit routing tag but seeks a fault-tolerance threshold for two-dimensional quantum LDPC layouts.
- [PC-2715](https://openrsi.foundation/openrsi-physics/commons/p/PC-002715/) asks for one input state to travel along a power-law chain with thermal ancillas.
- [PC-3082](https://openrsi.foundation/openrsi-physics/commons/p/PC-003082/) concerns preparation of specific entangled states with all-to-all couplings. [PC-4230](https://openrsi.foundation/openrsi-physics/commons/p/PC-004230/) allows initialized ancillas and all-to-all interactions for circuit simulation.
- [PC-3844](https://openrsi.foundation/openrsi-physics/commons/p/PC-003844/) mentions a star in a source note. Its question concerns random circuits on a line and their convergence to designs.

### Open and closed issues

GitHub searches used `repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments` with separate open and closed filters. The [open identifier search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+is%3Aopen+%222505.16948%22+in%3Atitle%2Cbody%2Ccomments) and [closed identifier search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+is%3Aclosed+%222505.16948%22+in%3Atitle%2Cbody%2Ccomments) can be repeated live. The table gives raw hits from the audit. Each query stayed below the connector limit of 100. Rows overlap.

| Terms | Open | Closed |
| --- | ---: | ---: |
| `"2505.16948"`, `"2505.16948v1"`, `"7b1x-hjcy"`, `"10.1103/7b1x-hjcy"`, each | 0 | 0 |
| `"Devulapalli"` | 0 | 0 |
| `"Yin"` | 11 | 20 |
| `"Guo"` | 40 | 24 |
| `"Schoute"` | 1 | 0 |
| `"Childs"` | 8 | 3 |
| `"Gorshkov"` | 7 | 2 |
| `"Lucas"` | 12 | 13 |
| `"quantum routing and entanglement dynamics"`, `"Hamiltonian routing"`, `"Hamiltonian quantum routing"`, each | 0 | 0 |
| `"vertex bottleneck"`, `"vertex bottlenecks"`, `"barbell" qubit`, each | 0 | 0 |
| `"quantum routing"` | 5 | 3 |
| `"qubit routing"` | 3 | 2 |
| `"star graph"` | 8 | 6 |
| `"star graph" qubit` | 1 | 1 |
| `"star graph" "Hamiltonian"` | 1 | 0 |
| `"sublinear" "routing"` | 3 | 1 |
| `"star" "routing" permutation` | 2 | 0 |
| `"star network" "permutation"`, `"star" "qubit permutation"`, each | 0 | 0 |
| `"routing time"` | 0 | 1 |
| `"2206.01766"` | 1 | 0 |

The earlier paper and Schoute both led to [issue 3821](https://github.com/OpenRSI-Foundation/physics-commons/issues/3821), which compares gate counts for parity and token routing on square grids with random cubic targets. [Issue 3840](https://github.com/OpenRSI-Foundation/physics-commons/issues/3840) asks whether a single transfer amplitude can approach unit magnitude for a fixed adjacency matrix. [Issue 3035](https://github.com/OpenRSI-Foundation/physics-commons/issues/3035) concerns entanglement distribution from graph states. The closed star/qubit hit [2011](https://github.com/OpenRSI-Foundation/physics-commons/issues/2011) gives bounds on concurrence, and the closed routing-time hit [1029](https://github.com/OpenRSI-Foundation/physics-commons/issues/1029) treats a Rydberg CZ gate. None has the same hardware model and full-register permutation objective.

I found no Physics Commons duplicate in the records checked as of the audit date.
