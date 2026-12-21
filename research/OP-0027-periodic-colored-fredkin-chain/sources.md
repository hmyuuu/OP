# Sources and duplicate check

Checked on 21 December 2026. The finding is **no duplicate or prior general solution located** for the specified periodic colored Fredkin problem. This is a dated search result.

## What the papers establish

**The open question.** Adishree Srinivasan, Ritajit Kundu and Ajit C. Balram, [*MacMahon necklaces meet Motzkin spin chains*](https://arxiv.org/abs/2612.18751v1), 11 December 2026, cond-mat.str-el. In the [primary PDF, Sec. IV, p. 13, bottom left](https://arxiv.org/pdf/2612.18751v1#page=13), the authors identify the periodic colored Fredkin chain, recall its one-color limit and write

> It remains to be seen what combinatorial structures label the connected classes of the colored Fredkin chain.

The preceding sentences describe counting classes that satisfy the projector constraints. The proposal turns that question into an exact classification and count. The requirements on the form of a certificate, the range starting at three distinct sites, and the finite test table are our specifications. The paper gives no explicit colored Fredkin Hamiltonian in that paragraph. Its solved necklace count is for a chain with flat steps.

**Choice of local rules.** Ramis Movassagh, [*The gap of Fredkin quantum spin chain is polynomially small*](https://doi.org/10.4310/AMSA.2018.v3.n2.a5), Annals of Mathematical Sciences and Applications 3 (2018), 531–562. Checked [arXiv:1609.09160v2](https://arxiv.org/abs/1609.09160v2), [pp. 5–6, Fig. 3](https://arxiv.org/pdf/1609.09160v2#page=6) and [p. 16, Eq. (8) and definitions immediately below](https://arxiv.org/pdf/1609.09160v2#page=16).

- The two three-site vectors exchange a same-color peak with an up or down step of arbitrary color. A mismatched up–down pair cannot itself move as a peak.
- The displayed recoloring vector has two letters on each side, even though it is grouped with the three-site terms. We apply it on the two sites, with identity on any spectator. The difference vectors have normalization $1/\sqrt{2}$, hence their projectors have prefactor $1/2$.
- The cross term marks an up step followed by a down step of a different color. It is diagonal. Omitting endpoint fields and applying every bulk rule at every cyclic starting site defines our periodic version of that open chain. Using one copy per unordered recoloring pair only changes positive multiplicities, which leave the kernel unchanged.

**One-color check.** Olof Salberger and Vladimir Korepin, [*Fredkin Spin Chain*](https://arxiv.org/abs/1605.03842v1), May 2016. The [primary PDF, §2.4.1, pp. 11–13](https://arxiv.org/pdf/1605.03842v1#page=11) explains why periodic uncolored words of zero imbalance have a parity split. [§3, pp. 13–17](https://arxiv.org/pdf/1605.03842v1#page=13) studies a colored model using a covariant basis and boundary terms. Its orbit labels cannot simply be assumed to classify the periodic product-word graph defined here.

Andrei G. Pronko, [*Symmetries of the periodic Fredkin chain*](https://doi.org/10.1088/1751-8121/ae1644), J. Phys. A 58 (2025), 445204, [arXiv:2507.18291v2](https://arxiv.org/abs/2507.18291v2), 30 September 2025. Verified the [cyclic sum on p. 3, Eqs. (2.2)–(2.3)](https://arxiv.org/pdf/2507.18291v2#page=3) and [Theorem 1, Eqs. (2.4)–(2.5) and footnote 1 on p. 5](https://arxiv.org/pdf/2507.18291v2#page=5). The footnote explicitly corrects the earlier misprint on p. 12 of the 2016 preprint. There is one translation-even ground state in each of the $N+1$ magnetization sectors. Even $N$ has one additional translation-odd balanced state. These give the verifier's one-color expectations.

**Independent deductions.** For each fixed spectator word, the expectation of a move projector is half the squared modulus of the difference between the two amplitudes. A diagonal mismatch contributes the squared modulus of its amplitude. The sums are nonnegative, and all-up states have energy zero. Hence the kernel has one basis vector per component without a mark. The numerical table follows from two enumerations of these rules. No finite-size result in the proposal is attributed to a paper.

## Openness search

Used web and arXiv literature searches for the exact primary title and identifier, the question's wording, and variants combining periodic, cyclic or ring with colored or coloured Fredkin, Dyck words, equivalence classes, connected sectors, ground-state degeneracy, unmatched colors, local moves, irreducible strings and fragmentation. Also checked the cited uncolored and open-chain results against the boundary conditions and alphabet. No result located supplied a complete invariant and survival criterion for these ring moves. Claims about open chains, one-color periodic chains and Motzkin chains have different hypotheses.

## Physics Commons search

Both live site exports were downloaded, parsed in full and searched case-insensitively across fields including source lists, solutions and metadata. Counts below use top-level records within each collection. For GitHub the units are distinct issues with the term in their title or body. A match can be a substring of another name.

- [Founding data](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) reported 5,669 problems and generation at 2026-12-17 20:44:03 UTC.
- [Contribution data](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) reported activity updated 2026-12-21. It contained 537 problem records, 2,178 solution records, four revisions and one review.
- [Public issues, all states](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100&sort=created&direction=desc) and [issue search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue) were searched with no state restriction. The direct review covered 4,391 distinct public issues, 2,233 open and 2,158 closed. The [GitHub count for the cutoff](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20created%3A%3C%3D2026-12-21T12%3A27%3A11Z&per_page=1&sort=created&order=desc) was 4,391 with complete results. The newest was #4592. Pull requests were excluded.

| Search string | Founding | Contributions | Issues |
|---|---:|---:|---:|
| Fredkin | 1 | 1 | 0 |
| Dyck | 0 | 0 | 0 |
| connected classes | 0 | 0 | 0 |
| peak recolor / peak exchange, each | 0 | 0 | 0 |
| colored spin / coloured spin, each | 0 | 0 | 0 |
| Motzkin | 1 | 1 | 3 |
| necklace | 1 | 1 | 3 |
| [2612.18751](https://arxiv.org/abs/2612.18751) | 1 | 1 | 2 |
| [1609.09160](https://arxiv.org/abs/1609.09160) | 0 | 0 | 0 |
| [1605.03842](https://arxiv.org/abs/1605.03842) | 0 | 0 | 0 |
| [2507.18291](https://arxiv.org/abs/2507.18291) | 0 | 0 | 0 |
| Srinivasan | 2 | 2 | 4 |
| Kundu | 13 | 5 | 11 |
| Balram | 3 | 1 | 3 |
| Movassagh | 0 | 0 | 1 |
| Salberger | 0 | 0 | 0 |
| Korepin | 2 | 1 | 0 |
| Pronko | 1 | 1 | 0 |

**Closest match.** The two exports each contain [PC-90517](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90517), stored as PC-090517. Each occurrence of Fredkin is in a background title in its source list. [Proposal #3827](https://github.com/OpenRSI-Foundation/physics-commons/issues/3827) asks about the first strictly positive eigenvalue of a Motzkin model with a flat letter and two-site moves. [Solution #4515](https://github.com/OpenRSI-Foundation/physics-commons/issues/4515) addresses some imbalance sectors. Those are the two issue hits on the source identifier. The present graph has $2s$ letters, three-site peak exchanges and two-site recolorings. Its target is connectivity and the dimension of the zero-energy subspace.

The remaining Motzkin and necklace matches were [#520](https://github.com/OpenRSI-Foundation/physics-commons/issues/520) on a Bell polytope and [#1739](https://github.com/OpenRSI-Foundation/physics-commons/issues/1739) on spectral statistics. Surname-only hits covered other problems, including integrable-chain transport, thermal propagation and a spin-2 interpolation. Neither journal DOI in the proposal appeared in any of the three searches.

## Snapshot fingerprints

SHA-256 of the downloaded JSON payloads after HTTP decompression.

- [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) — D3B3643CCDF2E02B5423D3FBA2F736FB7D87BF9E2F31C9C9C1C5C3ED97A486AA
- [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) — 237D0F73B1A59FDE548B4DB72A52EAA3CB3F034AF148B94D7572AC44B752B3A5

The intake fields follow the [Physics Commons issue form for literature-based open problems](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). The evidence is local and no consent is implied.
