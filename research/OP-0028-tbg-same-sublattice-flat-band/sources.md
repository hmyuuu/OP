# Source and novelty checks

Checked on 21 December 2026. The proposal asks one question about the zero-energy spectrum of the standard continuum Hamiltonian. The checks below distinguish singularity at one momentum from flatness over the entire Bloch torus.

## What the primary papers establish

**Zhen Huang and Kevin D. Stubbs** · [Exactly flat bands beyond the chiral limit in Bistritzer–MacDonald Hamiltonians](https://arxiv.org/abs/2608.31147v1). The [20-page PDF](https://arxiv.org/pdf/2608.31147v1) carries the arXiv stamp 31 August 2026 and the manuscript date 1 September 2026. The issue uses the submission date. I opened the PDF directly and checked the typeset equations, including the conjugation bars.

[Section 5, page 17, second paragraph](https://arxiv.org/pdf/2608.31147v1#page=17) asks **“whether the discrete exceptional set in Theorem 2.4 can be removed”** for the standard model. The next clause specifies every nonzero $\lambda$. The preceding sentences distinguish this question at a fixed simple magic parameter from classification in the whole two-parameter plane.

| Locator in the PDF | Check against the proposal |
|---|---|
| [pp. 3–4, definitions before (2.1), (2.4) and (2.5)](https://arxiv.org/pdf/2608.31147v1#page=4) | $`P=2D_{\bar z}=-i(\partial_x+i\partial_y)`$. The coefficient $-iK$ and the weight $\omega^\ell$ occur in $U$ only. The phases in the first and second boundary components have opposite signs, starting with minus. |
| [p. 5, (2.6), definitions and Lemma 2.1(1)](https://arxiv.org/pdf/2608.31147v1#page=5) | The upper right block uses $\bar k$ and the adjoint. Simplicity refers to a one-dimensional chiral kernel for every $k$. The two chiral blocks together give two zero modes at $\lambda=0$. The definition of at least one flat band requires a nontrivial kernel everywhere. |
| [p. 6, (2.11)–(2.14), Theorem 2.2](https://arxiv.org/pdf/2608.31147v1#page=6) and [p. 15, Theorem 4.3](https://arxiv.org/pdf/2608.31147v1#page=15) | For a suitable symmetry-respecting real multiplier $f$, the profile $V=f p(z)\overline{p(-z)}$ gives at least two zero modes at all momenta for every real coupling. The classification concerns persistence for all couplings. An isolated return for the fixed standard $V$ is outside that conclusion. |
| [p. 7, Propositions 2.3 and 2.5, Theorem 2.4](https://arxiv.org/pdf/2608.31147v1#page=7) and [p. 12, proofs](https://arxiv.org/pdf/2608.31147v1#page=12) | At one momentum the compression of $\mathrm{diag}(W,W)$ to the chiral zero space is invertible. The Schur complement divided by $\lambda$ tends to this compression. One invertible fibre at small nonzero coupling then allows the analytic Fredholm argument at that same momentum. Its real singular couplings form a locally finite set. |
| [pp. 14–16, (4.9)–(4.13)](https://arxiv.org/pdf/2608.31147v1#page=16) | The paper relates vanishing of the compression everywhere to vanishing of $\mathrm{Im}(V(z)p(-z)\overline{p(z)})$. The included program independently recomputes the local polynomial contradiction for the standard harmonics. |

For clarity, let $Z_k$ denote the set of real couplings giving a kernel at $k$, at the fixed $\alpha_\star$. The definition gives $`\mathcal F=\bigcap_k Z_k`$. The proof on p. 12 takes $`\Sigma=Z_{k_0}`$ for one witness. Excluding flatness away from zero requires $`\bigcap_k Z_k=\{0\}`$. Requiring $`Z_{k_0}=\{0\}`$ at a prescribed $k_0$ would strengthen the question.

**Simon Becker and Maciej Zworski** · [From the chiral model of TBG to the Bistritzer–MacDonald model](https://doi.org/10.1063/5.0174062), *J. Math. Phys.* **65**, 062103, online 4 June 2024 ([publication metadata](https://api.crossref.org/works/10.1063/5.0174062)). The [arXiv record](https://arxiv.org/abs/2308.11555v1) dates the preprint to 22 August 2023. I checked [Eq. (1.7), p. 3](https://arxiv.org/pdf/2308.11555v1#page=3) and [Eq. (2.5), p. 6](https://arxiv.org/pdf/2308.11555v1#page=6) for matching potentials and fibre conventions. [Proposition 2, Eq. (2.17), p. 9](https://arxiv.org/pdf/2308.11555v1#page=9) gives kernel dimension at least two at each of $\pm K$ for all real $\alpha,\lambda$. Those two momenta alone cannot decide flatness.

## Check for a later resolution

Searches combined the primary ID and author pair with Bistritzer–MacDonald, exact flatness, exceptional couplings, absence of flat bands, beyond the chiral limit, nonchiral, non-chiral, same-sublattice and zero modes. I also looked for papers with related language that could settle the question without citing the main preprint. The following primary PDFs help distinguish the observables.

- [Dirac cones and magic angles in the Bistritzer–MacDonald TBG Hamiltonian, pp. 3–4](https://arxiv.org/pdf/2407.06316#page=3) studies generic Dirac cones and persistence of a magic-angle curve under a derivative hypothesis. The absence of a simple cone does not imply zero energy everywhere.
- [The First Magic Angle Beyond the Chiral Limit in Twisted Bilayer Graphene, p. 13, Fig. 7](https://arxiv.org/pdf/2609.08347#page=13) examines the energy scale at $\Gamma$ for selected angles and tunnelling ratios. This does not give the required universal exclusion or an all-momentum zero.
- [Asymptotic spacing in the chiral model of twisted bilayer graphene I, pp. 2–4](https://arxiv.org/pdf/2612.06926#page=3) and [Quantization Law for Magic Angles in Chiral Twisted Bilayer Graphene, p. 1](https://arxiv.org/pdf/2612.22737#page=1) concern the sequence along the chiral axis. The second paper claims a spacing law, so I dropped spacing as a candidate. Neither abstract claims exclusion for nonzero same-sublattice tunnelling.

I found no resolution of the selected question in these searches. This is a dated literature assessment.

## Physics Commons

The [issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) has 12 fields including confirmation and credit consent. The draft follows them in order. The [participation guide](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt) identifies the live registries and the issue search.

I searched decoded full records, including nested fields, across all subjects and statuses. The table counts **records** with a match in each JSON source and **issues** for each GitHub query. Local matching used Unicode normalization, case folding and common hyphen variants. GitHub uses its own phrase matching. The counts overlap.

| Term | [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | [Other problems](https://openrsi.foundation/openrsi-physics/data/commons.json) | [GitHub, both states](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue) |
|---|---:|---:|---:|---:|
| 2608.31147 | 0 | 0 | 0 | 0 |
| Stubbs | 0 | 0 | 0 | 0 |
| Huang | 123 | 88 | 5 | 219 |
| Zhen Huang | 0 | 0 | 0 | 2 |
| Bistritzer | 0 | 0 | 0 | 0 |
| TBG | 0 | 0 | 0 | 0 |
| twisted bilayer | 6 | 0 | 0 | 2 |
| bilayer graphene | 10 | 0 | 0 | 1 |
| magic angle | 4 | 0 | 0 | 3 |
| flat band | 15 | 10 | 0 | 19 |
| exact flatness | 1 | 0 | 0 | 6 |
| 2308.11555 | 0 | 0 | 0 | 0 |
| Becker | 4 | 3 | 0 | 10 |
| Zworski | 6 | 1 | 0 | 3 |

The founding snapshot contained 5,669 problems. Contributions contained 537 problem records, 2,178 solutions, four revisions and one review, plus activity metadata. The third list contained 85 problems. Additional searches included nonchiral, non-chiral, same-sublattice, graphene, moiré, MacDonald and chiral limit.

The [repository issue list](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100) provided a supplementary 1,000-issue sample. The **repository-wide searches** used the GitHub connector with no state restriction and a cross-check through the public search API with state=all and is:issue. Examples include [paper ID](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%222608.31147%22), [Bistritzer](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22Bistritzer%22), [Stubbs](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22Stubbs%22) and [Huang](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22Huang%22). The 219 distinct Huang hits split into 113 open and 106 closed. The two full-name hits [#3130](https://github.com/OpenRSI-Foundation/physics-commons/issues/3130) and [#3142](https://github.com/OpenRSI-Foundation/physics-commons/issues/3142) concern vortex measurements and dislocation scaling.

### Closest matches reviewed

- [PC-450](https://openrsi.foundation/openrsi-physics/#commons/p/PC-450), [PC-6671](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6671) and [PC-6672](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6672) address superconducting pairing and its approximations. [PC-908](https://openrsi.foundation/openrsi-physics/#commons/p/PC-908) concerns transport. The proposed observable is a single-particle Bloch kernel.
- [#2935](https://github.com/OpenRSI-Foundation/physics-commons/issues/2935), [#3377](https://github.com/OpenRSI-Foundation/physics-commons/issues/3377) and [#3408](https://github.com/OpenRSI-Foundation/physics-commons/issues/3408) optimize finite-range square-lattice Chern bands. [#4485](https://github.com/OpenRSI-Foundation/physics-commons/issues/4485) asks about the first direct gap in another Hamiltonian.
- [#155](https://github.com/OpenRSI-Foundation/physics-commons/issues/155) treats bounds on superconducting transition temperature. [#2182](https://github.com/OpenRSI-Foundation/physics-commons/issues/2182) is about pairing in a dilute gas. [#4468](https://github.com/OpenRSI-Foundation/physics-commons/issues/4468) treats Josephson harmonics of a twisted superconducting bilayer.

No matching problem or solution was identified. Search indexing and new submissions can change that assessment.
