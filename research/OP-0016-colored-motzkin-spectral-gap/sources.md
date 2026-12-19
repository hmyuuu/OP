# Sources and uniqueness record

## Primary evidence

Adishree Srinivasan, Ritajit Kundu and Ajit C. Balram, [*MacMahon necklaces meet Motzkin spin chains*](https://arxiv.org/abs/2612.18751v1), arXiv:2612.18751v1, submitted 11 December 2026. The [current arXiv record](https://arxiv.org/abs/2612.18751) listed only v1 at review. The primary category is cond-mat.str-el. I opened the [14-page PDF](https://arxiv.org/pdf/2612.18751v1) directly, checked the title page against the record and read the model, gap construction and outlook. The downloaded PDF was 1,016,403 bytes with SHA-256 `b3ee49fb01f2e90d141bee453290f9c114792d95c1896ca6df772df306f27d25`.

| PDF location | What was checked |
| --- | --- |
| [pp. 2–3, Eqs. (5)–(8)](https://arxiv.org/pdf/2612.18751v1#page=2) | Three difference vectors per color, each divided by $\sqrt2$. Taking their outer products gives the factor $1/2$ in $P$. The pair term is $`ff\leftrightarrow u_c d_c`$. |
| [p. 3, Eq. (10)](https://arxiv.org/pdf/2612.18751v1#page=3) | Every ordered $`u_c d_r`$ with $c\ne r$ incurs unit energy. This is the diagonal contribution of 2 in the integer matrix $2H$. |
| [p. 4, Eqs. (11), (13)](https://arxiv.org/pdf/2612.18751v1#page=4) and [p. 5, Eqs. (16a)–(16c)](https://arxiv.org/pdf/2612.18751v1#page=5) | The ring includes the oriented wraparound bond and omits the open-chain boundary projectors. Each color charge counts up minus down steps. The moves preserve all charges. The reversed down–up pair has no such reaction. |
| [p. 9, Sec. III.F, Fig. 3](https://arxiv.org/pdf/2612.18751v1#page=9) | The reported kernel dimensions are 51, 95 and 175 for two colors at four, five and six sites, and 575 for three colors at five sites. The verifier obtains them by component enumeration without an eigenvalue tolerance. |
| [pp. 9–10, Sec. III.G, Fig. 4](https://arxiv.org/pdf/2612.18751v1#page=10) | The paper reports a change to the one-flat-step minimum at sizes 6 and 8 for two and three colors, respectively. The local checker independently resolves the two-color comparison at sizes 5 and 6. The three-color crossover is attributed to the authors’ finite-size data. |
| [pp. 10–11, Eqs. (37)–(41)](https://arxiv.org/pdf/2612.18751v1#page=11) | For color period $p$, one lap rotates the colors once, so the configuration cycle has $Np$ vertices. Substituting a Fourier wave into Eq. (38) gives Eq. (40). With $p=N-1$, Eq. (41) gives $g_N$. Expanding $1-\cos x=x^2/2+O(x^4)$ gives $g_N\sim 2\pi^2/N^4$. |
| [p. 12, end of Sec. III.G](https://arxiv.org/pdf/2612.18751v1#page=12) and [p. 13, Sec. IV, paragraph on spin waves](https://arxiv.org/pdf/2612.18751v1#page=13) | The paper calls Eq. (41) an upper bound on the global gap. For all colors $s\ge2$ at sufficiently large lengths the authors identify the missing exclusion of lower excitations and write “we have not been able to prove this.” This is an explicit open question in prose. |

The notation $g_N$, the polynomial test $H^2-g_NH\succeq0$, and the integer certificates in this package are our reformulations and checks. The paper does not claim a theorem of eventual equality. For $E\ge0$, $E(E-g_N)$ is negative precisely on $(0,g_N)$. The cycle supplies the endpoint $g_N$, which proves the test is equivalent to the proposed equality.

## Openness search

On 20 December 2026 in Taipei, I searched the paper title, the arXiv ID, the authors, and combinations of *periodic colored Motzkin*, *spin wave*, *necklace*, *global gap*, *spectral gap*, *lower bound*, *proof*, and *inverse fourth power*. I also checked results for periodic uncolored chains and open boundary conditions to distinguish their hypotheses. I found no proof or disproof of eventual equality for the interacting colored ring. Search coverage is limited to public, discoverable work at the cutoff.

## Duplicate search

I compared the full model, observable and quantifiers against both [founding data](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) and [contribution data](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json). The scan included every JSON field, including solution and activity text. The founding file had 5,559 problem records. The contribution file had 427 problem records, 1,767 solutions, four revisions and one review. These inventories overlap. I also checked all 85 entries in the [benchmark and frontier list](https://openrsi.foundation/openrsi-physics/data/commons.json). No ID, surname or distinctive topic term matched there. Problem 87 concerns the spin-2 Heisenberg chain, which has a different Hamiltonian.

For [GitHub issues](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue), I first used repository-scoped search without a status filter, then separately with open and closed filters. I also read the [public state=all listing](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&sort=created&direction=asc&per_page=100) in ascending creation order through the final page, following GitHub’s next links for deep pages. From 16:24:10 to 16:26:13 UTC on 19 December this returned 3,613 distinct entries through #3812. Excluding two pull requests left 1,869 open and 1,742 closed issues. A [newest-first refresh](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&sort=created&direction=desc&per_page=100) at 16:28:02 UTC added #3813 and #3814, both unrelated. The combined scan covered **3,613 distinct public issue titles and bodies**. This count excludes pull requests and does not imply a full crawl of comments or linked materials.

| Search term, ignoring case | Founding occurrences | Contribution occurrences | GitHub issues with title or body matches |
| --- | ---: | ---: | --- |
| 2612.18751 | 0 | 0 | None |
| Motzkin | 0 | 0 | [#520](https://github.com/OpenRSI-Foundation/physics-commons/issues/520) |
| MacMahon | 0 | 0 | None |
| necklace or necklaces | 0 | 0 | [#1739](https://github.com/OpenRSI-Foundation/physics-commons/issues/1739) |
| one flat step, including hyphens | 0 | 0 | None |
| colored or coloured (spin) chain, unmatched color or colour, Fredkin | 0 | 0 | None |
| Srinivasan | 1 | 1 | [#2844](https://github.com/OpenRSI-Foundation/physics-commons/issues/2844), [#3047](https://github.com/OpenRSI-Foundation/physics-commons/issues/3047) |
| Kundu | 3 | 1 | [#17](https://github.com/OpenRSI-Foundation/physics-commons/issues/17), [#2991](https://github.com/OpenRSI-Foundation/physics-commons/issues/2991), [#3285](https://github.com/OpenRSI-Foundation/physics-commons/issues/3285), [#3768](https://github.com/OpenRSI-Foundation/physics-commons/issues/3768) |
| Balram | 3 | 0 | [#2964](https://github.com/OpenRSI-Foundation/physics-commons/issues/2964) |

Surname counts use whole words. For example, the substring Kundu also matched Kunduri, which I checked separately. The JSON matches concern black-hole stability (PC-47), a harmonic chain (PC-631), hard spheres (PC-1877), and fractional Hall excitations (PC-2610 and PC-2611). The contribution matches are in solutions #17 and #2844. A broader *spin-wave gap* hit in PC-570 concerns a doped iridate.

The GitHub Motzkin hit is Fourier–Motzkin elimination for a Bell polytope. The necklace hit concerns a spin representation in a review for PC-2227. The surname hits concern black holes, optical combs, transport, mobile Bell sectors, information or query complexity, and a spin-1 XY scar tower. Broader searches combined *spin chain*, *spin wave*, *frustration-free*, *periodic* and *gap*. [#2181](https://github.com/OpenRSI-Foundation/physics-commons/issues/2181) asks about convergence of gap bounds for injective matrix product states. [#2623](https://github.com/OpenRSI-Foundation/physics-commons/issues/2623) treats equilibration with few excitations. Neither asks for the lowest positive eigenvalue of this colored ring.

**Conclusion.** No duplicate was found. As a check on search quality, the first Chern-band candidate already appeared in [#3788](https://github.com/OpenRSI-Foundation/physics-commons/issues/3788). A quoted ID query missed that issue, but the surname search and direct body scan found it. I discarded that candidate.

## Snapshot fingerprints

SHA-256 hashes of the response bytes used in the scan follow. The GitHub page hash covers the concatenation of the decoded JSON bodies for pages 1–37 in order. The public datasets and third-party paper are not bundled.

| Input | SHA-256 |
| --- | --- |
| Founding JSON | `4cc639f624dea5361630b52de7565ef1417f464f8b59b771fb819c7c397caa4c` |
| Contributions JSON | `14af737fbefe290889b83a2e21d37b7781196564ef233811727ab25ccdd4a5a4` |
| Benchmark and frontier JSON | `5fb7b8961965c66f3d251b1cce75d5385f53ed2485ba7aba162472cf96b68171` |
| GitHub ascending issue pages | `f181fc105bc4f41da1e92ca88692f8484b1edac08e9c08f5fabfab2c3f62deaa` |
| GitHub newest 100 | `20e6833fe4658474c1357500a52a9a58f8302f3706175c82abdc725f2b55683f` |
