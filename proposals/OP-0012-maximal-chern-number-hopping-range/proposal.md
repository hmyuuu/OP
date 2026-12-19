# [New problem] What is the largest Chern number at each hopping range in the isotropic square-lattice Qi–Wu–Zhang model?

### Field

Condensed matter physics · topological phases · two-band Chern insulators

### Statement

**Find an exact expression for the maximum absolute lower-band Chern number $M_N$ for every positive integer $N$.** The hopping range includes the first $N$ distinct distance shells of the unit square lattice. The model and the open question are those of [Arriagada Cortés and Juričić, pp. 1–2 and 6](https://arxiv.org/pdf/2609.31437v1#page=6).

Let $\rho_N$ be the $N$-th smallest distinct positive integer of the form $a^2+b^2$ with $a,b\in\mathbb Z$. Use one representative per displacement orbit,

```math
D_N=\{(a,b)\in\mathbb Z^2:a\ge b\ge0,\quad 0<a^2+b^2\le\rho_N\}.
```

For $(x,y)\in(\mathbb R/2\pi\mathbb Z)^2$ define

```math
\begin{aligned}
A_{ab}(x,y)&=\sin(ax)\cos(by)+\sin(bx)\cos(ay),\\
B_{ab}(x,y)&=\cos(ax)\cos(by)+\cos(bx)\cos(ay),\\
X(x,y)&=\sum_{(a,b)\in D_N}\tau_{ab}A_{ab}(x,y),\qquad Y(x,y)=X(y,x),\\
m(x,y)&=\mu_0+\sum_{(a,b)\in D_N}\nu_{ab}B_{ab}(x,y).
\end{aligned}
```

All $`\tau_{ab},\nu_{ab},\mu_0`$ are independent real numbers, including zero. Only the two terms within each displayed harmonic share their coefficient. In particular $(5,0)$ and $(4,3)$ have independent amplitudes even though both enter at $\rho_{13}=25$.

Take the two-orbital Bloch Hamiltonian $`H=X\sigma_x-Y\sigma_y+m\sigma_z`$, with the Pauli matrices. Require $d=(X,-Y,m)$ to be nonzero everywhere. Set $`\hat d=d/\|d\|`$ and use the occupied lower band, with the convention of [Supplement Section SII, Eq. (S9)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=4).

```math
C=-\frac{1}{4\pi}\int_{[0,2\pi]^2}
\hat d\cdot(\partial_x\hat d\times\partial_y\hat d)\,dx\,dy,\qquad
M_N=\max_{\tau,\nu,\mu_0\ \mathrm{gapped}}|C|.
```

Give a formula or explicit recurrence from the shell data with a proof of sharpness for every $N$. The aim is to evaluate the maximum, including the freedom to move the zeros of $X+iY$ by varying the hopping. An optimization that leaves this step unresolved simply restates the question.

### Best known result

[Arriagada Cortés and Juričić, 25 September 2026, p. 5, Table I and surrounding text](https://arxiv.org/pdf/2609.31437v1#page=5) give sharp results through shell 13.

| Shell $N$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Squared radius $\rho_N$ | 1 | 2 | 4 | 5 | 8 | 9 | 10 | 13 | 16 | 17 | 18 | 20 | 25 |
| Orbits in $D_N$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 14 |
| Maximum $M_N$ | 1 | 3 | 6 | 8 | 12 | 17 | 19 | 23 | 28 | 30 | 36 | 40 | 51 |

The first twelve values satisfy $`M_N\le 2\rho_N`$. Shell 13 gives $`51>50`$, ruling out that extrapolation. For arbitrary $N$, let $P_N$ be the convex hull of all sign changes and coordinate permutations of the vectors in $D_N$. The general bound $`M_N\leq\mathrm{Area}(P_N)`$ from [Eq. (S22), p. 5](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=5) permits up to 74 at shell 13.

As the authors write in their [outlook, p. 6](https://arxiv.org/pdf/2609.31437v1#page=6), “An exact expression for the maximal Chern number at arbitrary hopping range also remains open.”

### Why it matters

The Chern number sets the quantized Hall response of a filled band. The examples at shells 11 and 12 both have 88 physical hybridization zeros, yet they attain 36 and 40 because their mass functions can distinguish opposite vortex charges to different degrees. A sharp law would quantify the topology attainable with a given set of hopping distances. [Main paper, pp. 1 and 5](https://arxiv.org/pdf/2609.31437v1#page=5)

### How an answer can be checked

A complete proof must bound $|C|$ for every allowed gapped Hamiltonian and show that each bound is attained. It must account for vanishing coefficients and degenerate hybridization zeros, for instance by a justified gap-preserving perturbation. A formula fitting the thirteen data points alone is insufficient.

For an explicit witness with only simple zeros $k_i$ of $(X,Y)$, isolate **all** such zeros on the torus, certify $m(k_i)\ne0$, and sum

```math
C=\tfrac12\sum_i
\mathrm{sgn}\det\!\left(\frac{\partial(X,Y)}{\partial(x,y)}\right)_{k_i}
\mathrm{sgn}m(k_i).
```

This is [Eq. (4), p. 2](https://arxiv.org/pdf/2609.31437v1#page=2). A certified degree computation on the entire torus also works and allows nonsimple zeros. The accompanying offline test reproduces all thirteen witness values by that route. Expert review is needed for the proof at arbitrary range.

### Sources

- Christopher Arriagada Cortés and Vladimir Juričić, [*Maximal Chern Numbers from Finite-Range Hopping*, arXiv:2609.31437v1](https://arxiv.org/abs/2609.31437v1), 25 September 2026. [Main PDF](https://arxiv.org/pdf/2609.31437v1), especially Eqs. (1)–(4), Table I and the final paragraph of the outlook.
- Same authors, [arXiv-hosted Supplemental Material](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf), Sections SI–SII for conventions, Sections SIII–SXV for examples and Sections SXVI–SXVII for the upper bounds and verification.

### Materials

Local review package with an independent Python check and recorded output. No public materials link.

### Tools used

OpenAI Codex, web and GitHub searches, GitHub REST API and Python standard library.

### AI trajectory

The local `log.md` summarizes the search and verification steps. The package omits the full session export.

### Contributors

[Proposer to supply their name, affiliation, optional profile and GitHub handle, and role before submission.]

### Confirmation

- [ ] The proposer confirms original wording, attribution and source accuracy.
- [ ] The proposer accepts the [form’s licensing and archival terms](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml).

### Credit consent

- [ ] All contributors agree to the form’s authorship terms.
- [ ] All contributors agree to public display of names and affiliations.
