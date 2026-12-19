# [New problem] Do finite-band far fields determine every real Schwartz potential in 3D?

### Field

Optics and photonics — inverse scattering of scalar waves

### Statement

Illuminate a medium with plane waves from every direction and record both amplitude and phase in every outgoing direction. Can two distinct, rapidly decaying potentials give identical measurements throughout a finite band?

Fix arbitrary $`0<k_-<K<\infty`$. The unknown $V$ is a real, wavenumber-independent function on $\mathbb R^3$ in the Schwartz class. This means $V$ is smooth and $(1+|x|)^m|\partial^\alpha V(x)|$ is bounded for every nonnegative integer $m$ and multi-index $\alpha$. The potential may extend to infinity.

Let $S^2$ be the unit sphere. For each $k\in[k_-,K]$ and incident direction $d\in S^2$, take the outgoing solution

```math
(-\Delta+V-k^2)u_V=0,\qquad u_V(x,k,d)=e^{ikd\cdot x}+u_V^s(x,k,d).
```

At $x=r\theta$, impose $`r(\partial_r-ik)u_V^s(r\theta,k,d)\to0`$ uniformly in $\theta\in S^2$ as $r\to\infty$. Define the complex far field by

```math
u_V^s(r\theta,k,d)=\frac{e^{ikr}}r A_V(k,\theta,d)+O(r^{-2}).
```

**Prove or disprove injectivity.** For arbitrary such $`V_1,V_2`$, does the following equality imply $`V_1=V_2`$ everywhere in $\mathbb R^3$?

```math
A_{V_1}(k,\theta,d)=A_{V_2}(k,\theta,d)
\quad\forall (k,\theta,d)\in[k_-,K]\times S^2\times S^2.
```

### Best known result

Let $`q=V_1-V_2`$ and $`\widehat q(\xi)=\int_{\mathbb R^3} e^{-ix\cdot\xi}q(x)\,dx`$. Equal exact data force $\widehat q(\xi)=0$ for $`|\xi|<2K`$ by [Novikov and Henkin (1987), Corollary 2.5a](https://doi.org/10.1070/RM1987v042n03ABEH001419), applied at interior energies approaching $K^2$.

[Qiu, Xu and Zhao (10 October 2026), §5, p. 12](https://arxiv.org/pdf/2610.14978#page=12) obtain uniqueness if the difference also satisfies

```math
\sum_{j=1}^{\infty}\left\|\,|x|^{2j}q\,\right\|_{L^2(\mathbb R^3)}^{-1/(2j)}=\infty .
```

A zero norm already forces $q=0$. Otherwise the condition lets one apply [Bhowmik, Pusti and Ray, Theorem 1.3 with p=2](https://arxiv.org/pdf/2103.07667#page=3) to $\widehat q$. Schwartz decay guarantees finite moments but need not give this divergence. For example, a nonzero smooth, real, even Fourier profile supported in $`3K<|\xi|<4K`$ has a real Schwartz inverse transform and a gap around zero. The theorem rules out divergence for that example. Qiu, Xu and Zhao explicitly leave the unrestricted implication open.

### Why it matters

In this scalar wave model the first Born approximation samples the potential only at spatial frequencies $k(\theta-d)$ of magnitude at most $2K$. The exact amplitude includes repeated scattering through the total field in [Qiu, Xu and Zhao, Eq. (1.6)](https://arxiv.org/pdf/2610.14978#page=3). The question asks whether that extra information determines all finer spatial structure when the exterior tail is unknown.

### How an answer can be checked

A positive answer must prove injectivity for the entire stated class and every positive-length band. Any continuation beyond the measured band must be justified for Schwartz tails. A negative answer must establish the existence of two different admissible potentials for one such band, with rigorous equality of their full complex far fields for all incident and observation directions throughout the band.

Experts can check the boundary condition, potential class, quantifiers and exact scattering identity. A Fourier gap passes a necessary test only. Matching first Born terms, intensities or finitely sampled data cannot certify a counterexample.

### Sources

- D. Qiu, X. Xu and Y. Zhao, [Uniqueness and stability for inverse potential scattering with multiple wavenumbers](https://arxiv.org/abs/2610.14978), 2026. [§5 states the open problem](https://arxiv.org/pdf/2610.14978#page=12).
- R. G. Novikov and G. M. Henkin, [The d-bar-equation in the multidimensional inverse scattering problem](https://doi.org/10.1070/RM1987v042n03ABEH001419), 1987, Corollary 2.5a.
- M. Bhowmik, S. Pusti and S. K. Ray, [A theorem of Chernoff on quasi-analytic functions for Riemannian symmetric spaces](https://arxiv.org/abs/2103.07667), 2021 preprint, Euclidean Theorem 1.3.

### Materials

No public link. The problem is self-contained.

### Tools used

OpenAI Codex for literature search, drafting and verification, GitHub search for overlap checks, and Python 3 for exact arithmetic.

### AI trajectory

No public trajectory link. The local package includes a research log.

### Contributors

[Proposer's full name] | [Affiliation or Independent researcher] | | | proposer

### Confirmation

- [ ] I confirm original wording or attributed quotations and genuine sources.
- [ ] I accept the issue form's CC BY 4.0 and archival terms.

### Credit consent

- [ ] All listed contributors consent to authorship according to contribution.
- [ ] The website may display contributors' names and affiliations.
