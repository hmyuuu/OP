[New problem] Can a zero-energy flat band return in twisted bilayer graphene at nonzero same-sublattice tunnelling?

### Field

Condensed matter physics · flat bands in moiré materials

### Statement

Fix a simple real magic parameter $\alpha_\star$ of the chiral model of twisted bilayer graphene. Turn on same-sublattice tunnelling of strength $\lambda$ while keeping $\alpha_\star$ fixed. In the standard first-harmonic Bistritzer–MacDonald model, **prove or disprove** that for every such $\alpha_\star$,

```math
\mathcal F(\alpha_\star)
=\{\lambda\in\mathbb R:\ \dim_{\mathbb C}\ker H_k(\alpha_\star,\lambda)\ge 1
\text{ for every } k\in\mathbb C/\Lambda^\ast\}
=\{0\}.
```

One zero mode at each momentum suffices for a zero-energy flat band. The question concerns exact zero energy in the continuum model.

Use $z=x+iy$, $\langle z,w\rangle=\mathrm{Re}(z\overline w)$, $\omega=e^{2\pi i/3}$, $\Lambda=\mathbb Z+\omega\mathbb Z$, $K=4\pi/3$, and $`\Lambda^\ast=\{G\in\mathbb C:\langle\gamma,G\rangle\in 2\pi\mathbb Z\ \forall\gamma\in\Lambda\}`$. The tunnelling profiles are fixed by

```math
U(z)=-iK\sum_{\ell=0}^{2}\omega^\ell e^{i\langle z,\omega^\ell K\rangle},
\qquad V(z)=\sum_{\ell=0}^{2}e^{i\langle z,\omega^\ell K\rangle}.
```

For $s=0,1$, let $X_s$ be the space of two-component $H^s_{\rm loc}(\mathbb C)$ functions with the Sobolev norm on a fundamental cell and the boundary condition

```math
f(z+\gamma)=\mathrm{diag}(e^{-i\langle\gamma,K\rangle},e^{i\langle\gamma,K\rangle})f(z)
\quad(\gamma\in\Lambda).
```

Write $`P=-i(\partial_x+i\partial_y)`$. The differential operator $D_\alpha$ from $X_1$ to $X_0$ and the multiplication operator $W$ on $X_0$ are

```math
D_\alpha=\begin{pmatrix}P&\alpha U(z)\\ \alpha U(-z)&P\end{pmatrix},
\qquad W=\begin{pmatrix}0&V(z)\\V(-z)&0\end{pmatrix}.
```

The Bloch operator from $`X_1\oplus X_1`$ to $`X_0\oplus X_0`$ is

```math
H_k(\alpha,\lambda)=
\begin{pmatrix}
\lambda W&D_\alpha^\ast+\overline k I_2\\
D_\alpha+k I_2&\lambda W
\end{pmatrix},
```

where the adjoint uses the cell $L^2$ inner product. Here **simple real magic** means $\alpha_\star\in\mathbb R$ and $`\dim_{\mathbb C}\ker(D_{\alpha_\star}+k I_2)=1`$ for every $k\in\mathbb C$.

### Best known result

[Huang and Stubbs, 31 August 2026, pp. 5–7 and 12](https://arxiv.org/pdf/2608.31147v1#page=7) give two zero modes per momentum at $\lambda=0$ (Lemma 2.1). For the profiles above, Proposition 2.5 supplies a momentum $k_0$ where the tunnelling perturbation projected onto those two modes is invertible. Proposition 2.3 excludes zero at $k_0$ for $`0<|\lambda|<\delta`$ for some $`\delta>0`$. The proof of Theorem 2.4 gives

```math
\mathcal F(\alpha_\star)\subseteq
\Sigma_{k_0}=\{\lambda\in\mathbb R:\ker H_{k_0}(\alpha_\star,\lambda)\ne\{0\}\},
```

with $`\Sigma_{k_0}`$ finite on every bounded interval. A nonzero member of this larger set could still fail the zero-mode test at a different momentum. The open question is whether any nonzero coupling passes it everywhere.

### Why it matters

[Becker and Zworski, Proposition 2](https://arxiv.org/pdf/2308.11555v1#page=9) show that the two momenta $\pm K$ retain zero modes for every real coupling. [Huang and Stubbs, Theorem 2.2](https://arxiv.org/pdf/2608.31147v1#page=6) construct other tunnelling profiles that preserve zero modes across the entire Brillouin zone. Resolving this question would tell us whether the standard three harmonics can ever recover that exact flatness once same-sublattice tunnelling is present.

### How an answer can be checked

For exclusion, prove that for **each** simple real $\alpha_\star$ and **each** real $\lambda\ne 0$ there exists a momentum with trivial kernel. The momentum may depend on both parameters.

A counterexample must specify one such $\alpha_\star$ and one real $\lambda\ne 0$, establish the simple magic hypothesis, and prove that the full Bloch operator has a nontrivial kernel at **every** momentum. Exact implicit parameter definitions with rigorous existence proofs suffice.

Expert review is required. A computer-assisted proof should include reproducible error bounds for omitted Fourier modes, parameter coverage and any extension from a momentum mesh. Small bandwidths, zeros at selected momenta and singular finite truncations alone cannot certify exact flatness.

### Sources

1. Zhen Huang and Kevin D. Stubbs, [Exactly flat bands beyond the chiral limit in Bistritzer–MacDonald Hamiltonians](https://arxiv.org/abs/2608.31147v1), 2026 preprint. [Section 5, p. 17, second paragraph](https://arxiv.org/pdf/2608.31147v1#page=17) explicitly asks whether the exceptional couplings can be eliminated. [Equations (2.4)–(2.6)](https://arxiv.org/pdf/2608.31147v1#page=4) fix the model.
2. Simon Becker and Maciej Zworski, [From the chiral model of TBG to the Bistritzer–MacDonald model](https://doi.org/10.1063/5.0174062), *Journal of Mathematical Physics* **65**, 062103 (2024). [Preprint, Proposition 2 and Eq. (2.17)](https://arxiv.org/pdf/2308.11555v1#page=9).

### Materials

Local review package only. No public link has been created.

### Tools used

OpenAI Codex, public web and GitHub searches, PDF rendering and Python standard-library arithmetic.

### AI trajectory

The local review package includes a redacted activity log at `log.md`. No public trajectory link has been created.

### Contributors

[Proposer name pending] | [Affiliation pending] | | | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
