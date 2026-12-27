# [New problem] Can two Bell pairs attain the Bayesian Nagaoka–Hayashi bound for a noisy qubit rotation?

### Field

Quantum Estimation and Quantum Metrology — Bayesian multiparameter channel estimation

### Statement

A single unknown rotation vector $\theta\in\mathbb R^3$ is drawn uniformly by volume from the ball $`D=\{\theta:\|\theta\|_2\le R\}`$ with $R=\pi/4$. Both channel uses see the **same** $\theta$. Let $`\sigma=(\sigma_x,\sigma_y,\sigma_z)`$ be the Pauli matrices and set

```math
U_\theta=\exp(-i\theta\cdot\sigma),\qquad
\Lambda_\theta(T)=\tfrac12 U_\theta T U_\theta^\dagger
                     +\tfrac12\mathrm{Tr}(T) I_2/2 .
```

Use two fixed Bell pairs in parallel. On each pair the first qubit is retained and the second undergoes $\Lambda_\theta$, with independent depolarization. For $|\Phi\rangle=(|00\rangle+|11\rangle)/\sqrt2$ the four-qubit state on $\mathcal H=(\mathbb C^2)^{\otimes4}$ is

```math
\rho_\theta=\big[(\mathrm{id}\otimes\Lambda_\theta)(|\Phi\rangle\langle\Phi|)\big]^{\otimes2}.
```

Allow any joint positive operator-valued measure (POVM) $M(dt)$ on $\mathcal H$ with $`\int_D M(dt)=I_{16}`$, reporting $t\in D$ as the estimate. Projection onto $D$ never increases the squared loss. With $\mathbb E$ denoting the stated prior, define

```math
R_{\mathrm{phys}}=\inf_M \frac13\,\mathbb E\int_D
\|t-\theta\|_2^2\,\mathrm{Tr}(\rho_\theta M(dt)),\qquad
A=\mathbb E\rho_\theta,\qquad B_i=\mathbb E(\theta_i\rho_\theta).
```

The Bayesian Nagaoka–Hayashi (NH) relaxation for this fixed probe is

```math
R_{\mathrm{NH}}=\frac{\pi^2}{80}+
\inf_{X,L}\frac13\sum_{i=1}^3
\mathrm{Tr}(A L_{ii}-2B_i X_i),\qquad
\begin{pmatrix}L&X\\ X^\dagger&I_{16}\end{pmatrix}\succeq0 .
```

Here $X$ is a block column of three Hermitian $16\times16$ matrices $X_i$, and $L$ is a $3\times3$ block array with $`L_{ij}=L_{ji}=L_{ij}^\dagger`$. These are all the constraints. Each physical measurement induces feasible moments $`X_i=\int t_i M(dt)`$ and $`L_{ij}=\int t_i t_j M(dt)`$ with exactly its risk, so $`R_{\mathrm{NH}}\le R_{\mathrm{phys}}`$.

**Is $`R_{\mathrm{phys}}=R_{\mathrm{NH}}`$ for this experiment?** Prove equality or a strictly positive gap. The probe, noise probability $1/2$, prior and number of uses are fixed. There is no unbiasedness constraint.

### Best known result

Suzuki [2, Theorem 4 in the linked manuscript] established the Bayesian NH lower bound. Bia and Gagatsos [1, Sec. VI and Fig. 2] studied exactly this Bell-pair case alongside probe optimization. At 21 radial estimate points they report an achieved risk about $9.6\times10^{-6}$ above the computed bound for the fixed Bell probe. On the tested grids with at least 170 points this difference fell below $10^{-6}$. These discrepancies involve a discretized strategy and a numerical lower bound. The authors explicitly leave exact attainment unresolved.

### Why it matters

This experiment asks whether a collective readout of four qubits can realize the precision predicted by a tractable matrix optimization [1, 2]. An equality proof would certify attainability for a noisy three-parameter channel. A strict gap would quantify a limitation of the relaxation hidden by the numerical agreement in [1].

### How an answer can be checked

For equality, one possible certificate is a normalized POVM and an NH dual feasible point with matching costs. It suffices to consider at most 257 outcomes. Write $`M(dt)=16P(t)\,d\mu(t)`$, where $d\mu=\mathrm{Tr}(M(dt))/16$ is a probability measure and $P(t)$ has trace one almost everywhere. The pair consisting of $P(t)$ and its scalar cost at $t$ ranges over a compact set of real affine dimension at most $255+1$ when all density matrices and $t\in D$ are allowed. Carathéodory's theorem preserves the average of both with at most 257 terms.

For a gap, it suffices to give an NH feasible point of total cost $b$ and a Hermitian $Y$ such that

```math
\big(\|t\|_2^2 A-2\sum_i t_i B_i\big)/3\succeq Y
\quad(t\in D),\qquad \pi^2/80+\mathrm{Tr}(Y)>b .
```

Integrating this inequality against any POVM proves separation. A checker can verify dimensions, normalization, matrix identities and certified positivity. A proof must cover the continuum wherever it is used. A finite grid or a small solver residual alone cannot settle equality.

### Sources

1. Leo Bia and Christos N. Gagatsos, [Saturating the Bayesian Nagaoka-Hayashi bound within numerical precision for the depolarization SU(2) rotation channel](https://doi.org/10.1103/p7vp-vyxf), *Physical Review A* **114**, 052401 (2026). [Author manuscript](https://arxiv.org/pdf/2607.15398v2), pp. 3–7, Eqs. (8), (15)–(18), (29), Sec. VI and Fig. 2.
2. Jun Suzuki, [Bayesian Nagaoka-Hayashi Bound for Multiparameter Quantum-State Estimation Problem](https://doi.org/10.1587/transfun.2023TAP0014), *IEICE Transactions on Fundamentals of Electronics, Communications and Computer Sciences* **E107.A** (3), 510–518 (2024). [Author manuscript](https://arxiv.org/pdf/2302.14223v2), Theorem 4 and Proposition 5.

### Materials

The accompanying files are `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. Run `python3 verify_proposal.py` for rational consistency checks and outer bounds. No public materials link has been created.

### Tools used

OpenAI Codex, web and literature search, DOI and citation indexes, GitHub issue search, Python 3 standard library.

### AI trajectory

See the redacted work summary in `sources.md` under “AI trajectory” and the reproducible queries in `duplicate_check.md`.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
