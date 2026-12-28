# [New problem] How much stellar phase information can two shared photons recover with passive optics?

### Field

Quantum metrology · distributed phase estimation · optical interferometry

### Statement

Two telescopes receive one stellar photon between them. They also share two auxiliary photons. **Determine the sharp fraction of the stellar phase information recoverable by fixed local passive optics and photon counting.**

Write $`a_j^\dagger,b_j^\dagger`$ for creation operators at telescopes $A,B$. In the one-photon basis $|A\rangle=a_0^\dagger|0\rangle$, $|B\rangle=b_0^\dagger|0\rangle$, the source has known visibility magnitude $r=1/2$ and unknown phase $\theta$,

```math
\rho_\theta=\frac12
\begin{pmatrix}1&r e^{i\theta}\\ r e^{-i\theta}&1\end{pmatrix}.
```

The independent auxiliary state on two further mode pairs is

```math
|\chi\rangle=\frac{(a_1^\dagger+b_1^\dagger)(a_2^\dagger+b_2^\dagger)}{2}|0\rangle.
```

All photons are indistinguishable apart from the specified modes. Each site may append any finite number of vacuum modes, apply one lossless passive interferometer, then count photons ideally in every output. Equivalently the occupied input columns are independent complex matrices $U,V$ with three orthonormal columns each and arbitrary finite row counts. For example $`a_j^\dagger\mapsto\sum_i U_{ij}a_{i,\mathrm{out}}^\dagger`$. There is no exchange of light, extra nonvacuum input, squeezing or feedforward. The sites pool their complete records after counting. Settings may use the operating point $\theta=0$ and remain fixed when differentiating.

For each joint three-photon count pattern $z$, let $`\alpha_z,\beta_z`$ be its normalized Fock amplitudes for inputs $|A\rangle|\chi\rangle$ and $|B\rangle|\chi\rangle$, respectively. Put $`D_z=(|\alpha_z|^2+|\beta_z|^2)/2`$ and $`C_z=\alpha_z\overline{\beta_z}`$. Then $`p_z(\theta)=D_z+r\,\mathrm{Re}(e^{i\theta}C_z)`$. Find

```math
\eta_*=\sup_{U,V}\frac{1}{r^2}\sum_{z:p_z(0)>0}\frac{p_z'(0)^2}{p_z(0)}
=\sup_{U,V}\sum_{z:D_z>0}
\frac{(\mathrm{Im}\, C_z)^2}{D_z+\tfrac12\mathrm{Re}\,C_z}.
```

Here $r^2$ is the source phase quantum Fisher information per stellar photon. Since $`|C_z|\le D_z`$, a zero denominator means the record is impossible for every phase. All other outcomes count, including bunching and events with no photons at one site.

### Best known result

Zhang and Jennewein [1, 10 December 2025, Sec. IV B, Eq. (20)] give the local photon-number quantum bound $N/(N+1)$ for $N$ shared single photons. They explicitly leave its attainability by linear optics for general sources open. This question fixes the first case beyond one shared photon, a mixed source, and a simultaneous readout.

For the local Fourier circuits of [2], use $`U=F_3\,\mathrm{diag}(e^{-i\delta},1,1)`$ and $V=F_3$, where $`(F_3)_{jk}=e^{2\pi i jk/3}/\sqrt3`$ for $`0\le j,k<3`$. With $c=\cos\delta$, [1, Eq. (D2)] gives

```math
\eta_{\rm F}(c)=\frac{6(1-c^2)}{10-c-2c^2}.
```

Optimizing this published curve gives $`c_*=8-3\sqrt7`$ and the interval

```math
\quad 0.601888\ldots=\frac{16-4\sqrt7}{9}\ \le\ \eta_*\ \le\ \frac23 .\quad
```

The lower endpoint is derived here. The common quadrature setting $c=0$ gives only $3/5$. Is the tuned Fourier value sharp?

### Why it matters

With one shared photon, a balanced mixer at each telescope reaches the quantum bound of $1/2$ [1, Appendix D]. With two, the same optical network at each site must process both one- and two-photon inputs. A sharp limit would quantify how much phase information can be recovered just by redesigning those local circuits [1, 2].

### How an answer can be checked

Supply a universal upper bound and a matching pair of interferometers or a sequence approaching it. For a finite construction, a checker can verify column orthogonality, expand the three creation operators and multiply each monomial coefficient by $`\sqrt{\prod_i z_i!}`$ to obtain the Fock amplitudes. Exact algebraic arithmetic or certified intervals can then check the claimed information.

An upper bound must cover arbitrary independent complex isometries and all finite vacuum extensions. A proof that a bounded number of ports suffices would also allow a finite polynomial certificate. The materials give a formulation in terms of weighted unit vectors for handling the arbitrary port count. A better circuit improves the lower bound. Solving the problem requires closing the gap.

### Sources

1. Yujie Zhang and Thomas Jennewein, [Criteria for optimal entanglement-assisted long baseline telescopy](https://doi.org/10.1103/bf51-tj3j), *Physical Review Research* **7**, 043278 (2025). See the open question following Eq. (20) and Appendix D 2, especially Eqs. (D1)–(D5) and Conjecture 1. [Full text](https://harvest.aps.org/v2/journals/articles/10.1103/bf51-tj3j/fulltext) · [arXiv:2501.16670v3](https://arxiv.org/abs/2501.16670v3).
2. Marta Maria Marchese and Pieter Kok, [Large Baseline Optical Imaging Assisted by Single Photons and Linear Quantum Optics](https://doi.org/10.1103/PhysRevLett.130.160801), *Physical Review Letters* **130**, 160801 (20 April 2023). Fig. 1 gives the optical architecture for a point source. [arXiv:2212.08516](https://arxiv.org/abs/2212.08516).

### Materials

Local files include `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. Run `python3 -IS -B -W error verify_proposal.py` to repeat the offline benchmark checks.

### Tools used

OpenAI Codex, web search, Crossref, INSPIRE, GitHub search, Python, NumPy and SciPy. The exact verifier uses only the Python standard library.

### AI trajectory

AI-assisted local draft. No redacted trajectory is attached.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
