# [New problem] Do transmission eigenvalues accumulate at a Drude–Lorentz pole of a cloak?

### Field

Optics and photonics — inverse scattering, transformation optics and dispersive media.

### Statement

Consider a passive cloak that expands a ball of radius $\varepsilon$ to a unit ball while fixing the outer sphere of radius 2. Its material response has two complex poles. Can one of these be approached arbitrarily closely by interior transmission eigenvalues of the same cloak?

Fix $`d\in\{2,3\}`$, $`0<\varepsilon<1`$ and a real $`k_\varepsilon>1/\sqrt{2}`$. These parameters stay fixed throughout. Write $`B_R=\{x\in\mathbb R^d:|x|<R\}`$, $`S_R=\partial B_R`$ and $`A=B_2\setminus\overline{B_\varepsilon}`$. In coordinates before the radial expansion of the inner ball, define

```math
\begin{aligned}
D(k)&=k_\varepsilon^2-k^2-ik, &
\kappa&=\sqrt{k_\varepsilon^2-\tfrac{1}{4}}-\tfrac{i}{2},\\
J_d(r)&=\frac{(r+2-2\varepsilon)^{d-1}}{(2-\varepsilon)^d r^{d-1}}, &
q(r,k)&=1+\frac{J_d(r)}{D(k)}.
\end{aligned}
```

Use the positive square root. Both poles $\kappa$ and $-\overline{\kappa}$ are excluded. Call $k\in\mathbb C$ with $D(k)\ne0$ an interior transmission eigenvalue if a nonzero pair $(w,v)$ solves

```math
\begin{aligned}
\Delta w+k^2 q(|x|,k)w&=0 &&\text{in }A,\\
\Delta v+k^2 v&=0 &&\text{in }B_2,\\
w&=0 &&\text{on }S_\varepsilon,\\
w-v=\partial_\nu(w-v)&=0 &&\text{on }S_2 .
\end{aligned}
```

Here $\nu$ points outward on $S_2$. Use distributional equations with $w,\Delta w\in L^2(A)$, $v,\Delta v\in L^2(B_2)$ and $u=w-v|_A\in H^1(A)$ with $\Delta u\in L^2(A)$. Use weak traces for $w$ on $S_\varepsilon$ and for $u,\partial_\nu u$ on $S_2$.

**Prove or disprove the following claim.** For every such fixed choice and every $`\delta>0`$ there exists an interior transmission eigenvalue satisfying

```math
0<|k-\kappa|<\delta .
```

Equivalently, there must be infinitely many distinct eigenvalues tending to $\kappa$. No particular angular mode or rate of convergence is prescribed.

### Best known result

[Cakoni, Hovsepyan and Vogelius (February 2024)](https://doi.org/10.1016/j.matpur.2023.12.001) exclude real and purely imaginary eigenvalues and prove symmetry under $k\mapsto-\overline{k}$. They establish discreteness outside a compact set whose boundary contains $\kappa$. Their two-dimensional calculations for $\varepsilon=1/2$ and $k_\varepsilon=2$ suggest accumulation at $\sqrt{15}/2-i/2$. The boundary case remains conjectural. See Theorem 3.1, Conjecture 3.2 and §4.2 in the [matching manuscript](https://arxiv.org/pdf/2304.09461#page=6).

### Why it matters

Exact invisibility at a real frequency would require a real transmission eigenvalue, which the [authors rule out](https://doi.org/10.1016/j.matpur.2023.12.001). The question is whether the same material dispersion forces infinitely many complex eigenvalues to cluster near a single finite frequency. A positive answer would show that the discreteness theorem cannot extend across this pole.

### How an answer can be checked

For a proof, establish existence in arbitrarily small punctured disks for both dimensions and the full parameter range. A separated-mode argument must verify the radial equation, regularity at the origin for $v$, all boundary conditions and nontriviality, and control the zeros as they approach the singularity. For a disproof, exhibit one admissible triple and a positive radius with a rigorous exclusion of all eigenvalues in that punctured disk, including every angular sector. Expert review or a formal proof is needed. A finite list of small determinant residuals cannot establish the limit.

### Sources

Fioralba Cakoni, Narek Hovsepyan and Michael S. Vogelius, [Far field broadband approximate cloaking for the Helmholtz equation with a Drude-Lorentz refractive index](https://doi.org/10.1016/j.matpur.2023.12.001), *Journal de Mathématiques Pures et Appliquées* **182** (2024), 285–318. The [publisher’s introduction](https://www.sciencedirect.com/science/article/abs/pii/S0021782423001526) states the conjecture. [arXiv:2304.09461](https://arxiv.org/abs/2304.09461) provides the full text, including the [equivalent system (4.1)](https://arxiv.org/pdf/2304.09461#page=9).

### Materials

No public materials link. An offline baseline check accompanies this draft.

### Tools used

OpenAI Codex, web and GitHub search, Crossref, OpenAlex and Python 3 standard library.

### AI trajectory

AI-assisted preparation. No public trajectory link is provided.

### Contributors

[Full name] | [Affiliation] | | | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
