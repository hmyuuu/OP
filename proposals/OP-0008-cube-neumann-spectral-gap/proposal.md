# [New problem] Does the cube uniquely maximize the Neumann gap among convex polytopes of cube type?

### Field

Mathematical physics — Spectral theory & quantum chaos. Spectral geometry and shape optimization.

### Statement

Let $d\ge 3$ be an integer. Let $\Omega$ be the interior of a bounded, full-dimensional convex polytope in $\mathbb R^d$. Require a bijection between its faces and those of the $d$-cube that preserves inclusion in both directions. In three dimensions this means six quadrilateral faces with the incidences of a cube. Opposite faces need not be parallel.

Write $V=|\Omega|$ for its volume. The first **positive** eigenvalue of the nonnegative Neumann Laplacian $-\Delta$ is

```math
\mu_1(\Omega)=
\min_{\substack{0\ne u\in H^1(\Omega)\\ \int_\Omega u\,dx=0}}
\frac{\int_\Omega |\nabla u|^2\,dx}{\int_\Omega |u|^2\,dx}.
```

Here $H^1$ consists of square-integrable functions with square-integrable weak first derivatives. The mean constraint removes the constant mode.

**Prove or disprove** that every such $\Omega$ satisfies

```math
V^{2/d}\mu_1(\Omega)\le \pi^2
```

with equality if and only if $\Omega$ is a cube up to translation, orthogonal transformation and uniform scaling.

### Best known result

[Osting and Viator, 21 October 2026](https://arxiv.org/pdf/2610.30463v1#page=2) prove strict **local** maximality modulo similarities in every dimension $d\ge 2$ (Theorem 1.1(c)). [Remark 1.4](https://arxiv.org/pdf/2610.30463v1#page=5) explicitly leaves global optimality open for $d\ge 3$. The [planar theorem of Endo and Osting, 2 September 2026](https://arxiv.org/pdf/2609.02784v1#page=1) gives global uniqueness for convex quadrilaterals.

For a rectangular box with side lengths $L_i$, separation of variables gives $`\mu_1=\pi^2/(\max_i L_i)^2`$. Thus the normalized value is $\pi^2$ times the squared ratio of the geometric mean of the lengths to their maximum. This proves the claim for boxes and fixes the sharp candidate constant.

### Why it matters

In an insulated body with unit thermal diffusivity, the slowest nonconstant heat mode decays as $e^{-\mu_1 t}$. The question asks whether tilting the walls while preserving volume and face incidences can improve the slowest decay rate beyond that of the cube. The [local result and the obstacle to extending the planar argument](https://arxiv.org/pdf/2610.30463v1#page=5) explain why distant shapes matter.

### How an answer can be checked

A proof must cover the full face class in all stated dimensions and establish rigidity at equality. A computer-assisted proof should supply reproducible bounds and justify coverage, including any limiting shapes discarded in the argument.

One counterexample suffices. Specify a dimension and a polytope, certify its convex hull, face incidences and volume, and prove a **lower** bound on its first positive eigenvalue giving $`V^{2/d}\mu_1>\pi^2`$. A noncube attaining equality would also refute uniqueness. A single trial function gives an upper bound, so an oversized trial quotient cannot establish a violation. Expert review is needed for the spectral proof or its certified enclosures.

### Sources

1. Braxton Osting and Robert Viator, [Local Optimality of the d-cube for Laplacian Eigenvalues](https://arxiv.org/abs/2610.30463v1), arXiv:2610.30463v1. [PDF, pp. 2–3](https://arxiv.org/pdf/2610.30463v1#page=2), equation (1) and Theorem 1.1(c). [PDF, p. 5](https://arxiv.org/pdf/2610.30463v1#page=5), Remark 1.4.
2. Ryoki Endo and Braxton Osting, [Maximizing the fundamental Laplace–Neumann eigenvalue on quadrilaterals](https://arxiv.org/abs/2609.02784v1), arXiv:2609.02784v1. [PDF, p. 1](https://arxiv.org/pdf/2609.02784v1#page=1), Theorem 1.1.

### Materials

No public link. The private companion checks exact box spectra and sufficient upper bounds on individual three-dimensional examples.

### Tools used

OpenAI Codex, web and arXiv search, GitHub issue search, Python 3 standard library.

### AI trajectory

AI-assisted preparation. No public trajectory link. The private work log records the search and verification steps.

### Contributors

[Full name] | [Affiliation] | | | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
