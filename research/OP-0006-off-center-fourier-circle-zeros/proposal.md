# [New problem] Can the Fourier transform of a planar domain vanish on an entire off-center circle?

### Field

Optics and photonics — inverse scattering of a single plane wave

### Statement

Let $D$ be a nonempty, bounded, simply connected open domain in the plane. Its indicator has Fourier transform

```math
F_D(z)=\int_D \exp\!\big(i(x_1z_1+x_2z_2)\big)\,dx_1\,dx_2,
\qquad z\in\mathbb C^2.
```

**Do there exist such a domain, a real center $c\in\mathbb R^2$ and a radius $\kappa$ with $`0<\lVert c\rVert<\kappa`$ for which the following implication holds for every $z\in\mathbb C^2$?**

```math
(z_1-c_1)^2+(z_2-c_2)^2=\kappa^2
\quad\Longrightarrow\quad F_D(z)=0.
```

The squares use no complex conjugation. The density is exactly one throughout $D$. There is no convexity or boundary smoothness assumption. The origin lies strictly inside the real circle and is distinct from its center.

This is the remaining off-center case of the question Hovsepyan and Vogelius pose in [equation (2.1), pp. 2–3](https://arxiv.org/pdf/2610.30329v1#page=2).

### Best known result

Hovsepyan and Vogelius [1, 21 October 2026, Theorem 3.1] exclude every bounded domain when $\lVert c\rVert\ge\kappa$ and every strictly convex domain in the range asked here. The key observation is that reflection through the origin gives a second real circle of zeros. At both crossings the two tangent directions are independent, so the transform and its gradient must vanish together [1, Lemmas 3.3–3.4 and Section 4.2].

Their earlier work [2, 24 September 2025, Corollary 3.4] gives low-frequency scattering bounds in terms of two directional widths. The examples of Cakoni and Levitin [3, 19 November 2026] use a radial average of plane waves. They leave this single-wave obstruction unresolved. I found no general proof or example through 19 December 2026.

One quantitative consequence of the crossing argument is that the width $W$ of a witness perpendicular to $c$ must satisfy

```math
W\sqrt{\kappa^2-\lVert c\rVert^2}>2\pi.
```

Indeed, translate the perpendicular coordinate $t$ to center its range and write $r=\sqrt{\kappa^2-\lVert c\rVert^2}$. The derivative at the crossing forces the integral of $t\sin(rt)$ over $D$ to vanish. If $Wr\le2\pi$, that integrand is positive almost everywhere on $D$.

### Why it matters

Illuminate a Lipschitz domain of this kind with a single plane wave $e^{ik\eta\cdot x}$, where $`k>0`$ and $\eta$ is a unit vector. In the scalar Helmholtz model with constant refractive index $`n>1`$ inside and unit index outside, zero exterior scattering requires the identity with $c=k\eta$ and $\kappa=kn$ [1, Lemma 2.2, taking $a=1$ and $q=n^2$]. A negative answer would guarantee nonzero scattering for every such inclusion, even with deep indentations.

### How an answer can be checked

For **yes**, prove existence of an admissible triple and the exact identity. It suffices to prove vanishing on a nontrivial real arc. The function

```math
t\longmapsto F_D\big(c+\kappa(\cos t,\sin t)\big)
```

is entire because $D$ is bounded. The identity theorem extends vanishing to complex $t$. This covers the whole complex circle since for $u=(z-c)/\kappa$ one has $`(u_1+i u_2)(u_1-i u_2)=1`$, so one can choose $`e^{it}=u_1+i u_2`$.

For **no**, prove that every admissible triple has a point on the real circle where the integral is nonzero. An argument assuming a smooth boundary must justify that reduction. A computer-assisted proof must certify all error bounds and coverage. Finite samples, even exact zeros at both crossings, cannot establish the identity. The local checker can exclude individual candidates or whole families by width. A general proof requires expert review.

### Sources

1. Narek Hovsepyan and Michael S. Vogelius, [*Scattering of plane waves and a modified Pompeiu criterion*](https://arxiv.org/pdf/2610.30329v1#page=2), arXiv:2610.30329v1, pp. 1–6, especially Definition 2.1, (2.1), Lemma 2.2 and Theorem 3.1.
2. Narek Hovsepyan and Michael S. Vogelius, [*Scattering of plane waves*](https://arxiv.org/pdf/2509.19716v1#page=6), arXiv:2509.19716v1, pp. 2, 5–6 and 12, especially (3.4).
3. Fioralba Cakoni and Michael Levitin, [*A family of homogeneous convex non-scattering domains with analytic non-circular boundaries*](https://arxiv.org/pdf/2611.25999v1#page=4), arXiv:2611.25999v1, pp. 3–5, (1.10) and Theorem 1.2.

### Materials

The local package contains proofs of the width tests, an exact Python checker, failing controls and a replay transcript. No public materials link has been created.

### Tools used

OpenAI Codex assisted with research, source verification, duplicate searches, mathematics, drafting and code. Poppler rendered the primary PDFs. The checker uses the Python 3 standard library.

### AI trajectory

AI-assisted draft. No public trajectory link has been created.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
