# [New problem] Does complex backscatter at every frequency determine a planar refractive contrast?

### Field

Optics and photonics — inverse scattering in a scalar dielectric model

### Statement

Illuminate a planar medium with a plane wave and measure only the complex amplitude returning in the opposite direction. Can two different media give exactly the same return for every illumination direction and frequency?

Let $q\in L^\infty(\mathbb R^2,\mathbb C)$ be compactly supported and independent of the wavenumber, with $`\mathrm{Re}\thinspace q>-1`$ and $\mathrm{Im}\thinspace q\ge 0$ almost everywhere. For each unit vector $\theta\in S^1$ and each $`k>0`$, take the outgoing scattering solution $u\in H^1_{\mathrm{loc}}(\mathbb R^2)$ defined by

```math
(\Delta+k^2(1+q(x)))u=0,\qquad
u(x)=e^{ik\theta\cdot x}+s(x),\qquad
\lim_{r\to\infty}\sqrt r\,(\partial_r-ik)s(r\omega)=0
```

uniformly for $\omega\in S^1$. The measured function is

```math
B_q(\theta,k)=\lim_{r\to\infty}\sqrt r\,e^{-ikr}s(-r\theta).
```

**Prove or disprove the following implication for every admissible pair.**

```math
B_{q_1}(\theta,k)=B_{q_2}(\theta,k)
\quad\text{for all }(\theta,k)\in S^1\times(0,\infty)
\quad\Longrightarrow\quad
\int_{\mathbb R^2}|q_1(x)-q_2(x)|^2\,dx=0 .
```

Each reading retains its phase and its direction and frequency labels. The model uses the exact total field. The data contain no other observation angles or near-field values.

### Best known result

Guo and Liu [1, pp. 2–4, 28 April 2026] explicitly identify uniqueness for the far-field data $M_f$ as open. This question takes their two-dimensional case. For these data, Theorem 2.1 gives uniqueness when the **difference** is affine on a disk containing the two media and vanishes outside. The mass and both first moments of the difference must vanish. On a disk of radius $R$ centered at the origin, the normalized moment matrix for $`1,x_1,x_2`$ is diagonal with entries $1,R^2/4,R^2/4$.

El Maddah et al. [3, 11 June 2026] also describe the linear problem as largely open. Their recovery result uses an intensity-dependent Kerr medium and variable incident amplitudes. I found no resolution for the general pair above through 19 December 2026.

### Why it matters

The receiver measures the wave returning along the illumination path [1]. For real $q$, the equation models an isotropic dielectric in a homogeneous background [2]. The answer would tell us whether omitting all other observation angles creates an ambiguity even with perfect phase and frequency coverage.

### How an answer can be checked

A proof must cover bounded measurable contrasts of arbitrary size, including absorption. A disproof must give two admissible contrasts, certify a strictly positive squared distance and prove equality of the exact complex returns on the whole parameter domain. Either route requires expert review. A finite grid of returns or a calculation using only the incident field cannot certify the implication.

The supporting calculation gives a necessary test for counterexamples. With $`z=x_1+ix_2`$, equal returns force the difference to integrate to zero against every $z^m$ and $\bar z^m$ for integers $m\ge 0$. This rules out any nonzero harmonic polynomial difference on a disk with zero exterior difference. The program checks polynomial candidates by exact integration. Passing the test leaves equality undecided. For example, $q=|z|^2-1/2$ on the unit disk and zero outside passes against the background but has a nonzero return, as the supporting calculation shows.

### Sources

1. Yukun Guo and Xiaodong Liu, [A quantitative direct sampling method for inhomogeneities from multi-frequency backscattering measurements](https://arxiv.org/pdf/2604.25583v1#page=2), arXiv:2604.25583v1. See (1.1)–(1.4), the paragraph defining $M_f$ on p. 2, the opening of §2, Theorem 2.1 and (2.6)–(2.9).
2. Fioralba Cakoni and Michael S. Vogelius, [Transmission Eigenvalues and Non-scattering](https://arxiv.org/pdf/2602.06250v1#page=2), arXiv:2602.06250v1, 5 February 2026. See p. 2, (2) and (4)–(7), with $A_D=I$ and $n_D=1+q$ for real $q$.
3. Khaoula El Maddah, Matti Lassas, Tony Liimatainen, Valter Pohjola and Teemu Tyni, [Reconstruction for an inverse scattering problem with a Kerr type nonlinearity](https://arxiv.org/pdf/2606.13337v1), arXiv:2606.13337v1. See the abstract, (1), Theorem 1 and Corollary 3(2), pp. 1–3.

### Materials

Local draft with `README.md`, `sources.md`, `log.md`, `verify_all.py` and `verification_output.txt`. No public materials link has been created.

### Tools used

OpenAI Codex with a research assistant, arXiv PDFs, GitHub read-only search, Poppler and Python 3 standard library.

### AI trajectory

The session record is private. A redacted trajectory has yet to be attached.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
