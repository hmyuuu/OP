# Source and equation checks · 19 December 2026

## The open question

Dong Qiu, Xiang Xu and Yue Zhao, *Uniqueness and stability for inverse potential scattering with multiple wavenumbers*. The [arXiv record](https://arxiv.org/abs/2610.14978) and [17-page PDF](https://arxiv.org/pdf/2610.14978) agree on title, authors and **2610.14978v1**, 10 October 2026. This is a preprint. I read the primary text, including the following locations.

| Location | Check against the draft |
|---|---|
| [p. 1, Eq. (1.1)](https://arxiv.org/pdf/2610.14978#page=1) | The operator is $-\Delta+V-k^2$ on $\mathbb R^3$. The incoming wave has positive phase $ikx\cdot d$. |
| [p. 2, opening paragraphs](https://arxiv.org/pdf/2610.14978#page=2) | $d$ is incident and $\theta$ observed. The coefficient multiplying $e^{ikr}/r$ is complex. The error is $O(r^{-2})$ for fixed $k,d$, uniformly in $\theta$. The forward Fourier transform has a minus sign and no prefactor. |
| [p. 3, Eq. (1.6)](https://arxiv.org/pdf/2610.14978#page=3) | $`A_V=-(4\pi)^{-1}\int e^{-ik\theta\cdot x}V(x)u_V(x,k,d)\,dx`$. Inserting the incident wave gives $-\widehat V(k(\theta-d))/(4\pi)$ at first order. |
| [p. 5, Eqs. (2.1)–(2.4)](https://arxiv.org/pdf/2610.14978#page=5) | The outgoing kernel has phase $`+ik\lvert x-y\rvert`$ and divisor $`4\pi\lvert x-y\rvert`$. The scattered field is $`-R_0(k+i0)(Vu_V)`$. Eq. (2.3) is the uniform Sommerfeld condition used here for Schwartz potentials. |
| [p. 12, §5](https://arxiv.org/pdf/2610.14978#page=12) | Both potentials are real Schwartz functions. Both angular variables independently range over $S^2$ and the interval has $`0<k_-<K`$. The last sentence explicitly says the question “remains open.” The authors trace it to Question 1.4.7 of an earlier text. The proposal uses the 3D formulation printed here. |

**Why the paper's other theorems do not settle it.** [Theorem 1.1, p. 2](https://arxiv.org/pdf/2610.14978#page=2) takes scattered Dirichlet traces on a finite sphere for all incident directions over a positive-length interval above a threshold. It assumes real potentials with a common weighted $C^1_m$ bound, $`m>5/2`$. The proposed data are taken at infinity. [Theorem 1.3, p. 3](https://arxiv.org/pdf/2610.14978#page=3) uses full far fields, but requires a common $Qe^{-\mu\sqrt{1+|x|^2}}$ envelope with $`\mu>0`$, an $H^s$ bound on the difference for $`s>0`$, a sufficiently large fixed $K_0\ge2$ and $K\ge K_0+1$. Its zero-error conclusion under those hypotheses does not cover arbitrary Schwartz tails. The [discussion on p. 12](https://arxiv.org/pdf/2610.14978#page=12) explains why the estimate is not uniform as $\mu$ decreases to zero.

## Published recovery result

R. G. Novikov and G. M. Henkin, [*The d-bar-equation in the multidimensional inverse scattering problem*](https://doi.org/10.1070/RM1987v042n03ABEH001419), *Russian Mathematical Surveys* **42**(3), 109–180 (1987). I checked the [Math-Net journal record and English PDF](https://www.mathnet.ru/eng/rm2537), including §1.1 and printed p. 141. The PDF transliterates the second surname as Khenkin. The journal metadata uses Henkin.

- Section 1.1 assumes a bounded, real, rapidly decreasing potential. In Eqs. (1.2)–(1.4), take the two wavevectors to be $kd,k\theta$. The outgoing kernel includes a minus sign in that paper's plus-form integral equation. In three dimensions the fields agree, and its $(2\pi)^{-3}$ amplitude prefactor gives $A_V=-2\pi^2 f(kd,k\theta)$. Thus amplitude equality is independent of the convention.
- **Corollary 2.5a**, p. 141, uses data in a neighborhood of an energy level $E$ and gives Fourier recovery in a ball of radius $2\sqrt E$. For any $`|\xi|<2K`$, choose $`\max(k_-,|\xi|/2)<k_0<K`$. The measured band contains an energy neighborhood of $E=k_0^2$, so the result applies at $\xi$. This avoids any assumption of data beyond the upper endpoint. The corollary concerns the full scattering amplitude.

## From the recovered ball to conditional uniqueness

Mithun Bhowmik, Sanjoy Pusti and Swagato K. Ray, *A theorem of Chernoff on quasi-analytic functions for Riemannian symmetric spaces*. The [arXiv record](https://arxiv.org/abs/2103.07667) and [PDF](https://arxiv.org/pdf/2103.07667) agree on **2103.07667v1**, 13 March 2021. I checked [Theorem 1.3 on p. 3](https://arxiv.org/pdf/2103.07667#page=3) and the [Euclidean proof in §2](https://arxiv.org/pdf/2103.07667#page=4). This paper provides its own proof. The Euclidean result admits $1\le p\le2$. Only $p=2$ is needed here.

Take $f=\widehat q$ for the Schwartz difference $q$. All Laplacian iterates, including order zero, are in $L^2$, and all partial derivatives vanish at the origin because $f$ is zero on a neighborhood. Differentiation and Plancherel give

```math
\Delta_\xi^j f=(-1)^j\widehat{|x|^{2j}q},\qquad
\|\Delta_\xi^j f\|_2=(2\pi)^{3/2}\|\,|x|^{2j}q\|_2 .
```

After taking powers $-1/(2j)$ the extra factor is $(2\pi)^{-3/(4j)}$, bounded above and below by positive constants. The series in the draft therefore gives precisely the divergence needed in Theorem 1.3. It implies $f=0$, hence $q=0$. A zero weighted norm forces $q=0$ by continuity. This checks the conditional argument in §5 without imposing its extra assumption on the open problem.

## Verification scope

I checked the stated hypotheses, formulas, conventions and deductions against the primary texts. The cited theorems are inputs to the argument. The [worked example](README.md) derives its own bounds from the integral equation. The [arithmetic checks](verify_all.py) cover those bounds and certificate syntax. Neither literature search nor test output establishes the general implication.
