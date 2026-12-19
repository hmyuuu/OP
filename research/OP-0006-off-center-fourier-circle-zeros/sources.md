# Source and equation checks

All three versioned arXiv PDFs were opened directly on 19 December 2026. I compared each title, byline, version and date with its arXiv record. Page numbers below are the printed pages. The checks distinguish statements in the papers from deductions made for this proposal.

## 1. The explicit question

Narek Hovsepyan and Michael S. Vogelius, [*Scattering of plane waves and a modified Pompeiu criterion*](https://arxiv.org/abs/2610.30329), arXiv:2610.30329v1, 21 October 2026. [Versioned PDF](https://arxiv.org/pdf/2610.30329v1). SHA-256 `c12705f84d731ea0c36ea1a83076e8712a8829d66e0d3c74b60d5ea31a5a95f4`.

- [Page 2, Definition 2.1 and (2.1)](https://arxiv.org/pdf/2610.30329v1#page=2). The authors write “we pose the following question” and ask about the vanishing of the indicator transform on the complexified circle. They assume a nonempty bounded simply connected planar domain, a real center and a positive radius. The exponential has a plus sign and no factor of $2\pi$. The bilinear extension is also clear from the imaginary-frequency calculation on p. 6.
- [Page 3, first two paragraphs](https://arxiv.org/pdf/2610.30329v1#page=3). Equation (2.2) is the centered problem. The authors explicitly single out $c\ne0$ in (2.1). The proposal takes precisely this case and removes the radii excluded by Theorem 3.1(i). They do not label the residual question as a separate numbered conjecture. No claim about the status of the centered conjecture is needed.
- [Pages 1–4, (1.1), (2.3)–(2.8) and Lemma 2.2](https://arxiv.org/pdf/2610.30329v1#page=1). Here the scattering application assumes a Lipschitz boundary, positive constants $a,q$ inside with $(a,q)\ne(1,1)$ and unit coefficients outside. The model is $\nabla\cdot(\gamma\nabla U)+k^2 n(x)U=0$ with $\gamma=a$ and $n(x)=q$ inside. The proposal uses $a=1,q=n^2$ with $n$ the **refractive index**, so $\kappa=k\sqrt{q/a}=kn$. The incident wave is $e^{ik\eta\cdot x}$. Under zero scattering the field difference has zero Dirichlet and Neumann traces for $a=1$. Testing its forced Helmholtz equation against $e^{i x\cdot\zeta}$ with $\zeta\cdot\zeta=\kappa^2$ gives $(k^2-\kappa^2)F_D(k\eta+\zeta)=0$. The factor is nonzero. This checks the specialization of (2.5)–(2.6) and the direction of implication used here.
- [Pages 4–6, Theorem 3.1 and Lemmas 3.3–3.4](https://arxiv.org/pdf/2610.30329v1#page=4). If $\lVert c\rVert\ge\kappa$, take $y\perp c$ with $\lVert y\rVert^2=\lVert c\rVert^2-\kappa^2$. Then $iy$ lies on the complex circle, whereas $F_D(iy)$ is the integral of a strictly positive function. Equality gives $y=0$. In the remaining range, real-valued density gives $`F_D(-z)=\overline{F_D(z)}`$ for real $z$. The two real circles cross at $\pm r e$ where $e$ is any unit normal to $c$ and $r^2=\kappa^2-\lVert c\rVert^2$. The radius vectors have determinant of magnitude $`2r\lVert c\rVert>0`$. Both tangential derivatives vanish, forcing the whole gradient to vanish. Throughout this package a double zero means vanishing to order at least two.
- [Pages 7–10, proof of Lemma 3.4](https://arxiv.org/pdf/2610.30329v1#page=7). In the direction of a hypothetical double zero, write $L$ for chord length on $[0,w]$. Strict convexity makes $L$ strictly concave with zero endpoint values. Integration by parts at the zero gives vanishing Fourier integrals for both $L$ and $tL'(t)$, as in (4.4)–(4.5). Their difference $L-tL'_+$ is positive and strictly increasing by the one-sided slope inequalities on p. 9. Reversing the interval and scaling gives a positive strictly decreasing weight with zero sine integral, contradicting Lemma 4.1 by pairing consecutive half periods. The argument uses strict convexity. The [square example on p. 5](https://arxiv.org/pdf/2610.30329v1#page=5) explains the limitation.

## 2. The earlier width bound

Narek Hovsepyan and Michael S. Vogelius, [*Scattering of plane waves*](https://arxiv.org/abs/2509.19716), arXiv:2509.19716v1, 24 September 2025. [Versioned PDF](https://arxiv.org/pdf/2509.19716v1). SHA-256 `7f8e4a5f06d83280d1ef45b05ae1ac72456589866c8ef530907b5a84586973a6`.

[Page 2, (H1)–(H2) and (2.1)](https://arxiv.org/pdf/2509.19716v1#page=2) specifies a bounded simply connected Lipschitz domain and $n=\sqrt{q/a}$. With $`n>1`$, [p. 6, Corollary 3.4, (3.4)](https://arxiv.org/pdf/2509.19716v1#page=6) guarantees scattering when

```math
k\le\max\left\{\frac{\pi}{w(\eta)(n-1)},
                  \frac{\pi}{w(\eta^\perp)\sqrt{n^2-1}}\right\}.
```

Here $w$ is the projection width defined on [p. 5](https://arxiv.org/pdf/2509.19716v1#page=5). In [the calculation on p. 12, (4.5)–(4.6)](https://arxiv.org/pdf/2509.19716v1#page=12), setting the direction to $-\eta$ and then $\eta^\perp$ gives frequencies $k(n-1)$ and $k\sqrt{n^2-1}$. Multiplying either frequency by the corresponding width gives a nonvanishing test at or below $\pi$. Substituting $k=\lVert c\rVert$ and $kn=\kappa$ reproduces the two special directions of the first test in the [width proof](README.md#why-the-width-test-works).

The $2\pi$ perpendicular threshold in the draft follows by using the gradient as well. It is a deduction here, separate from (3.4). The general two-frequency calculation, rational margins, the chosen shifted circle for the square and its nonzero probe are also local deductions. The conversion from a real arc to the whole complex circle is proved directly in the [proposal](proposal.md#how-an-answer-can-be-checked).

## 3. A nearby positive example with different illumination

Fioralba Cakoni and Michael Levitin, [*A family of homogeneous convex non-scattering domains with analytic non-circular boundaries*](https://arxiv.org/abs/2611.25999), arXiv:2611.25999v1, 19 November 2026. [Versioned PDF](https://arxiv.org/pdf/2611.25999v1). SHA-256 `f9c36042588db29f19187a8651824d343ad822e2e2b9514c2f442f6eeab67ad6`.

[Page 3](https://arxiv.org/pdf/2611.25999v1#page=3) describes the strict-convexity plane-wave result. [Equation (1.10), p. 4](https://arxiv.org/pdf/2611.25999v1#page=4) fixes the radial incident field $J_0(k|x|)$ as the normalized integral of plane waves over directions. [Theorem 1.2, p. 5](https://arxiv.org/pdf/2611.25999v1#page=5) and the [proof conclusion on p. 19](https://arxiv.org/pdf/2611.25999v1#page=19) concern a family of strictly convex domains for this field. At the origin the average has zero gradient by angular symmetry, whereas a single plane wave has gradient $ik\eta\ne0$. Cancellation of the averaged scattered field does not establish cancellation for one constituent direction.
