# Source checks for the nine-cylinder question

Both primary PDFs were opened directly on 19 December 2026. The arXiv records, PDF titles, authors and version stamps agree. Page numbers below are printed page numbers. The theorem statements are attributed to the authors. The independent calculations here cover the reduction, finite examples and scalar area margin.

## 1. Insertion and expansion of cylinders around the unit ball

Ivan Matić, Radoš Radoičić and Andreas Spomer. [arXiv:2610.13972](https://arxiv.org/abs/2610.13972), submitted 16 September 2026 and revised 14 October 2026. [Version 2 PDF](https://arxiv.org/pdf/2610.13972v2), 24 pages.

| Location | Checked against the PDF |
|---|---|
| [Page 1](https://arxiv.org/pdf/2610.13972v2#page=1), (1), Question 1.1, Definition 1.3 | The radius is $\omega_n=\sin(\pi/n)/(1-\sin(\pi/n))$. All cylinders may move. Membership of $(n,\omega)$ in $\mathcal P_{\mathrm{cyl}}$ means **at most** $n$ cylinders at that radius. |
| [Page 2](https://arxiv.org/pdf/2610.13972v2#page=2), Theorems 1.5 and 1.6 | At $\omega_n$ the count cannot exceed $n$ for $3\le n\le7$. At least $n+1$ fit for $n\ge9$. The index refers to the starting ring. |
| [Page 3](https://arxiv.org/pdf/2610.13972v2#page=3), Lemma 2.1, (3), Remark 2.2, Lemma 2.3 | Dilation reduces cylinder packing to tangent lines. The separation is $\tau=2\omega/(1+\omega)$, with inverse $\omega=\tau/(2-\tau)$. The paper distinguishes parallel from nonparallel lines. |
| [Pages 3–4](https://arxiv.org/pdf/2610.13972v2#page=4), Lemma 2.7 and Corollary 2.8 | The optimum separation is attained. Line distance is an infimum of continuous functions of the frames and hence upper semicontinuous. A finite minimum preserves this property on the compact product of frame spaces. Thus equality $`R_9=\omega_8`$ would suffice for insertion. |
| [Page 21](https://arxiv.org/pdf/2610.13972v2#page=21), Conjecture 13.1 | The authors conjecture $`(8,\omega_8)\in\mathcal P_{\mathrm{cyl}}`$. This is the negative answer to the proposal. Computing the exact optimum for nine is unnecessary. |

The normalization can be checked without any packing theorem. With the ball at the origin, external tangency forces the axis distance from the origin to be $1+\omega$. Divide all lengths by that factor. The no-overlap threshold becomes $\tau$, and the identity $4\sin^2(\pi/8)=2-\sqrt2$ follows from the double-angle formula. The parallel formula reduces to the squared distance of the two feet because they are both perpendicular to the common direction.

PDF SHA-256 is `fa9ec0f5e1b8607f9fa936ef0aa870d66fffb929df63c3c4700446a8638c99e1`.

## 2. Upper bounds for packings of cylinders around the unit sphere

Alexey Glazyrin. [arXiv:2611.00251](https://arxiv.org/abs/2611.00251), submitted 30 October 2026. [Version 1 PDF](https://arxiv.org/pdf/2611.00251v1), 9 pages.

- [Pages 1–2](https://arxiv.org/pdf/2611.00251v1#page=2), (1) and (2), identify $`p_n=\omega_n`$. Immediately after (2) Glazyrin explicitly lists insertion at the eight-cylinder ring radius as open. The lower bound in (2) applies from **ten** cylinders onward.
- [Theorem 1, p. 2](https://arxiv.org/pdf/2611.00251v1#page=2) states $`R_9<0.726`$. [Table 1, p. 3](https://arxiv.org/pdf/2611.00251v1#page=3) lists $0.519803$ for the parallel nine-cylinder example. The nine skew lines at radius $0.611963$ are supplied independently in [the supporting calculation](README.md).
- [Theorem 2, p. 4](https://arxiv.org/pdf/2611.00251v1#page=4) gives a sufficient area test under the three geometric conditions on p. 3. The calculation uses [the area formula following (4), p. 5](https://arxiv.org/pdf/2611.00251v1#page=5). The nine-cylinder row in [Table 2, p. 7](https://arxiv.org/pdf/2611.00251v1#page=7) gives $u=0.47034729$, $v=1.51585524$, $\delta=0.02416033$ at excluded radius $0.726$.

### Independent arithmetic check of that row

The spherical area follows by integrating $(1+X^2+Z^2)^{-3/2}$ over the rectangle $[-u,u]\times[-v,v]$. Integration first in $X$ gives $2u/((1+Z^2)\sqrt{1+u^2+Z^2})$. Integrating in $Z$ gives

```math
A=4\arctan\frac{uv}{\sqrt{1+u^2+v^2}},\qquad
M=9A-21\delta-4\pi.
```

The checker brackets the square root between consecutive multiples of $10^{-20}$ by integer square root. All arctangent arguments lie between 0 and 1, so 20 and 21 terms of the alternating series bound each arctangent from below and above. The addition rule gives $\pi/4=\arctan(1/2)+\arctan(1/3)$. Rational arithmetic yields

```math
0.001769334517 < M < 0.001769334518,
```

consistent with the table's lower bound $0.0017693$. This checks the last numerical comparison. The published exclusion also depends on the authors' geometric intersection and connectivity arguments. No external proof package was executed.

PDF SHA-256 is `a93add413eba17802ac2c55616ef74af66308164b6d57cd4e54518c7baf58bfa`.

## Subsequent work checked for scope

The [pinned cylinder-packing project overview](https://github.com/vltanh/lean4-cylinder-insertion/blob/946f90cf9b265a29d373c1f3b92ea84972ecbcd4/README.md) distinguishes improving the radius for eight from inserting a ninth. Its [insertion roadmap](https://github.com/vltanh/lean4-cylinder-insertion/blob/946f90cf9b265a29d373c1f3b92ea84972ecbcd4/docs/insertion/ROADMAP.md) explicitly describes the latter work as partial. These documents were read to check for a resolution. No case counts, code or proof claims from the project enter the verifier.
