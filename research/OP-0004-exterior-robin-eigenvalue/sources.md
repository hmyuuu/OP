# Primary sources and scope

Checked on 19 December 2026 UTC. The page numbers below refer to the linked versions. I checked the arXiv title, authors and version history against each PDF and inspected the displayed formulas. These are source checks. The literature results retain their original publication status.

## 1. Recent statement of the open problem

David Krejčiřík and Vladimir Lotoreichik, *Optimization of the second Robin eigenvalue on a planar exterior domain under fixed area constraint*, [arXiv:2610.34320v1](https://arxiv.org/abs/2610.34320v1), 25 October 2026, preprint.

- The [abstract](https://arxiv.org/pdf/2610.34320v1#page=1) leaves the perimeter case open. [Remark 6.3, p. 10](https://arxiv.org/pdf/2610.34320v1#page=10) explicitly distinguishes it from the convex fixed-area theorem.
- [Page 3](https://arxiv.org/pdf/2610.34320v1#page=3), Eqs. (1.2)–(1.3), defines the Robin form on the exterior Sobolev space and the two-dimensional min–max level. The essential spectrum starts at zero. Theorem 1.1, Eq. (1.4), compares convex smooth obstacles to a disk of equal **area**, for every real coupling. Below that disk's second threshold, equality requires a translated disk.
- [Pages 3–4](https://arxiv.org/pdf/2610.34320v1#page=3), Eqs. (2.1)–(2.3), give the disk threshold, energy and root equation. For the exterior the normal derivative on the circle is $-\partial_r$. Thus $`kK_1'(kR)=\alpha K_1(kR)`$, with $`k>0`$. Our $R$ always means the **perimeter** radius, called $p$ in this paper's Eq. (3.1).

## 2. Original conjecture and published disk calculation

David Krejčiřík and Vladimir Lotoreichik, *Optimisation and monotonicity of the second Robin eigenvalue on a planar exterior domain*, [arXiv:2307.14286v1](https://arxiv.org/abs/2307.14286v1), 26 July 2023. [Published in Calculus of Variations and Partial Differential Equations 63, article 223](https://doi.org/10.1007/s00526-024-02824-3) on 30 September 2024.

- [ArXiv pp. 1–2](https://arxiv.org/pdf/2307.14286v1#page=1) explain the attractive boundary interaction and the bound-state interpretation. Eq. (1.2) and Conjecture 1.2(b) on p. 2 give the precise target for a simply connected smooth obstacle. The [publisher PDF, pp. 3–4](https://link.springer.com/content/pdf/10.1007/s00526-024-02824-3.pdf#page=3) confirms the non-strict inequality, part (b) for perimeter. Theorem 1.3(i) assumes convexity and fixes the boundary elastic energy, half the integral of squared curvature.
- [ArXiv pp. 7–8](https://arxiv.org/pdf/2307.14286v1#page=7), Proposition 2.4(ii), Eqs. (2.9)–(2.10) and (2.13), identify the two angular modes and the unique positive root for $`\alpha R<-1`$. Setting $x=kR$ gives $`xK_0(x)/K_1(x)=-\alpha R-1`$. The disk energy decreases with radius on the negative branch at fixed coupling. Thus even for convex obstacles, substituting the generally smaller equal-area radius gives a weaker upper bound.

## 3. What is known at fixed perimeter

Lukas Bundrock, Alexandre Girouard, Denis S. Grebenkov, Michael Levitin and Iosif Polterovich, *The exterior Steklov problem for Euclidean domains*, [arXiv:2511.09490v4](https://arxiv.org/abs/2511.09490v4), first submitted 12 November 2025, version 4 dated 24 September 2026.

[Theorem 1.16, Eq. (1.7), p. 8](https://arxiv.org/pdf/2511.09490v4#page=8) gives $\sigma_2(E)P\le 2\pi$, with equality only for the disk. Here $P$ is the obstacle perimeter and $\sigma_2$ is the first positive exterior Steklov level, with zero counted first. [Eq. (1.9), p. 9](https://arxiv.org/pdf/2511.09490v4#page=9) gives $`\lambda_2^\alpha(E)<0`$ exactly when $`\alpha<-\sigma_2(E)`$. Hence the critical coupling is at least $-1/R$. This compares the onset of binding. The formula does not order two negative energies. The [README](README.md) derives the additional shape-dependent interval directly. The original Conjecture 1.2(b) in [2] controls the inequality sign, including equality for disks.

## 4. Input to the interval calculation

The [NIST Digital Library of Mathematical Functions, Eq. 10.32.9](https://dlmf.nist.gov/10.32#E9) represents $K_\nu(x)$ by a hyperbolic integral. We use only $`x>0`$ and orders zero and one. The moment recurrence, argument for enclosing the tail and numerical certificates are derived in this package. The papers supply the spectral identification.

## Later paper screened

Daguang Chen and Guotao Huang, [*A sharp bound for the second Robin eigenvalue in simply connected space forms*](https://arxiv.org/pdf/2612.28981#page=1), [arXiv:2612.28981](https://arxiv.org/abs/2612.28981), 17 December 2026. The abstract and [Theorem 1.1, p. 3](https://arxiv.org/pdf/2612.28981#page=3) concern bounded domains and an equal-volume ball with a perimeter-dependent adjustment of the coupling. Our operator acts on the unbounded exterior, and the two couplings agree.

## PDF fingerprints

SHA-256 of the three arXiv PDFs used in the proposal, in citation order.

```text
e14fda9c2a928c6538d29a272a0151312263b183ca8e13208103c77a7884d151
e114ede0bf3d943def8b627a60a29e4b1ebe45825c664469ab65db87dfe44fec
f816f8ed441c5593201285736a3192b1fe0871de7767f8d9f3633e8f2824c6c4
```
