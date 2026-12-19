# [New problem] Does the disk maximize the second exterior Robin eigenvalue at fixed perimeter?

### Field

Mathematical physics — spectral theory and quantum chaos

### Statement

Let $\Omega$ be a bounded simply connected open set in the plane with $C^\infty$ boundary of length $`P>0`$. Set $R=P/(2\pi)$, let $B_R$ be the open disk of radius $R$, and write $E=\mathbb R^2\setminus\overline\Omega$ and $`E_R=\mathbb R^2\setminus\overline{B_R}`$.

For either exterior $D$, impose $\partial_\nu u+\alpha u=0$ on its boundary, where $\nu$ points out of $D$ into the obstacle. Define the second level of the Robin Laplacian by

```math
\lambda_2^\alpha(D)=
\inf_{\substack{L\subset H^1(D)\\ \dim L=2}}
\ \sup_{0\ne u\in L}
\frac{\displaystyle\int_D |\nabla u|^2\,dx+
      \alpha\displaystyle\int_{\partial D}|u|^2\,ds}
     {\displaystyle\int_D |u|^2\,dx}.
```

Here $L$ ranges over complex linear subspaces of square-integrable functions with square-integrable weak first derivatives. The boundary integral uses the trace and arclength. Negative eigenvalues count with multiplicity. If there are fewer than two, this level is zero, the edge of the essential spectrum [1].

**Prove or disprove the following inequality** for every such obstacle and every real $`\alpha<-1/R`$.

```math
\lambda_2^\alpha(E)\le\lambda_2^\alpha(E_R).
```

Use the same $\alpha$ on both exteriors. The class includes nonconvex obstacles. This is the nontrivial range of Krejčiřík and Lotoreichik's Conjecture 1.2(b) [2]. For $\alpha\ge-1/R$ the disk level is zero and the comparison follows immediately [1].

### Best known result

Krejčiřík and Lotoreichik proved the comparison for convex obstacles at fixed boundary elastic energy in 2024 [2, Theorem 1.3(i)]. Their 25 October 2026 preprint proves the equal-area comparison for smooth convex obstacles [1, Theorem 1.1]. The equal-area disk can have smaller radius and a higher second level than the equal-perimeter disk [2, Proposition 2.4(ii)]. The authors explicitly leave the perimeter question open [1, abstract and Remark 6.3].

At fixed perimeter, Bundrock et al. [3, Theorem 1.16 and Eq. (1.9), 24 September 2026] show that the first positive exterior Steklov level satisfies $\sigma_2(E)P\le 2\pi$ and that $`\lambda_2^\alpha(E)<0`$ exactly when $`\alpha<-\sigma_2(E)`$. Thus both second levels are negative throughout the proposed range. Their ordering remains to be established.

### Why it matters

An attractive Robin boundary models a short-range interaction that can bind a quantum particle outside an obstacle [2, §1.1]. The question asks whether reshaping the obstacle at fixed boundary length can bring its second bound state closer to escape than a circle can [1–3].

### How an answer can be checked

A proof must cover the full class and coupling range. For example, at each obstacle and coupling it would suffice to exhibit a two-dimensional trial space and bound the quotient on every nonzero linear combination by the disk value.

A counterexample needs one admissible obstacle, a verified perimeter and coupling, and a rigorous **lower** bound for its second level strictly above a certified **upper** bound for the disk. Numerical evidence must control the infinite exterior, discretization errors and eigenvalue count. A pair of variational upper bounds cannot certify a reversal.

For the disk, let $K_j$ denote the modified Bessel function of the second kind. By [1, Eqs. (2.1)–(2.3)] and [2, Eq. (2.13)], the unique positive root $x$ gives the comparison energy via

```math
\frac{xK_0(x)}{K_1(x)}=-\alpha R-1,\qquad
\lambda_2^\alpha(E_R)=-\frac{x^2}{R^2}.
```

The accompanying rational checker certifies disk brackets. For example, $R=1$ and $\alpha=-2$ give an energy strictly between $-1.773103214766$ and $-1.773103214762$. The comparison with a general obstacle requires expert review.

### Sources

1. David Krejčiřík and Vladimir Lotoreichik, [*Optimization of the second Robin eigenvalue on a planar exterior domain under fixed area constraint*](https://arxiv.org/pdf/2610.34320v1), 25 October 2026. See the abstract, pp. 3–4 and Remark 6.3 on p. 10.
2. David Krejčiřík and Vladimir Lotoreichik, [*Optimisation and monotonicity of the second Robin eigenvalue on a planar exterior domain*](https://doi.org/10.1007/s00526-024-02824-3), 30 September 2024. [ArXiv version](https://arxiv.org/pdf/2307.14286v1), pp. 1–3 and 7–8. See Conjecture 1.2(b), Theorem 1.3(i) and Proposition 2.4(ii).
3. Lukas Bundrock, Alexandre Girouard, Denis S. Grebenkov, Michael Levitin and Iosif Polterovich, [*The exterior Steklov problem for Euclidean domains*](https://arxiv.org/pdf/2511.09490v4#page=8), 24 September 2026, pp. 8–9, Theorem 1.16 and Eqs. (1.7), (1.9).

### Materials

Local draft with the disk checker, its derivation and a replay record. No public materials link has been created.

### Tools used

OpenAI Codex for literature and duplicate checks, drafting and verification. Python 3 standard library for exact rational bounds.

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
