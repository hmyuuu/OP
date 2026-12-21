# [New problem] Is the first direct gap of the infinite Chern band model positive for all h > 0 and 0 ≤ B < π?

### Field

Condensed matter physics · topological bands and spectral theory

### Statement

Prove or disprove [Guo’s Conjecture 1](https://arxiv.org/pdf/2610.21462v2#page=33). For every choice of real parameters and Bloch momentum

```math
h>0,\qquad 0\le B<\pi,\qquad k\in[0,1)^2,
```

does the **direct gap** satisfy

```math
E_2(k;B,h)-E_1(k;B,h)>0\;?
```

Here $B$ is the parent Berry curvature parameter and $h$ sets the kinetic energy scale. Use the following exact Fourier representation of the Bloch fiber. On $\ell^2(\mathbb Z^2)$ let $e_{m,n}$ be the standard orthonormal basis. Set

```math
\begin{aligned}
H_B(k)e_{m,n}
={}& h^2\big[(m-k_1)^2+(n-k_2)^2\big]e_{m,n}\\
&+\tfrac12\big(e^{iBn}e_{m+1,n}+e^{-iBn}e_{m-1,n}
                 +e_{m,n+1}+e_{m,n-1}\big).
\end{aligned}
```

Use the domain of the diagonal term, i.e. sequences $u$ with $`\sum_{m,n}(1+m^2+n^2)^2|u_{m,n}|^2<\infty`$. The hopping is bounded and self-adjoint. The diagonal grows to infinity, so the fiber has discrete spectrum. List its eigenvalues $`E_1,E_2,\ldots`$ in nondecreasing order with multiplicity. The momentum square represents $\mathbb R^2/\mathbb Z^2$.

Equivalently, is the ground state simple at every momentum? Compare both energies at the **same** $k$. The gap may depend on $h$ and $B$ and may approach zero in a limit. The question includes irrational $B/(2\pi)$.

### Best known result

[Guo and Zworski, 14 July 2026, Theorem 2](https://arxiv.org/pdf/2605.08481v2#page=5) give a weak-potential result. With their positive amplitude $\gamma=h^{-2}$ and energies multiplied by $h^2$, it gives, for fixed $`0\le B<\pi`$ as $h\to\infty$,

```math
\min_k(E_2-E_1)=\cos(B/4)-\sin(B/4)+O(h^{-2}).
```

The leading term is positive. This establishes the claim for sufficiently large $h$ at fixed $B$. At the excluded endpoint $B=\pi$, their [Theorem 3](https://arxiv.org/pdf/2605.08481v2#page=6) gives equality at $k=(1/2,1/2)$ for every $`h>0`$.

[Guo, 28 October 2026, Appendix A.2](https://arxiv.org/pdf/2610.21462v2#page=31) reports numerical evidence below $\pi$ and poses the all- $h$ question on p. 33. [Appendix A.3](https://arxiv.org/pdf/2610.21462v2#page=34) explains why the first few levels can be exponentially close for small $h$ at rational flux. An upper bound on the splitting leaves exact degeneracy undecided.

### Why it matters

An isolated lowest band defines a line bundle over the momentum torus. A touching can allow its Chern number to change. This question tests whether the model admits any additional first-band closings before the symmetry-enforced one at $\pi$ ([Guo and Zworski, p. 2](https://arxiv.org/pdf/2605.08481v2#page=2)).

### How an answer can be checked

A proof must establish simplicity for the infinite operator over the entire stated domain. A disproof must rigorously establish an admissible triple with a ground eigenspace of dimension at least two. Two independent eigenvectors at the same energy plus a matching lower bound on the spectrum would suffice. An existence proof locating a crossing in the domain is also valid.

Reviewers should check parameter coverage, multiplicities and the treatment of discarded modes. A finite grid, a numerical near-crossing or a degeneracy of excited states alone cannot settle the question. A computer-assisted proof should supply reproducible bounds on the infinite tail and all numerical errors.

For a reproducibility check, the accompanying integer calculation at $h=3/10$, $B=\pi/2$, $k=(1/2,1/2)$ gives $`0.09765253<E_2-E_1<0.09765256`$. This is one test point.

### Sources

- Tyler Guo, *Semiclassical Band Splitting in the Infinite Chern Band Model*, [arXiv:2610.21462v2](https://arxiv.org/abs/2610.21462v2). [Conjecture 1, p. 33](https://arxiv.org/pdf/2610.21462v2#page=33), [Eq. (1.4), p. 2](https://arxiv.org/pdf/2610.21462v2#page=2), [Fourier gauge in Eq. (3.2), p. 14](https://arxiv.org/pdf/2610.21462v2#page=14), and [extension to real B, p. 31](https://arxiv.org/pdf/2610.21462v2#page=31).
- Tyler Guo and Maciej Zworski, *A mathematical study of periodic band inversion*, [arXiv:2605.08481v2](https://arxiv.org/abs/2605.08481v2). [Theorems 2–3, pp. 5–6](https://arxiv.org/pdf/2605.08481v2#page=5).

### Materials

Local supporting notes and an offline Python verifier accompany this draft. No public materials link.

### Tools used

OpenAI Codex, web and arXiv search, GitHub read-only queries, curl, and Python 3 standard library.

### AI trajectory

AI-assisted draft. No public trajectory link. The local work log summarizes searches and checks.

### Contributors

[Full name] | [Affiliation] | | | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
