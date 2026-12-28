# Can 26 rank-one outcomes identify every pure state of three qubits?

**Literature check, 28 December 2026.** The evidence leaves $`24\le n_1(8)\le27`$ for rank-one outcomes. I found no construction with 26 and no proof that 26 is impossible.

## What was opened

| Source | Metadata checked | Text read |
| --- | --- | --- |
| Heinosaari, Mazzarella, Wolf, [CMP **318**, 355 (2013)](https://doi.org/10.1007/s00220-013-1671-8) | Crossref | [arXiv:1109.5478](https://arxiv.org/abs/1109.5478) |
| Wang, Xu, [ACHA **47**, 423 (2019)](https://doi.org/10.1016/j.acha.2017.09.003) | Crossref: journal article, Elsevier | [arXiv:1605.08034](https://arxiv.org/abs/1605.08034) |
| Conca et al., [ACHA **38**, 346 (2015)](https://doi.org/10.1016/j.acha.2014.06.005) | Crossref | [arXiv:1312.0158](https://arxiv.org/abs/1312.0158) |
| Kim, 4d−5 classification (August 2026) | GitHub repository, last commit 4 August 2026 | `paper/main.pdf`, commit `c7a0b4532cc65ea14b5bff02cc4a3dd5ac94f97a` |
| Kim, [arXiv:2608.06822v1](https://arxiv.org/abs/2608.06822) | arXiv | Full text |
| Huang, Kim, [arXiv:2607.27719v3](https://arxiv.org/abs/2607.27719) | arXiv | Abstract, introduction, Section 4 |
| Xu, [arXiv:1707.01205](https://arxiv.org/abs/1707.01205), review | arXiv | Section 2 |

The typeset journal pages were **not** opened. Theorem numbers are those of the arXiv manuscripts. The Zenodo copy of Kim's bundle (10.5281/zenodo.21764847) did not load, so only the GitHub copy was read.

## How the numbers fit together

- **Counting.** Reference [1] counts observables. Its Proposition 3 says that $m$ observables correspond to $m+1$ outcomes. Its table gives 23 to 25 observables for $d=8$, hence 24 to 26 outcomes of any rank.
- **Wang and Xu.** With $\alpha$ the number of ones in the binary form of $d-1$, the bound is $4d-2-2\alpha+\epsilon$. For $d=8$, $\alpha=3$ and $\epsilon=0$, which gives 24.
- **Check from $d=7$.** The same bound gives 23 for $d=7$. Restrict a family in $\mathbb C^8$ to the hyperplane orthogonal to one of its vectors. That vector then gives no information, so $`n_1(8)\ge n_1(7)+1\ge24`$.
- **A different table.** Table 1 of the review 1707.01205 prints $[26,28]$ for $d=8$. The theorem it cites for the lower end gives 24. No argument for 26 is given there. Kim also uses 24. This proposal uses 24.
- **Why not $d=6$.** Kim's arXiv note leaves 18 or 19. His longer manuscript claims a proof that 18 is impossible. The smaller case is therefore not safely open. Dimension four was settled at 11 in 2026.
- **Why the $d=6$ argument stops.** It needs a certain bundle class to be non-integral. Kim's Proposition 7.2 shows that the class is integral at $d=8$.

Kim's obstruction proof was read but not checked in detail. Nothing in the proposal depends on it.

## The 27 vectors

Write a state $x\in\mathbb C^8$ as a polynomial $`f(t)=\sum_k x_kt^k`$. Measuring the vector $(1,\bar w,\ldots,\bar w^7)$ gives $|f(w)|^2$. The sample points are

- $w=-7,-6,\ldots,7$, which are 15 real points
- $w=\zeta s$ with $\zeta=(-13+84i)/85$ and $`s\in\lbrace-7,\ldots,-1,1,3,4,6,7\rbrace`$, which are 12 points.

This family is from Section 9 of [4]. The proof below follows its Appendix A. The computation is independent.

**Step 1.** Suppose $f$ and $g$ have equal intensities. Let $f^\sharp$ be $f$ with conjugated coefficients. The real points give $`ff^\sharp=gg^\sharp`$, since both sides have degree at most 14. Hence $f=hu$ and $g=\omega hu^\sharp$ with $|\omega|=1$. Write $u=U+iV$ with $U,V$ real. The states are distinct exactly when $U,V$ are independent.

**Step 2.** Define

```math
W(t)=\frac{1}{2i}\left[U(\zeta t)V(\bar\zeta t)-U(\bar\zeta t)V(\zeta t)\right].
```

Then $`|u(\zeta s)|^2-|u^\sharp(\zeta s)|^2=4W(s)`$ for real $s$. So $W(s)=0$ at each of the 12 values with $h(\zeta s)\ne0$. If $\deg u=k$, then $W/t$ has degree at most $2k-2$ and at least $12-(7-k)=k+5$ roots.

**Step 3.** If $k\le6$, there are too many roots and $W\equiv0$. Because $\zeta^2$ is not a root of unity, this makes $U,V$ dependent. So $k=7$, and $W(t)=\gamma\thinspace t\prod_s(t-s)$ with $\gamma\ne0$. The converse also holds: any real independent $U,V$ of this form give a failure.

**Step 4.** The condition is linear in the Plücker coordinates $`q_{ij}=u_iv_j-u_jv_i`$. Put $\gamma=1$. There remain 15 free coordinates and the quadratic Plücker relations. The verifier rewrites with these relations. It gets a spanning set of 132 monomials and an exact matrix $M$ for multiplication by one coordinate $y$.

**Step 5.** At a solution, the vector $b$ of monomial values satisfies $Mb=yb$, and its first entry is 1. If $`e_1E(M)=0`$ for a polynomial $E$, then $E(y)=0$. The verifier finds $E$ by modular arithmetic and checks $`e_1E(M)=0`$ over the integers. Here $E$ has degree 132 and coefficients up to 4,142 bits. Descartes' rule with bisection shows that $E$ has no real root. So there is no real solution, and the 27 vectors identify every pure state.

This argument does not assume that the 132 monomials are independent. The layers $1,15,50,50,15,1$ add to 132, the degree of the Grassmannian $\mathrm{Gr}(2,8)$. That agreement is used only to read the root counts in the negative controls as solution counts.

## Two limits on easy routes to 26

**Removing a rotated point fails.** Remove $s$ from the list and choose another $s'$. Take real independent $U,V$ of degree at most 6 that satisfy the ten remaining conditions. Then $(z-\zeta s')(U+iV)$ and $(z-\zeta s')(U-iV)$ have equal intensities at all 26 points left. The verifier finds real solutions for six pairs that cover all 12 choices of $s$. Removal of a real point was not analysed.

**Fifteen real points and ten others cannot work if one of the ten is also a sample vector at a non-real point $z_0$.** Restrict to the states orthogonal to that vector. These are $(z-z_0)u(z)$ with $\deg u\le6$. The 15 real points now give only 13 independent values, because $uu^\sharp$ has degree 12. So the family acts on $\mathbb C^7$ like $13+9=22$ vectors. At least 23 are needed. The remaining nine vectors can be arbitrary. With eleven others the count is 23, so this argument does not exclude 26.

These remarks were worked out for the proposal. They do not bear on families without such a block of real points.

## Verifier

Run `python3 -BIS -W error verify_proposal.py`. It uses the standard library, one thread and about 45 seconds. The positive cases are $d=4,6,8$ with 11, 19 and 27 vectors. The negative controls are

- 15 real points alone, which miss an explicit mirror pair
- two rotations for $d=6$, with 8 and 2 real solutions
- the removal test above.

The same code was also run for $d=8$ with rotations $N=3,4,5$, where $`\zeta_N=(-(2N+1)+2N(N+1)i)/(2N^2+2N+1)`$. It gave 4, 2 and 0 real solutions. These match the counts reported in [4]. That run is not part of the saved output.

## Limits

Searches covered arXiv, the web and the author's repositories up to 28 December 2026. Semantic Scholar returned no usable citation list for Wang and Xu, so forward citations were not screened systematically. No numerical search for a 26-vector family was made. Repeat the literature check before submission, since four related results appeared between June and August 2026.
