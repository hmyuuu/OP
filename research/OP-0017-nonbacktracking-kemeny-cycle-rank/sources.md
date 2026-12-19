# Source and formula checks

Checked on 20 December 2026 in Taipei. Both cited arXiv records and the PDFs themselves were opened. Page numbers refer to the numbered pages inside the PDFs. The links below pin the versions used.

## The open question and the nearest theorem

Wei Li, Wensheng Sun and Yujun Yang, [*Extremal problems for nonbacktracking Kemeny’s constant*](https://arxiv.org/abs/2612.12817v1), arXiv:2612.12817v1, 8 December 2026, [primary PDF](https://arxiv.org/pdf/2612.12817v1). The author list and date agree with the title page. This is a preprint.

[Section 6, p. 22](https://arxiv.org/pdf/2612.12817v1#page=22) asks which graphs maximize the directed-edge invariant **“for a fixed cyclomatic number greater than two.”** The preceding sentence concerns unrestricted leading asymptotics. Only the final question is proposed. The PDF distinguishes the directed-edge and vertex subscripts, which can be hard to distinguish in the abstract metadata.

| Location | Checked content and use |
|---|---|
| [pp. 2 and 4, §§1–2](https://arxiv.org/pdf/2612.12817v1#page=2) | Connected simple undirected graphs, minimum degree at least two, cycles excluded. The directed-edge chain is irreducible. Our $r\ge3$ excludes a cycle automatically. |
| [p. 4, Eqs. (2.1)–(2.2) and Lemma 2.1](https://arxiv.org/pdf/2612.12817v1#page=4) | Zero hitting time at the target, mean independent of the start, algebraic multiplicities in the spectral sum, and the logarithmic derivative after removing the simple root. Periodicity is allowed. |
| [p. 5, Eqs. (2.3)–(2.4)](https://arxiv.org/pdf/2612.12817v1#page=5) | Each legal continuation has probability $1/(d(v)-1)$. The double average over starting and target arcs has denominator $(2m)^2$. Fixing the start gives the single average in the draft. |
| [pp. 12–13, Theorem 4.4](https://arxiv.org/pdf/2612.12817v1#page=12) | $K_E^{\mathrm{nb}}\le18mn$. The proof averages the commute-time bound for the symmetrized chain. The factor is $(2m)^2/(4m)=m$ multiplying the resistance bound $18n$. |
| [pp. 18–19, Eqs. (5.4) and (5.7)](https://arxiv.org/pdf/2612.12817v1#page=18) | For a barbell with one connecting edge, the two cycle lengths sum to $n$ and their largest product is $\lfloor n^2/4\rfloor$. Substitution gives $(5n^2+7n+1+2\lfloor n^2/4\rfloor)/(2(n+1))$. Doubling numerator and denominator gives the parity formula in the proposal. |
| [pp. 20–21, Theorem 5.7](https://arxiv.org/pdf/2612.12817v1#page=20) | At rank two, $K_4$ minus one edge scores $301/30$ for $n=4$. Two triangles sharing one vertex attain $49/4$ for $n=5$. For $n\ge6$, the one-edge balanced barbell is uniquely optimal up to isomorphism. These are the verifier's reference cases. |

## Earlier work on the same observable

Jane Breen, Nolan Faught, Cory Glover, Mark Kempton, Adam Knudson and Alice Oveson, [*Kemeny’s constant for non-backtracking random walks*](https://arxiv.org/abs/2203.12049v1), arXiv:2203.12049v1, 22 March 2022, [primary PDF](https://arxiv.org/pdf/2203.12049v1). The dated version and six authors agree with the PDF.

- [Introduction and §2.1, pp. 1 and 4–5](https://arxiv.org/pdf/2203.12049v1#page=4) motivate a random walk that keeps track of the most recent step. The comparison in this proposal concerns mean hitting times. It makes no assumption about convergence in total variation.
- [Definition 5.1, p. 16](https://arxiv.org/pdf/2203.12049v1#page=16) uses the number of vertices in the connecting path as the first parameter of $CB(k,a,b)$. Thus $k=2$ means a single edge. [Theorem 5.7, p. 19](https://arxiv.org/pdf/2203.12049v1#page=19) gives the same even and odd values **within the barbell family**. The theorem with the same number in the December paper covers all admissible rank-two graphs.

## Independent checks and the gap that remains

These deductions use the definitions above. They are separate from the authors' numbered statements.

**Feasibility.** A simple graph has at most $n(n-1)/2$ edges, so $m=n+r-1$ requires $r\le (n-1)(n-2)/2$. Starting with a cycle and adding $r-1$ distinct chords proves sufficiency.

**Growth at fixed rank.** Put $q=2m$. The following coarse bounds explain why an exact maximum is the main question.

```math
\frac{q-1}{2}\le K_E^{\mathrm{nb}}(G)
\le (q-1)(2r-1)^{6r-6}.
```

Along any realization, first visits to distinct targets occur at distinct nonnegative times. Averaging their earliest possible values $0,\ldots,q-1$ proves the lower bound. For the upper bound, let $S$ contain the vertices of degree at least three. The degree sum gives $\sum_{v\in S}(d(v)-2)=2r-2$, hence $|S|\le2r-2$, $\sum_{v\in S}d(v)\le6r-6$ and $d(v)\le2r$ everywhere. From any start, a shortest directed path in the state graph to any target uses at most $q-1$ transitions and repeats no state. At most $6r-6$ of the departure states end in $S$. Each required random choice has probability at least $1/(2r-1)$, and the other steps are forced. Each block of $q-1$ steps therefore succeeds with conditional probability at least $(2r-1)^{-(6r-6)}$ if the target is still unvisited. Summing the geometric tail proves the claim. For fixed $r$ this gives linear growth in $n$, with a very loose constant.

**Score conversion.** With the verifier's integer matrix $Q=sP$, write $`\det((s+x)I-Q)=x\prod_{j>1}(s(1-\lambda_j)+x)`$. The ratio of the quadratic to the linear coefficient is $`\sum_{j>1}1/[s(1-\lambda_j)]`$, which accounts for the factor $s$ in the code. On $K_4$, a uniformly chosen vertex target would instead cost $(3/4)(1+(2/3)\cdot2)=7/4$ steps on average. Conditional on missing on the first step, each subsequent step reaches that vertex with probability $1/2$. This is the deliberately wrong observable in one negative control.

**Open status.** Web and arXiv full-text searches included both spellings of nonbacktracking, the title, arXiv ID, author names, fixed cyclomatic number, tricyclic graphs, bicyclic graphs and cycle barbells. I found no later general classification for $r\ge3$. The numerical values at rank three in the [verification guide](README.md) come from the local census. Search coverage and finite computations cannot establish that no unpublished or unindexed proof exists.
