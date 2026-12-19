# Primary source and verification notes

## What the paper asks

Boris Shapiro, *Transposition Cayley Spectra and Subgraph Counts*, [arXiv:2610.14373v1](https://arxiv.org/abs/2610.14373v1), 9 October 2026, math.CO. The [21-page primary PDF](https://arxiv.org/pdf/2610.14373v1) and the arXiv record agree on the title, sole author, identifier and version. The history displayed v1 at review time.

[Question 4, §9.1, p. 18](https://arxiv.org/pdf/2610.14373v1#page=18) asks “Is the number of triangles $`N_{K_3}(G)`$ determined by the full Cayley spectrum of $\Gamma(G)$?” The proposal takes this first sentence alone. The follow-up about a uniform finite list of moments is outside the target. The paper’s broader reconstruction question and its separately labelled irreducible spectra also fall outside the target.

| PDF location | What was checked |
|---|---|
| [§1, pp. 1–2](https://arxiv.org/pdf/2610.14373v1#page=1) and [p. 4](https://arxiv.org/pdf/2610.14373v1#page=4) | Simple graph, edge transpositions, interchange interpretation, regular representation and multiplicities. |
| [Proposition 1 and §3.1, p. 4](https://arxiv.org/pdf/2610.14373v1#page=4) | Odd moments vanish. The trace divided by $n!$ counts words returning to the identity. |
| [Theorem 2, p. 5](https://arxiv.org/pdf/2610.14373v1#page=5) | Connected support of a returning word of length $2r$ uses at most $r+1$ vertices. |
| [Theorem 5, p. 10](https://arxiv.org/pdf/2610.14373v1#page=10), [Corollary 4, p. 11](https://arxiv.org/pdf/2610.14373v1#page=11) and [Corollary 6, p. 12](https://arxiv.org/pdf/2610.14373v1#page=12) | Second and fourth moments, adjacent-edge pairs, and triangle recovery within the regular class. Only these parts of the statements are used. |
| [Table 1 and Theorem 9, p. 17](https://arxiv.org/pdf/2610.14373v1#page=17) | Separation by five even traces for each order through nine. The independent computation confirms the theorem and disagrees with the three entries described below. |
| [Proposition 7(c) and Question 4, p. 18](https://arxiv.org/pdf/2610.14373v1#page=18) | Matched both edge lists to the PDF, recomputed triangle counts and all five normalized even moments, and checked the scope of the open question. |

## From particle swaps to spectral moments

The paper uses left multiplication on permutations. Conjugating by the permutation of basis vectors $\sigma\mapsto\sigma^{-1}$ exchanges left and right multiplication by any transposition, which is its own inverse. Thus the site-swap convention in the draft gives exactly the same characteristic polynomial. Each state has $m$ distinct exits at rate one, giving the generator $L=A_G-mI$. A transposition fixes no configuration, so $\mathrm{tr}(A_G)=0$ and $\mathrm{tr}(L)/n!=-m$. This justifies recovering the shift from the relaxation spectrum even for a disconnected graph.

The diagonal of $A_G^k$ counts returning words, independent of the starting configuration. Each step flips permutation parity, so all odd traces vanish. Let $c_j(\pi)$ count words of length $j$ ending at $\pi$ from the identity. Reversal gives $`c_j(\pi)=c_j(\pi^{-1})`$, hence

```math
W_{2j}=\frac{\mathrm{tr}(A_G^{2j})}{n!}
=\sum_{\pi\in S_n}c_j(\pi)^2 .
```

A return in two steps uses the same swap twice. For four steps count by the set of swaps used. A single edge contributes one. Two disjoint edges give six orders, and two incident edges give four since the alternating orders fail. With three distinct edges, the support bound below forces a triangle. Choose the repeated edge in three ways, its opposite positions around the word in two ways and the order of the other two in two ways. Conjugation by the repeated transposition exchanges the other two, giving twelve returns. Four distinct edges are impossible by the same bound, applied on each component. With $P$ unordered adjacent-edge pairs and $T$ unordered triangles, this gives

```math
W_2=m,\qquad W_4=m+4P+6\bigl(\tbinom m2-P\bigr)+12T.
```

For regular graphs $d=2m/n$ and $P=n\binom d2$, so the rest is a linear equation for $T$. The calculation also explains why counting only induced two-edge paths would give a wrong answer.

### Exact test pair

Use $ij$ for edge $`\{i,j\}`$ on $1,\ldots,9$. These are [Proposition 7(c)](https://arxiv.org/pdf/2610.14373v1#page=18) in the paper’s order.

| Graph | Edges | $T$ | $P$ | $W_{10}$ |
|---|---|---:|---:|---:|
| $G_5$ | `16 17 19 26 28 29 37 38 39 48 49 59 69 79` | 4 | 40 | 186,799,374 |
| $G_6$ | `15 17 26 27 28 36 38 39 48 49 59 67 69 79` | 3 | 34 | 187,065,334 |

Both have $`(W_2,W_4,W_6,W_8)=(14,528,30010,2176660)`$. Their tenth traces differ. This makes them a useful negative control for any proposed spectral certificate.

## The nine-vertex discrepancy

The primary PDF and [arXiv HTML Table 1](https://arxiv.org/html/2610.14373v1#S8.T1) display the same row. At fixed $n$, dividing every trace by $n!$ preserves all equalities. Each column counts distinct vectors starting with $W_2$ and ending at the indicated order.

| Nine vertices | 2 | 4 | 6 | 8 | 10 |
|---|---:|---:|---:|---:|---:|
| Printed Table 1 | 37 | 7,308 | 234,228 | 274,642 | 274,668 |
| Exact [replay](verification_output.txt) | 37 | 1,838 | 101,654 | 274,295 | 274,668 |

**A short independent bound rules out 7,308.** For $n=9$, let $Q$ count triples inducing exactly two edges. Then $P=3T+Q$, so at fixed $m$ the fourth moment is determined by $6T-P=3T-Q$. Every pair of sites is in seven triples. Counting incidences with edges and nonedges gives $3T\le7m$, $2Q\le7m$ and $Q\le7(36-m)$. Counting every integer in the resulting interval, even unattainable ones, gives at most

```math
\sum_{m=0}^{36}\left(1+7m+\min\{\lfloor7m/2\rfloor,7(36-m)\}\right)=6205
```

distinct $`(W_2,W_4)`$ pairs. This bound needs no enumeration or numerical tolerances. The calculation does not identify the cause of the printed discrepancies.

## How the exact census works

1. **Direct traces.** The verifier builds the counts $c_j$ by adding one transposition at a time. It computes $`W_2,\ldots,W_8`$ on every labelled graph of orders two through five and checks the fourth-moment identity independently.
2. **Local computation.** Define $`F_G(t)=1+\sum_{j\ge1}W_{2j}t^{2j}/(2j)!`$. Write $\kappa_{2j}$ for the derivative of order $2j$ of $\log F_G$ at zero. From $`F'_G=F_G(\log F_G)'`$,

```math
   \kappa_{2j}=W_{2j}-\sum_{i=1}^{j-1}\binom{2j-1}{2i-1}\kappa_{2i}W_{2j-2i}.
```

   This triangular integer transform preserves equality of each prefix. To see locality, temporarily mark each edge with its own variable. On disjoint vertex sets returning words interleave freely, so $F$ multiplies and $\log F$ adds. A monomial with disconnected edge support therefore has zero coefficient, as is seen by setting all unused edge variables to zero. Any surviving product of returns concatenates to a return. Adding an edge between two previously separate support components merges two permutation cycles. Reaching connected support on $s$ vertices needs at least $s-1$ merges, and returning to the identity needs as many splits. Thus $2j\ge2(s-1)$. Through order eight, every surviving term uses at most five vertices.
3. **Subset sums.** For each small graph subtract the contributions of all proper induced vertex subsets. This leaves exactly the contribution using all its vertices. Sum these weights over subsets of sizes two through five in the larger graph, adding only subsets containing the new vertex at each extension.
4. **Completeness.** Grow graphs by adding a vertex of minimum final degree. Neighbor and short-walk statistics help discard repeated candidates. This shortcut is independently checked by counting isomorphism classes. A permutation with $b$ orbits on unordered vertex pairs fixes exactly $2^b$ simple graphs. Averaging over all $n!$ permutations counts the classes, since each orbit of graphs contributes $n!$ graph–stabilizer pairs. Distinct moment vectors certify inequivalent graphs. Reaching this independently calculated count proves both coverage and separation.
5. **Direct checks of ties.** At nine sites, 371 classes through order eight contain 744 graphs in total. The verifier recomputes their moments through ten directly on permutations, checks that the first four match the subset method and verifies that the fifth separates each class. It also recomputes $`W_2,W_4`$ combinatorially on all 274,668 representatives. The printed prefix counts at orders five through eight vertices agree with the replay.

For a hypothetical counterexample the matrix dimension is $N=n!$. Writing its characteristic polynomial as $`x^N+c_1x^{N-1}+\cdots+c_N`$ with $c_0=1$, Newton’s identities give $`k c_k=-\sum_{i=1}^k c_{k-i}\mathrm{tr}(A^i)`$ for $1\le k\le N$. This follows by logarithmically differentiating $`\det(I-tA)=\prod_j(1-t\lambda_j)`$. It gives a finite exact check in principle, with factorial growth in dimension. The small-order computation makes no claim for $n\ge10$.
