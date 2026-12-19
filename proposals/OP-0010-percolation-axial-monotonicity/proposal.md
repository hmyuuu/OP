# [New problem] Can one more step along a square-lattice axis increase bond connectivity?

### Field

Statistical mechanics, Bernoulli bond percolation and exact correlation inequalities.

### Statement

On the infinite square lattice $\mathbb Z^2$, join two vertices by an undirected bond when they differ by one in just one coordinate. Open each bond independently with probability $p$. Write $x\leftrightarrow y$ if there is a finite open path from $x$ to $y$, with no restriction on the size of their cluster. Set

```math
\tau_p(n)=\mathbb P_p\big((0,0)\leftrightarrow(0,n)\big).
```

Prove or disprove that for every real $`0<p<1`$ and every integer $n\ge 1$,

```math
\tau_p(n+1)\le \tau_p(n).
```

The endpoints $p=0,1$ give equality, and $\tau_p(0)=1$. Only the target moves, along the same axis, at fixed $p$. This is the question singled out in the [abstract of Campos and de Lima](https://arxiv.org/pdf/2601.00291#page=1).

### Best known result

For sufficiently small positive $p$, de Lima, Procacci and Sanchis (2015) give strict decrease for every $n$ [2, Theorem 1(i)]. At each fixed positive subcritical $p$, their Lemma 1 also implies strict decrease for all sufficiently large $n$ by taking the ratio of consecutive terms. The high-density statement in Theorem 1(ii) counts only connections in a finite cluster.

König and Richthammer [3, Conjecture 1] ask for the stronger coordinatewise comparison. Campos and de Lima (1 January 2026) still flag this axial case as open. Their counterexamples use a different transitive graph or allow points inside bonds [1, p. 2].

### Why it matters

The two-point function measures how far connectivity spreads through a random medium. This question asks whether a single extra lattice spacing can ever improve connectivity, even though a change of graph can reverse the expected ordering [1, 3].

### How an answer can be checked

A positive answer needs a rigorous argument for every $p,n$ on the infinite lattice. A negative answer needs one specified pair with a proved strict increase. Proofs, including any passage to infinite volume, require expert review.

One possible finite certificate uses a rectangle containing all three vertices in its interior. For distance $j$, compute the connection probability $L_j$ using only bonds in the rectangle and $U_j$ after identifying all boundary vertices. Any path leaving the rectangle can be represented after identification, so $`L_j\le\tau_p(j)\le U_j`$. Thus $`L_{n+1}>U_n`$ certifies a counterexample. At rational $p$ a checker can reconstruct both probabilities by exact weighted counting. Comparing two free-boundary values alone cannot certify a reversal.

### Sources

1. Alberto M. Campos and Bernardo N. B. de Lima, [The probability of connection between two vertices cannot be monotone with the distance for Bernoulli Percolation on transitive graphs](https://arxiv.org/pdf/2601.00291), arXiv:2601.00291 (2026), abstract and p. 2.
2. Bernardo N. B. de Lima, Aldo Procacci and Rémy Sanchis, [A Remark on Monotonicity in Bernoulli Bond Percolation](https://doi.org/10.1007/s10955-015-1284-z), J. Stat. Phys. **160**, 1244–1248 (2015). [arXiv:1504.06549, pp. 1–3](https://arxiv.org/pdf/1504.06549#page=2).
3. Philipp König and Thomas Richthammer, [Monotonicity properties for Bernoulli percolation on layered graphs — A Markov chain approach](https://doi.org/10.1016/j.spa.2024.104549), Stochastic Processes and their Applications **181**, 104549 (2025). [arXiv:2207.13173, p. 2, Eq. (1.1)](https://arxiv.org/pdf/2207.13173#page=2).

### Materials

No public materials linked. The finite-certificate criterion above is self-contained.

### Tools used

OpenAI Codex, web and GitHub searches, and Python 3 integer arithmetic for a limited baseline.

### AI trajectory

No public trajectory link. A local research log records the searches and checks.

### Contributors

[Full name] | [Affiliation or Independent researcher] | | | proposer

### Confirmation

- [ ] The proposer confirms original wording, attribution and genuine sources.
- [ ] The proposer accepts CC BY 4.0 publication and the form's archiving and redistribution terms.

### Credit consent

- [ ] Every contributor agrees to authorship credit according to contribution.
- [ ] Every contributor agrees to display of their name and affiliation.
