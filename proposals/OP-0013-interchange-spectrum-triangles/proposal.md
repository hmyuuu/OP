# [New problem] Does the interchange spectrum determine the number of triangles?

### Field

Mathematical physics · interacting particle systems · inverse spectral problems

### Statement

Place one distinct particle at each of $n\ge 1$ sites. A finite simple undirected graph $G$ on $`\{1,\ldots,n\}`$ specifies the allowed swaps. Isolated vertices and disconnected graphs are allowed. A configuration $\sigma$ is a permutation in $S_n$, mapping each site to its particle. Define the $n!\times n!$ matrix $A_G$ on functions of configurations by

```math
(A_G f)(\sigma)=\sum_{\{i,j\}\in E(G)} f\bigl(\sigma\circ(i\,j)\bigr),
```

where $`(i\,j)`$ exchanges sites $i$ and $j$. Let $T(G)$ count unordered triples of sites joined by all three edges.

**Prove or disprove** that for every $n$ and every such pair $G,H$ on the same $n$ sites,

```math
\det(xI-A_G)=\det(xI-A_H)\quad\Longrightarrow\quad T(G)=T(H).
```

The data are the full eigenvalue multiset, including multiplicities. No eigenvectors, symmetry labels or adjustable edge weights are supplied. This is the first part of [Shapiro’s Question 4, §9.1, p. 18](https://arxiv.org/pdf/2610.14373v1#page=18).

### Best known result

Write $`W_k=\mathrm{tr}(A_G^k)/n!`$, $m=|E(G)|$ and $P=\sum_v\binom{\deg(v)}2$. [Shapiro, 9 October 2026, Corollaries 4 and 6](https://arxiv.org/pdf/2610.14373v1#page=11) gives

```math
W_2=m,\qquad W_4=m+6\binom m2-2P+12T(G).
```

This recovers $T$ within the class of regular graphs, where $P=n\binom{2m/n}{2}$. For general graphs, even matching all moments through order eight can hide a triangle. The two nine-site graphs in [Proposition 7(c)](https://arxiv.org/pdf/2610.14373v1#page=18) have four and three triangles. Both give $`(W_2,W_4,W_6,W_8)=(14,528,30010,2176660)`$, but their $W_{10}$ values are $186799374$ and $187065334$.

[Theorem 9](https://arxiv.org/pdf/2610.14373v1#page=17) reports separation of all graph isomorphism classes through $n=9$ by the first five even moments. An independent integer calculation confirms this conclusion, including all 274,668 classes at $n=9$. Three intermediate counts in the paper’s Table 1 differ from the exact calculation. The conclusion here uses the verified separation through order ten. Any counterexample needs at least ten sites.

### Why it matters

With each allowed edge ringing at rate one, the [interchange process](https://arxiv.org/pdf/2610.14373v1#page=1) has generator $A_G-mI$. Its relaxation spectrum and the spectrum above determine each other since $m=W_2$ and the generator has mean eigenvalue $-m$. The question asks whether those relaxation rates distinguish triangular exchange loops from pairs of swaps sharing a site.

### How an answer can be checked

A positive answer needs a proof valid for all finite simple graphs, including disconnected ones. Expert review should verify that any reconstructed quantities use only the stated spectral data.

For a negative answer, supply $n$, two lists of unordered edges on $1,\ldots,n$, and an exact, reproducible certificate of characteristic-polynomial equality. A reviewer can validate the graph format, count triangles by scanning triples and build the two swap matrices from the definition. Direct integer characteristic polynomials suffice in principle. An equivalent certificate may compare traces through order $n!$ by Newton’s identities, or use a proved exact reduction that preserves all multiplicities. A shorter trace comparison needs a proof that it suffices. Rounded eigenvalues alone cannot certify equality.

### Sources

Boris Shapiro, *Transposition Cayley Spectra and Subgraph Counts*, 9 October 2026. [arXiv:2610.14373v1](https://arxiv.org/abs/2610.14373v1) · [Primary PDF](https://arxiv.org/pdf/2610.14373v1) · [Question 4](https://arxiv.org/pdf/2610.14373v1#page=18).

### Materials

The local review package includes an offline verifier, its output and a derivation of the finite checks. No public link has been created.

### Tools used

OpenAI Codex, arXiv and web search, GitHub read-only search, Python 3 standard library.

### AI trajectory

AI-assisted research. A local audit log is included. No public session export is attached.

### Contributors

[Proposer’s full name] | [Affiliation] | [Optional profile] | [Optional handle] | proposer

### Confirmation

- [ ] The proposer confirms original wording, attribution and authentic sources.
- [ ] The proposer accepts CC BY 4.0 publication and the foundation’s archival and redistribution terms for linked materials.

### Credit consent

- [ ] Each contributor agrees to authorship credit on follow-up papers according to contribution.
- [ ] Each contributor agrees to display of their name and affiliation on the website.
