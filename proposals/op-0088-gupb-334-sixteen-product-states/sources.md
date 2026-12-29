# OP-0088 · Evidence and exact checks for $3\otimes3\otimes4$

**Question under review, 29 December 2026.** Can 16 mutually orthogonal fully product vectors in a 36-dimensional system exclude every product extension across each of the three bipartitions? I found an explicit published lower bound of 16 and verified an upper construction of 23. The mixed-dimension equality case appears open. The draft asks only for the decision at 16.

## Sources checked directly

Numbers 1–3 agree with the proposal. The later entries document the literature screen.

1. **Peer-reviewed source for this exact parameter row.** Fei Shi, Ge Bai, Xiande Zhang, Qi Zhao and Giulio Chiribella, [Graph-theoretic characterization of unextendible product bases](https://doi.org/10.1103/PhysRevResearch.5.033144), *Physical Review Research* **5**, 033144 (31 August 2023). I opened the [journal PDF hosted by HKU](https://hub.hku.hk/bitstream/10722/337820/1/content.pdf), checked its first page, DOI, dates, Theorem 1, Table I and Proposition 5, and matched [Crossref](https://api.crossref.org/works/10.1103/PhysRevResearch.5.033144). The [arXiv version](https://arxiv.org/abs/2303.02553) has the earlier title *Unextendible product bases from orthogonality graphs*. The journal paper explicitly frames GUPB existence and attainment of the graph bound. The first data row of Table I on p. 033144-5 gives **$(3,3,4)$ and 16**. Proposition 5 on p. 033144-6 concerns exact saturation. The decision question here specializes this framework. The authors do not state a conjectured answer for this row.
2. **Upper construction and recent open direction.** Fei Shi, Ge Bai, Xiande Zhang, Qi Zhao and Lvzhou Li, [A Minimum-Cardinality Genuinely Unextendible Product Basis in Three Qutrits](https://arxiv.org/abs/2608.12785), preprint, 13 August 2026. I read [the PDF](https://arxiv.org/pdf/2608.12785), Table I and Theorem 1 on p. 2, the rank criterion and Eq. (4) on p. 3 and the outlook on p. 4. The last of these identifies minimum cardinalities in other spaces as a remaining direction. The construction extends to all three local dimensions at least three. The 14-row data and their extension here are checked independently below. We use only the existence of that seed.
3. **A resolved neighboring problem.** Mariano Millañanco Fernández, [Minimum genuinely unextendible product bases for three ququarts](https://doi.org/10.5281/zenodo.25164734), preprint dated 13 December 2026. I opened the [version record](https://zenodo.org/api/records/25164734) and [PDF](https://zenodo.org/api/records/25164734/files/Three-ququarts-v2.pdf/content), including Theorem 1, Table 1, Lemma 2 and the discussion of dimensions on p. 6. The verifier independently checks the 24 vectors and their minimality for $(4,4,4)$. The coordinate table is transcribed as integers with attribution under the record's CC BY 4.0 license. The single-site dimensions and the required opposite ranks differ here. Projecting local factors down in dimension can destroy orthogonality. This preprint is used to exclude the already solved problem.
4. Maciej Demianowicz, [Progress in the study of the (non)existence of genuinely unextendible product bases](https://doi.org/10.1007/s11128-026-05072-w), *Quantum Information Processing* **25**, 67 (13 February 2026). Verified the [Crossref journal record](https://api.crossref.org/works/10.1007/s11128-026-05072-w), [author record](https://arxiv.org/abs/2509.26135) and [full author text](https://arxiv.org/pdf/2509.26135), especially Fact 1 and Secs. III, IV A and IV B 2. It analyzes the three-qutrit problem and graph restrictions for larger cases. The discussion of 24 vertices concerns **three** four-level sites. Springer's HTML and PDF endpoints returned HTTP 503. I used the linked v3 for the mathematical statements. The broad historical question of existence has since been answered.
5. Mao-Sheng Li, [Genuinely Unextendible Product Bases from Maximum Distance Separable Codes](https://arxiv.org/abs/2608.09504), preprint, 10 August 2026. In the [PDF](https://arxiv.org/pdf/2608.09504), Theorem 1 on p. 2 takes all local dimensions equal to $Np$ for prime $p$ and party count $N$. For three parties these dimensions are equal multiples of three, so the theorem cannot directly give $(3,3,4)$.
6. Zicheng Han, Wanchen Zhang, Fei Shi and Xiande Zhang, [Automated construction and verification of unextendible product bases](https://doi.org/10.1088/1751-8121/aec749). I checked the [Crossref abstract](https://api.crossref.org/works/10.1088/1751-8121/aec749) dated 14 December 2026 and [arXiv text](https://arxiv.org/pdf/2608.01438), Definition 1 and discussion of previous GUPB work. The ordinary multipartite UPB condition excludes a fully product extension. It leaves open whether a vector entangled on two sites can factor from the third. The two-cut control below demonstrates this distinction.

### Search scope and interpretation

I searched the public web and arXiv full text with variations of “genuinely unextendible product bases”, “GUPB”, “minimum cardinality”, “3 × 3 × 4”, “3x3x4”, “16 product states”, “two qutrits”, “ququart”, “heterogeneous”, and the names of the source authors. I inspected the equal-dimensional cases and checked the late-2026 window separately. Crossref title search for “genuinely unextendible product bases” was restricted to publications from 2026, with 40 results requested. Two OpenAlex searches from 2026, one for the exact phrase “genuinely unextendible” and one for “GUPB” AND “product”, returned eight records each. OpenAlex surfaced [3], which the general web search had missed.

A [DataCite title search](https://api.datacite.org/dois?query=titles.title:%22genuinely%20unextendible%22&page%5Bsize%5D=50) returned eight records including version pairs. One extra finite-field record described equal local dimensions in its metadata. The repository endpoint for that record returned HTTP 410, so I did not rely on it. The direct Zenodo search endpoint returned HTTP 400. The individual record and PDF for [3] were accessible. I found no construction with 16 vectors or exclusion of 16 for the mixed tuple. This conclusion is limited by public coverage and indexing delay. No absence claim is used as mathematical evidence. See `duplicate_check.md` for the independent catalog and issue audit.

## Exact arguments

### 1. Why a finite rank test covers arbitrary complex extensions

For a chosen cut write the rows $p_i=x_i\otimes y_i$ with $x_i\in\mathbb C^d$ and $y_i\in\mathbb C^D$. The joint vector $y_i$ is a tensor product of the two remaining factors. A competing vector on the joint side can be **any** vector in that $D$-dimensional space.

For $u\ne0$ define $I(u)=\{i:\langle u,x_i\rangle\ne0\}$. The possible second factors of a product extension with first factor $u$ form precisely the orthogonal complement of $\operatorname{span}\{y_i:i\in I(u)\}$. Thus every such span must have rank $D$. In particular the $x_i$ must span their space, since otherwise some $I(u)$ is empty.

Assume full local span. Enumerate every independent set of $d-1$ local columns and its hyperplane $H$. Form the full set $F(H)=\{i:x_i\in H\}$, keeping repeated labels. Test

$$
\operatorname{rank}\{y_i:i\notin F(H)\}=D.
$$

Necessity follows by taking a normal to $H$. For sufficiency, the columns perpendicular to any $u\ne0$ span a space of dimension at most $d-1$. Extract a basis and extend it to $d-1$ independent columns from the input. The resulting $H$ contains every column perpendicular to $u$. Therefore $I(u)$ contains all indices outside $F(H)$ and gives full rank. This also proves why duplicate hyperplanes need only be tested once. Compare [2, Lemma 1] and [3, Lemma 2].

| Cut | $d$ | $D$ | Upper bound on seeds for 16 rows |
|---|---:|---:|---:|
| $A$ versus $BC$ | 3 | 12 | $\binom{16}{2}=120$ |
| $B$ versus $AC$ | 3 | 12 | $\binom{16}{2}=120$ |
| $C$ versus $AB$ | 4 | 9 | $\binom{16}{3}=560$ |

Total at most 800. A dependent seed is skipped. Zero vectors and wrong dimensions are rejected before the tests.

### 2. Counting bound and its equality conditions

Let $G_X$ have an edge whenever two local factors at $X$ are orthogonal. For a fixed row $i$, put $u=x_i$ in the span criterion. On the $X$ cut there must be at least $D_X$ active labels, so $\deg_{G_X}(i)\le m-D_X$. Orthogonality of the products gives a cover of all $m-1$ other labels. Consequently

$$
m-1\le (m-12)+(m-12)+(m-9)=3m-33.
$$

This proves $m\ge16$ directly, as in [1]. The parity refinement of [1, Proposition 4] requires the unrounded bound to be an odd integer. Here it is 16. With 16 rows every upper bound must be met and all three neighborhoods must be disjoint at every vertex. The degrees are $4,4,7$ and the edge counts are $32,32,56$. On each cut the joint factors indexed by the complement of any vertex's open neighborhood form a basis, since there are exactly $D_X$ of them and they span. The complement includes the vertex itself.

### 3. A separator test for the equality case

Here is an additional necessary condition derived for this draft. No priority claim is made. Each $G_X$ must remain connected after any deletion of fewer than $16-D_X$ vertices.

Indeed, let $T$ be a set of removed vertices and suppose the remaining labels split into nonempty $U,V$ with no $G_X$ edge between them. Fix $i\in U$. Every label of $V$ is outside its neighborhood. By the basis result in §2, the joint factors indexed by $V$ are linearly independent. Interchanging the two sides proves independence within $U$. For each cross pair the single-site inner product is nonzero, so its joint inner product must vanish. The two independent families therefore span orthogonal subspaces, giving

$$
16-|T|=|U|+|V|\le D_X.
$$

Thus the vertex connectivities are at least $4,4,7$, respectively. The script checks all 192 ordered size splits with $0\le |T|<16-D_X$ over the three cuts. As a negative example, on labels modulo 16 color edges by their smaller cyclic distance using the classes $\{2,4\}$, $\{1,3\}$ and $\{5,6,7,8\}$. This gives exactly the required degrees and edge counts. The first graph separates even and odd labels, forcing $8+8\le12$, which is impossible. This filter alone cannot certify a vector realization.

### 4. Upper bound and physical interpretation

The script reads the 14 integer triples in its `SEED` constant, transcribed from [2, Table I]. After the 91 pair checks, the three cuts have 23, 23 and 27 distinct maximal deficient sets, with at most five labels in each. Every complementary joint rank is nine. The equality of these checks after applying $\operatorname{diag}(1,i,1)$ at each site also tests complex conjugation.

Embed each third factor by appending zero. With zero-based indices add $e_i\otimes e_j\otimes e_3$ for $0\le i,j<3$. These nine orthogonal vectors span precisely the orthogonal complement of the embedded three-qutrit ambient space. Hence the new 23 rows have the same 13-dimensional orthogonal complement up to the local embedding. A nonzero cut product in this complement would remain a nonzero cut product on applying the local inverse projections. This contradicts the seed checks. The verifier also tests the enlarged family directly, with 23, 23 and 28 distinct hyperplane sets.

For arbitrary such rows define

$$
P=I-\sum_i\frac{p_i p_i^\dagger}{\langle p_i,p_i\rangle},\qquad
\rho=\frac{P}{36-m}.
$$

Orthogonality makes $P$ a projector of rank $36-m$. Transposing any subset of sites replaces the local factors there by their coordinatewise conjugates. This preserves all local zero inner products and norms, hence the transposed $P$ is again a projector and $\rho$ is PPT. If $\rho$ were biseparable, it would be a convex combination of pure states product on possibly different cuts. Every term of positive weight lies in the range of $\rho$, since the expectation on any kernel vector is a sum of nonnegative terms that vanishes. Such terms are excluded by §1. This proves genuine multipartite entanglement. At $m=16$ the rank would be 20. Excluding that size forces $m\ge17$ and rank at most 19 within this construction. The real 23-row example has rank 13 and is invariant under all partial transposes, also checked by a denominator-cleared matrix calculation.

For the distinct $(4,4,4)$ check, the same counting argument gives $m-1\le3(m-16)$ and hence $m\ge24$. The Table 1 coordinates from [3] pass 448, 166 and 780 distinct hyperplane tests, totaling 1,394. This verifies the reason that case was dropped.

## Candidate format and reproducibility

Run from the directory containing the verifier, using Python 3.8 or newer.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B verify_proposal.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B verify_proposal.py --candidate candidate.json
~~~

Without arguments the script reproduces `verification_output.txt`. Expected failures are caught and checked for their specific rejection reasons. The overall exit status is zero only when the positive and negative controls behave as stated. In candidate mode success returns zero and an invalid candidate returns a nonzero status.

The candidate file is a JSON array of **16 rows**. Each row is a triple of arrays of lengths 3, 3 and 4 in $A,B,C$ order. A coordinate is an integer or a two-integer array `[real,imaginary]`. One illustrative row is

~~~json
[[1,0,0],[0,1,0],[1,[0,1],0,0]]
~~~

This illustrates syntax only. Complex rational coordinates can be cleared of denominators separately within each local vector. No normalization is needed. The verifier performs Gaussian-integer arithmetic, replacing a row $r$ by $p r-a b$ for pivot row $b$, pivot $p\ne0$ and entry $a$ to eliminate. Dividing all integer parts by a common nonzero gcd preserves rank. It uses no tolerance, external packages, files in baseline mode or network access.

A candidate outside this format can use exact algebraic numbers, with a specified embedding and verifiable zero and nonzero tests for the same ranks. A no proof must cover all complex coordinates. One exact formulation tests, for each cut and each subset of labels, that either the local columns in that subset have full rank or the joint columns on its complement have full rank. This follows immediately by taking orthogonal complements on the two sides. Rank equalities can be expressed through minors, with real and imaginary parts separated. A proof of infeasibility may use that finite system. Any symmetry reductions, graph exclusions and final infeasibility certificates need independent checking. The included program certifies explicit candidates and baseline facts only.

### Adversarial checks

- Dropping one padding row leaves a product extension. A 23-row witness submitted as 16 rows fails the shape check.
- The grid $e_i\otimes e_{(i+k+s)\bmod 3}\otimes e_k$ with $0\le k<4$ uses $i=0,1,2$ at $s=0$ and $i=0$ at $s=1$. It is pairwise orthogonal. All global single-site and opposite-side spans are full, yet it fails each cut test.
- For a stricter control take $v_i$ in cyclic order $(1,0,0),(0,1,0),(1,0,1),(1,1,-1),(0,1,1)$. Use $v_i\otimes v_{2i\bmod 5}\otimes e_j$ for $i=0,\ldots,4$ and $j=0,1,2$. Adjacent pentagon factors are orthogonal, and doubling the indices covers the other pairs. Any three of the five vectors span. On each of the first two cuts, at least three pentagon labels survive any local hyperplane and all three $j$ values survive for each, giving joint rank nine. On the last cut the joint span has rank five. The verifier moves this failure through all three positions. Thus an ordinary UPB may pass two cut tests and still fail the task.
- Duplicate rows, zero local factors, swapped dimensions, floating-point numbers, booleans and malformed complex coordinates are rejected.
