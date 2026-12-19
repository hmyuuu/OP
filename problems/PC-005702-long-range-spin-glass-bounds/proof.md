# A rigorous upper bound for the in-field soft-cluster range on long-range regular rings

**Partial answer to [PC-5702](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5702).** For every fixed finite degree, **no** $`2<\rho<3`$ admits the proposed positive-field criticality. In particular any nonempty critical range has supremum at most 2. At degree six, $h\ge 13/2$ also rules it out for every $`1<\rho<3`$, in the unit bond standard deviation convention. Neither conclusion assumes Bethe scaling. I do not prove a transition at any $\rho$, decide $\rho=2$ for small fields, prove interval structure, or establish either strict endpoint inequality.

The reference is M. C. Angelini, S. Palazzi, G. Parisi and T. Rizzo, [Long-range spin glass in a field at zero temperature](https://doi.org/10.1103/kfpr-xh2l), [arXiv:2602.03488v2](https://arxiv.org/abs/2602.03488v2). References to the paper’s equations use the preprint numbering. Sections II A–C and V distinguish the original graph, the layer expansion and its expected universality. The paper motivates $5/4$ as a change of scaling regime and anticipates absence for $\rho\ge2$ in II C 1. The proof here excludes $`\rho>2`$ for the original ensemble via a uniform summable bound. It does not improve the *numerical prediction* to a smaller endpoint. Section 7 shows why the ensemble has a point mass at zero energy even at degree six. Section 8 excludes the specific fixed-amplitude propagator (77) at the marginal exponent 2 and gives a necessary condition on the energy exponent under additional scaling assumptions.

## 1. Model, observable and conclusions

Use simple labelled undirected graphs without a connectivity condition. Take $`N>z\ge1`$, $Nz$ even. Write $r(i,j)$ for cyclic lattice distance,

```math
 d_{ij}=(N/\pi)\sin(\pi r(i,j)/N),\qquad w_{ij}=d_{ij}^{-\rho}.
```

The graph weight is the product of the edge weights, normalized over $z$-regular graphs. Constant changes in the length unit cancel. Use the Hamiltonian
$`-\sum_{ij\in E}J_{ij}\sigma_i\sigma_j-h\sum_i\sigma_i`$
with independent standard Gaussian bonds. All probabilities average both sources of randomness unless conditioned. Constants may depend on $z,\rho$ and the indicated field bounds, never on $N,i,j$.

For $i\ne j$ minimize the energy separately in the four sign sectors at $i,j$. Call the pair collective if two diagonally opposite sectors both have energy strictly below **both** remaining sectors. Its gap is the absolute difference between those two low energies. Indeed, writing the energy table as $c-us-vt-Kst$, this is equivalent to $`|u|,|v|<|K|`$, with gap $2|u+\mathrm{sign}(K)v|$, as in II B and the text preceding (15). Let $\mu_{ij}(I)$ be the probability of this event with gap in $I$. Write $D_i$ for the absolute difference of the two minima with the sign at $i$ fixed. The collective gap equals both $`D_i,D_j`$. Use the law of $D_i$ on the diagonal. Define

```math
 a_{ij}=\mu_{ij}(\{0\}),\qquad
 p_{ij}=\lim_{\epsilon\downarrow0}\mu_{ij}((0,\epsilon])/\epsilon.
```

This defines the regular one-sided density separately from a possible atom. For fixed finite $N$ the limit exists. Partition bond space into finitely many polyhedra according to minimizing configurations, orderings and gap signs, resolving identical affine functions by a fixed ordering. A constant gap is zero or at least $2h$, since identical bond products leave only the field contribution. For nonconstant affine gaps integrate along a coordinate with nonzero coefficient. At fixed other coordinates the section is an interval, and its density has a right limit at zero bounded by a constant times the Gaussian density of those other coordinates. Integration and finite summation give the claim.

**Proof strategy.** Reflection of the degree generating function bounds the joint probability of long edges (Section 2). This bound makes it possible to construct barriers after independent site deletion (Section 3). Small incident bonds give exactly such deletions, while a second independent set of marks controls the probability per unit energy (Section 4).

**Main estimate.** Fix $`h_0>0`$. For $`\rho>2`$, all $h\ge h_0$, and every interval $I\subset(0,h_0/2)$,

```math
 \boxed{\quad a_{ij}\le C(1+r(i,j))^{-\rho},\qquad
 \mu_{ij}(I)\le C |I|(1+r(i,j))^{-\rho}.\quad}                 \tag{1}
```

In particular $`\sup_{N,h\ge h_0}\sum_j p_{ij}<\infty`$, with tail beyond $R$ of order at most $R^{1-\rho}$. This also holds for the atom weights. Uniformity in the energy interval gives the same upper bounds on the regular part in any thermodynamic subsequential limit, even if the volume limit is taken first. For example, test against continuous functions supported in the positive interval, then approximate indicators. The bound on mass in $(0,\epsilon]$ also prevents extra mass collapsing onto zero.

Thus the divergent soft susceptibility in the reference’s Eqs. (7), (9), (25) or a nonsummable critical window of growing width with nonvanishing amplitude cannot occur at positive field. The reference’s Eqs. (21) and (23) distinguish this critical behavior from the summable power tail expected away from criticality. We do not address arbitrary nonanalyticities of other observables. Section 6 gives an independent large-field exclusion and Section 7 proves that $a_{ij}$ can persist in infinite volume. Dividing the probability in **closed** bins $[0,\epsilon]$ by their width can give infinity even far from any criticality.

## 2. A factorial moment bound for the exact graph ensemble

Here and below weights for a prescribed set of edges are multiplied once per distinct edge. We prove, for every $`\rho>1`$,

```math
 {\mathbb P}(F\subseteq E)\le B^{|F|}\prod_{e\in F} w_e                 \tag{2}
```

for all sets of distinct edges, with a finite $B=B(z,\rho)$. This is stronger than using the numerical single-edge decay in Fig. 1 of the reference. It will be important that there is no volume factor or deterioration with the size of $F$ beyond the exponential.

Let $Z(b)$ denote the simple-graph weight sum with degree vector $b$, zero for infeasible vectors. Write $\mathbf z$ for the constant vector. Its sum is positive by using nearest cyclic neighbors in both directions and, for odd degree, an antipodal matching. We will show

```math
 Z(b)\le A^{k(b)} Z(\mathbf z),\qquad
 0\le b\le\mathbf z,\qquad k(b)=\sum_i(z-b_i).                       \tag{3}
```

Deleting $F$ and dropping the prohibition on those edges in the remainder gives (2) with $B=A^2$.

### 2.1 Local degree changes

All partition comparisons in this subsection are between weight sums on the same ring. Put $D=2z$, $L=1000(D+1)^3$, $T=10(D+1)^2$. We may work with $N\ge 4L$, since the finitely many smaller volumes in (3) can be absorbed by increasing $A$. All degrees during the following changes are bounded by $D$. Chord distance obeys the triangle inequality and $2r/\pi\le d\le r$. In particular

```math
 \sup_i\sum_{j\ne i}w_{ij}<\infty,\qquad
 w_{ab}/w_{jb}\le C_L\quad\text{if }r(a,j)\le2L
```

when the weights are defined. Constants in this subsection can be large.

* To raise degrees at two specified sites $i,j$ in a block of length between $L$ and $2L$ by one each (possibly the same site twice), suppose at least $L/4$ block vertices have positive degree, and the target respects $D$. Delete an oriented edge $ab$ with $a$ in the block, and add $ia,jb$. Choose $a$ outside $`\{i,j\}`$ and the neighbors of $i$, and $b$ outside $`\{i,j\}`$ and the neighbors of $j$. At most $(D+2)(1+D)$ candidate first vertices are lost by these exclusions, since at most $D$ vertices are adjacent to each forbidden second vertex. This also works for $i=j$. The old weight divided by the new weight is bounded by $C_L$ by the displayed comparison. Given the result there are at most $D^2$ inverse choices, from the neighbors of $i,j$. Taking a deterministic forward choice proves a bound by a constant times the new partition sum.
* Suppose the target $b\le D$ has at least $L/3$ positive sites in each block of a fixed partition into consecutive blocks of lengths in $[L,2L]$ (merge a short remainder). For any nonnegative integer vector $m$,

```math
 Z(b-2m)\le C_0^{\sum m_i}Z(b).                                      \tag{4}
```

Indeed repair blocks one at a time. If the number $`s=\sum_{\rm block}2m_i`$ of missing units is positive and at most $T$, there are at least $L/3-T\ge L/4$ positive degrees. Use the first operation repeatedly. If $`s>T`$, realize all the extra degrees within the block avoiding existing edges. Greedily add allowed edges between distinct needy vertices until stuck. All remaining needy vertices then form a clique, with at most $D(D+1)$ units left. For any two remaining units at $i,j$, there are more than $2D(D+1)$ newly added edges, so one of them avoids both closed neighborhoods. Replace it by the two edges to $i,j$ as above. Continue until no units remain. Only newly added edges are replaced. The final graph contains the original, all additions are short, and inverse choices of the added set are bounded by $2^{\binom{2L}{2}}$ per changed block. This proves (4), also when the left side is zero.
* We will need to reduce a possible excess at one site $v$ by two. Assume at least $L/3$ positive degrees in a block of length $L$ starting at $v$. Remove $va,vb$ with distinct neighbors $a,b$, remove an oriented edge $cd$ with $c$ in that block, and add $ac,bd$. Take $c,d$ outside $`\{v,a,b\}`$, with $c$ outside the neighbors of $a$ and $d$ outside the neighbors of $b$. The same counting works with $D+3$ in place of $D+2$. The ratio of old to new weights is bounded by

```math
 \frac{w_{va}w_{vb}w_{cd}}{w_{ac}w_{bd}}
 \le C_L(w_{vb}+w_{vd}).
```

Indeed $`d_{ac}\le d_{av}+L`$, $`d_{vd}\le L+d_{cd}`$, and $`d_{bd}\le d_{bv}+d_{vd}`$. In reverse there are at most $LD$ choices for $c,a$. Summing the last bound over all oriented output edges $bd$ costs a constant by the row sum and degree bounds. Hence this change also bounds the old partition sum by a constant times the new one.

### 2.2 Reflection and removal of parallel edges

Fix $A$ large and choose $b$ maximizing $Z(b)A^{-k(b)}$ over $0\le b\le\mathbf z$. Denote the maximum by $`M>0`$. For $A$ above a constant independent of $N$, no two missing units can be at the same or at neighboring sites. Otherwise take a block of length $L$ containing them. If two block sites have degree zero, simply add the edge between two specified such sites at bounded cost. Otherwise the first operation in 2.1 applies to the chosen missing units. In either case a partition sum with two fewer missing units is at least a constant times $Z(b)$, contradicting maximality for large $A$.

Suppose now $`k(b)>0`$. Cut at a bond immediately next to a missing unit. Reflect across that cut and the opposite diameter point. There are $n=\lfloor N/2\rfloor$ vertices on each side, labelled $1,\ldots,n$ starting at the cut and going away from it. For odd $N$ there is a single fixed vertex $v$ at the opposite point. Between the halves the weight matrix is

```math
 W_{ab}=(\pi/N)^\rho\left[\sin\big(\pi(a+b-1)/N\big)\right]^{-\rho}.
```

It is positive semidefinite. In fact, set $x_a=(a-1/2)/N-1/4$, so the sine is $`\cos(\pi(x_a+x_b))`$. For $`|x|<1/2`$, approximate the cosine by $\mathrm{Re}(1+\mathrm i\pi x/m)^m$ with even $m\to\infty$. This polynomial has constant term one and factors into $1-x^2/t^2$ over the positive roots
$t=(m/\pi)\tan((2j+1)\pi/(2m))$, $`0\le j<m/2`$, all $`>1/2`$. Each inverse power $(1-x^2/t^2)^{-\rho}$ is the moment generating function of the difference of two independent gamma variables of shape $\rho$, rate $t$. This follows by integrating $y^{\rho-1}e^{-ty}e^{xy}$ on the positive axis and rescaling. Products are moment generating functions of sums. At $`x=x_a+x_b`$ their matrices are averages of outer products of the vectors $`(e^{x_a Y})_a`$. Taking the entrywise limit proves the assertion.

For crossing edges only, relax simplicity by replacing the factor $`1+W_{ab}X_aY_b`$ by $`\exp(W_{ab}X_aY_b)`$ in the degree generating function. All coefficients increase weakly. The matrix of coefficients indexed by the two crossing degree vectors of $\exp(X^\top W Y)$ is positive semidefinite on any finite truncation. Indeed factor $W=U^\top U$ and expand the product of exponentials of $`(UX)_l(UY)_l`$ into a sum of products of the same polynomial on the two sides, with positive coefficients $`1/\prod_l m_l!`$.

For even $N$, let $b^1,b^2$ be the two full vectors obtained by reflecting the first and second half, respectively, onto the other. For odd $N$ first split according to the number $q$ of edges from $v$ into the first half. On reflection the two degrees at $v$ become $2q,2(b_v-q)$, respectively. Write $Z_q$ for the original contribution with that split, with one unrestricted term for even $N$, and $\widetilde Z$ for the relaxed sum with no split restriction. Then

```math
 Z_q\le\sqrt{\widetilde Z(b^1)\widetilde Z(b^2)}.                   \tag{5}
```

To see this, list all simple internal half-graphs, including the edges to $v$ of the prescribed count if present. Accumulate their weights into a vector indexed by the remaining crossing degrees, omitting negative residuals. The relaxed sum with the split is the bilinear form of those two vectors against the coefficient matrix just proved positive. Cauchy–Schwarz gives the two reflected quadratic forms. Dropping restrictions on the split at $v$ in each can only increase the sums.

For each reflected target $b^s$, at least $L/3$ vertices in every interval of length $L$ have positive degree. Indeed the missing units on either half were isolated before reflection, and only the two seams and possibly $v$ interrupt this property. All degrees are at most $D$. Coefficientwise for $x$ formal,

```math
 e^x\preceq (1+x)e^{x^2}.
```

Thus the relaxed crossing factors are bounded by the simple factors times extra pairs of edges. For multiplicities $m_e$ of extra pairs we must reduce the simple target by twice $`\sum_{e\ni i}m_e`$ at each vertex $i$. By (4),

```math
 \widetilde Z(b^s)
 \le Z(b^s)\exp\!\left(C_0^2\sum_{e\ {\rm crossing}}w_e^2\right)
 \le C_1 Z(b^s).                                                    \tag{6}
```

At most $2r$ edges of length $r$ cross between the two halves, by routing along shortest arcs through one of the seams. Hence the sum is bounded by a constant times $\sum_{r\ge1}r^{1-2\rho}$. This step is why the proof can use simple graphs even though the exponential kernel allows repetitions.

For odd $N$, restore the degree at $v$ to $z$ in each reflected vector. Here $z$ is even and the reflected degrees are even. The first and last operations in 2.1 take only boundedly many steps and provide a constant bound for the cost. Denote the restored vectors by $c^s$, taking $c^s=b^s$ for even $N$. Now

```math
 (k(c^1)+k(c^2))/2\le k(b).
```

In the reflected vector from the half containing the chosen defect there are two adjacent missing units at the starting cut. Repair them by the first operation in 2.1. Using the definition of $M$ on the repaired vector and the other vector, (5)–(6) give

```math
 Z(b)\le C_2\, M A^{k(b)-1}.
```

The constant includes at most $z+1$ splits and is independent of $A$. Choose $`A>\max(C_2,1)`$ also large enough for the initial isolation argument. This contradicts $Z(b)=M A^{k(b)}$. Thus the maximum occurs at $\mathbf z$, proving (3) and (2).

## 3. Independent deletions on the random graph

Delete each vertex independently with arbitrary fixed probability $`p>0`$, independent of the graph. Let $C_i$ be the remaining component of $i$, empty if deleted. We prove for $`\rho>2`$ that

```math
 {\mathbb P}(j\in C_i)\le C(1+r(i,j))^{-\rho},\qquad
 {\mathbb P}(|C_i|\ge t)\le C e^{-ct}.                              \tag{7}
```

The key is to make barriers using two different length scales. A single run of deleted vertices long enough to stop *all* but the longest edges could be too rare.

Take a small $`\delta>0`$, say $1/64$. Call edges of lengths at most $K$ short, those of lengths in $(K,R]$ medium, and longer ones long. Choose $K$ so large that for any cut between consecutive sites the sum of $B w_e$ over medium edges routed across the cut by shortest arcs is $\le\delta/4$. There are at most $r$ such edges of length $r$ for $`r\le R<N/2`$, and $`\sum_{r>K}r^{1-\rho}\to0`$.

Take $R$ large after $K$. Partition the ring into $m=\lfloor N/(8R)\rfloor$ consecutive nominal cells of lengths between $8R$ and $16R$. We can suppose $m\ge 4$, enlarging constants in (7) for smaller $N$. In the window within distance $R$ of each boundary choose $s$ deterministic candidate cuts with disjoint runs of $K$ sites immediately to their left, for example $s=\lfloor R/(2K)\rfloor$ in the right half of the window. A candidate is protected from short edges if its run is deleted. There are $U$ such candidates, a binomial count with parameters $s,p^K$. Write $Q=sp^K/2$, and require $R$ large enough that $`\mathbb P(U<Q)\le\delta/2`$, possible by the binomial variance bound.

A boundary is bad if no protected candidate is free of medium edges across it, counting even those medium edges with deleted endpoints. With $I_e$ the graph edge indicators, its bad indicator is bounded by

```math
 Y=\mathbf1_{\{U<Q\}}+Q^{-1}\sum_{\alpha}
 \mathbf1_{\{\alpha\ {\rm protected}\}}
 \sum_{e\ {\rm medium\ across}\ \alpha} I_e .                       \tag{8}
```

Replacing $I_e$ by $B w_e$ and averaging over deletions yields at most $\delta$. The edge sets in different windows are disjoint, since all such edges lie within $2R$ of the nominal boundary. Deletion tests are disjoint as well. Expanding products of (8), using (2) once per monomial and independence of deletions, gives

```math
 {\mathbb P}(\text{all }l\text{ specified distinct boundaries bad},\
        F\subseteq E)\le \delta^l\prod_{e\in F} B w_e                \tag{9}
```

for any distinct long edges $F$. No conditioning estimate on the graph law has been used.

Move each good boundary to a successful candidate and leave bad ones in place. A surviving short or medium edge cannot cross a good boundary along its short arc, and it crosses at most one moved boundary. Each actual cell is contained in the nominal cell enlarged by $R$ at both ends, a deterministic set $V_a$ of at most $18R$ sites. Collapse each actual cell to one vertex, retaining only steps between distinct cells. A step is possible through a bad common boundary or via a long edge. For a prescribed simple path or tree on distinct cell labels, actual long edges witnessing its different steps must be distinct, as actual cell membership is unique. In the union bound, first restrict to distinct witnesses, apply (9), and only then drop distinctness in the weight sum. The resulting bound is the product over steps $a,b$ of

```math
 H_{ab}=\delta\,\mathbf1_{\{d_m(a,b)=1\}}+
 \sum_{\substack{x\in V_a,\ y\in V_b\\ r(x,y)>R}}B w_{xy},
 \quad H_{aa}=0,
```

where $d_m$ is cyclic distance in the cell indices. If $d_m\ge2$, the enlarged cells are separated by at least $8R(d_m-1)-2R$ along either arc. For neighbors use the cutoff $R$. Consequently the long sum is at most $C R^{2-\rho}(1+d_m)^{-\rho}$. Increase $R$ so the maximal row sum $\lambda$ of $H$ is $`<1/8`$. It is also a column sum bound.

For two different cell labels at distance $d$, sum first over simple paths of $n$ steps. One step has length at least $d/n$, with weight $\le C n^\rho(1+d)^{-\rho}$. Sum over its $n$ possible positions and bound the weights of both remaining pieces by the row and column sums, allowing repetitions for these upper bounds. The total over $n\ge1$ is at most
$C(1+d)^{-\rho}\sum_{n\ge1}n^{1+\rho}\lambda^{n-1}$.
Each site has at most two possible cell labels, and $r(i,j)\le 18R(1+d)$ for those actual labels. The same-cell case is bounded trivially. This proves the spatial estimate. If a component visits $n$ or more cells, it contains a tree on $n$ distinct cells rooted at one of the possible starting labels. There are at most $4^{n-1}$ rooted ordered tree shapes by recording a traversal with up and down steps. For each shape sum the product bound over embeddings, relaxing distinctness after the bound, and remove leaves to obtain $\lambda^{n-1}$. Since $`4\lambda<1`$ and cell sizes are bounded by $18R$, this proves (7).

## 4. Controlling a gap density by a connection probability

A bound on the probability of a large cluster is insufficient on its own, since the energy bin will be divided by its width. We give a bound linear in that width, uniform in graph size.

Fix $`h\ge h_0>0`$ and $u=h_0/(2z)$. Represent the Gaussian variables using flags. At each end of each edge put two independent flags, red and blue, each with success probability $q$ satisfying

```math
 1-(1-q)^4=\mathbb P(|J|\le u).
```

All flags are mutually independent given the graph. If at least one flag on an edge succeeds, sample its Gaussian conditioned on $|J|\le u$, and otherwise condition on the complement, independently given the flags. This has the required independent Gaussian marginal law. Given all flags the densities are bounded by a fixed $`L_0<\infty`$. A vertex is red if all $z$ red flags **at its own ends** succeed, and likewise for blue. The two vertex sets are independent Bernoulli samples with parameter $`p=q^z>0`$, independent of the graph. A marked vertex of either color has total incident absolute coupling at most $h_0/2$. Any configuration with energy less than $h_0$ above the minimum must have it positive, by flipping that one spin.

For a collective pair with gap below $h_0/2$, both low-sector minimizers agree on every marked site. In particular the two sites must lie in the same component after removing red vertices. Otherwise exchange one component between the two configurations. This gives the two other sectors with total energy equal to the sum of the two low energies, contradicting strict ordering. This argument applies to a zero gap too, and for a single site it just requires that site to survive.

Now fix the graph and root a deterministic breadth-first tree in the original component of $i$. Inspect vertices in breadth-first order through the first blue vertex. Take the tree edges to those inspected vertices other than the root, using the whole tree if there is no blue vertex. Call this list $S$. Its expected size conditional on the graph and red flags is at most $1/p$, by the geometric tail. For any $`0<D_i<h_0/2`$, the minimizing configurations with opposite values at $i$ differ in their bond products on at least one edge in $S$. In the presence of a blue vertex follow the path to it. In the absence of one, equal products on the tree would mean global reversal on the component. The two minima can be taken identical elsewhere by additivity, and reversal of the root component changes its energy by an integer multiple of $2h$, impossible for this positive gap.

For a fixed edge $e$, condition on the flags and all couplings except $J_e$. In each root sign sector minimize separately for each of the two products on $e$. These minima are affine functions of $J_e$ with slopes $+1,-1$ when feasible. There are only two choices of opposite products across root sign sectors. Each corresponding absolute difference is $|c\pm 2J_e|$, in $I$ on a set of length at most $|I|$. Thus the probability of a witness on this edge and $D_i\in I$ is at most $2L_0|I|$. The same bound can be multiplied by the indicator of any event determined by the graph, flags and other couplings before integrating those variables.

Taking a union over $S$ and then averaging blue flags, we have for $I\subset(0,h_0/2)$

```math
 \mu_{ij}(I)\le (2L_0/p)|I|\,{\mathbb P}(j\in C_i),\qquad
 a_{ij}\le {\mathbb P}(j\in C_i),                                   \tag{10}
```

where $C_i$ now uses red deletions. This proves (1) by (7). More generally the same positive-gap estimate with any event determined by the graph and red flags holds for $D_i$ on that event, using its probability on the right. For example the contribution from $|C_i|\ge t$ is bounded by $C|I|e^{-ct}$ for $`\rho>2`$. For every $`\rho>1`$, (10) alone gives a uniform one-site density bound. For $z=2$ each graph is a disjoint union of cycles and the expected red-surviving component size is bounded by $1+2\sum_{\ell\ge1}(1-p)^\ell$, so there is no divergent susceptibility anywhere in the specified range. Degree one is immediate from component size two.

## 5. What this says about limits

For $`\rho>2`$ the regular density at the origin also has a direct interpretation under local subsequential limits. Here are details to avoid assuming differentiability survives weak convergence. With $`h>0`$ fixed choose $h_0=h$. On the event that the red component of $i$ has size at most $t$, information for bins well below $h_0$ can be restricted to that component with incident red spins fixed to plus. Indeed every configuration within the energy window fixes those spins and minimization then splits over components. To test a pair one only needs to compare the other two sectors to the higher of the two candidate low sectors. A competitor at or below that level would also have all marked spins fixed. If $j$ is outside the component there is no collective event.

For fixed $t,z$, up to relabelling there are finitely many such rooted components with marked boundary, distinguished sites and incident flags. Conditional on each graph and flag pattern, the relevant bonds are independent truncated Gaussians. The polyhedral argument of Section 1 still applies by splitting the truncations into intervals. Thus the small-bin quotients for these finitely many types converge uniformly over mixtures of the types at fixed $h$. The omitted contribution is at most $Ce^{-ct}$ after division by the width by Section 4. One can take subsequences on which the type probabilities converge, simultaneously for all finite $t$ and all fixed separations by diagonal selection. Hence the positive-bin and volume limits commute along such subsequences. The spatial tail in (1) also permits summing over separations. Uniqueness of the infinite-volume graph law is unnecessary for the exclusion.

## 6. A field exclusion valid also below 2

We prove an extra restriction on possible critical pairs $(\rho,h)$. For $z\ge2$, let $`X,Y,A_1,\ldots,A_{z-2},A'_1,\ldots,A'_{z-2}`$ be independent absolute standard Gaussians. Put

```math
 b_z(t)^2=\mathbb P\left(X+Y+\sum A_k\ge t,\quad
                           X+Y+\sum A'_k\ge t\right).
```

If $`(z-1)b_z(h_*)<1`$ for some $`h_*>0`$, the regular soft susceptibility is uniformly bounded at all $`h\ge h_*`$, on **any** finite simple $z$-regular graph. The zero atom susceptibility is bounded too. In fact the tails in graph distance are exponentially small after summing over target sites. This criterion uses the absolute couplings, so it is only sufficient.

By continuity choose $`0<t<h_*`$ with $`(z-1)b_z(t)<1`$. For gaps below $`\min(h_*/2,2(h_*-t))`$ delete every site with $`\sum_{e\ni x}|J_e|<t`$. Such sites must be positive in both low configurations. As before a collective pair requires a surviving path. A shortest surviving path is induced in the original graph, since a chord would shorten it.

Fix an induced path of $m\ge1$ edges from $i$. Impose only the survival inequalities at its $m-1$ internal vertices. With $\nu$ the absolute Gaussian law, the path edge magnitudes have product law $\nu^{\otimes m}$. The other $z-2$ bonds at each internal site are disjoint from the path edges and from the corresponding bonds at other internal sites. Given the path magnitudes, the factors to integrate are therefore

```math
 f(x,y)=\mathbb P\left(\sum A_k\ge t-x-y\right)
```

at consecutive pairs. The integral operator with kernel $f$ on $L^2(\nu)$ has norm at most $`(\int f^2\,d\nu\,d\nu)^{1/2}=b_z(t)=b`$ by Cauchy–Schwarz. A string of $k$ consecutive factors integrates to at most $b^k$ by applying the operator $k$ times between constant unit functions. Omitting factors splits a string into independent strings. Thus the survival bound is $b^{m-1}$, or at most $b^{\max(m-3,0)}$ when dropping the inequalities touching any one edge, even an edge off the path.

For the regular density we must pay for a witness from Section 4 with $`h_0=h_*`$. Index the deterministic breadth-first edges in order by $\ell=1,2,\ldots$. The probability the $\ell$-th is inspected is at most $(1-p)^{\ell-1}$. Drop the internal inequalities touching this edge before conditioning on its coupling. The conditional interval estimate, followed by averaging flags and all other bonds, bounds the joint probability of this witness and path survival by

```math
 2L_0|I|\min\{(1-p)^{\ell-1}, b^{\max(m-3,0)}\}.
```

Here the second bound uses the original Gaussian marginals after averaging. Summing in $\ell$ gives at most $C |I|(m+1)b^{\max(m-3,0)}$, by splitting at the first index where the geometric term falls below the other term. In this setting $`0<b<1`$. The atom uses the path probability directly. There are at most $z(z-1)^{m-1}$ such paths starting at $i$ over all endpoints. Summing the resulting geometric series proves the criterion, with the diagonal covered by (10).

**Degree-six certificate.** The verifier proves $25 b_6(13/2)^2<1$ by an upper sum. For reproducibility set $n=200,\ k=13n/2$. Round each magnitude up to the nearest multiple of $1/n$, capping at $k/n$, which preserves all true threshold inequalities in the upper estimate. For bins $j=1,\ldots,k-1$ use mass at most

```math
 \frac{4}{5n}e^{-x_j^2/2},\qquad x_j=(j-1)/n.
```

For the last bin use $`(4/5)e^{-x_k^2/2}/x_k`$ by integrating the density with the extra factor $x/x_k$ on the tail. Here $`\sqrt{2/\pi}<4/5`$, for example by the inscribed regular 24-gon bound $`\pi>24\sin(\pi/24)>25/8`$. To upper-bound $e^{-y}$ use $(1+y/2^{18})^{-2^{18}}$, rounding the reciprocal and each squaring upwards on the $10^{-16}$ grid. Round each bin mass up on that grid. For the resulting vector $v$ in probability units put $`s=v*v,\ u=s*s`$ by discrete convolution, and $`T_j=\sum_{\ell\ge j}u_\ell`$. Then the upper sum is $`\sum_j s_j T_{\max(0,k-j)}^2`$. The integer comparison in the verifier is part of this numerical corollary only. The exponent exclusion (1) is analytic.

For the ring ensemble the same proof gives the spatial tail $`\sum_{j:r(i,j)>R}p_{ij}\le C R^{1-\rho}`$ for $R\ge1$ under the field criterion, and likewise for $a_{ij}$. To see this, for length $m$ overcount the induced paths to those targets by all nonbacktracking walks with a step longer than $R/m$. There are $z(z-1)^{m-1}$ walks from the root. By rotation invariance in the graph average we may choose the root uniformly. Given a graph, a uniform such walk then uses a uniform directed edge at each step, since each directed edge has $z-1$ possible predecessors. By (2) the annealed probability of a long step at any specified position is at most $C(R/m)^{1-\rho}$. A union bound costs $m$, and this polynomial factor in $m$ is absorbed by the geometric series. This argument uses the induced-path probability bound **before** overcounting the number of paths.

## 7. Exact ties and a lower bound on regular bins

This section applies for every $`1<\rho<3`$, fixed $`h>0`$, $z\ge2$. For distinct $i,j$, all sufficiently large admissible $N$, put $\kappa=1$ for odd $z$, $\kappa=2$ for even $z$. We show

```math
 a_{ij}\ge c(1+r(i,j))^{-\kappa\rho},\qquad
 p_{ij}\ge c'(1+r(i,j))^{-\kappa\rho}.                              \tag{11}
```

In particular the regular upper exponent in (1) is attained for odd degrees at least three. We make no matching lower-exponent claim for degree six. At any fixed separation the atom mass is bounded away from zero even at degree six.

**Cost of reserving sites.** Reserve any fixed number $l$ of sites with $`M=N-l>z`$ admissible, compressing the others in cyclic order. Denote the constant-degree partition sums by $`Z_N,Z_M`$. Then $`Z_N\le C_l Z_M`$. In fact the chord for two sites with arc lengths $a,b$ is

```math
 g(a,b)=\frac{a+b}{\pi}\sin\frac{\pi a}{a+b}.
```

It is increasing in each argument. The derivative in $a$ is $\sin(\pi u)/\pi+(1-u)\cos(\pi u)$, $u=a/(a+b)$, decreasing from one to zero as $u$ runs from zero to one. Thus compression can only increase weights. Sum first over specified edges incident to the reserved sites. They leave at most $zl$ missing units in the compressed graph, so (3) bounds its remaining sum by $A^{zl}Z_M$ after increasing $A$ to at least one. The sum of weights over choices of incident edges is bounded by $`\prod_{e\text{ touching reserved}}(1+w_e)\le\exp(C l)`$ by the row sum bound.

Conversely, the total weight of $z$-regular graphs on the remaining sites evaluated at the **expanded** distances is at least $`c_l Z_M`$. To see this, evaluate the log loss $`\rho\sum_{e}\log(d_{\rm expanded}/d_{\rm compressed})`$ on a random regular graph of the compressed ring. For an edge of compressed distance $r\le M/2$ choose one shortest arc. Let $s$ sites be inserted on it. The increase in the chord is at most

```math
 s+C l(r/M)^3.
```

First insert the other sites on the complementary arc. The corresponding derivative in $b$ is $\sin(\pi u)/\pi-u\cos(\pi u)\le\pi^2 u^3/3$ by integrating $\pi u\sin(\pi u)$, and $u\le r/M$ in this step. Next use the derivative bound one on the selected arc. Since $d_{\rm compressed}\ge2r/\pi$, the log loss per edge is at most $C(s/r+l r^2/M^3)$. The second term sums to a bounded quantity even deterministically. For the first, each inserted site lies on at most $r$ possible selected arcs of length $r$ (one may also use $2r$). By (2) in the compressed ring the expected first sum is at most $C l\sum_{r\ge1}r^{-\rho}$. Jensen's inequality applied to the exponential of minus the loss proves the claim.

Consequently any specified simple $z$-regular graph on the reserved sites occurs as an isolated subgraph with probability at least $c_l$ times its own weight. The comparison is uniform in the site locations.

**A connected witness.** Reserve two disjoint groups of $z+2$ sites, one containing $i$, the other $j$, within cyclic distance $2(z+2)$ of their respective centers. This is possible for large $N$ by filling each group while avoiding the other center and already selected sites. For even $z$, in each group take the complete graph minus a perfect matching, and delete one additional present edge incident to its center. Connect the deficient vertices across the groups in two pairs, including $ij$. For odd $z\ge3$, in each group delete from the complete graph the two edges from the center to two chosen sites and a perfect matching on all sites other than those three. Only the center is deficient by one. Join the centers. These constructions give connected regular graphs. For even $z=2$ the two group interiors are paths, and for the larger degrees connectivity within each group follows already from minimum degree at least $(z+2-1)/2$ for $z\ge3$. All within-group edges have bounded length, and cross distances are at most $r(i,j)+4(z+2)$. The graph probability is therefore at least $c(1+r(i,j))^{-\kappa\rho}$.

On this even-sized isolated component choose a balanced sign vector $\tau$. Require $`J_{xy}\tau_x\tau_y>hl`$ throughout the component, where $l=2(z+2)$. This event has positive fixed probability. Exactly $\tau$ and $-\tau$ minimize the component energy, because any other configuration loses more than $2hl$ on at least one edge and the field cannot compensate. The two have the same energy. This proves the atom bound, independent of any degeneracy elsewhere. In particular a purely absolutely continuous interpretation of the excitation measure at zero would miss a persistent part of the specified model.

**Positive gaps.** On any simple graph containing $ij$, impose $`J_{ij}<-3h`$, and require all other bonds incident to neighbors of $i,j$ other than the centers, including the bonds from those neighbors to the centers, to have magnitude below $\alpha=h/(8z)$. This involves boundedly many bonds. Every such neighbor is forced positive even with the centers constrained, so the pair has $K=J_{ij}$ and fields $`h+\sum_{x\ne j}J_{ix}`$, $`h+\sum_{y\ne i}J_{jy}`$ summed over neighbors. Both fields are smaller in magnitude than $|K|$. The gap is twice the absolute difference of the sums. Keep one of these $2(z-1)$ distinct bonds free and restrict the others in the sums to magnitude below $\alpha/(8z)$. The cancellation value of the free bond lies in $(-\alpha/2,\alpha/2)$. For $`0<\epsilon<\alpha`$, a set of length $\epsilon$ inside $(-\alpha,\alpha)$ yields gap in $(0,\epsilon]$. The Gaussian density there has a positive lower bound. This proves $`\mu_{ij}((0,\epsilon])\ge c'\epsilon\,\mathbb P(ij\in E)`$, hence the second assertion of (11) by the graph witness.

## 8. Two tests of the proposed scaling laws, including the marginal exponent

The following consequences use the uniform one-site bound in (10), which did not require $`\rho>2`$. They distinguish the specific scaling hypotheses of the reference from the more general possibility of divergent susceptibility.

**Positive spectrum.** For fixed disorder consider just sites with $`D_i>0`$. Their signs are fixed across all ground states. For each such site let $S_i$ be the nonempty set of *all* configurations attaining the constrained minimum with its sign reversed. Two of these sites are collective if and only if $`S_i=S_j`$. Indeed, collective ordering forces every minimizer with either sign reversed to reverse both. Conversely equality gives a common reversed minimum, strictly below both singly reversed sector minima. Thus even with ground-state ties, the positive-gap classes are a partition of those sites, each with a common gap.

For every positive bin the matrix of sample pair indicators including the diagonal is a sum of outer products of class indicators. Averaging, dividing by bin width and taking the right limit shows that $P=(p_{ij})$ is positive semidefinite. It is circulant by rotation invariance, hence for $k=2\pi l/N$ in $`[-\pi,\pi)`$ the eigenvalues satisfy

```math
 \widehat p_N(k)=\sum_j p_{0j} e^{\mathrm i k j}\ge0,\qquad
 \frac1N\sum_k\widehat p_N(k)=p_{00}\le 2L_0/p.                    \tag{12}
```

The bound is uniform for fields bounded away from zero. This also applies to a thermodynamic spectral measure, by taking weak limits of the positive measures with weights $\widehat p_N(k)/N$ at the modes. Its Fourier coefficients are the corresponding limits of the entries.

For example, suppose along a sequence approaching a positive critical field, $m\downarrow0$, $Nm\to\infty$, the proposed propagator (77) has a fixed positive amplitude in the following weak sense. On every fixed rescaled band $1\le k/m\le U$, the lower limit of

```math
 \frac{m^{\rho-1}}{Nm}\sum_{m\le k\le Um}\widehat p_N(k)
```

is at least $`c\int_1^U (1+\gamma x^{\rho-1})^{-1}\,dx`$ for the **same** $`c,\gamma>0`$ for all finite $`U>1`$. This follows for example from uniform scaling on each such compact band by a Riemann sum. In the thermodynamic formulation use $m^{\rho-2}$ times the spectral mass of the band. By positivity and (12) the expression is at most $C m^{\rho-2}$. At $\rho=2$ the lower bound grows logarithmically with $U$, a contradiction. For $`\rho>2`$ a single band already contradicts it. Thus even at 2 this nonvanishing-amplitude form is impossible. A statement only about the zero mode, a weakening amplitude, or a different scaling law need not satisfy the band hypothesis.

**Restriction on the energy exponent.** Write $n_N(s)$ for the expected number per site of positive-gap classes of size $s$, per unit gap at $0^+$. These densities exist by the finite polyhedral argument with the additional finite class tests. By the partition property,

```math
 \sum_s s n_N(s)=p_{00}\le C .
```

The bound passes to any limiting class densities by first using finite partial sums. Suppose the cluster scaling (30) holds with a nonzero lower amplitude, namely $`n(s)\ge c s^{(\theta-1-D_f)/D_f}`$ for $s$ from a fixed large size up to cutoffs tending to infinity, with $`D_f>0`$. The same argument works for finite-volume densities on growing ranges. The first moment then forces $`(\theta-1)/D_f<-1`$, with logarithmic divergence at equality. Combining with the proposed (33) and **connected** $\eta=0$ of (76) gives

```math
 D_f+\theta<1,\qquad D_f=(\rho-\theta)/2,\qquad
 \rho+\theta<2.                                             \tag{13}
```

In particular this excludes the positive- $\theta$ version at 2. If such scaling holds arbitrarily close to 2 from below with $`\theta>0`$, then $\theta$ must tend to zero. The one-loop truncation of (17), (76), (81) gives $\theta=1/4$ after discarding higher orders in $\rho-5/4$. Keeping that value unchanged together with the other scaling assumptions would require $`\rho<7/4`$. This is a consistency test of the extrapolation only. It supplies no unconditional cutoff at $7/4$.

**Correlation length.** Both exclusions control the length defined by the reference’s Eq. (12), whenever its derivative exists. For $`\rho>2`$ use (1), and under the field criterion use the spatial tail at the end of Section 6. Both give $`\sum_{r(i,j)>R}p_{ij}\le C R^{1-\rho}`$. On compact field intervals within either exclusion region, $`\widehat p_N(0)\ge c>0`$ by the positive-gap construction in Section 7, since summing edge probabilities from the root gives $z$. The construction is uniform there by using the minimum allowed field for the weak bonds and the maximum for the strong bond. For small nonzero modes,

```math
 0\le \widehat p_N(0)-\widehat p_N(k)
 \le \sum_j p_{0j}\min\{2,k^2r(0,j)^2/2\}
 \le C'|k|^{\rho-1}.
```

For the last step apply the tail bound beyond $1/|k|$ and sum over dyadic distance ranges up to $1/|k|$, using $`3-\rho>0`$. Thus

```math
 \widehat p_N(0)\frac{\widehat p_N(k)^{-1}-\widehat p_N(0)^{-1}}{|k|^{\rho-1}}
```

is bounded above uniformly as $k\to0$, also in any limiting transform by summability and the uniform tails. This precludes divergence of the length extracted from that difference quotient even without assuming a power-law critical window.

## 9. Scope of the verification

The accompanying Python 3 program uses only the standard library. It certifies the integer upper sum in Section 6 (its bound on $25 b_6(13/2)^2$ is 0.964731614), checks the reflection inequality on small even and odd rings using exact chord weight ratios, and tests the collective-gap criterion, the constructions of Section 7 and the class identity of Section 8 by finite enumeration. Negative controls deliberately violate tested inequalities or hypotheses and must be detected. The finite checks do not prove the general analytic arguments, and this is not a Lean formalization.

For the proposed degree six, the remaining possible region from these results is $`1<\rho\le2,\ 0<h<13/2`$. In particular the main interval of interest $`5/4<\rho<2`$ at low fields is unresolved. The proof uses summability of $\sum r^{1-\rho}$ for the barriers and smallness of $R^{2-\rho}$ for the long jumps. Both steps lose their force at 2. The density bound for a single site and the presence of atoms do not settle the collective critical question in that interval.
