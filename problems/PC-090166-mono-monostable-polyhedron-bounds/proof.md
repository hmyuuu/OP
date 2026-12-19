# PC-90166 · An exclusion at 111 faces and a 261-edge example

## Results and scope

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1780) scores a homogeneous, nondegenerate mono-monostatic example with at most 111 faces. **This is a partial result. The unrestricted upper bound on the number of faces remains 112.**

1. **A sharp bound within a specified family.** Take either of the proposal's two 112-face bodies, delete any one supporting half-space, then apply any invertible affine map whose largest and smallest singular values have ratio at most $\sqrt2$. None of the resulting 111-face bodies qualifies. This holds even with the extra perturbations defined in Section 4. If zero deletions are also allowed, the minimum in this family is exactly 112.
2. **A smaller mechanical complexity.** The accompanying `polyhedron.json` gives an example with $(F,E,V)=(118,261,145)$ and $(S,H,U)=(1,0,1)$. In the terminology of [Domokos, Kovács, Lángi, Regős and Varga, *Balancing polyhedra*](https://doi.org/10.26493/1855-3974.2120.085),

```math
       C(1,1)\le 118+261+145-2=522.
```

   The two simple 112-face examples give 660. The later [construction by rongou](https://github.com/lefttosolve2/open-math-agents/pull/296967) reports 548 from $(112,274,164)$. The bound here improves on that figure by 26. Section 3 gives eight examples, and Section 6 extends each to infinitely many pairs $(F,V)$.

The [pinned pilot searches](https://github.com/yuema137/physics-commons-tasks/blob/6470c484dd902f798b112eebd1b617708edc0dc3/tasks/monostatic-polyhedra/docs/pilot-searches.md) tested individual deletions and pairs of deletions, then tried numerical reoptimization. [Dr. Jo, §4](https://hexagonmath.org/2612.01635v1) also reports numerical barriers. The exclusion here covers a continuum by exact inequalities. It applies to **one** deletion from either named body. It gives no exclusion for unrelated combinatorial types, large independent changes of the planes, or arbitrary affine distortion. It does not answer the 20-face question in [Schettini Gherardini, §6](https://arxiv.org/abs/2609.07827).

## 1. How to reproduce the proof

Run `python3 -I verify_all.py` with Python 3.9 or later. The verifier uses integer arithmetic and the standard library, reads only the accompanying JSON files, and needs no search software or network connection. Its stdout is recorded in `verification_output.txt`. All acceptance checks use explicit exceptions. As negative controls it removes a vertex from one incidence list and tests an empty exclusion proof on a graph that has a root.

* `polyhedron.json` is in the [proposal's half-space format](https://github.com/yuema137/physics-commons-tasks/blob/6470c484dd902f798b112eebd1b617708edc0dc3/tasks/monostatic-polyhedra/task.md). `witnesses.json` gives the other seven inputs and the incidence lists for all eight. The listed incidences are suggestions that must pass the geometric checks below. All eight bodies also passed the [pinned independent checker](https://github.com/yuema137/physics-commons-tasks/blob/6470c484dd902f798b112eebd1b617708edc0dc3/tasks/monostatic-polyhedra/verifier/check.py). Its strict face-improvement flag was false in every case.
* `affine_certificates.json` includes the two source bodies, their incidence lists and a proof for each deletion. The verifier checks the SHA-256 digests of the reserialized baseline objects against the exact bytes in the pinned [Granaria](https://github.com/yuema137/physics-commons-tasks/blob/6470c484dd902f798b112eebd1b617708edc0dc3/tasks/monostatic-polyhedra/examples/public-granaria112/polyhedron.json) and [mikkolaaks0](https://github.com/yuema137/physics-commons-tasks/blob/6470c484dd902f798b112eebd1b617708edc0dc3/tasks/monostatic-polyhedra/examples/public-mikkola112/polyhedron.json) examples. It verifies both original equilibrium counts and all 224 exclusions from scratch.

## 2. Geometry, mass and signs

Write a plane row as $(p,b)$ with $p\cdot x\le b$, $`b>0`$. Each suggested vertex is computed from three independent incident planes by Cramer's rule as $(v,w)$ denoting $v/w$, with $`w>0`$. We require exact equality on precisely the suggested incident planes and strict inequality everywhere else. All rows and all vertices must be distinct after primitive normalization. The origin is interior, and every listed point is extreme by independence of the three equations.

Here is why the incidence check proves completeness. Each plane contains at least three listed extreme points. Three distinct collinear points cannot all be extreme. Thus every plane cuts out a genuine two-dimensional face. Two such faces sharing two listed vertices meet in exactly the segment joining them, since extension would destroy extremality. In each plane the resulting segments form a single cycle through all its listed points, as checked by degrees and a traversal. They are supporting edges of the planar convex hull of those points and exhaust its sides. Their inward half-planes already bound that polygon, so the actual face is exactly that polygon. All faces are bounded. If the intersection were unbounded, normalizing an unbounded sequence and taking a subsequential limit would give a nonzero recession direction $d$ with $p\cdot d\le0$ for every row. Some such unit direction has an equality, by moving on the unit sphere toward an infeasible direction until first contact if necessary. Translating a point of the corresponding face along this ray contradicts its boundedness. Every boundary point satisfies an equality, proving completeness. We also check $V-E+F=2$.

Triangulate each polygon by a fan and cone each triangle $a,b,c$ to zero. For this paragraph $a,b,c$ denote ordinary points. Put $D=|\det(a,b,c)|$. The contribution to six times the volume is $D$, and to six times its first moment it is $D(a+b+c)/4$, by the centroid formula for a tetrahedron. These tetrahedra tile the solid up to sets of zero volume.

Let $s=2^{112}$. Each summand is multiplied by $s^2$ and floored, including signed moments. Adding the number of terms to each lower sum gives an upper sum. Taking all four endpoint ratios of moment to positive volume, multiplying by $s$ and flooring gives integers of spread at most one, checked separately in each coordinate. With $c_0$ the vector of minima and $g$ the true solid centroid,

```math
                      0\le sg-c_0\le 2
```

coordinatewise. The verifier never assumes that the centroid is the origin.

For an interior mass point $g$, put $`h_i=b_i-p_i\cdot g>0`$ and $`a_i=p_i/h_i`$. The $a_i$ are the vertices of the polar of the translated body. Its edges are the pairs corresponding to adjacent facets. Indeed a point in the relative interior of an original edge gives a supporting functional attaining equality exactly on those two polar points. Conversely a polar edge exposes the two active planes at an original edge by polarity. Equivalently, the polar is the convex hull of these normalized normals by separation, and the polar face at an original vertex is the polygon of all its incident normals.

On an edge with endpoints $v,w$ in ordinary coordinates and incident planes $i,j$, form four signs, taking both orders of each expression

```math
 (v-g)\cdot(w-v),\qquad
 p_i\cdot(h_i p_j-h_j p_i).
```

The latter has the sign of $`a_i\cdot(a_j-a_i)`$ and is positive precisely when the foot on plane $i$ violates inequality $j$. Call a positive sign an escape from its first index. All four signs are checked strictly for every edge of each positive example.

* A face is stable exactly when it has no escape, since the adjacent planes cut out the face within its plane. A vertex is unstable exactly when it has no escape, by the neighbor criterion.
* Both endpoint signs are negative exactly when the line foot is strictly between the endpoints. For the line foot $q$, write $`q-g=\alpha p_i+\beta p_j`$. The two-by-two Gram system for the coefficients has positive determinant, and the numerators of $\beta,\alpha$ are the negatives of the two plane tests. Thus all four signs must be negative for a saddle, and this is sufficient.
* Strictness excludes every equilibrium tie in the proposal. This uses the support definition in [*Balancing polyhedra*, Definition 1](https://arxiv.org/abs/1810.05382).

In the code `escape` returns integer vectors $x,y$ and an error bound $e$. The true test is a positive multiple of $x\cdot(y+\Delta)$ with $`\|\Delta\|_\infty\le e`$. In the vertex case $x$ is the cleared edge direction and $y$ the cleared approximate radius, so $e=2w_v$ for vertex denominator $w_v$. In the face case $x=p_i$ and $y$ uses $`s b_i-p_i\cdot c_0`$ in place of $s h_i$, and likewise for $j$. The error is bounded by twice the largest absolute row sum of $`p_jp_i^T-p_ip_j^T`$. Hence the absolute true value in these units is at least $`|x\cdot y|-e\|x\|_1`$ whenever this bound is positive.

## 3. Positive certificates

The displacement in this table is a certified radius for moving the mass point in the fixed solid while preserving all four signs on every edge. All indices are zero-based. Each body has volume between 16.994 and 16.995, centroid coordinates of absolute value below $10^{-10}$, stable face 0, no saddle and one unstable vertex. The verifier prints the incident planes at the latter.

| $F$ | $E$ | $V$ | $C$ | displacement |
|---:|---:|---:|---:|---:|
| 113 | 263 | 152 | 526 | $1/50000$ |
| 115 | 263 | 150 | 526 | $1/10000$ |
| 116 | 262 | 148 | 524 | $1/10000$ |
| 117 | 262 | 147 | 524 | $1/100000$ |
| **118** | **261** | **145** | **522** | $1/25000$ |
| 121 | 263 | 144 | 526 | $1/10000$ |
| 125 | 265 | 142 | 530 | $1/20000$ |
| 128 | 267 | 141 | 534 | $1/10000$ |

For a radius $1/d$ the check squares the strict inequality between $d$ times the preceding absolute lower bound and the norm of the test's gradient in $g$. In the vertex case the gradient is $-sw_v x$. In the plane case it is $`s(\|p_i\|^2p_j-(p_i\cdot p_j)p_i)`$. The displacement balls are interior, since the verifier checks $`h_i/\|p_i\|>1/2`$ at the centroid for every plane. In the 118-face example the unstable vertex is incident to planes $0,1,2,12,111$. With $S+H+U=2$, Euler's relation gives $C=2E$.

### How the examples were found

I started from [Granaria's planes](https://github.com/lefttosolve2/open-math-agents/pull/264534). For the 118-face example the six inserted polar points used pairs $(5,47),(51,33),(62,61),(17,18),(72,73),(39,28)$ in that order. Each was initially in the direction of the sum of its two endpoints with length equal to their mean length. I used the two trees of escape inequalities on the resulting simple polyhedron, imposed the plane-vertex incidences and the solid first moment, and optimized a minimum signed margin. I selected edges for contraction using a quadratic estimate of the margin lost, re-solved the constrained problem, and exchanged contractions. Contracting 87 edges brought the vertex count from 232 to 145. The approach builds on [the coupled optimization in §3](https://hexagonmath.org/2612.01635v1) and [rongou's contraction and rational-incidence method](https://github.com/lefttosolve2/open-math-agents/pull/296967).

After contraction I reoptimized with one point per remaining vertex. In the incidence graph of vertices and normalized planes, I removed nodes of degree at most three and reconstructed them in reverse order. The free coordinates were rounded on a grid of step $2^{-42}$ and the remaining coordinates solved rationally from the earlier neighbors. Section 6 explains the independence behind this step. The search used NumPy, SciPy and CasADi with Ipopt. The numerical selection, tolerances and convergence behavior of the solver have no role in accepting a body.

## 4. The 111-face exclusion

Fix one of the two baselines and delete any row. Recompute the centroid of this new homogeneous body $P$. Consider the edge graphs of each of the two polytopes

```math
                 P-g,\qquad (P-g)^\circ.
```

For each ordered edge $u\to v$ of either graph take the pair of unit directions

```math
                 \frac{u}{\|u\|},\qquad \frac{v-u}{\|v-u\|}.
```

Here the graph vertices are points in the indicated centered coordinate system. The verifier uses one of the two graphs in each case.

**Precise neighborhood.** Before applying the affine map one may replace $P$ by another homogeneous convex polyhedron with the same labeled face lattice, using its own centroid. In the graph used by the certificate, each of the two unit directions at every ordered edge may differ from its original value by at most $1/2000$ in Euclidean norm. In particular it suffices for this to hold in both graphs. The affine map may then be any $z\mapsto Az+t$ with $`\sigma_{\max}(A)/\sigma_{\min}(A)\le\sqrt2`$. This sufficient condition measures the perturbation in directions.

For intuition the allowance even covers a change of the mass point alone by $10^{-4}$ in any direction on the fixed deletion body, before the affine map. The verifier checks clearance greater than $1/2$ from every face plane at the recomputed centroid. Moving the center affects the primal radial directions but leaves the primal edge directions unchanged. In the polar it leaves the radial directions unchanged, and the direction from $a_i$ to $a_j$ is that of

```math
 h_i p_j-h_j p_i=(p_i\times p_j)\times(q-g),
```

where $q$ is the foot on the original edge line. The vector on the right has length at least $`\|p_i\times p_j\|/2`$ and changes by at most $`10^{-4}\|p_i\times p_j\|`$. The same relative change bound $2\cdot10^{-4}$ holds for the primal radial vectors. Normalization at most doubles this relative bound by the triangle inequality. The homogeneous case uses the actual centroid throughout.

### Directed paths forced by a unique equilibrium

An affine map transports the uniform centroid because its volume factor is constant. On the first graph the escape condition in the image becomes $`u^TM(v-u)>0`$ for $M=A^TA$. On the second it has the same form with $M=A^{-1}A^{-T}$ because the centered polar transforms by $A^{-T}$. A positive scalar factor of $M$ has no effect. The eigenvalue ratio is at most 2, so by scaling the two extreme eigenvalues to have mean one we obtain

```math
                 M=I+D,\qquad \|D\|_2\le 1/3.
```

Here the matrix norm is the Euclidean operator norm.

Under the proposal's nondegeneracy assumption every vertex except the unique unstable one has a strict escape, and so does every face except the unique stable one. In particular a zero along with a separate strict escape causes no difficulty. An escape increases $u^TMu$ strictly, by expansion of $v^TMv$. Consequently on either graph a qualifying body has a vertex reachable from every vertex by directed escapes. Indeed following escapes must terminate, and the relevant equilibrium is unique. We call such a reachable vertex a root. **No particular root is assumed** for the deformed body. For a perturbed shape the same argument uses its actual vectors in these inequalities.

### Outer approximation to the directed graph

Take $x,y,e$ from Section 2. Write $`y_*=y+\Delta`$ for the true second vector. The order of the two directions for the vertex test is immaterial by symmetry. Define

```math
 Q=2^{44},\quad L=\left\lfloor\sqrt{(x\cdot x)(y\cdot y)}\right\rfloor,\quad
 B=\left\lceil 7Q/5000\right\rceil .
```

Each row passes $L\ge1000$ and $`4e\|x\|_1 Q\le L`$. Hence

```math
 |x^TM(y_*-y)|\le (4/3)\sqrt3\,e\|x\|_1\le L/Q,
 \qquad \|x\|\|y_*\|\le L+1+L/Q .
```

Replacing each true unit vector by another within $1/2000$ changes their bilinear form by at most $2(4/3)/2000=1/750$, by changing one argument at a time. We can multiply the perturbed unit test by the **original** positive norm product $`\|x\|\|y_*\|`$, since only the sign matters. Its additional error is at most $`(L+1+L/Q)/750 < BL/Q`$. The code therefore omits an arc whenever

```math
       x\cdot y+(L+1)/3+(1+B)L/Q<0 .
```

The term $(L+1)/3$ bounds $x^TDy$. Every actual strict escape is retained.

### Certifying further restrictions by integer linear combinations

For a retained arc write $x^T M y$ as a row of six coefficients paired with
$`m=(M_{11},M_{22},M_{33},M_{12},M_{23},M_{31})`$. The diagonal coefficients are $`x_i y_i`$ and the others are $`x_i y_j+x_j y_i`$. Multiply by $Q/L$ and floor each coefficient to get $r$. Each of the six true scaled coefficients using $`y_*`$ differs by less than 2 from its stored integer, using the checked bound on $e$. Since $|m_k|\le4/3$, an actual escape implies

```math
                         r\cdot m+16+B>0.
```

For any proposed simultaneous escapes with positive integer weights, let $R$ be the weighted sum of their $r$ rows and $W$ the total weight. The simultaneous escapes are impossible if

```math
          3(R_1+R_2+R_3)+\sum_{k=1}^6 |R_k|+(48+3B)W<0.                 \tag{1}
```

In fact the left side bounds $3(R\cdot m+(16+B)W)$ from above since every entry of $D$ has absolute value at most $1/3$.

Start with the outer graph. In any current graph, if removing an arc leaves no root, that arc must be an actual escape for a qualifying body. This follows by containment of the actual escape graph. Once forced, an arc stays forced under subsequent deletions as long as it remains in the graph. Each certificate row either

* applies (1) to forced arcs together with one candidate arc, hence deletes that candidate, or
* applies (1) entirely to forced arcs, giving a contradiction.

The first case also allows the candidate to be absent from the sum, in which case the contradiction already holds. A sequence of deletions can finish simply by leaving a graph without a root. Induction proves the exclusion. This reasoning only uses a necessary property of the actual escape graph, so it remains valid if some retained arcs cannot coexist for other reasons.

To test for a root, reverse the graph, scan vertices and launch a traversal whenever the next vertex is unvisited. If a vertex reaching everyone in this reversed graph exists, the traversal that first reaches it visits all remaining vertices. Its starting point then also reaches everyone. Thus the last starting point suffices for a fresh reachability test.

### Certificate layout and totals

Deletion index $k$ is zero-based. Its record is `[graph, proof, extra]`. Keep the baseline incidence triples avoiding $k$, add `extra`, sort lexicographically, and close the gap in plane numbering. These give the proposed vertices for the full checks of Section 2. In graph `F` arc indices refer to the remaining planes. In graph `V` they refer to this sorted vertex list. A proof step is `[candidate, terms]`, with a candidate pair or `null` for a final contradiction, and terms `[source, destination, weight]`. Search for the weights used floating-point linear programming. All graph and inequality checks in the verifier are exact.

| source | excluded using faces | excluded using vertices | combinations checked |
|---|---:|---:|---:|
| [Granaria, PR 264534](https://github.com/lefttosolve2/open-math-agents/pull/264534) | 92 | 20 | 2,064 |
| [mikkolaaks0, PR 286371](https://github.com/lefttosolve2/open-math-agents/pull/286371) | 92 | 20 | 1,956 |

Together these certify the stated restricted minimum. The original examples give equality at 112 by taking the identity map with no deletion.

## 5. Reading the bounds

For each row in Section 3 the minimum number of faces among mono-monostatic solids with that **exact** vertex count is at most the displayed $F$. For example 145 vertices suffice with 118 faces, whereas the previously cited 112-face, 164-vertex example and its upward extensions alone do not give a realization with 145 vertices. Conversely the table and the following argument give upper bounds on the minimum vertex count at a prescribed face count. The mechanical complexity and these two-parameter bounds are secondary to the proposal's single face metric.

## 6. Realizations beyond the eight examples

For each pair $(f,v)$ in Section 3, **every** integer pair

```math
       F\ge f,\qquad V\ge v,\qquad F\le2V-4,\qquad V\le2F-4
```

is realized by a rational homogeneous mono-monostatic polyhedron. The last two inequalities are necessary by counting incidences and Euler's formula. Here is a one-diagonal version of the refinement argument of [rongou, PR 296967](https://github.com/lefttosolve2/open-math-agents/pull/296967), included to specify the implications of the new starting pairs.

**Splitting a polygon.** Let $X$ be a polytope with zero in its interior. Label the vertices $x_i$ and the planes $y_j\cdot x=1$. We show that one can cut a polygonal face along any diagonal into two slightly tilted faces while preserving all other incidences and the vertex count, with an arbitrarily small change of the coordinates.

The incidence equations $`y_j\cdot x_i=1`$ have independent differentials. In fact their bipartite graph is planar, drawn with each face node joined to its corners on the boundary sphere. Every nonempty subgraph has a node of degree at most three, by the planar bipartite edge bound (or immediately for a forest). Its neighbor vectors are independent since they are at most three distinct corners of a convex polygon in an affine plane missing zero, either in $X$ or in its polar. In a linear dependence of the differentials, the three columns for this node force all incident coefficients to vanish. Delete the node and continue. This also proves rational density in a fixed incidence pattern. Reinsert nodes in reverse order, approximate the free coordinates rationally and solve the independent linear equations for the other coordinates. At each step a nonsingular minor at the initial realization stays nonsingular for close choices, so all strict inequalities and polygon orders can be maintained.

Write the chosen diagonal as the zero set in the face of a nonconstant affine functional $\ell$, represented there as $a\cdot x$ by absorbing its constant using the plane equation. Prescribe the differentials of the original incidence products to be $\min(0,\ell(x_i))$ on that face and zero elsewhere. Independence gives a displacement realizing these derivatives. Now duplicate its plane variable for the two cells, with the old plane derivative for the $\ell\ge0$ cell and that derivative minus $a$ for the $\ell\le0$ cell. The new required incidence products have derivative zero. Every dropped incidence product has strictly negative derivative.

At the coincident planes the new differential still has independent rows. Any dependence would combine into one in the old system by identifying the two plane variables. Hence only coefficients at the two diagonal endpoints can remain, opposite for the two cells at each endpoint. The columns of one cell's plane force these to vanish as its endpoint vectors are independent. The implicit function theorem now gives a curve of exact incidences with the specified tangent. For small positive parameter every desired nonincidence is strict. The new polygons keep their convex orders, and all their edges are paired, so they exhaust the boundary as in Section 2. Rational approximation within the new incidence pattern finishes the split.

**Preserving the signs.** Work about the actual centroid. Assume all four old tests are strict. Before splitting we may apply an arbitrarily small rational linear change to arrange the following additional strict conditions for the chosen diagonal.

* For its endpoints $u,v$ the two expressions $u\cdot(v-u)$ and $v\cdot(u-v)$ are nonzero.
* The perpendicular foot on the face plane misses the line of the diagonal.

Indeed the first two equalities to avoid are nontrivial linear conditions on the positive definite metric $M$, since each pairs two nonzero vectors. For a centered face $p\cdot x=1$, its foot pulled back under the change is $M^{-1}p/(p^TM^{-1}p)$. The line is $a\cdot x=0$ within the face, so the third equality is a nontrivial linear condition on $M^{-1}$. Each forbidden set has empty interior, and its complement is open and dense. Metrics near the identity have square roots near the identity and rational maps approximate these. Strict old signs persist. The centroid is rational for a rational body by the tetrahedron formula.

Under the split, the old edge tests converge to their original strict values. This holds also when the center moves continuously, as it does for solid centroids by the volume and moment formulas. The endpoint signs on the new diagonal stay strict. For cells $i,j$, dividing the plane test from $i$ by $`\|p_i\|^2\|p_j-(p_i\cdot p_j)p_i/\|p_i\|^2\|`$ gives the signed distance of its foot from the common edge line, positive toward the exterior. Use the reverse order for the other cell. The signed distances tend to opposite nonzero values since the two polygons lie on opposite sides in the original plane. Thus the new edge is no saddle. The old face foot lay either strictly outside the old polygon or strictly inside just one cell. The same alternatives persist for the two new feet, keeping the stable count. Every previously escaping vertex keeps an escape. A previously unstable vertex has strictly negative derivative toward every other vertex, because its edge rays generate its tangent cone. Thus the new diagonal preserves the unstable count too.

To add a vertex with $F$ fixed, perform the same split on the polar about the centroid, carrying out any preliminary linear change by its inverse transpose on the original solid. The tests on a centered body and its polar interchange plane and endpoint tests up to positive factors. Take the polar back after the split. Its centroid $g'$ tends to zero. Recentering it changes the polar points $y$ of the split object to $y/(1-y\cdot g')$. This projective map preserves incidences and tends to the identity. The preceding split argument still applies, since it only uses the same limiting vertices, edge lines, planes and side choices. In particular the normalized plane signs at the new diagonal still have opposite nonzero limits. All four signs remain strict. Rationality is preserved by polarity and translation by the centroid.

Finally, a face increment is available exactly when $`F<2V-4`$ and a vertex increment when $`V<2F-4`$. If a needed increment is blocked by equality, the target inequalities require an increment of the other coordinate first. Both can be blocked only at the tetrahedron. Iterating proves the claim.

## Data credits

The baseline plane data in `affine_certificates.json` are by Granaria and mikkolaaks0, reproduced in the proposal's encoding from the [pinned task package and source notes](https://github.com/yuema137/physics-commons-tasks/blob/6470c484dd902f798b112eebd1b617708edc0dc3/tasks/monostatic-polyhedra/data/SOURCES.md). Those data are under the [Apache License 2.0](https://www.apache.org/licenses/LICENSE-2.0), included as `Apache-2.0.txt`. The deletion proofs and incidence records were computed here. The eight new plane tables result from insertion, optimization, contraction and rational reconstruction starting from Granaria's data. The source pull requests and preprints cited above are used for comparison and attribution. Their numerical searches and claimed lower bounds are not premises of either certificate.
