# A surface-order gap around a flat 3D Ising state

**Physics Commons, 3D Ising collection, Track 3C, Non-translation-invariant states, PC-13161.** Partial result for expert review.

## 1. Statement and inputs

Use unit cubes with integer vertices. Their centers form a translate of the simple cubic lattice. The zero-field spins are ±1, nearest neighbors share a face, the coupling is one, and every bond occurs once. The Boltzmann weight is proportional to $q^{\#\text{ unequal bonds}}$, including bonds to fixed neighbors, with

```math
 q=e^{-2\beta}=2^{-b},\qquad 160\le b<\infty,\quad
 t=b-132,\qquad z=2^{-2t}.
```

Let $\eta=+1$ below height zero and $-1$ above. Write $B_R=(-R,R)^3$ for the **centers** in this cube, $S_R$ for their exterior nearest neighbors, and $D$ for the flat Dobrushin limit with exterior spins $\eta$. Let $`m_*`$ be the plus-state magnetization at this same temperature. It is defined by a limit, never supplied as a numerical input. For any Gibbs state $\nu$ put

```math
 d_\nu(x)=m_*-\eta_x\,\nu(\sigma_x),\qquad
 A_N(\nu)=\frac{1}{8N^2}\sum_{x\in B_N}d_\nu(x).
```

All deficits are nonnegative by ferromagnetic order. The normalization uses surface area, so a one-layer change can have order-one cost. Here and below the radii and half-heights are positive integers. Translating or rotating the lattice, template and boxes together, or flipping all spins, gives the corresponding claims for every axis and split.

**Claim.** The flat state is pure. It satisfies

```math
 \limsup_N A_N(D)\le 4z/(1-z)<1/48.
```

For **every other extremal Gibbs state** $\nu$,

```math
 \liminf_N A_N(\nu)\ \ge\ t/(8b)-4z/(1-z)>1/48.                 \tag{1}
```

In particular a pure state with a subsequence of normalized deficits at most $1/48$ in the limit must be the chosen flat state. The next inequality uses only the two mean profiles. For every other pure state,

```math
 \liminf_R\frac{1}{2R}\sum_{x\in S_R}
   |\nu(\sigma_x)-D(\sigma_x)|\ \ge\ t/b-64z/(1-z)>1/6.       \tag{2}
```

**Moving planes.** Let $\mathcal E$ comprise all such signed coordinate splits at integer heights and the two constant sign patterns. Write $A_N^\xi$ for the same deficit using sign pattern $\xi$, always in the original centered cube. For a translation-breaking pure state we obtain the equivalence

```math
 \nu\text{ is an axis-normal Dobrushin state}
 \quad\Longleftrightarrow\quad
 \liminf_N\min_{\xi\in\mathcal E} A_N^\xi(\nu)\le 1/48.
```

Section 7 proves the uniformity needed to move the plane. On a finite cube there are only finitely many different restrictions in this minimization.

There is no assumption on invariance, monotonicity, interface representation or mixing of the candidate. The proof also yields stability under arbitrary flips of up to a small linear number of lateral boundary spins in infinite cylinders (§6).

This is a restriction on a possible extra pure state. It leaves open states at positive surface distance from all flat templates, including potential tilted or step states. A nontrivial convex mixture with a tiny weight on a second state illustrates why purity matters.

**Framework.** This is a low-temperature contour proof. The geometric input is the standard wall representation in Gheissari and Lubetzky [1, §2], in particular Lemmas 2.5 and 2.12 and Observation 2.13. Only its geometric statements are needed. The temperature cutoff is derived below. The deletion argument is inspired by [1, §3]. We supply our own probability bounds, including the effect of bubbles. The fold used to identify the limit follows [2, §3]. We use the ordinary ferromagnetic FKG and Griffiths–Kelly–Sherman inequalities and the DLR conditional law. No scaling assumption, fitted parameter, Monte Carlo result, conformal bootstrap datum, empirical critical point or external numerical table is used. The local probability example fixes $b=512$, a two-by-two cross-section, half-heights 1, 2, 3 and a relative tolerance $2^{-220}$. Section 8 gives the error rule before the evaluation. There is no comparison to a numerical benchmark.

## 2. Geometry and finite-volume conventions

Let $D_n$ be the Gibbs law in the infinite cylinder with horizontal cross-section $(-n,n)^2$ and prescribed sides $\eta$. First truncate at heights $\pm H$ with flat exterior. For fixed $n$ the vertical process has finite slice space and positive transfer weights. The end conditions disappear as $H\to\infty$. For example the two constant-side half-cylinders have strictly positive transfer matrices, so their normalized end messages converge by Perron–Frobenius. In either tail, two consecutive layers matching the local exterior occur infinitely often almost surely. Indeed, conditional on all other spins a specified block of two slices has probability bounded below by a positive constant depending on $n,b$. Apply this to successive disjoint blocks. One can also prescribe two consecutive slices simultaneously in two independent samples.

Extend by the exterior and draw a unit dual face on each unequal bond. Use vertex contact for face connectivity. Each component separately has even incidence around each dual edge. This follows from parity around the corresponding four-spin square, since all incident faces touch. The component containing the exterior plane is the extended interface. All others are finite closed components called bubbles. The two aligned layers supply barriers in the tails. In a finite box, each bubble is an even, vertex-connected set of faces in the closed box. Conversely each such nonempty set defines a spin flip of finite support by crossing parity from the exterior. Path independence follows by decomposing a closed lattice walk into elementary squares modulo two. The exterior of a box is connected, so no exterior spins are flipped. The same reasoning applies to finite bubbles in a cylinder. A bubble can be nested inside another.

Given an interface, the residual gas consists of these bubbles, mutually vertex-disjoint and avoiding every vertex of the extended interface, each with weight $q^s$ for $s$ faces. There is no extra sign choice. Add face sets modulo two to the spin configuration determined by the interface alone. Thus a prescribed compatible list of bubbles has conditional probability at most $q^{\sum s}$ by deleting it. This remains valid on passing to the cylinder. In a plus cylinder the only objects are bubbles.

Here are the precise wall facts we use. A ceiling face is a horizontal interface face with no other interface face projecting to its unit square. The other interface faces split into maximal vertex-connected walls. Standardize a wall by moving its exterior ceiling to height zero. The standardized walls have vertex-disjoint projections on the horizontal grid, and each collection with this compatibility reconstructs a unique interface. Each wall meets its exterior ceiling, hence in standard position has a vertex at zero height. Its filled projection includes the bounded complementary regions. These hulls are nested or disjoint, with nesting determined by the projections. A column sees only the stack of walls whose hulls contain it. Removing walls restores a flat face at each removed horizontal projection and translates the remaining pieces vertically, by a common shift on each connected complementary region of the removed projections. These are the geometric facts from [1], including the ceiling and nesting definitions there. They apply without end caps, which is why the deletion below is done in the cylinder.

The excess $m(W)$ is the number of wall faces less the number of distinct horizontal unit squares in its projection. It adds over walls. A column has an odd number of horizontal interface faces, so any repeated column has at least three. In particular $|W|\le 2m(W)$, and its projected vertex set has size at most $8m(W)$.

We spell out two useful diameter estimates. Consider the interface with just one standard wall and no bubbles.

* In each horizontal unit layer where spins differ from the flat assignment the finite nonempty difference set has planar edge boundary at least four. These vertical faces are charged in full. The layers affected are within $m/4$ layers of the split on either side. Indeed the wall is vertex-connected and meets height zero, so reaching any height requires a vertical face in every intervening layer. A horizontal excess face at height $h$ also requires reaching that height.
* Let $w$ be the width of the wall projection in the first coordinate, measured in unit strips. Each intervening strip meets a face spanning that strip by connectivity. If it meets a horizontal wall face, the repeated column contributes at least two units of excess. Otherwise it meets a vertical face parallel to the first axis, and along that horizontal line there must be at least two spin changes since the two ends have the same exterior sign. There are in addition at least two faces normal to the first axis, by crossing a nonempty difference set in that direction. Hence $m\ge 2w+2$, and likewise in the other horizontal direction. Filling the projection does not increase its widths. In particular $m\ge4$.

The width in each horizontal direction is positive since a nonflat spin configuration differs from the reference in some cell and has boundary faces normal to both horizontal axes. For each outermost wall choose a stack under it of maximal total excess $m$, including the outermost wall. Ties can be fixed lexicographically. Use as a covering box the horizontal bounding rectangle of that outer wall and the layers within $\lfloor m/4\rfloor$ of the split on either side. The standardization shifts add along each stack, so these boxes cover all departures from $\eta$ in the interface-only configuration. Take the maximum over all columns in the hull, including wall columns. The box has at most $m/2$ cells in each direction, at most $m/2-1$ horizontally. Different outermost walls use disjoint witness lists. We do not charge all interior walls to each box.

For a bubble of $s$ faces use the bounding box of its flipped cells. Each occupied unit slice normal to an axis costs at least four faces by the same planar boundary argument. No intermediate slice can be empty, since an empty unit slice would leave no face spanning it and disconnect the bubble. Thus each extent is at most $s/4$, also at most $s/2-1$ since $s\ge6$. We call $s$ its mass and $m$ the mass of the preceding wall box. These covers overcount possible defects, including any cancellations from nested bubbles.

## 3. An explicit bound on the cost of moving the interface

We give details since using a bare energy penalty for a wall while ignoring the excluded bubbles would leave an uncontrolled error. All logarithms in this section are natural.

In a capped box start with the bubble gas with no interface exclusions. Impose avoidance of the extended interface one face at a time in lexicographic order of position and orientation. Include exterior plane faces meeting the box, and omit those that cannot touch any bubble. The log of the ratio of gas partition functions is the sum over these faces $f$ of

```math
 g(f)=\log(1-p_f),
```

where $p_f$ is the probability of a bubble touching $f$ under the exclusions already imposed. A unit face meets at most $4\cdot12=48$ faces including itself. There are at most $48^{2s}$ connected sets of size $s$ touching a fixed face, by choosing a first face and traversing a spanning tree out and back. Thus $`p_f\le\sum_{s\ge1}2^{-(b-12)s}<1/2`$.

For clarity, compare two such probabilities at corresponding faces after a vertical translation. Suppose permission to use a bubble is the same in the two gases for all bubbles in the local region under consideration. Draw independent packings. Form components by vertex contact of their union, with coincident faces counted once and marked as belonging to both. One can exchange the two colors on every component touching the test face if each bubble there is allowed in both gases. This preserves weights and interchanges the two occupation events. The exceptional event is invariant under that exchange on good components. Consequently the difference in probabilities is at most the probability that a component touching the test face contains a bubble forbidden in the other gas.

A union component with $s$ distinct faces has at most $48^{2s}3^s\le 2^{14s}$ colored descriptions. The monochromatic vertex-components recover the bubbles in each copy, so a description costs at most $q^s$ by deletion in the two gases. This gives a bound independent of the caps. In particular, as the caps recede the $g$'s at fixed faces are Cauchy, since a different cap permission requires a connecting component reaching the caps. We use their limits. If earlier forbidden faces agree locally after translation and a connection to a difference needs at least $\max(1,r-2)$ faces, then

```math
 |g-g'|\le 2\sum_{s\ge\max(1,r-2)}2^{-(b-14)s}
              \le 2^{-80-r},\qquad r\in\mathbb Z_{\ge0}.       \tag{3}
```

The factor two is the log Lipschitz constant. The worst scaled bound occurs at $r=3$. Also $|g|\le 2^{-80}$. The limits give interface **probability ratios** by taking ratios first in the capped box. For a fixed finite interface the event specifying it and forbidding additional contacts is local after the fixed exterior is included. It is possible with positive probability by fixing a finite segment including aligned layers. Almost surely the cylinder has some finite interface by the layer barriers. Thus no normalization at infinite volume is being assumed.

Fix a list of distinct prescribed standard walls of total excess $m_0$. Start with these walls in an interface containing them. Repeatedly add any remaining wall whose projected vertices are at horizontal sup distance at most its **own** excess from the projected vertices already selected. Use a fixed order if needed. Delete the resulting collection, of total excess $M$, giving an interface $J$. Write $P$ for the deleted projected vertices, $|P|\le8M$. The bare weight ratio of original to image is $q^M$. At most $2M+M$ unpaired faces come from deleted walls and restored horizontal squares.

Pair all other faces by the standard vertical translations. For a pair let $r$ be the minimum sup distance from a projected vertex of the face to $P$. The earlier forbidden faces in the two gases match after translation out to the deleted projections. More explicitly, a connected set of $`s<r-2`$ faces touching the test face, together with all faces touching the set, projects into the same undeleted region as the test face. Each successive face adds at most one grid unit of reach. Near the cylinder rim one extends the exterior ceiling horizontally with shift zero. The region has a common vertical shift, the cylinder sides are vertical, and lexicographic order is preserved. Thus (3) applies. At small $r$ use (3) with its trivial minimum of one. Including the relevant exterior plane faces in this argument treats contacts at the cylinder rim.

For a fixed $r$, at most $8M(2r+1)^2$ projected vertices can realize the minimum. At such a vertex at most four ceiling faces occur, and any remaining wall there has excess less than $r$ by the stopping rule. At most one wall projects to that vertex. Hence the count of pairs is bounded by

```math
 8M(2r+1)^2(4+2r)\le4M(4r+9)^2(r+1).
```

Together with the unpaired faces, the total change of the bubble log weight in absolute value is at most

```math
 2^{-80}M\left[3+4\sum_{r\ge0}(4r+9)^2(r+1)2^{-r}\right]
 =5651\,2^{-80}M<M/2.
```

Since $`e^{1/2}<2`$, the probability ratio is at most $2^{-(b-1)M}$.

**Preimages.** For fixed image, prescribed list and $M$, it suffices to record the removed standard walls. Connect the newly selected projections to earlier ones by horizontal grid paths of length at most twice the added mass. The union has at most $10M$ vertices. Each component contains a prescribed wall. Take a spanning forest rooted at one known vertex per prescribed wall, splitting connected components with several roots by multiple-source search. Choose a definite root vertex from each prescribed projection. Record the trees in root order.

* Tree sizes with total at most $10M$ take at most $2^{10M}$ choices by partial sums. Traversals take at most $4^{20M}$ choices using the four grid directions. Mark one projected vertex at the floor of each removed wall, at most $2^{10M}$ choices. Distinct projections ensure distinct marks.
* In mark order the face counts have total at most $2M$, giving at most $2^{2M}$ choices. The marked vertex at height zero in standard position and a face walk specify each wall. For $s$ faces this has at most $12\cdot48^{2(s-1)}\le 2^{12s}$ choices, altogether at most $2^{24M}$.

This gives $2^{86M}$ possibilities. Reinsert the standard walls into the image using the bijection of [1]. Summing over images and masses gives

```math
 D_n(\text{all prescribed walls occur})
 \le\sum_{M\ge m_0}2^{-(b-87)M}\le 2^{-(b-88)m_0}.           \tag{4}
```

The case of an empty list uses probability one. A prescribed list of bubbles of total area $s$ adds a factor at most $q^s$ by conditioning on the interface. This does not require independence of walls and bubbles.

## 4. A path bound with a summable error

Consider two independent flat cylinders, possibly of different widths, with the same split. Extend by $\eta$ when needed. In the upper half we can also use one flat and one all-minus cylinder, or in the lower half one flat and one all-plus cylinder. In each case any disagreement in the indicated region belongs to at least one of the defect covers of §2. We can work with the whole union of the covers. The following bound applies also if the lower-half covers of one flat sample are reflected into its upper half and used together with its upper-half covers. For this last application use a **single** upper-half box for each wall stack (the covering box is symmetric) and fold each bubble box by absolute height, keeping its original sign of placement in the record. This cannot increase extents, and no witness is charged twice.

A nearest-neighbor path in the covered set starting at a given site and reaching sup distance $d$ yields a simple chain of covering boxes with successive boxes intersecting or adjacent. Use a shortest such chain, so a box never repeats. Its total mass $M$ obeys $M\ge2(d+1)$, since the union spans at least $d+1$ cells in one coordinate. For horizontal reach $d$ we have the better $M\ge2(d+1)+2$ by the horizontal width savings in §2.

Here is a count for a box of given mass $m$ containing a specified entry site.

* A wall witness is a maximal stack. Choose a column realizing it in the outermost rectangle. The offsets of the chosen column from the entry column have at most $m^2\le2^m$ choices for integer $m\ge4$, by the width bound. For each wall of excess $m_i$ on this stack choose its floor vertex relative to the chosen column. In each coordinate there are at most $m_i$ possibilities since the column is within the projection hull of width at most $m_i/2-1$. Thus these vertices use at most $2^m$ choices together. Stack masses cost at most $2^m$ choices by composition. The face counts $`s_i\in[1,2m_i]`$ use at most $`\prod_i 2m_i\le2^m`$ choices. Face walks use at most $2^{24m}$. This is within $2^{30m}$.
* A bubble needs at most $(2m+2)^3\le2^{6m}$ choices for a vertex relative to the entry cell and $2^{12m}$ choices for its walk. In the folded case record which of the two preimages of the entry site is used.

To pass from a box of mass $m$ to the next entry site, there are at most $(2m+1)^3\le 2^{5m}$ displacements, within a budget of $2^{10m}$. Box type and sample (or reflected placement) take at most four choices per box. Ordered masses use at most $2^M$ choices. Thus there are at most $2^{43M}$ records. The bounds used above follow from $m^2\le 2^m$ at 4 and induction, and from the decreasing consecutive ratios of the linear factors. Only realizable records with disjoint witness lists within each sample are counted in the probability sum. Equations (4) and the bubble estimate bound each by $2^{-(b-88)M}$.

Consequently, for any lower mass cutoff $L\ge1$, the omitted probability of existence of a chain from that site with mass at least $L$ is bounded by

```math
 E_b(L)=\frac{2^{-(b-131)L}}{1-2^{-(b-131)}}\le 2\,2^{-tL}.    \tag{5}
```

For a covered path to distance $d$ we may use $2z^{d+1}$, or $2z^{d+2}$ for horizontal travel. This is the controllable approximation used below. A single sample also satisfies the bound by dropping the other sample. All path estimates are uniform in the cylinder widths and pass to local limits for fixed reach by stopping at first exit. No percolation independence assumption on the covers was made.

## 5. Exchange, limits and the flat profile

For two independent Ising samples in a common finite region with possibly different exterior spins, exchange the copies on each connected component of the disagreement set which does not meet a differing exterior neighbor. This is a weight-preserving involution. Internal edge products are interchanged and across the component boundary the neighboring spins agree. If an event on a test set differs between copies and none of its sites is connected by disagreements to a differing exterior site, its signed indicator difference cancels under this exchange. Thus total variation (supremum over events) on the test set is bounded by the crossing probability. We can condition on both exteriors. In cylinders one may first cut at large heights, count reaching a cut as a failure, and then send the cuts to infinity using (5) or the aligned layer barriers.

Apply this to two widths $m\ge n$ in the smaller cylinder. A test site in $B_a$, $a\le n$, must travel horizontally at least $n-a+1$ to reach an actual differing exterior site. Include that final site, where the smaller sample is extended deterministically. By (5), for $U\subset B_a$,

```math
 \|(D_n)_U-(D_m)_U\|_{\rm TV}
 \le |U|E_b(2(n-a+2)+2)\le 2|U|z^{n-a+3}.                 \tag{6}
```

This gives a unique limit $D$, satisfying the Gibbs equations by locality. For a site $x$ in layer $h=|x_3|+1/2$ compare instead with the cylinder of the same width with constant exterior $\eta_x$. A path must reach the opposite half. Up to the site just before it first leaves the initial side it spans at least $h$ layers. In that half (5) applies. The constant cylinders converge by order to the corresponding full-space bulk states. In particular for the plus case they dominate the full-space plus state and any limit is bounded above by it. Since a spin has range two, we obtain

```math
 0\le d_D(x)\le 4z^h.                                         \tag{7}
```

The flat phase really breaks translation symmetry. A wrong spin requires a covering box, whose mass is at least four. The one-sample version of (5) gives $`D(\sigma_x\ne\eta_x)\le E_b(4)<1/2`$ on both sides.

**Identification with symmetric boxes.** We include this step to avoid requiring a convention on the order of limits. Reflect the upper site $u$ to $\bar u$ in the lower half and set $`T_u=(\sigma_{\bar u}-\sigma_u)/2`$, $`S_u=(\sigma_{\bar u}+\sigma_u)/2`$. Precisely one is nonzero. For symmetric boxes with flat exterior, $T=+1$ outside. On the upper half the pair interaction is $`2\beta(T_uT_v+S_uS_v)`$. Bonds through the split give the one-site exponent $`\beta(S_u^2-T_u^2)`$ on the first layer. Side and end terms are nonnegative fields on $T$.

For completeness, every monomial moment of $T$, allowing powers 1 and 2 at a site, decreases under symmetric domain enlargement. In the enlarged box introduce nonnegative $T$ fields. Given the active set $`A=\{u:T_u\ne0\}`$, the two spin systems are independent ferromagnets on $A,A^c$ with the indicated $T$ fields and zero $S$ fields. The law of $A$ is log-supermodular. Its weight is a modular site factor times $`Z_T(A)Z_S(A^c)`$. To see log-supermodularity of each induced partition function, the ratio for adding $v$ is

```math
 2\cosh H_v\prod_{u\sim v,\ u\in A}\cosh(2\beta)
 \left\langle(1+\sigma_v\tanh H_v)
    \prod_{u\sim v,\ u\in A}(1+\sigma_v\sigma_u\tanh(2\beta))\right\rangle
```

where $v$ is an independent uniform sign in this expectation. Expand the product. Every retained term is a nonnegative coefficient times a spin correlation increasing under enlargement by Griffiths' inequalities. The ratio increases. Complementation preserves log-supermodularity. The conditional monomial means for $T$ are increasing in $A$ by the same inequalities, taking zero if a required site is absent. Conditional covariances with $T_v$ are nonnegative, and covariance of the conditional means is nonnegative by FKG on $A$. Differentiating in the field at $v$ proves the assertion by pinning the added sites to $T=1$. This is the agreement-set method of [2] with our orientation.

It follows by cofinality that cubes and iterated cylinders have identical limiting $T$-moments, hence identical $T$-law (the three local values are distinguished by $1,T,T^2$). In $D$, a site where $T=0$ requires at least one wrong spin among the reflected pair. The folded path estimate in §4 implies no infinite component of such sites, by taking the reach to infinity and then a countable union. This property depends only on $T$. Given $T$, the $S$ signs on each finite inactive component have the zero-field ferromagnetic law with coupling $2\beta$, independently across components. Indeed, condition in the folded DLR equation on any finite union of these components and on their active boundary, and then specify the zeros of $T$ inside. This determines all remaining finite-dimensional distributions. Every cube subsequential limit is therefore $D$.

## 6. Boundary changes and purity

Write $\gamma_R^\xi$ for the Gibbs law in $B_R$ with exterior shell $\xi$. Each exterior site is incident to exactly one crossing bond. Changing $k$ shell spins changes the unnormalized weight by a factor in $[q^k,q^{-k}]$. Therefore the normalized likelihood ratio is at most $q^{-2k}$.

Let $(\tau,\xi)$ have **any** joint distribution with marginals $`\nu_{S_R},D_{S_R}`$. Write $K$ for their Hamming distance. Fix $`a<R`$ and $U\subset B_a$. Exchange between a draw from $\gamma_R^\tau$ and an independent full draw from $D$, stopping at the inner boundary of $B_R$. A crossing from $U$ travels at least $R-a$ inside. On $K\le k$ bound the first law by $q^{-2k}\gamma_R^\xi$ for this crossing event, then remove the restriction on the nonnegative integrand. After averaging $\xi$ the two interior samples are **independent** copies of $D$, since the second one never used $\xi$. By (5),

```math
 \|\nu_U-D_U\|_{\rm TV}
 \ \le\ \mathbb E\|(\gamma_R^\tau)_U-D_U\|_{\rm TV}
 \ \le\ \Pr(K>k)+2|U|\,2^{2bk-2t(R-a+1)}.                  \tag{8}
```

Total variation is in $[0,1]$. In particular $b=160,R=128,a=1,k=20,U=B_1$ give the remainder $2^{-764}$. The control parameters are the distance to the shell and the allowed number of changed spins.

Use identical shells with $\nu=D,k=0$. For any local event its conditional probability given the exterior converges in $L^1$ to the constant $D$-probability. Every tail event is therefore independent of all local events and hence of itself. Tail triviality implies purity. Explicitly, in a nontrivial DLR decomposition the bounded density of a component relative to the mixture must be exterior measurable for every $R$, by their common finite conditional distributions. Reverse martingale convergence makes it tail measurable, hence constant. Conversely a nontrivial tail event splits a Gibbs state into two Gibbs states by conditioning. This also shows that distinct pure states have TV tending to one on $B_a$ as $a\to\infty$. For an event with distinct means the same exterior kernel converges to the respective constants almost surely by tail triviality. This gives a separating event, which can be approximated by cylinder events in the sum of the two laws.

For distinct pure $\nu,D$, set $k=\lfloor cR\rfloor$ in (8) with $`0<c<t/b`$, send $R$ to infinity at fixed $a$, and then $a$ to infinity. Uniformly over couplings, $`\Pr(K>cR)\to1`$, so

```math
 \liminf_R \inf_{\text{couplings}}\mathbb E K/R\ge t/b.      \tag{9}
```

**Deterministic lateral perturbations.** In the width $2n$ cylinder flip any $k$ fixed exterior side spins. For each $n$, these changes have finite support, and the resulting law is a bounded tilt of $D_n$ with density at most $q^{-2k}$. Exchange with an independent unmodified $D_n$ and stop at the inner side, using the horizontal distance $n-a$. The vertical ends disappear for fixed $n,k$ by (5) and the density bound. Adding (6) bounds TV from $D$ on $U\subset B_a$ by

```math
 2|U|\big(2^{2bk} z^{n-a+2}+z^{n-a+3}\big).
```

Thus even adversarial changes with $`\limsup k/n<t/b`$ select only $D$ in this geometry. No analogous assertion for arbitrary modifications of the caps is required.

## 7. From shell couplings to observable magnetizations

There is a coupling of the two states with common upper and lower bounds having the plus and minus laws. For example take finite cubes, draw exterior data from each state, and use the same random sites and uniforms for conditional single-spin sampling in both interiors and in the two constant-boundary boxes. The conditional probabilities increase in the neighbors. Start between ordered extremes, let the finite chains equilibrate, and take a subsequential joint limit. Each desired marginal is preserved in the limit by DLR and ferromagnetic order. In this coupling, for a site on the plus side a disagreement forces one sample to differ from the common upper spin. On the minus side use the common lower spin. Consequently

```math
 \Pr(\sigma_x^\nu\ne\sigma_x^D)\le (d_\nu(x)+d_D(x))/2.
```

Each layer on the lateral part of $S_R$ contains $8R$ exterior sites, while the two caps have $8R^2$ together. By (7),

```math
 \sum_{S_R}d_D\le 64R\,z/(1-z)+32R^2 z^{R+1}.
```

Using (9) gives

```math
 \liminf_R\frac{1}{2R}\sum_{S_R} d_\nu\ge t/b-32z/(1-z).
```

Subtracting the reference bound gives (2). Summing the preceding deficit estimate over the disjoint shells $`1\le R<N`$ inside $B_N$, using nonnegativity on omitted edges and corners, gives (1). In $B_N$ itself there are $4N^2$ sites per layer, so (7) yields $A_N(D)\le4z/(1-z)$. All numerical inequalities are weakest at $b=160$, as $t/b$ increases and $z$ decreases. The surface scale is attainable up to constants. A one-layer translate has at most one entire layer of deficits bounded by two plus the summable tails (7) relative to its own split. Hence its deficit sum relative to the original split is $O(N^2)$. The sign change proves it is distinct.

**Uniformity over all positions and axes.** For each $\xi\in\mathcal E$ let $D^\xi$ be its flat or constant state. In the preceding identification by folding, any horizontally translated sequence of centered cubes is also cofinal among the split-symmetric boxes. Its moments and the subsequent conditional law are the same. Thus a flat state is invariant under all shifts parallel to the plane. By (7), flat states whose planes escape to infinity with fixed sign at the origin converge locally to that sign's bulk state. Indeed, couple to the corresponding ordered bulk state and sum the one-site disagreement bounds on any fixed test set. The family $`\mathcal D=\{D^\xi:\xi\in\mathcal E\}`$ is therefore compact in the topology of local convergence. All its members obey (8) in the **original** boxes, with the same constants. For translated planes the path bound is uniform in the starting site. For constant states, take the escaping-plane limit in the two-sample path bound and use exactly the same exchange proof. In particular every member is pure.

If $\nu$ is pure and outside $\mathcal D$, then

```math
 \inf_{T\in\mathcal D}\|\nu_{B_a}-T_{B_a}\|_{\rm TV}\longrightarrow 1 .
```

Otherwise a sequence with $a\to\infty$ and TV bounded away from one would have a subsequential reference limit in $\mathcal D$ with the same TV shortfall on every fixed box, contradicting singularity. Equation (9) thus holds even with the infimum over the whole family. For any $`\epsilon>0`$, every shell of sufficiently large radius $R$ has expected mismatch at least $(t/b-\epsilon)R$ in **every** such coupling. For each $N$ take any $\xi$, couple to $D^\xi$ by the common heat bath, and sum over these shells for $`R<N`$. The sum of $d_{D^\xi}^\xi$ in the whole cube is at most $32N^2 z/(1-z)$ by (7), since at most two layers have any given depth. It is zero in the constant case. Thus

```math
 \liminf_N\min_{\xi\in\mathcal E} A_N^\xi(\nu)
 \ge t/(8b)-4z/(1-z)
```

after sending $\epsilon$ to zero. In the other direction a member of the family has the stated small deficit using its own sign pattern. Excluding translation-invariant candidates removes the two constant states. Importantly the uniform bound is for the volume sum. A moving split close to a cap would affect the fixed-shell correction in (2).

## 8. A controlled finite approximation of a local observable

Take $p=D(\sigma_{(1/2,1/2,1/2)}=+1)$. Here $q=2^{-512}$, so $t=380$. The input is chosen to make the explicit horizontal error smaller than the weight $q^4$ of the single spin defect. This is a low-temperature demonstration, far from any attempt to estimate the critical coupling.

**A priori rule.** Use $n=a=1$ in (6). The horizontal error is at most $2z^3=2^{-2279}$. Put constant minus spins on **both** end caps at half-height $H$ to get $l_H$, and constant plus on both to get $u_H$, keeping the sides flat. Conditioning the infinite cylinder on the two adjacent slices and using ferromagnetic order traps its one-site probability in $`[l_H,u_H]`$. Before evaluating either sum, prescribe

```math
 \widehat p=(l_H+u_H)/2,\qquad
 |p-\widehat p|\le (u_H-l_H)/2+2^{-2279}.                    \tag{10}
```

The relative scale used here is $q^4$. Require $`u_3-l_3\le2^{-220}q^4`$, and print the two smaller heights as checks. Failure means the requested accuracy is uncertified. All sums are exact, so the numerical rounding allowance is zero. Both dimensions can be enlarged. For fixed width the cap difference tends to zero by the positive transfer matrices, and the horizontal term goes to zero with the width.

**A numerical cap error before transfer.** For $H\ge2$ compare two independent boxes, one for each cap choice. By the exchange argument in §5, the probability difference is at most the probability of a disagreement path from the test site to an end cap. The sides agree. Such a path visits all $H$ layers of at least one half of the box.

For each configuration measure its excess number of unequal bonds over the flat interior with that configuration's own caps. In one layer let $X$ be the set of spins differing from the flat pattern. Its planar excess is the square-lattice perimeter $P(X)$, including the fixed side bonds. Between successive layers in the same half, the excess is nonnegative. Across the split, the reduction in unequal bonds is at most the sum of the two adjacent defect counts. At each end cap the reduction is at most the adjacent defect count. Thus one can charge $P(X)-|X|$ to each layer adjacent to the split or a cap, and $P(X)$ to each other layer. These charges are lower bounds after summation. The split and cap layers are distinct when $H\ge2$.

Every charge is nonnegative. The 15 nonempty subsets of the two-by-two square have minimum perimeter four and minimum $P(X)-|X|$ three. Each visited layer has a nonempty defect set in at least one of the two copies. The total pair excess is therefore at least $2\cdot3+4(H-2)=4H-2$. Each partition function includes its flat-interior weight. Bounding the number of pairs by $2^{16H}$ gives

```math
 0\le u_H-l_H\le 2^{16H}q^{4H-2}.
```

At $H=2,3$ the resulting bounds in units of $q^4$ are $2^{-992}$ and $2^{-3024}$. Equation (10) therefore guarantees an absolute midpoint error below $2^{-2278}$ at $H=3$, without using the values of either finite sum.

**Evaluation.** Enumerate all 16 spin vectors on a two-by-two slice, with 1 for plus. For vector $s$, let $c(s)$ count disagreements along its four internal edges. Each spin has two lateral neighbors fixed at the side sign $v$. Write $d$ for Hamming distance, also using $v$ for a constant slice. Starting with unit mass at the cap vector, propagate from that end to the center by

```math
 F_{\rm new}(s)=q^{c(s)+2d(s,v)}\sum_r F_{\rm old}(r)q^{d(s,r)}.
```

Use opposite side signs in the two half-cylinders, then join the last two slices with $q^{d(s,r)}$. Sum with the specified upper bit set and divide by the unrestricted sum. Integer shifts remove a state-independent power of two per layer. The verifier independently counts all 36 internal and exterior bonds of the $2^3$ box for both cap signs. The same box with the flat exterior and two adjacent flipped spins along one horizontal row has excess six. The false claim of a minimum of seven fails by exhaustive enumeration.

The computed upper bounds for $`(u_H-l_H)/q^4`$ are $2^{2047}, 2^{-1023}, 2^{-3071}$ at $H=1,2,3$. Both heights covered by the path estimate satisfy it. Comparing both exact endpoints enlarged by (10)'s horizontal term to the two rational thresholds also gives

```math
 \left|2^{2048}p-1\right|<2^{-220}.
```

This last interval is an example of the truncation control. The classification criterion uses (5) directly and does not depend on this example.

## 9. Scope, verification and sources

The collection entry was open on the date of the check. No earlier Physics Commons solution for this identifier was found. The contribution proposed here is the quantitative separation (8)–(9) and (1)–(2), with a conservative explicit temperature range. Classical rigidity alone concerns the chosen boundary. The test above applies to the mean profile of a competing pure DLR state with no prescribed boundary. It does not show that an arbitrary such state must approach a flat template. We make no priority claim on the basis of a negative search.

The Python program checks the incidence counts, rational majorants, infinite series evaluations, arithmetic of the gap, and the finite Ising example. For a polynomial $P$ of degree $d$ it evaluates $`\sum_{r\ge0} P(r)2^{-r}=2\sum_{j=0}^d\Delta^jP(0)`$ using the binomial basis. Here $\sum_{r\ge0}\binom rj x^r=x^j/(1-x)^{j+1}$. Wall geometry, the exchange argument and the infinite-volume limits require expert review.

1. Reza Gheissari and Eyal Lubetzky, [Approximate domain Markov property for rigid Ising interfaces](https://arxiv.org/abs/2010.10486), §§2–3. Standard walls, projection hulls, reconstruction and the deletion method. Their inverse temperature in the unequal-bond convention corresponds to $2\beta$ here.
2. Jianping Jiang and Sike Lang, [No roughening transition for the Ising model on ℤ^d with d ≥ 4](https://arxiv.org/abs/2611.27805), §3. The finite reflected-spin calculation and active-set inequality are dimension independent. No higher-dimensional conclusion is used here.
3. Loren Coquille, [Examples of DLR states which are not weak limits of finite volume Gibbs measures with deterministic boundary conditions](https://arxiv.org/abs/1411.3265), §1.1.2. Background on the classification question and classical extremality.
4. Benoît Laslier and Eyal Lubetzky, [GFF for 3D Ising interfaces in three moves of Tetris](https://arxiv.org/abs/2611.16943), abstract. Their tilted torus result concerns a different boundary geometry and is not an input.
5. Christof Külske, [The Ising model: highlights and perspectives](https://doi.org/10.1007/s11040-025-09515-1). Background on the Gibbs simplex.
