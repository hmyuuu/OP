# How much correlation information can strict jamming leave undetermined?

**PC-12945 · Partial Result**

## 1. Question and result

Set the sphere diameter to one. The MRJ question on the [Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012945/) involves both a mechanical constraint and selection for low order. We isolate exactly what can go wrong if one uses strict jamming and the observed asymptotic contact count alone. We work with correlation **measures** so that all shells, including any singular shells away from contact, are counted.

For a periodic set $X$ of centers, a half-open period cell $F$, and an ordered tuple test $f$ on relative displacements, put

$$
 A_k(f)=\frac1{|F|}\sum_{x_1\in X\cap F}
 \sum_{x_2,\ldots,x_k\in X}^{\ne}
 f(x_2-x_1,\ldots,x_k-x_1).
$$

All $k$ points must be distinct. Tests are bounded, Borel and compactly supported in relative coordinates. Here $|F|$ is volume, $A_1=\rho$, $A_k/\rho$ counts per typical center and $g_k=A_k/\rho^k$ is the reduced, density-normalized correlation measure with respect to displacement coordinates. In the absolutely continuous case its Lebesgue density gives the usual function. A uniform translation modulo the period lattice gives the stationary interpretation of these formulas. A further independent common orthogonal transformation with Haar law gives the isotropic interpretation, equivalently testing with rotation and reflection averages. We use the standard existence and invariance of uniform measure on compact groups. Counts for distance tests need no randomization.

We say a packing is **consistently strictly jammed** if for every full-rank period lattice the periodic packing is locally isolated up to Euclidean motions among packings allowing a deformed period lattice of no larger cell volume. We prove this directly, including the passage from infinitesimal to actual rigidity.

**Theorem.** Fix any integer $n\ge3$. For $d=2^m$, $d\ge 12n$, there are two explicit consistently strictly jammed periodic unit sphere packings $X_-,X_+$ with the following properties as $m\to\infty$.

1. They have the same density $\rho\to 2n+1$, no rattlers, and mean contact number $z=2d+o(1)$ with **additive** error tending to zero. Neither has a distance in $(1,\sqrt{3/2})$.
2. Their full vector measures $A_k$ agree **exactly**, at every separation in each dimension, for $1\le k<n$. This persists under isotropization. In each individual packing the contact fabric tensor is exactly $I/d$, minimizing its scalar anisotropy.
3. Let $W_n$ test for an ordered cycle of points, including the last-to-first edge. Require squared distance $3/2$ between cyclic neighbors and $3$ between all other pairs. With $L=d^{6n+6}$,

$$
 \frac{A_n^+(W_n)-A_n^-(W_n)}{\rho}
 =\frac{4n\, [2(L-2)]^{3n}(L-1)^{d-3n}}{\rho L^d}
 \longrightarrow \frac{4n\,2^{3n}}{2n+1}.                         \tag{1}
$$

The same count holds upon replacing each equality by a continuous bump of height one at the target and support within $1/8$ in squared distance, and multiplying the bumps. For $n=3$ this is an excess of $6144/7$ ordered equilateral triangles per center in the limit. The difference for $g_n$ itself tends to $4n\,2^{3n}/(2n+1)^n$.

There is also a version with independent random choices in different cells, specified in Section 7.

In particular, any rule using even all the vector orders below $n$ to predict this per-center observable incurs absolute error at least half the finite-dimensional difference in (1) on one of these packings in each dimension. This is a statement about recovery by *any* functional, including nonlinear ones. It does not assume a product closure.

The mechanism is a set of interleaved copies of a cubic grid. Thin layers of extra sites rigidify them. In the interiors, a choice of binary parity controls whether a short cycle of neighboring copies closes. Every proper subset of the bits has exactly the same law for the two parities.

## 2. Geometry of the sparse constraints

Index the $d$ Euclidean coordinates by labels in $V=\mathbb F_2^m$. Sums of labels below are in this binary vector space. A support $C\subset V$ denotes the translate

$$
 \Lambda_C=\mathbb Z^d+\tfrac12{\bf1}_C.
$$

Use the empty support and all supports of sizes four and six with label sum zero. Denote the latter two families by $\mathcal C_4,\mathcal C_6$. The symmetric difference of distinct supports is even, has sum zero and cannot have size two, since two distinct labels have nonzero sum. Thus distinct translates are at least unit distance apart. Within one translate the same separation holds. Squared distances lie in $\tfrac{1}{2}\mathbb Z$ because each differing coordinate contributes $1/4$ modulo one. For distinct translates a contact requires exactly four differing coordinates with changes $\pm1/2$ and all others unchanged. Squared distance $3/2$ requires exactly six such changes, since two differences are impossible. This proves the gap and allows each equality in $W_n$ to be replaced by a continuous bump with value one there and zero at deviations of at least $1/8$.

Hereafter the construction works for any integer $L\ge 6$. Include all of $\Lambda_\varnothing$ (the grid). In each other translate include the point $x$ whenever **some** coordinate $i$ satisfies

$$
 \operatorname{dist}(x_i,L\mathbb Z)\le b(C,i),
 \qquad b(C,i)=\tfrac12(6-|C\setminus\{i\}|).                       \tag{2}
$$

Call the grid and these sites the fixed set. For size four the radii are $3/2$ on the support and $1$ off it. For size six they are $1/2$ and $0$. Thus for each allowed value of the normal coordinate this rule includes the entire plane of sites of that translate at that value.

In each cell $Lq+[0,L)^d$, $q\in\mathbb Z^d$, one can choose any subset of $\mathcal C_6$ and fill in **all** remaining sites of each chosen translate there. Call these additions the interior sites. Relative to the cell their coordinates range over

$$
 \{3/2,5/2,\ldots,L-3/2\}\quad (i\in C),\qquad
 \{1,2,\ldots,L-1\}\quad (i\notin C).
$$

Interior sites of different cells are at least two apart. We first prove rigidity for every periodic choice of fillings. In fact the proof needs only that the resulting point set has a full-rank period lattice commensurate with $L\mathbb Z^d$.

## 3. Strict jamming in every period

Every period vector belongs to $\tfrac{1}{2}\mathbb Z^d$, by taking the difference of two centers. Every full-rank lattice of such periods contains $M\mathbb Z^d$ for some positive integer $M$ divisible by $L$ (clear denominators in the inverse basis). Any deformation respecting the original periods respects this sublattice with the same volume ratio. It suffices to work in the cubic supercell of side $M$.

An infinitesimal deformation has velocity $E x+u(x)$ with $u$ periodic modulo $M$ and $E$ symmetric after removing a rotation. Necessary linear inequalities are

$$
 \operatorname{tr} E\le0,\qquad
 (y-x)\cdot(E(y-x)+u(y)-u(x))\ge0
 \quad\text{on every contact }xy.                               \tag{3}
$$

On a grid line along axis $i$, summing the $M$ successive inequalities gives $M E_{ii}\ge0$. The trace condition forces all diagonals to vanish. Every inequality on the line is then an equality, so $u_i$ on the grid is independent of coordinate $i$.

### 3.1. Elimination of all grid slides and shears

Let $T\in\mathcal C_4$. For a fixed center $y\in\Lambda_T$ satisfying (2), the 16 grid corners $p=y+s/2$ are in contact, where $s_a=\pm1$ independently for $a\in T$ and $s_a=0$ elsewhere. Twice (3) reads

$$
 \tfrac12 s^\top E s+\sum_{a\in T}s_a(u_a(p)-u_a(y))\ge0.          \tag{4}
$$

The sum over signs vanishes. The diagonal of $E$ is zero, and flipping $s_a$ leaves $u_a(p)$ unchanged. Thus every expression in (4) equals zero.

Fix $i$ and decompose the grid function $u_i$ in the other $d-1$ coordinates. For each coordinate $a\ne i$ let $P_a$ average over its $M$ values. These projections commute. Expand $\prod_{a\ne i}(P_a+(I-P_a))$ to obtain components indexed by $R\subset V\setminus\{i\}$, with mean zero in each coordinate of $R$ and constant in each remaining coordinate. Write $P_R^*$ for the corresponding product projection.

For $R\ne\varnothing$, choose $j\in R$ and a $T$ containing $i,j$. Such a $T$ exists by adjoining a third distinct label $k$ and $i+j+k$. Use (4) on the entire layer $y_i=1/2$, writing the other coordinates as $y_a=t_a+{\bf1}_{a\in T}/2$ with integer tangential indices $t$. Project the equations as functions of $t$ by $P_R^*$, and take their uniform sign average weighted by

$$
 s_i\prod_{a\in J}s_a,\qquad J=T\cap R.
$$

The affine term disappears by projection. The $u(y)$ terms are linear in signs and the weight has degree at least two. Grid terms with $a\in J$ disappear by their independence of coordinate $a$. Those with $a\in T\setminus(J\cup\{i\})$ disappear by averaging $s_a$. In the remaining $i$ term the corner coordinate for $a\in J$ is $t_a+(1+s_a)/2$. Consequently

$$
  \left(\prod_{a\in J}\frac{S_a-I}{2}\right)P_R^*u_i=0,            \tag{5}
$$

where $S_a$ shifts the argument by one. Each difference is injective on this component, since an invariant function with zero mean along that axis vanishes. Differences preserve the component. This kills every nonconstant component of $u_i$ without any restriction on the supercell size.

Subtract the common grid translation. The coefficient of $s_i s_j$ in (4) now gives $E_{ij}=0$ for distinct $i,j\in T$. Every pair belongs to such a support, so $E=0$ and the grid is fixed.

### 3.2. Pinning every other center

For a plane included by (2) with normal $i$, all the components $u_j$, $j\ne i$, are constant along their respective $j$ lines in the plane. Indeed all unit axial contacts are present there, so (3) and periodicity give equality on the entire line. This holds before any of these planes has been proved fixed.

First pin the **normal component** at every point on each included plane. For fixed $i$ induct on $t=|C\setminus\{i\}|$, with the grid known. Choose distinct $a,b\in C\setminus\{i\}$ and form

$$
 Q=\{i,a,b,i+a+b\},\qquad C'=C\mathbin{\triangle}Q .
$$

The four labels are distinct. At least two of the three labels other than $i$ are removed from $C$ and at most one added. Thus $t'=|C'\setminus\{i\}|<t$. The new support is even of sum zero, of size at most six, hence allowed. If nonempty, its radius for $i$ is at least $b(C,i)+1/2$. Every site $y=x+s/2$ obtained with arbitrary signs on $Q$ therefore lies in a plane of $C'$ included for $i$, or on the grid.

The $i$ component at each such neighbor is zero by induction. Fix $s_i$ and average $s\cdot(u(y)-u(x))\ge0$ over the other signs. For $j\in Q\setminus\{i\}$ the two values of $y$ obtained by flipping $s_j$ are unit neighbors along a $j$ line of that same plane. Their $u_j$ values agree, so the average reduces to $-s_i u_i(x)\ge0$. Both signs are available. This proves the induction.

At any point in a plane included for $i$, each tangential $j$ line intersects an included plane for $j$ of the same translate. Indeed integer coordinates can take value zero and half-integer coordinates can take $1/2$ when $j\in C$. The already pinned normal component there fixes $u_j$ along the line. Thus the fixed set is motionless.

Finally each filled interior site lies on each of its axial lines between two fixed sites, with the whole intervening unit-spaced segment present. For size six the endpoints along that axis can be taken at $0,L$ for integer coordinates and $1/2,L-1/2$ for half-integers, relative to the cell. The corresponding velocity component is nondecreasing along the segment and zero at both ends. All velocities vanish.

### 3.3. From (3) to isolation

If isolation failed, take distinct feasible configurations converging to the given one with labels and nearby lifts chosen continuously in a neighborhood of the reference data. Remove rotations of the lattice deformation by polar decomposition, leaving symmetric positive definite maps $I+H$, and translate so the grid origin stays fixed. Polar decomposition here follows by diagonalizing the positive matrix $B^\top B$ of the lattice map $B$ and taking its positive square root. Write the displaced sites as $(I+H)x+w(x)$ with $w$ periodic. Divide $(H,w)$ by its nonzero Euclidean norm in this finite-dimensional cell and pass to a convergent subsequence on the unit sphere. Expanding the determinant and the squared contact lengths gives (3) in the limit, since all remainders are quadratic or smaller in order of magnitude. The unit limit contradicts Sections 3.1–3.2. This proves consistent strict jamming. In particular no center or finite cluster can move with all others fixed, as a sufficiently large periodic cell would allow the same small motion.

## 4. Density and contacts

Write $N_s=|\mathcal C_s|$. Each triple completes uniquely to a four-set, giving $N_4=\binom d3/4$. A five-set completes to a six-set unless it contains a zero-sum four-set. There cannot be two such four-sets in it because their symmetric difference would have size two. Hence

$$
 N_6=\big(\tbinom d5-N_4(d-4)\big)/6.
$$

The fractions of sites of a translate left out of the fixed set are

$$
 f_4=\frac{(L-4)^4(L-3)^{d-4}}{L^d},\qquad
 f_6=\frac{(L-2)^6(L-1)^{d-6}}{L^d}.
$$

These follow by excluding the allowed boundary values in each coordinate in (2). For $2n$ fillings in each cell, the non-grid part of the fixed set has density $\delta$, and the total density is

$$
 \delta=N_4(1-f_4)+N_6(1-f_6)\le 4d(N_4+N_6)/L,\qquad
 \rho=1+\delta+2n f_6.                                             \tag{6}
$$

In particular $\delta=O(d^6/L)$.

Suppose the selected supports within each cell have mutual symmetric differences of size at least six, as will hold below. Every interior site and grid site has all $2d$ axial contacts, counting any neighbors on the boundary. Between those sites no nonaxial contact is possible, since interiors in different cells are at distance at least two. Every other contact involves a non-grid fixed site. A bound on any degree is $K=2d+16N_4$, by counting possible differences. Consequently

$$
 2d(1-\delta/\rho)\le z\le 2d+2K\delta/\rho .
$$

In fact $z\ge2d$ for periodic choices. In a large cubic supercell with $P$ centers the dimension of the displacement and symmetric strain variables after fixing the origin is $dP-d+d(d+1)/2$. If the number $Pz/2$ of contact constraints were smaller, their homogeneous equalities would have a nonzero solution and one sign of it would have nonpositive trace. This contradicts Section 3. These estimates imply $0\le z-2d=O(d^9/L)$ for the chosen $L$. Even the fraction of centers whose contact set differs from exactly the $2d$ axial neighbors is at most $(1+K)\delta/\rho$. The conclusion concerns the mean count and local contacts. The sparse planes have redundant constraints, so there is no claim of exact finite-size isostaticity.

## 5. A parity choice invisible to every order below $n$

Take $2n$ disjoint triples $B_{j,a}$ of labels, indexed by $j\in\mathbb Z/n$ and $a\in\mathbb F_2$, each triple having label sum zero. To see existence, start with all nonzero labels. Before each choice there are at least $d-1-3(2n-1)>d/2$ labels left. For a remaining label $x$, the remaining set intersects its translate by $x$. This gives $y,y+x$ in the set and a triple $\{x,y,y+x\}$ of distinct elements. Use the first available choices in binary order for definiteness.

Use cell indices $q\in\mathbb Z^d$. In cell $q$ take $t=t(q)\in V$ from the first $m$ coordinate parities of $q$ in binary label order. Let $h(q)$ be the vector of the next $n-1$ coordinate parities. There is space since $m+n-1\le d$. Write $p=0$ for $X_+$ and $p=1$ for $X_-$. Set

$$
 (b_0,\ldots,b_{n-2})=h(q),\qquad
 b_{n-1}=p+\sum_{j=0}^{n-2} b_j \quad\text{in }\mathbb F_2.
$$

Form a graph on the $2n$ vertices $(j,a)$ by linking

$$
          (j,a)\ \longleftrightarrow\ (j+1,a+b_j)
          \qquad(j\in\mathbb Z/n,\ a\in\mathbb F_2).                \tag{7}
$$

The first index is cyclic. Fill in the translate whose support is the union of the two endpoint triples with $t$ added to **each label**. These $2n$ supports have sum zero since six is even. Two distinct edges give symmetric difference of size six for incident edges and twelve for disjoint edges. One circuit of the base cycle changes the second index by $p$, so the graph is two $n$-cycles for $X_+$ and one $2n$-cycle for $X_-$. Both packings are $2L\mathbb Z^d$ periodic. Section 4 applies.

To compute $A_k$ average the count anchored in cell $q$ over the $2^d$ parities of $q$, dividing by $L^d$. Enumerate candidate tuples by coordinates relative to $Lq$ in the union of all allowed translates. Membership in the fixed set is independent of $q$. Condition on $t(q)$, so every $t(q+r)$ for an offset cell $r$ is known. In each such cell, membership of a candidate interior site is either impossible or requires a single bit $b_j(q+r)$ to take one specified value. Indeed undoing the label shift uniquely identifies the two disjoint triples if possible, and their pair of consecutive layer indices uniquely specifies $j$ because $n\ge3$.

For each $j$, the difference $b_j(q+r)-b_j(q)$ is a known function of $r$ independent of $p$. Every tuple thus imposes at most $k$ bit tests on the base word $b(q)$. Conditional on $t(q)$ this word is uniform on the parity class $p$. Any prescription on $\ell<n$ distinct positions has exactly $2^{n-1-\ell}$ completions, independent of $p$. Contradictory tests contribute zero to both. Hence every candidate tuple with fewer than $n$ required bits contributes equally. The candidate sum in an anchor cell is finite for bounded support, proving the claimed equality of measures, including multi-cell configurations with arbitrarily large separations. The same argument at order $n$ shows that the measures agree on every tuple containing any contacting pair. Indeed two interior sites in contact must be axial neighbors in the same translate and cell, hence require the same bit.

### Contact fabric

Let $H$ be the average of $v v^\top$ over directed unit contacts per period, with $v$ the unit displacement. This is the usual second moment of contact directions, as used for example in [A jamming plane of sphere packings](https://arxiv.org/abs/2003.10814). Its trace is one. To see the symmetry of this average, count fixed-to-fixed contacts separately. Their distribution is invariant under independent coordinate reflections and under the coordinate permutations from label translations $i\mapsto i+w$ for $w\in V$. These preserve even zero-sum supports and rule (2).

Every remaining undirected contact can be assigned to the unique cell of its interior endpoint(s), since different interiors cannot meet across cells. Count both orientations. Reflecting a coordinate about the cell midpoint preserves its interior sites and the entire fixed set, killing off-diagonal entries in that cell's contribution. Permuting coordinates by $i\mapsto i+w$ in cell-relative coordinates changes the local filling parameter from $t$ to $t+w$ and preserves the fixed environment. For each given word $b$, the shift $t$ is uniform over all labels in the period average. This group acts transitively, so the diagonal entries are equal. Therefore $H=I/d$ for both individual packings. They attain the global minimum zero of $\|H-I/d\|_F$ among jammed packings for which the tensor is defined. This measures anisotropy only. It is insensitive even to cubic order.

## 6. An observable that sees order $n$

Apply Section 5 to $W_n$. All terms requiring fewer than $n$ distinct bit positions cancel, including every term using any site of the fixed set. All remaining points are interior to the same cell because the diameter of the test configuration is less than two. They must use distinct edges in (7).

Consecutive points must use incident edges, as disjoint edges already force squared distance at least three. The graph on edges formed by joining incident pairs is again one $2n$-cycle or two $n$-cycles, respectively. A cyclic sequence of $n$ distinct adjacent edge labels must exhaust an $n$-cycle. Such a sequence uses every bit position once. Thus there are no such sequences for $X_-$ and $2\cdot n\cdot 2=4n$ for $X_+$.

For one such ordered sequence in a cell, $3n$ coordinates lie in the triples of the cycle vertices. Each occurs in exactly two consecutive edge supports, so its parity changes twice around the cycle. At every step of squared length $3/2$ the six changing coordinates have absolute increments $1/2$ and every other increment is zero. Hence in one of these $3n$ coordinates the two half-integer values are equal, with $L-2$ choices, and the other $n-2$ integer values are equal, with exactly two choices adjacent to that half-integer. Every remaining coordinate is constant with $L-1$ choices. For nonconsecutive points the supports are disjoint and exactly twelve coordinates differ by $1/2$, automatically giving squared distance three. This enumeration includes $n=3$, when there is no nonconsecutive pair. The product count per cell gives (1) exactly. The limit follows from $1-(1-a/L)^d\le da/L$ for $0\le a\le L$ and (6).

### Bounded counts and typical centers

For every fixed $n$, both sides have bounded per-center counts as $d$ grows. In fact the terms using a non-grid fixed site contribute at most

$$
 n\delta(64N_6)^{n-1}/\rho=O_n(d^{5n+1}/L)=o(1).
$$

Start at such a site in any of $n$ roles and expose the other points in cyclic order. A step of squared length $3/2$ has at most $64 N_6$ possibilities. Anchoring at a different tuple member is legitimate by translating the whole tuple by a period to put that member in the period cell. In a remaining tuple each step has at most $64(2n+1)$ possibilities, because all interiors are in one cell, with at most $2n$ selected translates besides the grid. If the anchor is a grid point, at most one cell can contribute interiors within step range of the anchor. Indeed their coordinates must be at least one from the cell faces, and a grid point at squared distance $3/2$ from an interior site differs in each coordinate by at most $1/2$.

There is a sharper contrast for a uniformly chosen center in a period cell. Put $R=d$ and consider centers farther than $R+3$ from **all** faces of their own cell. For each of the grid and the $2n$ selected translates, at most $2d(R+4)L^{d-1}$ sites per cell are excluded by this test, by a union bound. The exceptional fraction of all centers is thus at most

$$
 \frac{\delta+2(2n+1)d(R+4)/L}{\rho}=o(1).
$$

Around every such good center, the embedded contact graph out to graph distance $R$ is just the corresponding rooted portion of the cubic grid. Indeed a contact path of $R$ steps stays more than three from every face, so all contacts on it are axial within one translate. This couples the two laws of rooted contact neighborhoods with probability of disagreement tending to zero, even at this growing graph radius.

### The size of the triplet effect

For $n=3$, the separate limits of $A_3(W_3)/\rho$ are $18432/7$ and $24576/7$. To check this, discard triangles with any non-grid fixed site. There are at most $64 N_6$ possible neighbors at this squared distance by the six-coordinate rule, so discarded triangles per volume number at most $3\delta(64N_6)^2=o(1)$. There is no grid-only triangle at this distance. All remaining triangles use interiors of a single cell.

The graph of possible squared-distance-$3/2$ pairs on translate types consists of a universal grid vertex joined to the graph on edges above. There are six unordered triangles through the grid and respectively zero or two others. For a triangle through the grid the two incident edge supports have union of size nine. Each of the nine varying coordinates has one common half-integer value and one common integer value, with a difference of $1/2$. The half-integer must be interior and both adjacent integer choices are then interior too, even when only the grid takes an integer value. The remaining coordinates are constant with $L-1$ choices. Thus each unordered triangle gives exactly $6[2(L-2)]^9(L-1)^{d-9}$ ordered realizations per cell, whether it uses the grid or not. This gives the stated limits after dividing by $\rho L^d$. In particular the observable has a finite, nonzero scale in both families.

The difference is visible at a typical center. Let $T$ count ordered pairs completing $W_3$ at that center. At a good grid center, six incident unordered triangles in the graph of translates give $T=6\cdot2\cdot2^9=6144$ in both examples. At a good interior center, two such triangles through the grid give $T=2048$ in $X_-$. The extra triangle of translates gives $T=3072$ in $X_+$. Here the factor $2^9$ comes from choosing signs in the nine varying coordinates with the anchor fixed, and the factor two orders the other points. The good grid and interior fractions tend to $1/7$ and $6/7$, respectively. Thus the probability of $T=3072$ tends to zero in $X_-$ and to $6/7$ in $X_+$. This nonlinear statistic of a rooted neighborhood supplements the linear correlation test (1).

## 7. Independent cells and the scope of randomness

For fixed $d,L,n,p$, one can instead choose the parameters $(t,b)$ independently in each cell with the same uniform laws as in Section 5. First do this on a torus of $R^d$ cells, repeating it periodically, and take a uniform translation in its period. Every realization is consistently strictly jammed. Now equality below order $n$ holds for the ensemble expectation, by conditioning on all shifts $t$ and using the bit argument separately in each distinct torus cell. Repeated copies of a cell use the same word. The gap (1) for ensemble expectations is unchanged. For $R\to\infty$ the local laws stabilize for each bounded window, since distinct cells in that window eventually have distinct residues. This gives the infinite independently filled packing, made stationary by a uniform phase in $[0,L)^d$. The same expected correlation identities follow. Haar averaging is optional.

In this infinite version, any motion supported on a finite set of particles is excluded. Copy a box containing the moving set and a buffer of width greater than two into a sufficiently large periodic realization and repeat the purported small motion there, contradicting Section 3. This argument concerns finite motions of finite support, and makes no assertion about arbitrary collective motions at infinity. The deterministic families in the theorem have the full periodic strict-jamming property without taking this limit.

These laws have random local choices, but a common half-integer grid remains detectable. In particular every coordinate displacement is half-integral before rotating. The squared-distance gap of the theorem persists even after rotating. The entropy supplied by the random cell parameters is at most $(m+n-1)/L^d$ bits per unit volume, tending to zero.

## 8. Consequences and open gap

* **Pair structure.** On the fixed open interval $(1,\sqrt{3/2})$ the radial pair distribution has a representative identically zero. Even positive smoothing at fixed width need not yield flat pair statistics for this class. In the convention of [the periodic decorrelation study, Eq. (51)](https://arxiv.org/pdf/1108.3792#page=24), the radial shell at radius $r$ with mean multiplicity $Z$ has coefficient $Z/(\rho d v_d r^{d-1})$, where $v_d$ is unit ball volume. This is just division by radial area and density. The grid alone contributes $2d(d-1)$ neighbors at $\sqrt 2$ per grid center, so at that shell $Z\ge 2d(d-1)/\rho$. Its coefficient tends to infinity, since $v_d=\pi^{d/2}/(d/2)!$ for even $d$ and the factorial dominates every fixed exponential. The volume formula follows by evaluating the Gaussian integral in Cartesian and radial coordinates. Thus even after deleting the contact shell, convolution in the radius with any fixed bounded nonnegative continuous compactly supported kernel positive at zero diverges at $\sqrt 2$. The same lower bound applies to a fixed Gaussian. This is a consequence of the exceptionally low packing fraction on the scale of the exclusion volume.
* **Independent higher information.** The two packings agree exactly on *all* lower-order correlation data, including angular information about relative displacements. The size of (1) is measured by a bounded test with fixed widths on distances, with no shrinking windows or rescaling of its height. A statement limited to pointwise values of smooth densities, or to tuples sampled from a different reference law, requires a separate argument. The result obstructs universal versions of decorrelation for periodic packings in these specified senses.
* **Selection.** Any scalar order functional depending only on the density and the pair measure ties the two examples at each $d$. One such physically meaningful scalar, contact fabric anisotropy, is exactly minimized. Selecting solely by it would allow both failures. Even a strictly jammed packing with perfect second-moment isotropy can have almost all its contact directions on the coordinate axes. A criterion designed to penalize crystalline order may rank these examples very poorly. There is no proof they minimize such a criterion.

The [original decorrelation discussion, Sections 4 and 4.3](https://arxiv.org/pdf/math/0508381#page=15) considers disordered packings and distinguishes the contact shell from other correlations. The [simulations underlying the card](https://arxiv.org/abs/cond-mat/0608362) and [later strict-jamming work](https://arxiv.org/abs/2311.06970) motivate the mechanical assumptions. The motivation for testing a stronger periodic extension comes from [the discussion of smoothed periodic correlations](https://arxiv.org/pdf/1108.3792#page=25). Ambiguity of pair statistics is well established for [general point configurations](https://arxiv.org/abs/0908.1366) and [homometric sets](https://arxiv.org/abs/0808.0094). The additional result here is an explicit arbitrary-order separation in consistently strictly jammed packings with vanishing additive contact excess and exact fabric isotropy. For periodic terminology see [Ball Packings with Periodic Constraints](https://arxiv.org/abs/1301.0664). These references provide context. No external rigidity, counting, decorrelation or jamming conjecture is assumed. Apart from elementary finite-dimensional analysis, linear algebra and counting, the optional probabilistic descriptions use uniform compact-group measures and the existence of a countable product of finite probability spaces.

**Remaining gap for PC-12945.** The examples have volume fraction $\rho v_d/2^d$ with $\rho v_d\to0$. They cannot even be saturated for large $d$, since covering space by unit exclusion balls would require $\rho v_d\ge1$. They have persistent translational order, possess redundant contacts, and have singular pair data. Strict jamming, the mean contact asymptotic and isotropic fabric alone leave room for the displayed structure. For an MRJ selection that controls translational order, neither the beyond-contact limit nor the determination of higher correlations is established or refuted here. A resolution needs information about the minimizers for a specified disorder criterion, together with a precise mode of convergence.

## 9. What the computation certifies

The accompanying verifier checks finite instances of the support geometry, linear identities and counting arguments using integers and rational arithmetic. Its tests are independent of the magnitude of a physical simulation box. In particular it can evaluate the exact density and separation for large $L$ by counting coordinate choices. The arguments for every supercell, every fixed $n$ and the limit in dimension are analytic. The computation does not enumerate a high-dimensional packing or certify MRJ optimality.

