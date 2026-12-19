# Free branches of the planar quadratic assignment tree

**PC-90182 · Partial result.** Write $N=n+1$, let $D$ be the open unit disk, and let $L_{ij}$ count edges between the representatives of the fixed distinct interior marks in the question.

**Theorem.** Under the sampling in the question the following hold.

1. The oriented marked branches converge jointly, modulo increasing time change, to the same law as the square-grid **free** UST branches. Here one uses uniform distance minimized over increasing homeomorphisms of $[0,1]$, identifying curves at zero distance. In particular the probability that the marked tree comes within $\rho$ of the boundary has limsup tending to zero as $\rho\downarrow0$.
2. For each $`\epsilon>0`$,

```math
   \mathbb P\{n^{5/8-\epsilon}\le L_{ij}\le n^{5/8+\epsilon}
                       \text{ for all }i<j\}\longrightarrow1.
```

   Thus the power of the clock is forced. These conclusions also hold in probability for the conditional laws in the random network representation below.
3. To settle the full timed question for a fixed normalization, it suffices to establish convergence of the joint **duration arrays alone** for all finite lists of marks. Section 10 proves the equivalence.

This leaves open the constant-order normalization and convergence with the edge clock. Even a factor growing like $\log n$ would escape the second conclusion. The proof does not identify any subsequential occupation measure of the parametrized branches.

[Caracciolo, Sicuro and Sportiello](https://arxiv.org/abs/2608.22308v1), §§1, 3, 8, gave the tree and planarity results and proposed the UST law. I use the exact finite representation from [Zhang and Cui's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1945), whose [finite law](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/1eeee16ef36ce7853da8d77b5890d37014303e3b/assignment/law.md) and [interior estimates](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/1eeee16ef36ce7853da8d77b5890d37014303e3b/assignment/interior.md) give simplex masses, a global fourth-moment mesh bound and fixed interior Dirichlet convergence. Section 1 repeats the finite argument to fix conventions. The advances here are uniform bulk control almost to the interpoint scale, transfer of the free law including its normalization, and matching upper and lower powers for the discrete step count. The bulk estimate is local. I make no improvement claim for the proposal's global fourth moment.

**Proof outline.** Near a bulk point the walk and its dual have a Brownian limit after magnification down to any scale $N^{-1/2+\delta}$, $`\delta>0`$. This uses local transport regularity and the two convex lifts. We first work with wired disks, where Wilson's algorithm applies directly to walks killed on a circle. A normalized determinant identity then compares the interior tree with that under arbitrary boundary conditions. In the full disk the identity has the same limit for the grid and the assignment graph. This gives the free curve law. For the exponent, a path through a vertex forces two disjoint arms on each surrounding annulus. Primal and dual estimates give the required three-quarter power for this event. The reverse bound uses the dimension of wired subarcs and an iteration that rules out short crossings. Finally the projection of extra labels onto each path recovers the order and positions needed to compare clocks.

## 1. Finite representation

Fix the distinct sites $x_i$ in general position, let $V=\pi$, and use costs $`w_{ij}=-x_i\cdot y_j`$, equivalent for each deletion to the stated costs. Put $`h_i=d_i-d_0`$ for optimal costs $d_i$ with row $i$ deleted. Set

```math
U(y)=\max_i(x_i\cdot y-h_i),\qquad
C_i=\{y\in\overline D:U(y)=x_i\cdot y-h_i\}.
```

Duplicating column $j$ gives minimum cost $`\min_i(d_i+w_{ij})`$. Almost surely only interchanging the copies gives a tie, since different groupings of the rows impose a nontrivial linear equality on independent continuous samples. Thus exactly two cells tie at each sample. A cycle of the corresponding edges, including a double edge, would impose another such equality by adding height differences. These $N-1$ edges form a tree and all cells have positive area. Conversely strict two-way ties forming such a tree give every optimal assignment by assigning each column away from the deleted root. Each adjusted cost is then minimal and the sum of applied heights is fixed. Subtracting that sum from the sum of the adjusted minima recovers the prescribed normalized heights.

For an oriented edge $ij$ with $`d=x_j-x_i`$, parametrize the corresponding sample by $`(h_j-h_i)d/|d|^2+tJd`$, with $J$ quarter-turn. The Jacobian is one in absolute value by the reduced incidence determinant of a tree and the two-dimensional determinant on each edge. The admissible $t$ interval has length

```math
c_{ij}=\frac{\mathcal H^1(C_i\cap C_j)}{|x_i-x_j|}.
```

Summing column labels gives density $`n! V^{-n}\prod_{e\in T} c_e`$ in the free heights for tree $T$. Given heights, this is the weighted spanning-tree law. All networks below use undirected edge weights, and the walk moves proportionally to incident weight.

For $`m_i=|C_i|/V`$, the height derivative is minus the Laplacian with weights $c_{ij}/V$. Indeed each bisector moves at reciprocal site distance, and slicing the other fixed inequalities gives the off-diagonal derivatives. Section lengths are continuous by noncollinearity and strict convexity of the disk. The diagonal follows by translation invariance in height. Compare [Kitagawa, Mérigot and Thibert](https://arxiv.org/abs/1603.05579v2), (1.8). The positive-area height domain is open and convex by interpolation of strict witnesses. Adjacency is connected by generic segments through the disk. The reduced derivative is negative definite, hence the map is injective. Minimizing $`V^{-1}\int_D U+\sum_i m_i h_i`$ with $h_0=0$ realizes any positive prescribed masses adding to one, by differentiation. Coercivity follows from the lower bound $`\sum m_i(h_i-\min h)-1`$. The matrix-tree theorem now cancels the summed tree density against the absolute mass Jacobian. Consequently $m$ is uniform on the simplex independently of the sites. We may use $`m_i=E_i/\sum E_j`$ for independent mean-one exponentials independent of the sites.

The plan sending area in $C_i$ to $x_i$ is optimal for quadratic cost by pointwise minimization with site offsets. Its support, including cell boundaries, satisfies

```math
(x_i-x_j)\cdot(y-z)\ge0\qquad(y\in C_i,\ z\in C_j).
\tag{1}
```

The positive-weight graph is planar with straight site edges. It is a subgraph of the regular triangulation obtained by projecting lower faces of the lifted sites $`(x_i,h_i)`$, since a plane of slope $y$ supports exactly the maximizers. Fourfold ties anywhere, triple ties on the circle and bisector tangencies to the circle have probability zero by the height density. The dual in the bulk is drawn with the actual cell edges, of conductances $c_e^{-1}$. The two drawings need not cross correctly geometrically. We use combinatorial duality, with incident objects at vanishing distance as proved in Sections 2–3. More explicitly one can draw the primal by placing a point in each cell and joining it to interior points of its interfaces by disjoint spokes. This gives the disk adjacency embedding, whose complementary interior vertices of the cell diagram are dual vertices, with the outside wired. This follows also by adding the boundary arcs to the cell subdivision and contracting the boundary in its one-skeleton. In the bulk the cyclic orders agree with the triangulation by the normals to the cell sides. Edge complementation gives a dual weighted tree, since the products with reciprocal weights differ by a fixed factor. Only the bulk geometry of this dual will be used.

## 2. Uniform displacement in the bulk

Put $b_N=N^{-1/2}(\log N)^{3/2}$ for $N\ge3$. For any fixed compact subdisk, with probability tending to one,

```math
\sup\{|x_i-y|:y\in C_i,\ x_i\text{ or } y\text{ in the subdisk}\}
                  \le C b_N\log N .
\tag{2}
```

We detail the transport input because a fixed-domain invariance principle alone would give no exponent. Use the coupling $\Pi$ in the direction from $`\mu=V\sum m_i\delta_{x_i}`$ to Lebesgue measure on $D$. Write $W^2$ for minimum total squared displacement of equal finite masses.

**Data bounds.** For the whole disk and any prescribed polynomial-size list of disks $B\subset D$ of radii $r\ge b_N$, simultaneously with probability tending to one,

```math
\kappa_B=\mu(B)/|B|,\quad
|\kappa_B-1|\le C\sqrt{\log N/N}/r,\qquad
W^2(\mu|_B,\kappa_B\,dy|_B)\le C |B| b_N^2 .
\tag{3}
```

Here is a proof. Map a unit square onto each disk by scaling the following equal-area Lipschitz parametrization. On $[-1,1]^2$ in the sector $x\ge |y|$ use polar coordinates $(x,\pi y/(4x))$, extended by quarter turns and by continuity at zero. The Jacobian magnitude is $\pi/4$ and derivatives are bounded sectorwise. Subdivide each square dyadically until the physical scale $r2^{-j}$ is between $A\sqrt{\log N/N}$ and twice this number. For any resulting box image of probability $p$, the sum of its exponential marks has mean $Np$ and deviations at most $C\sqrt{Np\log N}$ simultaneously, including the total. Indeed one summand has moment generating function $1+p t/(1-t)$ at $`|t|<1`$, giving tail $`2\exp[-c\min(u^2/(Np),u)]`$ at deviation $u$ by exponential Markov bounds. There are polynomially many boxes. Choose $C$ then $A$ large so relative errors are small. The same estimates hold after normalization.

Redistribute each parent's constant density to the four child densities. In square coordinates first split vertically in the required left/right proportions and rescale each part affinely onto a half, then do the two horizontal splits. With relative errors $\eta$ the displacement is at most $C\eta$ times parent side, hence at most $C\sqrt{\log N/N}$ in physical distance per generation. Finish arbitrarily inside the last boxes. Total displacement is at most $Cb_N$, proving (3). This argument also works for unweighted counts. In particular for fixed $`\delta>0`$ every disk of radius $u=N^{-1/2+\delta}$ contains at most $CNu^2$ sites with high probability, by a grid cover and the binomial bound.

Here and throughout, constants in high probability estimates may depend on the chosen compact subdisk and fixed exponents. The global data bound implies $`R_*=\max_i\max_{C_i}|x_i-y|=o(1)`$. In fact for a maximizing pair, points within $`R_*/8`$ of the midpoint inside $D$ must move at least $`R_*/8`$ by (1), and that set has area at least $`cR_*^2`$. Hence $`R_*^4\le C W^2(\mu,dy|_D)`$. We will improve on this use of total energy away from the boundary.

**Iteration.** We use the harmonic approximation theorem of [Goldman, Huesmann and Otto](https://arxiv.org/abs/1905.09678), Theorem 1.4, (1.13)–(1.17). Here are the hypotheses and the precise consequence used. Center balls at $p$ and translate the target by $-v$, writing $y'=y-v$. This preserves optimality since the change of integrated cost depends only on the marginals. Define

```math
F(r,v)=\frac1{|B_{6r}|}\int_{x\in B_{6r}\ \mathrm{or}\ y'\in B_{6r}}
                      |x-y'|^2\,d\Pi,\qquad
H(r)=\frac{W^2(\mu|_{B_{6r}},\kappa\,dy|_{B_{6r}})}{|B_{6r}|}
                 +r^2(\kappa-1)^2/\kappa ,
```

where $`\kappa=\kappa_{B_{6r}}`$. The translated target is Lebesgue on $B_{6r}$ throughout the iteration, so its data term is zero. For any sufficiently small fixed $`\tau>0`$, if $(F+H)/r^2$ is sufficiently small, there is a field $g$ with

```math
\frac{1}{|B_r|}\int_{x\in B_r}|y'-x-g(x)|^2\,d\Pi\le \tau F+C_\tau H,\qquad
\sup_{B_{2r}}(|g|^2+r^2|\nabla g|^2)\le C(F+H).
\tag{4}
```

We have restricted the first integral of that theorem to source points in $B_r$. The derivative estimate has an absolute constant.

For clarity, if either endpoint lies in $B_r$, then $|x-y'|\le C(r^2F)^{1/4}$ when $F/r^2$ is small. Indeed put $\ell=\min(r,|x-y'|)$ and take a ball of radius $\ell/16$ around the point $\ell/2$ from that endpoint towards the other. For target points $z$ in it, $(z-x)\cdot(z-y')\le-c\ell |x-y'|$. Monotonicity forces the associated source to be at least $c\ell$ from $z$. Integrate over this ball, then exclude $\ell=r$ by smallness.

Choose $`\theta<1/24`$ fixed. When $(F+H)/r^2$ is sufficiently small depending on $\theta,\tau$, pairs counted at $(\theta r,v+g(p))$ have $x\in B_{8\theta r}$ by the preceding bound and (4). The $\mu$ mass there is $O(\theta^2 r^2)$ by (3), including these extra radii in our list. Thus

```math
F(\theta r,v+g(p))
 \le (C\theta^2+C\theta^{-2}\tau)F+C_{\theta,\tau}H .
```

Take $\theta$ and then $\tau$ small to get coefficient at most $1/2$. Use centers on a $b_N$-net of a slightly enlarged compact subdisk. Take $r_0$ fixed so $`B_{8r_0}`$ is interior with a fixed margin, $v_0=0$, and radii $`r_j=\theta^j r_0`$, stopping at the last $`r_j\ge M b_N`$. The list is polynomial and $M$ can be chosen arbitrarily large after fixing the other constants. Equation (3) gives $`F(r_0,0)\le C b_N^2`$ and $`H(r_j)\le C b_N^2`$. Inductively $F\le C' b_N^2$, each translation increment is $O(b_N)$, and the total shift is $O(b_N\log N)$. Taking $M$ large ensures the required smallness at every step and for large $N$ all translated balls are interior. The last pointwise bound gives (2) for sites in the enlarged subdisk, since each is within $b_N$ of a center and $`r_j<M b_N/\theta`$ at the last scale. The global $`R_*=o(1)`$ then includes pairs with the target in the original compact subdisk.

## 3. Walk estimates on the two networks

In what follows fix good deterministic environments as above. For statements involving all compact subdisks one may take an exhaustion and impose the bounds on a slowly increasing finite initial segment, of probability tending to one, by a diagonal choice. All limits stated uniformly below follow by taking arbitrary sequences of allowable centers and scales. For bulk results we work in a fixed compact subset of $D$ with a larger compact neighborhood, and rescale around any center there by a length $l\ge N^{-1/2+\delta}$ for fixed $`\delta>0`$. The disks being used, including any specified fixed-factor enlargements, must fit in the neighborhood. Constant factors in the lower scale cutoff are harmless by reducing $\delta$. The following facts hold for both primal and dual.

* The mesh on these windows, including diameters of incident faces, goes to zero after rescaling. The number of vertices is $O(N)$ even globally, by planarity. In the bulk, cell vertices and all sites of the corresponding triangles are within the bound (2) of one another up to a fixed factor. The triangulation covers the bulk, since the sites form an $`R_*`$-net and the hull contains $`B(0,1-R_*)`$. Full cells at sites farther than $`R_*`$ from the circle are unclipped by convexity. For a direct check of locality in the other direction, for $x$ in a compact subdisk maximize $x\cdot y-U(y)$ on $\overline D$. After setting $U(0)=0$ we have $`|U(y)-|y|^2/2|\le R_*`$ by integration. The maximizer lies within $`2\sqrt{R_*}`$ of $x$ by comparison with $y=x$. It is interior, hence unrestricted, and $x$ belongs to the convex hull of its active sites. Now (2) applies. In particular both drawings have paths connecting any two nearby vertices inside a ball enlarged by $o(l)$ if they lie in the ball. Follow the faces met by a segment and use their boundaries.
* In these coordinates walks from converging interior vertices stopped on exiting a disk converge modulo time change to stopped Brownian motion. The same is true in the square grid on compact subsets. To see the harmonic input use [Basok, Chelkak, Laslier and Russkikh](https://arxiv.org/abs/2511.06587v3), §§1.2–1.5 and Theorem 1. On the primal, the lower convex interpolation of $h$ has gradients the cell vertices, with gradient jumps the rotated primal vectors times conductance. On the dual, $U$ has gradients $x_i$ and the corresponding jumps are the rotated cell edges times reciprocal conductance. Both embeddings are harmonic by summing gradient jumps around a vertex. For application on a patch, take the full triangulation with arbitrary positive boundary weights, or on the dual clip the power diagram by a large polygon transverse to its edges and add its boundary, with arbitrary positive boundary weights. This supplies finite embeddings with the required interior rows. Subtract the center's linear function and a constant from each potential and divide by $l^2$ after changing coordinates. The rescaled gradients differ from the identity by $o(1)$ uniformly on each window, so the potentials converge to $|w|^2/2$ after normalization. This verifies (CONV) as in (1.5)–(1.6) of that paper, and the limiting equation is Laplace's. Connectivity on slightly smaller disks follows from the first item. Thus exit laws from disks converge for arbitrary converging interior starts by continuous boundary tests. The grid case follows from the same quadratic lift or the usual invariance principle.

Here are details of the passage to walks and related uses. In a slightly larger window record successive first exits from balls of small fixed radius $h$ centered at the current vertex. For fixed $h$, each next position converges to the Brownian exit position uniformly in the starting point on compact sets by the disk result and recentering. For fixed numbers of exits use the Markov property. One may stop the skeleton outside a slightly larger circle, choosing its radius to avoid atoms of the finitely or countably many Brownian skeleton positions. This stopping index is tight for each fixed $h$ by the corresponding Brownian assertion and finite-prefix convergence. The polygonal skeleton differs from the walk up to reparametrization by at most $2h+o(1)$ and likewise for Brownian motion. Let $h$ decrease. Stopping at the intended circle is continuous almost surely because Brownian motion immediately crosses it. Replacing first edge contact by the first exterior vertex on a disk costs at most the mesh.

For disks with an additional absorbing connected drawn tree, converging in Hausdorff distance to a nondegenerate continuum, the stopped paths still converge when started away from the obstacles. Before the Brownian hit, compact initial segments have positive separation. After a hit the unrestricted Brownian path makes a circuit surrounding the hit point in arbitrarily small time almost surely. Indeed a robust circuit within time $t$ has a fixed positive probability by scaling and support in tubes, hence the assertion follows by the germ zero-one law and strong Markov property. A robust circuit can be specified by a winding traversal with a transverse crossing of the starting corridor, forcing separation under small uniform perturbations. Every sufficiently close connected obstacle reaching from the enclosed region to outside must be hit. The graph paths meet at vertices by planarity. The same proof works for finitely many components of positive limiting diameter and for the trees attached to a stopping circle. It also proves convergence of hitting probabilities and stopped continuous tests when the obstacle varies, including which of two **separated** targets was hit.

Two useful uniform consequences are recorded here. On annuli of fixed shape a walk has probability bounded below to make a surrounding circuit before leaving a slightly larger annulus, for starts in a fixed intermediate band. This follows from the walk limit by the tube construction. On a ball a nonnegative harmonic function has comparable values on the concentric half ball with a uniform constant. From one point there is a path of nondecreasing values to the outside by the maximum principle (include plateaus). A walk from another point has positive probability to surround the half ball and hit this path before exit, giving the comparison by stopping. Applying the comparison to the function minus its minimum and its maximum minus the function gives geometric oscillation reduction on nested half balls, allowing a one-edge margin, or using a fixed smaller factor. In particular bounded harmonic functions are asymptotically equicontinuous on compact subsets. This only requires finitely many fixed ratios for each prescribed accuracy.

### Return from the free boundary

Fix $`0<a<b<1`$ (these letters are radii here). In the full free network let $A$ be all vertices of modulus at most $a$. From vertices tending to $|z|=b$ the first-hit measure on $A$ converges to harmonic measure with zero normal derivative on $|z|=1$ and prescribed values on $|z|=a$. Here and below push near-circle measures radially onto the circle. We prove this also for the induced square grid.

Test first with trigonometric polynomials on the inner circle. The mixed harmonic extension $f$ is smooth on a slightly enlarged annulus. It is a sum of a constant and modes $(r^j+r^{-j})$ times sines and cosines with suitable coefficients. Use a smooth continuation farther inside, and solve discretely with values $f(x_i)$ on $A$. At the first hit this changes the test by $o(1)$. Write $e_i$ for the solution minus $f(x_i)$ and $`\mathcal E(e)=\sum_{ij} c_{ij}(e_i-e_j)^2`$ counting edges once.

On the cell network, the flux of $\nabla f$ from cell $i$ to $j$ differs from $`c_{ij}(f(x_j)-f(x_i))`$ by at most $`C R_*\,\ell_{ij}`$, with $\ell_{ij}$ the interface length, by the direction of its normal. Flux sums vanish outside $A$ by harmonicity and the outer Neumann condition. Also

```math
\sum_{ij}\ell_{ij}|x_i-x_j|
   =\sum_i\int_{\partial C_i\cap\partial D} x_i\cdot\nu\,ds\le 2\pi
```

by integrating constant vectors on cells. Testing the flux error against $e$, which vanishes on $A$, and using Cauchy–Schwarz gives $`\mathcal E(e)^{1/2}\le C R_*`$.

For the grid of spacing $h$, take the union of the closed side- $h$ squares centered at its vertices. Its exposed sides are within $2h$ of the circle. On the annulus $\nabla f=J\nabla\psi$ for a smooth single-valued stream function, since the total radial flux vanishes. Normalize $\psi=0$ on the outer circle. Multiply $\psi$ by a smooth cutoff equal to zero for $r\ge1-3h$ and one for $r\le1-4h$, with derivative $O(1/h)$. The rotated gradient still has zero divergence, is bounded and vanishes on exposed sides. Its flux error on interior sides is $O(h^2)$ except on $O(1/h)$ sides in the strip where it is $O(h)$. The same test gives $\mathcal E(e)=O(h)$.

In both cases the piecewise constant error has total interior jump variation $`\sum\ell_{ij}|e_i-e_j|=o(1)`$ by Cauchy–Schwarz. The error tends uniformly to zero near $|z|=b$ by interior equicontinuity. Otherwise on a fixed small disk all site errors have one sign and absolute value bounded below. The same holds on a slightly smaller physical disk for the cellwise error, while it vanishes near the origin. A positive-width strip of parallel segments joining the two yields a positive lower bound on integrated jump variation by projection of the interfaces, a contradiction. Approximate continuous data uniformly to finish the proof.

## 4. Wired branches in an interior disk

Wire the vertices outside an interior disk, retaining exit edges separately and drawing them to the first intersection with the circle. On either network the branches from any fixed finite list of converging distinct interior starts to this root converge jointly as unparametrized curves, with their merger data. The limit can be grown by successively drawing reversed radial $\mathrm{SLE}_2$ branches in the remaining slit disk from each new mark to its boundary, the radial start on the boundary chosen by harmonic measure at that mark. We give the reduction rather explicitly to account for a varying graph and varying slits.

Use [Wilson's algorithm on networks](https://arxiv.org/abs/1504.03928), §2, running walks up to the old tree or the circle. For a single stopped path the reverse of its chronological erasure has the law of erasing its reversal. One verification is to fix the simple path and decompose a walk into loops at successive path vertices avoiding the earlier ones, followed by the specified next steps. The product of diagonal killed Green entries telescopes, by the cofactor formula for $I-P$, to the determinant with the path vertices removed divided by the original determinant on nonabsorbing vertices. It is independent of their order. Decomposing from the other end gives the same product, since the loop weights read in original order are unchanged in the sum. Absorbing vertices occur only at the final step. This also explains why treating incident absorbing edges as separate leaves before wiring is harmless.

**Disk input.** We use [Yadin and Yehudayoff](https://arxiv.org/abs/0809.2643), Theorem 1.1. Convergence of the planar walk from zero up to exiting the unit disk to Brownian motion implies convergence of its reversed-walk erasure to radial $\mathrm{SLE}_2$ from uniform boundary to zero. See also [Berestycki, Laslier and Ray](https://arxiv.org/abs/1603.09740), Remark 4.1, on graph families. Here is a way to use precisely the single-graph version for finite undirected networks in the disk with boundary leaves and vanishing edge diameters.

First one may polygonalize disjoint curvilinear edges, preserving their order at the vertices and approximating them arbitrarily closely, and put series conductances on subdivisions with unchanged total resistance per edge. In this application the arcs are conformal images of straight edges, analytic in the interior and piecewise analytic up to the endpoints after straightening corner sectors. For polygonalization take small disjoint endpoint neighborhoods with ordered ports, use straight fans there and polygonal arcs in disjoint tubes on the remaining compact arcs. Boundary ports at the same point may be split in that order on a tiny boundary interval. On returning to original vertices the trace chain, suppressing self returns, has the original transitions by the series rule. Excursions in a subdivided edge stay within its diameter. Wired tree paths also have the original law after suppressing subdivisions, by series reduction (an unused chain omits one edge, with summed relative factor its total resistance).

To see why a sequence suffices, assemble successively larger dilates of these polygonal networks in **one** infinite planar graph. Begin at the origin with a segment ending at a point on a small circle. At stage $j$, replace the central vertex of the new disk by a polygonal chain on a tiny circle cutting its incident segments, joining the ports in order around the circle with an open gap. Add intermediate chain vertices so all chords stay outside half this tiny radius. The radius in unit coordinates is less than $1/j$ and small enough to miss all other segments. Dilate so the preceding finite graph lies well inside the hole. Attach it by one radial segment from a preceding outermost boundary leaf to a chain vertex added on that ray, choosing the rotation or the gap to permit this. The new boundary leaves lie on the new outermost circle. The chain edges have a common arbitrarily large finite conductance. Earlier stages stopped at their own open-disk exit are unaffected by later attachments. Choose dilations tending to infinity with each new hole containing a disk of radius at least $j$ in the assembled graph. This gives a locally finite connected straight planar graph with no compact accumulation. If desired, a degree-one central vertex just needs a single port.

For fixed stage geometry, as the chain conductance tends to infinity the choice of next outgoing edge from the chain converges uniformly over entry ports to the original central transition. Indeed solve for the probability of a particular exit. The bounded equations divided by the large conductance make every limit constant on the chain. Summing the undivided equations gives that constant as its fraction of outgoing weight. The old graph is a returning pendant. Thus the projected walk up to exit can be coupled to agree except with probability $`<1/j`$, by first truncating the almost surely finite number of transitions of the intended stopped walk. Extra travel in the hole costs $O(1/j)$ in the curve metric. In the wired tree all chain edges are present with probability tending to one, by the leading power of their conductance in the tree polynomial. Conditional on inclusion, contraction gives the original wired tree with a pendant, so the path from the origin agrees up to the same small spatial error. Choose the conductance to make both errors in probability $`<1/j`$. Applying the single-graph theorem along the reciprocal outer radii proves the disk input for our sequence.

**Slits.** Inductively consider deterministic previous forests converging branch by branch with the same attachment pattern to a finite union of simple trees each attached once to the circle, with distinct attachments and no other contacts. The last step to a slit is along an incident edge. No edge can cross it by planarity. Use the disk minus these slits as domain $\Omega_j$ and in the limit $\Omega$. They are simply connected. Let $`f_j:\mathbb D\to\Omega_j`$ be normalized at the next starting vertex with positive derivative, and $f$ the corresponding limiting map. They converge uniformly on the closed disk. Here are details. The kernel theorem gives compact convergence by Hausdorff convergence of the slits and interior convergence of the start. The boundaries are uniformly locally connected. If boundary points approach each other, pass to limiting parameters on the finitely many simple arcs including the circle. The common point lies on the same arc or at their shared attachment, after splitting at the finitely many joints. In either case the connecting subarcs have vanishing diameter by uniform parametrized convergence. This also gives the usual boundary equicontinuity proof. Around any point of the unit circle take a circular crosscut of radius between $t$ and $\sqrt t$ whose image has length $O(|\log t|^{-1/2})$ by the area integral and Cauchy–Schwarz in polar coordinates. The maps extend continuously by local connectivity. Connect the endpoints in the physical boundary by a simple arc of uniformly small diameter, using the singleton for coincident endpoints. The image crosscut closed this way bounds a small region. The basepoint stays a positive distance from the boundary, hence the cap maps to the small side. Indeed the two crosscut sides in the domain lie on opposite sides of this Jordan curve. This proves equicontinuity and the asserted uniform convergence.

By Section 3 the walks stopped on the slits or circle converge in physical coordinates. Their images under $f_j^{-1}$, taken by approach along the last edge at the endpoint, converge to Brownian motion up to exiting the unit disk modulo time change. To justify the boundary step, the fibers of $f$ on the boundary contain no nontrivial continuum, since a constant boundary arc would imply constancy by reflection. Therefore any connected sets in the closed unit disk whose $f_j$-image diameters tend to zero themselves have diameters tending to zero, by Hausdorff subsequences. This applies to individual transformed edges and to terminal portions of converging stopped paths. On compact initial portions one uses ordinary inverse convergence, then Brownian conformal invariance. The stopped graph can be cut at its absorbing ends, splitting incident edges into separate leaves, and restricted to the start component. Apply the disk input and map back by $f_j$. This proves the claimed next-branch convergence.

Radial $\mathrm{SLE}_2$ is simple, stays in the open disk except at the boundary start, and misses prescribed other interior points. For these facts see [Lawler, Schramm and Werner](https://arxiv.org/abs/math/0112234) and the one-point bound in Section 7 below. Harmonic measure has no atoms here since points are polar. Thus new attachments miss the finitely many joints, tips and circle attachment points, and prior branches miss future marks. The discrete attachment is then on the corresponding old arc or on the circle, with its location converging along the arc by simplicity. The induction for random slits follows by coupling converging old arcs almost surely and applying the deterministic conclusion to conditional expectations. In particular, whether the marked subtree avoids the wired vertex stabilizes under this coupling. On avoidance, its pair paths converge by concatenating subarcs. When the wired vertex is used, separate exit locations are retained until this test is made. For a fixed disk whose boundary happens to contain grid vertices, stopping on arrival at one of them has the same cut-edge convention. In the limit, fresh circle hits almost surely avoid the old circle attachments.

## 5. A normalized comparison of free and wired trees

Let $A,B$ be disjoint nonempty sets in a finite connected network, and $T$ a tree on a nonempty subset $S\subset A$, with all its edges internal to $A$. Use subscripts $F,W$ for the original network and the network with $B$ wired. On $B$ define a matrix $K_S$ by first walking to $A$ in the free network and then walking back to $B$, killing on $S$ on the return leg (including its start). Entries give probabilities of the terminal vertex on success. Write $K_0$ for no killing. Put

```math
p_S(z)=\det(I-zK_S),\qquad D_0=-p_0'(1).
```

Let $\pi_B$ be the stationary row probability for $K_0$. Then

```math
\boxed{\displaystyle
\frac{\mathbb P_F(T\subset\mathcal T)}{\mathbb P_W(T\subset\mathcal T)}
=\frac{p_S(1)}{D_0\,\pi_B(I-K_S)\mathbf1}.}
\tag{5}
```

To prove it, let $Q_S$ be the response on $B$ with $S$ grounded, the Schur complement of the Laplacian after deleting $S$ and eliminating the other vertices off $B$. Use $Q_0$ for no grounding. Write $J$ for the first-hit matrix from $B$ to $A$, and $H_S$ from $A$ to $B$ killed on $S$. The response on $B$ with values $f$ on $B$ and $g$ on $A$ equals $Q_A(f-Jg)$, since $f=Jg$ gives zero flux there. Taking $g=H_S f$ proves

```math
Q_S=Q_A(I-K_S),\quad K_S=JH_S,\quad
c_S=\mathbf1^t Q_S\mathbf1,\quad
\pi_B=\mathbf1^t Q_A/c_A .
```

Here $c_S$ is the effective conductance between $B$ and $S$. The stationary formula follows by symmetry, $Q_0\mathbf1=0$ and nonnegative equilibrium flux. $Q_A$ is positive definite and $`0\le Q_S\le Q_A`$ as quadratic forms by minimizing energy. Hence the eigenvalues of $K_S$ lie in $[0,1]$ by similarity to a symmetric matrix. Eigenvalue 1 occurs only for $K_0$, simply, by connectivity.

Write $`Z_F,Z_W`$ for tree masses. Eliminating vertices off $B$ in a cofactor shows $`Z_F/Z_W`$ equals a cofactor of $Q_0$. This cofactor is $`\det(Q_A)D_0/c_A`$, by differentiating
$`\det((1-z)Q_A+z Q_0)=\det(Q_A)p_0(z)`$ at 1 and using that the adjugate of $Q_0$ is its cofactor times $\mathbf1\mathbf1^t$. After contracting $T$, the free tree mass is $\det L_{S^c,S^c}$, where $L$ is the original Laplacian. It equals $`\det L_{(B\cup S)^c,(B\cup S)^c}\det Q_S`$. With $B$ wired as well the mass is the same first determinant times $c_S$, by setting the $B$ values equal. The weights of $T$ cancel, giving (5).

**A local bound uniform in exterior conditions.** Consider a bulk ball of radius $b$ in rescaled units with vertices outside wired, and compare with arbitrary exterior wiring. The comparison uses the graph up to and including its exit vertices. Exterior edges can be fixed first. Contract their present components, retaining all edges having an interior endpoint. Conditional on a possible exterior configuration, this gives a weighted tree on the resulting graph by factorization of the weights. Each retained exit class is a port in $B$. Equivalently any separate exterior network can be left in place and grounded together with the exit vertices. The fully wired interior law is always the same. For every event $E$ depending on edges in a fixed smaller concentric closed disk,

```math
\mathbb P(E\mid\text{exterior})\le C\,\mathbb P_W(E).
\tag{6}
```

The constant is uniform at the scales of Section 3 for fixed ratios. We include the proof for events with absent edges as well.

Choose a connected $A$ including the smaller disk's vertices, contained inside an intermediate circle, for example the component of its induced disk containing the deep bulk, by the small-face property. Exit probabilities from $A$'s vertices to an individual port before any other port, viewed as functions of the starting point, are nonnegative harmonic on the whole interior. A bounded Harnack chain gives

```math
c\,\nu_j\le K_0(i,j)\le C\,\nu_j
\tag{7}
```

for every row, where $\nu$ is the exit law from one fixed central vertex. This holds because the return starts in $A$, whatever the down leg did. Thus $\mathrm{tr}K_0\le C$ and the common row part $c\nu$ gives oscillation contraction by $1-c$. The eigenvalues other than 1 are in $[0,1-c]$. Consequently $`D_0=\prod_{\lambda\ne1}(1-\lambda)\ge\exp(-C/c)`$.

For a full spanning tree of $A$ the ratio (5) is exactly $1/D_0$, since $K_A=0$. For an included forest inside $A$, extend it to such a tree. Each further inclusion probability conditional on earlier inclusions is at least as large before wiring as after, by contraction and Rayleigh monotonicity of effective resistance (edge probability equals conductance times resistance by the matrix-tree theorem). Thus the forest inclusion ratio is at most $1/D_0$. After inclusion, the conditional chance of excluding all remaining specified internal edges is at most the wired one. Apply the same comparison to their complements successively, deleting excluded edges, and stop if the numerator becomes zero. Wiring preserves connectivity under these deletions when the numerator is positive. Summing over exact configurations proves (6). Without conditioning, the same proof applies to the entire free graph. This argument uses no regularity outside the comparison ball.

### Passage to the limit in (5)

Take $`A=\{|x|\le a\}`$, $`B=\{|x|\ge b\}`$ in the original disk with $`0<a<b<1`$. Take $S$ the vertices of any connected tree confined to $`\{|x|\le a'\}`$ for fixed $`a'<a`$, converging in Hausdorff distance to a continuum $S_\infty$ of positive diameter. Then the ratio (5) converges to a finite positive number depending only on $a,b,S_\infty$, the same for both approximations. The following details address the increasing matrix sizes.

Only first-entry vertices of $B$ can have nonzero columns. Restrict to this set $J_B$ near the circle $b$, which leaves the determinants and stationary law unchanged. On continuous data on the circle, the rows of $K_S$ converge weakly along all converging starts to the following kernel. First use the mixed harmonic measure of Section 3 from the circle $b$ to $a$, then use Brownian exit from the disk of radius $b$ killed on hitting $S_\infty$. Indeed on the first-entry vertices of $A$ the second test converges uniformly to continuous data by the stopped-path argument. Apply the mixed estimate to this data. This includes $K_0$ without the obstacle. The limiting kernel without killing has a unique stationary probability, since the ordinary Poisson kernel of the second leg has a uniform positive lower bound relative to normalized angle. Thus $\pi_B$ converges by compactness and stationarity. The loss $`\pi_B(I-K_S)\mathbf1`$ has positive limit. Uniformly from the inner circle there is positive probability to reach and surround a point of the continuum on a scale less than its diameter before exit, by Brownian tube events. This also bounds $`\|K_S\|_\infty`$ away from one along the sequence.

To pass determinants, (7) holds here too. In addition

```math
0\le K_S(i,j)\le C\nu_j,\qquad
|K_S(i,j)-K_S(i',j)|\le\omega_N(|i-i'|)\nu_j,\qquad
\lim_{t\downarrow0}\limsup_N\omega_N(t)=0 ,
\tag{8}
```

where distance refers to the embedded starting vertices. For the second assertion apply harmonic equicontinuity near the circle $b$ to the down-leg extension of $H_S(\cdot,j)$ from $A$. This datum is bounded by $C\nu_j$ by the no-kill Harnack estimate, so divide by that bound, discarding zero columns. The free walk is harmonic through this circle. Estimates (8) hold with or without killing.

The coefficient of $(-z)^k$ in $p_S$ is the sum of principal minors of size $k$. Its absolute value is at most $k^{k/2} C^k/k!$ by factoring out column weights and applying Hadamard. This is summable on every bounded $z$-disk even after differentiation. Partition the circle into arcs of length at most $t$ and replace the rows in each arc by one representative row. Each positive-length arc has a representative eventually by ordinary exit convergence on the disk. For fixed $k$ the resulting coefficient changes by at most $`C_k\omega_N(2t)`$ for large $N$, by multilinearity. By $\det(I-UV)=\det(I-VU)$ the new determinant is that of the finite matrix of representative rows summed into arc columns, with the same $I-zK$ convention. Choose representatives tending to arc midpoints. This matrix converges by weak convergence, since the limiting exit measures are dominated by ordinary smooth Poisson densities. Let $t\downarrow0$. This proves universal convergence of the determinants and derivatives. The lower bound on $D_0$ above and the same trace and spectral bounds for $K_S$ using positive killing show strict positivity. These arguments are sequential for arbitrary converging $S$, and give uniform bounds when the diameter is bounded below and the confinement is fixed, by Hausdorff compactness of continua. The vanishing mesh makes vertex and drawn-set limits identical.

## 6. The free curve law

Fix radii $`\max |z_i|<a'<a<b<1`$. Test the marked pair curves by a bounded continuous function multiplied by a continuous cutoff in their maximum modulus, supported below $a'$. For every possible minimal connecting subtree in this support, the event that it is the connecting subtree is precisely its inclusion, since every edge separates marks. Thus the expectation is exactly the interior wired expectation with weight (5), taking zero on use of the wired vertex or off the support. The wired convergence of Section 4, the uniform bound (6) or (5), and the sequential convergence just proved give the same limit for the two models. One may couple wired branches to converge almost surely and use dominated convergence, since the marks ensure diameter bounded away from zero. Nearest representatives converge to the marks since the meshes vanish.

[Benoist, Dumaz and Werner](https://arxiv.org/abs/1503.08093v4), Appendix A, Proposition 14 and Lemma 15, give convergence and boundary avoidance for the free lattice marked tree. Taking the test function one and increasing the cutoffs to one on the open disk shows that the assignment model loses no mass in the outer strip. The cutoff error for every bounded test is controlled by the same loss. This proves part 1, including joint convergence and the boundary assertion. This normalized comparison is related to the wired/free change of law in that appendix. It needs no invariance principle for a path started on the actual irregular outer boundary.

## 7. From finitely many wired paths to local crossing estimates

In the rest of the proof all probabilities are conditional on the good environment, **before** averaging. All local estimates apply in the rescaled windows of Section 3, with fixed $`\delta>0`$, allowing fixed enlargements that stay in the bulk. Use $d=5/4$ and $\alpha=2-d=3/4$. We will take a large fixed scale ratio first, and then $N$ sufficiently large depending on that ratio. No convergence rate for loop erasure is assumed.

We need two properties of the radial limit.

* A radial branch in a fixed disk from an interior mark to the boundary hits a ball of radius $t$ about another point with probability at most $Ct^\alpha$, uniformly when the points stay separated and in compact subsets. Indeed map the mark to zero by a disk automorphism and apply [Mackey and Zhan](https://arxiv.org/abs/1710.04261), Theorem 1 for one point, uniformly in the boundary start.
* Almost surely every nontrivial subarc has Hausdorff dimension $d$. For chordal $\mathrm{SLE}_2$ this follows from [Beffara's dimension theorem](https://arxiv.org/abs/math/0211322), scaling (the dimensions up to positive integer times have the same law and increase to the full dimension), and the domain Markov property at rational times. Conformal maps preserve the dimension away from the initial endpoint by a countable compact exhaustion. Apply local equivalence of radial and chordal laws, [Lawler, Schramm and Werner](https://arxiv.org/abs/math/0003156), Proposition 4.2. For $\kappa=2$ the simple radial trace neither swallows another boundary point nor reaches its target at finite radial time, so localization exhausts finite times. Rational intervals suffice. Both facts apply to the marginal paths from any fixed finite set of starts by Wilson's order independence.

**Finite approximation with a tail.** In a wired disk let $K$ be a fixed inner closed disk or a closed circular band at positive distance from the wired boundary. For small $`\eta>0`$ start Wilson first from a deterministic net of $O_K(\eta^{-2})$ vertices near $K$, at spacing at most $C\eta$. They may be chosen nearest a regular mesh with fixed distinct limiting points, covering a small fixed enlargement of $K$. Denote the union of their root paths by $F$. Except with probability at most

```math
 C\exp(-c/\sqrt\eta)+o_N(1),
\tag{9}
```

every vertex in $K$ follows its root path to $F$ within path diameter $C\sqrt\eta$. Constants may depend on the fixed disk and band. This is a version of the finiteness argument of [Schramm](https://arxiv.org/abs/math/9904022) and [Berestycki, Laslier and Ray](https://arxiv.org/abs/1603.09740), §4. We supply details because density at the finest scale could otherwise matter.

After the initial net take successive nets of spacing $h_j=2^{-j}\eta$ down to between $N^{-\delta/2}$ and $2N^{-\delta/2}$ in rescaled units. At step $j$ cover the neighborhood of $K$ of width $w_j$, with $w_0$ fixed small and $`w_{j+1}=w_j-C_1\sqrt{h_j}`$, using nets with $O(h_j^{-2})$ points within $O(h_j)$ of those neighborhoods. For small $\eta$ the widths stay above $w_0/2$. Run Wilson from net $j+1$ after net $j$. Until a new walk leaves a ball of radius $\sqrt{h_j}$ from its start, each current position is within $C h_j$ of an old net vertex. That vertex already has a path to the distant root. A trial up to moving $`C_2 h_j`$ has conditional probability at least $`c>0`$ to hit the existing tree by a surrounding circuit on this scale. Use $C_2$ large and $C_1$ large enough to stay in the covered set. The circuit estimate holds down to this cutoff by Section 3 with $\delta$ reduced, since $l h_j\ge N^{-1/2+\delta/2}$ up to constants. The mesh is $o(h_j)$. Surviving to distance $\sqrt{h_j}$ requires at least $c'/\sqrt{h_j}$ trials. Union bounds over the nets thus cost
$`\sum_j C h_j^{-2}\exp(-c/\sqrt{h_j})\le C'\exp(-c'/\sqrt\eta)`$.
At the last step handle every remaining vertex of $K$ in the same way at a cost $O(N)\exp(-c N^{\delta/4})$.

For this argument the walks can be stopped on the tree at the **beginning** of the current level for the purpose of bounding their spatial range. In Wilson's actual algorithm there can be many successive attachments within a level. To bound the whole route to the preceding level, condition on the tree at its beginning. For each individual new start the path to that tree has the single-walk erasure law by placing that start first among the remaining ones. Union bound these marginal failures. The sum of the successful diameter bounds along levels is $O(\sqrt\eta)$, proving (9).

**Passage near a point.** In units centered at the point, define $P(t)$ by existence of a simple tree path in the closed disk of radius 2, with both endpoints of modulus at least 1 and some vertex of modulus at most $t$. For $`0<t<1/4`$, on either network and also conditionally on the exterior of the disk of radius 5,

```math
\limsup_{N\to\infty}\mathbb P(P(t))\le C_\xi t^{\alpha-\xi}
\quad (0<\xi<\alpha).
\tag{10}
```

Indeed (6) reduces this to the tree wired at radius 5. One of the two endpoints has a root path containing the near vertex, since the joining path is in the union of their root paths. Use (9) on the band $1\le |z|\le2$ so the near vertex must lie on a net branch, choosing $\eta$ small enough. By Section 4 and the closed-ball bound for the radial limit, the limsup is at most
$C\eta^{-2}t^\alpha+C\exp(-c/\sqrt\eta)$.
Take $\eta$ a sufficiently small constant times $(1+|\log t|)^{-2}$. Fixed constant changes of the radii and a translation or dilation of the whole test give the corresponding estimates. Exterior conditioning means the supremum over all possible configurations of edges with both endpoints outside the stated larger disk. One may also use a smaller conditioning sigma-field.

**Uniform lower covering estimate.** Say a crossing at $(z,r)$ is a simple tree path with vertices in the closed disk of radius $3r$ about $z$, endpoints at distances $\le r$ and $\ge 2r$. For a bounded set $H$ let $\mathcal N_u(H)$ be the least number of closed Euclidean balls of radius $u$ covering it. For every $`\zeta>0`$ and fixed $`C_0<\infty`$,

```math
\lim_{M\to\infty}\limsup_{N\to\infty}\sup_{z,r}
\mathbb P\{\text{some crossing has vertex set }H
     \text{ with }\mathcal N_{C_0 r/M}(H)\le M^{d-\zeta}\}=0 .
\tag{11}
```

Use (6) to wire at radius $6r$ and rescale $r$ to one. One of the two endpoint paths up to their merger has diameter at least $1/2$. Except for the error in (9) applied to the disk of radius 3, this subpath contains a subarc of a net root path of diameter at least $1/3$, if $\eta$ is small. Indeed it reaches the initial tree before the merger and then follows that tree. For fixed $M,\eta$ the limsup of the probability of such a poorly covered subarc is bounded by the continuum probability for finitely many net paths with diameter threshold $1/4$ and covering radius $2C_0/M$ (take $`C_0>0`$). Use uniform curve convergence, mesh tending to zero and compactness of subinterval endpoints and covering centers. For any one limiting simple curve of which every nontrivial subarc has dimension $d$, that event is eventually impossible as $M\to\infty$. Otherwise converging subinterval endpoints give a nontrivial limiting interval, and a fixed strictly interior subinterval would along this subsequence have covers whose total $(d-\zeta/2)$-cost tends to zero. It suffices to use $`0<\zeta<d`$. First let $M$ grow and then send $\eta$ to zero. This proves (11), uniformly by the arbitrary-sequence formulation of the bulk limit.

## 8. Two disjoint crossings and the upper exponent

We give the argument for a difficulty with using (10) on separate annuli. Two disjoint crossings need not be joined through the hole. We use the dual to handle the scale at which they are joined.

In local units let $A(t)$ be existence of two vertex-disjoint primal tree paths in the annular vertex set $t/2\le |x|\le 2$ each going from modulus at most $2t$ to modulus at least 1. Then for every $`0<\xi<\alpha`$,

```math
\limsup_{N\to\infty}\sup\mathbb P(A(t))\le C_\xi t^{\alpha-\xi},
\qquad 0<t<1/8.
\tag{12}
```

Here take enough room for a fixed enlargement, say radius 10. For the dual, the exterior wired vertex is treated as lying outside all these bulk disks. The supremum is over admissible centers and scales. Always fix $t$ before taking the mesh limit.

Let $P$ be the full primal tree path between the two outer endpoints of a witness, and $s$ its smallest vertex modulus. If $`s\le C_*t`$, where $`C_*`$ is a large absolute constant, apply (10) to a segment of $P$ cut at the first vertices of modulus at least 1 in both directions from a minimizing vertex. For $`C_*t`$ large the estimate is trivial after increasing the constant.

For the other cases we record the deterministic implication for $s\ge u\gg t$, $u\le 1/2$. The two inner tips are in distinct components of the tree induced on $`|x|<u`$. Otherwise the unique path between them inside this disk must contain the bridge between the disjoint witness paths, and that same bridge lies in $P$, a contradiction. Here the bridge is the unique shortest tree segment joining the two disjoint connected paths. Join the tips in the underlying primal graph inside radius $3t$ using the small-face property. Some edge $e$ of this connector has endpoints in distinct such components. It is absent from the tree, and its fundamental cycle (the edge plus its tree path) reaches modulus at least $u$. The dual tree contains $`e^*`$ and each of the two components after its removal reaches modulus at least $u/2$ in the bulk, in the sense that each contains a route from a face at $e$ out to that radius. Indeed the two components are the two sides of the fundamental cycle. Each side contains faces and no other cycle edge has its dual in the dual tree, so after deletion no connection between the sides remains. This argument takes place in the spoke embedding of Section 1. Along the cycle at radius near $3u/4$ the faces on either side are within $o(1)$ of that radius in the dual drawing. This uses only bulk incidences, even if the rest of the cycle goes to the boundary. Thus a dual path through $`e^*`$ has both endpoints at modulus at least $u/10$, can be cut at their first such vertices to stay inside $u/5$, and hits radius $4t$. All these claims hold for small mesh compared to $t$, taking $u/t$ sufficiently large.

Divide $s$ above $`C_*t`$ into dyadic bands $`u\le s<2u`$ up to a fixed small constant, with one last case $s\ge u$ at constant $u$. In each ordinary band there is an **exterior** primal witness of passage to radius $2u$ staying at modulus at least $u$, by the segment of $P$ just described. Its probability is bounded by (10) with parameter $\xi/2$. This witness event is measurable given all dual edge indicators exterior to radius $u/2$, because the relevant primal edges have dual incident faces within $o(1)$ of them. The **interior** dual passage just proved has conditional probability bounded by (10) at scale $u/10$, with relative target radius $40t/u$, also with loss $\xi/2$. Choose $`C_*`$ accordingly. The only conditional assertion needed is (6) applied to this inner dual event, so (10) is used uniformly over feasible exterior edge configurations. For the last case bound the exterior probability by one. Each product in the limsup is at most $C_\xi t^{\alpha-\xi/2}$. The logarithmic number of bands is absorbed in (12). Existence of the exterior witness alone is used for conditioning, without specifying any inner tips or a minimizing path.

Now take $v=N^{-1/2+\delta}$ with $\delta$ small. Fix a large integer $M$. Around a vertex $x$ on a marked path in a fixed compact subdisk put

```math
R(x)=\min(r_*,\,|x-x^{(i)}|/4,\,|x-x^{(j)}|/4)
```

where $x^{(i)},x^{(j)}$ are the representatives, and $`r_*`$ is a small bulk constant giving room for all enlargements. Center annuli as in (12) at $x$, using $t=1/M$ and outer units $R(x),(8M)^{-1}R(x),\ldots$ while the units are at least $v$. Membership in the marked branch forces $A(1/M)$ at each such scale by following the two directions from $x$ and trimming at first crossings. The mesh is uniformly $o(v/M)$ there. These events are increasing functions of disjoint sets of primal edge indicators. A weighted tree has negative association by [Lyons](https://arxiv.org/abs/math/0204325), Theorem 6.5 and (6.7), applied to the projection onto the row space of the reduced incidence matrix with columns multiplied by $\sqrt{c_e}$ (its squared maximal minors are exactly the tree weights). We can multiply the probability bounds **conditional on the environment**. Given $`\beta<\alpha`$ positive, first choose $\xi$ so $`\alpha-\xi>\beta`$, then $M$ large and $N$ sufficiently large that each probability is at most $(8M)^{-\beta}$. Consequently

```math
\mathbb P\{x\text{ on the branch}\}\le C\min(1,(v/R(x))^\beta)
\tag{13}
```

with bound one at a representative.

The count estimate following (3), by covering, gives $O(Nr^2)$ vertices in every disk of radius $r\ge v$ up to fixed scales. Sum (13) in dyadic shells around the endpoints, using $`\beta<2`$. The expected number of branch vertices in the compact subdisk is $O(Nv^\beta)$. Choose $\delta$ small and $\beta$ close to $3/4$ so that $`1-(1/2-\delta)\beta<5/8+\epsilon`$. Markov's inequality gives the required upper bound for the interior count. Section 6 allows the compact subdisk to increase to the open disk after taking the limsup. This step concerns probabilities and does not imply an upper bound on the unrestricted expected length.

## 9. Many short-scale crossings force the lower exponent

We give the amplification argument because (11) has no rate and a union bound over all small boxes at its original error probability would be insufficient. All balls below lie in a fixed compact bulk neighborhood, as arranged at the end. Fix $`0<\sigma<d`$ and keep the cutoff $v=N^{-1/2+\delta}$. Choose $\zeta\in(0,\sigma)$, a large integer $M$, and put

```math
L=\lceil(\log M)^2\rceil,\quad B=LM,\qquad q=B^{d-\sigma}.
```

The letters $L,B$ here are scale parameters. A parent crossing at $(z,r)$, $r\ge Bv$, will be tested for child crossings of radius $h=r/B$. Use the deterministic square grid of centers $z+h\mathbb Z^2$ inside radius $4r$. There are at most $C B^2$ candidates.

**First split.** Except on an event of probability at most $C e^{-cL}$, every parent crossing contains at least $M^{d-\zeta}$ child crossings in pairwise disjoint radius- $3h$ disks among the candidates. The constants can be fixed independent of large $M$ for $N$ sufficiently large depending on $M$.

To see this use intermediate radius $s=r/L$. A path failing the asserted conclusion has its entire vertex set coverable by at most $M^{d-\zeta}$ balls of radius $10h$. Indeed choose a maximal collection of candidate centers within $h$ of path vertices and mutually more than $7h$ apart. They cover the path within $8h$ by the grid spacing and maximality. Each yields a child crossing by following the path from that nearby vertex toward a parent endpoint at distance at least $r/2-h$ from the center and stopping at first distance at least $2h$. The mesh is $o(h)$, so these crossings lie inside their disjoint $3h$ disks.

Round successive parent vertices to nearest centers of $z+s\mathbb Z^2$. Suppressing repetitions gives a chain of bounded step in grid units, say at most 3, contained within radius $4r$. Delete loops to get a simple chain of at least $c_0 L$ distinct centers since the endpoints are separated by at least $r$. Every center visited in this chain has an intermediate crossing obtained as above with radius $s$. Its vertex set is covered by the same balls of radius $10s/M$. At each center this is an increasing event local to its $3s$ disk, with probability at most $p$ for arbitrarily small **fixed** $p$ by (11), choosing $M$ then $N$ large. For a specified chain of $k$ centers select at least $k/C_1$ centers mutually more than $7s$ apart by greedy packing on the grid. Negative association bounds its probability by $p^{k/C_1}$. There are at most $C L^2 C_2^k$ chains of that length. Choose $p$ so $`C_2p^{1/C_1}<1/2`$. Summation proves the first split. All events used here assert existence of paths with the stated property, so adding edges preserves them, regardless of whether the enlarged configuration is a tree.

**Iteration.** For depth $j$ with $r/B^j\ge v$, let failure mean existence of a crossing at $(z,r)$ of fewer than $q^j$ edges. This again is an increasing event localized to radius $3r$. At depth zero it is impossible. For $M$ large, $M^{d-\zeta}\ge 4q$. If the first split succeeds and there is failure at depth $j\ge1$, at least $\lfloor q\rfloor$ pairwise disjoint candidate disks have failure at depth $j-1$. Otherwise the sum of the edge counts of the successful children alone would be at least $q^j$. Thus with $p_{j-1}$ a uniform bound on the child failure probabilities,

```math
p_j\le C e^{-cL}+
        (C B^2)^{\lfloor q\rfloor}p_{j-1}^{\lfloor q\rfloor}.
\tag{14}
```

This uses negative association for each deterministic disjoint selection. Take $M$ sufficiently large that the first term is at most $B^{-4}/2$ and the second at $p_{j-1}=B^{-4}$ is at most $B^{-4}/2$. It follows that $p_j\le B^{-4}$ at **all** admissible depths once $N$ is large enough. The induction may be taken only over descendants of the initial center and radius. Subsequent centers move at most $4r+4r/B+\cdots$ from that initial center, so the fixed enlarged bulk neighborhood required in (11) can be secured at the outset.

Choose $z=z_i$ and a fixed $`r>0`$ so small that the enlarged neighborhood is interior and $`|z_j-z_i|>4r`$. For large $N$ the marked branch contains a crossing by the convergence of representatives and the mesh bound. At depth $j=\lfloor\log_B(r/v)\rfloor$ we get, with conditional failure probability at most $B^{-4}$,

```math
L_{ij}\ge B^{(d-\sigma)j}
              \ge (r/B)^{d-\sigma}N^{(1/2-\delta)(d-\sigma)} .
```

First choose $\sigma,\delta$ so that the power exceeds $5/8-\epsilon$. For each sufficiently large fixed $M$ let $N\to\infty$, then let $M\to\infty$. This proves the lower assertion. A finite union bound suffices for all marks. The good environments have probability tending to one, so the conditional conclusions in probability and their averaged versions follow. This ends the proof.

## 10. A reduction to distance arrays alone

There is a further consequence for the original topology. **For a proposed common $`a>0`$, it suffices to prove joint convergence of the numbers $a n^{-5/8} L_{ij}$ alone for every finite deterministic list to the corresponding lattice duration array.** No joint test with a spatial curve is needed in this criterion. The converse is immediate. This section proves sufficiency. The criterion requires full finite arrays. Separate one-dimensional marginals would not supply the joint hypothesis.

Adjoin a countable deterministic dense set to the marks and call the resulting list $Q$. Take all the finite spatial limits consistently. These give simple finite embedded trees with labelled ends, by Sections 4–6. In fact these sections also give convergence of the finite branching patterns and subarcs. In Section 4 the next attachment is almost surely in the relative interior of an old arc or at a fresh boundary location. Restricting to the connecting subtree on avoidance preserves the pattern after suppressing degree-two vertices. The weighting and exhaustion of Section 6 work unchanged with these extra discrete data. Thus finite coincidences of projected vertices are recorded correctly. All assertions about the countable family here concern its finite paths, without assuming a compact completion.

For $i,j\in Q$ write $P_{ij}$ for the spatial arc and $b(q)$ for the projection of $q\in Q$ onto it, namely the common point of the three pair arcs for $i,j,q$, with the obvious endpoint convention. We claim that almost surely

```math
P_{ij}=\{z\in D:\text{every neighborhood of }z\text{ contains labels }q
                       \text{ with infinitely many distinct values of }b(q)\}.
\tag{15}
```

Importantly the right side uses only the **equality relation** of the projections, and the deterministic label coordinates. Here are the two directions.

* Around any fixed bulk ball of radius $r$ with a sufficiently large concentric enlargement in $D$, the number of vertex-disjoint tree paths crossing from radius $r$ to $2r$ is tight. Trim at the two circles with one-edge slack. Use (6) to compare with wiring at radius $6r$, then (9) on the disk of radius $3r$. As in (11), each crossing supplies a subarc of diameter at least $r/4$ on one of finitely many initial root paths, disjoint for disjoint crossings. For fixed net their total possible number is tight by curve convergence. Indeed uniformly convergent parametrizations have a common modulus of continuity along a coupled convergent sequence, which bounds the number of disjoint parameter intervals with that much oscillation. Let the error in (9) go to zero. Now if the limiting $P_{ij}$ misses the closed disk of radius $3r$, and $m$ labels inside the open disk of radius $r$ have distinct projections, the paths to these projections are disjoint and force $m$ such discrete crossings in a converging finite sample. Use first the first $k$ labels, then increase $k$ and finally $m$, using the same tightness bound for all $k$. Hence only finitely many projection classes occur in this ball almost surely on avoidance. Countably many rational balls cover the assertion off the trace.
* On the trace, almost surely every sufficiently small rational ball $U$ whose concentric half ball meets the trace contains a label with projection inside $U$. To prove this, let its radius be $`r<|z_i-z_j|/20`$ and its closure be interior. Use a fixed finite $\eta$-net from $Q$ of the closed half ball, with points inside $U$ and $\eta\ll r$. In the discrete free tree reveal first the branch from $i$ to $j$ by Wilson rooted at $j$. If it hits the half ball, choose one of these net labels within $2\eta$ of the hit, allowing the vanishing representative errors. Given this branch, the selected label's projection has the law of the first hit of the branch by a fresh walk. It hits inside the concentric closed three-quarter ball except with probability tending to zero as first $N\to\infty$ and then $\eta\to0$. Indeed at successive separated geometric scales from $4\eta$ to $r/8$ about the hit there is uniformly positive probability of a surrounding circuit, and the branch extends beyond these scales. Use the strong Markov property, or the stopped-walk limit of Section 3. This argument is uniform in the revealed branch. Transfer the bound for hitting the open half ball with all net projections outside the closed three-quarter ball by finite convergence and the open-set inequality. The claim follows. Inside any neighborhood of a trace point one can now take infinitely many disjoint such balls with half balls meeting the arc, since it is simple and nonconstant. This gives infinitely many distinct projections there, and also proves that the projected locations are dense on the arc.

For the reduction, assume the asserted convergence of finite duration arrays. Along any subsequence take a joint sublimit of the countable duration array and the unparametrized finite trees with their branching data. This is possible by coordinate tightness and countable products. Use an almost surely convergent realization, writing $D_{pq}$ for the limiting durations and $D_{pp}=0$. The time of the projection from the $i$ end in a discrete tree has the exact formula whose limit is

```math
t(q)=\tfrac12(D_{iq}+D_{ij}-D_{jq}).
```

Consequently $b(q)=b(q')$ implies $t(q)=t(q')$, because the finite combinatorial equalities stabilize. The two equality events have the same probability. Indeed the first probability is the lattice spatial limit's, the second is the lattice duration limit's, and in the joint lattice limit the timed simple arc visits each point just once up to its arrival. Its projection formula follows by the discrete identity and convergence, including the projection locations. Thus the two equivalence relations coincide almost surely, simultaneously for all pairs and labels.

Couple to the timed lattice limit with **this same duration array** by conditioning its countable law on the array. Formula (15) yields the same spatial arc for every pair in the two limits, since the projection equivalence relations agree. Intersecting the three arcs gives the very same $b(q)$ as well. The lattice timed arc therefore passes through these dense locations at the specified $t(q)$, which are dense in its time interval by simplicity and continuity of the inverse.

Finally choose finitely many of these projection times including the endpoints in increasing order so that the lattice subarcs have diameter less than any prescribed $`\varepsilon>0`$. The corresponding assignment projection times converge and are eventually in the same order. The intervening spatial subarcs converge modulo time change by uniform curve convergence and simplicity of the limiting arc (parameters of converging points must converge under aligned parametrizations). Each therefore has diameter at most $2\varepsilon$ eventually. Align the finitely many times by a piecewise linear homeomorphism of the duration intervals, extending by translation after arrival. Its distance from the identity tends uniformly to zero. The aligned curves differ by at most $3\varepsilon+o(1)$, and uniform continuity of the constantly extended limiting arc removes the alignment. This proves convergence in the requested metric along the coupling, simultaneously for the original finite family. Since the subsequence was arbitrary, this proves the criterion.

## 11. Verification and remaining question

The accompanying Python verifier enumerates weighted trees before and after wiring, keeping parallel edges distinct. It independently solves the finite Dirichlet systems with rational arithmetic, checks (5) for every nonempty internal tree edge set with positive inclusion probability in two networks, and checks the exact configuration bound behind (6). A deliberately incorrect formula dropping the capacity ratio must fail on each network. It also checks the fundamental cycle and dual cut correspondence of Section 8 and the time-of-projection identity of Section 10 over all 192 spanning trees of a $3\times3$ square grid. These checks audit the finite algebra only. The asymptotic steps are mathematical arguments using the indicated theorems.

The problem asks for convergence of durations **and** uniform convergence in law with a common clock on each edge. The estimates here give $`L_{ij}=n^{5/8+o_{\mathbb P}(1)}`$ and identify the joint spatial paths. They do not give tightness at the exact normalization or a law of large numbers comparing local edge counts on those paths with the natural length of the limiting curves. Section 10 shows that proving the correct joint distance laws would already give the local timing. Both the existence of the requested constant and the stated timed convergence remain unresolved.
