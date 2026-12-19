# Bridge deletion in planar three-point connectivity

## Result and scope

[Li, Deng, Jacobsen and Salas, Eq. (22)](https://doi.org/10.1103/hsph-48k8) conjecture equality on the whole tricritical branch. I obtain a **partial result**. I use the square lattice, the infinite-volume bulk limit and marked vertices $`v_i/N\to z_i`$ for distinct fixed $z_i$ in the plane. The backbone is defined by deletion of all bridges, with no vertex cut condition. For a random graph $X$ write $P^X_{1,I}$ for common connectivity of the marks indexed by $I$ and $P^X_{2,I}$ for common connectivity after bridge deletion. Here the first index counts required edge-disjoint connections, **not** the number of marks. Write

```math
 {\cal R}(P)=\frac{P_{123}}{(P_{12}P_{13}P_{23})^{1/2}}.
```

**Theorem.** In each of the following cases the ratios for $P^X_1$ and $P^X_2$ converge to the same positive finite constant, independent of the three distinct points. With the content and structure-constant inputs in §7, the values are

| Square-lattice model | Common value |
|---|---|
| One-state critical lattice gas and the entire retention interval below | Strictly between $1.3767320$ and $1.3767332$ |
| Ordinary critical FK4 | $2^{1/4}$ |

1. **$Q=1$, $g=4/3$.** Take zero-field critical Ising spins on the square lattice, and keep bonds between plus neighbors independently with any fixed probability

```math
       1-e^{-2J_c}<p\le 1,\qquad J_c=\tfrac12\log(1+\sqrt2).
```

   The constant is the same throughout this interval. In particular this includes the **actual dilute** one-state lattice gas of Eq. (8) of the [source](https://arxiv.org/abs/2511.10393), at its Ising critical endpoint, with its own FK bonds.
2. **$Q=4$, $g=1$, in the critical square-lattice FK representative.** Take the ordinary critical random-cluster measure with cluster weight 4 and bond probability $2/3$. This part uses the recent [Averous–Duminil-Copin–He–Lammers–Manolescu preprint, Theorem 1.2](https://arxiv.org/abs/2610.08507) as a theorem input. It does not identify an arbitrary nonzero vacancy fugacity with that model.

The effect on any fixed number of marked points in one component factors asymptotically into one multiplier for each point, in a relative-error sense made precise in (6). No positive lower bound on the multipliers in the scaling limit is required. The proof of equality given existence ends in §5. Section 6 establishes existence. Section 7 identifies the values using the imaginary DOZZ formula and gives a continuum statement for all simple CLE carpets. Section 8 gives a sufficient criterion for other dilute models. No universality transfer from a different lattice is used.

For the first identification set $`t_i=(1+\sigma_i)/2`$. At $Q=1$ the weight is proportional to

```math
 \exp\left(K\sum_{ij}t_i t_j+D\sum_i(1-t_i)\right).
```

On the regular square lattice this gives Ising coupling $K/4$ and field $K-D/2$. Thus $K=4J_c,\ D=2K$ gives the zero-field critical lattice gas. This is the usual tricritical $Q=1$ identification, see also [Bastiaansen and Knops, §§I–II](https://arxiv.org/abs/cond-mat/9610088). Conditional on the occupied sites, expanding each interaction gives the independent bond probability $1-e^{-K}$. It strictly exceeds the Ising Edwards–Sokal probability $`p_0=1-e^{-2J_c}`$. The proof below includes the step from fully connected plus domains to these randomly thinned domains. At $p_0$ the proof breaks down.

## 1. Geometric and probabilistic inputs

Let $G$ be the graph of **all** plus-neighbor edges in case 1, or the open FK graph in case 2. In case 1, $X$ is the independent retention of edges of $G$ at rate $p$. In case 2, $X=G$. A singleton terminal in case 1 must be plus. Distances for boxes $B_r(v)$ are in the maximum norm, rounded to lattice units. A circuit is a simple nearest-neighbor polygon of open edges, with the central box in its interior when a surrounding circuit is requested. Constants may depend on $p$, the fixed macroscopic geometry and the number of marks.

Here are the external results used in the proof, with the particular strengths needed.

* [Duminil-Copin, Sidoravicius and Tassion, Theorems 3–5 and property P5](https://arxiv.org/abs/1505.04159) give critical uniqueness, crossing bounds for fixed aspect rectangles with a fixed proportional buffer, uniformly in exterior wirings, and ratio mixing for critical square-lattice FK with $1\le q\le4$. We use $q=2,4$. We use the elementary FK spatial Markov rule, positive association and monotonicity in wiring, and the corresponding Ising facts. For FK these follow from the weight $v^{|E|}q^{k(E)}$, supermodularity of the component count, and the fact that the conditional odds of opening a bond are $v$ for already connected ends and $v/q$ otherwise. For Ising the positive pair couplings give the lattice FKG condition. Independent retention variables can be included in the order.
* The FK4 theorem above gives convergence of the free-domain medial loops to nested simple $\mathrm{CLE}_4$, in the curve topology of uniform approximation up to reparametrization, in both directions for macroscopic loops. We use no matching of multiplicities for this input.
* For case 1 we use [Köhler-Schindler and Lehmkuehler (KSL), arXiv v2](https://arxiv.org/abs/2209.12529v2), in particular Corollary 2.5, Theorem 2.6, Lemma 4.3 and the construction in §4.2, Theorem 4.2 and Remark 4.6. At FK weight 2 the convergence assumption there is a theorem. In a Jordan disk with plus boundary, the Ising loops with either resolution of alternating squares converge to the same nested simple $\mathrm{CLE}_3$, with one-to-one matching of macroscopic loops. The joint construction with colored FK loops and the **finite concatenations in Step 1 of the proof of Theorem 4.2** will be used explicitly in §4. The spin loop limit alone would not justify thinning. See also [Benoist and Hongler](https://arxiv.org/abs/1604.06975) for the spin limit, and [Duminil-Copin, Manolescu and Tassion (DMT), Theorem 7.5](https://arxiv.org/abs/2007.14707) for the macroscopic FK cluster chains.
* We use the large-disk construction and Möbius invariance of full-plane nested simple CLE from [Kemppainen and Werner, Theorem 1 and the full-plane construction](https://arxiv.org/abs/1402.2433).

The following consequences will be useful. Throughout, radial separation by a sufficiently large fixed factor provides the buffers in the crossing theorem.

**Uniform circuits.** Even under arbitrary exterior data, $X$ has a uniformly positive probability of crossing buffered rectangles of fixed shape and of surrounding a box in a buffered annulus of fixed proportions. For Ising, take the worst spin boundary, all minus. Sample FK-Ising with wired boundary, give the boundary cluster the minus sign and independent fair signs to interior clusters. This representation follows by expanding the Ising edge weight as a constant times $`1+(e^{2J_c}-1){\bf1}_{\sigma_i=\sigma_j}`$. Given spins, like-spin bonds are independent at $p_0$. Add independent bonds on remaining plus pairs with probability

```math
                    u=(p-p_0)/(1-p_0)>0.
```

One gets $X$. Ask for an FK crossing or circuit in the specified region, isolated from the boundary by a dual circuit in the buffer. The two conditions have probability bounded below by successive applications of the uniform crossing bounds on separated regions. A selected crossing cluster then gets plus with probability $1/2$. The same argument gives minus circuits in the spin model under all-plus boundary. For an annular trial one can isolate on both sides, or work in a fresh box with only its outside exposed. In FK4 the corresponding blocking circuits are dual-open circuits. Successive trials moving inward in disjoint annuli with buffers consequently give a failure probability at most $C(r/R)^c$ for no circuit between radii $r$ and $R$. For $X$-circuit existence this estimate also holds under conditioning on any increasing event, by FKG.

**Screening by a circuit.** An exposed $G$-circuit gives wired boundary for FK, or plus boundary for Ising, in its interior. Independent edge variables strictly inside retain their product law. The circuit can be exposed without examining its strict interior. For bonds, explore the closed dual edges reachable from the outside of the search annulus. An unreached central hole has open edge boundary from which one takes a surrounding simple circuit. For sites use the exterior minus exploration with diagonal steps allowed, testing the neighboring sites to find its plus frontier. The nearest-neighbor plus boundary around the central hole contains a simple surrounding circuit. In either description one can start with the outside declared reached, stop at the inner cutoff on failure and use a circuit strictly inside the outer cutoff on success. The explored exterior is connected to the outside by paths that cannot cross the protecting circuit. Only frontier variables on or outside it need be tested. Equivalently one traces the outermost surrounding open circuit, resolving any repeated vertices by retaining the loop around the center. Buffers allow one lattice spacing for these conventions.

For an increasing event $A$ supported in $B_r$ this gives

```math
             c\,\mathbb P(A)\le \mathbb P(A\mid \text{outside }B_{8r})
                   \le C\,\mathbb P(A).                         \tag{1}
```

Indeed the least boundary law in $B_{8r}$ has probability at least $c$ of such a circuit between $2r$ and $4r$. Its conditional law inside the exposed circuit dominates the restriction there of even the greatest boundary law on $B_{8r}$, by the maximal boundary on the circuit. This compares the least and greatest probabilities. The same argument works with any adequate fixed buffer. We use (1) also under exterior specifications in a larger box, and for increasing events involving independent retention bits.

For later localization, two laws with different remote boundary data can be coupled to coincide in a central box except with probability $C(r/R)^c$. Use a common lower sample with the least boundary at each fresh scale and reveal a protecting circuit from outside inward, as detailed in §2. For an event involving paths from a fixed bounded rescaled region, possible excursions to distance $L$ can be discarded at a cost tending to zero as $L\to\infty$, uniformly in fine mesh, by the blocking circuits. These two observations justify passing local statements between the plane and arbitrarily large disks with free FK or plus Ising boundary.

## 2. A relative estimate at one mark

Write $F_I$ for the event of common $G$-connectivity. More generally a terminal may be a set, in which case one $G$-component must meet each set. For a mark $v$ let $H_k(s)$ be the event of $k$ edge-disjoint $X$-paths from $v$ to the boundary of $B_s(v)$ inside the box, $k=1,2$. End vertices need not be distinct. Write $`h_k(s)=\mathbb P(H_k(s))`$ and $`\pi(s)=\mathbb P(v\leftrightarrow_G\partial B_s)`$.

Let all the other terminals be outside $B_R(v)$, and allow extra increasing tests supported outside $B_R$ such as $H_k$ at previously treated marks. Denote the event of common connectivity and the extra tests by $E$. There must be at least one other terminal. Consider either of two replacements, giving $E'\subset E$.

* The terminal is $v$ and we impose $H_k(s)$ as well.
* The terminal is a set $T$ containing $B_{a s}(v)$ and contained in $B_s(v)$ for fixed $`a>0`$. We replace it by $v$.

For two different choices of the other terminals and tests, keeping the local replacement identical, the two numbers $\mathbb P(E')/\mathbb P(E)$ differ by a **relative** $O((s/R)^c)$, for $R/s$ sufficiently large. All conditionings used have positive probability. Here and below exponents denoted by $`c>0`$ need not coincide.

First condition on any complete exterior of $B_{128s}$ compatible with $E$. Let $W$ denote $E$ with the entire box $B_{4s}$ forced open in $G$ (all plus for spins). This is increasing and depends only on the exterior of the smaller box, allowing for its incident edges. Conditional on the specified exterior of $B_{128s}$, write $w$ for its probability. In the two replacements, respectively, the probabilities are comparable as follows, uniformly in that exterior.

```math
\begin{array}{c|cc}
 & \mathbb P(E\mid\mathrm{ext}) & \mathbb P(E'\mid\mathrm{ext})\\ \hline
 v\text{ with additional test} & w\pi(s) & w h_k(s)\\
 T\text{ replaced by }v & w & w\pi(s)
\end{array}                                                     \tag{2}
```

For the upper bounds, the relevant local test is necessary, as is $W$. Condition outside a buffered smaller box and use (1), using a circuit between $s$ and $4s$ for this version of (1). For the lower bounds, add a $G$-circuit between $5s$ and $6s$ and a $G$-connection of the local terminal to distance $8s$. Each path from a distant terminal to the forced box has an unaffected segment to that circuit. For $T$ the local connection costs a constant by a rectangle crossing. For a point with the required arm to $s$, add a $G$-circuit between $s/3$ and $2s/3$ and a rectangle crossing from inside it to beyond $8s$. The arm intersects this circuit even if it is an $X$-arm. These extra events cost only fixed factors by FKG and the buffered bounds. Apply FKG to $W$ as well. This proves (2). The same reasoning with the trivial exterior gives the unconditional estimates.

Now couple the two conditional laws given their respective $E$. Work from the outside in, with a logarithmic number of buffered annuli between $R$ and $128s$. Expose the exterior data down to each fresh box. In that box each law before conditioning on its residual increasing event dominates the least boundary law. This domination can be implemented during a common adaptive exploration. Sample a third configuration with least boundary in the fresh box. At each variable queried by its outside-in exploration use one uniform number for all three conditional Bernoulli thresholds. The two upper probabilities are at least the lower one. Indeed after ordered partial revelations, boundary monotonicity applies to the unconditioned remaining laws, and the residual increasing event can only raise the probability by FKG. Adaptive choices use only previously revealed data. This sequential construction leaves the prescribed conditional law on the unrevealed coordinates of each sample given the joint history, by the chain rule. On a failed trial complete the exterior to the next fresh box, leaving its interior unexamined.

A surrounding circuit in the lower sample is present in both upper samples. Expose any remaining exterior variables up to this circuit. Since the conditioning is possible, the outside requirements are already met up to the circuit. Paths making detours inside can use the circuit instead. In both samples the remaining law is exactly the common maximal-boundary interior law conditioned on the local terminal reaching the circuit in $G$. We may now use identical interiors. In the second replacement the event being tested is that $v$ reaches this circuit. In the first it is the local $H_k(s)$.

The probability of no agreement by the last trial is $O((s/R)^c)$ by uniform circuits. On this failure expose the rest of the exterior down to $128s$. By (2) the remaining conditional test probabilities are at most a constant times $h_k(s)/\pi(s)$ or $\pi(s)$, respectively. These are also lower bounds up to constants on the unconditional test probabilities given $E$. This proves the claimed relative estimate. An additive coupling estimate alone could lose the entire backbone signal.

Two consequences will be used. With $d$ the smallest distance between marks, $s/d$ small and $I$ any of the three pairs or the triple, successive replacements give

```math
 \frac{\mathbb P(F_I\cap\bigcap_{i\in I}H_{k,i}(s))}{\mathbb P(F_I)}
       = \prod_{i\in I} a_{k,i}\,[1+O((s/d)^c)].               \tag{3}
```

For each $i$ choose as $a_{k,i}$ the conditional test probability with one fixed distant partner and no other tests, using the same choice for every $I$ containing $i$. In particular $`a_{k,i}\asymp h_k(s)/\pi(s)`$. Likewise if $W_I(T)$ denotes common $G$-connectivity of small terminal sets at the marks, then

```math
       {\cal R}(\mathbb P(F))={\cal R}(\mathbb P(W(T)))
                       [1+O((s/d)^c)].                         \tag{4}
```

Indeed the factor for each replacement of a set by a point occurs once above and twice under the square root below. Different sizes and off-center sets are allowed with the same fixed comparability $a$. The proof works with any fixed number of marks in (3).

## 3. Reduction to unconditioned macroscopic circuits

Use a fixed small $`\epsilon>0`$ and $s=\lfloor\epsilon N\rfloor$. Take two disjoint annular bands around each mark, both inside $B_s$, with a positive gap. Their inner radii and gaps are positive multiples of $N$. Choose the ratios of outer to inner radii large enough that, with probability at least $1-\eta$, all bands contain surrounding $X$-circuits. For example use bands with radii $`[s/(8M^2),s/(8M)]`$ and $`[s/(4M),s/4]`$, with $M$ large. This probability bound persists conditional on the numerator event of (3).

We need one geometric property for any such **fixed** bands. Call the following event bad. At two of the marks there exist two such circuits apiece, all in a common $G$-component. After removing zero or one $X$-edge off the circuits, the two circuits at either mark are still $X$-connected to one another but the two pairs are disconnected from each other. The required property is

```math
                         \mathbb P(\mathrm{bad})=o(1).          \tag{5}
```

We prove it separately below. It asks only about ordinary unconditioned configurations.

The event for these two marks can be tested outside the boxes strictly inside the innermost bands at those two marks. For use with more marks, require circuits in both bands at **every** mark, all $G$-connected, with the two circuits at each mark still joined in $X$ after the possible deletion and at least two groups separated. This smaller event is measurable outside tiny boxes at **all** marks. Indeed for each possible choice of the circuits one may erase their strict interiors for connectivity between the circuits. Any path through an interior can be replaced by a walk on the innermost polygon. An edge inside such a polygon cannot be needed for separation. Only the interiors of the innermost circuits are erased here.

The event defining $P^X_{k,I}$ implies $F_I$ and all $H_{k,i}(s)$ by edge Menger, or by the single-edge cut characterization. Conversely, on these latter events with all circuits present, every mark reaches both its circuits even after any one deletion if $k=2$, and without deletion if $k=1$. If the required connectivity fails, choose no deletion when already disconnected, otherwise choose a separating bridge. No bridge is on an open circuit. This gives precisely the exterior obstruction above.

To see why (5) suffices despite conditioning on rare events, take $r$ a sufficiently small fixed multiple of $N$ that $B_{8r}$ is inside each innermost band's hole. By (1), successively at the marks, the probability of the obstruction together with the tests is at most

```math
                   C\,o(1)\prod_{i\in I} h_k(r).
```

The numerator in (3) is at least $`c_\epsilon\prod_i h_k(s)`$ by FKG, adding $G$-circuits inside $s$ and connecting them by a finite network of rectangle crossings. Also $`h_k(s)\ge c_{r/s}h_k(r)`$. To extend the arms, put an $X$-circuit inside $r$ and cross from its inside to beyond $s$ in two disjoint strips. After deletion of any edge the mark still reaches the circuit, the circuit remains connected and at least one strip survives. This proves the two-arm extension, and the one-arm version needs just one strip. All costs are bounded by FKG and buffered crossings. Thus at fixed $\epsilon,M$ the obstruction costs a vanishing relative error. Send $N$ to infinity, then $\eta$ to zero. We obtain

```math
 \frac{P^X_{k,I}}{\mathbb P(F_I)}
       =\left(\prod_{i\in I}a_{k,i}\right)
           [1+O((s/d)^c)+o_{N\to\infty,\epsilon}(1)].           \tag{6}
```

In particular, after letting $\epsilon\downarrow0$,

```math
                   {\cal R}(P^X_k)/{\cal R}(\mathbb P(F))\longrightarrow 1.
                                                                    \tag{7}
```

No estimate summable over microscopic scales is being assumed.

## 4. Critical Ising with extra bonds above the FK probability

This section proves (5) in case 1. All lengths here are rescaled by $1/N$. We can work in an arbitrarily large fixed disk with plus boundary. Indeed first restrict the clusters meeting the bands by a minus circuit well outside the marks with probability arbitrarily close to one. Couple in a still larger disk as in §1. Retention bits in the coupled region may be shared. All chains used below can be taken a positive distance from the disk boundary.

Sample critical FK-Ising $\omega$ in the disk with wired boundary and color as in §1, now with the wired cluster plus. On plus pairs still closed in $\omega$, sprinkle independently at rate $u$. Interior $X$ thus has the specified conditional law given the spins. We distinguish $\omega$ from the dilute FK graph $X$. Paths on a wired boundary used in the representation may be realized by deterministic boundary links. The argument takes place in the interior.

### Repeated contacts

Here is the precise strengthening of the contact argument that we need. Suppose a bounded number of pairs of $\omega$-paths have been selected before sprinkling, possibly using the colored loops and the coupling to their continuum limits. For each pair both paths come within vanishing distance of the same point and extend a fixed distance away from it. Work in a compact interior region. If both are plus, then with probability tending to one they can be joined locally in $X$, even allowing deletion of **any one sprinkled edge**. The size of the neighborhood for the join may be prescribed arbitrarily small but fixed. Paths already intersecting locally require no sprinkling.

For clarity, KSL Lemma 4.3 is used in its annulus form. At a fixed outer radius $b$, with probability approaching one as $b'/b\downarrow0$, uniformly over centers with the doubled ball inside the domain, any two crossing FK pieces of the annulus from $b'$ to $b$ either connect there or have nearest-neighbor contact there. This is the six-arm estimate in the proof of that lemma. A pair of disjoint crossing components without contact has two dual separating arms on each side of the primal pair, of type $100100$. Covering centers at spacing $b'$ and using KSL Corollary 2.5 costs $O((b')^{-2}(b'/b)^{2+\beta})$ at fixed domain size, $`\beta>0`$. Thus the assertion is local to the annulus, with harmless buffers. Equivalently, in a sector between the two open crossings the absence of a contact precludes a joining path costing at most one closed edge, which gives two dual barriers by planar duality.

Choose $l$ disjoint nested annuli within the proposed neighborhood. Choose each next inner radius small enough for the total failure probability to be arbitrarily small, then take the mesh small enough to cross all of them. Unless there is an FK join, this gives $l$ distinct contact edges between the two pieces, including their FK extensions in the neighborhood. The edges are selected before sprinkling. The probability of fewer than two successes is

```math
                     (1-u)^l+l u(1-u)^{l-1}.
```

This tends to zero, also for $u=1$. The union bound over the selected pairs proves the assertion. A tight random number of choices and a random positive reach cause no change, by first truncating their number and bounding the reach below outside a set of arbitrarily small probability. This use of finitely many joins avoids a union bound over all microscopic bonds.

### Two protecting paths along an Ising interface

Resolve alternating spin squares so that plus connectivity is nearest-neighbor and minus connectivity allows diagonals. Equivalently thicken spin sites into tiles and connect the minus corners through a small neighborhood of an ambiguous face center. Each unlike edge crosses one spin loop, and a nearest-neighbor same-sign path crosses none. Use the coupled convergence in KSL §4.2 and Remark 4.6. We record carefully how the following fact follows from their construction.

For any fixed lower diameter, for each macroscopic spin loop converging to a Jordan loop $\eta$ there are, with probability tending to one, a plus circuit and a minus circuit arbitrarily close to $\eta$, both surrounding a chosen point strictly inside $\eta$. The plus circuit uses $X$ and may be chosen even after deleting any one sprinkled edge. The minus circuit needs only nearest-neighbor minus paths. Here closeness means containment in a prescribed thin neighborhood, and we may let its width tend to zero by a diagonal choice.

Indeed the continuum input, prior to discretization, is the two approximations in Step 1 of the proof of KSL Theorem 4.2, using Proposition 2.12, Corollary 2.14 and Lemma 4.5 there. On each side there is a closed concatenation winding around the chosen point, contained in the prescribed neighborhood, made of **finitely many arcs of FK cluster boundaries of the appropriate color**. The interior approximation uses boundaries of fillings, converted to arcs by Lemma 4.5. The exterior approximation uses the parent boundary as well, including inner boundaries of the parent FK cluster when appropriate. In the wired construction of KSL Remark 4.6 and Theorem 2.11 the initial parent boundaries are precisely the inner boundaries of the wired cluster. All spin loops under consideration are interior since the limit is nested $\mathrm{CLE}_3$. Shrink the neighborhood to stay in the disk and avoid the chosen point.

Each nonconstant arc lifts to an open FK walk of that color with the same traversal up to vanishing error. This follows from the colored loop coupling and the FK thickening of KSL §2.4. One follows the incident primal vertices along the boundary, changing vertices across an open bond and otherwise staying put. Delete constant pieces. At a join, take small terminal portions of the two arcs near the join, each running from the join to a positive distance in the chosen neighborhood. The corresponding discrete walks enter the same arbitrarily small ball and extend out of it. Apply repeated contacts to these portions for plus, and use a nearest-neighbor contact for minus. One can trim at the contacts, since the discarded terminal portions and connecting walks lie in a small ball disjoint from the winding point. This preserves winding. The resulting closed walk contains a simple circuit surrounding the point, by splitting at repeated vertices. All the choices of arcs and of candidate contacts precede sprinkling. For fixed accuracy the number is tight by local finiteness and the finite concatenation property. These arguments can be made along any subsequence by taking a further almost surely convergent coupling, first fixing the approximation accuracy, then using the contact estimate, and finally taking a diagonal subsequence.

We explain why these circuits really are on the indicated sides of the discrete spin loop $\eta_N$. The two disjoint circuits both surround the interior point, so are nested. There is a spin loop separating them since they have opposite signs. To see this, the complementary regions of disjoint spin loops form a tree under adjacency across loops. Any edge on the tree path between the two containing regions separates the circuits. Each separating loop stays between them. As the neighborhoods shrink, it is macroscopic and must converge to $\eta$. In detail, a Jordan curve has arbitrarily narrow annular neighborhoods by the Jordan–Schoenflies theorem. Between two essential circuits in such a neighborhood the entire intervening annulus stays there. A limiting simple loop in the trace of $\eta$ must be $\eta$ itself. By the one-to-one matching in KSL's $d_L$ topology there is just one such spin loop, $\eta_N$. Its locally plus side is the side toward the plus circuit, by the change of sign across the single separating loop. In particular any point on that side remaining a positive distance from $\eta$ lies across the plus circuit from $\eta_N$, for all sufficiently fine meshes. This last conclusion follows by the same shrinking annulus argument. Merely knowing Hausdorff proximity of the two sets of interfaces would not give this step.

### Excluding a separation

If a bad configuration occurs, choose witnessing circuits and the zero or one deleted edge by a fixed ordering using **only spins and $X$**. We may restrict to the localization event above so any necessary separating edge is interior. Given spins and $X$, each retained interior plus edge belongs to $\omega$ with probability $p_0/p$. Hence with conditional probability at least $`1-p_0/p>0`$ the deletion, if any, is of a sprinkled edge. It suffices to exclude bad configurations with this latter property up to probability $o(1)$. We do not condition the estimates on the occurrence of bad configurations.

Let $A,B$ be the two distinct components in the remaining $X$-graph containing the two pairs of circuits. We first find an unlike edge $xy$ with the following properties.

* $x\in A$, and $y$ has a nearest-neighbor lattice path to $B$ avoiding $A$, with no spin restriction on this path.
* Both endpoints belong to FK-Ising pieces of macroscopic diameter.

To construct it, join the insides of the two fixed central boxes by a nearest-neighbor walk made of a bounded number of macroscopic FK pieces with single contact steps in between. This is a direct application of DMT Theorem 7.5. Use a narrow horizontal and a narrow vertical rectangle with a square overlap at a bend, extending each past the overlap so the two long crossings intersect. The ends lie inside the respective central boxes. A straight strip suffices for aligned centers. Widths can be fixed small positive constants. For any prescribed error, the number of clusters is bounded by some $K$ and their diameters are at least some $`\alpha>0`$, with probability at least one minus that error for fine mesh. The full-plane estimate applies in the disk by FK ratio mixing on a box containing the strips with a buffer. At an intersection one can truncate paths without losing membership of the contact endpoints in their original large clusters. Fix these choices using $\omega$ alone. The walk hits both $A$ and $B$ since it crosses their surrounding polygons. For every consecutive pair of plus pieces the repeated-contact estimate ensures they belong to the same surviving $X$-component, even if the original contact bond was the one deleted. Take the last exit from $A$ before a subsequent visit to $B$. It cannot be along a plus FK edge, nor between two plus pieces. This gives the desired $xy$, with $y$ minus. The error can be made arbitrarily small.

The spin loop crossing $xy$ separates the two large monochromatic FK pieces, so has diameter bounded below since it encloses at least one of them. The full plus connectivity in $G$ puts $A$ and $B$ on its plus side. Take a subsequential limit $\eta$ of that loop under the matching above. Each of $A,B$ contains a point staying a positive distance from $\eta$ along a further subsequence. Indeed each contains **two** surrounding polygons in bands separated by a fixed gap. If both approached the trace uniformly, their compact subsequential limits would be subsets of the Jordan curve, each separating its center from infinity. Separation persists because any compact escape path avoiding the limit would eventually avoid the polygons. No proper compact subset of a Jordan curve separates the plane, by Schoenflies. Both limits would therefore equal $\eta$, impossible across the gap.

Let $L$ be the protecting plus circuit for this interface after the allowed deletion. The point $x$ is on $L$ or can reach the spin interface along the edge toward $y$ without meeting $L$. A path in $A$ from $x$ to its point away from $\eta$ must therefore meet $L$. Thus $L\subset A$. But $y$ is on the interface side of $L$, and $B$ reaches the opposite side. The lattice path from $y$ to $B$ avoiding $A$, continued inside $B$ if necessary, would have to cross $L$. This is impossible on the planar lattice. The subsequence argument rules out any positive limiting probability, proving (5). In particular this comparison handles the additional FK thinning in the one-state lattice gas.

## 5. Critical FK4

Localize as before, using a dual circuit and then a larger free disk. A separating bridge $e$ between the two pairs of circuits would split its open component into two pieces each of diameter bounded below in rescaled units. Thicken the embedded graph into vertex squares and thin edge strips, equivalent to the usual rounded medial representation up to $O(1/N)$ in the curve metric. With $e$ absent, the strip would attach to one boundary loop of each of two distinct thickened components. Each selected boundary has macroscopic diameter. An outer boundary spans its own component. An inner boundary bounds a hole containing the entire other component, since the bridge approaches through that hole. Reinserting the strip splices these two loops into one. The two sides at the middle of the strip are $O(1/N)$ apart but **both** arcs of this one loop between them have macroscopic diameter.

This contradicts convergence to simple $\mathrm{CLE}_4$ loops. In an almost surely converging coupling, local finiteness allows a further subsequence approximating a single macroscopic limit loop. Parametrize the approximations uniformly close to this loop. Limit parameters of the two near points would have to coincide by injectivity on the circle. One of the two arcs would then have vanishing diameter by uniform continuity. This uses only approximation of each discrete loop by a continuum loop. It avoids any inference about the expected number of pivotal edges from a marginal four-arm exponent. This proves (5) and hence (7) for FK4.

## 6. Existence and independence of shape

We include the limit argument to avoid assuming a lattice formula for the FK constant. Let $D_i$ be small disjoint open disks with each marked point in its disk. Assume each disk contains a concentric-at-the-mark disk of radius $a t$ and is contained in one of radius $t$, $`a>0`$ fixed. Use $t$ much smaller than the minimum separation. For nested full-plane $\mathrm{CLE}_\kappa$, $\kappa=3,4$ respectively, let $U_I$ be the probability that **no loop separates two of the disks indexed by $I$**, meaning that the two open disks lie on opposite sides of the loop without it entering either. No restriction is imposed on intersections with the other disks.

We show that for the vertex sets $T_i$ cut out by these disks on the rescaled lattice,

```math
       \mathbb P(W_I(T))=\tfrac12 U_I\,[1+O(t^c)]+o_N(1)          \tag{8}
```

at fixed disks as $N\to\infty$. The $O$ term is a two-sided error bound, with constants uniform as $t\downarrow0$ for fixed geometry and $a$. All the $U_I$ are positive at fixed disks, for instance by buffered rectangle crossings joining them. We give details since unsigned loops do not by themselves encode a preference for a bond type or spin sign.

**Unsigned test.** In a large disk use FK primal and dual regions, or plus nearest-neighbor and minus diagonal-allowed regions of the spin configuration. Use the corresponding disjoint, rounded interface loops. For open test disks, the collection of region vertices they meet in the adjacency tree of the loops is a connected subtree for each disk. Indeed crossing from one region to another visits every intermediate region. Two subtrees are disjoint precisely if some tree edge separates them, equivalently some loop separates the disks. Pairwise intersecting subtrees of a tree have a common vertex. Root the tree and take the deepest among the respective closest vertices to the root. On a root path to any pairwise intersection this deepest vertex belongs also to the other subtree. Thus the unsigned test is the union of the two events that one region of the specified type meets all disks. Here regions mean open components between the rounded loops. Their incidences with test disks agree with vertex incidences up to shrinking or enlarging every radius by $C/N$, by the tile or edge-strip construction. Those upper and lower comparisons suffice.

At fixed test disks the unsigned probabilities converge to $U_I$, also with radii perturbed by $O(1/N)$. In a fixed large domain only loops of diameter bounded below can enclose a test disk, and the decision is stable under uniform curve convergence unless the minimum distance from a loop to a disk center equals its radius. Away from equality, disjointness from the disk and the winding of a disjoint loop about its center are stable. One can first choose generic radii for a countable exhaustion by large domains, since for a countable family of random loops almost every radius avoids ties almost surely. Pass to the plane by the localization of §1 and the large-disk CLE construction. For example, a loop relevant to separation must meet a path between two centers. Loops meeting that bounded region and going arbitrarily far are excluded with arbitrarily high probability by successive surrounding circuits in the lattice, and by surrounding nested CLE loops in the plane. In the full-plane limit **every** fixed positive radius avoids ties almost surely. The probability of a tie is independent of radius by scale invariance about the center, and vanishes almost everywhere by countability. Squeezing between slightly smaller and larger generic disks proves the assertion for all fixed radii. The unsigned test does not need multiplicities in the loop convergence.

**Choice of type.** For FK4 the full-plane dual graph has the primal law translated by half a mesh in both coordinates, by self-duality and uniqueness. For Ising, spin flip exchanges signs. The use of diagonal steps for one sign changes the fixed-disk probabilities by $o_N(1)$. Here is a justification of the last assertion, including the parity issue. In a fixed disk with plus boundary the two resolutions have the same limiting loops with macroscopic multiplicities matched, by KSL Remark 4.6. Label the exterior region plus and alternate the labels with nesting. In the finite nesting tree keep loops of diameter above a sufficiently small fixed cutoff, smaller than each test radius and the distances between disks, chosen to avoid a diameter atom. Their nesting is stable since the limiting loops are simple and disjoint. For generic radii the retained regions meeting each test disk are determined by the retained loops it crosses and, if none, by the location of its center. Erasing the remaining loops does not change which **common** region labels occur. Indeed each removed outermost small loop encloses too little to contain a test disk or to meet two disks. If a disk meets its inside it also meets the immediate exterior region. A region entirely inside such a loop cannot be common. Hence the signed common-region tests have the same limit for the two resolutions. Approximation of vertex tests by slightly smaller and larger disks, followed by localization, gives the claim. More explicitly one may squeeze the two monotone vertex tests using generic radii first. A possible discrepancy in the plane is bounded by the probability of a macroscopic loop becoming tangent to a test disk in the shrinking interval, which tends to zero by the full-plane no-tie property. The same reasoning allows $O(1/N)$ radius changes.

Lastly, conditional on the positive-type vertex event, the probability that the opposite type also connects all disks is $O(t^c)$. Indeed the opposite connection precludes a primal circuit, or a nearest-neighbor plus circuit, between the first disk and the other disks. Absence costs $O(t^c)$ even under the positive conditioning by FKG. In the spin case a diagonal minus path cannot cross a nearest-neighbor plus polygon. These estimates are unchanged by a bounded number of mesh steps of slack.

For precision let $w$ be the positive-type vertex probability. Use disks shrunk by a sufficiently large multiple of $1/N$ in the unsigned test. Each of its two alternatives costs at most $w+o_N(1)$ by the comparisons just proved, including the dual translation. With enlarged disks the union contains the two vertex tests (translate the dual test disks if needed), each of probability $w+o_N(1)$, with overlap at most $O(t^c)w+o_N(1)$. Thus $`U_I\le 2w+o_N(1)`$ and $`U_I\ge(2-O(t^c))w-o_N(1)`$, as asserted in (8).

Apply (4) with $s$ of order $tN$ and then (8). At every sufficiently small fixed $t$,

```math
 \limsup_{N\to\infty}
 \left|\log{\cal R}(\mathbb P(F))-
        \log\!\left(\sqrt2\,\frac{U_{123}}{\sqrt{U_{12}U_{13}U_{23}}}\right)\right|
                 \le C t^c .                                    \tag{9}
```

This bounds the log ratios at one fixed small $t$ and makes their limiting oscillation zero as $t\downarrow0$. This proves existence and strict positivity. A Möbius map carrying one ordered triple to another takes the small disks to disks with the allowed comparability about the new marks, even though their centers may move. The unsigned tests are identical in law by full-plane CLE invariance, since separation is a spherical property. Apply (9) to the original and image disks and send $t$ to zero. This proves independence of the triple. Equation (7) finishes the theorem.

## 7. Identification with the CLE structure constant

This additional step uses [Miller and Yuan, Theorem 1.2(iii) in **v2**](https://arxiv.org/abs/2604.13845v2), including the simple-loop range in that version. It is not needed for (7) or existence. In the normalization of [Ang, Cai, Sun and Wu (ACSW), Eqs. (1.6)–(1.8), Lemma 1.3 and Theorem 1.4](https://arxiv.org/abs/2107.01788v4), the common value in each case is

```math
       R_*=\sqrt2\,R_{\rm cluster}(\kappa)
           =\sqrt2\,C_b^{\rm ImDOZZ}(\alpha,\alpha,\alpha),
 \qquad b=2/\sqrt\kappa,\qquad \alpha=1/(4b)-b/2,
 \quad \kappa=3,\ 4\ \text{respectively}.                      \tag{10}
```

Write $x=(8-\kappa)(3\kappa-8)/(32\kappa)$ and $D_f=2-x$. For each full-plane loop take its closed carpet $K$, the closed interior with the open interiors of its immediate children removed. Let $\mu_K$ denote the natural carpet measure. In this section the disks have common radius $t$ and centers $z_i$. For $m=2,3$, let $`J_t(z_1,\ldots,z_m)`$ be the indicator of the unsigned test in §6. Its expectation is $U_m(t,\mathbf z)$.

**Integrating the unsigned test.** For pairwise separated small closed squares $V_i$ with nonempty interiors, put $`V=\prod_i V_i`$ and

```math
                      Z_t=t^{-mx}\int_V J_t(\mathbf z)\,d\mathbf z .
```

Almost surely,

```math
               Z_t\longrightarrow c_0^m\sum_K\prod_i\mu_K(V_i) . \tag{11}
```

Here $`c_0>0`$ depends only on the CLE parameter and the normalization of the measures. We give details to distinguish the probability of a union from the expected number of common carpets.

Choose a loop enclosing a neighborhood of all the squares. The tree argument of §6, truncating below the disk radius, says that the test holds precisely when some one carpet meets every disk, up to tangencies of zero integration volume. Indeed if a disk entering a retained region enters an omitted child, the disk cannot fit inside that child and also meets its boundary. Only finitely many carpets can contribute for all sufficiently small $t$, by the positive separations and local finiteness inside the enclosing loop. The full-plane use of the content theorem follows by the nesting Markov property inside successively larger enclosing loops, or by the large-disk coupling of §1 on each bounded window containing the entire loops in question. The content theorem applies to **interior** carpets of a nested ensemble as well. It gives the weak local convergence

```math
      t^{-x}{\bf1}_{\{\mathrm{dist}(z,K)<t\}}\,d^2 z
                           \longrightarrow c_0\mu_K(dz).
```

Indeed the difference between measuring the neighborhood of $K\cap V_i$ and restricting the neighborhood to $V_i$ is bounded in area by a boundary strip of order $t$, negligible after multiplication by $t^{-x}$. Apply the same argument on dyadic squares. The measures charge neither square boundaries nor individual loop traces. For the latter, use the upper mass bound of Miller–Yuan Proposition 1.4 and the dimension $`1+\kappa/8<D_f`$ of simple CLE loops, from their local SLE description and [Beffara's dimension theorem](https://arxiv.org/abs/math/0211322). Specifically apply the mass bound on dyadic radii with loss smaller than the dimension gap and then cover the lower-dimensional set. Distinct carpets are disjoint or intersect only along a loop. The normalized volume in $V_i$ within $t$ of both carpets thus tends to zero, by bounding it first with a fixed closed neighborhood of the second carpet and using weak convergence for the first. This removes all multiple counts in the finite sum and proves (11).

**Control of expectations.** We supply a uniform integrability argument because almost sure content convergence alone would not justify the calculation. Shrink the test squares if necessary, so their diameters are much smaller than their mutual separations. We claim

```math
                         \mathbb E Z_t^2\le C_V(\mathbb E Z_t)^2 . \tag{12}
```

Work first on the rescaled lattice with mesh much smaller than $t$, with lengths below in macroscopic units. The two possible types are primal and dual for FK4, or plus nearest-neighbor and minus diagonal-allowed for Ising. For either type let $\lambda(r,R)$ denote the probability of an arm of that type across concentric square radii $r,R$ up to rounding. Fix $R$ much larger than the diameters of $V_i$ and much smaller than their separations. All radii may be changed by fixed factors at bounded cost. In fact

```math
 \lambda(t,R)\asymp \lambda(t,r)\lambda(r,R),\qquad
 \lambda(r,R)\ge c r/R,\qquad t\le r\le R .
```

For the upper product bound use (1) on radially separated arm pieces. For the lower bound extend the inner arm past $2r$, start the outer arm inside $r$, and insert a surrounding circuit between them. Fixed-factor extensions follow by a circuit inside the end of the original arm and a fixed-shape crossing extending past that end, using positive association in the direction of the chosen type. At the inner end use a circuit just outside the starting box and a strip from the smaller box through the circuit. For the minus type nearest-neighbor circuits suffice, since diagonal steps cannot jump across their edges. Radii within constant factors are covered directly by buffered crossings. For the linear lower bound take a positive-probability crossing of a rectangle of length $4R$ and width $R$. A path crosses the middle line in one of $O(R/r)$ boxes of radius $r$. From that box it has an arm to distance $R$. Apply a union bound and translation invariance. For either type (1) holds by duality or by spin reversal and the same screening proof.

Put $L=\max_{\rm types}\lambda(t,R)$. At every tuple in $V$ the lattice unsigned probability is at least $c L^m$ by joining the arms of the maximizing type using surrounding circuits and fixed rectangles, shrinking the start boxes by a constant to fit in the disks. For two tuples $\mathbf z,\mathbf w\in V$, put $`r_i=\max(t,|z_i-w_i|)`$. Their joint unsigned probability is at most

```math
                          C L^{2m}\prod_{i=1}^m (R/r_i).          \tag{13}
```

To see this, choose the type for each tuple, say $a,b$. At each $i$ with $r_i$ large compared with $t$, require the two inner arms to radius $r_i/100$ and an outer arm of type $a$ from $4r_i$ to $R$ about $z_i$. These necessary events have separated supports. By successive use of (1), including for opposite types, they cost at most a constant times

```math
 \lambda_a(t,r_i)\lambda_b(t,r_i)\lambda_a(r_i,R)
    \ \le\ C \lambda_a(t,R)\lambda_b(t,R)/\lambda_b(r_i,R).
```

For $r_i=O(t)$ use just the single arm to $R$ and $L\ge c t/R$. Products over $i$ are valid up to constants by the separated buffers, then sum over the four type choices. The tile errors can be absorbed by fixed factors. This proves (13).

Integrating gives the asserted relative second moment bound since $|z-w|^{-1}$ is locally integrable in the plane. For fixed $t$ pass to CLE by the joint unsigned test convergence from §6, which follows by applying the same no-tie argument to finitely many tests, and bounded convergence under the integrals. This proves (12) without assuming power-law lattice asymptotics. By (11) the $Z_t$ are tight as $t\downarrow0$. If the means diverged on a subsequence, (12) and Paley–Zygmund at half the mean would contradict tightness. Thus the second moments are bounded, and (11) passes to expectations. In the notation of ACSW,

```math
       \lim_{t\downarrow0} t^{-mx}\int_V U_m(t,\mathbf z)\,d\mathbf z
                         = c_0^m\int_V G_m^{\rm cluster}(\mathbf z)\,d\mathbf z .
                                                                    \tag{14}
```

**Pointwise ratios.** For two equal disks the unsigned probability is a nondecreasing function of $`t/|z_1-z_2|`$ by similarity invariance. Thus (14) implies $`t^{-2x}U_2\to c_0^2 G_2^{\rm cluster}`$ pointwise. For a given distance squeeze the value by averages on pairs of squares with all distances just above and just below it, then use continuity of $G_2^{\rm cluster}$. The same squeeze gives local boundedness away from collisions. By (9) and existence, $`U_3/\sqrt{\prod U_2}\to R_*/\sqrt2`$ pointwise, where $`R_*`$ is the common lattice ratio. The triple integrands after scaling are locally bounded as well, by the one-tuple arm upper bound $C L^3$ and the pair lower bound $c L^2$ used above, passed to the limit at fixed $t$. Dominated convergence in (14) for $m=3$ now gives

```math
 G_3^{\rm cluster}=(R_*/\sqrt2)\sqrt{\prod G_2^{\rm cluster}} .
```

Both sides are continuous off the diagonals. ACSW Theorem 1.4 proves (10).

### The continuum mechanism beyond the two lattice cases

There is a deterministic fact for every simple CLE carpet, including all $`8/3<\kappa\le4`$. Removing any one point leaves it path connected. Indeed take two remaining points and a path in the closed parent Jordan disk avoiding the removed point, possible by Schoenflies. For each component interval of the times in a child hole replace that excursion by a boundary arc with the same ends, avoiding the removed point. For coincident ends use a constant. The child boundaries are disjoint and lie in the carpet. These replacements are continuous even at accumulation times. For distinct holes the diameters tend to zero by local finiteness. For repeated visits to a fixed hole use the shorter arc in a circle parametrization whenever it avoids the removed point. As the excursion lengths go to zero the endpoints approach each other and stay uniformly away from the removed point by compactness of the original path. Uniform continuity of the Jordan parametrization and its inverse then makes the replacement diameters tend to zero.

Consequently a continuum rule retaining points connected within their carpet despite any one point cut leaves the natural-measure Green functions unchanged. If the two alternating types are assigned by a fair initial choice of parity, keeping just one type multiplies every common-carpet Green function by $1/2$. Its normalized constant is $\sqrt2 R_{\rm cluster}(4/g)$ throughout $`1\le g<3/2`$. This continuum statement alone does not commute microscopic bridge deletion with the scaling limit. Equations (3)–(7) are what resolve the local normalization issue in the lattice cases proved here.

### A positive integral and sharp endpoint checks

Denote the single-type **continuum** prediction by $R_{\rm C}(g)$. Its analytic continuation from the simple CLE range has the following properties.

```math
 \begin{split}
 R_{\rm C}(1)&=2^{1/4},\qquad R_{\rm C}(3/2)=\sqrt2,\\
 R_{\rm C}(g)&\text{ is strictly increasing for }1\le g\le3/2,\\
 R_{\rm C}(g)&=\sqrt2\left[1-\frac{3Q}{8\pi^2}
     \sum_{j\ge0}\left((3j+1)^{-2}-(3j+2)^{-2}\right)+O(Q^{3/2})\right]
           \quad(Q\downarrow0).
 \end{split}                                                     \tag{15}
```

To verify this, use ACSW Eq. (1.2), or equivalently [the source's Eqs. (A.9) and (A.12)–(A.16)](https://arxiv.org/abs/2511.10393v2). In the latter convention the charge is $-\alpha$ of (10). Put $b=\sqrt g$. In $\log(R_{\rm C}^2/2)$ the six log-Upsilon terms, with the normalization at zero charge included, have arguments $z$ and coefficients $w$ given by

```math
\begin{aligned}
 b z&=((2g+1)/4,(2g-1)/4,1/2,g-1/2,g,2g-1),\\
 w&=(6,2,-3,-3,-3,1).
\end{aligned}
```

All arguments stay strictly between $0$ and $b+b^{-1}$. With $f=|g+1-2bz|$ componentwise we have

```math
 f=(1/2,3/2,g,2-g,g-1,3(g-1)),\qquad
                 \sum w_i=\sum w_i f_i^2=0.
```

In the log-Upsilon integral put the integration variable equal to $2by$. The quadratic terms cancel, so the result is

```math
 -\log(R_{\rm C}^2/2)
  =\int_0^\infty \frac{\sum_i w_i\cosh(f_i y)}
                         {2\sinh(gy)\sinh y}\,\frac{dy}{y}
  =\int_0^\infty \frac{2(A-B)^2(2A+B)}
                         {\sinh(gy)\sinh y}\,\frac{dy}{y},          \tag{16}
```

where $A=\cosh(y/2)$ and $B=\cosh((g-1)y)$. The second identity follows by the double and triple angle formulas. The numerator decreases as $B$ increases to $A$ and the denominator increases in $g$. The integrand vanishes at $g=3/2$. At $g=1$ the factor multiplying $dy/y$ becomes
$\tfrac12(\mathrm{sech}^2(y/4)-\mathrm{sech}^2(y/2))$.
Integrating with lower and upper cutoffs and rescaling gives $\tfrac12\log2$. This proves the endpoint values and monotonicity.

For $\delta=3/2-g$, Taylor expansion in (16) gives the coefficient of $\delta^2$ as

```math
       3\int_0^\infty y\,\frac{\sinh(y/2)}{\sinh(3y/2)}\,dy
       =3\sum_{j\ge0}\left((3j+1)^{-2}-(3j+2)^{-2}\right).
```

The last step expands $(e^{-y}-e^{-2y})/(1-e^{-3y})$. Differentiation up to order three is justified by an $O(y)$ bound at zero and a polynomial times $e^{-y/2}$ at infinity for the integrands including $1/y$, uniformly on this interval. Since $Q=4\sin^2(\pi\delta)$, this yields (15).

**Rational enclosures.** Expanding the two reciprocal hyperbolic sines and integrating the cosh series in (16) gives

```math
 \log(R_{\rm C}^2/2)
       =-\sum_{m,n\ge0}\sum_{k\ge2}
         \frac{\sum_i w_i f_i^{2k}}{k\,[(2m+1)g+2n+1]^{2k}}.     \tag{17}
```

The constant and quadratic terms have already canceled. At shell $j=m+n+1$ there are $j$ terms, each squared frequency ratio at most $q/j^2$ with $q=9/16$. This gives absolute convergence and bounds the combined error for $j\le N$, $k\le K$ by

```math
         \frac{18 q^2}{4(1-q)N^2}
            +\frac{36 q^{K+1}}{(K+1)(1-q)} .
```

Indeed use $`\sum_{j>N}j^{-3}\le1/(2N^2)`$ for the first term and $\sum_{j\ge1}j^{-2K-1}\le2$ for the second. The verifier groups equal decay rates for rational $g$, floors each grouped summand in units of $10^{-22}$ and adds one such unit per summand for the upper bound. It uses $N=2048,\ K=48$ and compares to rational candidate bounds by the odd series for $2\mathrm{atanh}((y-1)/(y+1))=\log y$, with a geometric remainder. At $g=3/2$ the weighted terms cancel identically. In particular

```math
                   1.3767320<R_{\rm C}(4/3)<1.3767332 .
```

This checks the normalization against the source's Table I independently of its numerical implementation.

## 8. What the argument gives elsewhere

For the nearest-neighbor dilute FK lattice gas at $Q\ge1$, a sufficient set of conditions for (7) with $G=X$ is as follows.

1. Buffered open crossings of fixed aspect ratio have positive uniform lower bounds under arbitrary boundary data.
2. Macroscopic bridges between the fixed surrounding circuits in §3 disappear in probability. It suffices that there are also uniform buffered blocking circuits and that the medial loops in large fixed free disks are tight with only locally finite simple subsequential limits in the curve topology of §5.

Indeed in the joint representation by occupied vertices $S$ and open bonds $E\subseteq E(S)$ the weight is proportional to

```math
                    e^{-D|S|}(e^K-1)^{|E|}Q^{|S|-\mathrm{rank}(E)}.
```

The graphic rank is submodular and the feasible pairs are closed under coordinatewise meet and join. This gives the FKG lattice condition, including after fixing coordinates. Exterior occupied vertices connected outside induce the usual wirings. An open polygon fixes all its vertices occupied and wired together, exactly the maximal boundary for its interior. In the exploration one can query bonds first, summing over unspecified vertices. The lattice condition is preserved under marginalization, or one can condition on all the ordered external data and use FKG directly. Thus §§1–3 apply, and the stronger loop condition implies the second condition by §5. In a dilute configuration the unoccupied sites may be treated as isolated vertices for drawing the bond loops. This conditional result does not require a magnetic exponent or a rate for four-arm decay.

In the usual proposed continuum description $\kappa=4/g$ lies in $(8/3,4]$ before the zero-state limit. Simple interfaces explain why a bridge separating two macroscopic pieces would be exceptional. The remaining microscopic losses may be substantial. Equation (3) explains why they cancel in the normalized three-point function. Equal fractal dimensions alone would leave the three-point amplitude undetermined. A common random gate of probability $b$ multiplying every connectivity probability by $b$ would preserve the exponents but change the ratio by $b^{-1/2}$.

[Table I and §§II–IV of the source](https://arxiv.org/abs/2511.10393v2) report fits on the hexagonal loop model using domains on its triangular dual. They test $1\le Q\le4$ and note especially slow convergence at 4. Their extrapolations and the FK conformal formula are not hypotheses of this proof. Our cases use the square lattice. Counting both signs together in a symmetric spin model would divide the single-sign ratio by $\sqrt2$. Equation (9) uses the single-type convention. Equation (10) gives the imaginary DOZZ prediction in the ACSW normalization, with the same single-type prefactor as the source's Eq. (A.12).

The full question remains open here. In particular I have not proved the two conditions throughout the dilute branch, established positive association substitutes for $`0<Q<1`$, identified a vacancy-tuned four-state model with ordinary FK4, or justified the lattice continuation to $Q=0$. No failure of the conjecture is inferred from these gaps.

## 9. Scope of the executable checks

The accompanying Python verifier checks the rational enclosures in §7 and the following finite statements. It enumerates every bond set of a free $3\times3$ square grid, tests bridge deletion against all single-edge deletions and traces the two sides of each bridge in a polygonal thickening. It sums over all one-state occupations with $D_i=\deg(i)K/2$ for a zero-field finite Ising example. With $h=1+\sqrt2$ and $v=h^2-1$ an edge set has unnormalized weight $v^{|E|}\prod_{i\ \mathrm{isolated}}(1+h^{\deg(i)})$. For FK4 it uses $2^{|E|}4^{k(E)}$. Printed integer pairs denote coefficients of $1,\sqrt2$. The marks are three corners indexed $0,2,8$ in row order. Cross-multiplication of squared ratios rejects exact finite-volume equality in both examples. Additional checks exercise circuit gluing, the subtree test and multiplier cancellation. They do not certify probabilistic scaling limits or constitute a Lean formalization.
