# Descending orbit-equivalence finiteness through a finite cover

**PC-013032 · Partial Result**

## 1. Statement

Use the standard topological pseudo-Anosov category of [BM, Definition 1.1.10] (see also [BP, Definition 2.1]). The flow has no fixed points. The two continuous weak foliations are transverse, saturated by orbits and intersect along orbits, with local product structure except at finitely many periodic prong orbits of order at least three. We include the case without singularities. We assume the usual uniform local contraction and reverse separation. For each sufficiently small $\epsilon>0$, points in a sufficiently small local stable plaque of $x$ stay within $\epsilon$ of its forward orbit at corresponding times and converge to it, after an increasing homeomorphic time change fixing zero. Points in the local stable $\epsilon$-plaque outside the local $\epsilon$-orbit separate from $x$ by a uniform positive distance at some negative time for every such time change. The unstable conditions reverse time. This states the dynamical convention behind the card's shorthand. We make no assertion for a weaker category defined solely by pairwise asymptotic convergence (compare [BM, Remark 1.1.11]).

A transitive flow has a dense orbit. A toroidal manifold contains an embedded torus whose fundamental group injects, and a graph manifold here has only Seifert pieces in its torus decomposition. All 3-manifolds in the statement are closed, connected and orientable. Two flows are orbit equivalent if a homeomorphism carries oriented orbits to oriented orbits, with no isotopy restriction on that homeomorphism.

**Theorem (finite descent).** Let $M$ be toroidal and $p:N\to M$ a connected finite cover. Suppose a family of transitive pseudo-Anosov flows on $M$ has only finitely many orbit-equivalence classes of lifts to $N$. Then the family itself has only finitely many orbit-equivalence classes on $M$.

**Consequences.**

1. On every closed orientable graph manifold the transitive pseudo-Anosov flows, including the transitive Anosov flows, have only finitely many orbit-equivalence classes.
2. The same conclusion holds for the family on a toroidal manifold that is transitive and skew on each hyperbolic JSJ piece, in the sense of [BP, Definition 7.1]. Here a skew piece is orbit equivalent as a piece to one cut out of a skew Anosov flow.

The inputs for these consequences are the **virtual** finiteness theorems [BP, B and F], respectively. The new step proposed here answers the transitive case of [BP, Question 3] in the toroidal setting. The proof of descent does not assume any classification of the dynamics on the hyperbolic JSJ pieces.

For the proof we may allow reversal of time. An orbit equivalence has a locally constant sign, by following a small orbit segment in flow boxes. Connectedness makes the sign constant. Thus each unoriented class splits into at most two oriented ones. This also deals with any difference in conventions in the inputs. We keep both orientations of the ambient manifold available to homeomorphisms.

### Proof outline

Use the Jaco–Shalen–Johannson (JSJ) decomposition along incompressible tori. Pass to a regular cover $X\to M$ with particularly simple JSJ pieces and fix a single orbit class upstairs. Identifications with that class move the deck group inside the outer automorphism group of $\pi_1 X$. We need finiteness of these moved groups **under conjugation by self-orbit equivalences**. On periodic Seifert pieces we obtain a finite image on the base from a tree. On free Seifert pieces we obtain a finite-index image using twists and a surface lemma. The kernel of the base actions has a finite-index subgroup with a two-step series of finitely generated abelian factors. Finally we compare the actual actions on the orbit plane.

## 2. Flow and covering inputs

Numbers in brackets refer to the versions linked in §10. We take the following results as external theorems.

* [BM, Corollary 1.3.15, Observation 1.3.16, Theorem 1.3.17, Proposition 1.3.19 and Theorem 1.4.11] give the universal cover $\mathbb R^3$, the orbit plane $O$ of the lifted flow with its two foliations, and the orbit-space criterion. An orbit equivalence induces a homeomorphism of planes intertwining the fundamental group actions via the induced isomorphism, preserving or interchanging the foliations. Conversely an equivariant homeomorphism for a group isomorphism gives orbit equivalence. A nonidentity group element fixing a leaf fixes just one point on that leaf. Point stabilizers are trivial or infinite cyclic, since a stabilized orbit line covers a periodic orbit with deck group a subgroup of its infinite cyclic covering group.
* By [BM, Theorems 2.2.4 and 2.9.2, Proposition 2.9.3], transitivity is equivalent to density of points fixed by nonidentity elements in $O$, and implies density of the translates of each leaf of either foliation. In a plane other than the skew plane, the fixed points which are not corners of lozenges are dense for a transitive flow. A lozenge is the usual foliated rectangle with two opposite corners missing, its sides defined by perfect fits. We use only the incidence theorems specified below. Transitivity on the plane and for the flow agree by projecting open saturated sets.
* The manifold is irreducible and its group is torsion free, by the universal cover result and standard 3-manifold topology (sphere theorem and asphericity, or finite cohomological dimension for torsion freeness). In using the geometric results [T] and [F] we may work with a smooth representative, by transitive smoothability [AT, Theorem 5.11]. For the Markov partition in the hypotheses of [AT] we invoke [BM, §1.1.2, footnote 3 and Theorem 1.1.18]. See also [BP, §2.1]. In particular we may replace the fixed upstairs representative by a smooth one before choosing the identifications with it in §7. This avoids any need for the smoothing map to descend to the base. No smoothability of a nontransitive flow is used.
* For a closed Seifert manifold or one with virtually solvable fundamental group, [T, Theorems 4.1 and 5.7] give respectively the geodesic model up to finite covers or a suspension model. In particular there are no singularities and the weak leaf spaces upstairs are lines. After transitive Anosov smoothability, finiteness follows from [R, Corollary C] for $\mathbb R$-covered Anosov flows. This also disposes of a manifold finitely covered by a torus bundle. In what follows we can exclude these cases.

The group of a finite cover is of finite index, so some positive power of each nonidentity element belongs to it and is still nonidentity. The fixed-point density criterion implies that every connected finite lift of a transitive flow is transitive.

### Choosing the cover

By [C, Proposition 2.1] we can first pass to a clean cover. Its Seifert JSJ pieces are products $\Sigma\times S^1$, with $\Sigma$ orientable of negative Euler characteristic and with nonempty boundary, and the remaining pieces have finite-volume hyperbolic interiors. Here and below use the JSJ and geometrization theorems, including uniqueness up to isotopy, incompressibility and the minimality criterion that neighboring Seifert fiber slopes are distinct. In this nongeometric case the splitting is nonempty. Indeed, the toroidal property persists at the level of a $\mathbb Z^2$ subgroup, ruling out a hyperbolic cover, and a closed Seifert product cover with hyperbolic base would give a normal infinite cyclic subgroup of $\pi_1 M$. Indeed pass to its normal core, whose center is precisely its intersection with the fiber group, since its projection is a finite-index surface group with trivial center. This center is characteristic in the core. The Seifert fiber space theorem for orientable irreducible manifolds with an infinite cyclic normal subgroup would then make $M$ Seifert. Bases of nonnegative Euler characteristic would give virtually solvable groups. On further finite covers the splitting lifts unchanged in type. Hyperbolic pieces lift to hyperbolic pieces, distinct slopes remain distinct, and covers of product pieces are oriented circle bundles over surface covers and trivialize because the base has boundary.

We can arrange that every such base has genus at least five. For a base of genus $g$ with $b>0$ boundary curves take a finite quotient of its group in which each boundary element has order 16. For $b\ge2$ use the quotient of homology modulo 16 killing a handle basis, since the last boundary class is minus the sum of the other $b-1$ independent classes. For $b=1$ send the first handle pair to $I+E_{12}, I+E_{23}$ in the upper unitriangular group of size three over $\mathbb Z/16$, the remaining generators to the identity. The commutator is $I+E_{13}$ up to inversion. With $d\ge16$ the order of the image, the regular surface cover has $db/16$ boundary curves and genus
$$
  1+\frac d2(2g-2+b-b/16)\ \ge\ 5 .
$$
The parenthesis is at least $13/16$, as its minimum occurs among $(0,3),(1,1)$. A further cover of a surface of genus $g'\ge5$ has genus at least $1+d'(g'-1)$ for degree $d'$, by counting boundary components. Apply [J, Lemma 9.2] to the finite quotients of the piece groups obtained by killing the fiber. It gives finite quotients of the whole group whose kernels on the respective pieces lie inside the prescribed kernels. Intersect their kernels. Finally take a common refinement with $N$ and the normal core in $\pi_1 M$. This gives a regular connected finite cover $X\to M$ of the required type factoring through $N$.

Finiteness of lift classes persists on this particular refinement even if the original equivalences do not all lift. Fix one representative on $N$ and maps to it from the flows of its class. The images of the conjugacy class of $\pi_1 X$ under these maps have only finitely many possibilities, since a finitely generated group has finitely many subgroups of a fixed index (use actions on cosets). For two equal images the comparison map between source flows lifts to $X$. This proves the assertion.

## 3. A surface lemma for twists of winding zero modulo $k$

Write $\operatorname{Mod}_{\partial}(\Sigma)$ for orientation-preserving mapping classes fixing the boundary pointwise, with isotopies relative to the boundary. We use smooth representatives equal to the identity on a boundary collar, which give the same group by the collar isotopy theorem. Write $\operatorname{Mod}^{\pm}(\Sigma)$ for all mapping classes where boundaries can move and be permuted. The image of the former in the latter has finite index, since it suffices to fix orientation and each boundary component setwise and then isotope the boundary maps to the identity.

**Lemma.** Suppose $g\ge5,\ b\ge1,\ k\ge1$, and
$$
   \lambda\in H^1(T^1\Sigma;\mathbb Z/k),\qquad
   \lambda(\text{positive fiber})=1.
$$
For an oriented simple closed curve $a$ let $\widehat a$ be its unit tangent lift. The twists about interior nonseparating $a$ with $\lambda(\widehat a)=0$ generate a subgroup of finite index in $\operatorname{Mod}_{\partial}(\Sigma)$. An upper bound for the index is
$$
                     (k+1)k^{2g+b-1}.
$$

**Proof.** We use [W, Lemmas 2.2 and 2.4, Proposition 5.11]. A framing is a trivialization of the oriented tangent bundle. Its winding $w$ measures the degree of tangent direction in that trivialization. Take the sign giving winding $+1$ on a positive fiber. With consistent intersection and twist signs, the winding on curves and on arcs with prescribed end directions satisfies
$$
 w(T_a x)-w(x)=\langle x,a\rangle w(a),\qquad
 \sum_{a\subset\partial S}w(a)=\chi(S)
$$
for oriented subsurfaces $S$ with boundary on the left. The second formula is for their oriented boundaries. We use the generation theorem in its **relative** form. For any framing of a surface of genus at least five with boundary, its stabilizer up to homotopy relative to the boundary in the boundary-pointwise group is generated by twists about nonseparating curves of integral winding zero. This includes framings of meromorphic type.

Delete a small open disk from the interior of $\Sigma$ to form $Y$, with new boundary $\delta$. Label the old boundaries $B_1,\ldots,B_b$. Choose a framing on $Y$ with winding class reducing to the restriction of $\lambda$, such that
$$
    w(\delta)=-1-k,\qquad
    1\le w(B_j)\le k\quad(2\le j\le b).
$$
Indeed the tangent bundle is trivial over a surface with boundary. Starting from any framing on $\Sigma$, the difference between its winding class modulo $k$ and $\lambda$ comes from the base and lifts integrally since $H_1(\Sigma)$ is free. Rotating a framing by a map to the circle realizes any integral change from the base. Restrict the resulting framing to $Y$, where $w(\delta)=-1$. Now adjust the specified boundary values by multiples of $k$, compensating their total on $B_1$. These changes extend as $k$ times an integral class since the only relation on boundary homology is their sum. Make the representative standard at a chosen point on each boundary so the arcs in [W] can be used.

Let $G=\operatorname{Mod}_{\partial}(Y)$ and let $G_0$ stabilize the absolute winding class modulo $k$. Its index is at most $k^{2g}$, since there are that many possible assignments to a handle basis, and the fiber and boundary values are fixed. For $f\in G_0$ the difference $x\mapsto w(fx)-w(x)$ on closed curves is an integral cohomology class from the base, zero on boundary classes and divisible by $k$. This follows by comparing the framing and its pullback, using representatives equal to the identity near the boundary.

For each oriented simple handle generator $a$ on $\Sigma$, join $a$ to $\delta$ by an arc and take the two other boundaries $a_+,a_-$ of the resulting pair of pants in $Y$. Choose orientations so its boundary is $a_+-a_-+\delta$, with both curves representing $a$ after capping, reversing the choice of $a$ if needed. The product $P_a=T_{a_+}T_{a_-}^{-1}$ dies on capping. On closed curves the intersections with the two curves agree because their difference is peripheral. The curves are disjoint, so the two winding formulas give
$$
 w(P_a x)-w(x)=\langle x,a\rangle\bigl(-1-w(\delta)\bigr)
              = k\langle x,a\rangle .
$$
Here intersection is computed on the capped surface. These changes add under products of such pushes, as each push induces the identity after capping. The intersection form on the handle quotient of $H_1$ by boundary classes is unimodular. Hence by precomposing $f$ with pushes we can cancel its entire absolute difference, since that difference too factors through the handle quotient. The resulting map belongs to the absolute integral stabilizer $G_1$. The capping homomorphism $G\to\operatorname{Mod}_{\partial}(\Sigma)$ is onto by disk isotopy, and $G_0,G_1$ have the same image.

It remains to keep track of the relative framing. For $f\in G_1$, its winding differences on fixed arcs from $B_1$ to every other boundary are integers. They define a homomorphism $G_1\to\mathbb Z^b$ whose kernel is the relative stabilizer $G_2$. Indeed the difference of framings is represented by a circle-valued function equal to 1 on the boundary and null-homotopic absolutely. Lift its angle to real turns with value zero on $B_1$. Its other boundary values give the arc differences up to a fixed sign. They are independent of the arc and add under composition since each boundary is fixed. Vanishing lets the lifted angle contract relative to the boundary. Equivalently use the exact sequence of the pair $(Y,\partial Y)$. Twists parallel to the other boundaries lie in $G_1$ and give the individual coordinate multiples $\pm w(B_j)$ and $\pm w(\delta)$, by the arc twist formula. Thus
$$
           [G_1:G_2]\le(k+1)k^{b-1}.
$$
By [W], $G_2$ is generated by the indicated integral zero twists. Their curves stay nonseparating under capping, and their tangent lifts have zero $\lambda$-value. Combining the two index bounds proves the lemma. $\square$

The auxiliary circle lets us use integral generation without assuming that a group generated by arbitrary fixed powers of surface twists has finite index.

## 4. The group carried by the JSJ splitting

Put $\Lambda=\pi_1 X$ and let $L\le\operatorname{Out}(\Lambda)$ be the image of all self-homeomorphisms. We work with the ordinary JSJ tori of $X$, independently of any representatives adapted to a flow. Denote the graph by $\mathcal G$. A Seifert vertex $v$ has group
$$
                  V_v=F_v\times\langle h_v\rangle,\qquad
                  F_v=\pi_1\Sigma_v .
$$
The fiber is precisely the center. The edge groups are $\mathbb Z^2$. At a Seifert vertex they are the products of peripheral cyclic groups with the center. At a hyperbolic vertex they are the full cusp groups.

Here are the elementary group facts used below. Use the Bass–Serre tree, whose vertices and edges are cosets of the corresponding groups with incidence given by the inclusions. Each vertex group fixes just its own vertex, since it is nonabelian. In particular it is self-normalizing. Distinct incident edge stabilizers intersect in at most a cyclic group. This follows from malnormality of the peripheral cyclics of the surface (boundary axes in its hyperbolic plane have distinct endpoints unless equal), and the analogous cusp fixed-point description at a hyperbolic vertex. Thus each edge group fixes exactly its own edge with endpoints. Its centralizer is itself, by the absence of inversions. The center of $\Lambda$ is trivial. Indeed a central element must lie in every vertex group and in each vertex center, and across any edge either a hyperbolic center is trivial or the two fiber slopes are distinct.

By JSJ uniqueness, a representative homeomorphism can be isotoped to permute the pieces and tori. The preceding fixed-set facts give well-defined permutations and outer isomorphisms on vertex groups. More explicitly, for each chosen vertex lift conjugate its image group to the chosen lift of the target. Choices differ by inner automorphisms of the target. Edge conjugacy classes and incidences are determined as well, using the fixed edges. On Seifert vertices quotient by the centers to obtain a homomorphism
$$
       \rho:L\longrightarrow \operatorname{Mod}^{\pm}
              \left(\coprod_{v\ \mathrm{Seifert}}\Sigma_v\right)
$$
allowing permutations of like surfaces, with boundaries free. Here we use the surface Dehn–Nielsen–Baer theorem identifying peripheral-preserving outer isomorphisms, allowing inversion of peripheral generators, with extended surface mapping classes. We identify mapping classes with movable boundaries here with the mapping classes after replacing boundary circles by punctures, as in [D]. The peripheral families are precisely the images of the incident edge groups. The trivial target is allowed.

**Kernel lemma.** $K=\ker\rho$ has a normal series invariant under $L$ with finite or finitely generated abelian factors. The same holds after intersection with any subgroup, with invariance under that subgroup.

To see this, first restrict $K$ to elements fixing the graph with its oriented edges, preserving the individual fiber orientations, and inducing trivial outer automorphisms of the hyperbolic vertex groups. The resulting $K_0$ is normal in $L$ and has finite index in $K$, by finiteness of the graph, the sign choices and Mostow–Prasad rigidity. On a product vertex, modulo an inner automorphism, its action has the form
$$
               (u,n)\longmapsto (u,n+\ell(u)),\qquad
               \ell\in\operatorname{Hom}(F_v,\mathbb Z).
$$
The shear is unique and these restrictions add. Their joint kernel $B$ consists of the elements of $K_0$ acting by inner maps on all vertices, hence is normal in $L$. The quotient $K_0/B$ embeds in a finite product of finitely generated free abelian groups.

For completeness, $B$ is finitely generated abelian even for loops in $\mathcal G$. Use the fundamental groupoid with one object in each piece. It has the vertex groups and one path $e$ across each oriented edge, with reverse path $e^{-1}$ and relations
$$
       e\,i_{\bar e}(a)\,e^{-1}=i_e(a),\qquad a\in A_e ,
$$
using left-to-right path concatenation and the two edge inclusions. This is the groupoid form of van Kampen's theorem. Choose connecting paths inside each vertex piece to its image basepoint, and modify them by vertex loops so the representative induces the identity on all vertex groups. Its image of $e$, followed by $e^{-1}$, centralizes $i_e(A_e)$ by the relation. It is therefore an edge-group element. The substitutions $e\mapsto i_e(a_e)e$, one choice per unoriented edge, with inverse substitution for the reversed path, preserve the relations, are invertible and compose by addition. Restricting to a base object gives an abelian image generated by finitely many elements in $\operatorname{Out}(\Lambda)$ containing $B$. Subgroups inherit finite generation here. Intersecting the series $1\le B\le K_0\le K$ with a subgroup proves the last assertion. $\square$

## 5. Periodic pieces have finite base image

Fix a transitive lifted flow $\psi$ on $X$. Write $S\le L$ for the image of all homeomorphisms carrying its orbits to orbits, allowing either sign. A Seifert vertex is periodic if the fiber $h$ has a fixed point in the orbit plane $O$, and free otherwise. By [T, Proposition 2.16] a nonzero power has a fixed point exactly when the element does. This is the usual distinction by periodicity up to powers. The partition is preserved by $S$.

For a periodic vertex $V=F\times\langle h\rangle$, take the tree of lozenges based at an $h$-fixed orbit point. By [T, Propositions 2.12, 2.14 and 2.16] the graph of points joined to this one by chains of lozenges, edges corresponding to individual lozenges, is a tree independent of the chosen fixed point. Its $h$-fixed vertices form a nonempty subtree $U$ with no inversions. This is invariant under $V$, and under the plane maps of self-equivalences stabilizing $V$, once lifts are chosen so $V$ maps to itself. Such maps carry $h$ to $h^{\pm1}$ and preserve the lozenges.

The quotient group $F$ acts freely on $U$. In fact each point stabilizer in $V$ there is cyclic and contains $h$, hence is exactly $\langle h\rangle$ by projecting to the torsion-free group $F$. An edge inversion would have square fixing a vertex and is likewise impossible. The minimal $F$-invariant subtree has finite quotient. To see this, join a vertex by finite paths to its images under a finite generating set. The translates of these paths form a connected invariant subtree with finite quotient, containing the minimal subtree (the union of axes of nontrivial elements). This minimal subtree is canonical, so every plane map just considered descends to a simplicial automorphism of its finite quotient graph. Under the identification of $F$ with the fundamental group of that graph, this induces exactly the base outer action, by equivariance of the tree map.

It follows that the stabilizer of each periodic vertex has finite base image. Taking the kernel of the finite permutation action first and then restoring permutations shows that the whole restriction of $\rho(S)$ to the union of the periodic bases is finite.

## 6. Free pieces supply a finite-index product

Fix a free Seifert piece $Q=\Sigma\times S^1$ and put $V=\pi_1 Q,\ F=V/\langle h\rangle$, where $h$ denotes the fiber. This is a non-elementary free Seifert piece in [F], since $F$ is nonabelian free. Here “free” describes the fiber action.

### 6.1. The marked circle action

We spell out the ingredients of the free-piece theorem [F] used here, because an unmarked classification of flows on pieces would not by itself identify the needed slopes.

* [F, Proposition 5.1 and the exhaustion in the proof of Lemma 5.4] give a $V$-invariant, properly embedded axis $A\simeq\mathbb R$ in the stable leaf space on which $h$ acts as positive translation, after choosing the order. The leaves $L_t$ on the axis separate earlier from later leaves. The components $U_t^+$ of $O\setminus L_t$ containing the later leaves are nested decreasing, and the analogous earlier components $U_t^-$ are nested increasing. Their unions in the respective expanding directions exhaust $O$. In fact any failure of exhaustion would give a compact path meeting leaves $h^n L_0$ for arbitrarily large $n$ of one sign, contrary to properness. One may take a path from a point on $L_0$ to the missed point and use separation by the intervening leaves.
* Let $\widetilde\mu\subset A$ be the minimal closed invariant set. [F, §§3.2, 6.3 and 7, in particular Proposition 6.4, Lemma 6.9, Lemma 7.2 and the proof of Theorem 7.1] give the following description. On $A/\langle h\rangle$ the $F$-action can be changed on complementary intervals of the minimal set to a lift to a $k$-fold circle cover of a convex cocompact Fuchsian action, for some integer $k\ge1$. The modified action lifts to the action of the **same** $V$ on the line, agreeing on $\widetilde\mu$ with the original one (see the paragraph before [F, Definition 3.6]). In the Fuchsian coordinates the fiber acts by $k$ full turns of the ordinary boundary circle. All actions here preserve order since $h$ is central. The projected Fuchsian representation of $F$ is faithful. Indeed the action on the minimal set modulo $h$ is faithful by [F, §7, Lemma 7.2 proof, condition (3)], and projection from the $k$-fold lift has finite kernel whereas $F$ is torsion free.
* Each gap in $\widetilde\mu$ is a side interval of a generalized lozenge of a lifted boundary Birkhoff annulus [F, Propositions 6.1 and 6.4 and Lemma 6.3]. In particular a nontrivial element of a conjugate boundary torus group preserves the gap. It comes from the core of that annulus, fixes both endpoints and projects nontrivially to $F$ since a nonzero fiber power translates the line. The boundary groups here are those of $Q$, by the construction in the intermediate cover for $V$ in [F, §6.1]. These statements need no simultaneous embedded representatives downstairs.

We give the marking argument. Let $\Sigma'$ be the compact convex core surface of the projected Fuchsian group. It has nonempty boundary, since its group is nonabelian free. Its boundary lifts correspond to the complementary intervals of the limit set on the ordinary circle. The preimage of that limit set in the $k$-fold circle is the modified minimal set. Indeed the action on the line has the same invariant minimal set after modification, and this set is invariant under a single ordinary turn in Fuchsian coordinates. For the latter assertion one can use [F, Lemma 6.9 and §7], or observe that the circle deck rotation commutes with the modified action and therefore preserves its unique minimal set. Uniqueness follows also from the standard uniqueness of the minimal set for a circle action without finite orbits, applied after projection to the nonelementary Fuchsian action. Its projection is a minimal nonempty closed invariant set and hence is the limit set. Here we use the elementary convex cocompact surface facts that the limit set is minimal and that the convex hull is bounded by the geodesics joining the endpoints of the complementary intervals.

Consequently each boundary subgroup of $\Sigma'$ has nontrivial intersection, up to conjugacy in $F$, with a boundary subgroup of $\Sigma$. Indeed lift the corresponding interval to the line and use the last gap property. Both subgroups are maximal cyclic in the free group (each is the full stabilizer of a boundary axis in the respective surface). They coincide up to conjugacy. Distinct boundaries give distinct conjugacy classes. No proper nonempty subset of the original boundaries can occur. The sum of the oriented boundary classes of $\Sigma'$ is zero in $H_1(F;\mathbb Z)$, whereas the only relation on the boundary classes of $\Sigma$ is their total sum, up to multiples. This argument allows inversions and includes the one-boundary case. The peripheral systems thus agree. The surfaces have equal genus since they also have the same free rank and boundary count. By the surface Dehn–Nielsen–Baer theorem [D], we can identify $\Sigma'$ with $\Sigma$ by a homeomorphism realizing this marking, and choose its smooth representative. Choose the surface orientation consistently with the Fuchsian model.

Let $E$ be the full preimage of the projected Fuchsian group in the group of lifts of its boundary action to the line, with central unit translation $z$. Equivalently $E=\pi_1(T^1\Sigma)$, using the just established marking. To see this, a unit vector in the hyperbolic plane is determined by its footpoint and forward endpoint. The universal tangent circle cover replaces the endpoint by its real lift, and restricting the footpoints to the contractible lifted convex core gives the same deck group. The modified action gives an injection $j:V\to E$ inducing the marked isomorphism on base groups and sending $h$ to $z^k$, choosing the fiber generator accordingly. Injectivity follows by first projecting to $F$ and then looking at the center. Since $E=j(V)\langle z\rangle$ and $j(V)\cap\langle z\rangle=\langle z^k\rangle$, there is a character
$$
       \lambda:E\longrightarrow\mathbb Z/k,\qquad
       \ker\lambda=j(V),\quad \lambda(z)=1.
$$
In particular this character is of exactly the type in §3.

### 6.2. From fixed points to primitive slopes

If $u\in V$ fixes a point $q\in O$, then $u$ fixes a point of $A$. Indeed
$$
            t_*=\sup\{t:q\in U_t^+\}
$$
exists and is finite by the two exhaustions and nesting above. The action on $A$ is increasing and $u(U_t^+)=U_{u(t)}^+$, so $t_*$ is fixed. If a fixed axis point lies inside a gap, its endpoints are fixed as well. Thus $u$ fixes a point of $\widetilde\mu$, and $j(u)$ has a fixed point on the line.

For $1\ne a\in F$, denote by $\sigma(a)\in E$ the unique lift with a fixed point on the line. Every such element is hyperbolic by convex cocompactness and torsion freeness. A hyperbolic transformation has two fixed endpoints, and fixing a lift of one fixes the lifts of both by order and periodicity. Other lifts differ by a nonzero integer translation and have no fixed points, by comparison with these fixed lifts. In particular $\sigma(a^m)=(\sigma(a))^m$ for $m\ne0$. For a simple curve representing $a$, its tangent lift represents $\sigma(a)$ up to conjugacy. Isotope to the geodesic, then the forward endpoint of its lifted tangent is constant. Reversing the curve changes the character value by a sign.

Let $a$ be an interior nonseparating simple curve and consider the vertical torus $T=a\times S^1$. Its group is the full preimage of $\langle a\rangle$ in $V$. It is incompressible. Apply [T, Theorem 6.10] to it. The product-plane case is excluded since a product flow is a suspension by [BM, Theorem 2.3.3] and $X$ has nontrivial nongeometric JSJ. The torus group cannot lie in a periodic vertex group up to conjugacy. It fixes this free vertex and no incident edge, since $a$ is nonperipheral. The boundary of a Klein bottle neighborhood is separating, whereas $T$ is nonseparating. The theorem therefore gives an **isotopic embedded Birkhoff torus**, a union of elementary annuli with boundary periodic orbits, transverse off those orbits. It is quasi-transverse in [BP, Definition 2.8].

Transport a tangent periodic circle back by the isotopy. Its slope $u$ is primitive on $T$, since the circle is simple and essential. Essentiality also follows because no periodic orbit can be null-homotopic when the lifted flow has only orbit lines. It fixes a point of $O$, and its projection is $a^m$ with $m\ne0$ since the fiber acts freely. Choose compatible basepaths, so by the fixed-point argument
$$
                           j(u)=(\sigma(a))^m .
$$
In a basis $s,h$ of the torus group where $s$ projects to $a$, write $j(s)=\sigma(a) z^r$. For $u=s^m h^n$ this gives
$$
        rm+kn=0,\qquad \gcd(|m|,|n|)=1,\qquad
        |m|=\frac{k}{\gcd(k,r)}.
$$
Since $r\equiv-\lambda(\widehat a)\pmod k$, zero winding modulo $k$ gives $|m|=1$.

Now use **[BP, Corollary 5.17]** as a theorem about the mapping class of a twist. For a transitive pseudo-Anosov flow a three-dimensional twist on a quasi-transverse torus in a compact-leaf direction is representable by a self-orbit equivalence. The tangent periodic circle is a compact leaf by [BP, §2.3]. This marked conclusion is an essential external input.

After transport back to $T$, the twist is supported in $Q$ and projects to $T_a^{\pm m}$ on the base, acting trivially on all other bases. Indeed in circle coordinates along $a$ and the fiber from the product, the collar map adds $(m,n')t$ modulo $\mathbb Z^2$ at transverse parameter $0\le t\le1$, with $n'$ adjusted for the choice of section. Thus in the zero-winding case we have a single base twist or its inverse. The support assertion concerns the mapping class representative, which suffices in $L$.

Applying §3 independently on each free base proves that $\rho(S)$ contains, with identity on the periodic bases, a product of finite-index subgroups of the extended mapping class groups of the individual free bases. In particular this product has finite index in the mapping class group of their disjoint union, since only finitely many permutations are possible.

## 7. Finiteness of the deck images

We need a limited algebraic finiteness fact. Suppose $H$ is a group and $A\triangleleft H$ has a finite series of $H$-normal subgroups with factors finite or finitely generated abelian. Let $D$ be a finite group. Among homomorphisms $D\to H$ with a prescribed projection to $H/A$, there are only finitely many conjugacy classes under $A$.

For a single finite factor this is clear by counting possible images of elements in each coset. For one finitely generated abelian factor $A$, fix a lift $d\mapsto t_d$ if any exists. Conjugation by $t_d$ defines a $D$-action on $A$. Every other lift is $z(d)t_d$, with additive notation for $A$, and satisfies
$$
     z(de)=z(d)+d z(e).
$$
Conjugating by $-w\in A$ subtracts $(1-d)w$ from $z(d)$. Put $m=|D|$ and $v=\sum_{e\in D}z(e)$. Summing the identity gives
$$
                    m z(d)=(1-d)v .
$$
Choose representatives for the finite set $A/mA$, write $v=r+mw$, and perform this conjugation. The resulting $z'$ satisfies $m z'(d)=(1-d)r$. For fixed $r,d$ this leaves at most $|A[m]|$ choices, where $A[m]=\ker(m:A\to A)$ is finite. We do not need the new sum to equal $r$. For a longer series first work modulo its lowest nontrivial term. Lift the finitely many conjugacy adjustments to $A$, and then apply the one-factor argument to each resulting projection. This proves the fact by induction.

Return to $X\to M$. Write $\Gamma=\pi_1 M$ and $D=\Gamma/\Lambda$. Conjugation gives an injection
$$
                    c:\Gamma\hookrightarrow\operatorname{Aut}(\Lambda).
$$
Indeed if $\gamma$ centralizes $\Lambda$, some positive power of it lies in $Z(\Lambda)=1$, and $\Gamma$ is torsion free. Therefore $D$ embeds as a subgroup $\iota(D)$ of $L$, since inner automorphisms are exactly $c(\Lambda)$. This is the outer action of the deck transformations. Furthermore $c(\Gamma)$ is the **entire preimage** of $\iota(D)$ in $\operatorname{Aut}(\Lambda)$.

For each flow $\phi_i$ under consideration whose lift is equivalent to $\psi$, choose an orbit equivalence from its lift to $\psi$ inducing $l_i\in L$. Then
$$
               \theta_i(d)=l_i\,\iota(d)\,l_i^{-1}
$$
defines a homomorphism $D\to S$. We claim there are only finitely many such homomorphisms up to $S$-conjugacy.

First partition the $l_i$'s by the inverse images under $\rho(l_i)$ of the set of free vertices of $\psi$. There are finitely many choices, each invariant under $\rho(\iota(D))$, since the $\theta_i$'s preserve the free set. Within a part, the restrictions of $\rho(l_i)$ from this fixed subunion to the free subunion differ by postcomposition in the extended mapping class group of the free subunion. By §6, left multiplying $l_i$ by suitable elements of $S$ makes those restrictions range through only finitely many possibilities. Thus the restrictions of $\rho\theta_i$ to the free subunion range through finitely many homomorphisms. On the periodic subunion this already follows from §5 and finiteness of $D$. Empty subunions cause no change.

We have only finitely many projections to $\rho(S)$. Apply the algebraic fact with $H=S,\ A=S\cap K$, using §4. This proves the claim. In particular we never assume that an arbitrary upstairs orbit equivalence normalizes the deck action. All the left multiplications just made can be implemented by changing the chosen equivalences to $\psi$.

## 8. From outer actions to actual plane actions

Fix one of the resulting homomorphisms $\theta$, and take the $l_i$'s adjusted so that $\theta_i=\theta$. Choose the automorphism $b_i$ of $\Lambda$ induced by a lift of the chosen orbit equivalence to the universal cover. Then
$$
  \gamma\mapsto b_i c(\gamma)b_i^{-1}
$$
identifies $\Gamma$ with the **same** group $E_\theta$, the preimage of $\theta(D)$ in $\operatorname{Aut}(\Lambda)$. The common subgroup $\operatorname{Inn}(\Lambda)$ is identified with $\Lambda$. Transport the full $\Gamma$-action on the orbit plane of $\phi_i$ to $O=O_\psi$ by the induced plane map and this group identification. This gives actions $\alpha_i$ of $E_\theta$ on $O$ all restricting to the very same $\Lambda$-action. Indeed $b_i c(\lambda)b_i^{-1}=c(b_i\lambda)$, and the plane map intertwines $\lambda$ with $b_i\lambda$. All the transported actions preserve each foliation, even if an identifying map swapped them.

Let $C_O$ be the group of homeomorphisms of $O$ preserving each foliation and commuting with $\Lambda$. We show it is trivial or cyclic.

* Off the skew plane, a non-corner fixed point of a nonidentity element is its unique fixed point. Otherwise [T, Theorem 2.13] connects the two by a chain of lozenges, making both corners. Thus $C_O$ fixes a dense set by §2 and is trivial.
* On the skew plane use coordinates $x<y<x+1$ with the coordinate foliations [BM, §2.3]. Any map preserving both foliations has form $(f(x),q(y))$. The identity $q((x,x+1))=(f(x),f(x)+1)$ forces $q=f$ for increasing $f$ and $q=f+1$ for decreasing $f$, with $f(x+1)=f(x)\pm1$ respectively. In particular the action on the $x$-line is faithful. An element of $C_O$ fixing any $x$ is the identity since its fixed set contains the dense $\Lambda$-orbit of that leaf. A decreasing map has a fixed point, so all centralizer elements are increasing.
  
  Take a nontrivial element of $\Lambda$ with a plane fixed point, squaring if needed for an increasing line action. Its fixed $x$-coordinates form a nonempty translation-by-one invariant set, locally finite because three fixed line coordinates of span less than one would give two fixed plane points on the same vertical leaf (use the least coordinate as $x$). This contradicts §2. The fixed line coordinates therefore have order type $\mathbb Z$. The increasing centralizer acts faithfully on this ordered set, so embeds in the translations of $\mathbb Z$.

Fix one transported action $\alpha_0$. The maps
$$
       u_i(e)=\alpha_i(e)\alpha_0(e)^{-1}
$$
belong to $C_O$, because both actions implement the same conjugation of the normal subgroup $\Lambda$. They are constant on right cosets of $\Lambda$ and satisfy the cocycle identity for the conjugation action of $\alpha_0$ on $C_O$. This action factors through $E_\theta/\Lambda\simeq D$. The abelian argument of §7 shows there are only finitely many possibilities up to coboundary, precisely conjugation of the transported actions by $C_O$. This last step allows the possible sign action on a cyclic centralizer.

For two conjugate actions, undo the plane identifications and the two isomorphisms $\Gamma\to E_\theta$. We obtain a homeomorphism between the original orbit planes equivariant for an automorphism of $\Gamma$. The orbit-space criterion of §2 gives orbit equivalence on $M$. Thus there are finitely many classes for each $\theta$, each upstairs representative, and finally the whole family. Restoring time orientation as in §1 proves the theorem. $\square$

## 9. Scope and checks

Applying [BP, Theorem B] and then finite descent proves consequence 1 in the nongeometric case, since a nontrivial JSJ splitting supplies an incompressible torus. The geometric cases were treated in §2. Applying [BP, Theorem F] gives consequence 2. These deductions take the cited preprint results as inputs. In particular the use of [BP, Corollary 5.17] requires a self-equivalence representing the specified twist class. An unmarked equivalence between a flow and its pushforward would give no such information.

**Open gap for the card.** For general transitive flows with hyperbolic JSJ pieces we have no proof here of virtual finiteness without the extra hypothesis of consequence 2. For nontransitive flows neither the transitive twist theorem nor the density step in §8 is available from this argument. No claim of finiteness or counterexample in that generality is made.

### Exact example for the verifier

Consider the verifier's module $A=\{(x,y,z)\in\mathbb Z^3:x+y+z=0\}\oplus \mathbb Z/4$, with $S_3$ permuting coordinates and acting by sign on torsion. The norm operator $\sum_{d\in S_3}d$ vanishes, so conjugation as in §7 reduces the actual sum to $r$. In the first summand, $r$ must have three congruent coordinates modulo 6, and their sum is zero. This gives residues $0,2,4$ for their common value. Each yields an integral cocycle $d\mapsto(1-d)r/6$ there. On the torsion summand the restriction to the order-three subgroup is trivial, and a transposition can have any of four values up to adding twice a residue. Thus there are six classes in total. The program enumerates them independently, including the torsion choices before quotienting.

The companion verifier tests the discrete calculations in §§2–3 and 6–8. It includes finite exact examples of the cocycle reduction with torsion and of the sign action in the skew case. Its scope is arithmetic consistency. The general arguments above, the geometric implications and the cited external theorems require mathematical review.

## 10. Sources and conventions

The numbering below is version-specific. The argument uses ordinary covering theory, the JSJ, geometrization, rigidity and surface marking theorems in the forms stated above, elementary Bass–Serre theory, and the following specialized results.

* **[BP]** [Uniqueness of gluings and virtual finiteness of pseudo-Anosov flows on graph manifolds](https://arxiv.org/pdf/2608.13526v1), Theorems B and F, Question 3, Definitions 2.1, 2.8 and 7.1, Corollary 5.17.
* **[BM]** [Pseudo-Anosov Flows: A Plane Approach](https://arxiv.org/pdf/2509.15375v3), §§1.3–1.4, 2.2–2.3 and 2.9. See also §§6.3 and 6.6 for the torus and free-piece background.
* **[T]** [Pseudo-Anosov flows in toroidal manifolds](https://arxiv.org/pdf/1007.0578v2), §§2, 4–7, especially Theorem 6.10 and Definition 6.5.
* **[F]** [Free Seifert pieces of pseudo-Anosov flows](https://arxiv.org/pdf/1512.06341v1), §§3.2–3.4, 5.1, 6 and 7. In particular the passage to the Fuchsian action is used at the level of the invariant line and its minimal set.
* **[W]** [Framed mapping class groups and the monodromy of strata of Abelian differentials](https://arxiv.org/pdf/2002.02472v3), Lemmas 2.2, 2.4 and Proposition 5.11.
* **[C]** [Grothendieck rigidity of 3-manifold groups](https://friedl.app.uni-regensburg.de/papers/grothendieck-rigid_October-6-17.pdf), §2.1, Proposition 2.1.
* **[J]** [On distinct finite covers of 3-manifolds](https://arxiv.org/pdf/1807.09861v3), Lemma 9.2.
* **[AT]** [Dynamics of veering triangulations: infinitesimal components of their flow graphs and applications](https://arxiv.org/abs/2201.02706), Theorem 5.11 on transitive smoothability, also summarized in [BP, §2.1].
* **[R]** [Skewed Anosov flows are orbit equivalent to Reeb-Anosov flows in dimension 3](https://arxiv.org/pdf/2301.00842), Corollary C.
* **[D]** [A Primer on Mapping Class Groups](https://pagine.dm.unipi.it/~a019210/Farb%20Magalit_Primer%20on%20Teichmuller%20theory.pdf#page=255), Theorem 8.8. A boundary component free to move is equivalent for mapping classes to a puncture, by capping with a disk with marked center and applying disk isotopy.
