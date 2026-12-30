# A local fidelity obstruction from the physical edge, including the associator

**PC-11696 · Partial Result**

## 1. Statement

The result is the necessary direction in the exact, scale-separated bootstrap setting. In fact the output must fail a test on *one boundary patch* if the two edge categories differ. Independent copies of the test give an exponential bound. The input and target obey exact axioms throughout. Only the accuracy of the circuit is relaxed.

**Idea.** Make an ensemble of states that looks like the reference on each of a few overlapping disks but encodes a perfectly readable message across them. A reversible circuit retains the message inside a slightly thinner region. A commuting test on the output constrains how many messages it can accommodate. With three physical contacts one can encode a fusion basis. Reading its size alone loses phases. To retain phases, we use the absence of correlations between separated charge neighborhoods to align local purifications simultaneously across an entire basis. This makes the two five-operation measurements of the associator comparable, one operation at a time.

The distinction between the physical edge and the bulk is essential. For related bulk results see the [local-unitary invariant from commuting projectors](https://arxiv.org/abs/1407.2926) and [KR, Theorem 4]. Circuit stability of local extension properties is studied in [Topological phases and extendible states, §4](https://arxiv.org/abs/2611.39255). Here the comparison uses half-annuli and three-contact regions at a common physical edge. The example in §9 has identical bulk groups on the two sides.

Use the orientation of the disk to order excitations along a short boundary interval, the same way for both systems. A disk means a regular two-dimensional lattice disk at scales above a fixed cutoff. Consider families with increasing linear size $L$. Constant depth and gate diameter mean uniform bounds in such a family. One can use different microscopic degrees of freedom by blocking and adjoining local pure product registers. All distances below are in a common geometry.

Let $\sigma,\tau$ be the two disk states and $U$ a unitary of two-sided propagation radius $w$. Conjugation in either direction takes operators on $B$ into operators on its closed $w$-neighborhood, taken **inside** the physical disk. A depth $h$ circuit of gate diameters at most $g$ has $w\le hg$. A local isometry can be completed to a unitary with fresh pure registers. A dimension reduction by a projection certain on the current state, followed by identification of its range, can be completed in reverse, leaving a pure unused register. This follows by extending orthonormal bases gate by gate. Thus the exact generalized circuits in the question are covered. All unused registers are included when comparing states. The approximate assertion is for these stabilized unitaries, with the stipulated product output on unused registers included in the fidelity. There is no postselection or unrestricted disposal of garbage.

Use squared fidelity $f(\rho,\xi)=\|\sqrt\rho\sqrt\xi\|_1^2$, purified distance $P=\sqrt{1-f}$ and trace distance $D=\frac12\|\rho-\xi\|_1$. Write
$$
 t=P((U\sigma U^\dagger)_T,\tau_T)
$$
for a boundary half-disk $T$ large enough to contain the fixed arrangements in §3 with buffers greater than the propagation and bootstrap scales. The edge data are those extracted in this patch by §7 of [KR] with the overlap convention in §6 below. Denote the ranks (numbers of simples) by $n_1,n_2$ and let $M$ be the maximum of 1 and all the two-to-one fusion multiplicities of both categories.

**Theorem.** Under the geometric and extraction conventions of §§2–3 the following hold.

1. If $n=\max(n_1,n_2)>m=\min(n_1,n_2)$, then
   $$
      f((U\sigma U^\dagger)_T,\tau_T)\le 1-\frac{1-m/n}{3}.
      \tag{1}
   $$
2. If $t<1/(10000M)$, there is a unit and fusion preserving bijection of simple labels. In suitable orthonormal splitting bases, with the unit vertices normalized, the two associators satisfy
   $$
      \max_{\text{entries}}|F_1-F_2|\ \le\ 2700\sqrt{Mt}.
      \tag{2}
   $$
   In particular, exact agreement on $T$ implies unitary monoidal equivalence.
3. For fixed inequivalent categories there is a constant $b<1$ bounding the squared fidelity on $T$. For $K$ separated such patches on which the same pair of categories is extracted,
   $$
                     f(U\sigma U^\dagger,\tau)\le b^K .
                     \tag{3}
   $$
   On regular disks, $K=\Omega(L/(w+r))$ for $w+r$ sufficiently small relative to $L$, where $r\ge1$ is a common bootstrap cutoff. Thus even a fixed positive lower bound on global fidelity requires linear propagation for fixed inequivalent categories.

In particular take the two boundary theories in the question for any finite nonabelian $G$. Their ranks are $|G|$ and the number $k(G)$ of conjugacy classes, by the elementary complex character theorem. Thus $b=(2+k(G)/|G|)/3$ works. For $S_3$ this is **$5/6$ per patch**. This uses the stated identifications of the physical edges. Section 9 gives a stronger independent microscopic result, including a bound of **$5/8$ per patch** for the standard $S_3$ lattice boundaries. No identification of the bulk superselection category with a Drinfeld center is needed.

## 2. Inputs and scope of the theorem

Here are the external mathematical inputs, in detail. This also specifies the meaning of the geometric bootstrap assumptions in the theorem.

* On buffered regions use the information convex $\Sigma(X)$ of [KR, §6]. A state must admit an extension through the artificial cuts by a microscopic collar, agreeing with the reference on every local test disk there and in $X$. One then restricts to $X$. Tests include disks anchored on the physical boundary. Take $r$ large enough to cover the elementary test, collar and deformation scales of both models. All shapes are rounded on scales well above these cutoffs. One may use the respective microscopic tests in each model. Stabilization appends the same fixed pure factors to every element, because pure one-site marginals force tensor products.
* We use the exact bootstrap deformation theorem and its elementary restriction form [KR, Theorem 2 and §§6.1–6.2], [SKK, isomorphism theorem], [SK, §§II–III and Appendix D]. On a bulk disk or a disk with one connected physical arc, $\Sigma$ consists of the reference marginal. For a nested smooth collar change preserving topology **including physical contacts**, restriction is an affine isomorphism with a channel inverse. It preserves trace distances. A deformation is composed of such steps and their inverses. Restrictions to buffered subregions are allowed also when topology changes, without a claim of invertibility. We use A0 and A1 at the larger disk scales as in the bootstrap extension theorem. In particular for a disk $C$ and surrounding shell $B$ relative to the physical disk, $S(C)+S(BC)-S(B)=0$. For a bulk disk $C$ with shell divided into successive arcs $B,D$, $S(BC)+S(CD)-S(B)-S(D)=0$. The latter also bounds $I(A:C\mid B)$ from above for any disjoint $A$ outside $BCD$, by purification and strong subadditivity.
* A disk with two disjoint physical arcs is a half-annulus $N$. Its convex set is the simplex of mutually orthogonal sectors, with the reference as unit. A disk with three such arcs is an $M$ region. Read the two input sectors on the two inner cuts and the output on the enclosing cut, using the same orientation convention everywhere. Its fixed-label set has Hilbert-space dimension $N_{ab}^{c}$, zero meaning empty [KR, Fig. 8, §§6–7]. The word dimension here refers to the underlying Hilbert space, so its density matrices have real affine dimension $(N_{ab}^{c})^2-1$ when nonempty. We use the collar Markov property [SK, Lemma D.3], namely $I(A:X\setminus AB\mid B)=0$ for successive layers $A,B$ starting at one artificial cut of $X$, and the fixed-sector tensor splitting [SK, Proposition D.4, Theorem D.5], as used for boundary regions in [KR, (13)–(14)]. One treats the exterior beyond the physical boundary as trivial. We give the simultaneous choice and purification arguments below. These inputs concern each state separately.
* As in the question, the extracted data form unitary fusion categories (UFCs), using the movement and splitting prescription of [KR, §7] and [KL, §VI]. We assume this single-system identification, including the use of well-separated probes and the unit convention. We do not need a new derivation of the pentagon from entropy inequalities. The role of the extraction premise and the precise overlap experiment are made explicit in §6.
* We use standard finite-dimensional quantum information facts. These are purification, Uhlmann's theorem, fidelity monotonicity and multiplicativity, $D\le P\le\sqrt{2D}$, contractivity of both distances, the triangle inequality for $P$, strong subadditivity, equality in strong subadditivity (Markov direct sum and recovery by a channel on the middle system), and the polar decomposition. In particular a successful orthogonal projection of probability $q$ followed by normalization changes a state by at most $\sqrt{1-q}$ in $P$, by projecting a purification. No continuity bound with a physical Hilbert-space dimension is used.

We work in the usual geometric interpretation of the exact axioms. The finite statement only needs these listed results for the buffered shapes used here. It does not require a continuum limit or a thermodynamic ground-state representation. The claimed scaling with $L$ uses their uniform availability on regular disks. It is not a statement for thin necks, for changes of boundary condition within the experiment, or for approximate bootstrap axioms. Fragment states from Definition 6 are unnecessary for this direction.

## 3. Geometry and a small family of commuting tests

All cuts below are artificial unless indicated otherwise. Draw a half-disk along the edge and remove zero, one or two smaller half-disks centered at separated points on its physical arc. Call the result $X$. It has $k=1,2,3$ physical arcs respectively, and $k$ cuts including the outer cut. The complementary components $E_i$ in the full system are the holes and the part outside the large half-disk. In a collar of each cut one can read its label on a thinner half-annulus. For $k=1$ this label is vacuum. For $k=2$ both readings measure the same charge in the convention of charge enclosed along our interval. In particular the far reading is an output, with no extra dualization.

Here and below a nested sequence of copies of $X$ is obtained by moving every artificial cut, keeping all arcs, collars and gaps thick. The following scale choices describe one way to realize all uses of buffering.

* In a flat chart use sites $0,1,2,3$ at consecutive spacings $s$ on the edge. Use an outer semicircle centered at their midpoint of radius about $6s$ and active hole radii about $s/20$. Take $T$ of radius $12s$ about that midpoint. The operations on consecutive sites can be supported in a half-disk of radius $0.65s$ centered between them, with an enlarged test region of radius $0.8s$. It contains no other marked site. Keep all cap collars near a hole within radius $s/8$ of the site. All these choices have slack.
* Use a finite stack of nested copies for each comparison. For example vary outer radii within $(5.8s,6.2s)$ and hole radii within $(0.04s,0.06s)$. Source cuts for the forward experiment give the larger $X$, target cuts the smaller $X$. Keep the target local cap layers and their $w$-neighborhoods within separate, wider source collar neighborhoods together with the corresponding source $E_i$. Further copies inside the target are available for decoding. Use fresh nested copies for reverse dimension tests. All single-cut readings, including those used to compare labels, can themselves be given several nested collars.
* More formally one first draws these finitely many smooth shapes at unit spacing, placing intermediate cuts strictly in the indicated gaps. To compare two half-annuli on the interval one can shrink, translate and widen them in the half-plane. There is a finite chain of comparisons by inclusions with positive clearance at the artificial cuts. Indeed along a smooth path of thick half-annuli each sufficiently short subpath fits between a slightly thinner and a slightly thicker copy of a shape on it. Take a finite subcover of the parameter interval. Physical contacts slide, retaining two arcs. All these paths can be kept well inside $T$ relative to the edge. This construction only concerns the finite set of readings needed in the proof. Then take $s=C(w+r)$ with $C$ sufficiently large that all positive clearances, including those needed below, exceed $10(w+r)$ after rounding. We do not require a universal numerical $C$ for different lattice regularizations.

The relevant tests have a special cover. For a copy $Y$ slightly thicker than $X$, cover $Y$ by a bulk disk $H$ and $k$ pairwise disjoint end disks $J_i$, each with one physical arc. Inside $Y$ take a band along each physical arc from one adjacent cut to the next. These are the $J_i$. To get $H$, delete a shallower band at each arc. Thus each $B_i=J_i\cap H$ is a thick cross strip, $H\setminus B_i$ is a bulk disk, and each $J_i\setminus H$ is separated from it by the strip. One may choose the bands in disjoint product neighborhoods of the arcs, ending transversely on the cuts. The full widths are small compared with the shortest cut, the deleted widths half as large. In particular every microscopic test disk with its A0 shell in a slightly enlarged $X$ fits in a single cover member. At the seams this follows from the overlap width, and at an artificial cut from the extra clearance in $Y$. Each cover member thickened by $w$ fits in a disk of the same type within a further, larger copy.

Let $Q_J$ be the support projector of the target reference on a cover member, tensored with the identity elsewhere. They commute. Indeed, put $A=J_i\setminus H,\ B=B_i,\ C=H\setminus B_i$. The strip $B$ abuts one arc of $\partial C$. A thin bulk shell $D$ around the remaining arc, ending on the two sides of $B$, completes the bulk A1 configuration and misses $A$. It may go outside $Y$. There is room because $H$ stays in the bulk and the width of $B$ exceeds the shell scale. Thus $I(A:C\mid B)=0$. In the Markov decomposition of the middle space, each occupied block is a product on $AB_L$ and $B_R C$. The two marginal supports in that block impose the left support and the right support respectively, with the corresponding marginal support on the opposite middle factor. The latter contains the respective joint support after tensoring with identity. Hence the projectors commute, also on the unused blocks. This is the support lemma of [KLRS, §5].

A state passing every test reduces on $X$ to a member of $\Sigma_\tau(X)$. In fact for each local disk $C_0$ to be tested in the required extension of $X$, take its relative shell $B_0$ inside a cover member. Support inclusion descends to $B_0C_0$. By A0 a purification of the reference on $B_0C_0$ has $C_0$ independent of the purifier. Every state supported in that reference support therefore has the same $C_0$ marginal. To see this, steer any pure vector in the support by a positive-probability rank-one outcome on the purifier using a Schmidt expansion, then use convexity. This proves the assertion including tests touching the physical edge.

## 4. Transport of local states and the sector obstruction

For $X^+\supset Y\supset X$ as above, feed any $\rho\in\Sigma_\sigma(X^+)$ to the circuit, completing it arbitrarily outside $X^+$. Denote the output restricted to $X$ by $\mathcal U\rho$. This is a channel on the input region since the entire past lies there. On each cover member of $Y$ the unprojected output equals the circuit's reference output there. Indeed its past lies in a buffered disk within $X^+$ with zero or one physical arc, where the source marginal is prescribed. Thus each projector has success probability at least $1-t^2$ by fidelity monotonicity for its two-outcome measurement. Their product succeeds with probability at least $1-(k+1)t^2$. By §3, whenever this is positive there is $\xi\in\Sigma_\tau(X)$ with
$$
             P(\mathcal U\rho,\xi)\le\sqrt{k+1}\,t .
             \tag{4}
$$
The same experiment works in reverse in the interior of $T$ relative to the edge. In fact on any region whose $w$-thickening is in $T$, the restriction of $U^\dagger\tau U$ is within $t$ in $P$ of the corresponding $\sigma$ marginal, by applying the inverse causal channel to the two states compared on $T$.

There is also a decoder on the **unprojected** output. For any $X^-$ with its $w$-thickening in $X$, applying the inverse circuit and reading $X^-$ gives exactly $\rho_{X^-}$. This follows from the operator identity $U^\dagger U=1$ and the two causal inclusions. In particular any set of perfectly distinguishable source states that remain so on $X^-$ gives a POVM on $X$ identifying their actual outputs with certainty. For the corresponding $\xi$ the same measurement succeeds with probability at least $1-(k+1)t^2$ on each input. This uses the two-outcome measurement of the correct effect and (4).

Apply this to the $n$ orthogonal extremals of a half-annulus on the higher-rank side, using the reverse experiment when necessary. The thinner reading still distinguishes them by the restriction theorem. For any encoding of $n$ equally probable messages as mixtures of $m$ fixed states, the optimal average decoding probability is at most $m/n$. Indeed if $p_{ij}$ are the encoding probabilities and $q_{ij}$ the chances to guess $i$ on state $j$, then
$$
 \sum_{i,j}p_{ij}q_{ij}\le\sum_j\sum_i q_{ij}=m .
$$
Thus $1-3t^2\le m/n$, proving (1), also trivially when the projection bound is nonpositive.

For the rest of the argument suppose $t<1/(10000M)$. Use the **per-input** decoder bound even when the ranks are very large. For each input label $i$, some output label $j$ has $q_{ij}\ge1-3t^2>1/2$, because the average over the approximating mixture for that input is at least $1-3t^2$. Two different inputs cannot choose the same $j$ since $\sum_i q_{ij}=1$. Thus the higher rank injects into the lower, so the ranks coincide. Apply the same argument in the forward direction and write $j=\pi(i)$ for the resulting bijection. On any other label $q_{ij}\le3t^2$, so the mixture $\xi$ for $i$ has weight outside $\pi(i)$ at most $3t^2/(1-3t^2)$. Consequently
$$
 D(\mathcal U\rho_i,\tau_{\pi(i)})\le
 \sqrt3\,t+\frac{3t^2}{1-3t^2}\le 3t ,
 \tag{5}
$$
where the last inequality includes $t=0$. The reference gives $\pi(1)=1$ since two different sectors have trace distance 1.

The permutation must be consistent throughout the **interval**. For nested comparison windows, restrict the larger unprojected experiment to the smaller output. It equals the experiment using the corresponding restricted input, by causality. Restriction carries the ideal extreme labels to the corresponding extreme labels. Two different answers in (5) would have distance at most $6t<1$. The same argument allows changing either buffer independently, using a common larger input or smaller output. Along the finite paths of §3 this proves equality in transported label coordinates, without adding errors along the path. Use the same paths in the two systems, in the unbraided boundary interval convention of [KR]. Equivalently one can work with round half-annuli and translations along a line, connecting to them by collar changes. Homotopies in this family give the same identifications by subdividing into small rectangles with a common thickening and using transitivity of restriction. Finally, composing a forward reading with a reverse reading on successively thinner copies returns the exact source restriction before approximation. Contractivity and (5) give error at most $6t$ for the composition of the ideal permutations, so they are inverses.

## 5. Fixed labels, common boundary factors and multiplicities

We record some details to ensure that all the later choices are simultaneous. A label on a cut can be read on any of several parallel strips. On a wider strip the state is a mixture of extreme labels. In each term the readings on thinner strips are deterministic and identical in transported coordinates. To resolve several labels at once, first extend $X$ a little through its cuts by the deformation theorem. Read the labels there on disjoint strips outside $X$ leaving the microscopic extension collar untouched. The conditional restrictions on $X$ belong to $\Sigma(X)$. Indeed every local test with an A0 shell in the untouched extension is unchanged by conditioning, by the support argument of §3. The parallel inside readings have the prescribed labels. Discarding the outcomes gives the original restriction. Thus the joint label probabilities give a convex decomposition into the fixed-label sets. Distinct tuples are orthogonal.

For a tuple $I$ with nonempty set write three successive strips $A_i,B_i,D_i$ in $X$ inward from each artificial cut, all mutually separated from the other cuts' neighborhoods. On the occupied subspace use the splitting
$$
 B_i=(L_i\otimes R_i)\oplus B_i^\perp,\qquad
 \Lambda_i=A_i L_i .
$$
Here and below tensor factors denote Hilbert spaces, and a formula on the occupied summand is understood via its isometric embedding. With $a_i$ the label of cut $i$, the fixed-label set has the form
$$
       \Sigma_I(X)=
       \left\{\left(\bigotimes_i \lambda_{i,a_i}^{\Lambda_i}\right)
                    \otimes \omega:\ \omega\in\mathcal S(V_I)\right\},
       \tag{6}
$$
where $V_I$ is a subspace of the remaining factors and $\mathcal S$ denotes all density matrices. In particular the same splitting and $\lambda$ at a given cut can be used for **every** placement and choice of distant charges in our finite experiment.

Here is the splitting argument of [SK, Appendix D] with the locality of the choices explicit. First consider just the strip $A_i B_i D_i$ with its fixed extreme marginal. By $I(A_i:D_i\mid B_i)=0$ this marginal is a direct sum of product blocks with orthogonal middle supports. Every positive-weight block, reduced to $B_i$, lies in $\Sigma(B_i)$. Indeed each block is a component of the strip state, so its support is contained in the strip support. Each local test of the microscopic extension of $B_i$ has an A0 shell in the strip and the support argument of §3 applies. But the original marginal on $B_i$ is extreme by collar restriction. Every such block must give that very marginal. Orthogonality forces just one occupied block, which gives the factors $\lambda_{i,a_i}$ and a state on $R_iD_i$.

By the collar Markov property $I(A_iB_i:\mathrm{rest}\mid D_i)=0$, any larger state with these labels is obtained from this marginal by a recovery on $D_i$ alone. The recovery can depend on the larger state. It never touches the displayed near factor. Factoring the disjoint near factors successively gives the product, also jointly, since the recovery statement gives a tensor factor independent of *everything* else.

For the full state-space assertion in (6), choose a mixture whose residual support spans the union of the residual supports. A finite mixture suffices by finite dimensionality. Extend each cut through one extra layer $A_i'$ using recovery on $A_i$ (the same Markov property applied to a collar extension). Only the fixed factors change. Replacing the remaining density matrix by any pure vector in its support gives a positive-probability component of this extension. Its restriction to $X$ is admissible by A0 as in §3. The label readings in the mixture are extreme so every component keeps the labels. Convexity gives the entire state space. For $k=1$ the singleton has residual dimension one. For $k=2$ each single sector also has dimension one.

Consider now a forward experiment for any such tuple. Each inside reading in the actual output is within $3t$ of the desired sector by (5), using a slightly larger source reading. The approximant in (4) is within $2t$ of the actual output in trace distance. By a union bound on its $k$ readings and the preceding decomposition, the approximant has mass at least $1-15t$ in the desired tuple. Conditioning that mixture costs at most $15t$ in trace distance. Thus every actual output is within
$$
                \eta=17t
                \tag{7}
$$
in trace distance of (6) for $\pi I$. In particular nonemptiness is preserved in both directions.

Take $p=\dim V_I$ orthonormal source basis states in the residual factor of (6). They are perfectly decoded on $X$ by §4 since restriction to $X^-$ preserves orthogonality. On the approximating target block of dimension $q$ the decoder induces a POVM $H_j$ on its residual space, obtained by feeding in the fixed $\lambda$ factors. If $\omega_j$ are the approximating residual states, then
$$
       \operatorname{Tr} H_j\omega_j\ge1-\eta,\qquad
       p(1-\eta)\le\sum_j\operatorname{Tr}H_j=q .
$$
Since $p\eta<1$, $q\ge p$. Reverse testing gives equality. This proves preservation of all fusion multiplicities, including zeros. For each $j$ the top eigenvalue of $H_j$ is at least $1-\eta$ and the sum of its other eigenvalues is at most $p\eta$ by subtracting the other top eigenvalues from the total trace. Its top eigenvector $v_j$ consequently satisfies
$$
        \langle v_j|\omega_j|v_j\rangle
                \ge 1-\eta/(1-p\eta)\ge1-2\eta .
        \tag{8}
$$
The estimate is used only for complete orthonormal calibration lists, never for a hand-picked subset of a multiplicity space.

## 6. The overlap experiment on a finite disk

Here is a precise implementation of the input edge extraction. A **cap** at cut $i$ and label $a_i$ means a fixed purification $c_{i,a_i}$ of $\lambda_{i,a_i}$ using $E_i$. Enlarge $E_i$ with pure helper registers if needed. For the comparisons we can put them deep in the holes or well outside the outermost cut, in the common parts of the corresponding complementary components. Use the identity on all extra registers in $U$. No assumption about accessible physical gates on the large outer complement is needed. These are vector choices in a proof.

Replace each $\lambda$ in (6) by its cap vector and take a unit vector of $V_I$. This gives a pure full-system probe. Use the **same** cap per position and label, including the outer cut, in every experiment. A unit among the active sites is represented by no hole. The outer cut carrying total charge $d$ is always present, even for $d=1$. This implements a remote compensating charge. For no active holes use the singleton anchored disk with its outer vacuum cap. These choices are the local purifications of [KR, §7.1]. In particular they do not purify distinct cuts with an entangling unitary across the cuts.

Two facts about probes will be useful.

* The joint state on widely separated neighborhoods $E_i$ plus any specified wider adjacent strips is a product depending separately only on the individual labels and cuts. Keep room for two more strips between these neighborhoods. To prove it first omit $E_i$. Use (6) with each $A_i$ widened to include the specified strips and the original $A_i B_i$. Tracing the remaining factors gives the asserted product of strip marginals. Restore $E_i$ by the local channel replacing the original $\lambda$ with its pure cap on the occupied splitting. This proves the statement even for the outer component, with arbitrary fusion vector.
* In an anchored operation disk containing just one active hole the reduced state is fixed by its position, charge and cap. Before restoring the cap the punctured disk is a half-annulus with the specified extreme on a thinner collar, hence that same extreme by restriction isomorphism. With no hole the disk has the reference marginal. Both observations require buffer space around the operation disk and apply irrespective of remote charges.

Use the one-dimensional probes $|a_j\rangle$ with one active charge at $j$ and output $a$, including the empty probe for $a=1$. Use orthonormal probes $|a_1,b_2;c,\mu\rangle$ for two sites with output $c$ and $\mu=1,\ldots,N_{ab}^c$. If one input is the unit use the corresponding single probe. A movement $M^a_{ij}$ takes $|a_j\rangle$ to $|a_i\rangle$, and a split $S^{ab}_{c,\mu}$ takes $|c_1\rangle$ to the corresponding two-site probe. Both can be chosen unitary on the relevant consecutive-site operation disk. Outside the disk, before restoring the outer cap, the region up to the outer cut is a half-annulus with the common output sector. Restoring the common outer cap keeps the complement identical. Thus the assertion follows from purification uniqueness. Use identity for unit movements and $S^{a1}_a$, and $S^{1b}_b=(M^b_{12})^\dagger$. The directions in $M_{ij}$ are destination first.

We spell out why local calibration suffices even in the middle of a word. At the start, away from the active holes and outer complement, the exterior obeys all local tests, each hole has its specified pure cap and its parallel sector readings, and the two local marginal statements above apply. After a calibrated operation, all test disks meeting its support, outside the new holes, have the calibrated output marginals. This follows by evaluating on the enlarged operation disk, whose input has the calibrated marginal. Tests away from the support are unchanged, with any disappearing hole wholly inside the operation disk. New cap neighborhoods and thin label readings also have their calibrated marginals, and remote ones are untouched. For the next one-hole operation disk, the exterior marginal between its boundary and the hole is therefore in the appropriate half-annulus convex set **after a small inward trim at both cuts**. The trim supplies the required microscopic extension. Its label is read in the surviving strip so it is the unique extreme. To recover the full local marginal right up to and inside the hole, the following detail avoids any assumption of extendibility through the cap.

Choose the near layer $A_i$ thicker than the trim, with the label reading beyond $A_i B_i$. In the trimmed marginal $B_i$ and the remainder outward are still present. They agree with the calibration by the preceding half-annulus argument. The untrimmed state has the pure factor on $E_i A_i L_i$ by the cap test, hence is a product of this vector with the state on $R_i$ and the rest. The latter is already determined by tracing $L_i$ in the trimmed marginal. This restores the desired marginal. For an empty operation disk just trim its outer edge and use the disk singleton. Use a margin between the enlarged disk and the next spectator, as in §3. This proves the assertions inductively for the finite words below. In particular no prior action on a spectator multiplicity space is being assumed for the circuit or the calibrated operators.

Use the two words of [KL, (6.16)–(6.17)], acting from the right,
$$
\begin{aligned}
  \ell_{e\mu\nu}
   &=M^b_{12} M^a_{01} S^{ab}_{e,\mu} M^c_{32} S^{ec}_{d,\nu}|d_1\rangle,\\
  r_{f\kappa\lambda}
   &= M^c_{32} S^{bc}_{f,\kappa} M^f_{12} M^a_{01} S^{af}_{d,\lambda}|d_1\rangle,\\
  F^{abc}_{d;\,f\kappa\lambda,e\mu\nu}
   &=\langle r_{f\kappa\lambda}\mid\ell_{e\mu\nu}\rangle .
\end{aligned}
\tag{9}
$$
They only require operations on a single charge and vacant neighboring site, or on two vacant sites in a vacuum split. In particular the second split in each word uses the *same* positions 1 and 2 as the first. This realizes the two parenthesizations in [KR, (25)], putting splits back at their calibration sites by movement as in [KR, (18)]. The vertex dimension normalizations in that diagram multiply to the same $(d_a d_b d_c/d_d)^{1/4}$ on both sides.

For example the successive site contents of the two words are shown below, with a dash for a vacant site. Replace any label equal to the unit by a vacancy.

| Step | Left word, sites 0 through 3 | Right word, sites 0 through 3 |
| --- | --- | --- |
| Start | $(-,d,-,-)$ | $(-,d,-,-)$ |
| 1 | $(-,e,c,-)$ | $(-,a,f,-)$ |
| 2 | $(-,e,-,c)$ | $(a,-,f,-)$ |
| 3 | $(-,a,b,c)$ | $(a,f,-,-)$ |
| 4 | $(a,-,b,c)$ | $(a,b,c,-)$ |
| 5 | $(a,b,-,c)$ | $(a,b,-,c)$ |

For fixed caps, any changes of movements act on the calibrated inputs by phases $z^a_{ij}$ and changes of splits by unitary matrices $\beta^{ab}_c$ on the calibration lists. Equality on the calibrated input implies equality on any allowed spectator input by the squared norm of the difference, which is an expectation on the operation disk. Thus these changes give precisely the usual change of splitting bases in (9), with matrices $\beta^{ab}_c z^b_{12}$. Indeed $z^a_{01},z^c_{32}$ cancel and the remaining ratio is $z^b_{12}/z^f_{12}$. Unit vertices stay normalized by the inverse movement convention. A change of purification at a fixed splitting acts by a unitary in $E_i$ controlled on a disjoint parallel sector reading. On the vacuum with no hole that reading is vacuum, so the active-site control can be the identity there. For the outer cap it is common to a given total charge and cancels. Conjugating the operations by these controls keeps their supports inside the allowed enlarged intervals. For the outer control take its reading far outside all operations. This explains directly the gauge freedoms used here. In particular neither transposition nor complex conjugation is allowed as a gauge. The extraction premise identifies (9) with the given UFC data up to these ordinary gauges. No conclusion about a UFC is inferred just from an affine map on density matrices.

## 7. Simultaneous control of the purifications

Choose all the source calibration lists in §6. For the empty list of holes, each one-hole probe, and each two-hole basis state $x_j$, use §5 for its exterior. The actual output of the full vector $y_j=Ux_j$ reduced to the smaller target exterior is exactly the unprojected state there by causality. By (7), (8) and the triangle inequality for $P$, it has purified distance at most
$$
                        u=2\sqrt{2\eta}
$$
from the target $\bigotimes_i\lambda_i\otimes |v_j\rangle\langle v_j|$, suppressing $\pi$ in the indices. Uhlmann gives a pure vector $\zeta_j$ on $\bigotimes_i(E_i\Lambda_i)$, purifying $\bigotimes_i\lambda_i$, such that $y_j$ is within $u$ in $P$ of $\zeta_j\otimes v_j$. The $E_i$ here and in the rest of this section are the target components. At this stage $\zeta_j$ could entangle different cuts.

To isolate the near factors, use a local channel on each $E_i A_i B_i$ that extracts $E_i\Lambda_i$ by the split and discards $R_i$, sending the unoccupied summand to a separate erasure flag. First project onto the occupied summand versus its complement, so that the success effects back on the original space are literal embedded projectors. Apply these channels to the actual output. **The result is exactly a product** $\bigotimes_i \gamma_{i,a_i}$, with factors common across all lists using that cut and charge. Indeed backward propagation of the distinct neighborhoods lies in disjoint wider source neighborhoods as specified in §3. Their input marginal is a product by §6. Conjugating a product of observables is multiplicative, which proves the claim for every product observable. This step needs a causal unitary and would fail for some noisy channels.

The product has $P$-distance at most $u$ from the pure $\zeta_j$. Its largest eigenvalue is at least $1-u^2$, so the same is true separately of every $\gamma_{i,a_i}$. A top eigenvector $z_i$ lies in the nonerased summand, since erasure probability is at most $u^2<1/2$. It has distance at most $u$ from $\gamma_{i,a_i}$ in $P$. By tracing the comparison with $\zeta_j$, the $\Lambda_i$ marginal of $z_i$ is within $2u$ in $P$ of $\lambda_i$. Uhlmann now gives a cap $c_i$ purifying exactly $\lambda_i$ within $2u$ of $z_i$. All choices here can be made **once per cut and charge**, because $\gamma_{i,a_i}$ and $\lambda_i$ are common. Hence each actual output passes its corresponding pure cap test with failure probability at most $9u^2$.

On the occupied summands, also project the remaining factors onto $V_{\pi I}$. Extend by zero off those summands. This commutes with the cap tests and fails with probability at most $\eta$ by (7). The joint projector $Q$ projects precisely onto the target capped subspace with the chosen caps and has
$$
           \|(1-Q)y_j\|^2\le 27u^2+\eta=217\eta.
           \tag{10}
$$
It has the correct rank $p$. Write $Y$ for the isometry with the $p$ columns $y_j$. Then $\|(1-Q)Y\|\le\sqrt{217p\eta}<1$ in operator norm by the sum of the squared column errors. The isometric polar factor $Z$ of $QY$ is onto the target capped subspace. Its distance from $QY$ is at most $\sqrt{217p\eta}$ since every singular value lies between $\sqrt{1-217p\eta}$ and 1. Thus for every list there is an orthonormal target list with columns $x'_j$ such that
$$
            \|Ux_j-x'_j\|\le e_0=2\sqrt{217 M\eta}.
            \tag{11}
$$
This includes the one-dimensional lists, which fix the phases of the chosen single probes. Use them also when a split has a unit input. If $t=0$ these are exact equalities of vectors with common local caps. This is the step that upgrades transport of local states to transport of complex overlap data.

## 8. Associator comparison and amplification

Calibrate target moves and splits as in §6 with the lists just chosen. For each elementary operation $O$ with corresponding $O'$ in the other system, (11) on its calibrated input and output gives
$$
                \|(O-U^\dagger O'U)|c_j\rangle\|\le 2e_0
$$
with the appropriate single or empty input. The squared norm is the expectation of an operator supported in the enlarged operation disk. By the induction in §6 the bound is identical on each actual source input at that step of (9), even with a spectator. Unitarity and telescoping over five operations, including the initial vector error, give $\|U\ell-\ell'\|,\|Ur-r'\|\le11e_0$. Hence
$$
            |F_1-F_2|\le 22e_0
              =44\sqrt{217\cdot17\,M t}\le2700\sqrt{Mt}
$$
entrywise. This proves (2).

For completeness, given the preserved labels, unit and multiplicities, take skeletal finite direct sums of the simples. The chosen vertex bases identify the decompositions of all pairwise tensor products. The functor relabeling simples and acting identically on coefficient matrices has unitary tensorators from these identifications. Its two triple-product composites agree precisely when the two matrices (9) agree, by expressing both composites in the two tree bases. Unit coherence follows from normalized unit vertices. Extension over direct sums gives a fully faithful and essentially surjective unitary monoidal functor. Conversely any unitary monoidal equivalence gives such bases by transporting the splitting isometries. This proves the claimed implication at $t=0$.

For fixed inequivalent categories with isomorphic fusion rules define $\Delta$ as the smallest maximum absolute entry difference over fusion-preserving relabelings and normalized unitary vertex basis changes on both sides. This minimum exists by finiteness and compactness and is positive by the preceding paragraph. Put
$$
 t_*=\min\left\{\frac{1}{10000M},\frac{\Delta^2}{2700^2 M}\right\}.
$$
Omit the second term if there is no fusion-preserving relabeling. We have $t\ge t_*$, so $b=1-t_*^2$ works, improved by (1) when applicable. For instance in the pointed $\mathbb Z_2$ cases with normalized associators $1$ and $(-1)^{abc}$, the normalized gauge cancels on $(1,1,1)$ in additive bit notation. Thus $\Delta=2$ even though the sector and fusion counts agree.

Separate the $T$'s so that even their $w$-neighborhoods fit in disjoint anchored disks with room for surrounding A0 shells. The target marginal on the union is a product by A0, separating one disk from all others successively. So is the output marginal, by the identical argument on the source disks and the multiplicativity of operator conjugation. Fidelity is nondecreasing under restriction and multiplicative on products, giving (3). A regular boundary arc of length proportional to $L$ accommodates a number proportional to $L/s$ of the fixed charts, at fixed separations in units of $s$. This proves the scaling assertion. For exact circuits one such chart suffices, even without fixing categories across sizes.

## 9. A direct lattice theorem for the two subgroup boundaries

Here is an independent quantitative result for the entry point of PC-11696. It uses neither §2's bootstrap results nor the extraction premise. It also gives a larger fidelity gap in this example.

Use a large square grid disk with one $\mathbb C[G]$ per edge, arbitrary fixed edge orientations and width measured in lattice spacings (use the sup norm of edge midpoints). The two states are the equal positive superpositions of **distinct** configurations
$$
                        x_{ij}=h_i^{-1}h_j
$$
over vertex labels $h_i\in G$. In the pinned state $\psi$ fix all physical boundary vertices to $1$. In the free state $\phi$ allow all of them to vary and quotient by common left multiplication. These are the untwisted subgroup boundaries $K=\{1\},G$ respectively in the lattice convention of [QD, §IV A], with the one-dimensional pinned boundary edge spaces embedded by product padding. Indeed flatness on all faces is equivalent to the displayed potential representation, by path independence on a disk. The vertex averages independently right multiply vertex potentials, at interior vertices in the pinned model and at all vertices in the free model. Identity boundary edges force common boundary potentials up to the common left gauge. In each case the imposed averages act transitively on the allowed configurations, giving the unique normalized ground vector up to phase. The projectors commute since flatness is gauge invariant and distinct vertex actions commute. These are the usual group-label and representation-label examples in the question. The microscopic proof uses only the vectors just specified.

**Lattice theorem.** For any integer $q\ge2$, on each of $K_0$ well separated straight-side patches of length and depth $O((q+1)(w+1))$ as below, every stabilized radius-$w$ unitary obeys
$$
     f(U\psi U^\dagger,\phi)
       \le \left[\frac{k(G)}{|G|}
                    +\frac{1-k(G)/|G|}{q}\right]^{K_0}.
       \tag{12}
$$
Pure states here denote their projectors. Inversion gives the same global bound in the other direction. Thus every nonabelian finite group gives a linear propagation lower bound for fidelity bounded below by a positive constant, already with $q=2$. At $q=4$ the factor is $5/8$ for $S_3$.

### Local marginal calculation

For the pinned model we can fix arbitrary boundary values $h_b$. On an edge set $F$, tracing the other edges keeps precisely the pairs $h,h'$ with
$$
       h'_i=k_D h_i\quad (i\in D)
$$
on each component $D$ of the graph of complementary edges, with isolated vertices included. A component containing a pinned vertex has $k_D=1$. This follows by equating the two edge variables on each traced edge. In particular suppose the tested edge set is a union of separated filled grid patches, the complement having one exterior component meeting the boundary and otherwise only isolated vertices. All edges on or inside the patch polygons are included. If the pinned values are constant on each patch contact, the reduced state is the same as for the pinned vacuum. Multiply both potentials on each patch on the left by the inverse of that contact value. This preserves all retained variables, preserves equality at interface vertices and leaves the interior pairs unrestricted. The exterior values are summed out independently with identical counts, even if pins change there. Moreover the joint reduced state factors over these disjoint patches. Indeed the interface potentials are shared between bra and ket but summed independently at each unpinned interface vertex, and interior unpinned potentials are summed independently on the two sides. The common normalization is the product of the individual normalizations, as also follows by trace one. For the free state fix one exterior potential to $1$ to remove the global redundancy. The same argument gives factorization. These facts apply also to the rectangular and bent patches below. A filled grid polygon here has no slits and has connected exterior with room for at least one exterior row of edges at each nonphysical side.

### A compressed operator bound

Let $Y$ be a filled U-shaped strip joining two disjoint intervals on a straight physical side. Its two artificial cuts are paths of edges, including their endpoints on the physical side. On $Y$ impose the free model's face tests everywhere and the vertex tests at all vertices except those on the two cuts. Include tests for pure target helper registers at every edge in $Y$. Helpers at other locations can be grouped with nearby edges at a constant increase in $w$.

Write $P_Y$ for the joint projector. For every operator $O$ supported away from all cut vertices and their incident edges, the possible compressions $P_Y O P_Y$ on the joint range span a complex vector space of dimension at most $k(G)$. To prove this, a basis of that range consists of normalized orbit sums for fixed potentials on the cuts, written $[h_-,h_+]$ modulo a simultaneous left multiplication. Interior choices are all averaged and different orbits are disjoint. Pure helpers can be contracted. A matrix entry between $[h_-,h_+]$ and $[h'_-,h'_+]$ vanishes unless the two configurations agree on all tangential cut edges. Each cut path is connected, so this means
$$
                       h'_- = l h_-,\qquad h'_+=r h_+
$$
for some uniform left multipliers $l,r$. Arbitrary independent right multiplications at the cut vertices preserve the joint range, permute its basis and commute with $O$. Therefore the entry is unchanged by setting all the unprimed potentials to $1$ by these simultaneous changes. The primed pair can now be represented by $(1,l^{-1}r)$ constant on the two cuts. Residual common right multiplication and a compensating left multiplication conjugate $l^{-1}r$ arbitrarily. There are at most $k(G)$ possible classes of nonzero entries, proving the bound. It imposes no commutation condition on $O$ at vertices inside the strip.

Consequently for $n=|G|$ states supported on this joint range, any $n$-outcome decoder away from the cuts has average success at most $k(G)/n$. The matrix of outcome probabilities has rank at most $k(G)$ by the compression bound. It is stochastic, so every eigenvalue has modulus at most one by the induced norm, and its trace is at most its rank. The average success is its trace divided by $n$.

### Construction of the tests

For explicit coordinates let $u=10(\lceil w\rceil+2)$ and give the following coordinates in **units of $u$**, with physical side $y=0$. Use
$$
\begin{split}
 Y={}&([0,4]\cup[4+q,8+q])\times[0,12]\\
     &{}\cup [4,4+q]\times[8,12],\\
 T_0={}&[-4,12+q]\times[0,16].
\end{split}
$$
Use full unit lattice cells in this union and all incident edges. Keep $T_0$ and a buffer away from corners and other physical sides. The decoder path starts at $(2,0)$, goes to $(2,10)$, across to $(6+q,10)$, then down to $(6+q,0)$. The product of edge labels inverted when traversed backwards gives the relative potential of its endpoints. Even its $w$-thickening misses every edge incident to the cuts.

For each $g\in G$ form the pinned probe $\psi_g$ by fixing bottom potentials to $g$ between $x=4+q/2$ and $x=10+q$ and all other boundary values to 1. Padded edge spaces allow the two jump edges. The path outcome is $g$ with certainty. Conjugate this measurement by $U$ to decode $U\psi_g U^\dagger$ within $Y$ away from the cuts.

Partition the tests by their centers (face center, vertex, or helper edge midpoint). Panel $j$ contains centers with $4+j\le x<5+j$, $0\le j<q$. Keep also a permanent group of all remaining tests. For each $j$ test every group **except** panel $j$. All tests are within $T_0$. The input past of this product fits in two disjoint filled bent patches, each meeting the physical side at just one foot. Indeed split the arch at the two vertical sides of the omitted panel, retaining the closed left and right portions, then thicken each in the sup norm by $\lceil w\rceil+2$ lattice spacings, clipping at the physical side. This covers every past because test supports extend at most one lattice spacing from their centers. The two thickenings leave a gap of at least $0.8u$ and avoid the pin changes on the bottom side. The complement is connected around and between the feet via the gap, except for isolated interior vertices. Thus the local marginal calculation applies. At the extreme panels a portion can simply be a tower. The product outcome distribution for this omission on each output probe agrees with that on $U\psi U^\dagger$.

Put $f_0=f((U\psi U^\dagger)_{T_0},\phi_{T_0})$. Each omission passes with probability at least $f_0$ because the target passes with certainty. All projections commute. On any joint outcome failing the full test at most one omission can pass. Hence the probability $p_g$ of full success satisfies
$$
             q f_0\le 1+(q-1)p_g .
$$
On projection and normalization the path decoder still succeeds with probability at least $p_g$, by the projection and measurement bound used in §4. If $p_g=0$ take any state in the joint range for that input. By the compressed operator bound the average of $p_g$ is at most $k(G)/|G|$. This gives the single-patch bound in (12). Separate the rectangles even after past thickening, with room between them and away from corners. Their target marginals and their output marginals factor by the local calculation and causality, proving (12). For a fixed $q$ the number that fit on a side is of order $L/(w+1)$ for sufficiently small $(w+1)/L$. This completes the independent lattice proof.

## 10. Open direction and verification limits

This argument does not construct a whole-disk circuit from a monoidal equivalence. In particular the fragment boundaries used to open holes in a bulk reduction need not be the physical termination. The proof gives no compatible replacement of that collar and makes no assumption identifying those two boundaries. The sufficient direction of PC-11696 remains open here.

The accompanying verifier checks finite instances and the numerical inequalities identified in the README. Its output is not a formal proof of the bootstrap inputs, the existence of the geometric charts, or the theorem for arbitrary states.

## References

* [Problem PC-11696, Physics Commons](https://openrsi.foundation/openrsi-physics/commons/p/PC-011696/), [collection DOI](https://doi.org/10.5281/zenodo.25305117).
* [KR] [Classifying 2D topological phases: mapping ground states to string-nets](https://arxiv.org/abs/2405.17379), especially Definitions 4–6, §§6–7 and the end of §10.
* [SKK] [Fusion rules from entanglement](https://arxiv.org/abs/1906.09376), information convex, extension and isomorphism results.
* [SK] [Entanglement bootstrap approach for gapped domain walls](https://arxiv.org/abs/2008.11793), especially Appendix D, with the trivial medium on the exterior side for a physical boundary.
* [KL] [Microscopic definitions of anyon data](https://arxiv.org/abs/1910.11353), §VI C–D.
* [KLRS] [Strict area law implies commuting parent Hamiltonian](https://arxiv.org/abs/2404.05867), §5.
* [QD] [Characterizing topological order by the information convex](https://arxiv.org/abs/1801.01519), square-lattice subgroup convention and Eqs. (29)–(30).

