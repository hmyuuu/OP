# From a local perimeter Gram operator to exact bootstrap disks

**PC-11693 · Partial Result**

## 1. Claim and conventions

Here is a sufficient condition on a **single scale** of a tensor network. It gives a uniformly gapped path including the physical edge. It allows noncommuting interactions of arbitrary fixed finite-range strength around a block, an extensive logarithm of the Gram operator, and nonzero correlations at arbitrarily large distances in the input. No estimate on an interpolating family of tensors is assumed.

The missing step for the general problem is substantial. A gap with a gapped edge is not known here to imply the existence, even within the phase, of tensors with the specified virtual symmetry and perimeter Gram estimate.

**Equivalence.** Use square arrays of blocks with a fixed finite number of bounded-dimensional spins per block. We allow one fixed blocking, on-site changes of basis, and stabilization with product spins with on-site penalties. Two Hamiltonian families are equivalent if after stabilization they are endpoints of a piecewise smooth path of uniformly bounded finite-range interactions with uniformly bounded term density and a uniform positive gap above a constant-rank ground space. Bounds are independent of array size. We use square tori and rectangular disks, with the same bulk interactions outside a fixed-width edge strip. We can also use just the disk version. A state-family result means existence of such parents with the specified ground spaces. An already given uniformly gapped parent with the **same** ground spaces can be used too. Shift both Hamiltonians by their ground energies and interpolate linearly. Each dominates its gap times the common excited-space projector. Energy shifts only fix a scalar convention. We do not identify Hamiltonians by anyon data.

**Input.** Let $G$ be any finite group of order $q$, with real left regular matrices $L_g$ on $\mathbb C[G]$. Use a square coarse lattice. Each block $x$ has a virtual ring of four sides of $m$ cells each. Each cell carries the regular representation, optionally with a trivial multiplicity factor. Matched cells on opposite sides of a bond have identical bases and are joined by normalized maximally entangled pairs. Order cells by geometric position. Write

$$
 U_x(g)=\bigotimes_{i\in x}L_g,\qquad P_x=q^{-1}\sum_g U_x(g)
$$

with multiplicities implicit. A projected entangled pair state (PEPS) applies a linear map $A_x$ from each ring to the physical block. The maps may already be contractions of smaller tensors. Scalars per block are immaterial. Take a translation-invariant or fixed periodic bulk prescription, or use the estimates uniformly in the block data if translation symmetry is unnecessary.

Suppose, after scalar normalization, the following Loewner inequalities hold at every block, with $0\le\epsilon\le10^{-10}$.

$$
 (1-\epsilon) P_x e^{2K_x}P_x\le A_x^* A_x\le (1+\epsilon)P_x e^{2K_x}P_x . \tag{1}
$$

Here $K_x=\sum_I k_I$ is Hermitian with Hermitian terms on cyclic intervals. Every term commutes with the simultaneous action on its interval. The same conclusion holds if only the sum is invariant, by averaging the terms. Require uniform bounds

$$
 \sup_i\sum_{I\ni i}\|k_I\|\le b,\qquad
 \sup_i\sum_{I\ni i}e^{\mu |I|}\|k_I\|\le j,\qquad \mu>2b. \tag{2}
$$

For range at most $r$ one can choose any $\mu>2b$ and take $j=b e^{\mu r}$, possibly very large. All norms without subscripts are operator norms. The size $m$ is fixed independently of system size.

**Theorem.** For every $q,b,j,\mu$ as above and all sufficiently large $m$, (1)–(2) imply that the PEPS family, with the disk termination and torus sectors specified below, has local gapped parents in the phase of the untwisted finite-group flat-connection model. This phase contains an exact representative satisfying Definitions 4–6 of [Classifying 2D topological phases, Section 4](https://arxiv.org/html/2405.17379v1#S4), with the lattice convention in Section 2. The construction on the disk gives a unique ground state. On a torus take the span obtained by inserting all flat group backgrounds into the bonds, as detailed in Section 6. For the trivial group the conclusion is the product phase. No gap hypothesis on a canonical PEPS parent is needed. For uniformly bounded physical and virtual cell dimensions, the ordinary $2\times2$ open-tensor-image parent itself has a uniform gap, as proved in Section 8.

Here are sufficient sizes. Set

$$
 a=e^{2b+4j},\quad B=j e^{4j},\quad \kappa=e^B,\quad
 \alpha=\kappa^{-8},\quad \delta=\sqrt{1-a^{-4}},\quad \lambda=\mu-2b.
$$

Choose integers $N\ge 6,w\ge1$ and require

$$
\begin{aligned}
 d_N&=2(1-\alpha^2)^{N-3}
 +(q-1)\,[1-\alpha^2(1-\delta)]^{\lfloor (N-3)/2\rfloor},\\
 \kappa^{16}\sqrt{q d_N}&\le 10^{-9},\\
 4NB e^{8NB} e^{-\lambda w}&\le10^{-10},\qquad m\ge N(2w+1).
\end{aligned}\tag{3}
$$

Take $N$ first and then $w$. There is no requirement that estimates hold in adjacent blocking sizes. In particular, when $m$ is large enough, the criterion can be applied to a single blocked tensor. These bounds favor a short proof over a practical block size.

**Relation to previous work.** The use of a boundary operator is motivated by [Locality at the boundary implies gap in the bulk for 2D PEPS](https://arxiv.org/abs/1709.07691). The approximate factorization method there concerns a gap using a family of overlapping regions. [Classifying quantum phases using Matrix Product States and PEPS](https://arxiv.org/abs/1010.3732) discusses isometric forms and perturbative neighborhoods in two dimensions. Here the path starts from (1) at one scale, even when the filter on a whole block is far from an isometry. The construction extracts an edge label coherently, separates the remaining corner data and controls local errors by a similarity transform. Neither a classification of commuting projectors nor an implication from local extendibility to the bootstrap is used. For the distinction between extendibility and A1 see [Topological phases and extendible states](https://arxiv.org/abs/2611.39255). All estimates needed below are proved here. Basic finite-dimensional linear algebra, the entropy of a Schmidt decomposition, equality of the two complementary entropies of a pure state and the definition of mutual information are used.

## 2. The endpoint, including all fragments

A disk is a finite connected hole-free set of square cells, with sites at cell centers, and four directed slots per site. The word formula itself works for arbitrary finite sets. For $Y$ such a set, assign $h_x\in G$ to each site, with $h_y=1$ outside. In the slot at $x$ directed to its neighbor $y$ record $h_xh_y^{-1}$, including the value $h_x$ on a missing bond (a pin). Denote the resulting basis word by $f_Y(h)$. Put

$$
 |D_Y\rangle=q^{-|Y|/2}\sum_{h\in G^Y}|f_Y(h)\rangle . \tag{4}
$$

Every component has a pin, so the word determines all assignments by propagation. In particular the normalization is exact. Use $D_X$ on the reference disk and $D_Y$ for every fragment. Idle pure spins can be attached everywhere.

**Overlap.** Let $W\subset Y\cap Z$ and suppose each slot at every site of $W$ has the same present/missing status in both disks. The two marginals on the *whole* of $W$ coincide. This includes the shared interior together with all coincident edge segments. Use one cell of clearance from nonshared edges, counting a boundary cell at the end of a segment only when its incident boundary pattern agrees. This is a lattice version of the interior and shared collar in Fig. 4. Interior matching to the reference follows by the same rule.

Indeed, trace the slots on $Y\setminus W$ in (4). Ket and bra potentials there must agree up to a common right multiplication $k$ on each connected component, fixed to 1 on components with pins. The same multiplier is forced at every adjacent site of $W$, by the slot on the traced side. These are necessary and sufficient conditions, including simultaneous constraints where several components meet a site. A component without pins has all neighbors in itself or $W$. It is a finite component of the infinite lattice minus $W$. Every such finite component lies entirely in both disks, since a missing site there would be cut off from infinity by $W$, contrary to the hole-free condition. Thus precisely the same free multipliers occur. Pinned components impose ordinary equality regardless of their connectivity. More explicitly, average over independent uniform ket potentials outside $W$. Only those immediately adjacent to $W$ appear in the surviving slots. Sum once over each permitted multiplier, and over both assignments in $W$ with factor $q^{-|W|}$. This expression is identical for both disks, also when $W$ is disconnected. We use hole-free in the sense of connected lattice complement.

**Geometry of the tests.** Use the partitions in Figs. 2 and 3 of the cited definition, with lattice features thick enough to preserve the indicated connectivities and with graph distance at least three between the core $C$ and the remaining exterior $A$. In A0 the buffer $B$ is a connected ring or boundary half-ring. In A1 the two side pieces $B,D$ divide the buffer. Each of $B,D,BC,CD$ and its complement is connected. For bulk A1 only the complement of each listed piece meets the physical edge. For boundary A1 both sides of each cut meet the physical edge. Here meeting the edge means containing a pin. These are the disk and half-disk topologies, with no metric roundness condition. The reference and all fragments are pure, so the exterior purifies the test. One may take any fixed coarse clearance larger than the indicated one. No condition on cuts through a microscopic site is used.

**A0.** Trace $B$ in the pure disk. There is just one right multiplier for the traced sites and their neighbors. For the boundary test it is 1. For the bulk test change variables in the bra on all of $C$ by removing the multiplier. This does not change a single bra slot of $C$, since $C$ has no pins and the adjacent bra potentials in $B$ carry the same multiplier. The constraint at $C$ is now plain equality on its frontier, independent of the multiplier. Ket variables in $B$ used on the two sides are disjoint by the distance condition. The sum for the reduced matrix therefore factors into a matrix on $C$ and one on $A$, with any remaining multiplier sum on the latter. Normalization gives a product, proving $I(A:C)=0$.

**A1.** For a connected piece $V$ with connected nonempty complement, write $n(V)$ for the number of distinct sites incident on either side of a crossing bond. Then

$$
 S(V)=(n(V)-u)\log q,\qquad
 u=\begin{cases}0&\text{both sides have pins},\\
 1&\text{only one side has pins}.\end{cases} \tag{5}
$$

Fix all $n(V)$ frontier potentials. The sums over remaining potentials factor across the cut. On a pinned side the word reconstructs that side and all opposite frontier potentials, so the normalized vectors for distinct frontier tuples are orthogonal. On an unpinned side exactly the tuples related by simultaneous right multiplication give identical normalized vectors, by changing the interior summation variables. Other tuples give orthogonal vectors. All vectors before normalization have equal norm since fixing the nonempty frontier removes the freedom on each side. Grouping the equal vectors gives the claimed flat Schmidt spectrum.

The constant cancels in $S(BC)+S(CD)-S(B)-S(D)$. The count $n(V)$ sums the indicator that the closed nearest-neighbor star of a site in the disk meets both sides. For each star missing $C$ cancellation is direct. For a star missing $A$ it follows by interchanging the sides of each cut. Every star misses one of those two regions. Thus A1 holds, including at the boundary. This completes the entropy and fragment claims. In particular, purity rewrites the A1 combination as $I(A:C\mid B)$ and A0 as $S(BC)+S(C)-S(B)$, exactly the two entropy tests.

## 3. A commuting parent for the starting point of the path

It is convenient first to use one register per oriented bond (one chosen orientation), and one per outward pin. The reverse direction reads the inverse. Freeze all outside-to-outside links to 1. Penalize nonidentity ordered plaquette product by a diagonal projection, including exterior squares touching the rectangle. Also penalize the complement of the average over changes of frame at each site, acting by left multiplication on outgoing and inverse right multiplication on incoming variables. This average is a projection. Different sites commute, and plaquette products change only by conjugation or are unchanged. Include a single on-site projector per site to penalize all nonzero unused workspace jointly. Registers can be stored at an incident site.

On a rectangle all flat labelings are (4) in single-register form. Enlarge the rectangle by one layer of exterior vertices with exterior links fixed. Transport from the exterior is path independent since paths differ by square moves and backtracking. The site actions are transitive on these potentials. Consequently the disk ground space is one-dimensional. On a torus use ordinary plaquettes and no pins. Each orbit of flat labelings under site changes gives one normalized uniform orbit vector, and these vectors form an orthonormal ground basis. In both cases the sum of the commuting violation projectors has gap at least 1. Copying each internal bond into the inverse slot at the other end by a controlled permutation gives (4) on disks, via a bounded-depth unitary with product workspace. This identifies the phase of our actual bootstrap representative.

## 4. Cutting a perimeter into intervals

We give the imaginary-time estimate because uniformity in interval length is essential. Delete any subset of the interactions in (2), leaving $H$, and write $\tau_t(O)=e^{tH}Oe^{-tH}$ for $0\le t\le1$. If $O$ is supported on $s$ consecutive cells, then

$$
 \|\tau_t(O)\|\le \|O\|e^{2bs+4j}. \tag{6}
$$

In the nested commutator expansion track the current interval, beginning with the support interval and adjoining each interacting interval that meets it. Terms disjoint from the current interval vanish. A step internal to an interval of length $l$ has total norm factor at most $2bl$. A step increasing the interval touches one of the two endpoints. Summing its factors $2\|k_I\| e^{\mu|I|}$ gives at most $4j$. These upper bounds allow overcounting.

For precision, use ordered times for the series, so the volume at order $n$ is $t^n/n!$. Fix the $r$ growth events, with total added interval lengths counted with multiplicity $L=\sum_{\rm growth}|I|$, and their times. Summing internal events in the intervening gaps costs at most $\exp(2b(s+L))$, by the exponential series in each time gap. Weight the growth factors as above, leaving $e^{-(\mu-2b)L}$. The integral over growth times costs at most $1/r!$. Summation gives (6). The same argument bounds any restricted collection of histories, retaining the decay in $L$. It works on a cycle, including when the interval becomes the entire cycle.

Split each side into $N$ consecutive chunks of length at least $2w+1$, aligned on matched sides. There are $n=4N$ cuts including the four corners. Keep only terms contained in individual chunks, forming $K_0$. Assign every deleted term to one cut it crosses, with sum $V_c$ at cut $c$. Let $D_c(t)=e^{tK_0}V_c e^{-tK_0}$. Define $\widetilde D_c$ by keeping only terms and evolutions wholly within the $w$ cells on each side of the cut. More precisely, truncate the summands of $V_c$ and the generator $K_0$ by dropping intervals not contained in this neighborhood. Then

$$
 \|D_c(t)\|,\|\widetilde D_c(t)\|\le B,\qquad
 \|D_c(t)-\widetilde D_c(t)\|\le B e^{-\lambda w}. \tag{7}
$$

In fact each initial interval contains a specified cell incident to the cut. Charge $e^{\mu s}$ also on this initial interval, with sum at most $j$ including its norm. This leaves $e^{-\lambda(s+L)}$ in the preceding estimate. Histories lost in truncation have $s+L\ge w$. All retained histories are identical.

Put $E(t)=e^{tK}e^{-tK_0}$, so $E'=E\sum_c D_c$. Let $C_c(0)=1,\ C_c'=C_c\widetilde D_c$. Each $C_c=C_c(1)$ and its inverse have norms at most $\kappa$, by the exponential series or integrating the norm inequality. The generators respect simultaneous group action. The neighborhoods are disjoint, and $\widetilde E(t)=\prod_c C_c(t)$ solves the truncated equation. Both evolutions and their inverses have norm at most $e^{nB}$. Integrating the derivative of $E(t)\widetilde E(t)^{-1}$ proves

$$
 e^K=(1+R_0)\left(\prod_c C_c\right)e^{K_0},\qquad
 \|R_0\|\le nB e^{2nB} e^{-\lambda w}\le10^{-10}. \tag{8}
$$

This is a relative estimate on the **output** side, without a factor involving the condition number of $e^{K_0}$.

By (1), $A$ vanishes on the orthogonal complement of $P$, and $A e^{-K}$ restricted to ${\rm ran}\,P$ has singular values in $[\sqrt{1-\epsilon},\sqrt{1+\epsilon}]$. Its polar isometry extends, after padding with local product workspace, to a unitary $V$. The positive factor extends by identity and differs from identity by at most $\epsilon$. Thus, suppressing product embeddings, the tensor can be written exactly

$$
 A_x=V_x R_x C_x\left(\bigotimes_{s=1}^4 S_{x,s}\right) P_x,
 \qquad \|R_x-1\|\le 10^{-9}. \tag{9}
$$

Here $C_x$ is the product of the four corner gates and $S_{x,s}$ applies the chunk exponentials first and then the internal cut gates on that side. Combine the positive polar factor and $1+R_0$ to get $R_x$. All factors to its right commute with the simultaneous group action. Each side factor commutes with the action on that side. All extensions of operators on workspace can be made by identity on an unused direct summand or by tensoring identity on unused registers, as appropriate.

## 5. Reading an edge while retaining quantum coherence

On an internal edge orient the two sides $x,y$. Apply $S_x\otimes S_y$ to its $m$ maximally entangled pairs, with $L_r$ on all $x$-halves **before** filtering. Normalize the result to $\psi_r$. It transforms to $\psi_{g r h^{-1}}$ under the two side actions $g,h$, because $L_h$ is real orthogonal. Its unnormalized norm is independent of $r$. Denote the first and last doubled chunks by $E,F$ and the rest by $M$.

We prove two estimates with trace norm $\|\cdot\|_1$. Write $\rho_E^r,\rho_F^r$ for the end marginals.

$$
\begin{aligned}
 \|\operatorname{Tr}_M|\psi_r\rangle\langle\psi_r|-
                \rho_E^r\otimes\rho_F^r\|_1
   &\le 2(1-\alpha^2)^{N-3},\\
 \|\operatorname{Tr}_M|\psi_r\rangle\langle\psi_s|\|_1
   &\le [1-\alpha^2(1-\delta)]^{\lfloor(N-3)/2\rfloor}
                         \quad (s\ne r).
\end{aligned}\tag{10}
$$

Before internal cut gates, each doubled chunk is a normalized vector $v_i^r$ up to an irrelevant scalar. For $r\ne s$,

$$
 |\langle v_i^r,v_i^s\rangle|\le \delta.
$$

Indeed the original one-cell twisted pair vectors for distinct labels are orthogonal, since the regular character vanishes off the identity. The projection onto one such vector, conjugated by the chunk exponentials on both halves, has norm at most $a^2$ by (6) applied successively. For the second application the other half is just an ancillary space, which leaves the commutator bound unchanged. This operator fixes $v_i^r$ and kills $v_i^s$. The distance of the former to the line of the latter is at least $a^{-2}$, proving the claim. The argument uses no lower bound on the smallest Schmidt coefficient of a long chunk.

For each cut between chunks $i,i+1$ the joint gate on the two halves and its inverse have norms at most $\kappa^2$. Divide the gate by $\kappa^2$, which cancels in normalization. Its squared modulus $H_i$ satisfies $\alpha\,1\le H_i\le1$. The gates use disjoint subregisters even on neighboring cuts. Leave the first and last gates in the vectors. Under the trace over the middle we may replace each remaining gate pair by $H_i$, $2\le i\le N-2$, and expand

$$
 H_i=\alpha\,1+(H_i-\alpha\,1).
$$

Call the first choice a break. For a pattern $p$, use the positive square roots of the selected factors in the vectors on both sides of the outer product. This gives precisely the expansion after the partial trace. Write $z_p^r$ for these unnormalized vectors and $w_p^r=\|z_p^r\|^2/\sum_u\|z_u^r\|^2$. At fixed label the weights are a probability law. Given any other choices of positive probability, the conditional probability of a break is at least $\alpha$, since $\alpha\,1\ge\alpha H_i$ and all other factors are disjoint. The same holds under partial conditioning by averaging.

For the first inequality take two independent patterns of the same label, with their normalized states, and trace down to $E$ of the first and $F$ of the first. Compare with retaining $E$ of the first and $F$ of the second. Whenever there is a common break, exchange the tails of the two patterns after the first such break. This is an involution preserving the joint weight, since both vectors factor across that cut and the two scalar break factors coincide. The first common break remains the first. The two retained reduced states agree after this pairing. The remaining weight is at most $(1-\alpha^2)^{N-3}$ by successive conditioning. The trace distance in the convention of (10) costs at most twice that weight.

For the off-diagonal estimate, group consecutive internal cuts into disjoint pairs, ignoring a leftover cut. Two breaks in a pair isolate an entire middle chunk. If there are $k(p)$ such successes, tracing these chunks supplies an overlap factor at most $\delta^{k(p)}$. The trace norm of the remaining partial outer product is at most the product of the vector norms, by duality against norm-one operators on the retained system. Thus the norm in (10) is bounded by

$$
 \sum_p\sqrt{w_p^r w_p^s}\,\delta^{k(p)}
 \le \sqrt{\mathbb E_r[\delta^{k(p)}]\,\mathbb E_s[\delta^{k(p)}]} .
$$

At each pair the conditional success probability is at least $\alpha^2$. Iterating conditional expectations proves (10), with no independence assumption within a pattern.

**Simultaneous purification.** Introduce a reference of dimension $q$ and form the vector $q^{-1/2}\sum_r |r\rangle_{\rm ref}\psi_r$. Its marginal on the reference and the ends differs in trace norm by at most $d_N$ from

$$
 q^{-1}\sum_r |r\rangle\langle r|_{\rm ref}
                     \otimes \rho_E^r\otimes\rho_F^r .
$$

This follows by the triangle inequality on blocks in (10). For two density matrices $D,H$, their vectorized positive square roots are purifications at squared vector distance at most $\|D-H\|_1$. Indeed for $X=\sqrt D-\sqrt H$,

$$
 \|D-H\|_1\ge {\rm Tr}\,{\rm sign}(X)(D-H)
 ={\rm Tr}\,|X|(\sqrt D+\sqrt H)\ge {\rm Tr}\,X^2 .
$$

For the last inequality take diagonal entries in an eigenbasis of $X$. Any other purifications on a common sufficiently padded space differ from the respective canonical ones by unitaries on the purifying space, by Schmidt decomposition.

Consequently there is a **single** middle unitary $U_e$ such that

$$
 \sum_r\|\psi_r-U_e \xi_r\|^2\le qd_N,\qquad
 \xi_r=|r\rangle_{\rm label}|\chi_E^r\rangle|\chi_F^r\rangle, \tag{11}
$$

where each $\chi$ purifies the indicated end marginal using separate registers from the padded middle. Unmentioned registers are in fixed product states. The label register may be the original flat-model register. The vectors $U_e\xi_r$ are orthonormal. The local linear map

$$
 T_e=1+\sum_r(|\psi_r\rangle-U_e|\xi_r\rangle)\langle\xi_r|U_e^*
$$

takes every ideal vector exactly to its corresponding actual one and satisfies $\|T_e-1\|\le\sqrt{q d_N}$, by the Hilbert–Schmidt bound on the correction. Mere additive approximation of the many-body vector would not suffice here.

## 6. Assembly on the lattice

Let $C=\prod_x C_x$. For every missing side on a disk take as incoming virtual ket $S_{x,s}^{-1}|1,\ldots,1\rangle$, with any fixed pure multiplicity values. Normalizing changes only a scalar. Thus the pin, after expanding $P_x$ and applying the side factors, is the repeated site label $h_x$. On the torus choose any flat labeling $u_e$ and twist all pairs of the oriented edge $e=(x,y)$ by $L_{u_e}$ on the $x$-halves. Ordinary untwisted contraction is included. Expansion of the site averages in (9) now gives internal edge states

$$
 \psi_{r_e},\qquad r_e=h_x u_e h_y^{-1},
$$

with $u_e=1$ on the disk. All coefficients are the same, including normalization factors. Each member of an orbit appears equally often because all fibers of an orbit map are cosets of a stabilizer.

First replace every $\psi_r$ by $U_e\xi_r$. The middle unitaries commute with $C$ since the corner gates use only end chunks. Temporarily postpone those unitaries. On each pin keep one middle cell as the label and fill the other middle cells by controlled copying. All end chunks, including the purifying registers of (11), can be grouped by elementary faces of the lattice. Each endpoint of an edge belongs to one of its two neighboring faces in this description of the block sides. Each corner gate belongs to exactly one such face. At the physical boundary include the portions of exterior faces. Pin ends initially carry the repeated pin label. For fixed labels, before and after the corner gates this is a product over faces.

The norm of each face vector after applying its corner gates is independent of the allowed labels. To compute its squared norm trace out the purifying registers. One has a product of the end density matrices and pure pin ends tested against the squared modulus of the corner gates. On the boundary of a single face the labels are of the form $g_x g_y^{-1}$ for some vertex frames, by flatness. Use frame 1 outside on a disk. The density matrices in this test are thus simultaneous rotations of the identity-label ones by the frames, by the covariance of $\psi_r$. Each corner gate commutes with the common rotation of its two half-ends at that site. The trace is unchanged, and it is positive by invertibility. This argument needs no equivariant choice of purifications. In particular it also holds for a flat torus connection of nontrivial holonomy.

With labels as controls, prepare each **normalized** face vector by a unitary from blank registers, choosing arbitrary completions on unused control values. Purifier slots for an end can be stored on the same two incident sites. All faces act on disjoint targets and never change controls, hence commute. Follow them by the middle unitaries. These operations, including the pin copying, define a bounded-depth unitary $W$ on the enlarged lattice. They take a flat orbit vector of Section 3 to the normalized ideal sum *including* $C$. In particular, the constants removed by normalizing the face vectors do not reweight that sum. Dimension padding throughout can be implemented by finitely many product registers per site. Each preparation or change of representation is between subspaces of the same dimension and extends to a unitary on a common larger space. The physical embedding at the output of (9) uses blank padding, as (11) is corrected exactly back to the actual vectors with their padding blank.

Restore the actual edges. The complete map on the ground space, up to an irrelevant scalar on each orbit, is

$$
 \left(\bigotimes_x V_x\right) F W,\qquad
 F=\left(\prod_x R_x\right)\prod_{e}\widehat T_e,\qquad
 \widehat T_e=C T_e C^{-1}. \tag{12}
$$

In this formula $T_e$ acts on both halves of its edge and their individual workspace. Distinct $T_e$'s are disjoint, so their conjugates still commute. Only corner gates at the two incident sites enter the conjugation, at most eight gates. Thus $\widehat T_e$ is supported on these two sites and

$$
 \|\widehat T_e-1\|\le\kappa^{16}\sqrt{q d_N}\le10^{-9}.
$$

They and the $R_x$ are invertible. Equation (12) proves in particular that no sector vector vanishes or becomes linearly dependent on the other orbit vectors. Local choices such as middle unitaries and face preparations can be made once for each type of local data and used identically in the bulk on disks and tori. The termination requires no bulk change.

## 7. Gap along the correction

A useful elementary bound avoids estimating the condition number of a product over the full lattice. Let $p_i$ be the commuting violation projectors in Section 3 and $p'_i=W p_i W^*$. Replace each factor $D$ of $F$ by $1+t(D-1)$, $0\le t\le1$, keeping the order in (12). The edge factors still commute. Put

$$
 Q_i=F(t)p'_i F(t)^{-1},\qquad H(t)=\sum_i Q_i^*Q_i . \tag{13}
$$

These idempotents commute, though generally not with one another's adjoints. The ground space is precisely the image of the original ground space under $F(t)W$, since vanishing of each positive summand is equivalent to $Q_i v=0$.

We record conservative support counts in units of the square lattice, using maximum-coordinate distance. Assign each plaquette to an incident site in the system. There are at most six projectors per site, including the gauge and workspace terms. Original supports have radius at most one. Pin copying is on-site. Each commuting controlled-face layer expands a support by at most one, because gates disjoint from its original support cancel before any others are applied. The middle gates also give at most one. Thus radius five more than suffices for $p'_i$. A bounded coloring of the faces and edges schedules these operations as actual circuits. In conjugating $p'_i$, only the at most $4\cdot 11^2$ incident edge factors and then at most $13^2$ on-site factors matter. Hence $Q_i$ has radius at most six, and at most $6\cdot25^2<4000$ terms can overlap its support. All bounds hold also on the boundary.

Write $z=10^{-9}$. A conjugation by at most 700 factors at distance at most $z$ from identity changes a norm-one operator by at most

$$
 \eta_0=\left(\frac{1+z}{1-z}\right)^{700}-1 < \eta=2\cdot10^{-6}.
$$

Indeed the conjugation superoperator has norm at most $(1+z)/(1-z)$ and differs from the identity by at most $2z/(1-z)$, so telescoping proves the bound. Since the $p'_i$ are commuting and Hermitian, $\|[Q_i,Q_j^*]\|\le4\eta+2\eta^2$, and the commutator vanishes for disjoint supports. For any vector $v$,

$$
 \langle v,H(t)^2 v\rangle
 =\sum_{i,j}\|Q_iQ_jv\|^2+
   \sum_{i,j}\langle Q_i v,[Q_i,Q_j^*]Q_j v\rangle .
$$

The diagonal of the first sum is $\langle v,H(t)v\rangle$ by idempotence. Bound the second sum in absolute value using $2ab\le a^2+b^2$ and the overlap count, **including** self-pairs. This gives

$$
 H(t)^2\ \ge [1-4000(4\eta+2\eta^2)]H(t)\ \ge \tfrac12 H(t). \tag{14}
$$

This is uniform in lattice size and local dimension. Local terms and their derivatives are uniformly bounded by the same finite product estimates. At $t=0$ the Hamiltonian is the unitary conjugate by $W$ of the commuting parent. Prepend that conjugation and append the on-site $V_x$'s. Each unitary layer can be interpolated by local Hermitian logarithms of norm at most $\pi$, preserving the spectrum. The copy change in Section 3 can be included in reverse. This proves the state-family assertion. The constructed path need not coincide with interpolation of the original tensor logarithm.

## 8. Comparison with a microscopic PEPS parent

This comparison uses the chosen block lattice. Keep the block size fixed, all dimensions uniformly bounded and the disk pins chosen as in Section 6. Periodicity suffices for the finite patch comparison below, but is dispensable. On each $2\times2$ square $J$ take the orthogonal projection onto the complement of the image of the tensor map with internal pairs contracted, actual physical pins supplied, and the cut legs free. Sum these projections to form $H_2$. We show it has exactly the required ground space and a uniform gap. No auxiliary pin variables are part of its physical Hilbert space.

For any rectangular patch $D$, write $M_D$ for its open map, with this same convention. Use rectangles at least two sites in both directions and small compared with the full system, so that any physical sides met by $D$ are a single side or two adjacent sides. We need three facts.

1. **Rank at the cut.** For any connected region, the kernel of its open map is unchanged by replacing each $A_x$ by $P_x$. Indeed (1) gives $A_x=A_x P_x$ and a left inverse on that subspace. Expand the product of $P_x$'s. The internal pairs are labeled by $h_x h_y^{-1}$ in mutually orthogonal vectors, as in Section 5 before filtering. The pin kets form a linearly independent family as their labels vary on each pin, since $S_{x,s}^{-1}$ is invertible and commutes with the action. In the presence of a pin this combined labeling determines every $h_x$. Each coefficient applies an invertible group rotation to the free cut vector. Thus the map is injective. Without pins the assignments with the same internal labels differ by one common right factor. Summing the corresponding rotations first projects the cut vector onto the simultaneous invariant subspace and then rotates it. Thus the kernel is precisely the orthogonal complement of that invariant subspace. This argument needs only connectivity, including for the complement of a small rectangle on a torus.

2. **Local support.** The untwisted state has marginal support exactly ${\rm im}\, M_D$ on $D$ when the complement is connected and, in the disk case, includes pins. Indeed contraction across the cut is by a maximally entangled vector. An injective complementary map gives full cut support from the other side. On a torus both open maps discard exactly the orthogonal complement of the same invariant subspace, which is real in the matched bases. The maximally entangled vector has full Schmidt rank there as well. All twisted ground vectors have local support contained in this image. On a contractible patch, choose local frames to remove the flat internal twists by multiplying all virtual legs at each site by a common rotation, which leaves $A_x$ invariant. Any change at the cut is absorbed into the free input.

3. **Intersection on rectangles.** On $D$, the common kernel of the terms of $H_2$ contained in $D$ equals ${\rm im}\,M_D$. Inclusion of this image follows by contraction. Conversely, every site belongs to a small square, so the vector in the common kernel lies in the tensor product of the on-site images. Apply the on-site inverses into ${\rm ran}\,P_x$. Each small-square image condition becomes the one for the $P_x$ tensors, since these inverses are isomorphisms on the images. Every internal edge is now in the span of the twisted pair vectors, and each physical pin in the span of its rotated input kets. These are separate tensor factors with independent bases, whether or not the pin basis is orthogonal. Expand in those bases with cut legs left arbitrary.

   In this expansion a nonzero coefficient must have flat internal square labels, by the corresponding small-square condition. On a physical side, neighboring pins at $x,y$ with labels $a_x,a_y$ must obey $r_{xy}=a_x a_y^{-1}$, with the inverse convention for reverse orientation. The two pins at a physical corner must agree. These constraints all occur inside individual small squares and follow directly from the expansion of their site averages. Independence of the label vectors prevents cancellation into a forbidden label tuple. By flatness on the rectangle, the internal labels have the form $h_x h_y^{-1}$. Along the connected physical contact one can fix the common right factor to reproduce all pins. To finish, apply $\prod_{x\in D}P_x$ again, which fixes the vector. In each allowed basis term undo the site rotations by $h_x$ inside that projection. This restores the untwisted internal pairs and prescribed pins, and only rotates the free cut input. The projected term therefore belongs to the open image. Returning by the original maps proves the assertion.

Compress the final parent of Section 7 to blank output workspace. This yields a sum $H_c$ of positive physical terms, with the same physical ground space and gap at least $1/2$, by restriction of the quadratic-form bound to vectors with blank workspace. Each term is supported in a radius-six square $D$ about its assigned site, intersected with the system. On sufficiently large rectangles and tori these patches satisfy the conditions above. The term annihilates the untwisted state and hence, by fact 2, the entire local image. Its norm is at most $(1+\eta)^2$. By fact 3 it is dominated by $(1+\eta)^2/\gamma$ times the sum of small-square projections inside that patch, where $\gamma>0$ is a common lower bound on their **finite patch** positive eigenvalues. For fixed periodic data there are just finitely many patch types. We give the compactness argument for general bounded data below. Zero sums require no bound, since then the compressed term vanishes. Each small square is charged at most $6\cdot13^2$ times. Consequently

$$
 H_c\le 6\cdot13^2 (1+\eta)^2\,\gamma^{-1} H_2 .
$$

Every desired ground vector is killed by $H_2$ by fact 2. The comparison proves equality of the kernels and a uniform positive lower bound on the gap of $H_2$. Adding workspace penalties and interpolating between parents with equal kernels connects $H_2$ to the path already proved.

**Uniformity and direct tensor interpolation.** The patch geometry has finitely many types. Up to the scalar normalization in (1), the maps lie in a bounded finite-dimensional set and have a uniform positive lower singular value on the invariant subspace, since $\|K_x\|\le4mb$. Take closures separately for each choice of dimensions and geometry. The pins can be included as $S^{-1}|1,\ldots,1\rangle$ with both $\|S\|$ and $\|S^{-1}\|$ at most $e^{mb+(N-1)B}$. Equivariance, the fixed kernel of $A_x$, and invertibility of $S$ survive the closure. Thus facts 1 and 3 still apply throughout these compact sets. Ranks of the maps on small squares and on whole patches are constant by fact 1. Orthogonal image projections depend continuously on fixed-rank matrices, as is seen by locally choosing independent columns $D$ and using $D(D^*D)^{-1}D^*$. The sum of the small-square terms has constant kernel dimension by fact 3. Its lowest positive eigenvalue therefore has positive minimum by eigenvalue continuity, omitting the identically zero cases. This proves the required bound on $\gamma$ even for nonperiodic data.

In fact one can keep the parent in its $2\times 2$ form during the filter deformation. With $V_x$ from the polar decomposition in Section 4, let $D_x$ denote the positive polar factor of $A_x e^{-K_x}$ extended by identity off ${\rm ran}\,P_x$. Set

$$
 A_x(t)=V_x[1+t(D_x-1)]e^{tK_x}P_x,\qquad 0\le t\le1.
$$

Here only the original isometry on the invariant subspace is needed, so the codomain is the physical block. The eigenvalues of the bracket on that subspace remain between $\sqrt{1-\epsilon}$ and $\sqrt{1+\epsilon}$. Taking a congruence by $e^{tK_x}$ gives (1) for $tK_x$, without assuming commutation of the polar factor with $K_x$. Use the side factors of Section 4 for the scaled interactions on missing bonds. The cut choices are fixed, so the pins are smooth. Equations (2)–(3) use common upper bounds and the comparison above gives a gap at least

$$
 \frac{\gamma}{12\cdot 13^2 (1+\eta)^2}
$$

along the entire direct tensor path. Smoothness with uniform derivative bounds follows from the fixed-rank projection formula, compactness and the bounded finite-dimensional exponential and cut evolutions. Thus the input parent can also be taken directly to its isometric form by a gapped path. This conclusion does not require the choices of middle unitaries in (11) to vary continuously with $t$. They certify pointwise bounds uniform in $t$.

## 9. An interacting test family outside exact zero range

Here is a way to see that the theorem actually changes the correlation structure. Take $G=\mathbb Z_2$ acting by bit flips, one qubit per virtual cell, keep the entire ring as physical space, and take on each block

$$
 A=e^K P,\qquad K=\beta\sum_{i\ {\rm cyclic}} Z_i Z_{i+1},\qquad \beta>0.
$$

For each fixed $\beta$, take $m$ sufficiently large by (2)–(3). Indeed $b=2\beta$ and $j=2\beta e^{2\mu}$ work for any $\mu>4\beta$. The operator on the invariant space can have exponentially large condition number in $m$, since the constant and alternating spin words, symmetrized under the global flip, have eigenvalues $e^{4m\beta}$ and $e^{-4m\beta}$ for the positive filter. The example uses the very same qubits for the group projection and the filter.

Take the untwisted torus state. For any diagonal observable invariant under flipping the ring at each site, its expectation is the classical Ising expectation with one spin per matched cell pair and coupling $2\beta$ for each cyclic adjacency on each site, counting repetitions. Indeed combine the two copies of each projection across the diagonal observable and weight. In the matrix element between two matching pair words only flips equal on neighboring sites can contribute. There are exactly two such global choices and both give the same sum. All scalar factors cancel between numerator and denominator.

Take two vertical bonds in the same column, separated by any positive number of rows, on a sufficiently large torus. At each bond measure the product of $Z$'s at the leftmost and rightmost cells on the upper side of its lower site. These are single-block invariant observables $f=s_i s_j$ and $g=s_k s_l$ in classical notation. There are vertex-disjoint paths $i\to k$ and $j\to l$ in the spin graph. Follow the left and right perimeters, respectively, of each intervening block, passing from its bottom to its top at the corresponding ends. Use the identification of matched pairs at each step.

For strict positivity take two independent replicas $s,t$, and put $r_a=s_a t_a$. The covariance is

$$
 \tfrac12\,\mathbb E[(1-r_i r_j)(1-r_k r_l)\,s_i s_j s_k s_l].
$$

Conditional on $r$, the $s$ spins have ferromagnetic couplings $4\beta$ on equal-$r$ bonds and zero otherwise. Their four-spin expectation is nonnegative. Expanding each weight as $\cosh J(1+s_as_b\tanh J)$ gives a ratio of sums of nonnegative products over subgraphs with odd set $\{i,j,k,l\}$ and with empty odd set, respectively. On the event that $r=+1$ along the first path and $-1$ along the second, symmetric difference with the paths maps even subgraphs bijectively to the required odd set, costing a factor at least $\tanh(4\beta)^{\text{total path length}}$. The event has probability bounded below independently of torus size at each fixed separation. For example prescribe both replicas on the paths, then use the uniformly positive single-spin conditional probabilities from bounded degree and finite coupling, one spin at a time. This proves a strictly positive connected correlation at each distance also in any local limit.

Thus simply increasing a fixed test scale cannot give this input exact bulk A0. Nor could a bounded-depth circuit of **strictly finite-range** unitaries take it to an exact A0 family in the bulk, since separated observables would pull through finite light cones to separated regions with zero connected correlation. The uniform gapped path does give the phase representative. This is why the distinction between strictly finite-range gates and phase equivalence matters here.

## 10. Scope and reproducibility

The result requires the actual tensor presentation (1) and (2), or a prior phase equivalence to one. It covers neither arbitrary virtual symmetry categories nor a general gapped state specified by approximate entropies. The comparison for $H_2$ uses fixed block size and uniform dimension and interaction bounds. We make no general claim for other parent constructions. Transfer to an independently given gapped Hamiltonian uses the common-ground-space condition in Section 1. No phase lacking the requested representative is exhibited. The universal alternative in [PC-11693](https://openrsi.foundation/openrsi-physics/commons/p/PC-011693/) remains unresolved here.

The offline verifier checks finite instances and rational bounds. Its 64-chunk example tests (10) with two nonorthogonal vectors and commuting diagonal gates. These gates can be regarded as acting on separate subregisters by encoding each bit as two identical bits and acting only on adjacent copies. Its small spin example tests the covariance mechanism at $m=2$, outside the large-size certificate. Its matrix samples test (13)–(14) independently of the many-body construction. The arguments for arbitrary sizes and noncommuting interactions are analytic. The program does not check a literature priority claim or certify the universal conjecture.
