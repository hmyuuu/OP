# Roadmap Target

| Roadmap field | Details |
|---|---|
| **Collection** | [Yang–Mills (PC-141)](https://openrsi.foundation/openrsi-physics/#yang-mills) |
| **Track** | Track E · The mass gap |
| **Block ID** | [YM-E8 · Periodic-time trace to spatial-ground-state correspondence](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E8/) |
| **Theory and regime** | Four-dimensional pure Wilson theory, compact simple $G$ of specified global form in a fixed faithful unitary representation. Same periodic spatial torus, mesh and coupling in both states. Weak coupling $b\to\infty$, including logarithmic growth in inverse mesh. |
| **[Exact roadmap prompt](https://openrsi.foundation/openrsi-physics/data/yangmills.json)** | For every $G$ on the YM-D15 family, at the same spatial torus, mesh and coupling for each $p_k$, compare normalized periodic-time traces with ground-state pairings on the same positive-time lattice words and their translated, reflected products, with the same time cuts, normalization and centering. Prove that the errors vanish for the complete generating test set in the ordered limit $`\lim_{k\to\infty}\lim_{N\to\infty}`$, or construct ground-state pairings with the same limits directly. |
| **Roadmap contribution criterion** | Mathematical proof or counterexample |
| **Partial scope** | Unconditional trace-to-ground comparison for polynomial words of $\sqrt b$-scaled local plaquette fluctuations. It includes translated and reflected products, and matching nonzero leading connected correlations at lattice separations growing up to $b^{1/500}$. A common shrinking physical scale gives all separated Wick moments of curvature and its differences. A separate inequality covers general insertions conditionally. |
| **What remains open** | Control for the complete YM-D15 renormalized generating tests at fixed physical distances, with their prescribed mixing and contact terms. The growing lattice distances proved here still shrink in physical units on the logarithmic trajectory. |

---

# Comparing the periodic Wilson trace with the spatial ground state

**Contributors** · Huai-Ming Yu and Qingyun Qian

## 1. Result and normalization

Write $G\subset U(h)$ using the specified faithful representation. Use the real matrix inner product $`\mathrm{Re}\mathrm{tr}(A^*B)/h`$, also on the Lie algebra $\mathfrak g$, of real dimension $D$. Write

```math
 E(U)=1-\mathrm{Re}\mathrm{tr}(U)/h
     =\tfrac12\|U-I\|^2,\qquad
 d\mu_{b,\Lambda}=Z_\Lambda(b)^{-1}
     \exp(-b\sum_p E(U_p))\prod_e dU_e . \tag{1}
```

Haar measure is probability measure. Take one orientation per link and one positive orientation per plaquette on the rectangular four-torus with vertex sides $`n_1,n_2,n_3,m`$ and volume $V$. A fixed change in trace normalization is absorbed in $b$. Constants can depend on the group, representation and fixed probe shapes, never on the torus aspect ratios. Denote the periodic expectation by $\mu_m$ and the spatial transfer ground-state functional by $\omega$.

A patch is a fixed finite list of plaquettes with fixed paths $\gamma$ from a common base to their initial vertices. Its variables are

```math
 Y_{p,\gamma}=\sqrt b\,U_\gamma(U_p-I)U_\gamma^*,
 \qquad X_p=bE(U_p)=\tfrac12\|Y_{p,\gamma}\|^2. \tag{2}
```

Take a fixed number of patches translated **independently**, with offsets allowed to depend on all cutoffs. They may overlap. Use functions invariant under simultaneous conjugation within each patch, independently across patches. Thus the variables can be compared in any convenient gauge. For instance traces of ordered products within a patch and products across patches are allowed. Reverse orientations and adjoints are allowed. Paths internal to a patch have bounded lattice length.

**Theorem 1.** Set $L=\lfloor b^{1/28}\rfloor$ and assume every side is at least $2L$, with $b$ sufficiently large. Place the full word, including paths, inside a time arc of length at most $m/2$, retaining its order when unwrapping the arc. For any real test $f$ on the tuple with supremum and Euclidean Lipschitz constant at most one,

```math
 |\mu_m(f)-\omega(f)|\le C\sqrt{\log L/L}. \tag{3}
```

For a polynomial $F$ of degree at most $d$ in real and imaginary matrix entries with bounded coefficients, the bound is

```math
 |\mu_m(F)-\omega(F)|
 \le C_d\,(\log L)^{(d+1)/2}/\sqrt L . \tag{4}
```

Here and below tests satisfy the stated invariance. Complex tests are treated by parts. The estimates also apply to products with translated reflected adjoints, counting the degree and patches of the whole product. Up to the error in (3) or (4), **both** values equal the corresponding Gaussian expectation with covariance the orthogonal projection onto periodic lattice curls, one independent copy per color, on the original four-torus. The paths disappear in this Gaussian prescription, with a minus sign for a reversed face.

For any family with $b\asymp\log(1/a_N)$ and all physical sides positive at each fixed $p_k$, the comparison error therefore has inner limit zero at every fixed $k$ where the arc fits eventually. A fixed bounded physical time span fits for all sufficiently large $k$ when the time period tends to infinity. This proves zero error in the requested order for these words. The bound is linear in the sum of absolute coefficients for superpositions with the same fixed complexity. It permits bounded-total-weight smearing and, more generally, total weight $o(\sqrt L/(\log L)^{(d+1)/2})$. The same centering constants can be used in both states if bounded. Using the states' respective means also gives the estimate by expanding the centered products and using the uniform moments below.

**Corollary 2.** As the sides and $b$ grow as above, $`\mu_m(X_p)`$ and $\omega(X_p)$ tend to $D/4$. For a spatial $12$ face and its time translate, if $t\to\infty$ in integer steps with $t\le b^{1/500}$, then for $\nu=\mu_m,\omega$,

```math
 \lim t^8\left[\nu(X_pX_{p+t e_4})-\nu(X_p)\nu(X_{p+t e_4})\right]
       =\frac{D}{2\pi^4}. \tag{5}
```

This tests a vanishing connected quantity at relative precision. The scale is ultraviolet. Section 8 gives a joint Wick limit on a single growing lattice scale. Section 9 treats arbitrary finite-regulator insertions and explains the extra hypothesis required to go beyond these words.

## 2. Same transfer, cuts and reflection

We give the details needed for both directions of comparison. See [Borgs and Seiler, §§II.2–3](https://doi.org/10.1007/BF01208780) for the periodic trace construction and [Osterwalder and Seiler](https://doi.org/10.1016/0003-4916(78)90039-8) for lattice positivity.

Choose any lattice axis as time. On spatial-link $L^2$ let $P$ average gauge transformations at the spatial sites. Let $M$ multiply by the spatial plaquette Boltzmann factor of a slice and let $C$ be the tensor product of link convolutions with $`k_b(g)=\exp[-bE(g)]`$. With the spatial links on consecutive slices held fixed, integration over the intervening time links averages the relative site gauges. Splitting the two spatial weights equally therefore gives

```math
 K=M^{1/2} C P M^{1/2},\qquad Z_\Lambda(b)=\mathrm{Tr} K^m . \tag{6}
```

Indeed each time plaquette couples a spatial link to the inverse of the next link after the relative gauge transformation. Centrality makes $C$ commute with $P$, as does $M$. We restrict to the invariant space. The same construction permits distinct positive couplings on individual time plaquettes in one step.

The exponential series of $k_b$ is a positive sum of characters of tensor products of the representation and its dual, including the constant term. These products contain every irreducible because their matrix coefficients form a point-separating self-adjoint algebra dense in continuous functions by Stone–Weierstrass, and inequivalent coefficients are orthogonal. Hence convolution is strictly positive in quadratic form. Its trace is finite by the character sum at the identity (multiplicities weighted by dimensions). This proves positivity, injectivity and trace class on the physical space. The continuous integral kernel including gauge averaging is strictly positive on the compact configuration space. A top eigenfunction can be chosen positive by taking its absolute value. Equality in the associated triangle inequality forces constant phase almost everywhere, so the top eigenspace is simple. Put $`T=K/\|K\|`$ and let $\Omega$ be its unit positive eigenfunction.

For a bounded gauge-invariant word in an $r$-step slab, integrate the same kernel product with that word, dividing by $`\|K\|^r`$, to get $A$. Endpoint functions are included once. The empty word gives $T^r$. Kernel domination by $`\|f\|_\infty T^r`$ in absolute value gives boundedness, with a slice multiplier for $r=0$. Reflection with complex conjugation gives $`A^*`$ by reversing the integration. Translations shift cuts and insert unmodified steps. In particular

```math
 \mu_m(f)=\frac{\mathrm{Tr}(T^{m-r} A)}{\mathrm{Tr}T^m},
 \qquad \omega(f)=\langle\Omega,A\Omega\rangle
            =\lim_{j\to\infty}\mu_{jm}(f). \tag{7}
```

The last equality follows from trace-norm convergence of $T^l$ to the vacuum projection at **fixed** regulator, by summing the positive eigenvalues. A word crossing a coordinate seam is first placed in its unwrapped time arc. This limit constructs the exact spatial ground functional on the given torus. No change of spatial side or coupling is involved. All functions in Theorem 1 are bounded at each finite regulator. The proof never uses their cutoff-dependent suprema in the polynomial comparison.

## 3. A free-box Gaussian comparison with a boundary estimate

The small-box free energy method of [Chatterjee](https://arxiv.org/abs/1602.01222) motivates this decomposition. We need control with a tilt depending jointly on several arbitrarily separated locations. We derive the bounds below, including the boundary restriction used in the lower bound.

Partition each cycle into intervals with vertex counts between $L$ and $2L$ (distribute the remainder among $\lfloor n/L\rfloor$ intervals). The product boxes $B$ have $v_B$ vertices. Call edges and faces wholly in a single box internal. At most $CV/L$ edges or faces are lost. Boxes have free internal boundary conditions. For this section allow $b/2\le u\le b$ and use scaling $\sqrt u$.

**Trees.** In each box choose a spanning tree whose boundary vertices are connected by their own subtree of diameter $O(L)$. Such a tree is given on the boundary by breadth-first paths to the origin corner. A boundary point can stay in a boundary hyperplane while resetting other coordinates to zero and then reset its remaining coordinate on a boundary edge. Attach interior vertices along decreasing first coordinate to the boundary. A fundamental loop has length $O(L)$ and reduces by $O(L^2)$ oriented face moves and free cancellations. Sort steps by axis by swapping adjacent perpendicular steps, then cancel opposite steps. A swap stays in the box because each new coordinate is one of the two endpoint coordinate values.

Use the root-fixed gauge that sets tree links to $I$. Tree variables in the original coordinates are independent Haar and the transformed remaining links are independent Haar conditional on them, by invariance under left and right multiplication. Internal action and gauge-invariant internal patches may be evaluated in this gauge. A telescoping norm estimate along the face moves gives
$`\max_e\|U_e-I\|\le CL^2\max_p\|U_p-I\|`$ in tree gauge. The linear version gives, for Lie algebra edge variables zero on the tree,

```math
 \|x\|_\infty\le CL^2\|d_B x\|_\infty . \tag{8}
```

Here $d_B$ is the signed face-edge incidence, and these suprema use the matrix norm per coordinate. It follows that the curl map on the remaining edges is injective. Its image is the full space of possible curls, since subtracting a vertex gradient sets tree values to zero.

Let $q_B$ be the number of non-tree links and $`j_0>0`$ the density of normalized Haar at zero in exponential coordinates for the chosen metric. Define

```math
 J_B(u)=(j_0 u^{-D/2})^{q_B}
       \int_{\mathfrak g^{q_B}} e^{-\|d_Bx\|_2^2/2}\,dx . \tag{9}
```

Under the normalized Gaussian in (9), $d_Bx$ is a standard Gaussian projected orthogonally onto the box curl range, by a linear change of variables on that range. In particular each scalar curl coordinate has variance at most one. Restriction to a unit ball per edge shows $`J_B(u)\ge\exp(-Cv_B\log L)`$, using $`L^{28}\le b<(L+1)^{28}`$.

**Good boxes.** Require $`\max_p\sqrt u\|U_p-I\|\le L^3`$ over internal faces. On the complement the entire internal Haar integral of the Boltzmann weight is at most $e^{-L^6/2}$, hence at most $J_B(u)e^{-cL^6}$ for large $L$. On a good box all tree-gauged links have unique small logarithms $`U_e=\exp(x_e/\sqrt u)`$ with $`\|x\|_\infty\le CL^5`$. In a fixed local chart Taylor expansion of the product of four exponentials gives

```math
 \|\sqrt u(U_p-I)-(d_Bx)_p\|\le C L^{10}/\sqrt u\le C L^{-4}. \tag{10}
```

A path of fixed length changes the scaled matrix by at most $CL^3 L^5/\sqrt u$ under conjugation. This preserves (10) with another constant. Inverse faces have the reversed linear sign. The quadratic action differs from $`\|d_Bx\|_2^2/2`$ by at most $Cv_B/L$, since each scaled face has size at most $L^3$. The smooth positive local Haar density differs in log from $\log j_0$ by $O(L^5/\sqrt u)$ per edge. Thus the internal integral on the good chart is bounded above and below by the corresponding restricted integral (9) times $e^{\pm Cv_B/L}$. Conversely, the Gaussian set $`\|d_Bx\|_\infty\le L^3/2`$ maps into the good chart by (8) and the same Taylor estimate.

**Boundary cost.** The lower bound needs a common gauge across boxes. Under the Gaussian restrict every non-tree boundary edge (both endpoints on the boundary, in that boundary subgraph) to $`\|x_e\|\le1`$. One can impose this on all non-tree internal edges with both endpoints boundary vertices. There are $O(L^3)$ such edges. Each scalar component is a signed sum with at most $CL^2$ terms of scalar curls by the loop reduction, and so has variance at most $CL^4$. The joint covariance of these $s=O(L^3)$ components has operator norm at most $CL^7$ by its trace. Represent the vector as a covariance square root times $s$ independent standard normals. Restricting each normal to magnitude at most $cL^{-5}$ puts the whole vector in a unit ball and costs at most $CL^3\log L$ in negative log probability. The excluded event $`\|d_Bx\|_\infty>L^3/2`$ has probability at most $CL^4e^{-cL^6}$ by Gaussian tails. Subtraction leaves probability at least $\exp(-CL^3\log L)$ after adjusting constants.

In the original variables also restrict the independent boundary tree links to chord at most $1/(L\sqrt u)$. All boundary vertex gauge transformations relative to the corner are then within $C/\sqrt u$ of $I$. Thus all original internal boundary links are within $C/\sqrt u$ of $I$. Restrict crossing links to chord at most $1/\sqrt u$. These Haar restrictions cost at most $C(V/L)\log L$ in negative log probability by the local chart. Every noninternal face uses only crossing and internal boundary links, so its action including $u$ is bounded by a constant. Integrating the restricted configurations proves the lower bound in

```math
 \left|\log Z_\Lambda(u)-\sum_B\log J_B(u)\right|
          \le C V\,\frac{\log L}{L}. \tag{11}
```

For the upper bound discard noninternal face costs and combine the good and bad integrals independently in each box. All constants are uniform in the number of boxes. The boundary tree matters here because fixing every original site gauge would cost order $V\log L$.

## 4. A tilted integral controls arbitrarily separated patches

Take $u=b$. Let $f_z$ denote the translate of the entire pattern by a vertex $z$, and $`H=\sum_z f_z`$. Write $P_F$ for the orthogonal projection onto the direct sum of the box curl spaces, extended by zeros on crossing faces. For a standard normal vector $Z$ on all positive faces and colors, let $H_F$ evaluate the same sum on $P_FZ$ with the linear sign for inverse faces and without the paths. The tuple functions are evaluated on Lie algebra matrices in the ambient matrix space. For real $|s|\le1$ we claim

```math
 \int e^{sH-b\sum_p E(U_p)}\,dU
 \le \left(\prod_B J_B(b)\right) e^{CV/L}\,\mathbb E e^{sH_F}. \tag{12}
```

First classify boxes by the good event of Section 3 and drop all crossing actions in the upper bound. For a specified set $\mathcal B$ of bad boxes, omit any translate having a patch crossing a box boundary or touching a bad box. The count is at most $`C(V/L+\sum_{B\in\mathcal B}v_B)`$. Indeed each fixed path edge or face occupies a given position at most once under translation of its base, for each slot of the fixed pattern. No estimate of the distance **between** patches is involved. The omission costs at most the exponential of that count since $|s f|\le1$.

Every remaining term can be evaluated using separate tree gauges, then replaced using (10) and Lipschitz continuity with total exponent cost $CVL^{-4}$. Extend the good Gaussian integrals to all coordinates and adjoin independent Gaussian boxes at the bad locations. Restore the omitted Gaussian terms with the same count bound. This bounds the integral for the specified set by the right side of (12) before adjusting the constant, times
$`\prod_{B\in\mathcal B}\exp(C v_B-cL^6)`$.
Summing the subsets contributes at most $\prod_B(1+e^{-c'L^6})$, absorbed in (12). This argument keeps all dependencies among distant patches of a single term.

As a function of the standard normals, $H_F$ has Lipschitz constant at most $C\sqrt V$. Apply Cauchy–Schwarz to the sum over translates, use bounded multiplicity of each face in the tuples and contractivity of $P_F$. For any $K$-Lipschitz function $h$ of a standard normal vector,

```math
 \log\mathbb E e^{s(h-\mathbb Eh)}\le \pi^2 s^2 K^2/8. \tag{13}
```

For completeness subtract an independent copy inside the exponential by Jensen. Join the two copies by $Z_\theta=Z\cos\theta+Z'\sin\theta$ for $0\le\theta\le\pi/2$. Apply Jensen to the normalized angle integral of $`\nabla h(Z_\theta)\cdot Z'_\theta`$ times $\pi/2$. The velocity is standard normal independent of $Z_\theta$, yielding (13) by its Gaussian moment. Smooth approximation extends this to Lipschitz $h$ by the linear growth bound.

By Jensen for the Wilson law, (11)–(13) and translation invariance,
$`s[V\mu_m(f)-\mathbb E H_F]\le C V(\log L/L+s^2)`$.
Taking both signs of $s=\sqrt{\log L/L}$ gives

```math
 \left|\mu_m(f)-V^{-1}\mathbb E H_F\right|\le C\sqrt{\log L/L}. \tag{14}
```

## 5. Restoring the torus and taking infinite time

Here is the projection estimate used twice. If two incidence maps $A,B$ on the same edge space differ in at most $r$ scalar rows, their ranges have a common subspace of codimension at most $r$ in each, namely the image of $\ker(A-B)$. Thus for their orthogonal range projections,

```math
 \mathbb E\|(P_A-P_B)Z\|^2=\|P_A-P_B\|_{\rm HS}^2\le 2r . \tag{15}
```

Indeed subtract the common projection and expand the square, using nonnegativity of the trace of the product of two projections. The global periodic curl matrix and its version with crossing rows zeroed differ in $O(V/L)$ rows including colors. The latter has range projection $P_F$ since arbitrary internal edges in different boxes can be chosen independently. Use (15) and the same bounded multiplicity argument as in (13) to replace $P_F$ in the translation average by the periodic curl projection $P_\Lambda$, at cost $C/\sqrt L$. The periodic Gaussian is translation invariant. This proves the Gaussian claim for $\mu_m$.

Next compare a torus of period $jm$ with $j$ independent copies of the period $m$ torus, indexing their edges by starting vertices and directions. At the seam of each copy, only the curl rows of time faces starting on its last slice can change. The rank cost in (15) is at most $CjV/m$. Average the translated pattern **only** over placements for which its unwrapped time interval lies in a single copy. At least half the placements qualify by the arc hypothesis. Each qualifying translation has the same long Gaussian expectation and the same short Gaussian expectation by translation invariance in the respective tori. Bounded multiplicity and Cauchy–Schwarz on this subset give

```math
 |\mathbb E f(P_{\Lambda_{jm}}Z)-\mathbb E f(P_{\Lambda_m}Z)|\le C/\sqrt m , \tag{16}
```

where the notation selects the indicated tuple in each field. Apply (14) with the periodic replacement to the long torus, then (7). The errors are uniform in $j$ and the ground limit is taken separately at each regulator. This proves (3) and its Gaussian assertion without any uniform spectral-gap or thermal-purity assumption.

## 6. Polynomial moments without a cutoff-dependent norm

For each positive face $p$,

```math
 \mu_m(e^{X_p/2})\le
 \left(\frac{Z_\Lambda(b/2)}{Z_\Lambda(b)}\right)^{1/V}\le C. \tag{17}
```

For the first inequality disseminate the reduction of one coupling from $b$ to $b/2$ along each of the four axes in turn. At each stage the modified faces form all translates in the previously used axes and are at a single position in the next axis. In that axis, of length $n$, the modified partition function is $\mathrm{Tr}(A K^{n-1})$ for positive $A,K$. If the axis belongs to the face, use the time-link modification of (6) on one step. If it is transverse, the modification multiplies a slice by a positive gauge-invariant function $F$ and $A=K^{1/2}F K^{1/2}$. In both cases $\mathrm{Tr} A^n$ is the partition function with the modification repeated everywhere in that axis. The inequality

```math
 \mathrm{Tr}(A K^{n-1})\le
 (\mathrm{Tr} A^n)^{1/n}(\mathrm{Tr} K^n)^{1-1/n} \tag{18}
```

follows by scalar Hölder in an eigenbasis of $K$ and Jensen on the diagonal entries of $A$. Divide by the unmodified partition function at every stage. After four stages only the one orientation has been changed everywhere. Reducing all other couplings as well increases the integral since $E\ge0$. This proves the first bound without parity restrictions. For the second use (11) with the same boxes and $`J_B(b/2)/J_B(b)=2^{Dq_B/2}`$. Equation (7) gives (17) also for the ground state.

A tuple of fixed length consequently has a uniform Gaussian tail in its norm by a union bound. This holds for the comparison Gaussian as well. Multiply a degree- $d$ polynomial by a radial cutoff equal to one through $R$ and decreasing linearly to zero at $2R$. Its supremum plus Lipschitz constant is $O_d((1+R)^d)$ and the omitted expectation is at most $`C_d e^{-c_d R^2}`$. Choose $R=C'_d\sqrt{\log L}$ in (3) and the Gaussian comparison. This proves (4).

## 7. An explicit connected correlation

For a single color, the periodic Fourier curl at wave vector $k$ is exterior multiplication by $`v_\mu=e^{ik_\mu}-1`$. Its range projection on two-forms is exterior multiplication followed on the right by its adjoint, divided by $`\|v\|^2`$, at nonzero $k$. This follows by resolving forms into those containing the unit vector $`v/\|v\|`$ and those orthogonal to that summand. At zero momentum the projection vanishes. For two parallel spatial faces the scalar covariance is therefore

```math
 c_\Lambda(t)=V^{-1}\sum_{k\ne0}e^{it k_4}
 \frac{q_1+q_2}{q_1+q_2+q_3+q_4},\qquad
 q_i=4\sin^2(k_i/2). \tag{19}
```

The mesh in each frequency direction is $2\pi$ divided by that side. Replacing the sum by the normalized Brillouin-zone integral $c(t)$ costs at most $C(1+t)/L$. Indeed on cells within twice the maximum cell diameter of the origin use boundedness and volume $O(L^{-4})$. Elsewhere the derivative is bounded by $C(t+1/|k|)$ using distance on the frequency torus. On each such cell the distances to the origin are comparable, so the integrated derivative bound is uniform even on unequal grids. Symmetry gives $c(0)=1/2$.

For the three spatial frequencies $k'$, put $`S=q_1+q_2+q_3`$ and $\cosh w=1+S/2$. The two geometric series in $e^{-w\pm i k_4}$ give the Fourier coefficient of $1/(S+q_4)$ as $e^{-tw}/(2\sinh w)$ for $`S>0`$, $t\ge0$. Hence

```math
 c(t)=\int_{[-\pi,\pi]^3}
   \frac{q_1+q_2}{2\sinh w} e^{-tw}\frac{d^3k'}{(2\pi)^3},
 \qquad
 t^4 c(t)\longrightarrow
 \int_{\mathbb R^3}\frac{y_1^2+y_2^2}{2|y|}e^{-|y|}
                 \frac{d^3y}{(2\pi)^3}=\pi^{-2}. \tag{20}
```

Use $y=tk'$, $w/|k'|\to1$ at zero and $w\ge c|k'|$ on the cube. The scaled integrand is dominated by $C|y|e^{-c|y|}$. The angular average replaces the numerator by $2|y|^2/3$ and the radial integral of $r^3 e^{-r}$ is six.

In the Gaussian model the mean of $X_p$ is $D c_\Lambda(0)/2$. Pairing the four variables in the covariance of two squared norms gives $D c_\Lambda(t)^2/2$. For either Wilson functional the error in this covariance is at most $C(\log L)^{5/2}/\sqrt L$ by (4) and bounded means. Since $t\le b^{1/500}$, both $t^4(1+t)/L$ and $t^8(\log L)^{5/2}/\sqrt L$ tend to zero. This proves (5). For example the limiting coefficient is $3/(2\pi^4)$ for the defining $SU(2)$ theory in (1).

## 8. One growing scale for all separated Wick words

**Theorem 3.** Choose a single $s=s(b)\to\infty$ with $\log s=o(\log b)$, for example $s=\exp(\sqrt{\log b})$. Regard $1/s$ as the mesh for this section only. For both states, the joint moments of the following invariant Wick polynomials converge to those of $D$ independent free Maxwell curvatures and their derivatives, contracted with the same invariant tensors. This holds uniformly on compact sets of pairwise distinct rescaled points, hence against all smooth compactly supported joint tests away from coincidences, including reflected products with that separation.

Here are the precise lattice representatives.

1. At a site $x$ use the Lie algebra projection of (2) for faces $ij$ based at $x+h$ and transported to $x$. The finitely many offsets $h$ and paths have bounded lattice size for each word. Write its components in an orthonormal color basis as $\xi_{ij}^c(x,h)$. Use forward differences on the offset variable and define

```math
 V^c_{ij,\alpha}(x)=s^{2+|\alpha|}
   \left.\Delta_h^\alpha \xi^c_{ij}(x,h)\right|_{h=0},
 \qquad \Delta_\ell f(h)=f(h+e_\ell)-f(h) . \tag{21}
```

The transportation is performed before differencing. All components transform by the same adjoint action at $x$. Paths can be any fixed choices for these offsets.
2. For a list of such linear variables $V$ at one site use the covariance $\Sigma$ obtained by applying their linear stencils and scaling to the **original periodic Gaussian** of Theorem 1. In this prescription the transporters drop out. Use that same deterministic matrix for both Wilson functionals. For the list with slots $1,\ldots,q$ define the Wick word by

```math
 [t_1\cdots t_q]\exp\!\left(t\cdot V-\tfrac12 t^\top\Sigma t\right). \tag{22}
```

Contract color indices with an adjoint-invariant tensor. Covariance in the Gaussian prescription is color diagonal with identical entries across colors, so this is gauge invariant within the patch. Coordinates and orientation lists can be combined linearly. For a single quadratic energy this prescription centers the squared Lie algebra projection by its Gaussian mean.
3. Locate the words at sites with $x/s$ in a fixed compact region of unwrapped space-time, separated in these coordinates by at least $`\epsilon>0`$. Take the expectation of their product. For joint smearing use the sum with weight $`s^{-4n}f(x_1/s,\ldots,x_n/s)`$ for $n$ words, using a common interior origin. Reflection is ordinary lattice reflection of paths and orientations with complex conjugation of coefficients. The Gaussian prescription respects it because the oriented curl range is invariant under the induced signed permutation. A reflected forward stencil is reflected as a whole.

*Proof.* Write $w$ for the sum of $2+|\alpha|$ over all slots in all words. After expanding (22), coefficients in the original variables are $O(s^w)$, since each covariance contraction has at most the product of the two slot scales. All shapes and degrees are fixed. Thus (4) replaces either Wilson expectation by the same periodic Gaussian moment with error at most
$C s^w(\log L)^{(q_{\rm tot}+1)/2}/\sqrt L=o(1)$
where $q_{\rm tot}$ is the total slot count. This uses the comparison of **each** state to the Gaussian. All times fit inside a half period for sufficiently large $b$. Gaussian evaluation of (22) cancels every within-word contraction. Indeed, multiplying the generating exponentials and taking expectation leaves just the exponential of the cross covariances. It remains to identify a single cross covariance, including differences.

Use the Fourier convention $e^{ik\cdot (x-y)}$ with $z=x-y$. For orientations $ij,kl$ and multi-indices $\alpha,\eta$, put $h_0=|\alpha|+|\eta|$. With $p$ now denoting the frequency vector, write $`v_i=e^{\mathrm i p_i}-1`$ and $`\bar v_i=e^{-\mathrm i p_i}-1`$. Define

```math
 N_{ij,kl}(v,\bar v)=
 v_i\bar v_k\delta_{jl}-v_i\bar v_l\delta_{jk}
 -v_j\bar v_k\delta_{il}+v_j\bar v_l\delta_{ik}.
```

The projection computation in (19) gives the equal-color covariance

```math
 \frac{s^{4+h_0}}{V}\sum_{p\ne0} e^{\mathrm i p\cdot z}
 \frac{v^\alpha\bar v^\eta N_{ij,kl}(v,\bar v)}{\sum_a |v_a|^2}.
 \tag{23}
```

Different colors have zero covariance. The sum can be replaced by the normalized integral with error $O(s^{4+h_0}(1+s)/L)=o(1)$ by the cell argument of Section 7. The unscaled quotient is bounded and its derivative is $O(1+1/|p|)$.

Choose an axis $a$ on which $|z_a|\ge\epsilon s/2$, and put $\sigma=\mathrm{sign} z_a$. Write $p'$ for the other three frequencies. The numerator in (23) is a Laurent polynomial of fixed degree in $e^{\mathrm i p_a}$. Once $|z_a|$ exceeds this degree, termwise application of (20) integrates out $p_a$ **exactly**. The result has the numerator evaluated at $p_a=\mathrm i\sigma w'$, multiplied by $e^{-w'|z_a|}/(2\sinh w')$, where $`\cosh w'=1+\frac12\sum_{j\ne a}|v_j|^2`$. Continue the two factors $`v_a,\bar v_a`$ by their displayed exponentials, without complex conjugation after the substitution. The equality follows because a Laurent monomial of degree $d$ shifts $|z_a|$ to $|z_a|+\sigma d$.

Set $u=sp'$, $r=z/s$, $\zeta' =u$ and $\zeta_a=\mathrm i\sigma |u|$. Then $`s v_j\to\mathrm i\zeta_j`$ and $`s\bar v_j\to-\mathrm i\zeta_j`$. The factors are bounded in magnitude by $C|u|$ after scaling since $w'\asymp |p'|$. Including the Jacobian and the prefactor, the absolute integrand is at most
$C |u|^{1+h_0}e^{-c\epsilon |u|}$.
Consequently the limiting expression, uniformly for the indicated $r$, is

```math
 \partial_r^\alpha(-\partial_r)^\eta
 \left(-\delta_{jl}\partial_i\partial_k+\delta_{jk}\partial_i\partial_l
       +\delta_{il}\partial_j\partial_k-\delta_{ik}\partial_j\partial_l\right)
 \frac{1}{4\pi^2|r|^2}. \tag{24}
```

Indeed the scalar integral underlying this formula is
$`\int e^{\mathrm i u\cdot r'-|u||r_a|}(2|u|)^{-1}\,d^3u/(2\pi)^3=1/(4\pi^2|r|^2)`$
by radial integration. Differentiating it on the chosen half-space produces exactly the factors just obtained. Uniformity follows on the finitely many axis and sign regions by truncating the common integrable majorant, then using uniform convergence on bounded $u$ away from zero. The same proof handles reflected stencils, where an orientation reversal contributes its sign and a bounded shift of the face base changes the rescaled displacement by $O(1/s)$.

Equation (24) is the covariance of the curls of independent vector potentials with scalar Green function $1/(4\pi^2|r|^2)$, differentiated in the two arguments. The finite cross-contraction formula proves the joint limit. The uniform estimate on compact separated supports gives the stated Riemann sums even for non-product tests. For instance, taking two spatial $12$ energies, the connected limiting kernel along the rescaled time axis is $D/(2\pi^4 |r_4|^8)$ by (24) and the two cross pairings.

This gives an entire separated family on **one** choice of $s$, with specified subtractions independent of the state. Its physical unit is $a_N s(b)$, tending to zero along the logarithmic trajectory. These are Gaussian Wick subtractions at the indicated scale. No identification with the common reference-scale renormalization and mixing of YM-D15 is assumed.

## 9. General inserted words and a test using distinct time separations

This section is independent of the weak-coupling argument. Its input for the full renormalized hierarchy remains open. It addresses the insertion caveat in the [YM-E8 statement](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E8/). For comparison, [Fedotkin's separator proposal](https://doi.org/10.5281/zenodo.25166286) relates pressure to partial records and gives a conditional spectral criterion. We do not assume a separator bound.

At a fixed regulator use a common $r$-step slab for any finite list of bounded, potentially cutoff-dependent insertion operators $A_\alpha$. Pad shorter slabs by the **actual empty transfer steps** at the prescribed positions. This includes the whole slab of a reflected product as one insertion. Write

```math
 Z_m=\mathrm{Tr}T^m,\quad
 \mu_\alpha=Z_m^{-1}\mathrm{Tr}(T^{m-r}A_\alpha),\quad
 B_\alpha=A_\alpha-\mu_\alpha T^r,\quad
 \delta_\alpha=\langle\Omega,A_\alpha\Omega\rangle-\mu_\alpha .
 \tag{25}
```

This subtraction centers the *whole* measurement to estimate its error, preserving all field counterterms already present. With $`0<u<m-2r`$ an integer, define the periodic matrix
$`C_{\alpha\eta}(u)=Z_m^{-1}\mathrm{Tr}(T^{m-2r-u} B_\alpha^*T^u B_\eta)`$.
Both gaps can be chosen strictly positive in physical units for a fixed local slab and sufficiently large physical period.

**Proposition 4.** For any real coefficients $a_l$ on finitely many such gaps $u_l$ satisfying
$`\sum_l a_l=1`$ and $`\sum_l a_l x^{u_l}\ge0`$ for $`x>0`$, and every complex vector $z$,

```math
 \left|\sum_\alpha z_\alpha\delta_\alpha\right|^2
 \le (Z_m-1)\sum_l a_l\,z^*C(u_l)z
 \le (\mathcal P_m^{-1}-1)\sum_l a_l\,z^*C(u_l)z ,
 \qquad
 \mathcal P_m=\frac{\mathrm{Tr}T^{2m}}{Z_m^2}. \tag{26}
```

The first constant is optimal over bounded slab operators at fixed $T$. Even just one gap with coefficient one works. With several gaps a convenient choice of polynomial is $`x^{u_0}(\sum_i w_i x^{ih})^2`$ with $`\sum_i w_i=1`$ and all resulting gaps allowed. Minimizing the quadratic form in $w$ for each test uses only periodic data and may cancel off-diagonal contributions.

*Proof.* Diagonalize $T$ with $\lambda_0=1$ and $`0<\lambda_i<1`$ for $`i>0`$. Set $`B=\sum z_\alpha B_\alpha`$, $`d_i=\lambda_i^{-r}B_{ii}`$, $`p_i=\lambda_i^m/Z_m`$. For every gap the double sum is absolutely convergent by boundedness and the positive gaps. The weighted result is

```math
 \frac1{Z_m}\sum_{i,j}\lambda_i^{m-2r}|B_{ji}|^2
       \sum_l a_l(\lambda_j/\lambda_i)^{u_l}
 \ \ge\ \sum_i p_i |d_i|^2 . \tag{27}
```

The thermal mean $`\sum p_i d_i`$ vanishes, and $`d_0=\sum z_\alpha\delta_\alpha`$. Cauchy–Schwarz on the excited part gives $`\sum p_i|d_i|^2\ge p_0 |d_0|^2/(1-p_0)`$. For $p_0=1$ the error is zero directly. For $`p_0<1`$, a diagonal $B$ with $d_0=1$ and all other $`d_i=-1/(Z_m-1)`$ attains equality. Finally $`\mathcal P_m=\sum p_i^2\le p_0`$. This proves (26).

**Implication for the roadmap.** For each generating word and each required translated reflected product, if the purity tends to one and the corresponding physically separated $C(u)$ stays bounded in the ordered limit, the difference vanishes. No uniform operator norm or coincident-square estimate is needed. It also suffices that purity stay bounded below and the separated or filtered variance tend to zero. For example, with ordered bounds on $1/\mathcal P_m$, one may first take the two upper limits at each fixed physical gap and then send this gap to infinity if the limiting reflected covariance clusters. These statements give zero ordered upper limit of the absolute error. If literal inner limits are required separately, they must exist or the bound must already vanish at each fixed $k$, as it does in Theorem 1. For a common choice of centering in the two states the same calculation applies to that chosen observable. For changing centerings expand the products and check the lower moments and coefficients as well.

Purity alone does not control singular insertions. For instance, take $T=\mathrm{diag}(1,1/2)$, $r=0$ and $A_m=\mathrm{diag}(0,2^m)$. The purity tends to one while $`\mu_m(A_m)=1/(1+2^{-m})`$ and the ground value is zero. The separated variance diverges. This is an algebraic stress test of a proposed inference, outside the Wilson family.

## 10. Scope and outstanding work

The direct estimates (3)–(5) and Theorem 3 use the actual faithful Wilson action and apply to any global form admitting the specified representation. The comparison holds for each allowed fixed geometry before the large-volume limit. It includes local curvature-energy fluctuations and their nonzero leading correlation in a growing lattice window. It does not establish that these words with this normalization form a continuum-total family. In particular a power of $a_N^{-1}$ in a normalization need not be absorbed by any inverse power of $b\asymp\log(1/a_N)$. Applying (26) to a selected [YM-D15 witness](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/) still calls for a bound on the product in (26) for **every** required insertion with its actual renormalization, or an extension of the direct comparison to that scale. Neither a physical mass gap nor the full YM-E8 correspondence follows here.

STATUS: PARTIAL
