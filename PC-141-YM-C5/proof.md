# Low positive energies in both charge sectors of the four-dimensional SU(3) Wilson model

**Physics Commons PC-141, [YM-C5](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C5/). Partial result for expert review.**

## 1. Statement

On even periodic hypercubes of side $L$ in four dimensions use Haar probability on positive edges, the inverse on a reversed edge, and density proportional to

```math
 \exp\left(b\sum_p\mathrm{ReTr} U_p\right),\qquad b>0.
```

Each unoriented elementary square occurs once. The trace is unnormalized, so $`\beta_W=3b`$ in the convention with normalized trace in the exponent. Lattice spacing is one. Let $\mu$ be **any** local weak limit along a subsequence $L\to\infty$ at this fixed $b$. Use the site-reflected physical Hilbert space of gauge-invariant future observables. Write $T$ for the one-step contraction, $\Omega=[1]$, $H=-\log T$, and $C$ for the linear unitary induced by entrywise complex conjugation of the links. Let $`\mathcal H_\pm`$ be its two eigenspaces.

**Theorem.** For $b\ge 2^{375}$, in each of $`\mathcal H_+`$ and $`\mathcal H_-`$,

```math
 \mathrm{rank}\,{\bf1}_{(0,\,2^{125} b^{-1/3}]}(H)=\infty. \tag{1}
```

The interval **excludes zero energy**, even if the limit has several stationary states. More precisely, put $R=\lfloor b^{1/3}/2^{20}\rfloor$, $a=2^{104}/R$. There are explicit real gauge-invariant spatial observables $`F_+,F_-`$ of the indicated parities, supported in a box of diameter $O(R)$, with

```math
 \mu(F_\pm\,\tau^n F_\pm)-\lim_{k\to\infty}\mu(F_\pm\,\tau^k F_\pm)
 \ \ge\ 2^{-88} e^{-an}\qquad(n=0,1,\ldots). \tag{2}
```

Here $\tau$ shifts one step in Euclidean time. All constants are intentionally loose. There is no numerical extrapolation.

**Spatial momentum refinement.** For each trial projected into $(0,a]$, the spatial spectral measure for translations by $16R$ sites along each axis has density of its absolutely continuous part at least $2^{-88}$ on a set of normalized Haar measure at least $63/64$ on the momentum torus. Both bounds hold together on a set of measure at least $31/32$. These are momenta modulo the reciprocal lattice of that grid. This conclusion concerns spatial translations only and allows arbitrary spectral type in energy.

In particular, if such a direct limit has a simple vacuum and a positive mass gap, that gap is at most $2^{125}b^{-1/3}$. The proof supplies neither simplicity nor a positive lower bound. It does not select a pure phase from a mixture. There is no inference about the continuum gap or the asymptotic scaling law. The estimates bound the bottom of the positive spectrum from above in lattice units.

**Idea.** A slowly varying change of the links in a four-dimensional box moves a family of parallel rectangular holonomies by a detectable amount at bounded cost in probability. Transport the holonomies to a common color frame and combine their traceless imaginary parts. The norm and the middle eigenvalue of the resulting Hermitian matrix retain fluctuations after conditioning on the exterior, in the mean-square sense of (12). They move little in one time step because the rectangles have disjoint edges and the paths to their common root spread out. Conditional variance prevents a spurious contribution from the stationary subspace.

## 2. Periodic limits and the cut between two slices

We give the reconstruction details to specify the space in (1). Compactness of the countable product gives subsequences by extending the periodic configurations to the lattice. Translation, coordinate symmetries, charge conjugation and local gauge symmetry pass to the limit. So does the Gibbs resampling identity for any fixed finite edge set. Indeed its conditional density is the product of the incident plaquette factors divided by their Haar integral. This resampling maps continuous cylinders to continuous cylinders. Pass the identity against exterior cylinders to the limit, then extend by bounded approximation or the monotone class theorem. This is the DLR property used below.

### 2.1 Temporal gauge and reflection

Use a larger auxiliary space for intermediate estimates. Transport the spatial links at each time along the vertical lines to time zero, taking the gauge transformation at time zero to be the identity. All time links become identities on the infinite lattice. Each transformed cylinder involves only finitely many original links. The transformed slice law is stationary. In fact it is invariant under residual time-independent spatial gauges, by gauge invariance at the reference slice. Changing the reference slice acts by a configuration-dependent residual gauge. Averaging a test over residual gauges first makes this change immaterial. This also proves the time reflection symmetries. Equivalently one can take the local limit of the following finite implementation.

On the torus leave one distant temporal bond **layer** unfixed. The transformations along the remaining temporal forest give Haar spatial links before weighting and independent Haar holonomies on the remaining layer. This follows successively from Haar invariance on the tree, or by conditioning on the temporal links and changing each spatial link by its two endpoint gauges. For spatial configurations $u,v$, write

```math
 K(u,v)=\exp\left(b\sum_e \mathrm{ReTr}(u_e v_e^\dagger)\right),
 \qquad M(u)=\exp\left(\tfrac b2\sum_{p\ {\rm spatial}}\mathrm{ReTr} U_p\right).
```

In the cyclic integral the ordinary steps have kernel $MKM$. The distant step has $MKPM$, where $P$ averages over the spatial vertex gauge group. Indeed the remaining temporal holonomies act as a gauge of the next slice. Both $K$ and $M$ commute with $P$ by invariance under simultaneous vertex gauges, and $P$ is an orthogonal projection. $K$ is a positive kernel by the exponential series for the real entry dot product. In particular $KP=PKP$ is positive as a kernel, also by averaging its Gram vectors. One can omit any set of edge factors of $K$ and retain positivity.

For reflection about sites at times $0,L/2$, leave the seam just before $L/2$. Commute $P$ through the last multiplier onto the distant site between the two equal half products. No test touches that site for large $L$. The reflected integral is a squared norm with an orthogonal projection at that site, integrated over the near slice. For reflection about the links between $0,1$ and at the opposite cut, place $P$ at the far cut. The two boundary kernels give a positive tensor product between the reflected halves. This follows by integrating out the interiors to leave a function of the two boundary slices on each side. All tests here have fixed support away from the distant cut for large $L$. In particular, **deleting any fixed finite set of near crossing factors** preserves positivity for the link reflection, with the original partition denominator. The deletion is multiplication of the integrand by a bounded continuous cylinder. All these inequalities survive the local limit. They hold with any coordinate taken as time.

Write $\theta$ for the site reflection $t\mapsto-t$, and use the site form

```math
 (F,G)_0=\mathbb E[\overline{\theta F}\,G],\qquad F,G\text{ supported at times }t\ge0
```

on temporal-gauge cylinders, where $\theta$ only reflects the arguments. Forward shift is symmetric for this form. It descends to a contraction on the quotient completion since
$`\|\tau^n F\|_0^2\le\|F\|_0\,\|\tau^{2n}F\|_0`$ and the iterated last norms are bounded by $`\|F\|_\infty`$. The link form $`(F,\tau G)_0`$ is positive by the preceding argument. Denote the resulting operator also by $T$, so $0\le T\le I$ and $T\Omega=\Omega$. Multiplication $`M_f`$ by a time-zero function has norm at most $`\|f\|_\infty`$, by site positivity applied to $`(\|f\|_\infty^2-|f|^2)^{1/2}F`$, and adjoint $`M_{\bar f}`$.

The closed span of the images of gauge-invariant original future cylinders is isometric to the physical site reconstruction, since temporal gauge leaves their values unchanged. It reduces $T$ by shift invariance and self-adjointness. The same reasoning gives the commuting charge involution $C$, acting by pullback with no conjugation of scalar coefficients. On time-zero functions the site norm equals the ordinary $L^2$ norm.

### 2.2 No zero transfer eigenvectors

This fact has a classical antecedent in [Fredenhagen (1985)](https://link.springer.com/article/10.1007/BF01210746). We include a local proof to avoid any assumption about injectivity surviving limits.

For a finite set of spatial edges $E$, let $`r=(r_j)`$ collect the real and imaginary matrix entries on it at time zero. Let $B$ be the positive link form with $`\exp(b\,r(0)\cdot r(1))`$ deleted. In quadratic form notation,

```math
 Q(F)=(F,TF)_0=\sum_{\nu\ge0}\frac{b^{|\nu|}}{\nu!} B(M_{r^\nu}F). \tag{3}
```

Uniform convergence gives this first on cylinders. The constant term gives $0\le B\le Q\le I$, so $B$ descends to the completion. The series then converges there even in operator norm by boundedness of the finitely many coordinates and the factorials. If $T\xi=0$, each $`B(M_{r^\nu}\xi)=0`$. Applying (3) with an extra monomial gives $`T M_{r^\alpha}\xi=0`$ for every $\alpha$. Thus the kernel is orthogonal to every $`M_p T\eta`$ for a slice polynomial $p$, since it is invariant also under $`M_{\bar p}`$. Their span is dense. Finite sums of products of a slice polynomial and a shifted future polynomial exhaust the temporal-gauge cylindrical polynomials, which are uniformly dense on each finite support. Therefore $\ker T=0$ and the spectral logarithm is densely defined on the entire physical space. The dimension of $\ker H=\ker(I-T)$ remains to be determined.

### 2.3 A polynomial one-step inequality

The following estimate is the periodic SU(3) version of [Bo Chen, YM-C7, Supplement E, (E4)](https://github.com/bochencs/pc141-ym-c7-so3-perimeter-bound-slice-exponents/blob/2b1bc91438e31e8df2881c4996d8448f3a98eb3e/PROOF.md). We use real ambient coordinates, including both parts of every complex entry. For a real vector polynomial $Z$ in the entries at one slice, in temporal gauge,

```math
 \mathbb E\|Z_0-Z_1\|^2
 \le \sum_{|\alpha|\ge1}\frac{b^{-|\alpha|}}{\alpha!}
             \mathbb E\|\partial^\alpha Z_0\|^2.                 \tag{4}
```

The extension off the group is part of the choice of $Z$.

Here are details that allow a nonproduct boundary form at the opposite cut. Complete the quotient for $B$, writing $`[f]_B`$ for its vectors. In a direct sum over multi-indices define

```math
 (V_f)_\nu=\sqrt{b^{|\nu|}/\nu!}\,[r^\nu f]_B.
```

By (3) and polarization, $`\langle V_f,V_g\rangle=(f,Tg)_0`$. Lowering the $j$-th index by $`(a_j v)_\nu=\sqrt{\nu_j+1}\,v_{\nu+e_j}`$ gives $`a_j V_f=\sqrt b V_{r_j f}`$. Every polynomial in the shifts and their adjoints acts on these vectors, since their squared coordinate bounds have factorial tails. For a real component $p$ put $A=p(a/\sqrt b)$, $`v=V_1`$. Normal ordering gives

```math
 [A,A^*]=\sum_{|\alpha|\ge1}\frac{b^{-|\alpha|}}{\alpha!}
      \partial^\alpha p(a/\sqrt b)^*\partial^\alpha p(a/\sqrt b).
```

Indeed in one coordinate, moving $a^m$ past $`(a^*)^n`$ with $j$ contractions gives $\binom mj\binom nj j!$, by $`[a,a^*]=1`$ and induction. The different coordinates commute. Now

```math
 \mathbb E(p_0-p_1)^2
 =2\mathrm{Re}\langle A^*v,Av\rangle-2\|Av\|^2
 \le\|A^*v\|^2-\|Av\|^2.
```

Here $`\langle v,V_{p^2}\rangle=\mathbb E p_0^2`$ by stationarity. The commutator bounds the last expression by the stated sum since $`\|V_g\|^2\le\mathbb E|g_0|^2`$. Sum over components. This proof uses positivity of the deleted form, without factorizing the two half-volume measures.

## 3. Two elementary Wilson bounds

Use the Hilbert–Schmidt norm $`\|\cdot\|`$ and write $`D(U)=3-\mathrm{ReTr}U=\|I-U\|^2/2`$. For $b\ge1$ and positive integer sides $m,n$ in fixed coordinate planes we use

```math
 \mathbb E\|I-U_p\|^2\le 256/b,\qquad
 \mathbb E\|I-U_{m\times n}\|^2\le 256mn/b.                     \tag{5}
```

**First inequality.** Write $V=L^4$ and $Z(b)$ for the partition function with weights $e^{-bD}$. Fix a spanning tree of the ordinary cube, taking all its links to identity. The remaining $3V+1$ links still have product Haar reference measure. This follows by conditioning on the tree links and changing variables at the endpoints. Write $h$ for the Haar probability of the ball $`\|I-U\|\le b^{-1/2}`$. Restrict all remaining links to that ball. A plaquette then has norm distance at most $4/\sqrt b$ by telescoping, so

```math
 Z(b)\ge e^{-48V} h^{3V+1}.
```

For an upper bound at $b/2$ retain one interior plaquette per nontree edge of the ordinary cube, dropping the rest. To see the triangular choice explicitly, use the tree of paths traversing axes $1,2,3,4$ in order from the lower corner. A nonwrap link in direction $i$ is off the tree when its base $x$ has a later positive coordinate. Take the largest such $`j>i`$. Use the $(i,j)$ square based at $`x-e_j`$. Both $j$ links are tree links, and the other $i$ link is earlier in the sum of the later coordinates. Thus the chosen squares are distinct and reverse-order integration gives

```math
 Z(b/2)\le I_b^{\,3V+1-4L^3},\qquad
 I_b=\int e^{-b\|I-U\|^2/4}\,dU .
```

There are $4L^3$ wrap links, all omitted here. To bound $`I_b/h`$, cover the group inside radius $(m+1)/\sqrt b$ by balls of radius $1/\sqrt b$ centered at a maximal separated subset there. Packing the disjoint half-radius ambient balls in $\mathbb R^{18}$ bounds their number by $(2m+3)^{18}$. Haar invariance gives equal masses. Hence

```math
 I_b/h\le\sum_{m\ge0} (2m+3)^{18} e^{-m^2/4}<e^{100}.
```

For instance for $m\le31$ use $32\cdot65^{18}$, and for $m\ge32$ use $18\log(2m+3)\le m^2/8$ (true at 32 and increasing margin), giving a tail below one. Jensen gives $`(b/2)\mathbb E_b\sum_p D(U_p)\le\log Z(b/2)-\log Z(b)`$. Divide by $V$, then take the local limit at fixed $b$. Symmetry gives $`3b\,\mathbb E D(U_p)\le 48+300`$, enough for (5).

**Second inequality.** Take one side direction as time in the auxiliary reconstruction. The open spatial path of length $m$ has matrix entries of total squared norm 3. Their summed lag- $n$ inner products are the rectangular trace expectation, since the two vertical lines are fixed to identity. The spectral inequality $1-x^n\le n(1-x)$ on $[0,1]$ gives $`\mathbb E D(U_{m\times n})\le n\mathbb E D(U_{m\times 1})`$. Interchange axes and repeat. No charged path is assumed to be a physical state.

**Tree estimate used below.** In an ordinary box of side lengths at most $8R$ use the same ordered tree from the lower corner. In that gauge each link is a product, up to orientation, of at most three strip holonomies of sizes $`1\times h_j`$, $`h_j\le8R`$. Indeed translate the link along the last nonzero later coordinate down to the base face. Both long sides are tree paths. Repeat until the translated link is in the tree. Minkowski and (5) imply for every such link

```math
 \big(\mathbb E\|I-u_e\|^2\big)^{1/2}\le 3\sqrt{8\cdot256R/b}
 \ \le\ 2^8\sqrt{R/b}.                                          \tag{6}
```

The gauge here can be chosen locally on original configurations, independently of the temporal gauge used for (4).

## 4. Rectangles and their one-step cost

For now assume $R\ge1$ integral and $b\ge 2^{60}R^3$. Use spatial coordinates $x,y,z$ at $t=0$. For $`0\le i,j<R`$ start at $(2R+i,i,j)$ and traverse a square $`W_{ij}`$ by $4R$ steps in each of $+x,+y,-x,-y$, in that order. A path symbol in a product denotes its holonomy. These squares are edge-disjoint. At fixed $j$ both the horizontal lanes $i,4R+i$ and the vertical lanes $2R+i,6R+i$ are distinct as $i$ varies.

Connect the origin to this starting vertex by $`P_{ij}`$. For $k=0,\ldots,R-1$, start layer $x=k$ at transverse coordinates $(\lfloor ki/R\rfloor,\lfloor kj/R\rfloor)$, increase first $y$, then $z$ to their values for $k+1$, then step in $+x$. Continue along $+x$ to $2R+i$. Each connector has length at most $5R$, uses no edge twice, and shares no edge with any square. In the final straight portion the only possible common horizontal lane is its own, ending just as its square starts. For the numbers $`n_e`$ of connectors on each edge we have

```math
 \sum_e n_e^2\le 64 R^4.                                        \tag{7}
```

At layer zero use $3R^4$. At layers $`1\le k<R`$ a given step determines two floor values, each at index $k$ or $k+1$, so the occupancy is at most $\lceil R/k\rceil^2\le4R^2/k^2$. Total occupancy per layer is at most $3R^2$. Use $`\sum_{k\ge1}1/k^2\le2`$ and add at most $2R^3$ distinct remaining steps.

Write $\mathcal D(A)$ for the traceless part of $(A-A^\dagger)/(2\mathrm i)$, an orthogonal contraction in real Hilbert–Schmidt norm. Our traceless Hermitian matrix and scalar trials are

```math
 Z=\frac{\sqrt b}{R^2}\sum_{i,j}\mathcal D(P_{ij} W_{ij} P_{ij}^\dagger),
 \qquad F_+=\|Z\|,\qquad F_-=\lambda_{\rm middle}(Z).             \tag{8}
```

Both functions of the matrix are 1-Lipschitz by the triangle inequality and the eigenvalue min-max principle. The matrix conjugates at the root under gauge change. Under charge conjugation it goes to $-Z^T$. Thus the trials are gauge invariant and have the indicated charges.

**Cost estimate.** Extend every reverse step by the adjoint on ambient matrices. In (4) a $k$-th derivative of one summand before scaling is a sum of at most $2^k$ products with insertions of matrix units or their imaginary multiples and adjoints. The factors have operator norm at most one at unitary inputs. For $k\ge1$ at least one matrix unit gives Hilbert–Schmidt norm at most one per product. When all derivatives are on connectors, one may replace $W$ by $W-I$ before differentiating, since $\mathcal D(PP^\dagger)=0$ identically on the ambient space. The bound per product then improves to $`\|W-I\|`$.

Separate the multi-indices according to whether they hit a square. In the first case only one summand contributes. Each of $16R$ square links can supply one of 18 coordinates, with no repetition. Each of at most $5R$ connector links can supply up to two, with at most 36 coordinate slots if one allows both traversals. For an upper count use two copies of each connector coordinate as separate selectable slots. Every viable multi-index is counted at least once. The derivative multiplicity bound is $`2^{k_c}`$ for $`k_c`$ connector derivatives, since a square coordinate has only one location. Dropping the factorial denominators, this part of (4) costs at most

```math
 \frac b{R^2}\big[(1+1/b)^{288R}-1\big](1+4/b)^{180R}
 \ \le\ 576/R.                                                   \tag{9}
```

Use $`(1+u)^n-1\le nu\,e^{nu}`$ and $e^{1008R/b}\le 2$.

For connector-only derivatives expand the squared sum in ordered pairs of paths. A pair sharing $s$ connector edges contributes only indices on those edges. By (5) and Cauchy–Schwarz the expectation of the product of the two loop errors is at most $4096R^2/b$. The sum of derivative weights for this pair is at most
$(1+4/b)^{36s}-1\le288s/b$, since $s\le5R$. Summing $s$ over pairs gives (7). Thus this part costs at most

```math
 \frac b{R^4}\frac{4096R^2}{b}\frac{288}{b}\,64R^4\le 1/R.       \tag{10}
```

Combining and applying Lipschitz continuity in temporal gauge gives

```math
 \mathbb E (F_{\pm,0}-F_{\pm,1})^2\le 2^{10}/R.                    \tag{11}
```

In particular we have differentiated only the matrix polynomial. No smoothness of a multiple eigenvalue is needed.

## 5. A uniform lower bound after removing stationary contributions

We prove that for the set $S$ of links changed below, with $\mathcal E$ the sigma field of all original links off $S$,

```math
 \mathbb E\,\mathrm{Var}(F_\pm\mid\mathcal E)\ge 2^{-87}.     \tag{12}
```

In particular, conditioning on any information recoverable arbitrarily far away cannot freeze these variables.

### 5.1 A local, volume-preserving change of links

Use the local ordered tree in $x,y,z,t$ order, on the box
$[0,7R]\times[-R,5R]^3$. Let

```math
 u(q)=(1-\mathrm{dist}(q,[0,R-1])/R)_+,\quad
 w(y,z,t)=u(y)u(z)u(t).
```

At each $x=3R,\ldots,6R-1$ change the forward $x$ links with $`w>0`$, **in the local tree gauge**, by

```math
 U_e\ \longmapsto\
 \exp\left(\frac{\mathrm i s\,w(y,z,t) B}{3R\sqrt b}\right)U_e,  \tag{13}
```

where $B$ is any fixed traceless Hermitian matrix. Call the change in original variables $`\Phi_{s,B}`$ and let $S$ be precisely these links. No tree edge moves, since the horizontal tree lies at $y=z=t=-R$. All affected plaquettes are inside the box. Conditional on the exterior of $S$, the frame is fixed and this is left multiplication by fixed matrices conjugated back at the starting vertices. It preserves conditional product Haar and is a one-parameter group. The conditional Wilson density is in general changed.

Write $A$ for $b$ times the sum of real traces of the affected squares, and $`\ell_B=A'(0)`$ along (13). There exists a common nonnegative $J$ satisfying

```math
 |A''(s)|\le J\|B\|^2\quad(s\in\mathbb R),\qquad \mathbb E J\le 2^{10}.       \tag{14}
```

Indeed, cycle an affected plaquette to the real Hilbert–Schmidt pairing
$\langle X,e^{sL}Y\rangle$ with $Y$ one transverse link or its adjoint, $X$ the adjoint of the other three factors in cyclic order. Here

```math
 L Y=\frac{\mathrm i}{3R\sqrt b}(aY B-c B Y),
```

and $a,c$ are the two horizontal weights, with $|a-c|\le 1/R$. For example the word is
$e^{\mathrm i s a B/(3R\sqrt b)}U V (U')^\dagger e^{-\mathrm i s c B/(3R\sqrt b)}(V')^\dagger$
with $X=(U V (U')^\dagger)^\dagger$, $Y=(V')^\dagger$. Skew-adjointness of $L$ bounds the absolute second derivative by $`\|LX\|\|LY\|`$. For either unitary $D=X,Y$,

```math
 3R\sqrt b\,\|LD\|\le\|B\|(1/R+2\|D-I\|).
```

Use the arithmetic mean of the two squared bounds and $(u+v)^2\le2u^2+2v^2$. We may take

```math
 J=\frac1{9R^2}\sum_{\rm affected}
   \big[2/R^2+4(\|X-I\|^2+\|Y-I\|^2)\big].
```

There are at most $3(3R)(5R)^3=1125R^4$ terms, counting the transverse directions and a collar of the weight support. By telescoping and (6) the expected sum of the two errors in one bracket is at most $10\cdot2^{16}R/b$. This gives (14), using $b\ge2^{60}R^3$.

Conditional Haar invariance implies $`\mathbb E(\ell_B^2+A''(0))=0`$ by twice differentiating the integral of the shifted density. The variables are bounded at the fixed regulator $b,R$ and the integration is over finitely many links. Since $`\ell_B`$ is linear in $B$, the norm of this functional satisfies $`\mathbb E\|\ell\|^2\le8\cdot 2^{10}`$ by an orthonormal basis of the eight-dimensional space. Thus, outside a set of probability at most $2^{-10}+2^{-11}$, one has $J\le 2^{20}$ and $`\|\ell\|\le 2^{12}`$. Put

```math
 \delta=2^{-22}.
```

On that event, for every $`\|B\|\le3`$, Taylor's inequality gives

```math
 A(\Phi_{\delta,B}U)-A(U)\ge
 -3\delta\,2^{12}-\tfrac92\delta^2\,2^{20}\ge-1/2.               \tag{15}
```

Consequently the new density at the image is at least half the old density at the source. The uniformity of this comparison will be used only for a finite list of maps.

### 5.2 Response of the matrix observable

Compute (8) in the fixed local tree frame, so its eigenvalues and norm are unchanged. Only the bottom side of each square encounters changed links. Exactly $3R$ of them have $w=1$. For each loop let $`d_{ij}`$ be the sum of $`\|U_e-I\|`$ over the entire rooted word, including both connector traversals, at $s=0$ in this frame. With $`\bar d=R^{-2}\sum d_{ij}`$, (6) gives

```math
 \mathbb E\bar d\le 26R\,2^8\sqrt{R/b}\le 26\cdot 2^{-22}.
```

The derivative in $s$ of a changed rooted word has $3R$ insertions. After removing the common coefficient $1/(3R\sqrt b)$ each insertion is a product of unitary factors around $\mathrm i B$. Its distance to $\mathrm i B$ is at most
$`\|B\|(d_{ij}+|s|\|B\|/\sqrt b)`$ by telescoping, since each extra exponential differs from the identity by at most $`|s|\|B\|/(3R\sqrt b)`$. The projection $\mathcal D$ sends $\mathrm i B$ to $B$. The normalization in (8) therefore gives

```math
 \|Z(\Phi_{\delta,B}U)-Z(U)-\delta B\|
 \le \delta\|B\|(\bar d+\delta\|B\|/\sqrt b).
```

Intersect the event of (15) with $\bar d\le1/64$. By Markov's inequality this common good event $G$ has probability at least $1/2$, and the last error is at most $\delta/16$ there for all $`\|B\|\le3`$.

### 5.3 A finite list of directions for both charges

For a unit lowest eigenvector $v$ of $Z$, set $`B_v=I-3vv^\dagger`$, of norm $\sqrt6$. If $Z$ has ordered eigenvalues $l\le m\le h$, the new ordered values for $`Z+\delta B_v`$ are $l-2\delta,m+\delta,h+\delta$. This statement includes ties. Its middle eigenvalue increases by $\delta$. The norm increases by at least $\delta$ as well. Indeed $`\langle Z,B_v\rangle=-3l\ge\|Z\|`$ since $l\le0$, $h\le-2l$ and $|m|\le -2l$. Squaring the desired comparison proves it.

Use a net obtained by dividing a vector by a largest component so that component becomes 1, rounding the real and imaginary parts of the other two to multiples of $1/32$ in $[-1,1]$, and renormalizing. At most $`M=3\cdot65^4<2^{26}`$ directions result. Before renormalization the vector error is at most $1/32$ and both lengths are at least 1. Thus the sine of the angle between the complex lines is at most $1/32$ by orthogonal projection. The Hilbert–Schmidt error in $`B_v`$ is at most $`3\sqrt2/32<1/4`$ by the rank-one projector formula. By Lipschitz continuity, on $G$ at least one direction on the list gives

```math
 F_\pm(\Phi_{\delta,B}U)-F_\pm(U)\ge\delta/2
```

for both signs. Partition $G$ measurably by taking the first direction that works, writing its parts as $`G_j`$. The maps themselves use fixed directions.

For any real exterior-measurable $g$ put $`D_g=\mathbb E|F_\pm-g|^2`$. It suffices to consider finite $`D_g`$. On each $`G_j`$ compare $`F_\pm`$ and its changed value with the same $g$. For the changed integral, conditional change of variables and (15) bound it by $`2D_g`$ per direction. This argument uses representatives of $g$ depending only on exterior coordinates. Summing yields

```math
 \delta^2/8\le (\delta/2)^2\mu(G)
 \le (2+4M)D_g.
```

Taking $`g=\mathbb E(F_\pm\mid\mathcal E)`$ proves (12), with room to spare. No absolute continuity estimate for a configuration-dependent rotation is used.

## 6. Removal of the full stationary space and proof of the theorem

Let $`P_0={\bf1}_{\{0\}}(H)`$ and let $`Q_0`$ denote orthogonal projection in the **Euclidean probability space** onto all time-invariant functions. For any gauge-invariant time-zero function $f$ used here, including differences of translates, the mean ergodic identity gives

```math
 \|P_0[f]\|^2
 =\lim_{N\to\infty}\frac1N\sum_{n=1}^N
      \mathbb E[\bar f\,\tau^n f]
 =\|Q_0 f\|_2^2.
```

Indeed take the Cesàro means of $T$ in the site space and of the unitary time shift in the probability space. Both limits follow by the spectral theorem, since the scalar averages converge boundedly to the indicator of 1. The two inner products agree termwise. Their equal-time norms agree too. For every finite $S$ the positive-time averages of the local function $f$, after dropping finitely many terms, depend only on the exterior of $S$. Therefore $`Q_0 f`$ is exterior-measurable up to null sets. In particular

```math
 \|(I-P_0)[f]\|^2=\|f-Q_0 f\|_2^2
 \ge\mathbb E\mathrm{Var}(f\mid\mathcal E).                \tag{16}
```

For $`f=F_\pm`$ the right side is at least $2^{-87}$. The same lower bound holds for the difference of any two widely separated spatial translates, by using the change set of the first translate. The second is then exterior-measurable. This step avoids identifying the two Hilbert spaces or assuming spatial mixing.

Now $R=\lfloor b^{1/3}/2^{20}\rfloor\ge2^{105}$, $a=2^{104}/R\le1/2$, and $a\le2^{125} b^{-1/3}$. For either trial, by (11),

```math
 \langle [F],(I-T)[F]\rangle\le 2^9/R,\qquad
 \|{\bf1}_{(a,\infty)}(H)[F]\|^2\le\frac{2^9}{R(1-e^{-a})}
 \le 2^{-94},                                                   \tag{17}
```

using $1-e^{-a}\ge a/2$. Consequently the squared norm in $(0,a]$ is at least $`2^{-87}-2^{-94}>2^{-88}`$. The spectral formula for the lag- $n$ pairing, subtracting its limiting stationary atom, now proves (2).

For each sign take infinitely many spatial translates with mutually separated supports and change sets. Their projections to $(0,a]$ are bounded in norm at fixed $b$. The distances between any two projections are at least $`\sqrt{2^{-87}}-2\sqrt{2^{-94}}>0`$ by (16) and (17). A bounded set in finite dimension cannot have this property. All the projections have the required charge, proving (1).

### 6.1 Distribution in spatial momentum

There is a stronger form of the separation argument. Fix a sign, and for $z\in\mathbb Z^3$ let $`F_z,S_z,\mathcal E_z`$ be the translates of the trial, its change set and the exterior sigma field by $16R z$. Write $`D_z=F_z-\mathbb E(F_z\mid\mathcal E_z)`$. These residuals have common squared norm $d\ge2^{-87}$. The DLR formula gives a version of the conditional expectation depending only on the remaining trial links and the exterior links of plaquettes touching $`S_z`$. All lie in the translated box of section 5.1. Hence for $z'\ne z$ both $`F_{z'}`$ and $`D_{z'}`$ are $`\mathcal E_z`$-measurable. It follows that the residuals are pairwise orthogonal. Moreover

```math
 \langle D_z,F_{z'}-Q_0F_{z'}\rangle_{L^2(\mu)}
       =d\,{\bf1}_{z=z'}
```

because each $`Q_0F_{z'}`$ is exterior-measurable for every one of the change sets. Apply Bessel's inequality using $`D_z/\sqrt d`$ and the norm identity in (16). For any finitely supported complex coefficients,

```math
 \left\|\sum_z c_z(I-P_0)[F_z]\right\|^2
 \ge d\sum_z|c_z|^2.                                             \tag{18}
```

Spatial translations are unitary on the site space by invariance of the form. They commute with $T$ and $C$. Denote by $\rho$ the joint spectral measure of the three commuting grid translations on $`(I-P_0)[F]`$, with total mass the squared norm of that vector. By the spectral theorem (18) says that integrating $`|\sum_z c_z e^{\mathrm i z\cdot k}|^2`$ against $\rho$ gives at least $d$ times its integral against Haar probability $m$ on the three-torus. Approximate square roots of nonnegative continuous tests uniformly by trigonometric polynomials. Thus $`\rho\ge d\,m`$ as measures.

The energy projections onto $(0,a]$ and $(a,\infty)$ split $\rho$ additively into two positive measures. The latter has total mass at most $2^{-94}$ by (17). If the former has absolutely continuous density less than $2^{-88}$ on a set of $m$-measure $u$, the latter must supply at least $(2^{-87}-2^{-88})u$ there, ignoring an $m$-null set supporting the singular parts. Hence $u\le1/64$. The union bound gives the simultaneous claim for the two signs. This argument gives no lower bound separately for each microscopic momentum that restricts to the same grid momentum.

## 7. Interpretation and checks on scope

* A consequence for **any** estimate of the stationary-subtracted correlations on a dense set with a common exponential rate is that the rate cannot exceed $2^{125} b^{-1/3}$ for the stated $b$. Indeed a nonzero projection below that proposed rate would be detected on the dense set by a spectral lower bound. A single fixed plaquette is not asserted to detect this band. The trials depend on $b$.
* The proof is compatible with spectra extending to zero at each fixed $b$, and with a strictly positive but much smaller gap. It rules out a fixed positive lower bound uniform as $b\to\infty$. In the language of [challenge #4208](https://github.com/OpenRSI-Foundation/physics-commons/issues/4208), this is an upper bound in lattice units only. In relation to [challenge #4220](https://github.com/OpenRSI-Foundation/physics-commons/issues/4220), the SU(3) charge tests use three Hermitian eigenvalues and a continuous traceless deformation. Nothing here would imply a positive gap for a compact Abelian gauge theory.
* The conditional estimate concerns the **direct** periodic limit. Neither projection away from all stationary vectors nor an average over phases by itself proves the bound for each ergodic component. Showing that there exists a pure periodic limit, with just one stationary line and a common positive decay rate on the entire complement at fixed sufficiently large $b$, remains open here.
* The exponent results from balancing the cost $O(1/R)$ of disjoint lanes with the frame error $O((R^3/b)^{1/2})$. The proof does not try to optimize constants. Its enormous explicit threshold is a sufficient condition for the estimates, with no physical significance.

## 8. Sources and relationship to earlier work

The proof above is self-contained apart from standard integration, linear algebra, compactness and spectral facts. Links to project records identify the version of a problem or argument being compared. Scholarly sources are linked to the publisher or arXiv.

* Y. Chen, Y. Ma, S. Liang, B. Liu, Y. Feng and Physics Commons Contributors, [Physics Commons, Zenodo catalogue](https://doi.org/10.5281/zenodo.25305117) (2026). See [Physics Commons, PC-141](https://openrsi.foundation/openrsi-physics/#commons/p/PC-141), [roadmap data](https://openrsi.foundation/openrsi-physics/data/yangmills.json), 2026-12-19 version, especially YM-A1, A3, A5, A7 and C5. For the continuum target see [Jaffe and Witten, *Quantum Yang–Mills Theory*](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf). For lattice conventions and context see [Chatterjee, *Yang–Mills for probabilists*](https://arxiv.org/pdf/1803.01950).
* [Lüscher, CMP 54 (1977)](https://link.springer.com/article/10.1007/BF01614090) and [Osterwalder and Seiler, Annals of Physics 110 (1978)](https://www.sciencedirect.com/science/article/abs/pii/0003491678900398) are the classical transfer and reflection positivity references. [Fredenhagen, CMP 101 (1985)](https://link.springer.com/article/10.1007/BF01210746) specifically excludes zero transfer eigenvalues. These historical attributions use publisher abstracts. Section 2 gives the argument needed here.
* [Faria da Veiga and O’Carroll, arXiv:2509.03513v2](https://arxiv.org/pdf/2509.03513v2), especially the charge decomposition around (26)–(30), motivates treating both signs. [Shen, Zhu and Zhu, arXiv:2204.12737](https://arxiv.org/pdf/2204.12737) treats strong coupling. [Gauvin, arXiv:2503.15539v3](https://arxiv.org/abs/2503.15539v3) describes regulated Hamiltonian criteria. No dynamical or Hamiltonian limit from those works is assumed.
* [Accepted #693](https://github.com/OpenRSI-Foundation/physics-commons/issues/693) treats a conditional stress-tensor criterion and an SU(2) estimate. [Accepted #1760](https://github.com/OpenRSI-Foundation/physics-commons/issues/1760) treats strong-coupling free-box bounds, see its [transfer section](https://github.com/bochencs/pc0141-ym4d-spectator-link-gap/blob/ceec9ffaa50292dff130e81c7c1a2108f2b07d85/PROOF.md). Neither result is used as an input.
* Related YM-C7 submissions [#4243](https://github.com/OpenRSI-Foundation/physics-commons/issues/4243) and [#4258](https://github.com/OpenRSI-Foundation/physics-commons/issues/4258) concern center-neutral perimeter bounds. In particular (4) builds on the polynomial estimate in [#4258, pinned Supplement E](https://github.com/bochencs/pc141-ym-c7-so3-perimeter-bound-slice-exponents/blob/2b1bc91438e31e8df2881c4996d8448f3a98eb3e/PROOF.md). The additional steps here include a periodic cut argument, staggered mesoscopic squares, a four-dimensional deformation detected by two invariant scalars, and a rank conclusion in the positive-energy subspace. The later issue [#4594](https://github.com/OpenRSI-Foundation/physics-commons/issues/4594) concerns an SU(2) plaquette in YM-C6, which was excluded from this project. No priority claim is made.

