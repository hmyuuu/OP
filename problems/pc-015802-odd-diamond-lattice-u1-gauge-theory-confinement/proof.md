# Bounds on static string tension in the odd diamond-lattice rotor

**PC-15802 / PC-015802 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and conventions

Use primitive periodic cells $x\in(\mathbb Z/L)^3$, $L\ge 6$. Orient links of type $i$ from $A_x$ to $D_{x+e_i}$, where $e_0=0$ and the other three are the coordinate vectors. Write $C$ for signed plaquette circulation. Use one unoriented hexagon per cell for each three-element type set, with walk $i,-j,k,-i,j,-k$ for $i<j<k$. Write $N=4L^3$ for both the link and plaquette count. Our divergence counts outward flow positively.

Let $E_L(q)$ be the bottom in the **whole** divergence sector $q$, minimizing over windings, for

$$
 H=U\sum B_e^2-K\sum_p\cos (CA)_p,\quad B_e\in\mathbb Z+1/2,\qquad U,K>0.
$$

We count each unoriented link once, with $B=-i\partial_A$ on angle wavefunctions antiperiodic under a $2\pi$ link shift. The cosine raises or lowers flux around a hexagon by one with matrix element $1/2$.

We study $V_L(x,y)=E_L(\delta_x-\delta_y)-E_L(0)$, in graph-distance units $d=d(x,y)$. Both Hamiltonians have compact resolvent by the quadratically growing diagonal and bounded hopping on a finite graph. Ground states can be taken nonnegative in the flux basis by taking absolute values. We may mix ground states by mixing their density matrices. We symmetrize the neutral mixture over translations, reversals of all fluxes, and permutations of the four types. Such permutations act by unimodular cell maps sending $e_i$ to $e_{\pi i}-e_{\pi0}$ and translating the $D$ sublattice by $e_{\pi0}$. Inversion with sublattice exchange is also available.

Fix $U,K$ and take **any one** sequence of cubic tori tending to infinity along which the potentials at each fixed pair converge, allowing extended limits. Such subsequences exist by diagonal extraction. Write $V$ for this array and

$$
 \sigma^+=\limsup_{d(x,y)\to\infty} \frac{[V(x,y)]_+}{d(x,y)},\qquad u=U/K .
$$

This defines an upper slope without presuming existence of a bulk potential or a string tension.

**Theorem.** In this convention every such array satisfies

$$
 \boxed{\displaystyle
 \sigma^+\le\min\left\{
 (1-5m_{\ast}(u)^2/8)U,\quad
 U\inf_{M\ge1}\big(6/T_M+1296u H_M\big),\quad 2^{12297}K\right\}} \tag{1}
$$

where $M$ is integral, $T_M=M(M+1)/2$, $H_M=\sum_{r=1}^M 1/r$, and

$$
 m_{\ast}(u)=\max\left\{\frac1{24},\quad
 \sup_{0<c<1/(3u)}(1-3cu)\frac{c}{1+c^2/2}\right\}.
$$

In particular the upper bounds at the two ends are $O((U^2/K)(1+|\log u|))$ as $u\downarrow0$, and $O(K)$ as $u\uparrow\infty$. At $u=1$ taking $c=1/6$ gives $m_{\ast}\ge6/73$ and $\sigma^+/U\le1-45/10658$. At $u=1/10$ taking $c=4/5$ gives $m_{\ast}\ge76/165$. Equation (5) gives a version using the neutral plaquette expectation in a finite box. A separate simultaneous-size estimate holds **without taking subsequences**,

$$
 |V_L(x,y)|\le 2^{1560} K L\qquad(U\ge 2^{1537}K). \tag{2}
$$

The constants in the strong-coupling bounds are very large. Their content is the scaling, including the absence of any positive fraction of the bare $U$ scale in the large-$u$ tension. Section 8 also gives a finite-size neutral spectral constraint valid for every coupling.

The tension estimates are upper bounds. They do not establish the sign of $V$, exclude an intermediate string tension, or identify a photon. In particular, taking $U\to\infty$ in a fixed box could not by itself prove the third bound in (1).

## 2. Geometry, trial states and the bare string improvement

Each edge lies in six hexagons and two incident distinct edges share two hexagons. There is no four-cycle, since nonzero ordered differences $e_i-e_j$ identify their ordered pair. Contracting the type-0 matching turns $0ij$ faces into unit squares. Consequently a cochain closed on all hexagons on the infinite graph is a gradient. Indeed first gauge its type-0 values to zero, then integrate on the cubic grid, commuting steps by squares. On a torus the only further obstructions are the three periods. This works over real numbers and modulo two. Equivalently the integral cycles of zero period are generated over the integers by the hexagons, by the same path commutations and cancellations after contraction.

We use $\|C\|^2\le16$. To see this, on a Fourier mode with phases $z_i$ ($z_0=1$), the row for $ijk$ is, up to the factor $z_j^{-1}$,

$$
 (z_j-z_k)b_i+(z_k-z_i)b_j+(z_i-z_j)b_k.
$$

Thus the four rows give exterior multiplication by the two vectors $\mathbf1,z$ up to phases and signs. Its squared norm is bounded by their Gram determinant $16-|\sum z_i|^2$.

Let $m=\langle\cos(CA)_p\rangle$ in the symmetric neutral state. A greedy edge-disjoint packing has at least $N/31$ hexagons since one excludes at most $1+6\cdot5$. On each chosen face take the equal-amplitude superposition of the two directed half-flux loops. Orient the remaining even-degree graph by Euler circuits with flux magnitude $1/2$. This neutral trial has energy at most $UN/4-KN/62$ since all other hopping expectations are nonnegative. In particular

$$
 m\ge1/62,\qquad \mathbb E[(2B_e)^2-1]\le4/u . \tag{3}
$$

We need two improvements to the bound on $m$.

* Use just the $012$ faces with $0\le x_1,x_2\le L-2$ and select the most frequent color $x_1-x_2\bmod 3$. Two faces sharing an edge have anchor difference among $\pm e_1,\pm e_2,\pm(e_1-e_2)$ modulo $L$, as seen from the walk. The restricted range prevents wrapping in these differences. Each color is therefore edge-disjoint. The preceding trial gives $m\ge(1-1/L)^2/24$.
* For $c>0$ take the neutral angle trial proportional to $e^{ib\cdot A}e^{cS}$ with $b=(1,1,-1,-1)/2$ per cell and $S=\sum_p\cos(CA)_p$. Its energy is $UN/4-(K-3cU)\langle S\rangle_c$ since $\Delta S=-6S$ and integration against $e^{2cS}$ gives $c^2\langle|\nabla S|^2\rangle_c=3c\langle S\rangle_c$. The subscript denotes the normalized trial expectation.

Here is a direct lower bound on each trial cosine. Expand
$e^{2c\cos t}=\sum_{k\in\mathbb Z}b_{|k|}(c)e^{ikt}$ with
$b_k(c)=\sum_{j\ge0}c^{2j+k}/(j!(j+k)!)$.
Holding the other plaquette weights fixed, the normalization as a function of this face's parameter is a nonnegative combination of the $b_k$. This follows by expanding all factors and integrating the link characters, which keeps precisely terms of net zero frequency. All series and first derivatives converge absolutely on compact parameter ranges. The expectation of this cosine is half the logarithmic derivative. For $k>0$, termwise differentiation gives

$$
 (c(b_k'b_0-b_0'b_k))'=k^2 b_k b_0/c
$$

by $c^2 b_k''+cb_k'=(4c^2+k^2)b_k$. The expression inside the outer derivative vanishes at zero, so $b_k'/b_k\ge b_0'/b_0$. Thus the expectation is at least $b_1/b_0\ge c/(1+c^2/2)$, using $b_0'=2b_1$, $b_0=b_1/c+b_2$ and $b_2\le cb_1/2$ term by term. Comparing trial energy with $UN/4-KNm$ as a lower bound on the ground energy proves $\liminf_L m\ge m_{\ast}(u)$.

For an integral path current $h$ with divergence $\delta_x-\delta_y$, multiply by the periodic phase

$$
 \exp i\left(h\cdot A-\sum_p\alpha_p\sin(CA)_p\right).
$$

The transformed momenta gain $h-C^t(\alpha\cos(CA))$, with componentwise multiplication. The symmetrized cross term with $B$ vanishes by reversal $A\mapsto-A$, which preserves the antiperiodic link boundary conditions. This gives

$$
 V_L/U\ \le\ \mathbb E\|h-C^t(\alpha\cos(CA))\|^2
 \ \le\ \|h\|^2-2m\alpha\cdot Ch+16\|\alpha\|^2 .\tag{4}
$$

For a shortest path, all its edges lying on a given face agree in sense around that face. In fact the span of these edges is at most three steps by the face diameter. If there is an intervening step, its endpoints are joined by a face edge since they are adjacent on the graph and the hexagon has no chord. Thus $\|Ch\|^2\ge6d+4(d-1)$ by counting singles and consecutive pairs. With $\alpha=mCh/16$ we get

$$
 V_L\le U\{d-m^2(10d-4)/16\}. \tag{5}
$$

Taking the limit in volume and then in distance proves the first bound. Choosing $\alpha=0$ also gives the bare $Ud$ estimate.

## 3. A compact oscillator bound and spreading the string

Write $v=\mathbb E(1-\cos(CA)_p)^2$ and $a=\operatorname{tr}\sqrt{C^tC}/(\sqrt2 N)\le\sqrt3$ by Cauchy–Schwarz. We claim

$$
 m a\sqrt u+v/2\ \le\ \frac{E_L(0)+KN}{KN}
 \ \le\ a\sqrt u+17u/4 . \tag{6}
$$

For the lower bound use the polar factor $Q$ of $C$, zero on its kernel. In the squared norm of
$\sqrt U B-i\sqrt{K/2}\,Q^t\sin(CA)$ the commutator contributes $-\sqrt{UK/2}\,m\operatorname{tr}\sqrt{C^tC}$. Use $\|Q^t\|\le1$ and $2(1-\cos t)=\sin^2 t+(1-\cos t)^2$. These form calculations follow first on trigonometric polynomials with the prescribed twists and then by form density.

For the upper bound choose the constant neutral reference flux $b=(1,1,-1,-1)/2$ per cell, with $Cb=0$. Work on $W=(\ker C)^\perp$ in real link space. The allowed period lattice there is
$\Lambda=\{x\in W:Cx\in2\pi\mathbb Z^N\}$, a full lattice by rationality. A function on $W/\Lambda$ pulls back by orthogonal projection of $A$ and multiplication by $e^{ib\cdot A}$ to an allowed neutral wavefunction. Indeed projections of $2\pi$ link periods lie in $\Lambda$, gradients vanish under projection and normalized Haar measure pushes forward to normalized Haar measure. The kinetic form per normalized function is $U\|b\|^2$ plus the ordinary gradient form times $U$ on $W$.

On $W$ let $G$ be the positive Gaussian ground function of $-U\Delta+(K/2)\|Cx\|^2$, with energy $KN a\sqrt u$ by diagonalizing. Multiply by

$$
 F(x)=\prod_p f((Cx)_p),\qquad f(t)=\cos(t/2)\mathbf1_{|t|\le\pi}.
$$

Periodize $GF$ over $\Lambda$. Translates have disjoint interiors of support because nonzero lattice displacements change some curl by at least $2\pi$. The zero trace on the boundary makes this an admissible Sobolev trial. On the original support $1-\cos t\le t^2/2$. Integration by parts in the Gaussian eigen-equation leaves an excess at most

$$
 U\,\frac{\int G^2\|\nabla F\|^2}{\int G^2 F^2}
 \le 4U\sum_p\mathbb E_{G^2 F^2}\tan^2((Cx)_p/2)\le 4UN.
$$

For the last step omit just the $p$ factor of $F^2$. The marginal in $(Cx)_p$ is even and log-concave by the marginal theorem for log-concave densities (see section 9). It decreases on the positive half-axis. On $[-\pi,\pi]$ its integral against $\cos^2(t/2)$ therefore dominates that against $\sin^2(t/2)$ by pairing $t$ and $\pi-t$ on $[0,\pi]$. Adding $U\|b\|^2=UN/4$ proves (6). Since $1-m\le\sqrt v$, solving the quadratic yields

$$
 v\le(\sqrt3+\sqrt{3+17/2})^2u<27u .\tag{7}
$$

Here is an explicit spreading construction. A run of $n$ cell steps along $e_1$ uses $1,-0$ repeatedly, where $-0$ denotes traversing type 0 backwards. Copy the run at offsets $a'e_2+b'e_3$, $a',b'\ge0$, $a'+b'<M$. Send one unit of probability from the origin to the uniform distribution on these $T_M$ points. At level $r=a'+b'$ the entering mass is uniform. Retain $1/T_M$ at each site and split its remainder in proportions $(a'+1):(b'+1)$ toward the two children. Each child at level $r+1$ receives equal mass by adding its parents' contributions. The sum of squared flows over the transverse edges is at most $H_M$ since each site forwards at most $1/(r+1)$.

For each transverse step of this flow take the strip of $n$ faces $01j$ between neighboring copies, weighted by the step flow, with boundary the earlier run minus the later run plus end connectors. This is the cubic square boundary lifted by the type-0 matching. Cancellation at interior cells is exact, as a divergence-free difference supported only on a matching vanishes. For the resulting $\alpha$ we have

$$
 \|\alpha\|^2\le nH_M,\qquad \|h-C^t\alpha\|^2\le 4n/T_M+12H_M.\tag{8}
$$

Indeed the average of the disjoint copies has squared norm $2n/T_M$. At either end the connectors have squared norm at most $3H_M$ from the two transverse types and the sum of at most two incoming flows on type 0. The two ends are disjoint for $n\ge1$. Use the squared triangle bound for the average and the ends. Take boxes sufficiently large for each fixed run and $M$.

For clarity, the first inequality of (4) and $\|C\|^2\le16$ give

$$
 V_L/U\le 2\|h-C^t\alpha\|^2+32 v\|\alpha\|^2
$$

by separating $C^t(\alpha(1-\cos(CA)))$ and using the squared triangle bound. The same upper estimate bounds the actual expected squared phase gradient of the trial. Thus a run costs at most $U(8n/T_M+24H_M+32vnH_M)$. Permuting types realizes any cell step $e_i-e_j$. A general cell displacement has unique zero-sum four-coordinate representation $D$ with displacement $\sum D_i e_i$. Its $A$-to-$A$ distance is $\|D\|_1$ since each two-step transfers one unit and an optimal matching of positive and negative entries can exhaust at least one entry at a time. At most three runs suffice, of total cell length $d/2$. Their phase gradients add, so their total squared norm is at most three times the sum of the three bounds. Endpoints on the other sublattice need at most two extra links of bounded norm and change the asymptotic slope by zero by the triangle inequality in mean square. Thus the slope divided by $U$ is at most $12/T_M+48vH_M$ by these estimates. One can halve the first coefficient by using the mean-square triangle inequality between the averaged copies and the end connectors **before** taking the large-distance limit. In detail, with $\|h-C^t\alpha\|\le\sqrt{2n/T_M}+\sqrt{6H_M}$ the run bound becomes
$U(4n/T_M+O_M(\sqrt n+1)+32vnH_M)$.
This gives the second term in (1) by (7). Choose $M=\lceil u^{-1/2}\rceil$ at weak coupling.

## 4. An imaginary-time comparison with path choice after sampling

The rest of the static proof uses positivity in the flux basis. It treats all flux values. Write $s=K\tau$ and $\lambda=U\tau$. In a reference sector with energy $E$ use a nonnegative normalized ground vector $\psi$. Expand
$e^{\tau E}\langle\psi,e^{-\tau H}\psi\rangle=1$
in ordered plaquette jumps and the diagonal propagation between jumps. This defines a probability on histories. The expansion converges by boundedness of the hopping, and all arguments apply after mixing the vectors. The one-time marginal at each time is $\psi^2$ by the eigen-equation. Mark an edge if a jumping face touches it. Use the time-averaged doubled flux

$$
 w_e=\tau^{-1}\int_0^\tau 2B_e(t)\,dt .
$$

Its divergence is twice the reference charge. For an unmarked edge $|w_e|\ge1$. This last property is specific to the half shift.

**Sparse marks.** For any $k$ distinct specified faces the chance that all jump is at most $s^k$. Bound the indicator by the product of jump counts. Inserting the $k$ distinguished jumps in all time orders gives integrals with $K\cos(CA)_p$ inserted between contractions $e^{-t(H-E)}$. Their norms are at most $K$ and the total time volume is $\tau^k$. Consequently for $r$ specified edges and $s\le1$,

$$
 \Pr(\text{all marked})\le 6^r s^{r/6}. \tag{9}
$$

Choose one incident witness per edge, and note that one face covers at most six edges. This estimate needs no independence.

**Energy comparison.** On a simple directed walk $P$ from $x$ to $y$ let $w(P)$ denote the sum in the sense of traversal. Subtract one unit of path current at **all** times, including both endpoint vectors. This changes the reference charge by $-\delta_x+\delta_y$, with energy change $\Delta$ between the sector minima, and preserves each jump. The diagonal weight ratio gives

$$
 \mathbb E\,e^{-\lambda(|P|-w(P))}\le e^{-\tau\Delta}. \tag{10}
$$

Indeed the change of the squared-flux sum is $|P|-2\sum_{e\in P}B_e$ with the same directed convention. The left side equals $e^{\tau E}\langle\psi',e^{-\tau H'}\psi'\rangle$, where $\psi'$ is the translated unit vector and $H'$ is the restriction to the new sector. Its semigroup has norm $e^{-\tau(E+\Delta)}$. In a neutral reference $\Delta=V_L(x,y)$ by reversal. In a reference with $+\delta_x-\delta_y$ it is $-V_L(x,y)$.

There are at most $4^j$ walks of length $j$ from $x$. Summing (10) with weights $e^{-2|P|}$ and using $\sum_{j\ge1}(4/e^2)^j<2$ yields

$$
 \Pr\{\exists P:\ 2|P|+\lambda(|P|-w(P))\le b\}\le 2 e^{b-\tau\Delta}. \tag{11}
$$

In particular assign directed edge length
$c(e)=1+\lambda(1-w_e)_+$ with sign chosen along traversal, and denote the resulting shortest distance by $D_w$. The event $D_w(x,y)<r$ implies the event in (11) with $b=2r$. Positive lengths allow loop erasure. Equation (11) pays for the freedom to pick a different path on every history.

## 5. A stationary estimate for directed distances

Use $s=2^{-12288}$ and a neutral reference. For **fixed** $U,K$ and any subsequence defining $V$, take a further joint local distribution limit of the symmetric laws of $w$, marks and the initial fluxes. We will also keep a local event defined in section 6. This is possible by (3), Jensen and diagonal tightness on countably many coordinates. The resulting law is stationary (cell translation invariant). Divergence zero, the unmarked-edge condition and (9) pass to the limit, as do the upper second moment bounds. Unmarked edges retain their initial values of doubled flux. For fixed endpoints, the event $D_w<r$ is open and depends only on finitely many coordinates since each step costs at least one. The open-set limit inequality and (11) give

$$
 \Pr(D_w(x,y)<r)\le 2\exp(2r-\tau V(x,y)).\tag{12}
$$

There are no infinite-volume charged states assumed here.

Let $\mathcal I$ be the invariant sigma field and put $m_i^w=\mathbb E(w_i\mid\mathcal I)$ for the four types at cell zero. Use $a_0=1-1/52$. For any fixed nonzero integral zero-sum cell vector $D$, write $z=\sum D_i e_i$. We prove that if an invariant event $J$ of positive probability and a number $t>0$ satisfy

$$
 \left|m_i^w-tD_i/\|D\|_1\right|\le a_0\quad(0\le i\le3)\text{ on }J,\qquad
 \sum_i\mathbb E(|w_i|\mid\mathcal I)\le5\text{ on }J ,
 \tag{13}
$$

then

$$
 \lim_{n\to\infty}\frac{\mathbb E_J D_w(A_0,A_{nz})}{n}\le 9\|D\|_1/t . \tag{14}
$$

Here $\mathbb E_J$ conditions on $J$. No ergodicity or mixing is required.

### 5.1. A stationary gradient attaining the mean distance rate

Work in the conditional law. The mean distances along $z$ are subadditive and finite since the costs in either direction are in $L^2$. Thus the limit on the left exists. Let $f_w(v)=D_w(A_0,v)$.
For $h$ ranging over a cube of radius $\lfloor\sqrt n\rfloor$ about zero, $0\le k<n$, take the gradients of

$$
 v\longmapsto f_{T_{-b}w}(v+b),\qquad b=h+kz,
$$

where $(T_b w)(x)=w(x+b)$. Average these gradients over $h,k$ to give $g^{(n)}$. Each edge increment, from tail to head, belongs to $[-c(-e),c(e)]$ in the original environment and the gradients are curl-free. Extract a weak $L^2$ subsequence on every edge. The limit $g$ retains these closed convex conditions and is stationary as a function of the environment. Indeed evaluating at $v+l$ in the original law versus $v$ at $T_l w$ reindexes $b$ by $l$, changing only a vanishing fraction of the cube average with uniformly bounded edge $L^2$ norms.

The expectation of the integral of $g^{(n)}$ along a fixed path from $A_0$ to $A_z$ telescopes in $k$ by stationarity of the law. It is the $h$ average of

$$
 \left(\mathbb E_J f_w(A_{h+nz})-\mathbb E_J f_w(A_h)\right)/n .
$$

The triangle inequalities in both directions and the moment bound make the error from dropping $h$ at most $O_J((1+\|h\|_1)/n)$. Passing to the weak limit, the left side of (14) is therefore $\sum_i D_i\mathbb E_J g_i$, with $g_i$ the four edge increments at cell zero.

### 5.2. Pairing closed increments with a solenoidal field

Two facts will be needed. First,

$$
 \sum_i\mathbb E_J(w_i g_i)=\sum_i\mathbb E_J(m_i^w g_i). \tag{15}
$$

For clarity, use the commuting unitary shifts $S_i$ by $e_i$ on $L^2(J)$, $S_0=1$. The $A$ and $D$ divergence equations are $\sum w_i=\sum S_i^{-1}w_i=0$. Write $g_i=S_i g_0+h_i$. Then $h_0=0$ and $(S_i-1)h_j=(S_j-1)h_i$ by the squares after contraction. The $S_i g_0$ part pairs to zero. For the others average the translates of $h$ over cubes. Each translated $h$ differs from $h$ by a vector $((S_i-1)F)_i$ by the displayed closure relation, first for one translation then by telescoping. These differences pair to zero by the divergence equations. Cube averages converge in $L^2$ to the invariant projection, since they kill the ranges of $S_j-1$ in the limit and the orthogonal complement of their closed span consists of invariant functions. This proves (15) by conditional expectation, also for conditional laws since $J$ is invariant.

Second, for every constant vector $l_i$ with $\sum l_i=0$ and $\max_i |l_i|\le a_0$,

$$
 \sum_i\mathbb E_J((w_i+l_i)g_i)\le\sum_i\mathbb E_J |w_i|+4 .\tag{16}
$$

Here are details of the cut argument proving (16). Call two links adjacent if they share a plaquette. The degree is at most 30. A connected set of $l$ links containing a given link has at most $30^{2(l-1)}$ choices by a depth-first walk on a spanning tree. With $\epsilon=1/104$, (9) bounds the probability that some such set has more than $\epsilon l$ marks by

$$
 30^{2(l-1)}2^l(6s^{1/6})^{\epsilon l}\le 2^{-8l}.\tag{17}
$$

The same bound divided by $\Pr(J)$ suffices conditionally.

For a realization integrate $g$ to a real vertex potential on the infinite graph. In a cube of $R^3$ cells take the four links based at each cell. At each level $b$ decompose the links crossing the level into components under plaquette adjacency inside this collection, signing them by the increase of the above-level indicator. Integration over $b$ recovers $g$ by the layer-cake identity. A component whose every incident plaquette is contained in the collection is itself a closed signed cochain when extended by zero. Indeed all crossing edges on a given face are in the same component. It is the gradient of a finitely supported function after subtracting the exterior constant, since the infinite graph has only one end (contract the local matching and use the cubic grid outside a larger box). Its pairing with $w$ vanishes by divergence zero. Its four type sums are equal, each being the sum of the potential on $D$ minus that on $A$. Hence the zero-sum condition on $l_i$ cancels its pairing with these coefficients as well.

On a remaining component of size $l$ with at most $\epsilon l$ marks, let $\eta_e=\pm1$ be the crossing signs and $P$ the subset with $w_e\eta_e\ge1$. Outside $P$ each unmarked edge contributes at most $-1$ to the signed flow, and each marked edge outside $P$ contributes at most $1$. Hence

$$
 \sum_{\rm component} (w_e+l_{i(e)})\eta_e
 \le \sum_{e\in P}(|w_e|+1)
       -(1-a_0-2\epsilon)l\le\sum_{e\in P}(|w_e|+1).
$$

After level integration any given edge in $P$ is used over length at most one by the directed increment bound. The resulting cost per cell is at most the right side of (16).

To control the other boundary components fix an integer cutoff $b_0$. Those of size below $b_0$ lie in a layer of thickness $O(b_0+1)$ near the cube boundary because plaquette steps are bounded. Their integrated absolute contribution divided by volume vanishes in expectation as $R\to\infty$, by the integrability of $(|w_e|+1)|g_e|$. Every edge in a larger exceptional component belongs to some connected set of size at least $b_0$ violating the mark fraction. By (17) its exceptional indicator tends to zero almost surely as $b_0\to\infty$. The same integrable majorant and stationarity bound the expected error per cell, with no independence from $g$ needed. Taking the two limits proves (16).

The estimate holds for invariant random $l_i$ satisfying the same constraints. Indeed the proof just given works under conditioning on each positive-probability invariant subevent of $J$, with its own probability in the tail estimate. Partition into finitely many such subevents to treat simple coefficients and then approximate in the compact zero-sum polytope. Applying (16) with $l_i=tD_i/\|D\|_1-m_i^w$ is valid by (13) and the $A$ divergence equation. By (15) the left side becomes $t\sum D_i\mathbb E_J g_i/\|D\|_1$. This proves (14).

## 6. Finding the event for each prescribed direction

Assume $u\ge 2^{26}$. At the initial time, for any chosen face $p$ the probability of any flux magnitude above $1/2$ on it is at most $3/u$ by (3) and the jump of eight in the squared doubled flux. Let $\Pi$ be the projection onto minimal magnitudes there. By Cauchy–Schwarz,

$$
 m\le \langle \Pi\cos(CA)_p\Pi\rangle+2\sqrt{3/u}
 \le \tfrac12\Pr(\text{directed half-flux loop on }p)+2\sqrt{3/u}.
$$

For the first step, expand the difference from the compression as $(1-\Pi)\cos(CA)_p+\Pi\cos(CA)_p(1-\Pi)$ and use the operator norm bound one. For the second step, the compressed cosine on the two directed loops is the exchange matrix times $1/2$ and vanishes elsewhere. Let $F$ be the event of such an initial loop with none of its edges marked. This event only uses discrete local coordinates, so its probability converges. In the limiting law, the improved packing and the union bound give $\Pr(F)\ge1/12-4\sqrt{3/u}-36s>1/13$.

Write $f=\Pr(F\mid\mathcal I)$ and
$X=\sum_i\mathbb E((|w_i|-1)_+\mid\mathcal I)$.
The time average and (3) give $\mathbb E X\le16/u$. Consequently

$$
 J_0=\{f\ge1/16,\ X\le1/2048\}
$$

has positive probability. Indeed $\Pr(f\ge1/16)\ge1/13-1/16$ whereas $\Pr(X>1/2048)\le 2^{-11}$. On $J_0$ each of the three types appearing in the face has

$$
 |m_i^w|\le 1-1/16+1/2048.
$$

Clip the flow to $[-1,1]$ and average the two edges of that type. Their conditional means agree by stationarity and their clipped sum vanishes on $F$. The omitted type has $|m_i^w|\le1+1/2048$.

Choose the face to omit an index at which $|D_i|/\|D\|_1$ is largest, hence at least $1/4$. Restrict $J_0$ to the event $J$ that the omitted mean has sign agreeing with $D_i$ (zero allowed). This preserves positive probability by reversal symmetry of the law and $J_0$. Use $t=1/12$. On the omitted type the shift in the matching direction is at least $1/48$ and at most $1/24$. On the other three it is at most $1/24$ in magnitude because a zero-sum vector has no entry exceeding half its one-norm in magnitude. Thus (13) holds, including the bound on the conditional sum of absolute flows.

For each $n$, (12) with $r$ just above $2\mathbb E_J D_w$ and Markov's inequality give

$$
 \tau V(A_0,A_{nz})\le 4\mathbb E_J D_w(A_0,A_{nz})+\log(4/\Pr(J)).
$$

Divide by $n\|D\|_1$ and use (14). This also bounds the limsup over arbitrary directions. To see this explicitly, take a sequence of displacements of diverging norm, pass to a convergent normalized direction, and approximate it within $\delta$ in one-norm by a normalized integral zero-sum $D$. Replace each displacement by the nearest multiple along that ray, with error at most $2\delta d+O_D(1)$ in graph distance for large $d$. Use the same $J$ for the whole sequence with this approximation. The extra conditional mean distance is at most $(1+6\lambda)(2\delta d+O_D(1))$ by (13) and stationarity along a deterministic connector. One extra link at each end handles sublattice differences. Send $\delta$ to zero for fixed $\lambda$. We obtain

$$
 \sigma^+\le (36/t)K/s\le 2^{12297}K .
$$

For $u<2^{26}$ the bare estimate suffices. This proves (1). The favorable event was chosen separately for each direction. Assuming zero mean in each invariant component, based only on reversal symmetry of the mixture, would bypass an essential step.

## 7. A two-sided estimate at simultaneous size and separation

This argument uses (11) with a different window $s=2^{-1536}$ and $\lambda\ge2$. In the reference sector take either divergence zero or unit source at $x$ and sink at $y$. With probability at least $1/2$, **every** edge cut separating $x,y$ with both shores connected has at most a quarter of its links marked.

Here is a counting proof. For a shore of size $v\le L^3$ its boundary has size at least $v^{2/3}/64$. Indeed take the more numerous sublattice, of size $h\ge v/2$. When $h>(7/8)L^3$ the type-0 matching gives at least $2h-v$ crossing links. Otherwise some coordinate projection has size at least $h^{2/3}$ by the three-dimensional projection inequality. For completeness, if $a(x,y),b(y,z),c(z,x)$ are the three projection indicators, then $h\le\sum abc\le\|a\|_2\|b\|_2\|c\|_2$ by two applications of Cauchy–Schwarz. At most $h/L$ of the corresponding lines are full, and $1-(7/8)^{1/3}>1/24$. A change along each partial line requires a boundary edge on the corresponding two-step paths using that coordinate type and the matching. Different lines use disjoint edges. This gives the stated bound.

A cut of size $l$ with connected shores is inclusion-minimal among disconnecting edge sets. Each component under plaquette adjacency is closed modulo two since all cut edges on a plaquette are in one component. If there are several, each has a nonzero period, since an exact nonempty component alone disconnects. Each then contains at least $L^2$ links by evaluating that period on the $L^2$ edge-disjoint parallel coordinate loops. For one component, an anchor is within $(64l)^{3/2}=512l^{3/2}$ steps of $x$ or $y$ by connectedness and the smaller shore bound. There are at most $2^{40} l^6$ anchor choices by the cell cube bound $8(2\lceil512l^{3/2}\rceil+3)^3$. For several components, sum over at most $2^l$ ordered compositions of $l$ and at most $(4L^3)^{l/L^2}\le 2^l$ choices of anchors. Using depth-first walks again, the total count is at most $2^{42} l^6 2^{12l}$. The union bound on the failure probability is

$$
 \sum_{l\ge1}2^{42}l^6 2^{12l}2^l(6s^{1/6})^{l/4}<1/2
$$

since $l^6\le 2^{6(l-1)}$ and $6<8$.

On this good event allow only steps with directed $w_e\ge1$ and assign time $1/w_e$. On any of the above cuts oriented from the $x$ shore, the sum of outgoing allowed $w_e$ is at least $l/4$. Indeed the total signed flow is nonnegative, each unmarked disallowed edge contributes at most $-1$, each marked disallowed edge contributes less than 1, and each allowed edge weighs at least one. Thus if $F$ denotes that sum, $2F\ge l-2\#\mathrm{marks}$.

Take the directed time ball from $x$. Until $y$ is reached, fill in every component of the undirected complement except the one containing $y$. This gives nested connected shores $S_b$ at times $b$ and connected complements. Each crossing edge starts on the original ball side, since a filled component cannot touch the retained complement. Its outgoing allowed flow integrated over the times when crossing is at most one per edge, since arrival at its head occurs within $1/w_e$ of arrival at its tail. In particular $y$ must eventually be reached.

For times with smaller shore size in $[2^j,2^{j+1})$, consider the two choices of smaller side separately. All crossing edges touch a nested family of smaller sides with union of size at most $2^{j+1}$ for each choice. Hence total time in this bin for each choice is at most
$4\cdot2^{j+1}\cdot256/2^{2j/3}$
by the integrated bound and isoperimetry. Summing the geometric series up to $2^j\le L^3$ gives arrival time at most $2^{15}L$. There is a simple allowed path with that time bound. On each step $2+\lambda(1-w_e)\le 2/w_e$ since $\lambda\ge2$. Applying (11) in each reference therefore gives $\tau(\pm V_L)\le 2^{16}L+\log4$, proving (2). This direct bound grows with the box, which explains the separate stationary argument for (1).

## 8. A complementary neutral spectral constraint

For this section only let the primitive lengths be $L_1,L_2$ even and $L_3$ odd, all at least six. In the sector with zero divergence and all three periods of flux zero, the first gap is at most

$$
 2K L_1L_2L_3\,[1-\cos(2\pi/(L_1 L_2))]
 \le 4\pi^2 K L_3/(L_1 L_2). \tag{18}
$$

Here flux period $W_i$ means the sum on type $i$ through a section $x_i=\text{constant}$, independent of section by divergence zero. To realize this sector take the type-0,1 pair opposite with signs alternating in $x_2$, and the type-2,3 pair opposite with signs alternating in $x_1$, all magnitudes $1/2$. The integral cycle statement in section 2 makes the plaquette hopping graph connected within a fixed winding sector. A nonnegative ground vector is strictly positive there by the eigen-equation. Uniqueness follows since a second real ground vector could be combined with the first to vanish at one site and taking its absolute value would still give a ground vector. Thus translations fix the positive vector.

On link types 2 and 1 respectively put

$$
 a_2(x)=2\pi x_1/(L_1L_2),\qquad
 a_1(x)=-2\pi x_2\,\mathbf1_{x_1=L_1-1}/L_2,\qquad a_0=a_3=0 .
$$

Coordinates start at zero. The curl modulo $2\pi$ has magnitude $2\pi/(L_1L_2)$ on the two type sets containing 1 and 2, zero on the others. Indeed the square difference $\Delta_1a_2-\Delta_2a_1$ is constant up to one $-2\pi$ per layer, and types 0 and 3 both collapse in this plane. Apply the diagonal unitary $\exp(i\sum_e a_e B_e)$. Replacing $a(x)$ by $a(x-e_2)$ gives the phase ratio
$\exp(2\pi i W_1/L_2)(-1)^{L_3}=-1$
because the seam contains $L_3$ half-integer links at $x_2=0$. The new vector is orthogonal by momentum. The diagonal energy is unchanged and the original real wavefunction has zero sine expectation in the flux representation. Bounding each cosine expectation by one proves (18).

For the full neutral sector either the minimizing winding is unique and hence zero by reversal, or the lowest two eigenvalues counting multiplicity already coincide. Thus (18) bounds their splitting too. This rules out a uniform unique-ground-state gap on this sequence. A symmetry-breaking confined phase with near-degenerate vacua is compatible with the estimate. This is a direct variational realization of the higher-form momentum obstruction, with a distributed curl and an explicit energy bound.

## 9. Scope, dependencies and checks

The question is the [Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015802/). The [2014 review, around equations 12–13](https://arxiv.org/pdf/1311.1817#page=11) distinguishes the frustrated theory from the integer rotor. The [projected quantum ice simulations](https://arxiv.org/abs/1105.4196) investigate the ring model. They are motivation only. The [higher-form translation theorem, Appendix A](https://arxiv.org/pdf/1805.05367#page=15) is conceptual background for section 8. No adiabatic insertion assumption enters (18).

We use the [log-concavity marginal theorem, Theorem 3.3](https://arxiv.org/pdf/1404.5886#page=12) in section 3. Other mathematical inputs are standard spectral and measure theory, including the variational principle, the bounded-perturbation semigroup expansion, finite-dimensional Gaussian oscillators, weak compactness in Hilbert space, tight subsequence extraction on countable products, the open-set inequality for weak limits, conditional expectation and dominated convergence. The distance, cut and stationary estimates are proved above. No numerical data or asserted phase diagram is used.

`verify_all.py` checks finite identities, inequalities and examples independently of any input files. The arbitrary-volume and limiting arguments require the analytic proof. The contribution claimed here is the combination of the direct static bounds (1) and (2) for the unprojected odd rotor, especially the short-interval comparison with the stationary cut estimate. The remaining question is whether the slope is ever strictly positive at fixed finite $u$, and, even if it always vanishes, whether the all-coupling state is Coulombic.
