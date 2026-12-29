# A cubic low-frequency estimate for the Robinson triangle graph

**Partial Result for [PC-7507](https://openrsi.foundation/openrsi-physics/commons/p/PC-007507/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement

Use the four signed Robinson triangles of [Definition 2.4](https://arxiv.org/pdf/2209.01443#page=7) and an arbitrary legal plane tiling. Write $L=3I-A$ on the edge dual, $\Sigma=\sigma(L)$, and $\nu$ for its density of states **per triangle**. This is [model T1](https://arxiv.org/pdf/2407.20353#page=32). We use the positive sign in the question.

**Theorem.** There are $a>0$, $C<\infty$, $r_0>0$ such that for $0<r<r_0$ and every interval $I$ in $[0,r]$ or $[6-r,6]$,
$$
 \left|\nu(I)-\frac{|I|}{4\pi a}\right|\le C r^{3/2}.                 \tag{1}
$$
Any endpoint convention is allowed. The spectral edges are $0,6$. Every open interval in either layer of length greater than $4\pi a C r^{3/2}$ meets the spectrum. In particular
$$
 \operatorname{dist}(t,\Sigma)=\operatorname{dist}(6-t,\Sigma)
       \le C' t^{3/2} \qquad (0<t<r_0/2).
$$
A gap $(b,c)$ near zero has $c-b=O(b^{3/2})$, since first $c-b=O(c^{3/2})$ and hence $b\ge c/2$ sufficiently close to zero. The same assertion holds in inward coordinates at the upper edge.

We prove a stronger operator assertion. Use unit legs, let $\rho$ be the number of tiles per area, let $A_0=-(a/\rho)\Delta_{\mathbb R^2}$, and write $Ju(T)=|T|^{-1}\int_T u$. With spectral projections denoted by $\mathbf{1}_B$,
$$
 \left\|\mathbf{1}_{[0,k^2]}(L)(LJ-JA_0)\mathbf{1}_{[0,k^2]}(A_0)\right\|
      \le C k^3 \qquad (0<k<k_0).                                 \tag{2}
$$
Here $J$ maps Lebesgue $L^2$ to counting $\ell^2$. In (2) one can multiply either cutoff by any fixed positive constant, adjusting $C$. The cubic power refers to wave number. None of the conclusions asserts that gaps of all smaller orders are absent.

### Relation to earlier work

The [original question, §8](https://arxiv.org/pdf/2209.01443#page=33) and [OP-00027](https://clopen.solutions/OP-00027/) concern actual intervals. [Computing Spectral Size, §6](https://arxiv.org/pdf/2407.20353#page=32) develops converging numerical spectral approximations. The [correction to #13933](https://github.com/gitchw/physics-commons-contributions/blob/ddf58b6fbd48c669286be77ec3f0227c3cf2a2bd/pc7509/proof.md) gives reflection. The public submission [#14031](https://github.com/OpenRSI-Foundation/physics-commons/issues/14031) gives a remainder of order $r^{1+\delta}$ for an unspecified $\delta>0$. We credit its [fixed version, §§2–5](https://github.com/gitchw/physics-commons-contributions/blob/975ea15b681ab55849d0ac568ac79cdfce96000a/pc7508/proof.md) for the ordered coordinates, midpoint variational method and cell contraction. We include the argument needed here, so the proof does not assume a review verdict on that submission. The paired energies are related to [mesoscopic regularity by subadditivity](https://arxiv.org/pdf/1507.06935#page=6).

### Proof strategy

A wave of frequency $k$ probes distances of order $1/k$. A direct approximation by harmonic coordinates can lose a logarithm, since the displacement from a straight coordinate may accumulate over many length scales. We keep the scales separate.

1. Section 2 proves that translating by selected vectors of length comparable to $R$ produces at most $O(R)$ mismatches in every disk of radius $R$. The finite arithmetic certificate enters only here and in the rotation check in §3.
2. Sections 3–4 construct harmonic coordinates and their planar conjugates with a preliminary sublinear error. Section 5 uses the sparse translation errors to bound each frequency band of the displacements by a constant, uniformly in scale.
3. Sections 6–7 test these bands against low-energy functions on both sides of the operator comparison. The two cancellations, from the band and from the gradient of a harmonic coordinate, make the errors summable. Section 8 transfers spectral windows by (2), then counts states per unit area.

Large-scale affine approximation is in the spirit of [quantitative elliptic regularity](https://arxiv.org/abs/1705.05300). No probabilistic regularity or rate theorem is used.

## 2. Geometry and a translation estimate

Let $\phi=(1+\sqrt5)/2$, $\zeta=\exp(i\pi/5)$ and $s=\sin(\pi/5)$. After an overall rotation an ordered tile $(t,b,c)$ has apex $t$, $b-t=\zeta^j$, $c-t=\zeta^{j+hw}$, $h=\pm1$, $w=1$ (acute) or $3$ (obtuse). The two areas are $s/2,\phi s/2$. In the substitution diagram take the base in left-to-right order on both hands. Put the parent apex at zero, write $u=b,v=c$ and set $B=\phi u,D=\phi v$. The inflated subdivisions, in apex-first order, are
$$
\begin{array}{c|l}
1 & (B,D,v),\ (v,B,0)\\
3 & (x,y,B),\ (y,0,x),\ (y,D,0),\quad x=B-u,\quad y=B+v-u .
\end{array}
$$
The child widths are $(1,3)$ and $(3,1,3)$ with relative signs $(+,-)$ and $(-,+,+)$. For a seam check label the directed base $b\to c$ by $S$ or $L_b$ respectively. In the acute triangle label $t\to b,t\to c$ by $U,V$. In the obtuse triangle label $t\to c,b\to t$ by $U,V$. Internal arrows match and the boundary rules in arrow order are
$$
 S\to U,\quad L_b\to(-L_b)(-V),\quad U\to -L_b,\quad V\to(-U)(-S)
$$
with minus for reversal. Induction gives entire shared sides. The dual is cubic. In a counterclockwise traversal use the parity of the direction index in units of $\pi/5$. The exterior turns at the apex and at each base corner are respectively $4,3$ on the acute shape and $2,4$ on the obtuse one. Thus both legs have the same parity, and only the shortest base has the opposite parity to its legs. Reversal of a shared side adds five to its direction index, so leg parity gives a two-colouring. Multiplication by the two signs conjugates $L$ to $6I-L$. Indicators of disks of radius $R$ have energy $O(R)$ and squared norm comparable to $R^2$. This proves the assertions about the edges and reflection, including reflection of each diagonal spectral measure.

A level-$n$ cell has legs $\ell=\phi^n$ and consists of the unit descendants. We may partition into these cells at any desired finite stack of levels. Indeed, by legality, increasingly large disks with collars occur in sufficiently high supertiles. For a fixed unit tile there are finitely many possibilities for its ancestor and address at a fixed level. Extract a diagonal subsequence. In particular any specified finite configuration of the resulting coarse tiles is legal after scaling down. We only require existence. The shape count matrix has rows $(1,1),(1,2)$ and eigenvalues $\phi^2,\phi^{-2}$. Projection onto $(1,\phi)$ gives, uniformly on level-$n$ cells $Q$,
$$
 \#Q/|Q|=\rho+O(\ell^{-4}),\qquad \rho=\frac{2(1+\phi)}{s(1+\phi^2)} .       \tag{3}
$$

**Translation lemma.** Put $\mathcal D=\{\zeta^j(1-\zeta^2):0\le j<10\}$. For $R=\phi^n$, $d\in\mathcal D$, superimpose the tiling and its translate by $Rd$. Mark tiles that do not occur identically in both. For any disk of radius $r\ge1$ the number of marked tiles meeting it, in either copy, is at most
$$
                           C(r+r^2/R).                             \tag{4}
$$
The same bound holds for any fixed-width enlargement and for incident vertices and edges. Ordered tiles count as identical only when all three vertices agree in order.

*Finite certificate.* Encode a relative configuration by $(w,q,z)$ where the first triangle has apex 0 and type $(w,+1,0)$, the other has type $q=(w',h',j')$ and apex $z$. Translate, rotate and if needed reflect both to normalize the first. The set $\mathcal D$ is invariant under these operations on vectors. Inflation of a pair uses all child pairs with displacement $\phi z+v_2-v_1$ for the two child apex offsets $v_i$, followed by normalization.

Starting from both identical pairs, close under this rule retaining apex distances at most 6. All legal pairs within that distance occur in this list. Each child apex offset has length at most $\phi$, and $\phi(6-2)>6$, so such a pair can be traced to a common ancestor without leaving the cutoff. The list has 2570 states. Add each $d$ to the second displacement, retaining positive-area overlaps of nonidentical ordered triangles. For an overlap after shifting, the original apex distance is at most $2+|d|<6$, since each triangle lies within distance one of its apex. Close these seeds under the child rule, now retaining just such overlaps. A pair with disjoint interiors cannot produce an interior overlap, and identical tiles subdivide identically.

There are 170 seeds, 187 reachable mismatch states and 340 transitions with multiplicities. For their row count matrix $M_*$ let $v_j=M_*^j\mathbf{1}$. The verifier proves the **vector identity**
$$
                  v_8-v_7-2v_6+v_5+v_4=0 .                         \tag{5}
$$
The arithmetic is in the integral basis $1,\zeta,\zeta^2,\zeta^3$, using $\zeta^4=\zeta^3-\zeta^2+\zeta-1$. For $(a,b,c,d)$ in this basis, twice the real part and the imaginary part divided by $s$ are respectively $2a-c+d+(b+c-d)\phi$ and $b+(c+d)\phi$. Squared distances use $4s^2=3-\phi$. Interior intersection is tested on the inward open sides of both triangles by the separating-axis criterion for convex polygons. All unit direction vectors of sides are integer powers of $\zeta$. The test for each side asks whether at least one vertex of the other triangle is strictly on its inner side. The program checks this both by rotating the side direction to the positive real axis and by Cartesian determinants. It also checks the distance cutoff by a second expansion using pairwise cosines. Signs in $\mathbb Z[\phi]$ use integer comparisons after isolating $\sqrt5$. These are the only computational steps in the argument.

By multiplication, (5) gives a recurrence from index 4 onward with polynomial $(X^2-1)(X^2-X-1)$. Its roots are simple and of modulus at most $\phi$, so $\max v_j\le C\phi^j$. For $1\le r\le R$, take $m\le n$ with $\phi^m\asymp r$. Enlarge the disk by 2 to contain any unit tile meeting it. There are boundedly many pairs of level-$m$ cells each meeting the enlarged disk, by area and diameter. Every overlapping nonidentical pair among them descends from one of the shifted level-$n$ seeds, by reading the two hierarchies together. Each contributes at most $C\phi^m$ unit mismatches. Every marked unit tile overlaps a nonidentical one in positive area. For $r>R$ cover by $O((r/R)^2)$ disks of radius $R$. Bounded local geometry gives the enlargement assertion. This proves (4).

## 3. A preliminary power estimate on cells

We give the preliminary argument of [#14031, §§3–5](https://github.com/gitchw/physics-commons-contributions/blob/975ea15b681ab55849d0ac568ac79cdfce96000a/pc7508/proof.md) in the form needed below. Its exponent need only be positive. Let $K$ denote counterclockwise rotation through $\pi/2$. Constants are uniform over legal tilings, translations and orientations. We write real bilinear forms and extend by complexification.

A midpoint function $Z$ is affine separately on unit triangles and continuous at shared side midpoints $m_e$ (the Crouzeix–Raviart space). Write $\nabla_h$ for the broken gradient and $\bar Z_T=\frac13\sum_{e\subset T}Z(m_e)$ for the triangle mean. With centroid $g_T$ set
$$
 M_T=\frac{2}{|T|}\sum_{e\subset T}(m_e-g_T)(m_e-g_T)^t,\qquad
 \mathcal E(Z)=\int\nabla_h Z\cdot M\nabla_h Z
   =2\sum_T\sum_{e\subset T}(Z(m_e)-\bar Z_T)^2 .
$$
Both shapes give uniform ellipticity. Write $\operatorname{avg}_Q$ for area average over $Q$. For a graph function $v$ denote by $V$ its lift with midpoint values $(v_T+v_{T'})/2$. Direct summation gives
$$
 \mathcal E(Z,V)=\langle L\bar Z,v\rangle,\qquad
 \mathcal E(V)+6\sum_T|\bar V_T-v_T|^2=\langle Lv,v\rangle .           \tag{6}
$$
Indeed splitting $2\sum_{T,e}(v_T-V(m_e))^2$ about $\bar V_T$ gives the second identity. In the first, the coefficient of a midpoint test is $2(2Z(m_e)-\bar Z_T-\bar Z_{T'})$ and the three $Z(m_e)$ sum to $3\bar Z_T$. A midpoint-harmonic function (stationary under interior midpoint variations) is locally the lift of its harmonic means. On each side with unit outward normal $n$,
$$
 |e|\, n\cdot M_T\nabla_h Z=2(Z(m_e)-\bar Z_T).                      \tag{7}
$$
This follows by testing against the affine midpoint basis and integrating the constant flux. Thus a harmonic flux has matching normal components.

On a shape-regular triangulation of mesh $\epsilon$ with comparable side lengths, replacing the traces at each vertex by their average and interpolating continuously gives $Z^c$ with
$$
 \|Z-Z^c\|_2\le C\epsilon\|\nabla_h Z\|_2,\qquad
 \|\nabla Z^c\|_2\le C\|\nabla_h Z\|_2 .                             \tag{8}
$$
Consecutive traces in a vertex fan differ by at most $C\epsilon$ times the two gradient sizes, since they agree at the intervening midpoint. The fan is bounded, and affine scaling and bounded overlap prove (8). With zero boundary midpoint values one may put boundary vertex values equal to zero, starting the fan estimate at a boundary side. These estimates give Poincaré with factor the diameter on triangulated triangles, with mean removed or zero boundary data. On disks the interior versions use a fixed collar of mesh width. As the mesh tends to zero, locally bounded function and broken gradient norms give local strong $L^2$ compactness and weak gradient convergence to the ordinary gradient. For the latter integrate against a smooth test, subtracting its midpoint value in each edge jump integral. The jump has zero mean and the sum of errors on bounded sets is $O(\epsilon)\|\nabla_h Z\|_2$ times the test's Lipschitz constant.

### 3.1. Cell defect

For a level-$n$ cell $Q$ and spatial vectors $p,q$, define
$$
 \begin{split}
 |Q|p\cdot D_Qp&=\min_{Z=p\cdot x\ {\rm on\ boundary\ midpoints}}\mathcal E_Q(Z),\\
 |Q|q\cdot B_Qq&=\max_Z\left(2q\cdot\int_Q\nabla_h Z-\mathcal E_Q(Z)\right).
 \end{split}
$$
Write $U_Q(p),W_Q(q)$ for the optimizers, the latter modulo constants. Integrals of traces use only midpoint values, so the mean gradients are $p,B_Qq$, respectively, the second by the free variation equation. Affine tests and ellipticity bound both matrices above and below by positive constants. The free flux has boundary normals $q\cdot n$ by (7), and
$$
 \operatorname{avg}_Q|\nabla_h(U_Q-W_Q)|_M^2=p\cdot D_Qp+q\cdot B_Qq-2p\cdot q. \tag{9}
$$
Here $|\xi|_M^2=\xi\cdot M\xi$. Each matrix is at most the area-weighted average over any descendant partition. The difference of quadratic forms times $|Q|$ equals the sum over descendants $P$ of $\mathcal E_P(U_Q-U_P)$ or $\mathcal E_P(W_Q-W_P)$, respectively. For the first formula glue the affine-boundary competitors and use stationarity. For the second restrict the parent to each child and complete the square.

Use reference types $(w,h,0)$ and write $\mathcal P$ for child area averaging conjugating the child matrices into the parent frame. The average $\langle H\rangle$ of half traces with weights $1,1,\phi^2,\phi^2$ on the two acute then two obtuse hands, normalized to sum one, is invariant. Indeed the shape transition is obtained by conjugating the count matrix by the diagonal of the area vector and dividing by $\phi^2$. The hand transitions in §2 give irreducibility and self-loops. We have
$$
 \|\mathcal P^j H-\langle H\rangle I\|
       \le C\theta^j\|H-\langle H\rangle I\|,\qquad 0<\theta<1 .
$$
For scalar matrices use primitivity. For traceless matrices use the two coordinates of the first row as one complex number, so conjugation contributes the doubled rotation phase. A modulus-one eigenvalue forces equality in the triangle inequality at a largest coordinate and then everywhere by irreducibility. All loop phases would coincide, impossible since the positive-hand loops rotate by $3\pi/5$ and $4\pi/5$. Finite dimensionality gives the estimate.

Write $d_n=\langle D_n\rangle$, $b_n=\langle B_n\rangle$. Both sequences are nonincreasing. Thus $g_n=d_n-1/b_n$ is nonincreasing too, and $g_n\ge0$ by averaging (9) with $q=p/b_n$ over the two coordinate vectors. A positive semidefinite tuple has norm bounded by a constant times its weighted half trace. Consequently
$$
 \begin{split}
 \|B_n-b_n I\|&\le C\sqrt{g_n},\\
 \|B_k-b_k I\|&\le C\theta^{k-n}\|B_n-b_n I\|+C(b_n-b_k),\quad k\ge n .
 \end{split}                                                        \tag{10}
$$
The first follows by Jensen on the mean gradient in (9), the second by applying mixing to $B_n$ and positivity to $\mathcal P^{k-n} B_n-B_k$.

### 3.2. Contraction

There are fixed $m$ and $\tau<1$ with $g_{n+m}\le\tau g_n$. Otherwise take windows $[n,N]$ of lengths tending to infinity with $g_n>0$ and $g_N/g_n\to1$. Both $d_n-d_N$ and $b_n-b_N$ are $o(g_n)$. Take $\beta=1/b_N$ and put $Y_P=U_P(p)-W_P(\beta p)$ with the **same** spatial unit vector in all cells. For level $k$ in the window, (9)–(10) yield
$$
 \operatorname{avg}_P|\nabla_h Y_P|_M^2\le C g_n,\qquad
 \left|\operatorname{avg}_P\nabla_h Y_P\right|
 \le C\theta^{k-n}\sqrt{g_n}+o(g_n).
$$
Indeed the energy tuple has weighted half trace $d_k+\beta^2 b_k-2\beta=g_N+o(g_n)$, and the mean gradient is $(I-\beta B_P)p$. The descendant defect tuples $\mathcal P^{N-k}D_k-D_N$ and $\mathcal P^{N-k}B_k-B_N$ have weighted half traces $d_k-d_N$ and $b_k-b_N$, respectively. For a level-$N$ parent $Q$ the sum of $\mathcal E_P(Y_Q-Y_P)$ over its level-$k$ children is $o(g_n)|Q|$, by the two descendant identities and positivity of the defect tuples. Choose $Q$ and a coordinate $p$ attaining normalized energy at least $g_N$ by averaging (9).

Rescale $Q$ to its unit shape passing to a fixed type, subtract the mean of $Y_Q$ and divide the values by $\phi^N\sqrt{g_n}$. The resulting midpoint-harmonic functions have bounded gradient norms with energies bounded away from zero. By (8) they are compact in $L^2$. On every fixed-depth descendant their mean gradients tend to zero by the last estimates with $k=N-j$ for fixed $j$. As the descendant mesh tends to zero with $j$, the limit gradient vanishes, hence the functions converge to zero in $L^2$.

Interior energy also tends to zero. On the network of midpoints each triangle contributes the three pair edges of weight $2/3$. For a harmonic $Y$ test with $\eta^2Y$ for a compactly supported cutoff. The edge identity
$$
 (Y_i-Y_j)(\eta_i^2Y_i-\eta_j^2Y_j)
   =(\eta_iY_i-\eta_jY_j)^2-Y_iY_j(\eta_i-\eta_j)^2
$$
bounds the energy where $\eta=1$ by $C\|\nabla\eta\|_\infty^2\|Y\|_2^2$ with the continuum norm, by affine scaling. The union of fixed depth-$j$ cells touching the outer boundary has area $O(\phi^{-j})$ on the rescaled shape. Its normalized energy is at most $C\phi^{-j}+o(1)$ by comparison with $Y_P$ above. The remaining finitely many cells lie in the interior. Letting $j$ increase contradicts the positive energy lower bound.

In particular $d_n\to a$, $b_n\to1/a$ with $a>0$ and $g_n\le C e^{-cn}$. In fact $0\le d_n-a\le g_n$ and $0\le b_n-1/a\le Cg_n$. In (9) take $q=ap$ and bound the tuple by its weighted trace. For some $\gamma>0$ this gives
$$
 \left(\operatorname{avg}_Q|\nabla_h U_Q(p)-\nabla_h W_Q(ap)|^2\right)^{1/2}
              \le C\ell^{-\gamma}|p| .                              \tag{11}
$$
This finishes the preliminary cell argument.

## 4. Harmonic coordinates on both graphs

This section derives uniform gradient estimates from the cell defect. It also constructs the harmonic coordinates used in the translation argument.

Use two graphs, the triangle graph with sites $g_T$ and the primal graph of triangle corners with edges the triangle sides. Both have unit conductances. For site functions use $D$ for unscaled differences on edges and
$$
 \|f\|_{r,x}=\left(r^{-2}\sum_{y\in B_r(x)}|f(y)|^2\right)^{1/2}.
$$
On edges use the same convention by edge midpoint, and for continuum functions use the analogous integral. Suppress the center for concentric estimates. Write $\operatorname{osc}_2(f,r)=\inf_c\|f-c\|_r$. We write $\ell^2$ or $L^2$ explicitly for unnormalized norms when there is any ambiguity. We work above a fixed minimum radius, changing constants for bounded radii. Fixed enlargements in local comparisons are harmless and will be indicated by a larger disk.

Both graphs have bounded degrees, bounded edges and a bounded number of sites per unit disk. Nearby sites can be joined in a bounded neighborhood by paths of bounded length. More generally the length is $O(1+\text{distance})$, by crossing triangles along a slightly perturbed segment and using the area bound in a fixed-width tube. For a primal function use continuous affine interpolation, for a tile function its lift. On either graph the interpolated gradient on a triangle is controlled by local differences. In the tile case the discrepancy of the interpolant from the constant tile value has the same bound. Conversely for harmonic tile functions the edge differences are given by twice the midpoint deviations from the mean. We use
$$
 \operatorname{osc}_2(f,r)\le Cr\|Df\|_{2r},\qquad
 \|Df\|_r\le Cr^{-1}\operatorname{osc}_2(f,2r)\quad\text{if harmonic on }B_{2r}.       \tag{12}
$$
The first follows by (8), continuum Poincaré and the local comparisons, the second by the cutoff identity in §3.2 on the graph. For zero exterior data on a disk one has $\|f\|_{\ell^2}\le Cr\|Df\|_{\ell^2}$ by using a larger disk containing a fixed fraction of zeros. All gradient estimates on disks below are interior estimates.

### 4.1. Conjugacy and compactness

For a harmonic tile function $H$ with lift $Z$, put $q=M\nabla_h Z$. It is constant on each triangle and has matching normals. It thus has a continuous piecewise affine stream $S$ with $\nabla S=Kq$ on a simply connected region. Indeed the prescribed edge increments are consistent across edges and sum to zero around each triangle. For a counterclockwise side the increment is $H_{T'}-H_T$ by (7). Increments around a corner telescope, so $S$ is primal harmonic. Conversely for a primal harmonic function the signed increments across dual edges sum to zero on faces, yielding a conjugate tile harmonic function by the same argument. For local uses take loops in a smaller disk, whose enclosed faces lie in the given disk with a bounded collar. This also proves existence globally on the plane.

For any partition of leg $\ell$ glue $U_Q(p)$ to a midpoint function $U$ and use $q^*=M\nabla_h W_Q(ap)$ cellwise. Its normals match even on cell seams. Its stream $S^*$ can be chosen equal to $(Kap)\cdot x$ on cell boundaries, since the boundary normals are those of $ap$. On a disk of radius $R\gg\ell$ one has
$$
 \|U-p\cdot x\|_R+\|S^*-(Kap)\cdot x\|_R\le C\ell |p|,
 \qquad \|M\nabla_h U-q^*\|_R\le C\ell^{-\gamma}|p| .                \tag{13}
$$
The gradients have normalized norm at most $C|p|$. These statements follow by summing over whole intersecting cells, using Poincaré and (11).

We claim that limits of rescaled harmonic site functions with bounded normalized $L^2$ norm on growing disks are ordinary harmonic in the interior, along strongly locally $L^2$ converging subsequences. Translate each disk to the origin, using the centered spatial coordinates for the affine data. After scaling space by $1/R$, compactness for tile lifts follows from (12) and (8). The site values, extended constantly on triangles, have the same limit, as their normalized difference from the lift is $O(1/R)$ inside. For primal functions use continuous interpolation and equivalence of the nodal and affine norms. To identify the limit $u$ for tile lifts $Z_R$, take a weak local limit $q$ of $M\nabla_h Z_R$ in scaled coordinates. It is divergence free. Take (13) with $\ell\asymp\sqrt R$, rescaling $U,S^*$ in value by $1/R$. They converge strongly to their affine data and $q^*$ converges weakly to $ap$.

For any compactly supported smooth $\eta$ in the interior use symmetry to write
$$
 \int\eta M\nabla_h Z_R\cdot\nabla_h U
       =\int\eta q^*\cdot\nabla_h Z_R+o(1).
$$
For a piecewise constant flux $F$ with matching normals and a midpoint function $Y$, integration by parts replaces $\int\eta F\cdot\nabla_h Y$ by $-\int Y F\cdot\nabla\eta$ up to $C R^{-1}\|\nabla\eta\|_\infty\|F\|_2\|\nabla_h Y\|_2$ on a collar of the support. Subtract the midpoint test value on each side and use the zero integral of the jump. Thus $q\cdot p=ap\cdot\nabla u$ for each $p$, proving the claim. For primal limits take local tile conjugates normalized by subtracting their means. Their gradients are bounded in scaled $L^2$ by (7), (12) and conjugacy, so they are compact too. The limiting primal gradient is $Ka\nabla u$ for a harmonic conjugate limit $u$, and is therefore divergence free. This proves the claim on both graphs. In passing between scaled continuum and site norms of a difference from an affine function we may use either direction up to fixed constants and an $o(1)$ error, by (12) and affine interpolation.

### 4.2. Preliminary sublinearity

For either graph and any $\epsilon\in(0,1)$, compactness gives
$$
 \operatorname{osc}_2(f,r)
 \le C_\epsilon(r/R)^{1-\epsilon}\operatorname{osc}_2(f,R)
          \quad(1\ll r\le R)                                        \tag{14}
$$
for $f$ harmonic in $B_R$. In fact normalize the rightmost oscillation to one and subtract the minimizing constant. On a fixed small fraction $\lambda$ of the unit disk every harmonic limit has oscillation at most $C\lambda$ by the interior derivative estimate. Choose $\lambda$ so this is strictly below $\lambda^{1-\epsilon}$ including the fixed norm equivalence factors. Failure along growing radii contradicts compactness. Iterate to the fixed threshold, using norm comparison for intermediate or bounded scales.

For each center, $R$ large, and $p$, construct a harmonic tile function $H_R$ on $B_R$. Use (13) at $\ell\asymp\sqrt R$ and subtract from $U$ its energy projection $D_R$ on midpoint functions supported on midpoints in $B_{3R}$. Since $q^*$ pairs to zero with the gradients of these tests by normal continuity, ellipticity gives
$$
 \|\nabla_h D_R\|_{L^2}\le C R\ell^{-\gamma}|p|,\qquad
 \|D_R\|_{L^2}\le C R^2\ell^{-\gamma}|p|.
$$
Use (8) and zero exterior Poincaré in the second inequality. Take triangle means of $U-D_R$. These are harmonic on $B_{2R}$ with lift $U-D_R$ there. The projection is defined by $\mathcal E(D_R,Y)=\mathcal E(U,Y)$ for all such finitely supported $Y$, so it uses no global finite-energy assumption on $U$. A conjugate $S_R$ has gradient within $C\ell^{-\gamma}|p|$ of $\nabla S^*$ in normalized norm on $B_{2R}$ by (13). Poincaré with a choice of constant gives, for some $0<\delta<1$,
$$
 \|H_R-p\cdot x\|_R+\|S_R-(Kap)\cdot x\|_R
              \le C R^{1-\delta}|p|.                                \tag{15}
$$
For the site estimates use triangle means or affine norm equivalence as appropriate. We can take $\delta=\min(1,\gamma)/2$.

Take dyadically increasing radii centered at zero, pin both functions at fixed sites, and consider their differences between consecutive scales. By (15) their oscillations at radius $R$ are $O(R^{1-\delta}|p|)$. Applying (14) with $\epsilon<\delta$ to a fixed smaller disk gives summable oscillations. Pinning gives local convergence to an entire conjugate pair $H_p,S_p$ linear in $p$ (use linear constructions on a basis). Summing the same estimates from a radius comparable to $r$ upwards proves (15) modulo constants for the limit on every $B_r(0)$. The constants are uniform in the choice of initial center. Repeating at any other center gives the same functions modulo constants. Indeed their differences on sufficiently large disks about zero have oscillation $O(R^{1-\delta}|p|)$ by containment in disks of twice the radius. Let $R\to\infty$ in (14). Thus on **all** disks
$$
 \operatorname{osc}_2(H_p-p\cdot x,r)+\operatorname{osc}_2(S_p-(Kap)\cdot x,r)
     \le C r^{1-\delta}|p|.                                        \tag{16}
$$

### 4.3. Uniform Lipschitz and affine approximation

Write $F_p$ for $H_p$ on the tile graph and $S_{(Ka)^{-1}p}$ on the primal graph, so its slope is $p$ in both cases. Set
$$
 E(f,r)=\min_{c,p}\|f-c-F_p\|_r .
$$
By (16), $\operatorname{osc}_2(F_p,r)\asymp r|p|$ above a uniform threshold. For the lower bound use the positive site density in two separated subdisks along $p$. There are $\alpha>0$, $0<\lambda<1/8$ and a threshold $r_*$ such that
$$
 E(f,\lambda R)\le\lambda^{1+\alpha} E(f,R)                          \tag{17}
$$
for harmonic $f$ on $B_R$, $\lambda R\ge r_*$. To see this subtract a minimizing harmonic coordinate and normalize the residual. At scale $\lambda$ a harmonic limit has affine Taylor error $O(\lambda^2)$ in normalized norm. The affine approximation can be replaced by a rescaled coordinate with error tending to zero by (16), after adjusting constants. More explicitly, for Taylor slope $p$ in the unit disk the replacement on the original disk is $R^{-1} F_p$, whose difference from $R^{-1}p\cdot x$ modulo a constant on $B_{\lambda R}$ is $O(R^{-\delta}|p|)$ in normalized norm. As in (14), choose e.g. $\alpha=1/2$ and then small fixed $\lambda$ to prove (17).

On consecutive radii the minimizing slopes differ by at most $C E(f,R)/R$, by the lower bound on coordinate oscillation and norm comparison (this slope comparison also holds for nonharmonic $f$). Summing (17) bounds the slopes by $C\operatorname{osc}_2(f,R)/R$. At the fixed final radius, (16) controls each edge increment of the fitted function and the residual is controlled by its norm. Recenter in the inner half disk to get
$$
 \sup_{B_{R/2}}|Df|\le C R^{-1}\operatorname{osc}_2(f,R).
$$
In particular $|DF_p|\le C|p|$ everywhere. By (12) applied to the residual of a fit on a disk of radius comparable to $2r$, and iteration of (17), for $r_*\le r\le R/8$ there is a slope $p$ such that
$$
 |p|\le C\|Df\|_R,\qquad
 \|D(f-F_p)\|_r\le C(r/R)^\alpha\|Df\|_R .                           \tag{18}
$$
Start on $B_{R/2}$ and use (12) there. Fixed ratios or intermediate radii follow by enlarging the constant. In particular (18) holds for the broken gradients of the lifts in a slightly smaller disk.

## 5. Controlling one frequency band at a time

### 5.1. Local response to sparse errors

On either graph let an edge field $b$ be bounded by one and supported on a set satisfying (4), counted by edge midpoints. For $r\ge R\ge1$ let $z$ be zero outside $B_{2r}$ and solve, for tests supported inside,
$$
             \sum Dz\,Df=\sum_{B_r} b\,Df .
$$
We claim
$$
                         \|z\|_{2r}\le C r/R .                       \tag{19}
$$
Bounded radii can be absorbed into constants. By duality take $\|g\|_{\ell^2}=1$ inside $B_{2r}$ and solve the same Dirichlet problem with right hand side $\sum g f$, calling the solution $u$. It suffices to bound $\sum_{e\in\mathcal B}|Du(e)|$ by $C r^2/R$, where $\mathcal B$ is the set of supported edges in $B_r$.

For zero exterior tests on $B_{2r}$ one has $\|f\|_{\ell^6}\le C r^{1/3}\|Df\|_{\ell^2}$. Use the continuous interpolant (the companion of the lift for tile functions), scaling the two-dimensional $H^1_0$ to $L^6$ inequality on a disk of radius $3r$. Local affine norm equivalence and the local differences controlling the discrepancies at sites cost additionally at most $C\|Df\|_{\ell^2}$, since the sequence $\ell^6$ norm is bounded by $\ell^2$. Thus for data restricted to a disk of radius $s\ge1$ we have the energy bound $Cr^{1/3}s^{2/3}\|g_{\rm restricted}\|_{\ell^2}$ on the unnormalized gradient by testing and Hölder.

For each $e$ split the data into dyadic annuli of radii $s$ around $e$ up to $O(r)$, with an innermost fixed disk. Each corresponding solution is harmonic near $e$ on a disk of radius comparable to $s$ inside $B_{2r}$, except for the innermost piece. By the Lipschitz bound, (12) and the last energy bound,
$$
 |Du(e)|\le C\sum_{1\lesssim s\lesssim r} (r/s)^{1/3}
                 \|g\|_{\ell^2(B_{Cs}(e))} ,
$$
where for the innermost piece the energy estimate alone suffices. At scale $s$ the sum over $\mathcal B$ is bounded by
$$
 C(r/s)^{1/3}\,(r^2/R)^{1/2}\,(s+s^2/R)^{1/2}
$$
using Cauchy–Schwarz, (4) at $r$ and the multiplicity bound at $Cs$. For $s\le R$ this grows like $s^{1/6}$, for $s\ge R$ like $s^{2/3}$, up to constants. The sum is $O(r^2/R)$, proving (19). Truncating the field before the Dirichlet boundary ensures the harmonic estimates used here are all interior ones.

### 5.2. An affine approximation to a translated difference

Fix $|p|\le1$ and either coordinate $F_p$. Put $v=Rd$, with $R=\phi^n$, $d\in\mathcal D$. Consider the translated graph with sites $y-v$ and function $F_p(y)$ there. Denote this function by $F'$. Map each original site to a translated site within bounded distance, keeping identical tiles or shared vertices fixed. Denote the map by $\pi$ and put
$$
                   w=F'\circ\pi-F_p-p\cdot v .
$$
Then $|w|\le CR$ by the path bound and Lipschitz estimate. Moreover $w$ solves a divergence equation on the original graph with a uniformly bounded edge field supported in a fixed enlargement of the discrepancies in (4).

Here are details of the last assertion. Map in the other direction too, by $\pi'$ with the same rules. In the translated harmonic equation use $f\circ\pi'$ for any finitely supported original test $f$. Route its difference on each translated edge along a bounded path between the two image sites in the original graph. Use the edge itself for identical edges. Each path has bounded length, stays locally and has bounded overlap with the other paths. Collecting coefficients of $Df$ gives a divergence-free field on the original graph, bounded since $DF'$ is bounded. Away from a fixed enlargement of the mismatches it equals $D(F'\circ\pi)$ exactly. Subtract this field from $D(F'\circ\pi)$ and use harmonicity of $F_p$. This proves the assertion, including in the presence of different numbers of sites on the two sides.

For every $r\ge R$ sufficiently large, (19) gives a harmonic function on $B_{r/2}$ within $C r/R$ of $w$ in normalized norm there. Indeed subtract the solution for the field truncated to $B_r$. By the iterated version of (17), for a sufficiently small fixed $\eta>0$,
$$
 E(w,\eta r)\le C\eta^{1+\alpha} E(w,r)+C_\eta r/R
           \le (\eta/2) E(w,r)+C_\eta r/R                            \tag{20}
$$
whenever $\eta r\ge R\ge r_*$. The first constant is independent of $\eta$ by iteration and comparison at intermediate scales. Start at $r=\eta^{-j}R$ comparable to $R^2$ where the trivial bound $CR$ suffices. Iterating (20) gives $E(w,r)\le Cr/R$ down to $R$ on this sequence. The initial fitted slope is $O(1/R)$, hence by consecutive slope comparison the final slope is $O((1+\log R)/R)$. By (16), replacing its coordinate by an ordinary affine function costs $O((1+\log R)R^{-\delta})$ modulo constants. We conclude
$$
                   \inf_{\text{affine }l}\|w-l\|_{R,x}\le C            \tag{21}
$$
at every center, with a fit of bounded slope. Bounded $R$ also satisfy this by the trivial estimate.

Use the broken affine lift of $H_p$ or the continuous interpolation of $S_p$ and subtract its prescribed linear part. Denote any of these correctors (basis vectors $p$) by $h$. Their oscillations within fixed distances are bounded, including across edges, by the Lipschitz estimate and the path bound. On each unit tile the continuum difference $h(y+v)-h(y)$ differs by at most a constant from the corresponding site difference above, since $\pi$ moves sites a bounded distance in the superposition. For primal functions use an incident vertex. Thus (21) holds for this continuum difference in integral norm. One may use a fixed enlargement of the radius for the site comparison by starting (20) at a correspondingly larger radius and ending at $2R$.

### 5.3. Uniform frequency bounds

Use Fourier variables with plane waves $\exp(i\xi\cdot x)$. For a smooth compactly supported multiplier $m$ on $0<c_1\le|\xi|\le c_2$ we have
$$
                     \|m(sD_x)h\|_\infty\le C_m,\qquad s\ge1,        \tag{22}
$$
where $D_x=-i\nabla$. Choose $R=\phi^n\asymp s$ sufficiently small compared with $s$ that $|Rd\cdot\xi/s|<\pi$ throughout the annulus. Bounded $s$ can be handled directly by the linear growth bound on differences and the kernel's zero integral. For two nonparallel $d_j\in\mathcal D$, put $a_j(\xi)=\exp(iRd_j\cdot\xi/s)-1$. The sum of their squared moduli is bounded below on the annulus, uniformly in the chosen range of $R/s$. Write $m=\sum_j m_j a_j$ with $m_j=m\overline{a_j}/\sum_i |a_i|^2$ on the support, extended smoothly by zero. Thus $m(sD_x)h$ is the sum of $m_j(sD_x)(h(\cdot+Rd_j)-h)$, an identity of tempered distributions since $h$ grows at most linearly. All derivatives are uniformly bounded. The associated kernels at scale $s$ are Schwartz dilates with vanishing constant and linear moments, since the symbols vanish near zero.

To justify the convolution bound at each point, choose a fit from (21) on the disk centered there. On overlapping disks at spacing at most $R/2$ their affine fits differ by a bounded normalized norm on the overlap, hence by $O(1)$ in value there and $O(1/R)$ in slope. Chaining to distance $jR$ gives an $O((1+j)^2)$ normalized error on a disk there relative to the original fit. Subtract the original fit in the convolution and sum using rapid decay. This proves (22).

Choose a real even smooth low-pass multiplier $\chi$, equal to one near zero and zero outside a disk, and write $P_s=\chi(sD_x)$. For dyadic $N=2^m\ge2$ put
$$
 h^\sharp=h-P_Nh=(h-P_1h)+\sum_{j=0}^{m-1} h_{2^j},\qquad
 h_s=(P_s-P_{2s})h .
$$
The first term is bounded by integrating the estimate $|h(x)-h(y)|\le C(1+|x-y|)$ against the absolute kernel of $P_1$ and using its signed integral one. By (22), including differentiated multipliers,
$$
 \|h_s\|_\infty+s\|\nabla h_s\|_\infty\le C,\qquad
 h_s=\operatorname{div} b_s,\quad \|b_s\|_\infty\le Cs .              \tag{23}
$$
The latter uses the annular symbol $-i\xi/|\xi|^2$ times the band multiplier, with an outer factor $s$. Also
$$
 \|\nabla P_N h\|_\infty\le C/N,\qquad
 \|h^\sharp\|_\infty\le C(1+\log N).                                 \tag{24}
$$
Indeed $\nabla P_M h\to0$ uniformly by (16), extended to the interpolants by local bounds. For example on successive doubled disks the mean constants differ by $O((2^j M)^{1-\delta})$ and the differentiated kernel has zero integral and rapid decay. Telescope the derivative bounds in (23). On each triangle $h^\sharp$ has bounded gradient. Midpoint values are taken using the common traces for the midpoint corrector.

## 6. Testing the bands against low energies

Take $0<k\ll1$, $N$ dyadic with $(2k)^{-1}< N\le k^{-1}$. From now on a subscript $2$ alone on a norm means the global unnormalized $L^2$ or $\ell^2$ norm. In this section $v$ is a unit vector of the graph spectral subspace below $C_0 k^2$, $V$ its lift. Thus
$$
 \|Dv\|_2+\|\nabla_h V\|_2+\|V-v^{\rm pc}\|_2\le C k,\quad
 \|Lv\|_2\le C k^2,\quad \|V\|_2\le C,                               \tag{25}
$$
where $v^{\rm pc}$ is constant on each tile and the norms use counting or area as appropriate. These follow from (6) and local differences. A smooth function $u$ of unit $L^2$ norm with Fourier support in $|\xi|\le C_1 k$ satisfies $\|\nabla^j u\|_2\le C_j k^j$. These bounds also hold for local suprema of the absolute derivatives on unit neighborhoods, or neighborhoods of radius $C/k$. Indeed reproduce $u$ by a Schwartz kernel at scale $1/k$ equal to one in frequency on the support, take the local supremum of the differentiated kernel and use Young's inequality. Consequently squared suprema over unit triangles sum to $O(k^{2j})$.

### 6.1. Counting mass

For $G\in H^1(\mathbb R^2)$,
$$
 \left|\langle JG,v\rangle-\rho\int G V\right|
                 \le C\left(\|\nabla G\|_2+k\|G\|_2\right).           \tag{26}
$$
To prove this use the density $\mu=1/|T|$ on $T$. First replace $v^{\rm pc}$ in $\int\mu G v^{\rm pc}$ by $V^c$ from (8), at cost $Ck\|G\|_2$, and make the same replacement of $V$ on the right. For an integrable $W$ with integrable first derivatives,
$$
                       \left|\int(\mu-\rho) W\right|\le C\|\nabla W\|_1.
$$
Indeed telescope the averages of $\mu$ over nested levels from unit cells upwards. Consecutive differences have zero integral on the larger cells of leg $\phi\ell$ and supremum $O(\ell^{-4})$ by (3). Subtract the mean of $W$ there and apply the $L^1$ Poincaré inequality. The costs sum as $\sum_n\phi^{-3n}$. The last remainder tends to zero in supremum norm. Apply this to $G V^c$ to get (26).

For any corrector band and smooth $u$ as above,
$$
                 |\langle J(h_s u),v\rangle|
                         \le C(s^{-1}+k+ks).                         \tag{27}
$$
Use (26), (23), replace $V$ by $V^c$ and integrate the divergence in (23) against $uV^c$. All bounds are global by Cauchy–Schwarz. Thus the sum over $1\le s<N$ dyadic is bounded. The same conclusions hold for fixed multiples of the norm bounds on $u$ and for derivatives divided by the corresponding powers of $k$.

### 6.2. The gradient test

For $B=I$ or $M$ and a scalar $u$ with these same bounds we claim
$$
                \left|\int h^\sharp u B\nabla_h V\right|\le C k .     \tag{28}
$$
A direct use of (24) would lose a logarithm. We prove a summable estimate for a single $h_s$. Put
$$
                 t=(s/k)^{1/2},\qquad m=(t/k)^{1/2}.
$$
For $ks$ bounded away from zero the direct estimate $C k$ suffices as there are only boundedly many such dyadic scales. For the rest take $ks$ smaller than a fixed constant so $m/t$ is sufficiently large. Partition the plane into squares $Q$ of side $t$.

Write $Z_p$ for the lift of $H_p$. There exist slopes $p_Q$ with
$$
 \begin{split}
 \left(\sum_Q t^2|p_Q|^2\right)^{1/2}&\le C k,\\
 \left(\sum_Q\|\nabla_h(V-Z_{p_Q})\|_{L^2(Q)}^2\right)^{1/2}
       &\le C k\big((t/m)^\alpha+km\big).                            \tag{29}
 \end{split}
$$
To check this without paying for multiplicity of the larger disks, first partition into squares of side $m$, assigning each $Q$ by its center. On each large square use a concentric disk of radius $10m$. Subtract from $v$ the solution $z$ of $Lz=Lv$ on that disk with zero exterior. Testing and Poincaré give $\|Dz\|_{\ell^2}\le Cm\|Lv\|_{\ell^2(\text{disk})}$. These squared costs sum to $O(m^2k^4)$ by bounded overlap. For the harmonic remainder apply (18) at the center of each assigned $Q$ from radius $4m$ to a fixed multiple of $t$. More explicitly, if $A$ denotes the unnormalized gradient norm of the harmonic remainder on the larger disk with a unit collar, then $|p_Q|\le CA/m$ and its normalized error in the lifted gradient on $Q$ is at most $C(t/m)^\alpha A/m$. Summing the squares with weights $t^2$ costs at most a constant times that gradient norm squared per large square. The subtracted solution itself is counted only on the assigned small squares with bounded collars. This proves (29).

For either $B$ we have a constant matrix $B_0$ equal to $I$ or $aI$, respectively, such that
$$
     \left|\operatorname{avg}_Q h_s B\nabla_h Z_p\right|
               \le C |p|\big(s/t+s^{-\delta/2}+s^{-1/2}\big).         \tag{30}
$$
Indeed $B\nabla_h Z_p$ is bounded by $C|p|$ pointwise. For $B=I$ its difference from $B_0p$ is the broken gradient of a corrector, and for $B=M$ it is $-K$ times the gradient of the conjugate corrector. The average of either difference on any square of side $l\ge1$ is $O(l^{-\delta}|p|)$, as follows. By (16) on all disks and the local bounds, the supremum of the deviation from a suitable constant on the square is $O(l^{1-\delta}|p|)$ for the corresponding corrector. To see this compare the mean on a containing disk with the means on concentric dyadically smaller disks about each point, using a common larger disk for the first comparison and bounded local variation at the end. Integrate the gradient over the square. Interior whole-side jumps of the broken function have zero integral, and the cut sides at the boundary are $O(l)$ in number with bounded jumps per unit slope. The outer boundary uses the supremum estimate after subtracting the constant. The argument also follows for sides on tile edges by taking generic translated squares and passing to the limit.

Partition $Q$ into equal squares of side comparable to $\sqrt s$, freezing $h_s$ on each with error $O(s^{-1/2})$. Apply the average estimate to the difference from $B_0p$ on these squares. For the constant part use $|\operatorname{avg}_Q h_s|\le Cs/t$ by (23). This proves (30).

Replace $u$ by its square means at cost $Ckt$ in $L^2$ by Poincaré. Apply (29) and then (30), using Cauchy–Schwarz over $Q$. The integral for a single band is bounded by
$$
       C k\left(kt+(t/m)^\alpha+km+s/t+s^{-\delta/2}+s^{-1/2}\right).
$$
Indeed $kt=s/t=(ks)^{1/2}$, $km=t/m=(ks)^{1/4}$ and the last two powers of $s$ are negative. Their dyadic sums are uniformly bounded. The term $h-P_1h$ is bounded, so (25) completes (28).

## 7. Proof of the operator estimate

Take $u,v$ as in §6. With standard basis $e_i$, let
$$
 h_i=Z_{e_i}-x_i,\qquad \sigma_i=S_{e_i}-(Kae_i)\cdot x .
$$
They satisfy the exact relation
$$
            M\nabla_h Z_{e_i}=a e_i-K\nabla\sigma_i .                 \tag{31}
$$
Write $u_i=\partial_i u$. Introduce the midpoint trial function $Y$ by interpolating
$$
                       u+\sum_i h_i^\sharp u_i
$$
at the three side midpoints of each triangle. Let $f=\bar Y$. We claim the following estimate for the correction tested at low energy.
$$
                       |\langle f-Ju,v\rangle|\le C k .              \tag{32}
$$
Indeed replacing the midpoint averages by triangle integrals divided by area costs $O(k)$ in $\ell^2$. For $u$ use its first derivative. For the product use the bounded within-tile gradient of $h_i^\sharp$, its $O(1+\log N)$ size and the local supremum bounds on the derivatives of $u$. In the triangle integrals, the bounded part $h_i-P_1 h_i$ costs $O(k)$ and the bands cost $O(k)$ in pairing by summing (27) for $u_i/k$. This proves (32) also with $v$ replaced by $Lv/(C_0 k^2)$ by the spectral cutoff.

In the broken gradient norm the product expansion is
$$
 \nabla_h Y=\sum_i\left(u_i\nabla_h Z_{e_i}+h_i^\sharp\nabla u_i\right)
                              +O_{L^2}(k^2).                        \tag{33}
$$
To verify it, first interpolate $u$ alone, with gradient error $O_{L^2}(k^2)$ by affine exactness. In a product $h_i^\sharp u_i$, freeze $u_i$ at the centroid. The interpolated gradient of $h_i^\sharp$ differs from $\nabla_h h_i$ by $O(1/N)$ by (24) and the affine property of $h_i$ on each tile. For the part with $u_i-u_i(g_T)$ freeze $h_i^\sharp$ at the centroid, at cost bounded per tile by $C\sup_T|\nabla u_i|$ in gradient, using the bounded interpolation matrices and the unit mesh. The affine interpolation error for $u_i$ costs additionally $C(1+\log N)\sup_T|\nabla^2u_i|$. Unfreezing in the target expression has the same error bounds. These errors sum in squared norm as asserted. Exactly the same product argument for ordinary continuous vertex interpolation $I_c$ gives
$$
 \nabla I_c(\sigma_i^\sharp u_i)
     = u_i\nabla\sigma_i+\sigma_i^\sharp\nabla u_i+O_{L^2}(k^2).       \tag{34}
$$

For every continuous piecewise affine $w$ of finite $H^1$ norm,
$\int K\nabla w\cdot\nabla_h V=0$. Normal components match across the sides and midpoint jumps integrate to zero. One may first use finitely supported nodal data and then use density, since the mesh has unit scale. Apply this with (34). Using (6), (25), (31) and (33),
$$
 \begin{split}
 \langle Lf,v\rangle
   ={}&a\int\nabla u\cdot\nabla_h V\\
      &+\sum_i\int (h_i^\sharp M\nabla u_i+
                       \sigma_i^\sharp K\nabla u_i)\cdot\nabla_h V + O(k^3)\\
   ={}&-a\int(\Delta_{\mathbb R^2}u)V+O(k^3)
    =\langle J A_0u,v\rangle+O(k^3).
 \end{split}                                                        \tag{35}
$$
For the second line's correction terms use (28) componentwise on the second derivatives divided by $k^2$. In the term with $M$ use its symmetry to move it onto $\nabla_h V$, and in the term with $K$ use that it is constant. For the integration by parts in the leading term subtract the normal derivative at the midpoint on each jump. The error is bounded by $C(\sum_T\sup_T|\nabla^2u|^2)^{1/2}\|\nabla_h V\|_2=O(k^3)$. The last equality uses (26) with $G=A_0u$. Integrations at infinity follow by $L^2$ approximation, or summation with cutoffs. Finally (32) tested against $Lv$ replaces $f$ by $Ju$ with error $O(k^3)$. This proves (2).

## 8. Spectral transfer and densities

### 8.1. Transfer in both directions

Let $I$ be any closed subinterval of $[0,k^2]$ and $I^+$ its closed $D k^3$ neighborhood intersected with $[0,\infty)$, where $D$ is a sufficiently large fixed constant. For $P_g(B)=\mathbf{1}_B(L)$ and $P_c(B)=\mathbf{1}_B(A_0)$ there is a uniform $c>0$ such that
$$
 \begin{array}{ll}
 \|P_g(I^+)Ju\|_2\ge c\|u\|_2, &u\in\operatorname{ran} P_c(I),\\
 \|P_c(I^+)J^*v\|_2\ge c\|v\|_2, &v\in\operatorname{ran} P_g(I).
 \end{array}                                                        \tag{36}
$$
First enlarge the target to $[0,M_0 k^2]$ with $M_0$ fixed and large. For a unit continuum input, the piecewise constant extension of $Ju$ is within $Ck$ of $u$ in $L^2$ by tile Poincaré. Hence $\|Ju\|_{\ell^2}$ is bounded below. Also $\|D Ju\|_2\le Ck$ by the derivative bounds on neighboring triangles. The part above $M_0 k^2$ has norm at most $C/\sqrt{M_0}$. For a unit graph input use the test $V^c$ in (8). We have $\|V^c\|_2\le C$, $\|\nabla V^c\|_2\le C k$ and $\|J V^c-v\|_2\le C k$ by (25). Projecting $V^c$ to the enlarged continuum range costs at most $C/\sqrt{M_0}$ in norm. As $J$ is bounded by the minimum area bound, the pairing with $J^*v$ remains bounded below.

Within these enlarged targets split the complement of $I^+$ into the parts above and below. Each discarded operator block has norm at most $C(M_0)/D$ by (2) or its adjoint. For example for the upper part the block $X$ solves $T X-X S=B$ with the restricted output operator $T$ above the input $S$ by a distance at least $D k^3$, and $\|B\|\le C(M_0) k^3$. Integrating $e^{-tT} B e^{tS}$ over $t>0$ gives $X$ and the asserted bound. The lower part reverses signs. Choose $M_0$ first, then $D$, and take $k$ sufficiently small. This proves (36). In particular every positive-length interval in $[0,\infty)$ has a nonzero spectral projection, so shrinking intervals in (36) already proves the distance estimate, independently of density limits.

### 8.2. Dimension per unit area

We supply the passage to densities to avoid an inference from finite-volume spectral pictures. Let $Q_b$ be a square of side $b$ centered at zero and $X_b$ multiplication by its indicator, using centroids on the graph. For bounded intervals $B$ whose boundary has zero density-of-states mass on the side considered, put $P=P_c(B)$ or $P_g(B)$. Then
$$
 b^{-2}\operatorname{Tr}(P X_b P)\longrightarrow d(B),\qquad
 \|(1-X_b)P X_b\|_{\rm HS}^2=o(b^2),                                \tag{37}
$$
where
$$
 d_c(B)=\frac{\rho}{4\pi a}|B\cap[0,\infty)|,\qquad d_g(B)=\rho\nu(B).
$$
For the continuum the first assertion is Fourier area divided by $(2\pi)^2$, and the second follows by dominated convergence using the square-integrable convolution kernel and the vanishing relative boundary area for each fixed displacement.

For the graph we explain the existence statement as well. For a polynomial in $L$ the diagonal at a site is determined by a fixed-radius patch, and is invariant under rigid motions. The average per area on large squares converges. To see this, partition into level-$n$ cells with fixed $n$, discarding partial cells at the outer boundary. Inside a cell set the diagonal contribution to zero within the polynomial range of its boundary, costing $O(\phi^{-n})$ per area uniformly. The retained cell sums depend only on shape, since reflection or rotation gives the same sum. The area fractions of these two shapes converge to the normalized weights $1,\phi^2$ by first grouping in level-$m$ parents for $m>n$ and using the two eigenvalues of the count matrix as $m-n\to\infty$. In that argument take the square large first, bounding the omitted boundary by $O(\phi^m/b)$ for fixed $m$. Let $n\to\infty$ to obtain the polynomial limit. By (3), positivity and polynomial approximation on $[0,6]$, this defines the per-tile probability measure $\nu$. This agrees with finite-volume counting limits since for fixed polynomials only a boundary collar changes. The first assertion of (37) follows by weak convergence at continuity sets. For the second approximate $\mathbf{1}_B$ by a polynomial in $L^2(\nu)$ to arbitrary accuracy. The normalized squared Hilbert–Schmidt error with $X_b$ on the right tends to $\rho$ times the squared approximation error, again by continuity of the endpoints. The polynomial has finite propagation and contributes only $O(b)$ to the squared cross-boundary norm. This proves (37). There is no atom at zero since a square-summable null vector would be constant on the connected infinite graph. Reflection handles six as well.

For each fixed $0<\lambda<1$ the number of eigenvalues of $P X_b P$ exceeding $\lambda$ is $b^2 d(B)+o(b^2)$. Indeed its eigenvalues lie in $[0,1]$ and the sum of $x(1-x)$ over them equals the squared cross-boundary norm in (37), by the projection identity. The error in replacing $x$ by $\mathbf{1}_{x>\lambda}$ is bounded by a constant times $x(1-x)$.

Apply this to a source projection $P$ in (36) and the target $P'$ on the other side. Denote the transfer map by $J_0$ ($J$ or $J^*$). On the span of source concentration eigenvectors above $1-\epsilon$ the norm outside the square is at most $\sqrt\epsilon$ times the norm. Both transfer maps have bounded spatial range, so replacing $P'J_0$ by $P' X_{b+C}J_0$ loses at most $\|J_0\|\sqrt\epsilon$ there. Choose $\epsilon$ so the lower bound remains $c/2$. The image under $J_0$ has the same dimension and $P'X_{b+C}$ is bounded below there by $c/(2\|J_0\|)$. Its squared nonzero singular values are the nonzero eigenvalues of $P' X_{b+C} P'$. Min–max at a strictly smaller fixed threshold and (37) give
$$
                  d_c(I)\le d_g(I^+),\qquad d_g(I)\le d_c(I^+)        \tag{38}
$$
whenever the relevant sets are continuity sets.

Take $I=[0,t]$ at graph continuity points and $k^2=t$ for the upper bound. For the lower bound use continuum source $[0,t-Dt^{3/2}]$ with the same $k$ and target $[0,t]$ at those points. Dividing by $\rho$ gives
$$
            \left|\nu([0,t])-\frac{t}{4\pi a}\right|\le C t^{3/2}.
$$
Approaching any $t$ from either side gives this estimate also for both endpoint conventions, including at atoms. Subtraction gives (1) and reflection gives the other layer. Any open interval disjoint from the spectrum has zero mass, which completes the proof.

## 9. Scope

The comparison also limits each individual atom in a depth-$r$ layer to $O(r^{3/2})$. It leaves open the behavior on much shorter intervals. For instance the distribution assigning mass $j^{-2}-(j+1)^{-2}$ at $j^{-2}$ for $j\ge1$ has cumulative mass $t+O(t^{3/2})$ at zero by telescoping, yet its support has empty interior. This example concerns only the logical force of a remainder estimate. Whether the graph itself has even one gap-free edge neighborhood remains open here.

