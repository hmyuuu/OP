# Mesoscopic entropy and a joint spectral limit for the Wilson SU(2) measure

**PC-003719 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and scales

We give a quantitative Gaussian approximation to the **whole tree-gauge link record**, conditionally in mean relative entropy, and compute a joint energy and momentum limit for a **single unflowed plaquette**. The approximation is local in physical units even when the underlying torus grows without bound. The sampled gauge configuration comes from the pure Wilson action throughout. We give the estimates also for fixed dimension $d\ge2$ when the argument is identical. The spectral result is in $d=3$.

Identify $SU(2)$ with unit quaternions, so that $\operatorname{Re}q=\tfrac12\operatorname{Tr}q$ in the defining representation. Write $a(q)=1-\operatorname{Re}q=|q-1|^2/2$. On a rectangular periodic lattice with even side lengths $N_i$, $V=\prod N_i$, take one link per positive bond, inverse on reversal, and the probability
$$
 d\mu=Z^{-1}\exp\left[-\beta\sum_p a(U_p)\right]\prod_e dH(U_e).
$$
Here $H$ is Haar probability, $U_p$ is the ordered boundary product, and each geometric plaquette is counted once. Constants below may depend on $d$. Logs are natural. Throughout, $\beta$ is sufficiently large.

### Theorem 1. Conditional relative entropy on growing cubes

Use integers
$$
 \log\beta\le L,\quad 1\le r\le L/8,\qquad
 L^3 r\le\sqrt\beta,\qquad \min_i N_i\ge 8L.                    \tag{1}
$$
A cube $W$ has $r$ **vertices** per side. Its axial tree goes from the lower corner to each vertex in coordinate order $1,\ldots,d$. For a vertex $v$ let $g_v$ be its root-to-vertex product. Form the record on the non-tree bonds
$$
 A_W(e)=\sqrt\beta\,\log(g_v U_{vw}g_w^{-1}),\qquad e=(v,w),
$$
using the principal logarithm in the imaginary quaternions, with any convention on the Haar-null cut. The record changes by a common rotation under gauge transformations. Consequently its simultaneous conjugacy class is gauge invariant.

Write $D$ for lattice exterior differentiation from bonds to faces, with forward differences, and $P$ for the orthogonal projection in $\ell^2$ onto the closure of the curls on $\mathbb Z^d$. Use three independent centered Gaussian face fields of covariance $P$, collectively $F$. Restrict to the internal faces of $W$, solve $D A=F|_W$ with tree values zero, and call the resulting record law $G_W$. This is the **infinite lattice** reference, with no artificial boundary at $W$. Its definition is justified in §2.

Let $Y$ be any observation of the links with both endpoints at periodic sup distance at least $3L$ from $W$, including the entire collection. With $\mathcal H$ denoting relative entropy,
$$
 \boxed{\quad
 \mathcal H(\mathcal L(A_W,Y)\mid G_W\otimes\mathcal L(Y))
 =\mathbb E\,\mathcal H(\mathcal L(A_W\mid Y)\mid G_W)
 \le C_d\,r^d\,\frac{\log\beta}{L}.\quad}                       \tag{2}
$$
Here $\mathcal H(\eta\mid\gamma)=\int\log(d\eta/d\gamma)\,d\eta$ for $\eta\ll\gamma$, and $+\infty$ otherwise. The expectation over exteriors matters. There is no assertion for an arbitrary prescribed boundary. For $k$ such cubes at pairwise distance at least $3L$, and observations remote from all of them, the bound against the product of the $k$ Gaussian records and the exterior law is $k$ times the right side, by the chain rule.

For $L=\lfloor\beta^{1/6}r^{-1/3}\rfloor$ in the admissible range, (2) costs
$O_d(r^{d+1/3}\beta^{-1/6}\log\beta)$. In three dimensions this tends to zero for $r=O(\beta^u)$, $0\le u<1/20$. Total variation tends to zero by Pinsker's inequality. This includes the full growing-dimensional vector, hence every uniformly bounded gauge-invariant statistic of Wilson words contained in the cube, with the Gaussian comparison performed by exponentiating the Gaussian tree record divided by $\sqrt\beta$. The same bound holds in weak limits of these periodic measures at fixed $\beta$. One first takes finite exterior observations of link coordinates and uses lower semicontinuity of entropy, then increases the exterior. The cut remains null since every fixed finite link marginal has density bounded by a constant depending only on the set and $\beta$, by conditioning on its complement.

### Theorem 2. Local products and the ultraviolet limit

In $d=3$ take $\min N_i\ge 8\lceil\beta^{1/6}\rceil$ and set
$$
 L_0=\lfloor\beta^{1/6}\rfloor,\qquad
 \epsilon_\beta=(\log\beta/L_0)^{1/2},\qquad X_p=\beta a(U_p).
$$
For each fixed $n$, take $n$ faces with base sites separated by at least 3 in sup norm, contained with all their vertices in a cube of side $L_0/4$ or smaller. For $n=1$ there is no separation condition. Uniformly in this placement,
$$
 \left|\mathbb E\prod_{j=1}^n X_{p_j}
      -\mathbb E\prod_{j=1}^n \tfrac12|F_{p_j}|^2\right|
 \le C_n\epsilon_\beta.                                          \tag{3}
$$
The bound also holds when each factor is centered at its own expectation. It is independent of the diameter within the stated range.

Identify face normals $1,2,3$ with oriented faces $23,31,12$. Let $h\to\infty$, $h^{3n}\epsilon_\beta\to0$, $n\ge2$, and $x_j/h\to z_j$ with distinct $z_j\in\mathbb R^3$. Then
$$
 h^{3n}\mathbb E\prod_j(X_{x_j,i_j}-\mathbb EX_{x_j,i_j})
 \longrightarrow
 \mathbb E_{\rm Wick}\prod_j \tfrac12{:}|B_{i_j}(z_j)|^2{:}.       \tag{4}
$$
The right side is a finite pairing rule. Each insertion has two legs of the same color, summed over three colors, and a factor $1/2$. Pair only different insertions and equal colors, using
$$
 K_{ij}(z)=\partial_i\partial_j\frac1{4\pi |z|}
   =\frac{3z_i z_j-\delta_{ij}|z|^2}{4\pi |z|^5},\quad z\ne0.
$$
For every fixed order one can use the same $h=\log\beta$. For the centered sum of all three orientations the limiting two-point function is $9/(16\pi^2 |z|^6)$. Equation (4) specifies no contact terms. Section 7 also gives a smeared, reflection-positive Gaussian limit for bounded invariant observables.

### Theorem 3. Joint spectral asymptotics

Use a spatial $N_1\times N_2$ torus as in Theorem 2 and the infinite-time ground state. Denote the joint spectral measure of the vacuum-centered **spatial** $X_{0,3}$ applied to the vacuum by $\nu_\beta(dE,dk)$, with lattice energy $E\ge0$ and momentum represented in $[-\pi,\pi)^2$. The dependence on spatial size is suppressed. If
$$
 h\to\infty,\qquad h^6\epsilon_\beta\to0
 \quad\text{in particular for } h=\beta^u,\ 0<u<1/72,
$$
then
$$
 \boxed{\quad \sigma_h=h^6\big((E,k)\mapsto(hE,hk)\big)_*\nu_\beta
 \ \longrightarrow\ \tfrac32\,\rho*\rho,\qquad
 \rho(ds,dp)=\delta_{|p|}(ds)\frac{|p|\,d^2p}{2(2\pi)^2}.\quad}     \tag{5}
$$
Convergence is weak for finite measures after multiplication by $e^{-ts}$ for every $t>0$. It gives convergence on bounded energy intervals with no momentum restriction and on continuity sets therein. In particular for $A>0$
$$
 h^6\nu_\beta([0,A/h]\times[-\pi,\pi)^2)
       \longrightarrow \frac{A^6}{1920\pi^2}.                     \tag{6}
$$
Section 8.3 gives the explicit joint density. The limit has support in $s\ge |p|$ and gives positive weight to every nonempty open subset of $s>|p|$. Thus (5) distinguishes energy and momentum windows even at the same energy.

The same spectral assertions hold for the positive-time correlations of any thermodynamic subsequential limit of these ground states at each $\beta$, as specified in §8.4.

### Relation to the card

In the convention $\beta=4/(a_{\rm lat}g_3^2)$ with $g_3^2>0$ fixed, the allowed $h a_{\rm lat}$ tends to zero, and a positive rescaled energy $s$ probes physical energy $s/(h a_{\rm lat})$ tending to infinity. The volume may diverge arbitrarily rapidly. This is a simultaneous ultraviolet and volume estimate, with **no** fixed-positive-distance interacting limit implied.

## 2. Finite and infinite Gaussian curls

On a rectangular vertex box $B$, take only internal bonds and faces. Write $D_B$ for the curl and $S_B=\operatorname{im}D_B$, using counting inner products. One color is understood in linear algebra unless indicated. A curl-free bond field is a gradient by path independence, since backtracks and adjacent coordinate exchanges reduce any closed path in a rectangle. Thus in any spanning-tree gauge, $D_B$ is an isomorphism from the free coordinates to $S_B$. If the lengths are $m_i$ and $v=\prod m_i$, then
$$
 b_B=\dim S_B=\#\text{bonds}-v+1=(d-1)v-\sum_i v/m_i+1 .
$$
Write $P_B$ for the orthogonal projection onto $S_B$. The law on tree-zero bond fields with density $J_B^{-1}e^{-Q_B(x)}\,dx$, $Q_B=\|D_Bx\|^2/2$, has curl a standard Gaussian on $S_B$ per color. Here and below $J_B$ integrates all three colors. The dependence of the free coordinates on the chosen tree is implicit. No determinant evaluation is needed.

Restriction of an infinite curl, also of any element of its closed span, lies in $S_B$. For the random $F$ this follows in variance by testing $S_B^\perp$ extended by zero. For restriction $R_B$, $C_B=R_B P R_B^*\le P_B$. In Fourier variables $D$ is exterior multiplication on one-forms by $v_j(\theta)=e^{i\theta_j}-1$. Its range has rank $d-1$ off the origin. The projection onto this fiber range is $P$ by Fourier isometry, for instance by first inverting away from zero. Symmetry makes each face diagonal $2/d$. Thus for lengths in $[L,2L]$
$$
 0\le \operatorname{tr}(P_B-C_B)= b_B-\tfrac2d
          \sum_{i<j}v(1-1/m_i)(1-1/m_j)\le C_d v/L .             \tag{7}
$$

We need a uniform lower eigenvalue on local curl spaces, including near their boundary. For any cube $W$ with $r\ge2$,
$$
 C_W\ge c_d P_W .                                                  \tag{8}
$$
Indeed, any $f\in S_W$ has a primitive $a$ with $\|a\|\le C_d r\|f\|$. To see this, on the path with $r$ vertices diagonalize the forward difference by its singular vectors. The vertex basis consists of the constant and cosines $\cos(\pi k(j+1/2)/r)$, $1\le k<r$, $0\le j<r$, normalized. The normalized differences give the bond basis with singular values $2\sin(\pi k/(2r))$. Tensorizing, a form component uses the bond basis in its indicated directions, vertex basis elsewhere. In a fixed multi-index only the directions of nonzero frequency may occur as form indices. The differential there is exterior multiplication by the singular-value vector. Its nonzero singular values are the length of that vector, at least $2/r$, by rotating it to a coordinate axis. This proves the primitive estimate.

Reflect $a$ to the lattice by folding each integer axis back and forth along $[0,r-1]$ with period $2(r-1)$, using the orientation sign of each mapped edge. Each square maps to an oriented square, so the reflected curl is the corresponding reflection of $f$. Multiply each reflected positive edge by a scalar cutoff at its starting vertex, equal to one on $W$, vanishing at distance $r$ or more, with adjacent differences at most $1/r$. On each face, subtracting the common cutoff at the base leaves errors bounded by $C/r$ times the sum of its four bond magnitudes. Each original cell has bounded multiplicity in this enlarged region. The resulting compactly supported curl $f'$ equals $f$ on $W$ and has norm at most $C_d\|f\|$. Hence
$\|f\|^2=\langle P R_W^*f,f'\rangle\le C_d\|P R_W^*f\|\|f\|$, proving (8). The $r=1$ assertion is empty.

## 3. A uniform local bound and the choice of trees

### 3.1. A one-face estimate

Uniformly under (1),
$$
 \mathbb E_\mu e^{2^{1-d}\beta a(U_p)}\le C_d .                          \tag{9}
$$
Here is a proof using only even tori. Condition on all tangential links on two opposite parallel site planes. No plaquette couples the two open halves, and the conditional laws are reflected copies, because reversal inverts a link and reversal of the face leaves its real trace unchanged. Thus Cauchy–Schwarz bounds the absolute expectation of a product of half-dependent factors by the geometric mean of the expectations obtained by copying each half across the planes. Factors may use the common tangential links.

For a unit $d$-cube $c$ use $f_c=\exp(\beta 2^{1-d}\sum_{p\subset c}a(U_p))$. Each face is counted $2^{d-2}$ times in the full product. The dissemination estimate is
$$
 \mathbb E f_c \le (\mathbb E\prod_{c'} f_{c'})^{1/V}.
$$
For completeness divide every $f_c$ by the right side. Maximize the expected product over subsets of cubes. The empty and full subsets have value one. At any maximizing subset both reflected copies for any such bisection also maximize, by the preceding inequality. If a nonempty maximizer exists, take a longest consecutive occupied run in a coordinate row among maximizers. Bisect at its end and copy the side containing the run, or its last half-period if longer. If the maximum run had been shorter than a period, the copy would have increased it. This forces a whole row in some maximizer. Now maximize a run of whole rows in direction two and repeat, then whole rectangles, up to the full torus. This proves the estimate. In particular the normalizing expectation before taking the root is $Z(\beta/2)/Z(\beta)$ with all faces included.

A tree change of variables keeps the tree links and replaces other links by their root-based values. Conditional on the tree, the latter coordinates have product Haar measure under the original Haar reference. With a spanning tree on the torus impose $|U_e-1|\le\beta^{-1/2}$ on every remaining link in that gauge. The triangle inequality for products and small-ball Haar volume give
$$
 Z(\beta)\ge e^{-C_d V}\beta^{-3((d-1)V+1)/2}.
$$
For $Z(\beta/2)$ cut to the full open rectangle, discard wrap terms and use its axial tree. Keep a family of $b_B$ faces as follows. For direction $j$, an edge based at $x$ is non-tree exactly when some $x_i>0$ for $i>j$. Take the largest such $i$, and use the $ij$ face joining this $j$-edge to the preceding one at $x-e_i$. The two $i$-edges are tree edges. These are distinct faces. The ratios of successive $j$-links along this recursion are independent Haar variables by triangularity. Each costs at most $C_d\beta^{-3/2}$, by integration of $e^{-\beta a(q)/2}$ on the three-sphere. Thus $V^{-1}\log[Z(\beta/2)/Z(\beta)]\le C_d(1+\sum_i(\log\beta)/N_i)$. This proves (9) since the cube weight dominates the contribution from any single face. In particular, for every fixed finite $s\ge1$,
$$
 \|\sqrt\beta\,|U_p-1|\|_{L^s(\mu)}\le C_{d,s}.                    \tag{10}
$$

### 3.2. A tree respecting the small windows

Partition each periodic axis into intervals with lengths in $[L,2L]$, for instance equalizing the lengths with $\lfloor N_i/L\rfloor$ pieces, then take products. These disjoint **vertex** boxes are denoted by $B$. Within each interval cut successive pieces of length $r$, leaving at most one shorter last piece. Take the axial tree in each resulting cell and join their lower corners by the axial tree of the cell grid. A step of that tree is the straight line from one corner to the next. All but its last bond already belong to the first cell tree. Adding the last bonds gives a spanning tree in $B$ by contraction of the cell trees. In particular, restricting to any full cell gives exactly its own axial tree.

For each bond in $B$ the fundamental loop formed with the two root paths has a filling by at most
$$
 M_e=C_d r\quad\text{within a cell},\qquad
 M_e=C_d Lr\quad\text{between cells}.                               \tag{11}
$$
Here a filling means adjacent coordinate interchanges and cancellation of inverse pairs, counting one square per unit interchange. Within a cell, move the extra step back past the later coordinates. Between neighboring cells, the two cell-corner paths differ by the coarse analogue of this operation. Moving one coarse step of length at most $r$ past later segments of total length at most $2dL$ costs at most $2dLr$ unit interchanges. The two routes from the earlier corner to the head of the bond, one via the local tail and the other via the next corner, are positive coordinate paths of length at most $2dr$. Sorting them costs $O_d(r^2)$. These operations remain inside $B$. A face meeting more than one cell has all its bonds bounded by the larger estimate. Such faces number at most $C_d |B|/r$, by counting the cuts.

Take $x_e=\sqrt\beta\log U_e^{\rm tree}$ on free bonds and zero on tree bonds. A unit interchange changes a path product by norm $|U_p-1|$, since all other factors are unitary. Also $|\log q|\le(\pi/2)|q-1|$. Consequently
$$
 \|x_e\|_{L^s(\mu)}\le C_{d,s}M_e .                                  \tag{12}
$$
For the Gaussian tree law of §2, each coordinate is the signed sum of the corresponding curl along the filling. The variance is at most $M_e^2$, since the curl projection has norm one and the coefficient vector has $\ell^1$-norm at most $M_e$. This deliberately allows repeated faces. The resulting $L^s$ bound of the form (12) also holds after any centered Gaussian tilt by a nonnegative quadratic penalty, because covariance decreases.

## 4. A relative entropy estimate for the full lattice

Let $\Gamma$ use independent Haar tree links, one independent Gaussian vector per box with the correlated density of §2, and independent Haar links between boxes. For precision, store the internal non-tree links as logarithms, and the tree links and joining links as group variables. The Gaussian reference can leave the logarithm chart. The actual law in these coordinates has zero density there. Joining links can either be stored unchanged or rotated at each endpoint by its box frame. The reference is the same product in either convention, by Haar invariance.

We prove
$$
 \mathcal H(\mu\mid\Gamma)\le C_d V\frac{\log\beta}{L}.              \tag{13}
$$
This notation compares laws of the stored coordinates. For an internal plaquette set $w_p=\sqrt\beta(U_p^{\rm tree}-1)$ and view $D_Bx$ as imaginary. Differentiating the ordered product of four $\exp(\pm t x_e/\sqrt\beta)$ twice and using unitarity gives, everywhere in the chart,
$$
 |w_p-(D_B x)_p|\le (2\sqrt\beta)^{-1}
                       \left(\sum_{e\subset p}|x_e|\right)^2 .      \tag{14}
$$
The estimate applies to the exponential products of arbitrary Gaussian coordinates as well. Write $\mathcal A_B=\sum_{p\subset B}|w_p|^2/2$ for the internal Wilson action. In the actual law $\|w_p\|_2\le C_d$ by (10), and in either Gaussian law above $\|(D_Bx)_p\|_2\le C_d$. Factoring the difference of squares with the controlled term first, (12)–(14) bound the expected **absolute** action error per face by
$C_d(M^2/\sqrt\beta+M^4/\beta)$ with $M$ the largest bound in (11) on that face. Thus in each of the three laws
$$
 \mathbb E|\mathcal A_B-Q_B|\le C_d |B|
 (L^2r/\sqrt\beta+L^4r^3/\beta)\le C_d|B|/L.                        \tag{15}
$$
Indeed $r^2\le L^2r,\ r^4\le L^4r^3$, and $L^4r^3/\beta\le r/L^2$. Counting the two sorts of faces separately is important here.

In scaled logarithms Haar has density $h_\beta j(x)$ on $|x|<\pi\sqrt\beta$, with
$h_\beta=(2\pi^2)^{-1}\beta^{-3/2}$ and
$j(x)=(\sin(|x|/\sqrt\beta)/(|x|/\sqrt\beta))^2$.
Write $Z_*=\prod_B h_\beta^{b_B}J_B$. Since $j\le1$ and omitted crossing actions are nonnegative,
$$
 \mathcal H(\mu\mid\Gamma)
 \le\log Z_*-\log Z+\sum_B\mathbb E_\mu(Q_B-\mathcal A_B).                   \tag{16}
$$
The log Jacobian is integrable by bounded density relative to Haar in each finite volume.

For the reverse partition bound, use the rotated convention for between-box links and require each to have distance at most $\beta^{-1/2}$ from 1. Their number is $O_d(V/L)$, so the loss in log volume is $O_d(V\log\beta/L)$. Every crossing plaquette uses only such links and internal links with an endpoint on the boundary of its box. By the product triangle inequality, the sum of crossing actions is at most
$$
 C_d V/L+\sum_B \mathcal R_B(x),\qquad
 \mathcal R_B(x)=C_d\sum_{\text{boundary bonds in }B}|x_e|^2 ,
$$
where the sum includes all internal bonds touching the boundary. Use a sufficiently large fixed constant and tilt each Gaussian by $e^{-\mathcal R_B}$, writing $\gamma_B'$ for its normalized law. The tilt costs at most $C_d|B|\log\beta/L$ in log normalization. In fact for the selected real coordinates of covariance $\Sigma$ the cost is $\tfrac12\log\det(I+2C_d\Sigma)$, at most the sum of the corresponding log diagonal terms divided by two by Hadamard's inequality. There are $O_d(|B|/L)$ coordinates, each of variance at most $C_d (Lr)^2$.

Under $\gamma_B'$ the event $E_B$ that all link logarithms have magnitude at most $\sqrt\beta$ has probability at least $1/2$ for all large $\beta$, by a Gaussian union bound $C_d L^d e^{-c_d\beta/(Lr)^2}$ for its complement. On $E_B$, $-\log j(x)\le C |x|^2/\beta$. Its sum has conditional expectation at most $C_d |B|(Lr)^2/\beta\le C_d |B|/L$. Equation (15) costs at most twice its bound under the same conditioning. Consequently
$$
 \mathbb E_{\gamma_B'}\!\left[
  1_{E_B}\exp(Q_B-\mathcal A_B)\prod_{e\ {\rm free}} j(x_e)\right]
 \ge \tfrac12\exp(-C_d|B|/L)
$$
by Jensen. Multiplying these **separate** integrals gives $\log Z\ge\log Z_*-C_d V\log\beta/L$. No good event on the full torus was assumed to have high probability. Equations (15) and (16) give (13).

## 5. Localizing the entropy

### 5.1. Two Gaussian inequalities

Let $Z$ have standard Gaussian reference $\gamma$ on a finite-dimensional Euclidean space $S$. Let $T_j:S\to H_j$ be linear, with $C_j=T_jT_j^*\ge c I$ on $H_j$ and $\sum T_j^* T_j\le m I$. For any law $\eta$ on $S$,
$$
 \sum_j \mathcal H((T_j)_*\eta\mid\mathcal N(0,C_j))
       \le (m/c)\,\mathcal H(\eta\mid\gamma).                      \tag{17}
$$
For a proof, whiten the outputs with $U_j=C_j^{-1/2}T_j$. These have orthonormal rows and $\sum U_j^*U_j\le(m/c)I$. For density $f$ relative to $\gamma$, the output density is the conditional average of $f$ over the orthogonal complement. For smooth positive bounded densities bounded away from zero with bounded derivatives, differentiation gives gradient equal to the conditional average of $U_j\nabla f$. Weighted Cauchy–Schwarz therefore bounds the sum of output Fisher informations by $\int\sum_j|U_j\nabla f|^2/f\,d\gamma$. Apply this to
$f_t(z)=\int f(e^{-t}z+\sqrt{1-e^{-2t}}w)d\gamma(w)$.
This smoothing commutes with the coisometric marginals. Its generator is $\Delta-z\cdot\nabla$, so Gaussian integration by parts gives
$-\partial_t\int f_t\log f_t\,d\gamma=\int|\nabla f_t|^2/f_t\,d\gamma$. The entropy tends to zero by bounded convergence. Integration proves (17). For finite entropy, truncate the density between $1/b$ and $b$, normalize, and smooth for a positive time tending to zero. Truncation converges in $L^1$ and entropy by dominated convergence, smoothing contracts entropy by Jensen and converges in $L^1$ by density of bounded continuous functions. Lower semicontinuity on the left gives the assertion.

A second inequality replaces the Gaussian reference. For $cI\le C\le B\le I$ on one common output space,
$$
 \mathcal H(\eta\mid\mathcal N(0,C))
 \le C_c\left(\mathcal H(\eta\mid\mathcal N(0,B))
                      +\operatorname{tr}(B-C)\right).             \tag{18}
$$
In $B$-whitened variables the log likelihood of the $B$-law against the $C$-law is at most $\tfrac12 z^* M z$, $M=B^{1/2}C^{-1}B^{1/2}-I\ge0$. Its trace is at most $c^{-1}\operatorname{tr}(B-C)$ and norm at most $c^{-1}$. At parameter $\lambda=c/2$ the Gaussian log exponential moment of the quadratic bound is $-\tfrac12\log\det(I-\lambda M)\le\lambda\operatorname{tr} M$. The entropy inequality $\lambda\mathbb E_\eta f\le\mathcal H(\eta\mid\gamma)+\log\mathbb E_\gamma e^{\lambda f}$, from Jensen, proves (18).

### 5.2. Distant observations and full cells

Use **unrotated** between-box links as coordinates in (13). Color the boxes with at most $2d+1$ colors so face-adjacent boxes differ, by greedy coloring. For a color class, condition on all bonds except those internal to its boxes. A plaquette containing internal bonds in two boxes can only join face neighbors. Thus the conditional laws of the internal blocks factor over the class. In the product reference the same blocks are unconditionally independent of their complement. Write $\mathcal E_B$ for all original links except those internal to $B$, and $\eta_B$ for the conditional law of $D_B x$ given $\mathcal E_B$. The conditional law for a single box is the same given the class complement as given $\mathcal E_B$, by that factorization. Entropy chain rule for each class and data processing give
$$
 \sum_B\mathbb E\mathcal H(\eta_B\mid\mathcal N(0,P_B))
 \le (2d+1)\mathcal H(\mu\mid\Gamma).                               \tag{19}
$$
Here the Gaussian is on the curl space, and covariance notation includes the three color copies. The original exterior variables are recoverable from the stored complementary coordinates, which is why the unrotated convention is convenient.

Apply (17) inside $B$ to the restrictions to all full cells $W$. These have disjoint face sets, so $m=1$. Their reference covariances $B_W=R_{W,B} P_B R_{W,B}^*$ dominate $C_W$, since $P_B\ge C_B$, and (8) applies on $S_W$. By (18) the sum of costs for replacing $B_W$ by $C_W$ is controlled by (7), since the restrictions are disjoint. Inverting the local tree curl maps gives the laws of the restricted tree records. In detail, the large tree path to a vertex in a cell first reaches its corner and then uses the cell tree. The free logarithms within the cell are therefore the small record conjugated by the common transport to its corner. The curl inverse returns precisely this rotated vector. For the entropy estimate on the **unrotated record** we use the following extra observation.

Retain **all tree-link coordinates inside $B$** in the conditioning for this step. Under the reference they are independent Haar and independent of the Gaussian $x$. The chain rule giving (19) remains valid with $\eta_B$ replaced by the conditional law given $\mathcal E_B$ and these tree links, since their marginal divergence is nonnegative. With the tree links fixed, the corner rotation is fixed and preserves the target covariance. Thus one may undo it exactly. Removing the extra conditioning and retaining only $Y_W$, the full exterior at distance $3L$ from $W$, decreases the mean conditional entropy by convexity. This exterior is included in $\mathcal E_B$. We have proved
$$
 \sum_{\text{full }W}
 \mathbb E\mathcal H(\mathcal L(A_W\mid Y_W)\mid G_W)
 \le C_d V\log\beta/L .
$$
There are at least $c_d V/r^d$ full cells since each axis loses less than $r$ per box. Every summand is the same by translation invariance of the **original** law, with the window and its exterior translated together. Division proves (2).

## 6. A comparison with no loss for the size of a sparse pattern

Use (13) with $r=1,L=L_0$. In this case the large tree is just axial and $M_e\le C_d L_0$ throughout. The unconditional marginal entropies of the box curls against their free Gaussian laws sum to at most (13) by the product chain rule.

For a pattern as in Theorem 2, take every translate lying within each box. There are at least $c V$ placements overall, counting the position of a specified anchor. For a placement restrict the curl to its $n$ faces. The sum of squared restriction norms on a fixed box is at most $n$ times the full squared norm, since a given face can appear at most $n$ times. For each placement its infinite covariance is bounded below by a positive constant. In fact select one boundary edge per marked face and prescribe that edge with the right sign, all other bonds zero. Its curl gives the prescribed values on the marked faces because their edge sets are disjoint. The extension has norm at most $C_d$ times the norm of the values, by boundedness of $D$. The proof of (8) now applies. This lower bound holds for the box covariance as well.

Use (17) with $m=n$, then (18). The sum of trace errors is at most $n$ times the three-color version of (7) summed over boxes. Thus, averaged over placements, the entropy of the $n$ selected linear curls $D_Bx$ against the corresponding infinite Gaussian vector is $O_n(\epsilon_\beta^2)$. The linear curls themselves need not be stationary.

For each fixed finite $s$, (12) and (14) give
$$
 \|w_p-(D_Bx)_p\|_s\le C_s L_0^2/\sqrt\beta\le C_s/L_0 .
$$
Both terms have bounded moments of every fixed order by (10). Hence replacing $|w_p|^2/2$ by $|(D_Bx)_p|^2/2$ in the product costs $O_n(1/L_0)$ in expectation by telescoping and Hölder. For the resulting polynomial $g$, use
$$
 |\eta g-\gamma g|\le
 [2(\eta g^2+\gamma g^2)]^{1/2}\mathcal H(\eta\mid\gamma)^{1/2},
$$
by factoring the density difference into the sum and difference of square roots and bounding squared Hellinger distance by entropy. Averaging and using Cauchy–Schwarz gives (3), because both the actual $X$-product and the infinite reference have translation-invariant expectations. Expanding subproducts gives the centered version. In particular $\mathbb EX_p=1+O(\epsilon_\beta)$ as each Gaussian color has variance $2/3$.

### 6.1. The off-diagonal kernel

For one color in normal coordinates the Fourier symbol of $P$ is
$$
 \widehat P_{ij}=\delta_{ij}-\overline v_i v_j/\lambda,\qquad
 \lambda=\sum_i|v_i|^2 .
$$
Indeed the curl symbol is $v\times$, with range orthogonal to $\bar v$ in the Hermitian metric. For a displacement $y/h\to z\ne0$ we show
$$
 h^3 P_{ij}(y)\to K_{ij}(z).                                      \tag{20}
$$
Take a nonzero limiting component as direction three, first positive, and write $y=(x,m)$. For the scalar inverse of $\lambda$, integrating the third frequency gives
$$
 G(x,m)=\int_{[-\pi,\pi]^2} e^{iq\cdot x}
 \frac{e^{-\omega(q)|m|}}{2\sinh\omega(q)}
 \frac{d^2q}{(2\pi)^2},\quad
 b(q)=4\sum_{\ell=1}^2\sin^2(q_\ell/2),\quad
 2(\cosh\omega-1)=b .
$$
This follows by solving the decaying one-dimensional difference equation with unit source for almost every $q$. Off the origin take the negative backward-shift-minus-identity and forward-shift-minus-identity product on $G$ prescribed by $-\bar v_i v_j$. For $m\ge2$ the two multipliers are $e^{-iq_i}-1,\ e^{iq_j}-1$ in spatial directions and $e^{\omega}-1,\ e^{-\omega}-1$ in direction three. They are $O(|q|)$. Under $q=p/h$, $h\omega(p/h)\to|p|$, and $\omega(q)\ge c|q|$ on the integration square. The scaled integrand is dominated by $C |p|e^{-c'|p|}$. The limit is $\partial_i\partial_j$ applied to the continuum inverse with integrand $e^{ip\cdot z_\perp-|p|z_3}/(2|p|)$ and measure $d^2p/(2\pi)^2$. That inverse is $1/(4\pi |z|)$, equivalently by integrating $(4\pi t)^{-3/2}e^{-|z|^2/(4t)}$ over $t>0$. For negative component use $P_{ij}(y)=P_{ji}(-y)$, and permute coordinates as needed. This proves (20) also along arbitrary sequences of rounded displacements.

By Wick's formula, centering the Gaussian quadratic factors in (3) deletes precisely all same-insertion pairs. The remaining $n$ pairs each contribute a kernel as in (20), proving (4). The $n=2$ coefficient is $3 K_{ij}(z)^2/2$. The Hessian matrix has eigenvalues $2,-1,-1$ divided by $4\pi |z|^3$, giving the stated scalar sum.

## 7. Smeared gauge-invariant observables and reflection

Take $h\to\infty$ with $h^{10/3}\beta^{-1/6}\log\beta\to0$ in the geometry of Theorem 2. This includes every fixed power below $1/20$. Use finitely many smooth compactly supported real test two-forms, in the same normal coordinates. In each of finitely many groups of tests choose one root and paths of length $O(h)$ from it to each plaquette base used in that group, all within a common cube of side $O(h)$. For a test $f$ in that group form
$$
 B_h(f)=h^{-3/2}\sum_{x,i} f_i(x/h)\,
 \operatorname{Ad}(U_{\mathrm{root}\to x})
 \sqrt\beta\,\operatorname{Im} U_{x,i}.                             \tag{21}
$$
Use bounded continuous functions of these vectors invariant under a separate simultaneous color rotation for each group. Their expectations converge to the corresponding expectations for three independent copies of the Gaussian distribution $B$ with Fourier covariance
$$
 \Pi(p)=I-pp^t/|p|^2,\qquad
 \mathbb E B^a(f)B^b(g)
 =\delta_{ab}\int\widehat f(p)^*\Pi(p)\widehat g(p)
                                    \frac{d^3p}{(2\pi)^3}.         \tag{22}
$$
Here the Fourier transform uses $e^{-ip\cdot x}$. This bounded positive form defines a random tempered distribution, for instance by applying the multiplier to isonormal white noise on $L^2$ and using the Gaussian characteristic functional on Schwartz space. It has the two-form transformation rule under Euclidean motions, including the determinant factor in normal coordinates under reflections. Its off-diagonal covariance is (20).

To prove convergence, choose the common cube of side $r\asymp h$ and apply (2) with the optimized $L$. Invariants can be evaluated in the cube tree gauge, so by total variation we may compute them in the exponentiated Gaussian record. They are bounded, which avoids assuming a moment estimate from total variation. Each Gaussian tree log has $L^s$-norm $O_s(r)$ by the within-cell filling in (11) and $P\le I$. The error per plaquette replacing $\sqrt\beta\,\operatorname{Im}U_{x,i}$ by $F_{x,i}$ is $O_s(r^2/\sqrt\beta)$ by (14). A path product is within $O_s(hr/\sqrt\beta)$ of 1 by the triangle inequality. The adjoint action is isometric and $|\operatorname{Ad}(q)y-y|\le2|q-1||y|$. Thus the $L^1$ error of the Gaussian-model sum is $O(h^{7/2}/\sqrt\beta)=o(1)$. The remaining Gaussian sums have covariance tending to (22). Indeed after $\theta=p/h$, the test transform $h^{-3}\sum_x f(x/h)e^{-ip\cdot x/h}$ converges pointwise to $\widehat f$ and is bounded by $C_M(1+|p|)^{-M}$ on $[-\pi h,\pi h]^3$ by repeated discrete summation by parts. The face projection tends to $\Pi(p)$ off zero and has norm one. This proves the assertion by dominated convergence and convergence in law.

For positive-time tests take roots and paths in the positive half-space, then reflect the **actual plaquette words and paths** to obtain the negative-time variables. A reflected oriented face may have a different corner convention. Reversing orientation changes the imaginary part's sign, and changing a corner conjugates by a path of bounded length. Equivalently apply (14) to the reflected word, obtaining the signed linear curl at a base shifted by at most one. Such shifts do not affect the Gaussian limit by the same Fourier argument. The site-plane factorization of §3 proves reflection positivity for these bounded functions before the limit and therefore after it. This gives a nonzero reflected norm. For a nonnegative nonzero $f$ in the spatial face component supported in a sufficiently small ball about positive time on the time axis, the one-color covariance $c_f$ with its reflection is positive by (20). The reflected inner product of centered squared lengths in the Gaussian law is $6c_f^2$. Bounded continuous truncations, centered again, converge in Gaussian $L^2$ and hence some already give positive reflected norm. This use of truncation is within the limit law. It does not transfer unbounded lattice moments through total variation.

These tests are local to their chosen path regions. The conclusion concerns a Gaussian ultraviolet field and its color invariants, not a construction of interacting connection orbits.

## 8. Transfer spectrum and the joint limit

### 8.1. Positive transfer and the time limit

For completeness, on spatial link configurations $u$ with product Haar probability, put $M(u)=\exp[-\frac{\beta}{2}\sum_{p\ {\rm spatial}}a(u_p)]$. The temporal convolution kernel before gauge projection is
$$
 C(u,v)=\prod_e e^{-\beta a(u_ev_e^{-1})}.
$$
Each factor is $e^{-\beta}e^{\beta u_e\cdot v_e}$ on the real unit three-sphere. Its tensor-power expansion is positive semidefinite, and the finite product is positive semidefinite. Simultaneous endpoint action preserves the kernel, so the corresponding operator commutes with the orthogonal projection $P_g$ averaging spatial vertex gauges. Integrating temporal links in one slab gives
$T=M C P_g M$, as the temporal plaquettes compare $u$ with a vertex transform of $v$. Thus $T\ge0$, is compact and self-adjoint, and has a continuous strictly positive integral kernel. This derivation uses no continuum reconstruction input.

Its maximum eigenvalue $\lambda_0>0$ is simple. Replacing a real maximizer by its absolute value improves its quadratic form strictly if both signs occur on sets of positive measure. The kernel sends nonzero nonnegative functions to strictly positive ones, excluding two orthogonal real maximizers. The normalized positive eigenfunction $\Omega$ is gauge and translation invariant. The periodic path integral is the trace of a power, with multiplication insertions at their slices, by the slab factorization. As the even time period tends to infinity at fixed spatial size and $\beta$, $(T/\lambda_0)^m\to|\Omega\rangle\langle\Omega|$ in trace norm for $m\to\infty$ since $T$ is Hilbert–Schmidt and the next eigenvalue is smaller. In particular (3) holds in the limiting state for the spatial products at the indicated separations, with the limiting means subtracted.

On the gauge-invariant space there is no null space of $T$. The tensor-power expansion of $C$ contains all monomials in the components of all links with positive weights, and polynomials are dense on the product of spheres. Hence $\langle f,C f\rangle=0$ forces $f=0$. Multiplication by $M>0$ preserves gauge invariance. We can therefore take $H=-\log(T/\lambda_0)$ there. This operator commutes with spatial translations. For $\psi=(X_{0,3}-\langle\Omega,X_{0,3}\Omega\rangle)\Omega$ the joint positive spectral measure gives
$$
 C_\beta(m,x)=\mathbb E[(X_{0,3}-\mathbb EX_{0,3})
                      (X_{(x,m),3}-\mathbb EX_{(x,m),3})]
 =\int e^{-mE+ik\cdot x}\nu_\beta(dE,dk),\quad m\ge0.
$$
Choose the sign convention of momentum accordingly. Centering excludes the vacuum.

### 8.2. Determining a tight joint measure from lattice samples

For every $m/h\to t>0,\ x/h\to y\in\mathbb R^2$, (3) and (20) give
$$
 h^6 C_\beta(m,x)\to D(t,y)=
 \frac32\left[\int_{\mathbb R^2} e^{-t|p|+ip\cdot y}
                   \frac{|p|\,d^2p}{2(2\pi)^2}\right]^2 .          \tag{23}
$$
Indeed $K_{33}$ is the second time derivative of the scalar inverse. The error $O(h^6\epsilon_\beta)$ vanishes, and $h=o(L_0)$. The integral at $y=0$ inside brackets is $1/(2\pi t^3)$. Thus the candidate in (5) has the transform in (23).

We detail the passage from rounded samples, since convergence of just the energy marginal would not preclude escape in momentum. For each fixed $t>0$, let $\xi_{h,t}=e^{-ts}\sigma_h$ on $[0,\infty)\times\mathbb R^2$, writing $s=hE,\ q=hk$. The masses at $t/2$ are uniformly bounded for large $h$, by using $x=0,\ m=\lfloor ht/2\rfloor$ in (23) and positivity of the measure. Consequently $m/h$ can be replaced by $t$ for $m=\lfloor ht\rfloor$ with $o(1)$ error in all the transforms, by bounding $s e^{-(t-1/h)s}$ by $C_t e^{-(t/2)s}$. Energy tails of $\xi_{h,t}$ are uniformly small by the same mass bound.

For a momentum coordinate $j$, average
$1-\cos(\ell q_j/h)$ over $1\le\ell\le M=\lfloor\delta h\rfloor$, for fixed $\delta>0$. On $|q_j|\ge 4\pi/\delta$ with $|q_j|\le\pi h$, this average is at least $1/2$ for large $h$. In fact the absolute mean of the exponentials is bounded by $1/(M|\sin(q_j/(2h))|)\le\pi h/(M |q_j|)$. By (23) the integral of the average tends to
$$
 D(t,0)-\delta^{-1}\int_0^\delta \operatorname{Re}D(t,u e_j)\,du .
$$
Convergence on this grid is uniform by the sequential statement of (23) and compactness. The last expression vanishes as $\delta\downarrow0$, proving momentum tightness.

For any subsequential weak limit of $\xi_{h,t}$, tightness now permits replacing the rounded spatial frequency $x/h$ by $y$ in the character. Its Fourier–Laplace transform at $(u,y)$, $u\ge0$, is $D(t+u,y)$ by (23). These transforms determine a finite measure by Fourier uniqueness and polynomial approximation in $e^{-s}$ on $[0,1]$. This proves (5). The energy marginal before damping has Laplace transform $3/(8\pi^2 t^6)$, hence density $s^5/(320\pi^2)$. Removing damping on a bounded energy interval gives (6), including the lower endpoint. The support and interior positivity follow from $(p,p')\mapsto(|p|+|p'|,p+p')$ and positivity of the two input densities away from zero. In particular each strictly timelike target admits nonzero summands, for instance with opposite transverse components.

### 8.3. Explicit density in the cone

Writing $R=|q|$, the limit measure in (5) has Lebesgue density
$$
 \frac{3}{1024\pi^3}
 \frac{s^4-s^2 R^2+3R^4/8}{\sqrt{s^2-R^2}}\,
 \mathbf 1_{\{s>R\}}                                                \tag{24}
$$
with the expression taken as zero outside the open cone. Indeed change the two input momenta to $q=p+p'$ and $p$, with unit Jacobian. At fixed $q$ rotate the axes to make $q=(R,0)$. Except for the segment from $0$ to $q$, which has planar measure zero, parameterize $p$ by
$$
 p=\tfrac12(R+s\cos\theta,\sqrt{s^2-R^2}\sin\theta),
 \quad s>R,\quad 0\le\theta<2\pi .
$$
The distances to the foci are $(s\pm R\cos\theta)/2$, so $s$ is the total energy and the angle is uniquely recovered modulo $2\pi$. The Jacobian is $(s^2-R^2\cos^2\theta)/(4\sqrt{s^2-R^2})$. Multiplication by $|p||q-p|$ and angular integration gives (24) since the means of $\cos^2\theta,\cos^4\theta$ are $1/2,3/8$. There is no mass on the cone surface. As an independent check, the momentum integral at energy $s$ uses
$$
 \int_0^1 \frac{u(1-u^2+3u^4/8)}{\sqrt{1-u^2}}\,du=\frac8{15},
$$
and gives $s^5/(320\pi^2)$ again.

### 8.4. Removing the spatial volume cutoff first

At a fixed sufficiently large $\beta$, take the time limit of the periodic law first and then any subsequence with both even spatial sides tending to infinity along which the local gauge-field laws converge. Such limits exist by compactness of a countable product of compact link spaces, using periodic lifts and subsequences. For the first limit one may equally extract a subsequence on all links, since the spatial plaquette correlators already have a unique time limit by §8.1. Local Gibbs identities pass by continuity of the finite-region conditional kernels, which are ratios of finite integrals with positive denominator. Translation invariance and time reflection positivity for bounded continuous local functions pass as well.

Push the centered spectral measures for the finite spatial tori to $(\lambda,k)=(e^{-E},k)$ on the compact space $[0,1]\times\mathbb T^2$. Their masses are uniformly bounded at fixed $\beta$ by the equal-time variances. A weak limit has moments against $\lambda^m e^{ik\cdot x}$ equal to the limiting covariances for every integer $m\ge0$ and $x\in\mathbb Z^2$, taking the zeroth power to be 1. These moments determine the limit. Discard any part at $\lambda=0$ and map back to $E=-\log\lambda$ on $\lambda>0$. This determines the positive-time spectral measure, possibly retaining a zero-energy contribution since no uniqueness of infinite-volume vacua is assumed. Use the same momentum representatives as in Theorem 3.

For each fixed $\beta$, estimate (3) passes to these states with the same bound for every admissible placement. Thus (23) and the subsequent tightness argument apply without change as $\beta$ grows, even when the infinite-volume state is selected separately at each $\beta$. In particular (6) still holds, and any retained zero-energy mass is $o(h^{-6})$, by taking the upper limit there and then $A\downarrow0$. These are infinite-volume statements at a nonzero lattice spacing followed by ultraviolet scaling.

## 9. Scope, dependencies and outstanding problem

The inputs beyond the arguments above are basic finite-dimensional Haar integration, Fourier analysis, Gaussian moment and entropy identities, and standard measure and spectral theory (including weak compactness for tight finite measures, Stone–Weierstrass approximation and the compact self-adjoint spectral theorem). No theorem about a three-dimensional continuum Yang–Mills measure, a gap, or a renormalization-group expansion is assumed. Section 7 uses the standard Gaussian random-distribution existence theorem for a continuous positive covariance on Schwartz space. The script checks finite algebra relevant to the proof. It cannot certify estimates over all sizes or the analytic limiting arguments.

At fixed $g_3^2>0$, fixed macroscopic separations would require order $\beta$ lattice spacings. Neither (1) nor the rescaled error in (4) allows this. The entropy estimate gives no control on patches of that size. The spectral result concerns $E$ of order $1/h$, far above order $1/\beta$. There is no conclusion about positive physical masses, a physical mass gap or nontriviality at a fixed physical distance. The off-diagonal products do not give an extension through collisions. Reflection positivity and regularity of the smeared **tangent** observables do not establish all Osterwalder–Schrader conditions for an interacting theory. A fixed-coupling gauge-invariant limit on all of $\mathbb R^3$, full Euclidean covariance and reconstruction at that scale remain open here. The literature comparison and precise novelty claim are in the accompanying README.
