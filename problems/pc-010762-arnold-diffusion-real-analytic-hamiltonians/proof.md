# Fast Arnold diffusion on critical curves of rational hyperplane restrictions

**PC-10762 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

Fix an analytic Kolmogorov-nondegenerate Hamiltonian in $n\ge3$ degrees of freedom. Suppose its restriction to one affine hyperplane with integer normal has a nonconstant critical arc. For an open dense set on the full analytic unit sphere, every sufficiently small positive perturbation amplitude gives order-one action drift in time $O(1/\varepsilon)$, even on the unperturbed arc's exact energy. We allow curved arcs and arbitrary transverse signature. In particular the requested typicality holds whenever the bordered Hessian is everywhere singular and the ordinary Hessian is invertible. We also prove a converse on the inverse-amplitude time scale. In the absence of critical arcs on lower-dimensional rational restrictions, the possible limiting energies form an explicitly characterized countable set, finite for fixed compact region, minimum displacement and scaled time bound. An example has a dense set of such energies and no constant segment of rational direction.

## 1. Results

As in the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010762/), let $B\subset\mathbb R^n$ be a bounded open domain, $n\ge3$, and $h$ be real analytic on a neighborhood of $\overline B$ with $\det D^2 h\ne0$ on $B$. We study $H_\varepsilon(I,\theta)=h(I)+\varepsilon f(I,\theta)$ on $B\times(\mathbb R/\mathbb Z)^n$. The real profiles extend boundedly and holomorphically to a fixed complex strip neighborhood, with the supremum norm there. We take fixed finite positive angular strip widths. More generally the proof of density only requires the angular trigonometric polynomials to be bounded on the given neighborhood. Write $\mathcal S$ for the real unit sphere, $\omega=Dh$ as a column vector, and $M=D^2h$. We use period-one angles, $\dot I=-H_\theta,\ \dot\theta=H_I$. A rational plane means a translate, by any real vector, of a subspace spanned by integer vectors. A critical arc on a plane of direction $L$ is a nonconstant real analytic regular arc in it on which $\omega\perp L$. Its energy is constant. All arcs below are interior to $B$.

Let $\mathcal E(h)$ be the energies of critical arcs on rational **hyperplanes**. For such an arc we may pass to a subarc with $\omega\ne0$. Indeed the zeros of $\omega$ are isolated.

**Theorem 1 (existence at a specified arc).** Fix an interior point with $\omega\ne0$ on such an arc, with arc energy $E$, and any open action neighborhood of that point. There is a relatively open dense $\mathcal G\subset\mathcal S$ such that for each $f\in\mathcal G$ there are $c,C,\varepsilon_0>0$ and a compact set inside that neighborhood in $B$ with the following property. For every $0<\varepsilon<\varepsilon_0$ and every $|e|\le1$, there is a trajectory on

$$
H_\varepsilon=E+\varepsilon e
$$

staying in that compact action set for $0\le t\le T$, with

$$
|I(T)-I(0)|\ge c,\qquad T\le C/\varepsilon .
$$

Its actions stay within $O(\varepsilon)$ of the arc. The constants can be taken uniform locally in $f$. If the Hessian restricted to the hyperplane is definite modulo the arc tangent, there is also a set of initial conditions of Liouville volume at least $c_1\varepsilon^{n/2}$ with the same drift and time bounds, allowing an $O(\sqrt\varepsilon)$ tube and varying the energy in the stated band.

This gives the whole small-amplitude interval over each good profile. For clarity, cover $\mathcal G$ by open sets $V_i\subset\mathcal G$ with common constants $c_i,C_i$ and thresholds $a_i\le1$ on each $V_i$. Set $\varepsilon_0(f)=\tfrac12\sup_{i:f\in V_i}a_i$. This is positive and lower semicontinuous, so the entire resulting cusp is open in the pair space. For each $f$ use the constants of any $V_i$ containing $f$ with $a_i>\varepsilon_0(f)$. The time scale is optimal on compact sets by the elementary speed bound $|\dot I|\le\varepsilon\sup |f_\theta|$.

**Corollary 2 (an exceptional class of fixed integrable parts).** If

$$
\omega^t M^{-1}\omega=0 \tag{1}
$$

on a nonempty open set, Theorem 1 applies inside every ball there. A single residual subset of the sphere works in all those balls, with ball-dependent constants. Condition (1) is vanishing of the bordered Hessian determinant since $\det M\ne0$.

**Proof.** In any such ball choose a local inverse of $\omega$. Its domain is open, so contains a nonzero vector of rational direction, say $s_0 k$, $k\in\mathbb Z^n$ primitive. Along $p(s)=\omega^{-1}(sk)$ near $s_0$ we have

$$
p'=M(p)^{-1}k\ne0,\qquad k^tp'=0
$$

by (1). This is a critical arc in $k^t I=k^tp(s_0)$. Apply Theorem 1 and use a countable basis of balls. $\square$

Call $E$ a *limiting energy of fast drift* for a profile if there are $K\Subset B,\ c,C>0,\ \varepsilon_j\downarrow0$ and trajectories in $K$ with the above drift and time bounds and energies tending to $E$. Let

$$
\text{(R)}\qquad
\text{no rational plane of dimension }1,\ldots,n-2
\text{ has a critical arc.}
$$

**Theorem 3 (converse and energy classification).** Even for varying profiles of norm at most one, every limiting energy of fast drift is the energy of a critical arc on some proper rational plane of positive dimension. Under (R), $\mathcal E(h)$ is exactly the set of limiting energies of fast drift for every profile in a single residual set. This set of energies is at most countable. Each of its energies is attained exactly for all sufficiently small amplitudes, with thresholds depending on the energy and profile. Moreover under (R), for **fixed** $K,c,C$, even the union of possible limiting energies over varying norm-bounded profiles is finite.

**Mechanism.** On the arc the unperturbed flow has a single periodic angle. On a fixed energy surface that angle serves as a clock. Averaging over it leaves a slowly moving equilibrium for the transverse variables. The perturbation can have a nonzero derivative in the angle conjugate to motion along the arc while all its averaged transverse angle derivatives vanish. We follow this equilibrium long enough for that derivative to produce macroscopic displacement. In the converse direction, every limiting action velocity is generated by exactly resonant modes. Analyticity converts a nonzero velocity into a critical arc.

The compactness restriction in the converse avoids drawing any conclusion about escape along a possibly irregular boundary. The time restriction is essential to the argument. Sections 5 and 6 give families satisfying (R) and a quantitative certificate.

## 2. Coordinates and genericity for Theorem 1

Let the hyperplane have primitive normal $k$. Take an integer unimodular action change with last row $k^t$, the dual inverse transpose on angles, and translate the last action so the plane is $z=0$. Such a completion follows from integer Euclidean row or column operations. Choose the sign so $h_z>0$ at the selected point. Order the other coordinates and write the arc as

$$
(x,y,z)=(x,g(x),0),\quad x\in\mathbb R,\quad y\in\mathbb R^m,\quad m=n-2.
$$

Here $h=E,\ h_x=h_y=0,\ h_z=\nu(x)>0$ on the arc. The matrix $A(x)=h_{yy}(x,g(x),0)$ is invertible. In fact the restriction of $M$ to the hyperplane has kernel containing the arc tangent by differentiation. Its kernel has dimension at most one since $M$ maps it injectively to the normal line. The $y$-space complements the kernel, proving the claim.

In local lifts of the resonant angles $(q,b)$, put

$$
p=y-g(x),\quad a=q+g'(x)^t b,\quad \sigma=\theta_z .
$$

The resulting pairs are $(x,a),(p,b),(z,\sigma)$ in action-angle order. For example $q\,dx+b^t dy=a\,dx+b^t dp$. The nonlinear straightening is local and requires no rationality of the tangent. Write $S=(x,a)$ and

$$
U(S,b)=\int_0^1 f(x,g(x),0,\ a-g'(x)^t b,b,\sigma)\,d\sigma .
$$

We continue to use $h,f$ for the functions in the linearly transformed coordinates.

Fix $x_0$ at the selected point. Choose $\eta=1$ if $A(x_0)$ is positive definite or indefinite, and $\eta=-1$ if negative definite. Require at some lift $(a_0,b_0)$

$$
U_b=0,\qquad \eta U_{bb}>0,\qquad U_a\ne0. \tag{2}
$$

This is open by the implicit function theorem and the Cauchy estimates on compact subsets. To prove density, start at a minimum of the $\eta$-signed fast average on the full $(q,b)$-torus. Add to that signed function a small positive multiple of the sum of $1-\cos(2\pi(\theta_i-\theta_{i,*}))$ over those angles. This gives a positive definite Hessian there. Add to the unsigned function a still smaller sine polynomial with differential proportional to $dq+g'(x_0)^t db$ there, with nonzero coefficient. A linear combination of the coordinate sines centered at the point realizes this differential with zero Hessian there. These additions lift to bounded trigonometric polynomials of the original angles, independent of the actions. They can be arbitrarily small in the given norm. Positive renormalization preserves (2). This argument does not use norm density of trigonometric polynomials.

Near $S_0=(x_0,a_0)$, solve $U_b(S,B_0(S))=0$ with $B_0(S_0)=b_0$. Shrink to a closed coordinate box about $S_0$ where (2) holds along this branch and $A$ stays invertible. All boxes below can be chosen with a slightly larger open box for estimates.

## 3. Reduction, averaging and passage for mixed signature

### 3.1 A periodic equation on the energy surface

Put $\delta=\sqrt\varepsilon,\ p=\delta u,\ W=(b,u)$. Solve the energy equation for $z=-\delta^2 K_\delta(S,W,\sigma;e)$. After substitution and division by $\delta^2$ the equation extends analytically to $\delta=0$, since $h=E,\ h_y=0$ along the arc. Its derivative in $K_\delta$ there is $-\nu$, and

$$
K_0=\frac{\tfrac12u^t A(x)u+
f(x,g(x),0,a-g'(x)^t b,b,\sigma)-e}{\nu(x)} .
$$

The implicit function theorem gives uniform smooth bounds on smaller compact boxes for all $|e|\le1$, all phases and sufficiently small $\delta$. Uniqueness makes the graph periodic. Since $d\sigma/dt=H_z$ stays bounded above and bounded away from zero, take the lifted $\sigma$ as time. Implicit differentiation of the energy equation gives exactly

$$
S'=\delta^2 J_s\nabla_S K_\delta,\qquad
W'=\delta J_w\nabla_W K_\delta,\qquad
J_s=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad
J_w=\begin{pmatrix}0&1_m\\-1_m&0\end{pmatrix}, \tag{3}
$$

where $1_m$ is the identity. The missing $z$-equation follows by differentiating the energy along the solution. In particular there is only one fast clock, even when the tangent of the arc is irrational.

### 3.2 Two orders of periodic averaging

Write (3) as

$$
S'=\delta^2 g_0+\!O(\delta^3),\qquad W'=\delta F_0+\delta^2 F_1+O(\delta^3)
$$

with periodic coefficients, and denote phase averages by bars. There is a periodic change $S=s+\delta^2 C,\ W=v+\delta P+\delta^2 Q$, with corrections evaluated at $(s,v,\sigma;e)$, yielding

$$
s'=\delta^2\bar g_0(s,v)+O(\delta^3),\qquad
v'=\delta F(s,v)+\delta^2 G(s,v)+O(\delta^3), \tag{4}
$$

where $F=\bar F_0=J_w\nabla_W\bar K_0$. To check this, let $P,C$ be the zero-mean periodic primitives of $F_0-F,\ g_0-\bar g_0$. For

$$
D_1=F_1+D_vF_0\,P-D_vP\,F
$$

take $G=\bar D_1$ and $Q$ the zero-mean periodic primitive of $D_1-G$. Substitution matches all terms through degree two. In particular $\delta D_sP\,s'$ starts at degree three. The coordinate Jacobian is uniformly close to the identity. Taylor's theorem and uniform boundedness of the inverse Jacobian justify the remainders, also with one spatial derivative. The change need not be symplectic.

Set $v_0(s)=(B_0(s),0)$. Then $F(s,v_0)=0$, and

$$
L(s)=D_vF(s,v_0)=\nu^{-1}
\begin{pmatrix}0&A\\-D&0\end{pmatrix},\quad D=U_{bb}(s,B_0(s)).
$$

The slow vector $b_*(s)=\bar g_0(s,v_0)$ has $x$-component $-U_a(s,B_0)/\nu$, of constant sign and absolute value bounded below by $2d>0$. The bound is independent of $e$. Define

$$
v_1=L^{-1}\big(D_s v_0\,b_*-G(s,v_0)\big),\qquad r=v-v_0(s)-\delta v_1(s).
$$

Expanding (4) gives

$$
s'=\delta^2[b_*+O(|r|+\delta)],\qquad
r'=\delta L(s)r+O(\delta |r|^2+\delta^2|r|+\delta^3). \tag{5}
$$

Indeed the order-two constant term in $r'$ is
$Lv_1+G(s,v_0)-D_s v_0\,b_*=0$. This cancellation is important for the elliptic components over the full passage time.

### 3.3 A bounded solution over the whole interval

Here are details handling center directions without any simple-spectrum assumption. Let $P_0=(\eta D)^{1/2}$. On the linear variables of $r$ use $B=P_0 r_b,\ Y=\eta P_0^{-1} r_u$. Apart from the positive factor $1/\nu$, the matrix becomes

$$
\begin{pmatrix}0&T\\-1_m&0\end{pmatrix},
\qquad T=\eta P_0 A P_0=T^t .
$$

The positive and negative subspaces vary smoothly locally. For instance the projections are $(1_m\pm T(T^2)^{-1/2})/2$, and projecting a fixed basis followed by orthonormalization gives local smooth frames. Positive square roots here are smooth by the implicit function theorem for $X^2=Y_0>0$, since $Z\mapsto XZ+ZX$ is invertible at $X>0$.

On the positive subspace take $(B,T^{1/2}Y)$, giving a skew-symmetric block. On the negative subspace put $R=(-T)^{1/2}$. The graphs $B=-RY$ and $B=RY$ have respectively linear operators $R$ and $-R$ on the $Y$ coordinate. Thus in smooth coordinates $\xi=(\xi_c,\xi_+,\xi_-)$ the principal blocks, including $1/\nu$, are skew, symmetric $\ge\lambda\,1$, and symmetric $\le-\lambda\,1$ for some $\lambda>0$ wherever present. Derivatives of the moving coordinates cost $O(\delta^2|\xi|)$ by (5).

On the product of block balls $|\xi_i|\le\delta$ the error in each block equation is bounded by $M_1\delta^3$ and $|s'|\le M_1\delta^2$ for a fixed $M_1\ge1$. On the two hyperbolic faces the radial derivatives are respectively at least $\lambda\delta^2-M_1\delta^3$ and at most its negative. The upper rate of increase of the center norm is at most $M_1\delta^3$, including at zero. Start at $s=S_0$ with center and stable variables zero. Choose $\delta$ small enough that $M_1\delta<\lambda/2$ when there are hyperbolic blocks. Writing $\mathcal B$ for the slow box, choose a fixed $\tau>0$ with $M_1\tau<\min(1/2,\operatorname{dist}(S_0,\partial\mathcal B)/2)$. Up to time $\tau/\delta^2$ the only possible first exit is through the strictly outgoing unstable face.

If there is an unstable block, vary its initial value over its closed ball. If all initial values hit that face by the prescribed time, the first-hit unstable coordinate gives a continuous retraction of the closed ball onto its sphere. Continuity follows from strict transversality, continuous dependence and compactness of the trajectory before a hit, extending the flow slightly past a terminal hit. At an initial boundary point the hit time is zero. This contradicts the Brouwer no-retraction theorem. If the unstable block is absent, the bounds already suffice. Compact containment in the larger coordinate chart ensures continuation until exit or the terminal time.

For the resulting solution the slow $x$ has signed derivative at least $d\delta^2$ in the chosen orientation. The original $x$ differs by $O(\delta^2)$, so its endpoint displacement is at least $d\tau/2$ for small $\delta$. Also $u=O(\delta)$ and $z=O(\delta^2)$, giving the claimed tube. Returning to physical time and the original affine action coordinates changes the bounds by fixed factors. Cauchy estimates, the strict inequalities, and the implicit function constructions give uniform constants in a neighborhood of each good profile, including uniformity in $|e|\le1$.

### 3.4 Volume for definite transverse Hessian

When $\eta A>0$, the function

$$
\mathcal L(s,v)=\eta\big(\bar K_0(s,v)-\bar K_0(s,v_0(s))\big)
$$

is bounded above and below by positive multiples of $|v-v_0(s)|^2$ in a fixed tube. Its derivative along (4) is $O(\delta^2)$ there since $\nabla_v\bar K_0\cdot F=0$. Choose that tube so the averaged $x$-speed divided by $\delta^2$ still has magnitude at least $d$ and fixed sign. Start in a smaller fixed tube with $\mathcal L$ less than half the uniform lower bound on the outer boundary and $s$ in an interior box. Decreasing $\tau>0$ keeps the solution inside by the derivative bound and the slow speed bound. The same displacement argument works for every initial phase. The initial boxes have fixed positive volume in $(s,v,\sigma,e)$ with $-1<e<1$. In the original volume element, the energy graph at fixed $(S,W,\sigma)$ contributes $\partial_e z=\delta^2/H_z$, the $p$-scaling contributes $\delta^m$, and the averaging change at fixed $(\sigma,e)$ has Jacobian $1+O(\delta)$. The local canonical charts preserve volume and are injective after shrinking. This gives the lower bound $\mathrm{const}\,\delta^{m+2}$, completing Theorem 1. $\square$

## 4. Which energies allow drift at this speed?

### 4.1 A necessary velocity constraint

Take a sequence as in Theorem 3, with profiles $f_j$. In slow time $s=\varepsilon_j t$ extend each action path constantly up to $C$ after its terminal time. The paths have a common Lipschitz bound on account of the uniform strip estimates on $K$. Passing to a subsequence gives a uniformly convergent sequence with limit $P:[0,C]\to K$, and converging slow terminal times with limit $s_*$. Then

$$
|P(C)-P(0)|\ge c,\qquad h(P)=E,\qquad
P'(s)\in L(P(s)):=\operatorname{span}_{\mathbb R}
\{k\in\mathbb Z^n:k\cdot\omega(P(s))=0\}
\quad\text{a.e.} \tag{6}
$$

The energy assertion follows from $|H_{\varepsilon_j}-h|\le\varepsilon_j$. We prove the last assertion, including the uniformity in the profiles.

On the active time interval, take the Fourier expansion of $-\partial_\theta f_j$ along the trajectory. Each nonzero mode is $k$ times a scalar. Uniform Cauchy estimates on a smaller product tube over $K$, or a contour shift in each angle followed by Cauchy's estimate in the actions, bound the magnitudes of the vector coefficients and their first action derivatives by $C_0|k|\exp(-b_0|k|)$ with $b_0>0$. By weak-star sequential compactness of closed balls in $L^\infty[0,C]$ against the separable predual $L^1$, take simultaneous weak-star limits of the modes including their phases, setting them to zero after the terminal time. Absolute summability gives their sum as $P'$ distributionally and almost everywhere.

For a fixed $k$, on a compact subinterval of $(0,s_*)$ where $k\cdot\omega(P)\ne0$, the derivative of a lifted phase $2\pi k\cdot\theta_j$ is

$$
\frac{2\pi}{\varepsilon_j}d_j,\qquad
d_j=k\cdot(\omega(I_j)+\varepsilon_j(f_j)_I).
$$

Here $d_j$ stays away from zero for large $j$, and its slow-time derivative is uniformly bounded for this mode since $I_j'=O(1)$ and $\theta_j'=O(1/\varepsilon_j)$. Integration by parts against a smooth compactly supported test function, dividing by the phase derivative, gives $O_k(\varepsilon_j)$. The coefficient derivative is bounded as above. Thus the limit of this mode vanishes on that open nonresonant set and after $s_*$. Intersect the full-measure conclusions for countably many modes. This proves (6). It also shows that discarding the modes $|k|>N$ leaves a pointwise a.e. error at most

$$
R_N=\sum_{|k|>N} C_0|k|e^{-b_0|k|}. \tag{7}
$$

### 4.2 From a velocity to an analytic arc

Here is an elementary rank argument to exclude motion supported only at singular points of restricted critical sets. On a second countable analytic manifold, any analytic map admits a countable cover by embedded analytic submanifold patches on each of which its restriction has constant rank. To see this, work on connected coordinate balls with target in Euclidean coordinates and induct on source dimension. The maximum rank locus is open. If the maximum is positive, choose a maximal minor nonzero somewhere. The remaining points lie in its zero set. At each such point some finite-order derivative of the minor is nonzero by analyticity. Taking a derivative of one order less along a minimal multi-index gives a function vanishing at the point with nonzero differential there. The regular zero hypersurfaces of these countably many derivatives cover the remaining points. Cover them by countably many charts and apply induction to the map restricted to each chart. Rank zero and dimension zero are immediate. The patches need not be disjoint.

For each rational direction space $L$ of dimension $1,\ldots,n-1$, the set

$$
Z_L=\{I\in B:\omega(I)\in L^\perp\}
$$

is an analytic manifold since $D\omega=M$ is invertible. Apply the rank argument to the orthogonal projection to $L^\perp$ on $Z_L$. For a differentiable path at a time of membership in an embedded patch, its derivative is tangent there if that time is a limit of other membership times. This follows by taking difference quotients in a flattening chart. Isolated membership times are countable for each patch. The same observation for individual isolated zeros of $\omega$ excludes nonzero velocity there almost everywhere.

There are countably many rational direction spaces and patches. Since $P$ is nonconstant and Lipschitz, choose a time of nonzero derivative satisfying (6) and all these tangency conclusions. The space $L=L(P(s))$ has positive dimension and is proper. The derivative is in the kernel of the projection on the patch containing $P(s)$, so the constant rank theorem gives a positive-dimensional local analytic fiber through this point. An analytic arc in it lies in $P(s)+L$, with $\omega\perp L$, at energy $E$. This proves the necessity assertion.

Under (R) only hyperplanes remain. For each primitive $k$ the inverse image of the ray $\mathbb R_{>0} k$ under $\omega$ is a second countable one-dimensional analytic manifold, hence has countably many components. A critical arc with this frequency direction makes $k^tI$ constant on a nonempty open subarc and therefore on the whole connected component. On such a component $dh$ vanishes tangentially. Allowing both signs of $k$ counts all energies in $\mathcal E(h)$. Select one arc per energy and intersect the open dense sets in Theorem 1. The unit sphere is a complete metric space, so this intersection is residual and dense. Take $e=0$ to obtain exact attainment. This proves the classification.

### 4.3 Finiteness with fixed bounds

Suppose (R) holds and there are infinitely many distinct limiting energies $E_j$ with the same $K,c,C$. Choose one limit path $P_j$ per energy, as furnished by Section 4.1. The estimates (6)–(7) hold with the same constants for all these paths. There are only finitely many zeros of $\omega$ in $K$ by compactness and local invertibility. Discard their energies.

At almost every time of nonzero velocity on any path, the argument of Section 4.2 applies at that time. By (R) the resonant span must have dimension $n-1$, so the frequency has rational direction. The map $s\mapsto\omega(P_j(s))/|\omega(P_j(s))|$ is Lipschitz for each $j$. Its derivative is zero a.e. on the times of zero velocity by the chain rule. At the other times it vanishes a.e. because the map then takes values a.e. in a countable set, and on each individual level set the derivative vanishes except possibly at isolated points or points of nondifferentiability. Therefore this direction is constant on the entire path. Write $\Lambda_j$ for its fixed resonant lattice.

For any one rational frequency direction, only finitely many of the distinct energies can occur. Cover $K$ by finitely many inverse-function charts for $\omega$ whose images are balls. The part of a fixed ray in each ball is connected. Each path has a moving time as in Section 4.2, hence a critical hyperplane arc through the corresponding point in one of these charts. The identity argument along that ray makes its energy unique in that chart. This proves the asserted finiteness per direction.

Pass to a subsequence with $P_j$ converging uniformly to $P$, using the common Lipschitz bound. By a countable diagonal extraction, for each integer vector its membership in $\Lambda_j$ is eventually constant. Let $L_*$ be the span of the eventually present vectors. Its dimension is at most $n-2$, since $n-1$ independent ones would fix the frequency direction up to sign on a tail. Throughout the limit path $\omega(P)\perp L_*$. For each fixed $N$, all resonant modes up to $N$ on sufficiently late paths belong to $L_*$. Thus (7) gives, for $0\le s<t\le C$,

$$
|\Pi_{L_*^\perp}(P_j(t)-P_j(s))|\le R_N(t-s).
$$

First let $j\to\infty$ and then $N\to\infty$. The nonconstant path $P$ lies in $P(0)+L_*$, so $\dim L_*\ge1$. Applying the same constant-rank patch argument on $Z_{L_*}$ at a time of nonzero velocity gives a critical arc on this lower-dimensional rational plane, contrary to (R). This proves Theorem 3. $\square$

## 5. Two families

### 5.1 Curved arcs with no smaller critical planes

Set $m=n-2,\ g(x)=(x^2,x^3,\ldots,x^{m+1})$, and

$$
h=\tfrac12|y-g(x)|^2+(1+x)z+\tfrac12 z^2 . \tag{8}
$$

On a sufficiently small box about zero its Hessian determinant
$-1-(y-g(x))^t g''(x)$ is nonzero, by taking the Schur complement of the identity in $(y,z)$. On $z=0,\ y=g(x)$ the frequency is $(0,0,1+x)$, so Theorem 1 applies. This arc has full affine span in that hyperplane.

In fact no affine plane of dimension at most $n-2$, even with irrational direction, has a critical arc. If $x$ is fixed on the plane, strict convexity in $(y,z)$ suffices. Otherwise write its fibers as $(y,z)=w_0+xw_1+V$ for a fixed linear space $V$ of dimension at most $m-1$. Completing the square and minimizing on the fiber gives the unique fiber-critical value

$$
\tfrac12\big|\Pi_{V^\perp}\big(w_0+xw_1-(g(x),-1-x)\big)\big|^2
-\tfrac12(1+x)^2.
$$

A nonconstant critical arc would require $x$ to vary and this polynomial to be constant. Its projected vector polynomial must have degree at most one by positivity of the squared leading coefficient. Thus $V$ contains every $y$-axis, a contradiction.

The same computation classifies the hyperplanes. A hyperplane with a critical arc has $\dim V=m$, forcing $V$ to be the entire $y$-space. Write it as $z=a+bx$. The fiber minimum is $(1+x)(a+bx)+(a+bx)^2/2$, so $b+b^2/2=a+b+ab=0$. Both solutions $(a,b)=(0,0),(-2,-2)$ have critical value zero. Thus $\mathcal E(h)=\{0\}$ on the stated box, and every fast drift sequence confined to a compact subset has energies tending to zero, even for varying unit profiles.

Both signs of transverse curvature can also occur in Theorem 1, for example replacing the first quadratic form in (8) by a diagonal form with entries $+1,-1$ when $m\ge2$. The Hessian remains invertible near zero and the same arc persists. We make no assertion of (R) for this last variant.

### 5.2 A dense countable set of energies with irrational drift directions

Choose $\alpha\in\mathbb R^m$ with $1,\alpha_1,\ldots,\alpha_m$ linearly independent over $\mathbb Q$, for example the first $m$ positive powers of $2^{1/(m+1)}$ by Eisenstein's criterion. On any bounded domain with closure in $x>0$ let

$$
w=y-\alpha x,\qquad h=\frac{z+\tfrac12|w|^2}{x}. \tag{9}
$$

In $(x,w,z)$ the $ww$ block of the Hessian is $1_m/x$, the $zz,wz$ blocks vanish and $h_{xz}=-1/x^2$. The shear has determinant one, hence $\det M=-x^{-m-4}$. At energy $E$,

$$
\omega=x^{-1}(-E-\alpha^t w,w,1),\qquad
I=(x,\alpha x+w,Ex-|w|^2/2). \tag{10}
$$

The lines at fixed $w,E$ have direction $d_E=(1,\alpha,E)$, and $M d_E=-\omega/x,\ d_E\cdot\omega=0$. Thus (1) holds. In particular there are straight lines of constant energy through every point. None has rational direction, since constancy along a line in (9) forces $w$ constant by the quadratic coefficient and then forces direction $d_E$.

On any critical arc in a plane of direction $L$, the tangent $I'$ belongs to $L$ and $\omega'\perp L$. From (10) it follows that $0=I'^t\omega'=|w'|^2/x$. Thus $L$ contains $d_E$. Any rational direction space containing this vector has dimension at least $m+1$, since its projection to the first $m+1$ coordinates is rational and contains $(1,\alpha)$. This verifies (R). A rational hyperplane normal parallel to (10) exists exactly when $w$ and $-E-\alpha^t w$ are rational. Consequently the exact set in Theorem 3 is

$$
\left\{-a-\alpha^t b:\ a\in\mathbb Q,\ b\in\mathbb Q^m,\quad
\exists x\quad (x,\alpha x+b,(-a-\alpha^t b)x-|b|^2/2)\in B\right\}. \tag{11}
$$

It is dense in $h(B)$ by approximating $(-E-\alpha^t w,w)$ at fixed $x$ by rational vectors. Theorem 1 supplies a band of energies of half-width $\varepsilon$ around each individual value for sufficiently small amplitudes. The thresholds need not be uniform over this dense set.

**An effective frequency cutoff.** In (9) we can make the finiteness argument of Section 4.3 quantitative for the algebraic choice of $\alpha$. Fix $K,c,C$ as there. Indeed (6) implies $w(P(s))$ is constant. For each integer $k$, at almost every time of resonance one has $k\cdot(\omega(P))'=0$ by differentiation on its zero set. Hence $P'\cdot(\omega(P))'=0$ almost everywhere by (6), and the preceding square identity applies to the Lipschitz path. Therefore $P'=x'd_E$. Write $D_*=\max_{E\in h(K)}|d_E|$. On a positive-measure set $|x'|\ge c/(2CD_*)$. For any fixed $N$, low modes lying in a space of rank at most $m$ cannot by themselves produce $d_E$, but their distance from it might shrink as $N$ increases. The following estimate compares this distance with the Fourier tail.

For the algebraic choice of $\alpha$ above, if the resonant integer modes of length at most $N\ge1$ span dimension at most $m$, their projections to the first $m+1$ coordinates are orthogonal to a nonzero integer vector $l$ with $\|l\|_\infty\le m!N^m$. Indeed take a basis of rows, complete to $m$ independent rows by coordinate rows, and use signed maximal minors. Put $\lambda=2^{1/(m+1)}$ and $L_0=m!N^m$. The algebraic integer $\sum_{i=0}^m l_i\lambda^i$ has nonzero integer norm in $\mathbb Q(\lambda)$, and its images under the other $m$ embeddings have modulus at most $2(m+1)L_0$ each. Thus

$$
\frac{|l\cdot(1,\alpha)|}{|l|}
\ \ge\ \frac{[2(m+1)L_0]^{-m}}{(m+1)L_0}.
$$

Choose $N$ so (7) is less than this last bound times $c/(2CD_*)$, possible by exponential decay. Projecting $P'$ against $(l,0)/|l|$ contradicts the low-rank alternative on the indicated positive-measure set. The low modes must then span a hyperplane there. Only finitely many such hyperplanes exist, and their normals determine $E$ by (10).

In particular one can list a finite superset of the possible energies given Fourier bounds. Take independent $(n-1)$-tuples of integer modes up to this cutoff. Normalize each common normal having nonzero last coordinate as $(a,b,1)$ and retain $-a-\alpha^t b$.

## 6. A quantitative three-degree-of-freedom certificate

This section gives an independent finite-inequality proof of a uniform instance. It fixes all constants and allows unrestricted analytic dependence on the clock.

Take (8) with $n=3,\ g(x)=x^2,\ B=(-1/8,1/8)^3$. The determinant is $-1-2(y-x^2)<0$ throughout. Use the complex sup-distance $1/4$ action neighborhood of $B$ and angular widths $1/4$. Set

$$
f_0(q,b)=-\sin(2\pi q)/(2\pi)+1-\cos(2\pi b),\quad
F=f_0+r,\quad \|r\|_\infty\le10^{-6},\quad N=\|F\|_\infty .
$$

For the unit profiles $F/N$, on **exact energy zero**, for every $0<\varepsilon\le10^{-4}$ there is an orbit in $B$ satisfying

$$
x(T)-x(0)\ge 1/2048,\qquad T\le 24/(1024\varepsilon). \tag{12}
$$

Strict inequality in the profile radius gives a relatively open family on the sphere, by continuity of positive radial scaling. In particular the perturbation can couple all angles and actions. We have $1<N<12$ by evaluating at $q=0,b=1/2$ for the lower bound and using $\exp(\pi/2)<9$ for the upper bound. Cauchy's inequalities bound $r$ and every partial derivative through order two on the real domain in modulus by $j=10^{-4}$ (even radius $1/5$ suffices).

Write $\delta^2=\varepsilon/N$, so $0<\delta\le1/100$. In the notation of (3) let

$$
q=a-2xb,\qquad y=x^2+\delta u,\qquad
|x|,|a|\le1/64,\quad |b|\le1/16,\quad |u|\le1/4. \tag{13}
$$

All four lifted variables and the clock start at zero. The remaining action $z$ is determined by

$$
\tfrac12 u^2+F(x,y,z,q,b,\sigma)+(1+x)z/\delta^2+z^2/(2\delta^2)=0 .
$$

The left side has opposite signs at $z=\pm4\delta^2$ because $|F|\le 1/6+2+j$ on the real domain. In this range

$$
P=1+x+z+\delta^2 r_z\in[19/20,21/20],
$$

so the root is unique there. All the actions are strictly inside $B$. In subscripts on $r$ below we use the original variables. Put $R=r_b-2x r_q,\ V=f_0(a-2xb,b)$, and $c_q=\cos(2\pi q)$. In particular $V_b=2xc_q+2\pi\sin(2\pi b)$. Implicit differentiation, or (3), gives

$$
\begin{aligned}
x'&=\delta^2(c_q-r_q)/P,&
a'&=\delta^2(z/\delta^2+2bc_q+r_x+2x r_y-2b r_q)/P,\\
b'&=\delta(u+\delta r_y)/P,&
u'&=-\delta(V_b+R)/P .
\end{aligned} \tag{14}
$$

Since $\cos(2\pi q)\ge1-(8|q|)^2/2$, these imply

$$
\delta^2/2\le x'\le 2\delta^2,\quad |a'|\le5\delta^2,\quad
|b'|\le\delta,\quad |u'|\le9\delta. \tag{15}
$$

Let $r_0=r(x,x^2,0,q,b,\sigma)$, and denote by $R_0$ the value of $R$ at the same arguments. Overbars are averages over $\sigma$ at fixed $(x,a,b,u)$. The scalar

$$
L=u^2/2+V-f_0(a,0)+\bar r_0
$$

has $L_b=V_b+\bar R_0$. From (14),

$$
L'=L_x x'+L_a a'+\frac{\delta}{P}
\big[\delta L_b r_y+u(\bar R_0-R)\big].
$$

The term of order $\delta$ has zero mean to leading order. Define

$$
D=\frac{u(\bar R_0-R_0)}{1+x},\qquad
J(x,a,b,u,\sigma)=\int_0^\sigma D(x,a,b,u,s)\,ds,\qquad Q=L-\delta J.
$$

The primitive is periodic. The following bounds give details of the error accounting. Put $X=1/64,\ B_*=1/16,\ U_*=1/4,\ d_*=1/100,\ p_*=19/20$ and $r_*=(1+2X)j$. Then

$$
\begin{aligned}
|L_x|&\le 2B_*+(1+2X+2B_*)j\le1,& |L_a|&\le2+j\le3,& |L_b|&\le 2X+8+r_*\le9,\\
|R-R_0|&\le\delta r_*(U_*+4d_*),&
|P-(1+x)|&\le\delta^2(4+j).
\end{aligned}
$$

For $\partial_i R_0$, $i=x,a,b$, respective upper bounds are

$$
r_*(1+2X+2B_*)+2j,\qquad r_*,\qquad r_*(1+2X).
$$

Indeed the absolute sums of the corresponding derivatives of the input vector of $r_b,r_q$ are $1+2X+2B_*,1,1+2X$ or less. Using these bounds in $D$, doubling for the difference from the mean, bounds $|J|$ and each of its four spatial partials by $1/100$, since at most one period need be integrated. Thus

$$
\frac{|Q'|}{\delta^2}\le
2+15+
\frac{9j+U_*r_*(U_*+4d_*)}{p_*}
+\frac{2U_*r_*d_*(4+j)}{p_*(1-X)}
+\frac{7d_*+10}{100}
<20 . \tag{16}
$$

The first two fractions bound the $r_y$ contribution and the errors from replacing $R$ by $R_0$ and $P$ by $1+x$. The final term bounds the chain rule for $J$ after its phase derivative cancels $D$.

Take $\tau=1/1024$. By (15) neither slow face is reached before $\sigma=\tau/\delta^2$. Initially $Q\le j$. At either fast face, using $1-\cos(2\pi b)\ge8b^2$ for $|b|\le1/2$ by concavity of sine and $|q-a|\le2XB_*$,

$$
Q\ \ge\ \min(U_*^2/2,8B_*^2)-2XB_*-j-d_*/100
\ >\ j+20\tau .
$$

This contradicts (16) at a first hit. Therefore the solution continues through the required clock time. Equation (15) yields the displacement in (12) and $d\sigma/dt=P\ge19/20$ gives the time bound. $\square$

The companion verifier checks the polynomial identities of (8) for $n=3$, the determinant and ruling identities of (9) for $n=3,4$, and the estimates in this section with integers and fractions. It also checks Section 3.3 on a noncommuting mixed-signature pair with $\nu=\eta=1$, $P_0=\left(\begin{matrix}2&1\\1&2\end{matrix}\right)$, $D=P_0^2$, and $A=P_0^{-1}TP_0^{-1}$ where $T$ has eigenvectors $(3,4),(-4,3)$ with eigenvalues $4,-9$ respectively. Its controls deliberately invalidate hypotheses, estimates or conclusions. The analytic arguments in Sections 1–5 and the passage from bounds to an orbit here are mathematical proofs, outside the scope of finite arithmetic checks.

## 7. Relation to earlier work and scope

- [Generic Fast Diffusion for a Class of Non-Convex Hamiltonians with Two Degrees of Freedom](https://arxiv.org/abs/1304.3050) proves generic inverse-amplitude-time drift for two degrees of freedom. There are no transverse pairs $W$ in that dimension. Here the full perturbation may depend on all $n$ angles, and even a rational straight line of constant energy can be absent.
- [On the Instability of Action Variables in Non-Convex Hamiltonian Systems](https://www.math.bas.bg/pliska/Pliska-23/Pliska-23-2014-189-209.pdf), hypotheses H1–H3, treats quadratic integrable parts with a finite set of mutually orthogonal Fourier directions for the quadratic form. Neither restriction is used here.
- [A note on micro-instability for Hamiltonian systems close to integrable](https://arxiv.org/abs/1412.7455) gives a drift scale of $\sqrt\varepsilon$ near resonances. The critical arc here allows a positive displacement independent of $\varepsilon$. The distinction between isolated and nonisolated critical points of affine restrictions is also central to [Hamiltonian stability and subanalytic geometry](https://www.numdam.org/article/AIF_2006__56_3_795_0.pdf). The converse above uses only countably many rational directions and concerns a specific time scale.
- The December 2026 preprint [The Arnold Diffusion Conjecture for Generic Analytic Hamiltonian Systems with Three or More Degrees of Freedom](https://arxiv.org/abs/2612.36634v1) states a much more global connection result for a generic class of integrable parts. Its [Definition 7.5, condition H2](https://arxiv.org/pdf/2612.36634v1#page=49) excludes (9), which has a constant line through every point. Our proofs are independent of that preprint and do not assess its proof.

The contribution here is a sufficient geometric condition for generic fast diffusion of a **fixed** integrable part with any transverse signature, the obstruction on the $1/\varepsilon$ time scale and resulting energy classification under (R), and their explicit realizations. No claim is made that every nondegenerate $h$ has such an arc. For instance a positive definite Hessian excludes every critical arc on a positive-dimensional plane. The longer-time question for arbitrary $h$ in PC-10762 remains unresolved by this argument.
