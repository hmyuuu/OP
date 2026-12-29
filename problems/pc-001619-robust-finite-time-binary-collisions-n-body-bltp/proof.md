# Thin sets of first collisions in relativistic BLTP electrodynamics

**PC-1619 (PC-001619) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Use the data space in the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001619/), with fixed $\kappa>0$, $N$, signed nonzero $m_i,e_i$, and $c=1$. We use Gaussian units. The vacuum datum is the smooth remainder after subtracting the boosted uniform-motion fields. We call a finite endpoint of maximal collision-free evolution a first collision when some pair has limiting separation zero. Only the incoming solution is used. Put $h=T-t$.

**Theorem 1 (continuation and thinness).**

1. At any finite endpoint the momenta and accelerations stay bounded, speeds are uniformly below one, and positions and velocities have limits $Q_i,U_i$. At least one pair has $Q_i=Q_j$.
2. Call two labels *comoving* here if both $Q_i=Q_j$ and $U_i=U_j$. Consider the set of first collisions satisfying, for each distinct comoving pair,
   $$
   \lim_{h\downarrow0}\frac{q_i(T-h)-q_j(T-h)}{h^2}=b_{ij}\ne0. \tag{1}
   $$
   This includes **all** first collisions with distinct velocities at each point of coincidence. The set is meagre in the full data space. This also holds on every slice with the initial particle data fixed, allowing only vacuum changes.
3. More precisely, fix the partition by $Q_i$ and let $d=3(N-\#\{Q_i\})$. There is a countable cover by patches. On each there are $k\ge d$ independent smooth, compactly supported vacuum data directions. Write the data in these directions and a continuous linear complement as $(c,z)$. On the patch
   $$
     |c-\tilde c|\le C\bigl(p(z-\tilde z)+|T-\tilde T|\bigr), \tag{2}
   $$
   with $p$ a continuous seminorm, including Euclidean coordinates. Times on a patch lie in a compact interval. Thus even on the closure of a patch, every fixed-$z$ section lies in a Lipschitz curve in $\mathbb R^k$. For a single binary contact $d=3$. Allowing the time to vary leaves a section of Hausdorff codimension at least two.
4. In any neighborhood of zero in the vacuum space there is a compactly supported probability law such that adding a sample to **any fixed datum** gives probability zero of a first collision satisfying (1). The same law works for each choice of the initial particle data.

**Theorem 2 (when the hypothesis follows from the dynamics).**

* In (1) one may just require $\liminf |q_i-q_j|/h^2>0$ if each comoving class has masses of one sign or has size at most two. Different classes may have different signs.
* If within each nonsingleton comoving class all masses have one sign and $e_i/m_i$ is constant, (1) holds automatically. In particular, **for any $N$ with all masses of one sign and a common charge-to-mass ratio, the answer is no**. In this regime a residual set of data gives global collision-free evolution, as does almost every perturbation under the law in part 4.
* For a comoving class of size two, of either mass pattern, failure of (1) forces $|q_i-q_j|=o(h^2)$ and the scalar balance $|b|=|a|$ in (19) below. For $N=2$ this confines every collision outside the meagre set to this critical case. If the two ratios coincide, even the critical exception is impossible, so the negative answer for a common ratio extends to **two particles with arbitrary mass signs**.

**Theorem 3 (realization).** For every allowed set of parameters there are arbitrarily early binary first collisions. A family of these is locally a Lipschitz graph in the two transverse components of an initial separation, over open sets of the remaining data. It includes nonsymmetric field data.

These are partial results for the card. In particular thinness of a family of first collisions alone would not exclude their replacement by other collisions. The countable cover in Theorem 1 treats all finite times together. No thinness conclusion is claimed here for the remaining exceptional family.

### Ingredients and conventions

The force definition is the local momentum balance in [the posing paper, §VI, especially (73)–(84)](https://arxiv.org/pdf/1907.11239). The retarded field and world-line self term are consistent with [Radiation reaction in higher-order electrodynamics, preprint (21)–(23), (48)](https://arxiv.org/pdf/1902.06386). We give the reduction because the joined history need not have continuous acceleration at zero and a vacuum field is present. We use standard linear wave and Klein–Gordon theory, the elementary Bessel identities and large-argument bounds, and the classical finite-dimensional analytic Łojasiewicz gradient inequality. The latter is used only in §6. The verifier checks finite algebraic parts of the argument. All compactness, control, and limiting steps are proved below.

## 2. Force reduction and continuation

Write $v_i=\dot q_i$, $p_i=m_i\gamma_i v_i$, $\gamma_i=(1-|v_i|^2)^{-1/2}$. Extend the path into $s<0$ by its initial tangent. For one source $j$, at $(t,x)$ write
$$
 R=x-q_j(s),\quad w=t-s,\quad D^2=w^2-|R|^2.
$$
The retarded time $s=t-\ell$ solves $\ell=|x-q_j(t-\ell)|$. Off the path let $n=R/\ell$, $v=v_j(t-\ell)$ in the light-cone term. With $K=\kappa^2/2$, the source contributes the field pair
$$
 \begin{split}
 C_j &= K e_j\frac{(n-v,\ v\times n)}{1-n\cdot v},\\
 L_j &=-e_j\kappa^2\int_{-\infty}^{t-\ell}
 \frac{J_2(\kappa D)}{D^2}
 \big(R-wv_j(s),\ v_j(s)\times R\big)\,ds .
 \end{split} \tag{3}
$$
At the source use only $L_j$ with $\ell=0$. For pairs of fields put $\mathcal L_u(E,B)=E+u\times B$. With $F^0$ denoting the vacuum $(E,B)$, the particle equations are
$$
 \dot p_i=e_i\mathcal L_{v_i}\left(F^0+\sum_j L_j+\sum_{j\ne i} C_j\right)(t,q_i).
 \tag{4}
$$
To obtain accelerations apply $G(v_i)/m_i$ to the right side, where $G(u)=\sqrt{1-|u|^2}(I-uu^t)$.

**Fields.** For prescribed paths, $(D_{\rm el},H)=(1+\kappa^{-2}\Box)(E,B)$ obey the ordinary sourced Maxwell system, where $D_{\rm el}$ denotes displacement and $\Box=\partial_t^2-\Delta$. Initially $H=B+\kappa^{-2}(-\nabla\times\dot E-\Delta B)$. Then solve $(\Box+\kappa^2)E=\kappa^2D_{\rm el}$ and use Faraday's law for $B$. The magnetic constitutive identity propagates by differentiation. This gives uniqueness and continuous dependence of smooth vacuum fields on compact cones in any fixed finite differentiability norm with finitely many initial derivatives. The vacuum constraints are the two zero divergences of $B,D_{\rm el}$, so the smooth space is a closed subspace of the compact-open $C^\infty$ space.

For the sources the Lorenz potentials are given by integrating
$e_j\kappa J_1(\kappa D)(1,v_j(s))/D$ up to $t-\ell$. Indeed the retarded inverse for $4\pi[\Box(1+\kappa^{-2}\Box)]^{-1}$ is the difference of the wave and massive retarded kernels, with this scalar interior kernel. For a direct normalization check, set $z=t^2-|x|^2$ and $f(z)=\kappa J_1(\kappa\sqrt z)/\sqrt z$. On $t>0$,
$$
 (\Box+\kappa^2)({\bf1}_{z>0}f(z))
 ={\bf1}_{z>0}(4zf''+8f'+\kappa^2 f)+4f(0)\delta(z).
$$
The interior term vanishes by the Bessel series, and $4f(0)\delta(z)=\kappa^2\delta(t-|x|)/|x|$. Extension by zero to $t<0$ gives no extra apex term since the spatial integral against a test function is $O(t^3)$ with derivative $O(t^2)$. Applying $\Box$ gives the claimed inverse normalization. One can first use the static Yukawa subtraction $(1-e^{-\kappa r})/r$ in the rest frame for the uniform past, boost, and add the retarded difference of currents starting at zero. Differentiating gives (3), by $\partial_{D^2}[\kappa J_1(\kappa D)/D]=-\kappa^2 J_2(\kappa D)/(2D^2)$ and the light-cone value $K$. This matches the prescribed initial data including $\dot E$ in distributions. In particular the matched position and velocity leave no surface jump of $(E,B)$ across the initial cones.

On any bounded time interval and bounded observation region the tails are bounded independently of the future speed margin. On the remote straight past the two vector factors in $L_j$ are independent of $s$, $D\gtrsim |s|$, and the scalar kernel is $O(|s|^{-5/2})$. One differentiation in the initial parameters costs at most one power of $|s|$. On finite intervals the kernel is entire in $D^2$, including at zero. The bound there uses only $|v|\le1$. All constants here may depend on a compact set of strictly subluminal initial velocities. With a uniform speed margin the retarded root is Lipschitz in the observation point and the path in sup norm, since
$$
 (1-V)\ell\le |x-q_j(t)|\le (1+V)\ell,\qquad
 \partial_\ell(\ell-|x-q_j(t-\ell)|)\ge1-V
 \tag{5}
$$
for speeds at most $V<1$ (or use the difference inequality). Consequently $L_j$ is Lipschitz in space-time and in the histories in the uniform position and velocity norms on a sufficiently long finite interval, plus the initial parameters. This includes $\ell=0$.

**Momentum balance at the paths.** Here are details justifying the trace in (4). For smooth fields put $\sigma=\nabla\cdot E$, $J=\nabla\times B-\partial_t E$. With the common $4\pi$ factor suppressed, the BLTP momentum is
$D_{\rm el}\times B+E\times H-E\times B-\kappa^{-2}\sigma J$.
The smooth balance has source $-4\pi(\rho E+j\times B)$. To see the stress structure, subtract from the Maxwell tensor of $(D_{\rm el},H)$ the massive vector tensor with fields $(D_{\rm el}-E,H-B)$ and potentials $(\sigma,J)/\kappa^2$. Indeed these potentials give those difference fields by the homogeneous equations and satisfy Lorenz gauge. Their massive equations have the same sources $4\pi(\rho,j)$. The spatial momentum flux of a Maxwell field $(X,Y)$ is
$$
 S(X,Y)=\tfrac12(|X|^2+|Y|^2)I-XX^t-YY^t.
$$
The massive flux adds $\kappa^{-2}[JJ^t+\tfrac12(\sigma^2-|J|^2)I]$ to its Maxwell part, with momentum addition $\kappa^{-2}\sigma J$. Substitution into the smooth Maxwell balance gives the stated source. Thus the expanded BLTP tensor contains only bounded-field products, bounded fields times displacements, and quadratic first derivatives. The subtraction is expanded **before** passing to point sources.

On compact collision-free strips with locally Lipschitz velocities and a speed margin, $(E,B)$ are bounded, their first derivatives are $O(1+r^{-1})$, and $(D_{\rm el},H)$ are $O(1+r^{-2})$ where $r$ is distance to the closest path. The first bounds follow from (3),(5), the last from the ordinary retarded Maxwell potentials $e_j(1,v)/[\ell(1-n\cdot v)]$ by one differentiation. Weak derivatives have these bounds too, by continuity across initial cones and excising tubes of vanishing radius. In particular the tensor is locally integrable. Convolve the fields and current in space with a smooth even probability mollifier of radius $\epsilon$. The smooth balance applies (one can additionally smooth in time and first remove that smoothing at fixed $\epsilon$). The tensor converges in local $L^1$ by strong $L^2$ convergence for first derivatives, strong $L^1$ for displacements and bounded a.e. convergence for the fields.

In the source term the self cone piece is evaluated at offsets $\epsilon(y-z)$ from the path, with $y,z$ distributed by the same mollifier. For nonzero offset direction the limiting cone field is that of the instantaneous tangent. For a straight source of velocity $u$ and simultaneous displacement $x$ it is
$$
 K e_j(x,u\times x)/\rho_u(x),\qquad
 M(u)=(1-|u|^2)I+uu^t,\quad \rho_u(x)=\sqrt{x^tM(u)x}. \tag{6}
$$
Indeed $n=u+x/\ell$ and $\ell(1-n\cdot u)=\rho_u(x)$. The formula for the tangent limit follows from (5) and differentiability of the path. This expression is odd in the offset, so its integral vanishes by exchanging $y,z$. Bounded convergence applies, also to the test function, which tends to its value on the path. The other terms have ordinary continuous traces. This proves (4) in both directions by the local balance on disjoint paths. No averaging prescription for the particle law is needed.

**Continuation.** On a collision-free compact subinterval with a speed margin the right side is Lipschitz on histories of uniformly Lipschitz velocities. For the cone term use (5), the positive lower separation, and the velocity Lipschitz bound to shift evaluation times. Picard integration for $(q,p)$ on a short interval is a contraction in the sup norm on the closed set with fixed past, small displacement from the starting state, kinematic position integral and a sufficiently large momentum Lipschitz bound (equivalently iterate just $p$ and integrate $q$ from it). Bounded forces give invariance. The same estimates and Gronwall give continuous dependence up to every regular compact time. The estimates also give Lipschitz bounds with an additive forcing error measured just along one compared path.

For a horizon $S<\infty$, all observations stay in bounded cones. The exact identity
$$
 (1-n\cdot v)^2-(1-|v|^2)|n-v|^2=(n\cdot v-|v|^2)^2 \tag{7}
$$
bounds the cone electric term by $K|e_j|\gamma_j$ and the magnetic by the same, since it equals $n\times$ the electric term. With the tail bound and $\gamma_j\le1+|p_j|/|m_j|$, this gives
$$
 \max_i|\dot p_i(t)|\le C_S\big(1+\sup_{0\le s\le t}\max_j |p_j(s)|\big).
$$
Gronwall gives the claimed speed margin and bounded accelerations independently of separations, locally uniformly in the data. Hence $q,v$ extend Lipschitz continuously to any finite endpoint, $q$ with Lipschitz derivative. If all limiting positions are distinct, the local construction continues. This proves part 1 of Theorem 1.

## 3. Vacuum controls on incoming curves

Fix any of our incoming solutions through its limiting positions and velocities on $[0,T]$. For a smooth vacuum variation $F$ define its acceleration trace
$$
 (\mathcal T F)_i(t)= (e_i/m_i)G(v_i(t))\,\mathcal L_{v_i(t)}F(t,q_i(t)).
$$
**Lemma.** In the uniform norm the traces of smooth compactly supported initial vacuum variations approximate every continuous vector function supported in $0<t<T$.

It suffices to use ordinary Maxwell waves, which solve the vacuum BLTP equations with $D_{\rm el}=E,H=B$. On the compact observation cone we may use plane waves
$$
 (E,B)=(a,n\times a)\,f(t-n\cdot x),\qquad |n|=1,\quad a\perp n .
$$
Indeed one may take spatial vector potentials for both divergence-free initial fields (integrate the profile once), cut those potentials off beyond the initial cone, then take curls. Use the Maxwell time derivative and finite propagation. This realizes the same traces with compact data.

Suppose vector measures $\mu_i$ annihilate all traces, using the dual of continuous functions on the closed interval. Absorb the transpose of the invertible matrix $(e_i/m_i)G(v_i)$ into measures $\nu_i$. For every $n,a$ the sum of pushforwards under $\phi_i(t)=t-n\cdot q_i(t)$ of
$$
 \big((1-n\cdot v_i)a+n(v_i\cdot a)\big)\cdot d\nu_i(t)
 \tag{8}
$$
vanishes, by testing smooth profiles. Each $\phi_i$ is strictly increasing with derivative bounded below. If there is support before $T$, let $t_i$ be the earliest support point of each nonzero $\nu_i$. Some directions may have a terminal-only measure first in phase. Group together labels with the same earliest space-time event. On an open set of directions one event is strictly first among the distinct events, since equalities occur on finitely many plane sections of the sphere. If that event is terminal, its group consists only of atoms at $T$. For this group the coefficient of $a$ in the sum of the atomic weights in (8) has zero transverse projection on an open set of $n$. That projection is polynomial in $n$, so by real analyticity it vanishes on the whole sphere. Its common phase therefore contributes zero for every wave. Discard that entire group and repeat, finitely many times.

A first event at $t_i<T$ belongs to only one label. On a smaller open set of directions with uniform phase gap, strict monotonicity isolates (8) for this label on a common right neighborhood of $t_i$, including its atom. Its scalar measure must vanish there for each such polarization. For fixed $u=v_i(t_i)$, the vectors in (8) for one direction span a plane with normal $n-u$. Indeed the map on $n^\perp$ is injective by transverse projection. Two nonparallel normals are available on any open set, so choose three independent vectors. Independence persists on a smaller time interval. This forces the vector measure there to be zero, contradicting support. Thus the annihilator is supported at $T$. Hahn–Banach gives the lemma. This proof also works for simultaneous terminal contacts at different locations and for coincident terminal velocities.

## 4. Comparing two hits at the same remaining time

We prove the quantitative assertion (2). Fix a reference hit satisfying (1). Write $P$ for the orthogonal projection subtracting the arithmetic mean in each block of equal $Q$. Its range $W$ has dimension $d$. We work with hits having the same two partitions by $Q$ and by $(Q,U)$. On a short end interval prescribe uniform closeness to the reference limits of

* the velocities,
* $(q_i-q_j)/h^2$ for comoving pairs,
* $(q_i-q_j)/h$ for same-position, different-velocity pairs,
* $q_i-q_j$ for distinct endpoints.

All differences here and below are at remaining time $h$. The limits in the third item are $U_j-U_i$. The separations in the last three items are bounded below on their respective scales. The permitted closeness will be chosen below. We compare two hits, writing $\delta$ for first minus second, evaluated at $T-h,\tilde T-h$. Let $H$ be a small fixed upper bound for $h$, and put
$$
 R=P\delta q,\quad V_*(h)=\sup_{h\le r\le H}|\delta v(r)|,\qquad
 Q_*(h)=\sup_{h\le r\le H}|\delta q(r)|.
$$
Here and hereafter $v$ is forward velocity, so $\partial_h q=-v$. Let $B_0$ bound the differences of aligned histories on an earlier fixed finite range $H\le r\le S_0$, including both positions and velocities, the initial particle differences and $|T-\tilde T|$. Choose $S_0$ large enough to include every retarded root and the start of both straight pasts. Earlier tail differences cost $O(B_0)$ by §2.

Separate the direct vacuum difference $f(h)$, evaluated with first solution's particle state and time, from differences caused by changing that state and time. Smooth fields and their first derivatives on the relevant cone are bounded in a data neighborhood. We claim that
$$
 \delta q_{hh}=h^{-2}K_0R+f(h)+E(h),\qquad
 |E(h)|\le \epsilon h^{-2}|R(h)|+C(B_0+Q_*(h)+V_*(h)).
 \tag{9}
$$
Here $K_0:W\to\mathbb R^{3N}$ is fixed by the reference limits, $\epsilon$ can be arbitrarily small by shrinking the end interval and the closeness tolerances, and $C$ stays bounded as these shrink.

**Justification of (9).** For a comoving pair write $x=q_i-q_j$, $l=\ell$, and $u=l^{-1}\int_0^l v_j(t-r)\,dr$. Then $n=x/l+u$ and the other argument of the cone term is $v_j(t-l)$. In this representation $l$ is the positive solution of $l=|x+lu|$ and is a smooth homogeneous function of $x\ne0$ for fixed $u$. Thus $n$ is smooth of degree zero. Comparison in the actual delay equation gives
$$
 |\delta l|\le C\big(|\delta x|+l_{\rm second}(B_0+V_*(h))\big).
$$
This follows by inserting the second length in the first integral and using the speed margin. Both the average velocity and the retarded velocity therefore differ by at most $C(B_0+V_*+|\delta x|)$, using the uniform acceleration bound and the average written on $[0,1]$. The cone acceleration is a smooth function of $x/h^2$, the two source velocities just described, and $v_i$. All three velocities are close to the same limiting $U$, since $l=O(h^2)$. At identical velocities this function is
$$
 A_{ij}(x;U)=\frac{K e_i e_j}{m_i}(1-|U|^2)^{3/2}\frac{x}{\rho_U(x)}. \tag{10}
$$
Indeed the Lorentz map in (6) gives $M(U)x/\rho_U(x)$ and $G(U)M(U)=(1-|U|^2)^{3/2}I$. The $i$-component of $K_0R$ is the sum of $D_x A_{ij}(b_{ij};U_i)(R_i-R_j)$ over comoving $j\ne i$ for the reference limits. The mean value theorem on a small ball away from zero gives the small error in (9). Same-position pairs with distinct velocities cost at most $C|R|/h$ in the position term, absorbed by shortening $H$. All other cone terms cost $O(B_0+Q_*+V_*)$. The tail estimate of §2 holds with aligned histories by using integration in elapsed time. The vacuum evaluation error has the same bound. This proves (9) without differentiating a delayed velocity in the data.

### The finite-dimensional constraint

Set $L=PK_0$ on $W$, $u=h/H=e^{-s}$, $0\le s<\infty$, and
$$
 Z=u^{-\beta}(R,hR_h),\qquad
 M_*=\begin{pmatrix}0&I\\ L&I\end{pmatrix},\qquad A=\beta I-M_* .
$$
The characteristic polynomial of $M_*$ is $\det((\lambda^2-\lambda)I-L)$, by block elimination and polynomial continuation. Roots pair as $\lambda,1-\lambda$, with multiplicity. Choose $1/2<\beta<1$ avoiding all real parts. The positive-real-part spectral subspace of $A$, with real projection $\Pi_+$, has dimension $k\ge d$. The other projection is $\Pi_-$. Since each compared hit has $Pq=O(h)$ and bounded velocity, $Z$ is bounded, including when the two limiting velocities differ. From (9),
$$
 Z'=AZ-(0,u^{-\beta}h^2P(f+E)), \tag{11}
$$
where prime now denotes $d/ds$. For a bounded solution, integration toward infinity on $\Pi_+$ and from zero on $\Pi_-$ gives
$$
 \begin{split}
 \Pi_+ Z(0)&=\Gamma f+\Gamma E,\qquad
 \Gamma g=\int_0^\infty e^{-s A}\Pi_+(0,u^{-\beta}h^2Pg(h))\,ds,\\
 \|Z\|_\infty&\le C\left(|Z(0)|+\sup u^{-\beta} h^2 |P(f+E)|\right).
 \end{split}\tag{12}
$$
The kernels decay exponentially in the indicated directions, including for Jordan blocks after reducing the exponent.

For clarity, the mean coordinates cannot be assumed to satisfy the same terminal position constraints. Put
$$
 X=\sup_{0<h\le H}\big(|\delta q|+H u^{1-\beta}|\delta v|\big),\qquad
 F_*=\sup_{0<h\le H} u^{-\beta}h^2 |f|.
$$
Both $X$ and $\|Z\|_\infty$ are finite for each comparison. We have
$$
 \sup u^{-\beta}h^2|E|\le\epsilon\|Z\|_\infty+C H X+C H^2 B_0
$$
since $V_*(h)\le H^{-1}u^{\beta-1}X$. Integrating (9) from $H$ bounds $H u^{1-\beta}|\delta v|$ by $C(B_0+\|Z\|_\infty+F_*+H X)$, using $u^{1-\beta}\int_u^1 r^{\beta-2}dr\le(1-\beta)^{-1}$. Integrating this velocity estimate once bounds $|\delta q|$ by the same expression since $\int_0^1r^{\beta-1}dr=1/\beta$. First absorb $CH X$ in this bound for $X$, then use (12) and $|Z(0)|\le 2B_0$ for $H\le1$. For sufficiently small $\epsilon,H$ this yields, with constants independent of the smaller choices,
$$
 X+\|Z\|_\infty\le C(B_0+F_*),\qquad
 |\Gamma f|\le C B_0+C(\epsilon+H)F_* . \tag{13}
$$
In particular integrating the singular linearized equation forward without its terminal condition would lose essential information.

## 5. Enforcing the constraint with admissible fields

On input profiles $g(h)=H^{-2}\psi(s)$ supported in $0<s<1$, the map $\Gamma$ does not depend on $H$. To see that it is onto the positive subspace, observe that a covector there annihilating its range annihilates $e^{-sA}\Pi_+(0,w)$ for all $w\in W$ throughout this interval. Analytic continuation and differentiation at zero show that it kills the projections of $(0,w)$ and $A(0,w)=(-w,(\beta-1)w)$, which span after projection. Choose $k$ smooth profiles giving an orthonormal basis of outputs. Thus their linear combination $g_c$ satisfies $|\Gamma g_c|=|c|$ and $\sup u^{-\beta}h^2|g_c|\le D|c|$ with fixed $D$. Choose tolerances and $H$ in (13) so that $C(\epsilon+H)(D+1)<1/8$.

Extend these targets by zero over the earlier part of the reference time interval. By §3 choose $k$ vacuum directions whose traces approximate them uniformly to any required accuracy $\eta$ in operator norm from the coefficient space. Take $\eta$ small enough that the $\Gamma$ outputs remain independent. These directions have a continuous linear complement, by finite dimensionality and Hahn–Banach. Write $\delta c=c-\tilde c$, and let $D_0=p(z-\tilde z)+|T-\tilde T|$, where $p$ includes initial particle coordinates and enough vacuum seminorms on the compact cone for the complementary field.

To apply (13) we use
$$
 B_0\le C_H(D_0+\eta|\delta c|),\qquad
 \sup_{0<h\le H}u^{-\beta}h^2 |f-g_{\delta c}|
 \le C_H D_0+2H^2\eta|\delta c|. \tag{14}
$$
Indeed, times and data may be restricted to neighborhoods of the reference. Up to the reference time $T_{\rm ref}-H/2$ the trajectories stay uniformly separated by regular continuous dependence. Choose the time neighborhood so the earlier comparison up to $h=H$ lies strictly there and the target profiles vanish throughout the earlier comparison (the profiles have a buffer at $s=0$). For the earlier fixed-time comparison use (4) and Gronwall, separating the direct field difference along the first path. The selected field traces there are at most $2\eta$ by reference approximation and continuity. Alignment then costs $O(|T-\tilde T|)$ by bounded velocities and accelerations, also across time zero. This proves the first estimate, including the straight past on the finite range. For the second, the selected traces along the first path at $T-h$ are uniformly close to the reference traces at $T_{\rm ref}-h$. To see uniformity up to the endpoint, first use continuous dependence up to $T_{\rm ref}-\delta$ and then the uniform bounds on velocity and acceleration on the remaining interval, taking $\delta$ arbitrarily small. The selected smooth fields are fixed when shrinking these neighborhoods. The complement contributes at most $C_H p(z-\tilde z)$. These arguments allow $C_H$ in the first bound to be fixed before choosing $\eta$. Use a fixed bound for the full vacuum field and first derivatives in the state Lipschitz estimate, and use the selected directions only for the direct trace error. No smallness of their spatial derivatives is assumed.

Combining (13),(14) and the norm bound for $\Gamma$ gives $|\delta c|\le C'_H D_0+\tfrac12|\delta c|$ by choosing $\eta$ sufficiently small. This proves (2).

**Countability and topology.** For each pair of partitions embed the family of hits into the product of the data space, its time coordinate, and spaces of continuous functions on $[0,1]$ recording the four lists at the start of §4 at $h=rT$, with limiting values at $r=0$. This is a second-countable ambient space (smooth compact-open spaces embed by their derivatives in countable products of separable continuous-function spaces). The restrictions above hold on relative neighborhoods in this product, using uniform continuity for the small time rescalings. A countable subcover suffices. No continuity of hitting time as a function of arbitrary initial data was assumed.

Inequality (2) extends to the closure in data times a compact time interval. Projection of this closed set to data is closed by compactness. At fixed $z$, the possible $c$ form a Lipschitz image of a subset of a bounded time interval, of zero $k$-dimensional volume by covering with equal short intervals. Since $k\ge3$, the projection has empty interior, even relative to a slice fixing the initial particles, as the $c$ directions change only the vacuum. This proves parts 2 and 3. The specified data space and each such slice are Baire by the closed linear compatibility conditions and the open particle constraints.

**A perturbation law.** Enumerate the closed projections covering the hits, keeping the corresponding finite sets of vacuum directions. For each index $n$ independently take a uniform coefficient vector in a small positive-radius ball in its $k_n$ directions. Choose the radii so that the resulting terms have seminorm at most $2^{-n}$ in each of the first $n$ members of a defining sequence of seminorms, and so that the sum lies in the prescribed neighborhood (impose summable bounds on its finitely many defining seminorms as well). One may even impose these summable bounds for the first $n$ Schwartz seminorms since each direction has compact spatial support. The series converges uniformly in the choices in every fixed seminorm by completeness. The sum is a continuous image of the product of compact balls, giving compact support for its law. With all but the $n$-th coefficient fixed, the $n$-th closed projection has conditional probability zero by the section bound, including after any deterministic translation of the vacuum. Fubini and countable subadditivity prove part 4. Using the closed cover also suffices if the hit family itself is measured in the completed probability space.

## 6. The approach to a common position and velocity

Fix one comoving class $I$ with at least two labels, common limit $(Q,U)$, and let $S(u)$ be the positive square root of $M(u)$ in (6). Set $\alpha_i=e_i/m_i$, $c(u)=K(1-|u|^2)^{3/2}$. We first record some uniform local estimates.

For $i,j\in I$ we have $x_{ij}=q_i-q_j=O(h^2)$ and $v_i-v_j=O(h)$. The cone acceleration from $j$ differs from (10) with any $u$ near $U$ by
$$
 O\big(|v_i-u|+|v_j-u|+|x_{ij}|\big). \tag{15}
$$
This follows as in (9) by freezing the average and retarded source velocities, at cost $O(\ell)$ besides $|v_j-u|$. Define $F_I$ to consist of the vacuum, **all** tails, and only the cone fields from outside $I$. Along a path $q_*(t)$ equal to any one member or a convex average with fixed weights in $I$, $F_I(t,q_*(t))$ has a Lipschitz extension to $T$. On the hull of the class it has spatial Lipschitz constant $O(1/h)$.

For the last assertions only an outside cone field with the same terminal position needs care. Write $x=q_*-q_j=h(U_j-U)+O(h^2)$ with $\partial_h x=U_j-U+O(h)$. In the average-velocity formula of §4, $\ell\asymp h$ and $\ell$ is Lipschitz by (5). The average and retarded velocities are Lipschitz in $h$, as is $x/h$ by the displayed expansion and its derivative bound. Hence so is $n$, as a smooth function of the average and $x/h$ away from zero. The spatial estimate follows from (5) and the $h$ lower bound. All estimates are on a sufficiently short end interval.

Let
$$
 b_*=\lim_{t\uparrow T}S(U)G(U)\mathcal L_U F_I(t,q_*(t)).
$$
The limit is independent of the chosen member or average. It retains the smooth history and incident fields. No instantaneous self cone term is included.

### 6.1. Same-sign masses and the scaled equation

Suppose $m_i=\sigma\mu_i$ on $I$, with $\mu_i>0$ and $\sigma=\pm1$. Use the weighted average $\bar q=\sum_{i\in I}\mu_iq_i/\sum_{i\in I}\mu_i$. Use coordinates
$$
 y_i=S(U)(q_i-\bar q)/h^2,\qquad s=-\log h .
$$
They and their $s$ derivatives $y'$ are bounded. On the centered space with inner product $\sum\mu_i y_i\cdot z_i$, write $\nabla_\mu$ for the gradient. Equations (10),(15) give
$$
 y''-3y'+\nabla_\mu V(y)=O(e^{-s}),\qquad
 V(y)=\sum_i\mu_i |y_i|^2
 -\sigma c(U)\sum_{i<j\text{ in }I}e_i e_j|y_i-y_j|
 -\sum_i\mu_i\alpha_i b_*\cdot y_i . \tag{16}
$$
Indeed $\partial_h^2(h^2y)=2y-3y'+y''$ and the interactions have zero weighted mean. The linear forcing is automatically projected in the centered gradient. For each finite $s$ the points are distinct. The gradient stays bounded even approaching a diagonal. In particular $y''$ is bounded and the bounded energy $E=|y'|_\mu^2/2+V(y)$ satisfies $E'=3|y'|_\mu^2+O(e^{-s})$. Thus $E$ has a limit, $\int^\infty |y'|_\mu^2 ds<\infty$, and $y'\to0$ by uniform continuity.

**Convergence off the diagonals.** Assume $\liminf |x_{ij}|/h^2>0$ for all distinct $i,j$ in the class. The range is eventually in a compact subset away from all diagonals. Every limit point is critical, by integrating (16) on unit intervals starting at a convergent subsequence and using $y'\to0$. The potential is real analytic here. We include the convergence argument because the sign of the damping in (16) is important.

Let $g=\nabla_\mu V$, $E_\infty=\lim E$. For small fixed $\delta>0$ form
$$
 J= E-\delta\langle g,y'\rangle_\mu-B e^{-2s}.
$$
The derivative of the cross term before multiplication by $-\delta$ is
$\nabla^2 V[y',y']+3\langle g,y'\rangle_\mu-|g|_\mu^2+O(e^{-s}|g|_\mu)$.
If the Hessian norm is bounded by $M$ and the norm of the forcing error by $K_1 e^{-s}$, take $\delta=1/[16(1+M)]$, $B=1+K_1^2$. Using $3xz\le9x^2+z^2/4$ with $x=|y'|_\mu$, $z=|g|_\mu$, and Young's inequality on the forcing terms gives
$$
 J'\ge c_0(|y'|_\mu^2+|g|_\mu^2+e^{-2s}),\qquad J\to E_\infty .
$$
By the [analytic Łojasiewicz gradient inequality](https://arxiv.org/pdf/1411.8005) and a finite cover of the compact limit set there is $1/2\le\theta<1$ with $|V-E_\infty|^\theta\le C|g|_\mu$ on the tail. All critical values on the limit set equal $E_\infty$. Consequently $(E_\infty-J)^\theta\le C(|g|_\mu+|y'|_\mu+e^{-s})$. Differentiation of $(E_\infty-J)^{1-\theta}$ now gives an upper bound for its derivative of $-c_1|y'|_\mu$. Hence the curve has finite length and converges. This proves (1) for this class.

### 6.2. Common ratio within the class

Suppose now $\alpha_i=\alpha\ne0$ in the same-sign class. All $e_i e_j>0$ there.

**Positive masses.** If a limit point of $y$ had coincident labels, let $J_0$ be a maximal block of at least two coincident labels in that limit. Along the corresponding subsequence of unit $s$ intervals, $y$ converges uniformly to the limit point since $y'\to0$. Center the subblock by its own weighted mean, writing $z_i$ for its centered coordinates and $R=|z|_\mu>0$. The projected external force on the subblock tends uniformly to zero. Indeed the linear force has common acceleration, and every label in $I\setminus J_0$ stays away in these scaled coordinates and contributes the same limiting acceleration to all members of $J_0$ because $\alpha_i$ is common. Equation (16) and the nonnegative transverse term in the second derivative of a norm give
$$
 R''-3R'+2R\ \ge\
 c(U)\sum_{i<j\text{ in }J_0}e_i e_j\,|z_i-z_j|/R-o(1).
 \tag{17}
$$
The sum has a strictly positive minimum on the centered unit sphere. But $R,R'\to0$ uniformly on those intervals, contradicting (17) integrated over length one. Thus all scaled gaps are bounded below, and §6.1 applies.

**Negative masses.** In this case comoving contact is impossible. We spell out the work estimate in physical time, since convergence of a rescaling to zero would not by itself imply this. Set $u=\dot{\bar q}$, $z_i=S(u)(q_i-\bar q)$ and $w_i=S(u)(v_i-u)$. With $r=|z|_\mu$, $l=|w|_\mu$ we have $r=O(h^2)$, $l=O(h)$. Almost everywhere,
$$
 \dot z=w+O(r),\quad
 \dot w=-\nabla_{\mu,z}\left(c(u)\sum_{i<j\text{ in }I}e_i e_j|z_i-z_j|\right)
            +O(l+r/h).
$$
This follows from (15), bounded $\dot u$, and the spatial estimate for $F_I$ after removing the common acceleration. In particular there is no additive $O(h)$ error independent of $r,l$. The energy
$$
 \mathcal E=\tfrac12 l^2+c(u)\sum_{i<j\text{ in }I}e_i e_j|z_i-z_j|
 \asymp l^2+r
$$
has $|\dot{\mathcal E}|\le C(l^2+lr/h+r)\le C'\mathcal E$. Here the gradient of the potential is bounded, its explicit time derivative is $O(r)$, and $l=O(h)$. Its zero limit forces $\mathcal E\equiv0$ on an end interval by backward Gronwall, contradicting distinctness.

### 6.3. A class of two with arbitrary masses

For $I=\{i,j\}$ set $x=q_i-q_j$, $y=S(U)x/h^2$, $s=-\log h$. Then
$$
 y''-3y'+2y=a\,y/|y|+b+O(e^{-s}), \tag{18}
$$
where
$$
 a=c(U)e_i e_j(1/m_i+1/m_j),\qquad b=(\alpha_i-\alpha_j)b_* . \tag{19}
$$
This follows by subtraction using (15), including when $m_i+m_j=0$. The energy argument of §6.1 works with $V=|y|^2-a|y|-b\cdot y$, giving $y'\to0$ even near zero, and convergence if the liminf of $|y|$ is positive. If zero is a limit point, every nonzero limit point has $2y=a y/|y|+b$ by the unit-interval argument. Its radius lies in the finite set of positive values $(a\pm |b|)/2$. Since the limit set of a bounded continuous curve is connected (nested compact connected tail closures), it follows that $y\to0$.

If $|b|>|a|$, projecting (18) on $b/|b|$ and integrating over a late unit interval contradicts $y,y'\to0$. If $a>|b|$, use $(|y|)''-3(|y|)'+2|y|\ge a-|b|-O(e^{-s})$ and integrate. Finally let $-a>|b|$. Use $u=v_j$, $z=S(u)x$, $w=S(u)(v_i-v_j)$ and the time-dependent coefficients
$$
 a_t=c(u)e_i e_j(1/m_i+1/m_j),\quad
 b_t=(\alpha_i-\alpha_j)S(u)G(u)\mathcal L_u F_I(t,q_j(t)).
$$
They are Lipschitz up to $T$ by the start of §6. As in §6.2,
$\dot z=w+O(|z|)$ and $\dot w=a_t z/|z|+b_t+O(|w|+|z|/h)$.
Thus $\mathcal E=|w|^2/2-a_t|z|-b_t\cdot z\asymp |w|^2+|z|$ on an end interval, with $|\dot{\mathcal E}|\le C\mathcal E$ by the same cancellation and $|w|=O(h)$. This is impossible. Only $|a|=|b|$ remains.

If $\alpha_i=\alpha_j$, then $b=0$ and the remaining equality requires $m_i=-m_j$. Here $a_t=b_t=0$ identically. By (15) with $u=v_j$, cancellation in the difference of the two leading accelerations and the common external response give $|\ddot x|\le C(|\dot x|+|x|/h)$. Put $A_H=\sup_{T-H<t<T}|\dot x(t)|$. Since $x(T)=\dot x(T)=0$, we have $|x(t)|\le h A_H$ and then $A_H\le 2CH A_H$. Small $H$ forces coincidence before $T$, a contradiction. Thus an exceptional binary class must have unequal charge-to-mass ratios. This proves Theorem 2, using continuation and the Baire conclusion of Theorem 1.

## 7. Short-time collision graphs

We construct a family of transverse binary hits with exactly two initial position coordinates determined by the others. Fix labels 1 and 2, distinct initial velocities with $w_0=v_1(0)-v_2(0)\ne0$, and a unit vector $e$ with $e\cdot w_0>0$. Keep $q_2(0)$ and the other positions mutually separated. Allow these positions, all velocities, and the vacuum to vary in a neighborhood, keeping uniform margins, a positive lower bound on $e\cdot w_0$, and compact-cone field and derivative bounds. We determine $q_1(0)$ for a prescribed short time $T>0$.

Let $\tau=t/T$, $0\le\tau\le1$, and take candidate velocities $V_i(\tau)$ in a fixed small closed uniform ball about their initial values, with these initial values and a fixed Lipschitz bound, for instance one. Continue them constantly to negative $\tau$. Impose
$$
 q_1(0)-q_2(0)=-T\int_0^1(V_1-V_2)(r)\,dr,\qquad
 q_i(T\tau)=q_i(0)+T\int_0^\tau V_i(r)\,dr . \tag{20}
$$
Then every candidate has pair gap at least $cT(1-\tau)$, with equality of positions at $\tau=1$, and other gaps stay uniformly positive. Let $\mathcal A_i(V,T)$ be the acceleration in (4) along these histories at $T\tau$ for $\tau<1$. It is uniformly bounded and uniformly Lipschitz in $V,T$ and the free data, in sup norm for $V$ and finitely many compact seminorms for the fields. We detail uniformity as $T\downarrow0$.

For the 1–2 cone terms divide lengths and retarded delays by $T$. The simultaneous scaled separation is $-\int_\tau^1(V_1-V_2)$ or its negative, so its variation is at most $2(1-\tau)\|\delta V\|_\infty$ for fixed other data. The scaled delay is comparable to $1-\tau$, its variation is bounded by $C(1-\tau)\|\delta V\|_\infty$ by (5), and all normalized directions and retarded velocities have uniformly bounded Lipschitz constants by the scaled velocity bound. This calculation is independent of $T$. For other cones the retarded source times are negative for small $T$, with physical separation bounded below. For tails, on the negative-time part use the straight past estimates and the variable upper limit $\min(0,t-\ell)$. A positive-time part uses $s=T r$, the bounded entire kernel on compact arguments and upper limit $\max(0,\tau-\ell/T)$, which for a self term is $\tau$ and otherwise is controlled by the scaled delay just discussed or is zero. Vacuum evaluation is smooth on the compact cone. These bounds also apply when comparing different initial velocities, using their corresponding constant extensions.

The map $V_i\mapsto v_i(0)+T\int_0^\tau\mathcal A_i(V,T)(r)\,dr$ preserves the closed set and is a contraction for small $T$. The fixed point solves (4) up to the hit. It varies Lipschitz continuously in $T$ and the free data by subtracting the fixed point equations, and $V_i-v_i(0)=O(T)$. Let $d_0=-e\cdot(q_1(0)-q_2(0))$. By (20), $d_0(T)=T e\cdot w_0+T O(T)$ where the factor denoted $O(T)$ is uniformly Lipschitz in $T$. On a sufficiently short interval this is strictly increasing with lower Lipschitz bound $(e\cdot w_0)/2$. Inverting gives $T$ as a Lipschitz function of small positive $d_0$ and the free data. Formula (20) gives the remaining two transverse components as a Lipschitz graph. Conversely, every sufficiently early 1–2 hit in this neighborhood belongs to the construction, by §2's uniform acceleration bound and (20). Uniqueness before contact makes these first hits. This proves Theorem 3.

## 8. Scope of the obstruction

For arbitrary fixed parameters a putative open collision set must, on a residual subset of that open set, exhibit a comoving class violating (1). When every mass has the same sign this forces a sequence of gaps smaller than quadratic in the sense $\liminf |q_i-q_j|/h^2=0$. When there are only two particles it forces both $|q_1-q_2|=o(h^2)$ and $|a|=|b|$ with (19). In that exceptional binary case the ratios must differ. The equality involves the actual endpoint field, which itself depends on the incoming histories. Counting it as a freely adjustable scalar equation would beg the question. For larger mixed-sign classes even the definite kinetic energy used in (16) can be lost. The existence or exclusion of an open set in the unrestricted problem remains unresolved here.

