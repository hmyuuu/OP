# Crossing invariant graphs with a fixed homoclinic phase shift

**Physics Commons PC-011938 (PC-11938) · Full Solution claim**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and strategy

The answer to the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011938/) is **yes**. Write $\mathbb T=\mathbb R/\mathbb Z$. Consider

$$
 H_0=G(I)+\sum_i s_i(p_i^2/2+V_i(q_i))+I\sum_i\lambda_i p_i,\qquad
 H_\epsilon=H_0+\epsilon(h+g).
$$

Here $s_i=\pm1$, $d\ge1$, and $G,V_i$ are real analytic, with a nondegenerate global maximum of each $V_i$ at zero. The variables are $(p,q)\in\mathbb R^d\times\mathbb T^d$, $(I,\varphi)\in\mathbb R\times\mathbb T$ and the time phase $t\in\mathbb T$, with $\dot t=1$. The perturbations in $A_\sigma(U)$ extend boundedly and holomorphically to the complex $\sigma$-neighborhood of an open set $U$ containing the unperturbed homoclinic manifold over the specified action interval and both phases. Potentials in $P_\sigma$ depend only on $(q,\varphi,t)$ and have bounded holomorphic extensions to the strip of width $\sigma>0$. Both are real on real arguments and carry the extension supremum norm. We assume the nonvanishing of
$\Omega'=G''-\sum s_i\lambda_i^2$ on $[I^-,I^+]$, and the existence of a homoclinic excursion with nonintegral phase shift $\sum_i s_i\lambda_i\Delta q_i$, where $\Delta q_i$ are its windings.

**Theorem.** For each fixed $h\in A_\sigma(U)$ there is an open dense subset of $P_\sigma$ such that for each $g$ in it, for all sufficiently small positive $\epsilon$, an orbit starting at time phase zero satisfies

$$
 I(0)< I^- < I^+ < I(T)
$$

for some positive integer $T$. The threshold may depend on the total perturbation. No arithmetic condition on the phase shift is required.

The issue raised in [1, discussion of (4) and Remark 3 in the preprint] is that the leading scattering map is a rotation. We keep the rotation in the comparison with an *arbitrary* invariant graph. The extra term is a difference quotient of the graph by the perturbation size and need not be bounded a priori. The proof has four main steps.

1. It suffices to find, for each possible frontier graph, a local scattering image of a connected arc that meets both sides of that graph. We prove this with a reachable set, recurrence and the invariant-annulus form of Birkhoff's theorem. This accommodates disconnected channel domains.
2. Failure to cross forces a one-sided estimate along every simple zero arc of a scalar splitting function $K$. Transport by the inner flow carries this estimate away from the arc.
3. At an irrational limiting frequency the estimate yields a finite measure and then a continuous primitive. One of its extrema lies on a simple zero arc, where one-sidedness forces a constant segment. Four visits to the segment violate a finite-dimensional transversality condition. No small-divisor bound on the frequency enters.
4. At a rational limiting frequency the phase shift either preserves each closed orbit, giving a local telescoping bound, or permutes the orbit labels by a nonzero translation. In the latter case a projected energy identity gives a sign reversal even in the resonant layer.

All generic conditions will be imposed on a dense set at the **limiting** perturbation. The contradiction allows the actual perturbations to converge to that limit. This distinction will give openness.

## 2. A single active separatrix and the inner dynamics

Put $a_i=s_i\lambda_i$, $P=p+aI$, $x=\varphi-a\cdot q$ in lifted angle charts. The primitive $p\,dq+I\,d\varphi=P\,dq+I\,dx$ gives

$$
 H_0=L(I)+\sum_i s_i(P_i^2/2+V_i(q_i)),\qquad
 L=G-\tfrac12 I^2\sum_i s_i\lambda_i^2,\quad L'=\Omega .
$$

We use $x$ near the cylinder with $q$ lifted near zero. Along an excursion we continue the lift, resetting it on return. This is a local canonical change. No global shear of the torus is assumed.

For each active coordinate the separatrix has energy $V_i(0)$ before multiplication by $s_i$. Its velocity cannot vanish at a finite time since another point of that energy with zero velocity would also be an equilibrium. It is monotone, and a return to zero on the circle winds exactly once with either sign. In particular some coordinate, relabelled 1, has winding $w$ with $\alpha=a_1w\notin\mathbb Z$. Use just that separatrix, freezing the others at their saddles. Write it as $(P^0(u),Q(u))$ with $Q(-\infty)=0,\ Q(+\infty)=w e_1$ and choose an interior point at $u=0$. Convergence with derivatives at both ends is exponential. Below $\alpha$ is the shift used in the proof, which can differ from the total shift in the question.

This reduction uses the homoclinic **manifold** in the domain hypothesis. Independent time translations of its active pendula parametrize the product branch, since at fixed action they evolve independently and the rotor and time phases are free. Sending all other pulse centers to infinity puts the single excursion in its closure. The saddle cylinder is in the closure as well. Thus even if these limiting strata are omitted, the stipulated extension of $h$ gives an open real neighborhood of the compact set used here. We always use that analytic extension wherever necessary. No second winding direction is needed. The assertion asks for a drifting orbit, with no requirement to follow a prescribed simultaneous pulse.

Choose $\eta>0$ small. Use intervals

$$
 J_k=[I^- -k\eta,I^+ +k\eta].
$$

Take the twist bounded away from zero on $J_6$, and a tube about the compact single-excursion set including the cylinder over $J_6$ in the real domain just described. There is room to enlarge these sets slightly. Use an auxiliary smooth cutoff of the perturbation, equal to one throughout a smaller tube over $J_4$ and zero near and beyond the ends of $J_5$. Only orbits in the tube will be used. Choose the tube so the cutoff throughout it depends only on $I$ (by extending the spatial cutoff farther). We use the uncut perturbation for all first-order data on $J_3$.

Here and below uniform statements about small $\epsilon$ also hold for a sequence $g_j\to g$ in the prescribed norm and $\epsilon_j\downarrow0$. Cauchy bounds give uniform bounds and convergence in every fixed real differentiability order on the compact sets used. We recall the precise normal hyperbolicity input.

* The cylinder $P=q=0$ persists, as a graph of size $O(\epsilon)$ over $(I,x,t)$, with local center-stable and center-unstable manifolds and strong fibers. The wave projections assign to a point of each manifold its exponentially tracking base trajectory at the same time. We use at least three continuous derivatives, including parameter dependence where taking first variations.
* These are the usual persistence and stable-fibration theorems [2,3]. For clarity, near the cylinder one may extend the action to a circle across an unused interval, extending the inner velocity smoothly and leaving the normal equations unaltered there. This extension of the vector field need not be Hamiltonian off the working interval. Near the end circles the perturbation vanishes, so the original invariant cylinders there remain in the persistent manifold by local maximality. At zero perturbation all normal rates are $\pm\sqrt{-V_i''(0)}$ and the center derivative in either time direction grows at most linearly. Hence the dominance/bunching over the center for any fixed finite differentiability order holds, also on adjoining a frozen perturbation parameter. One can equivalently obtain smooth wave projections in the stable sheet by taking the limit of the base coordinate after $n$ steps pulled back by the inner map $n$ times. The errors decay exponentially with the stable distance, with center growth as small in exponential rate as needed. The same argument applies backwards. For a converging family of directions, uniform finite-order dependence follows by applying persistence with the direction as a parameter, or interpolating a rapidly convergent subsequence by a smooth curve through its limit. For the latter, take differences from the limit of norm below $2^{-j^2}$ and disjoint smooth bumps of widths $2^{-j-3}$ centered at $2^{-j}$.
* On each fixed time section the restricted symplectic form is a positive area density in $(I,x)$, since in the local canonical coordinates the normal graph contributes $O(\epsilon^2)$ to the form. Its time-one map $F$ on the closed annulus over $J_6$ preserves this finite area and has twist of constant sign. Indeed the inner equations in these coordinates are

$$
 \dot x=b_\epsilon(I,x,t)=\Omega(I)+O(\epsilon),\qquad
 \dot I=\epsilon c_\epsilon(I,x,t),\qquad
 c_\epsilon=-f_x(I,x,t)+O(\epsilon),                       \tag{1}
$$

where $f$ is the restriction of the perturbation to the unperturbed cylinder (cut off at the ends). The estimates hold in $C^1$. In (1) this follows by substituting the persistent graph into the full equations, as $H_0$ is separated in this chart.

**Regularity detail.** We give the estimate for the wave projections to make explicit why a spread in the normal rates causes no problem. Use the smooth local stable sheet from normal hyperbolicity, taking more than five derivatives in the persistence theorem. On this sheet write the time-one map as $T(z,s)=(B(z,s),S(z,s))$, with $z$ a coordinate on the extended center (including time and any frozen parameters), $s=0$ the center, and $F_c(z)=B(z,0)$. Choose $\lambda_0<1$ above the largest stable multiplier, and $\rho>1$ so close to one that $\lambda_0\rho^{20}<1$. In the unperturbed product chart one can make the center shear norm and its inverse strictly below $\rho$ by scaling the action coordinate. By decreasing the perturbation and the fiber radius and weighting any frozen parameter coordinates sufficiently heavily, we have

$$
 \|\partial_s S\|\le\lambda_0,\qquad \|DT\|,\ \|DF_c^{\pm1}\|\le\rho.
$$

This uses product eigenvector coordinates at the zero section. The center and the full sheet may be taken in finitely many uniform charts, or in the torus and trivial bundle coordinates of the extension.

Let $\pi$ denote center-coordinate projection. For $1\le k\le4$, derivatives of order $k$ of $T^n,F_c^{\pm n}$ are bounded by $C_k\rho^{kn}$ by induction in the chain rule (for $k>1$ the homogeneous factor is $\rho<\rho^k$). Write $S(z,s)=A(z,s)s$ by integrating $\partial_s S$ on the radius. The normal component of $T^n$ is a product of $n$ matrices $A\circ T^i$ applied to $s$. Differentiating the product up to order $k\le3$ leaves at least $n-k$ undifferentiated contractions, so the derivative of order $k$ is bounded by $C(1+n)^k\lambda_0^n\rho^{kn}$, also for $k=0$. The same bound holds for the order-$k$ derivative of $(B-F_c\circ\pi)\circ T^n$, by factoring out the normal component. Subtract consecutive terms of $F_c^{-n}\pi T^n$ by applying $F_c^{-n-1}$ to the two arguments $B\circ T^n$ and $F_c\circ\pi T^n$. Integrating the derivative between these nearby arguments and using the bounds just proved gives a $C^3$ difference at most $C(1+n)^3\lambda_0^n\rho^{10n}$. Indeed the outer derivatives cost at most $\rho^{4(n+1)}$, and three differentiations of the inner arguments and their difference cost at most $\rho^{3n}$ apart from the polynomial factor and contraction. The series converges. Its limit projection intertwines the maps, equals the identity on the center and gives exponential tracking by the contraction of $s$ and bounded derivative of the projection. Uniqueness at this fast rate follows by pulling back two tracking bases with inverse norm at most $\rho$ per step. This identifies the projection with the wave map, also equivariantly for bounded flow times. Apply the reversed construction to the unstable sheet.

## 3. A reachable frontier

We give the dynamical argument explicitly to specify what local channels must do. Work on time phase zero. A channel used below consists of an intersection of the unstable and stable sheets, transverse, on which the two wave projections are local diffeomorphisms to the cylinder. Its scattering map $S$ sends the incoming base point to the outgoing one. We use channels inside the tube with both bases interior, including their tails. In particular the strong unstable fiber of the incoming point is transverse to the stable sheet at the intersection. Indeed the tangent to the intersection projects isomorphically by the incoming wave projection and the fiber is its complementary kernel inside the unstable sheet.

**Frontier lemma.** If there is no desired orbit, there is an $F$-invariant essential graph in the interior over $J_3$ such that no connected subarc of it in a local channel domain has image meeting both strict sides of the graph.

**Proof.** For the cutoff dynamics let $R$ be the open set of section points reachable in a nonnegative integral time from the open part of the tube with $I<I^- -2\eta$, keeping the whole segment inside the tube. It cannot meet $I>I^+ +2\eta$. Otherwise take the first integer visit above $I^+ +\eta$ and the last integer visit below $I^- -\eta$ before it. Since $|\dot I|\le C\epsilon$ in the tube, the intervening segment including endpoints lies over $J_4$ and solves the original problem after an integer time translation.

Let $W$ be the set of bases in the annulus whose **local strong stable fiber** meets $R$. Use open fiber balls of fixed small radius, mapped strictly inside the next balls, with unit-time segments inside the tube and physical action within $\eta/4$ of the base at the section. Thus $W$ is relatively open by the stable foliation, contains the lower collar $I<I^- -2\eta$ (take the base itself) and misses $I>I^+ +9\eta/4$. Also $F W\subset W$. Recurrence for the finite smooth area implies $F\overline W=\overline W$, since recurrent points are dense in $W$ and their predecessors belong to its closure. Indeed if $F^{n_k}b\to b$ for $b\in W$, then $F^{n_k-1}b\in W$ converges to $F^{-1}b$.

We will prove the inclusion

$$
                  S(\overline W\cap\operatorname{dom}S)\subset\overline W       \tag{2}
$$

for the interior channels in question. The following local argument supplies the shadowing needed here. Straighten the two local sheets and their wave projections in coordinates $(s,b,v)$ with $b$ the base and $s,v$ the stable and unstable coordinates. On $v=0$ and on $s=0$ the new base is $F(b)$. Such a chart is obtained by extending the two fiber parametrizations from the axes, for example by adding their displacements from the common base in a tubular chart. The bundles are small perturbations of trivial eigenbundles. For one step use primes. On a sufficiently small box,

$$
 |s'|\le\lambda |s|,\quad v=V(s,b,v'),\quad |V(s,b,v')|\le\lambda |v'|,
 \quad \operatorname{dist}(b',F b)\le C |s||v|,\quad \lambda\,\operatorname{Lip}(F)<1. \tag{3}
$$

Here $0<\lambda<1$. The first two estimates follow from the hyperbolic linear blocks, the inverse function theorem and invariance of the axes. The third follows by a mixed derivative bound. For the last, at $\epsilon=0$ weight the action component of the base norm heavily to make the shear norm arbitrarily close to one, and then take $\epsilon$ and the box small. We use a slightly larger output chart so that the forward $s',b'$ are defined throughout the input box. Take the radius of the local stable fibers defining $W$ smaller than the stable radius of this box. On the working annulus the box can be chosen inside the tube with its one-step segments. The same local estimates on the extended center are available for auxiliary inputs of the construction.

Take an incoming base $b_*$ in $\overline W$ and a point of its channel. Go back $N$ integer steps to a point on the local unstable axis of $b_0=F^{-N} b_*$. Take $N$ large enough that this point is well inside the box. The returning stable sheet there is a graph $v=\psi(s,b)$ by the fiber transversality. After $N+M$ forward steps, nearby points of that returning sheet lie inside the open local stable fiber balls defining $W$, with projected bases near $F^M S(b_*)$, for some large fixed $M$. All these finite segments remain in the tube.

Approximate $b_0$ by recurrent points $b$ of $W$ and take $(s_0,b,0)\in R$ in their stable fiber. For each such $b$ sufficiently close and large return times $n$ with $F^n b\to b$, there are points of $R$ near $(s_0,b,0)$ reaching the returning sheet in $n$ steps. Here are details. Extend $\psi$ continuously by a cutoff within the unstable ball, keeping it unchanged near $(0,b_0)$. On a product of $n+1$ closed unstable balls with variables $v_0,\ldots,v_n$, compute $s_i,b_i$ forward using the input $v_i$ and initial $(s_0,b)$, and replace the variables simultaneously by

$$
 V(s_i,b_i,v_{i+1})\quad(0\le i<n),\qquad \psi(s_n,b_n).
$$

The base can be taken on the extended circle in this computation. This continuous self-map has a fixed point by Brouwer. At the fixed point the orbit is genuine,
$|s_i|\le C\lambda^i,\ |v_i|\le C\lambda^{n-i}$, and

$$
 \operatorname{dist}(b_i,F^i b)\le C\lambda^n\sum_{l=0}^{i-1}\operatorname{Lip}(F)^l=o(1)
 \quad(0\le i\le n).
$$

The base orbits here stay away from the auxiliary ends because of the unperturbed collars. The estimates therefore also keep the segments in the working tube. For fixed $b$ and large returns, the initial point lies in the open $R$, and the terminal point is on the unmodified graph near $(0,b,\psi(0,b))$. Now let $b\to b_0$ along the approximants, choosing the return errors tending to zero. Following the remaining $N+M$ steps and projecting to the stable base gives $F^M S(b_*)\in\overline W$. Invariance proves (2).

Let $C$ be the connected component of $\overline W$ containing the bottom circle. It is an invariant continuum. The component of its complement containing the top circle is an invariant upper annulus. Indeed, collapsing the two end circles to poles gives a complementary domain of a continuum in the sphere, which is simply connected (its complement is connected), hence a disk. Restoring the upper circle gives the half-open annulus. By Birkhoff's theorem in the form [4, Theorems 1.1 and 3.1], its frontier $\Gamma$ is an invariant Lipschitz graph. The result applies to either sign by inversion and to our area by straightening the positive density vertically (integrate it up each fiber, normalize, and reparametrize angle by the marginal density). These changes preserve the twist sign. The collar bounds place $\Gamma\subset C$ over $J_3$, and $C$ has no point strictly above $\Gamma$. If the image of a connected subarc met both sides, it would meet $\Gamma$, hence by (2) belong entirely to $C$, a contradiction. $\square$

## 4. The splitting and the kick

In the lift write $H_1(P,q,I,x,t)=(h+g)(P-aI,q,I,x+a\cdot q,t)$. For $I\in J_3$ put

$$
 \begin{aligned}
 z&=(x,t),\quad D=\Omega(I)\partial_x+\partial_t,\quad
 \Phi^u z=(x+\Omega(I)u,t+u),\\
 \Delta v(x,t)&=v(x+\alpha,t)-v(x,t),\\
 A(u,I,z)&=H_1(P^0(u),Q(u),I,x,t),\qquad f(I,z)=H_1(0,0,I,x,t),\\
 M(I,z)&=\int_{\mathbb R}\left[A(u,I,\Phi^u z)
       - f(I,\Phi^u z+(\alpha\mathbf{1}_{u>0},0))\right]\,du,\\
 K(I,z)&=D M(I,z)-\Delta f(I,z).
 \end{aligned}                                                        \tag{4}
$$

The two tails converge exponentially, also after any fixed finite number of real derivatives, allowing polynomial factors in $u$. In particular these data depend continuously in those norms on the perturbation. The function $K$ has torus mean zero.

A **simple point** means $K=0,\ DK\ne0$. In a lift set $x=r+\Omega(I)t$. Near a simple point the zero set is a graph $t=\tau(I,r)$. There is a local channel on the time-zero section parametrized by incoming action and angle near $(I,r)$. At the intermediate time of the pulse, in incoming wave coordinates $(I,x,t)$ its equation is $K_\epsilon=0$ with $K_\epsilon=K+o(1)$ in $C^1$, and the outgoing wave coordinates there satisfy

$$
              I_+=I-\epsilon M_x(I,x,t)+o(\epsilon),\qquad
              x_+=x+\alpha+O(\epsilon).                             \tag{5}
$$

Times here can be lifted on any fixed bounded interval. Passing to the time-zero section means transporting **both bases** by the inner flow backwards by the lifted pulse time.

We justify these assertions, including the signs. Cut the full time-extended flow by $q_1=Q_1(0)$ near the pulse, which is transverse by monotonicity. Use
$E=s_1(P_1^2/2+V_1(q_1)-V_1(0))$ as normal coordinate in the active pair. At fixed physical section coordinates $(I,x,t)$ the two sheets in the remaining normal directions have parameters of dimension $d-1$ each. At zero perturbation these are respectively the unstable and stable directions for the other pendula. Their difference is an isomorphism onto the $2(d-1)$ inactive coordinates, since the unperturbed flow is a product in the lift. Match those coordinates by the implicit function theorem. There remains one scalar gap $E^u-E^s$. This construction includes $d=1$, with no inactive equations.

The gap vanishes at zero perturbation. Its first derivative is

$$
 -\int_{\mathbb R}(\partial_u A)(u,I,\Phi^u z)\,du
       =D M-\Delta f .                                              \tag{6}
$$

Indeed $\dot E=\epsilon\{E,H_1\}$, and on the zero-order pulse this bracket is minus differentiation in the pendulum time at **fixed** rotor and time phases. The energy of a tracking point on the cylinder is $O(\epsilon^2)$ since $dE$ vanishes at the saddle. Subtract the tracking trajectory on each half line and integrate from the past for the unstable sheet and from the future for the stable one. At order zero their bracket terms on the cylinder vanish. For the last equality in (6), on each half line differentiate the integrand of $M$ in $u$ totally. The integrated endpoint contributions are $A(0)-f$ on the negative half and $-A(0)+f(x+\alpha,t)$ on the positive half. This gives $\int\partial_u A=\Delta f-DM$. In particular dropping the jump would change the resonance analysis.

For the action, integrate $\dot I=-\epsilon (H_1)_x$ with the same subtractions. The pulse action minus the past base action gives the negative half of $-\epsilon M_x$ to first order, and the future base action minus the pulse action gives the positive half. This proves (5) on the intersection. In these tail calculations the subtracted functions are bounded by an integrable exponential uniformly for the matched points, by tracking after a fixed finite flight. Thus the first variations follow by dominated convergence. The sheet gap itself is smooth jointly with the parameter by finite-time continuation of the local sheets, so dividing by $\epsilon$ gives the stated $C^1$ convergence by Taylor's formula. Replacing the section coordinates by incoming wave coordinates is a near-identity change in $(I,x,t)$ at this section. The outgoing coordinates at zero perturbation use the lift reset, explaining the rotation in (5).

Finally the level equation for the divided gap, pulled back by following an incoming base from phase zero to time $t$, has $t$ derivative $DK$ at the limiting root. It solves for $t$ and gives transversality after matching the inactive coordinates. In detail, the Jacobian for the matching equations has the invertible inactive block and the remaining derivative along the incoming time variable is $\epsilon(DK+o(1))$ after elimination. The resulting intersection has dimension two on the pulse section and dimension three on saturating by the flow. Flowing the intersection back to phase zero is regular because the pulse section is transverse to the flow. Its incoming projection is locally invertible by the construction, and its outgoing projection tends in $C^1$ to $(I,r)\mapsto(I,r+\alpha)$, also locally invertible. Equivalently the kernel in the section of the incoming wave projection on the intersection is zero. This proves all the channel properties used in Section 3. The tails and the bounded middle piece are in the chosen tube for small perturbations.

## 5. Generic conditions on the limiting data

All the conditions in this section can be met simultaneously on a dense subset of the given potential space for **each** fixed $h$. We first give the perturbation argument.

At any fixed $I$, the variation of $M$ with $f$ fixed can realize *every real trigonometric polynomial* in $(x,t)$. For the complex mode $(k,l)$ use

$$
 \delta g=\rho(q_1)e^{2\pi i(k\varphi+lt)},\qquad \rho(0)=0.
$$

The multiplier of the corresponding mode in $\delta M$ is

$$
 \int_{\mathbb R}\rho(Q_1(u))
    e^{2\pi i[k a_1 Q_1(u)+(k\Omega(I)+l)u]}\,du.                     \tag{7}
$$

A nonnegative smooth bump on a sufficiently short interior subarc gives a nonzero integral, since the lifted orbit traverses it once and its phase lies in an open semicircle. Approximate the bump in $C^1$ by trigonometric polynomials and subtract their values at zero. The functional is continuous on that vanishing subspace by exponential decay. Thus a trigonometric $\rho$ works. Scaling and taking real and imaginary parts gives the claim including the constant mode. Variations independent of $q$ can prescribe any trigonometric polynomial variation of $f$ as well. Their accompanying variation in $M$ does not interfere with independent control of its finite jets. In particular values and jets of $M$ at finitely many distinct points can be freely assigned with $f$ fixed, since smooth interpolation followed by trigonometric approximation is onto in the finite-dimensional jet space by linearity. This argument only uses fixed finite-norm directions in $P_\sigma$ with arbitrarily small coefficients. It requires no density of polynomials in the strip supremum norm.

We repeatedly use the following elementary form of transversality. For equations depending smoothly on finitely many configuration variables, if the perturbation derivatives span the target at each configuration, finitely many directions suffice on each compact piece by continuity. Add their small linear combination. The equation manifold in parameters and configuration is smooth by submersion. Sard's theorem applied to projection on parameters gives transversality for almost all parameters, hence avoidance when the equation count exceeds the configuration dimension. Absence of zeros on the compact piece is open. Use countably many compact pieces in coordinate neighborhoods, separating any required distinct points and bounding noncompact variables. For equal-dimensional cases one can impose transversality on compact pieces by the same proof, excluding nonregular zeros. Interval endpoints may be handled in an extended interval. Baire's theorem then gives density. All the configuration spaces exhausted here are finite dimensional. No separability assumption on the potential Banach space is used.

Impose the following conditions.

**(A) Two triple zeros are excluded.** At no $I\in J_3$ are there two distinct points $z_1,z_2$ where

$$
                  K=DK=D^2K=0 .
$$

There are six equations on five variables. With $f$ fixed the jets $DM,D^2 M,D^3 M$ at the two points vary freely.

**(B) Four equal stationary values along a flight are excluded.** At no $I\in J_3$, $r\in\mathbb T$ and real $u_1<u_2<u_3<u_4$ with $z_i=\Phi^{u_i}(r,0)$ pairwise distinct do we have

$$
 K(I,z_i)=0\quad(1\le i\le4),\qquad
 \int_{u_1}^{u_i}K(I,\Phi^v(r,0))\,dv=0\quad(2\le i\le4).             \tag{8}
$$

There are seven equations on six variables. With $f$ fixed their variations are four directional derivatives of $\delta M$ and three differences $\delta M(z_i)-\delta M(z_1)$. This is onto even for arbitrarily long fixed flights. The exhaustion does not require a uniform bound on return times.

The remaining conditions apply separately to the countably many actions with $\omega=\Omega(I)=p/q$ in lowest terms, $q>0$. Let

$$
 \Pi v(z)=q^{-1}\int_0^q v(\Phi^u z)\,du,\qquad
 \xi=qx-pt\bmod 1,\qquad \Pi f=F_0(\xi),\qquad \delta=q\alpha\bmod 1.
$$

Here $\Pi$ is a projection to functions of the closed-orbit label $\xi$. It commutes with translations and $\partial_x$.

**(C) If $\delta\ne0$**, require $F_0$ Morse with distinct critical values, and
$H(\xi)=F_0(\xi+\delta)-F_0(\xi)$ to have only simple zeros. Require also

$$
                       H(\xi)=K(z)=DK(z)=0                          \tag{9}
$$

to have no solution. The freedom in $f$ includes all trigonometric polynomials of $\xi$. Degenerate critical points, pairs of equal critical values at distinct critical points, and multiple zeros of $H$ have respectively $2,3,2$ equations in $1,2,1$ variables. The two evaluation points for $H$ are distinct. In (9) the first equation is controlled through $f$ and the last two independently through $M$. There are three equations in two variables. As $H$ has mean zero, it has a zero and changes sign there. On each such leaf $\Pi K=-H=0$ and (9) ensures that $K$ has simple zeros on it.

**(D) If $\delta=0$**, then $\Pi\Delta f=0$. Define

$$
 W_0(z)=-q^{-1}\int_0^q u\,\Delta f(\Phi^u z)\,du,\qquad
 B_0=M+W_0.                                                         \tag{10}
$$

Integration by parts gives $DW_0=-\Delta f$, $\Pi W_0=0$ and $D B_0=K$. Require $B_0$ to be Morse. Its first derivatives vary freely through $M$ with $f$ fixed, so transversality of its gradient to zero gives this condition. Also
$\sum_{i=0}^{q-1}W_0(x+i\alpha,t)=0$ by telescoping.

Denote the dense intersection just constructed by $\mathcal D_h$.

## 6. What a sequence of frontiers implies

Fix a limit $g\in\mathcal D_h$. Suppose there are $g_j\to g$, $\epsilon_j\downarrow0$ failing the assertion at those parameters. Use the graphs $\Gamma_j$ of Section 3. We will use (4) for the limiting perturbation. First we record their quantitative flatness.

**Slope estimate.** In the time-zero coordinates the Lipschitz constants are $O(\sqrt{\epsilon_j})$. To see this write $e=\sqrt{\epsilon_j}$ and consider the variational equation of (1) in $(\delta x,\delta I/e)$ over slow time $e t$. Its matrix has entries

$$
 \begin{pmatrix} O(e)&\Omega'(I)+O(e^2)\\ O(1)&O(e)\end{pmatrix}.
$$

Over $n=\lfloor c/e\rfloor$ steps in either direction, $c>0$ fixed small, the derivative in these coordinates is the identity plus the matrix integral with remainder $O(c^2)$ by the bounded-coefficient integral equation. The upper right entry has opposite signs for the two directions and absolute value at least $c\min|\Omega'|/3$ for small $e$. The upper left entry stays bounded. Since $F^{\pm n}$ preserve the graph and act by orientation-preserving circle homeomorphisms on it, the two lifted angle increments for an ordered pair of graph points are nonnegative. Integrating each first row on the straight segment between their lifts bounds both signs of $\Delta I/e$ by a constant times the initial angle increment. This proves the estimate, with $\Delta I$ here denoting the increment between the two points.

Suspending by the inner flow yields a periodic Lipschitz graph $I=Y_j(x,t)$, since for bounded time the horizontal derivative along the initial graph is $1+O(e)$ almost everywhere. Its $x$ and $t$ Lipschitz bounds are $O(e)$ by (1). Passing to a subsequence $Y_j\to I_*$ uniformly for some $I_*\in J_3$ (in fact with room by the collar bounds). From now on $D,\Phi,M,K,f$ without action arguments are evaluated at $I_*$ and $\omega=\Omega(I_*)$.

Define

$$
 d_j=\frac{Y_j(x+\alpha,t)-Y_j(x,t)}{\epsilon_j},\qquad
 U_j=d_j+M_x,\qquad b_j=b_{\epsilon_j}(Y_j(x,t),x,t).               \tag{11}
$$

The graph equation is $(\partial_t+b_j\partial_x)Y_j=\epsilon_j c_{\epsilon_j}(Y_j,x,t)$ almost everywhere. We have $b_j\to\omega$ uniformly and $\|\partial_x b_j\|_\infty=o(1)$. Subtracting the translated and original graph equations gives

$$
 (\partial_t+b_j\partial_x)d_j=-\Delta f_x+o(1)+a_j d_j,
 \qquad
 (\partial_t+b_j\partial_x)U_j=K_x+o(1)+a_j U_j,\qquad
 \|a_j\|_\infty=o(1).                                               \tag{12}
$$

Indeed the velocity difference is a bounded divided difference of $\Omega$ times $\epsilon_j d_j$, plus $O(\epsilon_j)$. Its multiplier after division by $\epsilon_j$ is $-\partial_xY_j(x+\alpha,t)=O(e)$. The $o(1)$ errors in (12) are in essential supremum. These equations apply uniformly on the torus. Along characteristics of $(b_j,1)$, either one-sided bound on $d_j$ or $U_j$ propagates for any bounded time in either direction, with a changed constant by the integrating factor formula. This holds initially on almost every characteristic by the locally bi-Lipschitz flow coordinates and then as inequalities by continuity. In particular, a bound from below by $-o(1)$ propagates over a small time $s$ to $-o(1)-C|s|$, and likewise for the other sign.

**Arc test.** Choose any sufficiently short compact interval on a simple zero arc, written

$$
                        z(r)=(r+\omega\tau(r),\tau(r)).
$$

Use an interval inside a slightly larger simple chart. Follow the incoming graph points $(Y_j(r,0),r)$ to their pulse times $\tau_j(r)$ as in Section 4. With $X_j(r,t)$ the angle reached along $b_j$ from $r$, the points
$z_j(r)=(X_j(r,\tau_j(r)),\tau_j(r))$ converge uniformly to $z(r)$. The times solve a regular implicit equation in incoming action and angle evaluated on the graph, so they are continuous. At this time the difference between the outgoing action and the height of the graph at the outgoing angle is

$$
                 -\epsilon_j\big(U_j(z_j(r))+o(1)\big).             \tag{13}
$$

This follows from (5) because a horizontal $O(\epsilon_j)$ error costs $o(\epsilon_j)$ in graph height. Transporting the outgoing point back to the section preserves the side of the suspended graph by uniqueness of the inner flow. Hence by the frontier lemma on this connected arc there is a sign $\sigma_j=\pm1$ for which

$$
                  \sigma_j U_j(z_j(r))\ge -o(1)                    \tag{14}
$$

uniformly. On any one chosen arc we may take a subsequence of constant sign. There is no claim of a common sign for different arcs.

Here is a useful precise trace consequence. Suppose $U_j$ are locally bounded in $L^1$ around the arc and converge weakly as measures there to $U\in L^1$ with $D U=K_x$. In straight coordinates $(r,t)\mapsto(r+\omega t,t)$ the limit has a representative

$$
             U(r+\omega t,t)=u(r)+\int_{t_0}^{t} K_x(r+\omega s,s)\,ds          \tag{15}
$$

with $u\in L^1_{\rm loc}$. Then $\sigma U(z(r))\ge0$ for almost every interior $r$, on a subsequence with sign $\sigma$. Indeed in any smaller arc and the open band $|t-\tau(r)|<l$ the initial angle along the actual characteristic differs from $r$ by $o(1)$ uniformly. The time distance to its actual hit is at most $l+o(1)$. Equation (12) gives $\sigma U_j\ge -Cl-o(1)$ throughout this band. Passing to the weak limit against nonnegative tests gives $\sigma U\ge-Cl$ almost everywhere on that band. For a countable sequence $l\downarrow0$, Fubini and continuity in $t$ of (15) for almost every fixed $r$ give the assertion. This argument avoids taking traces of a weak limit on a moving curve without transverse control.

## 7. Irrational limiting frequency

Suppose $\omega$ is irrational. There is at least one simple point. Indeed $K$ is not identically zero by (A), has mean zero, and hence takes both signs. By (A) at most one point can satisfy $K=DK=D^2K=0$. A dense line avoiding this point meets both signs, and a nonsimple zero on it with $D^2K\ne0$ cannot change sign. Such zeros are isolated, so a simple zero exists.

Use (14) on one simple arc, fixing the sign by passage to a subsequence. The translates of the interior of this arc by bounded flow times cover the torus for some finite bound. To see this, a short open flow box based on the arc meets every orbit by minimality, and finitely many translates of the box cover by compactness. The same covering by actual hits with bounded times holds for large $j$ by using smaller boxes compactly inside larger ones, $b_j\to\omega$, and uniform convergence of the hit times in the incoming coordinates. More explicitly in a box, each point is on the characteristic from an initial angle in the larger interval, so it is reached from its hit by a bounded time. By (12), $\sigma U_j\ge-C$ everywhere. But $\int_{\mathbb T^2}U_j=0$ by translation and periodicity. Thus $\|U_j\|_1\le 2C$.

Take a subsequential weak measure limit $\mu$. Equation (12), integrated by parts, implies

$$
                          D\mu=K_x,\qquad \int d\mu=0 .             \tag{16}
$$

In fact the terms involving $b_j-\omega$, $\partial_x b_j$ and $a_j$ vanish against smooth tests by the $L^1$ bound. For any fixed time the translate of $\mu$ differs from $\mu$ by a smooth density, by integrating (16). The singular part in its Lebesgue decomposition is therefore invariant under every $\Phi^u$. A finite signed invariant measure for this irrational linear flow is a constant times Haar measure, since translation multiplies its $(k,l)$ coefficient by $e^{2\pi i(k\omega+l)u}$ up to the choice of translation sign, and $k\omega+l$ is nonzero at every nonzero index. The singular part is zero. Write $\mu=U\,dx\,dt$.

There is a continuous periodic function $B$ with

$$
                            B_x=U,\qquad D B=K.                     \tag{17}
$$

Indeed the form $U\,dx+(K-\omega U)\,dt$ is closed in distributions by (16) and both coefficients have zero mean. For each nonzero Fourier index $(k,l)$ the compatibility relation is $(k\omega+l)\widehat U=k\widehat K$. Thus we can define a periodic distributional primitive with mean zero by

$$
  2\pi i\,\widehat B(k,l)
      =\frac{k\widehat U+l(\widehat K-\omega\widehat U)}{k^2+l^2}.
$$

The denominator is at least one, and multiplying back by the two derivative symbols verifies (17). In straight coordinates on a box this primitive is

$$
 B(r+\omega t,t)=b(r)+\int_{t_0}^{t}K(r+\omega s,s)\,ds.
$$

Here $b$ has locally integrable weak derivative by $B_x=U$ (average the formula in $t$ against a smooth weight of integral one). Thus $b$ has an absolutely continuous representative. These continuous local representatives agree on overlaps. In particular integration of $DB=K$ holds on **every** flow line, and along a simple zero arc the derivative of $B(z(r))$ almost everywhere is $U(z(r))$ in (15), since the endpoint term $K(z(r))\tau'(r)$ vanishes.

Since $K$ is nonzero somewhere, $B$ is nonconstant and has distinct maximum and minimum values. At either extremum $K=0$. If $DK=0$ there, $D^2K=0$ as well, since a nonzero third derivative of $B$ along the line with the first two zero precludes an extremum. By (A) at least one of the two extrema is therefore at a simple point. Take a short simple arc with that point in its interior. Pass to a further subsequence for its sign in (14), retaining the same limit. The trace consequence and absolute continuity imply that $B$ is monotone on this arc. Since it attains a global extremum in the interior, it is constant on a nonempty open subarc.

An irrational line starting at time phase zero meets this transverse subarc arbitrarily often. For example its positive orbit enters an interior flow box based on the subarc at arbitrarily late times, and each visit gives a hit within a bounded time. Four separated hits are at distinct points by irrationality. Their $K$ values vanish, and integrating (17) gives all three zero integrals in (8). This contradicts (B). This proof includes Liouville frequencies.

## 8. Rational frequency, translation within a leaf

Now $\omega=p/q$ and $q\alpha$ is integral. Take an extremum of the Morse function $B_0$ in (10). It is a simple point of $K$ since the definite Hessian of $B_0$ is nonzero on the flow direction. Choose an arc through this point and fix its sign in (14). On a thin open annulus of closed leaves around that leaf, (12) gives a uniform one-sided bound on $d_j$. Indeed the arc is transverse, and with a slightly shorter transverse interval the entire family of leaves is covered by flow boxes reached by times bounded by $q$ plus a fixed margin. The same compact covering argument as in Section 7 applies. Shrink to a band defined by $\xi$ alone, which is invariant under translation by $\alpha$.

The exact identity

$$
                    \sum_{i=0}^{q-1} d_j(x+i\alpha,t)=0              \tag{18}
$$

then gives a two-sided uniform bound throughout the band. A weak limit $d$ there satisfies $D d=-\Delta f_x$ by (12). Also (18) passes to the limit. The difference $d-(W_0)_x$ is invariant along each closed leaf in the distributional sense, hence is a function of $\xi$ almost everywhere (use averaging over a period). Its sum over the $q$ translations is zero by (18) and (10). Since all translations preserve $\xi$, the difference is zero. Thus $U_j$ has subsequential limit $(B_0)_x$ there.

The trace consequence now gives a single weak sign for the derivative of $B_0$ along the simple arc in a neighborhood of its extremum. This is impossible because the restriction has a strict nondegenerate extremum at the interior point by definiteness of the Hessian. Notice that this argument determines the correction locally without a detuning estimate and without a regularity assumption on the invariant graph beyond Section 6.

## 9. Rational frequency, translation between leaves

Let $\omega=p/q$ with $\delta=q\alpha\bmod1\ne0$. Choose a simple zero $\xi_0$ of $H$ from (C) and a simple point of $K$ on that leaf. Taking an arc and subsequence as before gives on a whole fixed open band $\xi\in J$ about $\xi_0$ the inequality

$$
                 \sigma [Y_j(x+\alpha,t)-Y_j(x,t)]\ge -C\epsilon_j .           \tag{19}
$$

Only bounded propagation around the original leaves is needed for (19).

Set $A_*(y)=L(y)-L(I_*)-\omega(y-I_*)$. The projected energy has the following expansion uniformly in the orbit label.

$$
                   \Pi A_*(Y_j)+\epsilon_j F_0(\xi)=c_j+o(\epsilon_j) .         \tag{20}
$$

Indeed, (1) and the slope estimate give in the weak sense with uniform essential error

$$
             D Y_j+\partial_x\{A_*(Y_j)+\epsilon_j f(I_*,x,t)\}
                    =o(\epsilon_j).
$$

The velocity correction $O(\epsilon_j)$ multiplies $\partial_xY_j=o(1)$, and $c_{\epsilon_j}(Y_j,x,t)\to -f_x(I_*,x,t)$ uniformly. Averaging kills the $D$ derivative and leaves a periodic function with $x$ derivative $o(\epsilon_j)$. Since it is a function of $\xi$ alone, integration gives (20). In particular

$$
 \Pi\big[A_*(Y_j(x+\alpha,t))-A_*(Y_j(x,t))\big]
                         =-\epsilon_j H(\xi)+o(\epsilon_j).                    \tag{21}
$$

We show that, after shrinking $J$ about $\xi_0$ and passing to a subsequence, all the segments between $Y_j(x,t)$ and $Y_j(x+\alpha,t)$ over this band lie on **one fixed side** of $I_*$. If $\|Y_j-I_*\|_\infty/\sqrt{\epsilon_j}$ tends to infinity along a subsequence, this follows globally from the $O(\sqrt{\epsilon_j})$ oscillation, fixing the side by a subsequence. Otherwise take a bounded subsequence. The functions $(Y_j-I_*)/\sqrt{\epsilon_j}$ are uniformly Lipschitz and bounded, so converge along a subsequence uniformly to $Z$. Writing $Z_j=(Y_j-I_*)/\sqrt{\epsilon_j}$, the graph equation gives $DZ_j=\sqrt{\epsilon_j}c_{\epsilon_j}+(\omega-b_j)\partial_x Z_j=o(1)$ in essential supremum. Thus $D Z=0$ and $Z=Z(\xi)$. Divide (20) by $\epsilon_j$ and use Taylor's formula to obtain

$$
                       \tfrac12\Omega'(I_*) Z(\xi)^2+F_0(\xi)=c .                \tag{22}
$$

For positive twist, $c\ge\max F_0$ and for negative twist $c\le\min F_0$. Any zero of $Z$ must be at the unique corresponding extreme of $F_0$ by (C). Thus $Z$ has constant strict sign off at most one point, since removing one point leaves the circle connected. At $\xi_0$ and $\xi_0+\delta$ the values of $F_0$ are equal and the labels distinct. Neither can be the unique relevant extreme. Both values of $Z$ are nonzero and of the same sign. Continuity and uniform convergence prove the assertion on a smaller band.

It follows from $A_*'(y)=\Omega(y)-\omega$ and twist that $A_*'$ has one fixed sign $\kappa$ on these segments and tends uniformly to zero there. The fundamental theorem of calculus and (19) imply

$$
      \kappa\sigma\,[A_*(Y_j(x+\alpha,t))-A_*(Y_j(x,t))]\ge -o(\epsilon_j)
$$

throughout the band. Average and use (21). This forces $-\kappa\sigma H(\xi)\ge0$ on both sides of its simple zero, which is impossible. The argument includes the limiting separatrix value of the energy in (22).

## 10. Quantifiers and scope

Every limiting frequency has led to a contradiction. For each $g\in\mathcal D_h$ there must therefore exist a neighborhood $V_g$ in the prescribed Banach norm and a number $e_g>0$ such that the conclusion holds for every $g'\in V_g$ and every $0<\epsilon<e_g$. Otherwise a failure could be chosen with $\|g'-g\|<1/j$ and $\epsilon<1/j$, giving precisely the sequence excluded above. The union of these neighborhoods is open and dense. The argument never perturbs the prescribed $h$ and all genuine orbit segments retained at the end use the original Hamiltonian. This proves the theorem.

The proof uses the supplied positive-width extension on the closure of the product homoclinic branch. It does not assert the same conclusion for data specified solely along a synchronized orbit without a neighborhood of the homoclinic manifold. It gives neither an effective diffusion time nor a numerical lower bound on the perturbation threshold.

## 11. An explicit example outside the generic conditions

For an independent check take $d=1$, $s=1$, $\lambda=1/4$, $G=17I^2/32$,

$$
 V(q)=\frac{\nu^2}{4\pi^2}\cos(2\pi q),\quad \nu=16,\quad
 h=0,\quad g=(1-\cos(2\pi q))(\cos(2\pi\varphi)+\cos(2\pi t)).
$$

Here $\Omega=I$, the increasing branch gives $\alpha=1/4$, and $g$ is not invariant under the shift. We claim diffusion across $[-1/2,1/2]$ for all sufficiently small positive perturbation sizes. Take $J_6\subset[-1,1]$. The entire first jet of $g$ vanishes on the cylinder, which stays invariant with unchanged inner motion even with the cutoff. Every invariant graph there is horizontal, by applying the order argument of Section 6 to the exact iterates with shears $\pm n$ and sending $n$ to infinity. In particular (C) fails but the graph correction vanishes exactly.

The lifted orbit $Q(u)=2\arctan(e^{\nu u})/\pi$ solves $\dot Q=(\nu/\pi)\sin(\pi Q)$ and $1-\cos(2\pi Q)=2\,\mathrm{sech}^2(\nu u)=m(u)$. Symmetry $Q(-u)=1-Q(u)$ gives

$$
 M=A(I)\cos(2\pi(x+1/8))+B\cos(2\pi t),\quad
 A=\int m(u)\cos(2\pi Iu+\tfrac{\pi}{2}(Q(u)-1/2))\,du,\quad
 B=\int m(u)\cos(2\pi u)\,du .
$$

All integrals here are over the real line. We have $\int m=4/\nu$ and $\int u^2m\le4/\nu^3$ by $m\le8e^{-2\nu |u|}$. As $\cos(a+b)\ge1-a^2-b^2$ and $|\tfrac{\pi}{2}(Q-1/2)|\le\pi/4$, both amplitudes obey

$$
                A,B\ \ge\ \frac4\nu\left(1-\frac{\pi^2}{16}
                                   -\frac{4\pi^2}{\nu^2}\right)>\frac1{20}.
$$

At $x=-1/8,t=0$ there is a definite maximum, so $K=DM=0$ and $DK<0$. In coordinates $(r,t)$ of Section 4 the Hessian divided by $-(2\pi)^2$ is
$\left(\begin{smallmatrix} A&IA\\IA&I^2 A+B\end{smallmatrix}\right)$ with determinant $AB$. The restriction of $M$ to the stationary arc has second derivative $-(2\pi)^2 AB/(I^2 A+B)<0$ there. Its first derivative along the arc is $M_x$, which therefore changes sign. If there were a sequence of frontiers, their horizontal actions would have a limit in $J_3$ and (13) would violate the frontier lemma on this arc at that limit. This proves the claim directly, including the strict endpoint inequalities.

## References and relation to previous work

1. [Generic Global Diffusion for Analytic a Priori Unstable Systems](https://doi.org/10.1007/s00220-025-05342-1), Communications in Mathematical Physics 406 (2025), 146. [Preprint](https://arxiv.org/abs/2412.11349). The uncoupled theorem and the phase-shift question.
2. [Invariant Manifolds](https://doi.org/10.1007/BFb0092042), Lecture Notes in Mathematics 583. Normal hyperbolicity, invariant manifolds and foliations.
3. [Global Melnikov Theory in Hamiltonian Systems with General Time-Dependent Perturbations](https://arxiv.org/abs/1710.01849), especially Appendices A–C on persistence, extensions and wave maps. Section 4 above derives the single-pulse formula with different asymptotes.
4. [Twist maps of the annulus: an abstract point of view](https://arxiv.org/abs/2210.11110), Theorems 1.1 and 3.1. Invariant annuli and their graph frontiers.
5. [Arnold Diffusion in A Priori Chaotic Symplectic Maps](https://arxiv.org/abs/1406.2945), especially Sections 3–5. Background on recurrence and the use of a twist map with scattering maps. Section 3 above proves the local crossing criterion used here directly.

The accompanying exact verifier checks finite identities, linear ranks and test instances. The general existence and limiting arguments are analytic proofs for expert review.
