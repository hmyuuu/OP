# Separatrix splitting for normal harmonics of an elliptic wire

**Partial Result for [PC-9702](https://openrsi.foundation/openrsi-physics/commons/p/PC-009702/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Adding a circular harmonic in the orthogonal plane gives the familiar integrable example when the initial wire is a circle. We prove that this construction fails at **every noncircular ellipse**, even allowing an arbitrary linear distortion of the added harmonic depending on its size. The most degenerate case is the double frequency. Its circular lift has zero first variation in the squared amplitude, and one can adjust the anisotropy to cancel two more orders.

Normalize the major semiaxis to one. Put $0<E<1$, $e=\sqrt E$, $b=\sqrt{1-E}$ and $a_E(\theta)=(\cos\theta,b\sin\theta)$. Here $E$ denotes squared eccentricity. Use the following obstruction.

**Property S.** The continuation of the major-axis two-cycle has a topological crossing of its stable and unstable branches. More precisely, for the square of the billiard map an unstable branch from one saddle passes across a stable branch of the other, with points on both sides. There is also a crossing in the opposite direction. Consequently **every continuous first integral nonconstant on every open set has infinitely many values at local extrema**, accumulating at its value on the two-cycle.

This rules out finitely many critical levels in the usual topological sense in which a regular point of a continuous integral is locally a coordinate. In fact one need only count local extrema as critical. We give the assertion about extrema explicitly because the question does not formalize criticality. If one imposes only a shape condition on fibers, allowing infinitely many local extrema along smooth ridges to count as regular, we make no assertion that this excludes such a function.

**Theorem 1 (uniform single harmonic obstruction).** Fix $E_0\in(0,1)$ and an integer $m\ge2$. There are a neighborhood of $E_0$ and $\eta>0$ such that all wires

$$
 \gamma(\theta)=\left(a_E(\theta), B\binom{\cos m\theta}{\sin m\theta}\right),
 \qquad B\in\mathbb R^{2\times2},\quad 0<\|B\|_F<\eta ,
 \tag{1}
$$

with $E$ in that neighborhood have property S. Here $\|\cdot\|_F$ is the Frobenius norm. This includes rank one, all phases, and changes of the axis ratio and orientation of the added harmonic at arbitrary rates. No differentiability of a path in this class is required. Similarities and reparametrizations preserve the conclusion. The bound can depend on $m$.

**Corollary (finite order stability).** Suppose a smooth path of the form (1) starts with $B(0)=0$, $B'(0)\ne0$, $E(0)=E_0$. Property S still holds for small nonzero parameter after adding an arbitrary smooth vector perturbation $\epsilon^{d+1}G(\epsilon,\theta)$, where

| Case | $d$ |
|---|---:|
| $m=2$ | 8 |
| $m=4$ and $E_0=1/3$ | 4 |
| All other cases | 2 |

These are also the sharp worst-case orders of the splitting in the size of the normal harmonic on a fixed compact focal arc as specified in §10.

**Theorem 2 (mixed directions and second jets).** Consider any smooth family with expansion in the smooth topology

$$
 \gamma_\epsilon(\theta)=
 (a_E(\theta)+\epsilon^2 g(\theta)+O(\epsilon^3),
 \ \epsilon f(\theta)+O(\epsilon^2)),
 \qquad f,g:S^1\to\mathbb R^2.
 \tag{2}
$$

* A nonconstant periodized potential specified in §5 gives property S for every sufficiently small nonzero $\epsilon$. This test succeeds on an open dense set of pairs $(f,g)$ in the smooth topology, even for $f$ alone with $g$ fixed.
* Suppose $f$ is a trigonometric polynomial of degree $m\ge2$ with complex vector coefficients $v_j$ in powers of $\exp(i\theta)$. Let $k$ be the largest $j\in\{2,\ldots,m\}$ with $v_m\cdot v_j\ne0$, if one exists, using the complex **bilinear** dot product. Whenever $k$ exists, property S holds for every trigonometric polynomial $g$ of degree at most $m+k-2$, including $g=0$.
* In particular every scalar trigonometric height of degree at least two in one normal direction works with $g=0$. In the polynomial setting with two normal directions and $\deg g\le m$, evasion of the obstruction requires the coefficients $v_2,\ldots,v_m$ to lie in one complex null line. This is only a necessary condition.

We use the distance generating function of [Wire billiards, the first steps, §2](https://arxiv.org/abs/1905.13617). The idea of detecting separatrix splitting by periodized variations and complex poles is classical for planar perturbations, see [Poincaré–Melnikov–Arnold method for analytic planar maps](https://doi.org/10.1088/0951-7715/9/1/001). Here the normal variation of distance starts quadratically, the summands depend on two endpoints and cancellations require a higher order analysis. We derive the needed variation formula below. The original question is in [Integrable Billiards and Related Topics, §9.7, question 2](https://doi.org/10.1137/25M1804078).

## 2. Crossings force infinitely many extremal values

Let $T$ denote the wire map, $P,Q$ the two saddles of $F=T^2$. A crossing from $Q$ to $P$ gives one from $P$ to $Q$ by applying $T$. Any continuous $T$-invariant function $I$ takes the same value $c$ on both saddles and all their stable and unstable manifolds, by taking forward or backward limits.

Here is a small disk argument valid also for a crossing with zero angle. Straighten the two local invariant axes of $F$ at $P$, with unstable axis horizontal. Pass to $F^2$ if necessary to have positive eigenvalues. Locally the map is $(xA(x,y),yB(x,y))$ with $A>1+\delta$ and $0<B<1-\delta$ for some $\delta>0$, by invariance of the axes and differentiability. The inverse has analogous estimates with the coordinates exchanged. Work in arbitrarily small closed boxes whose images and preimages are still inside the coordinate chart.

A compact arc of $W^u(Q)$ crosses the local vertical axis with endpoints of opposite horizontal signs. To place it in the box, advance a crossing on $W^s(P)$ until it is on the local stable axis and take a small subarc. If the opposite sides are separated by a coincident segment, advance the entire compact intervening segment along the stable manifold into the box, then take endpoints just outside it. Such a point or segment exists for two graphs whose difference takes both signs. Indeed, between opposite signs take the first point in the closure of the second sign and the last point in the closure of the first sign preceding it. The arc misses the horizontal axis since $W^u(P)$ and $W^u(Q)$ are disjoint.

Iterate and clip to obtain arcs spanning the box left to right with heights tending uniformly to zero. In detail, if the arc has endpoints at horizontal coordinates $\pm a$, the image reaches both $\pm\min((1+\delta)a,\rho)$ where $\rho$ is the box half-width. Restrict between a last hit of the left target and a first subsequent hit of the right one. Heights contract at each iteration. Each compact spanning arc has positive distance from the horizontal axis, so two disjoint such arcs can be chosen. Using the inverse and $W^s(Q)$ gives two disjoint bottom-to-top arcs.

By planar separation each vertical spanning arc meets both horizontals. Keep on each vertical a subarc connecting the two horizontals with no other horizontal contact in its interior. Join their endpoints along the horizontals. The result is a Jordan curve in $I^{-1}(c)$ bounding a disk in the box. If $I$ is nonconstant on every open set, an interior maximum or minimum differs from $c$ in every such disk. These values approach $c$ by continuity as the boxes shrink, so there are infinitely many of them. This proves the implication in property S.

## 3. Focal orbit and splitting formula

By the niceness and twist results of the wire paper above (in particular Corollary 2.7), our small perturbations define smooth maps. In (1) the projection gives embedding and Fourier independence forces nonplanarity. Use the positive chord length $L$ with momenta $p=-L_1$, $p'=L_2$. Stationarity at successive vertices is precisely the wire reflection law.

Define

$$
 \cos\theta(t)=\tanh t,\qquad \sin\theta(t)=\operatorname{sech}t,\qquad
 X(t)=e\tanh t,\qquad h=2\operatorname{arctanh}e .
$$

Use two charts indexed by $\sigma=\pm1$ with $\theta_+(t)=\theta(t)$ and $\theta_-(t)=\theta(t)+\pi$. A step in the charts goes from $(\sigma,t)$ to $(-\sigma,u)$. For general $t,u$ put

$$
 z=(t+u)/2,\quad q=\tanh((u-t)/2)/e,\quad
 U=\frac{E}{1+(1-Eq^2)\sinh^2 z},\quad X=X(t),\quad Y=X(u).
$$

For $\theta=\theta_\sigma(t)$, $\phi=\theta_{-\sigma}(u)$ the addition laws give

$$
\begin{aligned}
 Y-X&=2qU,& XY&=E-(1+Eq^2)U,\\
 \cos(\phi-\theta)&=2q^2U-1,& \cos(\phi+\theta)&=2U/E-1,\\
 L_0^2/4&=(1-q^2U)(1-U)& &=(1-qU)^2-U(q-1)^2 .
\end{aligned} \tag{3}
$$

For instance, with $v=eq$ and $d=\tanh z$, the sum of the two unflipped hyperbolic tangents is $2d(1-v^2)/(1-v^2d^2)$ and that of the two hyperbolic secants is $2\sqrt{(1-v^2)(1-d^2)}/(1-v^2d^2)$. Squaring with weights $1,b^2$ gives the length formula.

At $u=t+h$ we have $q=1$, and abbreviate $U$ to $U(z)=E/(1+b^2\sinh^2 z)$. Then

$$
 L_0=2+X-Y=2(1-U)=1-\cos(\phi-\theta),\qquad
 \sin(\phi+\theta)=-2b\sinh z\, U/E .
 \tag{4}
$$

In particular $K_0=L_0-2-X+Y$ vanishes there with its gradient and has strictly negative second $u$ derivative by (3). Thus $p_t=-X'(t)$ gives an orbit advancing by $h$ and changing chart at each step. It connects the ends of the major-axis cycle under $T^2$. The graph extends smoothly to the ends in ordinary angle and angle momentum since $p_\theta=e\operatorname{sech}t$ on each chart. The square acts along it by $t\mapsto t+2h$, so the endpoint tangent multipliers are $\exp(\mp 2h)$ as $t\to\pm\infty$. The other multiplier is reciprocal by area preservation. This verifies hyperbolicity.

### Variation of the splitting

Use a real parameter $\lambda$ and a smooth primitive $S_\lambda(t)$ with $S_0=-X(t)$, smooth in the angle up to both ends of each arc. Take this same primitive in the two charts. Write

$$
 K_\sigma(t,u)=L_{\lambda,\sigma}(t,u)-2-S_\lambda(u)+S_\lambda(t).
$$

Solve $K_{\sigma,u}=0$ near $u=t+h$ by the implicit function theorem to obtain $u_*(t)$ on compact intervals. Suppose that in smooth norms on compact intervals the stationary value satisfies

$$
 K_\sigma(t,u_*(t))=\lambda^j M_\sigma(t)+O(\lambda^{j+1}),\qquad j\ge1.
 \tag{5}
$$

Lower order terms constant in $t$ would also be harmless. In our applications $M_\sigma$ has a common limit $M_\infty$ at both ends independent of the chart, with exponential decay of the differences and their derivatives. For the continued branches in the $t$ coordinate we claim

$$
 p^u_\sigma(t)-p^s_\sigma(t)=
 \lambda^j\frac{d}{dt}\sum_{\ell\in\mathbb Z}
 [M_{(-1)^\ell\sigma}(t+\ell h)-M_\infty]+O(\lambda^{j+1}).
 \tag{6}
$$

The smooth stable manifold theorem with parameters gives smooth local branches at the continued saddles. Finite iteration and graphicality at parameter zero give the graphs over any prescribed compact $t$ interval for sufficiently small parameters. At the past end for the unstable branch and the future end for the stable one, use ordinary angle as base coordinate. The nonvertical tangents computed above give smooth local graphs on a fixed neighborhood even if the saddle moves. Thus every parameter Taylor coefficient of their $t$ momentum tends to zero at the respective end since $d\theta/dt=-\operatorname{sech}t$. The same holds for $S'_\lambda$.

For either branch let $d_\sigma=p_\sigma-S'_\lambda$ and let $u=v(t)$ be its actual next point. The generating equations yield

$$
 d_\sigma(t)=-K_{\sigma,t}(t,v),\qquad d_{-\sigma}(v)=K_{\sigma,u}(t,v).
$$

If $d=O(\lambda^i)$ with $i\ge1$, then $v-u_*=O(\lambda^i)$ by the second equation. The derivative in $u$ of $K_t+K_u$ vanishes at parameter zero on $u=t+h$ by differentiating $K_{0,u}(t,t+h)=0$. Hence through order $i$ the difference $d_{-\sigma}(v)-d_\sigma(t)$ equals the derivative of the stationary value. One may replace $v$ by $t+h$ in $d_{-\sigma}(v)$ at that order as well. Starting at $i=1$, each coefficient below $j$ is constant along the alternating shifts and vanishes by the end condition. At $i=j$ the difference equation has right side $M_\sigma'(t)$. Sum from the past for the unstable branch and from the future for the stable branch to obtain (6). This uses only Taylor coefficients at fixed compact intervals and their individual end conditions.

The potential in (6) is $2h$-periodic, and $h$-periodic if both chart functions agree. A nonconstant potential gives both signs of the splitting for every sufficiently small nonzero parameter by evaluation at two fixed points. The same reasoning works for a sequence of splittings divided by positive scalars converging on compact intervals to a nonzero periodic derivative. This supplies the crossing in §2 without assuming a simple zero or a differentiable integral.

## 4. Periodization and poles

For chart-independent functions of the center $z=t+h/2$ use the operator

$$
 \mathcal D_E F(t)=\frac{d}{dt}\sum_{\ell\in\mathbb Z}
 [F(t+h/2+\ell h)-F_\infty].
$$

The arguments below apply to polynomials of $U(z)$ and certain trigonometric expressions in the endpoint angles. All continuations used here are rational in $\exp z$ or $\exp t$. At the two real ends the subtracted functions are $O(\exp(-|\operatorname{Re} z|))$ uniformly for bounded imaginary parts, by expansion of the rational functions at zero and infinity. This gives normal convergence off the translated poles, also for derivatives. A pole of the sum proves nonconstancy on the real line by analytic continuation.

At $q=1$ write $D_j=Y^j- X^j$ for odd $j$. These differences telescope under the sum to a constant, so $\mathcal D_E D_j=0$. In terms of $U$ they are the odd members of the power sums $Y^j+(-X)^j$ given by

$$
 D_0=2,\quad D_1=2U,\quad
 D_{j+1}=2U D_j+[E-(1+E)U]D_{j-1}.
 \tag{7}
$$

Use (7) for even indices as well, without assigning the telescoping property to them. Remove every odd power, in descending order, by subtracting multiples of $D_j$ with leading coefficient $2^j$. Discard constants. This leaves a linear combination of positive **even** powers of $U$.

These remaining powers have independent images under $\mathcal D_E$. Indeed put $\alpha=h/2$. The nearest upper poles of $U$ are at $z_\pm=\pm\alpha+i\pi/2$, simple with opposite nonzero residues. They are precisely the two poles in their common real translation class modulo $h$ at that imaginary height. At the highest even degree the leading terms add. For later use,

$$
 D_j/2^j=U^j-\frac{j(1+E)}4 U^{j-1}+\cdots\quad(j\ge2).
 \tag{8}
$$

Thus an odd leading power $U^j$, $j\ge3$, contributes $j(1+E)/4$ times its coefficient to the next power on elimination. We refer to the polynomial left by these operations as the reduction.

## 5. Proof of Theorem 2

For a normal deformation the first derivative of every chord length vanishes, since the original chord is orthogonal to the variation. With $\theta,\phi$ as in (3) at $u=t+h$, write $V=(a_E(\phi)-a_E(\theta))/L_0$. For (2) the order-two term of the stationary value with $S=-X$ is

$$
 M_\sigma(t)= V\cdot[g(\phi)-g(\theta)]
 +\frac{|f(\phi)-f(\theta)|^2}{2 L_0}.
 \tag{9}
$$

Indeed the shift of the stationary endpoint starts at order two and does not affect this coefficient. Both ends have the same value, the variation for the undirected axial chord. Formula (6) proves the stated test.

For the polynomial claim, fix the plus chart at index zero, and let $\zeta=\exp(i\theta(t))=\tanh t+i\operatorname{sech}t$. It has a simple pole at $t=i\pi/2$. The two neighboring angular exponentials there are described by

$$
 W_\pm=-\frac{\zeta\pm e}{1\pm e\zeta}
$$

by the shift law for $\theta(t\pm h)$ and the chart sign change. Both are finite and nonzero there. By (4), the normal term on either adjacent edge equals

$$
 -\frac{\zeta W_\pm}{(\zeta-W_\pm)^2}
 [f(\zeta)-f(W_\pm)]\cdot[f(\zeta)-f(W_\pm)],
$$

where $f$ is read as a Laurent polynomial. At this pole all other edges are regular. Indeed other angular exponentials are finite and nonzero, and the apparent difference denominator is removable by divided differences. The sum of the two prefactors is

$$
 -\frac{2(3-E)}{E}\zeta^{-2}+O(\zeta^{-3}).
$$

For instance the individual expansions for $a=\pm e$ are $\zeta^{-1}/a+(a^2-3)\zeta^{-2}/a^2+O(\zeta^{-3})$. Terms involving a neighbor's $f$ have order at most $m-1$. If $k=m$ the highest term of $f(\zeta)\cdot f(\zeta)$ has coefficient $v_m\cdot v_m$ at degree $2m$. If $k<m$, every $v_j$ with $j>k$ lies in the null line spanned by $v_m$, since that line is its own bilinear orthogonal complement in $\mathbb C^2$. Thus the highest coefficient is $2v_m\cdot v_k$ at degree $m+k$. In both cases the sum has a nonzero pole of order $m+k-2>m-1$.

The planar term cannot remove it. Regroup the two contributions multiplying the central $g(\theta)$ as $(V_{\rm in}-V_{\rm out})\cdot g(\theta)$. They involve

$$
 V_{\rm in}-V_{\rm out}=\frac{2N}{N\cdot N},\qquad
 N=(\cos\theta,\sin\theta/b).
$$

In fact the difference is normal by reflection, and the two normal dot products are $1,-1$ by (4). As $\zeta\to\infty$, $N=O(\zeta)$ and $N\cdot N=(1-E\cos^2\theta)/b^2$ has order two. The neighbors' terms are bounded since both adjacent lengths have poles of order one and the chord numerators grow at most linearly. Other lengths are nonzero there by (4) and the formula for $U$ (its value one requires $\cosh z=0$). The planar pole order is at most $\max(0,\deg g-1)$, strictly lower. This proves nonconstancy.

Finally the value of the derivative sum at any fixed $t$ depends continuously on $(f,g)$, for instance in $C^2$, by the exponentially small angular derivatives in the tails. Choose a single scalar harmonic of frequency two as a direction $f_*$ and a point where its derivative sum with $g=0$ is nonzero. At that point the sum for $(f+\tau f_*,g)$ is quadratic in $\tau$ with nonzero quadratic coefficient. Arbitrarily small $\tau$ give nonvanishing. Openness follows from continuity. This completes Theorem 2.

## 6. The linear terms for (1)

Write the Gram matrix as

$$
 B^\mathsf{T}B=\begin{pmatrix}r+s&v\\v&r-s\end{pmatrix},
 \qquad r=\tfrac12\|B\|_F^2,\qquad s^2+v^2\le r^2.
$$

The map and its branch graphs depend smoothly on $(E,r,s,v)$ near $(E_0,0,0,0)$. Even for formal signed changes of the Gram matrix the distance square stays positive near the focal chords and the axial orbit, and twist persists there. Thus Taylor expansions may use an open parameter neighborhood. For these wires both chart lengths agree by simultaneous angle shift by $\pi$.

Denote the Chebyshev polynomial by $T_m(\cos x)=\cos(mx)$. Put $\psi=\theta+\phi$ and

$$
 Q_m(U)=\frac{1-T_m(2U-1)}{2(1-U)}.
$$

The additional squared distance is
$2(1-\cos(m(\phi-\theta)))(r-s\cos m\psi-v\sin m\psi)$, by the chord direction of the harmonic. From (4)–(6), the linear splitting is

$$
 \mathcal D_E\big[Q_m(U)(r-s\cos m\psi-v\sin m\psi)\big].
 \tag{10}
$$

Here $\cos m\psi=T_m(2U/E-1)$ is even in the center and $\sin m\psi$ is odd. Periodization preserves this parity in the center. We show that both anisotropy terms survive periodization.


The leading term of $Q_m$ is $4^{m-1} U^{m-1}$ and the ratio of next coefficient to leading coefficient is $1-m/2$. For $T_m(2U/E-1)$ the corresponding ratio is $-mE/2$. These follow by polynomial division and the Chebyshev recurrence. Hence the coefficient at degree $2m-2$ in the reduction of $Q_m\cos m\psi$, relative to the original leading coefficient at degree $2m-1$, is

$$
 1-\frac{m(1+E)}2+\frac{(2m-1)(1+E)}4=\frac{3-E}{4}\ne0 .
 \tag{11}
$$

The sine term has a useful relation to this one. At **both** $z_\pm$ we have $\sinh z_\pm=i/b$. Consequently $\cos\psi+i\sin\psi$ has a simple pole there by (4), and its reciprocal $\cos\psi-i\sin\psi$ has a simple zero. Thus

$$
 Q_m(\sin m\psi+i\cos m\psi)= iQ_m(\cos\psi-i\sin\psi)^m
$$

is regular at both poles. After periodization the sine term has principal part $-i$ times that of the cosine term at the upper pole class, hence is nonzero by (11). Parity separates its derivative from the derivatives of all even potentials. This argument accounts for cancellation of the would-be pole of odd order $2m-1$.

The circular term $Q_m$ is independent of the two anisotropy terms whenever its reduction is nonzero, since it has degree at most $m-1<2m-2$. For odd $m$ its leading degree is already even. For even $m\ge4$, set $n=m-1$. The first reduced coefficient relative to $4^n$ is

$$
 1-m/2+n(1+E)/4=(3-m+(m-1)E)/4.
$$

If this vanishes, $E=(n-2)/n$. For $n\ge5$ the next even coefficient, at $U^{n-3}$ relative to $4^n$, is

$$
 \frac{-n^2+9n-2}{48n^2}\ne0 .
 \tag{12}
$$

For clarity, the first four descending coefficients of $T_m(2U-1)$ normalized by its leading coefficient are

$$
 1,\quad -m/2,\quad m(2m-3)/16,\quad -m(m-2)(2m-5)/96.
$$

Take their cumulative sums $c_0,\ldots,c_3$ for $Q_m/4^n$. Those of $D_n/2^n$ (without cumulative summation) are $1,d_1,d_2,d_3$ with $K=1+E$ and

$$
 d_1=-nK/4,\quad d_2=nE/4+n(n-3)K^2/32,\quad
 d_3=-n(n-3)EK/16-n(n-4)(n-5)K^3/384.
$$

These arrays for indices at least five follow by the recurrences for $T_m$ and (7), starting at five and six. Subtract the normalized $D_n$, then eliminate the degree $n-2$ term. This gives $c_3-d_3+(n-2)K(c_2-d_2)/4$, yielding (12) by substitution. The discriminant 73 is strictly between consecutive squares.

The outstanding circular degeneracies are $m=2$ at all $E$ and $m=4$ at $E=1/3$. Indeed $Q_2=4U$ telescopes, and $Q_4=16U(2U-1)^2$ reduces to $16(3E-1)U^2$. We next compute the higher order variations needed in these two cases.

## 7. Computing stationary values without solving for the displaced orbit

Take a primitive $S(t)=-X(t)+P(X(t))$ with $P$ an odd polynomial of parameter-dependent coefficients vanishing at parameter zero. Define $p=(P(Y)-P(X))/(Y-X)$. In particular, the divided differences for the linear and cubic monomials are $1$ and

$$
 T=4q^2U^2+3E-3(1+Eq^2)U
$$

by (3). Here $T$ in formulas involving $p$ denotes this polynomial only. Set $w=q-1$ and form the polynomial residual

$$
 R=\frac{L^2/4-(1-qU+qUp)^2}{U}.
 \tag{13}
$$

Its unperturbed part is $-w^2$. For $v=0$ the exact polynomials used below follow from (3) and the additional squared distance in §6. In particular $\cos(2\psi)=C/E^2$ for $C=8U^2-8EU+E^2$, also away from the unperturbed step.

For a parameter $\lambda$ and desired order $j$, solve $R_w=0$ at **fixed $U$** to order $j-1$ as a formal polynomial $w_*(U,\lambda)=O(\lambda)$. If

$$
 R(w_*,U,\lambda)=\lambda^j H(U)+O(\lambda^{j+1}),
$$

then (5) holds with

$$
 M(t)=\frac{U}{1-U} H(U),\qquad U=U(t+h/2).
 \tag{14}
$$

Here is why fixed-$U$ elimination is valid. At fixed $t$ solve $q(t,u)-1=w_*(U(t,u),\lambda)$ for $u$ by the implicit function theorem, using $q_u\ne0$. At this trial endpoint both $R_w$ and $R_U$ are $O(\lambda^j)$, the latter by differentiating the substituted identity. Factor (13) to get

$$
 K=L-2(1-qU+qUp)=\frac{4U R}{L+2(1-qU+qUp)}.
$$

The denominator at zero parameter on the step is $4(1-U)>0$. Thus $K_u=O(\lambda^j)$ and the true stationary endpoint differs by $O(\lambda^j)$, changing the value only by $O(\lambda^{2j})$. This proves (14) on compact intervals, with smooth remainders. There is no need to invert the center coordinate at its symmetry point.

For reproducibility, at step $i$ of the formal solve add $\lambda^i[\lambda^i]R_w(w_*,U,\lambda)/2$ to the previous $w_*$. The derivative $-2$ of the unperturbed stationarity equation gives this recurrence. If
$R=-w^2+\lambda A(w)+\lambda^2 B(w)+\lambda^3 G(w)+\lambda^4 J(w)$ modulo $\lambda^5$, write subscripts for coefficients of $w$. Then $w_1=A_1/2$, $w_2=A_2w_1+B_1/2$ and the four stationary coefficients are

$$
 A_0,\quad B_0+w_1^2,\quad G_0+B_1 w_1+A_2 w_1^2,\quad
 J_0+G_1 w_1+B_2 w_1^2+A_3 w_1^3+w_2^2.
 \tag{15}
$$

These follow by expansion. This also gives a short way of checking the following polynomial identities by hand.

## 8. The double frequency

For $m=2$, $v=0$, formula (13) reads

$$
 R=-w^2+4(r-sC/E^2)q^2(1-q^2 U)-2q(1-qU)p-q^2U p^2.
 \tag{16}
$$

For the circular path $s=0$, use $p=2r$. The first stationary coefficient is zero and the second is $(1-U)(4-16U)$. The potential $4U-16U^2$ has nonzero reduction. This detects splitting at order four in the size of $B$. But a term $s$ of order $r^2$ could cancel this splitting.

To handle **all** paths put $D=3-E$ and use the comparison path

$$
 v=0,\qquad s=s_*(E,r)=E^2\left(-\frac{2r^2}{D}
              +\frac{(6+56E-14E^2)r^3}{D^2}\right).
 \tag{17}
$$

Use the following divided difference, realized by a linear plus cubic primitive,

$$
\begin{aligned}
 p&=2r+\frac{r^2}{D}(a_2+b_2 T)+\frac{r^3}{D^2}(a_3+b_3 T),\\
 a_2&=2D-24E+4E^2,\qquad b_2=8,\\
 a_3&=36-456E+928E^2-312E^3+28E^4,\qquad
 b_3=144-304E+64E^2.
\end{aligned}
$$

Inserting these in (16) and using (15) with $\lambda=r$ gives zero in orders one through three and

$$
 [r^4]R(w_*)=\frac{2(1-U)}{D^2}\sum_{i=0}^4 h_i U^i ,
$$

where the rows give the coefficients in ascending powers of $E$,

| $i$ | $1$ | $E$ | $E^2$ | $E^3$ | $E^4$ |
|---|---:|---:|---:|---:|---:|
| 0 | 90 | −60 | 58 | −248 | 64 |
| 1 | −2160 | 3936 | −3056 | 1568 | −256 |
| 2 | 7776 | −9472 | 2912 | −192 | 0 |
| 3 | −5760 | 2176 | −384 | 0 | 0 |
| 4 | 512 | 0 | 0 | 0 | 0 |

For example the order-one polynomial is $4q^2(1-q^2U)-4q(1-qU)$, giving $w_1=2(1-2U)$. The order-two cancellation follows from
$4-16U+8C/D-2(a_2+b_2 T|_{q=1})/D=0$. The accompanying verifier expands (16) directly after $r=D\lambda$, so these checks are polynomial identities in both $E$ and $U$.

By (14) the order-four potential is $2U\sum h_i U^i/D^2$. After removing its fifth power by (7), the coefficient at degree four, apart from $2/D^2$, is

$$
 h_3+\tfrac54(1+E)h_4=-128(4-E)(10-3E)\ne0.
 \tag{18}
$$

No degree-two anisotropy reduction in (11) can cancel this new pole. This is a splitting obstruction at order eight in $\|B\|_F$ on the tuned path. Section 10 explains why comparison with this single path suffices.

## 9. The fourth frequency resonance

Take $m=4$, $E=1/3$, $s=v=0$. Use $P(X)=8rX^3$, so $p=8rT$. Now (13) becomes

$$
 R=-w^2+16 r q^2(1-q^2 U)(2q^2U-1)^2
      -2q(1-qU)p-q^2U p^2 .
$$

At $q=1$, $T=(2U-1)^2$ and the order-one stationary term vanishes. For instance with $A=[r]R$ one gets
$A_1=16[(1-2U)(2U-1)^2+(1-U)(8U(2U-1)-8U^2+2U)]$.
By (14)–(15) the order-two potential is

$$
 f_4=\frac{U}{1-U}\left(A_1^2/4-64U(2U-1)^4\right)
 =64U-1536U^2+11520U^3-32000U^4+37888U^5-16384U^6 .
$$

Reduce this and the unsigned cosine potential $a_4=16U(2U-1)^2 T_4(6U-1)$ using (7). The coefficients are

| potential | $U^2$ | $U^4$ | $U^6$ |
|---|---:|---:|---:|
| $f_4$ | $-146944/9$ | $93440/3$ | $-16384$ |
| $a_4$ | $365568$ | $-718848$ | $442368$ |

The determinant of the last two columns is $2000683008$. Thus the two images under $\mathcal D_E$ are independent even modulo the image of $U^2$. This last qualification allows variation of eccentricity through the resonance.

## 10. Uniform conclusion of Theorem 1

Let $\Delta(E,r,s,v)$ denote the unstable minus stable graph difference in (6) on the plus chart. All expansions here are uniform on each prescribed compact $t$ interval for parameters near the base point. Denote the derivatives in (10) multiplying $r,s,v$ by $L_E,A_E,B_E$, respectively. They are smooth in $E$ locally, by the graph argument in §3 or the exponentially convergent formulas. Denote the images of the higher order potentials of §§8 and 9 by $H_E$ and $J_*$, respectively. The star in §9 refers to $E_*=1/3$.

Suppose there were counterexamples with $r\to0^+$ and $E\to E_0$. The following normalizations all give, on a subsequence, a **nonzero derivative of a periodic function** as the limit of the normalized splitting.

1. Outside the degeneracies, divide by $r$. The ratios $s/r,v/r$ are bounded. The limit is $L_{E_0}$ plus a combination of $A_{E_0},B_{E_0}$, nonzero by §6.
2. For $m=2$, put $\xi=s-s_*(E,r)$. Taylor expansion about (17) gives
   $$
    \Delta=r^4 H_E+\xi A_E+vB_E+o(r^4+|\xi|+|v|).
   $$
   Indeed (5)–(6) give the expansion on the comparison path with smooth dependence on $E$, and the transverse derivatives tend to their values at the origin. Divide by the sum in the remainder. The three limiting coefficients have absolute values summing to one. Their functions are independent by parity, (11) and (18).
3. For $m=4$, $E_0=E_*$, expand first at $s=v=0$. By §6 the circular derivative is exactly $16(3E-1)\mathcal D_E(U^2)$. Consequently
   $$
    \Delta=48r(E-E_*)\mathcal D_{E_*}(U^2)
       +r^2 J_* +s A_{E_*}+v B_{E_*}
       +o(r|E-E_*|+r^2+|s|+|v|).
   $$
   Divide by the sum in the remainder. At least one limiting coefficient is nonzero. Independence follows from §9, parity and §4.

Each subsequence can be chosen by convergence of the finitely many normalized scalars. The limit has both signs at fixed finite arguments. Hence eventually there is a crossing, contradicting failure of property S. This proves the uniform assertion, including families flat in their deformation parameter.

**Proof of the corollary.** Fix the compact interval $[-2h_0,2h_0]$ where $h_0=2\operatorname{arctanh}\sqrt{E_0}$. Every limiting periodic derivative just obtained takes both signs on that interval. By the same subsequence argument, both $\max\Delta$ and $-\min\Delta$ there are bounded below by a positive constant times the corresponding normalizing scalar. Otherwise a normalized subsequence would have a limit missing one sign on a full period. The scalar is at least $r^{d/2}$ in each case. The order is attained up to multiplicative constants at $E=E_0$ by (17) for $m=2$ and by the circular choice $s=v=0$ otherwise, by the matching expansions above. The comparison Gram matrix in (17) is positive definite for small $r>0$ since $s_*=O(r^2)$.

Along the path in the corollary, $r$ is comparable to $\epsilon^2$. Treat the added term first as $\tau G(\epsilon,\theta)$ with an independent parameter $\tau$. The smooth dependence in §3 gives a bounded $\tau$ derivative of both graphs on the fixed interval near $(0,0)$. Thus $\tau=\epsilon^{d+1}$ changes the splitting by $O(|\epsilon|^{d+1})$ and preserves the two signs.

## 11. Scope and verification

The results obstruct the direct single harmonic analogue of the integrable circular wires, and give a generic second variation obstruction in a broader class. They leave open general deformations. In particular a smooth normal combination with all higher positive frequencies in a single null line, coupled to changes of the planar projection, need not be covered. Nor does Theorem 1 give one size bound uniform over unbounded frequencies. No rational invariant curve is assumed to persist.

The file [verify_all.py](verify_all.py) checks the finite algebra over rational polynomial rings. In (13)–(17) it retains all monomials through total degree four in $w,\lambda$, sufficient because the stationary shift is $O(\lambda)$ and the derivative is needed only through degree three. Other symbols for eccentricity and $U$ have unrestricted degree. The recurrence verification uses symbolic induction in the index, including (12). The script also checks the elementary coordinate identities after clearing denominators, adjacent Laurent coefficients, and the resonant reductions. Its eight negative controls require specific failed equalities after deliberate changes. Convergence, hyperbolicity, perturbation theory and the topological conclusion are proved in the text.

