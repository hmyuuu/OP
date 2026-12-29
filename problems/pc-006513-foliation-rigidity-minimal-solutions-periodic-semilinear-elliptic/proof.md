# A smooth foliation at the exceptional slope

**PC-6513 (PC-006513) · Proposed Full Solution · Negative answer**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and conventions

For every $n\ge 2$ there are nonconstant real analytic, one-periodic potentials with $V_u\not\equiv0$ satisfying the foliation hypothesis of the [Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-006513/). They can be arbitrarily close to zero in $C^\infty$. In fact the construction works for $n=1$ as well.

Use a height coordinate $z\in\mathbb R$ for the first argument of $V$. For each slope $\alpha$ we will exhibit a global smooth diffeomorphism
$$
 (x,t)\longmapsto (x,u_t(x)),\qquad \partial_t u_t(x)>0,
 \qquad u_{t+1}(x)=u_t(x)+1.
$$
Each graph is an entire minimizer with $u_t(x)-\alpha\cdot x$ bounded. Each integer translation takes a graph onto a graph of the same family. We also give its smooth tangent distribution on the torus. This is the usual foliation condition on the quotient. The condition is imposed separately for each slope.

The distinction that matters is between preserving this family and fixing each leaf by every lattice translation parallel to the reference plane. At one slope there is a closed loop on a stationary leaf whose return map moves nearby heights on a transversal. This is nontrivial holonomy. Section 5 explains the distinction. Section 6 proves a separate small-potential rigidity theorem for a stronger periodic-leaf hypothesis.

## 2. Potential and choice of speed

Fix $b=(1,\ldots,1)$ and $a>0$. Set
$$
 f(s)=a(1-\cos(2\pi s)),\qquad
 V(z,x)=-\tfrac12 f(z-b\cdot x)^2.                         \tag{1}
$$
Integrality of $b$ gives all the stated periods. The force $-V_u=f f'$ at $z-b\cdot x=1/4$ is $2\pi a^2$. All derivatives of $V$ of fixed order tend uniformly to zero as $a\downarrow0$. The shear $v=u-b\cdot x$ reduces the equation to $\Delta v=f(v)f'(v)$.

For $\alpha\in\mathbb R^n$, write $\beta=\alpha-b$ and $r=|\beta|$. We choose a unit vector $e$ and a nonnegative, smooth, one-periodic speed $g$ satisfying
$$
                 g^2=f^2+c^2,\qquad g g'=f f'             \tag{2}
$$
for a constant $c\ge0$.

* If $r>0$, take $e=\beta/r$ and $g=g_c=\sqrt{f^2+c^2}$ with $c>0$ chosen so that
  $$
       T(c)=\int_0^1 \frac{ds}{g_c(s)}=1/r .
  $$
  Indeed $T$ is continuous and strictly decreasing on $(0,\infty)$ by uniform continuity on compact parameter intervals and pointwise strict decrease. It is at most $1/c$. For $0<c\le1$ and $0\le s\le\sqrt c$, we have $0\le f(s)\le 2\pi^2 a s^2\le 2\pi^2 a c$, hence
  $$
      T(c)\ge \frac{1}{\sqrt{1+4\pi^4 a^2}\sqrt c}.
  $$
  This proves existence and uniqueness for every $r>0$.
* If $r=0$, take $e=e_1$, $c=0$ and **$g=f$**. This speed is analytic at the integers, where it vanishes. We will use its full flow, including all stationary points.

The second identity of (2) follows by differentiation without dividing by $g$.

## 3. Global graphs and descent

Let $\Phi_\tau(t)$ solve
$$
 \partial_\tau\Phi_\tau(t)=g(\Phi_\tau(t)),\qquad \Phi_0(t)=t .
$$
The standard smooth ODE flow theorem applies since $g$ and all its derivatives are bounded. In particular bounded speed prevents finite-time escape, uniqueness gives the group law and the inverse $\Phi_{-\tau}$, and periodicity gives $\Phi_\tau(t+j)=\Phi_\tau(t)+j$ for integers $j$. The derivative in the initial value solves the scalar variational equation, giving
$$
       \partial_t\Phi_\tau(t)=
       \exp\!\left(\int_0^\tau g'(\Phi_\sigma(t))\,d\sigma\right)>0 .
$$
This formula includes the equilibria. For each $t\in\mathbb R$ let
$$
        u_t(x)=b\cdot x+\Phi_{e\cdot x}(t).                \tag{3}
$$
The inverse label at $(x,z)$ is $\Phi_{-e\cdot x}(z-b\cdot x)$. Thus the graphs form the asserted smooth product upstairs. Writing $v=u_t-b\cdot x$, we get
$$
  \nabla v=e\,g(v),\qquad
  \Delta u_t=|e|^2 g'(v)g(v)=f'(v)f(v)=-V_u(u_t,x).
$$

For $r>0$, separation of variables gives $\Phi_{T(c)}(t)=t+1$ for every $t$, since the travel time over any unit height interval is $T(c)$. Hence $\Phi_\tau(t)-r\tau$ is periodic in $\tau$ and bounded. In (3) this gives slope $b+re=\alpha$. When $r=0$, the integers are equilibria. Every orbit starting in $(j,j+1)$ stays there for all time by uniqueness, so the same bounded-deviation condition holds with slope $b$. In both cases even $|u_t(x)-\alpha\cdot x-t|\le1$, by reducing time to one period in the first case.

For $(m,j)\in\mathbb Z^n\times\mathbb Z$ the translated graph has height
$$
 u_t(x-m)+j=u_{t'}(x),\qquad
             t'=\Phi_{-e\cdot m}(t)+j-b\cdot m .         \tag{4}
$$
This uses the group law and the integer-shift identity. In the local coordinates $(x,t)$, (4) acts by $(x,t)\mapsto(x+m,t')$ with $t'$ independent of $x$. Small charts disjoint from their nontrivial translates therefore give foliation charts on the quotient. Equivalently, the nowhere-zero one-form
$$
          dz-b\cdot dx-g(z-b\cdot x)\,e\cdot dx
$$
is periodic and its kernel is tangent to exactly the lifted graphs. This proves smooth descent even where $g=0$. Two projected graphs meeting in the torus agree as leaves by (4) and uniqueness upstairs. A leaf in the torus is the projection of its whole graph, since paths along plaques lift along this graph.

## 4. Compactly supported variations

For a general test graph $h=b\cdot x+w$, put $G(s)=\int_0^s g(\xi)\,d\xi$. The pointwise identity
$$
\begin{aligned}
 \tfrac12|\nabla h|^2-V(h,x)
 &=\tfrac12|b+\nabla w|^2+\tfrac12 f(w)^2\\
 &=\tfrac12|\nabla w-e g(w)|^2
   +\operatorname{div}_x\!\big(b w+eG(w)\big)
   +\tfrac12(|b|^2-c^2)
\end{aligned}                                             \tag{5}
$$
uses $|e|=1$ and (2). Take the difference for $h=u_t+\eta$ and $h=u_t$, where $\eta$ has compact support. The constant cancels. The vector field in the divergence **difference** has compact support, even though $G$ need not be periodic. The square for $u_t$ vanishes by (3). Thus the energy change is exactly
$$
       \frac12\int_{\mathbb R^n}
              |\nabla(v+\eta)-e\,g(v+\eta)|^2\,dx\ge0 .
$$
Only the difference of densities is integrated. This proves minimality for arbitrary smooth compactly supported variations, including ones depending on all spatial variables. It extends to compactly supported $W^{1,2}$ variations by approximation on a fixed ball, since $V_u$ is bounded.

Equations (1)–(5) prove the negative answer under the hypotheses as written. No classification of minimizers, perturbation theorem, or numerical computation is required.

## 5. Which foliation condition fails in a stronger question?

For $\alpha=b$, the return on the height circle over the base loop in the first coordinate is $t\mapsto\Phi_1(t)\pmod1$. It fixes $0$ and moves every $t\in(0,1)$ strictly forward within that interval. These orbits approach 0 and 1 in opposite time directions, as a finite limiting value must be an equilibrium. The projected nonstationary leaves accumulate on the stationary torus. Smoothness concerns local charts and does not force this return map to be the identity.

There is also an explicit formula on each open interval between integers. In the coordinate $Y(s)=\cot(\pi s)$ the flow reads
$$
          Y(\Phi_\tau(t))=Y(t)-2\pi a\tau .
$$
Indeed $f(s)=2a/(1+Y^2)$ and $Y'(s)=-\pi(1+Y^2)$. Near an integer the other coordinate $Z=1/Y=\tan(\pi s)$ gives $Z\mapsto Z/(1-2\pi a\tau Z)$, smooth with derivative one at zero for every fixed finite time. This gives a direct check of the nonidentity return with trivial linear part.

A stronger requirement would be a representation
$$
     u_t(x)=U(x,\alpha\cdot x+t),\qquad
     U(x,\theta)-\theta\ \text{one-periodic in }(x,\theta).   \tag{6}
$$
This would make $u_t(x)-b\cdot x$ periodic in every coordinate at $\alpha=b$. For $\alpha\ne b$ our foliations do admit (6) after relabeling. Indeed, take $H(s)=\Phi_{s/r}(0)$, so $H(s+1)=H(s)+1$, and put $U(x,\theta)=b\cdot x+H(\theta-b\cdot x)$. For $\alpha=b$, (4) permutes nonstationary graphs under $(m,j)=(e_1,b_1)$.

Even a different choice of minimizing family cannot give (6) at $b$. We record the elementary comparison used here and again below.

**Cell comparison.** For $\alpha\in\mathbb Q^n$ and $q\in\mathbb N$ with $q\alpha\in\mathbb Z^n$, an entire minimizer $h=\alpha\cdot x+p(x)$ with smooth $q\mathbb Z^n$-periodic $p$ minimizes the mean density on $Q=[0,q]^n$ against all such smooth periodic corrections. Indeed, interpolate to a competitor $\tilde h$ by adding $\chi_N(\tilde h-h)$ with a smooth cutoff equal to one on $[-Nq,Nq]^n$, zero outside the cube enlarged by one on each face, and gradient bounded independently of $N$. The difference of heights and both gradients are bounded. The potential is bounded too, so the shell contribution is $O(N^{n-1})$. Inside the cube the two densities are periodic and the integrated difference is its volume times the cell mean difference. Divide by volume and take $N\to\infty$. In particular all periodic minimizers for the same cell and slope have equal mean density.

At $b$, averaging the first line of (5) for periodic $w$ gives
$$
      \tfrac12|b|^2+\frac{1}{2|Q|}\int_Q (|\nabla w|^2+f(w)^2)\,dx.
$$
The competitor $w=0$ attains the lower bound. Thus every periodic minimizing correction is a constant integer. Their graphs cannot cover all heights.

The displayed choice of foliations also has discontinuous dependence on slope at $b$. Approaching $b$ along different rays gives $c\downarrow0$ and different limiting directions $e$ wherever $f>0$. No continuity in slope is required by the card.

**Relation to the sources.** The [2026 problem collection, p. 2, Question 4](https://arxiv.org/pdf/2602.12896#page=2) asks the all-slope question. The earlier [variational paper](https://arxiv.org/abs/math/9902016) studies compactly supported potentials. For the foliation convention see the [1986 paper, §1(d)](https://www.numdam.org/article/AIHPC_1986__3_3_229_0.pdf#page=5) and the [1988 paper, p. 253](https://doi.org/10.1017/S0143385700009457). The latter page gives the invariant-family definition (i)–(iii) and then asserts a representation (1.6) of the type (6). At rational slope, that representation cannot be inferred solely from those three conditions interpreted as invariance of a family, as (3)–(4) demonstrate. The [1989 paper, §7, in particular the remark on p. 132](https://ems.press/content/serial-article-files/17508#page=38) discusses foliations that are not conjugate to affine ones. The mechanism of filling gaps by connecting leaves is classical. The point here is an explicit smooth choice at the exceptional slope compatible with the prescribed quadratic kinetic energy and a single analytic potential at every slope.

## 6. Additional result for periodic rational leaves

This section addresses a possible stronger interpretation independently of the counterexample. Use Fourier coefficients on the unit torus with characters $e^{2\pi i(k\cdot x+\ell z)}$, writing $V_{k,\ell}$ for the coefficient of $V(z,x)$. For each $\ell\ne0$ define
$$
 \alpha_{k,\ell}=-k/\ell,\qquad
 q_{k,\ell}=\min\{q\in\mathbb N:q\alpha_{k,\ell}\in\mathbb Z^n\}
 =\frac{|\ell|}{\gcd(|\ell|,k_1,\ldots,k_n)} .
$$
Set
$$
 S=\sum_{\ell\ne 0}\sum_k\ell^2 |V_{k,\ell}|^2
   =\frac{\|V_u\|_{L^2(\mathbb T^{n+1})}^2}{4\pi^2},
 \qquad
 B=\sum_{\ell\ne 0}\sum_k\ell^2 q_{k,\ell}^2 |V_{k,\ell}|,
$$
where $k$ runs over all of $\mathbb Z^n$, including zero, and $\ell\in\mathbb Z\setminus\{0\}$. These sums converge by smoothness.

**Theorem.** Fix a rational slope $\alpha$ with least denominator $q$. Suppose a smooth invariant foliation as on the card exists at this slope, with the additional property that every $u-\alpha\cdot x$ is $q\mathbb Z^n$-periodic. Then for every nonzero coefficient at $\alpha_{k,\ell}=\alpha$,
$$
                        |V_{k,\ell}|<\tfrac12 q^2 S.        \tag{7}
$$
Consequently if this hypothesis holds for all rational slopes and $B\le 2$, then $V_u\equiv0$. In fact it suffices to test slopes of nonzero coefficients with $\ell\ne0$. The bound $B\le2$ holds in a neighborhood of zero in the smooth topology, since $q_{k,\ell}\le|\ell|$ and integration by parts bounds each coefficient away from frequency zero by $C_{n,m}\|V\|_{C^m}(|k|+|\ell|)^{-m}$ for any integer $m>n+5$.

The extra hypothesis follows from (6). It also follows if all projected leaves at a rational slope are compact. Indeed, projection of such a leaf onto the base is a local diffeomorphism by the graph condition, hence a finite covering by compactness. A positive multiple of each base coordinate loop closes on the leaf, so a multiple $d e_i$ gives a period of the correction, since the vertical increment is integer and must equal $d\alpha_i$ by bounded deviation and iteration. Here the return to the same point modulo the lattice makes the translated graph coincide with the original by disjointness. The translation by $(q e_i,q\alpha_i)$ permutes graphs in their pointwise order, and a positive iterate fixes the given graph. An order-preserving map has no nontrivial finite cycles, so this translation already fixes it.

There is a third sufficient condition. Suppose an all-slope family can be chosen so that for each fixed initial height at $0$, the value of its graph at each fixed $x$ depends continuously on slope at rational slopes. For any $m\in\mathbb Z^n\setminus\{0\}$ and $j\in\mathbb Z$, the difference $u(x+m)-u(x)-j$ is either strictly of one sign or identically zero by invariance and disjointness. When $\alpha\cdot m-j\ne0$, its sign must be that of $\alpha\cdot m-j$, by summing along integer iterates and using bounded deviation. At a rational slope with $\alpha\cdot m=j$, take limits from the two sides at fixed initial height. Continuity forces equality everywhere. Taking $m=q e_i$ proves the periodicity required in the theorem.

**Proof of (7).** Write $A(x)=\alpha\cdot x$ and average over $Q=[0,q]^n$ using $\langle\cdot\rangle_x$. Label the leaves so that
$$
      u_t(x)=A(x)+t+p(x,t),\qquad
      \langle p(\cdot,t)\rangle_x=0,\quad 1+p_t>0 .
$$
To see that this works, first use the height at $x=0$ as the label. Transport to fixed $x$ along the graph is a smooth increasing diffeomorphism in that height. This follows by following the line segment from 0 to $x$ in the smooth tangent field, which is transverse to the vertical, and reversing it for the inverse. Increasing the label by one adds one everywhere by vertical invariance. The mean of $u-A$ thus has positive derivative and also increases by one per unit shift. It is a smooth global label $t$. Hence $p$ has periods $q$ in $x$ and 1 in $t$.

Define
$$
       F(t)=\langle V(A(x)+t,x)\rangle_x,\qquad
       C=\left\langle V(u_t,x)-\tfrac12|\nabla_x p|^2\right\rangle_x .
$$
By cell comparison $C$ is independent of $t$ and $D(t)=C-F(t)\ge0$, since the affine graph is also a competitor. Here the cross term with $\alpha$ has zero mean. For $\ell\ne0$ the Fourier coefficient $F_\ell$ equals $V_{k,\ell}$ if $k=-\ell\alpha$ is integral, and zero otherwise. Indeed $q(k+\ell\alpha)$ is integral, so averaging a spatial character on $Q$ kills it unless $k+\ell\alpha=0$. Whenever $V_{k,\ell}\ne0$ on this resonance,
$$
       |V_{k,\ell}|=|D_\ell|<\int_0^1D(t)\,dt .             \tag{8}
$$
The strict inequality holds because $D$ is continuous, nonnegative, positive on an open interval, and the nonconstant character cannot have constant phase there.

To bound this mean, invert $y=t+p(x,t)$ for each fixed $x$, writing $t=y+w(x,y)$. The inverse displacement $w$ is one-periodic in $y$, and $w(x,t+p(x,t))=-p(x,t)$. Substitution and periodicity give
$$
 \int_0^1 w(x,y)^2\,dy
   =\int_0^1 p(x,t)^2(1+p_t(x,t))\,dt
   =\int_0^1 p(x,t)^2\,dt,                                \tag{9}
$$
since $p^2 p_t=\partial_t(p^3/3)$. Integrals may start at any phase since all integrands have unit period. The inverse Jacobian is $1+w_y$. Thus
$$
 \int_0^1\!\left[V(u_t(x),x)-V(A(x)+t,x)\right]dt
   =-\int_0^1 V_u(A(x)+y,x)w(x,y)\,dy                     \tag{10}
$$
by integration by parts in $y$.

Use normalized $L^2$ norms on $Q$ times one height period, and put $X=\|\nabla_x p\|_2$, $M=\|V_u\|_{L^2(\mathbb T^{n+1})}$. Translation of the height integral for each $x$ and spatial periodicity give $\|V_u(A+y,x)\|_2=M$. Equation (9) and the zero-mean periodic Poincaré inequality give $\|w\|_2=\|p\|_2\le\frac{q}{2\pi}X$. This inequality follows by expanding $p$ at fixed $t$ in spatial Fourier modes, all nonzero frequencies having length at least $1/q$. By (10) and Cauchy–Schwarz,
$$
 \int_0^1 D(t)\,dt
    \le \frac{qM}{2\pi}X-\frac{X^2}{2}
    =\frac{q^2 S}{2}-\frac12\left(X-\frac{qM}{2\pi}\right)^2 .
$$
This proves (7). If $S>0$, multiply (7) by $\ell^2 |V_{k,\ell}|$ for each nonzero contributing coefficient and sum. Parseval gives $S<SB/2$, with strictness already from a single positive summand. This contradicts $B\le2$. Hence $S=0$, proving the theorem.

**Example at the threshold.** In (1) take $a=1$. The nonconstant coefficients occur at $k=-\ell b$, with values $1/2$ for $\ell=\pm1$ and $-1/8$ for $\ell=\pm2$. Thus $q=1$, $B=2$, $S=5/8$. The first harmonic alone violates (7) since $1/2>5/16$, consistent with the direct obstruction in Section 5.

**Scope.** For $B\le2$ and nonzero force, at least one resonant slope has no foliation with all projected leaves compact. This result uses no slope regularity and is uniform over all denominators. It gives a local result for the stronger question. Rigidity for arbitrary $B>2$ under the added periodicity, or under (6), is not decided here. The card itself has no such addition and is refuted by (1)–(5).

## 7. Verification scope

The accompanying program checks finite algebra in the construction and in the extra theorem. It uses exact polynomial identities, rational circle and flow identities, and finite Fourier calculations. The analytic arguments above supply the quantifiers over all slopes, dimensions, graphs, and test functions. Standard background used here consists of the smooth flow theorem for smooth globally Lipschitz vector fields, elementary calculus and integration by parts, basic covering space facts for the compact-leaf observation, and Fourier orthogonality and Parseval for smooth periodic functions. The cited papers provide context only.
