# Small spheres, ADM four-momentum and the area of an enclosure

**PC-9560 · Partial Result**

## 1. Statements and scope

Let $(M^3,g,K)$ be the smooth initial data of the card and $S_r$ the boundary of the geodesic radius-$r$ ball about $p$. In the formulas below $M$ without a superscript denotes a scalar. Use the normal pointing from the ball into the exterior and the convention that a Euclidean unit sphere has mean curvature 2. Write

$$
 {\cal H}=R_g+(\operatorname{tr}_g K)^2-|K|_g^2=16\pi\mu,\qquad
 {\cal D}=\operatorname{div}_g(K-(\operatorname{tr}_g K)g)=8\pi J .
$$

Thus the dominant energy condition (DEC) reads ${\cal H}\ge 2|{\cal D}|_g$.
Assume smooth data satisfying DEC near the point. Identify covectors at the point with vectors using a normal orthonormal frame, and put

$$
 V=4\pi/3,\qquad M=V\mu(p),\qquad Q=VJ(p),\qquad
 m_0=(M^2-|Q|^2)^{1/2}.
$$

Use $b(r)$ for the card's infimum of invariant ADM masses and $a(r)$ for its area-outer-minimizing version. The latter requires every full enclosure to have area at least that of the boundary. The conclusions for $a$ also hold if both conditions are imposed. We prescribe exactly the induced metric, $H,\operatorname{tr}_{S_r}K,K(\nu,\cdot)|_{TS_r}$.

We use the usual complete, connected asymptotically flat (AF) exterior with compact boundary $S_r$ and one designated Euclidean end. For the lower bound we spell out the AF hypotheses below. For an exterior $X$, let $A_X$ be the infimal area in its original metric of smooth full cuts separating the boundary from infinity. In the one-ended case take the whole boundary of the region extending to infinity, with compact inner side, allowing disconnected cuts and counting any coincident boundary. Strictly exterior cuts have the same infimum by pushing off in a collar. No area is counted for a fictitious cap inside the ball.

**Theorem 1 (simultaneous competitors).** For all sufficiently small $r$ there is a smooth DEC exterior admissible under both rules, even with a foliation by strictly untrapped, strictly mean-convex spheres. Its ADM vector in one chart is

$$
              (E,P)=r^3(M,Q)+O(r^5).                                      \tag{1}
$$

Consequently for either $d=a,b$,

$$
 0\le d(r)\le
 \begin{cases}
   r^3m_0+O(r^5)& M>|Q|,\\
   O(r^4)&M=|Q|>0,\\
   O(r^5)&M=|Q|=0.
 \end{cases}                                                               \tag{2}
$$

In particular the limit asked for is **zero at every null or vacuum point**, with no condition on the shear, first derivatives of $K$, or electric or magnetic curvature. The upper bound on the general limsup after division by volume is $\sqrt{\mu(p)^2-|J(p)|^2}$. It excludes $\mu(p)$ whenever $J(p)\ne0$.

**Theorem 2 (using the spacetime Penrose theorem in Section 5).** If $M>|Q|$, every smooth AF DEC exterior with the four matching data, with no admissibility restriction, satisfies for constants independent of the exterior

$$
 m_{\rm ADM}(X)\ \ge\
 \min\left\{ r^3(m_0-Cr),\ (1-Cr)\sqrt{A_X/(16\pi)}\right\}.                 \tag{3}
$$

In particular

$$
 a(r)=m_0r^3+O(r^4),\qquad
 \lim_{r\downarrow0}\frac{a(r)}{\operatorname{Vol}_g B_r(p)}
       =\sqrt{\mu(p)^2-|J(p)|_g^2}.
$$

The limit formula holds also in the two zero cases by Theorem 1. For $b$ the same conclusion follows if
$\liminf_{r\downarrow0}\inf_X A_X/r^6\ge16\pi m_0^2$
over the card's admissible exteriors, or just along all sequences approaching the infimum to $o(r^3)$. A fixed deficit $m_{\rm ADM}(X)/r^3\le m_0-\epsilon$, $0<\epsilon<m_0$, forces

$$
              A_X\le 16\pi (m_0-\epsilon)^2(1+O(r))r^6.                    \tag{4}
$$

In contrast, $|S_r|=4\pi r^2(1+O(r^2))$. The estimates specify the constant at the much smaller area scale relevant to the lower bound. The timelike unrestricted no-horizon case remains open in this work. Section 8 explains the obstruction.

The upper construction uses only local geometry, linear differential equations and the ADM flux formula. In (2) nonnegativity of an infimum of real square roots is automatic. To see reality for general glued exteriors one can also use the positive mass theorem with corners as discussed in Section 8. No Penrose inequality is used in Theorem 1.

## 2. Scaling and two elementary exterior equations

Let $x\mapsto\exp_p(rx)$ be the normal chart, $t=|x|,\ n=x/t$, and use the chart pullbacks divided by $r^2$ for the metric and by $r$ for $K$. Denote the normalized fields by $g^o,k^o$. On fixed bounded $x$-sets, in Cartesian components,

$$
 g^o=\delta+r^2 h_2+r^3 h_3+O(r^4),\qquad
 k^o=r B+r^2 k_2+r^3 k_3+O(r^4).
$$

Here $B=K(p)$, $h_j$ is homogeneous polynomial of degree $j$, and $k_j$ of degree $j-1$. The remainders have these bounds in each fixed finite differentiability norm by Taylor's formula. The normalized constraint densities at order two are $16\pi\mu(p)$ and $8\pi J(p)$, since the Cartesian components of the normalized constraints scale by $r^2$. The ADM vector scales back by $r$ using physical end coordinates $rx$. The physical volume is $Vr^3(1+O(r^2))$.

Use flat contractions and set

$$
 T(k)=k-(\operatorname{tr} k)\delta,\quad T^{-1}(P)=P-\tfrac12(\operatorname{tr} P)\delta,\quad
 F_i(h)=\partial_j h_{ij}-\partial_i h_{jj},\quad Lh=\partial_i F_i(h).
$$

These give the linearizations of ${\cal H},{\cal D}$ at $(\delta,0)$ as $Lh,\operatorname{div} T(k)$. This follows from differentiating the Christoffel formula and the displayed constraints. The Arnowitt–Deser–Misner (ADM) integrals are the limits of the fluxes of $F(g-\delta)/(16\pi)$ and $(K-(\operatorname{tr}_g K)g)/(8\pi)$, using Euclidean normals and areas. We use the following two identities.

$$
 \operatorname{div}T(D^2 f)=0,\qquad
 L(df\otimes df)=(\Delta f)^2-|D^2 f|^2 .                                  \tag{5}
$$

Indeed $F_i(df\otimes df)=f_i\Delta f-f_{ij}f_j$, and third derivatives cancel by commutation.

For a scalar $u(t,n)$ one has

$$
 F(u\,dt^2)=2u n/t-t^{-1}\nabla_{\mathbb S^2}u,\qquad
 L(u\,dt^2)=2t^{-2}\partial_t(tu)-t^{-2}\Delta_{\mathbb S^2}u .              \tag{6}
$$

For a symmetric tensor $P=A\,n\otimes n+n\otimes W+W\otimes n$, $W\cdot n=0$, in Euclidean components,

$$
 (\operatorname{div}P)_n=A_t+2A/t+t^{-1}\operatorname{div}_{\mathbb S^2} W,
 \qquad(\operatorname{div}P)_T=W_t+3W/t .                                   \tag{7}
$$

Both follow by $\partial_i n_j=(\delta_{ij}-n_i n_j)/t$, with $W$ represented in the unit sphere's tangent plane in $\mathbb R^3$.

For smooth sources with finitely many angular harmonics, solve (6) with $u(1)=0$ and (7) with $A(1)=W(1)=0$. For a degree $\ell$ harmonic the scalar equation is
$2t u_\ell'+(2+\ell(\ell+1))u_\ell=t^2 s_\ell$
for source $s$. Equation (7) integrates first for $t^3 W$, then for $t^2 A$. Thus one may solve also inward on any fixed positive annulus. For sources vanishing past a fixed radius the solutions there satisfy

$$
 u=O_j(t^{-1}),\qquad W=O_j(t^{-3}),\qquad A=O_j(t^{-2})                      \tag{8}
$$

for all fixed $j$, where each Cartesian derivative gains a power of decay. Indeed the homogeneous scalar modes decay as $t^{-1-\ell(\ell+1)/2}$ and $(t^2 A)'=-t\operatorname{div}_{\mathbb S^2} W=O(t^{-2})$. Here we use the elementary spherical harmonic decomposition of polynomial restrictions (iteratively split off multiples of $|x|^2$ to leave harmonic polynomials, whose degree-$\ell$ restrictions have Laplacian eigenvalue $-\ell(\ell+1)$ by the polar Laplacian). Tangential derivatives in ambient components and products preserve this finite class. Reflection parity in Cartesian components is preserved by the scalar solution and reversed by the divergence solution, by uniqueness and the transformation of the operators. A scalar correction $u\,dt^2$ vanishing at 1 has zero $F$-flux there. It leaves the value of the metric and all tangential-block normal derivatives unchanged at 1, hence preserves $H$ even nonlinearly.

## 3. Proof of Theorem 1

Take a smooth radial cutoff equal to one through a neighborhood of the closed unit ball and zero for $t\ge 2$. Use it to extend each polynomial coefficient by multiplication, denoting these seeds with a tilde. For the order-one tensor instead take
$k_1=D^2 f$, where $f$ is the cutoff times $x^TBx/2$. This choice removes the order-one momentum source on the *whole* exterior.

Build

$$
 g_*=\delta+r^2 H_2+r^3 H_3,\qquad K_*=r k_1+r^2 U_2+r^3 U_3,
 \quad H_j=\widetilde h_j+u_j\,dt^2,\quad U_j=\widetilde k_j+T^{-1}(P_j).
$$

At order two use (6) and (7) to impose

$$
 L H_2+(\Delta f)^2-|D^2f|^2=0,\qquad \operatorname{div}T(U_2)=0.
$$

At order three impose

$$
 \begin{split}
 L H_3+2(\operatorname{tr} k_1\operatorname{tr} U_2-k_1:U_2)&=0,\\
 \operatorname{div}T(U_3)+
 \left.\frac{d}{ds}\right|_{s=0}{\cal D}(\delta+s H_2,k_1)&=0 .
 \end{split}                                                                \tag{9}
$$

There are no other terms through this order, since the metric first changes at order two and ${\cal D}$ is linear in its tensor argument. All right sides after moving the seeds are supported in $1\le t\le2$ and have finite angular expansions. In Cartesian components $H_2,k_1$ are even, $U_2,H_3$ odd and $U_3$ even. Use zero initial values as above throughout.

Add the cutoff times the actual Taylor remainders of $g^o,k^o$ on $1\le t\le2$ to $g_*,K_*$, obtaining $g',K'$. All four data now agree exactly. On this compact region the constraints are $O(r^4)$. On $t\ge2$, (8) gives $g'-\delta=O_2(r^2/t)$, $K'=O_1(r^2/t^2)$ with linearized constraints zero. In the scalar curvature remainder each term is bounded by a constant times $|g'-\delta||\partial^2g'|+|\partial g'|^2$, and the momentum remainder is bounded by a constant times $|g'-\delta||\partial K'|+|\partial g'||K'|$. Including $|K'|^2$ gives

$$
            |{\cal H}'|+2|{\cal D}'|_\delta\le C_0 r^4 t^{-4}
$$

everywhere. Finally use

$$
              g^+=g'+D r^4(t-1)t^{-2}dt^2,\qquad K^+=K' .
$$

The added linear scalar source is $2D r^4 t^{-4}$ by (6). The other changes are $O_D(r^5 t^{-4})$ by the same bounds and smooth dependence on the compact annulus. Norms differ by $1+O_D(r^2)$. Fix $D>C_0+1$ and take $r$ small. This proves DEC and integrability with exact matching. The decay is AF of order one.

The coordinate spheres have $H=2/t+O_D(r^2/t^2)$ and $|\operatorname{tr}_S K^+|\le C_D r/t^2$. Their outward unit normals form a unit vector field of positive divergence. Integrating over the intervening region, the inner flux is minus the prescribed area and the outer flux is bounded above by the cut area. Thus the divergence theorem gives strict outer area minimization for strictly exterior cuts, also the weak inequality for touching or finite-perimeter enclosures by the Gauss–Green formula. At a maximum of $t$ on any closed surface, choose the normal toward increasing $t$. The surface is tangent from inside and has mean curvature at least the leaf's, as follows also from the surface Laplacian of $t$ there. The tangential traces agree at the point. This rules out the card's squared equality identically.

By (5), $F(H_2+df\otimes df)$ has zero divergence outside the ball. At $t=1$ its flux equals that from $h_2+d(x^TBx/2)\otimes d(x^TBx/2)$. Inside the ball the divergence for this polynomial is $16\pi\mu(p)$ by the order-two constraint. Similarly the flux of $T(U_2)$ is constant on exterior spheres and equals that of $T(k_2)$ at 1. The latter polynomial has interior divergence $8\pi J(p)$. Hence the order-two ADM vector is $(M,Q)$. The order-one tensor is compactly supported, and both order-three integrals vanish by parity. At infinity the physical trace reversal may be replaced by $T$ since the difference is $O_D(r^4/t^3)$. The last scalar repair adds $D r^4/2$ to the normalized energy by (6). Thus in fact the physical ADM vector is

$$
            \big(r^3 M+D r^5/2,\ r^3Q\big).                                 \tag{10}
$$

This vector is future timelike for $r>0$. Taking its Lorentz length proves (1) and (2), including the two different zero cases.

## 4. Linear interpolation on a fixed annulus

Here is the elementary compact-support solvability fact we need. On any connected open annulus in $\mathbb R^3$, smooth compactly supported $s,Y$ can be represented as $Lh,\operatorname{div}P$ for smooth compactly supported symmetric $h,P$ if

$$
  \int s=\int x_i s=0,\qquad \int Y_i=\int(x_iY_j-x_jY_i)=0                 \tag{11}
$$

for all indices. Necessity follows by parts.

First any compactly supported mean-zero scalar is a divergence of a compactly supported vector. In a coordinate box, subtract from the function its first-variable integral times a smooth interior bump of integral one in that variable. Integrate the difference from the left endpoint, giving a compactly supported primitive in that variable. Treat the subtracted term the same way in the next coordinate and then the last. The final product of bumps has coefficient the original total integral, zero. In the annulus take finitely many relatively compact boxes covering the support, adding connecting boxes so their overlap graph is connected. Split by a partition of unity. On a spanning tree, starting at the leaves, subtract each piece's integral times a unit-integral bump in its overlap with its parent and add the same term to the parent. Each final piece has zero mean.

Apply this to solve $\partial_i V_i=s$. Then $\int V_i=-\int x_i s=0$, so solve $\partial_j A_{ij}=V_i$ rowwise. The symmetric part $S$ of $A$ has double divergence $s$, and $h=T^{-1}(S)$ works. For the vector equation solve $\partial_j A_{ij}=Y_i$. Then $\int(A_{ij}-A_{ji})=0$ by (11). Solve $\partial_k B_{ijk}=A_{ij}-A_{ji}$ with $B$ skew in $i,j$. Set

$$
 C_{ijk}=(B_{ijk}-B_{jki}+B_{kij})/2,\qquad P_{ij}=A_{ij}-\partial_k C_{ijk}.
$$

One has $C_{ijk}=-C_{ikj}$ and $C_{ijk}-C_{jik}=B_{ijk}$. Thus $P$ is symmetric and has the desired divergence. This proves the fact without uniform operator estimates.

In particular, suppose two end germs on the annulus have symmetric coefficients $h,P$, even and odd respectively in Cartesian components. Suppose they solve $Lh=s,\operatorname{div}P=0$ near their respective ends for a specified radial $s$ (possibly zero). Use radial cutoffs to interpolate, so both residual sources are even. Their nonconstant moments in (11) vanish. Their integrals vanish precisely when the outer minus inner $F$-flux equals $\int s$ on the annulus and the $P$-fluxes agree. Correct by the fact just proved, with signs chosen to cancel residuals. Symmetrization under reflection retains the parities. We use this only for fixed smooth functions, independent of the small radius.

## 5. Penrose input and a boosted inner model

For Theorem 2 the external numerical theorem used is the three-dimensional **exterior inequality without a timelike assumption**, Section 7, label `thm:weak3` of the September 27, 2026 preprint [The spacetime Penrose inequality and enclosing area](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/The-spacetime-Penrose-inequality-and-enclosing-area-September-27-2026/build/sections/weak3.tex). We invoke this preprint as a theorem and do not independently verify its proof. For a connected orientable smooth three-dimensional exterior, complete including its nonempty compact smooth boundary, with one AF end,

$$
 g-\delta=O_2(t^{-q}),\quad K=O_1(t^{-1-q}),\qquad q>1/2,
$$

integrable $\mu,|J|$, finite ADM limits, DEC, and $H+\operatorname{tr}_S K\le0$ on the boundary toward the end, it gives $E>|P|$ and

$$
                 16\pi m_{\rm ADM}^2\ge A_{\min}.                            \tag{12}
$$

Here the cuts enclose the entire boundary, with the convention of Section 1. We use precisely this AF regularity and completeness for competitors. The integrability also follows under DEC and finite energy from $R_g=L(g-\delta)+O(t^{-2-2q})$, the flux formula and integrability of $|K|^2$. We first assume that the manifold is orientable and has one end. The covering argument in Section 7 removes orientability.

We recall two classical geometric inputs for the model. The isotropic Schwarzschild metric with mass $m>0$ has the following Ricci-flat form for $R=|X|>m/2$.

$$
 -N^2 dT^2+\psi^4 dX^2,\qquad
 \psi=1+m/(2R),\quad N=(1-m/(2R))/\psi .
$$

The Gauss–Codazzi constraints on a spacelike graph, with $K(Y,Z)=\mathbf g(\boldsymbol{\nabla}_Y n_{\rm future},Z)$, therefore vanish. The $T=0$ slice extends smoothly to its minimal sphere at $R=m/2$ with $K=0$. Its area there is $16\pi m^2$, since $\psi^2 R\ge2m$ with equality there.

For $e>|q_1|$ take $v=q_1/e,\ w=\sqrt{1-v^2}$, with the first axis chosen along $Q$ (arbitrary if zero). Use the graph $T=v X_1,\ X=(x_1/w,x_2,x_3)$ with mass $m=\lambda\sqrt{e^2-q_1^2}$. At fixed $t>0$ write the induced pair as

$$
       (\delta+\lambda h(e,q_1),\ \lambda T^{-1}(P(e,q_1)))+O(\lambda^2),    \tag{13}
$$

where $T^{-1}$ here is the inverse flat trace reversal. The coefficient pair is even, odd respectively, smooth in parameters, and solves the homogeneous linear equations away from zero. Its normalized fluxes are $e,(q_1,0,0)$.

For detail on the last assertion, extend the boost by $X_1=(x_1+v z)/w,\ T=(z+v x_1)/w$, so the slice is $z=0$. Put $D_0^2=(x_1+vz)^2+w^2(x_2^2+x_3^2)$, $\phi=1/D_0$. To first order in $\lambda$ the spacetime perturbation has entries

$$
 h_{00}=h_{11}=a\phi,\quad h_{01}=c\phi,\quad
 h_{22}=h_{33}=b\phi,\qquad a=2e(1+v^2),\ b=2e w^2,\ c=4ev .
$$

This follows by expanding $2(m/\lambda)R^{-1}(dT^2+dX^2)$. The linear $K_{ij}$ is
$(\partial_z h_{ij}-\partial_i h_{0j}-\partial_j h_{0i})/2$.
Thus $F_1=-2b\partial_1\phi,\ F_A=-(a+b)\partial_A\phi,\ P_{11}=-vb\partial_1\phi,\ P_{1A}=-(c/2)\partial_A\phi$, $A=2,3$. The remaining momentum integrals vanish by transverse reflections. On $t=1,\ u=x_1$ the two flux densities are $4e w^2/D_0^3$ and $2ev w^2/D_0^3$. The derivative of $u/(w^2\sqrt{w^2+v^2u^2})$ is $(w^2+v^2u^2)^{-3/2}$. The integral from $-1$ to 1 is $2/w^2$, giving the asserted fluxes with factors $2\pi/(16\pi),2\pi/(8\pi)$. Homogeneity gives the same fluxes on every sphere.

To get a rest throat while keeping (13) on a fixed outer annulus, replace $T=vX_1$ by $T=\beta(R)vX_1$. Choose fixed $0<R_1<R_2$ small, with $\beta=0$ up through $R_1$ and $\beta=1$ from $R_2$ on. By a smooth step in $\log R$ with sufficiently large logarithmic width one has $|v|(1+\sup|R\beta'|)<1$ uniformly for parameters near $(M,|Q|)$. Hence the graph is spacelike, and for $R\ge R_1$ its metric is bounded below by $c_* dX^2$ for a fixed $c_*>0$. Keep $X=(x_1/w,x_2,x_3)$ also on the bend and rest portion. The hole is an ellipsoid in $x$. The radial map to the unit sphere $X\mapsto X/R$, measured with target metric $(2m)^2d\omega^2$, has area Jacobian at most one on the rest part and $O(m^2)$ for $R\ge R_1$ in any part with the indicated lower bound. In particular this conclusion continues through a gluing region uniformly comparable to $\delta$ in $x$, for small enough $m$. The parameter $w$ stays bounded away from zero.

## 6. A fill-in with a quantitative mass loss

Work now in normalized coordinates and suppose $M>|Q|$. We will construct a smooth DEC region from the throat to $t=1$ with mass parameter

$$
      m_h=r^2\sqrt{(M-Dr)^2-|Q|^2}=r^2(m_0+O_D(r)),                         \tag{14}
$$

where $D>0$ here is a new fixed constant. It has the prescribed metric, tangential trace and mixed form at the sphere and a *strictly larger* mean curvature, so that it can be joined to any competitor. The key is to supply a positive scalar source of order $D r^3$ while losing no leading momentum. We give all corrections at fixed scales.

**Second order.** Fix $a_*=1/4$. Take $R_2<a_*/2$ in Section 5. On $a_*\le t\le1$ choose $f$ equal to $x^TBx/2$ near 1 and zero near $a_*$, using a radial cutoff. Put $k_1=D^2 f$. Seek

$$
                H=\bar h-df\otimes df,\qquad U=T^{-1}(\bar P)
$$

with $L\bar h=\operatorname{div}\bar P=0$, meaning both expressions vanish. The inner germs for $(\bar h,\bar P)$ are $(h(M,|Q|),P(M,|Q|))$ from (13). For the outer germs take $(h_2+df\otimes df,T(k_2))$ corrected by (6),(7) inward from 1 to solve the homogeneous equations. The first flux is $16\pi M$, the second $8\pi Q$, just as in Section 3. The parity is even, odd. Thus Section 4 interpolates them exactly. By (5) the fields $\delta+r^2 H,\ r k_1+r^2 U$ have both constraints zero through order two. Near 1 their order-two differences from the original data are the radial metric and tensor corrections vanishing at 1.

**Third-order margin.** Choose a smooth radial $\sigma(t)$ equal to zero for $t\le a_*$, positive and nondecreasing for $a_*<t\le1$, normalized by
$\int_{a_*<t<1}\sigma\,dx=1/2$.
For example take a multiple of $\exp(-1/(t-a_*))$ above $a_*$. Let $u_-,u_+$ solve

$$
 -2(t^2 u_\pm')'=16\pi t^2\sigma,\qquad
 u_-(a_*)=u_-'(a_*)=0,\qquad u_+(1)=0,\quad u_+'(1)=1 .
$$

Thus $L(u_\pm\delta)=16\pi\sigma$. The inner function extends by zero, with $|u_-|+|u_-'|+|u_-''|\le C\sigma$ by monotonicity and integration. For a new pair $Z,W$ use inner germs

$$
        (-\partial_e h+u_-\delta,\ -\partial_e P)\big|_{(M,|Q|)}
$$

and outer germs $(u_+\delta,0)$, where $q_1$ is fixed in the differentiation. The inner limiting fluxes at $a_*$ are $(-16\pi,0)$, the outer fluxes at 1 are $(-8\pi,0)$ by $F(u\delta)=-2\,du$. The difference is exactly $(16\pi\int \sigma,0)$. Section 4 gives fixed coefficients with $L Z=16\pi\sigma,\ \operatorname{div}W=0$. This step changes energy at fixed momentum, including for arbitrarily large fixed boosts.

**Nonlinear data.** Start with

$$
 g^-=\delta+r^2 H+D r^3 Z,\qquad
 K^-=r k_1+r^2 U+D r^3 T^{-1}(W).                                           \tag{15}
$$

Near $1$ add the actual remainders $g^o-\delta-r^2h_2,\ k^o-r B-r^2 k_2$, multiplied by a fixed cutoff supported in the outer germ and equal to one near 1. These are $O(r^3)$ with constants independent of $D$. Near $a_*$ take the exact graph of Section 5 with $\lambda=r^2,\ e=M-Dr,\ q_1=|Q|$. Add to (15), with a cutoff equal to one through a fixed right neighborhood of $a_*$ and supported in the inner germ, the difference between that exact graph pair and

$$
 (\delta+r^2 h-D r^3\partial_e h,\quad r^2 T^{-1}(P-D r\,\partial_e P))
$$

evaluated at $(M,|Q|)$ for the coefficients. This difference is $O_D(r^4)$ in each fixed differentiability norm by (13). Thus next to $a_*$ the result is the exact graph plus $D r^3 u_-\delta$ in the metric. Continue by the exact graph all the way inward from $a_*$ to the throat.

In that right neighborhood, expanding the constraints about the vacuum graph gives

$$
 {\cal H}=16\pi D r^3\sigma+O_D(r^5\sigma),\qquad
 {\cal D}=O_D(r^5\sigma).
$$

Indeed the base metric differs from flat by $O_D(r^2)$ in $C^2$, its tensor is $O_D(r^2)$ in $C^1$, and all derivatives needed of the change are $O(D r^3\sigma)$. This proves DEC even at the flat cutoff edge. On the remaining closed annulus $\sigma$ has positive minimum, and

$$
 {\cal H}-2|{\cal D}|_g\ \ge\ 16\pi D r^3\sigma-C_1 r^3-O_D(r^4).
$$

The coefficient $C_1$ comes from the original remainders and the fixed $k_1,H,U$ interactions as in (9). Terms involving $D$ at order three are exactly the prescribed linear sources. Choose $D$ large, then $r$ small. This proves strict DEC there.

At $1$ the full metric and tensor values match the originals. The only tangential-block derivative change in the metric is $D r^3\partial_t(u_+\delta)|_{T S_1}=D r^3 d\omega^2$. In normal polar coordinates $g^o_{tt}=1,\ g^o_{tA}=0$, and these values are preserved. Thus the mean curvature excess is exactly $(D r^3/2)\operatorname{tr}_{\gamma}d\omega^2>0$ for the normalized boundary metric $\gamma$. The throat remains unchanged. The metric on the fixed gluing annulus is $\delta+O_D(r^2)$. In particular the whole fill-in has the area projection property of Section 5 with $m=m_h$.

## 7. Joining, comparing cuts and proving (3)

**Smoothing the join.** For each fixed $r$ and each normalized competitor, we can smooth across the join preserving DEC, the throat and the end, with arbitrarily small uniform relative change of the metric. We give details because the two unmatched second fundamental forms may be large. Use Gaussian coordinates $ds^2+\gamma(s)$ increasing from the fill-in to the exterior. Write

$$
 I=\gamma'/2,\ H=\operatorname{tr}_\gamma I,\quad
 K=\kappa\,ds^2+ds\otimes\omega+\omega\otimes ds+L_T,\quad
 p_T=\operatorname{tr}_\gamma L_T .
$$

Let $\nabla^\gamma$ denote tangential differentiation. Direct contraction using $\Gamma^s_{AB}=-I_{AB},\ \Gamma^A_{sB}=I^A_B$ gives

$$
 \begin{split}
 R&=R_\gamma-2H'-H^2-|I|^2,\\
 {\cal D}_s&=\operatorname{div}_\gamma\omega+H\kappa-I:L_T-p_T',\\
 {\cal D}_A&=\omega_A'+H\omega_A+(\operatorname{div}_\gamma L_T)_A
                     -\partial_A(\kappa+p_T).
 \end{split}                                                                \tag{16}
$$

First make DEC strict near the exterior side. Replace $ds$ by $N ds$ in the displayed decompositions of both tensors, with $N=1-\eta\exp(-1/(b-s))$ for $0\le s<b$ and $N=1$ thereafter. Here $b$ is small with $H>0$ on the collar. In unit normal components, $I,H$ divide by $N$, primes acquire $N^{-1}$, and the algebraic $K$ terms are unchanged. The scalar gains $2H N'/N^3$ plus $O(|1-N|)$ and the momentum changes by $O(|1-N|)$, with uniform constants on a fixed small collar for $1/2<N\le1$. Since $1-N=(b-s)^2N'$, first choose $b$ small, then $\eta>0$ arbitrarily small. This preserves DEC, makes it strict next to the join, and retains $H_->H_+$ since the exterior value only increases to $H_+/N(0)$. It preserves $\gamma,p_T,\omega$ there. Re-express the exterior in Gaussian distance.

In the new joint Gaussian coordinates, $\gamma,p_T,\omega$ are continuous across zero and piecewise smooth. Convolve these, $\kappa$, and $L_T$ in $s$ with a smooth even unit-mass bump $\rho_\epsilon=\epsilon^{-1}\rho(s/\epsilon)$ supported on $[-\epsilon,\epsilon]$, decreasing for $s>0$ on its support. Cut off the convolution to the original fields outside a fixed smaller strict-DEC collar, keeping it unchanged near zero. Project the new $L_T$ to have exactly the new trace $p_T$ by adding half the trace discrepancy times the new metric. Away from $|s|\le\epsilon$ the change tends uniformly to zero in the one-sided $C^2,C^1$ norms needed for the constraints, so strict DEC suffices there on the support of the change.

For $|s|\le\epsilon$, put $\theta=\int_{-1}^{s/\epsilon}\rho$. All bounded entries used in (16), including $\gamma'$, tangential derivatives, $p_T',\omega'$, and the regular part of $\gamma''$, equal the convex interpolations of their two traces up to $O(\epsilon)$. This follows by one-sided Taylor estimates, since only the continuous fields are differentiated normally in these entries. Trace projection changes the interpolated $L_T$ by $O(\epsilon)$ also in tangential norms. The extra singular term in $\gamma''$ is $2(I_+-I_-)\rho_\epsilon$. In $R$ it contributes $2(H_--H_+)\rho_\epsilon+O(\epsilon\rho_\epsilon)$. All other nonlinear expressions differ from the interpolation of their values by $O(\theta(1-\theta)+\epsilon)$, by bounded second derivatives of the formulas on the compact range with positive definite metrics. Estimate the momentum norm by convexity in the common boundary metric, with an $O(\epsilon)$ norm error. Since $\theta(1-\theta)\le\rho(s/\epsilon)$ by monotonicity on each half, the positive jump absorbs both errors involving the bump, and the strict one-sided margins absorb $O(\epsilon)$. This proves the assertion. All smoothing choices can depend on the competitor. The resulting metric approaches the continuous joined metric in relative $C^0$ by taking $\eta$ and then $\epsilon$ arbitrarily small. Changes of Gaussian parameter in this argument are smooth separately on each side and identify the same seam. Equivalently, in the original smooth structure one may identify a fixed original Gaussian collar with the new one by equal signed distances near zero, interpolating the distance change to the identity away from zero. That identification is $C^1$-close to the identity on each side as $\eta\to0$.

By (12), applied after smoothing, the normalized invariant mass $m_X=m_{\rm ADM}(X)/r$ satisfies $16\pi m_X^2\ge A_{\rm join}$, the full enclosing infimum for the throat in the **unsmoothed** joined metric. Indeed every two-area changes by a factor tending uniformly to one, so infima converge as well. All hypotheses of (12) are now present, in particular the rest throat is weakly future trapped and the original end and its charges are unchanged.

**Comparison of areas.** Write $A=A_X/r^2$ in the normalized exterior. We show

$$
        A_{\rm join}\ \ge\ (1-Cr)\min\{16\pi m_h^2,\ A\}.                   \tag{17}
$$

We use the classical coarea and area formulas for smooth surfaces, Sard's theorem, and the round sphere isoperimetric inequality $L^2\ge B(4\pi-B)$ for area $B$ on the unit sphere. We may use smooth cuts strictly off the throat and transverse to the seam. A small collar push and a generic small displacement achieve this with arbitrarily small area change by continuity of the metric. Call the end side $D_\infty$, the inner side $I_h$, and the full cut $S$, of area $s$. Only $s<16\pi m_h^2=O(r^4)$ needs discussion.

In the fill-in shell $1-2r<t<1-r$, the metric is $\delta+O(r^2)$. Coarea on $S$ gives a regular slice $t_0$ where the intersection length is at most $C s/r$. On $t=t_0$ one of the two sides has area $\le C(s/r)^2\le Cr^2 s$ by spherical isoperimetry and uniform metric comparison. Empty intersections are allowed.

* If $I_h$ has that small trace, the portion of $S$ below $t_0$ together with the trace of $I_h$ there projects onto the entire throat sphere under the radial map of Section 5. Every ray from the throat starts in $I_h$ and either meets $S$ or is still in $I_h$ at $t_0$. Hence $16\pi m_h^2\le s+Cr^2s$.
* If $D_\infty$ has small trace, its trace at 1 is covered by radial projection in $x$ of its trace at $t_0$ and of $S$ in the intervening shell. This projection has two-Jacobian at most $1+Cr$, since $t_0\ge1-2r$ and both metrics differ from their Euclidean models by $O(r^2)$. Thus the trace at 1 has area at most $(1+Cr)|S\cap\{t_0\le t\le1\}|+Cr^2s$. In the exterior the boundary of the truncated end side consists of the exterior part of $S$ and this trace. Keeping the end component, filling any bounded pockets and rounding corners gives $A\le(1+Cr)s$. For clarity, transversality gives compact smooth intersection curves along which two smooth faces meet. A collar push off the boundary and rounding in shrinking tubes about these curves cost arbitrarily little area for each fixed competitor. The comparison only uses the area of the trace in the common metric.

In either case, rearranging and taking the infimum gives (17).

**Orientability.** For a nonorientable competitor take the connected orientation double cover of the smooth joined manifold. Both lifted throats have the required expansion. Keep one lifted end and truncate the other at a large sphere, which has negative future expansion for the normal pointing into the retained part by AF decay. Apply (12) with all these boundary components. Its enclosing area is at least the original one. Indeed, push any full cut slightly off all obstacles and take its end side, extended by the empty set in the deleted tail. Project the end side to the base, i.e. take the union over both sheets. This contains the distant end and avoids a throat collar. Its frontier area is at most the cut area, by local isometry and subadditivity of perimeter for a union. One can see smooth approximation directly by first perturbing the cut to be transverse to its deck translate. This uses ordinary transversality for two disjoint source patches, possible because the involution is free, using finitely many patches on the compact cut. The projected faces meet along transverse double curves and can be rounded as above. Take the end component. Passing to the limit gives the claim. Thus (17) applies on the base unchanged. For finitely many AF ends one may likewise truncate all but the designated end when cuts are defined relative to that end, with the distant other ends on the obstacle side.

Combining (12), (14), and (17), multiplying the mass back by $r$, proves (3). The constants in (17) use only the constructed fill-in. For area outer minimization $A$ tends to $4\pi$, so the first branch governs. Equations (1)–(4) and the volume expansion prove the asserted comparisons.

## 8. What the estimates leave open

For general exteriors one may justify $E\ge|P|$ by gluing the actual ball and using [The Positive Mass Theorem for Creased Initial Data, Theorem 1.3](https://arxiv.org/pdf/2508.17585) in its AF class. Take zero boost at the crease. The induced metric agrees, the mean curvature jump is zero, and the normal momentum jump vanishes because $(K-(\operatorname{tr}_g K)g)(\nu,\cdot)$ has components $(-\operatorname{tr}_S K,K(\nu,\cdot)|_{TS})$. This is the equality case of the crease **condition**. Orientable three-manifolds are spin, and the orientable double cover suffices otherwise since the theorem treats each end. This observation is auxiliary. The explicit upper competitors have real mass by (10), and for timelike central density the filled-in Penrose argument itself forces $E>|P|$.

In the usual orientable, one-ended convention excluding even disconnected $C^2$ generalized apparent horizons, a strictly exterior smooth minimal full enclosure is impossible. Indeed use it as the inner barrier $H=0\le|\operatorname{tr}_S K|$ and a distant coordinate sphere as the strict outer barrier in [Existence, regularity, and properties of generalized apparent horizons, Theorem 1.1](https://arxiv.org/pdf/0805.4454). The ambient completeness required there can be arranged by smooth continuation and capping behind the original boundary, with no energy condition used for this barrier theorem. The resulting separating surface satisfies $H=|\operatorname{tr}_S K|$, sufficient for the squared condition. In particular if the enclosing infimum is attained strictly in the exterior by a smooth full cut, its first variation would give such a barrier. This observation is only used to describe the gap.

A minimizing enclosure with contact on $S_r$ need not be minimal on the contact set. Its being small in area does not put the entire enclosure strictly outside $S_r$. A push-off can preserve area to high accuracy while losing the inner barrier inequality. The card places no uniform collar control on competing exteriors. We have neither excluded the small enclosures in (4) under the stated no-horizon rule nor constructed an admissible family exploiting them to lower the mass. Thus for $M>|Q|$ we do not assert existence or value of the general limit for $b$.

## 9. Context and verification scope

The [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-009560/) and the [survey](https://arxiv.org/abs/2401.05128) motivate the two admissibility conditions. The public [large-sphere submission for PC-9558](https://github.com/wwwbxy123/physics-commons-solutions/blob/38639f5d5bebcfd1addcda90af5788a62f5844fe/pc-9558/proof.md), especially Sections 3–5, informed the use of linear constraint interpolation, the Schwarzschild bend and corner smoothing. The [PC-8409 discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/14311) points to the preprint Penrose input. No solution claim from those submissions is assumed. Here the order-$r$ Hessian, the radial equations for general small-sphere jets, the fixed-momentum energy decrement, and the comparison of cuts at scale $r^6$ address the small-sphere regime. The numerical lower bound depends explicitly on (12).

The companion verifier checks finite identities using exact rational polynomial arithmetic. In particular it compares the average boundary fluxes with the interior constraint expressions for arbitrary Taylor coefficients, using $\langle n_i n_j\rangle=\delta_{ij}/3$ by rotational invariance and unit length. Odd moments vanish. It checks (6)–(7) on general derivative data at a point rotated to the pole and (16) in a tangential normal frame. The differential-geometric existence, regularity and smoothing arguments and the external theorem require mathematical review.

