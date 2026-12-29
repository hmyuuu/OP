# Compact dipole matter and the quantitative partially massless limit

**PC-005175 (PC-5175) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

Two distinct issues enter the de Sitter Higgs problem. Can a single-valued charged order parameter have the proposed quadratic action in a broken phase? How does a normalized longitudinal state sit inside the massive one-particle space? We prove an obstruction for finite multiplets of ordinary phase-charged scalars. At a constant condensate, a second zero of the angular kinetic matrix is forced at mass squared zero under any of three regularity hypotheses, including smooth second-order variational equations on full jets. In this last case the entire angular column vanishes. With the spin-two gauging, a pure metric perturbation is then a zero direction, excluding the required mass increment. A smooth higher-order extension matching the complete local Higgs action shows why the hypotheses matter.

For every integer spin $s\ge2$ in $D=d+1\ge4$ we also give explicit isometries for the free massive representations approaching maximal depth. Write $\eta=\sqrt{m^2-m_{\rm PM}^2}/H$. On a common Hilbert space the de Sitter actions converge in operator norm locally uniformly, at sharp order $\eta$. The diagonal blocks converge at order $\eta^2$. For every fixed group element outside the rotation subgroup, the off-diagonal block is in weak Schatten class $d$ and **fails** to be in Schatten class $d$, however small $\eta>0$ is. We give an exact angular momentum sum rule, a proof for finite boosts, and the corresponding statement on bosonic Fock space. These statements concern the free particle spaces. An interacting microscopic Hilbert space remains open.

## 1. Target and scope

Use signature $(-,+,\ldots,+)$, $H>0$, $\mathrm{Ric}=dH^2g$, and $\Box=\nabla^\mu\nabla_\mu$. Define

$$
 P_{\mu\nu}a=\nabla_\mu\nabla_\nu a+H^2g_{\mu\nu}a,\qquad
 L=\operatorname{tr}P=\Box+DH^2,\qquad
 Q(B)=(\operatorname{tr} B)^2-B_{\mu\nu}B^{\mu\nu}.
$$

Use the hyperboloid $X\cdot X=H^{-2}$ in flat signature $(1,D)$. Its ambient coordinate functions obey $PX^A=0$ by the second fundamental form. At each $x$, the value and first derivative of $\alpha=b\cdot X$ are independent data, given by the normal and tangent components of $b$. In particular there is such an $a$ with $a(x)=1$, $da(x)=0$.

The spin-two target is [arXiv:2507.15932, (2.3), (2.6), (3.11)–(3.20)](https://arxiv.org/html/2507.15932). In a lift $\Phi=\rho e^{i\theta}$, set $e=q M^{(6-D)/2}$, so a rescaled gauge parameter acts by

$$
 \theta\mapsto\theta+e\beta,\qquad h\mapsto h+P\beta.
$$

The only angular dependence of the matter density is $\rho^4 M^{-4}Q(P\theta-e h)$. For $\rho=v$ the identity

$$
 \int Q(P\theta)=dH^2\int\theta L\theta                                      \tag{1}
$$

uses invariant volume and compactly supported variations throughout. Indeed $g^{\mu\nu}L\theta-P^{\mu\nu}\theta$ is divergence free by the Ricci commutator, so its contraction with $P\theta$ integrates to just the metric term. Thus the decoupled phase has kinetic coefficient $2dH^2v^4/M^4>0$ and mass squared $-DH^2$. In unitary gauge the shift in the spin-two mass squared is $2e^2v^4/M^4$.

There is a global question even on nowhere vanishing fields. Two lifts differing by $2\pi$ give tensors differing by $2\pi H^2g$. Their $Q$'s generally differ, including in their first variations. For example (1) gives an angular equation at fixed $v$ proportional to $L\theta$, which changes by a nonzero constant. A local choice of lift suffices for the expansion in the source. We study the cost of removing that choice.

## 2. An obstruction at the condensate

### Theorem 1

Work at $D\ge3$. Use finitely many real scalar components $y$ including complex scalars written in Cartesian coordinates, with $R(t)=\exp(tT)$ a direct sum of rotations by $q_i t$ and identities. Charges may be arbitrary real numbers. Allow inert spectator fields, including tensors. Assume a local smooth variational system, invariant up to a divergence under

$$
 y(z)\longmapsto R(\alpha(z))y(z),\qquad \alpha=b\cdot X.
$$

Take a de Sitter covariant system with a de Sitter invariant stationary background $Y_*=(v,\text{spectators})$ and $w=Tv\ne0$. Use single-valued Euler equations $E$ with the volume factor stripped off. In cases 1 and 3 the domain includes all derivative jets above the constant condensate's rotation orbit and its closure, at the given spectator values. Case 2 only needs the analytic domain specified there. Denote the full linearization at $Y_*$ by $J$. Write $w$ also for its extension by zeros.

Any **one** of the following suffices.

1. At fixed undifferentiated fields the equations are polynomials of finite order and degree in differentiated jets. Their coefficients can be smooth functions of field values.
2. The equations are real analytic in finite Cartesian jets on a connected rotation-invariant domain containing the zero jet and the background, with dipole covariance there wherever defined. For this case it suffices that the infinitesimal covariance holds throughout.
3. All equations are smooth of order at most two on full jets over the orbit, in a domain open about these jets. No polynomial or analyticity condition is imposed.

Then
$$
 J(w)=0,\qquad J(w\alpha)=0\quad(\alpha=b\cdot X).                            \tag{2}
$$
If all fields are scalars, write $J=K(\Box)$ in the invariant background. Every entry of the column $K(z)w$ is divisible by $z(z+DH^2)$. In case 3 that column vanishes identically.

In the spin-two gauged system suppose in addition that $\delta y=e\beta Ty$ and $\delta h=P\beta$, with the other spectators inert. The dipole transformation follows by taking $\beta=\alpha/e$ for $e\ne0$. Under the hypotheses above,
$$
 J(0,g,0)=0,                                                                 \tag{3}
$$
where the indicated slot is $h$. Thus the unitary-gauge quadratic action of §1, including its nonzero mass increment, is impossible in these variables. The conclusion persists upon eliminating other fields by a regular linear Schur complement on the modes in question.

### Proof

The Euler equations obey pointwise covariance $E[R(\alpha)y]=\mathcal R(\alpha)E[y]$ with the spectators understood and $\mathcal R$ acting by $R$ on the charged equations and identity otherwise. This follows by varying the action with compact support and using $(R^{-1})^{\mathsf T}=R$. Divergences drop out. Dipole covariance already gives the second assertion of (2). The issue is the first one, since a nonzero constant is **not** a reducibility parameter.

**Polynomial derivatives.** Fix a point $x$ and the function $a$ from §1. Apply the symmetry with parameter $-t a$ to the field configuration with constant charged fields $R(t)v$. At $x$ the transformed values are $v$ and the differentiated jets of $R(t(1-a))v$ are polynomials in $t$. This follows by the finite product rule, since $1-a$ vanishes there. The spectator jets have not changed. Thus
$$
 \mathcal R(-t)E[R(t)v](x)=E[R(t(1-a))v](x)                                  \tag{4}
$$
is polynomial in $t$. The left side is bounded by compactness of the closed rotation orbit and smoothness. It is constant, and zero at $t=0$. This works pointwise for every $x$. Differentiating the family of constant rotated solutions gives $J(w)=0$.

**Cartesian analyticity.** There is a stronger independent constant rotation symmetry of the equations. At a fixed point the infinitesimal transformation with parameter $a$ acts on finite jets as $S+N$. Here $S$ acts by $T$ on every charged jet and $N$ inserts differentiated copies of $a$ multiplying lower jets. The latter is strictly triangular in jet order, hence nilpotent, and commutes with $S$. On each finite space of homogeneous Taylor coefficients of the equations at zero, the induced operator is the sum of a semisimple map (input $S$ minus output $T$, with zero on inert outputs) and a commuting nilpotent map (input $N$). Indeed tensor powers differentiate by a sum of commuting copies on separate factors. On a nonzero eigenspace of the semisimple map this sum is invertible by a finite geometric series. Covariance therefore puts every coefficient in the zero eigenspace. The constant-rotation infinitesimal covariance identity holds near zero and extends by the real analytic identity theorem. It implies (2) at a solution. This proof includes arbitrary analytic higher-derivative interactions of fixed finite jet order.

**Smooth second-order equations.** We supply the variational step since smoothness alone does not imply polynomial dependence on jets. Use local components $Y^i$ of all fields and coordinate derivatives, temporarily restoring the volume density in $E$. Write the linearization as
$$
 A_{ij}^{ab}\partial_a\partial_b+B_{ij}^a\partial_a+C_{ij},\qquad
 A_{ij}^{ab}=A_{ij}^{ba},
$$
with the symmetric Hessian derivative defined by contraction with a symmetric increment. The second variation is symmetric. Equating the top two orders with the formal adjoint gives
$$
 A_{ij}^{ab}=A_{ji}^{ab},\qquad
 B_{ij}^b+B_{ji}^b=2D_a A_{ij}^{ab},                                           \tag{5}
$$
where $D_a$ denotes total jet differentiation. The left side has no third jets. Testing the free third jet in component $k$ against $\xi_a\xi_c\xi_f$, then contracting with $\xi_b$, gives
$$
 \frac{\partial A_{ij}^{ab}}{\partial Y^k_{,cf}}\,
             \xi_a\xi_b\xi_c\xi_f=0.
$$
Consequently each equation restricted to a Hessian line of direction $p^j\xi_a\xi_b$ is affine for any field vector $p$, after summing with $p^jp^k$. This applies to every output, including spectator equations.

In (4) the transformed first derivatives of charged scalars vanish at $x$, and their Hessians are $tH^2 w\,g$. Decompose $g$ into a finite signed sum of rank-one covariant tensors. At fixed lower jets each equation is separately affine in the coefficients of these directions, hence a multiaffine polynomial by repeated two-point interpolation. Restricting to the line parametrized by $t$ gives a polynomial. Boundedness in (4) finishes the argument. This proof needs full Hessian lines, not just the perturbative patch of one lift.

**Consequences.** For scalar fields each invariant differential entry is a polynomial in $\Box$. Its leading symbol is an invariant polynomial of one covector, hence a power of its metric square up to scale, or zero in odd order. Subtract the matching power of $\Box$ and iterate, using transitivity for the coefficients. Applying (2) to constants and to $\Box\alpha=-DH^2\alpha$ gives the two distinct roots. A polynomial of degree at most one with both roots is zero. More generally, with only a two-derivative scalar kinetic matrix the phase cannot even acquire a kinetic mixing column under these hypotheses.

For the gauging, the constant local gauge parameter gives $J(ew,H^2g,0)=0$, proving (3) by subtraction. A parameter constant on a neighborhood suffices. The free PM Hessian annihilates $g$ by this same gauge identity. The added Fierz–Pauli term has gradient proportional to $h-g\,\operatorname{tr}h$, nonzero on $g$. The radial mode has no quadratic mixing in the target. Finally if the block matrix on retained and eliminated variables kills $(u,0)$ then both the retained and mixed rows kill $u$, as does the Schur complement whenever defined. This proves the theorem. $\square$

### Corollaries and limits of the obstruction

* Even without gauging, a regular reduction retaining the angular coordinate along $w$ cannot yield just the Klein–Gordon inverse propagator $Z^2(z+DH^2)$ there. That operator is invertible at $z=0$. This tests an expansion **at the nonzero condensate**, irrespective of the absence of a free kinetic term at the origin.
* For a scalar residual kernel $k(z)$ real and regular on $[-DH^2,0]$ with only the two forced zeros, both simple, $k'(-DH^2)$ and $k'(0)$ have opposite signs by constancy of the sign in the open interval. Its two inverse residues therefore have opposite signs. This elementary pole test presumes a regular scalar reduction with both poles retained. It is not a positivity test for arbitrary constrained systems.
* For analytic Cartesian matter the extra symmetry argument works for any linear family of shift functions having some nonzero value at each point. If these solve $(\Box+c)\alpha=0$ with $c=(s-1)(s+D-2)H^2>0$, the scalar column has the corresponding pair of roots $0,-c$.
* No theorem here requires an invariant state under the broken symmetry. The argument is about local equations. It also applies to an exact effective action if those same hypotheses hold for its equations. A nonlocal effective action, extra inhomogeneously transforming fields, an unwrapped phase, or equations defined only on restricted jets can evade it. Excluding all microscopic theories would require control of these possibilities.

## 3. A smooth compact-phase extension and its cost

There is a single-valued classical action in Cartesian $\Phi$ and $h$, smooth even at $\Phi=0$, that matches the **entire source density** near the condensate. Its equations have higher order elsewhere.

Write $B^0=B-g\operatorname{tr}(B)/D$. On $\rho>0$ set
$$
 \chi=\log(\rho/v),\qquad B=P\theta-e h,\qquad
 u=\operatorname{tr}(B)/(DH^2)\pmod{2\pi}.
$$
Both $B^0$ and this circle-valued $u$ are gauge invariant and independent of the lift. Take a smooth $2\pi$-periodic $F$ equal to $u^2$ for $|u|<\pi/4$ and zero for $\pi/2<|u|\le\pi$. Use a smooth radial cutoff $a(\rho)$ zero for $\rho\le v/3$, one for $\rho\ge 2v/3$. For explicit choices set $b(t)=0$ for $t\le0$ and $\exp(-1/t)$ otherwise, $S(t)=b(t)/(b(t)+b(1-t))$, and take
$$
 a=S(3\rho/v-1),\qquad F(u)=u^2 S(2-4|u|/\pi)\quad(-\pi\le u\le\pi)
$$
extended periodically. The cutoff is constant near zero in the second formula. Define
$$
\begin{aligned}
 \mathcal L={}&\mathcal L_{\rm PM}(h)+\mu^{D/2}\rho^2-\tfrac{\lambda}{2}\rho^4\\
 &+a(\rho)\rho^4\left[
 \frac{Q(P\chi)+D d H^4 F(u)-B^0:B^0}{M^4}
 +\frac{2L\chi}{M^2}\right].
\end{aligned} \tag{6}
$$
The whole cutoff term is defined to be zero near $\rho=0$. The colon contracts both tensor indices. The PM term is $-\tfrac14(C_{\mu\nu\rho}C^{\mu\nu\rho}-2C_{\mu\nu}{}^\nu C^{\mu\lambda}{}_\lambda)$ with $C_{\mu\nu\rho}=2\nabla_{[\mu}h_{\nu]\rho}$. Its gauge invariance follows from the constant-curvature commutator. The remaining invariances follow from the definitions, including global dipole symmetry at $e=0$. Smoothness in Cartesian jets follows from the cutoff near zero and the lift independence everywhere else.

Near the background the identity $Q(B)=(d/D)(\operatorname{tr}B)^2-B^0:B^0$ recovers the source with $f=v$. Indeed the gauged logarithmic tensor is $\Phi^2(P\chi+iB)$. The trace term plus its conjugate sees only $\chi$. This proves equality before integrations by parts.

For an exact parameter check put $x=H^2/M^2$ and choose
$$
 \mu^{D/2}=v^2(\lambda-Dx),\qquad 2\lambda>6Dx+dD x^2,\qquad M,v>0.            \tag{7}
$$
Take $\theta=\chi=0$, $h=0$. In units of $v^4$, the radial part near this point is
$$
 e^{4\chi}\left[M^{-4}Q(P\chi)+2M^{-2}L\chi-\lambda/2\right]
 +(\lambda-Dx)e^{2\chi}.
$$
The linear term integrates to zero. By (1) the quadratic radial density modulo a divergence, in the same units, is
$$
 \left(\frac{dH^2}{M^4}+\frac8{M^2}\right)\chi\Box\chi
 -\left(2\lambda-6Dx-dD x^2\right)\chi^2 .
$$
The radial mass squared is the ratio of the second positive coefficient to the first. The other quadratic terms are exactly $\mathcal L_{\rm PM}+v^4 M^{-4} Q(P\theta-e h)$. The mixed term is $2ev^4M^{-4} h^{\mu\nu}(P_{\mu\nu}\theta-g_{\mu\nu}L\theta)$. For $e\ne0$ in this patch the phase can be set to zero. For $e=0$ it gives (1).

At fixed $\rho=v$ the fourth-order principal polynomial of the phase equation at covector $\xi$ is
$$
 \frac{v^4}{M^4}\frac dD\,(F''(u)-2)\,[g^{ab}\xi_a\xi_b]^2.                   \tag{8}
$$
This is the second variation in the Hessian direction $\xi\otimes\xi$. Since $F''$ has zero mean it cannot equal 2 everywhere. In particular (8) is nonzero for non-null $\xi$ in the flat part of the cutoff. Equation (6) evades all three alternatives of Theorem 1. It supplies neither a regular propagator at the origin nor a proof of quantum stability on the full field space.

## 4. A quantitative Hilbert-space limit

The rest of the paper concerns free representations and is independent of choosing (6). For the mass and quotient dictionary see [arXiv:2111.04591, §4, (4.72)–(4.76)](https://arxiv.org/pdf/2111.04591). The longitudinal interpretation and abstract split are prior results, see [arXiv:1812.08167, §3](https://arxiv.org/pdf/1812.08167) and [arXiv:2212.09646, (6.21)–(6.22)](https://arxiv.org/pdf/2212.09646). The spin-two intertwining diagram and invariant forms appear in [arXiv:2606.26221, (5.129)–(5.137)](https://arxiv.org/pdf/2606.26221). Our question concerns normalized vectors, operator topology, rates and summability across the limit.

Put
$$
 \begin{gathered}
 d=D-1\ge3,\quad G=SO_0(d+1,1),\quad K=SO(d+1),\quad
 r=d/2-1,\quad 0<\eta<r,\quad u=\sqrt{r^2-\eta^2},\quad \Delta=d/2-u,\\
 \frac{m^2}{H^2}=(\Delta+s-2)(d-\Delta+s-2)
 =(s-1)(s+d-3)+\eta^2.
 \end{gathered} \tag{9}
$$
Here $u$ is a representation parameter distinct from the angle in §3. Write $m_{\rm PM}^2/H^2=(s-1)(s+d-3)$ for the scalar-gauge-parameter point. Let $t(g)\ge0$ be the boost rapidity in $g=k_1a_t k_2$ with $k_i\in K$. Let $\mathcal S_p$ consist of operators with $p$-summable singular values, $p\ge1$. Use the weak Schatten norm
$$
 \|T\|_{d,\infty}=\sup_{n\ge1} n^{1/d-1}\sum_{k=1}^n s_k(T),
$$
where $s_k$ are singular values in decreasing order. Finiteness is equivalent to $s_n(T)=O(n^{-1/d})$ by monotonicity and integral comparison.

### Theorem 2

For integer $s\ge2$ there are explicit rotation-equivariant unitaries from the massive one-particle spaces to a fixed $\mathcal H$, and an orthogonal splitting $\mathcal H=P_0\mathcal H\oplus P_+\mathcal H$ there. Write $U_\eta$ for the transported action. There is a unitary action
$$
 U_0=U_{\rm exc}\oplus U_{\rm PM}
$$
on that splitting. The first summand is the scalar of mass squared $-(s-1)(s+d-1)H^2$ with degrees $0,\ldots,s-1$ quotiented out on $S^d$. The second is the maximal-depth PM space, with both signs included when $d=3$.

For a constant depending only on $d,s$,
$$
 \|U_\eta(g)-U_0(g)\|_{d,\infty}\le C_{d,s}\,t(g)\eta .                        \tag{10}
$$
On each compact set of $G$ both diagonal differences are $O(\eta^2)$ in this norm. The off-diagonal block has the following sharp properties for **each** $g\notin K$,
$$
 \begin{aligned}
 \|P_+U_\eta(g)P_0\|_{\rm op}&=c(g)\eta+O_g(\eta^2),\quad c(g)>0,\\
 P_+U_\eta(g)P_0\in\mathcal S_p&\quad\Longleftrightarrow\quad p>d .
 \end{aligned}                                                               \tag{11}
$$
The second line holds for every $0<\eta<r$. It also holds for the full difference in (10). For $g\in K$ all differences and mixing vanish. The order in operator norm on compact sets containing $K$ and a nonrotation cannot be improved even by arbitrary additional unitary identifications.

Here $P_0,P_+$ are unrelated to the differential operator $P$ of §1. Equation (11) measures mixing of rotation types under a change of frame. It does not represent particle production.

## 5. Construction on the sphere

### 5.1. Rotation types and generators

Take $\mathcal H=L^2(S^d,\operatorname{Sym}^s_0 T^*S^d\otimes\mathbb C)$ with round metric. Start with smooth sections. The action uses the pullback by $g^{-1}$ with its differential divided by its conformal scale $\Omega$ on each index, times $\Omega^\Delta$. Thus the indices transform by the orthogonal part. For a unit direction in $\mathbb R^{d+1}$ write $x$ for its coordinate function on $S^d$ and $M_x$ for multiplication. Choose the sign of the boost so the pullback flow has velocity $\operatorname{grad}x$. Since $\nabla^2x=-x g_{S^d}$ its infinitesimal orthogonal part is zero in parallel frames. The generator before changing the norm is
$$
 A_\Delta(x)=\nabla_{\operatorname{grad} x}-\Delta M_x
             =-\tfrac12[C,M_x]+uM_x,                                         \tag{12}
$$
where $C$ is the positive rotation Casimir. On this bundle
$C=\nabla^*\nabla+S$, $S=s(s+d-2)$. Indeed the sum of negative squares on the rotation group splits at a frame into horizontal geodesic derivatives and the vertical $SO(d)$ Casimir on the fiber. The fiber is the degree $s$ scalar harmonic representation of $SO(d)$, of eigenvalue $S$. The product rule with $\nabla^*\nabla x=d\,x$ gives (12).

We record the representation-theoretic inputs. The compact picture, orthogonal branching rule, scalar intertwining eigenvalues and adjacent-type rule are given in [arXiv:2406.11349, §1.2 and Prop. 1.3, (A)–(C)](https://arxiv.org/pdf/2406.11349). The commutator method is the [spectrum generating construction](https://doi.org/10.1006/jfan.1996.0008). Specializing the branching rule to fiber highest weight $(s,0,\ldots)$ gives a multiplicity-one sum
$$
 V_{\ell j},\qquad \ell\ge s,\qquad
 \begin{cases}
 j=0,\ldots,s& d\ge4,\\
 j=-s,\ldots,s& d=3.
 \end{cases}
$$
With $b=|j|$ the Casimir on this type is
$$
 C_{\ell j}=\ell(\ell+d-1)+b(b+d-3).                                         \tag{13}
$$
This is the orthogonal highest weight formula $\sum_i\lambda_i(\lambda_i+d+1-2i)$ for $\lambda=(\ell,j,0,\ldots)$. Denote the type projections by $\Pi_{\ell j}$, put $P_0=\sum_\ell\Pi_{\ell0}$ and $P_+=I-P_0$.

Multiplication by $x$ changes just one of $\ell,j$ by one. Indeed it is proportional to the difference of (12) at two weights, so the cited adjacent-type rule applies. The possible same-type term vanishes since the antipodal pullback commutes with $K$, acts by a scalar on each type, and anticommutes with $M_x$. For an edge from $\alpha$ to $\beta$ define $\delta=(C_\beta-C_\alpha)/2$. In the increasing directions for $\ell$ and $b$ respectively,
$$
 \delta=\ell+d/2,\qquad \delta=b+r.                                          \tag{14}
$$
Reverse edges have the negative gaps. The block of (12) is $(u-\delta)\Pi_\beta M_x\Pi_\alpha$.

### 5.2. Positive norms and isometries

Use weights
$$
 \begin{aligned}
 W_\ell(u)&=\prod_{k=s}^{\ell-1}\frac{k+d/2+u}{k+d/2-u},\\
 v_0(u)&=\frac{r-u}{r+u}=\frac{\eta^2}{(r+u)^2},\qquad
 v_b(u)=\prod_{a=1}^{b-1}\frac{a+r+u}{a+r-u}\quad (b\ge1),\\
 w_{\ell j}(u)&=W_\ell(u)v_{|j|}(u).
 \end{aligned}                                                               \tag{15}
$$
Empty products equal one. Give the sections the squared norm $\sum w_{\ell j}\|\Pi_{\ell j}f\|_2^2$. The ratio on every edge is $(\delta+u)/(\delta-u)$, exactly the condition for (12) to be skew in this norm, since $M_x$ is self-adjoint. All weights are positive in the indicated range and polynomially bounded in $\ell$ with polynomially bounded inverses for fixed $\eta>0$ (take logarithms of the products). The skew identity extends from finite sums to smooth sections by rapid spectral decay. Along a smooth group orbit it implies constant norm by differentiation. Rotations and boosts generate $G$, so the completion carries a strongly continuous unitary action, first by smooth continuity and then density. This is the spinning complementary series of (9), with overall normalization $w_{s,1}=1$.

The unitary $J_\eta$ to $\mathcal H$ multiplies each type by $\sqrt{w_{\ell j}}$. It carries smooth sections bijectively to smooth sections. In the transported representation the boost blocks are
$$
 \Pi_\beta B_\eta(x)\Pi_\alpha=
 -\operatorname{sgn}(\delta)\sqrt{\delta^2-r^2+\eta^2}\,
                  \Pi_\beta M_x\Pi_\alpha .                                   \tag{16}
$$
The only edges with vanishing square root at $\eta=0$ are $0\leftrightarrow |j|=1$ at fixed $\ell$. Their coefficient has magnitude **exactly** $\eta$.

### 5.3. The two Hilbert spaces at the endpoint

At $u=r$, (15) is semidefinite with radical $j=0$. The action at $\Delta=1$ on the quotient by that radical is isometric by the same derivative argument, giving the PM representation on $P_+\mathcal H$ with weights $W_\ell(r)v_b(r)$, $b\ge1$. Keep the radical separately with weights $W_\ell(r)$, obtained by dividing its prelimit form by $v_0(u)$ before taking the limit. It is invariant under the original action at $\Delta=1$ because it is the radical of an invariant form. Formula (12) restricted to it is skew for these new weights by the horizontal ratios. Its completion thus gives another unitary action. After the two square-root isometries their direct sum has (16) at zero.

Here is an explicit scalar identification including the norm. On the sphere set
$$
 \mathcal D_s f=(\nabla_{(i_1}\cdots\nabla_{i_s)} f)^0,
$$
where the superscript removes all traces. It intertwines scalar weight $1-s$ with tensor weight 1. To see this, lift $f$ to a homogeneous function of degree $s-1$ on the future null cone via $F(\lambda(1,n))=\lambda^{s-1}f(n)$ and extend smoothly and homogeneously locally off the cone. Take $s$ flat derivatives, restrict to tangent vectors to the section $(1,n)$, and remove traces. Two extensions differ locally by the ambient quadratic form times a smooth function. On restriction the terms are zero or contain a trace. An insertion of the radial vector in the differentiated tensor gives zero by homogeneity, so the result descends to tangent vectors modulo the radial line. Its homogeneity is $-1$. Under a Lorentz map the cone representative is rescaled by $\Omega^{-1}$ and unit tangent vectors transform modulo the radial line by the orthogonal part. This proves the weights. The restricted tensor is $\mathcal D_s f$ since differentiating the round embedding introduces metric factors in every lower-order correction. Equivalently contract with a complex null tangent $z$ and differentiate along $n+\tau z$ in the complexified sphere at $\tau=0$ using only jets. The curve has zero acceleration and contraction kills all traces.

For a degree $\ell$ scalar harmonic, restriction of a homogeneous harmonic polynomial on $\mathbb R^{d+1}$, this calculation gives zero for $\ell<s$. For $\ell\ge s$ the example $(p\cdot n)^\ell$ with complex $p\cdot p=0$ gives the falling factorial times $(p\cdot z)^s(p\cdot n)^{\ell-s}$, nonzero for $n=e_1$, $p=e_1+i e_2$, $z=e_2+i e_3$. By multiplicity one the image of each such harmonic space is $V_{\ell0}$. Thus the PM radical is the scalar image on finite sums, and its completion in the rescaled norm is the closure of that image.

Put $\lambda_\ell=\ell(\ell+d-1)$. On scalar harmonics
$$
 \mathcal D_s^*\mathcal D_s=h_\ell I,\qquad
 h_\ell=c_{d,s}\prod_{k=0}^{s-1}(\lambda_\ell-\lambda_k),\qquad c_{d,s}>0.
$$
Indeed this invariant scalar operator is a degree $s$ polynomial in the positive Laplacian by leading-symbol subtraction as in §2. Its leading coefficient is the squared norm of the trace-free part of a unit covector to the $s$th tensor power, and its $s$ roots were just found. Hence
$$
 \frac{W_{\ell+1}(r)h_{\ell+1}}{W_\ell(r)h_\ell}
   =\frac{\ell+d-1}{\ell+1}
      \frac{(\ell+1)(\ell+d+s-1)}{(\ell-s+1)(\ell+d-1)}
   =\frac{\ell+d+s-1}{\ell-s+1}.                                               \tag{17}
$$
The scalar squared norm on the quotient is therefore $\sum_{\ell\ge s} N_\ell\|f_\ell\|_2^2$ with
$N_\ell=(\ell+d+s-2)!/(\ell-s)!$, up to one overall constant. This is the positive exceptional scalar form at weight $1-s$, giving $m_\phi^2/H^2=(1-s)(d+s-1)$. For spin two the lost scalar harmonics are the constant and the linear functions on $S^d$. The scalar mass and the removed degrees agree with the free shift quotient in [arXiv:2212.09646, §§5–6](https://arxiv.org/pdf/2212.09646).

For this exact choice of $N_\ell$ a scalar state embeds isometrically into each massive weighted space by
$$
 f_\ell\longmapsto
 \sqrt{\frac{N_\ell}{h_\ell W_\ell(u)v_0(u)}}\,\mathcal D_s f_\ell,\qquad\ell\ge s.
                                                                                \tag{18}
$$
Under $J_\eta$ this is independent of $\eta$. It has a $1/\eta$ normalization for fixed degree in the original sections. Merely setting $u=r$ in the unrescaled spin norm would erase this entire particle. The map is rotation-equivariant. Its failure to intertwine boosts at positive $\eta$ is measured below.

## 6. An exact sum rule and an upper estimate uniform in angular momentum

Call an edge horizontal if $\ell$ changes and vertical if $j$ changes. Let $x_i$, $1\le i\le d+1$, be orthonormal coordinate functions in the ambient Euclidean sense. For any unit vector $f$ in $V_{\ell j}$ define probabilities over the neighboring types by
$$
 p_\beta=\sum_i\|\Pi_\beta M_{x_i} f\|_2^2,\qquad X_\beta=\delta_{\beta,\ell j}-d/2 .
$$
We write $\mathbb E$ for the weighted sum. The sphere identities $\sum x_i^2=1$, $\sum x_i\nabla x_i=0$ and $\sum \nabla x_i\otimes\nabla x_i=g_{S^d}^{-1}$, with (12), give
$$
 \sum_\beta p_\beta=1,\qquad
 \mathbb E X=0,\qquad
 \mathbb E X^2=C_{\ell j}-S.                                                   \tag{19}
$$
In fact the block of $\nabla_{\operatorname{grad}x_i}$ is $-X_\beta\Pi_\beta M_{x_i}$ on this input. Pair it with $M_{x_i}f$ and sum to get the first moment. Sum its squared norms to get $\|\nabla f\|^2$ for the second.

On horizontal edges $X$ equals $\ell$ or $-\ell-d+1$. On vertical edges it equals $b-1$ for increasing $b$ and $-b-d+2$ for decreasing $b$. Evaluate the quadratic with the horizontal roots in (19). This gives the identity
$$
 \sum_{\beta\ {\rm vertical}}(\ell-X_\beta)(\ell+d-1+X_\beta)p_\beta
         =S-b(b+d-3).                                                         \tag{20}
$$
All factors on the left are positive for allowed vertical edges, with product bounded below by a positive multiple of $(1+\ell)^2$ for fixed $d,s$. Thus every vertical coordinate block has operator norm $O_{d,s}((1+\ell)^{-1})$. For $b=0$ only $X=-1$ occurs vertically. Using (16) gives the exact scalar-to-PM sum rule
$$
 \boxed{\displaystyle
 \sum_{i=1}^{d+1}\|P_+B_\eta(x_i) f\|^2
     =\eta^2\frac{s(s+d-2)}{(\ell+1)(\ell+d-2)}
       \|f\|^2,\qquad f\in V_{\ell0}.}                                         \tag{21}
$$
In particular at $\ell=s$ the fraction is $s/(s+1)$, independently of dimension.

Write $T_x=-P_+M_x P_0+P_0 M_x P_+$. Equations (14)–(16) yield on smooth sections
$$
 B_\eta(x)-B_0(x)=\eta T_x+R_\eta(x),\qquad
 P_+R_\eta P_0=P_0R_\eta P_+=0.                                               \tag{22}
$$
On all other edges $|\delta|>r$, and the absolute change in the coefficient is
$$
 \frac{\eta^2}{\sqrt{\delta^2-r^2+\eta^2}+\sqrt{\delta^2-r^2}} .
$$
It is $O(\eta^2/(1+\ell))$ horizontally and $O(\eta^2)$ on the remaining vertical edges. In the latter case the multiplication block supplies the missing decay by (20). Hence every block of $T_x$ and of $\eta^{-2}R_\eta(x)$ has norm $O_{d,s}((1+\ell)^{-1})$, uniformly in the parameter and unit direction.

For completeness, each $V_{\ell j}$ has dimension $O_{d,s}((1+\ell)^{d-1})$. In the Weyl dimension formula for $SO(d+1)$ the only growing factors are from positive roots containing the first weight coordinate. There are $2(m-1)$ such roots for $SO(2m)$ and $2(m-1)+1$ for $SO(2m+1)$, both $d-1$. The $j=0$ dimension is exactly
$$
 n_\ell=\binom{\ell+d}{d}-\binom{\ell+d-2}{d}\asymp_d(1+\ell)^{d-1}              \tag{23}
$$
by harmonic decomposition. Restricting inputs to $\ell\le L$ costs rank $O_{d,s}((1+L)^d)$. The remaining operator norm is $O((1+L)^{-1})$ by bounded row and column counts of blocks and Cauchy–Schwarz. Finite-rank approximation therefore proves
$$
 \|T_x\|_{d,\infty}\le C,\qquad \|R_\eta(x)\|_{d,\infty}\le C\eta^2.             \tag{24}
$$

### Passing to group elements

Abbreviate $U_\eta(a_t)$ by $U_\eta(t)$ along one boost, and $B_\eta-B_0$ by $D_\eta$. For $t\ge0$,
$$
 U_\eta(t)-U_0(t)=\int_0^t U_\eta(t-v)D_\eta U_0(v)\,dv .                        \tag{25}
$$
One may differentiate $U_\eta(t-v)U_0(v)$ on smooth sections, which are invariant under both actions by §5 and polynomial bounds on all changes of norm. The identity then extends by density using (24). The integrand is operator-norm continuous since $D_\eta$ is compact and the unitary groups and their adjoints are strongly continuous. For each $n$ the sum of the first $n$ singular values is a norm on compact operators (the supremum of the absolute sums of $n$ paired matrix elements between two orthonormal frames). Apply this bound to Riemann sums and pass to the operator-norm limit for fixed $n$ before taking the supremum. Thus no continuity in the weak ideal norm is required. From (24), $\eta<r$ and unchanged rotations we obtain (10).

Substitute (22) in (25) and replace the left unitary in the term with $T_x$ by $U_0$. Using (10) in operator norm and (24) in weak norm gives
$$
 U_\eta(t)-U_0(t)=\eta A(a_t)+O_{d,s}((t+t^2)\eta^2),\quad
 A(a_t)=\int_0^t U_0(t-v)T_x U_0(v)\,dv,                                      \tag{26}
$$
in the weak norm, by the same singular-value argument. Left and right rotation factors give $A(g)$ for all $g$, equivalently the unique right derivative in $\eta$ at zero. It is off-diagonal. This proves the diagonal estimates.

## 7. Why the exponents are sharp for finite transformations

### 7.1. The rate

The group law shows $a(g)=A(g)U_0(g)^*$ satisfies
$$
 a(gh)=a(g)+U_0(g)a(h)U_0(g)^* .
$$
It is skew-adjoint by unitarity, off-diagonal, and zero on $K$. Its zero set is a subgroup. Any subgroup containing $K$ and a nonrotation is all of $G$. Indeed it then contains $a_t$ for some $t>0$ in a fixed direction. The rapidities of $a_t k a_t$ as $k$ varies fill $[0,2t]$, since the time-time entry is $\cosh^2t+c\sinh^2t$ with $-1\le c\le1$. Stripping the rotations and multiplying proves the assertion. If $P_+A(g)P_0$ vanished at any nonrotation, skew-adjointness of $a(g)$ would force $a(g)=0$ and then $a$ would be identically zero. But $A(a_t)/t\to T_x$ in operator norm as $t\downarrow0$ by compactness, and (21) gives a nonzero $T_x$. This proves the first line of (11) with $c(g)=\|P_+A(g)P_0\|_{\rm op}$.

Even the freedom to conjugate by unitaries $Z_\eta$ cannot give an $o(\eta)$ uniform error on $K\cup\{g\}$ for any fixed $g\notin K$. If the error there is $\epsilon$, then $\|[Z_\eta,U_0(k)]\|\le\epsilon$ for all rotations. Averaging the conjugates of $Z_\eta$ over rotations gives a commuting contraction within $\epsilon$ in operator norm (weak integration suffices). For $\epsilon<1$ this contraction is invertible with singular modulus between $1-\epsilon$ and 1. Its polar unitary commutes with $K$ and lies within $2\epsilon$ of $Z_\eta$. It preserves each type by multiplicity one. Replacing $Z_\eta$ by it changes the error by at most $4\epsilon$ and preserves the norm of the mixing block. Hence $5\epsilon\ge\|P_+U_\eta(g)P_0\|$.

### 7.2. The Schatten threshold

Membership for $p>d$ follows from (10). To prove failure at $p=d$ for each finite nonrotation we must exclude cancellations in the boost integral. Nonmembership for a generator alone would not suffice.

Fix $\eta>0$ in (9), abbreviate $U=U_\eta$, and suppose $P_+U(g)P_0\in\mathcal S_d$ at some nonrotation. The inverse lies in the same $K$ double coset, so taking adjoints gives the opposite block as well. Therefore
$$
 b(g)=U(g)P_0U(g)^*-P_0=[U(g),P_0]U(g)^*
$$
belongs to $\mathcal S_d$. Its cocycle law under $\operatorname{Ad}U$ makes the elements with this property a subgroup containing $K$, hence all of $G$ by §7.1. Moreover $\|b\|_{\mathcal S_d}$ is locally bounded. The two-boost product in §7.1 bounds it on rapidities up to $2t(g)$ by twice its value at $g$ and iteration covers compact sets. It is measurable as an $\mathcal S_d$-valued map by finite-dimensional compressions converging pointwise in $\mathcal S_d$.

Choose a smooth compactly supported function $\psi$ of integral one for left Haar measure, averaged under conjugation by $K$. Put
$$
 C_*=\int\psi(h)b(h)\,dh\in\mathcal S_d .
$$
This norm integral exists by the preceding bounds. It commutes with $K$ since $b(khk^{-1})=\operatorname{Ad}U(k)b(h)$. Hence it acts by scalars $c_{\ell j}$ tending uniformly to zero as $\ell\to\infty$ by compactness and multiplicity one. Now
$$
 U(g)(P_0+C_*)U(g)^*-P_0
   =b(g)+\operatorname{Ad}U(g)C_*
   =\int\psi(g^{-1}h)b(h)\,dh                                                  \tag{27}
$$
is smooth in $\mathcal S_d$ by differentiation of the test function. At the identity its derivatives along the $d+1$ boosts thus belong to $\mathcal S_d$. Tested between finite-type vectors these derivatives are $[B_\eta(x_i),P_0+C_*]$, since such vectors are smooth and $C_*$ preserves their finite type sums. In the block from $(\ell,0)$ to $(\ell,j)$, $|j|=1$, the multiplier of the original boost block is
$$
 1+c_{\ell0}-c_{\ell j}.
$$
Its modulus is at least $1/2$ for all sufficiently large $\ell$.

Stack the $P_+$-from-$P_0$ blocks of the $d+1$ derivatives as a single map to $d+1$ orthogonal copies of $P_+\mathcal H$. It must belong to $\mathcal S_d$ by the finite sum property. Different input degrees have orthogonal images because the only crossing edges keep $\ell$ fixed. By (21), on every sufficiently large input degree all $n_\ell$ singular values are at least
$$
 \frac{\eta}{2}\sqrt{\frac{s(s+d-2)}{(\ell+1)(\ell+d-2)}}.
$$
Their $d$th powers sum to at least a positive constant times $\eta^d\sum_{\ell\gg1}\ell^{-1}$ by (23), a contradiction. The ideal inclusion for $p\le d$ and compression of the full difference finish (11) and Theorem 2. $\square$

## 8. Fock spaces and the spin-two application

Let $\Gamma_s(\mathcal H)=\bigoplus_{n\ge0}\operatorname{Sym}^n\mathcal H$ denote bosonic Fock space (the subscript here means symmetric). Take the free vacuum in degree zero and second-quantize the one-particle isometries. The endpoint identification is
$$
 \Gamma_s(\mathcal H)\simeq
 \Gamma_s(P_0\mathcal H)\otimes\Gamma_s(P_+\mathcal H),
$$
as seen by splitting symmetric tensors by occupation number or mapping exponential vectors to the tensor product of the two projected exponential vectors. On the sectors of at most $N$ particles,
$$
 \|\Gamma_s(U_\eta(g))-\Gamma_s(U_0(g))\|_{\le N}
 \le N\|U_\eta(g)-U_0(g)\|_{\rm op}.
$$
This follows by telescoping the tensor powers. Truncating any vector and bounding the tail by twice its norm proves strong convergence locally uniformly in $g$ on the full space. The free massive radial scalar from (7) may be included as a fixed additional Fock factor.

For fixed $g\notin K$ full Fock operator-norm convergence actually fails. By (10)–(11) the relative unitary $U_0(g)^*U_\eta(g)$ differs from the identity by a nonzero compact normal operator. It has an eigenvalue $e^{i\theta_\eta}\ne1$ with principal argument tending to zero as $\eta\downarrow0$. Take a unit eigenvector and the symmetric tensor power with occupation nearest $\pi/|\theta_\eta|$. The norm difference on these vectors tends to 2, the largest possible. This also distinguishes convergence of states with a fixed particle cutoff from a uniform estimate over all particle numbers.

For the spin-two theory in §1,
$$
 \eta=\frac{\sqrt{2}\,|e|v^2}{HM^2},\qquad
 \sum_i\|P_+B_\eta(x_i) f\|^2
     =\frac{2d\,\eta^2}{(\ell+1)(\ell+d-2)}\|f\|^2,\qquad f\in V_{\ell0}.
$$
At fixed $H,M,v$ the mixing falls linearly in $|e|$ for each fixed nonrotation as $e\to0$, while the compressed action differs from the limiting action by $O(e^2)$ on compact sets. At $\ell=2$ the summed squared infinitesimal mixing per unit vector is $2\eta^2/3$. The angular normalization of §1 acts on the bulk field. Equation (18) fixes an overall convention for boundary states. No bulk interacting field operator is inferred from that convention.

## 9. Independent spin-two identity for verification

A check of (21) can avoid the bundle Casimir entirely. In this paragraph take $s=2$ on the unit sphere. Let $f,h$ be scalar harmonics of degrees $\ell,m$, and write $L=\lambda_\ell$, $M=\lambda_m$ locally. Twice integrating the scalar product rule against $x_i$ gives
$$
 \int x_i\langle\mathcal D_2 h,\mathcal D_2 f\rangle
     =R(M,L)\int x_i\bar h f,\qquad
 R(M,L)=\tfrac14(M+L-d)(M+L-d-2(d-1))-\frac{ML}{d}.                              \tag{28}
$$
Indeed $\int x_i\langle\nabla h,\nabla f\rangle$ acquires the factor $(M+L-d)/2$. The Laplacian of the gradient inner product equals $(-M-L+2(d-1))$ times that inner product plus twice the Hessian contraction by the Ricci commutator. Subtract the trace product to obtain (28). Taking a constant weight instead gives $h_\ell=(d-1)L(L-d)/d$.

The summed scalar multiplication probabilities for $m=\ell+1,\ell-1$ are respectively $(\ell+d-1)/(2\ell+d-1)$ and $\ell/(2\ell+d-1)$. In fact multiplication of a homogeneous harmonic polynomial $f$ by $x_i$ decomposes into a harmonic of degree $\ell+1$ and $|x|^2\partial_i f/(2\ell+d-1)$. Summing the gradient squares on the unit sphere gives $L+\ell^2$ times the original norm squared, proving the lower probability, and both sum to one. By (28), to get the horizontal probabilities for the normalized tensor image multiply each scalar probability by $R(M,L)^2/(h_m h_\ell)$, setting a missing degree $m<2$ to zero. Subtract their sum from one. The result is
$$
 \frac{2d}{(\ell+1)(\ell+d-2)} .
$$
The verifier checks this rational identity symbolically after clearing denominators, with the bottom degree treated separately.

## 10. A short-distance test for a physical charged field

The free quotient in §5 specifies where the longitudinal states live. It does not give an operator $\Phi$ on those states. There is a separate quantum obstruction to some such proposals, even if one drops every locality assumption on the **equations** in Theorem 1.

### Proposition 3

In the ungauged theory suppose an exact symmetry of the field algebra takes a physical complex scalar $\Phi(x)$ to $e^{iq\alpha(x)}\Phi(x)$ for all $\alpha=b\cdot X$, $q\ne0$. Suppose the admissible states include a state $\omega$ and its whole symmetry orbit under composition with these automorphisms. No invariant vacuum or unitary implementation in a single broken sector is required. Assume the two-point functions have ordinary restrictions at nearby spacelike separated points. Fix a point $p$, a unit spacelike tangent $n$, and put $x_\pm=\exp_p(\pm\epsilon n/2)$. Define

$$
 W_\omega(n,\epsilon)=\omega\big(\Phi(x_+)\Phi^\dagger(x_-)\big),\qquad
 W_\omega^{\rm ev,od}=\tfrac12\big(W_\omega(n,\epsilon)\ \pm\ W_\omega(-n,\epsilon)\big)
$$

with the upper sign for the even part. If for some common positive normalization $Z(\epsilon)$ the even part satisfies $Z W_\omega^{\rm ev}\to C\ne0$, then the orbit cannot satisfy $Z W^{\rm od}=o(\epsilon)$ in every state.

Indeed $\delta=\alpha(x_+)-\alpha(x_-)=\epsilon\,d\alpha_p(n)+O(\epsilon^3)$. The transformed odd part is exactly

$$
 W_{\omega_\alpha}^{\rm od}
 =\cos(q\delta) W_\omega^{\rm od}+i\sin(q\delta) W_\omega^{\rm ev}.               \tag{29}
$$

If the odd estimate holds for $\omega$, its transformed normalized odd part divided by $\epsilon$ tends to $iqC\,d\alpha_p(n)$. This can be chosen nonzero by §1. More generally, if the first odd coefficient exists it translates by this amount. This proves the proposition. $\square$

Two applications spell out the short-distance hypothesis.

* In four dimensions a common ordinary scalar Hadamard singular part with no background connection has a nonzero $1/\epsilon^2$ coefficient on a unit spacelike geodesic. Its leading transport factor is symmetric and the remaining logarithmic and smooth terms are $o(1/\epsilon)$. Thus $Z=\epsilon^2$ gives the contradiction. For the common singular part see [arXiv:1708.00444, §§I–II](https://arxiv.org/pdf/1708.00444) and the model form in [arXiv:1305.0217, (5.1)](https://arxiv.org/pdf/1305.0217). Allowing the connection itself to transform would change the premise.
* More generally assume a scalar-primary short-distance expansion in $D>2$, normalized by $\epsilon^{2\Delta_\Phi}$, with a nonzero identity coefficient. Require the usual spin and dimension power counting through relative order one, a remainder $o(\epsilon)$ in these state expectations, regular local one-point functions, and no additional directional background tensors. Specifically a primary of dimension $\Delta'$ and its level-$k$ descendants enter at relative powers $\Delta'+k$ with the rotational tensor structures of a scalar pair. Then only scalar primaries can contribute through order one besides the identity. Indeed the unitary conformal bounds give $\Delta'\ge D-2+J$ for symmetric traceless spin $J\ge1$ and $\Delta'\ge(D-2)/2$ for nonidentity scalars, see [arXiv:1212.4103, §1](https://arxiv.org/pdf/1212.4103). The identity has vanishing derivatives. Scalar coefficients at the midpoint are even in $n$, so (29) rules out this expansion on the orbit. The expansion and its remainder are explicit assumptions. A leading scaling dimension alone would not suffice.

The test applies to an exact phase-charged local field before gauging. It does not apply to a gauge-dependent variable outside the physical field algebra, to an emergent low-energy symmetry, or to the shift-invariant tensor observables of the free scalar quotient.

## 11. What remains open

The obstruction concerns local equations with specified transformation laws and regularity. It does not cover all ways to realize a charged order parameter as a composite, to impose constraints, or to realize a symmetry only in the infrared. Equation (6) proves an exact classical match of a germ, with a demonstrated change of differential order. The free Hilbert spaces control how the longitudinal particle separates, including a sharp bound over infinitely many angular momenta. Neither result constructs a positive microscopic field algebra, a dynamics through the symmetric phase, or an interacting UV limit. These are the unresolved parts of PC-5175.
