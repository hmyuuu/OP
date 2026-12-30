# A material-coordinate Cauchy construction for an accelerated Born–Infeld point charge

**PC-4740 · Proposed Full Solution** in a weighted analytic and exterior Sobolev topology, for distributional evolution with continuous fields off the line.

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement

I use the existential formulation of the [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004740/). The distinction between analyticity of the initial data and analyticity of the solution at the corner is important. In general an outgoing characteristic separates two different analytic germs. Only their values have to agree. This allows even the unperturbed electrostatic initial field with arbitrarily prescribed analytic acceleration from rest.

Take units with light speed and Born–Infeld field scale one, and first take $Q>0$. Write $T,x$ for laboratory coordinates. Set

$$
 W=(1+|D|^2+|B|^2+|D\times B|^2)^{1/2},\qquad E=W_D,\quad H=W_B .
$$

The energy and momentum densities are $(W-1)/(4\pi)$ and $D\times B/(4\pi)$. The equations sought are

$$
 \partial_T D=\operatorname{curl}H-4\pi Q\dot q\,\delta_q,\quad
 \partial_T B=-\operatorname{curl} E,\qquad
 \operatorname{div} D=4\pi Q\delta_q,\quad \operatorname{div} B=0 .
$$

**Theorem.** Translate the initial point to zero. Take any future timelike real analytic trajectory near zero, parametrized in the lab by $T$, with initial velocity $V$. Write $x=s\omega$, $|\omega|=1$. On a punctured ball prescribe laboratory Cauchy data

$$
 D=s^{-2} f(s,\omega)\omega+s^{-1}u(s,\omega),\qquad
 B=B_V(\omega)+s\,w(s,\omega),\qquad
 B_V=\frac{V\times\omega}{\sqrt{1-|V\times\omega|^2}} .                 \tag{1}
$$

Here $u$ is tangent, $w$ is an arbitrary three-vector subject to the constraint below, and the profiles are real analytic through $s=0$ on the resolved cylinder. Require $f_0=f(0,\cdot)>0$, $\int f_0\,d\omega=4\pi Q$, and the two ordinary divergence constraints away from zero. Outside a smaller positive radius take $H^m$ fields, integer $m\ge4$, agreeing on the overlap. No condition on the acceleration or its derivatives is imposed by the fields.

For some $T_*>0$ the data have a distributional evolution on $[0,T_*]$, continuous and locally Lipschitz off the line, piecewise classical there, with the indicated initial trace. The time can be chosen locally uniformly in the topology below. There is a uniform finite energy bound, the momentum density is continuous in time into $L^1$, and the total field momentum $P$ is $C^1$ with a right derivative at zero. In fact its derivative has a real analytic extension at zero from the right. In an orthonormal Fermi–Walker triad $e_i(t)$ along the line, with proper time $t$, four-velocity $U$, and $\mathrm{sp}$ denoting lab spatial projection, the force is

$$
 -P'(T(t))=\frac{1}{4\pi U^0(t)}
 \int_{S^2} f_0(\omega)\,\mathrm{sp}\!\left(\sum_i n_i(t,\omega)e_i(t)\right)d\omega .       \tag{2}
$$

The analytic unit vector $n$ is constructed below. It is the direction of the material ray at the point in the instantaneous rest frame. For $V=0$ this gives $-P'(0)=\int f_0\omega\,d\omega/(4\pi)$.

**Topology and freedom.** For definiteness fix a finite analytic sphere atlas with relatively compact smaller charts covering the sphere. Use sup norms on bounded holomorphic extensions of the profiles to fixed complex neighborhoods of the closed smaller charts and of a fixed radial interval $[0,R]$ including zero. Add the exterior $H^m(|x|>R/2)$ norm. Use the subspace of real, agreeing, constrained data. Use a sup norm on bounded holomorphic trajectories on a fixed disk in $T$ (one can shrink it for the construction), allowing the initial point to vary by translation. Subluminality on a smaller closed real interval and strict positivity of $f_0$ are open. One can impose $\ddot q(0)\ne0$, also open. For variable $V$ use (1) as coordinates on pairs, or subtract a fixed radial cutoff times $B_V$ equal to $B_V$ on the whole collar, making the residual data space independent of the path. This subtraction preserves divergence. In particular at fixed initial position and velocity the open set is a product in the acceleration history and the constrained initial fields.

Indeed $B_V$ is tangent and sphere divergence free since rotation about $V$ preserves its scalar factor. With $w=w_r\omega+w_T$, the only profile equations are

$$
 f_s=-\operatorname{div}_S u,\qquad
 s\partial_s w_r+3w_r=-\operatorname{div}_S w_T .
$$

Thus $u,w_T,f_0$ are independent apart from the stated types and flux, with $w_r=-\int_0^1\lambda^2\operatorname{div}_S w_T(\lambda s,\omega)d\lambda$. For example use entire radial polynomials with analytic angular factors. To extend such data beyond $R$, cut off to the Coulomb field and zero across an exterior annulus in the domain of extension. Each divergence error $g$ has zero mean on **each** sphere by equality of fluxes, so add $-s\nabla_S\Delta_S^{-1}g$ there, using the zero-mean inverse. This correction vanishes on the end collars. Independent smooth solenoidal exterior variations are available. The data have finite energy by (1) and exterior Sobolev embedding. This is openness in a specified asymptotic regularity class. It does not give openness in the bare energy norm, or include arbitrary limiting magnetic fields. No uniqueness among weak solutions is asserted.

For $Q<0$ apply the simultaneous sign change of both fields to the positive-charge result. To restore units with field scale $b_*$, use $T=c\,t_{\rm lab}$, divide all four fields and $Q$ by $b_*$, and use the dimensionless velocity. Multiply the resulting momentum by $b_*^2/c$ and the force by $b_*^2$.

## 2. Frames and algebra

The construction uses an augmentation related to the [symmetric Born–Infeld equations](https://www.math.polytechnique.fr/~brenier/pagesweb-cmls/abi5-yong.pdf). All singular-boundary arguments are given here. Use the analytic tetrad with initial pure boost of velocity $V$ and

$$
 z'=U,\qquad U'=a_i e_i,\qquad e_i'=a_i U,\qquad
 (T,x)=z(t)+X^i e_i(t),\qquad N=1+a(t)\cdot X .
$$

Here $z$ is the worldline and $X$ a rest-space coordinate. These equations follow by solving $e_i'=(U'\cdot e_i)U$ with Minkowski signature $(-+++)$. The metric is $-N^2dt^2+dX^2$ and we work with $N>0$. Fields in the tube are measured in this orthonormal frame.

Write $[Y]_2=\frac12\epsilon_{ijk}Y_i\,dX^j\wedge dX^k$. The two Maxwell forms in the tube are

$$
 \mathcal F= [B]_2+E\cdot dX\wedge Ndt,\qquad
 \mathcal G= [D]_2-H\cdot dX\wedge Ndt .                              \tag{3}
$$

Off the line they must be closed. The constitutive relation is covariant. In fact $L=1-\sqrt{1+B^2-E^2-(E\cdot B)^2}$ uses the two Lorentz invariants of $\mathcal F$, and $L_E=D,\ -L_B=H$ give exactly the stated gradients by solving for $E$ (the root is $(1+B^2)/W$). The first variation times $Ndt\wedge d^3X$ is $-\delta\mathcal F\wedge\mathcal G$ by expansion. Thus $D,H$ transform as the magnetic and negative electric slots of the second form. In a frame moving with velocity $V$ relative to the lab, the constant boost formulas used below are

$$
 D'=\gamma(D+V\times H)-\frac{\gamma^2}{\gamma+1}V(V\cdot D),\qquad
 B'=\gamma(B-V\times E)-\frac{\gamma^2}{\gamma+1}V(V\cdot B),
 \quad\gamma=(1-|V|^2)^{-1/2}.
$$

Define normalized variables

$$
 \tau=1/W,\quad d=D/W,\quad b=B/W,\quad v=(D\times B)/W .
$$

They obey $\tau v=d\times b$, $\tau^2+v^2+d^2+b^2=1$ and $v\cdot d=v\cdot b=0$. Also

$$
 E=d-v\times B,\qquad H=b+v\times D .
$$

The symmetric stress-energy tensor, suppressing $1/(4\pi)$, has components

$$
 \mathcal T^{00}=W-1,\quad \mathcal T^{0i}=Wv_i,\qquad
 \mathcal T^{ij}=W(v_iv_j-d_id_j-b_ib_j-\tau^2\delta_{ij})+\delta_{ij}.       \tag{4}
$$

For example form $G^{\mu\nu}=-2\partial L/\partial\mathcal F_{\mu\nu}$ using antisymmetric variation, so $G^{0i}=D_i,\ G^{ij}=\epsilon_{ijk}H_k$. Then $\mathcal F^{\mu}{}_\lambda G^{\nu\lambda}+\eta^{\mu\nu}L$ gives (4) by substitution. Its divergence vanishes wherever the forms are closed, by $\partial_\nu G^{\nu\lambda}=0$ and the cyclic identity for $\mathcal F$ cancelling $\partial^\mu L$.

## 3. A regular system on the space of rays

Use labels $y=(s,\theta^1,\theta^2)$ with oriented angular coordinates for $\omega$. The independent time is $t$. Seek the spatial map $X(t,y)$ with $X_t=Nv$. In addition to $X,v,d,b,\tau$, evolve columns $F_i$, a scalar density $\rho$ and two vector densities $\alpha^i,\beta^i$ in the labels. Their intended meanings are

$$
 F_i=\partial_i X,\quad J=\det F,\quad C^i=F_j\times F_k\quad ((i,j,k)\text{ cyclic}),\qquad
 \rho=JW,\quad \alpha^i=C^i\cdot D,\quad\beta^i=C^i\cdot B .             \tag{5}
$$

Use $C^i$ as an algebraic function of the independent columns. Repeated label indices sum, $\partial_i=\partial/\partial y^i$ at fixed $t$, and $k=a/N$ below is a vector, distinct from any summation index. Write $l=k\cdot v$.

Here is the first-order system to be solved, with no division by $J$ or $\tau$.

$$
\begin{aligned}
 X_t&=Nv,& (F_i)_t&=N\partial_i v+(a\cdot F_i)v,&
 \rho_t&=-N l\rho,\\
 \alpha^i_t&=\epsilon^{ijh}F_h\cdot(N\partial_j b+(a\cdot F_j)b),&
 \beta^i_t&=-\epsilon^{ijh}F_h\cdot(N\partial_j d+(a\cdot F_j)d).
\end{aligned}                                                        \tag{6}
$$

$$
\begin{aligned}
 N^{-1}v_t&=\rho^{-1}(\alpha^i\partial_i d+\beta^i\partial_i b+C^i\partial_i\tau)
 +(k\cdot d)d+(k\cdot b)b+(\tau^2-1)k+lv,\\
 N^{-1}d_t&=\rho^{-1}(\alpha^i\partial_i v+C^i\times\partial_i b)
 +(k\cdot d)v+\tau k\times b+ld,\\
 N^{-1}b_t&=\rho^{-1}(\beta^i\partial_i v-C^i\times\partial_i d)
 +(k\cdot b)v-\tau k\times d+lb,\\
 N^{-1}\tau_t&=\rho^{-1}C^i\cdot\partial_i v+2l\tau .
\end{aligned}                                                        \tag{7}
$$

Analyticity only requires $\rho,N\ne0$. Changes of angular coordinates respect the system by the density transformation and antisymmetry in (6). One can also obtain (6) from the Maxwell forms dragged with velocity $Nv$, and (7) from them and (4). We will prove the implication needed for existence directly.

For a label covector $\xi$ put $A=\alpha^i\xi_i,\ B_c=\beta^i\xi_i,\ C=C^i\xi_i$. With the convention $Y_t+M^i\partial_i Y=\text{lower order}$ for the full state $Y$, the wave block of $M(\xi)$ is $-N/\rho$ times the symmetric map

$$
 L_\xi(v,d,b,\tau)=(A d+B_c b+C\tau,\ A v+C\times b,\ B_c v-C\times d,\ C\cdot v).
                                                                    \tag{8}
$$

The other rows couple only from that block at principal order. For $R_\xi^2=A^2+B_c^2+C^2>0$, (8) has eigenvalues $\pm R_\xi$ each three times, and zero four times. Indeed $L_\xi^3=R_\xi^2 L_\xi$ by the vector triple product, $\operatorname{tr}L_\xi=0$ and $\operatorname{tr}(L_\xi^2)=6R_\xi^2$. For another way to see the multiplicities, rotate the pair $(d,b)$ by a determinant-one rotation taking $(A,B_c)$ to $(\sqrt{A^2+B_c^2},0)$. Along $C$ one gets a three-variable block coupling the parallel component of $v$ to the parallel component of $d$ and to $\tau$, and a free component of $b$. In the perpendicular plane each component of $d$ couples to the corresponding component of $v$ and the rotated component of $b$, again a three-variable block. Each block has one zero eigenvalue and one pair $\pm R_\xi$. For $C=0$ use any axis. The nonzero speeds of the full system are thus $\pm NR_\xi/\rho$, each with three independent eigenvectors since all remaining rows determine their own components by division by the eigenvalue. We do not need diagonalizability of the zero block away from the corner.

## 4. The laboratory Cauchy surface and outgoing front

The lab slice $T=0,\ x=s\omega$ has analytic inverse Fermi coordinates $t=h(y),\ X=X_0(y)$ by the inverse function theorem. With

$$
 L_V=I+\frac{\gamma^2}{\gamma+1}V\otimes V,\qquad m=L_V\omega,\qquad
 \lambda=|m|=\sqrt{1+\gamma^2(V\cdot\omega)^2}
$$

we have $h=-s\gamma V\cdot\omega+O(s^2)$ and $X_0=sm+O(s^2)$. On this tilted graph set the values of $v,d,b,\tau$ by transforming (1) to the tetrad at $h$, then normalizing. Set

$$
 F_i=\partial_i X_0-Nv\,\partial_i h
$$

and use (5) for the densities. The subtraction is necessary since these columns differentiate at fixed proper time.

To check analytic extension, the lab leading terms are

$$
 E=\omega/\sqrt{1-|V\times\omega|^2}+O(s),\qquad
 H=s^{-2} f_0 V\times\omega+O(s^{-1}) .
$$

These follow by factoring $s^{-2}$ out of $W$. The boost of §2, with an $O(s)$ analytic perturbation of its matrix, gives rest fields

$$
 D_{\rm rest}=s^{-2} f_0 m/\gamma+O(s^{-1}),\qquad B_{\rm rest}=O(s).
$$

In particular $v=O(s),\ d=m/\lambda+O(s),\ b=O(s^3),\ \tau=O(s^2)$. With $d\omega=\sigma\,d^2\theta$, the columns satisfy

$$
 F_s=m+O(s),\quad F_A=s\partial_A m+O(s^2)\ (A=1,2\text{ angular}),\quad
 J=s^2\gamma\sigma+O(s^3).
$$

Consequently at the corner

$$
 \rho=f_0\lambda\sigma,\qquad \alpha^s=f_0\sigma,\qquad \beta^s=0 .
                                                                    \tag{9}
$$

All quantities here and the angular fluxes are analytic. In particular $C^A=O(s)$ has first coefficient orthogonal to $m$, removing the possible pole in $\alpha^A$. All remainder statements in this calculation come from analytic series after the displayed powers are factored out.

At $t=s=0$ the speeds of $M(ds)$ are $0,\pm 1/\lambda$. Since $|\partial_s h|<\lambda$ and $\partial_A h=0$ there, $I-M(dh)$ is invertible. Apply the ordinary [analytic Cauchy theorem](https://www.math.mcgill.ca/gantumur/math580f11/downloads/notes2.pdf) after flattening $t=h$. This gives a full analytic germ $Y^e$ near the corner. It need not satisfy the boundary condition at $s=0$ for $t>0$. We retain it in $h\le t\le Z(y)$, where the front $t=Z$ solves

$$
 \left.(N/\rho)^2\big((\alpha^i Z_i)^2+(\beta^i Z_i)^2+|C^i Z_i|^2\big)
 \right|_{Y^e,\ t=Z}=1,\qquad Z(0,\theta)=0,\quad Z_s(0,\theta)=\lambda .
                                                                    \tag{10}
$$

The derivative of the left side in $Z_s$ is $2/\lambda$ at the corner, so analytic implicit inversion and the same Cauchy theorem with normal variable $s$ give $Z$. In particular $Z>h$ for small $s>0$. This calculation uses the exterior germ even at the front.

## 5. The inner analytic wedge

We give details since the front is characteristic and an unrestricted analytic Cauchy theorem there would be invalid. Use

$$
 r=Z(y),\qquad p=t-r .
$$

At first keep $t,r,\theta$ and write the radial matrix as $M=M(dZ)$ (angular derivatives at fixed $r$ have their own matrices). At the corner the radial part of (7) reads $v_t=d_r,\ d_t=v_r$ and the only extra radial row is $(F_s)_t=\lambda v_r$. Indeed both angular columns and $C^s,\beta^s$ vanish there. Thus in the variables

$$
 O=v-d,\qquad I_c=v+d,\qquad R_c=(F_s-\lambda d,\ \text{all remaining variables except }v,d,F_s)
$$

the corner radial speeds are $1,-1,0$ respectively. The transformation depends analytically on angles. Derivatives of it in the angular rows are lower order. In $p,r$ the system has principal normal terms $(I-M)\partial_p+M\partial_r$.

Subtract the exterior solution, writing the difference in these transformed variables as $w=(w_O,w_I,w_R)$. Moving the departures from the corner matrix to the right gives exactly

$$
 \partial_r w_O=F_O,\qquad
 (\partial_p-\tfrac12\partial_r)w_I=F_I,\qquad
 \partial_p w_R=F_R .                                               \tag{11}
$$

The $F$ on this display denotes right sides, unrelated to the columns. They are analytic in $p,r,\theta,w$, affine in derivatives of $w$. Coefficients of $w_p,w_r$ vanish at $p=r=w=0$ for all angles. Derivative-free terms vanish at $w=0$ because the exterior germ solves the equations. Angular derivatives are allowed with bounded analytic coefficients.

First impose only

$$
 w_I(0,r)=w_R(0,r)=0,\qquad
 w_O(p,0)=-w_I(p,0)-2v^e(p,0) .                                   \tag{12}
$$

The last condition imposes $v=0$ on the collapsed sphere. The constant term of $w$ is zero. For each positive homogeneous degree $j$ in $(p,r)$, the right sides at degree $j-1$ are determined by lower degrees, including their angular derivatives. For $I,R$ integrate a known right side $g$ by

$$
 \mathcal I_c g=\int_0^p g(u,r+c(p-u),\theta)\,du,\qquad c=1/2,\ 0 ,
$$

then use (12) and integrate the first equation in $r$. This gives unique formal coefficients.

**Convergence.** All comparisons in this paragraph are coefficientwise absolute majorization, with angular variables centered at a chart point. Set $x=p+r$ and $y$ equal to the sum of the two centered angular indeterminates. For nonnegative coefficients, $\mathcal I_c$ preserves positivity by the beta integral for $u^i(p-u)^j$. In particular

$$
 \mathcal I_c x^j=\frac{(p+r)^{j+1}-(r+cp)^{j+1}}{(1-c)(j+1)}
 \ \preceq\ 2\,x^{j+1}/(j+1).
$$

Integration from $0$ to $r$ costs at most $x^{j+1}/(j+1)$. Evaluation at $r=0$ preserves the bound. To spell out the majorant, bound all components by one series $Z_*(x,y)$ starting at order one in $x$. Analyticity and the stated vanishings give a common bound on the right sides

$$
 M_*(x,y,Z_*)\,[1+\partial_y Z_*+(x+Z_*)\partial_x Z_*],
 \qquad M_*(x,y,z)=C/(1-L(x+y+z)).
$$

Indeed factor each coefficient vanishing at $p=r=w=0$ into a sum of those variables times analytic coefficients by Taylor expansion. Use geometric coefficient bounds on a smaller polydisk, absorbing the finite numbers of variables and terms in $C,L$. Angular differentiation of a majorized component is bounded by $\partial_y Z_*$. Use $H_*=C'x/(1-L'(x+y))$ to dominate the given $2v^e(p,0)$, whose constant in $p$ vanishes. Take

$$
 (Z_*)_x=(H_*)_x+3M_*\,[1+(Z_*)_y+(x+Z_*)(Z_*)_x],\qquad Z_*(0,y)=0 .
$$

The factor three covers the reflected $I$ term and the radial integral together. The multiplier of $(Z_*)_x$ after rearrangement is one at the origin. Division by it is a geometric expansion with nonnegative coefficients. The ordinary analytic Cauchy theorem therefore gives a convergent series, nonnegative by recursion. The integral bounds prove the claimed majorization by induction in $x$-degree with all angular coefficients retained. This proves convergence without assuming any time jets of a field trace.

**The missing trace.** On $p=0$ let $g(r,\theta)=w_O(0,r,\theta)$. We show it vanishes. At the exterior state there, $I-M_e$ has rank equal to state dimension minus three by (8),(10). Choose three analytic left null rows $L_e$ restricting to the identity on the $O$ columns. This is possible by solving with the complementary minor, invertible at the corner. Apply these rows to the original difference equations before the rearrangement (11), at $p=0$. The term in $(I-M_e)w_p$ disappears. Every other normal coefficient difference multiplying a derivative of either solution is $O(g)$ as an analytic ideal, since $w_I=w_R=0$ on the front. The term $L_e M_e w_r$ is exactly $g_r$ since $L_e M_e=L_e$. Thus $g_r$ is a sum of analytic multiples of $g,\partial_\theta g$, allowing derivatives of the already constructed solutions in those multiples. Since $g(0,\theta)=0$, induction in $r$ gives $g=0$. All state variables agree across the front.

The constructions patch by uniqueness of the analytic outer germ, front and inner recursion. In particular the trace and wall conditions now used for uniqueness are invariant under angular chart changes. A finite cover gives a common collar. This finishes the analytic construction without yet assuming that the augmented variables satisfy the physical constraints.

## 6. Recovering physical fields

### 6.1 Geometry and differential identities

On the initial graph $F_i=\partial_i X$ by construction and $X_t=Nv$. At fixed labels the difference obeys the homogeneous ODE with right side $(a\cdot(F_i-\partial_i X))v$. This proves equality on the outer wedge. At $t=Z$ the common trace of $X$ has tangential derivative $\partial_i X+Z_i X_t$ and $X_t=Nv$ agrees. Thus the fixed-time derivatives agree too, and the ODE proves the assertion inside. In particular $X$ is $C^1$ across the front.

At $s=0$ inside, $v=0$, so $X=0$. Consequently $F_A=0$ there. In the inner germ $X=s(m+O(t,s))$ with the same expansion under angular differentiation. In the outer wedge $|t|\le C s$ and the Taylor expansion at the corner gives $X=sm+O(s^2)$, again with angular derivatives at fixed $t$, since $X_t(0,0,\theta)=0$. In both regions

$$
 F_s=m+O(|t|+s),\quad F_A=s(\partial_A m+O(|t|+s)),\quad
 J=s^2(\gamma\sigma+O(|t|+s)).
                                                                    \tag{13}
$$

Also $v=O(s)$ in both. These estimates justify local changes to spatial coordinates for $s>0$.

We have identically

$$
 \tau=J/\rho,\qquad d=F_i\alpha^i/\rho,\qquad b=F_i\beta^i/\rho .           \tag{14}
$$

For the first identity differentiate the determinant with (6), using $\sum_i F_i\otimes C^i=JI$. The resulting equation for $J/\rho$ is the last of (7) with that quotient in the last term. For the others use

$$
 \sum_{ih}\epsilon^{ijh}F_i(F_h\cdot Y)=C^j\times Y .
$$

For example $\bar d=F_i\alpha^i/\rho$ obeys the second of (7) with $(k\cdot\bar d)v+l\bar d$ in place of $(k\cdot d)v+ld$ and with the already recovered $\tau$. The analogous equation holds for $\bar b$. Thus equality follows by ODE uniqueness, first from the initial graph, then from the common front. In particular $\tau>0$ for $s>0$.

Write $D=d/\tau,\ B=b/\tau$ temporarily without assuming the nonlinear closure. With $E=d-v\times B,\ H=b+v\times D$, (3) pulled back to $(t,y)$ becomes

$$
 [\beta]_{2,y}+N(F_i\cdot d)\,dy^i\wedge dt,\qquad
 [\alpha]_{2,y}-N(F_i\cdot b)\,dy^i\wedge dt                         \tag{15}
$$

in that order. Here $[\ ]_{2,y}$ uses the alternating symbol with label differentials. By (6) and commutation of mixed derivatives of $X$, their exterior derivatives are just $(\partial_i\beta^i)d^3y$ and $(\partial_i\alpha^i)d^3y$. The two divergences are independent of $t$ by taking a further exterior derivative. They vanish on the initial graph by pulling back these three-forms to $T=0$ and using the lab constraints. This works even for a tilted graph because $d^3y$ restricts unchanged. The same pullback to $t=Z$ from either side agrees by equality of the two-form traces, giving zero divergences in the inner wedge. All these arguments so far are away from $s=0$.

### 6.2 Algebraic constraints

These require a separate argument. Set

$$
 S=(v^2+d^2+b^2+\tau^2-1)/2,\quad H_c=v\cdot d,\quad K_c=v\cdot b,\quad
 G_c=\tau v-d\times b .
$$

In the following equations $\nabla$ differentiates in $X$ at fixed $t$, $Dv$ denotes the Jacobian $(\partial_{X_j}v_i)$, and $\mathfrak D=N^{-1}\partial_t|_y$. By (14) the differential operators $\alpha^i\partial_i/\rho,\ \beta^i\partial_i/\rho,\ C^i\partial_i/\rho$ are respectively $d\cdot\nabla,\ b\cdot\nabla,\ \tau\nabla$. Product differentiation in (7) gives

$$
\begin{aligned}
 \mathfrak D S&=d\cdot\nabla H_c+b\cdot\nabla K_c+\tau\operatorname{div}G_c
       +2l S+2(k\cdot d)H_c+2(k\cdot b)K_c+2\tau k\cdot G_c,\\
 \mathfrak D H_c&=d\cdot\nabla S+G_c\cdot(\operatorname{curl}b+k\times b)+2(k\cdot d)S+2l H_c,\\
 \mathfrak D K_c&=b\cdot\nabla S-G_c\cdot(\operatorname{curl}d+k\times d)+2(k\cdot b)S+2l K_c,\\
 \mathfrak D G_c&=\tau\nabla S+(\operatorname{div}v+3l)G_c
                -(Dv)^T G_c+(2\tau S-v\cdot G_c)k .
\end{aligned}                                                       \tag{16}
$$

For the first line use $\operatorname{div}(d\times b)=b\cdot\operatorname{curl}d-d\cdot\operatorname{curl}b$. The next two use $(b\cdot\nabla)b=\nabla(b^2/2)-b\times\operatorname{curl}b$ and its $d$ counterpart. For the last use $(Md)\times b+d\times(Mb)=(\operatorname{tr}(M)I-M^T)(d\times b)$. The verifier also expands (16) as unrestricted polynomial identities.

On the outer side the defects vanish by analytic Cauchy uniqueness on the initial graph at positive small $s$. Indeed the principal matrix of (16) in labels has the same nonzero speed magnitudes as (8) times $N/\rho$, by its scalar-to-vector block and transpose. The graph remains noncharacteristic. The coefficients are analytic there for $s>0$, and the defects themselves are analytic in the original outer germ, so analytic continuation gives zero throughout, including the front.

For the inner side one must check the corner. In (6), $\alpha^s,\beta^s$ are constant in time on $s=0$ because both angular columns vanish. Also $\rho$ is constant there. By (9),(14) at the wall $b=0$ and $d=F_s/\lambda$, with $F_s$ nonzero. Moreover $v$ vanishes there. By (13), $C^s=O(s^2), C^A=O(s)$ and $J/s^2$ is an analytic unit in the inner germ. Thus $\nabla v$ is analytic (angular derivatives of $v$ vanish to first order), and $\nabla b,\nabla d$ have at worst simple poles. Since $G_c=0$ at the wall, $G_c/s$ is analytic.

Induct on homogeneous degree in $(t,r)$ with angular coefficients. All defects start with zero constant by agreement at the corner. If they vanish below degree $j\ge1$, the degree $j-1$ equation for $G_c$ is $\partial_t (G_c)_j=0$ at fixed $r$. Indeed the coefficients of $\tau\nabla$ vanish at the corner by (13),(14) and the remaining coefficients are regular. The front $t=r$ gives $(G_c)_j=0$. Now the possible simple poles multiplying $G_c$ in the other equations contribute nothing at degree $j-1$, since $r/s$ is an analytic unit. At the corner $N d\cdot\nabla$ has radial coefficient one in $r$, $N b\cdot\nabla$ has radial coefficient zero, and angular derivatives do not lower degree. Hence

$$
 \partial_t S_j=\partial_r(H_c)_j,\quad
 \partial_t(H_c)_j=\partial_r S_j,\quad
 \partial_t(K_c)_j=0 .
$$

On the front all traces vanish. This kills $(K_c)_j$ and $S_j+(H_c)_j$, the latter a function of $t+r$. At $r=0$ we have $H_c=0$ from $v=0$, killing $S_j-(H_c)_j$, a function of $t-r$. The induction proves the constraints by analyticity.

We have now recovered $W=1/\tau$ by the norm identity and $d\times b=\tau v$. Consequently (15) are exactly the physical Maxwell forms. Also

$$
 n(t,\omega):=d(t,0,\omega)=F_s(t,0,\omega)/\lambda
$$

is an analytic unit vector. Its normalization follows from propagation of the constraints.

One can sharpen the rest-frame magnetic estimate on the inner side. Write $b=\mu d+b_\perp$, $b_\perp\cdot d=0$. Then $\mu=O(s)$ and $b_\perp=O(s^3)$ by $d\times b=\tau v$. Hence $\beta^s=\mu\alpha^s+O(s^3)$ and $\beta^A=\mu\alpha^A+O(s^2)$, using (13),(14). All the remainder estimates here are analytic divisibility statements, stable under angular differentiation. First $\beta^A=O(s)$ gives $\beta^s=O(s^2)$ by $\partial_s\beta^s=-\partial_A\beta^A$ and its zero trace. Since $\alpha^s$ is a unit this gives $\mu=O(s^2)$. Repeating gives $\beta^s=O(s^3)$ and $\mu=O(s^3)$. Thus $B=b/\tau=O(s)$ on this side in the Fermi frame, even with the freely varying initial coefficients.

## 7. Laboratory domain and exterior extension

We verify that the material construction covers an actual tube in lab spacetime. For fixed labels the lab time derivative is $T_t=N(U^0+v_i e_i^0)>0$ near the corner. The initial graph has $T=0$ and the front has

$$
 T_{\rm front}(s,\theta)=\gamma(\lambda+\gamma V\cdot\omega)s+O(s^2)
$$

with positive linear coefficient. After shortening time and the label ball, each label therefore gives one point at every sufficiently small $T\ge0$. Here the outer and inner germs are used only between their respective boundaries and a common local upper time. On each such slice, put $\xi=s\omega$ and denote the spatial map by $x_T(\xi)$. Extend it by $x_T(0)=q(T)$. Then

$$
 \|D_\xi x_T-I\|\le C(s+T).                                        \tag{17}
$$

To see this, at fixed $T$ the derivative in label $i$ is the spatial projection of

$$
 \sum_j e_j F_i^j-\left(U+\sum_j e_j v_j\right)\frac{\sum_j e_j^0 F_i^j}{U^0+\sum_j e_j^0 v_j},
$$

where each contraction in the fraction and outside it is separate. At the corner the linear map on a column is $L_V^{-1}$ by the initial boost. Now apply (13) to the radial column and to the angular columns divided by $s$, using $|t|\le C(s+T)$. The bounded change from polar orthonormal derivatives to Cartesian ones on smaller charts gives (17). The derivatives agree at the front. Integrating on segments, split at zero when necessary, shows that $x_T-q(T)$ differs from the identity by a Lipschitz map of constant less than $1/2$. Thus it is injective and its image contains the concentric ball of half the label radius by contraction. In particular $s$ and $|x-q(T)|$ are uniformly comparable. The solution is locally Lipschitz off the line, including across the analytic front, since all field traces agree and the two inverse maps are regular there.

All lab components of (3),(4) are $O(s^{-2})$ uniformly by (13),(14), the bounded normalized variables and bounded frame changes. Thus the integral of their absolute values in a lab ball of radius $\epsilon$ around the point is $O(\epsilon)$ uniformly, also as $T\downarrow0$. Local $L^1$ continuity follows by removing a small ball and using continuity on the rest.

For completeness, an auxiliary exterior evolution can be taken in the same normalized variables, avoiding any smallness condition on the exterior fields. Choose an annular band strictly within the initial tube but away from zero. Extend $D,B$ inside a smaller radius by smooth cutoff to zero. This auxiliary extension need not be solenoidal in the discarded region. On the lab space use the following ordinary quasilinear system, with $\mathcal L=\partial_T+v\cdot\nabla$,

$$
\begin{aligned}
 \mathcal L v&=(d\cdot\nabla)d+(b\cdot\nabla)b+\tau\nabla\tau,\\
 \mathcal L d&=(d\cdot\nabla)v+\tau\operatorname{curl}b,\quad
 \mathcal L b=(b\cdot\nabla)v-\tau\operatorname{curl}d,\quad
 \mathcal L\tau=\tau\operatorname{div}v .
\end{aligned}                                                       \tag{18}
$$

Its matrices are symmetric by (8) with $A=d\cdot\xi,\ B_c=b\cdot\xi,\ C=\tau\xi$ and scalar advection added. The unknown $(v,d,b,\tau-1)$ starts in $H^m(\mathbb R^3)$ by smooth composition on a bounded range and the assumed regularity. We use the classical [local symmetric hyperbolic existence theorem](https://www.math.cmu.edu/~iantice/notes/quasilinear_hyperbolic_systems.pdf), in the form for smooth symmetric matrices, identity time matrix, $m>3/2+1$, giving a classical solution bounded in $H^m$ for short time with time derivative bounded in $H^{m-1}$. Initially $\inf\tau>0$ and this persists. The constraints follow by the homogeneous symmetric system (16) with $k=0,\ \mathfrak D=\mathcal L$, by the $L^2$ energy estimate. In detail, integration by parts bounds the derivative of the squared norm by a bounded constant times itself using bounded first derivatives of the solution.

Dividing (18) by $\tau$ gives

$$
 \partial_T D=\operatorname{curl}(v\times D+b)-v\,\operatorname{div} D,\qquad
 \partial_T B=\operatorname{curl}(v\times B-d)-v\,\operatorname{div} B .
$$

Thus either divergence $g$ solves $\partial_T g+\operatorname{div}(vg)=0$ and stays zero away from the causal reach of the cutoff. In that region these are Maxwell's equations. Conversely any smooth physical solution off the line satisfies (18) in the lab. Indeed use $\partial_T W+\operatorname{div}(Wv)=0$ and the three momentum equations from (4), expanding with $\operatorname{div}(Wd)=\operatorname{div}(Wb)=0$. The other rows follow from the curls.

Take a narrower band inside the original band. For sufficiently short time the front stays nearer the charge and the tube solution is smooth in this overlap. The two solutions of (18) agree there. For a direct argument use backward balls expanding toward the initial plane with speed larger than the operator norms of both normal matrices for all unit covectors and than $|v|$. Choose the time so they stay in the original band. The difference solves a symmetric system with bounded zeroth order terms from differences of the coefficients times bounded first derivatives. In forward time the shrinking ball contributes a nonpositive net boundary term to the squared norm by the speed bound. Gronwall gives zero from the common initial value. Thus we may join in an open band. This proves global spatial existence on a short interval, with no gluing source.

At infinity the fields are bounded and continuous into $L^2$ by (18), positive $\tau$ and smooth composition. All components in (4) vanish quadratically in the weak-field limit, so are integrable there, continuously in time by Cauchy–Schwarz. Together with the tube estimate this proves the energy bound and $L^1$ continuity of momentum on the closed time interval.

### Common existence interval

Here are details about uniformity. Around any fixed pair in §1 shrink the complex charts and trajectory disk once to bound finitely many derivatives by the assumed norms. The minima of $f_0,\sigma,1-|V|,\lambda-|\gamma V\cdot\omega|$ on the relevant real compact sets are bounded away from zero in a small neighborhood. All analytic inversions above take place with uniformly invertible linear part there, including the frame coordinate map, the Cauchy time matrix and the scalar inversion in (10). On smaller complex polydisks their derivatives stay uniformly close to the center values by Cauchy bounds, so the usual contraction proof of implicit inversion gives common domains. Removing known powers of $s$ is bounded on smaller disks by Taylor's formula.

For each use of ordinary analytic Cauchy theory one can subtract the given analytic initial value, giving zero Cauchy value. A common bound on the analytic right sides on a polydisk in normal coordinate $u$, tangential coordinates $x_i$, unknowns and tangential derivatives gives a common scalar majorant

$$
 \partial_u Z=\frac{C}{1-L(u+\sum_i x_i+Z+\sum_i\partial_i Z)},\qquad Z(0,x)=0.
$$

Choose $C,L$ by geometric coefficient bounds, increasing $L$ for repeated components. The scalar theorem applies at zero. Its nonnegative coefficients dominate by induction on the normal degree. Thus these finitely many successive applications, including ODEs, give uniform smaller polydisks and bounds. For the inner germ the same observation applies to the explicitly divided majorant of §5. Compactness gives common real radii and derivative bounds in (13),(17). Fix the overlap band strictly inside them. Exterior cutoff norms are uniformly bounded since the cutoff radius is now fixed, analytic profiles control the intermediate annulus, and the initial $H^m$ norms control the rest. The usual symmetric hyperbolic lifespan estimate in (18) depends only on this norm bound for the affine matrices with identity time coefficient. The positive lower bound for $\tau$ and the cone speed bounds are uniform after shortening time. This yields the claimed local uniformity.

## 8. Line distributions and the derivative

The following calculations use test functions supported away from the temporal endpoints first. At the front all fluxes are continuous, so integration by parts on the two sides cancels the interface terms. For the line excise $s<\epsilon$ in material labels. For small enough $\epsilon$ the portion of the tube boundary meeting the support near the line lies entirely on the inner side, since $T_{\rm front}=O(\epsilon)$. The $L^1$ bounds justify taking the limit in volume integrals.

On $s=\epsilon$ the angular parts of (15) tend respectively to zero and $f_0\sigma\,d^2\theta$ by (9) and the constant wall values. Their mixed time-angular parts vanish in the limit since $F_A=O(s)$. Testing the exterior derivatives against a smooth one-form, its pullback on the wall tends to its value on the worldline tangent times $dt$. Thus $d\mathcal F=0$ and $d\mathcal G$ is the line current with mass $4\pi Q$, oriented forward (the spatial flux for outward increasing $s$ is positive). Explicitly in lab coordinates the latter three-form is

$$
 4\pi Q\delta_q\,\big(d^3x-dT\wedge[\dot q]_{2,x}\big).
$$

Expanding (3) yields exactly the two sourced and two homogeneous equations of §1. Initial values follow by the already established local $L^1$ continuity.

For (4), integrate the conservation law for each fixed lab component. In the tetrad, the outward surface covector times measure for the moving label sphere, oriented from the removed region into the field, is

$$
 N(-v\cdot C^s,\ C^s)\,dt\,d^2\theta .
$$

Indeed its tangents are $N(U+v_i e_i)$ and the two angular columns. Contracting the second index of (4) against this covector gives, apart from the factor $N\,dt\,d^2\theta$, the tetrad components

$$
 \left(v\cdot C^s,\ -\alpha^s d-\beta^s b+(1-\tau)C^s\right).
$$

The advective products have cancelled exactly. Transform the free index back to the lab. The resulting distributional four-divergence of (4), tested against a scalar $\phi$ componentwise, is

$$
 -\int \phi(z(t))\int_{S^2} f_0(\omega)\sum_i n_i(t,\omega)e_i(t)\,d\omega\,dt .    \tag{19}
$$

The sign is the flux from the hole into the field, since the distributional divergence pairs with minus the derivative of the test function.

Take the spatial components, divide by $4\pi$, and use temporal tests times spatial cutoffs equal to one on radius $R'$ with gradient bounded by $C/R'$. The stress bound makes the cutoff error tend to zero as $R'\to\infty$. Changing from proper time to $T$ in (19) gives (2) distributionally. The right side extends analytically through $T=0$ by compact angular integration of the inner germs and $dT/dt=U^0>0$ on the line. Since $P$ is continuous, it equals its initial value plus the integral of this continuous derivative, including at zero. This proves the theorem.

### Two checks on the force

Let $V=0,\ f_0=Q(1+\eta\,\omega\cdot e)$ for a fixed unit spatial direction $e$ and $|\eta|<1$, $u=w=0$ in the collar, with the exterior correction of §1. One obtains $-P'(0)=Q\eta e/3$ for any initial acceleration.

For Coulomb and zero magnetic data from rest take $\eta=0$. Here $h=0$ and at the corner $\alpha^A=\beta^A=C^A=0$ on both sides. In the outer germ, $d^e=Q\omega/\sqrt{Q^2+s^4}$ and $v^e=0$ initially, giving zero radial derivatives there at $s=0$. Hence $d_t^e=0$ and $v_t^e=g=(a\cdot\omega)\omega-a$ at the corner by (7), whereas the wall has $v_t=0$. Nonzero acceleration therefore requires distinct germs. Setting $i=v+d$, the inner corner equations give $i_t-i_r=g$, while matching along $t=r$ gives $i_t+i_r=g$. Thus $i_t=g$ and $i_r=0$, in particular $\partial_t n(0,\omega)=g$. At rest $\mathrm{sp}(e_i')=0$ and $(U^0)'=0$. It follows by the angular average $\langle\omega_i\omega_j\rangle=\delta_{ij}/3$ that

$$
 \left.\frac{d}{dT}(-P'(T))\right|_{0+}=-\frac{2Q}{3}\,a(0)
$$

for these electrostatic initial data, even though the initial force is zero.

## 9. Relation to existing work and limits

The [force problem](https://arxiv.org/abs/1907.11239) motivates use of total momentum. The [second card source](https://arxiv.org/abs/2506.08799) studies another vacuum law. The [perturbative analysis of finite electrodynamics](https://arxiv.org/abs/2611.15993) also considers flux through a tube. The [related analytic construction for PC-8109](https://github.com/OpenRSI-Foundation/physics-commons/issues/5911) and its [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/b67a3f97d3a3c7999439758744f2cab69b7d9ae8/problems/PC-008109-result/proof.md) address joint analytic germs with all-order compatibility. The point here is to admit independent Cauchy profiles, including incompatible first derivatives, by the material system and characteristic matching. The [initially separated radiation construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/2766) and [linearized analysis](https://github.com/OpenRSI-Foundation/physics-commons/issues/12903) concern different questions.

The proposal addresses the open-class **existence** and momentum question as stated. It leaves open rougher asymptotic classes, a general Sobolev theory at the charge, weak uniqueness, and coupled particle dynamics. External analytic inputs are ordinary local analytic Cauchy theory, analytic implicit inversion and ODE theory, elementary spherical Poisson solvability, standard Sobolev calculus and ordinary symmetric hyperbolic local existence. No characteristic-boundary or singular-source existence theorem is assumed. The finite checks supplement the proof. They do not certify analytic convergence or constitute independent peer review.

