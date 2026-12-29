# A quantitative cold Vlasov–Born–Infeld limit for point charges

**PC-8115 / PC-008115 · Proposed Full Solution under the card's stated prerequisite, in the class of measure solutions**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and scope

One scaling and one family of data suffice for the construction asked for on the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008115/). The limiting phase measure here has a classical spatial flow with a single momentum at each occupied point. It solves the full six-dimensional Vlasov equation against arbitrary phase-space tests. This is the cold, or monokinetic, regime. There is no assumption of symmetry on the microscopic fields or configurations.

Use rationalized units with speed of light one. Take physical rest mass, charge and Born field strength

$$
 m_N=1,\qquad q_N=N^{-1/2},\qquad b_N=\sqrt N .
$$

All four physical fields are $\sqrt N$ times the normalized fields used below. Mechanical momenta and spacetime coordinates are unchanged. Let

$$
 e(p)=\sqrt{1+|p|^2},\qquad v(p)=p/e(p),\qquad
 f_N(t)=N^{-1}\sum_{i=1}^N\delta_{(x_i(t),p_i(t))}.
$$

**Theorem 1 (point charges to a cold kinetic solution).** There exist distinct initial positions in $1/8<|x|<1/4$, zero initial momenta and finite-energy field data with exact point sources, specified in §§6–7, with the following property. For every $0<T\le 1/16$ on which the microscopic solutions of §2 exist for all sufficiently large $N$,

$$
 \sup_{0\le t\le T} W_1(f_N(t), f(t))\le C N^{-1/4},\qquad
 f(t,dx\,dp)=n(t,x)\,dx\,\delta_{k(t,x)}(dp).
 \tag{1}
$$

Here $W_1$ uses the cost $|x-y|+|p-q|$. The limit solves

$$
 \partial_t f+\operatorname{div}_x(vf)
  +\operatorname{div}_p((E+v\times B)f)=0
 \tag{2}
$$

coupled to (4) below with its own charge and current. The shell expands. On a family of trajectories of probability $1/8$, throughout this interval $|D|>1$, $B=0$ and $|E|/|D|<1/\sqrt2$. In particular the nonlinear force has a macroscopic effect on occupied trajectories. All four normalized fields converge in $L^\infty_t L^1_{\rm loc,x}$ with rate $O(N^{-1/4})$. The integrated relative energy of §4 is of order $N^{-1/2}$, both above and below, for almost every time. The constants are independent of the microscopic solution. Section 8 gives a larger class, including magnetic, nonspherical examples.

**Precise logical dependency.** Take the card's well-posedness prerequisite for the chosen particle law in the finite-energy class on a common short interval for these data. The theorem needs only existence there. Under global well-posedness take $T=1/16$. Under common local well-posedness take the shorter positive interval. Existence for each $N$ with unspecified possibly shrinking lifetimes alone would give estimates up to those lifetimes and would leave a uniform-lifespan problem. No claim to solve moving point-charge well-posedness, continuability, or the warm kinetic limit is made. The construction uses the card's allowance of a stated sense of convergence and a solution of the kinetic equation. A requirement of a density in all six variables would be a stronger question.

## 2. The microscopic law and its scaling

For a normalized field state $Z=(D,B)$ put

$$
 P=D\times B,\quad Y=(D,B,P),\quad s=\sqrt{1+|Y|^2},\quad h=s-1,
 \quad E=h_D=(D+B\times P)/s,\quad H=h_B=(B+P\times D)/s .
$$

The field momentum flux with row index the momentum component is

$$
 \mathsf T=(D\cdot E+B\cdot H-h)I-E\otimes D-H\otimes B
 =I+\frac{P\otimes P-D\otimes D-B\otimes B-I}{s}.
 \tag{3}
$$

The second expression follows by the vector triple product and the Gram identity for $P\otimes P$. Also $E\times H=P$, since the numerator after expansion is $(1+|D|^2+|B|^2+|P|^2)P$.

Write $\langle g\rangle=\int g(p)f(dx\,dp)$ for a spatial measure at fixed time, $r=\langle1\rangle$, $j=\langle v\rangle$. For the microscopic system use $f_N,Z_N$ in all the following laws. Suppress subscripts when writing the laws generically. The field equations are

$$
 \partial_t D-\operatorname{curl}H=-j,\qquad
 \partial_t B+\operatorname{curl}E=0,\qquad
 \operatorname{div}D=r,\qquad\operatorname{div}B=0.
 \tag{4}
$$

Choose the following local total stress-energy law for the motion, with $\dot x_i=v(p_i)$,

$$
 \begin{aligned}
 \partial_t(\langle p\rangle+P)+
   \operatorname{div}(\langle p\otimes v\rangle+\mathsf T)&=0,\\
 \partial_t(\langle e\rangle+h)+
   \operatorname{div}(\langle p\rangle+P)&=0 .
 \end{aligned}
 \tag{5}
$$

Spatial fields in sums with measures carry Lebesgue measure. Equations (4)–(5) are distributional with the indicated initial values in their weak formulations. The divergence constraints hold for almost every time. Take continuous momenta and locally integrable field energy in spacetime up to the initial slice, with finite initial total energy. These conditions give local integrability of all field entries by (3) and $|E|\le 1+|B|$, $|H|\le 1+|D|$, $|Y|\le s$. The proof also tolerates a local total energy inequality with left side $\le 0$.

This is an implicit law of motion for true point charges. For differentiable momenta the particle side of the momentum equation is $N^{-1}\sum_i\dot p_i\,\delta_{x_i}$ by the chain rule. Thus testing near any separated worldline determines its force from the negative field momentum divergence including the time derivative of $P$. The energy equation requires the compatible work balance. In particular the system specifies what must happen at the singularities without prescribing a value of $E_N(x_i)$ or an external force. Local conservation in (5) is part of the chosen law. A bare assertion of conservation of three integrated momentum components would be insufficient. The continuity equation $\partial_t r+\operatorname{div}j=0$ follows from the trajectories.

For the scaling, the physical Hamiltonian density is

$$
 b_N^2\left(\sqrt{1+(|D^{\rm ph}|^2+|B^{\rm ph}|^2)/b_N^2
            +|D^{\rm ph}\times B^{\rm ph}|^2/b_N^4}-1\right)=N h.
$$

Differentiation gives the claimed field scaling. Dividing the sourced equations by $\sqrt N$ gives weight $q_N/\sqrt N=1/N$ at each point. Both physical field momentum and stress scale by $N$, so division of total balance by $N$ gives exactly (5). The effective unit of force is $q_N\sqrt N=1$. No change in the space or time scale and no cutoff of a source are used.

## 3. The comparison flow and a field inequality

A bar denotes the reference field, $\bar Z=(\bar D,\bar B)$, with corresponding $\bar Y,\bar P,\bar s,\bar E,\bar H$. We compare with a bounded classical flow $(n,k,\bar Z)$ with bounded first derivatives, compactly supported probability density $n$ uniformly in time and

$$
 u=v(k),\qquad
 \partial_t n+\operatorname{div}(nu)=0,\qquad
 (\partial_t+u\cdot\nabla)k=\bar E+u\times\bar B
 \tag{6}
$$

on all space, including the equation for $k$ in vacuum. The fields obey (4) with $(n,nu)$. For every smooth compactly supported test $\varphi(t,x,p)$ the derivative of $\int n\varphi(t,x,k)\,dx$ is the integral against $n$ of $\varphi_t+u\cdot\nabla_x\varphi+(\bar E+u\times\bar B)\cdot\nabla_p\varphi$ on the graph. This proves (2), including the initial trace. Smooth field momentum has divergence in spacetime $-n\bar E-nu\times\bar B$ and energy has divergence $-nu\cdot\bar E$ by the identities in §4. Hence (5) holds for this flow as well.

Set

$$
 w=u-\bar P/\bar s,\qquad
 \kappa^2=|w|^2+|w\times\bar D|^2+|w\times\bar B|^2+(w\cdot\bar P)^2.
$$

Use the strict condition $\sup_{t,x}\kappa<1$ only on the reference. Define

$$
 a=e(k)-u\cdot k,\qquad A=\bar E+u\times\bar B,\qquad C=\bar H-u\times\bar D.
$$

For increments $\delta$ from the reference, let

$$
 \begin{aligned}
 K(p)&=e(p)-a-u\cdot p,\\
 G(Z)&=\delta h-u\cdot\delta P-A\cdot\delta D-C\cdot\delta B,\\
 R(Z)&=s-(1+\bar Y\cdot Y)/\bar s .
 \end{aligned}
$$

In $G$, $u$ is held fixed when taking the tangent of $h-u\cdot P$. The distinction between the momentum increment and its linearization is essential.

**Lemma 2 (global comparison).** At every field value, with no bound on the microscopic field,

$$
 (1-\kappa)R\le G\le(1+\kappa)R,\qquad
 G\ge c\,\psi(|Y-\bar Y|),\qquad K\ge c\,\psi(|p-k|),
 \quad \psi(d)=\min(d^2,d).
 \tag{7}
$$

*Proof.* Expansion gives $G=R-w\cdot(\delta D\times\delta B)$. Use the orthogonal sum $\mathbb R^5=\mathbb R^2\oplus\mathbb R^3$ and the simple bivector

$$
 X=(e_1+D)\wedge(e_2+B)
$$

where $e_1,e_2$ belong to the first summand. Its norm is $s$ and $\bar X\cdot X=1+\bar Y\cdot Y$ by the orthogonal coordinate expansion. Let $L(t_1,t_2,z)=z-t_1\bar D-t_2\bar B$. The alternating form $\omega(b,c)=w\cdot(Lb\times Lc)$ annihilates the reference plane in either argument. Its squared Euclidean two-form norm, the sum of the squared coefficients over unordered basis pairs, is exactly $\kappa^2$ by separating spatial, mixed and first-plane pairs. Also $\omega(X)=w\cdot(\delta D\times\delta B)$.

Write $X/s=b\wedge c$ with an orthonormal pair. Split into components parallel and perpendicular to the reference plane. Then

$$
 \frac{\bar X\cdot X}{\bar s s}+|b_\perp\wedge c_\perp|
 \le |b_\parallel||c_\parallel|+|b_\perp||c_\perp|\le1 .
$$

Thus $|\omega(X)|\le\kappa R$, proving the first claim. For any $y,z$ and $s_y=(1+|y|^2)^{1/2}$,

$$
 s_y-\frac{1+y\cdot z}{s_z}
 =\frac{|y-z|^2+|y|^2|z|^2-(y\cdot z)^2}
 {s_z(s_y s_z+1+y\cdot z)}
 \ge \frac{|y-z|^2}{2s_y s_z^2}.
 \tag{8}
$$

The denominator is positive since $(1,y),(1,z)$ cannot be antiparallel. Use $s_y\le s_z+|y-z|$ and bounded $z$, first for $Y,\bar Y$ then for $p,k$. This proves (7). In particular the Hessian of $h-u\cdot P$ in $Z$ at the comparison state is uniformly positive. $\square$

## 4. Why the singular sources cancel

Collect the equations in the form $\partial_t U+\sum_{\ell=1}^3\partial_\ell F^\ell=S$ with energy pair $(\eta,Q)$. Here $b_\ell$ denotes a spatial coordinate vector and the entries are

$$
 \begin{array}{ll}
 U=(r,\ \langle p\rangle+P,\ D,\ B),&
 S=(0,\ 0,\ -j,\ 0),\\
 F^\ell=(j_\ell,\ \langle p v_\ell\rangle+\mathsf T b_\ell,
           -b_\ell\times H,\ b_\ell\times E),&
 \eta=\langle e\rangle+h,\quad Q=\langle p\rangle+P.
 \end{array}
 \tag{9}
$$

First use these expressions on **arbitrary smooth** primitive variables $z=(r,k,D,B)$ by replacing each particle moment $\langle g\rangle$ by $r g(k)$. This algebraic extension includes $r=0$. Define $\lambda=(a,u,A,C)$ at $z$ as in §3 with the field at $z$, and put $\alpha=u\cdot E,\ \beta=u\cdot H$.

There is a constraint identity, valid before imposing any equations,

$$
 \lambda\cdot(\partial_t U+\partial_\ell F^\ell-S)
 =\partial_t\eta+\operatorname{div}Q
   +\alpha(r-\operatorname{div}D)-\beta\operatorname{div}B.
 \tag{10}
$$

Repeated spatial indices are summed. Indeed, $de=u\cdot dk$ and $a+u\cdot k=e(k)$ give the matter terms by the product rule, with energy flux $re(k)u=rk$. The time contribution of the fields is $u\cdot dP+A\cdot dD+C\cdot dB=dh$. For the spatial part, differentiating the first expression in (3) and using $dh=E\cdot dD+H\cdot dB$ gives

$$
 \operatorname{div}\mathsf T
 =D\times\operatorname{curl}E+B\times\operatorname{curl}H
   -E\operatorname{div}D-H\operatorname{div}B .
$$

The two curl terms cancel the terms containing $u$ in
$-A\cdot\operatorname{curl}H+C\cdot\operatorname{curl}E$.
The rest is $\operatorname{div}(E\times H)=\operatorname{div}P$. Finally $-\lambda\cdot S=r\alpha$. These same identities yield the smooth field balances used in §3 by insertion of (4).

Henceforth $\lambda,\alpha,\beta$ and their derivatives are evaluated on the reference $\bar z=(n,k,\bar D,\bar B)$. A prime denotes primitive differentiation there. Comparing coefficients of independent derivatives in (10) gives, for every variation $\xi$,

$$
 \eta'\xi=\lambda\cdot U'\xi,\qquad
 (Q^\ell)'\xi-\lambda\cdot(F^\ell)'\xi=\alpha\,\xi_{D_\ell}+\beta\,\xi_{B_\ell}.
 \tag{11}
$$

Define a linear expression at fixed $(t,x)$

$$
 \mathcal L(V,W,J)=\partial_t\lambda\cdot V+
      \partial_\ell\lambda\cdot W^\ell+\lambda\cdot J .
$$

Linearizing (10) about the reference gives

$$
 \mathcal L(U'\xi,F'\xi,S'\xi)
  =-\alpha\xi_r-\nabla\alpha\cdot\xi_D-\nabla\beta\cdot\xi_B .
 \tag{12}
$$

For detail, the derivative of the multiplier times the balance residual is zero, and derivatives of $\alpha,\beta$ with respect to the variation multiply zero constraint residuals. Apply the product rule to the remaining left side to get
$\partial_t(\lambda\cdot U'\xi)+\partial_\ell(\lambda\cdot(F^\ell)'\xi)-\mathcal L(U'\xi,F'\xi,S'\xi)$.
Substitute (11) and cancel derivatives of $\xi$. This proves (12) pointwise without differentiating a weak field. The comparison flows constructed below have at least two continuous derivatives where this calculation is used.

### Applying the algebra to measures

Let $\delta U=U_N-\bar U$ and similarly for the other entries. Split each difference as its linear part, denoted by subscript $1$, plus a remainder, denoted by subscript $2$. For a field expression $b$ the first part is $b'(\bar Z)\delta Z$. For a matter moment the exact splitting is

$$
 \delta\langle g\rangle =
 \underbrace{g(k)(r_N-n)+g'(k)\langle p-k\rangle_N}_{1}
 +\underbrace{\langle g(p)-g(k)-g'(k)(p-k)\rangle_N}_{2}.
 \tag{13}
$$

Identities (11)–(12) apply to the parts labeled $1$. To see this even in vacuum, the column for varying $k$ in every expression in (9) has a factor $n$. In (11) one may cancel it algebraically. For (12), the divided column has coefficient, acting on a vector $d$,

$$
 d\cdot(\partial_t+u\cdot\nabla)u
 +(\partial_\ell a+k\cdot\partial_\ell u)(v'(k)d)_\ell
 -A\cdot v'(k)d=0 .
$$

Here $\partial_\ell a=-k\cdot\partial_\ell u$, $v'$ is symmetric, and (6) holds in vacuum too. Thus the divided identity is valid everywhere. This permits substitution of the vector measure $\langle p-k\rangle_N$ without dividing by a density. The columns for $r,D,B$ need no division.

Use the nonnegative relative energy measure and the corrected flux

$$
 \begin{aligned}
 \mathcal R&=\delta\eta-\lambda\cdot\delta U
             =\langle K\rangle_N+G(Z_N)\,dx,\\
 \mathcal J^\ell&=\delta Q^\ell-\lambda\cdot\delta F^\ell
                    -\alpha\,\delta D_\ell-\beta\,\delta B_\ell.
 \end{aligned}
 \tag{14}
$$

All multipliers of weak quantities are continuously differentiable reference functions. Compactly supported $C^1$ tests are allowed by smooth approximation in $C^1$ since the entries paired with tests and their first derivatives are locally finite measures. Subtract the balances and use the product rule in distributions. Before the two flux corrections the right side is $-\mathcal L(\delta U,\delta F,\delta S)$. Its first part from (12) is

$$
 \alpha(r_N-n)+\nabla\alpha\cdot\delta D+\nabla\beta\cdot\delta B
 =\operatorname{div}(\alpha\delta D+\beta\delta B)
$$

by the two Gauss constraints. Consequently

$$
 \partial_t\mathcal R+\operatorname{div}\mathcal J
 =-\mathcal L(U_2,F_2,S_2),\qquad
 \mathcal J^\ell=Q_2^\ell-\lambda\cdot F_2^\ell .
 \tag{15}
$$

This includes the initial term (14) by the weak formulations. For an energy inequality use $\le$ in the balance. In particular no product of a microscopic field with a point mass has occurred.

## 5. Stability and phase-space convergence

Every remainder in (15) is controlled in total variation by $C\mathcal R$ locally as measures, with one uniform constant. For the particle functions $1,p,e,v,p\otimes v$ this follows from Taylor's formula on $|p-k|\le1$ and at most linear growth outside, using (7). For $P,h,E,H,\mathsf T,D,B$ use Taylor's formula on $|Y-\bar Y|\le1$ as functions of $Z$ on a bounded set. Outside, (3) and the bounds in §2 give at most linear growth in $1+|Y|$, also for the subtracted affine terms. Thus

$$
 |\mathcal J|\le L\mathcal R,\qquad
 \partial_t\mathcal R+\operatorname{div}\mathcal J\le C\mathcal R .
 \tag{16}
$$

In particular this uses neither a bound on point separations nor a quadratic Maxwell energy near a charge.

Write $\mathcal E(t)=\int_{\mathbb R^3}d\mathcal R(t)$. For completeness, test (16) with $e^{-Ct}\chi(\sqrt{1+|x|^2}+Lt-m)$ where $\chi$ is smooth, nonincreasing, equal to one below zero and zero above one. The time derivative of the cutoff excluding $e^{-Ct}$ is at most minus $L$ times the magnitude of its spatial gradient. A time cutoff approaching the indicator up to a Lebesgue time gives the weighted integral there bounded by its initial value. Take integer $m\to\infty$ by monotone convergence on the common full-measure set to obtain

$$
 \mathcal E(t)\le e^{Ct}\mathcal E(0) .
 \tag{17}
$$

This proof needs no condition on incoming flux at spatial infinity.

For any fixed ball $V$, splitting at deviation one and using Cauchy–Schwarz in (7) yields

$$
 \int_V|\delta Y|\,dx+\int |p-k(t,x)|\,df_N
 \le C_V(\sqrt{\mathcal E(t)}+\mathcal E(t)).
 \tag{18}
$$

The same field bound holds for $E,H$ by smoothness on bounded sets and the growth estimates outside. All spatial supports of matter lie in a fixed ball by $|v|\le1$ and compact initial support. To test the difference of spatial probabilities against any 1-Lipschitz function, subtract its value at zero and multiply by a fixed compact cutoff equal to one on that ball. Its Lipschitz constant is uniformly bounded. By $\operatorname{div}\delta D=r_N-n$ its pairing is bounded by $C\int_V|\delta D|$ for a larger fixed ball. Smooth approximation justifies this for Lipschitz tests by uniform convergence and a uniform gradient bound. By the dual formula for $W_1$ this estimates the spatial distance. Move the empirical measure first to the graph of $k$ above its own positions using (18), then couple the positions and lift that coupling to the graph, at cost at most $1+\operatorname{Lip}_x k$ times the spatial cost. Thus

$$
 \sup_{0\le t\le T} W_1(f_N(t),f(t))
 \le C_T\big(\sqrt{\mathcal E(0)}+\mathcal E(0)\big).
 \tag{19}
$$

The bound extends from almost every time to every time by continuity of the finitely many trajectories with their momenta and the continuity of the reference flow in $W_1$. Field bounds remain essential suprema.

## 6. Point-source preparation and its sharp energy cost

The argument works for any initial reference in §3 with bounded compactly supported probability $n_0$. Let

$$
 W(x)=x/(4\pi |x|^3),\qquad
 D_{N,0}=\bar D_0+W*(r_{N,0}-n_0),\qquad B_{N,0}=\bar B_0,
 \quad p_i(0)=k_0(x_i).
 \tag{20}
$$

The flux across every centered sphere is one, so $\operatorname{div}W=\delta_0$ by excision. The data satisfy both Gauss constraints exactly. Only the initial displacement is constructed by adding a linear right inverse of divergence. Subsequent evolution and both constitutive fields use the nonlinear law. In particular the construction does not superpose solutions of (4).

For fixed $B=\bar B_0$, $s=\sqrt{1+|B|^2+D^t M D}$ with $M=(1+|B|^2)I-B\otimes B$. The $D$ Hessian is $M/s-(MD)\otimes(MD)/s^3$ and the gradient is bounded by $\sqrt{\|M\|}$. The tilt is affine in $D$ at fixed $B$. Hence for a split $\delta D=d_1+d_2$,

$$
 G\le C(|d_1|+|d_2|^2).
 \tag{21}
$$

Indeed first use Taylor's formula on the increment $d_2$, then the uniform Lipschitz bound on $d_1$.

Split the kernel only for estimates at $\epsilon=N^{-1/2}$ into the part on $|x|<\epsilon$ and its complement $W_{\rm far}$. Their $L^1$ and squared $L^2$ norms, respectively, are $\epsilon$ and $1/(4\pi\epsilon)$ by radial integration. Thus the near part $d_1$ of the convolution error has norm at most $2\epsilon$ in $L^1$. To choose distinct positions, define the centered $L^2$ vectors

$$
 Z_x^*=W_{\rm far}(\,\cdot-x)-W_{\rm far}*n_0 .
$$

Their $n_0$-average is zero and their mean squared norm is at most $1/(4\pi\epsilon)$ by expansion. Starting with $S_0^*=0$, choose $x_i$ in $\{n_0>0\}$ different from previous points so

$$
 \|S_{i-1}^*+Z_{x_i}^*\|_2^2
 <\|S_{i-1}^*\|_2^2+2/(4\pi\epsilon),\qquad S_i^*=S_{i-1}^*+Z_{x_i}^* .
$$

Such choices have positive probability by averaging and absence of atoms. For continuous $n_0$ one can use the first eligible rational triple in any fixed enumeration, by continuity of translations in $L^2$. The far part $d_2=S_N^*/N$ has squared norm at most $2/(4\pi N\epsilon)$. Together with (21) this gives

$$
 \mathcal E(0)\le C N^{-1/2}.
 \tag{22}
$$

All initial fields have finite energy if the bounded reference fields are in $L^2$, as in the examples. For instance the near increment costs at most $C\|d_1\|_1$ in $h$ by the gradient bound, and the remaining fields cost at most the integral of $C(|\bar D_0+d_2|^2+|\bar B_0|^2)$. The deterministic choice alone suffices.

**Independent sampling variant.** For independent positions of law $n_0\,dx$, distinct almost surely, the centered far increments have zero expected pairwise inner products. Hence $\mathbb E\|d_2\|_2^2\le 1/(4\pi N\epsilon)$, while the near bound still holds pathwise. This proves (22) in expectation. If the microscopic evolution is measurable and exists on the same interval almost surely for each sufficiently large $N$, (19) and Jensen's inequality give

$$
 \mathbb E\left[\sup_{t\le T}W_1(f_N(t),f(t))\right]\le C_T N^{-1/4}.
$$

In particular the uniform-in-time distance converges to zero in probability. This variant needs no independence at positive times.

**Optional compatibility near each resting charge.** In the shell example the smooth background of $D_{N,0}$ near each point may even be removed locally. For a fixed $N$ choose disjoint balls and write $D_{N,0}=W(y)/N+F(y)$ there, $y=x-x_i$, with smooth divergence-free $F$. The vector potential $V(y)=(\int_0^1 t F(ty)\,dt)\times y$ has curl $F$ by integrating $\partial_t(t^2 F(ty))$. Subtract $\operatorname{curl}(\chi_i V)$, where $\chi_i$ equals one on the half ball and zero near the boundary, with gradient bounded by a constant over the radius. This preserves divergence and leaves an exact static single-charge germ with $B=0$. The correction has $L^1$ norm at most a constant times the ball volume times $\sup |F|$. Shrink for each finite configuration so the total is at most $N^{-1}$. The Lipschitz bound used in (21) preserves (22). This option retains the full singularity. It implies no assertion about later existence.

**A lower bound for any placement.** At a time when Gauss holds let $X$ be the set of positions. Test $\operatorname{div}\delta D=r_N-n$ with $\phi(x)=(\epsilon-\operatorname{dist}(x,X))_+$ at $\epsilon=c_* N^{-1/2}$. Its support has volume at most $V_N=(4\pi/3)N\epsilon^3$ and its Lipschitz constant is at most one. Take $c_*>0$ small so $\|n\|_\infty V_N\le1/2$ uniformly. Then (7) and the same approximation as for (18) give

$$
 \epsilon/2\le \int\phi\,d(r_N-n)
 \le \int_{\{\operatorname{dist}(x,X)\le\epsilon\}}|\delta D|\,dx
 \le C\left(\sqrt{V_N\int G\,dx}+\int G\,dx\right).
$$

Since $V_N=O(\epsilon)$, this forces $\int G\,dx\ge c N^{-1/2}$. This holds also initially and for arbitrary magnetic data. It proves sharpness of the integrated field comparison scale. No corresponding optimality assertion for (1) follows.

## 7. An explicit positive-time, strongly nonlinear example

Let $a_-=1/8$, $a_+=1/4$. Define the enclosed probability $M(a)$ to be zero up to $a_-$, one beyond $a_+$, and in between

$$
 M(a)=140\int_0^{8a-1} z^3(1-z)^3\,dz .
$$

The integral to one is $1/140$, $M$ is $C^3$, and $0\le M'\le 1120/64<18$. Take $n_0(x)=M'(|x|)/(4\pi |x|^2)$ away from zero, extended by zero there. Set $k_0=0,\ \bar B_0=0,\ \bar D_0=M(|x|)\hat x/(4\pi |x|^2)$ where $\hat x=x/|x|$. The latter equals $W*n_0$ by radial symmetry, the divergence identity and regularity at zero. Hence (20) is just $N^{-1}\sum_i W(x-x_i)$ for this case.

For each initial radius $a\ge a_-$ solve

$$
 R_t=\frac{b}{\sqrt{1+b^2}},\qquad
 b_t=F(R,M(a))=\frac{M(a)}{\sqrt{(4\pi R^2)^2+M(a)^2}},
 \qquad (R,b)|_{t=0}=(a,0).
 \tag{23}
$$

Here $R(t,a)$ denotes radius and $b(t,a)$ radial mechanical momentum, separate from the functional in (7) and the physical constant $b_N$. For $a<a_-$ use $(a,0)$. The smooth ODE for $R\ge a_-$ has $0\le b\le t$, $a\le R\le a+t^2/2$, hence exists throughout the required interval. Also $|F_R|\le 2/R\le16$, $0\le F_M\le1/(4\pi R^2)\le16/3$. Differentiating in $a$ and integrating twice, using $|d(b/\sqrt{1+b^2})/db|\le1$, gives

$$
 |R_a(t,a)-1|\le (16\sup_{\tau\le t}|R_a(\tau,a)|+96)t^2/2 .
$$

While that supremum is at most two, the right side is at most $1/4$ for $t\le1/16$. Continuity closes the bound at every $a$, so $R_a\ge3/4$. The map is onto $[0,\infty)$ since it fixes zero and tends to infinity. Smooth dependence through order three follows by differentiating (23) with bounded coefficients on $R\ge a_-$, and the joins match since the derivatives of $M$ through order three vanish at the endpoints. Near the origin the flow is stationary.

Writing $\rho=|x|=R(t,a)$, define

$$
 k=b(t,a)\hat x,\quad
 n=\frac{M'(a)}{4\pi R^2 R_a},\quad
 \bar D=\frac{M(a)}{4\pi R^2}\hat x,\qquad \bar B=0
 \tag{24}
$$

with zero extensions in the inner hole. The inverse map and these formulas have the bounded regularity required above. The field decays as $\rho^{-2}$ at infinity. Transport of $M'(a)\,da$ with uniform normalized angles proves continuity and conservation of probability. Gauss follows by radial differentiation. At fixed $\rho$ one has $a_t=-R_t/R_a$, hence $\partial_t\bar D=-nu$. The electric field is radial with magnitude $F(R,M)$, so its curl vanishes, $\bar H=0$, and the radial momentum equation is exactly (6), even outside the material. In particular this is a time-dependent solution of both Maxwell evolution equations. As $u$ is parallel to $\bar D$, $\kappa=|u|\le1/16$.

Along the outer eighth of the mass, $M\ge7/8$ and $a\le1/4$ almost surely. There $R\le129/512$ and

$$
 4\pi R^2\le 4(22/7)(129/512)^2<7/8 .
$$

Thus $|\bar D|>1$ and the claimed force ratio holds, while $b_t>1/\sqrt2$. This also demonstrates a changing current and a positive momentum gain independent of $N$. Applying (17)–(22) to (24), then the lower bound in §6, proves Theorem 1. No continuum PDE existence theorem is needed for this example.

## 8. Extension to nonspherical data and magnetic evolution

**Corollary 3.** Take compactly supported smooth probability $n_0$, fields $\bar Z_0$ and momentum $k_0$ in $H^5(\mathbb R^3)$ satisfying the two reference Gauss constraints and $\sup_x\kappa_0<1$. There exists a reference time $T_*>0$ depending on these data alone. With (20) and the deterministic placements of §6, all the convergence and energy estimates hold on any common microscopic interval $[0,T]$ with $T\le T_*$. This includes data with zero initial momenta and with nonzero magnetic evolution.

*Proof.* Suppress bars for reference fields. Eliminate $n$ by $\operatorname{div}D$ and solve the nine-component system

$$
 \begin{aligned}
 k_t+u\cdot\nabla k&=E+u\times B,\\
 D_t-\operatorname{curl}H+u\operatorname{div}D&=0,\\
 B_t+\operatorname{curl}E+u\operatorname{div}B&=0 .
 \end{aligned}
 \tag{25}
$$

The last term in (25) is an extension off the constraint surface. For a frozen spatial vector $\xi$ set $C_\xi y=\xi\times y$ and

$$
 J_\xi=\begin{pmatrix}0&-C_\xi\\ C_\xi&0\end{pmatrix},\qquad
 L=\nabla_Z^2(h-u\cdot P)
$$

with $u$ fixed in the Hessian. By (7), $L$ is positive definite on the open set $\kappa<1$ and uniformly so on compact subsets. The field principal matrix of (25) is

$$
 (u\cdot\xi)I_6+J_\xi L .
 \tag{26}
$$

Indeed the gradient used in $L$ is $(E+u\times B,H-u\times D)$, and $\xi\times(u\times d)=u(\xi\cdot d)-d(\xi\cdot u)$. There are no derivatives of $k$ in the last two equations. The first principal block is $(u\cdot\xi)I_3$. Since $J_\xi$ is symmetric, $\operatorname{diag}(I_3,L)$ symmetrizes the system.

Here we use the classical local existence theorem for smooth symmetrizable first-order systems, [Theorem 3.2, §3.3, p. 23](https://www.math.u-bordeaux.fr/~gmetivie/NLO2008v2.pdf#page=23). More explicitly, the initial range has compact closure inside the open set by boundedness, continuity, decay and the strict margin. Multiply the symmetrized matrices and source by a smooth state cutoff equal to one near this compact set and supported inside the open set. Add $(1-\text{cutoff})I$ to the time matrix, taking the cutoff between zero and one. This gives globally smooth symmetric coefficients, uniformly positive time matrix, and source zero at the zero state. Use $5>3/2+1$. The resulting solution is continuous in $H^5$, hence stays in the unmodified region for short time by Sobolev embedding. The equations give time regularity in $H^4$ and a second time derivative in $H^3$. In particular the classical regularity used in §4 holds.

Taking divergence shows that $\operatorname{div}B$ and $\operatorname{div}D$ each solve the continuity equation with velocity $u$. The first remains zero and the second is the nonnegative transported compact probability. Thus (25) gives (4) and (6), including in vacuum. Shortening the time if necessary keeps a strict uniform margin in (7), proving the corollary.

For an explicit way to make the magnetic equation active, take smooth radial $n_0$ positive on the open shell of §7 and zero outside, normalized to one. Start with $D^c=W*n_0$, $B_0=k_0=0$. The radial formula gives smooth fields with square-integrable derivatives of all orders. Choose an interior point $x_*$ with $|D^c(x_*)|>1$, which exists by the value at the outer edge. In local Cartesian coordinates $y=x-x_*$ add to $D^c$ the curl of $(0,0,\chi(y)(y_1^2+y_2^2)/2)$ with a smooth cutoff equal to one near zero and supported inside the shell. This leaves Gauss unchanged, is zero at the point, and has local expression $(y_2,-y_1,0)$. Here $\kappa_0=0$. For $B_0=0$ write $M_*=\partial_D(D/\sqrt{1+|D|^2})$ at that point. The original electric curl vanishes. Its new third component at $x_*$ is $-(M_{*,11}+M_{*,22})\ne0$ by positive definiteness. Hence $B_t(0,x_*)\ne0$ inside the matter. The strict gap in the force magnitude relative to $|D|$ at rest persists on a spacetime neighborhood by continuity. This example uses the full field evolution without imposing a radial ansatz. $\square$

## 9. A fixed-$N$ existence check for the resting data

The theorem allows either version of the initial data in §6. For the option with a pure static field in each small ball there is a direct check that the implicit microscopic law is consistent for a positive time at each fixed $N$. This auxiliary result uses the same local existence theorem as §8. The time produced here depends on $N$.

Take disjoint balls of radii $r_i>0$ on which $D_{N,0}=W(x-x_i)/N$, $B_{N,0}=0$. For an auxiliary smooth evolution only, multiply the radial displacement near each center by a smooth radial cutoff that is zero inside radius $r_i/8$ and one outside radius $r_i/4$. The filled fields are smooth with all derivatives square integrable, by the Coulomb tail and the finite number of cutoffs. Evolve them by the two source-free **evolution** equations in (4), allowing nonzero divergence inside the balls. Divergences stay fixed. This evolution is symmetrizable near the initial range by $L=h''(Z)$, using (26) at frozen $u=0$ for the field block only. Initially $B=0$ and $\kappa=0$, with a bounded range for fixed $N$. The cutoff argument of §8 thus gives a classical solution on a positive interval.

On a shorter interval the filled solution is stationary inside every ball of half radius. Indeed its time derivative $V$ vanishes initially on the whole balls by radiality of $E$ and vanishing $H$. It solves the differentiated system

$$
 V_t+\sum_j J_{b_j}\partial_j(LV)=0 .
$$

After shortening time the coefficients and their first derivatives are bounded and $L$ is uniformly positive. Multiplication by $2V^t L$ gives the energy density $V^t L V$, flux components $V^t L J_{b_j}L V$ and right side $V^t L_t V$ by symmetry of $J_{b_j}$. The flux magnitude and right side are bounded by a constant times the density. Integration on shrinking balls of radius $r_i-c t$ with $c$ larger than the flux bound relative to density yields a nonpositive boundary contribution. Grönwall gives zero energy there, as required for $ct<\min_i r_i/2$.

Inside the half balls now use the exact stationary point displacements and zero magnetic field. They match the auxiliary evolution throughout the collars $r_i/4<|x-x_i|<r_i/2$. Put the particles at rest. Outside the replaced regions the divergences vanish, so all source-free balances hold. Inside, Gauss gives the correct atoms and the radial electric field is curl free distributionally, being a bounded radial gradient. Energy is locally integrable since $s=O(|x-x_i|^{-2})$, and $P=0$. The only potential momentum defect is from the inner boundary upon excision. The traction on a centered sphere is $(1-s)\hat y$ with $y=x-x_i$. Its integral against a constant vector vanishes by symmetry, and subtracting the test value at the center leaves an $O(|y|)$ boundary integral. Thus there is no momentum defect either. This proves existence on some $[0,\tau_N]$ with the original point sources and original prepared data. Nothing in this construction supplies a uniform lower bound for $\tau_N$. In particular it does not construct the subsequent interacting evolution on the common time interval required in §1.

## 10. Interpretation and dependencies

- The [posing article, end of p. 22](https://arxiv.org/pdf/1910.11951#page=22) discusses the nonlinear vacuum obstacle. The [2026 perspective, equations (13)–(26) and closing discussion](https://doi.org/10.1007/s10714-026-03590-7) describes the point-source and momentum-balance setting. The [earlier single-charge boundary analysis, §§4–5 and 7](https://arxiv.org/pdf/hep-th/9712161) motivates the distinction between a motion law and a proof of its well-posedness. No microscopic existence theorem from these sources is used.
- [Continuum Hamiltonian kinetics, §§4.2–4.4](https://arxiv.org/abs/2301.08812) provides background for the target system. [Augmented Born–Infeld equations](https://doi.org/10.1007/s00205-003-0291-4) and [the discussion of field convexity in §5.3](https://journalofconvexanalysis.com/articles/jca17059/jca17059.pdf) give context for the variable $P$. [Relativistic pressureless Euler–Maxwell from a wave system](https://arxiv.org/abs/2502.06622) and [a relativistic Euler–Poisson mean-field limit](https://arxiv.org/abs/2609.14880) are related uses of modulated energy in other models. The argument here needs the particular velocity-dependent support inequality (7), the charged constraint correction (15) and the finite-energy atomic preparation (20)–(22) together. All are proved above.
- Standard analytic inputs for the explicit example are ordinary differential equation existence and differentiable dependence, elementary measure integration and approximation, and the Kantorovich–Rubinstein duality for probabilities of finite first moment. Sections 8–9 additionally invoke local existence for a continuum hyperbolic system. The microscopic well-posedness premise is used exactly as stated in §1.
- A single limiting velocity permits the same smooth multiplier to act on total particle and field momentum. If two distinct momenta occur over the same point, strict convexity of $e$ prevents $K$ from vanishing on both. Neither a distribution with nonzero velocity dispersion nor continuation through shell crossing follows from this proof.
