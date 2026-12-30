# Two clocks for a pair of Born–Infeld charges

**PC-4741 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and formulation

Consider the classical synchronized equations of [The Born Legacy, §§3.3, 4.3–4.4](https://arxiv.org/pdf/math-ph/0306076), in particular (17)–(20), (41)–(48), (57)–(69). The question about these equations occurs in the [concluding discussion of the 2019 paper](https://arxiv.org/pdf/1907.11239). We give a negative result for the foliation question, local in configuration space. We also give an obstruction on open sets of complete data. The general fixed-foliation Cauchy question remains open.

**Theorem 1.** There are complete initial data on a separated open two-particle chart, with fields on all of physical space, for which two smooth spacelike foliations starting at the same plane admit solutions with different physical worldlines and different Faraday tensors arbitrarily close to that plane. Both solutions use the same Lorenz gauge data. One keeps both charges at their initial positions. In the other, the first moves by $y(t)h$ in laboratory time, with $h$ a fixed unit vector. The same data work for **every** real analytic germ $y=O(t^2)$ satisfying $y''(0)>-1$, with a foliation depending on the germ. Thus one can take $y=\kappa t^m$, $\kappa>0$, making the foliations agree to any prescribed finite jet order by increasing $m$.

The fields have finite energy, are locally integrable distributional solutions with the exact point currents, and have bounded $E,B$ and locally Lipschitz potentials. For $m\ge 2$ the inductions and intensities are at least $C^{m-2}$ across the outgoing front away from the charge, smooth on the two sides. Thus the electromagnetic field equations can be taken classical off the particles with any specified finite number of field derivatives. Phase and diagonal potentials are smooth from the future. For $m=2$ there can be a derivative jump at the front. Section 8 proves uniqueness of the two solution germs **in a specified class analytic in time and moving radius**, allowing nonaxial competitors, without prescribing the paths in that sector. For $m=2$ even agreement of both physical outputs for any two sufficiently regular solutions is excluded by Theorem 2 below. Section 9 gives two independent fixed-slicing nonexistence tests, one also applicable to a single particle.

**Conventions.** Use $c=1$, unit rest mass and Born field scale one, charges $z_j=\pm 1$, coupling $g_j=\alpha z_j$, $\alpha>0$. A general positive Born parameter $\beta$ in the cited dimensionless equations is reduced to this field normalization by using $(t,x)/\beta$, fields multiplied by $\beta^2$, potentials multiplied by $\beta$ and phase divided by $\beta$, with effective coupling $\alpha/\beta$. Write the one-form as $A\cdot dx-\phi\,dt$. For a physical history the equations are
$$
\begin{aligned}
 \partial_tD&=\nabla\times H-4\pi\sum_j z_j\dot x_j\delta_{x_j},
 &\operatorname{div}D&=4\pi\sum_j z_j\delta_{x_j},\\
 \partial_tB&=-\nabla\times E,& \operatorname{div}B&=0,\\
 (E,H)&=\nabla_{(D,B)}\mathcal H,
 &\mathcal H&=\sqrt{1+|D|^2+|B|^2+|D\times B|^2}-1,\\
 A_t&=-E-\nabla\phi,\qquad B=\nabla\times A,
 &\phi_t&=-\operatorname{div}A .
\end{aligned} \tag{1}
$$
We impose no separate law of mechanical momentum balance.

**Which nonstandard slicing equations?** The cited work gives the detailed evolution in standard slicing. We specify the geometric extension used here. Take graphs $t=T(s,x)$ with $T_s>0$, $|\nabla_xT|<1$, $T(0,x)=0$. In disjoint open regions containing the particle charts take $T(s,x)=c_j(s)$, and write $\ell_j=c'_j>0$. Only horizontal patches are needed at all possible charge positions. Put $\phi_j(s,Q), A_j(s,Q)$ equal to the auxiliary potential values at particle $j$ in laboratory components. Then
$$
\begin{aligned}
 p_j&=\nabla_j S-g_j A_j,\quad
 \gamma_j=\sqrt{1+|p_j|^2},\quad v_j=p_j/\gamma_j,\\
 S_s&=-\sum_j\ell_j(\gamma_j+g_j\phi_j),\qquad
 Q'_j=\ell_j v_j . 
\end{aligned} \tag{2}
$$
Indeed, on a horizontal patch the spatial covectors in equation (17) of the cited formulation are unchanged. Pulling its future mass-shell temporal components (59) back to the common parameter sums them with factors $dt_j/ds$. This only prescribes a synchronized phase and its first covector components on that submanifold. A first jet with the indicated tangential derivative extends locally, for instance by adding linear terms in the independent differences $t_j-c_j(s)$ in transverse coordinates. No multi-time PDE off the synchronized submanifold is imposed.

For clarity, the sharp equations everywhere on the leaf are expressed in characteristic coordinates. Label a configuration trajectory by $a=Q(0)$, assume $a\mapsto Q(s,a)$ is locally diffeomorphic, and pull (1) at fixed $a$ to $(s,x)$ by the graph map. Use the corresponding point paths $x_j(c_j(s),a)=Q_j(s,a)$. Replacing $a$ by the inverse label gives the sharp fields. Equivalently, in the pulled-back field equations replace each time derivative at fixed label by
$$
 \mathcal D_s=\partial_s+\sum_j\ell_jv_j\cdot\nabla_j
$$
and keep leaf spatial derivatives at fixed configuration. This follows by the chain rule since $Q(s,a)$ does not depend on the field point. It also follows distributionally by the smooth change of variables, using the usual transport operator in nondivergence form. For example the laboratory derivatives on component functions become $T_s^{-1}\mathcal D_s$ and $\partial_{x_i}-T_{x_i}T_s^{-1}\mathcal D_s$. One may equivalently pull back the electromagnetic two-forms, use the induced metric and pull back the current three-form. The point currents stay on horizontal patches. This is exactly (41)–(46) for $T=s$. It implements the requirement that conditioning on **each** possible actual trajectory give the physical Maxwell equations with Lorenz gauge. It avoids any convention about extending a phase to distant unequal times. Throughout, admissible foliations include these graphs. A requirement of parallel affine planes only would leave no distinct slicings through the same initial plane except reparametrizations.

## 2. A necessary condition independent of the construction

**Theorem 2.** Suppose the phase has continuous second derivatives, the diagonal potentials are $C^1$ in configuration with continuous first spatial derivatives up to the initial slice, and physical potentials are continuous distributional Lorenz potentials as in (1) with the indicated Cauchy traces. Fix the initial actual configuration $a$ and set
$$
 C_{ij}=g_j\left(\nabla_i\phi_j-(\nabla_i A_j)^T v_j\right)(0,a),
 \qquad i\ne j . \tag{3}
$$
Here the transposed Jacobian contracts the vector component with $v_j$. For two solutions with the same data to have the same worldlines and Faraday tensor, it is necessary, for each $i$, that
$$
 \sum_{j\ne i}
 \left(\frac{\ell_j(0)}{\ell_i(0)}
       -\frac{\widehat\ell_j(0)}{\widehat\ell_i(0)}\right) C_{ij}=0 . \tag{4}
$$
Consequently simultaneous local existence and physical foliation independence for all the indicated slicings are impossible on any nonempty open set of complete data allowing arbitrary small smooth localized scalar-potential variations as below, for $N\ge2$ with charged partners.

*Proof.* Differentiate (2) in $q_i$ and then follow a configuration trajectory. The Hessian terms cancel by symmetry, giving
$$
 \frac{d}{ds}\nabla_i S(s,Q(s))
 =-\sum_j\ell_j g_j\big(\nabla_i\phi_j-(\nabla_i A_j)^T v_j\big).
$$
For equal physical tensors the physical potentials coincide locally from the common data. Indeed the differences obey $\partial_t\delta A=-\nabla\delta\phi$, $\partial_t\delta\phi=-\operatorname{div}\delta A$ with zero traces. This constant-coefficient symmetric hyperbolic uniqueness also holds for distributions with traces, by extending by zero to the past and testing against backward solutions. Continuity gives equality on the curves. For equal worldlines the kinetic momenta coincide there too. Hence $\nabla_i S=p_i+g_i A_i$ as a function of the laboratory time of $i$ is identical. Divide by $\ell_i$ and subtract at zero. The self term cancels. No field-point derivative at a pole was used.

Changing just the $j$th initial rate now forces $C_{ij}=0$. For instance use $T=s[1+\varepsilon\chi_j(x)]$ locally in time with the cutoff one near $j$ and zero near the other particles. In the initial sharp scalar potential add
$$
 \epsilon\,\eta(Q)\,\chi_j(x)\, b\cdot(q_i-a_i)
$$
with $\eta=1$ near $a$, compactly supported in a separated chart. This leaves the initial actual fields and potentials, the entire velocity field and all Maxwell constraints unchanged. The Lorenz evolution fixes time derivatives, imposing no prohibition on these values. It changes $C_{ij}$ by $\epsilon g_j b$. A common spacetime gauge transformation (66)–(69) leaves (3) unchanged for $i\ne j$. Thus the obstruction is open dense in the sense that violation of a given cross condition is open when the trace jets are continuous data functionals, and dense whenever the stated variations tend to zero in the data topology. This applies also relative to fixed actual Cauchy values and to leading-core compatibility conditions on $D,B,v$. Permutation symmetry, if needed, is preserved by copying to disjoint permuted charts. This proves the assertion. $\square$

The obstruction alone does not ensure that two evolutions exist. The next sections supply such a pair for the nonlinear point-source equations.

## 3. A moving Born core

**Lemma 3.** Given a real analytic $y(t)=O(t^2)$, a unit positive charge initially at the origin with the static Born data can follow $y(t)h$ in (1) for small positive time, **as a prescribed source**. There is an axially symmetric solution, exactly static outside $|x|=t$, with an analytic flux in moving polar variables on the inside. Its germ is unique within that flux class with static exterior. The initial fields are $D=n/r^2,\ B=0,\ E=n/\sqrt{1+r^4}$ in polar coordinates about the origin.

### 3.1 Reduction

Take polar coordinates about $y(t)h$, with $n=(x-yh)/r$, $\mu=n\cdot h=\cos\theta$, $d=1-\mu^2$, and standard orthonormal frame $n,e_\theta,e_\varphi$. Write $v=y'$ in this section. Subscripts $t$ in the flux calculation hold moving coordinates fixed. Introduce
$$
 f=\mu+d k(t,r,\mu),\quad L=f_\mu,\quad R=r k_r,\quad
 M=v L-r k_t+v\mu R,\quad
 J=\big[r^4+L^2+d(R^2-M^2)\big]^{1/2}.
$$
Take the positive branch near $L=1$. Use only the components
$$
\begin{array}{lll}
 D_r=L/r^2, & D_\theta=\sin\theta\, R/r^2, & H_\varphi=\sin\theta\, M/r^2,\\
 E_r=L/J, & E_\theta=\sin\theta\, R/J, & B_\varphi=\sin\theta\, M/J .
\end{array} \tag{5}
$$
Indeed $D\perp H$, and $E=D/W,\ B=H/W$ with $W=\sqrt{1+|D|^2-|H|^2}=J/r^2$ gives the derivatives in (1). The factors $\sin\theta\,e_\theta=\mu n-h$ and $\sin\theta\,e_\varphi=h\times n$ are regular at the axes. Gauss' constraint holds off the pole by equality of mixed derivatives of $f$, and the flux is $2\pi(f(1)-f(-1))=4\pi$. The moving-frame Ampère equation off the pole is $\partial_tD=\nabla\times(H-vh\times D)$, and the toroidal component in parentheses is $-f_t/(r\sin\theta)$. Taking its curl verifies both components. The magnetic divergence is zero. The moving-frame Faraday equation is $\partial_tB=-\nabla\times(E+vh\times B)$. Its toroidal component, after multiplying by $r/\sin\theta$, is
$$
 \partial_t(r M/J)+\partial_r\big(r(R-v\mu M)/J\big)
       +\partial_\mu\big((L-vdM)/J\big)=0 . \tag{6}
$$
These moving-frame curls follow by differentiating the translation, without a boost.

Let $Y=y/t$ extended at zero and
$$
 \lambda(t,\mu)=\sqrt{1-dY^2}-\mu Y,\quad \rho=r/\lambda .
$$
The lab cone is $\rho=t$. The static exterior flux in these coordinates is $f_{\rm out}=(r\mu+y)/|rn+yh|$. This also follows from the spatial flux form $-df\wedge d\varphi$ on each time slice. Thus for $K(t,\rho,\mu)=k(t,\lambda\rho,\mu)$ prescribe
$$
 K(t,t,\mu)=b(t,\mu)=Y-\frac{\mu Y^2}{1+\sqrt{1-dY^2}} . \tag{7}
$$
We seek $K(0,0,\mu)=0$ analytic at the corner, using bounded $K$ at $\rho=0$. No higher boundary derivatives will be prescribed.

### 3.2 Removal of the singular coefficients

Write $A=M/J$, $U=(R-v\mu M)/J$, $V=(L-vdM)/J$ just in this calculation. With $w_v=\sqrt{1-dv^2}$ there are analytic expressions
$$
 A=A_0+rA_1,\quad U=U_0+rU_1,\quad V=V_0+r^2V_2,\qquad
 (A_0,U_0,V_0)=(v/w_v,-\mu v^2/w_v,w_v).
$$
Here expand in explicit $r$ holding $L,k_t,k_r,v,\mu$ fixed. The first derivative of $V$ vanishes because at $R=0,M=vL,r=0$ both its $R$ and $M$ derivatives vanish. Also $U_0+\partial_\mu V_0=0$. Consequently division of (6) by $r$ gives the regular expression
$$
 \partial_t A_0+2U_1+
 r(\partial_t A_1+\partial_r U_1+\partial_\mu V_2)=0 . \tag{8}
$$
At $r=v=0$, $A_1=-k_t/L$, $U_1=k_r/L$. These identities hold for arbitrary finite first derivatives.

For the pullback to $\rho$ write
$$
 D_t=\partial_t-\rho(\lambda_t/\lambda)\partial_\rho,\quad
 D_r=\lambda^{-1}\partial_\rho,\quad
 D_\mu=\partial_\mu-\rho(\lambda_\mu/\lambda)\partial_\rho .
$$
Hereafter $K_t,K_\rho,K_\mu$ use the new independent variables. Equation (8) becomes
$$
 (\partial_t^2-\partial_\rho^2)(\rho K)=
 \partial_t A_0+2(U_1-K_\rho)
 +\rho\{\lambda D_t A_1+K_{tt}+
       \partial_\rho(U_1-K_\rho)+\lambda D_\mu V_2\}. \tag{9}
$$
The arguments of the analytic expressions on the right use $r=\lambda\rho$ and $k_i=D_iK$. This sign and the factor $\rho$ on all second derivatives are important.

At the corner the right side reduces to $y''(0)$ when $K=K_\mu=0$. Put $\kappa_2=[t^2]y$ and $K_1=\kappa_2(2t-\rho)$, the homogeneous solution of degree one with the prescribed source and boundary. For $Z=K-K_1$, the equation has the structure
$$
 (\partial_t^2-\partial_\rho^2)(\rho Z)
 =G(t,\rho,\mu,\mathcal Z)
    +\rho\sum_{i,j} C^{ij}(t,\rho,\mu,\mathcal Z)\,\partial_{ij}Z,
 \qquad \mathcal Z=(Z,Z_t,Z_\rho,Z_\mu). \tag{10}
$$
The boundary value is $b-\kappa_2t=O(t^2)$. The coefficients are analytic in the small variables $(t,\rho,\mathcal Z)$ uniformly for $\mu$ in a complex neighborhood of $[-1,1]$. At zero in the small variables,
$$
 G=G_{Z_t}=G_{Z_\rho}=0,\qquad C^{ij}=0
 \quad(i,j\in\{t,\rho\}).
$$
Indeed $U_1=K_\rho/L$ there before setting $L=1$, and the pure time and radial principal terms coming from $A_1,U_1$ cancel the displayed compensators in (9). The angular derivative of $V_2$ contributes no pure time or radial second derivatives at the corner since the radial part of $D_\mu$ vanishes there. Subtracting the degree-one solution handles the possibly nonzero first derivatives at launch.

### 3.3 Convergence of the characteristic series

We give the estimates since a formal expansion at a moving pole would not suffice. Degrees in this subsection are total degrees in $t,\rho$, equivalently in $u=t-\rho,\ w=2\rho$. Write $Z=\sum_{n\ge2} Z_n$ in homogeneous degrees. The left operator on $F=\rho Z$ is $4(\partial_u-\partial_w)\partial_w$. For a source $u^i w^j$, $i+j=n-1$, the solution for $F$ vanishing on both axes is
$$
 F=\frac14\sum_{l=0}^j
 \frac{i!\,j!}{(i+l+1)!\,(j-l+1)!}\ u^{i+l+1}w^{j-l+1}. \tag{11}
$$
This follows by integration along $u+w=$ constant for $F_w$, then in $w$. A prescribed degree-$n$ boundary coefficient $b_n t^n$ for $Z$ at $u=0$ contributes
$$
 F_b=b_n\big[((u+w)/2)^{n+1}-(u/2)^{n+1}\big].
$$
In each case divide by $w/2$. The inverse is unique, also seen by the homogeneous solutions $F=P(u+w)+Q(u)$. By the vanishing properties in (10), degree $n-1$ of the source uses only $Z_j$ with $j<n$. This gives triangular recursion.

Here are details controlling the angular derivatives in that recursion. In an expansion of $G,C$ in the small variables, each monomial of explicit $(u,w)$ degree $p$ and $\mathcal Z$ degree $b_*$ has polynomial coefficient in $\mu$ of degree at most $D(1+p+b_*)$ and coefficient absolute sum at most $D^{1+p+b_*}$ for some fixed $D$. The same bounds with explicit degree $n$ apply to the boundary series. To see this directly, the starting operations in (5)–(10) use polynomials in $\mu$, the scalar series $y,Y$ and their derivatives, and reciprocals and square roots with nonzero **constant** center values. In particular $L=1$ at the center, and the derivatives of $K_1$ there are constants. For such reciprocals and roots each nonconstant factor in the binomial expansion costs at least one small-variable degree, so the linear degree bound persists. The removable divisions used above just shift degrees by a fixed amount in the expansion in explicit $r$. Equivalently expand first in $r$ with the first derivatives centered at the derivatives of $K_1$, then substitute the analytic expressions. Differentiation preserves the bound with a larger constant. The absolute-sum estimate follows also by Cauchy estimates on a small polydisc with $|\mu|\le2$, since all denominators at the center are constant. We enlarge $D$ to absorb the finite number of variables and sums at each degree.

Inductively $\deg_\mu Z_n\le L_*(n-3/2)$ for a sufficiently large fixed $L_*$. Indeed a source term with $b'$ unknown factors, counting the possible second derivative as one, takes input degrees $n_1,\ldots,n_{b'}$ with
$$
 n\ \ge\ 1+p+\sum_j(n_j-1).
$$
The $\rho$ compensates one of two possible degree losses. When $b'\ge1$ the spare angular budget divided by $L_*$ is at least $p+(b'-1)/2$. For $p=0,b'=1$ there is an extra unit since a lone first time/radial derivative or a lone pure second time/radial derivative with that degree is excluded by (10). Hence the spare budget covers the coefficient bound, for example with $L_*\ge 12D$ after the above enlargement. The terms with no unknowns have $n\ge2$ and are covered by the same choice, as are the boundary terms. Angular differentiation therefore costs at most $L_* n$ per derivative on an input of degree $n$, in polynomial absolute-sum norm.

For $P_n=\sum_{i+j=n}P_{ij}(\mu)u^i w^j$ use
$$
 \|P_n\|=\max_{i+j=n}\frac{|P_{ij}|_1}{\binom n i\,2^i},
 \qquad |p|_1=\sum_k |[\mu^k]p|.
$$
This norm is submultiplicative on homogeneous products by the binomial convolution. The first derivatives $\partial_t=\partial_u,\ \partial_\rho=2\partial_w-\partial_u$ cost at most $4n$ each, lowering degree by one. A pair of derivatives of any type costs at most $C n^2$ on $Z_n$.

For a source of degree $n-1$, a particular contribution in (11) to the normalized coefficient of $Z_n$ at $(a,b)=(i+l+1,j-l)$ has weight relative to the normalized input
$$
 \frac{2^{-(l+1)}}{2n(b+1)} .
$$
For fixed output sum over $l$. Thus the inverse costs at most $C/n$ in this norm. There is an extra gain for a source $\rho P_{n-2}$, since multiplying by $w/2$ gives normalized input at $(i,j)$ bounded by $j\|P_{n-2}\|/[2(n-1)]$. The sum of $2^{-l}(b+l)/(b+1)$ is uniformly bounded. Consequently the inverse costs at most
$$
 \frac{C}{n(n-1)}\,\|P_{n-2}\|
 \quad\text{for this second type of source}. \tag{12}
$$
The boundary contribution costs at most $C(n+1)|b_n|_1$. All constants here can be chosen independent of $n$.

For precision, let $V_*(z)=\sum_{n\ge2} n\|Z_n\|z^{n-1}$. In a coefficientwise majorant each $Z,Z_\mu$ input can be charged $C z V_*$, and $Z_t,Z_\rho$ can be charged $C V_*$. For $\rho C^{ij}\partial_{ij}Z$ let $e$ be the number of time or radial indices among $i,j$. Charge the differentiated factor $C z^{2-e}V_*$ after inversion and multiplication of the output by $n$. Indeed its degree $q$ costs at most $C q^2$ and $q\le n$, so (12) absorbs one $q$ in addition to the output weight. Its power is $q-e+1$. These bounds include the distribution of degrees in each product by submultiplicativity. Replace all coefficient polynomials by absolute sums and explicit $u,w$ by $z$, adding the boundary majorant $\sum_{n\ge2} Cn(n+1)|b_n|_1 z^{n-1}$. This gives an analytic majorant $H_*(z,V)$ with nonnegative coefficients, zero constant term and $\partial_V H_*(0,0)=0$ by (10). Each output coefficient is bounded by the corresponding coefficient of $H_*(z,V_*)$. The scalar analytic implicit function theorem yields a convergent series $V=H_*(z,V)$ at zero, which dominates $V_*$ by induction. The binomial weights grow at most exponentially and the angular degree bound permits a slightly enlarged $\mu$ disc. This proves normal convergence on a smaller polydisc, including termwise differentiation there. It proves existence and analytic uniqueness at the corner.

A useful consequence is **order preservation**. If two histories differ by $O(t^q)$, $q\ge2$, their $K$ series differ starting at degree at least $q-1$. Indeed $\delta Y,\delta v=O(t^{q-1})$, $\delta v'=O(t^{q-2})$, and all changes in (9) with the same $K$ start at degree $\ge q-2$. In checking this, derivatives of $\lambda$ in $D_t$ carry $\rho$, and the differentiated terms in braces carry an outer $\rho$. Formula (7) changes at order $q-1$. Recursion proves the assertion, which persists on undoing the coordinate change. In particular for $y=\kappa t^m+O(t^{m+1})$ the leading term in physical radius is
$$
 k_{m-1}=\kappa\,\frac{t^m-(t-r)^m}{r}. \tag{13}
$$
Indeed at that order the radial wave has source $y''$ and boundary $y/t$. The static solution $k=0$ has identically zero source.

### 3.4 Matching and the current

It remains to justify gluing, since (7) alone appears to prescribe only one scalar. In lab polar coordinates $s_0=|x|$, $\nu=x\cdot h/s_0$ write the same flux as $f=\nu+(1-\nu^2)b_{\rm lab}$. Translations along the axis preserve the azimuth and the flux representation, including the temporal term $-f_t\,dt\wedge d\varphi$ in the excitation two-form. Work first off the axes. Let $u_0=t-s_0$, $b=b_{\rm lab}$ in this paragraph, and $C=s_0^2/J_{\rm lab}$. In the new coordinates (6) with zero frame speed is
$$
 -\partial_{u_0}(C b_{s_0})
 +\partial_{s_0}\!\big[C(b_{s_0}-b_{u_0})\big]
 +\partial_\nu(L_{\rm lab}/J_{\rm lab})=0 ,
$$
where $L_{\rm lab}=1+\partial_\nu[(1-\nu^2)b]$ and
$$
 J_{\rm lab}^2=s_0^4+L_{\rm lab}^2+
 (1-\nu^2)s_0^2(b_{s_0}^2-2b_{s_0}b_{u_0}).
$$
All derivatives in this display use $(u_0,s_0,\nu)$. On $u_0=0$, $b=b_{s_0}=0$, $C=C_0=s_0^2/\sqrt{1+s_0^4}$. The equation reduces to
$2C_0\partial_{s_0}b_{u_0}+C_0' b_{u_0}=0$. Hence $b_{u_0}$ is a function of $\nu$ divided by $\sqrt{C_0}$. More generally if $b=O(u_0^l)$, $l\ge1$, the coefficient of order $l-1$ gives precisely this transport equation for $\partial_{u_0}^l b$ on the cone. Indeed $b_{s_0}=O(u_0^l)$, $J_{\rm lab}-\sqrt{1+s_0^4}=O(u_0^l)$ and the angular term is $O(u_0^l)$.

At the cone the interior $\partial_{u_0}^l b$ is $O(s_0^{m-1-l})$ for $l\le m-1$. For this estimate set $t=s_0\sigma$ near $\sigma=1$. Then $y(t)/s_0=O(s_0^{m-1})$ analytically in $\sigma$, and $r/s_0,\mu$ are regular functions of this ratio and $\nu$. Equation (13) and the polar translation give $b=O(s_0^{m-1})$ with all fixed $\sigma$ derivatives for fixed $|\nu|<1$. The transport solutions proportional to $1/\sqrt{C_0}$ are therefore zero successively for $1\le l\le m-1$. The flux matches through order $m-1$, hence (5) matches through order $m-2$. Smooth axis extensions give the same result at the axes (the angular quotient has removable endpoint zeros there). This proves the assertion about the front.

At the moving pole $L$ stays positive, $D,H=O(r^{-2})$, $E,B=O(1)$, and $\mathcal H=O(r^{-2})$. In the translated equations $H-vh\times D=O(r^{-1})$, so its curl has no surface residue at radius zero. The bounded fields in Faraday's law have none either. The time derivative at fixed moving coordinates has no missing residue, by testing on a fixed punctured region and using local uniform integrability. The flux already computed gives $\operatorname{div}D=4\pi\delta_0$ there. Returning to lab variables uses
$\nabla\times(vh\times D)=vh\,\operatorname{div}D-(vh\cdot\nabla)D$,
giving exactly the current in (1). At the initial vertex the integral of $|D|+|H|$ inside the cone is $O(t)$ and the other fields are bounded. This gives the static initial traces in local $L^1$, with no impulsive initial source. The static tail has integrable energy. This proves Lemma 3. $\square$

## 4. Lorenz potentials on the moving core

**Lemma 4.** Choose the base data
$$
 \phi(0,x)=\Phi(|x|),\qquad \Phi(R)=\int_R^\infty\frac{d\xi}{\sqrt{1+\xi^4}},
 \qquad A(0,x)=0 .
$$
For Lemma 3 the Lorenz potentials are locally Lipschitz. Their values at $y(t)h$ are real analytic germs from the right, say $\psi_y(t)$ and $a_y(t)h$. If $y-\widetilde y=O(t^q)$, $q\ge2$, the differences of both traces are $O(t^q)$. Thus $a_y=O(t^m)$ when $y=O(t^m)$.

*Proof.* Put $\Box=\partial_t^2-\Delta$. Use the ordinary three-dimensional wave formulas for
$$
 \Box\phi=\operatorname{div} E,\qquad
 \Box A=\operatorname{curl}B-\partial_t E . \tag{14}
$$
Initial time derivatives are zero. These sources are locally bounded by $C/r$ near the trajectory with $r=|x-y(t)h|$. The exterior estimate near the cone uses $|x|\ge t$ and $|y(t)|=O(t^2)$. There is no surface measure since $E,B$ are bounded at the pole and continuous across the cone. The wave solutions give all the first-order relations. In fact set
$R=A_t+\nabla\phi+E$, $C=\operatorname{curl}A-B$, $L=\phi_t+\operatorname{div}A$.
Then $R_t=\nabla L-\operatorname{curl}C$, $C_t=\operatorname{curl}R$, $L_t=\operatorname{div}R$ with zero initial traces by (14) and Faraday. Distributional uniqueness gives zero. For example $R$ satisfies the homogeneous wave equation with zero data, and then the other two equations integrate directly. Wave formulas here can be used in the local energy class since $1/r$ is locally square integrable uniformly in time.

**Trace calculation.** For a source $Q_0$ in (14) its contribution is
$$
 \int_0^t s\,\fint_{S^2} Q_0(t-s,x+s\omega)\,d\omega\,ds . \tag{15}
$$
The spherical average of $|p+s\omega|^{-1}$ equals $1/\max(|p|,s)$, by integration in the polar cosine. For continuity one can discard $s<\delta$ at cost $O(\delta)$ and use uniform integrability on the remaining spheres (a cap of angular radius $\epsilon$ about the nearest direction costs $O(\epsilon/s)$). The cone discontinuity of a source is on a set of integration measure zero.

At $x=y(t)h$ set $s=t\sigma$, $\tau=t-s$. The moving displacement is
$$
 s\left(\omega+\frac{y(t)-y(t-s)}{s}\,h\right).
$$
The quotient is analytic including $\sigma=0$ and is uniformly small. The change from interior to exterior takes place at
$$
 \sigma_*=\frac{1-Y(t)^2}{2(1+Y(t)\,\omega\cdot h)} .
$$
This follows by squaring $|y(t)h+s\omega|=t-s$. For $0\le\sigma\le\sigma_*$, $sQ_0$ is analytic in $t,\sigma$ uniformly in $\omega$. Indeed derivatives of (5) in lab space or time involve at most one $1/r$ from differentiating the direction, and $r/s$ is the norm of the displayed parenthesis, bounded away from zero. The combinations with $\sin\theta$ in (5) are polynomial in $n,\mu$ apart from analytic coefficients. For the exterior part the scaled radius $|Yh+\sigma\omega|$ stays bounded away from zero. Both analytic expressions extend slightly beyond their respective integration ranges. Rescaling each interval to a fixed unit interval proves analyticity by uniform convergence. The homogeneous scalar wave term is
$$
 \fint_{S^2}\left[\Phi(|x+t\omega|)
      +t\,\omega\cdot\nabla\Phi(|x+t\omega|)\right]d\omega
$$
with the gradient taken in $x$. At the trajectory the same scaled argument applies, using the one-sided analytic radial germ of $\Phi$. Rotational symmetry gives the claimed vector direction.

For the order estimate, a change $O(t^q)$ of history changes $Y$, the displacement quotient, $\sigma_*$ and $v$ by $O(t^{q-1})$. Section 3.3 gives a change $O(t^{q-1})$ of the interior scaled fields $E,B$, also after a first derivative weighted by $s$ in (15). More explicitly, a derivative of the changed series loses at most one degree, restored by $s$, and the direction derivatives have bounded factor $s/r$. Changes in the evaluation point of the scaled formulas have the same bound by analyticity. Thus $s Q_0$ changes by $O(t^{q-1})$ on each common piece and the moving endpoint contributes that same order. The $ds=t\,d\sigma$ gives $O(t^q)$. The homogeneous term has that order of change too, since its nonconstant part at $x=yh$ is $t$ times an analytic function of $t,Y$. For the zero history the potentials are static. These estimates also hold coefficientwise with smooth auxiliary label parameters when the histories and fluxes have locally uniform analytic expansions with smooth parameter derivatives.

**Leading vector coefficient.** In fact $a_y(t)=\kappa t^m+O(t^{m+1})$ if $y(t)=\kappa t^m+O(t^{m+1})$. For a direct check, in (5) write $e=L/J$, $f_T=R/J$, $b_T=M/J$, and set $\mathcal L=r\partial_t-v(\mu r\partial_r+d\partial_\mu)$ acting on scalar components in translated coordinates. The radial and polar (divided by $\sin\theta$) components of $r(\operatorname{curl}B-\partial_t^{\rm lab} E)$ are
$$
 -\partial_\mu(d b_T)-\mathcal L e+vd f_T,\qquad
 -\partial_r(r b_T)-\mathcal L f_T-v(\mu f_T+e).
$$
The last terms include differentiation of the spherical basis. Through degree $m-1$ the nonstatic terms of $e$ vanish, $b_T$ has leading term $M_*=m\kappa(t-r)^{m-1}$, and $f_T$ has leading term $M_*-k_{m-1}$ by (13). The static part $1/\sqrt{1+r^4}$ of $e$ enters at this order only by its constant in the last term. Using $(\partial_t+\partial_r)M_*=0$ yields $(2\mu M_*,-2M_*)$, i.e. the leading vector is $2M_* h$. In (15) evaluated on the particle, $r/s=1+O(t^{m-1})$, the crossing is at $s=t/2+O(t^m)$ and the exterior vector source is zero. Therefore the leading trace integral is
$$
 \int_0^{t/2}2m\kappa(t-2s)^{m-1}\,ds=\kappa t^m .
$$

**Lipschitz bound.** We give details to avoid interpreting a conditionally convergent differentiated integral as an absolute one. Near the pole each source component at time $\tau$ can be written in the translated coordinate $z=x-y(\tau)h$ as
$$
 Q_0(\tau,x)=P_\tau(z)+R_\tau(z),\qquad
 P_\tau(z)=|z|^{-1}p_\tau(z/|z|).
$$
The smooth angular coefficient $p_\tau$ is even with bounded first time derivative and bounded angular derivatives. In fact the degree-zero terms of $E,B$ from (5) are $n/w_v,\ v h\times n/w_v$, both odd. Their spatial derivatives and the translation part of the time derivative give $P_\tau$. The remainder is bounded with piecewise spatial gradient $O(1/|z|)$ and at most a bounded jump on the lab front. Inside, these estimates follow by factoring out the next power of $r$ in (5). Outside near the vertex, $|z|\gtrsim\tau$, $y(\tau)=O(\tau^2)$ and $v(\tau)=O(\tau)$. Translating the static leading source costs $O(\tau^2/|z|^2)$ and changing its leading angular coefficient costs $O(\tau/|z|)$, with at most one more inverse radius on differentiating. These prove the same bounds there. Smooth localization away from the pole is harmless.

The ordinary gradient of the remainder in (15) is integrable uniformly by the spherical average bound. For a jump, its distributional derivative costs at most a constant times
$$
 \int_0^t s\fint\delta(|x+s\omega|-(t-s))\,d\omega\,ds .
$$
For $X=|x|>0$ polar integration gives $(t-s)/(2X)$ after the weight $s$, supported for $X\le t$ and $|2s-t|\le X$. This is bounded after integration, also in the limit $X=0$. This estimate can equivalently be obtained by convolving the positive cone measure with the wave kernel, first as distributions. The homogeneous wave term has bounded spatial derivative by $|\nabla\Phi|\le1$, $|\nabla^2\Phi|\lesssim1/|x|$ locally and the spherical average bound.

For the principal source let $\delta_x=|x-y(t)h|>0$, taking $|v|\le1/4$ by shortening time. On $s\le4\delta_x$ the absolute gradient contribution is uniformly bounded. In the variable $\zeta=s\omega$ it is bounded by a constant times the integral of
$$
 \frac{1}{|\zeta|\,|x+\zeta-y(t-|\zeta|)h|^2}
$$
over that ball truncated at $t$. Below $\delta_x/4$ the second norm is $\gtrsim\delta_x$. Above it use the bi-Lipschitz change $\zeta\mapsto x+\zeta-y(t-|\zeta|)h$ with image in a ball of radius $6\delta_x$ and integrate $|z|^{-2}$. For $s>4\delta_x$ freeze the translated argument at $s(\omega+v(t)h)$ and time at $t$. The frozen spherical average of $\nabla P_t$ is zero. For any $|b|<1$, projection of the sphere centered at $b$ onto directions $n$ gives
$$
 \int_{S^2}\nabla P_t(\omega+b)\,d\omega
 =\int_{S^2}\frac{\nabla P_t(n)}
 {\sqrt{1-|b|^2+(b\cdot n)^2}}\,dn=0 .
$$
Indeed the surface Jacobian is the squared radial distance divided by the displayed square root. Homogeneity cancels that square and oddness cancels the integral. After the factor $s$ the freezing error is at most $C(1+\delta_x/s^2)$, using the $O(s^2+\delta_x)$ position error, the time derivative bound and homogeneity. It integrates uniformly. Distributional differentiation is justified locally by Fubini before taking these bounds, since $|z|^{-2}$ is spatially locally integrable. The resulting essentially bounded spatial gradients and (1) give the time bounds. For $m\ge3$ the first potential derivatives are also continuous off the worldline. Indeed the sources are continuous across the front there, so the jump term is absent. For the spatial derivative of (15) the possible $|z|^{-2}$ singularity away from the observation line is uniformly integrable locally by the same bi-Lipschitz change of variables with $s$ bounded below near that singularity. On the remaining region dominated convergence applies, since the front cuts the integral in a null set. The homogeneous term has the analogous integrable spherical singularity. Use (1) for the time derivatives. This proves the lemma. $\square$

For negative charge reverse the fields and base potentials. Any smooth initial scalar addition constant near a core, with zero added initial vector potential, persists there for short times as the same constant and zero vector addition. This follows either by the first-order system or by a gauge wave with initial value zero and initial time derivative minus the addition. This observation concerns one fixed history at a time. The dependence of that constant on the configuration label matters in (2).

## 5. One set of complete initial data

Take $z_1=1,\ z_2=-1$ and two bounded open balls of initial labels $a_1,a_2$ with disjoint, very widely separated closures. Work also on slightly larger balls for margins. Choose the actual label $a^*=(a_1^*,a_2^*)$ in the smaller product. Let
$$
 S(0,Q)=0,\qquad A^\sharp(0,x,a)=0,\qquad
 \xi(a)=h\cdot(a_1-a_1^*).
$$
Inside $|x-a_j|<4R_0$ prescribe
$$
 D^\sharp(0,x,a)=z_j\,\frac{x-a_j}{|x-a_j|^3},
 \qquad \phi^\sharp(0,x,a)=z_j\Phi(|x-a_j|)+
                     \epsilon_j\,\xi(a)/g_j,\qquad
 (\epsilon_1,\epsilon_2)=(1,-1). \tag{16}
$$
Take $R_0$ large, with all interparticle distances greater than $30R_0$. Use smooth cutoffs equal to one on these balls and supported within $5R_0$ for each scalar contribution. In particular both additions vanish for the actual initial label. They are smooth in the independent field and label variables, even at the diagonal. The static part has the ordinary Born cusp.

Here is an explicit divergence-preserving completion of $D$. Begin with the sum of the two Coulomb displacements. On the ball about $a_j$ let $U$ denote the other summand and set, for $z=x-a_j$,
$$
 V_j(x)=\left(\int_0^1 \sigma\,U(a_j+\sigma z)\,d\sigma\right)\times z .
$$
Then $\operatorname{curl} V_j=U$, by $\operatorname{div}U=0$ and integration of $\partial_\sigma(\sigma^2 U(a_j+\sigma z))$. Subtract $\operatorname{curl}(\chi_j V_j)$ using the stated cutoffs with $k$th derivatives bounded by $C_k R_0^{-k}$. This gives (16), global Gauss law, and $D=O(R_0^{-2})$ outside radius $R_0$ from both centers. At infinity the usual inverse-square bound suffices. The magnetic induction is zero. All actual and generic initial velocities are zero. The label dependence is smooth in coordinates translating each cusp, and ordinary smooth off the poles. These prescriptions are data for the full independent list in §4.4.2 of [the original formulation](https://arxiv.org/pdf/math-ph/0306076).

If desired the **data** extend to the full ordered collision-free configuration space by a label cutoff equal to one on the working chart, blending the completed displacement with the Coulomb sum and cutting off the scalar prescription in the label. Gauss law is in $x$ and is preserved. We assert evolution only locally in the separated configuration chart, where all auxiliary fields, including their dependence on neighboring configurations, are supplied.

## 6. Exterior evolution and gluing

For each label construct a spacetime field for either choice of the two source paths, stationary or $(a_1+y(t)h,a_2)$. Use Lemma 3 and the negative static solution on $|x-a_j|<3R_0$. In the outer part of each such ball these are exactly static for small time. To obtain the common exterior, smoothly cut the initial displacement to zero inside radius $R_0$, leaving it unchanged outside $3R_0/2$ about both particles. This temporary extension need not satisfy Gauss law in the discarded part.

Here we use the standard local smooth Cauchy theorem for first-order quasilinear symmetric hyperbolic systems on $\mathbb R^3$ (Sobolev index $s>5/2$, smooth coefficients, uniformly positive time matrix), including uniqueness and finite propagation for bounded characteristic speeds. For background see [the source-free MBI theory, §§1.3.4, 13](https://arxiv.org/pdf/1008.5018). The specific application is elementary to symmetrize. For $U=(D,B)$ the curl evolution is
$$
 \partial_t U=\sum_i J_i\,\mathcal H''(U)\partial_i U,
 \qquad J_i=\begin{pmatrix}0&e_i\times\\-e_i\times&0\end{pmatrix}=J_i^T .
$$
The Hessian is the identity at zero and lies between $\tfrac12 I$ and $2I$ on a small ball. Multiplication by it gives the required symmetric system there. The extension has arbitrarily small sup norm for large $R_0$ and bounded Sobolev norms of every fixed order uniformly in the label chart, by the cutoffs, decay and separation. Thus on a common short time interval it remains in that ball. Speeds are bounded by $2$ by conjugating with the square root of the Hessian. Smooth dependence on a finite-dimensional smooth label follows also by differentiating the system and the linear energy estimates successively, with sufficiently many spare Sobolev derivatives. Only this smooth, nonsingular exterior uses the Cauchy theorem.

In an annulus about radius $5R_0/2$ there is equality to the static solution by domain of dependence from the initial static annulus, shrinking the time interval if necessary. Glue there by equality. The divergence of each induction is constant under the exterior curl evolution, so the retained exterior satisfies both constraints. The energy is finite by the interior estimates and square integrability in the exterior. This uses no superposition of nonlinear evolving cores in an overlap.

For the base potentials solve (14) globally with the cut-off static initial scalar, zero vector potential and initial derivatives from (1). The corresponding zero-order variables in the proof of Lemma 4 have zero data. Domain of dependence near each charge gives exactly its base potentials. In the smooth exterior the wave problem is ordinary. The decaying data and smooth exterior Sobolev bounds give vanishing at spatial infinity for short times. Add the gauge waves for the two cut-off scalar additions in (16) at each fixed label. Near each charge the additions are constant as stated after Lemma 4. This procedure gives all components on the entire spacetime slab at each label, up to a common positive time. No actual field equation is assumed at an undefined point value of $E$ or $D$.

## 7. Closing the Hamilton–Jacobi equation

For the first charge let $a_y(t)h,\psi_y(t)$ be the **base** potentials of Lemma 4, and for the second use $0,\psi_-=-\Phi(0)$. Set
$$
 v=y',\quad \gamma=(1-v^2)^{-1/2},\quad
 P=\gamma v+g_1 a_y,\qquad c(s)=s+P(s). \tag{17}
$$
In (16) we chose the coefficient of $\xi$ in $g_1\phi_1$ to be one in the stated units. More generally for any constant $b_0>0$ multiplying both additions one would take $c=s+P/b_0$. For the displayed choice, Lemma 4 gives
$$
 P(s)=m\kappa s^{m-1}+O(s^m)
 \quad\text{if}\quad y(s)=\kappa s^m+O(s^{m+1}).
$$
For $m=2$ we assumed $1+2\kappa>0$. Then $c'>0$ near zero. A smooth spatial cutoff $\chi$ equal to one on a fixed neighborhood of the second chart and zero near the first gives
$$
 T(s,x)=s+\chi(x)P(s) . \tag{18}
$$
It is strictly increasing in $s$ and spacelike on a sufficiently short slab since $\|\nabla_x T\|_\infty\le |P(s)|\|\nabla\chi\|_\infty$. Use the analytic extension for negative $s$ locally. These graphs are entire Cauchy surfaces, being uniformly spacelike bounded-height deformations of planes. They can be continued if required by continuing $P'$ with a smooth time cutoff outside a shorter interval, keeping $P'>-1$ and $|P|$ small. They also admit coordinates propagated along the normals, without changing the horizontal patch calculations. Once determined by (17), (18) is a single prescribed spacetime function independent of $Q$ or the actual label.

At leaf parameter $s$ prescribe $Q_1(s,a)=a_1+y(s)h$, $Q_2(s,a)=a_2$. This is a translation of the configuration chart. Use the spacetime fields of §6 at the inverse label $a=(q_1-y(s)h,q_2)$ on the graph. The sharp system is then satisfied if the guidance law holds. In the horizontal patches its diagonals are
$$
 \begin{array}{ll}
 A_1=a_y(s)h,\qquad &g_1\phi_1=g_1\psi_y(s)+\xi(a),\\
 A_2=0, &g_2\phi_2=g_2\psi_- -\xi(a).
 \end{array}
$$
In particular $\xi(a)=h\cdot(q_1-a_1^*)-y(s)$. Define
$$
 S(s,Q)=P(s)\,h\cdot(q_1-a_1^*)+\sigma(s),\quad
 \sigma(0)=0,\qquad
 \sigma'=-\gamma-g_1\psi_y-c'(1+g_2\psi_-)+(1-c')y . \tag{19}
$$
The first kinetic momentum is $\gamma v h$ and the second is zero. Hence the two guidance equations hold with the prescribed paths, and the mass-shell factors are precisely $\gamma,1$. In the phase equation the coefficient of $h\cdot(q_1-a_1^*)$ is $P'+1-c'=0$ and the remaining terms cancel by (19). This verifies the phase PDE throughout an open chart. At $s=0$, $P=0$ and equations (16) are exactly the data on both slicings.

Take $y=0$ first. Then $P=0$, $c=s$, and the solution on horizontal planes keeps both charges at rest. Take next any nonzero germ with $c'(0)>0$. For the same actual configuration the first physical worldline has changed in a patch where both time coordinates are still laboratory time. The Faraday tensors differ as well. Indeed $E,B$ determine $D$ wherever the finite constitutive law holds, for instance
$$
 D=\frac{E+(E\cdot B)B}{\sqrt{1+|B|^2-|E|^2-(E\cdot B)^2}}.
$$
Equality almost everywhere would imply equality of the locally integrable $D$ and of their divergences, impossible for the different positions. All comparisons can be made on a common short lab slab.

For a numerical choice of the leading data, take $y(t)=t^2/2$. The trace computation in §4 gives $a_y(t)=t^2/2+O(t^3)$. Thus the exact clock (17) starts as $2s+g_1s^2/2+O(s^3)$. The first acceleration in laboratory time is $h$ instead of zero. For an example with one common initial rate and at least six continuous field derivatives across the front, use $y(t)=t^8$ and the corresponding exact clock, which starts as $s+8s^7+g_1s^8+O(s^9)$.

For $m=2$, $C_{12}=-h$ in (3) and $c'(0)-1=2\kappa$, so (4) also rules out a coincident physical pair for any regular choices of solutions with these data on these foliations. For $m>2$ the initial rates match. The construction itself proves the difference even then.

## 8. Uniqueness within a sector

We record what uniqueness is available, to separate the change of slicing from a possible arbitrary choice of branches on one slicing. Fix either foliation just constructed. Consider competitors locally in the initial-label chart with the following properties.

* The characteristic configuration maps are local diffeomorphisms, smooth enough for (2) and the differentiated identity of §2. In laboratory time each path has the form $a_j+Y_j(t,a)$ with a vector-valued analytic germ $Y_j=O(t^2)$. The germs may vary with the full initial label.
* In each **interior** future cone of a starting point, in a small neighborhood of its vertex, the Cartesian components of $(r^2D,B)$ in moving polar coordinates are analytic jointly in $(t,r)$ up to the corner, with smooth angular coefficients. All these convergent expansions are locally uniform with angular and label derivatives through order three (or smoothly in those parameters). No axial symmetry is required.
* The physical fields for each label are continuous off the poles, smooth away from fronts and poles, piecewise $C^1$ up to fronts locally away from the vertices. They solve (1) with the initial traces classically locally away from the initial poles, have the continuous Lorenz potentials and smooth diagonal traces of §2, and are in the smooth bounded exterior class of §6 (bounded first derivatives on closed exterior regions away from all cones, uniformly near initial time). One may take all assertions locally in a smaller label chart.

These conditions do not specify any coefficient of the path beyond the initial position and velocity. In particular they allow different motions of both charges and permit unknown label dependence.

First, the static exterior used in Lemma 3 is forced locally. At a point outside the forward cone in a small core ball, its closed backward cone of lab speed one stays away from the moving charge and inside the original static ball. Compare with the static reference $U_0$ there. In the difference equation use principal matrices $J_i\mathcal H''(U_0)$, leaving a term $\sum_i J_i(\mathcal H''(U)-\mathcal H''(U_0))\partial_i U$ bounded by a constant times $|U-U_0|$ on that compact cone. At the electric reference, with $W=\sqrt{1+|D_0|^2}$, the Hessian is block diagonal. The electric block has radial and transverse eigenvalues $W^{-3},W^{-1}$ and the magnetic block $W^{-1},W$. Thus it is positive definite on that cone and the norm of the conjugated unit-normal symbol is at most $\sqrt{W^{-1}W}=1$, by the off-diagonal curl blocks. The energy with this Hessian on shrinking sections therefore has nonpositive lateral contribution and derivative bounded above by a constant times the energy. Zero base data imply equality. There is no need for a uniform coercivity bound as the backward cone approaches the pole. In the far exterior the analogous comparison with the smooth small reference of §6 uses speed two and the same bounded lower-order term. The overlaps cover the domain for sufficiently short times.

**Interior comparison without axial symmetry.** Suppress the particle index and write $Y$ for its vector displacement, $z_0=\pm1$ for its charge, $n$ for the moving radial direction. Set $d_*=r^2 D,\ h_*=r^2 H$. In the new polar variables the constitutive map to $E,h_*$ has denominator
$$
 \sqrt{r^4(1+|B|^2)+|d_*|^2+|d_*\times B|^2}
$$
and respective numerators $(1+|B|^2)d_*-(d_*\cdot B)B$ and $(r^4+|d_*|^2)B-(d_*\cdot B)d_*$. At the corner $d_*=z_0 n$, $B=0$ by continuity from the exterior along the cone. Thus the map is regular and its differential there in the field variables is $(\delta E,\delta h_*)=(\Pi\delta d_*,\Pi\delta B)$ with $\Pi=I-n n^T$.

Suppose two histories differ by $O(t^q)$, $q\ge2$. Their scaled interior fields agree through degree $q-2$. To prove this, assume agreement below degree $l$ with $1\le l\le q-2$ and denote the degree-$l$ differences in $(d_*,B)$ by $(X,Z)$. Matching on the cone gives $X(t,t,n)=Z(t,t,n)=0$. Indeed the two cone radii on a moving ray are $-n\cdot Y+\sqrt{t^2-|Y|^2+(n\cdot Y)^2}=t+O(t^2)$ and differ by $O(t^q)$. The scaled exterior values depend smoothly on $n,Y/t$, hence differ there by $O(t^{q-1})$. In the moving-frame Maxwell curls the translation speeds start at degree one and their difference is $O(t^{q-1})$. Comparing degree $l-1$ therefore gives
$$
 X_t=r^2\operatorname{curl}(r^{-2}\Pi Z),\qquad
 Z_t=-\operatorname{curl}(\Pi X). \tag{20}
$$
These identities are between homogeneous expressions on $0<r<t$, allowing $1/r$ terms. They follow by scaling $t,r$ together, since a spatial derivative costs one degree. For a tangential vector $V$ one has $\Pi\operatorname{curl}V=n\times(\partial_r+1/r)V$ from the spherical curl. With $J_n V=n\times V$ this gives
$$
 (\Pi X)_t=J_n(\partial_r-1/r)\Pi Z,\qquad
 (\Pi Z)_t=-J_n(\partial_r+1/r)\Pi X .
$$
Polynomial regularity in the first equation gives $\Pi Z(t,0,n)=0$. Differentiating the second in time gives $(\Pi Z)_{tt}=(\partial_r+1/r)(\partial_r-1/r)\Pi Z=(\Pi Z)_{rr}$. Its values on $r=0$ and $r=t$ vanish, so the one-dimensional wave formula gives $\Pi Z=0$. Now $X_t=0$, hence $X=0$ by its cone value, then $Z=0$ by the second equation. Induction proves the assertion. For identical histories it holds at all orders.

The resulting trace difference bound $O(t^q)$ with label derivatives follows by the same scaled integral in §4. For clarity the argument only needs the finite-order estimates. The displacement quotient in that integral now uses the vector $Y$, the crossing point is $(1-|Y/t|^2)/(2(1+\omega\cdot Y/t))$, and changes by $O(t^{q-1})$. On the common interior part the difference in $(E,B)$ starts at degree $q-1$ in the respective polar variables by (20) and the constitutive map. One spatial or temporal derivative weighted by $s$ preserves this estimate, as do the $O(t^{q-1})$ direction changes since the scaled radii divided by $s$ are bounded away from zero. The same estimates hold differentiated in labels using the specified uniform bounds and rescaling the two integration intervals separately. The exterior and homogeneous contributions are as in §4. The Lorenz potentials are fixed by (1), and the added constants in (16) coincide along the same label for the two competitors.

Suppose that the first differing Taylor coefficient among the paths as functions of labels occurs at order $q\ge2$. Use a common leaf parameter. In that parameter the positions differ by $O(s^q)$ with label derivatives, the velocities by $O(s^{q-1})$, and the diagonal potentials pulled to the same label by $O(s^q)$. The configuration derivatives of the potentials evaluated at corresponding labels differ by $O(s^q)$ too, by multiplying label derivatives by the inverse configuration Jacobians. In the differentiated identity of §2 the right sides therefore differ by $O(s^{q-1})$. Integrating with identical initial gradients gives a difference $O(s^q)$ of the canonical momenta along corresponding characteristics. Subtract the vector potentials and use the smooth velocity map to get $O(s^q)$ for the velocity difference. Integration gives $O(s^{q+1})$ for all the path differences, contrary to the choice of $q$ since $c_j'(0)>0$. All jets agree, and time analyticity gives equality of the path germs. Equality of the fields follows as above, then equality of the phase from (2) and the initial value. This proves the sector uniqueness claim and completes Theorem 1.

## 9. Two obstructions for the fixed standard slicing

The following results specify why the topology at a pole matters. They concern existence itself.

**Proposition 5 (leading trace).** Work in the standard slicing with a charged particle, possibly the only one. Suppose $x(t)$ is $C^1$ and $r^2D,r^2H$ have continuous, bounded directional traces jointly at $(t,r)=(0,0)$ in moving polar coordinates, uniformly on the sphere. Then the initial displacement and magnetic intensity profiles determine **at most one** admissible initial velocity. In particular, in a complete constrained data space admitting arbitrary small smooth phase perturbations at fixed sharp fields, the data admitting such solutions have empty interior. This conclusion needs neither axial symmetry nor analyticity.

*Proof.* Denote the homogeneous degree $-2$ extensions of the two traces by $D_0^\circ,H_0^\circ$. They have $\operatorname{div}D_0^\circ=0$ off zero and nonzero flux $4\pi z_0$ by scaling the initial Gauss law. On each fixed annulus in the moving coordinate $z$, scale $t=\epsilon \tau$, $x=x(t)+\epsilon z$ and multiply the fields by $\epsilon^2$. The moving-frame Ampère equation away from the pole for these rescaled fields is
$$
 \partial_\tau D^\epsilon
  =\operatorname{curl}_z(H^\epsilon-\dot x(\epsilon\tau)\times D^\epsilon).
$$
The left side tends to zero distributionally since the scaled profiles converge to time-independent limits, on any compact positive $\tau$ interval. Thus
$$
 \operatorname{curl}(H_0^\circ-v_0\times D_0^\circ)=0 .
$$
This scaling argument is related to the annular cancellation in [PC-389, issue 2766](https://github.com/OpenRSI-Foundation/physics-commons/issues/2766). Here only the curl condition is needed. If two velocities differ by $b$, then $(b\cdot\nabla)D_0^\circ=0$ off zero. If $b\ne0$, the profile is constant along each line parallel to $b$ missing zero, by distributional translation invariance locally and continuity. It tends to zero along those lines by homogeneity and bounded angular trace. This contradicts the flux. But changing the initial phase gradient at the actual label changes the velocity injectively at fixed $A_j$, leaving the actual fields and Gauss constraints fixed. This proves the proposition. $\square$

For example, one may use the topology of uniform convergence of the scaled profiles in translated polar coordinates on compact radial and label sets, smooth convergence away from the poles, continuous potential traces and $C^2$ phase convergence. When the initial $r^2D$ is nonvanishing at the sphere and $B$ has a continuous directional trace, the constitutive formula gives the required $r^2H$ trace under the same spacetime regularity. Proposition 5 does not rule out openness *relative* to the velocity-compatible data manifold.

**Proposition 6 (loss of one derivative on the front).** Even keeping the initial velocities and electromagnetic fields fixed in the example, change only the coefficient of the first scalar addition in (16) from $1$ to $1+\eta$, $\eta\ne0$. On the standard slicing no solution has all the following properties.

* The hypotheses of the differentiated identity of §2, $C^2$ paths and locally $C^1$ fields away from worldlines, **including across** the outgoing cone, hold.
* On the inside $r^2D,B$ extend $C^1$ jointly in time, moving radius and angle to the corner. Continuous Lorenz potentials solve (1) distributionally with the given traces.

This is a first-derivative obstruction. The perturbation can be arbitrarily small and leaves even the leading compatibility in Proposition 5 unchanged.

*Proof.* Consider particle one at the actual initial label. The exterior comparison of §8 forces the static field outside its cone locally. Thus $B$ and its first derivatives vanish on the front. In moving coordinates $B$ has zero degree-zero and degree-one Taylor terms by the $C^1$ corner assumption, since both radial and time derivatives have zero limit along the front. The degree-zero value of $r^2D$ is $n$. Let $X(t,r,n)$ be its linear term and $b$ the initial lab acceleration. The constitutive map of §8 gives $r^2H=o(t+r)$ on the inside. At leading order the moving Ampère equation gives
$$
 \partial_t X=-t\,r^2\operatorname{curl}(b\times n/r^2)
       =(t/r)\,[b-3(b\cdot n)n].
$$
Indeed one can take the difference from the static leading profile, rescale both variables by $\epsilon$ and divide the scaled equation by $\epsilon$ on compact subsets of $0<r<t$. The $C^1$ expansion justifies the limit, including weak spatial derivatives. The left side is independent of $t/r$, so $b=0$.

On the other hand the actual vector potential along this path is $o(t)$. To see this, the homogeneous vector data and initial time derivative vanish near this core, and the exterior vector source in (14) is zero. On the inside the $C^1$ assumption and regular constitutive map give bounded moving time, radial and angular derivatives of $E$. The change to the lab time derivative adds at most $O(t)(1+1/r)$, since the path starts at rest. The angular derivatives of $B$ are $o(1)$ at the corner. Hence $\operatorname{curl}B-\partial_t E=O(1+t/r)+o(1)/r$ uniformly as the corner is approached. Formula (15) and the spherical average bound give $A=O(t^2)+o(t)$. There is no jump measure. At the actual label the initial scalar additions vanish but their configuration gradients do not. The differentiated identity in §2 gives initial canonical momentum derivative $-\eta h$. Since $A=o(t)$ and the initial velocity vanishes, the acceleration is $-\eta h$, a contradiction. $\square$

## 10. Scope, comparisons and verification

1. **What changes physically.** With $a=a^*$ the scalar additions vanish on the entire actual label history. Neighboring histories carry opposite contributions to the two Hamiltonians. Equal clock rates cancel them, whereas the difference of clock rates acts on a configuration derivative. The label-constant potentials are pure gauge for individual Maxwell problems. The allowed simultaneous transformation (66)–(69) uses a single spacetime function, and cannot remove their mixed derivative (3). The two evolutions start with identical gauge data. No external force has been added to (2).
2. **Which equations are tested.** We test the synchronized Hamilton–Jacobi system itself. A further momentum or energy balance law for particle plus field would be a substantial extra restriction. In particular the sketch at Proposition 4.2 of [The Born Legacy](https://arxiv.org/pdf/math-ph/0306076) concerns the standard slicing. We have not invoked an extension of that conservation assertion to arbitrarily synchronized sharp fields. The [related public moving-charge construction for PC-389](https://github.com/OpenRSI-Foundation/physics-commons/issues/2766) uses separated radiation and a momentum law. The [PC-4739 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/12903) treats a different coupling and linearized dynamics. The separation used in §6 is a useful existing idea. A separate [PC-4740 submission, issue 14369](https://github.com/OpenRSI-Foundation/physics-commons/issues/14369) announced analytic prescribed-trajectory existence for a broader class of motions and data. It appeared in the follow-up tracker search after the construction above. We make no priority claim for prescribed-source existence. None of these submissions is used as a theorem. The [near-pole expansion and dynamical condition](https://arxiv.org/pdf/hep-th/9712161) and the [radiation-reaction study cited on the card](https://arxiv.org/pdf/2506.08799) are also different problems. The contribution to PC-4741 is the use of the Lorenz trace to close the sharp system for two clocks on identical data, with the comparison and incompatibility results above. Sections 3–4 give an independent scalar characteristic construction for the particular cores needed here.
3. **What remains.** Theorem 2 rules out a joint affirmative answer on open sets with the described data freedom and regularity. Theorem 1 gives actual solutions for both slicings on a neighborhood in configuration space with global physical-space data. The fixed-slicing obstructions in §9 apply to the indicated regularity classes. They leave open whether local existence, uniqueness and continuous dependence hold on some other open class for a **fixed** slicing. The analytic interior condition for the uniqueness statement is restrictive, although no symmetry is imposed on the competitors. General incoming near-pole perturbations, generic nonaxial motion, solutions simultaneously over all arbitrarily close configurations on a common time interval, and independence under any further data restrictions eliminating the obstruction are not settled. The example is local before any exterior disturbance enters a core. We label the overall result **Partial Result**.
4. **Dependencies and checks.** Beyond elementary calculus and power-series estimates we use the ordinary analytic implicit function theorem, the three-dimensional wave formula and linear energy uniqueness, and the smooth symmetric hyperbolic theorem described in §6. We use no external existence theorem for a moving singular source. The accompanying exact verifier solves finite jets independently in the moving physical radius, imposing the shifted boundary at every order. It checks nonlinear residuals, the first derivatives of the exterior flux at the cone, both Ampère components, Gauss law, total charge, the first moving coefficient, the leading Lorenz vector trace, the null inverse and its weights, and the algebra of (19). These finite checks do not prove convergence, wave regularity, existence, uniqueness or novelty. Those mathematical claims stand or fall with the arguments above.
