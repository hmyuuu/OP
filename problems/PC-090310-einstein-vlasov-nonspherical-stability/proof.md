# No growing nonspherical modes for weakly relativistic isotropic Einstein–Vlasov stars

## Result and scope

**Theorem.** In [PC-90310](https://github.com/OpenRSI-Foundation/physics-commons/issues/2871) one may take

```math
\kappa_{\rm crit}=10^{-4}.
```

The endpoint also works. This is a sufficient bound. For the specified family, in each total angular degree $\ell\ge2$, both parities, the constrained quadratic Hamiltonian is positive definite modulo gauge in the energy completion below. There is no physical $e^{st}$ mode with $`{\rm Re}\,s>0`$. Complex frequencies are allowed throughout.

We use the occupied-space tangent convention allowed in the question. In fact we allow **all** square-integrable distribution variations supported on the occupied set, subject to the coupled linearized constraints. Sections 2–4 specify the weak domain, gauge and matter boundary. Section 8 explains why the whole-space argument includes asymptotically flat outgoing modes, even if the original coordinates have a long gauge tail. We prove a mode theorem. We do not assert nonlinear stability, a time-evolution existence theorem in the completion, or a location for the first instability.

The main estimate comes from $m(a)/a^2$, with $a$ the areal radius. It is a positive supersolution for a degree-one scalar problem with the **relativistic** density derivative. Comparing radial Green kernels gives a factor $3/(2\ell+1)$. The Hamiltonian constraint transfers this gain to the one negative spatial-metric term. The transverse traceless metric and its momentum remain in the energy.

## 1. Background bounds

We set $G=c=1$ and the particle rest mass to one. Suppress the background subscript $\kappa$. Write $N=e^\mu$, $y=\log E_0-\mu$, $W=(1+|v|^2)^{1/2}$ in an orthonormal spatial frame, $`f_0=(1-e^{-y}W)_+`$. Thus $\kappa=y(0)$, and $y=0$ at the surface. The energy density and isotropic pressure are

```math
 \rho=\int W f_0\,dv,\qquad p_*=\tfrac13\int |v|^2 f_0/W\,dv.
```

With $d=(1-2m/a)^{1/2}$, the static metric and equations are

```math
 -N^2dt^2+d^{-2}da^2+a^2 d\Omega^2,\qquad
 m_a=4\pi a^2\rho,\qquad
 \mu_a=\frac{m/a^2+4\pi a p_*}{d^2}. \tag{1}
```

These are the time and radial Einstein equations with $m(0)=0,\ N(\infty)=1$. The background is the regular finite-radius solution in the question. The only density derivative needed is

```math
 V(a)=\rho_y=e^{-y}\int_{W<e^y}W^2\,dv,\qquad -\rho_a=V\mu_a. \tag{2}
```

The integrand defining $\rho$ vanishes on the moving boundary. In particular $\rho$ is nonincreasing. For $`0<b<a`$, $m(b)\ge (b/a)^3 m(a)$. Inside and up to the surface $a_s$,

```math
 m(a)/(2a)\le\int_0^a m(b)b^{-2}\,db\le\kappa .
```

Outside, $m$ is constant. Thus $m/a\le2\kappa,\ 4\pi a^2\rho\le 3m/a\le6\kappa$, and
$\int_0^\infty m(a)a^{-2}da\le 3\kappa$. We have $`N(a_s)=d(a_s)`$, by (1) in vacuum.

Use isotropic Cartesian coordinates $x$, $r=|x|$, with spatial metric $q=\psi^4 I$, $a=r\psi^2,\ da/dr=\psi^2 d,\ \psi(\infty)=1$. This change of radius is global since $r(\log\psi)'=(d-1)/2$ and

```math
 0\le\log\psi=\int_a^\infty \frac{1-d(b)}{2d(b)}\,\frac{db}{b}
 \le\frac{3\kappa}{1-3\kappa}\le4\kappa .
```

Here and below $`0<\kappa\le10^{-4}`$. Useful bounds are

```math
\begin{aligned}
 &d\ge1-3\kappa,\quad 1-4\kappa\le N\le1,\quad 1\le\psi\le1+5\kappa,\\
 &r|\nabla\psi|\le2\kappa,\qquad r|\nabla N|\le10\kappa,\qquad |v|^2\le3\kappa\quad(f_0>0),\\
 &B=N\psi^2,\quad |B-1|\le12\kappa,\quad r|\nabla B|\le16\kappa,\quad
 r|\nabla(N\psi)|\le14\kappa .
\end{aligned}\tag{3}
```

Indeed $N(0)=d(a_s)e^{-\kappa}$, $`rN'=N(m/a+4\pi a^2p_*)/d`$, $`p_*\le\rho`$, and $`|v|^2<e^{2\kappa}-1`$. The metric coefficients have bounded derivatives up to order two on compact sets by regularity and (1)–(2), and their derivatives of orders one and two are $O(r^{-2}),O(r^{-3})$ at infinity.

## 2. Canonical variables and weak equations

Use signature $(-+++)$, shift $\beta$ in $dx^i+\beta^i dt$ and

```math
 K=(\partial_t q-\mathcal L_\beta q)/(2N),\quad
 \pi^{ij}=\frac{\sqrt{\det q}}{16\pi}(K^{ij}-q^{ij}{\rm tr}_q K).
```

Here $\pi^{ij}$ is a density. The background shift, $K$ and $\pi^{ij}$ vanish. Use covariant spatial momenta $p_i$. Then

```math
 W=W_q=(1+q^{ij}p_i p_j)^{1/2},\quad E=NW,\quad
 \mathcal O=\{E<E_0\},\quad dp=\psi^6 dv .
```

The particle Hamiltonian is $`-p_t=NW-\beta^ip_i`$ by the mass shell equation. The invariant particle measure on a time slice is $`dx\,dp`$ (the normal energy in the flux cancels the mass-shell denominator). On $\mathcal O$, $`1/|\partial_E f_0|=E_0`$. All metric derivatives of $W$ hold $p_i$ fixed. Passing from a varying orthonormal frame to these momenta adds to the distribution variation a term bounded on $\mathcal O$ by $C|q^{-1}h||v|^2$ for metric variation $h$. This follows by differentiating the frame in the radial function of $|v|^2$. It preserves finiteness of the norm below.

For lapse and shift smearing $n,b$, put

```math
\begin{aligned}
 C[n,b]={}&\int n\left[
 \frac{16\pi}{\sqrt{\det q}}(\pi^{ij}\pi_{ij}-\tfrac12({\rm tr}_q\pi)^2)
 -\frac{\sqrt{\det q}}{16\pi}R(q)\right] dx\\
 &+\int \pi^{ij}(\mathcal L_b q)_{ij}\,dx+
  \int f(nW_q-b^ip_i)\,dx\,dp .
\end{aligned}\tag{4}
```

In (4) the fields are variable. The gravitational terms follow by taking the Legendre transform of $`N\sqrt{\det q}(R+|K|_q^2-({\rm tr}_q K)^2)/(16\pi)`$ after the spacetime divergence is removed. The shift term comes from $`\partial_tq=2NK+\mathcal L_\beta q`$. The particle term sums the one-particle Hamiltonian. In particular its metric variation gives the spatial stress since $`D W[h]=-h_{ij}p^ip^j/(2W)`$. Variation in lapse and shift gives the two constraints. The field evolution is the canonical pair of variational derivatives in $\pi,q$, with a minus sign for the second. Particle transport is $`\partial_t f=\{NW_q-\beta^ip_i,f\}`$, with $`\{u,v\}=u_xv_p-u_pv_x`$ using contracted indices. These formulas also follow from [Kandrup and O'Neill, §§II–IV](https://doi.org/10.1103/PhysRevD.49.5115) and [Andersson and Korzyński, (5.23)](https://arxiv.org/abs/1910.12152), with the momentum normalization above.

Let $z=(h,P,F)=(\delta q,\delta\pi,\delta f)$. Write $C'[n,b]z$ for the first variation at the static solution, explicitly

```math
 -\frac1{16\pi}\int n\,D(\sqrt{\det q}R)[h]\,dx
 +\int P^{ij}(\mathcal L_bq)_{ij}\,dx
 +\int\big[(nW-b^ip_i)F+n f_0 DW[h]\big]\,dx\,dp . \tag{5}
```

Write $`C^*(n,b)`$ for this covector in $z$. The real symmetric bilinear form $L$ is the Hessian of

```math
 M_{\rm ADM}^{\rm boundary}+C[N,0]
  +E_0\int (f^2/2-f)\,dx\,dp \tag{6}
```

at fixed background lapse. The ADM surface term is linear in spatial metric derivatives in the asymptotic chart. Equivalently compute the Hessian on compact variations and extend the resulting bulk form. The field first variations vanish by staticity. The particle derivative $`E+E_0(f_0-1)`$ vanishes in $\mathcal O$. The added Casimir is invariant under canonical transport, and along a smooth canonical displacement the support crossing makes no additional second-order term. Indeed the layer $|E-E_0|\le C|\epsilon|$ has volume $O(|\epsilon|)$, and both the exterior first derivative there and the displaced density are $O(|\epsilon|)$. The level is regular since $E_p\ne0$ except at $p=0$, where on that level $`N_r>0`$. Thus on accessible tangents the constrained quadratic Hamiltonian is $Q(z)/2$, where $Q(z)=L(z,\bar z)$. Equivalently it follows directly from the following linearization, which only uses a first weak derivative of the cutoff.

With $`\mathcal D u=\{u,E\}`$ and $\eta=(n,b)=(\delta N,\delta\beta)$, set

```math
 A=Lz+C^*\eta,\qquad A_F=E_0 F+N DW[h]+nW-b^ip_i\quad\text{on }\mathcal O.
```

The equations and constraints for a mode are

```math
 \boxed{\quad C'[\cdot]z=0,\qquad s h=A_P,\qquad sP=-A_h,\qquad
  sF=-E_0^{-1}\mathcal D A_F .\quad} \tag{7}
```

Indeed $`\{ \delta(-p_t),f_0\}=-\mathcal D\delta(-p_t)/E_0`$ in the occupied set. To spell out the gravitational equations, define

```math
 \mathcal R^{ij}[n]=\frac{\sqrt{\det q}}{16\pi}
  (n G_q^{ij}-D^iD^jn+q^{ij}\Delta_q n),\qquad
 S_p^{ij}=-p^ip^j/(2W),
```

where $G_q$ is the three-dimensional Einstein tensor, $D_i$ the spatial covariant derivative, and $p^i=q^{ij}p_j$. Integrating the curvature variation in Section 7 twice against the lapse gives

```math
\begin{aligned}
 (A_P)_{ij}&=\frac{32\pi N}{\sqrt{\det q}}
   (P_{ij}-\tfrac12 q_{ij}{\rm tr}_qP)+(\mathcal L_b q)_{ij},\\
 (A_h)^{ij}&=D_q\mathcal R^{ij}[N](h)+\mathcal R^{ij}[n]\\
 &\quad+\int\big[(NF+nf_0)S_p^{ij}+N f_0 D_qS_p^{ij}(h)\big]\,dp .
\end{aligned}
```

Here $D_q$ differentiates the displayed coefficients in the metric direction $h$. In particular the evolution keeps all spatial metric components. The quadratic form for real data is

```math
\begin{aligned}
 Q={}&32\pi\int\frac{N}{\sqrt{\det q}}\left(|P|_q^2-\tfrac12({\rm tr}_qP)^2\right)dx
 -\frac1{16\pi}\int N D^2(\sqrt{\det q}R)[h,h]\,dx\\
 &+E_0\int_{\mathcal O}F^2\,dx\,dp+
  \int_{\mathcal O}N(2F DW[h]+f_0D^2W[h,h])\,dx\,dp .
\end{aligned}\tag{8}
```

We use the Hermitian extension for complex data. All estimates of real symmetric diagonal forms apply to the real and imaginary parts.

## 3. The energy space, matter boundary and gauge

Take the closed kernel of (5) on

```math
 \mathcal Z=\dot H^1(\mathbb R^3;{\rm Sym}^2)\ \oplus\
 L^2(\mathbb R^3;{\rm Sym}^2)\ \oplus\ L^2(\mathcal O,E_0\,dx\,dp). \tag{9}
```

The first space is the completion for the gradient norm, realized in $L^6$. Components are Cartesian. The matter variation is extended by zero. Tests for (5) may be compact smooth or in $\dot H^1$ for each multiplier. Continuity follows by integrating the curvature variation once by parts, (3), the compact particle support and Hardy's inequality
$`\|u/r\|_2\le2\|\nabla u\|_2`$ (integrate ${\rm div}(x/r^2)=1/r^2$). Sections 5–7 give the corresponding bounds for (8). The kernel in (9) is taken in the whole space, with no puncture at the centre and no separate interior or exterior trace prescription. All equations hold in distributions across the star surface. In particular no free jump source is allowed there.

Rotations act on all tensor indices and simultaneously on $x,p$. Take the isotypic subspace for total degree $\ell\ge2$ and either sign of spatial inversion acting on all arguments and indices. These are the usual polar and axial sectors, of parities $(-1)^\ell$ and $(-1)^{\ell+1}$. All operators used here intertwine these actions. A scalar obtained by taking a trace has ordinary degree $\ell$, or is zero. Applying a degree restriction to individual Cartesian tensor components would in general be incorrect.

**Transport domain.** The $L^2$ domain of $\mathcal D$ consists of those $u$ with distributional $\mathcal D u\in L^2(\mathcal O)$. The flow of $E$ is complete on $\mathcal O$, preserves $`dx\,dp`$ by zero divergence and preserves every energy sublevel. It induces a unitary group. For $u,\mathcal D u$ in $L^2$, testing along this flow gives
$`u\circ\Phi_t-u=\int_0^t(\mathcal D u)\circ\Phi_b\,db`$ in $L^2$. This follows first against compact tests transported by the inverse flow, then by density. Hence ${\rm Re}\int \bar u\mathcal D u=0$. Conversely the group derivative gives the distributional one. Smooth cutoffs in $E$ exhausting $\mathcal O$ commute with $\mathcal D$, so extension by zero incurs no boundary term. The weak derivative of the continuous $f_0$ has no surface measure. There is no reflecting wall at $a_s$. In (7) the domain condition is on $A_F$, and follows already from the equation when $A_F,F\in L^2$. In particular for $s\ne0$, $F$ lies in the range of the transport derivative, as expected for accessible modes.

For the connection with smooth generators, the transport graph has a compact smooth core inside $\mathcal O$. After the energy cutoffs just described, mollify in all phase variables with kernels $j_\epsilon$ of sufficiently small support. For the divergence-free $C^1$ transport vector $a$, the commutator is an integral with kernel
$(a(z)-a(z'))\cdot\nabla j_\epsilon(z-z')$ in phase coordinates. On compact sets its $L^2$ operator norm is uniformly bounded by the local Lipschitz bound times $\int |z||\nabla j_1(z)|dz$. It tends to zero on smooth inputs and hence on $L^2$ by density. Thus the matter part of a mode in (7) can also be approximated by $`\{g,f_0\}`$ with smooth interior generators by approximating $A_F/s$ in graph norm. No density assertion for constrained smooth triples is needed for (9).

For completeness, even if one allows an ordinary locally integrable perturbation outside $\overline{\mathcal O}$ with at most polynomial absolute mass growth in spatial balls on every bounded energy band, it vanishes there for a growing mode. In that region $(s+\mathcal D)F=0$. Transport any compact subset backwards by time $t$. Its absolute integral grows by $`e^{t\,{\rm Re}\,s}`$, while its energy stays bounded and its spatial radius grows at most linearly since $|E_p|$ is bounded. The flow is complete on bounded energy bands by (3). Singular extra populations on $E=E_0$ or arbitrary incoming distributions of exponentially increasing absolute mass are outside the tangent problem.

**Gauge action.** For the pullback generated by $e^{st}(\tau\partial_t+X)$, write $G(X,\tau)$ for the data variation. With $D_i$ the spatial covariant derivative, its components and the multiplier changes are

```math
\begin{aligned}
 h_g&=\mathcal L_Xq,\qquad
 k_{ij}=N^{-1}D_{(i}(N^2 D_{j)}\tau),\qquad
 P_g^{ij}=\frac{\sqrt{\det q}}{16\pi}(k^{ij}-q^{ij}{\rm tr}_q k),\\
 F_g&=\{\tau E-X^ip_i,f_0\},\\
 n_g&=X(N)+sN\tau,\qquad b_g=sX-N^2\nabla_q\tau .
\end{aligned}\tag{10}
```

Indeed the spacetime Lie derivative gives $`h_g,n_g,b_g`$, and substituting in the definition of $K$ cancels $s\mathcal L_Xq$. The cotangent lift changes the momentum argument by $`E\partial_i\tau-p_j\partial_i X^j`$, giving the displayed bracket. These are solutions by covariance. At $s=0$ more specifically

```math
 C'[\cdot]G=0,\qquad LG+C^*(X(N),-N^2\nabla_q\tau)=0 . \tag{11}
```

The field components of the second identity follow from stationarity in (7). For the matter component, the stationary pullback still has distribution $`(1-(-p_t)/E_0)_+`$ since it preserves the time generator. Differentiating gives precisely $A_F=0$. Consequently the form $L$ pairs every compact gauge with every constrained datum to zero.

Use the quotient by the closure of compact data gauges in (9). A bounded representative in each class satisfies

```math
 H=\psi^{-4}h=-2u I+t,\qquad {\rm tr}\,t=0,\quad {\rm div}\,t=0,\qquad
 {\rm tr}_qP=0, \tag{12}
```

where the first trace and divergence are Euclidean. Here $t$ denotes a tensor amplitude whenever used in a spatial expression. To see this, use the completion of compact generators of the given angular type for $`\|\nabla^2(X,\tau)\|_2`$. Their gradients are in $L^6$, and $`|X|+|\tau|\le C r^{1/2}\|\nabla^2(X,\tau)\|_2`$ by the Sobolev and Morrey inequalities with the origin as anchor. Values at the origin vanish because a scalar or vector there has only degree zero or one. The map (10) to data is bounded in this norm for fixed background. Indeed products of $\nabla X,\nabla\tau$ with $O(1/r)$ are controlled by Hardy, and $X\nabla^2q$ is in $L^2$ by the anchor estimate and the exterior $O(r^{-3})$ bound. The matter part uses only compact phase space. Thus (11) gives null pairing on the closed gauge space, and (10) still solves the equations locally by passage to the limit.

The trace-free change of $H$ is the flat conformal Killing operator
$`\partial_i X_j+\partial_j X_i-\frac23\delta_{ij}{\rm div}X`$. Its divergence is
$\mathcal B X=\Delta X+\frac13\nabla{\rm div}X$. This maps the indicated completion isomorphically onto $L^2$ of that type. The Fourier symbol has singular values $|\xi|^2,|\xi|^2,4|\xi|^2/3$, and the range is dense since a perpendicular $L^2$ function has Fourier support at zero. Angular projection commutes with the operator and preserves smooth compact support. The same proof works for the scalar Laplacian. For the momentum gauge,

```math
 {\rm tr}_q k=N^{-1}{\rm div}_q(N^2\nabla_q\tau)
  =N\psi^{-4}\big(\Delta\tau+2\nabla\log(N\psi)\cdot\nabla\tau\big).
```

After division by the prefactor the error has $L^2$ norm at most $`60\kappa\|\nabla^2\tau\|_2`$ by (3) and Hardy. Inversion by a convergent Neumann series fixes the trace of $P$, since $`{\rm tr}_q P_g=-2\sqrt{\det q}\,{\rm tr}_q k/(16\pi)`$. The two gauge equations are independent. This proves existence, uniqueness and boundedness of the projection to (12), including on the closure, and identifies that slice of the constraint kernel with the completed quotient.

## 4. Mode domain and the zero-energy identity

On the constrained slice (12) one can define the reduced operator by requiring that for some $n,b\in\dot H^1$

```math
 \mathcal J A=(A_P,-A_h,-\mathcal D A_F/E_0)
```

belong to the same constrained slice in (9), with the distributional interpretation above. This triple is its value. In fact the constraints on the output follow whenever it belongs to (9). Comparing the coefficients of $s$ in (7) for (10) gives

```math
 \mathcal J C^*(N\tau,X)=G(X,\tau).
```

For compact generators and real data, skew pairing therefore gives

```math
 C'[N\tau,X]\,\mathcal J A
 =-L(z,G(X,\tau))-C'[n,b]G(X,\tau)=0
```

by (11) and the constraints on $z$. This calculation is distributional. The field tests on the right are compact, and the particle test $N\tau W-X^ip_i$ belongs to the transport domain. The same identity extends complex linearly. The two gauge conditions on the output determine $n,b$ uniquely. We give details also for modes transformed from other gauges, since a generator controlled by its second derivatives need not decay.

Suppose the data of a solution are in (9) and the multipliers are locally $H^1$ with $L^2$ norms on balls of radius $R$ bounded by $O(R^2)$ for large $R$. This includes $\dot H^1$ multipliers. Transform to (12). The new multipliers still obey this growth bound by (10), the anchor estimate and $\nabla\tau\in L^6$. We now show they are in $\dot H^1$.

* In $s h=A_P$, the shift contributes $\mathcal L_bq$ and the rest is an $L^2$ multiple of $P$ with bounded coefficients. Taking flat divergence of the trace-free part after division by $\psi^4$ gives $\mathcal B b$ equal to a divergence of an $L^2$ tensor. There is a unique $\dot H^1$ solution by the symbol estimate. The difference is a tempered homogeneous-equation solution supported in Fourier space at zero, hence a polynomial. The growth bound leaves only a constant vector, absent in this angular type.
* In $sP=-A_h$, test the trace with $h_{\rm test}=q\phi$. The shift makes no contribution since the background momentum is zero. The lapse term from (5) is

```math
 C'[n,0](q\phi,0,0)
   =\frac1{8\pi}\int\sqrt{\det q}\,\phi
  \big[\Delta_q n-4\pi(\rho+3p_*)n\big]\,dx . \tag{13}
```

Indeed $`D(\sqrt{\det q}R)[q\phi]=\sqrt{\det q}(R\phi/2-2\Delta_q\phi)`$, $R=16\pi\rho$ and the integrated $DW$ term is $`-3\sqrt{\det q}\,p_*\phi/2`$. The other terms define a bounded functional on $\dot H^1$ by (8) and the bounds below. Thus (13) gives a unique $\dot H^1$ solution by coercivity of its negative and compact support of the bounded potential.

For the second uniqueness assertion with growth, the difference $w$ satisfies
$`{\rm div}(\psi^2\nabla w)=Jw,\ J=4\pi\psi^6(\rho+3p_*)\ge0`$. Put
$`I(R)=\int_{|x|<R}(\psi^2|\nabla w|^2+J|w|^2)\,dx`$.
Testing with a squared cutoff times $\bar w$, equal to $\bar w$ on the ball and vanishing beyond $2R$, gives $`I(R)\le C R^{-2}\|w\|_{L^2(B_{2R})}^2=O(R^2)`$ by absorption of the cross term. But for almost every $R$,

```math
 I(R)=\psi^2 R^2{\rm Re}\int_{S^2}\bar w w_r\,d\Omega,\qquad
 I'(R)\ge 2\sqrt{6}\,I(R)/R .
```

The latter uses angular energy at least $6\int |w|^2d\Omega$ and Cauchy–Schwarz. The flux identity follows by radial cutoff approximation. Any positive $I$ would grow at least as $R^{2\sqrt6}$. Thus $w=0$. The same multiplier equations apply to the reduced operator with the output in place of $s z$. They bound the multiplier norms by the input norm, so the operator is closed by taking distributional limits of convergent graph pairs.

This growth argument also checks the gauge quotient in Section 3. If a locally $H^2$ decaying spacetime generator has data in (9), subtract the completed generators solving its two gauge equations. The spatial difference solves $\mathcal B X=0$ and is zero by the polynomial argument. The temporal difference satisfies ${\rm div}(\psi^2 N^2\nabla\tau)=0$. Its ball norms are $O(R^2)$, so the same flux argument with coefficient $\psi^2 N^2$ and $J=0$ gives zero. Thus these decaying data gauges are already in the closure. Conversely, for a mode whose data vanish on the slice, Section 8 checks decay of the total spacetime generator.

**Every growing mode has $Q=0$.** Now work with the representative (12). We have $A_P\in L^2$ by the shift regularity, so $h\in L^2$ for $s\ne0$. Also $A_h=-sP\in L^2$ as distributions, and $`A_F,\mathcal D A_F\in L^2(\mathcal O)`$. Pair $A$ conjugate-linearly against $s z$. The resulting expression is

```math
 \int (\overline{A_h}\cdot A_P-\overline{A_P}\cdot A_h)\,dx
  -E_0^{-1}\int_{\mathcal O}\overline{A_F}\mathcal D A_F\,dx\,dp.
```

Its real part vanishes by the field cancellation and skew transport. The multiplier part of the original pairing is zero by (5) tested with $\bar n,\bar b$. The field duality agrees with integration since $h\in H^1$, by compact approximation in that norm. Hence

```math
  ({\rm Re}\,s)Q(z)=0 . \tag{14}
```

This argument uses neither a spectral continuation assumption nor a global evolution theorem. It integrates over the full exterior as well as the star.

## 5. A relativistic angular estimate

Let $`z_1=m/a^2>0`$ for $`a>0`$, and define the radial operator

```math
 D_j=-\partial_a^2-2a^{-1}\partial_a+j(j+1)a^{-2}.
```

Equations (1)–(2) give the exact inequality

```math
 z_1'=4\pi\rho-2z_1/a,\qquad
 D_1z_1=-4\pi\rho_a=4\pi V\mu_a\ \ge\ 4\pi V z_1 . \tag{15}
```

The regular decaying inverse kernel with respect to $b^2db$ is

```math
 G_j(a,b)=\frac{\min(a,b)^j}{(2j+1)\max(a,b)^{j+1}} .
```

The two radial powers solve the homogeneous equation and the jump of $`-a^2\partial_aG_j`$ is one. Since $z_1=O(a)$ at zero and $O(a^{-2})$ at infinity, (15) implies $`G_1(4\pi Vz_1)\le z_1`$. For $j\ge1$ we have $`G_j\le c_j G_1,\ c_j=3/(2j+1)`$. Therefore $`w_j=G_j(4\pi V z_1)>0`$ on $`a>0`$ satisfies $`w_j\le c_j z_1`$ and $`D_jw_j\ge 4\pi V w_j/c_j`$. For compact tests away from zero, integration by parts gives

```math
 \int_0^\infty\!\left(a^2|g'|^2+j(j+1)|g|^2-a^2\frac{D_jw_j}{w_j}|g|^2\right)da
  =\int_0^\infty a^2 w_j^2|(g/w_j)'|^2da\ \ge0.
```

Consequently, for a degree $j$ scalar in areal Euclidean coordinates,

```math
  \int 4\pi V |g|^2\,a^2da\,d\Omega
  \le c_j \int |\nabla_a g|^2\,a^2da\,d\Omega . \tag{16}
```

Here $\nabla_a$ means the flat gradient with radius $a$. For arbitrary scalar components one can always apply the $j=1$ radial inequality separately on each ray and use Hardy for the extra $2/a^2$ term, yielding (16) with constant 9. The estimates extend by density, since cutting off a smooth test near the point zero costs vanishing gradient norm.

In the actual momentum and space coordinates define

```math
  \mathcal V(x)=\int_{\mathcal O_x} W^2/E_0\,dp=\psi^6 V/N .
```

The measure $`\mathcal V dx=V a^2 da\,d\Omega/(Nd)`$, and the flat areal Dirichlet integral becomes
$`\int[(\psi^2/d)r^2|g_r|^2+\psi^2 d|\nabla_{S^2}g|^2]dr\,d\Omega`$.
Thus the factor multiplying either constant in (16) is at most

```math
  \Lambda=\frac{(1+5\kappa)^2}{(1-4\kappa)(1-3\kappa)^2}.
```

Since $3\Lambda/5\le (39/50)^2,\ 9\Lambda\le10$, we get

```math
 \int 4\pi\mathcal V |u|^2dx\le(39/50)^2\|\nabla u\|_2^2,\qquad
 \int 4\pi\mathcal V |H|^2dx\le10\|\nabla H\|_2^2 . \tag{17}
```

Only the first bound uses degree at least two. This distinction matters for a tensor in the quadrupole sector.

## 6. Controlling the negative direction by the constraint

Use the nonnegative quantities

```math
 U=\frac{\|\nabla u\|_2}{\sqrt{4\pi}},\quad
 T=\frac{\|\nabla t\|_2}{\sqrt{32\pi}},\quad
 D=\frac{\|\nabla H\|_2}{\sqrt{4\pi}},\quad
 A_0=\left(E_0\int_{\mathcal O}|F|^2dx\,dp\right)^{1/2}.
```

In (12), $D^2=12U^2+8T^2$. In metric differentiations put $q=\psi^4 g$ with fixed $\psi$ and vary $g$ from $I$ in direction $H$. Write $`M(g)=\sqrt{\det g}\,g^{-1}`$ and $S(g)=\sqrt{\det g}R(g)$. The conformal curvature identity gives, modulo boundary terms fixed under compact variations,

```math
 \int n\sqrt{\det q}R(q)\,dx
   =\int n\psi^2 S(g)\,dx+8\int M^{ij}(g)\partial_i(n\psi)\partial_j\psi\,dx . \tag{18}
```

Indeed substituting

```math
 \Gamma(q)^k_{ij}-\Gamma(g)^k_{ij}=
 2(\delta_i^k\partial_j\log\psi+\delta_j^k\partial_i\log\psi-g_{ij}\partial^k_g\log\psi)
```

in the curvature gives $R(q)=\psi^{-4}(R(g)-8\psi^{-1}\Delta_g\psi)$.
At $I$,

```math
 S'[H]=\partial_i\partial_j H_{ij}-\Delta{\rm tr}H=4\Delta u,\qquad
 M'[H]=({\rm tr}H)I/2-H,\quad |M'[H]|\le |H| .
```

All pointwise array norms here are Euclidean Frobenius norms. The last estimate follows by splitting off the trace. For the particles,

```math
 DW[h]=-\frac{v^THv}{2W},\quad |DW[h]|\le\tfrac32\kappa W|H|,\qquad
 D^2W[h,h]=\frac{|Hv|^2}{W}-\frac{(v^THv)^2}{4W^3}\ge0 \tag{19}
```

for real directions, by differentiating the inverse metric.

Test (5) with $n=\bar u/\psi^2,\ b=0$. The first term of (18) contributes $U^2$ after multiplication by $-1/(16\pi)$. Bound the other terms in absolute value as follows.

* The $WF$ term is at most $(39/50)UA_0$ by (17), $\psi\ge1$ and Cauchy–Schwarz.
* The second term of (18) costs at most

```math
 \frac{2\kappa}{2\pi}\|H/r\|_2\|\nabla(u/\psi)\|_2
  \le8\kappa(1+4\kappa)DU
```

by Hardy and (3).
* The $f_0DW$ term costs at most $36\kappa^2 DU$. Indeed $`\int f_0 W\,dp=\psi^6\rho`$, $4\pi r^2\psi^4\rho\le6\kappa$, and one uses (19) and Hardy on both factors.

It follows, also if $U=0$, that

```math
 U\le (39/50)A_0+9\kappa D
 \ \Longrightarrow\ U\le(79/100)A_0+(3/1000)T
 \ \Longrightarrow\ U^2\le (16/25)A_0^2+T^2/100 . \tag{20}
```

Use $D\le4U+3T$ and weighted Cauchy–Schwarz. The scalar constraint alone suffices for this bound. The momentum constraint is still imposed, in particular in (14).

## 7. Metric Hessian and coercivity

Here we give the constants in the comparison with the flat field energy. For a real test $H$ write $`v_j^H=\partial_i H_{ij},\ \sigma={\rm tr}H`$. The linearized Euclidean Einstein tensor is

```math
 G'_{ij}=\tfrac12(\partial_i v_j^H+\partial_j v_i^H-\Delta H_{ij}
  -\partial_i\partial_j\sigma-\delta_{ij}(\partial_k v_k^H-\Delta\sigma)).
```

The first variation of $S$ is

```math
 S'_g[H]=-\sqrt{\det g}\,G^{ij}(g)H_{ij}+\partial_k Z^k(g,H),\qquad
 Z^k=\sqrt{\det g}(g^{ka}g^{jb}-g^{kj}g^{ab})\nabla^g_j H_{ab}.
```

This follows from $`\delta R_{ij}=\nabla_k\delta\Gamma^k_{ij}-\nabla_j\delta\Gamma^k_{ik}`$ and the determinant derivative. Hence

```math
 -\int B S''_I[H,H]=\int B H_{ij}G'_{ij}+\int \partial_k B\, Z'^k_I[H,H] . \tag{21}
```

Integrals in this section without displayed measures use $dx$. At $B=1$ integration by parts gives

```math
 \int H_{ij}G'_{ij}
 =\int\left(\tfrac12|\nabla H|^2-|v^H|^2+v^H\cdot\nabla\sigma
  -\tfrac12|\nabla\sigma|^2\right).
```

For (12), $v^H=-2\nabla u,\ \sigma=-6u$, so division by $16\pi$ yields exactly $T^2-U^2$.

For a bound on the error, write $`G'_{ij}=\partial_k L_{kij}`$ where

```math
 2L_{kij}=\delta_{ki}v_j^H+\delta_{kj}v_i^H-\partial_k H_{ij}
  -\delta_{ki}\partial_j\sigma-\delta_{ij}(v_k^H-\partial_k\sigma).
```

Thus $`|L_{kij}|_{\rm array}\le8|\nabla H|`$ by $|v^H|,|\nabla\sigma|\le\sqrt3|\nabla H|$. Also

```math
  |Z'_I[H,H]|\le22 |H||\nabla H|,\qquad
  |M''_I[H,H]|\le8 |H|^2 .
```

For $Z'$, differentiating the determinant contributes at most 3 in these units. Each of the four inverse-metric terms contributes at most $\sqrt3$ by contraction. Differentiating the covariant derivative contributes at most $6\sqrt3$, since $|\Gamma'|\le3|\nabla H|/2$, there are two lower slots and the difference of the two traces has norm at most $2\sqrt3$. For $M''$ the expression is
$(\sigma^2/4-|H|^2/2)I-\sigma H+2H^2$.

Integrate the $B-1$ term of (21) by parts once using $L_{kij}$. The total error from (21) before division by $16\pi$ is at most

```math
 [12\cdot8+2\cdot16(8+22)]\kappa\,\|\nabla H\|_2^2
```

by Hardy and (3). The second term of (18) at $n=N$ adds at most
$`8\cdot8\cdot14\cdot2\cdot4\,\kappa^2\|\nabla H\|_2^2`$.
These formulas give continuous forms on $\dot H^1$ by polarization, so the integrations are valid by density before imposing the gauge conditions. In particular the full curvature part of (8) is bounded below by

```math
  T^2-U^2-270\kappa D^2 . \tag{22}
```

Likewise the first variation in (18) pairs continuously with $\dot H^1$ by (3) and Hardy.

The momentum term in (8) on the trace-free slice is exactly $32\pi\int N\psi^2 |P|^2$. The mixed matter term has absolute value at most $`3\sqrt{10}\kappa A_0 D\le5\kappa(A_0^2+D^2)`$ by (17) and (19). The last term of (19) gives a nonnegative second derivative, bounded in the form by (3), the density bound and Hardy. Combining the estimates,

```math
\begin{aligned}
 Q &\ge 32\pi\int N\psi^2|P|^2+(1-5\kappa)A_0^2+T^2-U^2-275\kappa D^2\\
   &\ge 32\pi\int N\psi^2|P|^2+
  \tfrac18 A_0^2+\tfrac34 T^2 .
\end{aligned}\tag{23}
```

Indeed the coefficients after (20) are at least
$1-5\kappa-(1+3300\kappa)16/25$ and $1-2200\kappa-(1+3300\kappa)/100$.
Equation (20) also controls $U$, and (3) and Hardy give equivalent gradient norms for $H$ and $h$. This proves coercivity on the quotient, uniformly in degree. By (14) every growing mode vanishes on the slice. Its multipliers there vanish by Section 4. Undoing (10) leaves only a spacetime gauge variation.

## 8. Exterior modes and the asymptotic gauge

For ordinary ADM falloff $h,n,b=O(r^{-1})$ with spatial gradients $O(r^{-2})$ and $P=O(r^{-2})$, the conditions used in Section 4 hold directly. Here is a stronger justification which avoids assuming derivative falloff in a particular radiation gauge. Suppose the spacetime amplitude $k_{\alpha\beta}$ is locally $H^1$ and tends to zero at spatial infinity in asymptotically Cartesian components. This includes classical regular modes. For the following reduction it suffices even that the amplitude have polynomial $L^2$ growth on balls. The exterior is vacuum by the tangent convention. All gauge changes in this reduction can be made outside a ball strictly containing the star.

In the vacuum region let $`\bar k^{\,{\rm tr}}=k-\tfrac12 g_4{\rm tr}_{g_4} k`$ denote trace reversal, with $g_4$ the background spacetime metric. Put $`B_\nu(k)=\nabla^\alpha\bar k^{\,{\rm tr}}_{\alpha\nu}`$, using spacetime derivatives and replacing $\partial_t$ by $s$. The identities needed are

```math
 B(\mathcal L_Y g_4)=\Box_{g_4}Y^\flat,\qquad
 B(k)=0,\quad \delta{\rm Ric}(k)=0
   \ \Longrightarrow\ \Box_{g_4}k+2\,{\rm Riem}(g_4)*k=0 .
```

Here the curvature contraction is $R_{\mu\alpha\nu\beta}k^{\alpha\beta}$ in the convention for the wave equation displayed. Only its decay matters. The first formula follows by commuting the two derivatives of $Y$, whose Ricci term vanishes. For the second insert
$`2\delta\Gamma^\alpha_{\mu\nu}=\nabla_\mu k^\alpha_\nu+\nabla_\nu k^\alpha_\mu-\nabla^\alpha k_{\mu\nu}`$
in the Ricci variation. Commuting derivatives leaves the symmetrized derivative of $B$, the wave operator and curvature terms.

We justify solving these equations at the outer end. For fixed $`{\rm Re}\,s>0`$, both wave operators just used, including the lower-order term in the second, are of the form $`P_0+E_s`$ with $P_0=\Delta-s^2$ componentwise. All spatial coefficients of $E_s$ and their derivatives through order two tend to zero by the Schwarzschild metric in isotropic coordinates. Extend the operators to all space by cutting off **only the error** to zero inside a large radius, with the transition on a comparable scale. Denote either extension by $P_s$. Then

```math
  P_s:H^j\longrightarrow H^{j-2},\qquad j=0,1
```

is an isomorphism for sufficiently large cutoff radius. Indeed $`\inf_{\lambda\ge0}|\lambda+s^2|/(1+\lambda)>0`$, so Fourier transformation gives the claim for $P_0$. The error has small operator norm by the product rule and duality, integrating up to two derivatives onto test functions. Use the Neumann series. The same argument works in the weighted spaces defined by $w u\in H^j$ with $w=(1+r^2/L^2)^{-m_0}$ for any fixed $`m_0>0`$ and sufficiently large $L$. Conjugation replaces each derivative by $`\partial_i-\partial_i\log w`$, adding small coefficients with small derivatives. It also works for $w_+=\exp(\epsilon\sqrt{1+r^2})$ for sufficiently small $`\epsilon>0`$ depending on $s$. No uniformity in $s$ is required here.

Choose $m_0$ so $w k\in L^2$ on the end. Solve for a one-form $Y^\flat$ with right hand side $-B(k)$ cut off in the vacuum end and extended by zero, using the weighted $j=1$ inverse for the vector wave operator. This right hand side belongs to weighted $H^{-1}$ by the product rule. The solution is locally $H^2$ there by interior elliptic regularity (the source is locally $L^2$ and the spatial principal part is smooth and uniformly elliptic). Multiply $Y$ by a further radial cutoff to turn it off near the star. Then $`k'=k+\mathcal L_Y g_4`$ is a vacuum solution in the end and satisfies $B(k')=0$ sufficiently far out. It has $wk'\in L^2$ there and is smooth there by ellipticity. The entire construction preserves angular type by equivariance and uniqueness.

Cut $k'$ off to zero inside that last region, keeping it unchanged near infinity. Applying the extended tensor operator gives a smooth compactly supported commutator source. The $w_+$-weighted $j=1$ solution with this source is also a $w$-weighted $j=0$ solution. Uniqueness in the latter space identifies it with the cutoff of $k'$. Thus the spacetime amplitude and its first derivatives in this representative are square integrable on the end, even with an exponential weight. In particular its ADM data and multipliers meet Sections 3–4. There is no surface flux at spatial infinity in (14). This proves the required inclusion without a mode expansion at infinity. For a growing frequency the outgoing dependence $`e^{s(t-r_*)}`$ decays on a slice, whereas incoming $`e^{s(t+r_*)}`$ grows, with $`r_*=a+2M\log(a/(2M)-1)`$, $M=m(a_s)$. The argument excluded all polynomially bounded vacuum ends modulo gauge and so did not need to impose a stronger outgoing condition.

Finally, the total gauge giving a zero physical mode does respect asymptotic time. To see this even if an intermediate generator grew, suppose $`k=\mathcal L_{e^{st}(\tau\partial_t+X)}g_4`$ in amplitude notation, and all its original components are $o(1)$ in asymptotically Cartesian coordinates. Work in the fixed angular type, so angular derivatives of component amplitudes in a spherical frame cost a fixed constant in sphere norms. Write $`X=X_r e_r+X_T`$ in Euclidean unit components. The trace-free angular block of $\psi^{-4}h$ is $1/r$ times the conformal Killing operator on the unit sphere applied to $X_T$. This operator is injective in degrees at least two. Indeed on the gradient and rotated gradient of a scalar harmonic of eigenvalue $\lambda=\ell(\ell+1)$, its divergence is $(2-\lambda)$ times the vector, by commuting sphere derivatives. Hence $X_T=o(r)$. The tangential trace gives $X_r=o(r)$ since the coefficient of $X_r$ is $4/r+8\partial_r\log\psi$. Now (10) gives $\tau=o(1)$ from the lapse and then $X_T=o(1)$ from the tangential shift. The radial metric equation gives $X_r'=o(1)$, and the radial shift gives $`\tau'=\psi^4N^{-2}(sX_r-b_r)`$. Integrating over $[r,r+1]$ shows $X_r=o(1)$, since $X_r$ varies by $o(1)$ there and $s\ne0$. These arguments apply coefficientwise also for locally Sobolev generators. Thus the original decaying solution is an infinitesimal diffeomorphism vanishing at infinity. This completes the theorem.

## 9. Comparison and verification scope

[Hadžić and Rein, §3 and Theorem 5.1](https://arxiv.org/abs/1407.4649) establish the small-redshift approximation and a radial coercivity estimate. [Rein, §§5–8](https://arxiv.org/abs/2305.02098) explains the radial stability and spectral theory. [Andréasson and Martinson, Theorem 1.3](https://arxiv.org/abs/2612.29428) identify certain variational minimizers as static solutions. We use the background equations and do not transfer a radial spectral gap to the radiative sectors.

There are earlier nonspherical analyses beyond the proposal's references. [Ipser and Semenzato (1979)](https://doi.org/10.1086/157045) give an even-parity variational principle and [Semenzato and Ipser (1981)](https://doi.org/10.1086/159078) analyze the odd sector, including the question of onset through zero frequency. The latter's abstract qualifies the stability inference by the possibility of abrupt appearance of modes. This historical comparison is at abstract level. The general Hamiltonian framework in [Kandrup and O'Neill (1994)](https://doi.org/10.1103/PhysRevD.49.5115) and the Newtonian degree-one argument in [Lemou, Méhats and Raphaël, (3.30)–(3.34)](https://arxiv.org/abs/1007.4095) are important antecedents.

The specific steps here are the relativistic supersolution (15) with a quantitative comparison for all higher degrees, its use in the full constraint (20), and the positive estimate (23) with a weak mode and gauge argument. No claim of bibliographic priority is needed. The proof leaves degrees zero and one aside.

The companion Python verifier checks finite algebraic identities and rational inequalities used in the proof, including negative controls. It does not certify the functional analysis, the Einstein–Vlasov formulation or the theorem by formal proof checking. Those steps require mathematical review.
