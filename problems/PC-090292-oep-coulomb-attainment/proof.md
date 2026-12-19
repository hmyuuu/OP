# Continuum exchange-only OEP with a large nuclear charge and three or four electrons

## Result and scope

**Theorem.** Fix a nucleus at the origin, any finite list of other distinct, nonzero nuclear positions and their positive charges, and $N=3$ or $4$. Give the nucleus at the origin charge $Z$. There is a finite $Z_0$, depending on these data, such that for every $`Z>Z_0`$ the infimum in [PC-90292](https://github.com/OpenRSI-Foundation/physics-commons/issues/2865) is attained in the stated class. One can take a potential

```math
 W_Z(x)=v_{\rm nuc}(x)+ Z w_Z(Zx),\qquad
 w_Z\in C_0(\mathbb R^3;\mathbb R),\quad \sup_{Z>Z_0}\|w_Z\|_\infty<\infty .
```

Its first two spatial levels are simple and isolated. The core is doubly occupied and the next spatial orbital has multiplicity of occupation $m=N-2$. The minimizer is global against arbitrary scalar trial potentials, including those with degenerate Fermi levels and arbitrary spinor occupations there. For just one nucleus a radial representing potential can be used.

In fact the proof gives a uniform version. For each fixed bound $Q$ on the sum of all other charges, there exist $`Z_0,L_0<\infty`$ such that the result holds whenever $`Z>Z_0`$ and $`Z|R_j|>L_0`$ for every other nucleus. No lower bound on their *mutual* distances apart from distinctness is needed. The minimizing occupied space is unique up to spin rotations, and the potential is unique modulo constants. The energy also controls orbital distance as in (16) below.

The thresholds are nonexplicit. This gives no conclusion at a particular small charge, for general neutral systems or for $N\ge5$. In particular it does **not** settle the universal question.

[Cancès, Stoltz, Scuseria, Staroverov and Davidson, §§4.1–4.3](https://doi.org/10.5802/msia.2) explain the weak-limit obstruction, give orbital constraints, report existence for a relaxed two-orbital problem and derive a conditional stationarity equation. Their §§2–5 use full spin polarization. The relaxed result they attribute to [Ben-Haj-Yedder, Cancès and Le Bris](https://doi.org/10.57262/die/1356060436) does not supply the required representing potential. See also the [review by Kümmel and Kronik](https://doi.org/10.1103/RevModPhys.80.3) and [catalogue entry 074](https://github.com/jgmcm/problems/blob/main/catalogue/problems/074_exact_exchange_oep_wellposedness.txt). Here we use the orbital identity in a different way. We construct a potential and a multiplier simultaneously, verify the occupation order, then use the multiplier to compare energies even for competitors with no control on their potentials. No basis convergence or general uniqueness statement is intended.

**Structure of the proof.** Two different splittings enter. The physical interaction favors $2s$ over $2p$ on the limiting manifold of determinants (§2). This alone does not order the eigenvalues of the local operator. Sections 3–4 construct the operator, and §7 bounds its splitting by a residual estimate for a linear differential equation. Sections 5–6 use both the physical inequality and the common-potential identity to rule out lower-energy competitors. All norms without subscripts below are $L^2$ norms.

## 1. Scaling, spin and the comparison identity

Put $\epsilon=1/Z$, use the coordinate $Zx$ (again denoted by $x$), and divide energies by $Z^2$. Write

```math
 T=-\Delta/2,\quad H=T-1/|x|,\quad
 B_\epsilon=-\sum_j q_j/|x-ZR_j|,\quad H_e=H+\epsilon B_\epsilon .
```

It suffices to argue along every sequence with $Z\to\infty$, $`\sum_j q_j\le Q`$ and $`\min_j Z|R_j|\to\infty`$ (minimum of the empty list taken as infinity). Failure of a uniform assertion would give a sequence with both large parameters above $n$ by choosing one failure for each $n$. The sum defining $B_\epsilon$ runs over nuclei other than the central one. Orbitals are dilated unitarily, so in these variables the trial potentials still range over the prescribed class.

The scaled energy $E_\epsilon$ is the sum of the $H_e$ expectations plus $\epsilon\mathcal D$, where $\mathcal D$ is the sum over unordered pairs of direct minus exchange Coulomb integrals. Explicitly the contribution from spinors $f,g$ is

```math
 \frac12\iint \frac{|f(x)\otimes g(y)-g(x)\otimes f(y)|^2}{|x-y|}\,dx\,dy .
```

This formula gives nonnegativity and extends the energy polynomially to variations off the orthonormality constraints. Hardy's inequality gives a uniform bound $B_\epsilon:H^1\to L^2$, and $B_\epsilon f\to0$ in $L^2$ for each fixed $f\in H^1$, first by compact support and then by approximation. The Coulomb quartics and their derivatives are continuous on $H^1$, by the same inequality and Cauchy–Schwarz. Use $`J(f)=|x|^{-1}*f`$, $J_u=J(u^2)$, $K=J(uv)$ for real spatial functions.

Every admissible trial space has a real positive normalized ground orbital $U$ occupied in both spins. Indeed the $L^{3/2}+L^\infty$ form perturbation is infinitesimally form bounded by truncation and Sobolev. A real ground eigenfunction can be replaced by its absolute value. For a nonnegative ground state $U$, testing with $\chi^2/(U+\delta)$ bounds $\int\chi^2|\nabla\log(U+\delta)|^2$ independently of $`\delta>0`$, by a constant times $\int |\nabla\chi|^2+\int\chi^2|W-E|$. Poincaré on balls excludes both a positive-measure zero set and a positive-measure set with $`U>c>0`$ in one ball. Thus $`U>0`$ a.e. A sign-changing real ground state would have disjoint positive and negative parts each minimizing the form, which proves simplicity.

The other $m$ orbitals $F_i$ are orthonormal spinors at the second spatial level. Write $e_i$ for coordinate spin vectors. The real function $`Y=m^{-1}\sum_i\mathrm{Re}(e_i^* F_i)`$ satisfies, with the spatial gap $`D'>0`$,

```math
 C(U,Y,D'):=U T Y-Y T U-D' UY=0.                                      \tag{1}
```

This holds after any choices of basis in the occupied outer subspace and of spin coordinates. Pairing with a real bounded Lipschitz $t$ gives

```math
 \langle t,C\rangle=\tfrac12\int (U\nabla Y-Y\nabla U)\cdot\nabla t-D'\int t UY.
```

It follows by testing the form eigenvalue equations against $tU,tY$. It also holds for each real or imaginary component separately. This is the part of the local constraint we will need.

We construct real orthonormal $u,v$ with energies $a,b$ for $h=H_e+\epsilon w$, and write $d=b-a$, $\theta=m/2$. For $`F_i=v e_i`$ the interaction is

```math
 \int J_u u^2 + m\left(2\int J_u v^2-\int K uv\right)
        +(m-1)\int J_v v^2.
```

We seek constants $\alpha,\nu$ and $t\in W^{1,\infty}$ such that $\int tuv=0$ and

```math
\begin{aligned}
 G_1&=(J_u+mJ_v-w-\alpha)u-\theta[(K+\nu)v+(h-a)(tv)]=0,\\
 G_2&=(2J_u+(m-1)J_v-w)v-(K+\nu)u+(h-b)(tu)=0.
\end{aligned} \tag{2}
```

Indeed, to the full spinor energy add

```math
 -2(a+\epsilon\alpha)(\|U\|^2-1)-b\sum_i(\|F_i\|^2-1)
 +2m\epsilon\big(\langle t,C(U,Y,D')\rangle-\nu\langle U,Y\rangle\big).    \tag{3}
```

All additions vanish on competitors. At $u,v e_i,d$ the derivatives in $U$ and in the real diagonal component of each $F_i$ are $`4\epsilon G_1,2\epsilon G_2`$, respectively. Other outer derivatives vanish since the core fills both spins and each outer orbital is in a coordinate spin. The derivative in $D'$ vanishes by the moment condition. For example, the $U$ derivative of $\langle t,C\rangle$ is $t(T-d)v-T(tv)=-(h-a)(tv)$, and the $Y$ derivative is $T(tu)-t(T+d)u=(h-b)(tu)$. In particular (2) makes the augmented functional stationary without imposing any tangent restriction on the spinors.

## 2. Hydrogenic inputs

Use the $L^2$-normalized spatial states $`u_0,s,p_i`$ of $H$, with energies $a_0=-1/2$ and $b_0=-1/8$ for $s,p_i$. Denote their second shell by $S$, the span of the three $p_i$ by $P$, and $`b_0-a_0`$ by $d_0=3/8$. With the angular factor $1/\sqrt{4\pi}$ removed, the radial factors are

```math
 u_0=2e^{-r},\qquad s=(1-r/2)e^{-r/2}/\sqrt2,\qquad
 p=r e^{-r/2}/\sqrt{24},\qquad p_i=p\sqrt3\,x_i/r .
```

Radial products of $s$-waves are thus integrated with $r^2 dr$. These are the standard hydrogen levels. To recall the gap argument, on removing the radial measure the partial wave Hamiltonian is
$`H_l=-\partial_r^2/2+l(l+1)/(2r^2)-1/r`$ with regular boundary at zero. With $`A_l=(\partial_r-(l+1)/r+1/(l+1))/\sqrt2`$, one has $`A_l^*A_l=H_l+1/(2(l+1)^2)`$ and $`A_l A_l^*=H_{l+1}+1/(2(l+1)^2)`$. The first identity follows by form closure on compactly supported tests off zero using Hardy's inequality. The partner has the unique square-integrable boundary behavior at zero. Removing the one-dimensional kernel $r^{l+1}e^{-r/(l+1)}$ passes the remaining spectrum to the partner by polar decomposition. Thus on the complement of $u_0,S$ the lower bound is $-1/18$. The form norm after adding a sufficiently large constant is equivalent to $H^1$.

Here and below radial formulas such as $J_u$ use the physical angular normalization. The operator on an outer electron from the filled core is $`L=2J_{u_0}-u_0 J(u_0\,\cdot)`$. Its compression to $S$ is diagonal with a $p$-minus- $s$ difference

```math
 g=2(59/243-17/81)+16/729-112/6561=464/6561.
```

The other integrals needed are

```math
 (J_{ss},J_{sp},K_{sp},F^0_{pp},F^2_{pp})=(77,83,15,93,45)/512.          \tag{4}
```

Here $J_{ij}$ denotes a direct integral, $K_{sp}$ exchange, and $F^l_{pp}$ the radial integral of $p^2,p^2$ with kernel $`r_<^l/r_>^{l+1}`$. For example expanding $1/|x-y|$ in Legendre polynomials yields angular coefficient $1/3$ for exchange between an $s$ and a $p_i$, multiplying the radial integral of the product with itself for $l=1$. Only degrees 0 and 2 contribute to products of two $p$'s. Exact integration rules are given in §7.

We need a **strict shell inequality**. With $u_0$ filled, the interaction on any orthonormal $m$ outer spinors in $S\otimes\mathbb C^2$ exceeds or equals the value for $s e_i$ plus

```math
 \kappa\sum_i\|\Pi_P F_i\|^2,\qquad
 \kappa=g-9/512-15/512>23/1000.                                      \tag{5}
```

For $m=1$ use $g$ alone. For $m=2$ take a singular value decomposition of the projection to $s\otimes\mathbb C^2$, so the spinors have the form $`c_i s e_i+h_i Q_i`$, $`c_i,h_i\ge0`$, $`c_i^2+h_i^2=1`$, with orthonormal $Q_i\in P\otimes\mathbb C^2$ (complete unused vectors arbitrarily). In the normalized wedge, the components with 0, 1 and 2 $p$'s have squared norms $`c_1^2 c_2^2,c_1^2 h_2^2+c_2^2 h_1^2,h_1^2 h_2^2`$. The odd component decouples by parity and has Coulomb lower bound $`J_{sp}-K_{sp}`$, since on that block exchange acts by swapping spin indices times $K_{sp}$. The two- $p$ block has lower bound $`F^0_{pp}-F^2_{pp}/2`$, since the angular multiplication by the second Legendre polynomial is at least $-1/2$ before compression. These bounds are at least $J_{ss}-9/512$ and $J_{ss}-18/512$. The matrix element from $`s e_1\wedge s e_2`$ to $`Q_1\wedge Q_2`$ is at most $K_{sp}$ in modulus. In real $p_i$ coordinates it is $K_{sp}$ times the sum over $i$ of the two-by-two spin determinants of their coefficients, bounded by Cauchy–Schwarz. The cross term thus costs at most $`K_{sp}(h_1^2+h_2^2)`$. Adding the core gives (5).

## 3. Solving for a potential from an eigenpair

We first give a map from eigenpairs to a new potential. Its input operator is

```math
 h=H+\epsilon(B_\epsilon+f),\qquad f\in C_0,\quad \|f\|_\infty\le C ,
```

where the fixed bound can be arbitrarily large if $\epsilon$ is small enough. We also admit $\epsilon=0$, omitting the perturbation. Take normalized real eigenfunctions $u,v$ with $u$ the positive ground state and $v$ close to $s$, with eigenvalues $a,b$ close to $`a_0,b_0`$. For precision, the families used below have

```math
 \|u-u_0\|_{H^2}+\|v-v_c\|_{H^2}+|a-a_0|+|b-b_0|=O(\epsilon),\qquad
 v_c=\frac{s+\sum_j c_j p_j}{\sqrt{1+|c|^2}},\qquad |c|\le\delta,          \tag{6}
```

with $\delta$ sufficiently small. The second spatial level need not yet be selected. In (2) use this input $h$ and regard $w$ as the unknown output.

Set

```math
 D=u^2+\theta v^2,\qquad M=u^2-\theta v^2,\qquad
 \mathcal L t=-\tfrac12\mathrm{div}(D\nabla t)-d M t .
```

Taking $`uG_2-vG_1`$ eliminates $w$. Taking $`uG_1+\theta vG_2`$ eliminates $\Delta t$. The determinant of this change of equations is $-D$ in the order $`uG_2-vG_1,uG_1+\theta vG_2`$. Thus where $`D>0`$ the equations are equivalent to

```math
 \mathcal L t=KM-(J_u-J_v)uv+\nu M-\alpha uv,                              \tag{7}
```

```math
 w=\frac{(J_u+mJ_v-\alpha)u^2+\theta(2J_u+(m-1)J_v)v^2
       -2\theta(K+\nu+d t)uv+\theta(u\nabla v-v\nabla u)\cdot\nabla t}{D}.   \tag{8}
```

All formulas for $w$ below use its continuous representative. Adding a constant $k$ to $t$ and subtracting $dk$ from $\nu$ changes neither equation (2) nor $w$.

### Regularity and tails of the inputs

Here are details ensuring uniformity even at the other nuclei. Put
$`F=-\sum_j z_j \chi(|x-X_j|)|x-X_j|`$ including the origin with $z_0=1$, and $`z_j=\epsilon q_j`$, $`X_j=ZR_j`$ otherwise. Use a fixed smooth cutoff equal to one near zero and zero past radius one. For $\psi=u,v$, the function $e^{-F}\psi$ solves an equation with principal part $-\Delta/2$, drift $-\nabla F$ and bounded zero order coefficient

```math
 -1/r+\epsilon(B_\epsilon+f)-E-\Delta F/2-|\nabla F|^2/2 .
```

The singular terms cancel. Uniform estimates for the remaining coefficients follow by summing the individual bounds times $z_j$, even for overlapping cutoffs. The Laplacian of each cut-off distance is the sum of the cutoff times $2/|x-X_j|$ and a uniformly bounded term. Standard interior elliptic estimates give uniform local $C^{1,\beta}$ bounds for the transformed functions for some $`\beta>0`$ on unit balls, controlled by their $L^2$ norms on enlarged balls. Indeed one first uses the local energy estimate, then interior $W^{2,2}$, then $W^{2,6}$ and Sobolev embedding. Interior Harnack for positive solutions with bounded lower order coefficients gives a uniform log-gradient bound on smaller balls of positivity with a fixed collar. These estimates apply to $u$ everywhere. By (6), on every fixed ball $u$ stays bounded below for small $\epsilon$.

Choose a fixed large $R$ so on $r\ge R$ the zero order coefficient above for either eigenvalue is uniformly positive, since $F$ and its derivatives there apart from the canceled singularities are $O(\epsilon)$. For $u$ it is close to $1/2$ and for $v$ close to $1/8$, with errors bounded by $1/R+O(\epsilon)$. The boundary values at $R$ of $e^{-F}u$ and $-e^{-F}v$ are strictly positive uniformly by (6), taking $\delta$ small. By comparison on the exterior, $`v<0`$ there, and for fixed positive constants

```math
 u\le C_1 e^{-0.8r},\qquad C_2 e^{-0.65r}\le -v\le C_3 e^{-0.35r}.
```

Indeed the three exponential barriers for the transformed equations have leading coefficient $-k^2/2+k/r+O(\epsilon)$ plus the zero order coefficient, with the respective signs $+,-,+$. Compare with multiples matching the boundary bounds and use decay at infinity from $H^2$. Thus on the exterior both orbitals have bounded log-gradients, and $u/|v|$ tends uniformly to zero exponentially. In particular $\nabla\log\sqrt D$ is bounded globally and $M/D$ tends uniformly to $-1$. The coefficients $u/\sqrt D,v/\sqrt D$ are bounded Lipschitz. The vector $(u\nabla v-v\nabla u)/D$ is locally uniformly Hölder because the common factor $e^F$ cancels, and it decays uniformly at infinity. For converging $c$ and $\epsilon\to0$ these ratios and the log-gradient converge locally (the last in essential supremum), by (6) and the transformed interior estimates. The same conclusions hold at fixed $\epsilon$ under continuous changes of $f$ and the eigenpair in the indicated norms.

### Inverting the multiplier equation

Use the Hilbert space $`\sqrt D\,t\in H^1`$, equivalently $`\int D(t^2+|\nabla t|^2)<\infty`$ by the log-gradient bound. Require

```math
 \int tuv=0,\qquad \int tM=0,\qquad
 \int tD=0\quad\text{only when }m=2.                                   \tag{9}
```

For $m=1$ the second condition fixes the additive freedom. For $m=2$ the third does so. The conditions are independent, as is seen on dividing by $u^2$ and using the nonconstant continuous ratio $v/u$.

On this subspace the quadratic form of $\mathcal L$ is uniformly coercive for small $\delta,\epsilon$. We give the details. At $u_0,s$, using form multiplication and the eigenvalue equations gives

```math
 Q(t)=\tfrac12\int D|\nabla t|^2-d\int M t^2
 =\langle tu,(h-b)tu\rangle+\theta\langle tv,(h-a)tv\rangle .             \tag{10}
```

The identity holds also at the perturbed inputs. For compact smooth $t$ integrate by parts against the eigenfunction equations tested with $t^2u,t^2v$. For the extension, cut off first, then approximate on compact sets where $D$ is bounded above and below. The maps $t\mapsto tu,tv$ into $H^1$ are continuous since $u/\sqrt D,v/\sqrt D$ are bounded Lipschitz. Here $tu\perp v$, $tv\perp u$, and writing $y=\langle tv,v\rangle$ gives $\langle tu,u\rangle=\theta y$. For $m=2$ both vanish. The contributions in $u$ for $tu$ and in $v$ for $tv$ sum to $d\theta(1-\theta)y^2$. At hydrogen all other terms are nonnegative. Zero requires $tv=0$ by the first spectral gap and (9), hence $t=0$ as $s$ is nonzero a.e. At the hydrogen pair in the **radial** subspace there is the explicit stronger inequality

```math
 Q(t)\ge (5/72)\int Dt^2,                                               \tag{11}
```

since the $p$ states are absent, the gap above the second shell is $5/72$, and for $\theta=1/2$ the ratio for the $y$ terms is $d_0(1-\theta)/(1+\theta)=1/8$.

For full coercivity, if it failed arbitrarily close to the hydrogen pair, take $\epsilon,\delta\to0$ and $t_n$ satisfying (9) with $`\int D_n t_n^2=1`$ and $`\limsup Q_n(t_n)\le0`$. This normalization suffices since the gradient term is controlled by $`Q_n+d_n\int D_n t_n^2`$. Then $`\xi_n=\sqrt{D_n}t_n`$ is bounded in $H^1$. Its weak limit satisfies the transformed moments by strong $L^2$ convergence of the coefficients, from (6) and the tails. In these coordinates the form is

```math
 \tfrac12\|\nabla\xi_n-\xi_n\nabla\log\sqrt{D_n}\|_2^2
     - d_n\int (M_n/D_n)\xi_n^2.
```

Local compactness, local coefficient convergence and uniform exterior positivity give a lower bound on its liminf by the limiting form plus $`d_0(1-\|\xi\|^2)/2`$ (restrict first to a ball and use the exterior bound, then enlarge the ball). Strict positivity on nonzero vectors contradicts the assumed sequence. This also proves the needed uniformity when $C$ in the input bound is chosen later, provided the perturbations and the errors in (6) are sufficiently small.

Solve the form equation with source $`KM-(J_u-J_v)uv`$ on (9) by Lax–Milgram. The missing equations introduce the multipliers $\nu,-\alpha$ in (7) and, for $m=2$, possibly one times $D$. The latter is zero by testing with 1, since $\int M=0$, $\int tM=0$ and $`\int KM=\int(J_u-J_v)uv`$ then. The coefficients are uniformly bounded by testing against fixed compact smooth functions with independent moments at hydrogen. The divided source is bounded by the uniform Coulomb estimates. Thus $`\|\sqrt D\,t\|_{H^1},|\nu|,|\alpha|`$ are uniformly bounded.

Dividing (7) by $D$ gives a Laplace equation with bounded drift $-\nabla\log\sqrt D$ in the operator $-\Delta/2-\nabla\log\sqrt D\cdot\nabla$, bounded zero order term and bounded right side. The same interior estimates as above give uniform local $C^{1,\beta}$ bounds on every fixed ball. On the exterior the zero order term $-dM/D$ is uniformly positive. Large positive and negative constants bound $t$ there by comparison. In the weighted weak equation use the positive part above the upper constant and the negative part below the lower one, with zero trace at the inner boundary. These are allowed by weighted integrability and cutoff approximation. Interior estimates now give uniform global bounds for $t,\nabla t$.

Consequently (8) produces a bounded subset of $C_0$ with compact closure. Indeed the Coulomb potentials are locally equicontinuous and uniformly vanish at infinity by the density bounds and exponential decay (split the kernel at a small radius for equicontinuity). All remaining terms at infinity contain $u/\sqrt D$ or the decaying vector above. Local compactness follows from the Hölder estimates, including cancellation of the cusp factor. The map is continuous under the convergences specified above. To see this, take local limits of $t,\nabla t$ and limits of the multipliers, pass to (7),(9) by the local bounds and tails, and use uniqueness on (9). In particular the outputs converge uniformly to the corresponding hydrogen output $w(c)$ whenever $\epsilon\to0$ and the input parameters tend to $c$. At $c=0$ it and the normalized multiplier are radial by uniqueness.

## 4. A fixed point with the correct occupation

We use a finite-dimensional adjustment to avoid dividing by a vanishing gap within the second shell. Pick real smooth compactly supported $\eta_j$ with $`\langle p_i,\eta_j s\rangle=\delta_{ij}`$, for instance normalized $x_j$ times the same nonnegative radial bump supported in $`0<r<1`$. For $|c|\le\delta$ put $`q_i(c)=p_i-c_i s`$, a basis of $S\cap v_c^\perp$. Let $`\mathsf A(c)_{ij}=\langle q_i(c),\eta_j v_c\rangle`$. It is invertible near zero.

Given $w$ in a fixed bounded ball of real $C_0$, we can choose bounded continuous parameters $\lambda=\lambda_\epsilon(w,c)\in\mathbb R^3$ (continuous in the inputs for fixed $\epsilon$) such that

```math
 h=H+\epsilon(B_\epsilon+w+\lambda\cdot\eta)
```

has an eigenvector with second-shell projection a positive multiple of $v_c$. In fact, seek the unnormalized vector $v_c+z$, $z\perp S$, and energy $b_0+\epsilon\mu$. Set $A=B_\epsilon+w+\lambda\cdot\eta$. The equations are

```math
 z=-\epsilon (H-b_0)^{-1}_{S^\perp}\Pi_{S^\perp}(A-\mu)(v_c+z),\quad
 \mu=\langle v_c,A(v_c+z)\rangle,\quad
 0=\langle q_i(c),A(v_c+z)\rangle .                                     \tag{12}
```

For bounded parameters the first is a contraction on $H^2\cap S^\perp$, since the reduced inverse maps $L^2$ boundedly there (Hardy and the spectral gap). Its solution and derivatives in $\mu,\lambda$ are $O(\epsilon)$. The other equations after substitution are a uniformly invertible affine system in $\lambda,\mu$ plus a perturbation $O(\epsilon)$ in value and derivative on bounded balls. Indeed the diagonal blocks after ordering the last equations first are $\mathsf A(c)$ and 1. Their unperturbed solutions are uniformly bounded. Applying the inverse affine system as a fixed point equation on a unit ball around these solutions proves existence and continuity. In particular

```math
 -\mathsf A(c)\lambda_\epsilon(w,c)
   =(\langle q_i(c),(B_\epsilon+w)v_c\rangle)_i+O(\epsilon).               \tag{13}
```

All bounds use $`\|B_\epsilon\|_{H^1\to L^2}\le 2Q`$, without derivative estimates in the nuclear positions. The normalized vector and the ground state satisfy (6). For the latter one can use the same complement equation with a one-dimensional shell. More generally a resolvent Neumann series on fixed small circles about $`a_0,b_0`$ gives spectral clusters of ranks 1 and 4, since the perturbation is $O(\epsilon):H^2\to L^2$. The uniform form bound and min-max exclude additional lower spectrum. The essential threshold is zero by relative compactness of decaying bounded terms and Coulomb potentials (truncate the singularity using $H^2\hookrightarrow L^\infty$ and local $L^2$ integrability).

Let $\mathcal F_\epsilon(w,c)$ be (8) for this adjusted pair. By §3 it maps into a fixed ball of $C_0$ for all small $\epsilon$. More explicitly the bounds there depend only on smallness of $`\epsilon\|f\|_\infty`$, the small errors in (6), and the bound on total satellite charge. Take the input ball larger than that output bound and then decrease $\epsilon$ for (12) and §3. This gives a continuous compact map with
$\mathcal F_\epsilon(w,c)-w(c)\to0$ uniformly over the inputs, by the sequential statement at the end of §3 and compactness of the $c$ ball.

The sign needed to adjust $c$ follows from (2) at hydrogen. Projection of $G_2=0$ on $q_i(c)$ gives

```math
 R_i(c):=\langle q_i(c),w(c)v_c\rangle
 =\langle q_i(c),(L+(m-1)J_{v_c})v_c\rangle .
```

Here $h=H$, so the term $`(h-b_0)(tu_0)`$ drops out. This is a smooth expression with $R(0)=0$ and

```math
 R'(0)=[g+(m-1)(J_{sp}-J_{ss}+2K_{sp})]\,I>0.
```

The derivative uses $`\partial_{c_i}v_c|_0=p_i`$ and (4). Decrease $\delta$ so $c\cdot R(c)\ge g|c|^2/2$. Apply Schauder's fixed point theorem to the product of the two closed balls with map

```math
 (w,c)\ \longmapsto\
 \left(\widehat w,\ \mathrm{proj}_{|\,\cdot\,|\le\delta}
  \big[c+\mathsf A(c)\lambda_\epsilon(\widehat w,c)\big]\right),
 \qquad \widehat w=\mathcal F_\epsilon(w,c) .
```

By (13), the vector added to $c$ converges uniformly to $-R(c)$ since $B_\epsilon$ tends to zero on the fixed shell. It has strictly negative dot product with $c$ at the boundary. A fixed point therefore lies in the interior in $c$, and has $\lambda=0$. All such fixed points have $c\to0$, $w\to w(0)$ as $\epsilon\to0$. This constructs (2) for the actual $h=H_e+\epsilon w$. In the atomic case one may instead restrict the map to radial $w$ and $c=0$. Then $\lambda=0$ by (12) and radial symmetry, and the output remains radial.

It remains essential to verify that $v$ has the lowest energy in the second cluster. For each of its eigenvectors the component outside $S$ is $O(\epsilon)$ in $H^2$ by the complement equation, and the rescaled shifts $(E-b_0)/\epsilon$ converge as a multiset to the spectrum of the compression of $w(0)$ to $S$. Indeed project the equations onto $S$ and pass to a converging subsequence of the projected orthonormal basis, using $`B_\epsilon|_S\to0`$. Here $(E-b_0)/\epsilon$ is bounded directly by projection since the eigenvectors have bounded $H^2$ norms (use the eigenvalue equation, Hardy and interpolation). The limiting matrix is radial. In §7 we prove

```math
 \langle p_i,w(0)p_i\rangle-\langle s,w(0)s\rangle>0.06                  \tag{14}
```

for both $m$. Thus the vector tending to $s$ is the unique lowest spatial state in this cluster for sufficiently small $\epsilon$. The constructed orbitals are admissible, with negative isolated levels, and

```math
 (b-b_0)/\epsilon\to\langle s,w(0)s\rangle
    =\langle s,Ls\rangle+(m-1)J_{ss}=:\ell .                            \tag{15}
```

The equality follows from $G_2=0$ at hydrogen paired with $s$.

## 5. Localization of competitors near the minimum

We prove a quantitative comparison. For an arbitrary admissible competitor write $U,F_i,D'$ as in §1. Align the outer basis so the matrix of overlaps with $v e_i$ is positive semidefinite Hermitian for $m=2$, by polar decomposition. For $m=1$ rotate the spin overlap vector with $v$ to a nonnegative multiple of $e_1$. These operations preserve energy and admissibility. Set

```math
 X=U-u,\qquad Y_i=F_i-v e_i,\qquad
 \tau^2=\|X\|_{H^1}^2+\sum_i\|Y_i\|_{H^1}^2 .
```

We claim for some fixed $`\eta>0`$ and all sufficiently large parameters that

```math
 E_\epsilon(U,F_i)-E_\epsilon(u,v e_i)\ \ge\ \eta\epsilon\tau^2 .         \tag{16}
```

The orbitals and norms here are in scaled coordinates. If this failed, take parameters tending to the indicated limits and competitors with $`\tau>0`$ and energy difference less than $\eta_n\epsilon\tau^2$, $\eta_n\downarrow0$. Write $`E_0=2a_0+m b_0`$. The constructed energy is

```math
 E_0+\epsilon\mathcal D(u_0,s e_i)+o(\epsilon).
```

Indeed the excess for $H$ is $O(\epsilon^2)$ by (6), and the other terms follow by continuity. Uniform form bounds and interaction positivity first bound the competitors in $H^1$. Indeed the energy bounds a fixed positive multiple of the squared gradient norms minus a constant. The term $\eta_n\epsilon\tau^2$ can be absorbed since the constructed pair is uniformly bounded. Thus the energy difference is bounded above by $o(\epsilon)$. The sum of $H$ expectations is at least $E_0$ and differs from it by $O(\epsilon)$. More explicitly the excess equals $d_0$ times the missing occupation of the two ground spin states plus the sum of the forms of $H-b_0$ on the components above the first two shells. The latter control the squared $H^1$ norms of those components by the gap and form equivalence. Consequently after subselection the competitors converge strongly in $H^1$ to a determinant filling the ground space with the remainder in $S$. The satellite expectations vanish. Dividing the energy comparison by $\epsilon$ and dropping the nonnegative excess proves by (5) that the limiting outer space after separating the hydrogen core is contained in $s\otimes\mathbb C^2$.

There is a labeling issue because $U$ is the ground state of the **trial** potential. Its limit $`U_*`$ belongs to $`\mathrm{span}\{u_0,s\}`$, and both spins of it are occupied. For $m=1$ this already forces $`U_*=u_0`$ by dimension and positivity. For $m=2$ the limiting $F_i$ span both spins of the real orthogonal line $`Y_*`$ in that spatial plane. Rotate the outer basis so that the limiting real diagonal average is $`Y_*`$. Testing (1) against a fixed smooth compact function pairing nontrivially with $`U_*Y_*`$ bounds $D'$, and we can pass to a limit. For a real orthonormal rotation of $u_0,s$, the expression $`U_* T Y_*-Y_* T U_*`$ equals $`\pm d_0 u_0s`$. The product $`U_*Y_*`$ is a linear combination of $u_0s$ and $s^2-u_0^2$, which are independent by the nonconstant ratio. The equation forces a signed permutation and the nonnegative gap forces the original order. Thus $`U_*=u_0`$ also in this case.

Consequently $\tau\to0$ by the alignment already made. Indeed in the limit the overlap matrix for two outer orbitals is both positive and unitary, and for one orbital the aligned overlap has norm one. The auxiliary rotation used to test (1) need not be retained. All overlaps of $Y_i$ with $v$ in either spin are $O(\tau^2)$, since the Hermitian part of the overlap difference is minus half the Gram matrix of differences. Put $Y=v+y$ with $`y=m^{-1}\sum_i\mathrm{Re}e_i^*Y_i`$. Using (1) for both pairs with one fixed compact test pairing nontrivially with $u_0s$ gives

```math
 |D'-d|\le C\tau.                                                       \tag{17}
```

This follows by subtracting the two bilinear identities at gap $d$ and dividing by the test pairing with $UY$.

## 6. The local comparison is strict

Use (3) and its vanishing first variation. The leading quadratic expression in the differences is

```math
 Q_0=2\langle X,(H-a_0)X\rangle+\sum_i\langle Y_i,(H-b_0)Y_i\rangle .
```

For detail, put $`\Delta=(X,(Y_i)_i)`$ and $`P_*=(u,(v e_i)_i)`$. Apart from $Q_0$ and the contribution of $C$, the remaining terms in the energy difference, divided by $\epsilon$, are

```math
\begin{aligned}
 &2\langle X,B_\epsilon X\rangle+\sum_i\langle Y_i,B_\epsilon Y_i\rangle
 -2\big((a-a_0)/\epsilon+\alpha\big)\|X\|^2
 -((b-b_0)/\epsilon)\sum_i\|Y_i\|^2\\
 &\qquad -2m\nu\langle X,y\rangle+
 \mathcal D(P_*+\Delta)-\mathcal D(P_*)-\mathcal D'(P_*)[\Delta].
\end{aligned}
```

Thus all terms apart from $Q_0$ in the energy difference before division are $O(\epsilon\tau^2)$ by (17), the uniform bounds of §3 and the Coulomb estimates. In particular the terms from $C$ after cancellation of first derivatives are

```math
 2m\epsilon\left[\langle t,C(X,y,d)\rangle
 -(D'-d)\int t(Xv+uy+Xy)\right].                                      \tag{18}
```

We derive a lower bound on $Q_0$ accurate to a smaller order in the only directions that could be competitive.

Write $\Pi_0$ for projection on $u_0$ and $`\Pi_{>}`$ for the complement of $u_0,S$, extending spatial projections to spinors. The spectral decomposition gives

```math
 Q_0=d_0\left(2\|(1-\Pi_0)X\|^2-\sum_i\|\Pi_0 Y_i\|^2\right)
   +2\langle\Pi_> X,(H-b_0)\Pi_> X\rangle
   +\sum_i\langle\Pi_> Y_i,(H-b_0)\Pi_> Y_i\rangle .                      \tag{19}
```

With $\Pi_u$ replacing $\Pi_0$, the bracket is nonnegative exactly. Indeed $`\Pi_u Y_i=\Pi_u F_i`$, and the two spin states of $U$ are orthogonal to all $F_i$, so Bessel bounds the sum by $`2(1-|\langle u,U\rangle|^2)=2\|(1-\Pi_u)X\|^2`$. Replacing the projections back costs $O(\epsilon\tau^2)$ by (6). The last forms in (19) control the corresponding $H^1$ norms. Our bound from above on the energy difference therefore forces all normalized differences $X/\tau,Y_i/\tau$ to converge on a subsequence strongly in $H^1$ to vectors $x,z_i$ in the first two shells.

Normalization gives $x\perp u_0$ and our gauge gives $z_i\perp s$ in both spins. Orthogonality to the core gives $`\Pi_0 z_i=-\langle s,x\rangle u_0 e_i`$. The limiting bracket divided by $\tau^2$ is $`2\|x\|^2-m|\langle s,x\rangle|^2`$, which must vanish. Hence $x=0$ unless $m=2$ and $x=\gamma s$. To exclude that rotation, divide the difference of (1) by $\tau$ and take radial tests. Write $\sigma$ for a subsequential limit of $(D'-d)/\tau$. The $p$ terms disappear by spherical averaging, leaving

```math
 -d_0\gamma(s^2-u_0^2)-\sigma u_0s=0 .
```

This forces $\gamma=0$. We have proved

```math
 x=0,\qquad z_i\in P\otimes\mathbb C^2,\qquad \sum_i\|z_i\|_{H^1}^2=1.       \tag{20}
```

Now (19) gives $\liminf Q_0/(\epsilon\tau^2)\ge0$. Indeed the error for $X$ in the bracket is $`O(\epsilon)\|X\|^2=o(\epsilon\tau^2)`$ and for $Y_i$ it is bounded by $`O(\epsilon)\|Y_i\|(\|\Pi_0Y_i\|+\|\Pi_uY_i\|)=o(\epsilon\tau^2)`$.

Divide the remaining energy difference by $\epsilon\tau^2$. The core shifts and the quadratic overlap correction with $\nu$ tend to zero by (20). The satellite terms tend to zero by strong convergence and the uniform Hardy bound. Expression (18) tends to zero after division, since $X/\tau\to0$ and $\int tu(y/\tau)\to0$ by radiality of the limiting multiplier and (20). The only terms left are

```math
 \tfrac12\mathcal D''(u_0,s e_i)[(0,z_i),(0,z_i)]-\ell\sum_i\|z_i\|^2,      \tag{21}
```

using (15), with real derivatives on complex spinors. This is at least $`\kappa\sum_i\|z_i\|^2>0`$. Indeed take the columns $`s e_i+\lambda z_i`$ multiplied on the right by the inverse square root of their Gram matrix. The coefficient of $\lambda^2$ in their interaction with core fixed, including all pair terms, is exactly (21), because the outer gradient projected on $s$ is $2\ell e_i$. Apply (5) to this curve. This contradicts the upper bound $\eta_n$ after division, proving (16). In particular at each fixed molecule in this regime every minimizing sequence converges strongly in $H^1$ after alignment. Equality forces the same occupied space up to spin rotation. Any other minimizing potential has the same positive ground orbital. Subtracting the two ground equations gives equality of the potentials up to the difference of ground energies, since their difference times $u$ is locally integrable and $`u>0`$ a.e. The argument uses neither differentiability of trial potentials nor compactness of a sequence of such potentials.

It remains to certify (14). This separate step concerns only the hydrogen pair, and is necessary even though the physical shell inequality is strict.

## 7. A finite certificate for the continuum splitting

All quantities in this section are radial at $h=H$, $u=u_0$, $v=s$. In radial calculations omit the angular factor as in §2. Use the norm $`\|f\|_D^2=\int D f^2`$ and write $d=3/8$. For trial values $\widetilde w,\widetilde t,\widetilde\alpha,\widetilde\nu$ let $G_j$ be their residuals in (2) and

```math
 \rho^2=\|G_1\|^2/\theta+\|G_2\|^2 .
```

We require $\int \widetilde t uv=0$ and for $m=2$ also $\int\widetilde t M=0$. Shift the trial $t$ by a constant and compensate in $\nu$ as in §3 to satisfy (9). This leaves all residuals unchanged. For $m=1$ the shift works because $\int M=1-\theta$, and for $m=2$ it enforces the last condition. Allow trial $w$ with a constant or $1/r$ term, as only weighted norms of the trial are used.

**Stability bound.** Denote the trial minus exact values after this adjustment by $`T_*,W_*,A_*,N_*`$ respectively for $t,w,\alpha,\nu$. By (7) with residual,

```math
 \mathcal L T_*=uG_2-vG_1+N_* M-A_*uv.
```

Testing with $`T_*`$ and using (11) gives $`\|T_*\|_D\le(72/5)\rho<15\rho`$ for $`\rho>0`$. Also $`\|\nabla T_*\|_D\le15\rho`$ by the gradient expression for $Q$. Testing with $f=e^{-r}$ and $j=r^3 e^{-r}$ gives two equations for $`N_*,A_*`$ with right sides in modulus at most

```math
 \rho\big((1+15d)\|q\|_D+(15/2)\|\nabla q\|_D\big),\qquad q=f,j .
```

Here are outward bounds, obtained by the moment rule below.

| $q$ | $\lVert q\rVert_D$ | $\lVert\nabla q\rVert_D$ | absolute $M$ moment | absolute $uv$ moment |
|---|---:|---:|---:|---:|
| $f$ | .4 | .4 | .281 | .073 |
| $j$ | 1.1 | .7 | .366 | .140 |

The absolute determinant of the two moment columns exceeds $0.04$ for both $\theta$. Thus the right sides are bounded by $6\rho,13\rho$, and Cramer's rule gives $`|N_*|\le46\rho`$, $`|A_*|\le150\rho`$. From (8) with the additional term $`-(uG_1+\theta vG_2)/D`$ one now gets

```math
 \|W_*\|_D\le(1+150+1.5\cdot46+15d+2\cdot15)\rho <260\rho .              \tag{22}
```

Indeed $2\theta |uv|\le D$, and
$\theta |u\nabla v-v\nabla u|/D\le2$. For the last bound use $v'+v=-r e^{-r/2}/(4\sqrt2)$, dividing by $u$ for $r\le3$ and by $|v|$ for $r\ge3$. More explicitly, $\theta u|v'+v|/D$ is bounded by $r e^{r/2}/(8\sqrt2)$ on the first interval and by $r/(2(r-2))$ on the second. The residual term costs at most $\sqrt\theta\rho$. One also has $`\int(p^2-v^2)^2/D<25`$. On $r\le4$, $`p^2/u^2=r^2 e^r/96<10`$ and on $r\ge4$, $p^2/v^2\le4/3$. Thus $p^2/D\le10$ everywhere and $v^2/D\le1/\theta$. Cauchy–Schwarz proves that the error in the splitting $\int w(p^2-v^2)$ is at most $1300\rho$.

**Arithmetic and witness.** Below are all trial coefficients, so the checks can be reproduced independently of the accompanying Python verifier. Every entry can be checked with sums of rational numbers. For the few elementary pointwise estimates above and below use $`e<11/4`$ by summing through degree three and bounding the remaining geometric majorant by $5/96$. A monomial $r^i e^{-ar/2}$ has integral in $r^2dr$ equal to $(i+2)!(2/a)^{i+3}$ for $`a>0,i\ge-2`$. For a radial density $b$ with angular factor removed, use

```math
 J(b)(r)=r^{-1}\int_0^r b(x)x^2dx+\int_r^\infty b(x)x\,dx .
```

The tail of $x^n e^{-ax/2}$ from $r$ to infinity is $n!(2/a)^{n+1} e^{-ar/2}\sum_{k=0}^n(ar/2)^k/k!$. For a radial product with itself in a degree $l$ integral, double the region $`r<x`$, multiply by $r^l/x^{l+1}$, apply this tail rule to $x$, and integrate $r$. These rules give (4) and all the other Coulomb entries of §2.

Use the basis $b_{a,i}=e^{-ar/2}(ar/2)^i/i!$ for $`i>0`$, and $e^{-ar/2}r^i$ for $i=-1,0$. Divide every integer in the tables by $10^7$. The first two entries give $2\widetilde\alpha,\sqrt2\widetilde\nu$. Rows T1,T13 at $a=1,13$ start at $i=0$ and sum to a preliminary polynomial $T$. Rows W0,W1,W13 at $a=0,1,13$ start at $i=-1$ and sum to $\widetilde w$. Increase $i$ by one per entry. Replace the first zero coefficient in T1 for $m=1$, or its first two zeros for $m=2$, by the unique numbers imposing

```math
 \int T u v=0,\qquad \text{and for }m=2\text{ also }\int T M=0.
```

Use $\widetilde t=T/\sqrt2$ before the optional constant adjustment. With $V=\sqrt2 v$, $K' = J(uV)$, $A=2\widetilde\alpha$, $N'=\sqrt2\widetilde\nu$, the two rational residual expressions to integrate are

```math
\begin{aligned}
 G_1&=(J_u+mJ_v-\widetilde w-A/2)u
       -(\theta/2)\big((K'+N')V+(H-a_0)(TV)\big),\\
 \sqrt2G_2&=(2J_u+(m-1)J_v-\widetilde w)V-(K'+N')u+(H-b_0)(Tu).
\end{aligned}
```

Use $Hf=-f''/2-(f'+f)/r$. The finite sums yield the following strict bounds. The verifier compares squared residuals using rational arithmetic.

| $m$ | $10^6\int\widetilde w(p^2-v^2)$ | $10^6\rho$ upper bound | $10^6$ times exact splitting lower bound |
|---|---:|---:|---:|
| 1 | $(72558,72559)$ | 7 | 63458 |
| 2 | $(88096,88097)$ | 13 | 71196 |

The coefficients were found by a radial least squares fit. The code evaluates the residuals after the gauge adjustment and checks both projections (7)–(8) including the residual terms. Only the displayed residual estimates and (22) are used to infer a fact about the exact solution. As a negative control the verifier also adds $1/r$ to each trial potential. This changes no trial splitting since both hydrogen states have the same $1/r$ expectation. The residual bound must nevertheless fail. The finite checks do not certify the analytic arguments in §§1–6.

~~~text
m = 1
A,N  -2746091 -9016
T1  0 -383685389 365346189 -282405875 165316275 -65122850 13104423
T13  -326269144 -271720233 -225790155 -187195748 -154542175 -130236784 -81863529
     -250560286 901801199 -4869866297 20141133344 -72253779855 221274752364
     -582306623267 1315987526271 -2551318689294 4228985415553 -5961828516786
     7093102116840 -7046308646518 5759606169725 -3796345128288 1960935984390
     -760679666352 206862111245 -34711676011 2628221642
W0  9006838 338673
W1  -39616348568 24722835432 -13250704007 7931230296 -4298437476 1886782370
     -585291555 97807430
W13  39607341692 212930000048 87888754718 48278078477 29730000353 19891315198
     10702623145 25863886389 -81881143338 411728705722 -1611693118971
     5564199868944 -16660019499510 43501584084442 -98999011595832 196221545879265
     -337936499719633 503852715690437 -646888722448002 709968328688105
     -659570303901452 511870965050171 -325914739410569 165977179954343
     -65099309774115 18499963514046 -3400170194391 304871246665

m = 2
A,N  -3199076 12042
T1  0 0 -478353537 376950526 -222771761 88125630 -17750189
T13  413081499 344089906 286101317 237470762 196353493 166442695 101056204
     343810026 -1263954835 6662790194 -27022724762 94796673900 -283147164880
     724556656255 -1586497592634 2967310199207 -4720519214244 6346237176791
     -7142473828169 6641468848837 -5008285870073 2981484860390 -1344295989040
     427704219098 -82860845835 5852389670 571271377
W0  42538339 -384855
W1  50310442336 -31192929928 16594585811 -9854840579 5298299057 -2306372362
     709343910 -117391098
W13  -50352980572 -270929813317 -111925364394 -61541198626 -37878318681
     -25851465164 -10386410375 -53365295392 210862061225 -1002593678597
     3900806016604 -13269611274150 39170892816247 -100705745282091
     225438689934963 -439050925617121 742167121324133 -1084908477253434
     1364222033256633 -1464995676841755 1330545795607467 -1008789330431161
     627189318113827 -311792713662771 119360152935813 -33106142415504
     5938649814201 -519586274399

~~~

This proves (14), completing the construction and comparison. Scaling back gives the displayed $W_Z$. Its bounded correction and the finite sum of nuclear Coulomb terms lie in $L^{3/2}+L^\infty$ after splitting off bounded tails, as required.
