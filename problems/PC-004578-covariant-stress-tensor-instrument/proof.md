# PC-4578 · A tensor-valued collapse with order-sensitive joint probabilities

**Answer.** Yes, as an existence question on a smooth background. The construction below gives a discrete objective jump process for a free massive real Klein–Gordon field in four dimensions. At each jump there are ten pairwise noncommuting components of one smoothly averaged stress tensor. The outcome, conditional on the geometry of the event, is a real symmetric two-tensor. Its mean is the mean of that averaged stress tensor whenever the first moments exist. Each marginal determines the spectral distribution of its component. Some joint probabilities detect the order of the factors in a product of functions of two different components.

The first family consists of ultrastatic products with closed connected spatial manifold, including the round three-sphere. Centres can have **constant Poisson intensity per four-volume**, with no deletions. A second version works in Minkowski space with a finite active diamond, covariantly under transformations of the diamond. In both versions the state is defined on arbitrary future spacelike Cauchy surfaces from given initial data. The equality for different foliations holds for each admissible realization of the event geometry, even before averaging.

Two choices are essential to the scope. We use the free interaction picture, and sample *marked* events. The sizes of their supports can depend on the configuration of centres, including spacelike neighbours. We give the entire law of the marks. We do not assume that two small neighbourhoods of spacelike points are automatically spacelike. There is no requirement of a state-independent fixed smear at every point of empty Minkowski space.

## 1. One event

Temporarily let $`A_1,\ldots,A_d`$ be any self-adjoint operators on a separable Hilbert space, with $d=10$ in the application. There is no joint spectral calculus assumption. We use the unitary Fourier transform with kernel $e^{-ipx}/\sqrt{2\pi}$. Define two normalized functions by

```math
 \widehat g(p)=\sqrt{315/256}\,(1-p^2)^2\,{\bf1}_{|p|<1},\qquad
 \widehat h(p)=(8/(3\sqrt\pi))^{1/2}(p-4)^2 e^{-(p-4)^2/2}\,{\bf1}_{p>4}.
```

Both transforms are real, $C^1$, with integrable second derivative and Gaussian or compact tails. Thus $g,h$ are bounded, continuous and integrable by two integrations by parts. Both $|g|^2$ and $|h|^2$ are even, and $g$ is real. For $a=g,h$ put $a_\sigma(x)=\sigma^{-1/2}a(x/\sigma)$ with a positive scalar width $\sigma$. The squared moduli have integral one and variances respectively $3\sigma^2$ and $7\sigma^2/6$, by integrating $|\widehat a'|^2$ and scaling. The Fourier supports imply

```math
 \int g_\sigma(x)h_\sigma(x-b)\,dx=0\quad (b\in\mathbb R).
 \tag{1}
```

Use Lebesgue measure $d^dz$ in the event basis and set

```math
 G_j(z)=h_\sigma(z_j-A_j)\prod_{k\ne j} g_\sigma(z_k),\qquad
 K(z)=d^{-1/2}\sum_j G_j(z),\qquad E(z)=K(z)^*K(z).
 \tag{2}
```

Only bounded functions of individual operators occur. The single jump operator is the **sum of amplitudes**. For a density matrix $\rho$ the density of $z$ and the new state are

```math
 p_\rho(z)=\mathrm{Tr}(\rho E(z)),\qquad
 \rho_z=K(z)\rho K(z)^*/p_\rho(z).
 \tag{3}
```

A vector is sent to $`K(z)\psi/\|K(z)\psi\|`$. Zero-density outcomes need no posterior. These are spontaneous classical outcomes and selective changes of state, with no observer or intervening apparatus in the law.

### Normalization, information and disturbance

By the spectral theorem $`\int G_j^*G_j\,d^dz=I`$. In $`\int G_i^*G_j`$ for $i\ne j$ the integral in coordinate $i$ vanishes by (1), in its original operator position. Weak integrals are justified by Cauchy–Schwarz on the square-integrable vector amplitudes. Thus $\int E=I$, and integration of (3)'s numerator on Borel sets is a normalized completely positive instrument. Integrating out all but coordinate $j$ still kills every cross term. The marginal density is

```math
 M_j(x)=\frac1d |h_\sigma|^2(x-A_j)
         +\frac{d-1}{d}|g_\sigma(x)|^2 I .
 \tag{4}
```

Report $`Y_j=d z_j`$. In any state with the indicated moments,

```math
 \mathbb E Y_j=\langle A_j\rangle,\qquad
 \mathbb E Y_j^2=d\langle A_j^2\rangle+
 d\sigma^2\left(\frac76+3(d-1)\right).
 \tag{5}
```

The instrument itself requires no moments. These are noisy readouts, with a substantial state-independent background. Subtracting the known second term of (4) and Fourier transforming recovers the characteristic function of $A_j$, since
$`\int \widehat h_\sigma(p)\widehat h_\sigma(p+s)\,dp>0`$ for every real $s$. In particular, if all the effects for two marginals commuted, their bounded characteristic operators would commute and so would the two spectral measures. This excludes any description by processing a single sharp scalar observable when some pair fails to commute strongly.

Discarding the record gives the channel

```math
 \mathcal N(\rho)=\frac1d\sum_j\int |\widehat h_\sigma(p)|^2
       e^{-ipA_j}\rho e^{ipA_j}\,dp .
 \tag{6}
```

Indeed the cross terms integrate to zero also with $\rho$ between the factors, and Fourier transformation of each vector amplitude gives (6) by Plancherel. Each summand suppresses coherences between different spectral values in its own basis. The multiplier is the characteristic function of an absolutely continuous density and has modulus strictly below one at nonzero separation. A pure input stays pure under (6) only if almost all the vectors being mixed lie on the same ray. Continuity on an open interval of $p$ and taking differences then make it an eigenvector of every $A_j$. The selective law contains state information by (4). No convergence to common eigenstates is postulated.

There is also a direct selective reduction test. For two branches tagged by orthogonal spectator states, with initial weights $p,1-p$ strictly between zero and one and system outcome densities $`f_1,f_2`$, the new first weight is $`p_z=p f_1(z)/(p f_1(z)+(1-p)f_2(z))`$. This follows by applying $K\otimes I$ to the superposition. If the two branches differ in any component distribution, (4) implies $`f_1\ne f_2`$ on a set of positive measure. Then $\mathbb E p_z=p$ and

```math
 \mathbb E[p_z(1-p_z)]=p(1-p)-{\rm Var}(p_z)<p(1-p).
```

Thus the selective jump reduces the expected uncertainty of that branch label. The tags are only a test of the map.

### The full record detects noncommutation

Although (4) and (6) separately agree with a lottery over single-component probes, that lottery loses a measurable part of the joint law. Fix $i\ne j$, integrate out the other coordinates and write $`x=z_i,y=z_j`$. The ordered contribution to the resulting density from $`G_i^*G_j`$, apart from $1/d$, is

```math
 C_{ij}(x,y)=g_\sigma(x)g_\sigma(y)
       \overline h_\sigma(x-A_i)h_\sigma(y-A_j).
 \tag{7}
```

Here $\overline h_\sigma$ denotes the conjugate function. The product in (7) has Fourier support $`p_x\le-3/\sigma,\ p_y\ge3/\sigma`$. The adjoint term has the opposite signs. Each diagonal term has at least one frequency of magnitude at most $2/\sigma$, from $g_\sigma^2$. Consequently the part with $`p_x<-2/\sigma,\ p_y>2/\sigma`$ isolates (7) exactly. These statements hold for matrix elements by scalar Fourier support under translation and multiplication, then the spectral theorem in each variable. For instance each one-variable product is norm dominated by a constant times $|g_\sigma|$, giving ordinary integrable matrix elements for (7).

For a precise comparison use the other valid instrument with amplitude $`K(z)^*`$. Its effects $`K(z)K(z)^*`$ have the same diagonal terms by normality of each $G_i$, the same normalization and marginals by (1), and the reversed product in the indicated Fourier sector. If reversing the two operator factors in (7) made no difference almost everywhere, it would make none everywhere by norm continuity. The real zeros of the nonzero entire function $g_\sigma$ are isolated. Cancelling it and using continuity would give
$`[\overline h_\sigma(x-A_i),h_\sigma(y-A_j)]=0`$ for all $x,y$. Fourier transforming these functions separately gives commuting $`e^{-ipA_i},e^{-iqA_j}`$ for $`p<-4/\sigma,\ q>4/\sigma`$. To justify this last transform, integrate over $[-R,R]$ first. The scalar multipliers are bounded by $`\|h_\sigma\|_1`$, and converge pointwise, hence the operators converge strongly. Taking inverses and differences of frequencies gives commutation for all real parameters. This contradicts failure of strong commutation. Thus for each such pair the ordered product differs from its reversal. In particular (7) cannot vanish identically, since the same separate Fourier transforms after cancelling the scalar factors would give a zero product of unitaries. Polarization and Fourier uniqueness give a state and a joint probability statistic distinguishing the two instruments.

## 2. Centres, supports and tensor smearing

Use signature $(-+++)$ and units $\hbar=c=m=1$. Let $M=\mathbb R\times S$ with metric $-dt^2+\gamma$, where $(S,\gamma)$ is a smooth closed connected Riemannian three-manifold. Write $u=\partial_t$. This choice is geometric on this class. It is the unique future unit parallel field with exact dual one-form. Indeed the spatial part of such a dual is a parallel exact form on a compact manifold, and vanishes at an extremum of its potential, hence everywhere. Time differences, spatial distances and spatial parallel transport are intrinsic. For the round sphere $u$ is even picked out pointwise by the timelike kernel of the Ricci tensor. No normal to a moving hypersurface is used.

Sprinkle centres with Poisson intensity $`\lambda\,d{\rm vol}_M`$, $`\lambda>0`$. Equivalently in each finite-volume region the count is Poisson with mean its intensity, positions conditionally independent with normalized volume law, and disjoint regions have independent counts. Almost surely the configuration is locally finite, simple and has no null-related pair, by absolute continuity and a countable exhaustion. Write $`x=(t_x,s_x)`$ and $`D_{xy}={\rm dist}_\gamma(s_x,s_y)`$. Causality is given by $`t_y-t_x\ge D_{xy}`$, by the spatial speed bound and existence of a minimizing geodesic.

Fix a length $`L>0`$ and put

```math
 b_x=\tfrac18\min\left\{L,\ {\rm inj}(S),\,
        \inf_{y\ne x}\big|D_{xy}-|t_y-t_x|\big|\right\}.
 \tag{8}
```

The empty infimum is infinite. This is strictly positive since only points with $`|t_y-t_x|\le {\rm diam}(S)+L`$ can affect the minimum, and there are finitely many. The support at $x$ will be inside

```math
 B_x=J^+(x-4r_x u)\cap J^-(x), \qquad 0<r_x\le b_x,
 \tag{9}
```

where the shift follows the $u$ geodesic. If $x,y$ are spacelike, then $x-4r_xu$ cannot precede $y$ by (8). A causal curve from any point of $B_x$ to one of $B_y$ would imply precisely that precedence. The reverse direction is excluded too. If $y$ is timelike before $x$, then $y\ll x-4r_xu$, so the entire earlier diamond precedes the later one. This proves the separation claim for the **full supports**. No order has been imposed on spacelike events.

One can realize the correlated sizes using **only classical noise to the past of each diamond**. Let $D={\rm diam}(S)$. Translate a Poisson seed process forward along $u$ by $T=2D+2L$ to obtain the centres. Translation preserves its law. Even the latest seed relevant for (8) at $x$ occurs by $`t_x+D+L-T=t_x-D-L`$. Its spatial distance to $s_x$ is at most $D$, so it is strictly before the lower tip of (9), since $4r_x\le L/2$. One can therefore evaluate (8) from the finite seed time band $`[t_x-T-D-L,t_x-T+D+L]`$ in the past. In this realization carry the frame marks along from the seeds. This construction only concerns the classical geometry. No outcome is sampled ahead of the update.

At each centre independently choose an ordered orthonormal spatial triad $n_i$ with the invariant probability on its compact frame fibre (Haar on $`O(3)`$). This is classical event geometry, recorded along with the centre. Use the following basis at the event.

```math
 V_0=u,\qquad V_i=u+\tfrac12 n_i\quad(1\le i\le3).
 \tag{10}
```

It is deliberately oblique. All four vectors are future timelike and $`n_i=2(V_i-V_0)`$. Extend them by parallel transport along the central time line and then along short spatial radial geodesics. Denote transport of the tensor at $w$ back to the centre by $P_{w\to x}$ for this prescription.

For $`0<r\le b_x`$ take the middle time $`t_*=t_x-2r`$. In spatial normal coordinates $X$ at $s_x$ let $f_r$ be the unit-integral multiple of $\beta(|X|/r)$, with the spatial volume measure, where
$\beta(a)=e^{-1/(1-a^2)}$ for $`|a|<1`$ and zero otherwise. Let $\eta_\epsilon$ be the unit-integral multiple of $\beta(t/\epsilon)$ on the line. Take $`0<\epsilon\le r/2`$. The test below has compact support inside (9) for $r_x=r$, since the spatial radius is at most $r$ and the temporal distance from either tip is at least $3r/2$.

```math
 \mathcal T_x=\int_M \eta_\epsilon(t-t_*) f_r(s)\,
                     P_{w\to x}T(w)\,d{\rm vol}_M(w),\qquad
 A_{\mu\nu}=\mathcal T_x(V_\mu,V_\nu),\quad 0\le\mu\le\nu\le3.
 \tag{11}
```

The label $j$ in (2) runs once over these pairs. The jump is applied on crossing the **tip** $x$ even if a surface cuts the smearing region. A Heisenberg spacetime observable can be evaluated on the common Hilbert space throughout. This prescription has a short past smear and no separate update for a fraction of the support. Section 4 fixes $r,\epsilon$ by a terminating geometric and classical test.

The outcome is the unique symmetric tensor $Y$ with $`Y(V_\mu,V_\nu)=d z_{\mu\nu}`$. Thus (5) reconstructs the whole $\langle\mathcal T_x\rangle$, including, for example, $`\langle\mathcal T_x(u,n_i)\rangle=2\langle A_{0i}-A_{00}\rangle`$. Reporting a tensor uses the pushforward of the measure in (3). A ten-dimensional Lebesgue measure in an arbitrary coordinate chart need not be invariant on its own.

## 3. Field and operator justification

We give details because even exact commutation on a common domain need not imply commutation of bounded spectral functions for general operators. The field is the ground-state Fock representation of the minimally coupled real scalar. Put $\omega=(1-\Delta_\gamma)^{1/2}$ with $\Delta_\gamma\le0$, $H=I+d\Gamma(\omega)$ and $\mathcal D=\bigcap_{k\ge1}D(H^k)$. In real orthonormal spatial modes $\varphi_a$ of frequency $\omega_a$ use

```math
 \phi(t,s)=\sum_a \frac{\varphi_a(s)}{\sqrt{2\omega_a}}
       (a_a e^{-it\omega_a}+a_a^\dagger e^{it\omega_a}),\qquad
 [a_a,a_b^\dagger]=\delta_{ab}.
```

Here $d\Gamma$ sums a one-particle operator over particles on each symmetric tensor power. Write $\pi=\partial_t\phi$. Use the Wick-ordered tensor

```math
 T_{ab}=:\nabla_a\phi\,\nabla_b\phi
  -\tfrac12 g_{ab}(\nabla^c\phi\,\nabla_c\phi+\phi^2): .
 \tag{12}
```

Products are symmetrized, with annihilators moved to the right. This fixes the reference subtraction. It is the free-field stress tensor, conserved by the field equation before the state updates. A fixed covariant smooth identity counterterm would only add scalar shifts to the $A_j$. For background on the ultrastatic ground state see [Fewster and Verch, §4.2](https://arxiv.org/abs/1206.1562).

**Energy estimates.** For any smooth compactly supported real tensor test let $A$ be its smearing of (12). On $\mathcal D$,

```math
 \| {\rm ad}_H^l(A)\psi\|\le C_l\|H\psi\|,\qquad l=0,1,\ldots,
 \qquad {\rm ad}_H(A)=[H,A].
 \tag{13}
```

Here and below one can start with finite spectral cutoffs. We detail why they can be removed. The number-preserving term is $d\Gamma(B)$ and the remaining two terms create or annihilate a pair. Commuting with $H$ multiplies kernels by frequency differences or signed sums, equivalently differentiating the test in time up to constant factors by integration by parts. It suffices to estimate each smooth test.

Let $P_j$ project onto $`j\le\omega<j+1`$, $j\ge1$. In the number-preserving kernel each field factor on this band, including at most one derivative and the normalization $(2\omega)^{-1/2}$, has spatial $L^2$ operator norm at most $C\sqrt{j+1}$. This follows from $`\|\nabla v\|^2=\langle v,-\Delta_\gamma v\rangle`$. In the time integral split off the carrier $e^{i(j-k)t}$. Every derivative of the remaining band phases costs at most one in norm. Cauchy–Schwarz in space and integration by parts in time therefore give

```math
 \|P_j B P_k\|\le C_N\sqrt{jk}(1+|j-k|)^{-N}.
```

Both $B\omega^{-1}$ and $\omega^{-1/2}B\omega^{-1/2}$ are bounded by summable row and column estimates on these blocks, since $\sqrt{j/k}\le\sqrt{1+|j-k|}$. For the pair kernel the same bilinear estimate has $j+k$ in place of $|j-k|$. Hence the pair kernel is Hilbert–Schmidt, even after polynomial frequency weights, by the polynomial mode count on a closed manifold. For clarity, the count $O((1+R)^3)$ up to frequency $R$ also follows by mapping the spectral subspace into cell averages of a smooth finite partition of unity times the function in coordinate cubes of side $c/R$. If all averages vanish, the cube Poincaré inequality and bounded chart comparisons give $`\|v\|\le C(c/R)(\|\nabla v\|+\|v\|)`$, impossible for $v\ne0$ with $c$ small. Use chart cutoffs supported in the interiors, extending by zero.

On the $n$-particle sector a pair term of Hilbert–Schmidt norm $D$ is bounded by $D(n+2)$ up to a fixed convention factor, by tensoring and symmetrizing or taking the adjoint. Also

```math
 \left\|\sum_{\ell=1}^n B_\ell\psi\right\|^2
 \le C\left\|\sum_{\ell=1}^n\omega_\ell\psi\right\|^2 .
```

For the diagonal terms use bounded $B\omega^{-1}$. For a cross term $`B_\ell^*B_m`$, sandwich with $`(\omega_\ell\omega_m)^{-1/2}`$ on both sides and use the second bounded operator above on the two distinct factors. This bounds the cross term in absolute value by $`C\langle\omega_\ell\omega_m\rangle`$. As $\omega\ge1$, summing sectors proves (13). The estimates on finite-mode inputs and weighted pair kernels define the operators by limits, and moving powers of $H$ past them gives

```math
 \|H^k A\psi\|\le C'_k\|H^{k+1}\psi\|,\qquad
 \|[H^k,A]\psi\|\le c_k\|H^k\psi\|\quad(k\ge1).
 \tag{14}
```

Indeed expand the commutator as a sum of $\binom{k}{l}{\rm ad}_H^l(A)H^{k-l}$ with $l\ge1$. This also proves invariance of $\mathcal D$ and symmetry there for real tests.

**From the core to the spectral measures.** Let $`Q_N={\bf1}_{H\le N}`$, $`A_N=Q_N A Q_N`$. For $`U_N(t)=e^{itA_N}`$ one obtains
$`\|H^k U_N(t)\psi\|\le e^{c_k|t|}\|H^k\psi\|`$
by differentiation and (14), since the cutoffs commute with $H$. Moreover
$`\|H^k(A-A_N)\psi\|\le C_k'' N^{-1}\|H^{k+2}\psi\|`$
by applying the tail estimate to $`(I-Q_N)A+Q_N A(I-Q_N)`$. Duhamel's formula comparing $U_N$ and $U_M$ now gives a Cauchy sequence on $\mathcal D$ in every such norm, uniformly for bounded times. Its limit and the limit at negative time are inverse isometries, extending to a strongly continuous unitary group $U_A$. It preserves $\mathcal D$, with the same bounds, and the integrated differential equation passes to the limit in each norm. Its derivative there is $iAU_A(t)$.

In particular $A$ on $\mathcal D$ is essentially self-adjoint. Indeed pairing a deficiency vector for $`A^*`$ at $\pm i$ with $U_A(t)\psi$ gives a bounded function solving $F'=\pm F$ up to the sign convention, hence zero for every $\psi\in\mathcal D$. We use the closure in (2). For spacelike separated test supports $[A,B]=0$ on $\mathcal D$. Here is one justification without an assumption about spectral commutators. Smooth each elementary field in time with the same real even compact approximate identity. It then has rapidly decaying mode coefficients, including after spatial derivatives by elliptic regularity, and its commutator with a similarly smoothed field across the gap vanishes for sufficiently small smoothing. Indeed the elementary commutator solves Klein–Gordon with equal-time data zero and a multiple of the spatial delta by the mode formula, so has causal support by finite propagation. Compact spacelike supports allow a uniform small thickening. Wick subtraction is scalar, hence the smoothed quadratic products commute across the gap. In the preceding estimates smoothing just inserts uniformly bounded multipliers of $\omega$ tending to one on each leg. Convergence holds in every graph norm on $\mathcal D$ by first taking finite-mode inputs and using the block tails and pair estimates, then (14) uniformly. This passes both products to the limit.

Finally differentiate $`U_A(-t) B U_A(t)\psi`$ on $\mathcal D$ using (14). It is constant for spacelike separated tests. Thus $U_A(t)$ commutes with $B$ on its invariant core and, by closure and the inverse, with its spectral projections. The two smeared operators **strongly commute**. This argument also gives localization against elementary fields smeared spacelike to the support by the same differentiation, since linear smooth smears satisfy the easier version of (14).

## 4. Same-event noncommutation and the choice of scales

For a quadratic smear $A$ let $F_A(Q,P)$ be its classical counterpart, obtained by solving the free equation from smooth real data $(Q,P)$ at $`t_*`$ and using (12) without colons. The Poisson bracket convention is

```math
 \{F,G\}=\int_S(F_Q G_P-F_P G_Q)\,d{\rm vol}_\gamma,
```

where subscripts denote variational derivatives relative to spatial volume. A nonzero classical bracket is enough for our purpose.

```math
 \{F_A,F_B\}(Q,P)\ne0\quad\Longrightarrow\quad [A,B]\ne0
 \text{ on }\mathcal D .
 \tag{15}
```

Indeed let $`L=\int_S(Q\pi-P\phi)(t_*,s)\,d{\rm vol}_\gamma`$ and $\delta=i[L,\cdot]$. Smooth data give a linear smear preserving $\mathcal D$. The canonical commutation relations give $\delta\phi$ equal to the classical solution, with data $(Q,P)$. Thus $\delta A$ is the linear field with coefficients $`((F_A)_Q,(F_A)_P)`$ at these data, and $\delta^2 A$ is scalar. This can also be checked with the time smoothing of §3 and then taking its limit. The derivation rule gives
$`\delta^2[A,B]=2[\delta A,\delta B]=2i\{F_A,F_B\}(Q,P)I`$.
This proves (15) without needing to compute any scalar term in the original commutator. Strong commutation would force the commutator to vanish on the invariant product domain $\mathcal D$.

First evaluate a **classical** equal-time limit, keeping the spatial test $f=f_r$. No sharp-time quantum stress operator will be needed. For a pair of vectors $V=v^0u+v$, $W=w^0u+w$ in (10), set

```math
 d_j=-g(V,W),\qquad b_j=v^0w+w^0v,\qquad
 R_j=d_j\,{\rm Id}+v\otimes w^\flat+w\otimes v^\flat
```

with spatial index lowering by $\gamma$. At $P=0$ the variational derivatives of the instantaneous integral of $T(V,W)$ are

```math
 (F_j)_P=f\, b_j\cdot\nabla Q,\qquad
 (F_j)_Q=-{\rm div}(f R_j\nabla Q)+d_j f Q.
 \tag{16}
```

For example, the integrand before multiplication by $f$ is
$(v^0P+v\cdot\nabla Q)(w^0P+w\cdot\nabla Q)+d_j(-P^2+|\nabla Q|^2+Q^2)/2$.
For the ten labels all $d_j$ are positive and the following ratios at the centre are distinct.

| Label | $d_j$ | $`b_j/d_j`$ |
|---|---:|---|
| $00$ | $1$ | $0$ |
| $0i$ | $1$ | $n_i/2$ |
| $ii$, $`i>0`$ | $3/4$ | $4n_i/3$ |
| $ik$, $`0<i<k`$ | $1$ | $`(n_i+n_k)/2`$ |

For two different labels $j,k$ let $`a=d_j b_k-d_k b_j`$ at the centre, so $a\ne0$. Choose $P=0$ and $Q=1+a\cdot X$ on $|X|\le 2r$, smoothly cut off before $3r$ by a radial cutoff equal to one up to $2r$. This extension has no effect on the test by finite propagation for the allowed time widths. We claim

```math
 \lim_{r\downarrow0}\frac{\{F_j,F_k\}_{\rm instantaneous}(Q,0)}
                              {\int_S f_r^2\,d{\rm vol}_\gamma}
       = |a|^2 .
 \tag{17}
```

In the derivative terms write $`X_j=R_j\nabla Q`$, $`Y_k=b_k\cdot\nabla Q`$. Integration by parts gives

```math
 \int -{\rm div}(f X_j)\,fY_k
   =\tfrac12\int f^2 (X_j\cdot\nabla Y_k-Y_k\,{\rm div}X_j).
```

In spatial normal coordinates the derivatives of the parallel-transported frame vanish at the centre, as do the Christoffel symbols and the Hessian of $Q$. Thus after dividing by $\int f^2$ these terms tend to zero, including those with $j,k$ exchanged. The mass terms have normalized limit $`(d_j b_k-d_k b_j)\cdot a`$, proving (17). In flat space the derivative contribution is identically zero and the radial average of $Q$ is one.

For fixed $r$ the actual classical brackets for (11) tend to the instantaneous ones as $\epsilon\downarrow0$. To see this, the derivatives at each time are smooth spatial functions by (16) and its version at general data. Pull them back to $`t_*`$ by the spatial $L^2$ transpose of the free data evolution, with blocks $\cos(\omega t),\omega^{-1}\sin(\omega t),-\omega\sin(\omega t),\cos(\omega t)$ at elapsed time $t$. They vary continuously in smooth norms by smooth data evolution. Averaging them with $\eta_\epsilon$ therefore gives convergence even before forming the bracket.

Here is a definite choice of the two widths. Take the first $r=2^{-n} b_x$, $n=0,1,\ldots$, for which every quotient in (17) exceeds $|a|^2/2$ for its own data. Then take the first $\epsilon=2^{-l}r$, $l=1,2,\ldots$, for which all the corresponding spacetime quotients exceed $|a|^2/4$. Both tests terminate because there are just 45 pairs. They are Borel prescriptions using the metric and event geometry, without reference to the pre-jump quantum state. Equation (15) proves pairwise noncommutation at the **same nonzero widths** for the full set. In particular the conventional energy and momentum components of the same average also fail to commute. On the common domain $`[\mathcal T_x(u,u),\mathcal T_x(u,n_i)]=2[A_{00},A_{0i}]\ne0`$.

### Explicit finite widths in flat space

In the flat case the tests can even be replaced by

```math
 r=\min(b_x,1),\qquad \epsilon=2^{-27}r^2
```

in the mass units used here. We give conservative estimates to certify this choice, valid in a flat normal ball with the indicated margin, including the Minkowski version in §6. They apply simultaneously to every pair. In a ratio of brackets to $\int f^2$ the normalization of $f$ cancels, so use $f=\beta(|X|/r)$ and let $V$ be the volume of the spatial ball of radius $r$.

Use elapsed time $t$ from $`t_*`$. On this ball for $|t|\le r/2$, finite propagation gives the solution $Q_t=(1+a\cdot X)\cos t$, $`P_t=\partial_t Q_t`$ from the test data. Write $`U_j(t),W_j(t)`$ for the instantaneous functional derivatives with respect to field and momentum at these evolved data. Direct variation gives

```math
\begin{aligned}
 J&=R_j\nabla Q_t+b_j P_t,\qquad S=b_j\cdot\nabla Q_t+(2-d_j)P_t,\\
 U_j(t)&=-\nabla f\cdot J+f(d_j Q_t-{\rm div} J),\qquad W_j(t)=f S .
\end{aligned}
```

All spatial derivatives and norms here are Euclidean, with operator norm for matrices. We have $|a|\le2$, $`\|R_j\|\le3/2`$, $|b_j|\le1$, $3/4\le d_j\le1$. Thus $|J|,|S|\le6$, $`\|\nabla J\|,|{\rm div}J|\le2`$ and $|\nabla S|\le5/2$. The same bounds hold for the first time derivatives. In fact $J,S$ are affine in space and $\nabla J$ comes only from $`b_j P_t`$.

Differentiating the bump gives $|f|\le1$, $|\nabla f|\le4/r$, $`\|\nabla^2 f\|\le148/r^2`$. For the last two bounds use $y^k e^{-y}\le k!$ at $y=(1-|X|^2/r^2)^{-1}$, with derivative bounds $2y^2 e^{-y}$ and $(2y^2+8y^3+4y^4)e^{-y}$ in rescaled coordinates. The product rule now gives

```math
 |U_j|,|\partial_t U_j|\le29/r,\quad |W_j|,|\partial_t W_j|\le6,\quad
 |\nabla U_j|\le918/r^2,\quad |\nabla W_j|\le27/r,\quad
 \|\nabla^2 W_j\|\le908/r^2 .
```

For example the gradient of $U_j$ costs at most $(148\cdot6+4\cdot2+4\cdot5+2)/r^2$, and the Hessian of $W_j$ costs $(148\cdot6+2\cdot4\cdot5/2)/r^2$. Thus
$`\|\omega U_j\|_2\le947\sqrt V/r^2`$, $`\|\omega W_j\|_2\le33\sqrt V/r`$ and $`\|\omega^2 W_j\|_2\le2730\sqrt V/r^2`$, using $\omega^2=1-\Delta$.

Pull the derivatives back to the initial data, obtaining

```math
 \alpha_j(t)=\cos(\omega t) U_j(t)-\omega\sin(\omega t)W_j(t),\qquad
 \xi_j(t)=\omega^{-1}\sin(\omega t)U_j(t)+\cos(\omega t)W_j(t).
```

Using $|1-\cos s|,|\sin s|\le |s|$ and the time derivative bounds yields

```math
 \|\alpha_j(t)-U_j(0)\|_2\le4000 |t|\sqrt V/r^2,\qquad
 \|\xi_j(t)-W_j(0)\|_2\le70 |t|\sqrt V/r .
```

The constants dominate $29+947+2730$ and $29+6+33$, respectively. These estimates hold after averaging with $\eta_\epsilon$, with $|t|$ replaced by $\epsilon$. The averaged $\xi_j$ then has norm at most $7\sqrt V$. By Cauchy–Schwarz on both terms of the bracket, its change from the instantaneous value is at most

```math
 2(4000\cdot7+29\cdot70)\epsilon V/r^2=60060\,\epsilon V/r^2 .
```

On the half-radius ball $`f^2\ge e^{-8/3}>1/27`$, so $`\int f^2>V/216`$. The instantaneous quotient is exactly $|a|^2\ge1/4$. The error in the spacetime quotient is at most $`60060\cdot216/2^{27}<1/8`$. In particular the finite-width quotient exceeds $|a|^2/2$, proving the claim.

## 5. Evolution, covariance and bounds

**Dynamics.** Take any initial normal state and two ordered spacelike Cauchy surfaces. Data on the initial surface and the event geometry are given, or the geometry is sampled by the state-independent law of §2. In the interaction picture $H_{\rm int}=0$ and all free propagation is already in $\phi$. Process centres in the intervening slab in the order the foliation crosses them, using (2)–(3). Count a tip on the final surface and omit tips on the initial one, a consistent convention for subdivision. Such slabs contain finitely many centres almost surely. On the compact product the Cauchy surfaces are graphs over compact $S$, hence bound a time interval. Simultaneous distinct tips may be processed in any order.

For a crossing order $`x_1,\ldots,x_N`$ and outcomes labelled by centre, set $`W=K_{x_N}(z_{x_N})\cdots K_{x_1}(z_{x_1})`$. Telescoping the conditional probabilities and states gives

```math
  p(\{z_x\}\mid{\rm geometry})=\mathrm{Tr}(W\rho W^*),\qquad
  \rho_{\rm final}=\frac{W\rho W^*}{\mathrm{Tr}(W\rho W^*)}.
 \tag{18}
```

Repeated integration proves normalization. For incomparable tips (8)–(9) and §3 make all bounded functions across the two tests commute, including adjoints. Hence the two $K$'s commute for every pair of outcomes. Every foliation order is a linear extension of causal precedence. Any two extensions are connected by swaps of adjacent incomparable elements. Move the first element of the target order left through the current list, which can cross only incomparable elements, and repeat on the suffix. This leaves $W$ itself unchanged. Thus the whole joint law and conditional state agree, with equality of the latter wherever the density is positive. The average state agrees too. The empty slab gives the identity. The same finite proof applies to a common swept region between partial spacelike hypersurfaces whenever both evolutions cross the same finite set once in causal order, with the same input and boundary data. Moreover if a bounded observable $B$ commutes with the individual spectral measures at $x$, then $`\int K_x(z)^* B K_x(z)\,d^dz=B`$ by completeness. This includes bounded functions of field smears spacelike to the entire support, by §3.

Use the **same marked configuration** on every subdivision. The product formula composes, and extensions to later surfaces marginalize to the earlier joint law by normalization, so the construction defines consistent future histories. For example one may exhaust the future of the initial surface by countably many compact slabs and use the successive probability kernels. This also assigns the state on other intermediate Cauchy surfaces by their past subsets. Integrating over the same geometry preserves the equality of laws, including conditioned states when some marks are unobserved. Resampling sizes in subslabs would change the model. The size correlations are a cost of retaining the Poisson centres.

**Width and energy.** Any strictly positive finite covariant scalar width works in (18). The following choice also controls the effect of rare small supports. For each event let

```math
 C_x=\max_j\|[H,A_j]H^{-1}\|,\qquad
 \sigma_x=\sigma_0+C_x,\qquad \sigma_0>0 .
 \tag{19}
```

The bounded extensions exist by (13). All Hilbert-space prescriptions here are measurable. For instance finite-mode matrix elements are measurable integrals, cutoffs and the strongly convergent groups of §3 give measurable bounded functions by Fourier integration, and the norm in (19) is a supremum over a countable dense set of unit vectors in a core. The commutator norm has the units of the stress component. For $\psi\in\mathcal D$, Fourier inversion and (14) preserve $\mathcal D$ under every $K(z)$ since the transforms have all exponential moments in absolute value. For a unit vector of finite $`\|H\psi\|`$, Plancherel in the graph norm and (1) give

```math
 \begin{aligned}
 \int\|H K_x(z)\psi\|^2\,d^dz
 &=\frac1d\sum_j\int |\widehat h_{\sigma_x}(p)|^2
                   \|H e^{-ipA_j}\psi\|^2\,dp\\
 &\le C_*\|H\psi\|^2,\qquad
 C_*=\int |\widehat h(q)|^2 e^{2|q|}\,dq<\infty .
 \end{aligned}
```

Indeed the vector Fourier supports of distinct amplitudes are disjoint, and the group bound with $k=1$ uses $`c_1\le C_x`$. Extension from the core uses density in the graph norm. The left side is the outcome average of the posterior second moment of $H$. For a fixed slab of volume $V$ the bound after averaging the geometry is $`\exp(\lambda V(C_*-1))\mathrm{Tr}(\rho H^2)`$ for the initial finite-second-moment state, by the Poisson generating function. The bound controls energy. Averaging over arbitrarily small supports could still give infinite variance for the tensor readout.

**Covariance.** Push forward the spacetime, centres, frame marks and initial data by a time-orientation-preserving isometry $F$ to another such background. The free-field map $U_F$ is unitary by the mode formula. Spatial isometries intertwine $\omega$, and time translation acts by frequency phases, both lifted to Fock space. The geometric uniqueness of $u$ implies these are the required transformations on the product, up to a constant time offset. In particular $`H'=U_F H U_F^*`$. Volume, the frame probability, all the support and scale tests, and (19) are preserved. Radial transport intertwines the derivative $`F_*`$ and

```math
 A'_{Fx,\mu\nu}=U_F A_{x,\mu\nu} U_F^*,\qquad
 K'_{Fx}(z)=U_F K_x(z)U_F^*
```

in the transported basis. Functional calculus gives the second identity. The numerical entries in that basis stay the same, so $`Y'_{Fx}(F_*v,F_*w)=Y_x(v,w)`$. In arbitrary charts this is the ordinary covariant tensor transformation, including changes of time and space coordinates that mix the components. One pushes the event basis along too. Resetting it to the coordinate axes in each chart is not the prescription. Triad averaging removes any choice of initial spatial axes. Equations (3) and (18) then give equality of the pushed-forward probabilities and unitary transport of the posteriors. For example, if $\mathcal I_x(D)$ denotes the unnormalized state map integrated over a Borel set $D$ of tensor values, then

```math
 \mathcal I'_{Fx}(F_* D)(U_F\rho U_F^*)=U_F\mathcal I_x(D)(\rho)U_F^*
```

for transported marks and also after averaging their equivariant law. The order used to *evaluate* (18) need not be transported.

In fact the instrument and ordering proof apply on any smooth time-oriented globally hyperbolic background with covariantly marked events of finite slab count, causally disjoint support regions for incomparable tips, and covariant self-adjoint tensor smears with strongly commuting spectral measures across those regions. For example, on such a background consider a finite configuration of distinct tips equipped with future unit vectors and triads. Move a short proper time to the past on each marked geodesic and use the closed diamond between that point and the tip. Shrink a common length dyadically until the geodesic segments exist, the diamonds lie in normal neighbourhoods and all incomparable pairs of diamonds are causally disjoint. For the neighbourhood condition one can use normal images of balls in $g+2u^\flat\otimes u^\flat$ at each tip, of radius ten times the step. For small steps the diamonds fit by local light-cone bounds in normal coordinates and strong causality, which confines the diamonds to the chart. Finiteness and closedness of the causal relation ensure termination. Smooth bumps transported within these charts then give (11)'s geometric analogue. The existence of suitable self-adjoint, noncommuting field components on a general background remains a hypothesis of this extension.

## 6. Minkowski version, including boosts

One can also use the massive Minkowski vacuum on the entire spacetime with an active double cone $O=I^+(p)\cap I^-(q)$, $p\ll q$, transforming $p,q$ along with the model. Sample Poisson centres in $O$. There are finitely many, and almost surely no null pairs. At $x$ take $u_x=(x-p)/\sqrt{-(x-p)^2}$ and draw the triad in $u_x^\perp$. These local rest spaces can differ. For each $y$ evaluate the distances in (8) by decomposing $y-x$ in the rest space and time of **$x$**, omit the injectivity term and include $\sqrt{-(x-p)^2}$ in the minimum. This keeps the whole diamond (9) inside $O$. The transitivity argument of §2 works unchanged, without comparing the two triads. Use the inertial coordinates based on $u_x$ for (11) and $`H_x=I-u_x\cdot P_{\rm tot}`$ in (19), where $P_{\rm tot}$ is the free four-momentum with zero vacuum value. Use the $x$ rest frame only for that event.

For completeness, §3's estimates extend here directly. Use the plane waves $(2\pi)^{-3/2}e^{i\mathbf k\cdot\mathbf s}$ for the annihilation modes, their conjugates for the creation modes and $\omega_{\mathbf k}=(1+|\mathbf k|^2)^{1/2}$. The $L^2$ band argument for $B$ is unchanged. The pair kernel is bounded for any $N$ by
$`C_N\sqrt{\omega_{\mathbf k}\omega_{\mathbf l}}(1+\omega_{\mathbf k}+\omega_{\mathbf l})^{-N}`$
by integration by parts in time and the spatial $L^1$ norms of the compact coefficients. Hence it is square integrable with arbitrary polynomial weights. Frequency cutoffs replace finite-mode inputs in the limit arguments. For each fixed finite boost the two positive one-particle frequencies are comparable by constant factors, so the common smooth energy domain and graph estimates needed for products persist. The classical tests use smooth compact Cauchy data in the corresponding frames. The field intertwiner for proper orthochronous Poincaré transformations follows by writing the positive-frequency one-particle space with invariant measure $d^3\mathbf k/(2\omega_{\mathbf k})$ on the future mass shell, obtained by integrating $`\delta(k^2+1){\bf1}_{k^0>0}\,d^4k`$. Pullback and the translation phase are unitary there and lift to Fock space, transforming derivatives and $P_{\rm tot}$ tensorially. Thus $H_x$ also intertwines. This gives proper orthochronous Poincaré covariance of the family, including arbitrary boosts of $O$, and (18) between arbitrary ordered Cauchy surfaces. The uniform slab energy bound in §5 was for one common $H$ on the compact product.

The window supplies real geometric data. Even the single-event law works for given marked events without a window, but there is no claim of a normalized Lorentz-invariant draw of a timelike unit vector at an isolated unmarked Minkowski point. Indeed countably many disjoint boosts of a small rapidity ball rule out invariant probability on the unit hyperboloid, by transitivity and a countable cover. Nor is there a nonzero continuous compactly supported Lorentz-invariant scalar bump around such a point, since every nonzero vector has an unbounded orbit.

## 7. Comparison and scope

The question addressed is the supplied statement of [Physics Commons PC-4578](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4578) ([catalogue DOI](https://doi.org/10.5281/zenodo.25305117)). Its source, R. Muciño, E. Okon, D. Sudarsky and M. Wiedemann, [*Fully Self-Consistent Semiclassical Gravity*, §3, Eqs. (4)–(9) and pp. 9–10](https://arxiv.org/abs/2506.17149), describes a scalar Gaussian jump and raises the problem of using the components despite their incompatibility. The Born update, normalization requirement and spacelike exchange criterion are already present there. In this answer (2) uses $`K^*K`$ for a generally non-Hermitian amplitude, (4)–(7) establish a joint tensor readout including order-sensitive terms, (15)–(17) check actual stress components, and (8)–(9) supply the separation that pointwise locality alone would miss after smearing. The mixed commutator with the interaction density is zero in this free model.

The same authors' [*Demystifying Relativistic Quantum Collapse*, §§6.2 and 6.4](https://arxiv.org/abs/2608.26474) discusses geometric smearing and a proposal to assign an order to some conflicting supports and discard other conflicts. Here all centres survive on the indicated backgrounds, the support sizes are correlated instead, and every intermediate foliation uses its own crossing order. Composing causally disjoint operations in either order is also a familiar principle in field measurement theory, for example [Fewster and Verch, *Quantum fields and local measurements*](https://arxiv.org/abs/1810.06512). No physical probe implementation is needed for the stipulated objective instrument.

This solves the stated smooth-background existence and foliation question. It does not cover an infinite homogeneous Minkowski sprinkling with fixed smears, a Markov law for deriving the size from the centre and quantum state alone, or general interacting Tomonaga–Schwinger evolution. The separation and nonselective locality statements concern the designated regions. They do not prove no-signalling for arbitrary extra interventions spacelike only to the tips. No vacuum stability, macroscopic amplification theorem, semiclassical backreaction, or continuation through metric jumps is asserted.

## 8. What the verifier checks

Run `python3 -I -B -S verify_all.py` from the deliverable directory. It needs only the standard library. The calculations use integers and rational numbers. The verifier checks the two normalization integrals (factoring out $\sqrt\pi$ in the second), both variances, the 100 Fourier support patterns, tensor rank and transport under a rational boost, and all 45 coefficients of (17), whose minimum is $1/4$. It propagates the constants in §4's finite-width estimate, giving the common flat-space lower bound $643171/4194304$ for the normalized classical brackets at $\epsilon=2^{-27}r^2$ in the indicated range. It checks the following additional witnesses.

* **The continuous pointers.** Set $\sigma=1,d=2$ and use projections $P=(I+Z)/2,\ Q=(I+X)/2$ from the real Pauli matrices. For frequency $4$ the integral of $g(x)h(x-P)e^{-4ix}$ is $aI+\Delta P$, where

```math
  \Delta=\int_4^5 \widehat g(4-q)\widehat h(q)(e^{-iq}-1)\,dq
```

  and $a$ is the same integral with the last parenthesis replaced by one. Therefore at $(-4,4)$ the difference of the two joint characteristic operators from §1 is $|\Delta|^2[P,Q]/2$. Here the characteristic operator uses the kernel $`e^{-i(p_x x+p_y y)}`$ with no prefactor. On $[17/4,9/2]$ one has $\cos q\le0$ by $`3<\pi<4`$. The normalization constants exceed one, and $e^{-w}\ge1-w$ for $w\ge0$. Since the rest of the integral for $-\Re\Delta$ is nonnegative, this gives $|\Delta|\ge(1/4)(9/16)(1/16)(7/8)=63/8192$. The off-diagonal gap in absolute value is at least $3969/268435456$.
* **Exact Fourier series.** A separate periodic two-component analogue uses normalized Haar measure on each circle. Its low amplitudes at frequencies $-1,0,1$ are $2/3,1/3,2/3$ and high amplitudes at $4,5$ are $3/5,4/5$. The shifts are $\pi(I-Z)/2,\pi(I-X)/2$. Convolution computes every coefficient of $`K^*K`$, checking the identity integral, both marginals and an ordered mixed coefficient. Deliberately reversing the product or moving the high frequencies into the low band fails the corresponding check.
* **Histories.** Six centres include a spacelike pair just $1/1000$ from null separation. The test checks all 15 diamond pairs, rejects a fixed-radius substitute and uses two qubits for two causal chains meeting a shared future event. For one explicit set of circle readings it compares exact operator products, sequential densities and normalized posteriors in every linear extension. Reversing a timelike pair changes both the density and the posterior.

The finite models test the algebra. The analytic arguments in §§2–6 establish the continuum field and arbitrary-foliation claims. The verifier is a reproducible check of the specified identities, bounds and examples, with the operator-domain and field-theoretic arguments left to expert review.

