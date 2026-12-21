# PC-6633 | How much light would six-mode feedback need?

**Partial theoretical result.** The [benchmark](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6633) asks for calibrated data on one particle. No such data are supplied here. I solve a constrained optical collection and feedback problem for one triaxial particle, and give a prospective test of the six unconditional occupations. The numbers below are predictions and mathematical bounds.

## Result and scope

In the linear dipole model specified below, the **infimum fraction of the full solid angle** needed for all six means to be strictly below one lies in

```math
                   [0.196408258,\ 0.196408279].
```

This optimizes a common binary collection aperture of arbitrary shape, with both polarizations and all three colors. For two identical circular objectives looking along $+z,-z$, the **infimum vacuum numerical aperture of each** lies in

```math
                   [0.78620336,\ 0.78620342].
```

The limits include 100 ns latency, 70% feedback throughput after geometric collection, extra momentum diffusion equal to 20% of the recoil diffusion and a separate mean-square actuation constraint for each mode. The narrow intervals describe arithmetic precision at fixed inputs. There is no corresponding claim of fabrication accuracy.

Here are two feasible settings. Each occupation column uses a single configuration for all rows. Values in the last two columns are rounded **up**. The angle label $ij$ denotes rotation *in* that plane.

|Mode|Frequency (kHz), approx.|Recoil diffusion $B$ (s $^{-1}$), approx.|$n$ at NA 0.80|$n$ at NA $\sqrt3/2$|
|---|---:|---:|---:|---:|
|$x$|234.026|1761.35|0.79252|0.61963|
|$y$|318.390|2090.51|0.93404|0.70588|
|$z$|429.209|1674.09|0.25075|0.22090|
|$xy$|1308.826|1081.90|0.43113|0.35118|
|$xz$|2291.053|2457.42|0.93819|0.67384|
|$yz$|871.728|468.09|0.93609|0.67175|

The lower bounds cover causal force and torque feedback from **signal-quadrature records with independent imprecision**, as defined in §2. The upper bounds use homodyne detection and stable linear controllers. The choice of trap, recoil law, readout class, mechanical coordinates, loss, delay and actuation budget all matter. Cavities, measurement of recoil quadratures, squeezed input, parametric control and other traps are outside the converse. No joint ground-state probability is inferred.

### Comparison with the proposal and literature

* [Rademacher et al., §4.4.1](https://arxiv.org/abs/2507.20905) discuss multimode cooling and combining methods. For this question the test is $`n_i<1`$ for each mode. A thermal-state conversion to a ground-state probability would add a distributional assumption.
* [Pontin et al., Figs. 2–4](https://arxiv.org/html/2205.10193v1) show six-coordinate cooling. They report millikelvin-scale temperatures for two librations and discuss evidence for confinement of the remaining angle. This does not supply six resolved sub-unit occupations.
* [Troyer et al., Fig. 3 and §III, preprint](https://arxiv.org/abs/2509.13398v1) give simultaneous central values $1.02\pm0.08,\ 0.73\pm0.22$ for $\alpha,\beta$ at one detuning. The smaller individual minima belong to different settings. See also the [published paper](https://doi.org/10.1038/s41567-026-03219-1). Simply adding one torque loop to those data would still leave other occupations to certify.
* Six-mode feasibility in theory already has a concrete precedent. [Schäfer et al., Table I](https://arxiv.org/abs/2006.04090) predict $(0.1,0.1,0.9,0.3,0.9,0.24)$ for a slightly aspherical silicon particle in the weak-coupling treatment, with a caveat about two translations. See [Rudolph et al.](https://arxiv.org/abs/2104.13134) for the cavity theory. [Zhang et al.](https://arxiv.org/abs/2604.07971) treat six displacements of **two** particles.
* [Tebbenjohanns et al., p. 6 and Fig. 3](https://arxiv.org/abs/2109.08444) discuss two angular signals and the familiar recoil-limited efficiency threshold $1/9$. Related work treats [position readout](https://arxiv.org/abs/1907.12838), [feedback on all mechanical degrees](https://arxiv.org/abs/2306.16598) and [the choice of feedback energy reference](https://arxiv.org/abs/2609.18195). The [Gao et al. experiment](https://doi.org/10.1103/PhysRevResearch.6.033009) reports 0.5% measurement efficiency in its backward detection scheme. The throughput and mode sorting here are ambitious design assumptions.

I take the allowed all-feedback route. The improvement over a scalar efficiency estimate is a necessary **and** sufficient collection bound for one shared pupil, including finite measurement strength, delay and control power. The elementary weak-measurement estimate with these losses and extra diffusion would require a geometric fraction above $1.2/(9\cdot0.7)=4/21$ per mode. The actual requirement for $x$ exceeds 0.21969747. An angularly uniform allocation therefore wastes light. The optimized common aperture redistributes the information. This is a different optimization from the bimodal-cavity entry point. I claim no improved experimental record or general priority.

## 1. One mechanical and optical model

Take the three lab axes in order $x,y,z$. Use a rigid homogeneous ellipsoid of semiaxes $(50,40,30)$ nm, density $\rho=2200$ kg/m³, volume $`V=4\pi r_x r_y r_z/3`$, mass $m=\rho V$, and principal real polarizabilities $`\epsilon_0 V a_i`$ with $a=(1,0.9,0.8)$. These are effective inputs for a lossless anisotropic dielectric. No identification with the dielectric tensor of a specific sample is assumed. The principal axes of inertia and polarizability coincide. The rotational inertia for plane $ij$ is $`I_{ij}=m(r_i^2+r_j^2)/5`$, by integration over the unit ball followed by scaling.

Use three plane standing waves with a common antinode. The index $h$ is the propagation axis, $p_h$ is the direction of linear polarization, $k_h$ is the vacuum angular wavenumber and $`w_h=\epsilon_0 |E_h|^2/4`$ uses the peak complex electric field at the antinode.

| $h$ | $p_h$ | $k_h$ (m $^{-1}$) | $w_h$ (J/m³) |
|---|---|---:|---:|
| $x$ | $y$ |4,002,000|165|
| $y$ | $x$ |4,001,000|275|
| $z$ | $x$ |4,000,000|500|

Treat carriers as orthogonal and average out their beats. The ideal local Rayleigh model neglects absorption, finite-size corrections, dispersion, spin, beam imperfections, nonlinear excursions, internal modes and motional coupling beyond quadratic order. In particular $`k_{\max}r_{\max}=0.2001`$, so a real optical calculation would need to check finite-size errors. There is no claim about initial loading or global capture in the lattice.

For orientation matrix $\mathcal R$, put $`A=\mathcal R\,{\rm diag}(a)\mathcal R^T`$. The dipole potential is

```math
 -V\sum_h w_h \cos^2(k_h x_h) A_{p_h p_h}.
```

Write $`W_i=\sum_{h:p_h=i} w_h`$. At alignment a small $ij$ rotation by $\theta$ changes $A_{ii}$ by $`-(a_i-a_j)\theta^2`$ and $A_{jj}$ by the opposite to second order. Indeed $`A_{ii}=a_i+\sum_{j\ne i}(a_j-a_i)\mathcal R_{ij}^2`$. All mixed quadratic terms vanish. This gives

```math
 m\Omega_h^2=2V w_h a_{p_h} k_h^2,\qquad
 I_{ij}\Omega_{ij}^2=2V(W_i-W_j)(a_i-a_j).
```

Both orderings are strict since $W=(775,165,0)$. Thus all six normal modes have positive curvature, including rotation around the longest axis. The three wave phases translate the minima independently. Small polarization changes of the waves along $z,y,x$ couple respectively to $xy,xz,yz$ through the off-diagonal entries of $A$, which have nonzero slopes $`a_i-a_j`$ up to sign. These give six independent additive controls to first order. I assume calibrated actuation with any direct optical feedthrough removed and no additional noise outside the stated budget.

### The common radiation patterns

Let $d\sigma=d\Omega_{\rm solid}/(4\pi)$, $\nu$ a unit observation direction, $`s_i=\nu_i^2`$, $`d_i=1-s_i`$, and $\Pi_\nu=1-\nu\nu^T$. Use the free-space electric dipole photon amplitude per square root time and normalized solid angle

```math
 L_h(\nu)=\sqrt{\frac32\frac{V^2 w_h k_h^3}{3\pi\hbar}}\,
 e^{-ik_h\nu\cdot x}\cos(k_h x_h)\Pi_\nu A e_{p_h}.
```

This specifies the scattering assumption completely. Its squared norm integrates at equilibrium to $`V^2 w_h k_h^3 a_{p_h}^2/(3\pi\hbar)`$, since $`\int d_i\,d\sigma=2/3`$. This is the oscillating dipole power $`c_{\rm light} k^4|p|^2/(12\pi\epsilon_0)`$ divided by photon energy, with $p=\epsilon_0 VA E$.

The derivative in translation $i$ multiplies the equilibrium field by $`-ik_h\nu_i`$. For rotation $ij$ the derivative replaces $A e_i$ by $`(a_i-a_j)e_j`$ and $A e_j$ by $`(a_i-a_j)e_i`$ up to a common sign, and is zero on the third polarization. Put

```math
 U_j=a_j^2\sum_{h:p_h=j} w_h k_h^5,\qquad
 v_j=\sum_{h:p_h=j} w_h k_h^3.
```

The unnormalized squared derivative patterns after dropping modewise constants are

```math
 F_i=s_i\sum_j U_j d_j,\qquad F_{ij}=v_i d_j+v_j d_i .
```

Denote $`N_l=\int F_l\,d\sigma`$, $`P_l=F_l/N_l`$. Then

```math
 N_i=(4\textstyle\sum_j U_j-2U_i)/15,\qquad
 N_{ij}=2(v_i+v_j)/3.
```

In general

```math
 \int \prod_i s_i^{m_i}d\sigma =
 \frac{\prod_i(2m_i-1)!!}{(2\sum_i m_i+1)!!},
 \qquad (-1)!!=1 .
```

To see this, integrate a product of even powers of three independent standard Gaussians by parts, giving the numerator. Their direction is uniform independently of radius. Integration by parts of the radial moment with density proportional to $r^2 e^{-r^2/2}$ gives the denominator.

For an intensity mask $0\le M(\nu)\le1$, the geometric information fraction is

```math
                      f_l=\int M P_l\,d\sigma .
```

A binary mask collects a fraction $`\int M\,d\sigma`$ of $4\pi$. Importantly, on any mask invariant under the three coordinate reflections all six complex derivative fields are mutually orthogonal. Two translations have a cross term odd in a coordinate. Two distinct angles can have a common carrier only through a shared polarization, and the two outgoing dipoles then have inner product $`-\nu_i\nu_j`$ for distinct $i,j$. Translation–angle terms are odd under inversion. This proves simultaneous attainability by projecting onto orthogonal modes with the respective homodyne phases. Equivalently one may sort within each carrier and combine independent records with squared gains added. Equal *intensity* patterns $`P_{xz}=P_{yz}=\tfrac32 d_z`$ still represent distinct channels here.

## 2. Measurement convention and resource limits

For each mechanical coordinate $Q$ use generalized mass $`m_*`$ equal to $m$ or $I_{ij}$. Set $`q=Q\sqrt{m_*\Omega/\hbar}`$, $`p=P_{\rm mech}/\sqrt{\hbar m_*\Omega}`$ and $X=(q,p)^T$. Thus $[q,p]=i$, vacuum variances are $1/2$, and

```math
            n=(\mathbb E\|X\|^2-1)/2 .
```

All moments are symmetrically ordered and unconditional, referred to the fixed equilibrium of the unmodulated trap.

Linearize the scattering coupling in these coordinates. A real coupling $`\sqrt{B}\,q`$ to vacuum has dissipator $-B[q,[q,\cdot]]/2$, adding $B$ per second to $\langle p^2\rangle$, or $B/2$ phonons per second. In the signal quadrature the output drift is $`2\sqrt B\,q`$ in unit white noise. These conventions also follow by coupling successive vacuum probes of variance $1/2$ in both quadratures through $`\exp(-i\sqrt{2B\,dt}\,q p_{\rm probe})`$. The pointer shift is $`\sqrt{2B\,dt}\,q`$, the momentum kick is $`-\sqrt{2B\,dt}\,p_{\rm probe}`$, and the two incoming symmetrized noises are independent in the Gaussian Wigner representation. Linear phase-space transformations and marginalization of the measured quadrature give the classical Gaussian moment model used below. Applied forces are known translations conditional on previous records. Optical loss mixes in independent vacuum. The full-sphere orthogonality just proved yields independent recoil channels.

Hence $B$ is the squared full-field derivative norm times $`\hbar/(m_*\Omega)`$. Defining $R=B/\Omega$ gives the convenient dimensionless formulas

```math
 R_i=\frac{V}{3\pi}\frac{(3/2)N_i}{2 w_i a_{p_i} k_i^2},\qquad
 R_{ij}=\frac{V}{3\pi}
 \frac{(v_i+v_j)(a_i-a_j)^2}{2(W_i-W_j)(a_i-a_j)} .
```

The factor $3/2$ cancels the angular average for an outgoing dipole in the rotation formula. For translations $`(3/2)N_i=\sum_j U_j(2-\mathbf1_{i=j})/5`$, so the three normalized directional shares of any one dipole sum to one.

Two physical scale checks help interpret the design. First, $`n<1`$ implies $`\mathbb E q^2<3`$. With $`m>5.5\cdot10^{-19}`$ kg, $I_{ij}\ge m(40^2+30^2)10^{-18}/5$ in SI units and $`\hbar<1.1\cdot10^{-34}`$ J s, the frequency bounds imply RMS translations below 21 pm and RMS angles below $0.00048$ rad. These support a local expansion for the cooled motion but do not bound rare escapes. Second, the allowed extra diffusion in the white-noise design corresponds to an extra heating rate $0.1B$ in phonons per second. The tightest absolute allowance is only about 46.8 phonons/s for $yz$.

From now on time within any one loop is in units of $\Omega^{-1}$. Put

```math
 J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\quad e=(0,1)^T,\quad
 D=1.2R,\quad \lambda=4(0.7) f R,\quad H=(\sqrt\lambda,0),\quad
 \delta=10^{-7}\Omega .
```

Here $D-R$ is independent white force noise. The scalar experiment is

```math
 dX=(JX+e u)\,dt+\sqrt D\,e\,dW,\qquad
 dY=HX\,dt+dV_0 .
```

The two Wiener processes are independent. Commands use records only through $t-\delta$. We require

```math
 \mathbb E u^2\le C=5\cdot10^{-6}
```

in steady state, separately per mode. In SI units multiply $u$ by $`\sqrt{\hbar m_*\Omega^3}`$ for force or torque. This is an RMS specification with no peak limit. We consider causal well-posed controllers with finite steady second moments independent of the finite Gaussian preparation. There is no damping bath besides the modeled feedback, and no zero-delay feedthrough of white noise into the controls.

For clarity, the multichannel class for the converse allows fixed linear signal mixtures in independent unit white imprecision, independent also of all force noises. In physical time the squared norm of each whitened observation column for $q_l$ is at most $`4(0.7) f_l B_l`$. This follows for such homodynes from projection of the optical derivative field and taking its measured real quadrature. The class excludes readouts exploiting imprecision–recoil correlations.

To bound a mode, grant the controller all other independent mechanical initial conditions and force histories. Using the known controls, the corresponding trajectories can be reconstructed and their signals subtracted from the available records. Conversely the original records can be reconstructed causally from the subtracted ones and this side information, by running the original control law. Project the remaining white measurements along their single signal column. Orthogonal records are independent randomization. After time rescaling this gives at most the scalar experiment above. A stronger scalar observation can always be degraded by attenuation and independent noise. This argument works even for nonsymmetric pupils. For the symmetric pupils used for achievability, six independent scalar experiments are available simultaneously.

## 3. Exact finite-delay, force-limited cooling

Here is a derivation of the scalar optimum for these parameters. Take $`f>0`$. With zero information and $`D>0`$, uncontrolled uncertainty grows without bound. Define

```math
 c_0=\frac{D}{1+\sqrt{1+\lambda D}},\quad
 a_0=\sqrt{2c_0/\lambda},\quad b_0=a_0(1+\lambda c_0),\quad
 P_0=\begin{pmatrix}a_0&c_0\\c_0&b_0\end{pmatrix},\quad K=P_0H^T .
```

Direct multiplication gives

```math
 JP_0+P_0J^T+D ee^T-KK^T=0,\quad
 \det P_0=D/\lambda\ge 1/4,\quad \|K\|^2=D .
```

The instantaneous filter obeys

```math
 d\widehat X=(J\widehat X+e u)dt+K\,dI,\qquad
 dI=dY-H\widehat X dt .
```

Indeed the error $E=X-\widehat X$ has drift $F=J-KH$ with noise $`\sqrt D e\,dW-K\,dV_0`$. Its covariance stays at $P_0$ if initialized there. For $`t>s`$ the cross covariance of $E(t)$ with $dI(s)$ is
$e^{F(t-s)}(P_0H^T-K)ds=0$. These variables are jointly Gaussian because the controls cancel in the error equation. Thus the innovation is white with unit variance rate, independent of the past, and the error is independent of the available innovation history. The filter and feedback reconstruct the measurement history from innovations and vice versa. Extra independent randomness can be conditioned upon. This proves the filtering assertion for the preparation needed for the converse. The constructed controller forgets initial errors since $F$ is stable.

Write $S(t)=\exp(Jt)$, with first row $(\cos t,\sin t)$. The available predictor is

```math
 Z(t)=S(\delta)\widehat X(t-\delta)+
 \int_{t-\delta}^t S(t-r)e\,u(r)\,dr .
```

Everything in the control integral is known. Its prediction error consists of the rotated old filter error and the intervening force noise. It has zero conditional mean and trace of covariance
$`T_0=a_0+b_0+D\delta`$. Differentiation gives

```math
 dZ=(JZ+e u)dt+w\,dI(t-\delta),\quad
 w=S(\delta)K=(l,m')^T,\qquad
 2n+1=T_0+\mathbb E\|Z\|^2 .
```

This predictor accounts for the feedback delay without replacing it by a small phase expansion.

### Constructive upper bound and matching converse

Choose $`b>0`$, $j=\sqrt{4+b^2}-2$, so $b^2=j^2+4j$. Apply $`u=-j Z_q-b Z_p`$. The closed drift $A_c=J-e(j,b)$ has positive determinant $1+j$ and negative trace $-b$. Together with the stable filter and the finite prediction interval this gives a stable loop. In detail, the filter error evolves autonomously, the predictor is stable driven by delayed error and shot noise, and the state is the sum of the predictor and its finite-interval error. Stationarity of $`Z_q^2,Z_p^2,Z_qZ_p`$ gives the entries of $\mathbb E ZZ^T$

```math
 t=-l^2/2,\quad
 p_2=\frac{(1+j)l^2+(m')^2}{2b},\quad
 q_2=\frac{p_2-bt+l m'}{1+j},
```

where $t$ is the off-diagonal entry. Consequently

```math
 U_b=j^2 q_2+2jb t+b^2p_2,\qquad
 n_b=(T_0+q_2+p_2-1)/2 .                                      \tag{1}
```

For the converse put $\gamma=1/(j^2+2j)$ and

```math
 L=\gamma\begin{pmatrix}(1+j)b&j\\j&b\end{pmatrix}.
```

Then $J^TL+LJ+{\bf1}-Lee^TL/\gamma=0$, where ${\bf1}$ is the identity. The mean increment of $Z^TLZ$ vanishes in stationarity. Completing the square yields

```math
 \mathbb E(\|Z\|^2+\gamma u^2)
 =w^TLw+\gamma\mathbb E(u+j Z_q+b Z_p)^2 .
```

The same identity holds in the long-time average by dividing the endpoint term by elapsed time. Therefore **every** allowed controller satisfies

```math
                 n\ge (T_0+w^TLw-\gamma C-1)/2 .               \tag{2}
```

The right side equals $n_b$ when $U_b=C$. Such a $b$ exists for every $`f>0`$ in this design. As $b\downarrow0$, $j=O(b^2)$, $`p_2,q_2=O(1/b)`$ and $U_b\to0$. At $b=0.12$, stationarity of $`\|Z\|^2`$ gives $\mathbb E Z_p u=-D/2$, so

```math
 U_b\ge D^2/(4p_2)\ge bD/[2(1+j)]>C .
```

The last step uses $`j<0.004`$ and the verified $`R>0.000085`$. Continuity gives a crossing. Thus the constrained optimum follows from a scalar root, even allowing nonlinear causal force controllers in the stated class.

The optimum is nonincreasing in $f$ by degradation. It is continuous on $`0<f\le1`$. Indeed along any converging sequence with positive limit select roots in $(0,0.12]$. The small- $b$ limit of $U_b$ is uniform since $`\|w\|^2=D`$, so the roots stay away from zero. Every convergent subsequence of roots gives a root and the same optimal value at the limit. Hence for each mode there is a threshold $t_l$ with feasibility exactly $`f_l>t_l`$, once both failure and success have been exhibited.

### Certified thresholds and spectral separation

For each row the verifier applies (2) at the left endpoint and (1) at the right, using the same $b$ in both. It proves the lower bound is strictly above one on the left and both $`U_b<C`$, $`n_b<1`$ on the right.

|Mode|Lower endpoint|Upper endpoint|Certificate $b$|
|---|---:|---:|---:|
|$x$|0.219697477|0.219697497|0.006956967|
|$y$|0.212133594|0.212133614|0.007974607|
|$z$|0.197724944|0.197724964|0.013424639|
|$xy$|0.190799796|0.190799816|0.063356617|
|$xz$|0.191044344|0.191044364|0.048808460|
|$yz$|0.190611539|0.190611559|0.097625933|

For the **two working settings** in the opening table use $0.8$ times the certificate $b$ values, recomputing $j$ and using the full available $f_l$ at that setting. Their powers are all below $4.01\cdot10^{-6}$. For fixed controllers the same upper bounds on occupation and power hold if the extra independent white noise is replaced by independent stationary additive noise whose spectral density is bounded by that white level. This follows by integrating the input spectrum times the squared transfer magnitude of each stable scalar loop. The converse and the statistical test below use the white model.

For resolution use disjoint frequency bands extending at least twice the absolute real part of each oscillatory pole on either side of its imaginary frequency. In local time the poles of the predictor and filter error are respectively

```math
 -b/2\ \pm i\sqrt{1-j^2/4},\qquad
 -\lambda a_0/2\ \pm i\sqrt{1+\lambda c_0/2}.
```

The delay and finite integrals in the triangular realization add no poles. For $`0<b\le0.12`$, $`\lambda a_0\le\sqrt{\lambda D}<0.0023`$, both centers are within 0.001 of unity. The verifier checks that the six intervals $`[0.879,1.121]\Omega_l/(2\pi)`$ are disjoint. The optical channels also separate spatially. This is a linear modal resolution criterion. An observed spectrum must still be checked for extra lines and drift.

## 4. Optimizing a single collection aperture

### Arbitrary shape

Use the column $`P=(P_x,P_y,P_z,P_{xy},P_{xz})^T`$ and let $`G=\int PP^T\,d\sigma`$. Since $`P_{yz}=P_{xz}`$ and $`t_{yz}<t_{xz}`$, the five corresponding thresholds $`t_*`$ suffice. A key identity in this geometry is

```math
           \alpha^TP=1,\qquad \alpha=G^{-1}(1,1,1,1,1)^T>0.    \tag{3}
```

For intuition, adding the three raw translation patterns gives $`U_x d_x+U_y d_y`$. Adding $`(U_x-U_y)/(v_x-v_y)`$ times $F_{xy}$ equalizes the two coefficients. Adding a positive multiple of $F_{xz}$ then produces a multiple of $\sum d_i=2$. The verifier constructs the five polynomials as symmetric forms $s^T C_l s$ by using $\sum s_i=1$, integrates their products by the sphere formula and checks nonsingularity of $G$ and (3) coefficient by coefficient over the rationals. The weights are approximately
$(0.0732845,0.118335,0.127746,0.347301,0.333333)$.

By the scalar converse, integrating (3) against any feasible mask gives

```math
                 \int M\,d\sigma>\alpha^T t_* .               \tag{4}
```

The informational requirements for different modes might in principle be incompatible. The following construction proves sharpness.

For any column $`z_*`$ in the five threshold intervals, start with the signed function $`B_*(s)=P^T G^{-1} z_*`$. Its five moments $`\int P B_*\,d\sigma`$ are exactly $`z_*`$, but it can be negative near the $x$ poles. Let

```math
 L_*(s_x)=0.076+0.984s_x-1.253s_x^2 .
```

The coefficient matrix of $`L_*`$ after homogenization is

```math
 \begin{pmatrix}
 -0.193&0.568&0.568\\
 0.568&0.076&0.076\\
 0.568&0.076&0.076
 \end{pmatrix}.
```

The verifier proves **every** coefficient of $`B_*-L_*`$ lies strictly between 0 and 0.154 throughout the interval box. The same holds pointwise because $`s_i s_j\ge0`$ sum to one over ordered pairs.

Replace $`L_*`$ by a positive step function of $r=|\nu_x|$, which is uniform on $[0,1]$. Start at 0.01 everywhere and add constants $h_i$ on the three consecutive intervals with endpoints $e=(0,0.3,0.6,0.8)$. Choose them by

```math
 \sum_{i=1}^3 h_i(e_i^j-e_{i-1}^j)/j
 =0.066/j+0.984/(j+2)-1.253/(j+4),\qquad j=1,3,5.
```

These are about $0.0221775,0.3277804,0.1920632$, all strictly between 0 and 0.33 by rational elimination. This matches the moments against $1,r^2,r^4$. Given $r$, the remaining coordinates lie uniformly on a circle of radius $\sqrt{1-r^2}$, so each conditional mean of $P_l$ is a polynomial of degree at most two in $r^2$. Thus replacing $`L_*`$ by the step function preserves every required moment and produces a reflection-symmetric mask $M_0$ between 0.01 and 0.494.

Here is a way to realize exactly the same moments with an open-or-closed pupil. With $g=s_z^3$ minimize over $\xi\in\mathbb R^5$

```math
            \xi^T z_*+\int (g-\xi^TP)_+\,d\sigma .
```

A minimizer exists. Substitution of $`z_*=\int M_0P`$ bounds the objective below by $`0.01\int|\xi^TP|\,d\sigma`$ since $g\ge0$. The latter integral is a norm by nonsingularity of $G$ and has positive minimum on the Euclidean unit sphere. This lower bound gives coercivity, and the objective is continuous. The zero set of $g-\xi^TP$ has area zero. In coordinates $`s_x,s_y`$ on the simplex it is a nonzero cubic with a nonvanishing cubic part. Outside finitely many exceptional slices, a nonzero polynomial in one variable has only finitely many roots, and the spherical area measure is absolutely continuous inside the simplex by the coordinate change on each octant. Boundaries have area zero. Differentiating under the integral by bounded convergence at the minimum now gives

```math
             \int P\,{\bf1}_{g>\xi^TP}\,d\sigma=z_* .
```

This is a binary, reflection-symmetric pupil. Take $`z_*`$ just above $`t_*`$ within the box, possible because both endpoint tests are strict and the scalar optimum is continuous. Orthogonal homodynes and the scalar controllers then work simultaneously. Equations (3) and (4) prove the exact infimum $`\alpha^T t_*`$. The verifier encloses it by weighting the endpoint intervals. The strict inequality in the benchmark matters at the infimum.

A simpler explicit near-optimal pupil takes six equally spaced azimuthal sectors centered at multiples of $\pi/3$, each of width $0.220(2\pi/6)$ at every polar angle about $z$. Its azimuthal harmonics below order six vanish except the constant. All six patterns have order at most four, so all fractions equal 0.220. It respects all three reflections and passes with the certificate gains. The same construction at any fractional width $a$ shows that the largest possible minimum geometric fraction at area $a$ is exactly $a$, by (3). The tighter area result above exploits *unequal* required fractions.

### Two circular objectives

Take $|\nu_z|\ge c$, so ${\rm NA}=\sqrt{1-c^2}$. With $g_i=(1-c^{2i+1})/(2i+1)$, the masked moments of $`s_i s_j`$ form the matrix

```math
 \begin{pmatrix}3h&h&t\\h&3h&t\\t&t&g_2\end{pmatrix},
 \quad h=(g_0-2g_1+g_2)/8,\quad t=(g_1-g_2)/2 .
```

This follows by averaging $\cos^4\phi$ and $\cos^2\phi\sin^2\phi$ over azimuth and integrating in $|\nu_z|$. Contract this matrix with the coefficient matrices in (3). The limiting pair of patterns gives $`f_{xz}=f_{yz}=1-3c/2+c^3/2`$. All fractions increase with aperture. At $c=0.61796779$ all exceed their respective upper endpoints. At $c=0.61796785$ the $xz$ fraction is below its lower endpoint. These checks give the NA interval quoted above. At $c=0.62$, (2) alone guarantees $`n_{xz}>1.0074257`$. The negative control verifies rejection of that aperture.

## 5. A prospective simultaneous thermometry test

The following construction explains how a data set could challenge the prediction. It never uses the feedback detector's in-loop noise floor for thermometry. The confidence statement is conditional on the calibration, stationarity and noise assumptions below.

Use the larger working aperture, $c=1/2$. Reserve a separate 20% of collected light for an out-of-loop signal quadrature with the same mode sorting. The aggregate throughput assumption is 70% feedback, 20% monitor and 10% loss. In local time its record is

```math
 dY_o=\sqrt{\lambda_o}\,q\,dt+dV_o,\qquad \lambda_o=4(0.2) f R .
```

The imprecision is unit white and independent of the motion, actuation and feedback imprecision. Splitting a coherent signal with independent vacuum at the other port has this property in the model. All scattered light already counts in $B$.

For a real experiment one would need to measure the six-mode response matrix by calibrated weak forces and torques, identify normal coordinates and inertias, determine gains in $q$ units and verify the shot-noise levels, delays, command-to-force transfer and leakage. One would also need a lower bound on diffusion, for example by independently calibrating scattered photon fluxes and patterns. The collection factors alone cannot calibrate actual instrumentation.

### Removing the effect of the commands within each window

Start at a stationary time called 0 and take $T$ a positive integer multiple of $\pi$. Form a two-vector from the logged delivered force and monitor

```math
 Y_*=\frac{2}{T}\int_0^T
 \binom{\cos t}{\sin t}
 \left[\frac{dY_o(t)}{\sqrt{\lambda_o}}
       -\left(\int_0^t\sin(t-r)u(r)\,dr\right)dt\right] .
```

Variation of constants cancels the command exactly, even though it depends on previous measurements. The two harmonics have Gram matrix $(T/2){\bf1}$. Thus $`Y_*`$ is the **actual closed-loop state at the start** plus independent contributions from subsequent diffusion and monitor shot noise. If $`\mu=\mathbb E\|Y_*\|^2`$, then

```math
 \mu=2n+1+D\,J_T+S_T,\qquad
 J_T=T/3+1/T,\qquad S_T=4/(T\lambda_o).                         \tag{5}
```

Indeed, for noise entering at $r$, rotate the two harmonics by $-r$ and write $h=T-r$. The diffusion kernel then has components $(\sin^2 h,h-\sin h\cos h)/T$. Its squared norm integrates to
$`\int_0^T(h^2-h\sin 2h+\sin^2 h)\,dh/T^2=J_T`$. The direct shot noise contributes $2/(T\lambda_o)$ per component. This identity includes kinetic energy without a thermal or equipartition assumption, a linewidth fit or truncation of sideband tails.

### One correlated record

Take $N=140000$ windows for each mode under the same stationary setting, with

```math
 T=\pi\left\lceil\frac{5}{2R\pi}\right\rceil,\qquad
 \text{gap between windows}=\delta+\frac{24}{\lambda a_0}.
```

Different modes can use concurrent windows. Rounding $T$ up by an additional half-cycle is harmless if it is used consistently. The longest schedule including a final gap is under 7753 s. This is a model-based design time, with no allowance for interruptions or drift.

Here are details justifying the correlation allowance. Assume the ideal stationary Gaussian linear loop. Set $d=\lambda a_0$. The two drifts obey

```math
 \|e^{Fv}\|\le3e^{-dv/2},\qquad
 \|e^{A_cv}\|\le3e^{-bv/2},\qquad v\ge0 .
```

In fact for either drift $A$ with eigenvalues $-h\pm i\omega$, its exponential is $e^{-hv}({\bf1}\cos\omega v+(A+h{\bf1})\sin(\omega v)/\omega)$ by squaring $A+h{\bf1}$. The Frobenius norm of $A+h{\bf1}$ is below 1.5 from the entries above and $`\omega>0.999`$. Here $`b>d`$.

Let a window end at time $t$, with measured vector $Y_1$, and another start at $t+g$, $g\ge\delta$. Write $v=g-\delta$. The latter measurement has cross covariance with $Y_1$ only through its starting state. For this cross covariance, the only terms of $X(t+g)$ that need be kept are

```math
 e^{A_c v}Z(t+\delta)
 +S(\delta)e^{Fv}E(t)
 +\int_0^v e^{A_c(v-r)}wH e^{Fr} E(t)\,dr .
```

To see this, propagate the predictor from $t+\delta$, use $`dI=HE\,dt+dV_0`$ at the delayed times, and propagate the instantaneous error from $t$. All omitted increments are supported after $t$ and independent of $Y_1$. Both $`\mathbb E\|Z\|^2`$ and $`\mathbb E\|E\|^2`$ are bounded by $`\mathbb E\|X\|^2\le\mu`$ by conditional projection. Cauchy–Schwarz therefore bounds the block cross covariance in operator norm by

```math
 \mu\left(6+\frac{18\sqrt{\lambda D}}{b-d}\right)e^{-dv/2}.
```

The verifier bounds the parenthesis by 20 at the working setting. At separation $k\ge1$ windows this gives at most $20\mu e^{-12k}$. Each diagonal block has norm at most $\mu$. By the block row sum bound (apply the eigenvector equation to its largest block), the full covariance has norm at most $1.01\mu$, since $`e^{12}>10^5`$. Its trace is $N\mu$.

For $`A_N=N^{-1}\sum\|Y_*\|^2`$ and $`0<\epsilon<1`$,

```math
 \Pr\{|A_N/\mu-1|>\epsilon\}
 \le 2\exp\!\left[-\frac{N\epsilon^2}{4(1.01)(1+\epsilon)}\right].
```

For completeness, diagonalization expresses the centered sum as $`\sum_i d_i(G_i^2-1)`$ for independent standard real Gaussians and covariance eigenvalues $0\le d_i\le L=1.01\mu$. Gaussian integration and the power series for the logarithm bound the log moment generating function at either sign of $s$ by $s^2\sum d_i^2/(1-2sL)$ for $`0<s<1/(2L)`$. Use $\sum d_i^2\le LN\mu$ and exponential Markov with $s=\epsilon/(2L(1+\epsilon))$.

Take $\epsilon=0.013$. A union bound across all six gives failure probability below 0.037018, without assuming independence across modes. Suppose the actual reconstructed vectors differ from their calibrated ideal versions by at most $\Delta=0.01$ in RMS Euclidean norm over the windows of each mode. This calibration tolerance **requires independent verification**. For the measured mean square $\widetilde A_N$ the triangle inequality and (5) then give simultaneous upper limits

```math
 n\le \frac12\left[
       \frac{(\sqrt{\widetilde A_N}+\Delta)^2}{1-\epsilon}
       -R J_T-S_T-1\right] .                                    \tag{6}
```

Only the floor $D\ge R$ is subtracted. Shot-noise and recoil subtractions require valid lower bounds in the calibrated convention. If the calibration bounds themselves are probabilistic their failure probabilities must be added. The statistical argument also requires the Gaussian and covariance bounds, which would need validation independently of any desired cooling conclusion.

For **forecasting only**, on the same event one has $\sqrt{\widetilde A_N}\le\sqrt{(1+\epsilon)\mu}+\Delta$. Insert this in (6) with the predicted $\mu$. The six upper limits would be below $0.864,0.972,0.410,0.565,0.950,0.948$, respectively. No measured values are substituted. In particular the verifier's forecast cannot certify a laboratory run.

## 6. Reproduction and remaining work

Run the following in the directory containing the three deliverables.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -S -B verify_all.py > verification_output.txt
~~~

The verifier uses the Python standard library (3.8 or newer), explicit exceptions and an optimization-mode guard. Geometry and moment elimination use exact fractions. Other calculations use rational intervals rounded outward at $10^{-36}$, integer square-root enclosures, and sine and cosine through Taylor degree 37 with error at most $2^{38}/38!$ on the tested range. For $\pi$ it uses $16\arctan(1/5)-4\arctan(1/239)$ with alternating-series bounds. The identity follows by the tangent doubling and subtraction formulas with $4\arctan(1/5)-\arctan(1/239)$ in the first quadrant and tangent one. Positive partial sums lower-bound exponentials. The negative control is an infeasible aperture run through the same acceptance test. The program checks the finite certificates. The continuous arguments are given above.

**What remains open here.** No particle was trapped, no six-channel optical and mechanical transfer matrix measured, and no calibrated steady record analyzed. Realizing a stable common antinode, separating and detecting the required spatial modes at the assumed throughput, maintaining the heating budget and checking the harmonic and dipole approximations over the record are substantive experimental requirements. A positive answer to PC-6633 still requires one such simultaneous measurement.
