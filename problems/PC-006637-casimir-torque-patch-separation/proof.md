# PC-6637 — What a static torque scan can distinguish

**Partial result.** No new vacuum measurement is reported. This is a calculation for the entry point and an identifiability result for the proposed measurement. Even a noiseless, spatially averaged torque curve can have an electrostatic explanation.

## Main results

Take two touching 72 nm radius silica spheres in vacuum above a homogeneous uniaxial half-space at 300 K. The dumbbell axis lies in the plane of the surface. The angle $\theta$ runs from the in-plane optical axis toward the particle axis. The height $d$ is measured from the center of the dumbbell. At $d=400$ nm the closest gap is 328 nm.

* The retarded equilibrium electric dipole calculation below gives

```math
  \boxed{\tau_z(400\ {\rm nm},\theta)\simeq
     -2.03708\,10^{-25}\sin(2\theta)\ {\rm N\,m}.}
```

  Alignment with the optical axis is stable at this height for the specified optical constants.
* In the leading electrostatic model of Section 2, the **minimum RMS surface potential** needed to imitate all five angular curves with patches alone is between **17.3568 and 17.3569 mV**. Allowing an unknown permanent-dipole image torque lowers the minimum to **8.30148–8.30153 mV**. These bounds cover arbitrary stationary patch spectra, including oriented patterns.
* Section 3 proves a stronger ambiguity. With a free image term, one fixed, finite-variance patch spectrum reproduces the entire predicted angular curve at **every positive height** in the model. The minimum RMS for this continuous match is **30.08–30.96 mV**. With the image term independently removed, exact imitation on any open interval of heights is impossible for finite RMS. This latter uniqueness is unstable over a finite height range.
* Section 4 gives a way to separate the signals locally. With calibrated response matrices, 20 torque readings at each position and angle suffice in a point electrostatic model including repeated reflections. The reconstruction uses both senses of the body axis, two in-plane bias directions and two optical powers. It has an explicit deterministic error bound.

The voltage figures quantify what it takes to match predicted data under a zero-Casimir hypothesis. They are neither measured patch levels nor universal tolerances for an experiment.

### Relation to the evidence

[Xu and Li, Phys. Rev. A 96, 033843](https://doi.org/10.1103/PhysRevA.96.033843) ([preprint, Table I and Figs. 3, 6–10](https://arxiv.org/abs/1704.08770)) studied a thin silica cylinder, including the effects of a reflected laser and a circular potential patch. Their simulated spatial averaging exploits sign changes for that patch. The examples here have a nonzero average even over the whole plane. The optical-power extrapolation below has different assumptions from their pulsed proposal.

[Ju et al., Nano Letters 23, 10157–10163](https://doi.org/10.1021/acs.nanolett.3c02442) ([preprint, Figs. 1–4](https://arxiv.org/abs/2301.10868)) motivate the bead size and center-height convention. They trapped a rotating dumbbell near sapphire at about 430 nm and reported a sensitivity of $`(5.0\pm1.1)10^{-26}\ {\rm N\,m}/\sqrt{\rm Hz}`$. Their $`1.4\,10^{-24}`$ N m peak at 370 nm is a simulation for a gold grating. Neither that prediction nor the rotating sensitivity is a calibrated static-torque observation for the dielectric below. [Rademacher et al., Physics Reports 1187, 1–66](https://doi.org/10.1016/j.physrep.2026.05.003) ([review](https://arxiv.org/abs/2507.20905)) discuss the difficulty of the static measurement. No static noise spectrum, patch map, verified sample permittivity or torque data were supplied.

## 1. A specified Casimir–Polder model

Set $`U=10^{-26}\ {\rm N\,m}`$ and write $\tau_z=-U C(d)\sin(2\theta)$. The table gives **numerical enclosures within the model**. Extra digits allow the inverse problem to be reproduced. They carry no implication of material accuracy.

| $d$ in nm | $C(d)$, rounded with error below $`5\,10^{-8}`$ | Keeping just a dipole on each bead, approximate |
|---:|---:|---:|
| 320 | 45.3727652 | 43.04708 |
| 400 | 20.3707615 | 19.32122 |
| 480 | 10.3880089 | 9.85021 |
| 560 | 5.7991955 | 5.49757 |
| 640 | 3.4648401 | 3.28382 |

Use local nonmagnetic dielectrics with

```math
 \epsilon(i\xi)=1+\frac{c_1}{1+(\xi/\omega_1)^2}
                    +\frac{c_2}{1+(\xi/\omega_2)^2}.
```

These are the silica and barium titanate parameters of [Xu and Li, Table I](https://arxiv.org/abs/1704.08770), with the parallel entry assigned to $x$. The half-space occupies $`z<0`$, with relative permittivity $\mathrm{diag}(b,a,a)$.

| response | $c_1$ | $c_2$ | $\omega_1/(10^{14}\ {\rm rad/s})$ | $\omega_2/(10^{14}\ {\rm rad/s})$ |
|---|---:|---:|---:|---:|
| bead $e$ | 0.829 | 1.098 | 0.867 | 203.4 |
| $a$ | 145 | 4.064 | 0.850 | 89.6 |
| $b$ | 3595 | 4.128 | 0.850 | 84.1 |

Treat decimal inputs as exact. Use $`k_B=1.380649\,10^{-23}`$ J/K, $`h=6.62607015\,10^{-34}`$ J s, $c=299792458$ m/s and nominal $`\epsilon_0=8.8541878128\,10^{-12}`$ F/m. Put $`\xi_n=4\pi^2 k_BT n/h`$, $`\lambda_n=\xi_n/c`$. Frequency arguments are $i\xi_n$ unless specified.

### 1.1 Uniform-field response of the touching spheres

We retain the full electrostatic multipole interaction **inside** the dumbbell. The coupling **to the plate** uses the resulting single electric dipole at the center, to first order in its polarizability. Retardation is included in the plate Green function. This leaves finite size, retardation inside the particle, magnetic and higher particle–plate multipoles, and higher scattering orders in the fluctuation energy without error bounds. In particular $2R/d=0.36$ at 400 nm for $R=72$ nm. Bounding the error from replacing the actual body by a point requires a separate electromagnetic calculation. The electrostatic thresholds below also use a point response. In particular, short-wavelength Fourier modes across the particle need a spatially resolved treatment for a real dumbbell.

Let $\sigma=0,1$ denote longitudinal and transverse applied fields, respectively. Define for $l,j\ge1$

```math
 f_l=\frac{l(e-1)}{l(e+1)+1},\qquad
 A^{(\sigma)}_{lj}=2^{-l-j-1}{l+j\choose l+\sigma},\qquad
 b_l^{(\sigma)}=f_l\left({\bf1}_{l=1}+(-1)^\sigma
                     \sum_{j\ge1}A^{(\sigma)}_{lj}b_j^{(\sigma)}\right).
 \tag{1}
```

Then

```math
 \alpha_L=8\pi\epsilon_0 R^3 b_1^{(0)},\quad
 \alpha_T=8\pi\epsilon_0 R^3 b_1^{(1)},\quad
 D_n=b_1^{(0)}-b_1^{(1)},\quad \Delta\alpha_n=\alpha_L-\alpha_T.
```

Set the radius to one and temporarily choose the line of centers as the polar axis. The angular harmonics are $P_l(\cos\vartheta)$ and $`\sin\vartheta\,P'_l(\cos\vartheta)\cos\varphi`$, multiplied by $r^l$ or $r^{-l-1}$ for regular or outgoing potentials. Continuity of potential and normal dielectric displacement gives an outgoing coefficient $-f_l$ times the incident regular coefficient. The uniform applied potential has coefficient $-1$ at $l=1$. Reflection about the midpoint gives the other bead's outgoing coefficients $(-1)^{j+1}b_j$ for either field. For a center at $Z=2$, expand

```math
 |\mathbf r-Z\hat{\mathbf z}|^{-1}
       =\sum_{l\ge0} r^l P_l(\cos\vartheta) Z^{-l-1}.
```

Applying $\partial_Z^j/j!$ gives the longitudinal translation with sign $(-1)^j$. Applying $`-\partial_x\partial_Z^{j-1}/(j-1)!`$ gives the transverse one with sign $(-1)^{j-1}$, since the negative transverse derivative lowers the regular degree by one. Combining with the reflection signs gives (1). The dipole is the sum of the two degree-one moments, as each bead is neutral. Define the tangent case by taking the spacing down to 2 from above. At contact the row sums are $1-2^{-l-1}$ and $1$ by the binomial series and $`f_l\le(e-1)/(e+1)<1/2`$. Thus the Neumann series converges uniformly in spacing and each fixed component tends to (1) by summable domination.

At zero frequency $D_0\in[0.066282639528,0.066282639529]$. Truncating (1) at $l=1$ gives instead $g/(1-g/4)-g/(1+g/8)$ with $g=f_1$. In the torque calculation the full to truncated ratio at 400 nm is in $[1.0543204,1.0543205]$. This isolates one source of error in a two-dipole estimate.

### 1.2 Retarded half-space response and sign

Use as physical input the equilibrium electric-dipole free energy

```math
 {\cal F}=-k_BT\sum_{n\ge0}' \mathrm{tr}[\alpha(i\xi_n){\cal G}(d,i\xi_n)] ,
 \tag{2}
```

with primed half weight at zero and $\mathcal G$ the reflected electric field per dipole in SI units. This is the convention of [Eizner, Horovitz and Henkel, Eq. (2)](https://arxiv.org/abs/1205.1378) ([publisher](https://doi.org/10.1140/epjd/e2012-30294-x)). The polarizability is the equilibrium linear material response. By reflection symmetry $\mathcal G_{xy}=0$ after angular integration. Differentiating (2) for $`\alpha=\alpha_T I+\Delta\alpha_n\,\mathbf u\mathbf u^t`$, $\mathbf u=(\cos\theta,\sin\theta,0)$, gives $`U C=k_BT\sum'\Delta\alpha_n(\mathcal G_{xx}-\mathcal G_{yy})`$.

Write $\lambda=\lambda_n$, $k=|\mathbf k|$ for in-plane wave number, $\phi$ for its angle from $x$, $q=\sqrt{k^2+\lambda^2}$ and $Q=\sqrt{k^2+a\lambda^2}$. Work in longitudinal and transverse tangential coordinates relative to $\mathbf k$, with $\mathbf e_x=(\cos\phi,-\sin\phi)^t$ in that basis. First take $`\lambda>0`$. For the Maxwell operator $\nabla\times\nabla\times+\lambda^2\epsilon$, the quadratic form in the bulk contains $`|E_L'-ikE_z|^2+a\lambda^2|E_z|^2`$. Eliminating $E_z$ gives the tangential derivative matrix $A=\mathrm{diag}(a\lambda^2/Q^2,1)$ and potential matrix $`Q^2 A+\delta\lambda^2\mathbf e_x\mathbf e_x^t`$, $\delta=b-a$. In variables $A^{1/2}E_{\rm tan}$ the two decay rates are $Q$ and

```math
 Q_e=\sqrt{Q^2+\delta(\lambda^2+k^2\cos^2\phi/a)}.
```

Taking the positive matrix square root in those variables and transforming back gives the surface flux per boundary value

```math
 Y=QA+\frac{\delta\lambda^2}{Q+Q_e}\mathbf e_x\mathbf e_x^t,\qquad
 Y_0=\mathrm{diag}(\lambda^2/q,q)
```

for medium and vacuum. Indeed the second term follows by dividing the rank-one update by the sum of the two square roots.

The boundary inverse for a unit tangential sheet source is $(Y_0+Y)^{-1}$ by flux balance. In uniform vacuum it is $(2Y_0)^{-1}$. Their difference at height $d$ acquires $e^{-2qd}$ because each homogeneous vacuum leg decays with rate $q$. The electric dipole source in the imaginary-frequency Maxwell equation is $-\lambda^2\mathbf p/\epsilon_0$. Hence the reflected tangential field kernel is

```math
 \frac{e^{-2qd}}{\epsilon_0}\lambda^2
       \big[(2Y_0)^{-1}-(Y_0+Y)^{-1}\big]
```

integrated against $d^2\mathbf k/(2\pi)^2$.

Set $t=\lambda/q$, $p=t^2$, $x=\cos^2\phi$ and

```math
 s=\sqrt{1+(a-1)p},\quad s_e=\sqrt{s^2+\delta[p+(1-p)x/a]},\quad
 A_1=\frac{s}{s+a},\quad B_1=\frac{p}{1+s},\quad g=A_1-B_1,\quad X=B_1+gx.
```

Now $`\lambda^2(Y_0+QA)^{-1}=q\mathrm{diag}(A_1,B_1)`$. Inverting the rank-one update, the isotropic-background contribution averages to zero in the $xx-yy$ difference. The remaining dimensionless angular average is

```math
 K_n(p)=\left\langle\frac{\delta F}{H}\right\rangle_\phi,\qquad
 F=X^2-g^2x(1-x),\qquad H=s+s_e+\delta X .                 \tag{3}
```

Indeed the vector $`\mathrm{diag}(A_1,B_1)\mathbf e_x`$ has laboratory components $X$ and $g\cos\phi\sin\phi$. At $p=0$ substitution gives the electrostatic result
$K_n(0)=\langle (2x-1)r/2\rangle$ with
$r=(\sqrt{a(a+\delta x)}-1)/(\sqrt{a(a+\delta x)}+1)$. This also specifies the zero mode. For real $p$ the full reflected matrix inside the integral, with $e^{-2qd}/\epsilon_0$ stripped off, lies between $0$ and $q I/2$. Increasing $\epsilon$ from vacuum increases the minimum fixed-boundary quadratic form, so $Y\ge Y_0$, and $\lambda^2(2Y_0)^{-1}\le q I/2$. In particular $|K_n|\le 1$ even in the frequency tail.

Using $`k\,dk=q\,dq`$ gives the formula evaluated here,

```math
 \boxed{C(d)=4(k_BT/U)R^3
       \sum_{n\ge0}'D_n\int_{\lambda_n}^{\infty}q^2 e^{-2dq}
                     K_n((\lambda_n/q)^2)\,dq.}                 \tag{4}
```

The zero-mode contribution at 400 nm lies in $[0.07307985,0.07307986]$ in units $U$. It is small enough that retaining only that mode would severely underestimate the signal.

## 2. How much patch voltage can imitate five heights?

Assume a neutral particle, a time-independent harmonic continuation of the boundary potential into vacuum and stationary second moments, with ensemble averages or their ideal spatial equivalents. Assume also the same distribution at every angle and height. The electrostatic energy retained here is

```math
 -\mathbf p_{\rm perm}^t\mathbf E
 -\tfrac12\mathbf E^t\alpha(0)\mathbf E
 -\tfrac12\mathbf p_{\rm perm}^tG\mathbf p_{\rm perm},
 \qquad G=\mathcal G(d,0).
```

These are the direct permanent, induced and first permanent image terms. This section omits the reaction of the induced dipole and its cross terms. Section 4 removes that simplification for the local reconstruction. Take the optical background out before this comparison. Half-summing readings at $\theta$ and $\theta+\pi$ cancels the direct planar permanent torque. A permanent dipole along the particle leaves an image coefficient $I(400\ {\rm nm}/d)^3$ in units $U$ multiplying $-\sin 2\theta$. Indeed $G$ scales as $d^{-3}$, and

```math
 I=C_0(400\ {\rm nm})\,\frac{|\mathbf p_{\rm perm}|^2}{k_BT\Delta\alpha_0}
```

where $C_0$ denotes just the zero mode. The same static Green tensor enters the image energy with a factor $1/2$ and the zero-frequency term of (2) with the primed factor $1/2$, which gives this ratio. A transverse moment reverses the sign. General body directions can also generate a cosine. We bound the sine component allowing a free real $I$ and construct examples with positive $I$ and zero cosine.

Write $L=160$ nm, $m=2d/L$, $u=Lk$, $`E_*=(1\ {\rm mV})/L=6250`$ V/m and $`B=\Delta\alpha_0 E_*^2/(2U)\in[10.752659975,10.752659976]`$. For each boundary Fourier mode the potential gains a factor $e^{-kd}$ and the tangential field has multiplier $-i\mathbf k$. Differentiating the induced energy gives the sine coefficient $`\Delta\alpha_0\langle E_x^2-E_y^2\rangle/(2U)`$ and a cosine torque $`\Delta\alpha_0\langle E_x E_y\rangle\cos(2\theta)`$. Thus the total sine coefficient from patches is

```math
 P_m=B\int_0^\infty u^2 e^{-mu}\,d\mu(u),\qquad
 \|\mu\|_{\rm TV}\le V^2 .                                 \tag{5}
```

Here $V$ is the RMS potential in mV, excluding any constant. The signed measure is the radial projection of the voltage variance spectrum weighted by $\cos(2\phi)$. Orthogonality of Fourier modes gives (5), or one may directly differentiate the stationary covariance written as a Fourier integral.

**This bound on the measure is sharp.** Assign its positive and negative parts to wave vectors along $x$ and $y$, respectively. A mass of magnitude $v$ uses a sinusoidal potential of peak $\sqrt{2v}$ mV with uniform random phase. Independent phases eliminate cross terms. For a continuous distribution one may draw a frequency and axis with law $`|d\mu|/\|\mu\|_{\rm TV}`$ and use peak $`\sqrt{2\|\mu\|_{\rm TV}}`$, giving exactly the required stationary covariance. Equivalently, superpose independent centered Gaussian Fourier increments with this variance spectrum. For the latter construction, take independent real unit Gaussians on an orthonormal basis of $L^2(|\mu|)$ for each of the cosine and sine integrals. Parseval gives convergence in mean square and the specified covariance. In all cases the mean cosine torque is zero. A continuum argument about ensemble data need not hold on a small finite scan of a single realization.

At one height with the image removed, $u^2 e^{-mu}$ peaks at $u=2/m$. At 400 nm ($m=5$), matching the sine coefficient requires and suffices to have RMS $`\sqrt{C(400)/(B\,0.4^2e^{-2})}`$, or 9.35362–9.35364 mV. A single stripe pattern attains the minimum.

### 2.1 Five-height certificates

For $m=4,\ldots,8$ let $`C_m^*=C(mL/2)`$, $h_m=(5/m)^3$ and $k_m(u)=Bu^2e^{-mu}$. Define $V_{\min}$ by minimizing $`\sqrt{\|\mu\|_{\rm TV}}`$ subject to

```math
 C_m^*=\int k_m\,d\mu + I h_m+e_m,\qquad |e_m|\le\eta .
 \tag{6}
```

In (6), $I$ is the image coefficient at 400 nm. The image is either removed ($I=0$) or free. The error $\eta$ is per fitted sine coefficient in units $U$. Minimizers exist by compactifying the frequency interval with its endpoints, where every kernel vanishes. For bounded mass the attainable integrated vectors are the mass bound times the compact convex hull of $0$ and the signed kernel vectors. Also $I$ is bounded along any minimizing sequence by a single equation in (6).

| Image | $\eta$ | Lower RMS, mV | Upper RMS, mV |
|---|---:|---:|---:|
| removed | 0 | 17.35680 | 17.35690 |
| free | 0 | 8.30148 | 8.30153 |
| removed | 0.2 | 13.93114 | 13.93119 |
| free | 0.2 | 6.17595 | 6.17597 |

For a lower certificate choose a rational vector $z$ satisfying $z\cdot h=0$ when the image is free. If $\sup_{u\ge0}|z\cdot k(u)|\le M$, integration in (6) implies

```math
 V_{\min}^2\ \ge\ \frac{z\cdot C^*-\eta\|z\|_1}{M}.             \tag{7}
```

For upper certificates, the following signed frequencies are given in millionths of $u$. Positive selects $x$ and negative selects $y$. Each row defines a square linear system for the variances, any free image and all unspecified errors. In the last column $+$ and $-$ fix errors at $\pm\eta$ and a star leaves an unknown.

| Case in table order | signed frequencies $\times 10^6$ | errors |
|---|---|---|
| 1 | 135336, 598662, 598862, 1386084, 1386284 | all zero |
| 2 | −208827, −209027, −593977, −594177 | all zero |
| 3 | 258956, 259156, 921273, 921473 | $`+,-,+,+,*`$ |
| 4 | −281336 | $`+,-,*,*,*`$ |

The verifier checks all variances are positive and all free errors feasible. For example, case 4 uses a single $y$ mode with variance in $[38.1425,38.1426]$ mV² and $I$ in $[28.522508,28.522509]$. Cases 1 and 2 work at **all angles** at each measured height. More generally any finite list of distinct heights can be matched with finite RMS if no voltage cap is imposed. The kernels are linearly independent as functions of $u$, by taking $u\to\infty$ successively after extracting the slowest exponential. Thus the evaluation vectors span the data space.

For a two-sided discrimination problem in which both hypotheses can have independent unknown patches of RMS at most $V$ and errors at most $\eta$, the two sets of possible data overlap exactly when $\sqrt{2}V\ge V_{\min}(2\eta)$, with the same free or removed image convention. Subtract the hypotheses for necessity. For sufficiency split a signed witness and its error equally with opposite signs between them. For instance, with the image removed and per-hypothesis errors at most $0.1U$, a cap of 9 mV separates the two sets since $`9\sqrt2<13.93114`$. At 10 mV they overlap since $`10\sqrt2>13.93119`$.

## 3. An exact test for a continuous height curve

Keep the assumptions of Section 2. Set $\gamma=L\lambda_1$, $`A_*=4(k_BT/U)(R/L)^3`$ and

```math
 S(y)=\tfrac12 D_0 K_0(0)
       +\sum_{1\le n\le y}D_n K_n((n/y)^2),\qquad
 S_\infty=\sum_{n\ge0}' D_n K_n(0).
```

Changing variables $u=Lq$ in (4) gives

```math
 C(mL/2)=A_*\int_0^\infty u^2e^{-mu}S(u/\gamma)\,du .
```

A free $I h_m$ corresponds to a constant density $125 I/2$ under the same integral, since $\int_0^\infty u^2 e^{-mu}du=2/m^3$.

**Theorem.** Extend (6) to every real $`m>0`$ by the same formulas. If it holds with zero error throughout an open height interval for a finite signed measure, then necessarily

```math
 I=\frac{2A_*}{125}S_\infty,\qquad
 d\mu(u)=\frac{A_*}{B}\big[S(u/\gamma)-S_\infty\big]\,du
 \quad (u>0).                                                \tag{8}
```

Conversely these values work at every positive height. The minimum squared RMS in mV² is exactly

```math
 V_{\mathrm{cont}}^2=\frac{A_*\gamma}{B}
                      \int_0^\infty |S(y)-S_\infty|\,dy.         \tag{9}
```

For this dielectric model the verifier encloses $I$ in $[16.602,16.638]$, $V_{\mathrm{cont}}$ in $[30.08,30.96]$ mV, and the axial dipole producing this $I$ in $`[0.7197,0.7206]\,10^{-25}`$ C m. The last figure is a required nuisance magnitude, with no claim that a particular particle has such a moment.

**Proof.** At high $n$ the dielectric contrasts are $O(n^{-2})$. In (1) the identical first term cancels from $D_n$, so $D_n=O(n^{-4})$. This gives bounded $S$ and the stated limit by domination. Moreover $K_n(p)$ has a uniformly bounded derivative on $0\le p\le1$. For large $n$ the parameters tend to $a=b=1$ with denominators and radicands bounded away from zero in (3). For the remaining finitely many terms use smoothness and positivity of the denominators. Thus for each $n\ge1$ the contribution to the integral in (9) is bounded in absolute norm by

```math
 n|D_n|\left(|K_n(0)|+
       \int_0^1 \left|\frac{K_n(t^2)-K_n(0)}{t^2}\right|dt\right).
 \tag{10}
```

The first part covers $`y<n`$, and the substitution $t=n/y$ gives the second. The sum converges, so (8) is feasible, by (5), and substitution verifies it.

For necessity subtract the two integral representations. Their difference is a Laplace transform of a measure with a factor $u^2$ and finite exponentially weighted variation at every positive argument. It is analytic for $`\Re m>0`$. Vanishing on an interval forces vanishing there and throughout the half-plane by the identity theorem. To see uniqueness directly, weight the measure by $e^{-u}$ and push it forward by $v=e^{-u}$ to $[0,1]$. Its moments vanish at every nonnegative integer order, hence it vanishes by polynomial density. Dividing out the weights on $`u>0`$ determines the signed density $`[A_* S(u/\gamma)-125 I/2]/B`$. A nonzero limiting constant would have infinite variation. This forces (8), and the sharp realization in Section 2 proves (9). A mass at 0 has no effect and wastes voltage. ∎

Since $I$ is strictly positive, a bound on the permanent moment below the stated requirement rules out this particular exact confusion. With $I=0$ there is still no robust uniqueness based only on an accurate fit over $`m\ge m_{\min}>0`$ if voltage is unbounded. Truncate the density $`A_* S(u/\gamma)/B`$ at a finite $u_{\max}$. The error is bounded by $`A_*\|S\|_\infty\int_{u_{\max}}^\infty u^2e^{-m_{\min}u}du`$, which tends to zero. This argument concerns analytic functions in the model. It does not require access to vanishing gaps or assert that a point approximation holds there. A high-frequency cutoff on surface structure, bounded field gradients or a known patch spectrum can change the conclusion.

## 4. Local separation by applied biases and body reversal

The previous ambiguity concerns **averages without local field information**. Here is a conditional reconstruction that uses additional observables. It works at each point before averaging and does not presume a patch spectrum. It also handles repeated static dipole–plate polarization. The result applies to an arbitrary field-independent, reversal-even torque $c_\theta$ in calibrated units. Assigning any recovered value to Casimir physics still requires excluding other such torques.

### 4.1 Assumptions and reconstruction

Use $`U,E_*,U/E_*`$ as torque, field and dipole units. The polarizability unit is $`U/E_*^2`$. Work in the plane. For a planar, reflection-symmetric response the normal components decouple from azimuthal torque. Assume a linear neutral point particle with known static inverse polarizability $Q=\alpha(0,\theta)^{-1}$ and a fixed but unknown rotating body dipole $\mathbf p$. In this section $Q,H$ are matrices, replacing the scalar notation in Section 1. Let $G$ now denote the known in-plane static field per dipole in the corresponding units. Assume $Q-G$ positive definite. Bias fields are calibrated fields at the center in the absence of the particle. Hold angle, height, lateral location, temperature and charge state fixed across the matched readings. A shift of equilibrium with bias must be measured and corrected or prevented.

Write $J(x,y)=(-y,x)$, $H=(Q-G)^{-1}$, $\mathbf r=Q\mathbf p$ and $\mathbf w=H\mathbf r$. A dot over a quantity denotes $\partial_\theta$. Thus $\dot Q=JQ-QJ$ and $\dot{\mathbf r}=J\mathbf r$. For total applied field $\mathbf f=\mathbf E+\mathbf b$ minimize over total dipole $\mathbf d$ the energy

```math
 \tfrac12(\mathbf d-\mathbf p)^t Q(\mathbf d-\mathbf p)
    -\mathbf f^t\mathbf d-\tfrac12\mathbf d^tG\mathbf d.
```

Its minimum is $\mathbf p^tQ\mathbf p/2-(\mathbf f+\mathbf r)^t H(\mathbf f+\mathbf r)/2$. The first term is constant under body rotation. Define

```math
 M=\dot H/2=-H\dot QH/2,\qquad \mathcal L=H(QJ-JG).
```

The negative derivative of the minimum has a quadratic field term $\mathbf f^tM\mathbf f$, a linear term $\mathbf f^t\dot{\mathbf w}$ and an image term. Indeed

```math
 \dot{\mathbf w}=H[J(Q-G)-\dot Q]\mathbf w=\mathcal L\mathbf w,\qquad
 \tfrac12\partial_\theta(\mathbf r^tH\mathbf r)
 =-\mathbf r^tJ\mathbf w-\tfrac12\mathbf w^t\dot Q\mathbf w
 =\mathbf w^tGJ\mathbf w .
```

The last identity uses $\mathbf w^t\dot Q\mathbf w=-2\mathbf w^tQJ\mathbf w$.

At a fixed setting, if the additive optical torque is proportional to power, replace each raw torque $T$ by $2T(P)-T(2P)$. This cancels an arbitrary local proportionality coefficient, including a reflected-light contribution. The proportionality assumption must be checked, for example by another power or a dark release. Matched initial angular accelerations extrapolated to zero time, multiplied by calibrated inertia, could supply dark torque readings if other dynamical terms are controlled. A measurement of displacement alone needs local angular stiffness and the optical equilibrium orientation, including their surface dependence.

For each $`\mathbf b=0,\pm b_*\hat{\mathbf x},\pm b_*\hat{\mathbf y}`$, form the half-sum $A$ and half-difference $D$ of the optically corrected readings at $\theta,\theta+\pi$. Reversal leaves $Q$ invariant and flips $\mathbf p$, so

```math
 A(\mathbf b)=c_\theta+\mathbf f^t M\mathbf f+\mathbf w^tGJ\mathbf w,
 \qquad D(\mathbf b)=\mathbf f^t\mathcal L\mathbf w.
```

Take central differences with denominator $`2b_*`$ along the two coordinates to get vectors $s$ from $A$ and $\ell$ from $D$. Since these are at most quadratic polynomials, the differences are exact. Thus

```math
 \mathbf E=\tfrac12M^{-1}s,\quad
 \mathbf w=\mathcal L^{-1}\ell,\qquad
 c_\theta=A(0)-\tfrac14 s^t M^{-1}s-\mathbf w^t GJ\mathbf w.
 \tag{11}
```

This needs $5\times2\times2=20$ readings including the two powers. The body polarity must be tracked or prepared, since an optical director alone is ambiguous modulo $\pi$. If reversal merely interchanges the two labels consistently, $\ell$ flips and the image subtraction remains unchanged. Averaging over polarity before recording the odd response loses information.

A useful consistency check on $G$ follows from measuring bias curvature at $0$ and $\pi/2$. Let $Q(0)=\mathrm{diag}(l,t)$, $`G=\mathrm{diag}(g_x,g_y)`$, $\Delta_j=\det(Q(j)-G)$. Then $`2M_{xy}(0)=(t-l)/\Delta_0`$ and $`2M_{xy}(\pi/2)=(l-t)/\Delta_{\pi/2}`$. The determinant difference is $`(l-t)(g_x-g_y)`$. Once the difference of the two $g$ values is fixed, $`\Delta_0=(l-g_x)(t-g_y)`$ decreases strictly as both grow in the stable range. This determines both in exact data with an additional mixed bias curvature measurement. For example, the difference $`A(b_*,b_*)-A(b_*,0)-A(0,b_*)+A(0,0)`$ equals $`2b_*^2 M_{xy}`$ in coordinate notation. The difference can be ill-conditioned in practice.

### 4.2 Conditioning and a quantitative example

For the electrostatic half-space $`0\le G\le I_2/(32\pi\epsilon_0 d^3)`$ in SI units. At zero frequency the Fourier dyad is $`k r\,\hat{\mathbf k}\hat{\mathbf k}^t/2`$ times $e^{-2kd}/\epsilon_0$. Integrate with $0\le r\le1$ and angular average $I_2/2$. For $d\ge320$ nm put $`\beta=\|\alpha\|\|G\|`$ using operator norms. The verifier bounds $`\beta<0.0013`$ and $`\|G\|<8.7771\,10^{-6}`$ in the scaled units. Since $\dot\alpha/2$ has both singular values $B$, factoring

```math
 M=(I_2-\alpha G)^{-1}(\dot\alpha/2)(I_2-G\alpha)^{-1},\qquad
 \mathcal L=(I_2-\alpha G)^{-1}(J-\alpha JG)
```

gives

```math
 \|M^{-1}\|\le (1+\beta)^2/B,\qquad
 \|\mathcal L^{-1}\|\le(1+\beta)/(1-\beta).
```

These prove the invertibility used above.

If the absolute error in each raw reading is bounded by $\varepsilon$, each corrected half-sum or difference has error at most $\eta_0=3\varepsilon$. Both slope vectors have error at most $`a_*=\sqrt2\eta_0/b_*`$, and the recovered dipole error is at most $`w_*=\|\mathcal L^{-1}\|a_*`$. With hats denoting reconstructed quantities, expansion of (11) bounds its absolute error by

```math
 \eta_0+\|\widehat{\mathbf E}\|a_*+
       \tfrac14\|M^{-1}\|a_*^2+
       \|G\|(2\|\widehat{\mathbf w}\|+w_*)w_* .                \tag{12}
```

For instance, take $`b_*=10`$, $\varepsilon=0.04$, $`\|\widehat{\mathbf E}\|\le3`$, $`\|\widehat{\mathbf w}\|\le1000`$ and exact calibrations. Equation (12) gives less than $`0.172U=1.72\,10^{-27}`$ N m. This illustration assumes an absolute input error below $`4\,10^{-28}`$ N m per reading. No such resolution is established here. The verifier uses rational synthetic data computed by differentiating the original energy at fixed minimizing dipole. It recovers $-17/5$ exactly and detects omission of the permanent image term.

For an actual scan, sampling both quadratures of the second harmonic and testing higher harmonics is important. Equation (4) predicts opposite extrema at $\pi/4$ and $3\pi/4$, and nulls at $0,\pi/2$. Vary lateral position after the local correction and test for residual correlation with the measured field. Power nonlinearity, changing equilibrium, optical readout offsets, calibration uncertainty, field gradients over the beads, charge and higher permanent moments can invalidate (11) or add error outside (12). The point result supplies no empirical bound on any of these. A bias-independent, reversal-even optical offset is exactly confounded with $c_\theta$ without an extra control.

## 5. Reproducible bounds

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B -S verify_all.py` using Python 3.9 or newer. The script is standalone. Its stdout is captured in `verification_output.txt`. It rejects optimized execution. The checks below explain the bounds that supplement exact arithmetic and outward-rounded intervals.

### 5.1 Arithmetic and sphere truncation

Rational arithmetic or integer intervals on a $10^{-28}$ grid are used throughout. Square roots use integer square root with upward padding. Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ uses 24 terms with alternating next-term errors. To enclose $e^{-x}$ for $0\le x\le128$, Taylor-expand $e^{x/128}$ through degree 26 with remainder at most $3/27!$, invert, and square seven times.

For (1), let $N$ be the last retained degree, $f$ an upper bound on all $f_l$. The code checks $(N,f)=(116,0.50)$ at zero, $(72,0.38)$ for $1\le n\le79$, and $(16,0.25)$ for $80\le n\le400$ used in (9). For the truncated matrix the infinity norm error of any approximate fixed point is bounded by twice its residual.

To control discarded coefficients use $`|b|\le\sum_{m\ge0}f^{m+1} A^m e_1`$ entrywise, where $A=A^{(\sigma)}$ and $e_1$ is the first coordinate vector. For longitudinal polarization extend the indices to include zero, an upper bound because the entries are nonnegative. Acting on $v_j=z^j$ gives $(2-z)^{-l-1}$. For transverse polarization acting on $v_j=z^{j-1}$ gives $(2-z)^{-l-2}$. Iterating uses the fractional linear map $T(z)=1/(2-z)$ with

```math
 T^m(z)=\frac{m-(m-1)z}{m+1-mz}.
```

The respective iterates are $T^m(z)^l/(m+1-mz)$ and $T^m(z)^{l-1}/(m+1-mz)^3$. Extract the linear coefficient in the first case and the constant in the second. For $1\le m\le N$, $`l>N`$, putting $r=m/(m+1)$ gives upper bounds

```math
 r^N\left(\frac{m}{(m+1)^2}+\frac{N+1}{(m+1)^3}\right),
 \qquad \frac{r^N}{(m+1)^3}
```

since $l r^{l-1}$ is decreasing there. For $`m>N`$ use the row-sum bound one. Multiplying by $f^{m+1}$ and summing gives a uniform discarded-coefficient bound $u_0$.

Write $A_N$ for the retained block and $v$ for the row sums omitted from it. The propagated truncation error is at most $u_0$ times the solution of $w=f(A_N w+v)$ on the retained block, by the positive geometric series. Starting at the all-ones supersolution, 56 outward upper iterations still dominate this solution. Only its first component is needed. The code adds this bound to the finite residual estimate.

### 5.2 Angular, radial and Matsubara errors for the five heights

Write $`r=640\,{\rm nm}\,q`$, $`\nu=d/(320\,{\rm nm})`$, $`\rho_1=640\,{\rm nm}\,\lambda_1`$. The dimensionless integrand becomes $`r^2e^{-\nu r}K_n((n\rho_1/r)^2)`$, with prefactor $4(k_BT/U)(72/640)^3$. The code verifies $`0.525<\rho_1<0.53`$ and $`79\rho_1<42<80\rho_1`$. It integrates the zero mode analytically, including its half weight. For positive frequencies keep $r\le42$. The omitted dimensionless sum has magnitude at most

```math
 2\int_{42}^{\infty}(1+2r)r^2e^{-r}dr ,
```

since $|D_n|\le2$ by contraction, $|K_n|\le1$, and at most $1+2r$ modes contribute at fixed $r$.

**Angular integral.** For real $0\le p\le1$ and the retained positive contrasts, write $x=(1+\cos z)/2$ with $z=2\phi$. Take $v=\min(1,a/\delta)$ and $\rho=1+v+\sqrt{v(2+v)}$. On $|\Im z|\le\log\rho$, $|x|,|1-x|\le1.5$ and $\Re x\ge-v/2$. The radicand for $s_e$ has real part at least $1/2$. Since $g=(1-p)/(s+a)\ge0$ and $g\le s/a$, $\Re H\ge s/2$. Also $|F|\le 3^2+1.5^2$ and $\delta\le3500$. Thus the analytic integrand is bounded by $10^5$. Shifting the Fourier coefficient contour to either boundary bounds coefficient $j$ by $10^5\rho^{-|j|}$. An equally spaced shifted $2M$-node average retains only multiples of $2M$, with error at most $`2\,10^5/(\rho^{2M}-1)`$. Even symmetry leaves $M$ distinct nodes $x_j=(1+\cos((2j-1)\pi/(2M)))/2$. The code generates them by half angles with $M$ a power of two and $\rho^{2M}\ge10^{22}$. Accounting for $|D_n|\le2$ and $\int_0^\infty r^2 e^{-r}dr=2$ bounds the total angular error by $`80\cdot2\cdot2\cdot2\,10^5/(10^{22}-1)`$.

**Radial integral.** Apply the angular estimate first, leaving a finite sum at real angular nodes. Each radial panel has center $`c_0>0`$ and half-length $h_0$ with $`2h_0/c_0\le0.28`$. On $`|r-c_0|\le c_0/2`$, $|\arg r|\le\pi/6$, $|p|\le4$ and $|\arg p|\le\pi/3$. Both square-root arguments are positive constants plus nonnegative multiples of $p$. Thus their roots have real parts at least one and arguments between 0 and $\arg p$ in the appropriate order. $A_1$ and $B_1$ have nonnegative real parts, with moduli at most 1 and 2. Consequently $\Re H\ge2$ and $|F|\le4+9/4$. The code checks $\delta\le400$ for these positive frequencies. Since $`|r^2e^{-\nu r}|\le(3c_0/2)^2e^{-c_0/2}<6`$, the radial integrand has modulus below $10^4$ in the disk.

The degree-39 Taylor remainder on the panel is bounded by $10^4(0.28)^{40}/(1-0.28)$ by Cauchy's estimate. A 20-point Gauss–Legendre rule integrates the polynomial exactly. Positivity and the sum of the weights bound the combined integration and quadrature error by twice this remainder times panel length. The code brackets every root of $P_{20}$ by sign, bisects, and uses weights $(1-x^2)/(200P_{19}(x)^2)$ on $[-1,1]$. Summing lengths at most 42 per frequency yields the stated radial bound in the verifier. Together the angular, radial and tail errors are below $`2.061\,10^{-13}`$ before the common prefactor. Interval rounding and the uncertainty from (1) are carried separately.

### 5.3 Finite voltage certificates

The four rational vectors in `CASES` of `verify_all.py` are given in the table below. For a star replace the first coordinate by $`-\sum_{m=5}^8 z_m h_m/h_4`$ exactly.

| Case | $z_4$ | $z_5$ | $z_6$ | $z_7$ | $z_8$ |
|---|---:|---:|---:|---:|---:|
| 1 | 110.302136666 | −779.407527495 | 2111.837105492 | −2521.877024788 | 1114.264298332 |
| 2 | * | −461.876993344 | 942.835680595 | −782.980643330 | 208.044830803 |
| 3 | 19.277266648 | −53.480070844 | 36.784660436 | 8.685823273 | 0 |
| 4 | * | −14.912853597 | 0 | 0 | 0 |

For each $z$ the verifier proves $M=1.000004$ suffices in (7). On subinterval $[l,h]\subset[0,8]$ use the value and derivative of $f(u)=\sum z_m u^2 e^{-mu}$ at the midpoint, and

```math
 \sup |f''|\le e^{-4l}\sum |z_m|(2+4mh+m^2 h^2).
```

Bound $B|f|$ by Taylor's inequality and bisect whenever the result is too large. For $u\ge8$ use $`64 B e^{-32}\|z\|_1`$. No sampling assumption on the allowed patch wavelengths is used. Upper certificates use interval elimination with pivots excluding zero. A transposed solve applied to the objective bounds the sum of variances without losing precision to independent rounding of nearly dependent columns.

### 5.4 Continuous curve and its minimum voltage

For $n\ge1$ define

```math
 R_n(t)=\frac{K_n(t^2)-K_n(0)}{t^2}
```

with the continuous extension at zero. To compute it without cancellation, let $dZ=(Z(p)-Z(0))/p$ within (3), and denote the value at zero by a subscript 0. Direct algebra gives

```math
 ds=\frac{a-1}{s+1},\quad dA_1=\frac{a\,ds}{(s+a)(1+a)},\quad
 dB_1=\frac1{1+s},\quad dg=-\frac{1+ds/(1+a)}{s+a},
```

```math
 dX=x\,dA_1+(1-x)dB_1,\quad
 dF=(X+X_0)dX-(g+g_0)dg\,x(1-x),\quad
 dH=ds+\frac{a-1+\delta(1-x/a)}{s_e+s_{e,0}}+\delta dX .
```

The angular integrand for $R_n$ is $`\delta(dF-F_0 dH/H_0)/H`$.

For $1\le n\le400$ the code verifies $1\le a\le21$, $-0.01\le\delta\le400$. Use the angular strip of Section 5.2, with $v=1$ when $`\delta<0`$. For negative contrast the real part of the extraordinary radicand is at least $1-0.01(1+1.5)$ and $`\Re H>1/2`$ still. On this strip $|ds|\le10$, $`|dA_1|,|dB_1|\le1/2`$, $|dX|\le1.5$, $|dg|\le1$, $|dF|\le15$, $|dH|\le1700$, $|F_0|\le 2$ and $|1/H|,|1/H_0|\le2$. Hence $`2\,10^5|\delta|`$ bounds the angular integrands for both $K_n(0)$ and $R_n$. The node count here satisfies $\rho^{2M}\ge10^{15}$. Evaluate the divided formulas by intervals on equal closed cells of $t\in[0,1]$ and add the Fourier remainder. The cell counts are 128, 64, 32, 12 and 6 for bands ending at $n=18,48,79,150,400$.

Each frequency contributes $`-D_n K_n(0)`$ on $`0<y<n`$ and $`D_n n^2R_n(n/y)/y^2`$ on $y\ge n$ to $S-S_\infty$. Replace each enclosed coefficient by its grid midpoint. The absolute integral changes by at most $n$ times the first radius plus $n$ times the mean of the radii for $`D_n R_n`$, by (10). Collect all cell endpoints $y=n M_c/j$, $1\le j\le M_c$ for cell count $M_c$. Between endpoints the midpoint sum has form $f+g/y^2$. The code integrates its absolute value exactly up to interval rounding, splitting at $\sqrt{-g/f}$ if the sign changes. The first interval has $g=0$ and the final tail has $f=0$. This operation retains cancellation between frequencies.

For $`n>400`$ the verifier uses monotonicity of $n^2/(1+(n\xi_1/\omega)^2)$ between its value at 400 and its limit. It checks $n^2(e-1)\le7500$, $n^2(a-1)\le6400$ and $-200\le n^2\delta\le0$. Hence $`f=(e-1)/(e+1)<0.024`$, $f_1\le2500/n^2$. The first interaction in (1) gives $(1/4+1/8)f_1^2$ in the difference. Later terms have a factor $f_1$ at each end and intermediate norm at most $f$, giving

```math
 |D_n|\le (3/8+2f/(1-f)) f_1^2\le \tfrac12(2500/n^2)^2 .
```

For real $p,x\in[0,1]$ here, $1\le a\le1.04$ and $|\delta|\le0.00125$. We have $`A_1,B_1\le1/2`$, $0\le g\le1/2$, $|dg|\le1.02$, $|dX|\le1/2$, $|F_0|\le1/4$, $|dF|\le0.755$, $|dH|\le0.05$ and $H,H_0\ge1.99$. Thus $`|K_n(0)|+\sup|R_n|\le0.6|\delta|`$. With $W=0.6\cdot100\cdot2500^2$, the omitted errors in $S_\infty$ and in (9) before scaling are at most $W/(5\cdot400^5)$ and $W/(4\cdot400^4)$ by integral comparison. The zero mode adds only a constant to $S$ and cancels in (9). The resulting absolute integral is enclosed in $[0.48942,0.51823]$.

## Scope of the conclusion

This resolves the 400 nm entry point for an explicit dielectric model and establishes which extra information is needed to distinguish the calculated torque from the stated electrostatic backgrounds. A successful measurement would still require calibrated static data at known positions and angles, independent checks on the nuisance model, validation of the optical subtraction, and an uncertainty budget including particle and sample response. Those experimental requirements remain open.
