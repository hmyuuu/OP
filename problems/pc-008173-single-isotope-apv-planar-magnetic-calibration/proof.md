# Separating magnetic dipole leakage from the weak amplitude in a single barium ion

**Partial Result for [Physics Commons PC-8173 (PC-008173)](https://openrsi.foundation/openrsi-physics/commons/p/PC-008173/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

A calibration problem for $^{138}\mathrm{Ba}^+$ is that the weak electric dipole (E1) and the magnetic dipole (M1) have identical angular rank. Even complete electric quadrupole (E2) measurements along the propagation axis can miss a field giving a false signal at the percent level. I give an explicit example and show that exact universal recovery from finitely many E2 samples is impossible. For a narrow double cone of plane waves I construct an eleven-position planar E2 measurement of the relevant magnetic field, with uniform sixth-order angular error. The order is optimal for a specified separable class. Six more positions supply an electric reference with fourth-order error. Two illuminations then separate the weak and magnetic matrix elements without importing a calculated M1.

A finite-shot theorem including calibration transfer gives a conditional fractional bound of 0.002610 on the weak-to-quadrupole ratio. This is a design calculation. It requires complex Rabi measurements, exceptionally tight transfer errors and independent optical information. There are no new ion data here. The measurement requested by the card remains open.

## 1. Observable and external physics inputs

Use the $6S_{1/2}\to5D_{3/2}$ transition of $^{138}\mathrm{Ba}^+$ near $2.05\,\mu\mathrm m$. Nuclear spin zero removes the nuclear-spin-dependent channel in the isolated isotope. Work at fixed optical wavenumber $k$ in vacuum. Use complex amplitudes with time factor $\exp(-i\omega t)$, the same peak-field convention for every line and a positive angular frequency unit $\Omega_*$. Choose phases so the reduced E2 element $Q$ is real. Write the reduced weak E1 element as $i d_{\rm w}$, and the reduced magnetic moment as $\mu$. Define

$$
 p=2\sqrt{10/6}\,\frac{d_{\rm w}}{kQ},\qquad
 m=2\sqrt{10/6}\,\frac{\mu}{c kQ}.
$$

The reported dimensionless APV observable is $p$. A bound on its complex error also bounds the error in its real component if the weak element is purely imaginary. The algebra permits complex $m$. The vector fields $\mathbf E,\mathbf B$ below mean the optical electric field and **$c$ times** the optical magnetic field, both multiplied by $kQ/(2\sqrt{10}\hbar\Omega_*)$. Lengths are in $1/k$. A plane mode with real unit direction $n=(x,y,z)$ and complex polarization $e$ has $\mathbf E=e\exp(i n\cdot r)$, $n\cdot e=0$ and $\mathbf B=n\times\mathbf E$. Put

$$
 G_{ij}=(\partial_i E_j+\partial_j E_i)/(2i),\quad
 D=G_{xx}-G_{yy},\quad S=2G_{xy},\quad X=2G_{xz},\quad Y=2G_{yz}.
$$

Throughout, $x,y,z$ in multipliers are direction cosines. The displacement operators below act on positions.

### What is measured

In units of $\Omega_*$, take the following phase-referenced complex Rabi couplings, with line labels and known phases chosen to give these signs,

$$
 R_{0,\pm}=i p E_z +m B_z \ \pm i G_{zz},\qquad
 R_{2,\pm}=(D\pm i S)/\sqrt 3. \tag{1}
$$

The first pair uses the two $\Delta m_J=0$ lines. The second uses the two $|\Delta m_J|=2$ lines. Here and below the labels within a pair can be assigned by calibration. A rephasing of a line must also rephase its analysis pulses. Taking positive Rabi frequencies alone loses this information.

The external inputs are the long-wavelength E1, M1 and E2 interaction, Wigner–Eckart angular factors and isolated resonant two-level dynamics. The [Ba ion M1 experiment, Eqs. (2), (5) and (6)](https://arxiv.org/pdf/1610.04321) fixes the normalization. To see the conversion, take $n=(\sin\theta,0,\cos\theta)$ and $e=(\cos\theta\,e_\parallel,e_\perp,-\sin\theta\,e_\parallel)$. The three gradient coordinates $G_{zz},D,S$ are respectively $-\sin(2\theta)e_\parallel/2$, $\sin(2\theta)e_\parallel/2$ and $\sin\theta\,e_\perp$ at zero. The rank-one $q=0$ factor is $1/\sqrt6$ for both dipoles. Under $m_J\mapsto-m_J$ a $q=0$ rank-$K$ Clebsch–Gordan coefficient changes by $(-1)^{1/2+K-3/2}$, so only E2 changes sign. Rank one cannot excite $|q|=2$. Rotation about the quantization axis gives the two spin-two combinations in (1), and linearity extends the formulas to superpositions. This derivation assumes the same effective field on the addressed lines. Detuning-dependent optics, Zeeman mixing and off-resonant couplings require separate control.

Use the sum of the first pair divided by two for $V=i p E_z+m B_z$. The second pair supplies $D,S$ by taking its sum and difference with factors $\sqrt 3/2,\sqrt 3/(2i)$. For $X$ use $D$ in the frame with first two axes $(\hat x+\hat z)/\sqrt2,(\hat x-\hat z)/\sqrt2$. For $Y$ replace $\hat x$ by $\hat y$. Complete each to a right-handed frame and change the quantization axis accordingly. These rotations require phase transfer. A $\Delta m_J=0$ subtraction using **intensities** would retain interference terms.

Use two separate illuminations indexed by $s,c$. The first is near a $z$-polarized electric antinode. The second has a large $B_z$, for example a $y$-polarized traveling wave along $x$. Write $E_j,B_j$ for the respective $z$ components at the origin. The measurement and calibration equations are

$$
 \begin{pmatrix} V_s\\ V_c\end{pmatrix}
 =\begin{pmatrix} iE_s&B_s\\ iE_c&B_c\end{pmatrix}
 \begin{pmatrix}p\\m\end{pmatrix}. \tag{2}
$$

All three quantities in each row have a common field scale. An arbitrary common nonzero complex factor on either row cancels. We need the **relative** complex calibration within a row. We will bound errors in every entry. A theory or lifetime value of $Q$ is unnecessary for this ratio. Section 7 treats the extra uncertainty of an absolute amplitude.

## 2. Two obstructions to calibration

### 2.1 An axial scan can be exactly blind

Let $u^2+v^2=1$ with $u>0$. Form each of the following groups by averaging over the four independent signs $\sigma,\tau=\pm1$. Each entry gives the propagation direction and its polarization at the origin.

| Group | $n$ | $e$ |
|---|---|---|
| Main | $\sigma(u,\tau v,0)$ | $\hat z$ |
| First hidden group | $\sigma(u,\tau v,0)$ | $\sigma(-\tau v,u,0)$ |
| Second hidden group | $\sigma(u,0,\tau v)$ | $-\sigma(1-2v^2)\hat y/u$ |

Add $i\lambda$ times the sum of the hidden groups to the main group. Each wave is transverse. For either fixed $\sigma$, the hidden waves have the same axial phase. Averaging over $\tau$ leaves only the $xy$ and $yx$ entries of $n\otimes e$. Summed across both hidden groups these are $u^2-(1-2v^2)=v^2$ and $-v^2$. Thus the hidden **entire symmetric gradient vanishes everywhere on the axis**, while the hidden magnetic component is $2i\lambda v^2\cos(u r_x)$. Its electric field vanishes at the origin and its $E_z$ vanishes everywhere. The main group gives $E_z=\cos(u r_x)$ and $B_z=0$ on the axis.

Consequently the axial E2 observations, both axial zero-change lines and even the full electric field at the origin are identical to those of the main beam alone with $p$ replaced by $p+2m\lambda v^2$. The calibration illumination can be kept fixed if $E_c=0$. This ambiguity survives perfect counting and knowledge of $m$. It concerns this set of observations, with no statement about other possible observables.

Take $u=25599/25601$, $v=320/25601$, $\lambda=1/1250$, $p=2.5\times10^{-8}$, $m=0.004$. The relative displacement exceeds 0.03999687. These are synthetic parameters. The approximate scale of the ratio of multipoles is motivated by the [transition-moment comparison in Table I](https://arxiv.org/pdf/1306.0067) and the [experimental M1 upper-bound study](https://arxiv.org/abs/1610.04321). No numerical bound on $m$ from that literature enters our theorem.

### 2.2 Finitely many samples cannot give an exact universal formula

Even allow the full symmetric gradient and electric field at any finite list of sites and any open aperture about $+\hat x$. Suppose these data determine $B_z(0)$ on all finite superpositions. The kernel of the linear observation map must be contained in the kernel of the target. Factoring through the finite-dimensional image and extending a linear functional then gives a complex linear reconstruction. The same reasoning works under a positive total-amplitude cap by scaling any kernel witness down.

Restrict to $n=(\cos\theta,\sin\theta,0)$, $e=(-\sin\theta,\cos\theta,0)$. The target is 1. At each projected position $(U_j,W_j)$ the data are a common phase times harmonics of order $\pm1,\pm2$ only. Merge coincident projections. With $q=\exp(i\theta)$ the putative identity reads

$$
 1=\sum_j P_j(q)\exp(\alpha_j q+\beta_j/q),\quad
 \alpha_j=(iU_j+W_j)/2,\quad \beta_j=(iU_j-W_j)/2,
$$

where the Laurent polynomials have no constant term. By the holomorphic identity theorem equality holds on the punctured complex plane. If any nonzero $\alpha_j$ has a nonzero polynomial, choose a ray along which the largest real exponential rate among active terms is positive and unique. This is possible by aligning with a nonzero coefficient and perturbing away from finitely many ties. Divide by that fastest exponential. The corresponding nonzero Laurent polynomial would decay exponentially at infinity, which is impossible. The remaining origin polynomial cannot equal 1. Thus a finite calibration needs an approximation bound or a stronger field model. This proof does not require paraxial expansions.

## 3. A planar construction with uniform error

In each illumination assume a complex transverse angular spectrum of propagating waves. It may be a finite sum or a vector measure with Euclidean total variation. In the two cones

$$
 t=y^2+z^2\le T=\delta^2,\qquad \delta=1/80
$$

allow total variation at most 1.1. Outside allow at most $10^{-11}$ in the same normalized **amplitude** units. This severe independent hypothesis limits stray waves. No inference of it from the finite samples is made. A common translation-invariant motional average multiplies the spectrum by a characteristic function of modulus at most one, so the same analysis applies to such carrier averages. Different kernels at different settings require transfer bounds.

Put $w=y^2$, $Z=z^2=t-w$ and $s_0=\sqrt{1-t}=|x|$. For a plane wave, use $D=x e_x-y e_y$, $S=x e_y+y e_x$, $X=x e_z+z e_x$, $Y=y e_z+z e_y$. Direct inversion and transversality give

$$
 B_z=\left(1-\frac{2w}{1-Z}\right) S-\frac{2xy}{1-Z}D,\qquad
 E_z=\frac{xX+yY}{1-2Z}. \tag{3}
$$

The first identity separates the antisymmetric derivative from two symmetric ones. Dropping $D$ can be dangerous even near the axis. In addition to $|D|,|S|,|X|,|Y|\le1$ for a unit polarization, we have $D=-2y e_y-z e_z$, so $|D|\le2\sqrt t$ and $|Y|\le\sqrt t$.

Let $C_x(a)$ average translations by $\pm a\hat x$ and $S_x(a)$ take the positive translation minus the negative divided by $2i$. Use corresponding operators along $y$. Their symbols are $\cos(ax)$ and $\sin(ax)$. All expressions are evaluated at the origin. Set

$$
 W=4A/b^2,\qquad U=2H/h,
$$

$$
 \mathcal B=[1-W C_x(a)(1-C_y(b))]S
                - U S_x(d) S_y(h)D,\qquad
 \mathcal E=L S_x(\ell) C_y(2)X+S_y(1)Y . \tag{4}
$$

| Constant | Exact decimal used | Constant | Exact decimal used |
|---|---:|---|---:|
| $a$ | 1.076873986311804 | $A$ | 2.109334978344740 |
| $b$ | 3.464101615137754 | $H$ | 1.114882363792268 |
| $d$ | 2.028757838110434 | $L$ | 1.578762516344612 |
| $h$ | 2.449489742783178 | $\ell$ | 2.455643862879440 |

For $\mathcal B$ use the origin, $(\pm a,0)$, $(\pm a,\pm b)$ and $(\pm d,\pm h)$. For $\mathcal E$ use $(\pm\ell,\pm2)$ and $(0,\pm1)$. All independent sign combinations are used at zero third coordinate. Each site needs one E2 pair. Use one more pair for $V$ at the origin. No numerical derivatives or path integrals are required.

### How the baselines were chosen

For exact design constants solve $a\tan a=2$, $d\cot d=-1$, $\ell\cot\ell=-3$ in the quadrants indicated by the table. Set $A=\sec a,H=\csc d,L=\csc\ell,b=\sqrt{12},h=\sqrt6$. The longitudinal factors then have prescribed slopes in $t$ at the axis. The transverse factors supply independent slopes in $w$. For example, the $D$ coefficient should be $-2\operatorname{sgn}(x)y(1+t/2-w+O(t^2))$. Using a half-period baseline with vanishing longitudinal slope would miss $t/2$. The exact design gives sixth and fourth order as $\delta\to0$. The fixed decimals below include a rounding floor.

### Error proof for the tabulated constants

After removing the sign of $x$ where necessary, the three products to be approximated are as follows. Extend each quotient continuously at zero. Here $\operatorname{sinc} r=\sin r/r$.

| channel | longitudinal $f(t)$ | transverse $g(w)$ | target $R$ | first-order target |
|---|---|---|---|---|
| $S$ correction | $A\cos(a s_0)$ | $2(1-\cos(b\sqrt w))/(b^2w)$ | $1/(1-Z)$ | $1+t-w$ |
| $D$ correction | $H\sin(d s_0)$ | $\operatorname{sinc}(h\sqrt w)$ | $s_0/(1-Z)$ | $1+t/2-w$ |
| $X$ term | $L\sin(\ell s_0)$ | $\cos(2\sqrt w)$ | $s_0/(1-2Z)$ | $1+3t/2-2w$ |

Let $\epsilon=10^{-13}$ and write the last column as $1+c_1t-jw$. The verifier bounds $|f(0)-1|,|f'(0)-c_1|,|g'(0)+j|$ by $\epsilon$, with $g(0)=1$. For a scale $K$ and argument coefficient $\alpha$, $|f''|/2\le K(\alpha^2/s_0^2+\alpha/s_0^3)/8$. With $s_0\ge0.9999$ the respective quadratic remainder coefficients are at most $(0.61,0.88,1.75)$. The alternating series for $g$ gives $(0.41,0.31,0.67)$ from $b^4/360,h^4/120,16/24$. If the two coefficients in a row are $c_f,c_g$, expansion using $|g|\le1$ bounds the product error from the last column by

$$
 [c_1j+c_f+(1+c_1T)c_g]t^2+4\epsilon .
$$

For the first two targets the remainder from their linear terms is at most $t^2/(1-T)$. For the second, multiply through by $1-Z$ and use $|s_0-1+t/2|\le t^2/(8\cdot0.9999^3)$ and $|Z^2-tZ/2|\le t^2/2$. For the third the analogous coefficient is $(1/(8\cdot0.9999^3)+3)/(1-2T)$ since $|4Z^2-tZ|\le3t^2$.

Thus each of the first two products misses its target by at most $4t^2+4\epsilon$. Their prefactors are bounded by $2t$ and $4t$ including the fields. For $Y$ use $|\sin y-y/(1-2Z)|\le |y|t(1/6+2/(1-2T))$. Combining terms proves the per-unit-mode bounds

$$
 |\mathcal B-B_z|\le6t(4t^2+4\epsilon),\qquad
 |\mathcal E-E_z|\le16t^2+4\epsilon . \tag{5}
$$

Outside the cones use only the operator sums of absolute coefficients plus the target, bounded by $2+2W+U$ and $2+L$. Integrating in total variation gives

$$
 g_B=1.1\cdot6T(4T^2+4\epsilon)+(2+2W+U)10^{-11}
 \le 1.43874\times10^{-10},
$$

$$
 g_E=1.1(16T^2+4\epsilon)+(2+L)10^{-11}
 \le 4.29724\times10^{-7}. \tag{6}
$$

These bounds precede position, phase, counting and other instrument errors.

## 4. Why the magnetic order is sharp in a separable class

Consider any linear $D,S$ filter whose $D$ multiplier on $x,y>0$ has the form $-2y F(t)J(w)$. This includes any one product of an axial translation filter and a transverse translation filter there. The $S$ multiplier is unrestricted. Functions may depend on the aperture. For any $0<T\le1/80^2$ the worst error on a unit mode with $t\le T$ is at least $T^3/300$.

Indeed, choose the four directions given by rows $t=T/2,T$ and columns $w=T/8,T/4$, with positive square roots for all coordinates. Normalize the polarization proportional to $(xz,-yz,-(x^2-y^2))$. It is transverse and $S=0$. Its pre-normalization squared length is $(x^2+y^2)z^2+(x^2-y^2)^2\le x^2+y^2$. Consequently $|D|\ge\sqrt{x^2+y^2}\,z$ after normalization and $2y|D|\ge T/3$.

The four desired factors form the matrix $K_{ij}=\sqrt{1-t_i}/(1-t_i+w_j)$. The absolute determinant is

$$
 \frac{\sqrt{(1-t_1)(1-t_2)}\,(t_2-t_1)(w_2-w_1)}
 {\prod_{i,j}(1-t_i+w_j)} >0.06T^2.
$$

Every entry is below 1.01. Changing all entries by at most $\eta=T^2/100$ changes the determinant by at most $4(1.01)\eta+2\eta^2<0.06T^2$, including complex perturbations. The separable factors give rank at most one and hence cannot meet this accuracy on all four directions. Multiplication by $2y|D|$ proves the lower bound. Equation (5) with exact design constants matches the power of $T$. There is no lower bound here on filters using extra tensor components or sums of several separable products, and no claim of minimal site count.

## 5. From binary data to calibrated complex amplitudes

The next result is conditional. Its purpose is to put the magnetic rejection and the E2 calibration on the same scale as counting noise. All tolerances below are **requirements**. No assertion of their achievement is used.

### 5.1 Acquisition model

For each individual complex line amplitude $R$ in (1), allow a fixed known complex compensation $o$ from a coherent drive on that line. A residual transfer error $\xi$ gives the actual dimensionless coupling $r=R+o+\xi$. We require $|r|\le2$ independently and $|\xi|\le \tau$ from the table below. Compensation reduces the needed range of the final Rabi angle. Its error is included in $\xi$. A numerical subtraction after detection does not have the same effect.

Start in the lower state, drive on resonance for duration $\alpha/\Omega_*$ and read out one of two transverse Bloch components, for example with calibrated phase-shifted analysis pulses followed by shelving. Rotation about the equatorial drive axis takes the initial pole to a vector with transverse length $|\sin(\alpha |r|)|$. After the known signed interchange of the readout axes the two ideal means divided by contrast are the real and imaginary components of

$$
 u_\alpha=\sin(\alpha |r|)\,r/|r|
$$

with value zero at zero. For each component use independent $\pm1$ shots with mean $C (u_\alpha)_i+\beta_i$, where $0.9\le C\le1$ is the contrast value used in analysis. Allow a different known $C$ per setting. Miscalibration and other binary mean errors are bounded by $|\beta_i|\le0.001$ on pilots and $b_0=0.00002$ on final settings. Fixed biases and transfer errors may share signs across all settings. Counts across settings and shots must be independent conditional on fixed apparatus parameters. Pilot and final settings, offsets, phases and sample sizes are fixed in advance. Discarding and repeating until acceptance would require fresh coverage accounting.

| Group | Real settings | Final $\alpha$ | $\sqrt N$ per real setting | $\tau$ per complex line |
|---|---:|---:|---:|---:|
| $V_s$ | 4 | $10^8$ | 1800 | $4\,10^{-12}$ |
| $\mathcal B_s$ | 44 | $2\,10^6$ | 2000 | $1.5\,10^{-10}$ |
| $\mathcal E_s$ | 24 | 16 | 1000 | $3\,10^{-5}$ |
| $V_c$ | 4 | 1000 | 600 | $10^{-6}$ |
| $\mathcal B_c$ | 44 | 10 | 800 | $5\,10^{-5}$ |
| $\mathcal E_c$ | 24 | 16 | 600 | $5\,10^{-5}$ |

At each final $\alpha$ also schedule both quadratures at $\alpha/2^k,\ldots,\alpha/2$, with $k$ the least nonnegative integer such that $\alpha/2^k\le1/4$. Use 62,500 shots per real pilot setting. Form the two-vector of sample means divided componentwise by the respective contrast. Reject if its Euclidean length exceeds 0.32 on any pilot or 0.699 on any final pair. On final vectors $u'$ estimate

$$
 \widehat R=f(u')/\alpha-o,\qquad f(u')=\frac{\arcsin |u'|}{|u'|}u',\quad f(0)=0. \tag{7}
$$

Combine with (1) and (4) to obtain $\widehat V_j,\widehat B_j,\widehat E_j$. Solve (2) with all entries replaced by estimates. Equivalently with $\rho=\widehat B_s/\widehat B_c$,

$$
 \widehat p=\frac{\widehat V_s-\rho\widehat V_c}
                   {i(\widehat E_s-\rho\widehat E_c)},\qquad
 \widehat m=\frac{\widehat V_c-i\widehat p\widehat E_c}{\widehat B_c}.
$$

Reject a singular solve and require all the following data gates.

$$
 |\widehat B_s|\le3\,10^{-7},\quad |\widehat B_c|\ge0.95,\quad
 |\widehat E_s|\ge0.98,\quad |\widehat E_c|\le0.01,
$$
$$
 2.4\,10^{-8}\le|\widehat p|\le2.8\,10^{-8},\qquad
 |\widehat m|\le0.005. \tag{8}
$$

These last windows certify performance around one design point. They do not impose a theoretical value on the true $p$ or $m$.

### 5.2 Joint probability bound and phase ambiguity

Use [Hoeffding's bounded-sum inequality](https://doi.org/10.1080/01621459.1963.10500830). For clarity, the needed version follows by bounding the centered log moment generating function of a sign by $\lambda^2/2$. Its second derivative is the variance under exponential tilting, at most one, and its value and derivative vanish at zero. Multiply over independent signs, apply Markov's inequality to each tail and optimize. Hence a weighted sum of centered sample means with weights $w_i$ exceeds $q\sqrt{\sum_i w_i^2/N_i}$ in absolute value with probability at most $2\exp(-q^2/2)$.

First bound every undivided centered mean by $6/\sqrt N$. Write $n_{\rm all}$ for the number of real settings including pilots. Failure costs at most $2n_{\rm all}\exp(-18)$. At an accepted pilot the true vector length is then at most $0.32+\sqrt2(0.024+0.001)/0.9<0.36$. The first angle is at most $1/2$. Since $\sin(0.375)>0.36$, each pilot angle must be below 0.375 by induction, as each following angle is at most 0.75. Thus the final angle is on the desired branch. This step excludes a large rotation masquerading as a near-zero signal.

For each final pair the true and estimated vectors and their joining segment lie in the radius-0.699 disk, using $\sin(0.75)+\sqrt2(6/600+b_0)/0.9<0.699$. There the derivative norm of $f$ is bounded by $(1-0.699^2)^{-1/2}<1.4$. The second derivative norm is at most $0.699/(1-0.699^2)^{5/2}<4$. Indeed integrate $u/\sqrt{1-r^2|u|^2}$ in $r$ from zero to one. The integrand's second directional derivative on a unit direction has norm at most $3r^2|u|/(1-r^2|u|^2)^{5/2}$ by differentiation. This also bounds the Taylor remainder in the required direction.

Linearize (7) at the **true** ideal vector. Apart from the linear term applied to centered counting noise, each raw complex error has norm at most

$$
 d_i=\tau_i + \frac{2.2 b_0+5(6/\sqrt{N_i}+b_0)^2}{\alpha_i}. \tag{9}
$$

Here $1.4\sqrt2/0.9<2.2$ accounts for the mean bias. The factor 5 covers the quadratic remainder, including the bias. Linear coefficients in this expansion are deterministic at the true parameters even though the final matrix inverse uses random estimates.

### 5.3 Propagating all six groups through the solve

For the three combinations $V,\mathcal B,\mathcal E$ the sums of absolute complex line weights are bounded by $l_i=(1,5.75,4.47)$ and the sums of their squared magnitudes by $q_i=(0.5,2.38,1.69)$. For $V$ this follows from the two half weights. The E2 combinations each give a factor $\sqrt3$ for the absolute sum and $3/2$ for the squared sum. Before these factors, the sums are $1+2W+U,L+1$ and the squared sums are $1+3W^2/4+U^2/4,L^2/4+1/2$, respectively. The separate sites in (4) account for the divisors.

Define $P=3\,10^{-8}$, $M=0.006$, $F=\max(1,|p|/P,|m|/M)$ and $h_i=(1,M,P)$. In each row consider the residual at the **true** coefficients

$$
 Z_j=\widehat V_j-i p\widehat E_j-m\widehat B_j .
$$

The real or imaginary part of its linear counting term is a weighted sum of centered means. Multiplication by a complex scalar rotates and scales the two real coordinates, so each real projection uses the derivative operator norm just once per complex line. The sum of squared weights divided by shot counts is bounded by

$$
 F^2(1.4/0.9)^2\sum_{i\in j}\frac{h_i^2 q_i}{N_i\alpha_i^2}.
$$

Use the bounded-sum inequality with $q=3.3$ on each of the four row components. They need not be independent of the first event. A union bound, $\sqrt2(3.3)(1.4)/0.9<7.26$, (6) and (9) imply simultaneously $|Z_j|\le F R_j$ on acceptance, with

$$
 R_j=7.26\sqrt{\sum_{i\in j}\frac{h_i^2 q_i}{N_i\alpha_i^2}}
       +\sum_{i\in j} h_i l_i d_i + M g_B+P g_E. \tag{10}
$$

The index order within each row is $V,\mathcal B,\mathcal E$. A union over the linear terms uses the unknown but fixed $p,m$, so it does not condition on the observed fit. The probability of acceptance with any theorem error bound violated is at most

$$
 2n_{\rm all}\exp(-18)+8\exp(-3.3^2/2)\le0.034599742 .
$$

This is an unconditional repeated-experiment guarantee with a possible refusal to report. It is neither a posterior probability nor a coverage claim conditional on passing a rare gate.

## 6. Numerical certificate and a nonempty test case

The following numbers are rounded upwards. The verifier uses the unrounded rational bounds throughout.

| Row | Linear counting | All remaining terms of (10) | $R_j$ |
|---|---:|---:|---:|
| $s$ | $3.75340\,10^{-11}$ | $1.85095\,10^{-11}$ | $5.60435\,10^{-11}$ |
| $c$ | $1.19903002257\,10^{-5}$ | $4.3983085574\,10^{-6}$ | $1.63886087830\,10^{-5}$ |

Subtract (2) at the fitted and true parameters using the **measured** matrix. With $r_*=3\,10^{-7}/0.95$, (8) and the triangle inequality give

$$
 |\widehat p-p|\le F D_p,\quad D_p=\frac{R_s+r_* R_c}{0.98-0.01r_*}
 \le 6.24682\,10^{-11},
$$
$$
 |\widehat m-m|\le F D_m,\quad D_m=\frac{R_c+0.01D_p}{0.95}
 \le1.7251168\,10^{-5}.
$$

If $F>1$, the component attaining the maximum would imply $P\le 2.8\,10^{-8}/F+D_p$ or $M\le0.005/F+D_m$. Both are impossible. Therefore $F=1$. This argument avoids assuming a small true M1 or dividing by a presumed weak amplitude. Finally

$$
 \boxed{\displaystyle \frac{|\widehat p-p|}{|p|}
    \le \frac{D_p}{2.4\,10^{-8}-D_p}\le0.0026096308.} \tag{11}
$$

### Synthetic validation

Use the main and hidden waves in Section 2.1, and $n=\hat x,e=\hat y$ as calibration. The verifier builds the raw complex line pairs from those transverse plane modes at the actual positions. Their recombination gives $|\mathcal B_s-B_s|\le2.649\,10^{-15}$ and $|\mathcal E_s-E_s|\le6.721089\,10^{-8}$. The noiseless corrected fractional error is below $6.764\,10^{-8}$ compared with nearly 4% from the hidden component alone. These numbers illustrate one field. The uniform guarantee uses (5) and (6).

For this example the probability of passing all gates is greater than 0.9999 under the following idealizations. Take zero transfer and readout biases, contrast 0.9, and round each component of the negative synthetic line amplitude to a grid of step $1/(2\alpha)$ for its compensation. This choice uses the known synthetic field. It is an existence witness for fixed offsets, with no allowance for tuning them from real data. The final angle is below 0.36 and the largest pilot angle below 0.18. On the individual bounded-sum event of Section 5.2 the vectors remain inside both acceptance disks and the error of each final line from counting is at most $1.4\sqrt2\cdot6/(0.9\alpha\sqrt N)$. The verifier propagates these radii using $l_i$ for all six combinations, checks the field gates, and applies the same measured inverse to perturbations from the noiseless fit. The two fitted gates hold throughout. Here $2n_{\rm all}\exp(-18)<0.0001$. This rules out a vacuous acceptance region under the model. It does not forecast a laboratory pass rate.

### Resource cost

The schedule requires 359,200,000 binary outcomes including pilots. Summing shot counts times pulse areas gives at most $1.678503\,10^{15}$. At the illustrative scale $\Omega_*=30,000,000$ rad/s, this means approximately $5.5950\,10^7$ seconds of probe exposure, about 648 days for one ion. The longest pulse lasts about 3.33 s. Preparation, analysis, recooling, shuttling, offset tuning, hardware calibration, extra null tests and any retries would add time. A higher drive scale cannot be assumed to preserve contrast or spectral isolation.

## 7. Experimental meaning, falsification and open gaps

### What the magnetic calibration buys

At the synthetic scale $|m/p|=160{,}000$, ignoring M1 would require $|B_s/E_s|<2.1875\,10^{-8}$ even with the **entire** 0.35% allowance assigned to M1. The example has $|B_s/E_s|\simeq2.50\,10^{-7}$. It defeats an axial E2 diagnostic. The transverse samples supply a signed correction and the second illumination fits its coefficient. The null gate in (8) still matters because large $|\rho|$ magnifies the calibration-row noise. In the certificate the calibration row alone can contribute up to approximately $5.18\,10^{-12}$ in the science numerator after multiplication by $r_*$. A presumed exact magnetic calibration would miss this term.

The cone restriction is doing real work. The worst magnetic contribution of stray propagating modes of amplitude mass $a_{\rm out}$ is at most $M(2+2W+U)a_{\rm out}$ in the science row after scale closure. There is no suppression by the aperture for that term. A larger measured tail could instead be bounded mode by mode using the actual multiplier in (4), with its phase uncertainty, and substituted in (10). Evanescent fields are excluded and would need a separate bound. Section 2.2 rules out establishing an exact-field guarantee from the finite samples alone.

### How to audit the transfer budget

The transfer limits in Section 5 are complex norms in units of $\Omega_*$. They include all uncanceled coherent effects, with no independence credit. For example, for a line with nominal amplitude $R$ and known offset $o$, let the relative errors of their complex gains be bounded by $\gamma_R,\gamma_o$. If the field contribution can change by $\Delta$ from spatial registration or moving the quantization axis, and additional coherent terms have total modulus $u_{\rm add}$, a sufficient test is

$$
 \gamma_R |R|+\gamma_o|o|+(1+\gamma_R)\Delta+u_{\rm add}\le\tau .
$$

A relative amplitude error $a$ and phase error $\phi$ in radians permit $\gamma\le |a|+(1+|a|)|\phi|$. The calibrated gains must include pulse timing and phase conventions. A phase change common to every entry of a row cancels in (2). Independent line phase changes do not. At the proposed scale the $V_s$ and $\mathcal B_s$ tolerances correspond to only $0.00012$ and $0.0045$ rad/s per complex line, respectively.

Some concrete checks for a future experiment follow.

* **E2 rejection at the origin.** With complex gain errors $\eta_+,\eta_-$ on the two zero-change lines, the leaked gradient is $i(\eta_+-\eta_-)G_{zz}/2$. Simultaneously record the difference channel to bound $G_{zz}$. If its magnitude is $10^{-6}$, allocating $4\,10^{-12}$ to this effect alone requires a differential gain below $8\,10^{-6}$. The raw line gates are more conservative because they also constrain average gain, changes of field, and compensation errors.
* **Spatial registration.** For a fixed frame the E2 line symbol is $(x\pm i y)(e_x\pm i e_y)/\sqrt3$. For displacement error $\Delta r$ its change is bounded by $|\Delta r|$ times the total variation of that line's angular spectrum, by $|\exp(i n\cdot\Delta r)-1|\le|\Delta r|$. For the synthetic science beam the main group is dark on these lines and each hidden polarization is real up to a common phase. The bound is at most $2\lambda|\Delta r|/\sqrt3$. Even giving all $1.5\,10^{-10}$ to registration, a sufficient worst-case displacement tolerance is about $1.62\,10^{-7}/k$, roughly 53 femtometres at $2.05\,\mu\mathrm m$. This pessimistic sufficient tolerance illustrates the difficulty. Common translation of all probes changes the origin and preserves the theorem. Differential motion and frame rotation require evidence, for instance measured local slopes, deliberate dithers and repeated interleaved field maps.
* **Additional rank-one terms.** A stray static electric field can induce a Stark amplitude. A rank-one contribution with the same dependence as $iE_j$ is exactly degenerate with $p$ in (2). Inject known DC fields of both signs in three directions, measure complex slopes, and bound the residual using independently determined field offsets and nonlinearity limits. The product of residual fields and slope bounds must be included in $u_{\rm add}$. Also constrain tensor Stark contributions on the calibration lines. An unconstrained signal-like term voids (11) even with perfect counts.
* **Beyond resonant two-level dynamics.** Test the finite pulse model by varying power, detuning, analysis phase, delay and motional occupation. Light shifts, off-resonant excitation, nonidentical carrier averages, coherence loss, readout imbalance, residual spectral components and imperfect state preparation must fit the coherent or mean-error ledgers. A small change in a measured contrast is not by itself such a test. A shift in the effective optical mode between Zeeman frequencies matters even at a common laser power.
* **Statistical calibration.** The bound assumes fixed externally validated tolerances and a predeclared acquisition. If those tolerances are themselves random confidence bounds, add their simultaneous failure probabilities to 0.034599742. Independent calibration runs and pilot optimization consume resources beyond the stated shot count. An actual apparatus would need its own validation and pass-rate estimate.

Three sensitivity tests in the script raise the stray amplitude cap to $2\,10^{-9}$, relax the magnetic gate to $4\,10^{-6}$, or relax the science E2 magnetic transfer to $10^{-9}$. Each single change loses the claimed threshold under this proof. Failure of a sufficient test alone does not prove experimental impossibility.

### Electromagnetic reference and weak charge

The E2 reference is on the same transition. The known angular factors, normalized amplitudes from all 34 E2 lines per illumination, frequency and phase transfer, and interpolation of the two fields enter the ratio measurement. A common overall unknown $Q$ sets the scale of the normalized fields and cancels from their **experimental calibration** in Rabi units. The ratio $p$ itself contains $Q$ in its definition. For an absolute reduced amplitude one must multiply by $kQ/(2\sqrt{10/6})$. If a separate relative error bound $u_{\rm ref}$ for that factor were available, the total fractional bound would be

$$
 (1+0.0026096308)(1+u_{\rm ref})-1 .
$$

For example a hypothetical $u_{\rm ref}=0.0008$ would allow about 0.003412, with any reference failure probability charged separately. No such calibration is asserted. No absolute $d_{\rm w}$ or weak charge is inferred. The coefficient connecting APV to weak charge, including atomic and nuclear theory uncertainties, is outside the ratio result.

## 8. Relation to previous work and scope of verification

The [1997 Cs experiment](https://doi.org/10.1126/science.275.5307.1759) is the card's measured benchmark. The [single-ion proposal](https://doi.org/10.1103/PhysRevLett.70.2383) and [entangled-ion proposal](https://doi.org/10.1103/cgsc-gqnq) motivate careful control of parity-conserving amplitudes. The [latter preprint, Fig. 2 and phase-swap discussion](https://arxiv.org/pdf/2503.20003) uses a differential light shift. This analysis works with resolved complex transition couplings and makes no claim to refute that proposal.

The [Ba M1 method](https://arxiv.org/abs/1306.0067) and [its experimental implementation](https://arxiv.org/abs/1610.04321) already use the different angular responses of E2 and M1 and the pure E2 lines to diagnose polarization. [Structured-light quadrupole analysis](https://arxiv.org/abs/2608.19054) studies constraints from transversality. A [vector-beam APV study](https://arxiv.org/abs/2612.18567) controls longitudinal electric and magnetic channels for hydrogen-like systems. I claim no novelty for the angular factors, Maxwell identities, coherent cancellation, or concentration inequality. The proposed contribution is the axial indistinguishability result, the finite planar inversion with an order-matching lower bound in its class, and the quantified conversion of its errors into a two-illumination APV certificate. I did not find this combination in the works checked. This limited literature comparison does not establish priority.

The supplied verifier checks the bounds on derivatives and Taylor remainders, the four-direction minor, exact axial cancellation, displaced complex line reconstruction, acceptance over entire counting intervals, tail probabilities, resource sums, error propagation and nine negative controls. It uses rational endpoints, outward rounding, integer square roots, Taylor polynomials for sine and cosine with absolute remainders, and positive partial sums to lower-bound exponentials. It is a numerical and algebraic companion to the proof. The analytic identity theorem, angular-momentum and optical model, experimental assumptions and absence of unknown systematics are not established by executing software.
