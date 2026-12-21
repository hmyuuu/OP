# PC-7320 · Static levitation of a nonspinning nanomagnet

**Partial result on the modeling entry point.** No particle was trapped in this work. The [Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7320) asks for an experimental demonstration. These results give predictions and controls for such a test. They assume a uniform single domain, a spherical rigid body, a uniaxial easy axis and the specified local static field.

## Findings

* At the nominal **5 nm diameter**, the conservative, zero-rotation bias interval runs from **145.624 to 507.916 µT** (rounded, endpoints excluded). The supremal radius over weak biases is **5.46178338–5.46178339 nm**, about 19.04% above the intersection of two published asymptotic edge estimates evaluated with the same constants. The exact conservative source polynomial already contains the zero-gravity stability diagram. The advance here is a one-variable criterion, proof of the global cutoff and certified edges including gravity.
* With finite anisotropy and positive Gilbert damping, the transverse linearization has **exactly two unstable real dimensions even at zero gas pressure**. At 250 µT the nominal zero-gas amplitude exponent lies in **[0.00277667, 0.00277668] s⁻¹**. Across diameters 4.5–5.5 nm, biases 200–300 µT, a range of anisotropies and damping constants, and both drag rates up to 10 s⁻¹, the unstable exponent stays below **12.19 s⁻¹**. At 550 µT for 5 nm or 250 µT for 8 nm it exceeds **35 million s⁻¹**. Escape time cannot be inferred from these local rates alone.
* For the full deterministic nonlinear equations at 5 nm and 250 µT, a specified set of nonspinning releases stays confined through **0.8 ms** (over 1,009 nominal radial periods). A much smaller set lasts through **160 ms** (over 319 axial periods). The bounds include both tilts, translation and induced angular momentum. Section 5 gives the restrictive initial conditions. A separate **linear** gas-noise estimate in §6 allows larger amplitudes.

### Comparison and inputs

[Rusconi et al., PRB 96, 134419](https://doi.org/10.1103/PhysRevB.96.134419) give the field, conservative characteristic polynomial and asymptotes in Eqs. (1), (20)–(23). Their [companion PRL](https://doi.org/10.1103/PhysRevLett.119.167202) develops the spin mechanism and quantum fluctuations. [Kustura et al., PRB 105, 174439](https://doi.org/10.1103/PhysRevB.105.174439) already predict long transient confinement numerically. I use [their arXiv v3](https://arxiv.org/abs/2106.14858v3), Eqs. (1)–(6), Table I and §IV for the damping convention, trap scales and comparison. Their Eq. (9) motivates treating the moment as locked. Keeping its small relative motion gives a nonzero vacuum growth term. This qualifies extrapolation of the gas-limited regime to arbitrarily small pressure. It is compatible with gas dominance over their simulated range. [Ahrens and Vinante](https://doi.org/10.1103/hdh6-r1gy) observed gyroscopic coupling with superconducting support. The field-only support required by PC-7320 remains to be demonstrated. [Stickler, Hornberger and Kim](https://doi.org/10.1038/s42254-021-00335-0) review the broader rotational setting.

The size targets [Alfa Chemistry listing #11745 in Nanowerk](https://nanowerk.com/nanocatalog/other-nanoparticles/ce644e0/surfactant-free-5-nm-cobalt-nanoparticles). I interpret the listed 5 nm as diameter. Stock, magnetic core size, shape, oxidation and crystal structure need verification. I assume an hcp-like effective material. The nominal magnetization is rounded from the scale used with this anisotropy in [Crystals 14, 375](https://doi.org/10.3390/cryst14040375). The density is the usual cobalt value, also given in [Nanoshel's cobalt specification](https://www.nanoshel.com/product/cobalt-nanoparticles) for a different powder. [Measurements of nanoscale cobalt](https://doi.org/10.1038/srep14749) illustrate the sensitivity of effective anisotropy to structure. No catalog entry establishes the constants for a particular grain.

| Fixed model input | Value in SI units |
|---|---:|
| Magnetization $M_s$, density $\rho$ | $`1.40\,10^6`$ A/m, $8900$ kg/m³ |
| Uniaxial energy density $K$, nominal | $450000$ J/m³ |
| Positive gyromagnetic convention $\gamma$, Gilbert coefficient $\eta$ | $`1.76\,10^{11}`$ rad/(s T), $0.01$ |
| Gradient $G$, curvature $C$, downward acceleration $g$ | $10^4$ T/m, $10^6$ T/m², $9.81$ m/s² |

Digits in enclosures describe arithmetic with these inputs taken exactly. They do not express material accuracy. The gradient and curvature follow Kustura et al.'s microtrap example. No fabrication tolerances or measured field map are assumed.

## 1. Equations and scaling

Write $\mathbf m,\mathbf n$ for the unit moment and signed easy axis. Both point along $-\hat z$ at equilibrium. For radius $R$, volume $\mathcal V=4\pi R^3/3$, mass $M=\rho\mathcal V$, dipole magnitude $\mu=M_s\mathcal V$ and inertia $I=2MR^2/5$, put

```math
 a=\mu/M,\quad S=\mu/\gamma,\quad
 W=10^7\,{\rm s}^{-1},\quad \beta=W/\gamma,\quad
 j=S/(IW),\quad A=2K/(M_s\beta).
```

Mechanical angular momentum is $S\boldsymbol\ell$. Angular velocity is $Wj\boldsymbol\ell$. Set $\tau=W t_{\rm phys}$ and denote $\tau$ derivatives by primes. The constant nonnegative gas rates are $`t=\Gamma_t/W,\ r=\Gamma_r/W`$ in these units. The mechanical roll angle is cyclic and irrelevant to the axial symmetry of the particle. Nonspinning means $\boldsymbol\ell=0$ at equilibrium and at the specified releases. Transverse response necessarily involves some rotation.

Use Cartesian coordinates $(X,Y,z_{\rm lab})$ and the static source-free quadratic field

```math
 {\bf B}=\left((G-Cz_{\rm lab}/2)X,\;(-G-Cz_{\rm lab}/2)Y,\;
 b+Cz_{\rm lab}^2/2-C(X^2+Y^2)/4\right).
```

At the origin $|{\bf B}|$ has a strict local minimum when $`0<b<2G^2/C`$, by its Hessian. Gravity along $-\hat z$ shifts the rest position to $`z_*=-g/(aC)`$, about $-62.36$ nm. Include this shift throughout. Write $D_0=\mathrm{diag}(1,-1)$ and define

```math
\begin{aligned}
 q&=G(X,-Y)/\beta,\quad p=q',\quad Z=(z_{\rm lab}-z_*)\sqrt{C/\beta},
 &v&=Z'/\sqrt{2c},\qquad c=aC/(2W^2),\\
 U_0&=aG^2/(\beta W^2),\quad k=g/(2aG),\quad N=1+kD_0,
 &U&=U_0(1+k^2),\quad V=2kU_0,\\
 d&=g/(a\sqrt{C\beta}),\quad f=\sqrt{C\beta}/G,
 &B&=(b+g^2/(2a^2 C))/\beta.
\end{aligned}
```

Here $1$ on a plane denotes the identity. Put $u=\mathbf m_\perp$, $w=\mathbf n_\perp$, $l=\boldsymbol\ell_\perp$, $m_z=-1+h$, $`n_z=-1+n_0`$ on the negative chart. Thus $h=1-\sqrt{1-|u|^2}$ and similarly for $n_0$. Then $\mathbf b={\bf B}/\beta$ has components

```math
 \mathbf b_\perp=N_Zq,\quad N_Z=N-fZD_0/2,\qquad
 b_z=B+\Delta,\quad \Delta=Z^2/2-dZ-c|q|^2/(2U_0).
```

The deterministic equations in these coordinates are

```math
\begin{aligned}
 q'&=p,&p'&=U_0N_Zu+c(1-h)q-tp,\\
 Z'&=\sqrt{2c}\,v,&v'&=\sqrt{2c}[-Z+h(Z-d)-fu\cdot D_0q/2]-tv,\\
 \mathbf n'&=j\boldsymbol\ell\times\mathbf n,&
 (\boldsymbol\ell+\mathbf m)'&=\mathbf m\times\mathbf b-r\boldsymbol\ell,\\
 \mathbf m'&=\mathbf m\times\mathbf H-\eta\mathbf m\times e,&
 \mathbf H&=\mathbf b+A(\mathbf m\cdot\mathbf n)\mathbf n,\quad
 e=\mathbf m'-j\boldsymbol\ell\times\mathbf m .
\end{aligned} \tag{1}
```

The first two lines follow from $a\nabla(\mathbf m\cdot{\bf B})-g\hat z$ plus drag. The implicit last line is nonsingular. With $\Pi_m=1-\mathbf m\mathbf m^T$ it gives

```math
 (1+\eta^2)\mathbf m'=\mathbf m\times\mathbf H+
 \eta\Pi_m(\mathbf H+j\boldsymbol\ell)+\eta^2j\boldsymbol\ell\times\mathbf m.
```

This is the rotating-body Gilbert prescription of the source. The relative derivative $e$ matters here.

Twice the energy above equilibrium in units $\mu\beta$ is

```math
 E=|p|^2/U_0+v^2+Z^2-c|q|^2/U_0-2u\cdot N_Zq-2h(B+\Delta)
       +j|\boldsymbol\ell|^2+A|\mathbf m\times\mathbf n|^2.
```

It satisfies

```math
 E'=-2t(|p|^2/U_0+v^2)-2rj|\boldsymbol\ell|^2-2\eta|e|^2. \tag{2}
```

Indeed after the force terms cancel, the nondrag part of $E'/2$ is $-(\mathbf H+j\boldsymbol\ell)\cdot e$. Use $e=\mathbf m\times(\mathbf H+j\boldsymbol\ell)-\eta\mathbf m\times e$ to obtain (2).

## 2. Transverse spectrum and instability index

Let $J(x,y)=(-y,x)$. Linearizing (1) leaves an independent damped axial oscillator and $`\ell_z'=-r\ell_z`$. The transverse equations are

```math
 q'=p,\quad p'=U_0Nu+cq-tp,\quad w'=jJl,\quad
 (u+l)'=F-rl,\quad u'=F+AJ(u-w)+\eta J(u'-w'),\quad F=-J(Nq+Bu). \tag{3}
```

For exponent $s$ in scaled time, set

```math
 Q=s(s+t)-c,\quad T=s(s+r)/j,\quad D=A+\eta s,\quad Y_0=D+T.
```

Equation (3) gives $Qq=U_0Nu,\ Tw=D(u-w)$ and
$(B-sJ)u+Nq-Tw=0$. In the two circular components $`u_x\pm i u_y`$, the reduced matrix has diagonal and off-diagonal entries

```math
 F_\pm=B\mp is-DT/Y_0+U/Q,\qquad V/Q.
```

The characteristic polynomial up to a nonzero constant is

```math
 P(s)=P_+P_- - V^2 Y_0^2,\qquad
 P_\pm=[(B\mp is)Y_0-DT]Q+UY_0. \tag{4}
```

Eliminating $p,l$ uses only constant pivots. Eliminating $q,w$ contributes determinants $Q^2,Y_0^2$, proving the polynomial identity even at exceptional points. The degree is ten. As an independent check the verifier compares (4) with the direct determinant of (3) at eleven integer values of $s$, enough for a polynomial identity. It does this for the nominal particle at 250 µT with zero gas and again for unequal drag rates. At $g=0$ the two factors recover the conjugate quintics of the conservative source when $t=r=\eta=0$.

**Instability index.** Assume $`0<B<(U-V)/c,\ k<1,\ A,j>0`$ and $`\eta>0`$. The transverse quadratic part of $E$ has inertia $(8+,2-)$. Completing the $A|u-w|^2$ term leaves a block for each $`(q_i,u_i)`$ with determinant $`cB/U_0-(1\pm k)^2<0`$. The kinetic terms are positive.

There is no imaginary eigenvalue. On a periodic linear mode (2) forces $u'=w'$. For nonzero frequency $u=w$, whence $Tw=0$ and $w=0$, and the remaining equations force the zero vector. A zero eigenvector is ruled out directly by $`A>0`$ and the strict determinant inequalities. The stable space must have nonnegative quadratic energy, since energy decreases toward zero there. The unstable space has nonpositive energy by following it backward. Their dimensions therefore cannot exceed eight and two respectively, by projection onto the appropriate sign spaces. Together they fill ten dimensions, proving the count including multiplicities. This works even for $r=t=0$. The instability is oscillatory in the rate enclosures below.

There is also a nonlinear local consequence. In a sufficiently small fixed neighborhood, **every release with $`E<0`$ must eventually leave**. To see this, write $X_T=(q,p,u,l,w)$ and take any fixed positive time interval, say $[0,1]$. For (3) take the output consisting of $`\sqrt\eta(u'-w'),\sqrt{rj}\,l`$. Its integrated squared norm is positive definite in $X_T(0)$. Otherwise its nullspace consists of trajectories with identically zero output, by analyticity. This invariant space if nonzero has a complex eigenvector. At any $s\ne0$ zero output implies $u=w$ and $(s+r)l=0$. Either $`r>0`$ and the second output forces $l=0$, or $r=0$ and $sl=0$. Then $w=0$ and the other components vanish. The zero eigenvalue is already excluded.

The integrated squared norm of the corresponding nonlinear output $`(\sqrt\eta\,e,\sqrt{rj}\,l)`$ is thus at least a fixed positive constant times $|X_T(0)|^2$ locally. Indeed $X_T=0$ is invariant with zero output for arbitrary small axial variables. By smooth dependence in (1), the derivative of the output map in transverse initial data, with the output in $L^2[0,1]$, differs in operator norm from its value at the origin by less than half the linear lower bound on the output norm if the neighborhood is small enough. Integrating this difference along the transverse segment and using the triangle inequality gives the claim. If a trajectory stays in the neighborhood, (2) and a lower bound on $E$ force $X_T$ to tend to zero at integer times. The remaining energy is nonnegative, contradicting $`E\le E(0)<0`$. Nonspinning examples with $`E<0`$ are arbitrarily small common tilts $u=w\ne0$ at zero displacement and velocity. Leaving a local neighborhood need not imply loss from the apparatus.

## 3. Sharp conservative weak-field boundary

Set all damping to zero, keep gravity, and use the nominal material and field derivatives. Restrict to $`0<b`$ and $`B<A`$ (here $`A<(U-V)/c`$). At $s=-ix$, $`x>0`$, put

```math
 y=x^2+c,\quad p_j=j-x^2/A,\quad
 \psi_j(x)=\sqrt{x^2+V^2/y^2}+U/y-x^2/p_j .
```

The lower eigenvalue of the circular matrix is $B-\psi_j(x)$. The upper is
$B-U/y+x^2/p_j+\sqrt{x^2+V^2/y^2}$. The pole $x=\sqrt{Aj}$ is not a root by (4). The upper eigenvalue increases strictly on either side of the pole. The square-root derivative is bounded below by $-2Vx/y^2$ by differentiating the norm, and $`U>V`$. It starts negative at zero, goes to $+\infty$ below the pole, and goes from $-\infty$ to $+\infty$ above it. The lower eigenvalue stays negative above the pole because $`x^2/p_j<-A`$ there.

Consequently all five positive frequencies are simple precisely when **$B=\psi_j(x)$ has three distinct simple roots below the pole**. The lower branch starts with $`\psi_j(0)>B`$ and ends at $-\infty$. The following shape proof reduces the test to two stationary points.

Write $`v_j=\psi_j'`$. Then

```math
 v_j=(1-2V^2/y^3)(1+V^2/(x^2 y^2))^{-1/2}
       -2Ux/y^2-2xj/p_j^2.
```

Here $`c<10^{-6},\,1.7\,10^{-5}<V<1.8\,10^{-5},\,2.7<U<3`$. For $`0<x\le0.02`$ the first factor is negative, and for $0.02\le x\le1$ the term $2Ux/y^2$ exceeds one. For $x\ge1$ below the pole **$v_j$ is strictly concave**. In detail, both factors of the product are positive increasing concave functions there. For the first this follows by differentiation. For the second put $`w_*=V^2/(x^2 y^2)<1`$. The logarithm of $`w_*`$ is convex, so $`w_*''w_*\ge(w_*')^2`$, which gives concavity of $`(1+w_*)^{-1/2}`$. The two first derivatives are at most $12V^2/x^7$ and $3V^2/x^7$. Thus the product has second derivative at most $72V^4/x^{14}$. This is dominated by the negative contribution $-24Ux(x^2-c)/y^4$ from $-2Ux/y^2$. The remaining contribution is negative by differentiating $-2xj/p_j^2$.

If $v_j$ is positive anywhere below the pole, it has exactly two zeros $`x_1<x_2`$. There is bounded conservative linear motion precisely for

```math
 \psi_j(x_1)< B < \psi_j(x_2).
```

If the maximum of $v_j$ is nonpositive there is no open window. At a multiple intersection the nullity of the two-component matrix is one, so the repeated eigenvalue has a Jordan block and not all solutions stay bounded. Away from such boundaries a shortage of imaginary roots implies exponential growth by the even real polynomial (4).

Increasing $j$ expands the domain and increases $v_j$ pointwise since $j/p_j^2$ decreases. Thus the cutoff is global. With $R$ in nm the verifier substitutes $`j=5a\,10^{18}/(2\gamma W R^2)`$. At $R=5.46178338$, $`v_j(2.80806042)>0`$. At $R=5.46178339$ the maximum is negative. To bound it, $v_j'$ has opposite signs at $2.8080603$ and $2.8080605$ throughout this radius bracket, and the tangent at $2.80806042$ bounds $v_j$ from above there by concavity. The coalescence bias lies in $[119.67641,119.67644]$ µT, inside the weak-field range. Continuity gives admissible windows arbitrarily close to the cutoff from below. At each radius in the table, opposite signs of $v_j$ in two brackets of half-width $10^{-9}$ certify both turning points. Evaluating $\beta\psi_j-g^2/(2a^2 C)$ on those brackets gives outward enclosures.

| $R$ (nm) | Lower edge (µT) | Upper edge (µT) |
|---:|---:|---:|
| 2.5 | 145.6238–145.6239 | 507.9155–507.9156 |
| 3 | 143.2285–143.2286 | 353.4860–353.4861 |
| 4 | 136.6712–136.6713 | 201.5910–201.5911 |
| 5 | 126.7195–126.7196 | 135.4296–135.4297 |
| 5.45 | 119.9192–119.9193 | 119.9513–119.9514 |

For comparison, substituting $b_1=3(aG^2/(4\gamma^2))^{1/3}$ into $`R_c=\sqrt{5a/(8\gamma^2 b_1)}`$ from Rusconi et al. gives $4.58803$– $4.58804$ nm. The 19.04% difference quantifies the error of using the approximate intersection in this design. The exact zero-gravity polynomial already resolves deviations from the asymptotes.

## 4. Certified growth rates with damping

Use $s=z-ix$ with $`x>0`$. On the rectangles below $`Q,Y_0,F_-`$ are nonzero. Define

```math
 \xi=-V/(QF_-),\quad \mathcal G=F_+-(V/Q)^2/F_-,\quad
 m_1=1+|\xi|^2,\quad m_2=U m_1+2V\mathrm{Re}\xi .
```

Multiplying the circular matrix by $(1,\xi)^T$ gives $(\mathcal G,0)^T$. Taking the inner product with $(1,\xi)$ shows, **exactly**,

```math
\begin{aligned}
 C_r &= x m_1 |D|^2/(j|Y_0|^2),&
 C_t &= x m_2/|Q|^2,\\
 C_0 &= W x m_1\eta |T|^2/|Y_0|^2,&
 L_0 &= 1-|\xi|^2-2(C_r+C_t),\\
 W\mathrm{Im}\mathcal G &= -Wz L_0+C_0+C_r\Gamma_r+C_t\Gamma_t .
\end{aligned} \tag{5}
```

Indeed $`\mathrm{Im}(DT/Y_0)=(|D|^2\mathrm{Im}T+|T|^2\mathrm{Im}D)/|Y_0|^2`$. This directly separates finite-anisotropy dissipation from gas terms. The term $C_0$ vanishes in the infinite-anisotropy limit at fixed $s,j$.

Here are details of the existence and enclosure certificate. In the nominal rows $x$ ranges over the tabulated center $\pm10^{-7}$, $0\le z\le10^{-5}$, and $`0\le\Gamma_t,\Gamma_r\le10`$ s⁻¹ independently. The verifier's function **box** performs the following rational interval tests.

1. On each $x$ face compute $`F_R=\mathrm{Re} F_+=B-x-(|D|^2\mathrm{Re} T+|T|^2\mathrm{Re} D)/|Y_0|^2+U\mathrm{Re}Q/|Q|^2`$. Bound $|\mathcal G-F_+|$ by $V^2/(|Q|^2(F_R+2x))$. Even with this error the real part is positive on the low face and negative on the high face.
2. On the full box $`\mathrm{Re}(DT/Y_0)<0`$, $`\mathrm{Re}Q<0`$ and $`\mathrm{Re}F_-\ge B+x-U/(-\mathrm{Re}Q)>0`$. Use this last lower bound to bound $|\xi|$. Check $`L_0,C_0,C_r,C_t>0`$ and $`Wz_{\max}\inf L_0>\sup(C_0+10(C_r+C_t))`$. Hence the imaginary part points inward on the $z$ faces. For zero gas replace 10 by 0.
3. The signs imply a zero. For completeness, if the continuous vector $(\mathrm{Re}\mathcal G,\mathrm{Im}\mathcal G)$ never vanished in the $(x,z)$ rectangle, its boundary loop would contract through nonzero vectors by shrinking the rectangle to the center. Its winding number would be zero. But straight interpolation on the boundary to the inward vector from each point to the center avoids zero by the face signs, and that loop winds once. Winding is unchanged under these deformations since the total continuous change of angle divided by $2\pi$ is integer and locally constant (subdivide into arcs in open half-planes).
4. The zero and its conjugate exhaust the unstable dimension. At the zero the physical growth exponent is

```math
 \alpha=Wz=a_0+a_r\Gamma_r+a_t\Gamma_t,\qquad
 (a_0,a_r,a_t)=(C_0,C_r,C_t)/L_0 .
```

The **coefficients may depend on the rates**. The enclosures are uniform, with no first-order truncation. In the table $a_0$ is in s⁻¹.

One can also see the scaling analytically. At a simple conservative middle intersection $x_m$ below the pole, $`v_j(x_m)>0`$. The implicit function theorem continues the root for small $\eta$ with zero gas. At zero damping the circular matrix at $s=-ix$ is Hermitian. Differentiating $\mathcal G$ along $x$ at the zero gives $`-m_1 v_j(x_m)`$, since $(1,\xi)$ is then a null vector of squared norm $m_1$ and the lower eigenvalue is $B-\psi_j$. Terms differentiating the vector vanish, as can also be seen by differentiating its Rayleigh quotient. Analyticity in $s=z-ix$ gives $`\partial_x\mathrm{Re}\mathcal G=\partial_z\mathrm{Im}\mathcal G=-L_0`$ there. Thus (5) yields

```math
 \lim_{\eta\downarrow0}\frac{\alpha}{\eta}
 =\frac{W x_m^5}{(jA-x_m^2)^2 v_j(x_m)}.
```

This expression explains both strong suppression by anisotropy and sensitivity near an edge. It is a pointwise limit inside the window.

| $R$ (nm) | $b$ (µT) | $x$ center | $a_0$ enclosure | $a_r$ enclosure | $a_t$ enclosure |
|---:|---:|---:|---:|---:|---:|
|2.5|150|2.20945990|0.00008864–0.00008865|0.17024–0.17025|0.70704–0.70705|
|2.5|200|3.70109006|0.00062083–0.00062084|0.15142–0.15143|0.07987–0.07988|
|2.5|250|4.98317303|0.00277667–0.00277668|0.20608–0.20609|0.03307–0.03308|
|2.5|300|6.33294138|0.00998184–0.00998185|0.28400–0.28401|0.01747–0.01748|
|2.5|400|9.57468546|0.10747456–0.10747459|0.58525–0.58526|0.00688–0.00689|
|2.5|500|15.59905996|4.52746994–4.52747065|3.49946–3.49947|0.00584–0.00585|
|3|250|5.55188225|0.01285120–0.01285121|0.42989–0.42990|0.03109–0.03110|
|3.5|250|7.14657932|0.21805007–0.21805014|1.95185–1.95186|0.03776–0.03777|
|5|130|2.89899336|0.01616180–0.01616183|2.61806–2.61807|0.91705–0.91706|

For a **continuous window** take the full product of $R\in[2.25,2.75]$ nm, $b\in[200,300]$ µT, $`K\in[10^5,8\,10^5]`$ J/m³, $\eta\in[0.005,0.03]$ and the same two gas intervals. All other inputs stay fixed. Use $x\in[3.3,7.25]$, $z_{\max}=10^{-4}$. Reduce dependency overestimation with $`DT/Y_0=T-T^2/Y_0`$ on the real faces and $`D/Y_0=1-T/Y_0`$ in $C_r$. The checks give

```math
 0.00002969 < a_0 < 3.07624,\quad
 0.08929 < a_r < 0.69323,\quad
 0.00868 < a_t < 0.21734 .
```

In particular $`\alpha<12.19`$ s⁻¹. This controls one unstable exponential. A finite-time bound for arbitrary superpositions also needs control of the mode shapes, as in §5.

**Direct comparison with the source.** At the prolate example of Kustura et al., Fig. 3(a–c), take semiaxes 2 and 1 nm, $\rho=10^4$, $`M_s=2.2\,10^6`$, $K=10^5$, $b=0.5$ mT and $g=0$. Set gas to zero to isolate the Gilbert contribution. At rest the transverse inertia is $`M[(2\,{\rm nm})^2+(1\,{\rm nm})^2]/5`$. Variations of the inverse inertia tensor multiply the zero equilibrium angular momentum, so (3) holds with $j=125$. The other constants become $`A=1600,\ U=3.872,\ V=0,\ c=1.1\,10^{-6}`$. Applying (5) with $x\in[9.47547,9.47548]$ gives **$0.227767\le\alpha\le0.227770$ s⁻¹**. This slow local growth can coexist with very fast initial alignment. A measured or simulated time to reach five times an initial displacement is a different observable.

**Pressure scale.** If the two rates are equal in the nominal 250 µT case, comparison of the two contributions uses $`a_0/(a_r+a_t)\in[0.01161024,0.01161025]`$ s⁻¹. Below the lower limit the Gilbert term dominates, above the upper limit gas dominates within the rate box. For illustration only, the order-of-magnitude rate of Kustura et al. §II A with both semiaxes $R$ gives

```math
 \Gamma/P_{\rm Pa}=\frac{3}{2\pi\rho R}
 \sqrt{\frac{2\pi\mathcal M}{\mathcal R T_g}}.
```

With $\mathcal M=0.004$ kg/mol, $\mathcal R=8.314$ J/(mol K), $T_g=4$ K, this is about 590 s⁻¹/Pa. The crossover scale is then about $`2\,10^{-7}`$ mbar. Surface accommodation, gas composition and unequal drag can change it. The rate-based statements do not require this pressure conversion.

**Fast controls.** Expand (4) at each listed center $s_c$ as $`\sum d_n(s-s_c)^n`$. The verifier checks $`|d_1|10^{-4}>\sum_{n\ne1}|d_n|10^{-4n}`$ for the full gas intervals using interval polynomial multiplication. On the circle the linear term therefore determines the winding, ensuring a zero inside by the same nonvanishing argument.

| $R$ (nm) | $b$ (µT) | $s_c$ | Certified growth (s⁻¹) |
|---:|---:|---:|---:|
|2.5|120|$0.748789-1.599368i$|7,486,890–7,488,890|
|2.5|550|$5.140514-17.834766i$|51,404,140–51,406,140|
|4|250|$3.508538-6.905301i$|35,084,380–35,086,380|

A further mathematical control deletes spin angular momentum. In (3) remove $u'$ from the total-angular-momentum left side and from the left side of the moment equation, keeping the relative Gilbert term on the right, the magnetic energy and mechanical inertia fixed. This formal zero-spin torque balance deletes $\mp is$ in $F_\pm$. For each transverse axis one must now solve $`B-DT/Y_0+U_0(1\pm k)^2/Q=0`$. At real $s=12$ the left side is positive for the nominal 250 µT case since $`T<B`$, $`Q>0`$ and $`0<DT/Y_0<T`$. At infinity it is negative, also for $\eta=0$ since $`A>B`$. Hence a real growth rate exceeds $`1.2\,10^8`$ s⁻¹ without gyroscopic spin. This is a mechanism check in the equations. It does not describe an independently tunable material parameter.

### How much mechanical rotation could mimic the effect?

For a distinct classical control take a perfectly rigid dipole, no internal spin, no drag and the same mass, inertia, magnetic moment and trap. Write $\chi S$ for its mechanical angular momentum projected onto the dipole axis. Here $S=\mu/\gamma$ serves only as a comparison unit. This projection is conserved since the torque is perpendicular to the axis. Linearization about axial rotation gives $l=-Jw'/j+\chi w$ by rigid kinematics and $l'=-J(Nq+Bw)$ by torque balance. Eliminating translation for $s=-ix$ as above gives two eigenvalues

```math
 B+x^2/j-U/y \ \pm\sqrt{\chi^2x^2+V^2/y^2},\qquad y=x^2+c .
```

Completing the determinant with the factor $y^2$ gives an even polynomial of degree eight. For bounded transverse motion four positive frequencies counting multiplicities would be necessary, since zero is excluded.

For the nominal sphere and 250 µT, suppose $|\chi|\le0.69$. The upper eigenvalue increases strictly by the same norm derivative bound as in §3. The lower is negative through $x=1/2$ since $`B+1/(4j)-U/(1/4+c)<0`$. On $[1/2,2]$ its derivative is bounded below by

```math
 1/j + 4(U-V)/(4+c)^2-0.69>0.
```

Indeed the norm derivative is at most $|\chi|+2Vx/y^2$, and $x/y^2$ decreases there. On $[2,5]$ the lower eigenvalue is at least $`B-(U+V)/4-5(0.69)>0`$. For $x\ge5$ it is at least $`B-(U+V)/25-j(0.69)^2/4>0`$ by completing the square. Hence each eigenvalue has only one simple positive zero. This rules out classical stabilization throughout that range. A hovering classical top of this kind would need **more than $0.69S$** in axial rotation, or over 39 MHz in cycles per second. This is a necessary condition in the rigid conservative control, with no claim that larger rotations suffice. It supplies a scale against which a mechanical rotation measurement can be compared.

## 5. Full nonlinear finite-time confinement

Use $R=2.5$ nm, $b=250$ µT, nominal inputs, $`0\le\Gamma_r,\Gamma_t\le0.1`$ s⁻¹ independently and no noise. The proof uses energy to control all but the two negative directions, then follows a selected pair of linear observables whose rotation almost cancels. No integration of the stiff trajectory is needed.

### Initial set and guarantees

Order the ten transverse coordinates as $(q,p,u,l,w)$, two components each. Define $L$ by the following integer rows multiplied by $10^{-18}$.

~~~text
 200663665355869056  54258889  10888491 -40267994837692560  999938539981666688 -613632130130 999999930235616128 1 -139386478261423136 613902512456
 -54259236 200662385951311040 40268251582651984 10888422 613632215827 999938679501868800 1 1000000069764383872 -613902598112 -139386458813000928
~~~

Put $`a_L=LX_T`$, $\kappa=20$, and let

```math
 \mathcal P=|p|^2/U_0+v^2+Z^2-c|q|^2/U_0-2u\cdot Nq-B|u|^2
        +j|\boldsymbol\ell|^2+A|u-w|^2+\kappa|a_L|^2 .
```

Start on the negative chart with **$\boldsymbol\ell(0)=0,\ \mathcal P(0)\le H^2/4$**, with an extra axial condition only in the last row. Then $`\mathcal P<H^2`$ up to and including the indicated time.

| $H$ | Scaled duration $\mathcal T$ | Physical duration | Extra bound on $\sqrt{Z(0)^2+v(0)^2}$ | Upper certificate | Lower certificate |
|---:|---:|---:|---:|---:|---:|
|0.002|3200|0.32 ms|none|0.964144|0.999988|
|0.001|8000|0.8 ms|none|0.998822|0.999994|
|0.000005|1600000|160 ms|none|0.888534|0.999999|
|0.000075|1600000|160 ms|0.000001|0.936406|0.999999|

For example, a common initial transverse tilt $u=w=(H/10,0)$ with all other coordinates zero meets the hypothesis by substitution. The bound throughout the interval implies

```math
 |q|\le2.10H,\quad |Z|\le H,\quad |u|,|w|\le0.686H,\quad
 |u-w|\le0.00941H,\quad |l|\le0.193H .
```

At $H=0.002$ this gives radial displacement below 24 pm, axial displacement from the sagged point below 15.1 nm, and each tilt below 1.38 mrad. The axial component $|\ell_z|$ is below $`7.34\,10^{-7}`$ in that row. Thus the mechanical angular momentum stays small compared with $S$. These are small classical release sets. Preparing them in the presence of thermal and quantum fluctuations is an open issue.

Period counts here use the same reference angular frequencies as the conservative source, $`\omega_T=W\sqrt{U_0\beta/b-c}`$ and $\omega_Z=W\sqrt{2c}$. The 0.32 ms interval spans about 404 transverse periods but less than one axial period. The 160 ms interval spans more than 201,993 transverse and 319 axial periods. The transverse normal modes of (3) need not have frequency $\omega_T$.

### Proof of the certificate

Let $\mathcal P_T$ be the transverse matrix of $\mathcal P$, and $M_0$ the real linear operator (3) with both gas rates zero and $\eta=0.01$. The verifier forms $M_0$ by using $(1-\eta J)^{-1}=(1+\eta J)/(1+\eta^2)$. It checks positive definiteness of $\mathcal P_T$ and of $`b_i^2\mathcal P_T-O_i^T O_i`$ for these operators and constants.

| $`O_i X_T`$ | $q$ | $p$ | $u$ | $l$ | $w$ | $u-w$ | $a_L$ | $`(LM_0+x_0 JL)X_T`$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $b_i$ |2.10|1.71|0.686|0.193|0.686|0.00941|0.282|$`1.4\,10^{-10}`$|

Here $x_0=4.983173032581261$. The two-by-two column blocks $`L_p,L_l,L_w,L_u-L_l`$ have Euclidean operator norms bounded by $0.0403,1.0001,0.1394,0.0000615$, respectively. For every check, eliminating a positive first pivot replaces the lower block $C_1$ by $`C_1-b_1 b_1^T/a_1`$ where $a_1$ is the pivot and $b_1$ the rest of its column. Completing the square proves this exact rational test. Only the checks matter for validity of the chosen $L$.

Suppose a first exit at $\mathcal P=H^2$ occurs by $\mathcal T$. Up to that time use the bounds

```math
 (Q_*,P_*,M_*,E_*,N_*,\delta_*,a_*)=
 H(2.10,1.71,0.686,0.193,0.686,0.00941,0.282)
```

on $|q|,|p|,|u|,|l|,|w|,|u-w|,|a_L|$. In the remainder of this section all starred quantities are scalar upper bounds. Both tilts stay in the chart by continuity. Put

```math
 h_*=0.501 M_*^2,\quad n_*=0.501 N_*^2,\quad
 d_h=(M_*+N_*)\delta_* /(2-h_*-n_*),\quad
 D_*=\sqrt{\delta_*^2+d_h^2},\quad m_*=D_*^2/2.
```

Since $`M_*,N_*<0.01`$, these bound $`h,n_0,|h-n_0|,|\mathbf m-\mathbf n|,1-\mathbf m\cdot\mathbf n`$ in order, by rationalizing square roots. Use $`Z_*=H`$ except that an initial axial bound $Z_i$ allows

```math
 Z_*=\min\{H,Z_i+\mathcal T\sqrt{2c}[h_*(H+d)+fM_*Q_*/2]\}.
```

This follows by differentiating the norm of $(Z,v)$ in (1), dropping dissipative work and integrating the forcing bound. Set

```math
 B_* = Z_*^2/2+dZ_*+cQ_*^2/(2U_0),\qquad
 g_*=fZ_*/2,\qquad N_b=1+k+g_* .
```

They bound $`|\Delta|,\|N_Z-N\|,\|N_Z\|`$.

For the corrected nonlinear energy $\mathcal S=E+\kappa|a_L|^2$, define

```math
 \epsilon=B h_*^2+2h_*B_*+2g_* Q_* M_*,\quad
 S_-=H^2-\epsilon-A\delta_*^2 D_*^2/4,\quad
 S_i=H^2/4+\epsilon+A d_h^2 .
```

Then $\mathcal S\ge S_-$ at exit and $\mathcal S(0)\le S_i$. Indeed $2h=|u|^2+h^2$ and $|\mathbf m\times\mathbf n|^2=|\mathbf m-\mathbf n|^2(1-|\mathbf m-\mathbf n|^2/4)$. The latter is at least $`|u-w|^2(1-D_*^2/4)`$ and at most $|u-w|^2+d_h^2$.

A direct bound on $\ell_z$ from $\mathcal P$ loses an important power of the tilt. Instead, (2) gives $`\int\eta |e|^2\,d\tau\le (S_i+\kappa a_*^2)/2=:D_E`$. The axial projection in the body obeys

```math
 (\boldsymbol\ell\cdot\mathbf n)'=-r\boldsymbol\ell\cdot\mathbf n+
                   \eta(\mathbf m\times e)\cdot\mathbf n,
```

since the anisotropy torque has zero projection. Starting at zero, integration with the decaying factor and Cauchy–Schwarz yield

```math
 |\ell_z|\le L_z=(E_*N_*+D_*\sqrt{\eta\mathcal T D_E})/(1-n_*).
```

For clarity, the remaining inequalities used by the verifier are given explicitly. Put $\lambda=0.1/W$. Bound the departures of $p'$, of the transverse external torque, and of $w'$ from their zero-gas linear expressions by

```math
\begin{aligned}
 R_p&=U_0g_*M_*+c h_*Q_*+\lambda P_*,\\
 R_F&=(h_*N_b+g_*)Q_*+B_*M_*,\\
 R_w&=j(n_*E_*+L_z N_*).
\end{aligned}
```

These follow from (1) using the transverse torques $`-J[(1-h)N_Zq+(B+\Delta)u]`$ and $`jJ[(1-n_0)l+\ell_z w]`$. For the explicit moment equation use

```math
\begin{aligned}
 R_A&=A(m_*\delta_*+n_*\delta_*+d_h N_*),\\
 R_G&=g_*Q_*+A m_*N_*\\
 &\quad+[M_*N_b Q_*+h_*(B+B_*)+B_*+2A m_*+j(M_*E_*+L_z)]M_*,\\
 R_u&=(R_F+R_A+\eta R_G+\eta^2 j(h_*E_*+L_zM_*))/(1+\eta^2).
\end{aligned}
```

Indeed $`(\mathbf m\times\mathbf n)_\perp=J[(1-n_0)(u-w)+(h-n_0)w]`$. This gives $R_A$ after multiplication by $A\mathbf m\cdot\mathbf n$. For $R_G$ expand $`(\Pi_m(\mathbf H+j\boldsymbol\ell))_\perp=\mathbf H_\perp+jl-u[\mathbf m\cdot(\mathbf H+j\boldsymbol\ell)]`$ and subtract $Nq+Bu-A(u-w)+jl$. The term $`2A m_*`$ bounds $A|1-(\mathbf m\cdot\mathbf n)^2|$. Thus $R_u$ bounds the full departure of $u'$.

The departure in $l'$ contains the negative of that in $u'$. It follows that $`|a_L'+x_0 Ja_L|\le R_L`$ with

```math
 R_L=1.4\,10^{-10}H+0.0403 R_p+1.0001(R_F+\lambda E_*)
         +0.1394R_w+0.0000615R_u .
```

By (2) and $`a_L\cdot Ja_L=0`$, $`\mathcal S\le S_i+2\kappa a_*\mathcal T R_L`$. The table bounds this last expression from above and $S_-$ from below, **both divided by $H^2$**. Each strict gap contradicts first exit. Smoothness and boundedness inside the chart give continuation through the stated time.

## 6. Continuous-time gas-noise bound for the linear model

This section changes the model to (3) with its linear axial equations and additive Gaussian gas noise. Retain deterministic Gilbert damping. Omit magnetic noise, nonlinearities, loading errors beyond the initial set and technical noise. Assume independent Brownian increments per unit $\tau$ with covariance rates

```math
 2\theta t U_0\,1_2\ \text{in }p,\qquad
 2\theta t\ \text{in }v,\qquad
 2\theta r\,1_3/j\ \text{in }\boldsymbol\ell,\qquad
 \theta=k_{\rm B}T_g/(\mu\beta)\le10.61 .
```

This is the classical gas fluctuation-dissipation model for the selected isotropic drags. At 4 K the nominal particle meets the bound using $`k_{\rm B}=1.380649\,10^{-23}`$ J/K. A diffusion approximation at very low collision rates would need separate validation.

For $\boldsymbol\ell(0)=0$ and $\mathcal P(0)\le0.03^2$, the probability of **ever** reaching $\mathcal P=H^2$ by $\mathcal T$ is less than $\exp(-10)$ in each row.

| Both gas rates at most (s⁻¹) | $\mathcal T$ | $H$ | Auxiliary $b_0$ | Upper bound on log failure probability |
|---:|---:|---:|---:|---:|
|0.06|2500|0.15|2700|−10.31208|
|0.00006|1600000|0.125|3600|−10.07110|

For the first row this gives radial excursions below 1.80 nm, axial excursions below 1.14 µm and transverse tilt coordinates below 0.103 until 0.25 ms except on the stated event. This larger-amplitude claim applies only to the stipulated linear stochastic equations.

Here is a proof. Write $\lambda$ for the rate cap divided by $W$, and use $`\theta_*=10.61`$. By the linear version of (2) and the matrix checks in §5, the deterministic derivative of $\mathcal P$ is bounded by $`G_*\mathcal P`$, where

```math
 G_*=2\kappa(0.282)[1.4\,10^{-10}+
             \lambda(0.0403\cdot1.71+1.0001\cdot0.193)].
```

If $\Sigma$ is the noise matrix, and $`P_*`$ here denotes the matrix of $\mathcal P$, set

```math
 F_*=\kappa(U_0\,0.0403^2+1.0001^2/j),\qquad
 d_*=2\theta_*\lambda(6+2F_*),\quad
 n_*=2\theta_*\lambda(1+F_*).
```

These bound the trace and largest eigenvalue of $`\Sigma^T P_*\Sigma`$. Indeed the kinetic part gives six diagonal entries each at most $`2\theta_*\lambda`$, and the remaining correction has rank at most two and norm at most $`2\theta_*\lambda F_*`$ by the block bounds. Thus for $`Y=e^{-G_*\tau}\mathcal P`$, the drift is at most $`d_*`$ and the martingale quadratic variation rate is at most $`4n_*Y`$. These follow by the quadratic Itô rule, with martingale coefficient $`2e^{-G_*\tau}X^TP_*\Sigma`$ for the full state $X$.

Choose $`b(\tau)=b_0/(1+2n_* b_0\tau)`$. Up to first exit or the time cap the process

```math
 \exp\left(b(\tau)Y-d_*\int_0^\tau b(s)\,ds\right)
```

has nonpositive drift because $`b'=-2n_*b^2`$. The stopped stochastic integral has mean zero since its integrand is bounded. Comparing expected values and keeping the contribution of exits bounds log failure probability above by

```math
 b_0(0.03)^2+\frac{d_*}{2n_*}\log(1+2n_*b_0\mathcal T)
 -\frac{b_0(1-G_*\mathcal T)H^2}{1+2n_*b_0\mathcal T}.
```

In both rows $`1+2n_* b_0\mathcal T<4`$ and $`\log 4<1.4`$ (already the exponential series through degree five at 1.4 exceeds four). This gives the rational tests used in the table.

## 7. Experimental interpretation and reproducibility

A discriminating test would characterize the magnetic core, anisotropy and inertia, bound pre-existing axial mechanical angular momentum relative to $\mu/\gamma$, and measure all three center coordinates and both easy-axis tilts after removal of loading forces. Compare matched releases at 250 µT with the low- and high-bias controls of §4 and repeat at different core sizes. The very fast predicted modes outside the window may show up as failure to capture. A pressure series could test for a residual small-amplitude growth rate with independent estimates of translation and rotation drag. A frequency or tilt measurement alone cannot establish field-only support.

The deterministic estimates do not show that the small initial sets can be populated. The gas-noise calculation does not control nonlinear stochastic trajectories. The dipole and macrospin assumptions, vacuum gas model and any perturbations from readout or stray fields require experimental checks. No inference about preparation probability, a measured lifetime, or an experimental solution follows from these bounds.

Run `python3 verify_all.py` in the deliverable directory with Python 3.9 or newer. It requires only the standard library, uses one thread, rejects optimized mode and reads no input files. All numerical inequalities use rational arithmetic. Square roots use integer square roots scaled by $10^{30}$ with the upper endpoint increased by one unit. Decimal intervals are printed outward. The simple bounds $`3.14159<\pi<3.14160`$ suffice, for instance by the alternating arctangent series and $\pi/4=4\arctan(1/5)-\arctan(1/239)$. The two negative controls require failure of the energy-only positivity test and failure of the nominal slow-root bracket after changing the bias to 550 µT. The accompanying output is the program's stdout.
