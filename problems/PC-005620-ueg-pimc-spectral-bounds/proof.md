# PC-5620 | What the imaginary-time data determine about the dynamic local field correction

## Result and scope

For the unpolarized three-dimensional uniform electron gas, I obtain a causal, evaluable family of real-frequency reconstructions on two intersecting PIMC scans. I also obtain a sharp conditional uncertainty result for the **inverse response**, hence for the local field correction $G$ itself.

* At $`r_s=20,\ \Theta=1,\ q/k_F=1.8807647827\ldots`$, take all 201 recorded imaginary-time values with their tabulated pointwise error widths, impose detailed balance, spectral positivity, the exact $f$-sum and the third moment specified below. Write $g(\zeta)=G(q,\zeta/\beta)$ and $J=\mathrm{Im}g(4+2i)$. Over the resulting class,

```math
  \boxed{-0.35076<\inf J<-0.35058,\qquad
          1.17532<\sup J<1.17549.}
```

  The verification uses rational inequalities on the **whole** frequency half-line, and explicit spectra near both endpoints. It does not assume a grid, a line shape or a prior for the outer bounds. The broadening $2/\beta$ is substantial, yet the sign is undetermined.
* At any **real** positive frequency the closure of the feasible finite $G$ values in the smooth class described in §4 is a half-plane. This already holds while preserving one feasible vector of all 201 predictions **exactly**, including its static structure factor, and preserving the inverse, first and third moments. Narrow features cannot be ruled out by those constraints.
* A regularized choice gives $g(4)\simeq1.420322-0.158772i$ and $g(4+2i)\simeq1.135803+0.206390i$ at that point. The model values are examples of choices inside an underdetermined problem. Across 176 nodes the largest numerical discrepancy including a Fourier tail bound is 0.793 tabulated error widths. Two alternative moment prescriptions also pass the data check.

The bounds are conditional on the observations, the indicated moment information and the response class. The witnesses establish a limitation of those inputs. There is no assertion that every feasible spectrum is realized by a microscopic Coulomb Hamiltonian. The scans sample eight states. Interpolation tests fail at the accuracy of the PIMC measurements. A validated parametrization throughout a two-dimensional thermodynamic region remains open.

## 1. Data and conventions

I use Hartree atomic units, $n=3/(4\pi r_s^3)$, $`k_F=(9\pi/4)^{1/3}/r_s`$, $`E_F=k_F^2/2`$, $\beta=1/(\Theta E_F)$, and $v(q)=4\pi/q^2$. The retarded functions are analytic above the real axis. The normalization follows [Dornheim et al., Eqs. 1–11 and Fig. 9](https://arxiv.org/html/2405.08480v1) and [Chuna et al., Eqs. 1 and 8–16](https://arxiv.org/html/2503.20433v1). The motivating distinction between imaginary-axis data and an accurate dynamic kernel is discussed in [the WDM Roadmap, §§4 and 15](https://arxiv.org/html/2505.02494v2).

The following data excerpts and transformations are embedded in the checker.

| Source | Use |
|---|---|
| T. M. Chuna, N. Barnfield, J. Vorberger, M. P. Friedlander, T. Hoheisel and T. Dornheim, [RODARE 3923](https://doi.org/10.14278/rodare.3923) | $N=34,\ \Theta=1,\ r_s=2,5,10,20$. The keys are a2, a5, a10, a20. These are the density scan and the source for the bounds. |
| T. Chuna, M. Boehme and T. Dornheim, [RODARE 4580](https://doi.org/10.14278/rodare.4580) | $N=34,\ r_s=20,\ \Theta=0.75,1,2,4,8$. The keys are t0.75, t1, t2, t4, t8. The 280-seed t1 series is held out throughout. The joint node uses the 1000-seed a20 series. |
| T. Dornheim, [RODARE 1698](https://doi.org/10.14278/rodare.1698) | First 22 rows of PIMC_Chi_tot_N34_rs2_theta1.result, for the static comparison only. |
| T. Dornheim, P. Tolias, F. Kalkavouras, Z. A. Moldabekov and J. Vorberger, [Phys. Rev. B 110, 075137](https://doi.org/10.1103/PhysRevB.110.075137), Fig. 9 | Supplied Fig9.txt, curves 0–3 for comparison and 16, labelled GDSMFB, for the high-frequency limit. I identify this file by its caption, axes, labels and numerical consistency. I lack a separate repository manifest for this file. Its local MD5 is e1ce23cf1c77969a39ca05641cbee4c9. |

The three RODARE records specify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The script selects columns and shells, folds exact time reflections and stores the decimal correlations and widths as integers in units of $10^{-9}$. Its optional audit checks the nine archive MD5s from the repository metadata before parsing, as well as the static file and the supplied figure table. It checks the raw second columns of JKFData and JKdFData separately. **JKdFData gives the errors.** The other columns are leave-one-out estimates. The $S$ comparisons use the positive-frequency grid and second column of the static-prior output files for index 07 only.

The first 22 indices, 00–21, use $k=q/k_F=(8\pi/102)^{1/3}\sqrt m$ with

```math
 m=1,2,3,4,5,6,8,9,10,11,12,13,14,16,17,18,19,20,21,22,24,25 .
```

This follows from the reciprocal lattice of the $N=34$ cubic box. The range is about $0.627$ to $`3.135\,k_F`$. The audit checks the momentum column against that mapping to relative tolerance $10^{-5}$. Higher indices in the density series include repeats in the momentum listing. I do not extend the mapping to them. I use $t=\tau/\beta=j/200$ for $j=0,\ldots,200$. The archived time grids are uniform within $10^{-9}$ in atomic units and their endpoints differ from the nominal $\beta$ by less than $2\times10^{-7}$ relatively. The bounds refer to the nominal dimensionless experiment.

Let $`y_j,\sigma_j`$ be these reported central values and error widths. My deterministic constraint is $`|F_j-y_j|\le \sigma_j`$ at **every** time, or equivalently all 101 nonredundant times. The times are correlated. This box carries no joint confidence level. Finite volume, finite time slicing, thermometer uncertainty and systematic errors in a supplied high-frequency limit are outside the box. The reference response below uses a thermodynamic-limit ideal gas at the same $n,T$, so the derived $G$ is an effective inversion of finite-size interacting data.

## 2. From a positive measure to a causal correction

Use $x=\beta\omega$, $\zeta=\beta z$, $a=\beta q^2/2=k^2/\Theta$, and $`D=\beta^2\omega_p^2=3\beta^2/r_s^3`$. Let $s(dx)$ be the positive-frequency part of $S(q,\omega)d\omega$ expressed in $x$. Give the reflected part weight $e^{-x}s(dx)$. Define

```math
 dP(x)=x(1-e^{-x})s(dx)/a,\qquad
 f_j(x)=a\,\frac{e^{-jx/200}+e^{-(1-j/200)x}}{x(1-e^{-x})}.
```

The first moment is $q^2/2$ precisely when $P$ is a probability. Take $P$ on $`x>0`$ with finite inverse second and second moments. Initially exclude a zero-frequency elastic line. Then

```math
 F_j=\int f_j\,dP,\quad
 H(\zeta)=\int\frac{dP(x)}{\zeta^2-x^2},\quad
 \chi(q,z)=2an\beta H(\zeta),\quad
 g(\zeta)=1+\frac{1/H(\zeta)-1/H_0(\zeta)}{D}. \tag{1}
```

Indeed the fluctuation-dissipation relation gives the odd response density $n(1-e^{-\beta\omega})S(q,\omega)$ in the Cauchy transform with denominator $z-\omega$. Pairing signs gives (1). Here $H_0$ has the same normalization. The coefficient $D$ follows from $2an\beta v(q)=D$.

For $`\zeta=u+iv,\ v>0,\ u\ne0`$, $\mathrm{Im}H=-2uv\int|\zeta^2-x^2|^{-2}dP$ is strictly signed. For $u=0$, $`H<0`$. The ideal gas obeys the same argument, since its positive-frequency spectral density is nonnegative and nonzero. Both are zero-free in the open upper half-plane. Thus the inversions preserve analyticity and the reality symmetry $g(-\bar\zeta)=\overline{g(\zeta)}$. The sign constraint on dissipation is on $-\mathrm{Im}\chi$ at positive real frequency. It need not hold for $G$.

With $`M_p=\int_{\mathbb R}\omega^p S(q,\omega)d\omega`$ and paired signs for $p=-1$,

```math
 M_0=F(0),\quad M_{-1}=a\beta E_P[x^{-2}]=-\chi(q,0)/(2n)
      =\tfrac12\int_0^\beta F(\tau)d\tau,\quad
 M_1=a/\beta,\quad M_3=aU/\beta^3,\qquad U=E_P[x^2].
```

In particular $\partial_\tau F(0^+)=-q^2/2$. At large imaginary frequency $H=\zeta^{-2}+U\zeta^{-4}+o(|\zeta|^{-4})$ by dominated convergence. Equal first moments cancel the growing inverse terms. Therefore

```math
 g_\infty=1+(U_0-U)/D,\qquad U_0=a^2+4aK,\quad K=\beta T_0, \tag{2}
```

where $T_0$ is the mean ideal kinetic energy per particle. For the smooth rational models below the real-axis high-frequency limit agrees and the usual subtracted dispersion relation for $g-g_\infty$ follows by contour integration. No continuation of $G$ as a positive spectral measure is assumed.

For completeness, set $b=\beta\mu_0$ by $`3\Theta^{3/2}\int_0^\infty u^2/(1+e^{u^2-b})\,du=1`$. Replacing $u^2$ in the numerator by $u^4$ gives $K$. Integrating the Fermi occupation over transverse momenta gives the normalized longitudinal density

```math
 h_F(u)=\tfrac34\Theta^{3/2}\log(1+e^{b-u^2}),\qquad
 H_0(\zeta)=\int_{\mathbb R}\frac{h_F(u)\,du}{(\zeta-2\sqrt a\,u)^2-a^2}.
```

This is the free recoil response with the two denominators for energy transfers $`2\sqrt a\,u\pm a`$ subtracted and divided by $2a$. Expansion gives (2) since $E[u^2]=K/3$. For a real argument $w$ the Cauchy integral of $h_F$ with denominator $w-u+i0$ equals
$`\int_0^\infty[h_F(w-l)-h_F(w+l)]dl/l-i\pi h_F(w)`$.
The evaluator uses this formula, including the removable limit at zero separation, so it evaluates the real boundary directly.

## 3. A nearly sharp finite-resolution interval

Use a20, index 07, $m=9$. Condition on $g_\infty=0.255796$ from the supplied Fig. 9 GDSMFB curve. This is an estimate based on equilibrium input, not an exact independent measurement. In the following theorem the decimal specifies the moment constraint. In fact the outer inequalities only need $U\le49.686$. The two examples work for **every** $49.6858534\le U\le49.6858535$, which includes the value obtained from (2). No prior on the frequency support enters this calculation.

### 3.1 Reducing the inverse to linear tests

At $\zeta=4+2i$, put $16H=X-iY$. These are expectations of

```math
 R(x)=\frac{16(12-x^2)}{(12-x^2)^2+256},\qquad
 T(x)=\frac{256}{(12-x^2)^2+256}.
```

Then $`0<Y\le1`$, and with $V=Y/(X^2+Y^2)$,

```math
 J=\frac{16V-\mathrm{Im}(1/H_0)}{D},\qquad
 \frac1V=\max_{p\in\mathbb R} L_p,\qquad L_p=2pX+(1-p^2)Y .
```

Indeed $1/V-L_p=Y(p-X/Y)^2$. The certificates have the following common form for real constants $c,s,A,\gamma,\lambda_j$ with $\gamma\le0$.

```math
 cR(x)+sT(x)\ \ge\
 A+\gamma(x^2-49.686)+
 \sum_j\lambda_j[f_j(x)-y_j+\mathrm{sign}(\lambda_j)\sigma_j]
 \quad (x>0). \tag{3}
```

Integration gives $cX+sY\ge A$ because every signed error term contributes nonnegatively. All certificates also have $\sum\lambda_j\le0$. Thus the outer tests survive an extra nonnegative constant contribution to $F$ from an elastic line, if it is accounted for separately from (1).

The complete decimal certificates are in the checker's embedded record named cert. They can be printed with the command below.

    python3 -B -c "import verify_all as v; print(v.db()['cert'])"

Each entry gives $A,\gamma$ and the nonzero $(j,\lambda_j)$. I found candidate coefficients by linear programming on trial supports, adding violated time constraints and refining support points. Only (3) and the witnesses enter the proof. In particular the optimizer need not establish convergence.

* Rows X, -X and Y give $-0.366\le X\le0.035$, $Y\ge0.305$.
* Row upper takes $(c,s)=(-0.44,0.9516)$, so $1/V\ge L_{-0.22}\ge0.33945$. This uses only $j=0,24,71$, with respective multipliers $-1.256397816826,\ 4.837780562526,\ -3.854391412783$, and $\gamma=-0.00000112991$.
* Each integer row $k$ uses $p=k/1000$ and $(c,s)=(-2p,p^2-1)$. Thus $`L_p\le-A_k`$. If $|X/Y-p|\le\sqrt{0.7947+A_k}$, then $1/V\le0.7947$. The 12 such intervals cover the rectangle's entire slope range $[-0.366/0.305,0.035/0.305]$ even after rounding their radii down to multiples of $10^{-6}$. The checker verifies this by integer square roots and interval merging.

Consequently $10000/7947\le V\le20000/6789$. This use of supporting lines avoids independently bounding numerator and denominator of $1/H$, which would lose the correlation between $X$ and $Y$.

### 3.2 Verifying (3) without a grid assumption

The following details specify the proof implemented by eneg, positive, exponential_check and dualcheck. All numbers in these routines are rationals or integers. Use $`a_-=3.5372761677488,\ a_+=3.5372761677489`$. Replace $a\lambda_j$ by $`w_j=a_+\lambda_j`$ for positive multipliers and $`a_-\lambda_j`$ otherwise. This increases the right side. Group its constant as $`B=A-49.686\gamma-\sum_j\lambda_j(y_j-\mathrm{sign}(\lambda_j)\sigma_j)`$. Write $Q=(12-x^2)^2+256$.

After multiplying the difference of the two sides by $`x(1-e^{-x})Q>0`$, it suffices to prove

```math
 x(1-e^{-x})[16c(12-x^2)+256s-(B+\gamma x^2)Q]
 -Q\sum_j w_j(e^{-jx/200}+e^{-(200-j)x/200})\ge0 .
```

This is a sum of degree at most seven polynomials times $e^{-rx/200}$, for integer $0\le r\le200$. On each unit cell $x=k+t,\ 0\le t\le1$, translate the polynomials exactly. Bound $e^{-rk/200}$ in units of $10^{-40}$ by reducing the exponent magnitude to at most one by halving, using alternating Taylor partial sums of degrees 47 and 46, then squaring with outward rounding. Multiply each translated monomial by the degree-24 expansion of $e^{-rt/200}$, using the adverse endpoint for the sign of each coefficient and rounding down. Subtract a uniform remainder of at most $1/25!$ times the sum of the absolute translated coefficients times the upper prefactor for each rate. All original polynomial coefficients become integers after multiplication by $10^{40}$, checked explicitly.

For the resulting lower polynomial on $[0,1]$, the constant plus all negative nonconstant coefficients is a lower bound. If necessary, bisect and apply the same test to the two affinely transformed polynomials with positive common denominators cleared. All tests succeed in 1,641 leaves. For $x\ge E$, with $E=256$ for row upper and 64 otherwise, the checker verifies

```math
 B+\gamma E^2+\frac{2\sum_{w_j>0}w_j e^{-jE/200}}{E(1-e^{-E})}
 \le -\frac{16(|c|+|s|)}{E^2-12}.
```

The left bounds the right side of (3) above and the right bounds the left side below, using $j\le100$. This completes the continuous inequality.

### 3.3 Matching examples

These are atoms of $P$, so they automatically fix the first moment. In each list leave the last two weights free.

| End | Locations $x$ in order | Fixed weights in order |
|---|---|---|
| Low $J$ | $0.00001,\ 4.62140625,\ 11.6878125,\ 4.621171875,\ 11.688046875$ | $4.033300552702959\times10^{-12},\ 0.16090366473240286,\ 0.04972433610206566$ |
| High $J$ | $2.182838851002858,\ 7.9958404183694665,\ 138$ | $0.31827305320040666$ |

If the last locations are $u,v$, let $`M=1-\sum_{\rm fixed}p_i`$. Use $`p_v=(U-\sum_{\rm fixed}p_ix_i^2-Mu^2)/(v^2-u^2)`$, $`p_u=M-p_v`$. Positivity, all the box tests, $X$ and $Y$ are affine in $U$ for fixed $a$, so the endpoints suffice. The checker encloses exponentials as in §3.2 and uses the whole interval for $a$. The maximum discrepancies in units of $\sigma_j$ are below 0.999902 for both examples. In particular the feasibility is strict. The coordinate rectangles give

```math
 V_{\rm low}<1.258518,\qquad V_{\rm high}>2.945770 .
```

The small frequency in one example and large frequency in the other are intentional. A cutoff or a smoothness prior can eliminate admissible spectra. Convex mixtures preserve every constraint and $J$ is continuous along this path, so all intervening values occur. These examples can also be approximated by strictly positive smooth densities with the same $U$. Smooth each atom in a disjoint small positive interval, add a vanishing fraction of a positive background proportional to $x^2 e^{-x}$, then rescale all locations by $\sqrt{U/E[x^2]}$. The changes to the inverse moment, the sampled $F$'s and $J$ tend to zero. Strict slack makes the construction feasible for sufficiently small smoothing.

### 3.4 Ideal-gas and unit enclosures

For clarity the ideal response used in the **bound** is checked separately from the ordinary floating-point evaluator. The checker uses Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$, alternating series bounds and cubing to enclose $a$ as above and $`17.69163838950<D<17.69163838951`$.

Here are error details for idealcheck. At $\Theta=1$ the real-line integrands are

```math
 \frac{3}{2}\frac{u^j}{1+e^{u^2-b}}\quad(j=2,4),\qquad
 \frac{h_F(u)}{(4+2i-2\sqrt a\,u)^2-a^2}.
```

Use the real-line trapezoidal rule of spacing $1/64$, including $|u|\le9$. The two candidate chemical potentials are $-0.0214607549870$ and $-0.0214607549868$. In the strip $|\mathrm{Im}u|\le1/8$ the modulus of $w=e^{b-u^2}$ is less than one. For $|\mathrm{Re}u|\le4$, $|\arg w|\le1$, hence $|1+w|\ge1$ and $|\log(1+w)|\le2$. Farther out, $|w|\le e^{-(\mathrm{Re}u)^2}$ and both $|w/(1+w)|$ and $|\log(1+w)|$ are bounded by twice this Gaussian. Each recoil factor in the denominator has imaginary part at least $`2-2\sqrt a/8>1.5`$. These estimates bound each horizontal boundary $L^1$ norm by 20,000. They ensure analyticity throughout the strip.

For a real-line integrand with these bounds, contour shifting gives $|\widehat f(\xi)|\le20000 e^{-|\xi|/8}$ in the angular-frequency convention. Periodizing at the mesh spacing and summing nonzero Fourier coefficients bounds the infinite trapezoidal error by $`40000/(e^{16\pi}-1)<10^{-17}`$. The omitted grid tail is below $10^{-28}$ by summing $3u^4e^{-u^2}$ on each side with ratio at most $e^{-17/64}$ for $u\ge9$.

Grid exponentials use the same integer bounds as in §3.2, checking a gap below $10^{-30}$. The logarithm is $2\mathrm{atanh}(w/(2+w))$. At real nodes its series through power 81 has remainder bounded by $`2(1/3)^{83}/[83(1-1/9)]`$. The fixed-point products and sums there round down by less than $10^{-40}$ per operation, with all power multipliers below one. The final integrand values round down by at most $10^{-23}$ per real component. Even charging $10^{-30}\cdot 3\cdot 9^4$ per occupation integrand plus these rounding errors, the integrated errors are below $10^{-15}$. The code pairs opposite $u$'s algebraically, avoiding square roots in the sampled complex denominators.

The density integral straddles one, and monotonicity in $b$ brackets $K$. Equation (2) then gives the $U$ interval used in §3.3. For $H_0$ the code allows $10^{-11}$ in each component around the lower- $b$, midpoint- $a$ quadrature. Indeed $`|\partial_b h_F|\le0.75`$ on the real line and both recoil factors have modulus at least 2. For $|u|\le9$ their $a$-derivatives have magnitude at most $`1+9/\sqrt a<6`$, and $h_F\le0.75$. Thus integrating the derivative bounds over length 18 easily covers the changes of $2\times10^{-13}$ in $b$ and $10^{-13}$ in $a$, with negligible Gaussian tails. This gives

```math
 26.3388049<\mathrm{Im}(1/H_0(4+2i))<26.3388052 .
```

Substitution of the rational outer bounds and both witness enclosures into $J$ proves the displayed result in the opening section. The printed endpoints in verification_output.txt are rounded for display. The strict inequalities use exact rational comparisons.

## 4. Sharp pointwise obstruction on the real axis

Fix a positive $`x_*`$ and any feasible smooth probability density $`p_0>0`$ on $(0,\infty)$ with the moments above and regular boundary value at $`x_*`$. Section 3 supplies such densities at the reference point. Fix its predictions for **all** measured times, its inverse second moment, mass and second moment. Even with these exact equalities, the closure of finite regular values is

```math
 \boxed{\quad \mathrm{Im} g(x_*+i0)\ \ge\
       -\mathrm{Im}(1/H_0(x_*+i0))/D .\quad}
```

Here equality describes the edge of the closure. The result concerns the indicated constraints only. It allows arbitrarily fine smooth structure and does not impose a uniform derivative bound.

**Proof.** The boundary formula is

```math
 H(x_*+i0)=\mathrm{PV}\int_0^\infty
 \frac{p(x)}{x_*^2-x^2}\,dx-\frac{i\pi p(x_*)}{2x_*}.
```

This proves the necessary inequality. Conversely take any desired complex $`H_*`$ strictly in the lower half-plane. It suffices to reach this value because the reciprocal maps this open half-plane onto the upper one.

Choose a basis of the finite span of the real kernels $1,x^2,x^{-2}, f_j$. Their evaluation vectors away from $`x_*`$ span the full basis dimension, since any annihilating linear combination vanishes by continuity also at $`x_*`$. Replace a set of independent evaluations by integrals against fixed smooth, unit-mass bumps on disjoint compact subintervals away from $`x_*`$. For narrow enough bumps the resulting matrix remains invertible. Thus every perturbation supported sufficiently near $`x_*`$ has a linear correction on these remote intervals restoring all equalities exactly. The correction coefficients and its effect on the principal value are $`O(\|\delta p\|_1)`$, since all kernels are bounded locally near $`x_*>0`$ and the remote matrix is fixed. The remote density has a positive minimum on the correction supports.

Near $`x_*`$, use an even smooth cutoff supported at distance below $\epsilon$ and equal to one near zero distance to blend $p_0$ with the positive constant $`-2x_*\mathrm{Im}H_*/\pi`$. This sets the imaginary part exactly. Its mass change is $O(\epsilon)$, and the singular constant term cancels by symmetry in the principal value, leaving $O(\epsilon)$. Apply the remote correction. Finally use a nonnegative smooth unit-integral shape $\phi$ on $(2,3)$. Add a nonnegative multiple of either $`\phi((x_*-x)/\epsilon)`$ or $`\phi((x-x_*)/\epsilon)`$, with its own linear remote correction. These two corrected changes have real effects tending to

```math
 \pm\frac1{2x_*}\int_2^3\frac{\phi(v)}{v}dv ,
```

and zero imaginary effect. Choose the sign and a bounded nonnegative multiplier to attain the desired real value exactly. All remote coefficients tend to zero, so positivity is preserved. The changes leave the tails untouched and tend to zero in $L^1$. This proves sufficiency and the closure statement. $\square$

In particular, small fit residuals, even supplemented by any finite set of additional continuous moment kernels with finite baseline integrals, give no finite pointwise upper bound on $\mathrm{Im}G$ in this class. The same proof handles those kernels by enlarging the finite span. This is why the quantitative bound in §3 specifies a nonzero frequency resolution.

## 5. An evaluable regularized reconstruction

### Causal rational components

For $`c,d>0`$ use

```math
 B_{c,d}(\zeta)=\frac{1}{\zeta^2-c^2-d\zeta/(\zeta+ic)},\qquad
 H=\sum_\nu p_\nu B_{c_\nu,d_\nu},\quad p_\nu\ge0,\quad \sum_\nu p_\nu=1.
```

At $\zeta=is$ the pole polynomial is $s^3+cs^2+(c^2+d)s+c^3$. The cubic Routh–Hurwitz conditions hold since $`c(c^2+d)>c^3`$. Equivalently, after dividing the pole equation by $s(s+c)$, the sum $s+c^2/s+d/(s+c)$ has strictly positive real part for $\mathrm{Re}s\ge0,\ s\ne0$, and zero is not a pole. On the positive real axis the imaginary part of the denominator of $B$ is $`dcx/(x^2+c^2)>0`$. The decay and symmetry give the dispersion integral (1) with density $`-2x\mathrm{Im}B(x+i0)/\pi>0`$. Its tail is $O(x^{-4})$. Expansion at $i\infty$ gives mass 1 and second moment $c^2+d$. The inverse second moment is $1/c^2$.

Consequently this construction enforces causality, the first sum, the inverse moment identity and a chosen third sum analytically. The first two terms of the inverse expansion also give the high-frequency limit for real arguments. For the ideal gas the same real expansion follows by splitting the Gaussian-decaying longitudinal integral away from its distant poles and subtracting the pole values locally. Both responses have strictly negative imaginary parts at finite $`x>0`$ and negative static values. Their inverses introduce no real poles. The dimensionless positive-frequency spectrum returned by the program is

```math
 S(q,x/\beta)/\beta=-\frac{2a\mathrm{Im}H(x+i0)}{\pi(1-e^{-x})},
```

with limit $`2a\sum_\nu p_\nu d_\nu/c_\nu^5\,/\,\pi`$ at zero. Use detailed balance for negative $x$. This dictionary fixes a model tail. It does not establish the exact Coulombic tail or any higher-moment constraints.

### Choosing the third moment

The central a20 fits use the Fig. 9 equilibrium estimates separately at each momentum. Other states lack equally identified kinetic-energy input here. I use a transparent **proxy** for (2). Interpolate the recorded $F(q,0)$ linearly in $k=q/k_F$, adding values 0 at $k=0$ and 1 at 3.5, and continue by 1. With this approximate $S_{\rm eq}$, use

```math
 I_{\rm est}(k)=\frac38\int_0^{3.5} y^2[1-S_{\rm eq}(y)]
 \left[\frac53-r^2+\frac{(r^2-1)^2}{2r}\log\left|\frac{r+1}{r-1}\right|\right]dy,\qquad r=y/k .
```

Use the continuous limits in the bracket and 16-panel composite Simpson integration per segment. The sign $1-S_{\rm eq}$ is deliberate. It gives the positive long- and short-wave conventions of Eqs. 15–16 of [Dornheim et al.](https://arxiv.org/html/2405.08480v1#S2.SS3), where the displayed integral with $S-1$ in the preprint would give the opposite asymptotic signs. In fact the bracket tends to $8/3$ at $r=0$, giving $`2[1-g_{\rm pair}(0)]/3`$ with the stated sign for an exact structure factor.

Use $`g_\infty=I_{\rm est}(k)-\lambda k^2`$. In the physical relation $`g_\infty=I-2q^2 T_{\rm xc}/\omega_p^2`$, this substitutes $\beta T_{\rm xc}=\lambda D\Theta/4$. I used $\lambda=0.078$, motivated by the approximate slope $(0.530-0.255796)/1.881^2\simeq0.0775$ at the reference node. This extrapolation to other states is a modeling decision. For sensitivity I also refit all nodes, including a20, with $\lambda=0.06,0.10$. Neither the kinetic estimate nor these two variants constitute a confidence interval. The third sum is exact conditional on its target. It remains to obtain independently controlled thermodynamic inputs at the other states. I make no compressibility-limit claim from these nonzero box momenta.

### Fitting and verifying the observations

Set $c_\nu=\exp(\nu/14)$ for integer $-34\le\nu\le53$ and $`d_\nu=\rho c_\nu^2`$. For each node I fitted nonnegative mixture weights with mass 1 and $`\sum p_\nu(c_\nu^2+d_\nu)=U`$ as hard constraints. The objective for generating central candidates was the squared normalized time residual divided by two plus $`0.15\sum p_\nu\log(p_\nu/\pi_\nu)`$. The positive reference weights are proportional to

```math
 (c_\nu/c_*)^2\exp[-(c_\nu/c_*-1)^2/(2\cdot0.7^2)],\qquad
 c_*=\sqrt{2a/\bar F},
```

where $\bar F$ is the Simpson average of the observed $F$. The diagonal scaling is a fitting metric. I do not assume independent Gaussian errors at the different times.

The included fit routine uses normalized residual columns for individual components. It projects onto up to 15 directions by repeatedly normalizing the largest residual column and projecting it out, stopping below norm $10^{-6}$. Write the resulting component features, including $`(c_\nu^2+d_\nu)/U-1`$ first, as $C_\nu$. The exponential weights are proportional to $`\pi_\nu\exp(-w\cdot C_\nu)`$. Newton steps minimize the log of their unnormalized sum plus a quadratic in $w$ with coefficient zero for the hard feature and 0.15 for residual features, with column rescaling as in the code. The log-sum Hessian is the weighted feature covariance. The full time data are checked after fitting. No conclusion requires the global optimality of the fitted candidates.

The central search tried $\rho$ in descending order $0.20,0.12,0.075,0.045,0.025,0.01,0.003$ until a candidate had maximum normalized error below 0.85 and absolute moment residual below $10^{-7}$. The saved widths permit direct refits. The sensitivity searches used the central width first and accepted other admissible widths as needed. At a20 index 19 for $\lambda=0.06$ the penalty was reduced to 0.06. At a20 index 20 and t0.75 index 21 for that same scenario I used linear feasibility in the same dictionary with $\rho=0.035$, minimizing the maximum residual on a subset and checking every time. All coefficients are embedded. The stored $10^{-14}$-quantized weights are corrected in the two largest entries by solving the mass and second-moment equations. The checker verifies positivity and the correction size.

For a separate forward check let $b_l=2\pi l$, $`M_{\nu l}=c_\nu^2+d_\nu b_l/(b_l+c_\nu)`$. From the Fourier–Matsubara relation [Dornheim et al., Eqs. 7–9](https://arxiv.org/html/2405.08480v1#S2.SS2),

```math
 F(t)=2a\sum_\nu p_\nu/c_\nu^2+a(t^2-t+1/6)
 -4a\sum_{l\ge1}\frac{\cos(2\pi lt)}{b_l^2}
      \sum_\nu p_\nu\frac{M_{\nu l}}{b_l^2+M_{\nu l}} .
```

The quadratic restores the entire universal $l^{-2}$ term. Since $`M_{\nu l}\le c_\nu^2+d_\nu`$, the absolute error after $L$ terms is at most $aU/(12\pi^4 L^3)$, uniformly including the endpoints. The default checker adds this bound to every absolute residual at $L=160$. The inverse column compares $`2a\sum p_\nu/c_\nu^2`$ against the Simpson average of $y_j$, divided by that same positive-weight average of $\sigma_j$. At the reference node a separate composite Simpson integral of the real spectrum through $x=100$, including the reflected part, differs from the Fourier $F(0)$ by $3.58\times10^{-7}$. This finite-cutoff cross-check is a diagnostic. These fit checks use floating-point arithmetic, unlike the rational endpoint certificates in §3.

### Numerical results and interpolation

| $r_s$ | $\Theta$ | Largest central time residual in error widths | Largest across the two alternatives | Largest change in $g(4+2i)$, absolute |
|---:|---:|---:|---:|---:|
| 2 | 1 | 0.433 | 0.435 | 0.502 |
| 5 | 1 | 0.508 | 0.696 | 1.258 |
| 10 | 1 | 0.705 | 0.808 | 1.151 |
| 20 | 1 | 0.793 | 0.953 | 1.188 |
| 20 | 0.75 | 0.754 | 0.945 | 1.367 |
| 20 | 2 | 0.061 | 0.128 | 0.623 |
| 20 | 4 | 0.031 | 0.039 | 0.678 |
| 20 | 8 | 0.013 | 0.016 | 0.414 |

At a20 index 07 the central model has $g(0)=1.017207$, $g(2\pi i)=0.760802$. Changing the third-moment prescription gives the following values.

| Scenario | $U$ | $g(4)$ | $g(4+2i)$ |
|---|---:|---:|---:|
| Fig. 9 | 49.68585 | $1.42032-0.15877i$ | $1.13580+0.20639i$ |
| 0.06 | 48.59227 | $2.12733+0.03341i$ | $1.14520+0.53604i$ |
| 0.10 | 51.09548 | $1.06517+0.17774i$ | $0.96784+0.21068i$ |

These differences include changes in regularization. Section 3 is the stronger uncertainty test because it keeps the third moment fixed and drops the component restriction.

The optional interpolant brackets $k$ and the varying scan coordinate linearly, combines the corner $g_\infty$'s with product weights and computes a new $U$ by (2). Before mixing components it multiplies each corner's $c$'s by $\sqrt{U/U_{\rm corner}}$ and its $d$'s by $U/U_{\rm corner}$. This preserves positive spectra and the assigned moments. It has **poor predictive accuracy** at the level of the raw error widths. Omitting each interior density knot in turn left only 2 of 44 curves inside their boxes, with worst discrepancy 59.3 error widths. The analogous temperature test gave 1 of 66 and 119.9 widths. I restrict all verified fit claims to the 176 actual nodes. The evaluator refuses points off the two scans. Its numerical real-frequency domain is $|\beta\omega|\le40$.

## 6. External comparisons

* At $r_s=20,\Theta=1$, the second archive, t1, was never fitted. The central a20 models cover all times of 11, 19 and 22 of the 22 t1 curves within one, two and three t1 error widths respectively. The maximum is 2.329 or less. I do not have seed provenance establishing that the two ensembles are disjoint.
* At $r_s=2,\Theta=1$, the separate 2022 static PIMC table from [RODARE 1698](https://doi.org/10.14278/rodare.1698) is a check on the sign, normalization and inverse moment. Using the published half-widths alone, 14, 19 and 21 of 22 predictions are inside one, two and three widths. The maximum relative discrepancy is 2.742% to the displayed precision and the maximum width ratio is 3.67. This comparison does not combine the two simulations' errors.
* Against the supplied Fig. 9 Matsubara values at $r_s=20,\Theta=1$, maximum absolute differences at orders 0, 1, 2 and 3 are 0.00378, 0.00510, 0.00814 and 0.02696 or smaller. Those orders were held out, but the asymptote was used and the PIMC sources may overlap.
* The archived continuation methods offer cross-method comparisons. At shell 9 I convert the supplied positive-frequency $S_j$'s directly to masses $`p_j=\Delta\omega\,S_j x_j(1-e^{-x_j})/a`$ and apply (1) at $4+2i$. I leave their discrete normalization and any negative bins visible. At the reference point the absolute differences from the 3923 static-prior MEM, 4580 Bryan and 4580 PyLIT inversions are 0.162, 0.153 and 0.176 respectively. The 3923 comparison at $r_s=2$ differs by 2.365. At $\Theta=8$ the Bryan table includes 159 negative bins. The full table in verification_output.txt includes $f$-sum ratios. The grid convention, omitted zero bin and tail, and sensitivity of inverse responses all matter. These spectra are reconstructions, often from the same correlations. I have no independent exact pointwise real-frequency $G$ benchmark in the supplied material.

## 7. Reproduction

Use Python 3.9 or later with the standard library. The script contains all observations, comparison extracts, weights, certificates and checks. The captured file is verbatim standard output of the default run. The two failure commands should each return a nonzero status.

    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
    python3 -B verify_all.py
    python3 -B verify_all.py --refit
    python3 -B verify_all.py --eval 20 1 1.8807647827 4
    python3 -B verify_all.py --negative-control
    python3 -B -O verify_all.py

The evaluator takes $`r_s,\Theta,q/k_F,\beta\omega`$ and prints complex $G$ and $S/\beta$ for scenarios 0, 1 and 2. Exact node wave numbers are available as momentum(i) on importing the script. The optional --audit DIRECTORY mode reads the nine original archives, the static table and Fig9.txt if available locally. It makes no network requests. The default run requires none of those files. The negative control shifts the strongest resonance while retaining its weight. The normal run requires that this mutation fail the data check.

The strongest conclusion is conditional non-identifiability together with tight finite-resolution bounds at a real PIMC state. The fitted dictionary is a reproducible selection from the allowed spectra. Accurate interpolation across the phase diagram, physically controlled third moments everywhere, and calibrated pointwise errors for the actual electron gas have not been established.

STATUS: PARTIAL
