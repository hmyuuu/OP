# What a commensurate fluctuation peak can explain in Tl2201

**PC-14231 · Partial Result**

## Result and scope

In a cylindrical Boltzmann model of the published Tl2201 fits, the small change in Fermi contour cannot, by itself, turn a common commensurate scattering peak into the observed change in angular contrast. This holds for **every nonnegative decreasing radial profile**, including superpositions of sharp cutoffs, with either of two definitions of distance from the peak. Here and below decreasing allows equality. The result concerns the effective rate in cyclotron units. There is a separate constraint on the shape of a fitted linear coefficient which allows even the entire spectrum to change between crystals.

The main comparison uses samples with $T_c=35$ and $17$ K at the **same** $T=40$ K. Write $H_\phi,L_\phi$ for their rates at in-plane angles $\phi$ in degrees. In the model with a common peak and possibly different isotropic backgrounds we prove

$$
 H_{12}-H_{38}\ \le\ 1.07 L_{10}-L_{38}. \tag{1}
$$

Throughout a specified box around the published fit parameters the left side **exceeds** the right by more than $0.323$ in units of the respective reference cyclotron frequency. With an adjustable overall peak strength, its 35 K to 17 K ratio must exceed $1.137$ if only that strength and the backgrounds change in addition to the allowed kinematics. With common cyclotron anisotropy the ratio must exceed $1.206$. Four more sample comparisons separate over their boxes.

For an independent test take a bath of overdamped modes with fixed parameters over a temperature scan, with arbitrary positive spectral mixtures. Extract a linear coefficient $B_\phi$ by fitting rates to $a_\phi+B_\phi T+c_\phi T^2$. We prove

$$
 B_{10}+ B_{45}\ \ge\ 0.90 B_0
 \qquad (0.93\ \text{for the lattice profile alone}). \tag{2}
$$

This applies to every triple of distinct positive temperatures and to common-weight least squares. It separates the exact idealization $B_\phi\propto\cos^2(2\phi)$ from the model even with freely varying constant and quadratic terms. Whether the small separation can be resolved experimentally requires independent angular error estimates. Finally, if this bath's antinodal rate grows by at most a factor $2.10$ on doubling $T$, at least $23/28$ of it at $T$ must come from transfers satisfying an explicit slowness criterion below. The number $2.10$ sets an illustrative tolerance.

The identity of the scattering agent remains open. In particular a doping-dependent spin vertex, incommensurate spectra or nonlocal transport corrections can evade the hypotheses. All comparisons to the measured system are **conditional on interpreting the fitted rate as a local rate**.

## 1. Data and conventions

The inputs are Eq. (1), Table I, Fig. 2 and accompanying text in the [2007 doping study](https://arxiv.org/pdf/0708.2086) ([journal article](https://doi.org/10.1103/PhysRevLett.99.107002)). The reduced cylinder uses $a=3.866$ Å as in [the detailed ADMR parametrization, p. 3, around Eq. (3)](https://arxiv.org/pdf/0708.1666). Follow the **minus** sign convention of the doping study. The names 15a and 15b below label the two 15 K rows in their printed order. Rate data are for 40 K and 45 T. Parentheses denote quoted last-digit variations.

| $T_c$ label | $k_{00}$ | $k_{40}$ | $x=\omega_c^0\tau^0$ | $s=\alpha+\beta$ |
|---|---:|---:|---:|---:|
|15a|.730|.038(3)|.27(1)|.31(2)|
|15b|.730|.034(3)|.28(2)|.32(3)|
|17|.729|.035(3)|.29(2)|.29(3)|
|20|.728|.033(3)|.26(2)|.36(4)|
|32|.726|.037(3)|.21(2)|.42(3)|
|35|.725|.030(3)|.21(2)|.45(3)|

Wavevectors in the table are in inverse Å. Hold $a$ and the paper's fixed $k_{00}$ at the displayed values. Let $k_{40},x,s$ vary independently within the displayed intervals. These deterministic sensitivity boxes carry no statistical confidence level. The paper sets $\beta=0$ for its decomposition and discusses sensitivity to $|\beta|\le0.1$. We use

$$
 R(\phi)=\frac{1/\tau(\phi)}{\omega_c^0}
   =\frac{1+(s-\beta)\cos4\phi}{x},\qquad
 (\omega_c(\theta))^{-1}=(1+\beta\cos4\theta)/\omega_c^0 . \tag{3}
$$

Varying $\beta$ at fixed $s,x$ is a stress test of this decomposition. It does not represent a joint re-fit. We impose $|\beta_H-\beta_L|\le0.03$ for comparisons from 35 and equality for comparisons from 32. Those restrictions are explicit model choices. The single-crystal test (2) uses the whole $[-0.1,0.1]$ independently on each sample. Higher harmonics of the contour, reconstruction, and systematic changes in the fixed radii are outside these boxes.

The 40 K series measures a trend in fitted anisotropy. Establishing a linear slope for each crystal would require temperature scans. The [review, §§7 and 9](https://arxiv.org/pdf/0804.2984) discusses the temperature decomposition. The [later transport study, Extended Data Fig. 3](https://www.nature.com/articles/s41586-021-03622-z) includes an anisotropic quadratic correction and limitations of the transport description. This motivates testing a linear coefficient while letting the quadratic coefficient depend on angle. We test the parametrized rates. We have not analyzed the raw field sweeps.

## 2. The collision model

Measure momenta in inverse lattice units, angles from a bond direction about the hole-cylinder centre, and put $\hbar=k_B=1$. Define

$$
 p(\theta)=a(k_{00}-k_{40}\cos4\theta)(\cos\theta,\sin\theta),
 \qquad d\nu_\beta=(1+\beta\cos4\theta)\frac{d\theta}{2\pi}.
$$

The common centre cancels in $q=p(\phi)-p(\theta)$. Since $|q_i|<2\pi$, two convenient peak coordinates with zero at $Q=(\pi,\pi)$ modulo reciprocal vectors are

$$
 D_{\rm L}(q)=2+\cos q_x+\cos q_y,\qquad
 D_{\rm E}(q)=\tfrac12\sum_{i=x,y}(\pi-|q_i|)^2 .
$$

The second uses the nearest image of $Q$. Both agree to quadratic order there. For $D$ either choice write

$$
 {\cal A}^{D}_j K(\phi)=\int K\big(D(p_j(\phi)-p_j(\theta))\big)\,d\nu_{\beta_j}(\theta). \tag{4}
$$

The assumptions behind (4) are as follows.

* Use the semiclassical linearized Boltzmann equation with a weakly warped cylinder. Retain warping in the source and measured perpendicular velocity. Use the unwarped contour for phase space, collision probabilities and orbital drift coefficients. Along the orbit $\dot\theta=\omega_c(\theta)$ for the reference perpendicular field. The Fermi-line measure $d\ell/|v_\parallel|$ is proportional to the orbit time element by the Lorentz equation $|\dot p|\propto |v_\parallel|$, giving the normalized $d\nu_\beta$. All angle-independent factors, including the total density of states and conversion to (3), belong to the effective kernel.
* Suppose the bath scatters independently of final layer phase $z'=k'_zc/2$ and of initial $z$. This models layers uncorrelated in the fluctuating potential. Assume no separate angular vertex beyond the transfer dependence in (4). For the linearized collision operator on a deviation $\delta f=-f'\psi$, detailed balance gives a loss term times $\psi$ and a gain integral against $\psi'$. The gain term is zero on each nonzero Fourier harmonic in $z$ since it averages $\psi'$ uniformly in $z'$. At this order the perpendicular source has only nonzero harmonics. The drift is a linear combination of $\partial_\theta$ and $\partial_z$ with $z$-independent coefficients even for a tilt, hence preserves those harmonics. Thus it is the loss rate that enters this sector. There is no extra in-plane $1-\cos(\phi-\theta)$ factor. In general the reduction fails for correlated layers or an electron collision integral with additional nonequilibrium legs.
* Use a Fermi-line approximation to final in-plane momenta even for small energy transfers. For an energy-dependent loss rate specify the rate at the Fermi energy or project the collision operator onto an energy-independent deviation with weight $-f'$. Both versions are treated below. The latter projection is an assumption about transport closure. Thermal averaging a conductivity after operator inversion need not give the conductivity of the averaged rate.

We assume this reduction and make no uniqueness claim about the ADMR inversion. See [the Boltzmann analysis beyond a relaxation time](https://arxiv.org/abs/0804.2725) for the general issue of collision harmonics. The geometry-only hypothesis at 40 K is

$$
 R_j(\phi)=b_j+g_j\sum_D {\cal A}^{D}_j K_D(\phi),\qquad
 b_j\ge0,\quad g_j>0,\quad K_D\ge0\ \text{decreasing}. \tag{5}
$$

Require all the integrals used to be finite. A common effective peak means $g_H=g_L$ and common functions $K_D$. The two functions may differ from one another, and either can vanish. We also give a necessary bound allowing $g_H/g_L$ to vary. This normalization matters. A change of cyclotron mass or total phase space can affect $g$ even for an unchanged bare interaction.

## 3. A cap comparison across dopings

For a threshold $u$ define a cap mass $C_{j,\phi}(u)=({\cal A}^D_j{\bf1}_{[0,u]})(\phi)$, using the indicator of the interval $[0,u]$ as the function in (4). The crucial geometric certificate is

$$
 (1+e)C_{L,10}(u)-C_{L,38}(u)-C_{H,12}(u)+C_{H,38}(u)\ge0 . \tag{6}
$$

It holds at **every** threshold in both metrics, for the full contour intervals and the $\beta$ restrictions above, when $L$ is any of 17, 15a, 15b and $(H,e)$ is $(35,0.07)$ or $(32,0.10)$. Section 6 proves the finite certificate. The small angular offset is useful because a sharp peak can intersect an orbit near $10^\circ$ far more strongly than at the antinode. The low-$T_c$ comparison point is allowed to pick up that peak. The three interior angles also avoid the forced zeros of the fitted perpendicular hopping at $0^\circ$ and $45^\circ$. We chose the angles and allowances by exploring geometries. This choice precludes interpreting the comparison as an independent statistical test.

Left limits give (6) for open caps too. Integrate over the superlevel sets of $K_D$ using $K_D(d)=\int_0^\infty {\bf1}_{K_D(d)>v}\,dv$. Each set is a cap, possibly empty or full. Applying Tonelli separately to the nonnegative terms establishes the same inequality for every allowed profile. Sum over $D$. The constant for $H$ cancels and the constant for $L$ adds $e b_L$ to the right. With
$$
 U_H=H_{12}-H_{38},\qquad V_L=(1+e)L_{10}-L_{38}
$$
we obtain $U_H\le(g_H/g_L)V_L$. This proves (1). It also gives a constraint on *shape changes* if both samples have their own effective profiles $K_{j,D}$ with $g$ absorbed. Put $J_D=K_{H,D}-K_{L,D}$. Apply (6) to $K_{L,D}$, then add the high-contour difference due to $J_D$. Since both measures on the $H$ contour have unit mass, and $\operatorname{osc}J=\sup J-\inf J$,

$$
 U_H-V_L \le \sum_D\big[{\cal A}^D_H J_D(12)-{\cal A}^D_H J_D(38)\big]
 \le \sum_D\operatorname{osc}(J_D). \tag{7}
$$

Here use finite profiles or bounded differences on the relevant ranges, with an infinite bound vacuous. A constant shift of the peak cannot supply the positive excess.

For the numerical comparison put $c_\phi=\cos(4\phi)$. Substitute (3) to get
$$
 U_H=\frac{(s_H-\beta_H)(c_{12}-c_{38})}{x_H},
\quad
 V_L=\frac{e+(s_L-\beta_L)((1+e)c_{10}-c_{38})}{x_L}.
$$
Here $c_{12}=\cos(48^\circ)$, $c_{10}=\cos(40^\circ)$ and $c_{38}=\cos(152^\circ)$. Both contrasts are positive in the boxes. Minimize $U_H$ using the smallest $s_H$ and largest $x_H$ and maximize $V_L$ with the opposite endpoints. The remaining difference is affine on the allowed $\beta$ polygon. A ratio bound $U_H/V_L>r$ is again an affine test $U_H-rV_L>0$. It suffices to check the vertices. The bounds below are rounded down.

| $H/L$ | max $\beta$ difference | $e$ | $U_H-V_L$ exceeds | $U_H/V_L$ exceeds |
|---|---:|---:|---:|---:|
|35/17|.03|.07|.3236|1.1371|
|35/17|0|.07|.5128|1.2067|
|35/15a|.03|.07|.1875|1.0717|
|35/15b|.03|.07|.0565|1.0269|
|32/17|0|.10|.1805|1.0824|
|32/15a|0|.10|.0458|1.0210|

For 32/15b the cap bound still holds. Central $s,x$ separate but their full box fails this test. The quoted bounds give tolerances to unmodelled harmonics. For example an arbitrary pointwise perturbation of size at most $\delta$ in each of the four rates changes the 35/17 excess by at most $4.07\delta$. Even $\delta=0.079$ leaves it positive for the drift box. There is no claim that actual model errors lie below this level.

## 4. Temperature dependence from relaxational exchange

This section permits a different bath at every doping. Within a temperature scan, fix the contour, $\beta$, normalization, coupling and bath parameters. Allow any positive mixture of spectral densities of the form

$$
 \chi''(q,\omega)=\frac{\eta\omega}{(r+D(q))^2+(\eta\omega)^2},
 \qquad \eta>0,\quad r>0,\quad \omega>0 . \tag{8}
$$

This is the dissipative part of $(r+D-i\eta\omega)^{-1}$. It represents an overdamped commensurate spin fluctuation with constant spin vertex if the bath couples to spin. The math does not distinguish it from a scalar bath with the same transfer spectrum. Couplings squared, spin factors and positive normalizations can be in the mixture. Require finite rates at the temperatures and angles used. The closed inequalities (1) and (2) pass to finite pointwise limits of rate vectors satisfying them. The low-temperature limit in §5 presupposes an actual mixture with fixed parameters. A zero-mass singularity giving infinite rates is excluded.

Write $f(\epsilon)=(1+e^{\epsilon/T})^{-1}$ for the Fermi function at energy relative to the chemical potential and $n_B(\omega)=(e^{\omega/T}-1)^{-1}$. Assume weak-coupling Golden Rule scattering in an equilibrium bath, no bath drag, and the kinematic reduction in §2. For $\omega>0$, the coefficient of the initial occupation change in the emission collision term is
$(1+n)(1-f_-)+n f_-=1+n-f_-$, with $f_-=f(\epsilon-\omega)$, $n=n_B(\omega)$. For absorption it is $n(1-f_+)+(1+n)f_+=n+f_+$. Their sum is
$2n+f(\omega-\epsilon)+f(\omega+\epsilon)$.
At $\epsilon=0$ this yields $W_F(x)=2/\sinh x$, $x=\omega/T$. Averaging over $\epsilon$ with $-f'(\epsilon)$ gives $W_P(x)=(x/2)\operatorname{csch}^2(x/2)$. Indeed for $a_*=e^x$ each averaged Fermi factor equals
$$
 \int_0^\infty\frac{dy}{(1+y)^2(1+a_* y)}
 =\frac{a_*x-a_*+1}{(a_*-1)^2},
$$
by $y=e^{\epsilon/T}$, symmetry and partial fractions. Thus in either closure the radial kernel is
$$
 K_T(d)=\int_0^\infty W(\omega/T)
 \frac{\eta\omega}{(r+d)^2+\eta^2\omega^2}\,d\omega. \tag{9}
$$
It decreases in $d$, so the fixed-temperature comparison applies whenever the effective kernels coincide up to strength. No specific frequency law is needed for (6).

### Positive representation after fitting

A subtraction of rates at different temperatures can destroy positivity. The useful fact for (8) is that fitting a linear coefficient in the presence of a quadratic term preserves a **positive Laplace mixture in $d$**.

Set $A_*=r+d$. Use the elementary Laplace integral of $\sin(\eta\omega t)$ at $A_*$ and substitute $\omega=Tx$. This gives
$$
 K_T(d)=\pi\int_0^\infty e^{-(r+d)t} T h(c\eta Tt)\,dt ,
 \quad
 \begin{array}{c|cc}
 & c & h(z)\\ \hline
 F & \pi/2 & \tanh z\\
 P & \pi & \coth z-z\operatorname{csch}^2z .
 \end{array} \tag{10}
$$
The letter $c$ in (10) is the dimensionless constant in the displayed array, unrelated to the layer spacing. For fixed $r>0$ Fubini is justified by $|\sin(\eta\omega t)|\le\eta\omega t$ and exponential decay of $W$ at large $x$. For detail, the auxiliary sum
$$
 S(y)=\sum_{n\ge1}(n^2+y^2)^{-1}
 =\frac{\pi y\coth(\pi y)-1}{2y^2},\quad y>0
$$
follows by evaluating the cosine series of $\cosh(yu)$ on $[-\pi,\pi]$ at $u=\pi$. Its constant term is $\sinh(\pi y)/(\pi y)$ and the $n$th coefficient is $2(-1)^n y\sinh(\pi y)/[\pi(n^2+y^2)]$ by integration. We use the Fourier convergence theorem for a continuous piecewise smooth periodic function. Expanding $W_F=4\sum_{n\ {\rm odd},\,n>0}e^{-nx}$ gives sine transform $4y[S(y)-S(y/2)/4]=\pi\tanh(\pi y/2)$. Expanding $W_P=2x\sum_{n\ge1}n e^{-nx}$ gives $4y\sum_{n\ge1}n^2/(n^2+y^2)^2=2(d/dy)[y^2 S(y)]$, giving (10). The series-integral exchanges use the same sine bound, and the differentiated series converges locally uniformly.

Both $h$ extend to zero with $h(0)=0$, increase to 1 and are concave. For the projected case,
$$
 h_P'=2(z\coth z-1)\operatorname{csch}^2 z,\quad
 h_P''=2\operatorname{csch}^2 z\,[3\coth z-z(3\coth^2 z-1)].
$$
Here $z\cosh z-\sinh z>0$ by differentiation from zero. The negative of the bracket times $\sinh^2 z$ is $z(2\cosh^2 z+1)-3\sinh z\cosh z$, zero at zero with derivative $4\sinh z(z\cosh z-\sinh z)>0$.

For a fixed $b=c\eta t>0$, define $f_b(u)=\sqrt u\,h(b\sqrt u)$ for $u=T^2$. Writing $z=b\sqrt u$,
$$
 4u^{3/2} f_b''(u)=zh'(z)-h(z)+z^2 h''(z)\le0.
$$
Thus for $0<T_1<T_2<T_3$ the linear functional
$$
 {\cal B}[R]=
 \frac{(R_2-R_1)/(u_2-u_1)-(R_3-R_2)/(u_3-u_2)}
 {1/(T_2+T_1)-1/(T_3+T_2)},\qquad u_i=T_i^2 \tag{11}
$$
is nonnegative on $T h(bT)$. It kills constants and $T^2$ and returns 1 on $T$. Apply it inside (10), using absolute integrability of the finite linear combination from finiteness of the three rates. Consequently the fitted linear coefficient from (9) is a positive mixture of $e^{-td}$, even when neither the rate nor its slope is linear over the interval. This also holds for the rate itself at fixed temperature by (10).

For weighted least squares with common positive weights at distinct temperatures, take the design matrix $X_i=(1,T_i,T_i^2)$ with at least three rows. Cramer's rule for the normal equations and the Cauchy–Binet determinant identity give the fitted linear coefficient as an average of the three-point coefficients with weights proportional to $(\det X_I)^2\prod_{i\in I}w_i$ over triples $I$. Indeed the numerator determinant replaces the middle column of the right-hand design matrix in $X^\top W X$ by the data before expansion. On each triple its determinant ratio is the interpolating coefficient (11). Weights are independent of angle by assumption.

The second contour certificate, proved in §6, is that for either choice of $D$, every row, and every $t\ge0$,
$$
 {\cal A}^D e^{-tD}(10)+{\cal A}^D e^{-tD}(45)
 \ \ge\ \lambda_D {\cal A}^D e^{-tD}(0),
 \qquad \lambda_{\rm L}=0.93,\quad\lambda_{\rm E}=0.90. \tag{12}
$$
Here the argument of each operator is the function $d\mapsto e^{-td}$. Integration against the positive weights proves (2). The smaller bound works for mixtures, since individual coefficients are nonnegative. One may add arbitrary temperature-independent and quadratic angular backgrounds, or a nonnegative isotropic linear term. A neat feature of (11) is that a large quadratic background at the node cannot conceal a violation in the **fitted coefficient**.

For $B^*_\phi=C\cos^2(2\phi)$, $C>0$, the normalized left side of (2) is $\cos^2(20^\circ)<0.884$. Therefore
$$
 \max_{\phi=0,10,45}\frac{|B_\phi-B^*_\phi|}{C}
 \ge \frac{\lambda_D-\cos^2(20^\circ)}{2+\lambda_D}.
$$
This exceeds $0.015$ for L and $0.005$ for E or the mixed class. If the observed ratio $B_{10}/B_0$ equals the ideal one, the nodal coefficient must exceed $0.046 B_0$ for L or $0.016 B_0$ for the mixed class. The fitted angular template can impose a node by construction. These bounds call for unconstrained angular fits before a material-level rejection.

## 5. How slow would the bath have to be?

Let $R_{\rm bath}(0,T)$ denote the positive **antinodal contribution of (8)**, before adding residual or other channels. For fixed finite $r,\eta$, (10) shows that $K_T/T$ increases with $T$, tends to zero as $T\downarrow0$, and approaches $\pi/(r+d)$ as $T\to\infty$. For one mode the small-$T$ asymptote is $\pi c\eta h'(0) T^2/(r+d)^2$ by $h(z)\le h'(0)z$. Even for mixtures accumulating at arbitrarily long relaxation times, finiteness at some $T_0>0$ dominates $R_{\rm bath}/T$ below $T_0$. Dominated convergence then excludes a nonzero asymptotic linear slope under these fixed-bath assumptions. This is a mathematical limit in the normal-state model.

There is a finite-window alternative. For each mode and final angle put
$$
 X=\frac{c\eta T}{r+D},\qquad
 I_h(X)=\int_0^\infty e^{-u}h(Xu)\,du.
$$
A contribution is proportional to $T I_h(X)/(r+D)$. Call it slow at $T$ if $X>1$, equivalently if its relaxation energy $(r+D)/\eta$ is below $cT$. For either closure we claim that
$$
 \frac{2 I_h(2X)}{I_h(X)}>2.56\quad\text{for }0<X\le1. \tag{13}
$$

For $h_F$ the ratio without 2 is the mean of $\tanh(2z)/\tanh z=2/(1+\tanh^2z)$ under density proportional to $e^{-z/X}\tanh z$ on $z>0$. Increasing $X$ tilts this density by an increasing exponential and can only lower this mean. This monotonicity follows by integrating $(f(z)-f(w))(g(z)-g(w))$ over two independent draws for a decreasing function $f$ and increasing tilt $g$. Under the same densities, $I_P(X)/I_F(X)$ is the mean of $h_P(z)/\tanh z=1-h_P'(z)/2$, an increasing function by §4. Therefore the projected doubling ratio is at least the Fermi-energy one at the same $X$. For the latter it suffices to use $X=1$. With $y=e^{-u}$,
$$
 I_F(1)=\pi/2-1,\qquad
 I_F(2)=2\int_0^1\frac{dy}{1+y^4}-1>
 2\sum_{j=0}^{127}\frac{(-1)^j}{4j+1}-1>1.28\,I_F(1).
$$
The first inequality uses the positive geometric remainder, the second is rationally certified.

Every contribution has doubling ratio at least 2. Let $p$ be the fraction of the bath rate at $T$ from slow contributions, weighting both modes and final angles by their actual rates. If the total bath doubling ratio is at most $2+\epsilon$ then
$$
 p\ge 1-\epsilon/0.56 .
$$
At $\epsilon=0.10$ this gives $23/28$. The antinodal geometry certificate gives $D>0.098$ for all final angles. Consequently slow transfers at this initial angle also require $\eta T>0.098/c$, even at very small mass. This test is for the positive bath contribution. A difference of nodal and antinodal rates can have cancellations, so a doubling ratio for the contrast or a resistivity alone cannot be used here.

## 6. Finite proofs for continuous contours, thresholds and Laplace parameters

The accompanying file **verify_all.py** supplies the integer part of the proof. This section gives the reduction and error bounds so the calculation can be independently implemented. In addition to the elementary calculus and linear algebra used above, we use the usual Fubini, Tonelli, dominated convergence and Fourier series theorems in the settings specified. No fit, material parameter or physical closure is proved by running the code.

### 6.1 Shared enclosures

Divide $[0,2\pi]$ into $n$ equal cells, with centres $\theta_i=(2i+1)\pi/n$ and half-width $w=\pi/n$. Use $n=8192$ for (6) and $4096$ for (12) and detuning. The following arithmetic describes the bounds in the code.

* The scales are $S=10^{12}$ for angles, derivatives and distances and $U=10^6$ for weights. All divisions on scaled integer quantities in the geometry routines round down. The program checks $P<\pi S<P+1$ using $\pi=16\arctan(1/5)-4\arctan(1/239)$, which follows from the tangent addition formula and the first-quadrant branch. Each arctangent is bounded by its 16-term alternating sum and the next term. The scaled half-width $(P+n)\mathbin{//}n$ rounds $w$ up.
* For a supplied scaled argument, **cs** reduces by $k\pi/2$ with $|k|\le17$ and evaluates the exponential series through degree 18 on a reduced argument $|y|\le0.8$. The omitted tail in the complex Taylor formula with integral remainder is bounded by $0.8^{19}/19!<1/S$. Reduction error is at most $(17/2+1)/S$. In the backward recursion $v_j=1+iyv_{j+1}/j$, the two integer roundings per step cost at most $\sqrt2/S$ in norm. Their total amplification is at most $\sum_{j\ge0}0.8^j/j!<3$. Thus either returned component errs by less than $20/S$ at the supplied argument. Cell centre arguments err by at most $3/S$ before multiplication by four. The trigonometric components of **basis** therefore err by less than $40/S$. Direct fit cosines are safely enclosed within $100/S$.
* A cell's normalized mass multiplied by $n$ equals $1+\beta\cos(4\theta_i)\operatorname{sinc}(4w)$, with $\operatorname{sinc}(x)=\sin(x)/x$. Replacing the sinc by one costs at most $0.1(4w)^2/6<3/n^2$. Integer flooring and the trigonometric error are covered by the **weights** allowance $(2+\lfloor30U/n^2\rfloor)/U$ for the two stated meshes. The lower bounds are positive.

For the transfer coordinate, let $q_0$ denote the exact value at the cell centre and central $k_{40}$, and $u=\partial_{k_{40}}q$, $v=\partial_\theta q$ there. Write $\delta$ for the offset in $k_{40}$ and $s'$ for the angular offset. Uniformly in the boxes,

$$
 \begin{split}
 |q-q_0|&\le 8(0.003)+4w=:M,\\
 |q-q_0-u\delta-vs'|&\le3w^2+20(0.003)w=:N.
 \end{split}
$$

Indeed $|u|\le 2a<8$, $|\partial_\theta p|\le4$, $|\partial_\theta\partial_{k_{40}}p|\le5a<20$. For radius $\rho=a(k_{00}-k_{40}\cos4\theta)$ we have $\rho<3$, $|\rho'|<0.64$, $|\rho''|<2.54$. Thus $|p''|^2=(\rho''-\rho)^2+4(\rho')^2<36$. The contour is affine in $k_{40}$, giving the remainder shown. On a smooth branch both distances have Hessian norm at most one and gradient norm below five. Consequently if $g=\nabla D(q_0)$ the correct interval is enclosed by the range over the $k_{40}$ subinterval of

$$
 D(q_0)+g\cdot u\,\delta
 \ \pm\ \big[|g\cdot v|w+M^2/2+5N\big]. \tag{14}
$$

For E, near a seam where either component could cross zero use $D(q_0)\pm5M$ instead, by the Lipschitz bound including the seam. The code flags a seam when an absolute computed component is at most $M+10^{-7}$. The lower distance may always be clipped at zero.

For clarity, the extra $100000/S$ in **jets** dominates all numerical errors in (14). In units of $1/S$, the radius error is below 10, its derivative error below 30, component errors of $p,p',\partial_{k_{40}}p$ below 140, 200, 320 respectively. These follow by inserting the $40/S$ trigonometric bound into **point**, using $ak_{40}<0.16$ and $\rho<3$, and allowing one unit per floor. Thus component errors in $q_0,u,v$ are below 280, 640, 200. On a fixed branch each component of $g$ errs by less than $310/S$ and $D(q_0)$ by less than $3000/S$ by the gradient bound, the trigonometric estimate or the explicit E squares. With $|g_i|\le 4, |u_i|\le8, |v_i|\le4$, errors of the two dot products are each below $12000/S$ by the product rule for errors (including the cross products). Their multipliers in (14) are less than one. Floors in the rest of (14) and in **bound** lose less than $20/S$ in total, using the rounded-up width for nonnegative terms. This leaves slack in the stated padding. The same component bounds justify the seam test and fallback.

### 6.2 Sweeping all caps

A cell carrying positive sign in (6) contributes at least its lower mass when $u$ reaches its upper distance. Until then use zero. For a negative sign subtract its upper mass as soon as $u$ reaches its lower distance. Multiply the inequality by $100nU$ to work with integers. The offset interval for **bound** is the full $[-3000,3000]$ in millionths of inverse Å. Sorting these $4n$ events and testing every prefix proves nonnegativity for every threshold, including thresholds between events. Processing negative events first at ties is conservative. **min_after_loss** in the transcript is the smallest scaled running sum just after a negative event over the listed tests. Zero before the first event is allowed.

For fixed shapes and threshold the exact cap inequality is affine in $(\beta_H,\beta_L)$ because the mass is affine and the sets do not depend on $\beta$. The square $[-0.1,0.1]^2$ cut by the drift condition has the six vertices generated in **vertices** when the drift is $0.03$, or two endpoints when zero. Verification separately at these vertices covers the continuum. There are 48 signed sweeps across metrics, pairs and vertices. This proves (6) without a mesh in cutoff or an assumed derivative bound on $K$.

### 6.3 All exponential widths including singular limits

Use the same geometry bounds with six $k_{40}$ offset subintervals of width $0.001$ on each row, and test $\beta=\pm0.1$. For each metric and subinterval build a polynomial lower bound on the left side minus the right side of (12), multiplied by $100 n U$. Put $z=e^{-t/800}$. For a positive cell with upper distance $d_+$ use its lower mass and exponent $\lceil800d_+\rceil$. For a negative cell use its upper mass and exponent $\lfloor800d_-\rfloor$. Because $0\le z\le1$, the resulting polynomial $P_0(z)$ is a lower bound throughout. The code separately checks the positive sum of coefficients at one.

For $0\le z<1$ the coefficients of $P_0(z)/(1-z)^k$ are obtained by $k$ iterations of inclusive prefix sums, starting from the coefficient vector padded by zeros through index $16000$. This index is above all exponents (the code also indexes the vector directly). At each order verify that the last stored coefficient is nonnegative. Then the entire unstored tail at that order is nonnegative by induction, since it starts from this boundary value and adds nonnegative entries of the previous tail. As soon as all stored entries are nonnegative, the convergent power series is nonnegative and multiplying by $(1-z)^k$ proves the claim. All 144 tests terminate by order 65. Affinity covers the $\beta$ interval. This proves (12). **thermal_suite** also minimizes the lower distances at $0^\circ$ over the full unsplit offset intervals and both metrics for the bound used in §5.

### 6.4 Reproduction and controls

Run from the directory containing the verifier.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

Only Python standard-library integers and exact fractions enter the checks. No downloaded data, floating point, random seeds, subprocesses or parallel workers are used. The negative controls require failures for removing the cap allowance, permitting opposite $\beta$ extremes, moving the high comparison to the antinode, overstating a gain bound, claiming a full-box gap for 32/15b, raising the Laplace bound, raising the doubling bound, and shifting the enclosure of $\pi$. Failure of a sufficient certificate on a mutation is a regression check and by itself need not disprove the altered proposition.

## 7. Interpretation and remaining gap

The new restrictions here are the continuum cap comparison with explicit Tl2201 parameter boxes, the fitted-coefficient test via a positive temperature projection and a contour certificate, and the finite-window bound on slow weight. Prior work already connects the loss anisotropy to $T_c$, introduces [an anisotropic marginal self-energy](https://arxiv.org/abs/1202.4820), and explores [renormalized Hubbard scattering](https://arxiv.org/abs/0805.3489) and [spin-mediated umklapp](https://arxiv.org/abs/2211.03083). A flow of a many-body vertex or an umklapp selection rule need not give (5) or (8). None is excluded as a general mechanism by these tests.

A discriminating measurement would fit the interlayer sweeps at several temperatures per crystal with freedom beyond the fourth angular harmonic. One can then form $U_H,V_L$ and (11) with their joint uncertainties and independently check the assumed $\beta$ drift. A discrepancy could arise in the angular inversion, the bath, or the collision closure. The bounds alone cannot choose among them. They give no microscopic derivation of the changing interaction strength, no demonstration that the quadratic term comes from a particular process, and no fit of raw magnetoresistance. **Which process actually causes the pattern and its disappearance remains open.**
