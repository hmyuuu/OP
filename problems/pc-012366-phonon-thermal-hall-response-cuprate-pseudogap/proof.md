# Can ordinary scattering switch off the phonon Hall effect in Nd-LSCO?

**Physics Commons PC-12366 · Partial Result**

## 1. Question and scope

Can changing *only the ordinary scattering* turn off a phonon Hall effect with a definite sign, even if the magnetic scatterer is identical in both samples? The inference from an essentially null signal above the pseudogap endpoint to a vanishing microscopic chiral coupling depends on the answer.

Here is one mechanism. Scattering between two populations skews in the opposite direction to scattering within each population. The net odd collision operator acts only on **relative drift**. A temperature gradient drives both populations equally. A difference in relaxation rates converts this common drive into relative drift and also converts the deflected relative drift back into measurable heat current. This gives two factors of the rate imbalance. Equalizing the rates eliminates the Hall current without turning off skew scattering. No oppositely signed eigenvalues of the skew coefficient are needed.

The results below comprise a sharp transport bound, an explicit unitary scattering realization, a finite-field test using the two longitudinal curves, and a quantitative limit on that explanation. The test uses the normal-state, in-plane-field, c-axis-current geometry of Nd-LSCO. The model explains a possible *switch*, conditional on ordinary scattering data. It neither identifies the actual scattering center nor derives its coupling or the critical doping from cuprate electronic structure.

### Conventions and experimental input

Use the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012366/) and [the c-axis experiment, arXiv:2003.00111, Methods and Extended Data Figs. 3, 5, 6](https://arxiv.org/pdf/2003.00111#page=27). In particular the authors restrict the main c-axis Hall plots to temperatures above the respective superconducting transitions, 15 K and 11 K. There are no measured 10 K normal-state Hall points for the 0.21 sample in the comparison here. We use the following notation at fixed temperature and positive applied field.

| Symbol | Meaning |
|---|---|
| $L,Y$ | $\kappa_{zz}$ at $p=0.21,0.24$ respectively |
| $H$ | Magnitude with sign reversed, $-\kappa_{zy}$ at 0.21, positive for the reported negative effect |
| $B$ | Signed field in tesla |
| $Z=L+iH$ | Complex representation of the modeled response in an oriented two-dimensional transport plane |

Conductivities in formulas are in $\mathrm{W\,m^{-1}K^{-1}}$. Rates in the reduced transport equation are divided by the common thermal drive weight, so have units of **inverse conductivity**. In ordered longitudinal and transverse coordinates let $J e_1=e_2,\ J e_2=-e_1$. Then $L I+H J$ has entry $12=-H$. We choose the field orientation and the labeling of the ordered plane to compare this entry with the experimental negative Hall convention. Reversing the microscopic handedness reverses the fitted sign. The sign is an input to this example.

We assume incoherent populations, an isotropic first angular harmonic in this plane, a common heat drive and readout at the two dopings, and a closed linearized transport equation. We approximate the published c-axis longitudinal and transverse coefficients by their phonon tensor values. The experiment uses an independently determined transverse longitudinal conductivity in converting the temperature gradient. In the isotropic model a transverse open boundary changes the longitudinal coefficient by $H^2/L$, of relative order $3\times10^{-5}$ near the peak. Electronic heat, anisotropy, contact and sample normalization errors need separate consideration in the real material. In particular the paper estimates phonon in-plane to c-axis ratios of about 1.2 and 1.3 at 25 K. The isotropic reduction is a testable approximation. We do not subtract an in-plane electronic Hall current from a different sample.

## 2. When a large drop does and does not require new chirality

Take a finite-dimensional real population space. Symmetric positive definite $M$ relaxes the first harmonic, $K=K^t\succeq0$ is the coefficient of its directional rotation at positive field, and $b$ is the heat drive. An odd contribution $-K\otimes J$ is antisymmetric in the full real equation. Using $J=i$ gives

$$
 Z=b^t(M-iK)^{-1}b,\qquad
 H=w^t A(I+A^2)^{-1}w,\quad
 A=M^{-1/2}KM^{-1/2},\quad w=M^{-1/2}b.                 \tag{1}
$$

Factor out $M^{1/2}$ and multiply by $I+iA$ to get (1). The real part is $w^t(I+A^2)^{-1}w$. By diagonalization $H\ge0$ and

$$
 H=0 \quad\Longleftrightarrow\quad KM^{-1}b=0.             \tag{2}
$$

This is a condition on the populated drift. A fixed nonzero $K$ is compatible with an exact zero.

**Commuting case.** Suppose $M_{\rm in},M_{\rm out},K$ commute pairwise, $K,b$ stay fixed and $M_{\rm in}\preceq M_{\rm out}\preceq R M_{\rm in}$, $R\ge1$. Here in and out refer to the inside and outside of the pseudogap. In a common orthonormal eigenbasis every Hall term is $b_j^2 k_j/(m_j^2+k_j^2)$. Hence $H_{\rm out}\ge H_{\rm in}/R^2$ even at finite field. As an illustration at the first 15 T marker, $T\simeq16.768$ K, take the interpolated 0.24 control and allow each measured $\kappa_{zy}/T$ an independent absolute correction of $0.01$ in $\mathrm{mW\,m^{-1}K^{-2}}$. Then $R^2$ must exceed 73 (central digitization gives a lower bound about 75.11). This follows by taking the inside magnitude minus the correction divided by the outside magnitude plus the correction. This is a conditional sensitivity test. That correction is not a measured bound on every systematic error.

**Sharp noncommuting result for the slope.** Whiten by $M_{\rm in}$ and normalize the transformed drive to a unit vector $u$. Let $P$ be the inverse of the whitened outside even matrix, $aI\preceq P\preceq I$, $a=1/R$. Write $K$ here for the whitened skew coefficient multiplying a small field parameter. If $0\preceq K\preceq kI$, define $q=u^tKu$, $r=u^tPu$. The outside Hall slope, normalized by the inside zero-field longitudinal coefficient, obeys

$$
 q'=u^tPKPu\ \ge\
 \left[r\sqrt q-\sqrt{(1-r)(r-a)(k-q)}\right]_+^2 .        \tag{3}
$$

The slopes follow by differentiating (1) at zero. Put $Pu=ru+v$ with $v\perp u$. Positivity of $(I-P)(P-aI)$ gives $\|v\|^2\le(1-r)(r-a)$. Also $\|(I-uu^t)Ku\|^2\le kq-q^2$ by $K^2\preceq kK$. Apply Cauchy-Schwarz to $K^{1/2}u,K^{1/2}Pu$ and use these two bounds. The case $q=0$ is immediate. For equality in two dimensions set $u=e_1$, $P_{11}=r,P_{22}=1+a-r,P_{12}=P_{21}=s$ and $K=zz^t$ with $z=(\sqrt q,-\sqrt{k-q})$. Take $s$ to be the smaller of $\sqrt{(1-r)(r-a)}$ and $r\sqrt{q/(k-q)}$ when $q<k$, and zero when $q=k$. Both matrix inequalities for $P$ follow from the diagonal entries and determinants. Thus (3) is sharp. The equality construction in the zero regime also gives zero at finite field by (2). This is why a scalar lifetime argument cannot in general be applied mode by mode after the collision eigenvectors change.

### A finite-field identity for selective relaxation

Let an outside reference $M_0$ be dark in the sense of (2). At the same field lower a single ordinary rate so $M=M_0-\lambda aa^t\succ0$, with a real vector $a$ and $\lambda>0$. Put $N=(M_0-iK)^{-1}$, $Y=b^tNb$, $c=a^tNb$ and $z=a^tNa$. By (2), $Nb=M_0^{-1}b$ is real. Multiplying the updated matrix by $N+\lambda Naa^tN/(1-\lambda z)$ gives the identity, so

$$
 Z-Y=\frac{\lambda c^2}{1-\lambda z},\qquad
 \frac{H}{(L-Y)^2+H^2}=\frac{\Im z}{c^2}\quad(c\ne0).       \tag{4}
$$

The denominator cannot vanish since both complex matrices have positive definite real part. If $c=0$ there is no response change. The imaginary part in (4) is nonnegative by (1) with drive $a$. For a fixed reference, the second relation describes a circle through the reference point whenever $\Im z>0$. A weak rate change produces $L-Y=\lambda c^2+O(\lambda^2)$ and $H=\lambda^2 c^2\Im z+O(\lambda^3)$. Thus a rate splitting proportional to $(p^*-p)^\beta$ gives a $2\beta$ Hall onset for a smooth dark reference with nonvanishing prefactor. This is a conditional exponent prediction. Two dopings cannot establish it.

## 3. Microscopic on-shell example giving (4)

The following scattering law realizes a relative-drift vertex without inserting a signed probability by hand. Treat one elastic shell, or a set of shells with a common reduced transport matrix. Two distinguishable populations $a=\pm1$ have equal weights and speeds. They could represent distinct momentum pockets. Assume loss of inter-population coherence between events. Within an event we retain amplitude interference. Directions $n$ have normalized uniform measure on the sphere, with counting measure on populations.

Use unit population vectors $u=(1,1)^t/\sqrt2$ and $v=(1,-1)^t/\sqrt2$. The field-dependent single-center scattering matrix $U$ acts as follows.

* On the constant angular function with population $u$ it acts as $i$.
* On the three orthonormal functions $v\sqrt3\, n_j$ it acts as $iR$, with $R$ a real proper rotation.
* On the orthogonal complement it acts as the identity.

This is unitary. The scalar and vector channels have equal phase at $R=I$. The magnetic coupling is an axial rotation in the vector channel. We specify it by an elastic scattering matrix at the energy of interest, without assuming a particular microscopic ion. For a center oriented along one of the three coordinate axes $\ell$, use the right-handed rotation around that axis with

$$
 t=B_\ell/B_0,\qquad \sin\phi=2t/(1+t^2),\qquad
 \cos\phi=\eta(1-t^2)/(1+t^2),\quad\eta=\pm1.              \tag{5}
$$

Both types are reciprocal at zero field. The transverse eigenphases of the $\eta=+1$ rotation are shifted by $\pm 2\arctan t$, equivalently a Cayley transform of an axial antisymmetric generator. The other type has the supplementary angle. Take independent uniform axes and types. This choice makes the even average particularly simple. $R(-B)=R(B)^t$ gives reciprocity with reversed velocities. For $B$ along axis 3 the average is $\overline R=I/3+sJ/3$, $s=2(B/B_0)/(1+(B/B_0)^2)$, extending $J$ by zero on axis 3.

For outgoing $(a,m)$ and incoming $(b,n)$ the kernel of $U-I$ is

$$
 F_{ab}(m,n)=\tfrac12[(i-1)+3ab\,m^t(iR-I)n].
$$

Assume independent centers with elastic gain kernel $\nu\overline{|F|^2}$ and loss equal to its integrated outgoing rate. This linear kinetic assumption uses flux-normalized states. $\nu$ includes center density, flux factors and division by the thermal drive weight. Probabilities are nonnegative. For a unit vector $n$, $\|(iR-I)n\|^2=2$. Using $\int m m^t=I/3$ and summing both populations gives integrated loss $4\nu$ and the same integrated gain on constants, conserving energy on the shell.

In the first harmonic only the interference term
$3ab\,m^t(I+R)n/2$ contributes to gain. The two squares are even in $n$. Integrating against $n^t f_b$ gives $(ab/2)m^t(I+R)f_b$. Therefore this harmonic is closed and on the ordered plane the collision operator, including independent nonnegative isotropizing rates $\gamma_a$, is

$$
 D-Gvv^t,\quad D_{aa}=4\nu+\gamma_a,\quad
 G=g+ik,\qquad g=4\nu/3,\quad k=\nu s/3.                   \tag{6}
$$

Indeed $(ab/2)_{ab}=vv^t$. The loss and the even interference are both essential. The real part is at least $(4\nu-g)I$. The coefficient $K=kvv^t$ has one positive and one zero eigenvalue at positive field. An arbitrary rate scale can be restored by multiplying the whole reduced matrix by the unnormalized thermal weight. No ballistic, intrinsic Berry or side-jump currents are included.

The first harmonic points in the same direction for both populations under a heat drive, so use $b=u$ in (1). Equal rates give exact darkness. The minus sign between amplitudes in the vector population channel is crucial. The opposite handedness in (5) would give the opposite measured effect while respecting unitarity and reciprocity. There is no symmetry argument here for choosing the observed sign.

## 4. From two longitudinal conductivities to a Hall curve

Set $\tau_a=D_{aa}^{-1}$, $x=(\tau_1+\tau_2)/2$ and $h=(\tau_1-\tau_2)/2$. These $\tau$ are in conductivity units. Direct inversion of (6) gives

$$
 Z=x+\frac{G h^2}{1-Gx},\qquad
 H=\frac{k h^2}{(1-gx)^2+(kx)^2}.                          \tag{7}
$$

Indeed $u^tD^{-1}u=v^tD^{-1}v=x$ and $u^tD^{-1}v=h$. The vanishing for $h=0$ is quadratic. Ordinary perturbations that split the two rates in *either* direction should revive the same sign. A perturbation shifting both equally from equality should have no effect on $H$.

**Selective scattering hypothesis.** At each $(T,|B|)$ take $(\tau_1,\tau_2)=(Y,Y)$ outside and $(Y+2h,Y)$ inside, $h>0$. The more metallic state adds ordinary scattering to just the first population. The condition of equal rates outside is an assumption about the two populations. It could follow from a symmetry exchanging them in the reference phase. It does not follow from the measured scalar $Y$. We assume the same $G$ in both samples. Subtract $Y$ in (7) and invert to obtain

$$
 \frac{1}{Z-Y}=\frac1h-\frac{G}{1-GY}, \qquad
 A+iC=\frac{G}{1-GY},\qquad C=\frac{k}{(1-gY)^2+(kY)^2}.     \tag{8}
$$

This is (4) with the strength of the ordinary scattering change eliminated. In contrast to a single-channel Hall resistivity, it is the inverse of a **difference of conductivities** that occurs. Let $d=L-Y>0$. Then

$$
 H=C(d^2+H^2),\qquad
 H_{\rm mod}=\frac{2Cd^2}{1+\sqrt{1-4C^2d^2}},\qquad
 h=\left[\frac{d}{d^2+H_{\rm mod}^2}+A\right]^{-1}.           \tag{9}
$$

The smaller root is continuous at $k=0$ and has $H_{\rm mod}<d$. The physical parameters here also impose $x\le1/(3g)$ and $k\le g/4$, so $|\Im(Z-Y)|/\Re(Z-Y)=Ch/(1-Ah)<1$ for this branch of positive rates. For example $|G|Y\le\sqrt{17}/12$, $|G|h\le\sqrt{17}/24$, and hence $|G h/(1-GY)|<1/2$. Thus (9) is exact and physical whenever the recovered positive rates obey (6). It uses the measured $L$ itself, including even changes from skew scattering.

The fit below uses the phenomenological sample-independent constants

$$
 B_0=30\,{\rm T},\qquad \nu=0.01725\,{\rm m\,K\,W^{-1}}.
$$

These are round calibration choices from inspecting the low-temperature Hall amplitudes and field ratios. For scale, around 20–32 K the left side of (4) is about $0.0048$–$0.0050$ at 15 T and $0.0036$–$0.0038$ at 10 T. Formula (5) with this $B_0$ gives $s(15)=4/5$ and $s(10)=3/5$. The chosen $\nu$ gives $g=0.023$, $k(15)=0.0046$, $k(10)=0.00345$ before the denominator correction in (8). At a given field the temperature dependence now comes solely from $L$ and $Y$. There is no fitted Hall amplitude per temperature or doping. There are two longitudinal inputs per compared temperature and field, and the two global parameters were selected using the same data being described. Constancy of a rate **divided by thermal weight** is a phenomenological hypothesis, not implied by a temperature-independent microscopic Hamiltonian.

For all 29 comparisons, (9) passes the independent checks $h>0$, $Y+2h<1/(4\nu)$ and

$$
 M_{\rm in}\preceq M_{\rm out}\prec 4.2 M_{\rm in},
 \qquad M=D-gvv^t .                                        \tag{10}
$$

To see the check, $M_{\rm out}-M_{\rm in}$ has just one positive diagonal element. In $R M_{\rm in}-M_{\rm out}$ the off-diagonal entry is $w=(R-1)g/2$ and the diagonal entries are $R/(Y+2h)-1/Y-w$ and $(R-1)/Y-w$. The verifier proves positivity of the first and of the determinant using an upper bound for $h$. Thus the contrast sufficient here is well below the commuting requirement of §2. The ordinary and skew matrices inside fail to commute. The reference darkness also has finite tolerance. At fixed reference mean $x=Y$ a half-splitting $|h_{\rm out}|\le0.14$ in conductivity units gives $H_{\rm out}/T<0.01$ in $\mathrm{mW\,m^{-1}K^{-2}}$ throughout the compared grid by (7). This last calculation holds the *bare mean* fixed, and does not refit the reference longitudinal conductivity.

## 5. Reproducible comparison

### Data lineage and uncertainties

All inputs are digitizations of the vector markers in [arXiv:2003.00111v2, p. 27, Extended Data Fig. 6](https://arxiv.org/pdf/2003.00111v2#page=27), not unrounded laboratory data. The verifier contains the necessary coordinates. A way to reproduce them from the public PDF is to decompress the page drawing stream (object 363 in the copy inspected), select the circular filled paths by panel and color, and take the first move-to pair $(X,V)$ at the bottom of each circle. In panels b,c take red for 15 T and teal for 10 T. In e,f take red for 15 T and purple for 10 T. The purple longitudinal series is zero field and is excluded. Exclude legend glyphs. The following affine approximations in PDF points specify the exact numerical convention of the verifier.

| Panel | Quantity | $X_0$ | Width $w$ | $V_0$ | Scale $s_V$ | Radius $\rho$ |
|---|---|---:|---:|---:|---:|---:|
| b | inside longitudinal | 257.1876 | 119.7458 | 593.4372 | 25.1295 | 1.1311 |
| c | outside longitudinal | 407.1692 | 119.8086 | 594.4023 | 43.7643 | 1.13175 |
| e | inside signed Hall divided by $TB$ | 257.0093 | 119.8086 | 562.2536 | 1067.425 | 1.13175 |
| f | outside signed Hall divided by $TB$ | 413.7839 | 119.8087 | 562.5073 | 1067.42 | 1.13175 |

Compute $T=100(X-X_0)/w$ and the ordinate $(V+\rho-V_0)/s_V$. The lower panels use milliwatts, kelvin squared, metres and tesla. Multiply e by $-TB/1000$ to get $H$. Multiply f by $B$ to get the signed control per kelvin in milliwatt units. Pair each e temperature with the corresponding b marker (within 0.001 K). Use piecewise linear interpolation in the c and f ordinates to that e temperature. The embedded b data cover all e markers. The c and f arrays begin with the point needed to bracket the first e temperature and retain the remaining markers. The last three 10 T inside markers have no same-field c bracket. They are shown separately and never extrapolated in the paired test.

The marked 0.24 control in f fluctuates about zero. Some digitized values of $\kappa_{zy}/T$ reach positive values near $0.03$ in milliwatt units, larger than a literal uniform 0.01 cutoff. We therefore show the control values, do not impose a 100-fold suppression at every temperature, and do not fit their individual fluctuations. A zero **phonon** reference is the hypothesis tested. A positive electronic contribution, calibration error, or an actual nonzero phonon reference would affect the interpretation. The experimental paper discusses electrical anisotropy and the Wiedemann–Franz estimate in Methods and Extended Data Fig. 5. We assume the inside Hall data are dominated by phonons. We do not use the Wiedemann–Franz law as a rigorous finite-temperature bound.

### Size, temperature and field dependence

Selected rows below use positive magnitudes in $\mathrm{mW\,m^{-1}K^{-1}}$. The signed model value is negative. Full results including controls are in [verification_output.txt](verification_output.txt).

| $B$ (T) | $T$ (K) | $L$ | $Y$ | Observed | Eq. (9) |
|---:|---:|---:|---:|---:|---:|
|15|16.768|2.8421|1.1453|14.797|13.972|
|15|19.879|2.9502|1.2383|14.101|14.283|
|10|19.884|2.9023|1.2175|10.433|10.366|
|15|32.255|2.9395|1.4162|11.243|11.404|
|10|32.235|2.9087|1.4011|8.375|8.372|
|15|42.499|2.7793|1.4824|8.765|8.293|
|10|42.493|2.7601|1.4714|6.510|6.138|
|15|62.903|2.5429|1.5997|5.265|4.411|
|15|93.366|2.3385|1.8942|3.490|0.992|

Across **all 16 paired points below 43 K** the maximum absolute relative residual is 5.724% rounded up. Across all 20 below 53 K it is below 10.24%. The windows summarize the residuals after inspection. They are not predefined statistical cutoffs. Varying both $\nu$ and $B_0$ independently by up to 5% keeps the first maximum below 14.21%. For this last bound take opposite corners in $\nu,B_0$. In this range $s$ increases with $B/B_0$, $C$ increases separately with $k,g$ because $kY<1-gY$, and the small root increases with $C$. For perspective, a single channel with arbitrary ordinary rate and fixed reduced skew at 15 T cannot even achieve 23% relative accuracy at both 16.768 and 42.499 K. Its inferred $k=H/(L^2+H^2)$ is increasing for $H<L$. Substituting $0.77H$ at the first point gives a larger $k$ than $1.23H$ at the second. This comparison concerns a particular scalar model with no spectator.

**Holding the even rates fixed between fields.** As a separate check, use only the 15 T longitudinal data, interpolating the paired inside $L$ and the outside c curve to each of the 16 inside 10 T temperatures. Find $h$ by (9) at 15 T. Keep $h,Y$ fixed and use $Z_{10}=Y+(1/h-A_{10}-iC_{10})^{-1}$. The maximum Hall residual for the eight points below 43 K is below 4.44%. This uses the same globally calibrated field scale. It is not independent validation. Moreover the modeled inside longitudinal change is less than $0.0002$ in conductivity units, while the interpolated comparison shows a maximum of about 1.813%. So the field-independent ordinary-rate version misses the longitudinal field effect. The paired test allows even rates to vary with field.

### An obstruction at higher temperature

At 93.366 K and 15 T the model undershoots the Hall magnitude by 71.56%. The following test shows that merely recalibrating constants in this family cannot fix the whole interval. Allow an arbitrary nonnegative, Hall-free background $S(T)$ identical at both dopings. The active reference is $y=Y-S>0$ and $d=L-Y$ is unchanged. Allow $g,k$ to depend on temperature while keeping $0<k\le g/4$ and $\tau_1=y+2h\le1/(3g)$, as required by (6). They remain common to both dopings at each temperature. Write $C_i=H_i/(d_i^2+H_i^2)$ at two temperatures, cooler 1 and hotter 2, at the same field.

**Proposition.** If $g_2\le g_1$ and $Y_2<5d_1$, then

$$
 \frac{C_2}{C_1}\ \le\
 \frac{k_2}{k_1}\left(1-\frac{Y_2}{5d_1}\right)^{-2}.          \tag{11}
$$

**Proof.** From (7), with $x=y+h$,

$$
 d=h+h^2\Re\frac{G}{1-Gx}
 \le h+\frac{gh^2}{1-gx}
 =\frac{h}{1-gh/(1-gy)}.
$$

The inequality follows by writing the real part as
$[g(1-gx)-k^2x]/[(1-gx)^2+(kx)^2]$. Since $gh\le(1-3gy)/6$, we have $gh/(1-gy)\le1/6$ and $d\le1/(5g)$. The denominator $(1-gy)^2+(ky)^2$ in (8) is at most one because $0\le gy\le1/3$ and $k\le g/4$. Hence $C_1\ge k_1$. At the hotter point $g_2 y_2\le Y_2/(5d_1)$, giving (11). This proof also works when the positive skew coefficient is reduced by partial cancellation of the two microscopic handednesses at fixed even scattering.

At 15 T take the markers near 19.879 and 93.366 K. Independently perturb each $L_i,Y_i$ by up to 1% and each inside $H_i/T$ by up to $0.01\ \mathrm{mW\,m^{-1}K^{-2}}$. These are specified stress tests, not confidence intervals. To lower bound $C_2/C_1$, decrease $H_2$, increase $d_2$, increase $H_1$ and decrease $d_1$. This works since throughout the boxes $0<H_i<d_i$. To upper bound the factor on the right of (11), maximize $Y_2$ and minimize $d_1$. The rational calculations yield

$$
 C_2/C_1>2.09,\qquad
 (1-Y_2/(5d_1))^{-2}<1.70.
$$

Thus if $g$ does not increase, $k$ must grow by a factor **greater than 1.23** in these boxes (the tighter numerical bound is about 1.25). In particular the constant reduced-rate model fails, even with a common spectator. This also excludes a fixed scattering rate divided by a nondecreasing heat weight in this one active pair. It does not exclude multiple independently weighted shells, a doping-dependent spectator, a separate transverse current, larger data errors, or a change in rate selectivity. Because the difference $L-Y$ becomes small, independent normalization of the two crystals matters especially at the hotter point.

**Minimum extra Hall signal.** Suppose both $k$ and $g$ are nonincreasing between the two markers and allow an additive Hall current of the same sign at either temperature, leaving $d_i$ unchanged. Denote the pair's part by $0\le H_i^{\rm pair}\le H_i$. Apply (11) to the pair. At point 1 the inferred $C_1^{\rm pair}\le C_1$ by monotonicity. At point 2,

$$
 \frac{H_2^{\rm pair}}{H_2}
 \le\frac{C_2^{\rm pair}}{C_2}
 \le \frac{C_1}{C_2}\left(1-\frac{Y_2}{5d_1}\right)^{-2}.
$$

The first inequality follows by comparing the denominators $d_2^2+(H_2^{\rm pair})^2$ and $d_2^2+H_2^2$. The zero-skew case follows directly. Thus at least **55%** of the hot Hall magnitude on the central digitization must come from outside that pair, or at least **20%** even over the specified boxes, using the unrounded bounds. This corollary assumes additivity in conductivity and no new longitudinal contrast from the additional source.

## 6. What this resolves and how to distinguish it

The calculation isolates a way for the *same* magnetic collision law to produce a large negative signal inside the pseudogap and exactly zero outside it. The new element is the coupling of opposite population parities to different partial waves, combined with a selective ordinary relaxation change. The observed longitudinal change supplies the scale of that change. The unitary example realizes a specific off-diagonal gain operator. It is not enough to multiply an unchanged scalar skew rate by a shorter mean free time. The high-temperature obstruction also tells us where this particular explanation needs additional physics.

This distinction matters for comparisons with the [universal lattice proposal](https://arxiv.org/abs/2404.02863), [Boltzmann skew transport](https://arxiv.org/abs/2207.02240), [resonant skew scattering](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.106.144111) and [dynamical-defect side jump](https://arxiv.org/abs/2201.11681). We derive no bound on a side jump or on a Berry-curvature current. Related public submissions [#11925](https://github.com/OpenRSI-Foundation/physics-commons/issues/11925), [#9930](https://github.com/OpenRSI-Foundation/physics-commons/issues/9930) and [#14662](https://github.com/OpenRSI-Foundation/physics-commons/issues/14662) discuss spin-coupling constraints, defect scattering, and estimates using scalar longitudinal ratios. The result here tests the additional assumption behind using such ratios to infer a microscopic vertex jump. None of these submissions is used as a theorem.

A discriminating experiment would measure both longitudinal and transverse conductivities at fixed field and temperature through a series of small ordinary scattering changes. If a single population-selective relaxation change with a fixed reference is responsible, Eq. (4) predicts the same inverse-difference imaginary part throughout that series. In particular, starting at equal rates the Hall signal should return quadratically with the same sign for opposite splittings, and remain zero for a purely common rate change. One must test that the perturbation does not itself change the scatterers or the drive. An independent test would determine polarization-resolved attenuation and inter-population conversion. Equation (10) and the reconstructed rates give targets for such measurements.

**Open gaps.** No independent microscopic calculation establishes the two populations, the phase shifts, the handedness, their energy dependence, or the equalization mechanism at the actual pseudogap endpoint. An on-shell unitary matrix does not establish a causal frequency-dependent local Hamiltonian with these parameters. In particular we have not established whether short-range antiferromagnetism produces this scattering, whether ordinary electron scattering restores equal rates, or whether a different mechanism dominates. The high-temperature and longitudinal discrepancies are explicit. The model does not derive the electronic subtraction in the in-plane geometry, a sample-dependent planar signal such as that in [the Eu-LSCO experiment](https://arxiv.org/abs/2310.07696), or the detailed doping profile. With the axis average in (5) the field-induced axial vector is along a field applied on a principal axis. A parallel heat drive then has no transverse deflection. The planar observation requires additional symmetry breaking or other physics. These are reasons to classify this as a partial result.

### Dependencies and verification boundary

The proof uses elementary finite-dimensional real symmetric diagonalization (including simultaneous diagonalization of commuting symmetric matrices), positive square roots of positive matrices, Cauchy-Schwarz, and elementary differentiation. The sphere moment used in §3 follows from rotational invariance and trace one. The rank-one inversion is verified in §2. All kinetic and data assumptions are stated above. The experimental inputs are external.

[verify_all.py](verify_all.py) uses rational arithmetic. For the kernel check, the six signed coordinate directions with weight 1/6 have exactly the spherical moments through degree three by inversion and permutation symmetry. These suffice for integrated loss, gain on a first harmonic, and the orthonormal channel functions. The script constructs the 12-state scattering matrices including the identity, checks unitarity, sums nonnegative rates, checks reversed-field reciprocity and compares every first-harmonic coefficient with (6). Additional checks use a direct complex two-by-two inverse on rational test cases, equality witnesses for (3), and integer square-root enclosures of the small root in (9). In the 15 T to 10 T transfer, the real part of the inverse difference is bounded at the two root endpoints. It exceeds the positive imaginary magnitude, so both predicted parts have extrema at endpoints. Printed values are rounded only after the checks.

The ten negative controls alter the rotation norm, handedness, type average, population parity, inverse correction, longitudinal difference, field law, marker centering, field conversion and obstruction factor. Each must fail at a designated check. The last one deliberately weakens a bound until it no longer certifies the numerical separation. The program certifies arithmetic on the given digitization and model examples. It does not certify the transcription against a remote file, actual experimental uncertainties, continuous physics outside the proved assumptions, priority or material identification.
