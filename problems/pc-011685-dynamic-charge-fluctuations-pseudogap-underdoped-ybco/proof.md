# Can the broad charge mode open the YBCO pseudogap by direct scattering?

**PC-11685 · Partial Result**

## 1. Question, result and evidence

Consider cooling a specified normal-state electronic patch of underdoped
$\mathrm{YBa_2Cu_3O_{7-\delta}}$ through $T^*(p)$. Could the broad finite-energy
charge response directly *increase* the electronic damping at zero energy or
deplete low-energy spectral weight? The distinction matters. A softening
mode can shift self-energy weight towards zero while its thermal population
falls.

I give two tests for the direct, additive, single-fluctuation exchange
mechanism. Both allow arbitrary momentum selectivity of the coupling.

* With energy-resolved charge spectra, a sharp bound controls the fractional
  increase in damping at an imaginary frequency using only the charge
  intensity ratio and a weighted measure of the intensity removed from the
  hot spectrum. It gives a necessary condition for a specified electronic
  depletion, without a cutoff on the mode energy.
* With only momentum widths, a more restrictive damped-mode model gives
  a sharp softening threshold at zero electronic energy. In an explicit
  reading of the UD81 film's central widths, the charge contribution to
  zero-energy damping must **decrease** from 200 K to 175 K and from 200 K
  to 140 K if it is initially positive. Allowing the plotted width
  uncertainties can reverse this conclusion. Additional finite-energy
  bounds below do not require taking a zero-width limit.

These are conditional restrictions on a mechanism. They leave open the
actual sign and size of the contribution in YBCO.

### Empirical inputs and distinctions

1. [The 2019 scattering study, including supplementary material](https://arxiv.org/pdf/1809.04949)
   identifies UD81 as a YBCO film at $p\simeq0.14$. Figure S1B labels
   $T_c=81$ K and a **resistive** $T^*=180$ K. The latter uses deviation
   from a high-temperature linear resistance. Figure S6 separates a
   broad peak (BP) and a narrow peak (NP) on that film. The broad signal
   already exists above 180 K. The NP onset label near 180 K does not
   date the onset of the BP. Figure S11's energy fits for UD60 and OP90
   concern Nd-based films. I use neither as UD81 energies.
2. [The high-temperature charge-order review](https://arxiv.org/abs/2106.00731)
   describes short-range charge correlations above the pseudogap.
   [The 2023 RIXS study](https://doi.org/10.1038/s41467-023-42961-5),
   Eqs. (1)–(2), Figs. 2–4 and Discussion, reports a low-temperature
   characteristic energy around 25 meV for $p\simeq0.06$ YBCO, a
   minimum near $0.19$, and a finite mode around 18 meV at $p\simeq0.22$
   in Ca-substituted material outside the pseudogap. Its global
   temperature fit is for $p\simeq0.185$. Its underdoped energy trend
   resembles $k_BT^*(p)$. Neither a curve of low-temperature energies
   against doping nor the presence of a mode determines its change
   across $T^*$ at fixed doping. The paper's axial-minus-diagonal signal
   need not be the total positive charge spectrum at the axial momentum.
3. [The Y124 coincidence study](https://doi.org/10.1038/s41467-025-58870-8)
   concerns quasielastic order in $\mathrm{YBa_2Cu_4O_8}$. It cannot
   supply the missing UD81 dynamic spectrum or the electronic intervention.
   For a related lowest-order scattering calculation see
   [the fluctuating CDW model, Eq. (2)](https://arxiv.org/pdf/1610.05037).
   I use the exchange approximation below as a hypothesis.

The proposed contribution is the comparison inequalities, their sharpness
and the same-film tests. The empirical observations and the propagator
form are prior work. No priority claim rests on a literature search.

## 2. Model and electronic observable

Let $T_h>T_c'$ denote the hot and cold temperatures. In model formulas the
indices $h,c$ refer to these two states, with $\theta_h=k_BT_h$ and
$\theta_c=k_BT_c'$. The prime distinguishes the cold endpoint from the
superconducting transition. Frequencies are
energies measured from the appropriate chemical potential for electrons.
Assume the following at fixed doping and external momentum $k$.

* A scalar normal Green function has spectral measure $A_j(d\epsilon)$ of
  mass one, $G_j(z)=\int A_j(d\epsilon)/(z-\epsilon)$ for $\Im z>0$.
  Write $G_j^{-1}=z-\xi_j-\Sigma_{0j}-\Sigma_{Qj}$ with real $\xi_j$.
  Each retarded self-energy has nonpositive imaginary part. The term $Q$
  is the broad dynamic charge channel. The rest, including any narrow
  component, must be accounted for separately.
* The internal electronic line is a fixed positive normalized measure
  $P_q(dE)$. The nonnegative measure $d\mu(q)$ includes squared vertices,
  phase space, and sums over modes or bands. It too is fixed on cooling.
  The vertex factor here is independent of transferred energy, or has
  already been included in the charge spectra being bounded. There is
  no restriction to a particular dispersion or hot spot. This hypothesis
  freezes changes to the internal line and vertex. It excludes uncontrolled
  feedback, anomalous order and interference in this self-energy term.
* At each $q$, $B_j(d\Omega)$ is a positive dissipative charge measure
  on $\Omega>0$, in a convention with positive loss. Assume equilibrium
  detailed balance and reciprocal spectra for opposite momenta. The sum
  of the energy-loss and energy-gain measures folded to positive energy is
  $S_j=\coth(\Omega/(2\theta_j))B_j$. This follows on assigning weights
  $1+n_j$ and $n_j$ to the two sides, with
  $n_j=(\exp(\Omega/\theta_j)-1)^{-1}$. Converting RIXS counts to this
  measure requires control of the matrix element, background, resolution
  and competing signals. All measures and integrals used below are
  assumed finite where needed.
* The direct-exchange approximation is defined by
$$
\Sigma_{Qj}(z)=\int d\mu(q)P_q(dE)B_j(q,d\Omega)
\left[
\frac{n_j+f_j(E)}{z-E+\Omega}
+\frac{1+n_j-f_j(E)}{z-E-\Omega}
\right],\qquad f_j(E)=\frac{1}{1+e^{E/\theta_j}}.                 \tag{1}
$$
  The two positive weights are the absorption and emission combinations
  for a retarded fermion propagator. Equation (1) defines the model,
  including its normalization. Its sign in the upper half-plane follows
  term by term. Real instantaneous terms may be included in $\xi_j$.

At a common, freely specified energy $\eta>0$ the observable is
$$
W_j=-\Im G_j(i\eta)=\int\frac{\eta}{\eta^2+\epsilon^2}\,A_j(d\epsilon).
$$
Thus $\eta W_j$ is a dimensionless weighted amount of low-energy
electronic spectral weight. The same kernel must be used at both
temperatures. This is neither a Matsubara index held fixed nor a claim
about every possible definition of the pseudogap. Define
$$
X_j+iY_j=1/G_j(i\eta),\qquad
Y_j=\eta+D_{0j}+D_j,\quad D_j=-\Im\Sigma_{Qj}(i\eta),\quad
D_{0j}=-\Im\Sigma_{0j}(i\eta).
$$
Direct inversion gives
$$
W_j=\frac{1}{Y_j[1+(X_j/Y_j)^2]}.                                  \tag{2}
$$
The results on $D$ do not assume particle-hole symmetry. Translation to
a loss of $W$ alone needs centering $X_h=X_c=0$ or a bound on detuning.
For example, if $D_c\le R D_h$ with $R\ge1$, $D_{0c}\le D_{0h}$, then
$$
\frac{W_h}{W_c}\le
[1+(R-1)d_h]\frac{1+(X_c/Y_c)^2}{1+(X_h/Y_h)^2},\qquad
d_h=D_h/Y_h\le 1-\eta/Y_h.                                         \tag{3}
$$
Indeed $Y_c-Y_h\le(R-1)D_h$. In the centered case the final upper bound
on $d_h$ is $1-\eta W_h$, and a fractional loss $l=1-W_c/W_h>0$
requires $R\ge 1+l/[(1-l)d_h]$ for $d_h>0$. At $d_h=0$ the bound
permits no such loss. Uniform ceilings on $l$ persist under summing
$W$ over any fixed patch with nonnegative weights, by summing
$W_c\ge(1-l_{\max})W_h$. A moving patch need not satisfy them.

Even if other damping increases, the *net cooling increment* assigned to
this channel in $Y$ is at most $(R-1)D_h$. For $Y_c>Y_h$ its positive
fraction is bounded by $(R-1)(Y_h-\eta)/(Y_c-Y_h)$. This is a fraction
of the inverse-propagator change, not an additive decomposition of $W$.

## 3. A comparison at finite resolution

Put $x=|E|/\eta$, $y=\Omega/\eta$, $r=x^2$, $s=y^2$,
$\alpha_j=\eta/(2\theta_j)$ and $t_j=\tanh(\alpha_j x)\tanh(\alpha_j y)$.
Taking the imaginary part of (1), dividing the two coefficients by
$1+2n_j$ and exchanging terms when $E<0$ gives
$$
D_j=\eta^{-1}\int d\mu\,P_q\,S_j\, K_j(x,y),\qquad
K_j=\frac{1-t_j}{2[1+(x-y)^2]}+\frac{1+t_j}{2[1+(x+y)^2]}
=\frac{1+r+s-2xy t_j}{d},
\quad d=(1+r+s)^2-4rs.                                             \tag{4}
$$
Both denominators in the sum are positive. Since $t_c\ge t_h$,
**$K_c\le K_h$ for every $\eta$**. In particular if the full folded
spectrum is unchanged, cooling cannot increase $D$. A fixed $B$ is
even more restrictive since the Bose factor in $S$ falls. An energy
integral that stays constant permits a change of shape and does not
imply the same sign.

### Lemma 1. Two thermal bounds

Write $K_0(x)=1/(1+r)$ and $a(y)=1/(1+s)$. If
$2\theta_c\le\eta\le2\theta_h$, then
$$
             K_h(x,y)\ge K_0(x)a(y),\qquad K_c(x,y)\le K_0(x).      \tag{5}
$$

**Hot inequality.** The identity
$(1+r)(1+s)(1+r+s)-d=rs(5+r+s)$ reduces the claim for $xy>0$ to
$2F(x)F(y)\le5+r+s$, where
$F(x)=(1+x^2)\tanh(x)/x$ upper-bounds the expression with
$\alpha_h\le1$. It suffices that $F(x)^2\le r+5/2$ by
$2ab\le a^2+b^2$. For $r\ge2$ use $\tanh x\le1$ and
$(1+r)^2/r=r+2+1/r$. For $0\le r<2$,
$\sinh^2 x=(\cosh(2x)-1)/2$ has first term $r$ and successive
term ratios $4r/[(2n+1)(2n+2)]\le r/2$ for $n\ge1$.
Thus $\sinh^2 x\le r/(1-r/2)$ and
$\tanh^2 x\le r/(1+r/2)$. Now
$$
(r+5/2)(1+r/2)-(1+r)^2=(2-r)(2r+3)/4\ge0.
$$

**Cold inequality.** Since $\alpha_c\ge1$ and $\sinh x\ge x$,
$\tanh(\alpha_c x)\ge x/\sqrt{1+r}$ and likewise for $y$.
The identity $(1+r)(1+r+s)-d=s(3r-1-s)$ reduces the required
inequality to the sufficient condition
$$
3r-1-s\le 2r\sqrt{(1+r)/(1+s)}.
$$
For $v=\sqrt{(1+s)/(1+r)}>0$, use $2/v\ge 3-v^2$ from
$(v-1)^2(v+2)\ge0$. The resulting lower bound on the right exceeds
the left by $(1+s)/(1+r)$. Zero arguments follow by continuity. This
proves (5).

### Theorem 1. How much spectral redistribution is necessary?

At each coupled $q$ let $M_j=\int S_j$, $p_j=S_j/M_j$ (probabilities
on energy), and define
$$
U_h=\int a\,dp_h,\qquad
H=\int(1-a)\,d(p_h-p_c)_+,\qquad
R_*=\mathop{\rm ess\,sup}_{q}
\frac{M_c}{M_h}\left(1+\frac{H}{U_h}\right).                       \tag{6}
$$
Here $(p_h-p_c)_+$ retains the positive part of the difference, using
densities with respect to $p_h+p_c$ including atoms. Terms with $M_c=0$
give zero. A new coupled momentum with $M_h=0<M_c$ yields no finite
certificate. Ignore jointly zero terms. Then
$$
 D_c\le R_*D_h,\qquad
 R_*\le\mathop{\rm ess\,sup}_q\frac{M_c}{M_h U_h}.                  \tag{7}
$$

**Proof.** At fixed $q,x$ write $p_h=p_0+p_-$ and $p_c=p_0+p_+$
using the common minimum density. The remainders have equal masses.
In the difference of mean kernels the common term is nonpositive by
(4). By (5) the difference is at most
$K_0(\int dp_+-\int a\,dp_-)=K_0H$. The hot mean is at least $K_0 U_h$.
Restore the masses and integrate with positive weights. Finally
$H\le1-U_h$. This proof works for continua, without a discretization
of $q$, $E$ or $\Omega$.

**Sharpness.** At $E=0$ both kernels equal $a$. Move any selected
portion of the hot probability to zero energy, keeping the remainder
unchanged. Both inequalities used for the change are equalities.
Moving the entire distribution attains the hot-only bound in (7).
A mode of strictly positive energy tending to zero gives the same
supremum. A vertex concentrated on the maximizing sector suffices.
For example, with $\eta=1$, hot masses $(1/4,1/2,1/4)$ at $(1,2,3)$,
move $1/4$ each from 2 and 3 to zero. Then $U_h=1/4$ and
$U_c=U_h+H$. At fixed hot spectrum and prescribed moved fraction the
largest $H$ is obtained by removing the highest energies first. Exchanging
removed and retained equal masses in the opposite order can only raise
$H$ because $1-a$ is increasing. A threshold with fractional removal
of any boundary atom gives the continuum version.

**A controlled comparison.** Choose $\eta=2\theta_c$ and evaluate the
cold model twice, replacing $S_c$ by $S_h$ on the second evaluation
and holding all other cold inputs fixed. Detailed balance at the cold
temperature sets the corresponding $B$. Both inequalities in (5)
hold at this one temperature. The same proof bounds the actual $D_c$
by $R_*$ times its value under this replacement. This is an explicit
intervention on the folded fluctuation spectrum within (1). At other
$\eta$ in (5), (7) bounds the net change across temperatures. Removing
the channel entirely is a different intervention.

**Two ways to use incomplete spectra.**

* If $M_c/M_h\le g$ and $\int\Omega^2 dp_h\le m_2$ uniformly,
  then $R_*\le g(1+m_2/\eta^2)$. Indeed $1/(1+s)$ lies above its
  tangent at the mean $s$, with remainder
  $(s-\bar s)^2/[(1+s)(1+\bar s)^2]$. If this moment diverges,
  use (6) or (7) directly. A peak position cannot replace the rms energy.
* If the hot spectrum on the signed energy axis is convolved with a
  normalized symmetric instrumental response of variance $\sigma^2$,
  with complete energy coverage and correct signal separation, its folded
  mean $\widetilde U_h$ satisfies
  $U_h\ge\widetilde U_h/(1+9\sigma^2/(16\eta^2))$.
  For fixed absolute input energy $x\eta$ and opposite errors $\pm y\eta$
  the ratio of the mean blurred weight to the original is
  $(1+r)(1+r+s)/d=1+s(3r-1-s)/d$. Use
  $9d/16-(3r-1-s)=[3(r-s)-5]^2/16+s/4\ge0$ and average.
  This controls the hot-only test without inverting a convolution.
  It does not justify treating a finite-window difference spectrum as
  a positive, normalized full spectrum.

## 4. A width test for a damped charge mode

This is an alternative when the full $S$ is unavailable. It has stronger
model assumptions. For each contributing peak allow
$$
 B_j(q,\Omega)=
 \frac{Z(q)\Omega}{(m_j+u(q)-\Omega^2/L)^2+\Omega^2},
 \quad \Omega>0,\quad m_j,L>0,\quad u(q)\ge0.                        \tag{8}
$$
Here $B_j$ is a density in energy. This is the imaginary part of a
damped propagator as in Eq. (2) of the 2023 study after division by the
damping coefficient $\gamma$, so $m_j=\omega_{0j}/\gamma$,
$L=\gamma\bar\omega$, and $u$ is the dispersive increment divided by
$\gamma$. The nonnegative residue $Z$, $u$, and $L$ do not change on
cooling. A sum of terms with these properties is allowed. For nonzero
inertia $m_j$ need not be the exact maximum of the dissipative spectrum.
For the following comparison assume $L\ge 2m_h$ at each peak. This
condition concerns the minimum mass, even if $u$ is large.

### Theorem 2. A uniform threshold

Let $\rho=m_c/m_h$. At every momentum and positive energy,
$$
 B_c\le C(\rho) B_h,\qquad
 C(\rho)=
 \begin{cases}
 \rho^{-2} & 0<\rho\le1,\\
 [1-(5/12)(\rho-1)]^{-1}&1<\rho<1+12/5 .
 \end{cases}                                                       \tag{9}
$$
Use the largest applicable $C$ for multiple peaks. For the finite
$\eta$ damping this gives $D_c\le C D_h$ by (4), since the factor
multiplying $B$ in $S$ decreases. For the on-shell damping
$\Gamma_j=-\Im\Sigma_{Qj}(0+i0)$, under the boundary assumptions below,
$$
                 \Gamma_c\le (T_c'/T_h) C\,\Gamma_h.               \tag{10}
$$

**Proof of (9).** Let $m=m_h$, $n=m_c$, $t=u-\Omega^2/L$,
$D(b)=(b+t)^2+\Omega^2$. The desired ratio is $D(m)/D(n)$.
If $n\le m$,
$$
m^2 D(n)-n^2 D(m)
=2mn(m-n)t+(m^2-n^2)(t^2+\Omega^2)\ge0.
$$
Indeed $t\ge-\Omega^2/L$ and $L\ge2mn/(m+n)$. If $n>m$ set
$z=-t/m$. Then $D(m)/m^2\ge(1-z)^2+2z=1+z^2$, because
$\Omega^2/m^2=(L/m)(z+u/m)$ and $z+u/m\ge0$. The reduction in
denominator divided by $m^2$ is $(\rho-1)(2z-1-\rho)$. Only a
positive reduction needs a bound. It is at most
$(\rho-1)2(z-1)$, and
$$
(5/12)(1+z^2)-2(z-1)=\big[(5z-12)^2+1\big]/60 .
$$
Inverting the lower bound on $D(n)/D(m)$ gives (9).

**Proof of (10).** Assume a finite zero-energy boundary value given
by the spectral density of (1). For instance, assume the resulting
self-energy spectral density is integrable and continuous at zero
and that evaluating the integrated density there is valid. For a
continuous density the integral against
$\epsilon/(\epsilon^2+w^2)$ tends to $\pi$ times its value at zero,
by splitting off any neighborhood of zero, using continuity inside
and the vanishing tail outside. The two denominators in (1) select
$E=\pm\Omega$, with identical coefficients
$n_j+f_j(\Omega)=1/\sinh(\Omega/\theta_j)$. Equivalently integrate
out $\Omega$ first, obtaining
$$
 \Gamma_j=\pi\int d\mu\,P_q(dE)
 \frac{B_j(q,|E|)}{\sinh(|E|/\theta_j)}.                            \tag{11}
$$
At $E=0$ the limits from both sides of the combined density agree
for (8), giving $Z(q)\theta_j/(m_j+u)^2$ inside the integral.
Because $\sinh x/x$ increases on positive $x$ by its series,
$\sinh(\Omega/\theta_h)/\sinh(\Omega/\theta_c)\le T_c'/T_h$.
This proves (10).

For a single softening peak with $u=0$ accessible and $Z>0$ there,
the coefficient in (10) is **sharp**. Choose the internal energy
zero and concentrate the coupling at the peak, or take narrow
limits there. If the minimum mass is proportional to the square of
the momentum FWHM $w$, with the same proportionality at both
temperatures, then an increase of $\Gamma$ in this softening branch
requires
$$
                 w_c/w_h<(T_c'/T_h)^{1/4}.                          \tag{12}
$$
Below that threshold an increase is possible for a suitable internal
line. Equivalently, if $w(T)$ is positive and differentiable, the
finite difference $\Delta\log w/\Delta\log T$ must exceed $1/4$,
so the logarithmic slope exceeds $1/4$ somewhere in the interval by
the mean value theorem. Equation (12) does not assert an increase
for the actual band.
When the real part of $G^{-1}(0+i0)$ vanishes at both temperatures
and total damping is finite and positive, the spectral density at
zero is the reciprocal of $\pi$ times total damping. In that case a
decrease in $\Gamma$ opposes loss at zero if the other damping does
not grow. This inference does not extend to a singular boundary or
a displaced band.

### Finite-energy refinement

Write $\delta=|m-n|$. For any $F>1$, $B_c/B_h\le F$ wherever
$(F-1)^2\Omega^2\ge F\delta^2$. With $b=n+t$ and $e=m-n$,
$$
(F-1)[F D(n)-D(m)]
=[(F-1)b-e]^2+(F-1)^2\Omega^2-F e^2 .                               \tag{13}
$$
The additional factor from $B_c/B_h$ to $S_c/S_h$ is
$$
 r_T(\Omega)=
 \frac{\tanh(\Omega/(2\theta_h))}{\tanh(\Omega/(2\theta_c))}\le1 .
$$
It increases with energy. For $a>0$ the log derivative of
$\tanh(a\Omega)$ is $2a/\sinh(2a\Omega)$, decreasing in $a$.
Combining the small-energy suppression with (13) yields an
all-energy test that keeps the high-energy tail. It does not assume
a finite second moment for (8).

## 5. Reproducible same-film application

### Figure readings

Use the [34-page PDF](https://arxiv.org/pdf/1809.04949), pages 17,
18–19, 25 and 28 counting from 1. The input PDF used here has SHA-256
`20910a45fa4c659f1f078cad004c85dddd893f04ced9d31247e80189f01dd5eb`.
The following small transcription is included so verification needs no
PDF library. To audit it visually, extract the embedded raster of Fig. S6
on page 28 at native resolution (1458 by 917, e.g. with pdfimages).
Use zero-based pixel coordinates from the upper left. Panels A and B
have horizontal origins about 107, C and D about 592. The spans for
0 to 300 K are about 353 pixels. The BP circles at horizontal positions
343, 313, 272 in A/B and 828, 798, 757 in C/D correspond approximately
to 200, 175, 140 K. Use those nominal temperatures. The width rows
give the centers of the red circles and in parentheses the range
of visible vertical bar endpoints, rounded to pixels.

| Panel and quantity | Zero row | 200 K | 175 K | 140 K |
|---|---:|---:|---:|---:|
| A, H height | 373 | 277 | 278 | 288 |
| B, K height | 839 | 726 | 727 | 723 |
| C, H width | 373 | 194 (176–211) | 197 (166–229) | 200 (170–230) |
| D, K width | 839 | 657 (640–675) | 640 (608–671) | 655 (625–685) |

Each within-panel ratio uses $(z-y_c)/(z-y_h)$, where $z$ is the
common zero row. The pixel intervals below allow each marker and
the common zero independently to vary by one pixel. The extrema
in $z$ are at endpoints since the derivative of a ratio of affine
functions has constant sign here. These are digitization scenarios.
The peak fits have much larger uncertainties. No confidence level is
assigned to any of the resulting boxes.

### Width test

For this application alone make the following explicit identification.
Each axial peak has a fixed center and a fixed quadratic coefficient
$\nu$ for the scanned direction in $u$. Assume
$m_j=\nu(w_j/2)^2$ or just a temperature-independent ratio $m_j/w_j^2$.
This holds for the width of the static susceptibility proportional to
$1/(m_j+\nu q_\parallel^2)$ about the peak. Applying it to an
energy-integrated BP fit is an additional calibration hypothesis.
The 2019 study reports 40 meV instrumental FWHM and an integration
window of $[-0.2,0.15]$ eV. Neither guarantees this identification.
Treat H and K as separate axial sectors with independent minimum
masses, and require that the bounds cover every coupled term.

| Cold endpoint from 200 K | Enclosing $w_c/w_h$ across H and K | $C$ below | Fixed-$Z$ $\Gamma_c/\Gamma_h$ below | Fixed-$Z$ $S_c/S_h$ below if $m_h\le25$ meV |
|---|---|---:|---:|---:|
| 175 K | $[174/179,199/180]$ | 1.120 | 0.980 | 1.092 |
| 140 K | $[171/179,46/45]$ | 1.201 | 0.841 | 1.020 |

(As shown immediately below in the height–width reconciliation subsection,
holding $Z$ fixed is **incompatible** with the rising 140 K central K
height ($116/113>1$) for every $m_h>0, L>0$ by exact monotonicity
(Eq. 17), and predicts stronger intensity drops than the central
Fig. S6A,B BP heights across the sampled low-mass regime; calibrating
$Z_c/Z_h$ to those heights breaks both fixed-$Z$ bounds `0.980` and
`0.841` and removes the `< 1` exclusion at 175 K at the central
readings.)

The first two bounds after the widths use (9)–(10) with $\rho$
between the squared endpoints. Ratios here and below are bounds
on positive denominators, with the equivalent multiplied inequalities
used at zeros. The strict sign of (10) survives shifting the nominal
temperatures up to 1 K against the comparison, with the width inputs
held fixed. The table's numerical entries use the nominal temperatures.
These are endpoint constraints. They do not exclude a nonmonotone
excursion between endpoints.

The last column is an extra sensitivity calculation. The choice
25 meV is a test cap of the order of the low-doping scale in the
2023 study. **There is no measurement here establishing that cap on
the hot UD81 mass.** From the mass-ratio intervals it implies
$\delta<5.56$ meV and $<2.19$ meV respectively. For clarity, the
algorithm certifying the whole continuum of energies is as follows.

* Take $j=0,10,\ldots,110$ meV. On $[j,j+10]$ use the upper bound
  $r^+$ on $r_T(j+10)$. On $[120,\infty)$ use $j=120$, $r^+=1$.
* For proposed last-column ceiling $P$, set $F=P/r^+$. Check $F>1$
  and either the rounded upper bound on $C$ is strictly below $F$
  or $(F-1)^2 j^2>F\delta_{\max}^2$. Equations (9) and (13) prove
  $S_c\le P S_h$ throughout the cell. Strict margins hold for positive
  signals. Consequently $D_c\le P D_h$ at **every** $\eta>0$ by (4).
* Use $k_B=138064900/1602176634$ meV/K from the SI values of the
  [Boltzmann constant](https://www.nist.gov/pml/owm/si-units-temperature)
  and [elementary charge](https://www.nist.gov/pml/owm/si-units-electric-current).
  To bound
  $\tanh(x/2)$ use $(e^x-1)/(e^x+1)$ with the Taylor sum of $e^x$
  through degree 60 as lower bound. For these $0\le x\le12$, add
  the last term times $(x/61)/(1-x/61)$ for an upper bound by the
  successive term ratios. Divide the hot upper value by the cold lower.

Under the centering and background hypotheses of (3), even assigning
all available damping to the charge channel gives finite-resolution
loss ceilings $1-1/P$, below 8.43% and 1.97% respectively. Without
the extra mass cap the looser $C$ still applies. A bounded multiplicative
gain of residue or squared vertex would multiply the corresponding
bounds, so a temperature-dependent vertex is a substantive escape.

**Sensitivity to the actual fit bars.** Keep the hot H width at row
194, and take either cold H width at row 213, inside both cold bars.
Then $w_c/w_h=160/179$. At $u=E=0$ the ratio in (10) becomes
$(T_c'/200)(179/160)^4>1$ at both endpoints. Nearby strictly
positive energies also work by continuity. This is a width-only
counterexample to robustness over the marginal bars. It makes no
claim to fit the joint covariance or the absolute heights. A
simultaneous fit to energy and momentum could constrain it.

### Height–width reconciliation and variable-residue bounds

The width table above assumes that the residue $Z$ and inertia scale $L$
in (8) remain unchanged on cooling. Testing that assumption directly
against the central BP heights of Fig. S6A,B in the table above reveals
a substantive conflict across the low-mass regime (and across *all*
hot masses in the K sector), which materially modifies the UD81
conclusion.

At the peak center ($u=0$), the folded energy-integrated intensity of (8)
on a window $(0,\Omega_{\max}]$ is
$$
 I_j(m_j,L,T_j;\Omega_{\max})
 =\int_0^{\Omega_{\max}} \coth\!\left(\frac{\Omega}{2\theta_j}\right)
  \frac{Z_j\,\Omega}{(m_j-\Omega^2/L)^2+\Omega^2}\,d\Omega .         \tag{14}
$$
Three exact properties of (14) govern the fixed-$Z$ prediction:

1. **Exact low-mass (classical) Kramers–Kronig limit.** Since
   $B_j(q_0,\Omega)=\Im[Z_j/(m_j-\Omega^2/L-i\Omega)]$, the Kramers–Kronig
   identity gives
   $$
   \int_0^\infty \frac{2\theta_j}{\Omega}\,B_j(q_0,\Omega)\,d\Omega
   =\pi\theta_j\frac{Z_j}{m_j},                                      \tag{15}
   $$
   independent of $L>0$. Hence for $m_h\ll 2\theta_c$ the fixed-$Z$
   intensity ratio approaches $(T_c'/T_h)\,\rho^{-1}$.
2. **Exact monotonicity for broadening modes ($\rho>1$).** Setting
   $u=\Omega^2$, $s=u/L^2$, and $\beta=m/L>0$ gives
   $\int_0^\infty B(m,L;\Omega)\,d\Omega = \frac{Z}{2}\int_0^\infty
   \frac{ds}{(\beta-s)^2+s}$. Differentiating in $\beta$ and applying the
   inversion $s=\beta^2/t$ (which preserves $D(s)=(\beta-s)^2+s$ up to
   $\beta^2/t^2$) yields
   $$
   \frac{\partial}{\partial\beta}
   \int_0^\infty \frac{ds}{(\beta-s)^2+s}
   =-\frac{1}{\beta}\int_0^\infty \frac{(s-\beta)^2}{[(\beta-s)^2+s]^2}\,ds
   <0                                                                \tag{16}
   $$
   for every $\beta>0$. Whenever $m_c>m_h$ ($\rho>1$) and $T_c'<T_h$ at
   fixed $Z,L>0$, the difference $B_c-B_h$ crosses zero exactly once
   (from negative to positive at $\Omega_*=\sqrt{L(m_h+m_c)/2}$), while
   $\coth(\Omega/(2\theta_c))$ is strictly decreasing in $\Omega$ and
   strictly below $\coth(\Omega/(2\theta_h))$. Therefore
   $$
   \frac{I_c^{\text{fixed-}Z}}{I_h^{\text{fixed-}Z}} < 1             \tag{17}
   $$
   strictly for **every** $m_h>0$, **every** $L>0$, and **every** window
   $(0,\Omega_{\max}]$ (including $\Omega_{\max}=\infty$ and the
   asymmetric $[-0.2,0.15]\,\mathrm{eV}$ RIXS integration window, since
   truncating above $\Omega_*$ only removes positive $B_c-B_h$ tail).
3. **Exact rational enclosures on $[0,200]\,\mathrm{meV}$.** Because
   $\Omega\coth(\Omega/(2\theta_j))$ is strictly increasing on
   $[0,\infty)$ (with limit $2\theta_j$ at $0$) and
   $D_j(\Omega)=(m_j-\Omega^2/L)^2+\Omega^2$ is strictly increasing on
   $[0,\infty)$ whenever $L\ge 2m_j$, piecewise endpoint bounds on a
   graded rational mesh certify $I_c^{\text{fixed-}Z}/I_h^{\text{fixed-}Z}$
   and the required residue ratio $g_Z = Z_c/Z_h =
   (H_c/H_h)/(I_c^{\text{fixed-}Z}/I_h^{\text{fixed-}Z})$ without floating
   point.

Comparing (14)–(17) against the central Fig. S6A,B BP height ratios in
the digitization table ($H_c/H_h = 95/96\approx 0.9896$ for H and
$112/113\approx 0.9912$ for K at 175 K; $85/96\approx 0.8854$ for H and
$116/113\approx 1.0265$ for K at 140 K, with central mass ratios
$\rho_H=(176/179)^2\approx 0.9668$, $\rho_K=(199/182)^2\approx 1.1955$
at 175 K and $\rho_H=(173/179)^2\approx 0.9341$,
$\rho_K=(184/182)^2\approx 1.0221$ at 140 K) gives:

* **Where fixed $Z$ disagrees with the central heights.**
  * *K sector, 140 K (proved universally for all $m_h>0, L>0$):* The
    central K height *rises* ($116/113>1$) while the width broadens
    ($\rho_K=(184/182)^2>1$), which is **impossible** at fixed $Z,L$
    for any $m_h>0, L>0$ on any window $(0,\Omega_{\max}]$ by (17).
  * *K sector, 175 K (sampled grid & certified point):* At
    $\rho_K=(199/182)^2\approx 1.1955$, the certified $[0,200]\,\mathrm{meV}$
    enclosure at $(m_h,L)=(15,150)\,\mathrm{meV}$ gives
    $I_c^{\text{fixed-}Z}/I_h^{\text{fixed-}Z}<0.85$ vs. central
    $112/113\approx 0.9912$, and across the sampled grid
    $m_h\in\{1,2,5,10,15,20,25,30,40,50,70,100,150,250,500\}\,\mathrm{meV}$
    with $L/m_h\in\{2,3,5,10,50,1000\}$ the ratio stays below $0.88$.
    (Unlike the 140 K K inequality (17), this $<0.88$ ceiling at 175 K
    is observed on the sampled grid and rigorously certified by
    `verify_all.py` at the sampled point $(15,150)\,\mathrm{meV}$, rather
    than proved analytically over all $(m_h,L)$.)
  * *H sector (sampled points):* For the sampled low-mass regime
    $m_h\in\{2,5,10,15\}\,\mathrm{meV}$ ($L/m_h\in\{2,3,10,1000\}$ on
    $[0,200]\,\mathrm{meV}$), fixed $Z,L$ predicts $I_c/I_h\le 0.951$ at
    175 K (vs. central $95/96\approx 0.9896$) and $I_c/I_h\le 0.868$ at
    140 K (vs. central $85/96\approx 0.8854$); on the sampled grid,
    fixed $Z,L$ approaches the central H height only at larger hot
    masses ($m_h\gtrsim 50\,\mathrm{meV}$ at 175 K and
    $m_h\gtrsim 20\text{--}33\,\mathrm{meV}$ at 140 K depending on $L$).
* **Height-calibrated bounds with variable $Z_c/Z_h$.** Allowing $Z$ to
  vary by $g_Z=Z_c/Z_h$ multiplies (9)–(10) by $g_Z$. In the exact
  low-mass limit (15), $g_Z\to(H_c/H_h)(T_h/T_c')\rho$, which cancels
  $T_c'/T_h$ in (10) and gives the exact classical height-calibrated
  bounds below, alongside the specific finite-mass points certified by
  `verify_all.py` on $[0,200]\,\mathrm{meV}$:
  * **175 K, H:** exact classical limit
    $(95/96)(179/176)^2 = 3043895/2973696 \approx 1.0236 > 1$ (breaking
    both `0.980` and `1`); certified finite-mass lower bound $>0.980$ at
    $(m_h,L)=(5,15)\,\mathrm{meV}$.
  * **175 K, K:** exact classical limit
    $(112/113)\rho_K C(\rho_K) > 1.290 > 1$; certified finite-mass lower
    bound $>1.10>1$ at $(m_h,L)=(15,150)\,\mathrm{meV}$ (and $>1.06$ at
    all sampled grid points above, without claiming an analytic all-$(m_h,L)$
    proof of the `1.06` floor).
  * **140 K, H:** exact classical limit
    $(85/96)(179/173)^2 = 2723485/2873184 \approx 0.9479 < 1$ (breaks
    the fixed-$Z$ bound `0.841` at low $m_h$—certified $>0.841$ at
    $(m_h,L)=(10,30)\,\mathrm{meV}$—while remaining below `1` in the
    classical limit and at all sampled H points).
  * **140 K, K:** exact classical limit
    $(116/113)\rho_K C(\rho_K) > 1.058 > 1$, and certified $>1$ at the
    sampled point $(m_h,L)=(5,15)\,\mathrm{meV}$ (breaking both `0.841`
    and `1`). However, whether the height-calibrated 140 K K bound
    exceeds `1` depends strongly on both $m_h$ and $L$: at larger $L$ it
    already falls below `1` well below $m_h=10\,\mathrm{meV}$ (for
    example, at $m_h=10\,\mathrm{meV}, L=1000\,\mathrm{meV}$ on
    $[0,200]\,\mathrm{meV}$, `I_box` gives an upper bound of
    $\approx 0.975 < 1$ and direct quadrature gives $\approx 0.93$; at
    $m_h=5\,\mathrm{meV}, L=1000\,\mathrm{meV}$, direct quadrature gives
    $\approx 0.98 < 1$).

**Restated UD81 conclusion.** The fixed-$Z$ bounds `0.980` (175 K) and
`0.841` (140 K) do **not** survive reconciliation with the central
Fig. S6A,B BP heights. Once $Z_c/Z_h$ is calibrated to those heights:
(i) at **175 K**, the damped-mode test **no longer rules out
$\Gamma_c/\Gamma_h>1$ at the central digitized readings** (exceeding `1`
in the exact low-mass limit in both H and K, and certified $>1.10$ in K
at $(m_h,L)=(15,150)\,\mathrm{meV}$); (ii) at **140 K**, height
calibration breaks `0.841` in both sectors at low hot masses (exceeding
`1` in K in the exact low-mass limit and at $(5,15)\,\mathrm{meV}$,
while falling below `1` in K at larger $L$ or $m_h$, e.g. at
$(10,1000)\,\mathrm{meV}$, and staying $<0.948$ in the classical limit
for central H). Separately, the Lorentzian scan-gain ceiling (`1.093`
nominal/pixel) bounds **only** the integrated intensity ratio $M_c/M_h$
for 200 to 140 K under the Lorentzian profile assumption; it does not by
itself yield a damping bound without the unmeasured redistribution
factor $1+H/U_h$ in Theorem 1, nor does it provide a value at 175 K.
Thus the Fig. S6 central data alone do not establish a
model-consistent exclusion of $\Gamma_c/\Gamma_h>1$ on UD81 without
independent constraints on $Z_c/Z_h$, $(m_h,L)$, and the energy
distribution $1+H/U_h$.

### An independent intensity test

Here drop (8) and the mass calibration. Instead suppose that after
calibration each sector's **full** $M_j$ is proportional to the BP
height $I_j$ times a Lorentzian
$[1+(2q_\parallel/w_j)^2]^{-1}$ about a fixed center, with fixed
transverse profile and temperature-independent conversion. This is
an extrapolation from the axial scans. It would fail, for example,
if a moving peak or a changing off-axis continuum dominated the
coupled momenta. The ratio of these positive profiles is bounded by
$$
 g_{\rm sector}=(I_c/I_h)\max(1,(w_c/w_h)^2)
$$
since the ratio after removing the heights is fractional linear
in $q_\parallel^2$ with these endpoint values. The maximum over
sectors bounds the ratio of any positive sum. These assumptions
are separate from the width test. Neither implies the other.

For 200 to 140 K the table gives the following bounds. The last
column illustrates a **hypothetical** uniform hot rms cap of 10 meV,
with $\eta=31$ meV in (5) and (3), $d_h\le1$, centered spectra
and nonincreasing background damping.

| Input treatment | Upper bound $g$ | Loss below if rms $\le10$ meV |
|---|---:|---:|
| Plotted centers | 1.050 | 13.8% |
| One-pixel intervals | 1.093 | 17.2% |
| Width-bar stress test | 2.340 | 61.3% |

For the stress test use the smallest hot and largest cold width
consistent with the displayed bar endpoints, with another pixel
of rounding and the one-pixel axis interval. For heights allow
$\pm15$ pixels about each center as a sensitivity allowance covering
the visible vertical strokes at these points. These choices do not
provide a statistical joint bound. The last column is
$1-1/[g(1+100/31^2)]$ rounded up. In particular with the one-pixel
assumptions a **putative** 20% centered loss requires some coupled
hot rms energy at least $31\sqrt{1.25/1.093-1}$ meV (between 11.74
and 11.75), in the sense of essential supremum. If $d_h\le1/2$,
replace 1.25 by 1.5, giving between 18.91 and 18.92 meV.
This tests a future measurement. Neither the 20% loss nor an rms
energy was inferred from the resistance or the integrated counts.

## 6. What would and would not identify causation?

**A positive example with a nonzero mode.** In (1) take unit folded
charge mass at $\Omega=o>0$, internal $E=0$, squared coupling 2 in
energy units with $\eta=1$, $\xi=0$ and no other damping. Detailed
balance is satisfied by taking $B=S\tanh(o/(2\theta))$. Then
$$
 \Sigma_Q(z)=\frac{2z}{z^2-o^2},\qquad
 G(z)=\frac{z^2-o^2}{z(z^2-o^2-2)} .
$$
The poles at $0,\pm\sqrt{o^2+2}$ have nonnegative weights
$o^2/(o^2+2),1/(o^2+2),1/(o^2+2)$ summing to one. For $o_h=1$,
$o_c=1/3$ the centered weights are $W_h=1/2$, $W_c=5/14$ by direct
summation. The loss is $2/7$. Holding the folded charge spectrum at
its hot value would prevent that entire loss. Both modes are dynamic
and the total folded intensity is exactly constant. The example is
about a resolution-defined loss, with a residual central pole. It
does not claim a split experimental line or a hard gap. By continuity
of (4) at positive $\eta$, narrow continuous peaks and an internal
line narrowly distributed symmetrically about zero retain a strict loss.

**An observationally equivalent alternative.** Allow another unobserved
bath with the same equilibrium frequency $o(T,p)$ and folded mass,
controlled by the same external parameters. Give the measured charge
mode squared coupling $2\lambda$ and the second mode $2(1-\lambda)$
for any $0\le\lambda\le1$. They enter additively with the same internal
line. All equilibrium charge spectra of the measured mode and the
entire equilibrium $G$ above agree for every $\lambda$ and for any
positive choice of the function $o(T,p)$. Intervene on the measured
mode alone by keeping it at the hot spectrum at the cold endpoint.
Then the inverse centered weight becomes
$1+\lambda+(1-\lambda)9/5$ instead of $1+9/5$.
At $\lambda=0$ the change vanishes and at $\lambda=1$ it restores
the hot result. This is a counterexample to identification from
coincident equilibrium curves in this enlarged model class. It is
not evidence that such a second bath exists in UD81. It also explains
why the nonincreasing-background condition in (3) must be tested
before using a ceiling for the *total* loss.

**Doping and a discriminating test.** At each doping label a pair of
temperatures bracketing an independently defined electronic crossover.
Choosing $\eta(p)=2k_BT^*(p)$ is allowed by Lemma 1. One can instead use
a common $\eta$ across dopings if the comparison intervals overlap.
At a fixed reduced pair of temperatures $T_j/T^*(p)$, the softening
threshold (12) is independent of $p$. A doping-dependent absolute
mode energy tracing $T^*$ with no within-pair narrowing, and fixed
mode parameters as in (8), fails the softening test at every doping.
With no propagator fit one should measure both energy signs or use
detailed balance, isolate the broad contribution and bound $M_c/M_h$,
$U_h$ and the disappearing spectral fraction in (6) over all relevant
momenta. Use the same film and electronic patch to measure the
normalized electronic spectra on both sides of the chemical potential,
including bounds on missing tails, to compute $W,X,Y$. Compare
the required gain in (3) with the allowed one. An excess excludes
the specified direct mechanism as a sufficient account under the
stated controls. Agreement is only compatibility.

If both charge spectra were known exactly, the strongest scalar
upper bound for (1) at one $\eta$ over unrestricted internal lines
and momentum selection is the supremum over $q,x$ of
$\int K_c(x,y)S_c(q,d\Omega)/\int K_h(x,y)S_h(q,d\Omega)$, with
the same zero conventions as (6). Indeed the total ratio is an
average of these ratios weighted by hot damping, and concentration
near the supremum approaches it. This also permits testing actual
asymmetric energy redistribution beyond the hot-only bound.

A positive causal attribution would benefit from an independent
constraint on the vertex and other self-energies or a selective
perturbation of the dynamic channel. Such a perturbation must track
concurrent changes in band structure, static order, heating and
other channels. Strain or a pump cannot be presumed selective.
The film's resistive crossover does not provide $W$ or a matched
spectroscopic $T^*$. The energy-resolved, positive broad spectrum,
its full momentum dependence, the width calibration and the
exclusion of feedback or other mechanisms are not established here.
The same-film comparison covers one underdoped film. There is no
inference here of a measured causal fraction across the YBCO phase
diagram. These are the open gaps in answering the card.

## 7. Scope of exact verification

No external many-body theorem is used to assert that YBCO obeys
(1) or (8). They are hypotheses. Mathematical inputs are elementary
real and complex algebra, positivity of integration, the power series
of the exponential and elementary continuity and calculus. The
positive-part split in (6) can equivalently use Radon–Nikodym
densities of two finite measures with respect to their sum
(the Radon–Nikodym theorem for finite measures). All infinite-domain
inequalities are derived above. The numerical certificate uses no
fit optimizer, sampled-grid extrapolation or floating point.

The companion script verifies polynomial identities after clearing
denominators, checks the stated rational endpoint and moment
inequalities, encloses thermal factors for all the cells using the
Taylor remainder, exercises the spectral examples, certifies the Fig. S6A,B height–width
reconciliation bounds, and rejects thirteen mutated inputs or coefficients
at the expected tests. It does not
read plots, check experimental systematics, formally verify the prose
or establish the physical hypotheses. The included transcript is
the standard output of the command in the README.
