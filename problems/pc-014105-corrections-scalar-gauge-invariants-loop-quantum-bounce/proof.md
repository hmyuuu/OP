# Scalar data at a holonomy bounce and their transfer to curvature

**PC-14105 · Partial Result**

## 1. Claim and scope

There are two questions even in a one-field theory. Does the definition of the curvature perturbation change? Does extracting *enough data to propagate it* change? In the effective model specified below the first answer is no, at fixed background. The second depends on how the incident mode is specified.

We calculate the transfer from two perturbations on a uniform-field slice to the outgoing curvature. The second perturbation is the scalar shear **potential** in the canonical variables, with a clock normalization. Its identification with the matter perturbation in longitudinal gauge changes by a factor $1/\Omega_i$. We separate this projection effect from both the background pump and a change of the spatial gradient term. We use a GR reference at equal scalar clock readings, with no classical evolution through a singularity.

**Conditional transfer theorem.** Let $[-L,L]$ be the clock interval, $L>\operatorname{arsinh}1$, and let $\epsilon$ be the squared input wavenumber in clock units. With the data, dynamics and continuation in Sections 2–4, the following hold.

1. The physical scalar has a regular pair of linear gauge invariants. The map from this pair to curvature and uniform-field shear loses rank at each zero of $\Omega$. The propagation of the regular pair is invertible throughout.
2. For input curvature zero and nonzero shear the limit as $\epsilon\downarrow0$ of the absolute projection correction divided by the absolute background correction to outgoing curvature is
   $$
   \frac{2(1-r^2)(L-r)}{r(2r^2-1)}, \qquad r=\tanh L.
   $$
   It exceeds one exactly when $L$ lies below the positive root of $\sinh(2L)=4L$ in the allowed domain. The root lies in $(1.088,1.089)$. Both corrections are of order $\epsilon$ for each fixed allowed $L$.
3. For the complex input $(1,(-3+i)/4)$ the ratio for **outgoing curvature power**, comparing projection with background propagation at fixed canonical initial data for the propagation step, is in $(1.21,1.23)$ at $L=0.95$ and $(0.026,0.031)$ at $L=3$, for **every** $0<\epsilon\le10^{-6}$. The two choices of $L$ are separate experiments. Within each, the four transfer steps concern the same Fourier label and one specified input. Section 6 gives the signed changes and an alternate matching.
4. For generic fixed input shapes there is a dilute-endpoint hierarchy in the joint limit $L\to\infty$, $\epsilon L^2\to0$. It is distinct from suppression by wavelength alone. If instead the initial curvature and its canonical momentum are specified directly, the projection correction vanishes identically in this model.
5. In a separate test, reconstructing a mode from a uniform-field snapshot **at the bounce** using the classical shear formula gives an exact time reflection for every $k>0$. For input $(1,0)$ its outgoing power error relative to the full-interval background effect is between 1.32 and 1.35 at $L=4$ throughout the same band, despite zero projection error at entry.

These statements concern a canonical effective system, including an explicit comparison convention. They give neither a derivation of its gauge transformations from full loop quantum gravity (LQG) nor predictions for the initial state of our universe.

## 2. Physical inputs and clock

Use a flat background, one free massless scalar $\phi$, unit light speed, no backreaction or quantum moments, and linear scalar perturbations with $\nabla^2=-k^2$, $k>0$. A complex solution stands for two real quadratures with the conjugate at $-k$. The homogeneous Fourier mode is excluded even when computing limits.

Our physical postulates are the massless specialization of the effective Friedmann equation, longitudinal scalar constraints and invariant combinations of [arXiv:1111.3535, Eqs. (79)–(81), (104), (106), (123)–(125), (128)–(130)](https://arxiv.org/pdf/1111.3535). See also [arXiv:1711.04991, Eqs. (101)–(106)](https://arxiv.org/pdf/1711.04991) for the generalized combinations. We state the inputs explicitly. We do not assume closure alone proves a particular metric interpretation.

In proper background time $t$, set $a_b=1$, $\dot\phi>0$, $\rho=\dot\phi^2/2=\rho_c/a^6$, $\rho_c>0$, and
$$
(\dot a/a)^2=(8\pi G/3)\rho(1-\rho/\rho_c),\qquad
\Omega=1-2\rho/\rho_c.
$$
Take the smooth contracting-to-expanding solution. Define
$$
t_0=(24\pi G\rho_c)^{-1/2},\quad
\alpha=\sqrt{12\pi G},\quad x=\alpha(\phi-\phi_b),\quad
d\eta=dt/a,\quad Y=dx/d\eta .
$$
Indeed $d x/dt=1/(t_0 a^3)$ and the squared derivative of $a^3$ in $t$ is $t_0^{-2}(1-a^{-6})$. Thus $t=t_0\sinh x$ and
$$
a^3=\cosh x,\quad s=3a_x/a=\tanh x,\quad
Y=1/(t_0 a^2),\quad \mathcal H=a_\eta/a=sY/3,\quad
s_x=1-s^2,\quad \Omega=s^2-s_x=2s^2-1.
$$
Throughout, subscripts $x,\eta$ denote derivatives. Write
$$
W=\cosh^{4/3}L,\qquad g=a^4/W,\qquad
\epsilon=k^2t_0^2W,\qquad q=k^2/Y^2=\epsilon g,\qquad
g_x=4sg/3,\qquad o=\Omega(-L)=2r^2-1.
$$
In particular $0<g\le1$. This long-wave criterion stays meaningful at $\mathcal H=0$, where $k/\mathcal H$ cannot be used. Each interval crosses both sign changes and the bounce.

The GR control has the same incoming scale, scalar momentum and clock origin, with the contracting sign and the factor $1-\rho/\rho_c$ removed from Friedmann. Then $a^3=\cosh L\,e^{-(x+L)}$, $s=-1$, $\Omega=1=s^2-s_x$, $g=e^{-4(x+L)/3}$. Its singularity is at infinite $x$. This control extrapolates classical equations to large densities as a mathematical baseline. The two outgoing hypersurfaces have equal scalar time, generally different density and scale. No GR expanding branch is spliced on.

## 3. Gauge quotient and regular evolution

Use scalar spatial perturbations $-2\psi\delta_{ij}+2\partial_i\partial_j E$ relative to the background spatial scale, scalar shift potential $B$, and define
$$
f=\alpha\,\delta\phi,\qquad b=Y(B-E_\eta).
$$
We postulate the linear gauge action on these combinations, in the signs of the cited invariant formulas. A spatial scalar transformation drops out, and with $T=Y\xi^0$ the time transformation is
$$
\Delta\psi=-sT/3,\qquad \Delta f=T,\qquad \Delta b=-\Omega T .
$$
Here the rule for the shear combination includes the deformed transformation of the derivative of $E$. We require no separate lapse-invariant formula. At $\Omega\ne0$ put
$$
u=f+b/\Omega,\qquad \Psi=\psi-sb/(3\Omega),\qquad
R=\Psi+s u/3=\psi+s f/3,\qquad S=b+\Omega f=\Omega u.
\tag{1}
$$
Each variation vanishes by substitution. The longitudinal representative has $b=0$, while on the uniform-field representative $f=0$ the remaining entries are $\psi=R$, $b=S$. Thus specifying $(R,S)$ has a gauge-independent meaning within this system. We use the name shear for this particular scalar potential only, with no additional $k^2$ or identification with a shear tensor of a reconstructed spacetime. Spatial gauge can be fixed with $E=0$.

For $\mathcal H\ne0$ the usual flat-slice field perturbation is $Q=\delta\phi+(\phi_\eta/\mathcal H)\psi=3R/(\alpha s)$. The explicit shear correction cancels. The same holds in $v/z=R$, with $v=aQ$ and $z=3a/(\alpha s)$. Neither separate quotient by $s$ is a safe bounce chart. Replacing $\Omega$ by one in (1) at fixed background leaves $R$ unchanged. It changes $u$ on the uniform-field representative from $S/o$ to $S$ at entry. The classical expression $f+b$ on an arbitrary representative varies by $(1-\Omega)T$. All comparisons below fix the section before using it. In the longitudinal representative the two extractions would agree.

For completeness the assumed longitudinal constraints, with lapse perturbation equal to $\Psi$ and $\delta\phi_{\rm long}=u/\alpha$, are
$$
\begin{aligned}
\Psi_\eta+\mathcal H\Psi
 &=4\pi G\Omega\phi_\eta (u/\alpha),\\
-\Omega k^2\Psi-3\mathcal H\Psi_\eta
 -(\mathcal H_\eta+2\mathcal H^2)\Psi
 &=4\pi G\Omega\phi_\eta (u_\eta/\alpha).
\end{aligned}
$$
Divide by $Y$ and $Y^2$ respectively and use $\mathcal H_\eta+2\mathcal H^2=Y^2 s_x/3$. The first equation and $s^2-s_x=\Omega$ reduce the second to $\Omega[u_x-(1-3q)\Psi+s u]=0$. Away from the isolated zeros this gives
$$
\Psi_x=-s\Psi/3+\Omega u/3,\qquad
u_x=(1-3q)\Psi-s u,\qquad R_x=-s q\Psi .
\tag{2}
$$
The third equality follows by differentiating (1). Differentiating $u_x$ also gives $u_{xx}+\Omega q u-4\Psi_x=0$, the massless field equation. We impose continuity of the longitudinal pair with no surface sources. The first two equations extend with analytic coefficients, and their integral equations across each zero follow by continuity. This fixes the solution uniquely. We use the standard existence, uniqueness and analytic regularity theorem for linear ODEs on an interval with analytic coefficients. There is no independent division by zero in the propagation.

There are two freely specifiable entries per real mode, or one scalar degree of freedom. In (2) the trace is $-4s/3$, so the determinant of two solution columns times $g$ is constant, directly by the product rule. The transformation to $(R,u)$ has determinant one. The transformation to $(R,S)$ has determinant $\Omega$. At a zero of $\Omega$ a finite smooth family gives $S=0$ and $u=S_x/\Omega_x$ since $\Omega_x=4s(1-s^2)\ne0$ there. This is a statement about solutions and their derivatives. The instantaneous values of $(R,S)$ alone have lost one datum. The gauge invariants at such events mean continuous extensions along solutions, independent of smooth choices of representative.

## 4. Separate the projection, pump and gradient

Where $s\ne0$, define $p=R_x/s^2$. Equations (1)–(2) give
$$
p=-\epsilon g\Psi/s=\epsilon g(u/3-R/s),\qquad
p_x=-\epsilon\,g\Omega R/s^2 .
\tag{3}
$$
For the second identity differentiate the first and use $s^2-s_x=\Omega$. Equivalently in conformal time $(z^2 R_\eta)_\eta+\Omega k^2 z^2 R=0$, because $Y z^2=9/(\alpha^2t_0s^2)$. The pump is the time-dependent weight $z^2$ of the kinetic term. For either real quadrature the action $\frac12\int z^2(R_\eta^2-\Omega k^2R^2)\,d\eta$ gives this equation by integration by parts with compactly supported variations away from $s=0$. Its canonical momentum is $z^2R_\eta=9p/(\alpha^2t_0)$. At fixed time the area form is $dR\wedge dp=(\epsilon g/3)dR\wedge du$. This is a choice of normalization of the reduced linear dynamics.

To isolate the pump use the family
$$
R_x=s^2p,\qquad p_x=-\epsilon g A R/s^2,\qquad A=d+h s^2 .
\tag{4}
$$
The deformed equation has $(d,h)=(-1,2)$. The pump-only counterfactual keeps the bouncing $a,z$ and takes $(d,h)=(1,0)$, hence $A=1$. GR has $(d,h)=(0,1)$ and $s=-1$. We do not assert a constraint completion for the pump-only comparator or equate it to a particular dressed or hybrid mass prescription. It defines precisely which coefficients are varied.

A continuation rule is important here. Use
$$
V=p/\epsilon-d g R/s,\qquad c=h+7d/3.
$$
Substitution using $g_x=4sg/3$ and $s_x=1-s^2$ on the bounce gives
$$
\begin{aligned}
 R_x &= \epsilon(d s g R+s^2 V),\\
 V_x &= -c g R-\epsilon(d^2g^2R+d s g V).
\end{aligned}
\tag{5}
$$
Indeed the derivative of $g/s$ is $g(7/3-1/s^2)$ there. For GR $d=0$ makes (5) immediate. The regular flow has trace zero. In the physical case $V=g u/3$, and (5) follows directly from (2), including at $s=0$. For the pump-only control we choose analytic continuation of (5), equivalently analytic continuation of $R$ from the contracting side by uniqueness there and the identity theorem. Simply requiring bounded $R$ would leave matching freedom. For instance changing $V(0)$ by $\delta$ on the positive side changes $R$ first by $\epsilon\delta x^3/3$ near zero, allowing even a $C^2$ join. The analyticity convention excludes this extra impulse. The sign-changing gradient is used as a finite Fourier mode ODE. No well-posed initial-value problem for an unrestricted field in an elliptic region is assumed.

Fix incoming $(R,S)=(a_0,S_0)$ at $-L$. The classically extracted longitudinal data on the bounce background are $(\Psi,u)=(a_0+r S_0/3,S_0)$. With (3) these give $p_i/\epsilon=m=a_0/r+S_0/3$. Replacing the extraction by (1) changes this to $a_0/r+S_0/(3o)$. The following labels denote outgoing **curvature**, always evaluated at $+L$.

| Label | Evolution | $p_i/\epsilon$ | $V_i$ |
|---|---|---|---|
| $G$ | contracting GR, matched $(R,S)$ | $a_0+S_0/3$ | $a_0+S_0/3$ |
| $P$ | contracting GR, matched $(R,p)$ for the pump step | $m$ | $m$ |
| $B$ | bouncing pump, $A=1$ | $m$ | $2a_0/r+S_0/3$ |
| $D$ | bouncing pump, $A=\Omega$, classical extraction | $m$ | $S_0/3$ |
| $F$ | bouncing pump, $A=\Omega$, corrected extraction | $a_0/r+S_0/(3o)$ | $S_0/(3o)$ |

Here the label $B$ for an output is separate from the shift variable in (1). The split is the exact telescoping identity
$$
 F-G=(F-D)+(D-B)+(B-P)+(P-G).
\tag{6}
$$
Only the gauge extraction changes in $F-D$, only the gradient in $D-B$, only the homogeneous coefficients at fixed canonical data in $B-P$, and only the GR input conversion in $P-G$. Including the background dependence of conversion gives $B-G$ instead of $B-P$. The same identity holds for differences of squared moduli. We give both conventions to expose the size of the boundary term. $P$ is an intermediate control with the canonical momentum set to its value in $B$.

The corrected and classical extractions describe different estimates of the state from identical uniform-field data. There is no inference that both maps preserve a fixed quantum normalization. In fact (3) gives $dR\wedge dp=\epsilon\,dR\wedge dS/(3o)$ at entry with the corrected extraction. At fixed canonical data from the outset there is no conversion to perform, and the two deformed propagations coincide. This distinction prevents a comparison of two gauges of a single solution from being mistaken for particle production.

### Reconstruction inside the high-density interval

There is also an exact test without changing the incident state at all. Propagate the physical mode to a clock reading $\tau$ and give an observer its uniform-field pair $(R,S)$ there. Compare two predictions of the outgoing curvature using the *same* deformed propagator. One recovers $u$ correctly, using the derivative prescription if necessary. The other uses $u_{\rm est}=S$. Write $U(x,y)$ for the fundamental matrix of (5) in the physical case, and $w=(R,V)^t$. The latter prediction uses
$$
 w_{\rm est}(L)=U(L,\tau)
 \begin{pmatrix}1&0\\0&\Omega(\tau)\end{pmatrix}
 U(\tau,-L)w(-L).
$$
This map has determinant $\Omega(\tau)$ since every $U$ has determinant one. At either sign change the estimated transfer has rank one. In the middle, at $\tau=0$, the operation sends $(R,V)$ to $(R,-V)$. Because $s$ is odd and $g$ even, $(R(-x),-V(-x))$ solves (5) whenever $(R(x),V(x))$ does. Uniqueness gives the exact predicted outgoing pair $(a_0,-V_i)$ at $\tau=0$. Denote this curvature estimate by $\mathcal T=a_0$.

Thus the projection error $F-\mathcal T$ is precisely the net change of curvature on the true solution. The reversal is a property of an incorrect reconstruction from a snapshot. The physical solution continues without a reset. In particular this anti-symplectic operation cannot model a Hamiltonian time evolution of the scalar. We compare this error to the same full-interval $B-P$ and $B-G$ as benchmarks, separately from the entrance decomposition (6).

## 5. Transfer coefficients and thresholds

Set
$$
I=2(L-r),\qquad J=\int_0^L\cosh^{4/3}x\,dx,\qquad j=J/W,\qquad
K=3L/2-\tfrac9{16}(1-e^{-8L/3}).
$$
For an output $Z$ let $C_Z$ be the coefficient of $\epsilon$ in $Z=a_0+\epsilon C_Z+O(\epsilon^2)$ at fixed $L$. We prove a uniform error bound below. At order zero, $R=a_0$, $V=V_0=V_i-c a_0\int_{-L}^x g$. Integrate the first line of (5) with these functions. On a symmetric bounce $\int_{-L}^L s g=0$, $\int_{-L}^L s^2=I$, and the two incomplete integrals of $g$ at $x,-x$ sum to $2j$. Thus $\int_{-L}^L s^2\int_{-L}^x g=I j$. For GR the nested integral is $\int_0^{2L}(2L-y)e^{-4y/3}\,dy=K$. The result is
$$
\begin{aligned}
 C_G&=2L(a_0+S_0/3)-K a_0, & C_P&=2Lm-Ka_0,\\
 C_B&=I[(2/r-7j/3)a_0+S_0/3],\\
 C_D&=I[j a_0+S_0]/3, & C_F&=I[j a_0+S_0/o]/3.
\end{aligned}
\tag{7}
$$

### Two distinct transitions

The entire projection response satisfies
$$
 F-D=(1/o-1)D(0,S_0)
\tag{8}
$$
by linearity, where $D(0,S_0)$ denotes the output for input curvature zero. For $a_0=0$ the leading projection difference is $I(1/o-1)S_0/3$, while the leading background difference is $-2r S_0/3$ for either matching. Their ratio in modulus is the one in the theorem. The condition for it to exceed one reduces to
$$
 (L-r)(1-o)>ro
 \quad\Longleftrightarrow\quad 2L(1-r^2)>r
 \quad\Longleftrightarrow\quad \sinh(2L)<4L .
$$
The function $\sinh(2L)-4L$ starts at zero, has negative initial slope and strictly positive second derivative for $L>0$, and tends to infinity. The verified signs at 1.088 and 1.089 locate its unique positive root. Both points are in the allowed domain, since $\sinh(1)>1$. One can fix $S_0=o$ to keep the actual longitudinal input bounded even as $o\downarrow0$. The ratio is unchanged. Divergence of the ratio in this limit reflects the loss of one input datum, not a divergence in (2).

For $a_0\ne0$ the gradient change has a different transition,
$$
 C_D-C_B=2I(4j/3-1/r)a_0.
$$
The derivative of $4J/3-W/r$ is $W(1-r^2)/r^2>0$. The certified opposite signs at $L=1.86,1.87$ give a unique leading zero in that interval. This effect would contaminate the projection comparison if one attributed the whole change of the Mukhanov equation to the definition of its variable. The leading projection response also stays the same if one first changes extraction with $A=1$ and then changes $A$, since the $S_0$ coefficients of $C_B,C_D$ agree.

### A controlled dilute-endpoint limit

As $L\to\infty$, $1/r-1$ and $1/o-1$ are $O(e^{-2L})$. Also
$$
 W(j-3/4)=\int_0^L (1-\tanh x)\cosh^{4/3}x\,dx-3/4=O(1)
$$
by differentiating $\cosh^{4/3}x$ and bounding the integrand by $2e^{-2x/3}$. Hence (7) yields
$$
 C_B-C_P,\ C_B-C_G \ \longrightarrow\ -17a_0/16-2S_0/3,\qquad
 C_D-C_B=O(L/W).
$$
For fixed data the errors in the coefficients are $O(\epsilon L^2)$ as shown next. By (8), $(F-D)/\epsilon=O(Le^{-2L})$ if $\epsilon L^2\to0$. Thus when $17a_0/16+2S_0/3\ne0$ the ratio of the absolute **amplitude** changes goes to zero. The same statement for power follows if $\operatorname{Re}[\overline{a_0}(17a_0/16+2S_0/3)]\ne0$, by factoring the power difference or expanding (7). These conditions exclude cancellations. The limit requires taking $k$ small together with the endpoint dilution. The mode amplitude may be scaled down with $L$ to maintain linearity. In particular it would be unjustified to infer the same limit at fixed physical initial state and fixed nonzero $k$.

The snapshot test has a different limit even with the same endpoints. For $(a_0,S_0)=(1,0)$ the entry corrections vanish in $F-D$, whereas $(F-\mathcal T)/\epsilon=I j/3+O(\epsilon L^2)=(L-1)/2+o(1)$ in the joint limit. Since $(B-P)/\epsilon\to-17/16$, the absolute ratio grows as $8L/17$ for amplitudes and powers. For power, all outputs tend to one, so the sums of the two real amplitudes multiplying each difference tend to two. Suppression of an entrance correction places no uniform bound on reconstruction errors in the interior.

## 6. Remainders and finite-band certificate

Let $0<\epsilon\le E_*$ and $A_0=|a_0|$. We use $E_*=10^{-6}$ for the numerical claims. Since $\int_{-L}^L g\le 2$ (on the bounce $g\le\cosh x/\cosh L$, on GR the integral is below $3/4$), we have $\sup |V_0|\le v=|V_i|+2|c|A_0$. Larger upper bounds for $v$ are allowed. Write $X=\sup|R-a_0|$, $Y_1=\sup|V-V_0|$. Equations (5), $g^2\le g$ and $|d|,|s|\le1$ imply
$$
\begin{aligned}
 X &\le E_*[2(A_0+X)+2L(v+Y_1)],\\
 Y_1 &\le 2|c|X+2 E_*[A_0+X+v+Y_1].
\end{aligned}
\tag{9}
$$
Set $a=1-2E_*$, $b_*=2LE_*$, $h_*=2(|c|+E_*)$. If $a>0$ and $\Delta=a^2-b_*h_*>0$, the inverse matrix has nonnegative entries. Thus bounds $\widehat X,\widehat Y$ are obtained by multiplying $(E_*(2A_0+2Lv),2E_*(A_0+v))^t$ by
$$
 \Delta^{-1}
 \begin{pmatrix}a&b_*\\h_*&a\end{pmatrix}.
$$
Integrating the first equation of (5) after subtracting its zeroth-order integrand proves
$$
 \left|\frac{Z-a_0}{\epsilon}-C_Z\right|
 \le 2\widehat X+2L\widehat Y .
\tag{10}
$$
This argument controls the whole interval including the three exceptional times. For the joint limit take $E_*=\epsilon$. For fixed input shapes $v$ is bounded for large $L$, $\Delta\to1$ and both upper bounds are $O(\epsilon L)$, proving the error estimate used in Section 5.

For the complex test set $a_0=1$, $S_0=(-3+i)/4$. The real part of this shear selects the constant longitudinal solution of the GR zero-gradient limit, since $\Psi=3/4$, $u=-3/4$ then solve (2) with $s=-1$. The imaginary part adds independent data. The overall amplitude is arbitrary. The squared modulus measures the curvature power transfer relative to the input, or equivalently the sum over two real quadratures. No vacuum prescription is used. A common factor $k^3/(2\pi^2)$ in spectral power cancels in ratios. With $z_Z=(Z-1)/\epsilon$ one has exactly
$$
 (|Z|^2-1)/(2\epsilon)=\operatorname{Re} z_Z+\epsilon |z_Z|^2/2.
$$

Every entry in the following table encloses **both** $\operatorname{Re}(Z_1-Z_2)/\epsilon$ and $(|Z_1|^2-|Z_2|^2)/(2\epsilon)$, or the indicated ratio taken separately for each of these statistics. Endpoints are outward rational bounds valid throughout the band.

| Difference or ratio | $L=0.95$ | $L=3$ |
|---|---|---|
| Projection $F-D$ | $(-1.007,-1.006)$ | $(-0.021,-0.019)$ |
| Background $B-P$ | $(-0.825,-0.824)$ | $(-0.711,-0.707)$ |
| Gradient $D-B$ | $(-0.372,-0.370)$ | $(0.138,0.141)$ |
| Background including conversion $B-G$ | $(-0.157,-0.155)$ | $(-0.682,-0.677)$ |
| Projection divided by $B-P$ | $(1.21,1.23)$ | $(0.026,0.031)$ |
| Projection divided by $B-G$ | $(6.4,6.5)$ | $(0.027,0.032)$ |

For $a_0=0,S_0=1$ the absolute amplitude ratio is in $(1.64,1.65)$ at $L=1$ and $(0.176,0.178)$ at $L=2$. These are linear transfers, with no division by zero incoming power. A finite ratio above one compares two small *changes*. It does not assert an order-one fractional change of a unit incident curvature.

For the separate snapshot test $(1,0)$ at $L=4$, the same band gives both $(F-\mathcal T)/\epsilon$ and $(|F|^2-|\mathcal T|^2)/(2\epsilon)$ in $(1.511,1.512)$. The ratios in modulus to the corresponding changes for $B-P$ and $B-G$ are all in $(1.32,1.35)$. Here $o>0$ and $S_0=0$, so there is no enhancement from dividing a nonzero incoming shear by a small number.

### Reproducing the enclosures

`verify_all.py` uses only integers and rational fractions. Polynomial checks equate coefficients in the gauge variations, the constraints, the scalar field equation, the regularization, Wronskians and selected integral and threshold identities. The remaining proof uses the explicit algebra above. The numerical certificate proceeds as follows.

* For $0\le x\le12$ the degree-80 Taylor sum of $e^x$ is a lower bound. The missing tail is at most $(x^{81}/81!)/(1-x/82)$ by a geometric series. Negative arguments use reciprocals. Outward rounding where used is to multiples of $2^{-100}$. Integer cube comparisons enclose the cube root of $\cosh^4 x$.
* For $j$ use composite Simpson quadrature with 256 equal subintervals of $[0,L]$. We invoke the standard Simpson error theorem for a $C^4$ integrand with an even number $N$ of subintervals, with bound $L(L/N)^4\sup |g^{(4)}|/180$. To see the derivative bound, write $g^{(m)}=g P_m(s)$, $P_0=1$. Then $P_{m+1}=(1-s^2)P'_m+(4/3)sP_m$. The degree is at most $m+1$ and the sum of absolute coefficients grows by at most $2m+4/3$. Use $\prod_{m=0}^3(2m+4/3)$ since $g\le1$. All nodes are enclosed by repeated outward multiplication of an exponential step.
* Apply (7), then (9)–(10) with the sum of component magnitudes bounding $|V_i|$. Enlarge each component of the linear coefficient by the error radius. Apply the exact power identity with the interval $[0,E_*]$ for its last factor. Divisions require a certified nonzero denominator. Direct exponential bounds give the shear threshold signs, and $j,r$ give the gradient signs. The finite-band gradient differences in real amplitude at the two bracketing points also retain their signs.
* Ten negative controls independently alter the shift law, the curvature variation, the momentum constraint, the spatial derivative coefficient, the redshift derivative, the pump regularization, the input projector, the pump initial datum, the bounce reflection and the error bound. Each must fail at the designated identity or enclosure. These controls test the calculation within its assumptions.

## 7. What remains open

The [posing review, Section 3.1](https://arxiv.org/pdf/2301.10215) asks about the gauge approximation in a theory with quantum geometry. Our result is a test of extraction and propagation **conditional on a particular effective gauge action**. The known ingredient is the deformed set of scalar combinations and mode equation. The contribution here is the regular transfer comparison, including the entrance-data dependence, analytic thresholds, two matchings and finite-band error control. We make no priority claim for the gauge formulas themselves.

In particular the canonical $a,\psi,B,E$ need not coincide with variables of an emergent spacetime metric. [arXiv:2507.14358, Eqs. (214)–(216)](https://arxiv.org/pdf/2507.14358) exhibits the inverse metric and the singular behavior that can result at a change of sign of the structure function. See also [arXiv:2507.08116](https://arxiv.org/abs/2507.08116) and the discussion of corrections to perturbed variables in [arXiv:2409.06441, introduction](https://arxiv.org/pdf/2409.06441). Smoothness of (2) as an ODE does not resolve this geometric issue. Reduced-phase-space calculations using dust, such as [arXiv:2005.00883](https://arxiv.org/abs/2005.00883), and the late-time scalar equation in [arXiv:2101.07659, Section 10](https://arxiv.org/pdf/2101.07659), do not serve here as derivations of (1)–(3).

A full answer still needs a common full-LQG construction fixing the relational metric and matter observables, their symplectic normalization and the scalar generator on a semiclassical state through the high-density regime. It must justify the continuation, control truncation errors at the order being compared and specify which initial state and matching correspond to primordial modes. In particular the calculation gives no evidence that a dressed-metric or hybrid implementation actually initializes its scalar using the uniform-field shear tested here. The cancellation in $R$ and the dependence on the second datum explain why a large correction to an auxiliary potential, considered alone, cannot settle the card.
