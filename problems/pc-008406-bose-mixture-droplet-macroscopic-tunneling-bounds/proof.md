# A certified droplet fold and the probability of escape before atom loss

**PC-8406 (PC-008406) · Partial Result · 30 December 2026**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

A lifetime for losing a substantial fraction of a condensate can be misleading when a tunneling experiment has only a few atoms to spare. For the three-dimensional locked-density model of [1], I certify a local fold of the positive stationary branch, its constrained stability change, the breathing inertia and the loss integral on the full radial half-line. A scale variation and the sharp Sobolev inequality give a lower bound on three-body loss for **every** stationary local minimum in this model. I use it to bound escape with a discrete loss process, allowing unknown alignment of the critical number with the atom lattice, extra downward drift and history-dependent rates. For an illustrative potassium calibration the probability of an exit in the action band $8\le B\le24$ is below $9.0\,10^{-6}$ per passage even with twice the prefactor of [1], **conditional on the rate envelope and loss assumptions below**. In a weak-attraction scaling limit the competition worsens on dilution. A separate time bound quantifies why seeing the expansion above threshold can be harder still.

The stationary claims are computer-assisted theorems about a specified differential equation. The probability theorems are implications for specified dynamical models. The calculation does not establish a semiclassical error bar for an open quantum system or report experimental evidence.

## 1. The two thresholds

Use length $\xi$ and time $\tau$ from [1, Eqs. (8)–(10)], and suppress tildes on field variables. Write $\nu=\widetilde N$ and reserve $N$ for the total physical atom count in the droplet. Put $n_0=n_1^{(0)}+n_2^{(0)}$. The locked theory has $N=\eta\nu$ with $\eta=n_0\xi^3$, by the saturation ratio and the definition of $\tau$ in [1]. For a real positive stationary profile $P$, define

$$
 T=\tfrac12\int|\nabla P|^2,\qquad A=\int P^4,\quad H=\int P^5,\quad
 L=\int P^6,\quad \nu=\int P^2,\qquad E=T-\tfrac32 A+H .
$$

All spatial integrals without limits are over $\mathbb R^3$. In particular $L$ includes the angular factor. The stationary equation with $\mu=-k^2/2$ is

$$
 -\tfrac12\Delta P-3P^3+\tfrac52 P^4=\mu P . \tag{1}
$$

The target is the loss of the local well at a turning point of $\nu(\mu)$. The sign change of $E$ relative to the infinitely dilute gas is a different condition. [1, Fig. 1 and accompanying text] already separates them. A more recent energy-crossing calculation [4, Table 9] near 22.65 does not locate the turning point. Uniformly dilating any fixed-mass profile to infinite size gives energy tending to zero.

### Theorem 1. Local fold and mode

There exists a smooth positive, decaying radial branch of (1) with a strict nondegenerate minimum of $\nu$ at the following point. Bounds are rounded out.

| Quantity | Enclosure |
|---|---|
| $k_c$ | [0.3500732577363834, 0.3500732577363835] |
| $\mu_c$ | [−0.0612756428910822, −0.0612756428910821] |
| $\nu_c$ | [18.650055194173, 18.650055194176] |
| $D=\nu''(\mu_c)$ | [2191.8140627, 2191.8140636] |
| $L_c$ | [0.321017096106, 0.321017096107] |
| $m$ in (5) below | [2335.62484, 2335.62491] |

The solution has $E>0$. For small $\nu-\nu_c>0$ the side with $\mu<\mu_c$ is a constrained local minimum modulo translations and constant phase. The other side has one constrained negative direction. At the fold the extra constrained zero direction is radial and simple. Section 2 derives the leading small-oscillation frequency of this mode directly from the field linearization. Uniqueness here is local. No exclusion of remote branches is needed.

**Construction.** In $s=kr$ let $w=sP$, $v=w'$ with prime here meaning $d/ds$. Then

$$
 w''=sF(P),\qquad F(P)=P+k^{-2}(5P^4-6P^3).
 \tag{2}
$$

Start the inner solution with $w(0)=0,v(0)=a$, and the outer with $e^s w(s)\to b$ at infinity. At $s=1$ let $G=(w_i-w_o,v_i-v_o)$. Compute $\nu$ on the two pieces as the sum of $4\pi k^{-3}\int w^2 ds$ with positive integration orientation even off the matching locus. With coordinates $(a,b,k)$ define

$$
 M=G_{(a,b)},\quad t=(-M^{-1}G_k,1),\quad
 f=(G,\nabla\nu\cdot t).
$$

Here $t$ has three components. The interval construction in Appendix A proves $M$ invertible and isolates a zero of $f$. Along the matched curve $t$ is the tangent with last component one. Hence $D=(\nabla f_3\cdot t)/k^2$ at the zero. The sign of $D$ proves the fold.

**Index.** The real and imaginary linearized operators at fixed multiplier are
$$
 L_+=-\Delta/2-\mu-9P^2+10P^3,\qquad
 L_-=-\Delta/2-\mu-3P^2+\tfrac52P^3 .
$$
The positive zero eigenfunction $P$ of $L_-$ implies $L_-\ge0$ with a simple zero, for example by the ground-state transform. In the radial real sector the Dirichlet zero-energy Jacobi solution is proportional after radial conjugation to $Y=w_a$ from the origin. It solves
$$
 Y''+\left[(18P^2-20P^3)/k^2-1\right]Y=0 .
$$
The bracket is bounded above by $2.16/(0.350)^2-1<4\pi^2$ since $P>0$. Consecutive zeros are more than $1/2$ apart by the Dirichlet Poincaré inequality. With $Y(0)=0,\ Y'(0)=1,\ Y(1)<0$ there is exactly one zero in $(0,1)$. On $[1,\infty)$ the exterior Jacobi field $Z=w_b$ is positive and $YZ'-Y'Z>0$ at 1, as certified below. Thus $Y/Z$ decreases from a negative value. There are no further zeros and the nonzero Wronskian excludes a decaying zero eigenfunction. Half-line Sturm oscillation [5] gives exactly one negative eigenvalue in this sector. The potential is smooth, bounded and tends to a strictly positive constant in the Schrödinger operator.

For completeness $P$ is strictly decreasing. The certificate gives $0<P<0.7$ and $a>0.60$. The radial force in the original $r$ variable is $g(P)=P(k^2-6P^2+5P^3)$. It is negative at $a$, with a single change from positive to negative as $P$ increases through the small root on this range. The profile starts by decreasing. At a first later zero of $P_r$ it would need $g(P)\ge0$. But then $\tfrac12P_r^2-\int_0^P g(z)dz<0$, impossible since this expression decreases with derivative $-2P_r^2/r$ to zero. Hence the translation mode $P_r$ in angular momentum one has no interior zeros and is the ground radial mode there. Higher angular momenta add a strictly positive centrifugal difference. These facts also follow from the corresponding ground-state transform applied to $-P_r$.

On the radial branch $L_+ P_\mu=P$, and $\langle P,P_\mu\rangle=\nu'/2$. When this last number is nonzero, split the real radial form into the mass tangent $P^\perp$ and the form-orthogonal span of $P_\mu$. A negative $\nu'$ uses up the only negative direction in that span. A positive $\nu'$ leaves the negative direction on the tangent. At zero slope the constrained kernel is exactly $\mathbb R P_\mu$ by invertibility, and the constrained form is nonnegative by continuity from the minimum side. The index persists locally before imposing the constraint by the gap at zero in the radial sector. The signs, positivity and monotonicity persist by smooth dependence, including the tail estimates. The essential spectra start at $-\mu>0$ by relative compactness of the decaying potentials. The positive gap off the symmetry directions controls the $H^1$ norm there by boundedness of the potentials. Taylor expansion on the fixed-mass manifold with center and phase fixed gives the asserted local minimum. One can fix these symmetries by orthogonality to the three translations and $iP$, whose Gram matrix is nonsingular. This argument concerns the single locked complex field.

### Theorem 2. Loss bound from stability

For every nonzero localized stationary local minimum of this model, and for its fold limit,
$$
 L\ \ge L_* =
 \left[\frac{0.16}{1.35}\frac{3}{2}(\pi/2)^{4/3}\right]^{3/2}
 \ \in [0.18495069,0.18495070].                                    \tag{3}
$$
This bound needs no assertion that the critical profile stays fixed over a finite measurement window.

**Proof.** Apply the mass-preserving scale $P_q(x)=q^{3/2}P(qx)$. Its energy is $q^2T-\tfrac32q^3 A+q^{9/2}H$. The first derivative vanishes and the second is nonnegative at 1, so
$$
 T=\tfrac94(A-H),\qquad -\tfrac92 A+\tfrac{45}4H\ge0.
$$
Consequently $H/A\ge2/5,\ T\le1.35A,\ L\ge H^2/A\ge0.16A$. The sharp three-dimensional Sobolev inequality [6] gives $T\ge\tfrac32(\pi/2)^{4/3} L^{1/3}$. Combining proves (3). This is a lower bound with no claim of optimality.

To finish the energy assertion in Theorem 1, (1) and the first scale identity give
$$
 -\mu\nu=(3A-H)/4,\qquad E=(3A-5H)/4 .
$$
At the fold $A\ge 2k^2\nu/3$ and $H/A\le\sqrt{L/A}<0.6$ by the certificate. Thus the local minimum is on the energetically metastable side near this point.

## 2. Normalization and a frequency test

Let $\epsilon=\nu-\nu_c$ and $h=(2\epsilon/D)^{1/2}$. Use a soft coordinate $X$ agreeing to first order with $\mu-\mu_c$ on the stationary curve and with tangent $P_\mu$. The leading reduced energy at fixed mass, up to a function of $\epsilon$, is
$$
 V(X)=\epsilon X-\tfrac{D}{6} X^3.                                       \tag{4}
$$
Indeed in a real radial fixed-mass chart one may eliminate the coercive complement of $P_\mu$ by the implicit function theorem. Local coordinates are the mass, the $P_\mu$ component of the displacement divided by $\|P_\mu\|^2$, and that complement. They are regular since $P\perp P_\mu$. Along the stationary curve the reduced energy has $V_X=0$ and $V_\nu=\mu$ before subtracting any mass-only function. Differentiating these identities once along $\mu$ gives $V_{XX}=0$, $V_{X\nu}=1$ at the fold. Differentiating $V_X=0$ again gives $V_{XXX}=-D$. This static Taylor argument fixes the coefficients. The bounce calculation additionally assumes soft-mode dynamics as in [1].

Choose $\lambda=2(X+h)$ measured from the leading well minimum. At the fold define $\sigma=\partial_\lambda(P^2)=P P_\mu$. Solving radial continuity with regular flux at zero gives the kinetic energy $m\dot\lambda^2/2$, in dimensionless time before the overall $\eta$, with
$$
 m=4\pi\int_0^\infty
 \frac{\left[\int_0^r y^2 \sigma(y)\,dy\right]^2}{r^2 P(r)^2}\,dr.           \tag{5}
$$
Explicitly $P^2\theta_r=-\dot\lambda\,r^{-2}\int_0^r y^2\sigma(y)dy$, so the angular factor follows by integrating $P^2\theta_r^2/2$. The total first-order mass change vanishes. The inertia for $X$ is $4m$.

**Comparison with [1, p. 4, Eq. (13) and adjacent text].** The printed expression with $\pi$ in front of the squared radial integral works in (5) if its integrand uses $\partial_\mu(P^2)=2\sigma$. With the half derivative $P P_\mu$ stated there it would give $m/4$. I fix the convention by continuity and the printed cubic potential together. The value in (5) is about 4.27% above the quoted approximate 2240. This discrepancy in numerical values is much smaller than a factor of four. I make no inference about how that numerical estimate was obtained. The decaying solution in the sign convention of (1) requires a negative chemical potential.

### Independent check from the field linearization

In fact the leading frequency can be obtained without restricting the dynamics to the trial path. Let $Q$ project onto the radial mass tangent $P^\perp$ in real $L^2$. Write $R=(L_-\vert_{P^\perp})^{-1}$ there. Linearizing the field equation in co-rotating real and imaginary perturbations gives $\dot u=L_-v,\ -\dot v=L_+u$. Eliminating the phase for a nonzero mode gives the symmetric pencil
$$
 Q L_+ u=zR u,\qquad u\perp P,\qquad z=\widetilde\omega^2 .
$$
The phase component parallel to $P$ is then recovered from the second equation. The tangent test vector $U_\mu=QP_\mu$ equals $P_\mu$ at the fold. There
$$
 \langle P_\mu,R P_\mu\rangle=2m .
$$
Indeed write $R P_\mu=P\psi$. The identity $L_-(P\psi)=-(2P)^{-1}\nabla\cdot(P^2\nabla\psi)$ fixes the radial flux at twice that in (5). The ground-state form gives $\frac12\int P^2|\nabla\psi|^2=2m$. The inverse exists by the gap, and the form identity follows by approximation or the exponential tail with polynomially growing $\psi$.

To prove the existence of the mode, decompose $u=U_\mu+y$ where $y$ is orthogonal to $P$ and $U_\mu$. On that complement the pencil at $(\mu_c,0)$ is coercive by the index proof. The spaces can be identified locally by projecting from the complement at the fold, an isomorphism for sufficiently close projections. Their projections vary smoothly in $H^1$, and the inverse for $L_-$ can be continued by adding the projection onto $P$ before inversion. Thus the complement equation uniquely gives $y=O(|\mu-\mu_c|+|z|)$ in $H^1$ by bounded inversion of the form. The remaining scalar equation tested against $U_\mu$ has $z$-derivative $-2m$ at the fold, since the terms with derivatives of $y$ pair with the constrained kernel. Also, using $L_+P_\mu=P$,
$$
 \langle U_\mu,L_+U_\mu\rangle
 =-\nu'/2+\left(\nu'/(2\nu)\right)^2\langle P,L_+P\rangle .
$$
The implicit function theorem therefore yields the unique nearby soft root
$$
 z=-\nu'/(4m)+O((\mu-\mu_c)^2)
   =Dh/(4m)+O(h^2)
$$
on the minimum side. In particular it lies below the continuum for sufficiently small positive excess. This derivation also checks the factor of four associated with the choice of coordinate.

### Cubic bounce

In $\lambda$ the energy relative to the well is $U=(D/8)(h\lambda^2-\lambda^3/6)$. The harmonic angular frequency in this truncation is $\widetilde\omega^2=Dh/(4m)$. The zero-energy return trajectory has action
$$
 B=2\eta\int_0^{6h}\sqrt{2mU}\,d\lambda
   =\frac{8}{15}\eta m\widetilde\omega(6h)^2 .
$$
Here $\int_0^1 z\sqrt{1-z}\,dz=4/15$. Hence in the leading cubic model
$$
 B=C\eta\epsilon^{5/4},\quad
 \omega=\widetilde\omega/\tau=W\epsilon^{1/4}/\tau,\qquad
 C=\frac{3}{5}2^{21/4}\sqrt m\,D^{-3/4},\quad W=(D/(8m^2))^{1/4}. \tag{6}
$$
The enclosures are $3.44474825\le C\le3.44474831$ and $0.084183481\le W\le0.084183483$. They quantify interval error in the **coefficients**. Truncation error at nonzero $\epsilon$ is separate.

Eliminating the population gives an experimentally useful redundancy
$$
 B=(C/W^5)\eta(\omega\tau)^5,\qquad C/W^5\in[814747.53,814747.60].          \tag{7}
$$
This permits a frequency calibration independent of the atom-count offset. A test should also check $\omega^4$ against $N-N_c$. Calibration via (7) alone cannot independently verify both exponents. The predicted small-oscillation frequency is angular throughout.


## 3. What can happen before the next recombination?

The claims in this and subsequent sections are conditional. Define the physical excess $x=N-N_c=\eta\epsilon$, allowing $N_c$ to be nonintegral, and let $b$ denote a value of $B$. Then
$$
 \begin{aligned}
 u&=\eta^{1/5} C^{-4/5},\qquad x(b)=u b^{4/5},\qquad b(x)=(x/u)^{5/4},\\
 \omega(b)&=\Omega b^{1/5},\qquad \Omega=W/[\tau(C\eta)^{1/5}],\\
 \gamma(b)&=\Omega\sqrt{15/(2\pi)}\, b^{7/10} e^{-b}.
 \end{aligned} \tag{8}
$$
Here $\gamma$ is the rate convention printed in [1] after (13). The often used isolated cubic-well probability-width formula $\omega\sqrt{60b/(2\pi)}e^{-b}$ [7, Eq. (2.9)] is twice this. I keep a multiplier $f_0$ explicit. Neither choice supplies a rigorous upper bound on the actual open-system rate. The well barrier in oscillator units is $5b/36$. At $b=8$ this is only 1.11, a particularly marginal semiclassical example. Even $b=24$ gives only 3.33. The theorem allows arbitrary higher action cuts within any region where the hypotheses hold.

Use an **atom-loss** coefficient $K$ defined by $-\dot N=K\int n^3d^3r$ at the level of an instantaneous mean, with dimensional $n=n_0P^2$. An event removing three gives the event intensity
$$
 \lambda_3=\frac{K n_0^2\eta}{3}\,L,\qquad
 \lambda_*=\frac{K n_0^2\eta}{3}\,L_* .                                \tag{9}
$$
For only same-species events in state 1 replace $K$ by $K_{111}^{\rm cond}(n_1^{(0)}/n_0)^3$ for a locked profile. This uses the condensed-gas coefficient after any thermal factorial conversion. It does not divide by that factorial twice. The event count still requires division by three. Additional channels are permitted.

### Theorem 3. Sharp bound for a monotone passage

Fix $b_1>b_0>7/10$, $\ell=x(b_0),\,d=x(b_1)$. Count only a first candidate exit while $\ell\le x\le d$, conditional on entering this band still intact. Suppose the following bounds hold until leaving or stopping.

* $x$ is nonincreasing with fixed $N_c$. At designated loss events it falls by at least $q>0$. Other decreases may be arbitrary.
* These events have predictable intensity at least $\lambda_*>0$. The exit intensity is at most $g(x)=f_0\gamma(b(x))$. Use ordinary locally integrable intensities, no simultaneous counted exit and loss, and no explosion. Dependence on history, extra terminating events and early observation cutoffs are allowed.

For $J=\lfloor(d-\ell)/q\rfloor$,
$$
 \boxed{\displaystyle
 p_{\rm band}\le 1-\prod_{j=0}^J
 \frac{\lambda_*}{\lambda_*+g(\ell+jq)} .}                             \tag{10}
$$
This bound is uniform in the incoming excess and its alignment with the atom lattice. It is sharp over these hypotheses with free alignment. No fitting data enter this bound.

**Proof.** $g$ decreases because $b>7/10$. For $x\in[\ell+jq,\ell+(j+1)q)$ use as a value $V_j$ the right side of (10) through index $j$, with $V_{-1}=0$ below the band. Set the terminal value to one for exit, zero for failure. At a loss the value drops to at most $V_{j-1}$. Extra decreases cannot increase it. Its conditional drift while at $x$ is bounded above by
$$
 (1-V_j)g(\ell+jq)+\lambda_*(V_{j-1}-V_j)=0 .
$$
Equivalently one can compensate the two counting processes and discard nonpositive changes from other moves. The bounded stopped value thus bounds the probability of success up to any finite time, and passage to infinite time gives (10). At a cell boundary use the pre-event value for rates, assigning the boundary to the higher cell. Continuous downward crossings contribute only nonpositive changes. Equality is attained by starting at $\ell+Jq$, using exact jumps $q$ and racing independent constant exponential clocks at the indicated rates on each plateau. This also proves the formula directly in the elementary case. No equality is claimed at a fixed nonintegral experimental threshold.

In applying (9)–(10), $q=3$ refers to the designated recombinations. The floor follows from (3) for stationary minima, or more generally whenever $L(t)\ge L_*$ under the same loss law. This latter condition can in principle be checked independently of shape relaxation. The argument does not assume that one-body losses or atoms shed while rebalancing come in triples. A changing critical number or return flux into the droplet could break monotonicity.

### Corollary. Dilution can reduce the chance of seeing tunneling

In the equality process let $b_0,b_1$ be fixed. As $u/q\to\infty$ and $\sup g/\lambda_*\to0$,
$$
 -\log(1-p_{\rm packed})\ \sim\
 \frac{4 f_0\sqrt{15/(2\pi)}\,W}{5q\,C\tau\lambda_*}
 \int_{b_0}^{b_1} b^{1/2}e^{-b}db .                                    \tag{11}
$$
Indeed $\log(1+y)=y[1+O(\sup y)]$ uniformly for these nonnegative ratios. A monotone Riemann sum differs from its integral divided by $q$ by at most the first summand for the left-aligned packing, and $u\Omega=W/(C\tau)$. The integral arises from $dx=(4u/5)b^{-1/5}db$. For any cuts, including moving ones, there is also the nonasymptotic inequality
$$
 p_{\rm band}\le\frac{g(\ell)}{\lambda_*}
       +\frac{1}{q\lambda_*}\int_\ell^d g(x)\,dx .                      \tag{12}
$$

For fixed mass, fixed intraspecies lengths and small attraction detuning $\delta=|a_{12}+\sqrt{a_{11}a_{22}}|$ in fixed length units, [1, Eqs. (7)–(9)] gives $n_0\propto\delta^2,\ \xi\propto\delta^{-3/2},\ \eta\propto\delta^{-5/2},\ \tau\propto\delta^{-3}$. Thus $\lambda_*\propto K\delta^{3/2}$, $u\propto\delta^{-1/2}$, and $\Omega\propto\delta^{7/2}$. With fixed $K>0$, the optimal ceiling scales as $\delta^{3/2}$, even though the fractional loss lifetime grows faster than $\tau$. To keep a nonvanishing success probability in the fixed band requires $K=O(\delta^{3/2})$ or smaller in this family, by (12). This is necessary only. In particular the wider atom window does not offset the slowing motion.

One may even take $b_0\to\infty$ with $b_1=o(\eta)$ so that the action is large and the scaled excess tends to zero together. Equation (12) then gives
$$
 p_{\rm band}=O\!\left(
 [\delta^2 b_0^{7/10}+\delta^{3/2} b_0^{1/2}]e^{-b_0}/K
 \right).
$$
For example bound $\sqrt{b_0+t}\le\sqrt{b_0}(1+t/(2b_0))$. This uses a bounded rate multiplier throughout the moving band. A semiclassical error that is small *relative to the action* need not give such a multiplier. If only an exponent lower bound $\alpha b$ with fixed $0<\alpha<1$ is available and the same power prefactor is bounded up to a constant, the same proof works for sufficiently large $b_0$ with $e^{-\alpha b_0}$ instead. All of these implications require the stated envelopes.

## 4. Numerical benchmark and time to recognize an exit

For reproducibility take the rounded scales for the $^{39}\mathrm K$ states $|1,0\rangle,|1,-1\rangle$ at the illustrative detuning $B_{\rm field}-B_{\rm field,0}=-250$ mG of [1, p. 4]. Use $n_1^{(0)}=3.3\,10^{14}, n_2^{(0)}=4.9\,10^{14}$ in $\mathrm{cm}^{-3}$, $\xi=1.96\,\mu\mathrm m$, $\tau=2.4$ ms and $K=10^{-29}\,\mathrm{cm}^6/\mathrm s$. The verifier treats the displayed decimals as defining a scenario. Their precision does not suffice to locate the experimental fold within a few atoms. In particular $\eta=6174.21952$ and the formal $N_c\simeq115149.53$ should not be used as an absolute atom calibration.

The fold event rate from (9) is $4442.39\ {\rm s}^{-1}$ and the branch floor is $2559.44\ {\rm s}^{-1}$ to the shown precision. The fold fractional atom lifetime is about $8.64$ s, much longer than the time to lose ten atoms. For an alternate loss scenario, [2, Supplement, “Three-body losses”] gives $7\,10^{-28}\,\mathrm{cm}^6/\mathrm s$ with factor-two uncertainty for condensed state 1 alone. Using half that central value and no cross channels gives a floor of $5838.65\ {\rm s}^{-1}$ under the stated transfer to a locked mixture. The factor-two range is not a hard confidence bound. [3, Eq. (12)] illustrates the component-specific convention and the difficulty with dynamical imbalance.

The following are model outputs from (8) rounded for reading. The $b$-indexed rows are continuous excesses. Actual atom numbers sample this curve at discrete offsets.

| $b$ | excess atoms | $\omega$ in rad/s | $\gamma$ in $\mathrm s^{-1}$ |
|---:|---:|---:|---:|
| 8 | 11.2425 | 7.246 | $1.06226\,10^{-2}$ |
| 12 | 15.5502 | 7.858 | $2.58414\,10^{-4}$ |
| 16 | 19.5743 | 8.323 | $5.78890\,10^{-6}$ |
| 20 | 23.3999 | 8.703 | $1.23952\,10^{-7}$ |
| 24 | 27.0744 | 9.026 | $2.57931\,10^{-9}$ |

For example $x=12,16,20,24$ atoms give $\gamma\simeq 5.70\,10^{-3},1.71\,10^{-4},3.81\,10^{-6},6.66\,10^{-8}\ {\rm s}^{-1}$, respectively. Even a single triple can skip a large rate change.

**Upper bounds per passage.** All rows end at $b_1=24$. The numbers are rounded upward from (10). The last column uses the alternate component floor.

| $b_0$ | maximum occupied plateaus for pure triples | $f_0=1$ | $f_0=2$ | $f_0=2$, state 1 floor |
|---:|---:|---:|---:|---:|
| 8 | 6 | $4.499\,10^{-6}$ | $9.00\,10^{-6}$ | $3.944\,10^{-6}$ |
| 12 | 4 | $1.075\,10^{-7}$ | $2.15\,10^{-7}$ | $9.417\,10^{-8}$ |
| 16 | 3 | $2.380\,10^{-9}$ | $4.76\,10^{-9}$ | $2.087\,10^{-9}$ |
| 20 | 2 | $5.051\,10^{-11}$ | $1.011\,10^{-10}$ | $4.428\,10^{-11}$ |

Substitution of the original $C=3.38$ and $W$ from $m=2240,D=2190$ gives less than $9.26\,10^{-6}$ in the first doubled case. Even replacing the nominal intensity floor by one thousandth of itself gives less than $0.009$ in that case with the recomputed coefficients. The bound is insensitive to the small numerical shift for this comparison. Neither calculation counts possible exits below $b_0$ or above 24. I chose 24 to delimit the comparison window. Its value has no special physical significance.

### A time test independent of the tunneling hazard

Suppose at most $J$ designated losses are allowed before a stopping criterion fails, and their intensity is at least $\lambda_0$ until failure. The probability of remaining eligible for time $t$ is at most
$$
 Q_J(\lambda_0t)=e^{-\lambda_0 t}\sum_{j=0}^J\frac{(\lambda_0t)^j}{j!}.   \tag{13}
$$
Each successive waiting time, truncated by earlier failure, is conditionally dominated by an exponential of rate $\lambda_0$ by the conditional survival inequality. One may continue with artificial exponential clocks after failure, counting failure as the end of the current wait. Iterating conditional quantile coupling bounds the sum of $J+1$ waits by an Erlang variable. Integrating its density gives (13), decreasing in its argument. The same proof holds starting at a stopping time under the conditional intensity bound.

* **Following the well.** In the full band $[8,24]$, a phase integral of one radian at the instantaneous model frequency requires at least $1/\omega(24)>0.1107$ s. Six triples force departure even from the upper edge. Thus the probability of accumulating that phase while still in the band is at most $Q_5(280)<4\,10^{-112}$. This uses the loss floor and frequency bound alone. It diagnoses a severe failure of slow tracking in a passive sweep. A preprepared state need not wait one radian before an exit.
* **Seeing the motion.** Consider a separate, explicit readout model. Start at a zero-energy bounce exit $X=2h,\ \dot X=0$, with $h$ fixed by the exit population. Require the expanding trajectory to reach $X=3h$ before $N\le N_c$. Assume (4) governs the subsequent acceleration $4m X''=D X^2/2-\epsilon(t)$ in scaled time, with no velocity kicks and nonincreasing, still nonnegative detuning until crossing. The acceleration is initially nonnegative and remains so up to this marker. In physical time it is at most $(9/2)h\,\omega_{\rm exit}^2$. Moving the distance $h$ therefore takes at least $2/(3\omega_{\rm exit})$. Suppose the event intensity stays at least **half** the nominal floor during this movement until crossing or the marker. Ten triples exhaust even $x(24)$. Conditional on such an exit the probability of reaching the marker still above threshold is at most $Q_9(94)<3\,10^{-29}$, since $\lambda_* /(3\omega(24))>94$.

The second statement concerns a particular marker of resolvable motion. The half-floor after exit is an additional assumption, independent of (3), which applies to stationary minima. Fast density collapse of the expanding core, a measurement at exit, or dynamical kicks require a different bound. The cubic marker is expressed in a mode coordinate and needs an imaging calibration to be a laboratory observable.

## 5. Discriminating the mechanisms

A passive disappearance time alone cannot separate an unknown loss law, delay to visible expansion and escape. A possible test in a much lower-loss system uses the following observations.

1. Calibrate the fold and its uncertainty independently, including composition and field dependence. Record atom number in the **bound core** up to departure, excluding the unbound halo. If an expansion is classified after a delay, a lower confidence bound on the remaining population at classification above an upper bound on $N_c$ is a sufficient guard under monotone loss and fixed threshold. Using only a pre-event count needs a separate allowance for undetected jumps. A gas count including shed atoms cannot provide that guard.
2. Check the radial mode and the quartic frequency relation in independent preparations. Use fixed-population plateaus with known exposures, terminating at the first loss, exit or censoring. Record loss and abrupt radial departure separately. In a time-homogeneous competing-clock model at each setting $i$, total exposure $T_i$, exits $d_i$, and losses $l_i$ give a likelihood proportional to
$$
 \prod_i \Gamma_i^{d_i}e^{-\Gamma_i T_i}
              \lambda_i^{l_i}e^{-\lambda_i T_i}.
$$
This follows by multiplying survival and cause-specific intensity factors. Thus nuisance loss rates can be fitted separately, even if the exit count is zero. The formula needs accurate event labels, independent administrative censoring and inclusion of all eligible exposure. Delayed or missed labels require an observation model.
3. With several excesses compare (6) and (8) to a free-exponent action and a calibrated background-only model. In the leading model $\log[\Gamma/(\omega\sqrt B)]=\mathrm{constant}-B$, with a common intercept for fixed prefactor convention. Equation (7) supplies an independent frequency variable. For an illustration of the resolution burden, $d\log\gamma/dx=(7/8-5b/4)/x$ is about $-0.91$ per atom at $b=12$. For broad count errors integrate the rate over the count distribution. A common temperature-dependent thermal rate over the cubic barrier would instead have an exponent proportional to $\omega^6/T_{\rm bath}$, since the barrier is $5\hbar\omega b/36$. Vary temperature, preparation time and excitation amplitude and measure false positives. Above-threshold expansion alone does not identify a quantum process.

The dynamics seen in [2, Figs. 2–4] and modeled in [3] include loss, rebalancing and initial nonadiabatic motion. They are not a sample of such labeled exposures. No observation of tunneling, no exclusion of other early breakup channels, and no universal impossibility for other mixtures follows here.


## Appendix A. Certificate for the continuous boundary-value problem

This appendix supplies the mathematical part of the interval algorithm in [verify_all.py](verify_all.py). Its purpose is to bound the differential equation itself, including the tail and parameter derivatives. No finite box boundary condition, estimated discretization order or fitted profile is used.

### A1. Enclosures and jets

A scalar ball represents $[m-r,m+r]10^{-48}$ for integer midpoint and radius. Addition is exact. In products the increment before rescaling is bounded by $|m_1|r_2+|m_2|r_1+r_1r_2$. Integer floor division and two units of padding cover midpoint and radius rounding. Reciprocals use monotonicity on intervals excluding zero. Integer roots use exact comparisons of powers. The arctangent alternating series with Machin's identity encloses $\pi$. For $0\le x\le64$ use degree 44 for $\exp(-x/64)$ with remainder at most $1/45!<10^{-48}$, then raise to 64. The much smaller probabilities in (13) use an exact rational eighth power of an upper endpoint for $\exp(-x/8)$ before multiplication by the finite sum. Printed brackets round lower endpoints down and upper endpoints up.

For each side of the match use jets in increments $(\rho z,\rho y)$ to its amplitude $a$ or $b$ and to $k$, respectively, with $\rho=0.01$. The six entries are coefficients of $1,z,y,z^2,zy,y^2$, modulo total degree three. The sum of absolute values is submultiplicative. The base point ranges over the input box. The jets are actual derivatives there, with the factors of two for pure second derivatives restored in `jet3`. They are not finite-difference stencils. Analytic dependence follows from the contractions below, or by differentiating the integral equations, whose linearized fixed-point operators have norm less than one. Polynomial ODE continuation away from the origin preserves this dependence.

### A2. Data at infinity

Write $u(s)=e^{-s}$, $S=26$. On $s\ge S$ the decaying solution is the fixed point
$$
 w(s)=b u(s)+\int_s^\infty\sinh(t-s)\,R(w,t)\,dt,\qquad
 R=k^{-2}(5w^4/t^3-6w^3/t^2).                                         \tag{14}
$$
Take the supremum norm of the jet norm divided by $u$. Uniformly for $0.65<b<0.67,\ 0.350<k<0.351$ the $b$ jet has norm at most 0.68 and the $k^{-2}$ jet has norm less than 9. On the closed unit ball,
$$
 \|R\|\le9(5/S^3+6/S^2)u^3<0.09u^3,\qquad
 \|R_w\|\le 9(20/S^3+18/S^2)u^2<0.26u^2 .
$$
Convolution of $u^3$ with the displayed kernel gives $u^3/8$, and with $\cosh$ gives $3u^3/8$. Thus this is a strict contraction into the ball and both $w-bu$ and $v+bu$ have norm below $u^3$. In particular $w>0.64u$, $P<0.7$, and the $z$ coefficient of $w$ is positive. Set $I=-\int_s^\infty w^2 dt$ on this side. Then $\|I+b^2u^2/2\|\le u^4$, by factoring the difference of squares. The magnitude of $-\int_s^\infty t^2P^6dt$ is below $u^6$. These are precisely the initial paddings at $S$.

### A3. A validated Taylor step

On $s=s_0+h_0 t$, $0\le t\le1$, allow signed step $h_0$. Use degree $d=30$ series $p$ for $P$ and $F_j$ for the coefficients of $F(P)$. Use $D_j,C_j,E_j$ locally for the coefficients of $P^2,P^3,P^4$. For the first step at the origin,
$$
 p_0=a,\quad p_1=0,\qquad p_{i+2}=h_0^2 F_i/[(i+2)(i+3)] .
$$
Otherwise put $q_0=h_0/s_0$. Comparing coefficients in $(sP)''=sF(P)$ gives
$$
 p_0=w(s_0)/s_0,\quad p_1=q_0(v(s_0)-p_0),\qquad
 p_{i+2}=\frac{h_0^2(F_i+q_0 F_{i-1})}{(i+1)(i+2)}-q_0p_{i+1}
$$
with $F_{-1}=0$. Series norms sum the jet norms over powers of $t$. For finite series let $U(p,r)=\sum_{i+j>d}\|p_i\|\|r_j\|$. The routine `missing` forms this nonnegative sum using suffixes. For the finite degree-$d$ trial polynomial $p$ put $A_0=\|p\|,\ H_0=\|D\|,\ K_0=\|k^{-2}\|$. Bounds on the discarded powers of the trial products are
$$
 t_D=U(p,p),\quad t_C=U(D,p)+t_D A_0,\quad
 t_E=U(D,D)+t_D(2H_0+t_D),\qquad t_F=K_0(6t_C+5t_E).
$$
They follow by adding back the discarded part of each factor and applying the product norm inequality.

View the recurrence on coefficients beyond $d$ as a fixed-point map with lower coefficients fixed. Set $Q=|q_0|$ (zero at the origin), $\alpha=h_0^2/[d(d+1)]$, and
$$
 R_0=Q\|p_d\|+\alpha\big[(1+Q)(t_F+\|F_d\|+\|F_{d-1}\|)
                                      +Q\|F_{d-2}\|\big].
$$
This bounds the residual at zero tail. Indeed the first unknown coefficient has index $d+1$, so the force starts at $d-1$ or $d-2$ in the shifted term. The origin denominators only improve this bound. With $e=5R_0,\ R=A_0+e,\ J=1+K_0(18R^2+20R^3)$, the tail map on the radius-$e$ ball has Lipschitz constant at most $Q+\alpha(1+Q)J$, checked below $0.8$ on every cell. This proves invariance and contraction in the absolutely summable series algebra. For interval majorants take upper bounds in these formulas. All nonnegative majorant expressions are enclosed by interval operations. The fixed point solves the ODE on the open unit disk in $t$ and extends to the step endpoint by absolute convergence and the integrated equation.

The true omitted norms for $P^2,F$ are at most $t_D+e(A_0+R)$ and $t_F+Je$. For $P^4$ apply the same square rule to $D$ with its full omitted norm. For $P^6$ multiply the fourth and second powers, adding the omitted finite convolution and the two factor errors including their product. Evaluate $w$ at the endpoint as $sP$, and update $v,I$ and the sixth moment by integrating $sF,s^2P^2,s^2P^6$ with signed steps. With a weight $s^j$, a tail norm $T_0$ starting at $d+1$ contributes at most $|h_0|(|s_0|+|h_0|)^j T_0/(d+2)$. This also avoids differentiating a remainder at the endpoint.

The inner mesh takes one step of $1/8$, then four each of $1/32,1/16,1/8$. The outer mesh takes 20 backward steps of 1, four of $1/2$, eight of $1/4$ and eight of $1/8$. Both end exactly at 1. For signs on a whole cell, bound the polynomial by its constant plus the sum of negative lower endpoints or positive upper endpoints, then add the tail interval. This proves the profile and Jacobi signs used in Theorem 1 together with (14). In particular the sign tested on the outer cells is that of the $z$ jet of $P$, equal to $\rho Z/s$.

### A4. Locating a true fold

Use the closed infinity-norm box with radius $10^{-17}$ about
$$
 c=(0.60306106410712630282,\ 0.65887177447187897035,
      0.35007325773638341881)
$$
in $(a,b,k)$. The inverse in $t$ is checked on this box by interval division. For each coordinate $j$ compute
$$
 \partial_j t_{1:2}=-M^{-1}(\partial_j G')t,\qquad
 \partial_j f_3=(\partial_j\nabla\nu)\cdot t+\nabla_{a,b}\nu\cdot\partial_j t_{1:2},
$$
where $G'$ is the full two-by-three derivative and $t_{1:2}$ denotes the first two entries. Form a point matrix $C_0$ by rational inversion of the midpoint of the interval Jacobian followed by rounding. With $R_c=10^{-17}$, `certify_root` checks for every row
$$
 s_i=\sum_j \sup|(\mathrm{Id}-C_0 f'(\mathrm{box}))_{ij}|<0.001,
 \qquad \sup|(C_0 f(c))_i|+s_i R_c<R_c .
$$
Thus $x\mapsto x-C_0 f(x)$ is a contraction into this box. The first inequality implies $C_0$ nonsingular. Its unique fixed point is the required exact zero. The box evaluation encloses the scalar quantities at that zero. It is essential to use the **point** residual and **box** Jacobian separately.

### A5. Inertia without subtracting nearly equal total masses

Use $I=\int_0^s w^2dt$ inside and $I=-\int_s^\infty w^2dt$ outside. Let $\dot I$ denote differentiation in $k$ along the matched curve at **fixed $s$**, using $a'$ or $b'$ from $t$. Define
$$
 F_m=\tfrac12\left[\dot I+(s w^2-3I)/k\right],\qquad
 m=\frac{4\pi}{k^7}\int_0^\infty (F_m/w)^2ds .                           \tag{15}
$$
Indeed the physical-coordinate derivative at fixed scaled radius $r$ in (5) is $\partial_\mu=-k^{-1}d/dk$ applied to $k^{-3}I(kr)$. Its half, the inner flux, is therefore $-k^{-4}F_m$, with $1/2$ from $P P_\mu$. The two choices of $I$ differ by the full integral whose $k^{-3}$-weighted derivative vanishes **at the fold**. The outside expression avoids amplifying mass residuals by $1/w$ in the far tail.

On each cell form polynomials $f,g$ for $F_m,w$. The tail of $g$ is at most $R_s e$, with $R_s=|s_0|+|h_0|$. For a full omitted norm $e_D$ for $P^2$, the bound for $f$ is
$$
 \tfrac12 e_D R_s^2\left[
 |h_0|\big((|x'|+1)/\rho+3/k\big)+R_s/k\right]
$$
where $x'=a'$ or $b'$. This follows from coefficientwise integration in $I$ and multiplication by $s$. Use the stored integral at the left endpoint in local $t$, including its prior uncertainty. At the origin divide both polynomials by $t$ first since $g$ starts at degree one and $f$ at degree three. The same tail sums bound the shifted remainders. The exact constant terms vanish by regularity.

Obtain a trial polynomial $Q_m$ by formal division at zero. Bound the full residual $f-gQ_m$ by summing absolute coefficient bounds through the **entire product**, plus the two tail allowances $e_f+e_g\|Q_m\|$. Division by the verified positive lower bound for the denominator gives an error $e_q$ for the quotient. Integrate $Q_m^2$ by its coefficients, adding $e_q(2\|Q_m\|+e_q)$ on the unit interval and multiplying by $|h_0|$. The trial polynomial needs no convergence assumption.

For $s\ge26$ use $|b'|<4$, $\|w-bu\|\le u^3$ and $\|I+b^2u^2/2\|\le u^4$. In particular $|\dot I|\le 4(0.67)u^2+500u^4,\ |I|\le u^2/2,\ w>0.64u$. Substitution gives $|F_m/w|\le20(s+1)e^{-s}$. The squared tail integral is bounded by $400e^{-2S}[(S+1)^2+(S+1)+1]$. These estimates close the half-line computation including its differentiated boundary condition.

### A6. Scope of machine checking

The verifier recomputes the jets, zero isolation, sign conditions, integrals, coefficient and rate enclosures, packing cardinalities and the small Poisson tails. It re-runs consistency checks with eight deliberately corrupted inputs and requires the specified failures. These cover the root, binding versus fold, uniform density substitution, angular normalization, bounce return leg, atom spacing, event versus atom intensity and rate normalization. The proofs of the norm estimates, the functional analysis, the stochastic comparison, the series identities and the interpretation of external measurements are mathematical or physical inputs to be read with the program. There is no formal proof assistant dependency. Apart from the cited results, the analysis uses standard contraction and implicit function theorems, Sobolev embedding, compactness of decaying perturbations of the Laplacian relative to its resolvent, the variational principle and the compensator identity for counting processes.

## Sources and relation to prior work

1. [Quantum Mechanical Stabilization of a Collapsing Bose-Bose Mixture](https://arxiv.org/pdf/1506.08419), *Phys. Rev. Lett.* **115**, 155302 (2015), especially Eqs. (7)–(10), Fig. 1 and p. 4. Source of the field theory, soft-mode ansatz, $5/4$ law, approximate constants and nominal potassium scales.
2. [Self-bound quantum droplets in atomic mixtures](https://arxiv.org/pdf/1710.10890), *Phys. Rev. Lett.* **120**, 235301 (2018), Figs. 2–4 and supplementary loss measurements. Source of the loss-driven comparison and state-1 scenario.
3. [Dynamical formation of quantum droplets in a potassium mixture](https://arxiv.org/pdf/1912.09594), *Phys. Rev. Research* **2**, 013269 (2020), Sec. IV. Dynamical simulations with loss and balancing of the components.
4. [Ground-state solution of quantum droplets in Bose-Bose mixtures](https://arxiv.org/pdf/2604.00889), Table 9 and adjacent discussion. An energy-sign criterion for binding.
5. [Sturm Oscillation and Comparison Theorems](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/simon1.pdf), Theorem 3.5. Half-line Dirichlet index count.
6. [Best constant in Sobolev inequality](https://math.jhu.edu/~js/Math646/talenti.sobolev.pdf), theorem at the beginning, $m=3,p=2$. The normalization follows by evaluating the extremal $(1+|x|^2)^{-1/2}$.
7. [Numerical study of tunneling in a dissipative system](https://opus.bibliothek.uni-augsburg.de/opus4/files/41914/41914.pdf), *Phys. Rev. B* **41**, 2210 (1990), Eq. (2.9). Isolated cubic oscillator comparison.

The new claims proposed for scrutiny are the continuous fold and inertia certificate, the stability-based loss floor, and their combination with the sharp discrete-passage and timing bounds. The existence of a metastability interval, its breathing interpretation and the leading action exponent were already given in [1]. The search for prior work cannot certify priority.

