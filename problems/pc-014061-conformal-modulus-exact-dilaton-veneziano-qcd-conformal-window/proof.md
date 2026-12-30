# A spectral test for a chiral modulus at the Veneziano edge

**PC-14061 · Partial Result**

## 1. Question and result

Consider the proposed limiting CFT of massless fundamental-quark QCD at the lower edge of its conformal window. If the flat branch breaks
$SU(n)_L\times SU(n)_R$ to $SU(n)_V$, with $n=N_f$, one proposal for detecting it is to look for operators with dimensions linear in a large charge. There is considerably more information in *how a fixed quadratic charge is distributed among flavours*. This paper gives a three-sector subtraction in which even the finite, unknown four-derivative couplings cancel.

There are three levels to the result.

1. A sign inequality for the subtraction follows from the vectorlike QCD measure, with only regulator and limit conditions. It holds with or without a modulus.
2. In a classical pion-dilaton model the constrained energy can be minimized globally, including over inhomogeneous configurations. Here an asymptotically finite slope is equivalent to a vanishing scale-invariant quartic.
3. Under specified hypotheses on the flat branch and its large-charge expansion, the subtraction has a **strict, quantitatively fixed** large-charge limit. It also measures an overlap of two positive canonical gauge-field measures. The proof keeps the zero spatial harmonics. Dropping them would miss the leading lower bound.

### Charges and limits

Use a unit spatial $S^3$ and cylinder time. Charges $q_i$ count quarks minus antiquarks of flavour $i$ in units of one quark. Fix **all** these charges, with $\sum q_i=0$, including zero baryon charge. Write $\Delta(q)$ for the lowest cylinder energy above the vacuum, equivalently the lowest scaling dimension when state-operator correspondence applies. We do not fix separate left and right representations.

A profile $P$ is a symmetric probability distribution of finite rational support and rational weights, with second moment $m_2(P)=1$. Put

$$
 q_i=n L u_i,\qquad P=\frac1n\sum_i\delta_{u_i},\qquad
 m_j(P)=\int u^j\,dP(u).
$$

Take positive integers $L$, and common multiples $n$ giving even integer $q_i$, paired $+q,-q$, with an even number of zeros. For any finite list of profiles and rational mixture fractions this is possible. Write

$$
 e_P(L)=\lim_{\rm Ven}\frac{\Delta(q)}{n^2}.
$$

Here and below this means a limit of the normalized sector energies defining the endpoint, with $n,N_c\to\infty$, $n/N_c\to x_*>0$, **before** $L\to\infty$. The finite-rank notation can also be used for matching a sequence of effective theories. We do not presume that a finite-rank theory is exactly at the edge, or that it has an exact flat direction. Existence of the requisite endpoint limits and identification with fixed-point energies are hypotheses. A continuum and infrared scaling prescription for microscopic energies must give these same limits to apply the QCD inequality there. In particular a fixed lattice with bounded fermion occupation cannot be used for arbitrarily large charges.

For $P_t=(1-t)P+tR$ define

$$
 D_t(L)=e_{P_t}(L)-(1-t)e_P(L)-t e_R(L),\qquad 0<t<1
 \tag{1}
$$

for rational $t$. The following formulas specify the test.

**Theorem.** Under the measure assumptions in §2, $D_t(L)\ge0$ whenever the indicated finite limits exist. Under the separate chiral-cone hypotheses in §3 there is a single $s>0$ such that

$$
 \begin{aligned}
 e_P(L)&=sL-\frac{1-4s^2+2s^4(m_4(P)+3)}{32}\log L+C_P+o(1),\\
 \lim_{L\to\infty}D_t(L)&=4t(1-t)\,G_s(P,R),\\
 G_s(P,R)&=-\frac18\sum_{k=1}^\infty k^2
 \iint \sqrt{k^2-1+s^2(u-v)^2}\,d\eta(u)d\eta(v),
 \qquad \eta=P-R .
 \end{aligned} \tag{2}
$$

The log formula uses the matching-scale hypothesis of §3. The difference formula allows unspecified common scale dependence in the local coefficients, subject to the expansion in §3. The series converges absolutely after combining each shell. If $P\ne R$,

$$
 G_s(P,R)>\frac{s}{4}\int_{\mathbb R}
 \big[P((-\infty,x])-R((-\infty,x])\big]^2\,dx>0 .
 \tag{3}
$$

The coefficient of $\log L$ is at most $-1/64$. The only two-derivative constant in (2) is measurable as $s=\lim e_P(L)/L$. In particular, no separate decay constant or ultraviolet matching coefficient is needed to predict the difference once that slope is known.

For a concrete choice take

$$
 A=\tfrac12(\delta_{-1}+\delta_1),\qquad
 B=\tfrac34\delta_0+\tfrac18(\delta_{-2}+\delta_2),\qquad M=(A+B)/2.
 \tag{4}
$$

Use $16\mid n$. Then

$$
 \lim_{L\to\infty}\left[e_M(L)-\tfrac12(e_A(L)+e_B(L))\right]
 =G_s(A,B)>\frac{5s}{64}.
 \tag{5}
$$

The finite gap is per $n^2$, even though the individual normalized energies grow like $L$. For example, at the illustrative slope $s=1/2$ the limit is between $0.039406535967$ and $0.039406535968$. This value of $s$ is not a QCD input.

## 2. A microscopic sign and an overlap

Use a finite vectorlike regulator at zero theta angle and zero real chemical potential. Assume an ordinary nonnegative gauge measure $d\nu$ before quark integration, identical one-flavour operators, and a real one-flavour determinant $d_U(\theta)$ on each gauge configuration $U$ for imaginary quark chemical potential $i\theta/\beta$. Reality follows, for example, from $\gamma_5$-Hermiticity, since conjugating the determinant then leaves it unchanged. Assume a trace interpretation with independent temporal twists for the conserved vector flavour numbers, integrability permitting Fourier projection, and nonempty sectors. A common positive mass regulator may be taken to zero if the relevant limits exist. These are conditions on the regulator and trace, not a constructive existence claim for continuum QCD.

At fixed $U$ put $c_j(U)=\int_0^{2\pi}d_U(\theta)e^{-ij\theta}\,d\theta/(2\pi)$.
Reality gives $c_{-j}=\overline{c_j}$. Expanding the twisted trace in its integer charges and projecting each flavour separately gives

$$
 Z_P=\int W_P\,d\nu,\qquad W_P=\prod_i c_{q_i}.
$$

An overall common normalization is immaterial. A paired profile gives products of $|c_j|^2$, including $c_0^2$, hence $W_P\ge0$. At common $n,L$ the pair multiplicities are affine in the profile. Thus

$$
 W_{P_t}=W_P^{1-t}W_R^t,\qquad
 \frac{Z_{P_t}}{Z_P^{1-t}Z_R^t}
 =\int (W_P/Z_P)^{1-t}(W_R/Z_R)^t\,d\nu \le 1 .
 \tag{6}
$$

This also holds at zeros, by the product formula. The last step is Hölder's inequality. Taking $-\beta^{-1}\log$ and the ground-state limit gives (1) with the stated sign, first at fixed regulator where the trace exists. For a discrete spectrum bounded below with finite heat trace, factoring out the lowest Boltzmann weight proves this limit. Any common vacuum subtraction cancels. The inequality passes through any common positive energy rescaling and convergent succession of limits.

For $t=1/2$ the right side of (6) before the inequality is the integral of the geometric mean of two probability densities, their Hellinger affinity. With the same continuum and limit qualifications, (5) predicts its decay rate $-\log(\mathrm{affinity})/(\beta n^2)$ in the ground-state, endpoint and then large-$L$ limits, with time measured in sphere radii. No strict asymptotic sign follows from Hölder alone.

## 3. What is assumed about the branch

The following specify a conditional result and also define a calculation in a class of effective theories. They are stronger than the existence of an arbitrary conformal modulus.

* **Fields and metric.** There is a flat radial ray with a canonically normalized real compensator $r>0$ of dimension one and $U\in SU(n)$ transforming by $U\mapsto g_L U g_R^\dagger$. The only light fields that contribute to the order under consideration are $r,U$. On the unit cylinder the two-derivative Lorentzian density is

$$
 {\cal L}_2=\tfrac12[(\partial r)^2-r^2]
 +\tfrac{b_n^2}{2}r^2\,\mathrm{tr}(\partial_\mu U^\dagger\partial^\mu U),
 \qquad b_n>0,\quad s_n=(2b_n\sqrt n)^{-1}\longrightarrow s\in(0,\infty).
 \tag{7}
$$

  The trace is the ordinary fundamental trace, time has positive signature and $-r^2/2$ is the conformal curvature term at scalar curvature 6. There is no flat-space potential in (7). The chiral coset admits the bi-invariant metric with this one angular normalization. The $n$-dependence is a hypothesis about the relative pion and dilaton stiffnesses.
* **Dominance and expansion.** The normalized energies of interest are described through order $L^0$ by the stable constrained minimum of (7), the Gaussian ground energy about it and tree-level local terms of derivative order four. Work at fixed charges, with the usual collective-coordinate quantization of homogeneous modes. Higher orders, including shifts of the saddle beyond first order, are $o(1)$ after division by $n^2$ in the stated order of limits. No competing branch, extra charged light states or nonlocal heavy-sector effect contributes at this accuracy. Equivalently the results below compute the minimum and the first correction in this specified expansion. Its validity for the true ground state is a dynamical assumption.
* **Locality and matching.** The four-derivative terms are local chiral invariants polynomial in derivatives, counting curvature as two derivatives. Their coefficients can depend on the radius in field space and on $n$, and are common to the profiles. Power divergences are absorbed into local couplings with (7) and exact flatness imposed on the renormalized lower orders. The finite part of a regulator change at this order is local. For the individual log formula assume ordinary fixed-point matching at a scale $K\sim c\sqrt L$, $c>0$ common, with $K/\sqrt L\to c$ in sphere units. At that scale the finite four-derivative coefficients in normalized energies have finite limits, with no additional independent $\log L$ contribution. The scale is motivated by $r/n\propto\sqrt L$ below. Equivalently one can evaluate the Gaussian sum up to this scale after subtracting its power sums, plus finite local terms and $o(1)$. The difference formula needs only a common cutoff tending to infinity and locality through this order. The usual pure metric Euler and Weyl anomaly densities vanish on the round cylinder (curvature squares $12,12,36$ for Riemann, Ricci and scalar respectively). The compensator is constant on the solution. A chiral five-form term has no quadratic contribution on a background with only a time derivative, since its variation needs four antisymmetrized derivatives. There are no background field strengths.

These hypotheses specify the approximation independently of the charge-distribution identities to be proved. In particular neither the angular mass matrix nor the shape of the finite term $C_P$ is assumed. The typical derivative scale in the solution is order one for fixed bounded profiles. With $b_n^2 r^2$ of order $nL$, a factor of $n$ from a pion loop need not invalidate a $1/L$ expansion. This counting motivates the hypotheses but does not prove uniform control of QCD.

## 4. Global minimization and the quartic

It is useful to solve a slightly larger **classical** problem. Add $+\lambda r^4/n^2$ to the Hamiltonian density for $\lambda\ge0$, holding the kinetic terms fixed. Denote the volume of the unit sphere by $V$, let $I=\int r^2$ and use $\|H\|^2=\mathrm{tr}\,H^2$ for Hermitian matrices. Identify $q$ with its diagonal matrix. For a constant traceless diagonal generator $H$, vector flavour acts by conjugation. With $Y=-i\dot U U^\dagger$, the Noether pairing is

$$
 \mathrm{tr}(Hq)=b_n^2\int r^2\,\mathrm{tr}\{Y(H-UHU^\dagger)\}.
$$

This follows by taking the kinetic inner product of the velocity with $i(HU-UH)$. The angular kinetic energy is $T=b_n^2\int r^2\,\mathrm{tr}(Y^2)/2$. By Cauchy-Schwarz and $\|H-UHU^\dagger\|\le2\|H\|$,

$$
 |\mathrm{tr}(Hq)|\le\sqrt{2T}\,2b_n\sqrt I\,\|H\|.
$$

Use $H=q$ here and $\int r^4\ge I^2/V$. Dropping the other nonnegative kinetic and spatial gradient terms gives

$$
 E\ \ge\ \frac{\|q\|^2}{8 b_n^2 I}+\frac I2+\frac{\lambda I^2}{n^2 V}.
 \tag{8}
$$

This bound applies to arbitrary smooth configurations in the model with the specified charges. It is achieved at each $I>0$ by a spatially constant $r^2=I/V$ and

$$
 H=\frac{q}{4 b_n^2 I},\qquad U(t)=e^{iHt}W e^{-iHt}=e^{2iHt}W ,
 \qquad WHW^\dagger=-H .
 \tag{9}
$$

A permutation exchanging opposite charges, times a scalar phase chosen to make its determinant one, supplies $W$. Indeed $Y=2H$ and the diagonal charges are $4b_n^2 I H$. Minimization in $I$ makes this orbit solve the radial equation too. Conversely a flat-case minimizer saturates the gradient, kinetic and norm inequalities, so at positive $r$ it has the same form up to degenerate eigenspace choices. Sphere curvature and nonzero charge select a particular $r$ even on a flat branch.

Since $\|q\|^2=n^3 L^2$, with $z=I/n^2$ the minimum divided by $n^2$ is exactly

$$
 \min_{z>0}\left(\frac{s_n^2 L^2}{2z}+\frac z2+\frac{\lambda z^2}{V}\right).
 \tag{10}
$$

The expression is strictly convex and tends to infinity at both ends. At $\lambda=0$,

$$
 z=s_n L,\qquad E/n^2=s_n L,\qquad h_i=H_{ii}=s_n u_i,\qquad
 4b_n^2\,\mathrm{tr}(H^2)=1 .
 \tag{11}
$$

For fixed $\lambda>0$ put $z=L^{2/3}y$. Dropping the middle term for a lower bound and evaluating at the minimizer $y=(s_n^2V/(4\lambda))^{1/3}$ of the other terms for an upper bound gives, after the rank limit,

$$
 E_{\min}/n^2\ \sim\ 3(\lambda/V)^{1/3}s^{4/3}L^{4/3}/4^{2/3}.
$$

Thus even an arbitrarily small fixed positive quartic spoils a finite asymptotic slope in this model. The equivalence is exact for (10). Higher-derivative corrections need not be small on the positive-quartic orbit, so this comparison does not assert a universal converse for other theories.

## 5. Fluctuations at fixed charges

Return to $\lambda=0$. Use the rotating frame of (9). Its time generator is the energy minus $\mathrm{tr}(Hq)$, since the rotating coordinates subtract precisely the vector symmetry velocity. At fixed $q$ this subtraction is constant. At leading order $H$ is a Lagrange multiplier. More explicitly, writing the homogeneous grand energy plus $\mathrm{tr}(Hq)$ as

$$
 I/2-2b_n^2 I\,\mathrm{tr}(H^2)+\mathrm{tr}(Hq)
$$

gives stationary equations (11) and (9). Its first variation in $I,H$ vanishes there. Hence first-order shifts in those variables do not alter the first correction at fixed charge. The flat grand energy in the radial direction at the critical $H$ alone would not define a grand canonical ground state. The charge constraint is essential.

Write $U=e^{iHt}g e^{iHt} W$, $g=e^{iX}$, for traceless Hermitian $X$. The rotated time derivative acting on $g$ is $\dot g+i(Hg+gH)$. Through quadratic order its squared trace norm is

$$
 4\mathrm{tr}H^2+4\mathrm{tr}(H\dot X)+\mathrm{tr}\dot X^2
 -2\mathrm{tr}(H^2X^2)+2\mathrm{tr}(HXHX).
 \tag{12}
$$

For example, divide the derivative by $i$ and expand it as
$2H+\dot X+i\{H,X\}+\tfrac i2\{\dot X,X\}-\tfrac12\{H,X^2\}$.
Multiplication by its adjoint and cyclicity give (12). The spatial term to this order is $-\mathrm{tr}(\nabla X)^2$. The last two terms of (12) are $-\sum_{ij}(h_i-h_j)^2|X_{ij}|^2$.

Let $r=r_0+\sigma$, $Z=b_n r_0 X$, and $y=\mathrm{tr}(HZ)/\|H\|$. By (11) the $\sigma^2$ term cancels and the mixed term is $2\sigma\dot y$. Thus the radial and parallel fields have ordinary massless kinetic terms and this mixed term. The transverse diagonal fields are minimally coupled massless scalars. Each off-diagonal pair gives two real scalars with mass squared $(h_i-h_j)^2$.

Use the scalar harmonics on the unit $S^3$, with spatial eigenvalues $p^2=k^2-1$ and multiplicity $k^2$, $k=1,2,\ldots$. These follow by restricting harmonic homogeneous polynomials of degree $k-1$ in four variables, using the polar Laplacian and the dimension difference $\binom{k+2}{3}-\binom{k}{3}$. Completeness is the usual spherical harmonic theorem. The frequency equation for the mixed pair is
$(\omega^2-p^2)^2-4\omega^2=0$.
The nonnegative frequencies, before the spatial multiplicity, are consequently

| fields | multiplicity | frequency |
|---|---:|---|
| radial and parallel | one each | $k-1,\ k+1$ |
| transverse diagonal | $n-2$ | $\sqrt{k^2-1}$ |
| off-diagonal | one per ordered $i\ne j$ | $\sqrt{k^2-1+(h_i-h_j)^2}$ |

Nonconstant harmonics have zero integrated linear charge variation, so the linearized charge projection constrains only the homogeneous sector. Their quadratic charge contribution is already included by using the rotating generator. The Gaussian energy is half the sum of positive frequencies, with zero modes treated as collective coordinates. This uses the standard canonical harmonic-oscillator ground energy, with the mixed pair diagonalized by its two circular polarizations (equivalently a two-dimensional oscillator of frequency $k$ shifted by angular momentum with coefficient one). For the homogeneous modes a separate derivation follows.

### Independent fixed-charge check of $k=1$

Use Laplace-Beltrami quantization of the spatially constant cone, with $a=\sqrt V r$, metric $da^2+b_n^2 a^2\mathrm{tr}(dU^\dagger dU)$, dimension $d=n^2$, and potential $a^2/2$. The following standard compact-group results are used explicitly. The Peter-Weyl decomposition of functions on $SU(n)$ gives $V_\ell\otimes V_\ell^*$ for each dominant highest weight $\ell$. The positive angular Laplacian for the trace metric has Casimir $\|\ell\|^2+2\rho\cdot\ell$ with $\rho_i=(n+1-2i)/2$ in the zero-sum Euclidean weight space (root length squared two). We use the highest-weight theorem that all weights are in the convex hull of permutations of $\ell$ and those permutations occur. These representation-theoretic facts are external only to this independent check.

Sort $q$ decreasingly. Vector weights of the tensor product have form $\alpha-\beta$ for weights of $V_\ell$. Thus $\|q\|\le2\|\ell\|$ and $\rho\cdot q\le2\rho\cdot\ell$ by rearrangement and reversal of $\rho$. Both saturate for $\ell=q/2$, a dominant integral weight, because reversal sends it to $-\ell$. The least angular Casimir is
$C_{\min}=\|q\|^2/4+\rho\cdot q$.

The radial Hamiltonian is

$$
 -\tfrac12(\partial_a^2+(d-1)a^{-1}\partial_a)+
 \frac{C_{\min}}{2b_n^2 a^2}+\tfrac12a^2.
$$

A regular ground state $a^\gamma e^{-a^2/2}$ with $\gamma(\gamma+d-2)=C_{\min}/b_n^2$, $\gamma\ge0$, gives energy
$1+\sqrt{(d-2)^2/4+C_{\min}/b_n^2}$.
Direct substitution proves the eigenvalue. Dividing a test function by the positive ground state and integrating by parts leaves a nonnegative weighted derivative norm after subtracting this eigenvalue, proving minimality for the regular realization.

Expansion gives

$$
 n^2s_n L+1+\frac{\rho\cdot q}{b_n\|q\|}
 +O(n^2/L)
 =n^2s_n L+1+\sum_{i<j}|h_i-h_j|+O(n^2/L).
 \tag{13}
$$

Indeed $\rho\cdot q=\tfrac12\sum_{i<j}(q_i-q_j)$ and $H=q/(2b_n\|q\|)$. Inside the square root, the leading term is of order $n^4L^2$, the Weyl shift $O(n^4L)$ and the radial term $O(n^4)$, uniformly for the fixed profiles and bounded positive $s_n$ away from zero. The order-$L^0$ energy agrees exactly with the $k=1$ row contributions combined. It is counted once. Equal eigenvalues require no extra positive zero-point frequency. The calculation verifies the collective-coordinate prescription for this homogeneous model, without assuming that the homogeneous truncation alone describes the full QCD energy.

### Exact comparison with a lifted branch in the homogeneous quantum model

There is a further test in which the quartic can be treated without a loop expansion. Keep only the homogeneous quantum mechanics just defined, adding the central potential $\lambda a^4/(n^2 V)$. Define

$$
 d_P=\iint |u-v|\,dP(u)dP(v),\qquad
 F_\lambda(B)=\min_{z>0}\left(\frac B{2z}+\frac z2+\frac{\lambda z^2}{V}\right).
$$

In this truncation the **exact** strict-rank normalized excitation energy for every fixed $L$ is

$$
 e^{\rm hom}_P(L)=
 F_\lambda\big(\tfrac14+s^2(L^2+Ld_P)\big)-F_\lambda(\tfrac14).
 \tag{13a}
$$

To see this, the same minimum Casimir works by monotonicity of the radial quadratic form. Sorting gives $\rho\cdot q=n^3 Ld_P/4$. Conjugate the radial operator from measure $a^{d-1} da$ to Lebesgue measure by multiplying the wave function by $a^{(d-1)/2}$. Differentiation adds $(d-1)(d-3)/(8a^2)$ to the potential. Set $a=n x$ and divide by $n^2$. The new kinetic term is $-\partial_x^2/(2n^4)$ and the potential is the minimized expression defining $F_\lambda$, evaluated at $z=x^2$ with

$$
 B_n=(n^2-1)(n^2-3)/(4n^4)+s_n^2(L^2+Ld_P).
$$

The nonnegative kinetic form bounds the ground energy from below by $F_\lambda(B_n)$. The unique minimizing $z$ solves $z^2+4\lambda z^3/V=B$, hence varies continuously for $B>0$. For the upper bound use a normalized smooth bump of width $1/n$ centred at the limiting minimizing $x>0$, supported away from zero. Its kinetic energy is $O(n^{-2})$, and its potential expectation tends to the limiting minimum by local uniform convergence. Applying this variational argument also to the singlet vacuum proves (13a).

Let $D^{\rm hom}_t$ use (1) with these energies and set
$\delta d=d_{P_t}-(1-t)d_P-t d_R$.
The indicator identity in §7 gives $\delta d=2t(1-t)\int\eta((-\infty,x])^2\,dx>0$ for distinct profiles. For $\lambda=0$, $F_0(B)=\sqrt B$, so $D^{\rm hom}_t\to s\,\delta d/2$. For every fixed $\lambda>0$,

$$
 D^{\rm hom}_t(L)\sim \tfrac12(4\lambda/V)^{1/3}s^{4/3}\,\delta d\,L^{1/3}.
 \tag{13b}
$$

Indeed $F'_\lambda(B)=1/(2z(B))$ by stationarity and $z(B)\sim(BV/(4\lambda))^{1/3}$. Subtract the common value at $B=1/4+s^2L^2$ and use the mean value theorem on each increment $s^2Ld_P$, with the same leading derivative for all three profiles. Thus the homogeneous model distinguishes the quartic even in the *subtracted* energy. This statement concerns a specified quantum mechanics. Nonconstant modes contribute at the very order of the flat-case difference in the four-dimensional theory, as proved next.

## 6. Local terms, logarithm and subtraction

On (9) the left and right invariant currents are constant matrices conjugate to $2iH$ up to signs. All spatial derivatives vanish. Full chiral invariance permits setting $U$ itself to the identity at a point, leaving simultaneous conjugation of the currents. Consequently any local scalar of derivative order through four evaluates, for fixed $I$, to a symmetric polynomial in the $h_i$ of degree at most four. This also follows by differentiating the exponentials in (9) directly. Products of traces are allowed. By the elementary symmetric polynomial theorem or Newton identities, using $\mathrm{tr}H=\mathrm{tr}H^3=0$, the only needed basis is

$$
 1,\quad \mathrm{tr}H^2,\quad (\mathrm{tr}H^2)^2,\quad \mathrm{tr}H^4 .
$$

At fixed $n,L$ the first three are common and the last is $n s_n^4 m_4(P)$, affine in $P$. This proves exact cancellation in (1), including for arbitrary coefficients depending on the common $r_0$. The fixed-charge Legendre transform does not introduce additional terms at this order by stationarity in §5.

For a scalar of squared mass $m^2$ set $a=m^2-1$. The energy of shell $k$ is

$$
 \frac{k^2}{2}\sqrt{k^2+a}
 =\frac{k^3}{2}+\frac{ak}{4}-\frac{a^2}{16k}+O(k^{-3}).
 \tag{14}
$$

The error is uniform at large $k$ for bounded $a$. The radial pair contributes exactly $k^3$. Summing the $a^2$ of the other modes gives

$$
 \begin{aligned}
 S_n&=n-2+\sum_{i\ne j}((h_i-h_j)^2-1)^2\\
 &=n^2-2-4n\,\mathrm{tr}H^2+2n\,\mathrm{tr}H^4+6(\mathrm{tr}H^2)^2 .
 \end{aligned}
$$

Here $\sum_{ij}(h_i-h_j)^2=2n\,\mathrm{tr}H^2$ and the odd cross terms in the fourth power vanish by tracelessness. After the rank limit,
$S_n/n^2\to S=1-4s^2+2s^4(m_4(P)+3)$.
Subtract the two power sums in (14). Since $\sum_{k\le K}1/k=\log K+\mathrm{const}+o(1)$, the matching in §3 gives the individual log coefficient $-S/32$. The finite remainders converge by (14). Finally

$$
 S=\tfrac12+8(s^2-\tfrac14)^2+2s^4(m_4(P)-1)\ge\tfrac12,
$$

since $m_4(P)\ge m_2(P)^2$. Equality requires $s=1/2$ and $|u|=1$ almost surely. The bound is sharp in the class (7).

For the difference one may work before any power or log subtraction. Up to profile-independent terms, the Gaussian shell energy divided by $n^2$ is precisely

$$
 \frac{k^2}{2}\iint f_{k,s_n}(u-v)\,dP(u)dP(v),
 \qquad f_{k,s}(w)=\sqrt{k^2-1+s^2 w^2}.
$$

Adding back $i=j$ changes only a common term. For any symmetric bilinear form $B$,

$$
 B(P_t,P_t)-(1-t)B(P,P)-tB(R,R)=-t(1-t)B(\eta,\eta).
$$

This gives the normalization in (2).

For rigor about convergence, all moments of $\eta$ through degree three vanish. Hence

$$
 \iint (u-v)^j\,d\eta(u)d\eta(v)=0\qquad(0\le j\le7)
 \tag{15}
$$

by the binomial theorem. For $k\ge2$ Taylor expand in $x=s^2(u-v)^2/(k^2-1)$. The terms through $x^3$ vanish after integration. For $x\ge0$ the fourth derivative of $\sqrt{1+x}$ has magnitude at most $15/16$, so the absolute remainder is at most $5x^4/128$. Define

$$
 M_8=\iint |u-v|^8\,d|\eta|(u)d|\eta|(v).
$$

An equally valid, sometimes smaller choice is the absolute eighth moment of the signed difference distribution after combining equal differences. Then for $K\ge1$ the absolute tail of $G_s$ is bounded by

$$
 \frac{5 M_8 s^8}{8\cdot128}\left(\frac43\right)^4\frac1{4K^4}.
 \tag{16}
$$

Indeed $k^2(k^2-1)^{-7/2}\le (4/3)^4 k^{-5}$ and $\sum_{k>K}k^{-5}\le1/(4K^4)$. This bound is uniform in large $n$ for $s_n$ in a compact positive interval. It justifies taking the rank limit in the combined series and then removing the common cutoff as $L\to\infty$. In particular no arbitrary finite part of a divergent individual Casimir energy is used in (2).

## 7. Strict sign and information beyond moments

Write $J_k(s)=\iint f_{k,s}(u-v)\,d\eta(u)d\eta(v)$. For $a\ge0,\ y\ge0$ one has

$$
 \sqrt{a+y}-\sqrt a=
 \frac1{2\sqrt\pi}\int_0^\infty e^{-a z}(1-e^{-yz})z^{-3/2}\,dz .
$$

Integration by parts and the Gaussian integral prove the formula, including $a=0$ by continuity. Since $\int d\eta=0$, applying it with $a=k^2-1$ gives

$$
 -J_k(s)=\frac1{2\sqrt\pi}\int_0^\infty e^{-(k^2-1)z}z^{-3/2}
 \iint e^{-zs^2(u-v)^2}\,d\eta(u)d\eta(v)\,dz .
 \tag{17}
$$

This uses finite signed sums of convergent differences. For $c=zs^2>0$ the inner integral is

$$
 \sum_{j=0}^\infty\frac{(2c)^j}{j!}
 \left(\int e^{-cu^2}u^j\,d\eta(u)\right)^2 .
$$

It is strictly positive for $\eta\ne0$, since vanishing of all moments on a finite set forces all its weights to vanish by polynomial interpolation. Thus **each** shell contributes strictly positively to $G_s$.

At $k=1$ use

$$
 |u-v|=\int_{\mathbb R}
 \big(\mathbf 1_{u\le x}-\mathbf 1_{v\le x}\big)^2\,dx .
$$

After signed integration the result is $-2\int\eta((-\infty,x])^2 dx$. This one shell proves the lower bound (3), strict because the higher shells are positive. For (4) the cumulative difference on the four successive unit intervals from $-2$ to 2 is $(-1,3,-3,1)/8$. Its squared integral is $5/16$, proving (5). More generally $G_s(P,R)/s$ increases strictly with $s>0$ for distinct profiles. Substitute $z=w/s^2$ in (17) and divide by $s$. Only $e^{-(k^2-1)w/s^2}$ depends on $s$, strictly increasingly for $k\ge2$. By (16) with $K=1$ the ratio approaches exactly the right side of (3) divided by $s$ as $s\downarrow0$. Thus the constant in the slope-only lower bound cannot be improved uniformly over the metric normalization.

**Consequence.** No function of a fixed finite list of ordinary moments can give the entire finite term $C_P$ for all these profiles. In fact for every $p\ge4$ there are distinct admissible profiles $P,R$ sharing all moments through $p$. Take more than $1+\lfloor p/2\rfloor$ distinct nonnegative rational radii including 0 and 2, distributing each nonzero radius equally between its signs. Choose strictly positive rational total weights with second moment one by assigning small positive weights to the other radii and solving the mass and second-moment equations at 0 and 2. The rectangular matrix of powers $0,2,\ldots,2\lfloor p/2\rfloor$ has a nonzero rational null vector. Perturb the weights by opposite small rational multiples of this vector. Then both profiles and their midpoint have the same prescribed moments and the same log coefficient, yet the finite midpoint gap is strictly positive. This rules out, within the hypotheses, even finite-moment descriptions that could reproduce the leading slope and the log.

## 8. Exact arithmetic certificate

For (4) the signed weights of $\eta=A-B$ on $-2,\ldots,2$ are $(-1,4,-6,4,-1)/8$. Its difference distribution on $-4,\ldots,4$ has weights

$$
 c_j=(-1)^{4+j}\binom{8}{4+j}/64 .
$$

Convolution gives this directly. Thus the explicit test function is

$$
 G_s(A,B)=-\frac1{512}\sum_{k\ge1} k^2
 \sum_{j=0}^4 w_j\sqrt{k^2-1+s^2 j^2},
 \qquad w=(70,-112,56,-16,2).
$$

Here $\sum |c_j|j^8=3914$. The script checks the convolution, the null moments, and the signed eighth moment 630. For the three rational slopes it multiplies radicands by $10^{76}$, takes the integer square root and brackets the scaled root between consecutive integers, with exact squares treated exactly. Signed interval addition through $K=4096$, (17) for the lower tail and (16) for the upper tail certify

| $s$ | strict lower bound | strict upper bound |
|---:|---:|---:|
| $1/2$ | 0.039406535967 | 0.039406535968 |
| $1$ | 0.094090102180 | 0.094090102181 |
| $2$ | 0.5104318979 | 0.5104318980 |

The verifier also multiplies noncommuting words through quadratic order modulo cyclicity in (12), checks the mixed determinant, and tests the charge, Casimir, homogeneous potential, quartic minimum, log and mixture identities at exact finite examples. Its finite quadrature for (6) is an algebraic example with conjugate coefficients. It does not sample gauge fields. Nine mutations must fail at their intended checks. The script is a check on the calculation and numerical enclosures. The analytic generalizations, representation theory, and physical assumptions are outside the program.

## 9. Relation to prior work and open gap

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014061/) asks about the strict endpoint. The proposal is discussed near the end of [JHEP 12 (2024) 144](https://arxiv.org/abs/2406.02679). The general large-charge mechanism, including a four-dimensional log and the specific QCD suggestion in §3.5, is in [Moduli Spaces in CFT: Large Charge Operators](https://arxiv.org/abs/2406.19441). The latter suggestion concerns a single Cartan charge in a different range, $1\ll Q\ll N_c$. Here the individual nonzero charges are of order $nL$ across a fixed fraction of flavours. The result requires its own large-rank assumptions. It cannot be extrapolated from that small-charge range. Related work on projected convexity in three dimensions is [arXiv:2607.28726](https://arxiv.org/abs/2607.28726). The allowed scale-invariant quartic is discussed in [arXiv:2407.15606](https://arxiv.org/abs/2407.15606). For the distinction from a large-charge expansion with a leading $Q^{4/3}$ term see §7 of [arXiv:2401.08457](https://arxiv.org/abs/2401.08457).

Fourier projection and conjugation of canonical determinants are standard, see Eqs. (2)–(3) and the subsequent paragraph of [arXiv:1204.1020](https://arxiv.org/abs/1204.1020) and the moment analysis in [arXiv:1411.4143](https://arxiv.org/abs/1411.4143). The proposed contribution here is the equal-second-moment flavour subtraction, its overlap interpretation, and the predicted strictly positive, convergent spectral sum with its quantitative zero-mode bound. The sign of the log alone is not the main diagnostic.

**Unresolved.** No value of $x_*$, renormalized QCD quartic, endpoint spectrum or large-rank matching theorem has been obtained here. The determinant inequality is consistent with the prediction. It does not enforce the predicted magnitude. Failure of (2) under the matching assumptions would exclude the specified minimal branch as the source of these ground states. Additional light sectors, a different lowest charged phase, a modulus preserving chiral symmetry or a breakdown of the order of limits could evade the test. Agreement would also not prove the existence of the vacua. Establishing or excluding an exact QCD modulus and its dilaton remains open.
