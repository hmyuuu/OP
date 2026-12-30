# What a second thermal transition must do to tensor screening spectra

**PC-12465 · Partial Result**

## 1. Result and scope

In massless two-flavor SU(3) QCD at zero chemical potentials, consider two isovector tensor currents with a common renormalization. Measure their static screening correlators along direction 3. One current has its other index in direction 4 (Euclidean time), the other in direction 1 (space). A Euclidean rotation fixing the screening axis interchanges these polarizations. It need not preserve a thermal state. It *does* preserve the scalar Wilson coefficients at axial momentum. This eliminates even the trace-anomaly contribution without a zero-temperature ensemble.

Here are the conclusions under the hypotheses in §2. Write $w=e+p$ for enthalpy per volume, $p=-f$, $D=C_1-C_4$, and $L=\log(1/(z\Lambda))$ for a fixed mass unit $\Lambda>0$. The current normalization matters and is specified below.

* A short-distance sum rule gives
  $$
    \lim_{z\downarrow0}\frac{D(2z)-D(z)}{z L^{8/29}}=\frac6{11}w. \tag{1}
  $$
  No coincident correlator or infrared intercept is needed. At a first-order transition the jump of the right side is $6/11$ times the latent heat per volume.
* More locally in **screening mass**, let $\nu=\rho_4-\rho_1$ be the difference of the two screening measures. Take any finite real linear combination of states, writing $\sigma=\sum_i c_i\nu_i$ and $W=\sum_i c_i w_i$. For $M=\Lambda e^L$ set $B_L=[Me^{-h},M]$, where $h\le L/2$ and $h/\log L\to\infty$. Then
  $$
   \liminf_{L\to\infty}
    \frac{\int_{B_L}m\,d\sigma_+(m)}
         {L^{8/29}-(L-h)^{8/29}}\ \ge\ \frac6{11}\max(W,0). \tag{2}
  $$
  The subscript denotes the positive part in the Jordan decomposition **after** combining states and channels. The constant is optimal given the spectral and asymptotic information used. An explicit bounded weight supported in this band recovers the signed coefficient in the limit. A narrower version works even on $[M/L^A,M]$ for each $A>2$.
* For hot minus cold coexisting phases with latent heat density $\mathcal L>0$, take $h=L^{21/29}$. The liminf of the positive first moment over these moving bands is at least $48\mathcal L/319$. In particular the spectral change cannot have a finite absolute first moment, even after discarding all masses below any fixed cutoff. A version for nonanalyticities with zero latent heat uses divided differences in temperature (§6).
* A construction with positive measures (§7) shows how even exact data at finitely many separations and identical lowest screening masses can miss this effect under the stated spectral constraints.

These are necessary consequences and conditional tests. No estimate of the required temperature dependence of the QCD spectra is obtained. The existence question for $T_*>T_c$ remains open.

## 2. Conventions and inputs

Use natural units, Hermitian Euclidean gamma matrices with $\{\gamma_\mu,\gamma_\nu\}=2\delta_{\mu\nu}$, and $q=(u,d)^t$. At scale $\mu$ take
$$
 J_a(\mu)=[\bar q\,\tau^3\Gamma_a q]_\mu,\qquad
 \tau^3=\mathrm{diag}(1,-1),\qquad \Gamma_a=\gamma_a\gamma_3,\quad a=1,4.
$$
There is no factor $1/2$ in flavor and no $i$ in $\Gamma_a$. Thus $\gamma_3\Gamma_a^\dagger\gamma_3=\Gamma_a$ in the screening reflection. Use the same operator at both ends. Write $u(\mu)=\beta_0\alpha_s(\mu)/(2\pi)$ for the running coupling variable, $\beta_0=29/3$, and use the renormalization group invariant (RGI) current
$$
 {\cal J}_a=\lim_{\mu\to\infty} u(\mu)^{-4/29}J_a(\mu).
$$
This specifies the finite normalization with tree-level matching to the displayed bilinear. With $x_3=z$ define
$$
 C_a(z)=\int_{\mathbb R^2}dx_1dx_2\int_0^{1/T}dx_4\,
 \langle {\cal J}_a(x){\cal J}_a(0)\rangle_{\rm conn},\qquad
 \widehat C_a(Q)=\int_{\mathbb R}e^{iQz}C_a(z)\,dz .
$$
Multiplying both currents by $b$ multiplies the predicted coefficients by $b^2$. Independent normalization by a separate reference value for each channel would generally spoil the cancellation.

**Physical hypotheses.** These specify where the result is conditional on continuum field theory. They are imposed at a fixed finite temperature in an equilibrium state invariant under translations, spatial rotations, parity, charge conjugation and isospin, including separately selected phases when used. Take the infinite-volume, massless continuum theory before any ultraviolet limit.

1. The static correlators exist as even tempered distributions with the usual local contact ambiguities. For the spectral results assume spatial transfer positivity in the explicit form
   $$
     C_a(z)=\int_{[0,\infty)}e^{-mz}\,d\rho_a(m),\quad z>0,
     \qquad \rho_a\ge0,\qquad \rho_a([0,R])=O((1+R)^N)
     \tag{3}
   $$
   for some finite $N$. Treat differences of measures as signed Radon measures on bounded sets and use absolutely convergent integrals for decaying kernels. This hypothesis includes existence of the transverse projections. In particular a possible critical infrared divergence in such a projection must be checked before applying the test there. No gap or continuous spectral density is required.
2. Assume the Euclidean Wilson operator product expansion (OPE) at large real static momentum $Qe_3$, modulo contact polynomials, with state-independent $O(4)$-covariant coefficients. Through dimension four, apart from scalars, the contributing one-point functions are the flavor-singlet traceless quark and gluon stress tensors $T^q,T^g$. Their diagonal values are
   $$
    t^i_\mu=\langle T^i_{\mu\mu}\rangle
      =w_i(\mu_{\rm R})(1/4,1/4,1/4,-3/4)_\mu,\qquad w_q+w_g=w.
   $$
   Indeed the Euclidean full tensor has entries $(p,p,p,-e)$ before trace removal. This operator content uses zero density and parity to exclude vector and axial densities, translation invariance to discard total derivatives, and the massless equations of motion. An isotropic parity-even field-strength pair has only electric and magnetic scalar averages under spatial rotations, accounted for by the four-dimensional scalar and the traceless gluon tensor. The flavor factor in the single contraction is $(\tau^3)^2=1$. We take this operator content as input. For currents and operators renormalized at $|Q|$, assume spin-two coefficients equal their free matching values plus $O(u)/Q^2$ corrections and the higher-dimensional remainder in the difference is $O(|Q|^{-2-\epsilon})$ for some $\epsilon>0$ (powers of logs can be absorbed by decreasing $\epsilon$). We require real-axis asymptotic bounds, with no analytic continuation of the OPE to physical spectral masses.
3. Use asymptotic freedom on the interacting trajectory and the following perturbative RG inputs in a mass-independent scheme, with bounded higher-order remainders. A dot means $d/d\log\mu$.
   $$
   \dot u=-u^2+O(u^3),\quad
   \dot J_a/J_a=-\tfrac4{29}u+O(u^2),\quad
   \frac{d}{d\log\mu}\binom{w_q}{w_g}=
   \left[\frac{2u}{3\beta_0}
   \begin{pmatrix}-4C_F&2N_fT_F\\4C_F&-2N_fT_F\end{pmatrix}
      +O(u^2)\right]\binom{w_q}{w_g}.
   \tag{4}
   $$
   Here $C_F=4/3$, $T_F=1/2$, $N_f=2$, and the sum is conserved exactly. The logarithmic derivative of the current denotes multiplicative evolution. The spin mixing and beta function are the inputs of [Asymptotics of thermal spectral functions, Eqs. (3.2), (3.5)](https://arxiv.org/pdf/0903.3958). The tensor coefficient is $8/[3(4\pi)^2]$ multiplying $-g^2$, as in [Non-perturbative renormalisation and improvement of non-singlet tensor currents, Eqs. (4.12)–(4.13)](https://arxiv.org/pdf/2309.04314). No three-flavor numerical running factors are used.
4. For thermodynamic statements assume finite convex $p(T)$ on the open interval being tested, with equilibrium states realizing $w_\pm=T p'_\pm$ where needed. This is the zero-chemical-potential thermodynamic relation. At differentiability points both values coincide. An assertion about two coexisting phases uses both endpoint states. No regularity in $T$ of the OPE error is required.

These are physical inputs. In particular perturbation theory alone does not establish hypothesis 2 with a nonperturbative remainder. Apart from the stated physical inputs, the argument uses standard Fourier inversion for tempered distributions, Fubini–Tonelli, elementary convexity and interpolation, and the Weierstrass convergence theorem for holomorphic functions. The free-gas cross-check uses Euler’s sum for the reciprocal fourth powers. The mathematical implication from the large-momentum expansion (7) and (3) below is independent of its QCD derivation.

**Relation to earlier results.** The linear short-distance term and spin mixing for *vector* screening currents already appear in [Vacuum correlators at short distances from lattice QCD, Appendix A, especially (A15)–(A16)](https://arxiv.org/pdf/2106.15293). The common tensor normalization is discussed in [Renormalized symmetry probes, Sec. III](https://arxiv.org/pdf/2611.12142). The proposed advance here is the polarization difference of a running tensor, its resulting growing first moment and the quantitative localization of that signed moment in high screening-mass bands. The polarizations belong to different screening multiplets in [the chiral-spin classification, Eqs. (36)–(37)](https://arxiv.org/pdf/1902.03191). Equation (1) is a thermodynamic probe and does not posit an exact chiral-spin symmetry.

## 3. Matching the tensor difference

For $Qe_3$ the rotation taking $e_1$ to $e_4$ while fixing $e_3$ gives identical Wilson coefficients of every scalar for the two polarizations. This includes the unit operator and gluon condensate at any order. It does not rotate the thermal state. The cancellation is before evaluating any scalar condensate.

For clarity, do the spin-two matching at tree level in position space and then transform. Use the massless propagator $S(x)=\gamma\!\cdot\! x/(2\pi^2 |x|^4)$, obtained by applying $-\gamma\!\cdot\!\partial$ to $1/(4\pi^2 |x|^2)$. The latter is the Green function of $-\partial^2$ by unit flux through a three-sphere. The two single contractions give
$$
 \bar q(x)\Gamma_a S(x)\Gamma_a q(0)
 +\bar q(0)\Gamma_a S(-x)\Gamma_a q(x)
 \quad\longrightarrow\quad
 -\frac{x_\mu x_\lambda}{2\pi^2 |x|^4}
 \bar q\,\Gamma_a\gamma_\mu\Gamma_a
       \overleftrightarrow{D}_\lambda q .
$$
The dimension-three terms cancel. The derivative is right minus left, from the linear covariant Taylor terms, with the straight gauge transporter implicit. The diagonal quark tensor at tree level is $\bar q\gamma_\mu\overleftrightarrow{D}_\mu q/2$ minus trace, without summing $\mu$. The double contraction is an identity contribution. Clifford multiplication gives
$$
 \Gamma_a\gamma_\mu\Gamma_a=s_{a\mu}\gamma_\mu,\qquad
 s_1=(1,-1,1,-1),\qquad s_4=(-1,-1,1,1).
$$
Thus the traceless contribution is $-\sum_\mu s_{a\mu}t^q_\mu x_\mu^2/(\pi^2 |x|^4)$. For a four-momentum $k\ne0$ the transform of $x_\mu^2/|x|^4$ is
$$
 \frac{2\pi^2}{k^2}\left(1-2\frac{k_\mu^2}{k^2}\right).
$$
This follows from $x_\mu^2/|x|^4=-x_\mu\partial_\mu(|x|^{-2})/2$ and the Green function above. At $k=Qe_3$ the index-3 coefficient drops out of the difference, giving for **scale-$|Q|$ currents**
$$
 \widehat C^{(|Q|)}_4-\widehat C^{(|Q|)}_1
 =\frac4{Q^2}(t^q_1-t^q_4)+\text{corrections}
 =\frac4{Q^2}w_q(|Q|)+\text{corrections}. \tag{5}
$$
Here and below matching at the running scale applies to noncontact Wilson coefficients after local terms have been removed in a fixed prescription. A running multiple of a contact term must not be Fourier transformed as a physical signal.

Let
$$
 \kappa=\frac{2N_fT_F}{4C_F+2N_fT_F}=\frac3{11},\qquad
 \eta=\frac{2(4C_F+2N_fT_F)}{3\beta_0}=\frac{44}{87},\qquad
 \delta=\frac8{29}.
$$
Writing $y=w_q-\kappa w$, (4) gives $dy/du=(\eta/u+O(1))y+O(1)w$. Multiplication by $u^{-\eta}$ and the integrating factor for the bounded coefficient gives a finite integration constant since $\eta<1$. Hence
$$
   w_q=\kappa w+b_T u^\eta+O(u). \tag{6}
$$
The current evolution similarly gives $\mathcal J_a=u^{-4/29}(1+O(u))J_a(\mu)$. Put $U(l)=u(\Lambda e^l)^{-\delta}$ and $V(l)=u(\Lambda e^l)^{\eta-\delta}$. Integration of $(1/u)'=1+O(u)$ first gives $u\sim 1/l$, then $1/u=l+O(\log l)$. In particular $U\sim l^\delta$, $U'\sim\delta l^{\delta-1}$, $V=O(l^{\delta-\eta})$ and $V'=O(l^{\delta-\eta-1})$.

Combining these facts gives the large-momentum input to our spectral argument, for $l=\log(|Q|/\Lambda)$,
$$
 \boxed{\displaystyle
 \widehat C_4(Q)-\widehat C_1(Q)=
 \frac4{Q^2}\{\kappa w U(l)+b_T V(l)+O(l^{\delta-1})\}.} \tag{7}
$$
All equalities of this kind are modulo contact polynomials. Keeping $U$ unexpanded matters for resolving narrow bands. The $V$ term may decay slowly, and its state-dependent coefficient need not be known.

## 4. A finite difference and its free-theory check

Define $K(t)=\int_1^2 e^{-vt}dv$, so $K(0)=1$. For $z=\Lambda^{-1}e^{-L}$ one has
$$
 F_T(L)=\frac{D(2z)-D(z)}{z}
 =\int mK(mz)\,d\nu(m)
 =2\kappa w U(L)+2 b_T V(L)+O(L^{\delta-1}). \tag{8}
$$
The measure equality follows from (3). The last equality also follows without (3). Cut off the high-$Q$ part of (7) at a fixed large $Q_0>0$. The remaining compactly supported even distribution has inverse transform smooth and even near zero by testing against the smooth exponential with a fixed cutoff. It contributes $O(z)$ to $F_T$. Local terms contribute zero. In the high part use $t=zQ$ and Fourier inversion. The kernel multiplying the braces in (7) is
$$
  \frac4\pi\frac{\cos t-\cos(2t)}{t^2},\qquad t\ge z Q_0,
$$
with the sign from $D=C_1-C_4$. Its full integral is 2. Indeed $\int_0^\infty(1-\cos t)t^{-2}dt=\pi/2$ by inserting $t^{-2}=\int_0^\infty v e^{-vt}dv$ and integrating $1/(1+v^2)$. The absolute kernel times $1+|\log t|$ is integrable. For $|\log t|\le L/2$ replace $U,V$ at $L+\log t$ by their values at $L$ using the derivative bounds of §3. The integrated error, including the remainder, is $O(L^{\delta-1})$. Outside this range the kernels in $\log t$ decay exponentially against at most polynomial growth. This proves (8) and (1). It avoids differentiating an uncontrolled short-distance remainder.

**A relative measurement.** Let $T_0$ be a reference temperature with $w(T_0)>0$. Form $F_T(L)/F_{T_0}(L)$ using the same two physical separations and a common current normalization. Its limit is $w(T)/w(T_0)$. A temperature-independent multiplicative tensor renormalization cancels, including when taking a continuum limit at matched cutoffs. This statement requires control of cutoff effects before $z\downarrow0$. It gives a test of analyticity without knowing the absolute reference enthalpy.

There is also a way to eliminate the slowly decaying unknown in (6). Set $Y_T(L)=F_T(L)/(2\kappa L^\delta)$. From (8) and $1/u=L+O(\log L)$,
$$
 Y_T(L)=w+(b_T/\kappa)L^{-\eta}+O(\log L/L),\qquad
 \frac{a^\eta Y_T(aL)-Y_T(L)}{a^\eta-1}=w+O(\log L/L)
$$
for fixed $a>1$. This requires a second separation $\Lambda^{-1}e^{-aL}$, potentially very difficult to resolve. The estimate does not bound the systematic error at any available lattice spacing.

**Independent check of the sign and factor in (5).** At exactly zero coupling the RGI normalization is singular, so use canonical free currents. For $z>0$ write $E^2=p_1^2+p_2^2+\omega^2$, $\omega=(2n+1)\pi T$, $p_4=\omega$. The mixed propagator is $e^{-Ez}(\gamma_3-i\sum_{j\ne3}\gamma_j p_j/E)/2$ by the elementary transform of $(p_3^2+E^2)^{-1}$. At $-z$ reverse the $\gamma_3$ sign. Taking the negative loop trace with the signs of §3 gives
$$
 C_a=2N_cN_f T\sum_n\int\frac{d^2p}{(2\pi)^2}e^{-2Ez}p_a^2/E^2 .
$$
Angular averaging and differentiation give
$$
 D'(z)=-\frac{N_cN_f T}{\pi}\sum_n
       \int_{|\omega|}^\infty(E^2-3\omega^2)e^{-2Ez}dE .
$$
All manipulations at $z>0$ are exponentially convergent. For $x=2\pi T z$, $H(x)=\sum_n e^{-x|2n+1|}=1/\sinh x$, the sum of integrals divided by $(\pi T)^3$ is
$-2H''/x-2H'/x^2+2H/x^3$. The coefficient multiplying $x^{r-3}$ from a monomial $x^r$ is $2(1-r^2)$. The first two terms in $H=x^{-1}-x/6+7x^3/360+O(x^5)$ cancel. Hence $D'(0^+)=14N_cN_f\pi^2T^4/45=2w_q^{\rm free}$, as required. Here the standard massless ideal Dirac gas formula follows by integrating $4N_cN_f|\mathbf p|/(e^{|\mathbf p|/T}+1)$ with measure $d^3p/(2\pi)^3$, using $\sum n^{-4}=\pi^4/90$ and $p=e/3$. The interacting ultraviolet fraction $\kappa$ requires nonzero coupling and RG evolution.

## 5. Localizing the signed spectrum

A broad Laplace average does not usually control a signed measure on a moving band. Even a small leakage from lower masses could dominate the answer. We construct a bounded filter whose leakage beats every fixed polynomial growth rate in (3) and whose coefficients stay summable as the filter order grows.

### 5.1. Filter lemma

Fix a real $r>2$. For integer $k\ge1$ let $\lambda_j=j^r$, $1\le j\le k$, and
$$
 a_{j,k}=\prod_{i\ne j}\left(1-\frac{\lambda_j}{\lambda_i}\right)^{-1},
 \qquad
 P_k(t)=\sum_{j=1}^k a_{j,k}K(\lambda_j t).
$$
Then $P_k$ decreases from 1 to 0 on $[0,\infty)$, and
$$
 1-P_k(t)\le (k!)^{r-1}(2t)^k,\qquad
 P_k(t)\le C_r e^{-t},\qquad
 \sum_j |a_{j,k}|(1+\log\lambda_j)\le C_r. \tag{9}
$$

To prove this, sum independent exponential random variables of rates $\lambda_1,\ldots,\lambda_k$. Their sum has survival function $\sum_j a_{j,k} e^{-\lambda_j t}$. Indeed the convolution of distinct exponentials is a linear combination of those exponentials by direct integration. Its density has Laplace transform $\prod_i\lambda_i/(s+\lambda_i)$, whose residues are $\lambda_j a_{j,k}$. Integrating the density from $t$ to infinity proves the formula, including $\sum_j a_{j,k}=1$. Average the survival function at $vt$ over $1\le v\le2$ to get $P_k$. For the probability that the sum is at most $2t$, bound the joint density by $\prod_i\lambda_i$ and use simplex volume $(2t)^k/k!$.

At exponent 2 the absolute product is
$$
 \frac{2(k!)^2}{(k-j)!(k+j)!}\le2
$$
by factoring $i^2-j^2$. Increasing 2 to $r$ increases every absolute denominator. For $i\le j/2$ the increase factor is at least $2^{r-2}$ since $(x^r-1)/(x^2-1)\ge x^{r-2}$ for $x\ge2$. Thus $|a_{j,k}|\le 2\cdot 2^{-(r-2)\lfloor j/2\rfloor}$. This proves both remaining bounds in (9).

### 5.2. Band extraction

Let $F_\sigma$ denote the linear combination of (8) and $b_\sigma$ the combination of its $b_T$ coefficients. Choose $k=\lfloor L\rfloor$. For $L/3\le s\le L$ set
$$
 H_k(s)=\int mP_k(m/(\Lambda e^s))\,d\sigma
        =\sum_j a_{j,k}F_\sigma(s-\log\lambda_j).
$$
Since $0\le\log\lambda_j\le r\log L$, the arguments are eventually at least $L/4$. From (8), (9) and the mean value theorem, uniformly on this range,
$$
 H_k(s)=2\kappa W U(s)+2 b_\sigma V(s)+O(L^{\delta-1}). \tag{10}
$$
In particular the cost of translating the leading function is bounded by $O(L^{\delta-1})\sum_j|a_{j,k}|\log\lambda_j$. No uniformity in the choice of states or linear combination is used.

Choose $\epsilon>0$ fixed. With $M,B_L$ as in §1 use
$$
 s_+=L-(1+\epsilon)\log L,\quad
 s_-=L-h+(r-1+\epsilon)\log L,\quad
 d_L=s_+^\delta-s_-^\delta .
$$
Require $h\le L/2$ and $h\ge(r+2\epsilon+c)\log L$ for some fixed $c>0$. Denote $Q_\pm=\Lambda e^{s_\pm}$ and take
$$
 \Phi_L(m)=P_k(m/Q_+)-P_k(m/Q_-).
$$
We have $0\le\Phi_L\le1$. By (10) the full weighted integral is
$$
 H_k(s_+)-H_k(s_-)=2\kappa W d_L+o(d_L).
$$
Indeed $U'(s)/(\delta s^{\delta-1})\to1$ uniformly over these large arguments, the $V$ increment is $O(L^{-\eta}d_L)$, and $d_L$ is at least a positive constant times $L^{\delta-1}\log L$.

At $m\le Me^{-h}$, (9) gives $\Phi_L(m)\le1-P_k(m/Q_-)\le(2L^{-\epsilon})^k$. Multiplication by the total first absolute moment up to $M$, at most $O(e^{(N+1)L})$ by (3), still leaves $o(d_L)$. At $m\ge M$, $\Phi_L(m)\le C_r e^{-m/Q_+}$. Splitting into intervals $[nM,(n+1)M]$ for $n\ge1$ bounds this integral in absolute value by
$$
 O\left(e^{(N+1)L}\sum_{n\ge1}(n+1)^{N+1}e^{-n L^{1+\epsilon}}\right)=o(d_L).
$$
Consequently
$$
 \boxed{\displaystyle
 \lim_{L\to\infty}\frac{\int_{B_L}m\Phi_L(m)\,d\sigma(m)}{d_L}
      =2\kappa W.} \tag{11}
$$
Taking $h/\log L\to\infty$ gives $d_L\sim L^\delta-(L-h)^\delta$ by the mean value theorem. Bounding the signed integral above by the positive first moment proves (2). For $h=L^{1-\delta}$ the denominator tends to $\delta$. For $h=L^b$ with $1-\delta<b<1$ it diverges as $\delta L^{b+\delta-1}$.

For the narrower case choose $h=A\log L$ with fixed $A>2$, $2<r<A$ and $0<2\epsilon<A-r$. Now $d_L\sim\delta(A-r-2\epsilon)L^{\delta-1}\log L$. In the bound for the unweighted positive part one can take the supremum over these fixed choices after the liminf. This gives
$$
 \liminf_{L\to\infty}
 \frac{\int_{[M/L^A,M]}m\,d\sigma_+}{\delta L^{\delta-1}\log L}
 \ \ge\ 2\kappa (A-2)\max(W,0). \tag{12}
$$
The denominator here tends to zero, so the bound does not imply diverging weight in these narrower bands. No optimality of the loss of 2 in (12) is asserted.

**Dependence on OPE accuracy.** Even if the braces in (7) are only known to equal $\kappa w l^\delta+o(l^\delta)$, (1) survives, as do (2) and (11) for $h=\theta L$ with any fixed $0<\theta\le1/2$. Indeed the same Fourier estimate gives an error $o(L^\delta)$ uniformly for the central log arguments by the definition of little-oh. The absolute summability in (9) preserves this error in (10), where the leading function is now $s^\delta$. It is negligible compared with $d_L\sim[1-(1-\theta)^\delta]L^\delta$. The leakage bounds are unchanged. In this weaker version the latent heat still forces a diverging positive first moment on every such band. The stronger error control in (7) is used to resolve smaller differences of nearby scales.

## 6. Thermodynamic consequences

Choose the right-derivative equilibrium states on an open interval $I\subset(T_c,\infty)$ and write $\nu_T$ for their measure differences. Let $G(T)$ be the limit in (11) for $\sigma=\nu_T$, divided by $2\kappa$, with e.g. $r=4,\epsilon=1,h=L^{21/29}$ throughout. The same $G$ is given by the limit in (1) divided by $2\kappa$. Then
$$
 G(T)=T p'_+(T),\qquad
 p(T)-p(T_0)=\int_{T_0}^T G(t)\,\frac{dt}{t}. \tag{13}
$$
The integral follows since the right derivative of a finite convex function is monotone and brackets the slopes on each partition interval by its endpoint values. On compact subintervals the upper and lower sums converge to the same integral. Thus $f$ is real-analytic on $I$ if and only if $G$ is, by differentiation in one direction and local power-series integration in the other. The use of endpoint states prevents an arbitrary mixture at a kink from being mistaken for the right derivative.

At coexistence with different entropies, equality of pressure gives $w_{\rm hot}-w_{\rm cold}=T_*(p'_+-p'_-)=\mathcal L$. Equations (1), (2) and (11) give the stated jump tests, taking the ultraviolet limits **separately** in the two states. In particular any scenario in which only a finite screening-mass region changes, or the change in $\nu$ has finite absolute first moment, has zero latent heat. A nonzero latent heat requires differences at arbitrarily short positive separations because the finite differences in (1) for those states eventually differ.

**A sufficient bound that also handles continuous transitions.** On a neighborhood $J\subset I$, suppose there are $C,R>0$ such that, for every $n\ge0$ and all distinct nodes $t_0,\ldots,t_n\in J$, the divided difference
$$
 \sigma_{\mathbf t}=\sum_{i=0}^n
   \frac{\nu_{t_i}}{\prod_{j\ne i}(t_i-t_j)}
$$
satisfies
$$
 \liminf_{L\to\infty}\int_{[M\exp(-L^{21/29}),M]} m\,d|\sigma_{\mathbf t}|
   \ \le C R^{-n}. \tag{14}
$$
Then $f$ is analytic locally on $J$. In fact (2) applied with either sign bounds every scalar divided difference of $G$ by $C R^{-n}/(2\kappa\delta)$. To see why this suffices, take a closed interval inside $J$ of length $b<R$ about any chosen point. Choose an infinite sequence of distinct nodes there. The Newton series with these divided differences converges on a complex neighborhood of that interval since the distance to every node is bounded there by some $b'<R$. The partial sums interpolate the data. Indeed the leading coefficient of the interpolating polynomial is the divided difference by the Lagrange formula, and each increment vanishes at all earlier nodes. Adding a real argument $t$ as last node gives the interpolation error as its divided difference times the product of distances with signs, bounded in magnitude by $C(b/R)^{n+1}/(2\kappa\delta)$ after degree $n$. Thus the locally uniformly convergent series of polynomials represents $G$ and is holomorphic by the Weierstrass convergence theorem. Use (13).

At any extra nonanalyticity, (14) must therefore fail on every neighborhood, for every choice of $C,R$. This conclusion is insensitive to arbitrary changes below any fixed mass, even changes that are singular functions of temperature. The liminf allows a different subsequence for every node set. No commutation of a temperature derivative with the thermodynamic or ultraviolet limit was used. Condition (14) is sufficient only. Large oscillations of a signed spectrum need not signal a transition.

## 7. Sharpness and what finite data leave undetermined

Here is an extremizer for (2) in the abstract class (3), (7). It also explains why extrapolation from a handful of infrared observations requires additional physics. Work above a fixed $m_0=\Lambda e^{l_0}$ so large that $U'>0$. Define a high-mass measure $\xi$ on $m>m_0$ by
$$
   m\,d\xi=2\kappa\,dU(\log(m/\Lambda)).
$$
Add a finite signed atomic measure $\zeta$ at positive masses with $\int m\,d\zeta=2\kappa U(l_0)$. Put $\omega=\xi+\zeta$. Its first moment up to $m$ is $2\kappa U(\log(m/\Lambda))$ above all the atoms and $m_0$. Hence positive multiples attain equality in (2).

To verify (7), $\omega$ is finite since $d\xi$ has a tail proportional to $U'(\log(m/\Lambda))\,dm/m^2$. For the difference $\nu=w\omega$ the even Laplace transform has Fourier transform $\int 2m/(Q^2+m^2)\,d\nu$, by elementary integration and absolute convergence. Multiplying by $Q^2/2$ replaces the sharp first-moment cutoff at $|Q|$ by $1/(1+(m/Q)^2)$. In the log variable $x=\log(m/\Lambda)$ the change of weight is at most $e^{-2|x-l|}$ with $l=\log(|Q|/\Lambda)$. Integrating this against $U'(x)$ on $x\ge l/2$ costs $O(l^{\delta-1})$ and on $l_0\le x<l/2$ costs exponentially little. Fixed atoms contribute an error $O(Q^{-2})$. This proves (7) with $b_T=0$. For two states the same construction saturates (2) for any positive $W$.

In fact choose any finite list of distinct $z_j>0$. One can simultaneously impose
$$
 \int e^{-z_jm}\,d\omega(m)=0\quad\text{for every }j.
$$
The functions $m,e^{-z_1m},\ldots,e^{-z_nm}$ are linearly independent on any half-line. In a vanishing combination divide by $m$ at infinity, then successively remove exponentials in order of slowest decay by multiplying by their inverses at infinity. Thus their evaluation vectors span dimension $n+1$ even above $m_0$. Choose $n+1$ independent vectors and solve for the weights of $\zeta$ at those locations with the stipulated first moment and Laplace values opposite to those of $\xi$.

For $0\le w\le w_{\max}$ take $\rho_1=\rho_{\rm base}$ and $\rho_4=\rho_{\rm base}+w\omega$. A common positive base dominating $w_{\max}|\zeta|$ ensures positivity. It may contain a fixed common lowest pole below $m_0$ and a common ultraviolet continuum of polynomial growth. The latter cancels in the difference, with identical contact subtractions in the two channels. If needed each even transform extends as a tempered distribution by subtracting a finite Taylor jet of the test function at zero with a smooth cutoff, since (3) gives at most a power divergence there. Every sampled correlator and the lowest masses are independent of $w$.

For example on a compact positive temperature interval compare the convex pressures $T^4$ and $T^4+\lambda\max(T-T_*,0)$ for $\lambda>0$ with units of energy cubed. Use the corresponding bounded $w=T p'_+$ and, at coexistence, also the left value. The second pressure has latent heat $\lambda T_*$. The two spectral families agree at all the prescribed separations and have the same fixed lowest masses. This construction tests the information content of (3), (7) and (13) only. It makes no claim that these spectra or pressures arise in a local gauge theory.

## 8. Check against the published mass diagnostic

As a separate check of the motivating symmetry signal, take the signed dimensionless splitting $r_{\rm CS}=(m_{X_t}-m_A)/T$ within a reported chiral-spin grouping. Equality of the screening masses would require zero. This is an infrared diagnostic, with no assumed order-parameter property. Use every row above the quoted $T_c\simeq165$ MeV at spatial size $32^3$ and $am=0.00500$ (quoted mass 13.2 MeV) in [the two-flavor screening study, Tables I and III, version 4](https://arxiv.org/html/2501.12675v4). Negate the last column of Table III and use the reported error on the difference.

| $N_t$ | $T$ (MeV) | $x=m_{X_t}-m_A$ (MeV) | reported error $s$ (MeV) | $x/T$ |
|---|---|---|---|---|
| 14 | 189 | 315 | 127 | $5/3$ |
| 12 | 220 | 252 | 112 | $63/55$ |
| 10 | 264 | 100 | 28 | $25/66$ |
| 8 | 330 | 56 | 26 | $28/165$ |

Treating the printed numbers as given, the central ratios decrease. For a constant ratio $r$, the least possible maximum scaled residual is
$$
 \min_r\max_i |x_i-rT_i|/s_i
  =\max_{i,j}\frac{x_i T_j-x_j T_i}{s_i T_j+s_j T_i}
  =\frac{15561}{7804},\qquad r=\frac{7651}{23412}.
$$
Indeed the intervals $[(x_i-q s_i)/T_i,(x_i+q s_i)/T_i]$ intersect precisely when each lower endpoint is below or equal to each upper endpoint. The extreme pair is 189 and 330 MeV. For $r=0$ the maximum scaled residual is $25/7$. These are deterministic interval comparisons. They provide no confidence levels, control of systematics, or evidence of a singularity. Table I reports the $43$ tensor and its axial partner. It omits the $13$ tensor needed alongside $43$ in (1). Fitted masses cannot supply (8) even if both masses are known.

## 9. Verification boundary and open gap

The companion verifier checks the Clifford and matching algebra, RG exponents, a separate free Matsubara series, the finite filter identities and bounds at selected orders, examples of spectral cancellation and interpolation, and the interval computation in §8. The limits, error estimates and general inequalities are proved above. The verifier neither proves the physical hypotheses nor obtains continuum spectral data.

A decision for [PC-12465](https://openrsi.foundation/openrsi-physics/commons/p/PC-012465/) still requires nonperturbative information. For example, proving (14) in a neighborhood of every $T>T_c$ under the stated QCD inputs would suffice for analyticity. Detecting unequal limiting values in (1) for coexisting equilibrium phases would establish a first-order transition. Neither has been done here. Approximate multiplets at nonzero mass do not settle either question.
