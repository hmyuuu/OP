# A two-channel test of antiferromagnetic boundary scattering in a patchy d-wave superconductor

**Partial Result · [Physics Commons PC-9423 (PC-009423)](https://openrsi.foundation/openrsi-physics/commons/p/PC-009423/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

What becomes of the dispersive interference weight if the first contact with the antiferromagnetic (AF) boundary also drives spatial variations in tunneling spectra? In a commensurate AF plus d-wave model the contact is a saddle of the Bogoliubov energy. Weak disorder in large patches moves that saddle and produces a singular spatial response. The same saddle permits two distinct transfers, related by the AF vector. Their singular Fourier local density of states (LDOS) responses have different coherence factors even for a scalar impurity.

We derive a constraint on the two powers that eliminates **both** the single-site scattering strength and the distribution of patch shifts. Its inputs are the bias asymmetry of the clean logarithmic coefficients and the broadening dependence of the spatial LDOS variance. In the fixed nonzero impurity limit, the leading opposite-gap response cancels, but a same-gap response is compulsory. At weak scattering a dispersing signal can actually grow on the high-energy side. These are tests of a mechanism for the coincidence. There are two limitations to this mechanism. The spatial response is resonant on both sides, and the boundary contact and Fermi-surface tip energies differ.

The results concern the singular part of spin-averaged, site-resolved conductance in a specified scaling limit. No fit to copper-oxide data, localization result or identification of the observed kink with a saddle is assumed.

## 1. Model and conventions

Set the lattice spacing and nearest-neighbor hopping to one. All momenta are on the full square torus modulo $2\pi$. Put $Q=(\pi,\pi)$ and use
$$
 c=(\cos k_x+\cos k_y)/2,\quad d=(\cos k_x-\cos k_y)/2,\qquad
 a=A-Bd^2+C c^2,\quad R=\sqrt{M^2+16c^2}.
$$
Take $B=2,\ C=2/5$. These correspond to $t'=-0.3,\ t''=0.1,\ A=4t''-\mu$. The spin block $\sigma=\pm1$ in electron and time-reversed hole coordinates, each ordered as $k,k+Q$ (and their negatives for holes), is
$$
 H_\sigma=\tau_3(a-4c\rho_3)+\sigma M\rho_1+Dd\,\tau_1\rho_3.       \tag{1}
$$
Here $\tau$ acts on Nambu space and $\rho$ on the two folded components. The hole spinor includes the singlet sign. A normal electron eigenvector $e$ for $\xi_\pm=a\pm R$ pairs with hole vector $\rho_3e$, giving energies $\pm E_\pm$, where $E_\pm^2=\xi_\pm^2+D^2d^2$. Use $E=E_-$ and $\xi=\xi_-$. The AF order is static and collinear. Pairing and magnetization are prescribed, without impurity-induced readjustment.

We prove the statements for the entire path
$$
 A=1.50,\quad D=0.16,\quad 0.65\le M\le1.16,                         \tag{2}
$$
and separately for $A=1.65,\ D=0.60,\ M=1$ or $0.5$ from [the coexisting-order calculation, Eqs. 1–12 and Figs. 7–9](https://arxiv.org/pdf/0811.3751). The latter uses an enlarged superconducting gap for numerical visibility. Section 9 gives the carrier count and a control without folding. I choose (2) to vary the normal-state pocket area at fixed pairing and chemical potential. No empirical $M(p)$ law is assumed.

Use the retarded resolvent with positive Lorentzian half-width $\eta$. Write $N$ for the clean LDOS per spin, averaged over spins, with unit site tunneling weight. Thus
$$
 N=-\pi^{-1}\operatorname{Im}
 \frac12\sum_{\sigma=\pm1}\frac12\int_{\rm BZ}
 \operatorname{tr}_e\,G_\sigma(k)\,\frac{d^2k}{(2\pi)^2},\qquad
 G_\sigma(k)=(z-H_\sigma(k))^{-1}.
$$
The second half removes double counting. The site average here equals the local spin average by translation combined with spin reversal. Introduce one scalar potential $V$ at the origin. Define $\delta N(q)$ as the **unnormalized lattice sum** of the impurity-induced LDOS difference times $e^{-iq\cdot r}$, with the phase origin on the impurity. Inversion makes it real in the homogeneous problem. We use ordinary conductance, with positive and negative biases kept separate. A nonlinear ratio map and the modulus of a many-impurity map generally give different observables.

## 2. Contact energy and the theorem

Define
$$
 m=A-M,\quad h=\frac{D^2}{2B},\quad Z=\frac{m-h}{B}=\sin^2\alpha,\quad
 0<\alpha<\frac{\pi}{2},\qquad E_s=\sqrt{2hm-h^2},\qquad r=\frac{h}{E_s}.
$$
Use $s=\pm1$ for bias sign, $w_s=(1+sr)/2$. The subscript in $E_s$ always means saddle. Both biases are measured outward from zero, so positive $x$ below corresponds to larger absolute bias. The first contact with $c=0$ occurs at $d^2=Z$. The energy $E_F$ of a tip defined instead by $\xi=0$ on that line satisfies
$$
 E_F=D\sqrt{m/B},\qquad
 \boxed{E_F/E_s=\sqrt{1+r^2}}.                                      \tag{3}
$$
In particular, the measurable asymmetry of the singular coefficients below predicts the fractional separation in this band.

Choose $K=(\pi/2+\alpha,\pi/2-\alpha)$. The transfers are
$$
 q_7=(2\alpha,-2\alpha)=2K-Q,\qquad q_4=q_7+Q=2K\pmod {2\pi}.
$$
The subscripts denote the exchanged-coordinate and inversion geometries of the octet. They label momenta even when no octet can be resolved. The two endpoints have opposite gap signs at $q_7$ and equal signs at $q_4$. In orthonormal coordinates normal and tangent to the boundary, denoted by $u,v$ along $(1,1),(1,-1)$ at $K$, set
$$
 H_2(u,v)=a_v v^2-b_u u^2,\quad
 a_v=\frac{B^2 Z(1-Z)}{E_s},\qquad
 b_u=\frac{h(8/M-C)(1-Z)}{2E_s},\qquad
 C_*=\frac{1}{4\pi^2\sqrt{a_v b_u}},\quad \beta=8\pi C_* .            \tag{4}
$$

### Patch and resolution limit

Take $\lambda\downarrow0$, $L=\log(1/\lambda)$, $\eta=\lambda\gamma$, $z=s(E_s+\lambda x)+i\lambda\gamma$, with $\gamma>0$. The local parameters $(A,M,D)$ can shift by $\lambda(\dot A,\dot M,\dot D)$ with any fixed bounded joint distribution. Only their induced first-order energy shift
$$
 X=r(\dot A-\dot M)+\frac{D Z}{E_s}\dot D                              \tag{5}
$$
enters. In particular a fluctuating AF amplitude alone works. We sample patch interiors using the same distribution for clean spectra and isolated impurity centers. The potential is identical across patches. A precise sufficient domain-size limit is given in Section 6. Keep the distribution of $X$ fixed when varying $\gamma$.

Use the real and complex functions
$$
 U_\gamma(x)=-\tfrac12\log(x^2+\gamma^2),\qquad
 J_s(x,y)=\int_0^1\frac{dt}{s[x-t(1-t)y]+i\gamma}.
$$
For $q=q_j+\sqrt\lambda\,\ell$ put $y=H_2(\ell)$ using the same axes for both transfers. All local limits are uniform on compact sets of $x,\ell$, compact subintervals of $\gamma>0$ and bounded sets of patch parameters.

**Theorem.** The clean local spectrum in one patch has the expansion
$$
 N_s(x)=4C_* w_s\{L+U_\gamma(x-X)\}+c_s+o(1),                         \tag{6}
$$
where $c_s$ is independent of the patch, $x$ and $\gamma$. Denote the coefficient of $L$ by $n_s=4C_*w_s$, so $r=(n_+-n_-)/(n_++n_-)$.

Let $\beta L V\to b$ real, or $|b|=\infty$ for a fixed finite nonzero scalar potential. The two limiting signals per patch are
$$
 \begin{aligned}
 \mathcal{Q}_{j,s}(x,\ell)&=\lim_{\lambda\to0}
        \frac{8\pi\lambda L}{w_s}\delta N_s(q_j+\sqrt\lambda\,\ell)\\
 &=\operatorname{Re}\{A_{j,s}J_s(x-X,y)\},\\
 H_s&=(1+i b w_s)(1-i b w_{-s}),\\
 A_{7,s}&=\frac{b}{H_s},\qquad
 A_{4,s}=\frac{b(sr-2i b w_s w_{-s})}{H_s}.
 \end{aligned} \tag{7}
$$
At infinity these coefficients are $0,-2i$, respectively. For the Born derivative at $V=0$, the corresponding limit of $\lambda\,\partial_V\delta N_s/(C_*w_s)$ has coefficients $1,sr$ in place of $A_{7,s},A_{4,s}$. This last limit removes the trivial zero of (7) at $b=0$.

The following relation is independent of the patch law and the impurity strength. With expectation over patches define
$$
 \begin{aligned}
 \mathcal{V}_\gamma(x)&=\lim_{\lambda\to0}\frac{\operatorname{Var} N_s(x)}{n_s^2},
 &\mathcal{A}(\gamma)&=\int_{\mathbb R}\mathcal{V}_\gamma(x)\,dx,\\
 P(\gamma)&=\frac{\pi}{2\gamma}-\tfrac14\mathcal{A}''(\gamma),
 &P_j(\gamma)&=\int_{\mathbb R}\big|\mathbb E \mathcal{Q}_{j,s}(x,0)\big|^2 dx .
 \end{aligned}
$$
Each definition uses the limiting line shape first and an increasing detuning window second. The expectation is **before** squaring. Then $P>0$, the powers are independent of $s$, and
$$
 \boxed{\ (P_4+P_7)^2-4r^2P_7^2=4P(P_4-r^2 P_7)\ },                 \tag{8}
$$
$$
 \frac{\pi}{2\gamma}\frac{1}{1+\operatorname{Var}(X)/(2\gamma^2)}
 \le P\le\frac{\pi}{2\gamma},\quad
 0\le P_7\le P,\qquad r^2P_7\le P_4\le4P .
$$
In particular a fixed nonzero $V$ gives $P_4=4P,\ P_7=0$ on this scale. For nonzero limiting scattering $b$ including infinity, at least one singular response must survive. Conversely, the leading Born powers, using the derivative normalization, are $P_7^{\rm B}=P$ and $P_4^{\rm B}=r^2P$. The distinction between the two limits matters for any interpretation as extinction.

## 3. Geometry and isolation

On $c=0$ the lower energy satisfies the exact identity
$$
 E^2=(m-Bd^2)^2+D^2d^2=E_s^2+B^2(d^2-Z)^2.
$$
This proves (3) for the lower band. At $K$, $c=-\cos\alpha\,u/\sqrt2+O(|(u,v)|^2)$ and $d=-\cos(u/\sqrt2)\sin(\alpha+v/\sqrt2)$. Since $\partial_{c^2}E^2=2h(C-8/M)$ there, $E=E_s+H_2+O(|(u,v)|^3)$. Differentiating the minimum gives (5). Thus the AF boundary fixes a change of contour connectivity, with zero quasiparticle velocity at contact, without imposing a cutoff.

For all the folded bands in Section 1, $A+M>B$, so the upper band has no Fermi surface. Its squared energy is minimized in $c$ at zero for each fixed $d$, and is bounded below by $2h(A+M)-h^2>E_s^2$ by completing the square. For the lower band $\partial_{c^2}\xi=C-8/R<0$. In the open diamond $|c|+|d|<1$, a stationary point with $c\ne0$ requires $\xi=0$ and then $d=0$, a node. At $c=0,d=0$ one has $m>E_s$. The coordinate chart fails on the edges, but there
$$
 \xi\le A-B-(B-C)c^2
$$
by $R\ge4|c|$ and $2B=4$. For $|d|\ge3/4$ one has $D|d|>E_s$, and otherwise $B-A+(B-C)/16>E_s$. Thus the only critical points at this energy are the eight symmetry copies of $K$ in the full zone. The sufficient strict bounds are checked over the whole path by `band` in the verifier. They also exclude positive critical energies below contact.

The full-zone stars can be written as $(i(\pi/2+u'\alpha),j(\pi/2-u'\alpha))$ for independent signs $i,j,u'$. At each specified transfer there are two ordered pairs, both with the axes of (4). There is no extra coincidence since $0<\alpha<\pi/2$ and $\alpha\ne\pi/4$. These facts follow by subtracting the coordinates, matching coefficients modulo $2\pi$ and using $4\alpha\ne\pi$. The pair multiplicity cancels the factor $1/2$ from folding, whereas the clean multiplicity after folding is four.

### Excluding a common regular arc

A continuum of exactly nested regular states could contribute on the same scale as (7). We give an exclusion specific to these bands. Write $U=\cos^2((k_x+k_y)/2)$ and $Y=\cos^2 v'$, $v'=(k_x-k_y)/2$. Then $c^2=UY,\ d^2=(1-U)(1-Y)$. Both transfers preserve $U$ and send $v'$ to $v'+2\alpha$ modulo $\pi$ (or the reverse for the opposite convention). The energy equation implies
$$
 F(U,Y)=(a^2+R^2+D^2d^2-E_s^2)^2-4a^2R^2=0.
$$
This is quartic in $Y$ with leading coefficient $[B(1-U)+CU]^4>0$ on $[0,1]$. In $z'=e^{2iv'}$, multiply by $(z')^4$ to obtain a polynomial of degree eight with nonzero constant and leading coefficients on this interval. A common arc cannot have constant $U$, and a varying $U$ would force the resultant in $z'$ of the polynomial and its rotated copy to vanish identically. We show it is nonzero at $U=1$.

There the four $Y$ roots come from
$$
 (A+CY\pm E_s)^2=M^2+16Y .
$$
For each sign the quadratic difference is positive at zero, negative at $T=\min(Z,1-Z)$ and at one, and positive at large $Y$. Indeed $A-M>E_s$ and $\xi(c=\sqrt T,d=0)<-E_s$ with $\xi$ decreasing. Thus two roots lie in $(0,T)$ and two exceed one, counting multiplicity. For the large roots $z'$ is positive real and off the unit circle. Multiplication by $e^{4i\alpha}$ cannot send it to another admissible root. For the small roots $v'$ lies within strictly less than $\min(\alpha,\pi/2-\alpha)$ of $\pi/2$ modulo $\pi$. Two such angles cannot differ by $2\alpha$ modulo $\pi$. This proves the exclusion, including for the complex polynomial used in the resultant argument.

## 4. Singular integrals

For clarity, the following calculations use retarded-retarded Green functions throughout. Replacing either by an advanced Green function or multiplying spectral densities would change the answer.

First consider a scalar pole with dispersion $f=sE$ and a smooth matrix weight $W$ localized near one saddle $k_0$. Write $d\nu=d^2k/(2\pi)^2$. Two-dimensional stationary phase at a nondegenerate saddle gives, for $\tau\ge1$,
$$
 \int W(k)e^{-i\tau f(k)}d\nu
 = e^{-i\tau f(k_0)}\frac{\pi C_*}{\tau}W(k_0)+O(\tau^{-2}).
$$
The signature is zero and $|\det f''|=4a_v b_u$. With shifted patch parameters take the corresponding shifted stationary point and coefficients. The elementary Laplace representation of $(z-f)^{-1}$ has prefactor $-i$ and exponential $e^{i\tau(z-f)}$. Integration yields
$$
 \int\frac{W(k)d\nu}{z-f(k)}
 =-i\pi C_*W(k_0)\,[L-\log(\gamma-is(x-X))]+\mathrm{const}+o(1).    \tag{9}
$$
The log is on the right half-plane. For example, the integral from 1 to infinity of $e^{-\lambda a'\tau}/\tau$ equals $L-\log a'$ plus a universal constant and $o(1)$, by subtracting the case $a'=1$ and differentiating in $a'$. The stationary-phase remainder is integrable, so the constant has the same limit across the patches. Changing the coefficient by $O(\lambda)$ costs $O(\lambda L)$. A regular level contributes only to the constant, by a smooth energy coordinate and the boundary value of the Cauchy integral. The electron trace of the pole is $w_s$ at contact. Taking $-\operatorname{Im}/\pi$ in (9) and counting saddles gives (6).

At a matched pair, put $f_1(k)=sE(k)$ and $f_2(k)=sE(k+q)$, with the patch band in both. The exact identity
$$
 \frac1{(z-f_1)(z-f_2)}
 =\int_0^1\frac{dt}{[z-(1-t)f_1-tf_2]^2}
$$
is valid for $\operatorname{Im}z>0$. For $p$ measured from the unperturbed first saddle, the quadratic part of the combined phase divided by $s$ is
$$
 E_s+\lambda X+ H_2(p+t\sqrt\lambda\,\ell)
                 +\lambda t(1-t)H_2(\ell).
$$
The stationary value has error $O(\lambda^{3/2})$ uniformly in $t$. This follows by Taylor expansion and the implicit function theorem, since both Hessians coincide and are invertible. The shifts of the saddle locations themselves are $O(\lambda)$. With a sufficiently small fixed cutoff there is only one stationary point in each pair neighborhood. Apply stationary phase now with Laplace prefactor $-\tau$ for the squared pole. The remainder integrates to $O(1+L)$ and the leading coefficient changes by $O(\sqrt\lambda)$. Thus for a smooth numerator, with $W_0$ its value at the limiting pair,
$$
 \lambda\int\frac{W(k,q)d\nu}{(z-f_1)(z-f_2)}
 = -i\pi C_* W_0 J_s(x,y)\big|_{x\mapsto x-X}
   +O(\sqrt\lambda+\lambda L).                                      \tag{10}
$$
This argument needs no extension of a quadratic saddle to infinite momenta.

For use also with the full impurity matrix, the remaining terms after multiplication by $\lambda$ are smaller than any fixed inverse power of $L$. Here are details. A single absolute pole integrates to $O(1+L^2)$ by a regular coordinate or, near a saddle, Morse coordinates with energy offset proportional to a product of two coordinates. In the latter chart one integrates a log density against an absolute Cauchy denominator, splitting at a constant times $\lambda$ around the saddle energy. Where either limiting pole is separated from the energy, this suffices. Outside matched neighborhoods at a joint zero at least one pole is regular. Use its unperturbed energy offset and a tangential coordinate as local variables. On the zero slice of that offset the other offset is analytic and has a zero of finite order $n\ge1$, by the common-arc exclusion. On a small rectangle a tangential derivative of order $n$ is bounded away from zero. The same holds after the small parameter and momentum changes. Where the second offset has absolute value below $\lambda^{1/3}$, the tangential length per slice is $O(\lambda^{1/(3n)})$. This one-dimensional estimate follows by choosing $n+1$ points separated by a constant times the length of the sublevel set divided by $n+1$ and applying the divided-difference mean value theorem. Use $1/(\lambda\gamma)$ on that pole and integrate the regular pole in the other coordinate, costing $O(1+L)$ (equivalently use the perturbed regular energy as coordinate). On the complement use $\lambda^{-1/3}$ instead. A finite cover gives the assertion. Bands separated from the target need only a smooth resolvent there, so possible degeneracies far from the shell cause no projector singularity.

## 5. Single-site scattering and the cancellation

Let $j_e=(1,1,0,0)^T,\ j_h=(0,0,1,1)^T$ in the folded basis at an even origin. For each spin, the on-site propagators are
$$
 g_{\sigma a'}=\tfrac12\int j_{a'}^T G_\sigma(k)j_{a'}\,d\nu,\qquad a'=e,h.
$$
The local anomalous element vanishes by $k_x\leftrightarrow k_y$ accompanied by $\tau_3$. For real scalar potential $V\ne0$ the exact on-site scattering amplitudes obtained by the resolvent identity are
$$
 T_{\sigma e}=(V^{-1}-g_{\sigma e})^{-1},\qquad
 T_{\sigma h}=(-V^{-1}-g_{\sigma h})^{-1}.
$$
With $\widehat T_\sigma=\sum_{a'=e,h}j_{a'}T_{\sigma a'}j_{a'}^T$ one obtains
$$
 \delta N(q)=-\frac1\pi\operatorname{Im}\frac12\sum_\sigma\frac12
 \int\operatorname{tr}_e\big[G_\sigma(k)\widehat T_\sigma G_\sigma(k+q)\big]\,d\nu .       \tag{11}
$$
Indeed the site insertion sums the two folded components on each leg. A density measurement at transfer $q$ joins the same electron component of the two legs if $k+q$ is used without reduction to the magnetic zone. Summing this trace on the full torus counts each physical momentum twice. This also explains why reducing $q_4$ to $q_7$ while leaving the measurement vertex unchanged would be incorrect.

At $c=0$ a lower-band electron vector is $e=(1,-\sigma)^T/\sqrt2$, its hole partner $f=\rho_3e$. A normalized pole spinor can be taken as
$$
 \psi_{s}=(\sqrt{w_s}\,e,\ s\,\mathrm{sgn}(d)\sqrt{w_{-s}}\,f)^T .
$$
Thus only the spin-minus electron and spin-plus hole at the origin have singular on-site propagators. With $\Lambda=L-\log(\gamma-is(x-X))$, (9) gives
$$
 g_{-e}=-i\beta w_s\Lambda+d_s+o(1),\qquad
 g_{+h}=-i\beta w_{-s}\Lambda-\overline{d_{-s}}+o(1).                 \tag{12}
$$
Here $d_s$ is a finite background constant, unrelated to the form factor $d$. The second constant follows by particle-hole conjugation between spin blocks. The factor $\beta$ contains four effective saddles and the squared site overlap two. The other two propagators are bounded. Their limiting negative imaginary parts are strictly positive from regular pieces of the shell near the saddles where $c\ne0$, $d\ne0$ and both sublattice weights are nonzero. Consequently even the nonsingular $T$ elements are bounded for real $V$, including near a resonance. For $V=0$ use $T=0$.

In (11), inserting the two pole projections and averaging spins gives the numerator
$$
 w_s\big[w_s T_{-e}+\epsilon_j w_{-s}T_{+h}\big],\qquad
 \epsilon_7=-1,\quad\epsilon_4=+1.                                  \tag{13}
$$
In fact the electron trace supplies $w_s$, the site overlaps give two before spin averaging, and only the hole contribution involves the relative sign of $d$. The other two site channels have zero projected weight, so their bounded amplitudes multiply only the remainder in (10) or the regular terms estimated after it. Inserting (12) into (13) gives
$$
 \lim\beta L\big[w_s T_{-e}+\epsilon_j w_{-s}T_{+h}\big]
 =\frac{b w_s}{1+i b w_s}-\epsilon_j\frac{b w_{-s}}{1-i b w_{-s}} .
$$
Together with the factor $-i\pi C_*$ in (10) this proves (7). For the derivative at zero the two $T$ derivatives are $1,-1$, proving the Born formula.

**What cancels at fixed $V$.** Both weighted amplitudes tend to $1/(i\beta L)$ at leading order. They subtract at $q_7$. The next order follows directly by expanding (12),
$$
 \beta^2 L^2(w_sT_{-e}-w_{-s}T_{+h})\ \longrightarrow\
 \frac{V^{-1}-d_s}{w_s}+\frac{V^{-1}-\overline{d_{-s}}}{w_{-s}} .    \tag{14}
$$
The common log of the detuning cancels. This coefficient can depend on the full band. Equation (8) therefore implies suppression by at least one logarithmic order in amplitude. The raw signal need not vanish. At $q_4$ the leading line is $-2\gamma/[(x-X)^2+\gamma^2]$ at $\ell=0$ for either sign in (7). After dividing by the clean logarithmic coefficients it is even in bias. It can therefore disappear from the *linearized* log conductance ratio, whereas the leading $q_7$ term for finite $b$ is odd since $A_{7,-}=\overline{A_{7,+}}$ and $J_-=-\overline{J_+}$. The compulsory signal is a prediction for calibrated raw conductance. We do not linearize a strong local impurity core to assert a result for the full experimental ratio map.

## 6. From spatial variance to coherent powers

### Locality of the patch limit

One can use literal spatial domains in (1). A sufficient condition is that all sites and bonds within distance $R_\lambda$ of each sampled center have the given patch parameters, with
$$
 \lambda R_\lambda/\log(1/\lambda)\to\infty .
$$
Outside this ball allow uniformly bounded self-adjoint continuations of fixed finite range. Take the sample and domain sizes to infinity as required, testing the isolated impurity relative to its own clean environment.

To see this, conjugate the lattice Hamiltonian by an exponential of the truncated distance from a site with exponent $a_0\eta$ for a sufficiently small constant $a_0>0$. Finite range bounds the norm of the change by $C'\,a_0\eta<\eta/2$ by row and column sums. The resolvent bound and Neumann expansion imply $|G_{ij}|\le 2\eta^{-1}\exp(-a_0\eta|i-j|)$ after removing the truncation, also with the scalar site impurity present. For a site within half the radius, compare each resolvent to its homogeneous continuation by the resolvent identity. Every term involving the exterior gains an exponential in $\eta R_\lambda$ up to polynomial factors in $\eta^{-1}$ and $R_\lambda$. Outside the half-radius, the impurity difference itself has this decay by the single-site resolvent identity. Summing over the sites still gives an error smaller than any power of $\lambda$ for bounded $V$. For the Born derivative use the product of the two clean resolvents to the origin. This proves the patch interpretation of (6) and (7) for interior sampling. There is no such conclusion here for domains only a few lattice spacings across.

### Variance identity

Equation (6) gives $\mathcal{V}_\gamma(x)=\operatorname{Var}U_\gamma(x-X)$. The covariance between the two biases divided by $n_+ n_-$ has the same limit at matched absolute biases. This is an absolute LDOS effect. The relative rms is $O(1/L)$ in this weak-disorder limit. For fixed noncritical biases away from contact the patch differences tend to zero by regularity, and in the scaled tails $\mathcal{V}_\gamma(x)=\operatorname{Var}(X)/x^2+O(|x|^{-3})$.

Put $f_\gamma(x)=x/(x^2+\gamma^2)$ and $g_\gamma(x)=\gamma/(x^2+\gamma^2)$. Overbars on these two functions mean averaging a translate by $X$. With Fourier convention $\widehat f(k)=\int e^{-ikx} f(x)\,dx$, the two transforms are $-i\pi\,\mathrm{sgn}(k)e^{-\gamma|k|}$ and $\pi e^{-\gamma|k|}$ in $L^2$, by inverse transformation. Consequently $\bar f,\bar g$ are orthogonal and have the same squared norm. For $\phi(k)=\mathbb E e^{-ikX}$ this norm is
$$
 P_0=\pi\int_0^\infty e^{-2\gamma k}|\phi(k)|^2\,dk
 =\frac{\pi}{2\gamma}\mathbb E\,\frac{1}{1+(\Delta/2\gamma)^2},
 \qquad \Delta=X-X'
$$
where $X'$ is an independent copy. Orthogonality holds even for an asymmetric distribution, because the common transform factor contributes $|\phi|^2$.

For the variance, integrate half the expected squared difference of two translates of $U_\gamma$. Although $U_\gamma$ itself is not square integrable, its translated difference is in $L^2$. Its derivative is the corresponding difference of $-f_\gamma$. Dividing its derivative transform by $ik$ away from zero and applying Plancherel gives
$$
 \begin{aligned}
 \mathcal{A}(\gamma)
 &=\pi\int_0^\infty\frac{1-|\phi(k)|^2}{k^2}e^{-2\gamma k}\,dk\\
 &=\pi\mathbb E\left[\Delta\arctan\frac{\Delta}{2\gamma}
                 -\gamma\log\left(1+\frac{\Delta^2}{4\gamma^2}\right)\right].
 \end{aligned}                                                        \tag{15}
$$
The second line follows by integrating the transform of $1-\cos(k\Delta)$ twice in $\Delta$ with zero value and first derivative at zero. Bounded shifts justify differentiation under the integral at every positive $\gamma$. Therefore
$$
 \mathcal{A}''=2\pi/\gamma-4P_0,\qquad P=P_0 .
$$
Jensen's inequality applied to the pair expression using $\mathbb E\Delta^2=2\operatorname{Var} X$ proves the bounds on $P$. For $|X|\le H$ and a scaled scan truncated at $|x|\le W>H$, the missing integral of $\bar f^2$ is at most $2/(W-H)$, and that of $\mathcal{V}_\gamma$ at most $2\operatorname{Var}(X)/(W-H)$ by the mean value theorem. These bounds control the limiting functions, without exchanging a whole-band integral and a local asymptotic expansion.

### Eliminating the impurity

At zero offset $J_s(x,0)=s f_\gamma(x)-i g_\gamma(x)$. Orthogonality proves $P_j=|A_{j,s}|^2P$. Set $u_0=w_+w_-=(1-r^2)/4$ and $D_b=(1+b^2w_+^2)(1+b^2w_-^2)$. Then
$$
 \frac{P_7}{P}=\frac{b^2}{D_b},\qquad
 \frac{P_4}{P}=\frac{b^2(r^2+4b^2u_0^2)}{D_b},\qquad
 D_b-b^2=(1-b^2u_0)^2 .
$$
Substitution gives (8) including its endpoints. Also $4D_b-b^2(r^2+4b^2u_0^2)=4+(2+r^2)b^2$. The upper bound on $P_7$ is attained at $b^2u_0=1$. Averaging individual powers would replace $P$ by $\pi/(2\gamma)$ for that statistic. Randomly positioned, unregistered impurities in one field of view pose a separate interference problem.

## 7. A dispersing signal above contact and an explicit patch test

For any channel (7) predicts the entire nearby profile from the centered one,
$$
 \mathbb E\mathcal{Q}_{j,s}(x,\ell)
 =\int_0^1\mathbb E\mathcal{Q}_{j,s}(x-t(1-t)y,0)\,dt.                 \tag{16}
$$
Consider the positive-bias Born derivative at $q_7$. Along the tangent, $y=a_v\ell_v^2\ge0$, its normalized mean is
$$
 F_\gamma(x,y)=\int_0^1\bar f_\gamma\big(x-y/4+(y/4)u^2\big)\,du .
$$
For $x<-H-\gamma$ its absolute value decreases with $y$, because the argument of every translate starts below $-\gamma$ and decreases. For $x\to+\infty$ and any fixed $d_0>H$,
$$
 \sqrt x\,F_\gamma(x,4(x-d_0))\ \longrightarrow\
 \int_0^\infty \bar f_\gamma(d_0+t^2)\,dt>0,\qquad
 F_\gamma(x,0)\sim 1/x .
$$
This follows by $t=u\sqrt{x-d_0}$ and integrability. Moreover the maximum of $|F_\gamma|$ over $y\ge0$ occurs at $y/(4x)\to1$. Below $y/(4x)=1-\delta$ the bound is $O_\delta(1/x)$. Above $1+\delta$ write $a'=y/4$, $u_0'=\sqrt{1-x/a'}$, bounded away from zero. The absolute integrand is at most a constant times $(1+a'|u-u_0'|u_0')^{-1}$ by bounded shifts, giving $O_\delta(\log x/x)$ uniformly there. Continuity and decay in $y$ give a maximum. Thus in the limiting profile the dominant tangent offsets move as $\ell_v\sim\pm2\sqrt{x/a_v}$. For the fixed-potential $q_4$ profile the same argument applies with $-2\bar g_\gamma$ instead of $\bar f_\gamma$ and center of order $x^{-2}$. These are iterated limits, first $\lambda\to0$ at fixed detuning, then large positive detuning. A saddle response near the octet endpoint need not look like a continuation of the low-energy octet.

For a concrete nontrivial example take equiprobable $X=\pm1$, realizable by $\dot M=\mp1/r$ alone, and $\gamma=1$. Then
$$
 \mathcal{V}_1(x)=\frac1{16}\log^2\frac{(x+1)^2+1}{(x-1)^2+1},\qquad
 P=3\pi/8,\qquad \mathcal{A}''(1)=\pi/2 .
$$
The variance is zero exactly at the mean contact and peaks at $x=\pm\sqrt2$ by differentiation. It would be misleading to call the center a one-sided threshold. Averaging removes only a quarter of the integrated coherent power at either transfer with nonzero coefficient. At $x=16$ the averaged $F_1(16,60)$ lies in $[0.208184,0.212091]$, over three times its value at zero offset. Without shifts $F_1(16,64)\in[0.213275,0.217183]$, also more than three times the center. No QPI visibility threshold is chosen for these comparisons.

## 8. A signed-area test robust to correlated scattering strengths

A sampling concern is that defects may prefer certain patches. In a second ensemble let the limiting real $b$ have arbitrary dependence on bounded $X$. For example, take $V=b/(\beta L)$ for bounded random $b$ and permit also fixed finite potentials bounded away from zero for the $|b|=\infty$ class. Use the resulting joint distribution at impurity centers for all averages in this section. Equation (7) remains conditional on each draw. Equation (8) need no longer hold. A replacement that does not require the clean patches to have the same sampling weights is
$$
 \boxed{\quad
 \sum_{j=4,7}\int_{\mathbb R}\mathbb E\big[\mathcal{Q}_{j,s}(x,0)^2\big]\,dx
 =-\frac{1}{\gamma}\lim_{W\to\infty}\int_{-W}^W
                    \mathbb E\mathcal{Q}_{4,s}(x,0)\,dx .\quad}           \tag{17}
$$
There is no subtraction of opposite-bias data here. The sign refers to centering the Fourier transform on the defect.

Indeed, write $e=bw_s/(1+ibw_s)$ and $h'=-bw_{-s}/(1-ibw_{-s})$. Both satisfy $-\operatorname{Im}z=|z|^2$ and are bounded by one. Then $A_{4,s}=e+h'$, $A_{7,s}=e-h'$ and
$$
 -2\operatorname{Im} A_{4,s}=|A_{4,s}|^2+|A_{7,s}|^2 .
$$
A single translated $f_\gamma$ has zero symmetric integral in the limit, uniformly in the bounded shifts. A translated $g_\gamma$ integrates to $\pi$. Their orthogonality and squared norms $\pi/(2\gamma)$ give (17). The symmetric limit matters because the dispersive part has a $1/x$ tail.

In particular a nonzero probability of nonzero $b$ forces a strictly negative signed area and hence a nonvanishing averaged $q_4$ profile, even with both impurity signs and correlated local detuning. Using coherent powers on the left instead gives a lower value by exactly the integrated sum of the two variances, with equality only for almost surely identical profiles. For fixed common $b\ne0$ the coherent-to-individual total power ratio is especially simple,
$$
 \frac{P_4+P_7}{\sum_j\int\mathbb E[\mathcal{Q}_{j,s}^2]\,dx}
 =\frac{2\gamma P}{\pi}
 =1-\frac{\gamma}{2\pi}\mathcal{A}''(\gamma).                           \tag{18}
$$
Thus a common multiplicative calibration of the two defect signals cancels from this ratio. The right side also equals $2\gamma/\pi$ times the squared $L^2$ norm of the derivative of the mean normalized limiting clean line, since $U_\gamma'=-f_\gamma$. Subtracting an $x$-independent background has no effect. These are alternative ways of testing dephasing by energy shifts. A sign violation of (17) cannot be repaired by changing the shift distribution.

## 9. Density dependence and unfolded control

Use the **normal-state** filling of the Hamiltonian at the given chemical potential to label doping, with $p=1-n$ for both spins together. No adjustment for pairing-induced changes to the particle number is made. On (2) the upper band is empty and the lower band accommodates one electron per site including spin. Thus $p$ is the fraction of the full zone with $\xi>0$. The cosine change of variables and evenness in $c,d$ give
$$
 p(M)=\frac8{\pi^2}\int_0^{1/2}dc\int_0^{d_{\max}(c)}
 \frac{dd}{\sqrt{[1-(c+d)^2][1-(c-d)^2]}},\qquad
 d_{\max}(c)=\sqrt{\frac{[A+Cc^2-R]_+}{B}}.                           \tag{19}
$$
The chart edge bound and monotonicity in $c^2$ ensure the pocket is inside the diamond and $d_{\max}$ vanishes by $1/2$. In particular $p(M)$ is continuous and strictly decreasing since each nontrivial section contracts as $M$ increases. Equations (3)–(8) and (19) define a single-valued prediction throughout the interval by inversion. At fixed $D,A$, $E_s$ and $\alpha$ grow and $r$ decreases with increasing $p$. The Born power ratio decreases from about $0.00950$ to $0.00378$.

| $M$ | $p$ enclosed | $E_s$ enclosed | $2\alpha/\pi$ enclosed | $r$ enclosed |
|---:|---:|---:|---:|---:|
|1.16|[0.067612, 0.067840]|[0.0656585, 0.0656586]|[0.267834, 0.267835]|[0.097474, 0.097475]|
|1.10|[0.079219, 0.079485]|[0.0712673, 0.0712674]|[0.292613, 0.292614]|[0.089802, 0.089803]|
|1.00|[0.098266, 0.098599]|[0.0797435, 0.0797436]|[0.330975, 0.330976]|[0.080257, 0.080258]|
|0.90|[0.116869, 0.117279]|[0.0874016, 0.0874017]|[0.366783, 0.366784]|[0.073225, 0.073226]|
|0.80|[0.134934, 0.135432]|[0.0944406, 0.0944407]|[0.400875, 0.400876]|[0.067767, 0.067768]|
|0.70|[0.152354, 0.152951]|[0.1009902, 0.1009903]|[0.433825, 0.433826]|[0.063372, 0.063373]|
|0.65|[0.160779, 0.161430]|[0.1041107, 0.1041108]|[0.450011, 0.450012]|[0.061473, 0.061474]|

The [published AF calculation, Sec. V](https://arxiv.org/pdf/0811.3751) reports crossovers of $0.33$ and $0.45$ for the two reference bands in order of decreasing $M$. The exact saddle values here are $0.33$ and $\sqrt{0.1989}\simeq0.445982$, while the reconstructed Fermi-surface estimates are $\sqrt{0.117}$ and $\sqrt{0.207}$. The saddle values agree with the reported energies to the stated precision.

The order of limits in (7) has practical consequences here. For [the same calculation, Eq. 12 and the parameter discussion](https://arxiv.org/pdf/0811.3751), $V=0.1$ and $\eta=0.02$. With $\gamma=1$, the log term alone gives $\beta L |V|<0.2$ in both examples, since $C_*<0.01971$ and $\log 50<4$. Thus one cannot use the $|b|=\infty$ cancellation to explain their finite-resolution plots. The finite parts of (12) and the regular scattering background would be needed for such a comparison.

**Unfolded control.** At $M=0$ restore the single physical band $\xi_0=A-Bd^2+Cc^2-4c$. Keeping the sorted lower folded eigenvalue with $|c|$ would introduce a spurious cusp. Choose $A=1.60,\ D=0.16$. At the constrained minimum on $c=0$, $\xi_0=h$ and $\partial_c E^2=-8h\ne0$. At the Fermi-surface crossing $\xi_0=0$ and $\partial_d E^2=2D^2d\ne0$. In fact there is no critical energy from just above zero through $D\sqrt{A/B}$. In the interior $\partial_c\xi_0$ never vanishes, leaving only nodes. On the positive-$c$ edge $\xi_0\le A-B$, and on the negative-$c$ edge
$$
 \xi_0=A-B+8|c|-(B-C)c^2 .
$$
For $|c|\ge0.1$ this exceeds $D\sqrt{A/B}$ on that negative edge. For $|c|<0.1$ use $|d|>0.9$ instead. The normal-state count gives $p\in[0.226706,0.227125]$. Thus the same nominal boundary admits a regular crossing without this singular amplification. We impose the absence of AF order at the control point. The calculation does not derive a critical doping or predict an unbroken octet at all subgap biases.

## 10. Verification details

The script `verify_all.py` is independent of data files and uses rational arithmetic and integer square roots. Its enclosures have outward-rounded decimal endpoints. It checks the continuous band inequalities using extrema, the contact polynomial, metric, ordered pairs and finite algebraic witnesses for the projectors, on-site residues, complex amplitudes, power relation and mixture identity. For (8) specifically, after multiplication by $D_b^2$ the residual in $w_+,b$ has degree at most eight in each variable. The verifier checks a rectangular grid of 15 by 17 distinct rational points, enough by polynomial interpolation. For two translates at $x_i,x_j$ with coefficient vectors $a,b$ multiplying $(f_\gamma,g_\gamma)$, their inner product divided by $\pi$ is
$$
 \frac{2\gamma(a_1 b_1+a_2 b_2)+(x_i-x_j)(a_2 b_1-a_1 b_2)}
 {4\gamma^2+(x_i-x_j)^2}
$$
by the same Fourier transforms. This formula is used in the correlated example with three different strengths including zero.

* In (19) the Jacobian increases separately in $c,d\ge0$ as follows by differentiating its squared denominator. The section height decreases. On each of 1,024 strips take the left $c$ and right height for a lower sum, and the right $c$ and left height for an upper sum. Bound the inner integral by 256 rectangles with coordinates rounded outwards in units $2^{-32}$. Check every upper corner is inside the chart.
* In the control count, for $X_1=\cos k_x,X_2=\cos k_y$, $5\xi_0=8-10(X_1+X_2)-2(X_1^2+X_2^2)+6X_1 X_2$. This is nonincreasing in each cosine. In $[0,\pi]^2$ count fully and possibly occupied squares on an $8192^2$ grid by monotone row search and use $p=1-2\,\mathrm{area}_{\rm occ}/\pi^2$. Cosines on the half interval use alternating Taylor bounds through degrees 26 and 28, then reflection.
* The $\pi$ enclosure uses $16\arctan(1/5)-4\arctan(1/239)$, verified by the tangent addition rule with the angle in $(3,4)$. For $\alpha$ reduce $\arctan\sqrt{Z/(1-Z)}$ by $\pi/4$. Alternating series bounds and monotone square roots suffice. For $F_1$ the absolute derivative of the integrand in $u$ is bounded by 32. The $N=4096$ midpoint quadrature error is at most $8/N$ plus outward arithmetic rounding.
* Sections 3–8 prove the analytic limits. The script certifies finite checks only. It does not formalize the continuum theorem. External mathematical inputs are the standard nondegenerate stationary-phase expansion with smooth compact cutoffs, the Morse and implicit function theorems, elementary polynomial resultants, the spectral theorem and resolvent bound, Plancherel and standard integration and convexity inequalities. The locality estimate was included explicitly. No theorem on disorder localization, experimental resolution, or stability of AF order is invoked.

## 11. Interpretation and relation to prior work

The observation to be explained concerns several dispersing features in energy-resolved maps. In particular the [original Bi-2212 study, Fig. 2 and discussion](https://arxiv.org/pdf/0808.3816) singles out the disappearance of $q_2,q_3,q_6,q_7$ and uses conductance ratios. The [three-component analysis, Figs. 9–10](https://arxiv.org/pdf/1205.2035) compares LDOS and QPI extractions of the termination scale. The [spatial analysis, Fig. 17](https://arxiv.org/pdf/1210.3002) discusses deviations in the inferred angles at both doping extremes. The [single-layer comparison](https://arxiv.org/pdf/1305.2778) includes antinodal interference at higher doping. A mathematically exact equality of three energies across all samples is a stronger demand than these operational comparisons.

The [problem-posing paper, subsection on QPI extinction](https://arxiv.org/pdf/2503.07726) identifies the missing boundary link for inhomogeneous pairing. The [AF scattering paper, Secs. V–VI](https://arxiv.org/pdf/0811.3751) already relates the crossover of the QPI pattern to AF reconstruction and discusses limitations of modeling short-range order. The [momentum-dependent scattering scenario](https://arxiv.org/abs/0909.0762) and [calculations of conductance ratios with different impurity vertices](https://arxiv.org/pdf/1206.2969) motivate specifying the defect and measurement. [Earlier analyses of QPI singularities](https://arxiv.org/abs/1206.2195) and [joint density of states with coherence factors](https://arxiv.org/abs/1205.0598) supply useful context. The van Hove logarithm, the folded band and the use of an impurity $T$ matrix are established ingredients.

The proposed advance is the quantitative relation between a *spatial* statistic and two distinct *momentum* channels through the singular retarded response at zero velocity. Equations (8), (16)–(18) and the different weak and fixed impurity limits can falsify a shared local energy-shift mechanism. They require no identification of an apparent termination point by an intensity threshold. I found no such combined prediction in the comparisons above. Priority beyond the sources checked remains subject to expert review.

### How to test the result

1. In a simulation or suitable single-layer field of view, locate a resolved AF contact and its two transfers independently of any LDOS variance fit. Use the momentum curvature to fix (4). Check the logarithmic coefficients on the two biases and the geometry prediction (3). A clean spectrum with no such saddle contribution at adequate resolution would already count against this regime.
2. In calibrated raw conductance, sample clean patch interiors and recenter maps of isolated, comparable scalar defects. Subtract the local defect-free background. Average the signed Fourier coefficients with a common phase origin. Keep both the mean signal and the mean of individual squared signals. Treat unknown tunneling factors, a finite window and non-Lorentzian energy resolution as experimental systematics. In particular $q_4$ and $q_7$ can have different tunneling factors.
3. Starting with the same sample and fixed $\lambda$, increase the Lorentzian half-width numerically by convolution before computing the spatial variance. Cauchy widths add, as follows from the Fourier transform of $g_\gamma/\pi$. Compare (18) or the derivative-of-mean version with the two powers. Check (8) when the absolute normalization is available. For heterogeneous centers use (17) instead. Repeat as the shift width, resolution and momentum bin size are reduced in a controlled calculation. A fixed coarse momentum bin is not the $\sqrt{\lambda}$ scan in (7).

The local saddle provides a mechanism for *enhanced sensitivity* of the spectra at precisely the AF contact, including with uniform superconducting amplitude. It also requires residual scattering there. It does not, by itself, explain a permanently granular spectrum above contact. Nor is a saddle necessarily a subgap kink distinct from the mean coherence peak. The toy path has no independent theory of that peak or the large pseudogap. Domain boundaries, dynamical or short-range magnetism, bilayer bands, tunneling filters, nonlocal impurity vertices, strong pairing disorder, and many-defect interference are outside the theorem. In particular the large-domain limit cannot be substituted for a calculation at the observed patch size. The model results do not identify the microscopic origin of the Bi-2212 coincidence, establish all octet intensities, or explain why the reconstructed regime ends at a particular hole density. These gaps are why this is a **Partial Result**.

