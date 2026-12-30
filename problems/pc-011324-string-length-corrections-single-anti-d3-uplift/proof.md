# Charged tip terms and the loss of the KPV barrier in a specified four-derivative truncation

**PC-11324 · Partial Result**

## 1. Claims and scope

Put $X=g_s M$, $a=\pi p/M$, and $\lambda=X^{-2}$. Two probes of the problem are useful. The first is a single pointlike object in the internal space. The second is the family of fluxed five-branes at angle $\psi$ on the tip three-sphere. Their energy functions need separate treatments.

**Theorem 1 (point probe, conditional on the vertex prescription below).** In the ideal Klebanov–Strassler (KS) background, the two covariant charged cubic terms of [the order-$\alpha'^2$ D3 action, v1](https://arxiv.org/pdf/2612.27028v1) give *equal* static anti-D3 contributions. Both vanish for the D3. The charge-four vertex vanishes for either orientation, as does any scalar contraction of three $G$'s and one $\bar G$ at the point. In units of the leading anti-D3 uplift, the resulting charged disk contribution is

$$
\delta_{\rm ch}^{\rm disk}=-\frac{2c}{X^2},\qquad
 c=\frac{2\pi^2}{9 I_0^3}\in[5.9241162002,5.9241162004].
$$

Equation (9) below gives the modular version. The coefficient is a prediction for a specified part of the static action. The physical **sum** at this order is unknown. The local phase dependence supplies a test of future completions even in the presence of arbitrary neutral terms.

**Theorem 2 (polarization channel).** Take the potential in [arXiv:2212.07437v3, Eq. (3.5) and Table 1](https://arxiv.org/pdf/2212.07437v3), independently varying each tabulated coefficient by up to 0.01. Write the potential in the units of §5 as $W+\lambda H$. Throughout the leading metastable range the derivative at $\lambda=0$ of the barrier height is less than $-38(\psi_+-\psi_-)$, where the angles are the unperturbed maximum and minimum, respectively. The derivative at zero of the critical $p/M$ is between $-6.258$ and $-6.196$. In the whole rectangle

$$
1/20\le p/M\le 1/13,\qquad 0<X^2\le12
$$

the truncated potential has exactly one stationary point in $0<\psi<\pi$, a minimum beyond the equator. It has **no interior barrier**. Any completion producing a stationary point in $0<\psi\le\pi/2$ must supply a positive angular derivative greater than $13/X^2$ there, in the same units. Section 7 locates the onset of a barrier on that hemisphere as $X$ increases.

The first theorem concerns the covariant charged operators specifically, the second the indicated eight-coefficient model. Their combination is *not* a prescription for adding the two corrections. In particular, neither theorem determines the physical lifetime or establishes a de Sitter vacuum.

## 2. Inputs, conventions and local geometry

We take the following supergravity data as external inputs. They specify an infinitely extended, strongly warped, smooth KS tip at probe order, with flat external slices, constant $\tau=C_0+i/g_s$, no localized source included in the background at the evaluation point, and no worldvolume field on the point probe. We neglect compact gluing, backreaction of the probe, departures from the pure supersymmetric flux, and corrections to the background itself. These are assumptions about the reference calculation. They need not be accurate for a given compact vacuum.

Use [the KS solution](https://arxiv.org/abs/hep-th/0007191) with the normalized metric and flux of [Remarks on the Warped Deformed Conifold, §§3.1–3.2](https://arxiv.org/pdf/hep-th/0108101). In Einstein frame $g_E=g_s^{-1/2}g_{\rm str}$. Denote the proper Einstein radius by $R$. Define

$$
I(u)=\int_u^\infty\frac{x\coth x-1}{\sinh^2 x}
                   (\sinh(2x)-2x)^{1/3}\,dx,\quad I_0=I(0),\quad
 \beta=b_0^2=(4/3)^{1/3}I_0^{1/2},\quad
 R^2=\beta\sqrt{g_s}M\alpha'.                                      \tag{1}
$$

In KS radial coordinate $u$ the proper radial line element at zero is $R\,du/2$. The external metric is $e^{2A}\eta_{ab}$ with $e^{-4A}$ proportional to $I(u)$. An additive constant in that warp function has been dropped. The RR period on the tip is $4\pi^2\alpha'M$, the NS period there vanishes, and $G=(F_3-\tau H_3)/\sqrt{\operatorname{Im}\tau}$ is primitive of type $(2,1)$. Here $F_3$ in this doublet is the RR form before subtracting $C_0 H_3$.

We use a mostly positive orthonormal frame. At the tip, write $T$ for the oriented external volume form with $T_{0123}=+1$. The positively charged, no-force probe has orientation $\sigma=+1$, the antibrane $\sigma=-1$. Use $C_4=e^{4A}d^4x$ (constant external coordinate normalization absorbed), $F_5=(1+*_{10})(d e^{4A}\wedge d^4x)$, and the Hodge convention $\omega\wedge *\nu=(\omega,\nu)\mathrm{vol}$, with ten-volume $T\wedge N$. The unperturbed static D3 DBI and four-form terms cancel in this gauge. For the anti-D3 their sum is $2T_3 e^{4A}$. See also [arXiv:1809.06861, Eqs. (2.29)–(2.32)](https://arxiv.org/pdf/1809.06861).

At a point on the tip use real internal orthonormal covectors $x_j,y_j$, $1\le j\le3$, with $x_j$ tangent to the tip, $z_j=x_j+i y_j$ of type $(1,0)$, and $N=x_1 y_1 x_2 y_2 x_3 y_3$, with juxtaposition of forms denoting wedge. The real zero section of $\sum Z_i^2=\epsilon^2$ has tangent space the real triplet, and multiplication by $i$ gives its normal triplet. The stabilizer is the diagonal $SO(3)$. Its invariant tensor on $\wedge^2{\bf3}\otimes{\bf3}$ is unique up to scale, since the cross product identifies the first factor with the vector representation and a matrix commuting with all rotations is scalar. Thus the invariant $(2,1)$ form is fixed by its pullback. Dividing the RR period by $2\pi^2R^3$ gives

$$
f=\frac{2\sqrt{g_s}\alpha'M}{R^3},\qquad
 G=\frac f3(\bar z_1 z_2 z_3+z_1\bar z_2 z_3+z_1 z_2\bar z_3).         \tag{2}
$$

The orientation of the real cycle is chosen to give positive period. A simultaneous overall sign of $G$ has no effect here.

Let $P_y$ be the projector onto the three $y$ directions. Since $I'(0)=0$, $F_5=0$ at the point. The Hessian of $A$ vanishes in directions tangent to the critical manifold and is isotropic on its normal triplet. Expanding the integrand at zero gives $I''(0)=-(4/3)^{1/3}/3$. Consequently

$$
E_{ij}=4\nabla_i\nabla_j A=e(P_y)_{ij},\qquad
 e=\frac{-4I''(0)}{R^2 I_0}=\frac{4f^2}{9}
   =\frac{16\sqrt{g_s}}{9\beta^3 X\alpha'}.                          \tag{3}
$$

For $R^\rho{}_{\sigma\mu\nu}=\partial_\mu\Gamma^\rho_{\nu\sigma}-\partial_\nu\Gamma^\rho_{\mu\sigma}+\cdots$, the mixed curvature here is $R_{aibj}=-\eta_{ab}\nabla_i\nabla_j A$, directly from the external warp factor and vanishing gradient. Thus $\widehat R_{ij}=\eta^{ab}R_{aibj}=-E_{ij}$. Also

$$
\nabla_i F_{abcdj}=T_{abcd}E_{ij},\qquad
 \nabla_i F_{jklmn}=N_{jklmns}E_{is}.                                  \tag{4}
$$

Indeed $*_{10}(T\wedge v)=-*_6v$, and moving the contracted index of the internal vector from first to last through five slots supplies another minus. Tangential derivatives vanish. The embedding has zero second fundamental form there. The distinction between $F_5=0$ and $\nabla F_5\ne0$ matters.

## 3. Charged part of the local action

### External vertex prescription

We use [arXiv:2612.27028v1, §§4.3, 5 and App. E](https://arxiv.org/pdf/2612.27028v1) as an input, not as a proven nonlinear effective action. More precisely, evaluate the covariant representatives (5.7), (5.10), (5.13) literally with the above ambient tensors, the physical $G$ normalization following (E.4), self-dual $F_5$ as in (4), and both induced volume forms reversed for $\sigma=-1$ as in §5.3. Only D3 tangent and normal projectors, the metric and volumes are allowed as contraction tensors. Assume the static sign of (4.6), including the orientation-odd pieces as prescribed there. This explicitly fixes the choice of representative, including use of the displayed Riemann contraction. We do not infer a unique nonlinear basis from a flat-space on-shell amplitude. The normalization refers to the IIB fields, not the auxiliary torus polarization of (3.30).

Here are all the parts needed for replication. Let $S G_{ijk}=N_{ijk lmn}G_{lmn}/6$, so $S=-*_6$ on three-forms with the preceding convention. Define $K_\sigma=(G-i\sigma SG)/2$ and $B_{ij}(G)=G_{ikl}G_{jkl}$, **without** complex conjugation. Normal indices are Euclidean and repeated indices sum over ordered tuples. With all three-form legs normal, (5.7) and (5.13) reduce to

$$
\Gamma_R=\frac4{\pi^2}\widehat R_{ij}B_{ij}(K_\sigma),\qquad
 \Gamma_4=\frac{\mathrm{tr}(B(K_\sigma)^2)}{12\pi^2}.                   \tag{5}
$$

For (5.10) discard terms with tangential legs on $G$, retaining

$$
\begin{aligned}
 \Gamma_F={-i\over72\pi^2}\big[&
 36(\nabla_i F_{ijklm})G_{jkn}G_{lmn}
 -24(\nabla_i F_{jklmn})G_{ijk}G_{lmn}\\
 &+i\sigma T^{abcd}\{(\nabla_i F_{abcdi})G_{jkl}G_{jkl}
                      -6(\nabla_i F_{abcdj}) B_{ij}(G)\}\big].
\end{aligned}                                                            \tag{6}
$$

We use $\Gamma_2=\Gamma_R+\Gamma_F$ for these vertices. The other charge-two structures in (4.10) have an undifferentiated $F_5$, axiodilaton gradients or their derivatives, or the field content $G^3\bar G$. The last case needs no explicit covariant lift here. A common unitary rotation $z_j\mapsto e^{i\chi}z_j$ acts on the input (2) by $e^{i\chi}$ and preserves all contraction tensors for a pure flux scalar. Thus $G^3\bar G$ carries phase $e^{2i\chi}$ and its scalar contraction must be zero. The same argument kills $G^4$. This argument does not discard a term with a curvature or a derivative of $F_5$, since $P_y$ is not invariant under that rotation.

### Contractions

Expanding (2) gives $SG=-iG$ and

$$
B(G)=\frac{16f^2}9\sum_{j=1}^3 z_j\otimes z_j,\quad
 \mathrm{tr}\, B=0,\quad B^2=0,\qquad
 E:B=-\frac{16}{3}ef^2=-12 e^2.                                      \tag{7}
$$

For example, a monomial selecting one real covector from each pair, in pair order, with $k$ choices of $y$, has coefficient $f(3-2k)i^k/3$. Two different pairs cannot share the two complementary indices in $B$. In a single pair the $xx$ coefficient is $2(f/3)^2(9-1-1+1)$, and $xy,yy$ are $i,-1$ times it. This also gives $G_{ijk}\bar G_{ijk}=16f^2$. Hence $K_+=0$, $K_-=G$.

In (6) the first term is zero by symmetry of $E$ and the third by $\mathrm{tr}\,B=0$. Moving $s$ to the front in $N_{jklmns}$ gives

$$
(\nabla_i F_{jklmn})G_{ijk}G_{lmn}=-6E_{is}G_{ijk}(SG)_{sjk}
 =6i E:B .
$$

Since $T^{abcd}T_{abcd}=-24$, (6) becomes $2(\sigma-1)E:B/\pi^2$. Equations (5)–(7) yield

$$
\begin{array}{c|ccc}
 \sigma & \pi^2\Gamma_R/e^2 & \pi^2\Gamma_F/e^2 & \Gamma_4\\ \hline
 +1&0&0&0\\
 -1&48&48&0
\end{array}                                                            \tag{8}
$$

In particular, dropping the magnetic derivative or treating the five-form as zero before differentiation would change the result. The numerical check builds the components with $f=3$, $e=4$ and sums the six-index epsilon contraction directly. Homogeneity restores any $f$.

## 4. Conversion to an uplift and a phase test

With a positive static energy convention, the specified local term in the energy density is

$$
\Delta U_{\rm ch}=-T_3 e^{4A}{\alpha'^2\pi^3\over64}
       \big(\mathcal E_1\Gamma_2+\mathcal E_2\Gamma_4+\mathrm{c.c.}\big).
$$

The corresponding static Lorentzian action term is minus its integral. Hold $e,\tau$ and the metric fixed and replace $G$ by $e^{i\varphi}G$, with its conjugate rotated oppositely. This is a local flux rotation preserving the ISD equations, neutral stress tensor and five-form source. It is generally unavailable as a continuous change of quantized fluxes in a compact model. In particular $X$ in the next equation labels the *original* geometry. Dividing by $2T_3 e^{4A}$, using (3), (8), and $\beta^6=16 I_0^3/9$, gives

$$
\delta_{\rm ch}(\varphi)=
 -\frac{2c}{X^2}\operatorname{Re}\!\left[e^{2i\varphi}
                 {6g_s\over\pi}\mathcal E_1(\tau,\bar\tau)\right],
 \qquad c=\frac{2\pi^2}{9 I_0^3}.                                      \tag{9}
$$

In detail the real disk contribution at zero phase is
$-\alpha'^2\pi^2 e^2/(4g_s)$. The two from complex conjugation cancels the two from the reference energy. As a normalization check, the isolated curvature term $-\pi^2\alpha'^2\widehat R_{ij}\widehat R_{ij}/(24g_s)$ in **one tension unit** gives $-c/X^2$, reproducing [Eq. (1.1) of the five-brane study](https://arxiv.org/pdf/2212.07437v3). That neutral term alone does not fix the neutral sector. The factor of two in (9) compares the charged correction in uplift units with that curvature coefficient in tension units.

In the protected operator list used here, an arbitrary neutral contribution cancels in half the difference of the normalized energies at $\varphi$ and $\varphi+\pi/2$. This difference gives (9) itself. In particular even an unknown neutral contribution of order one cannot make the charged response disappear *as a function of phase*. It can cancel at the physical phase. The statement is about the specified list and field prescription. It presumes no additional charged interactions outside it in forming the difference. For example a change to the ambient Ricci representative in the cubic term proportional to the leading three-form stress times $G^2$ cannot affect this result, by the same $G^3\bar G$ test. This observation does not prove the absence of all nonlinear ambiguities.

For the modular factor we use [Eqs. (3.68) and (3.70)](https://arxiv.org/pdf/2612.27028v1), with $q_\tau=e^{2\pi i\tau}$,

$$
{6g_s\over\pi}\mathcal E_1
   =1-\frac{3g_s}{\pi}-24\sum_{n\ge1}\sigma_1(n)q_\tau^n ,
 \qquad \sigma_1(n)=\sum_{d\mid n}d .
$$

The first term is disk order. For $g_s\le0.266$ the sum with its prefactor has absolute value below $2\cdot10^{-9}$, uniformly in axion. Use $\sigma_1(n)\le n^2$, so the bound is $24r(1+r)/(1-r)^3$, $r=e^{-2\pi/0.266}$. The checker bounds $r$ above by the reciprocal of the degree-79 positive exponential sum. This controls the modular tail of this coupling only.

Use the point-probe uplift convention of [arXiv:2612.06295, §3.2, Eqs. (3.26)–(3.31)](https://arxiv.org/pdf/2612.06295). At fixed moduli, redshift, image multiplicity and the four-dimensional Weyl transformation multiply the correction and leading energy alike. In Planck units for $p=1$, write

$$
V_{\rm up}^{(0)}=
 \frac{2\varrho |z_{\rm cf}|^{4/3}}{g_s M^2\widetilde{\mathcal V}^{2/3}
                   \mathcal V_E^{4/3}},\qquad
 V_{\rm up}=V_{\rm up}^{(0)}(1+\delta_{\rm ch}(0)+r_{\rm other}),        \tag{10}
$$

where $\varrho\simeq2.6727$, $\widetilde{\mathcal V}$ is the mirror volume in that convention, and $\mathcal V_E$ the Einstein volume. The explicit two in the numerator of the cited convention counts the brane and image on the cover, separate from the local DBI plus four-form sum. Section 3 of that work reports changes to the earlier [candidate EFT](https://arxiv.org/abs/2406.13751), including this image factor and changes to the bulk sector. The fractional calculation does not assume that the earlier minima survive those changes.

Here $r_{\rm other}$ includes all other corrections relative to this same leading reference, including any matching to the physical state. The following intervals take the displayed $X$ as a center with half-width $0.0005$ and use $g_s=X/M$. These are declared windows around the printed data, with no assertion of additional observational precision. The first five rows follow [arXiv:2505.00149, Table 1](https://arxiv.org/pdf/2505.00149). The last is the **uplifted** example of [arXiv:2612.06295, Eqs. (6.6), (6.11)](https://arxiv.org/pdf/2612.06295). The axion is unrestricted in the modular column.

| $M$ | $X$ | $\delta_{\rm ch}^{\rm disk}$ | $\delta_{\rm ch}(0)$ with $\mathcal E_1$ |
|---:|---:|---:|---:|
|16|1.051|[−10.7365, −10.7160]|[−10.0634, −10.0435]|
|16|0.913|[−14.2295, −14.1983]|[−13.4545, −13.4242]|
|18|0.796|[−18.7230, −18.6759]|[−17.9328, −17.8867]|
|20|0.808|[−18.1706, −18.1256]|[−17.4700, −17.4259]|
|16|0.746|[−21.3186, −21.2615]|[−20.3701, −20.3142]|
|13|3.449|[−0.9964, −0.9957]|[−0.7440, −0.7434]|

For fixed $\Xi_0=V_{\rm up}^{(0)}/|V_F|>0$, demanding an alignment band $[L,U]$ gives exactly

$$
\frac L{\Xi_0}-1-\delta_{\rm ch}(0)
 \ \le r_{\rm other}\le\
 \frac U{\Xi_0}-1-\delta_{\rm ch}(0).                                   \tag{11}
$$

The cited work uses roughly $[1,5]$ as a selection criterion. Even positivity requires $r_{\rm other}>-1-\delta_{\rm ch}(0)$, in particular $>9.0435$ throughout the first five cases. For the extended case $1+\delta_{\rm ch}(0)$ alone lies between 0.2560 and 0.2566. These are cancellation requirements in this decomposition. A negative subtotal does not predict a negative physical antibrane tension. The calculation gives no bound on $r_{\rm other}$, and the criterion does not substitute for re-extremizing the full moduli potential.

## 5. The specified five-brane problem

We now change descriptions. We assume the one-coordinate probe potential [Eq. (3.5) of arXiv:2212.07437v3](https://arxiv.org/pdf/2212.07437v3), including its particular flux and five-brane assumptions. Its leading term is the [KPV potential](https://arxiv.org/abs/hep-th/0112197). Strip the common positive prefactor $4\pi\mu_5 M/g_s$ and the common warp factor. Our definition, including all functions needed to verify Theorem 2, is

$$
\begin{gathered}
 s=\sin\psi,\quad h=\cos\psi,\quad t=h/s,\quad b=b_0^4=\beta^2,\qquad
 q=a-\psi+sh,\quad r=q/s^2,\quad D_0=\sqrt{b s^4+q^2},\\
 W=D_0+q,\qquad V=W+\lambda H,\qquad H=D_0 A_1+qJ,\\
 A_1=c_3-c_1+(c_4-2c_2)t^2-c_2t^4+c_5t^4r^2-c_6t^3r,\qquad
 J=c_7+c_8t/s.                                                         \tag{12}
\end{gathered}
$$

The constants range over the product of intervals of radius $1/100$ around

$$
(8.825,\ 1.891,\ 2.448,\ 8.696,\ 32.61,\ 2.174,\ 14.64,\ 18.65).
$$

The box tests sensitivity to the tabulation. It does not estimate missing operators. We retain all terms of the displayed model, including those with explicit worldvolume flux, organized by $X^{-2}$ at fixed $a$. No claim of completeness in the underlying derivative expansion follows. In particular $W(0)=2a$, $W(\pi)=0$, whereas $H\sim c_5 |q_{\rm pole}|^3/s^8$ at either end for $0<a<\pi$. Thus the leading pole energy is useful as a **unit**. Neither corrected pole energy can be taken from (12). The leading sphere radius in string units is $\sqrt{\beta X}s$, which tends to zero at both ends.

Differentiate at fixed $a$. Since $q'=-2s^2$,

$$
W'=\frac{2s^2}{D_0}(bsh-W).
$$

It is strictly negative on the second hemisphere. On the first hemisphere $W$ increases with $a$ since $W_a=W/D_0>0$. Setting $W=bsh$ fixes $q=(bsh-s^3/h)/2$, with no spurious root since $D_0=(bsh+s^3/h)/2$ is positive. Hence $W'>0$ precisely when $a<F(\psi)$, where

$$
F(\psi)=\psi-sh+(bsh-s^3/h)/2,\qquad
 \frac{dF}{dy}=\frac{(1-y^2)(b+y^2)}{2(1+y^2)^2},\quad y=\tan\psi.
$$

The maximum at $\psi_*=\pi/4$ is nondegenerate and $F(0)=0,\ F(\pi/2^-)=-\infty$. For $0<a<a_*=(\pi+b-3)/4$ there are exactly two simple roots $\psi_-<\psi_*<\psi_+$, the minimum and the maximum. The leading threshold $a_*/\pi$ is in $[0.080488475,0.080488476]$.

## 6. First variation for every leading metastable ratio

Let $\Phi(\psi)=H(\psi,F(\psi))$, with the arguments of $H$ ordered as angle then $a$. The implicit function theorem continues the two simple stationary points locally in $\lambda$. If $B_{\rm bar}$ denotes their energy difference, stationarity gives

$$
B_{\rm bar}'(0)=\Phi(\psi_+)-\Phi(\psi_-).
$$

The useful uniform inequality is $\Phi'(\psi)<-38$ for $0<\psi<\pi/2$. It involves a **total** derivative along the stationary locus. To prove it put $u=t^2$, now using $t=\cot\psi>0$. On the locus $r=(bt-1/t)/2$. Define

$$
\begin{aligned}
 A_*(u)&=c_3-c_1+(c_4-2c_2+c_5/4+c_6/2)u\\
 &\hspace{1cm}-(c_2+bc_5/2+bc_6/2)u^2+(b^2c_5/4)u^3,\\
 P(u)&=(bu+1)A_*(u)+(bu-1)c_7,\\
 \Phi&=\frac{P(u)}{2t(1+u)}+\frac{c_8(bu-1)}{2\sqrt{1+u}} .
\end{aligned}
$$

Using $dt/d\psi=-(1+u)$, the desired inequality reduces to positivity of

$$
2u(1+u)P'-(1+3u)P-76u(1+u)
  +c_8 u(2b+1+bu)\sqrt{u(1+u)} .                                     \tag{13}
$$

Here is a rational interval certificate. For $u\ge4$, replace the square root by $u$, then expand at $4$. All six coefficients have strictly positive lower bounds. On $[l,l+1/128]$, $l=n/128$, $0\le n<512$, use $u+\sqrt{l(1+l)}-l$ as a lower bound, since the derivative of the radical exceeds one on the positive axis. Expand the resulting polynomial at $u=l+v/128$. The lower bound on its constant coefficient plus the sum of the negative parts $\min(0,d_j^{\rm low})$ of the other coefficient bounds is positive on every cell. This suffices for $0\le v\le1$. The finite tests are in `gradient`. Integration now proves the asserted strict bound on $B_{\rm bar}'(0)$. For any additional first-order term $K$ at fixed $a$ with $|\partial_\psi K|\le38$ between the two roots, the corrected first variation is still negative.

At coalescence $W'_{a}=-2s^2 W/D_0^2\ne0$ and $W'''=-W'_a F''\ne0$, by differentiating $W'(\psi,F(\psi))=0$ twice. The implicit function theorem for $(V',V'')=(0,0)$ thus gives a local fold with

$$
\left.\frac{d(p/M)_{\rm crit}}{d\lambda}\right|_0
  =\left.\frac{H_\psi D_0^2}{2\pi s^2 W}\right|_{\psi_*,a_*}
  \in[-6.257506,-6.196230].                                           \tag{14}
$$

Here $H_\psi$ is a partial derivative, equal to $\Phi'$ at the fold. The interval is obtained by (12) and the derivatives in §7. No finite-$X$ claim is made by extrapolating this derivative.

For the card's fluxes, the barrier in units of $2a$ and its first derivative in those same units are as follows. The verifier also prints the separate stationary energies and their corrections. In each row $p=1$.

| $M$ | $\psi_-$ (rad) | $\psi_+$ (rad) | $B_{\rm bar}(0)/(2a)$ | $B_{\rm bar}'(0)/(2a)$ |
|---:|---:|---:|---:|---:|
|13|[0.6668888, 0.6668889]|[0.8867700, 0.8867701]|[0.0067269, 0.0067270]|[−19.582, −19.302]|
|16|[0.4902016, 0.4902017]|[0.9930540, 0.9930541]|[0.0933304, 0.0933305]|[−119.940, −119.348]|
|18|[0.4257568, 0.4257569]|[1.0229601, 1.0229602]|[0.1706456, 0.1706457]|[−294.777, −293.831]|
|20|[0.3778601, 0.3778602]|[1.0429113, 1.0429114]|[0.2553788, 0.2553789]|[−650.393, −648.897]|

For example, at $M=13$ even the leading *maximum* is below the energy at the unpolarized origin, although it exceeds the polarized minimum. The choice of which two energies to subtract matters.

## 7. Finite coupling in the eight-coefficient model

Set $Q=H+\eta W$, $\eta=X^2$. For positive $X$ this is a positive rescaling of $V$. The following are simultaneous interval inequalities on $a\in[\pi/20,\pi/13]$, $0\le\eta\le12$, the entire coefficient box, and (1).

| Angular domain | Certified test | Terminal boxes |
|---|---|---:|
| $[0,0.35]$ | $s^9(Q'+13)<0$, by continuous extension | 10 |
| $[0.35,\pi/2]$ | $Q'<-13$ | 129 |
| $[\pi/2,1.8]$ | $Q''>0$ | 1 |
| $[1.8,\pi]$ | $s^9 Q'>0$, by continuous extension | 7 |

We give the details for checking this finite certificate. For the interior tests use

$$
\begin{gathered}
 q'=-2s^2,\quad q''=-4sh,\quad t'=-1-t^2,\quad r'=-2-2tr,\\
 D_0'=\frac{2s^2(bsh-q)}{D_0},\quad
 D_0''=\frac{4sh(bsh-q)+2s^2[b(h^2-s^2)-q']-(D_0')^2}{D_0},\\
 J'=-c_8(1+2t^2)/s,\quad J''=c_8 t(5+6t^2)/s.
\end{gathered}
$$

Differentiate $A_1$ as a polynomial in $t,r$ by the chain rule, using $t''=-2tt'$, $r''=-2(t'r+tr')$. For endpoint tests put

$$
Y=s^8 A_1=(c_3-c_1)s^8+(c_4-2c_2)h^2s^6-c_2h^4s^4+c_5h^4q^2-c_6 h^3qs^3,\quad
 Z=s^2 J=c_7s^2+c_8 h .
$$

The expression free of pole denominators is

$$
s^9 Q'=D_0(sY'-8hY)+sD_0'Y+
 s^6[(sq'-2hq)Z+sqZ']+\eta s^9(D_0'+q').                            \tag{15}
$$

These identities give the tests in `slope_test`. In each row `cover` starts with the full box. If the strict interval test fails, bisect the angle when three times its width is at least the width in $a$, otherwise bisect $a$. Enclose both children with their common cut included. Parameters other than these two retain their entire ranges. A small-width guard causes verification failure if an unresolved box persists. No sample-based acceptance is used. The terminal counts above are obtained with all tests passing. The third row and the signs at its ends force exactly one zero of $Q'$, a simple minimum. The signs exclude all other interior zeros. If the actual potential is written in the same units and angle as $V+\Delta$, an interior stationary point with $0<\psi\le\pi/2$ necessarily has $\partial_\psi\Delta>13/X^2$ there. No upper estimate on that derivative has been assumed.

### Where a first-hemisphere barrier appears

For each fixed coefficient vector and $a=\pi/M$ in the table below, define

$$
X_{\rm on}^2=\min_{\psi_-<\psi<\psi_+}
                      \frac{-H'(\psi)}{W'(\psi)}.                       \tag{16}
$$

The first two rows of the certificate at $\eta=0$ show that $H'<-13$ on the first hemisphere. The quotient in (16) is positive and diverges at both ends, hence attains its minimum. Outside that open interval $Q'<0$ on the hemisphere. For $X<X_{\rm on}$ it is also negative inside. At equality the function is nonincreasing there. For $X>X_{\rm on}$ positive derivative somewhere between the leading extrema and negative derivatives at both ends force a minimum followed by a maximum. The potential is real analytic away from the poles, so no flat interval is possible. This is an existence threshold and does not require uniqueness of the minimizing angle in (16).

| $M$ | $X_{\rm on}$ lies in | Witness angle at upper end | Cells for lower end |
|---:|---:|---:|---:|
|13|(41, 41.4)|0.78104|1584|
|16|(17, 17.3)|0.74456|473|
|18|(13.8, 14)|0.72032|434|
|20|(11.9, 12.1)|0.69792|467|

For the lower test, enclose the two leading roots by bisection on the monotone branches of $F$. On the interval from the lower endpoint of the first enclosure to the upper endpoint of the second, bisect until each cell has width below $1/16$ and strictly negative upper bound for $H'+X_{\rm low}^2 W'$. For the upper test verify $H'+X_{\rm high}^2 W'>0$ at the displayed witness. This is `onset`. The certified thresholds concern only (12). They include formal values with strong string coupling.

## 8. Arithmetic and reproducibility

The executable `verify_all.py` is part of the proof of the finite inequalities. It requires only Python's standard library. Its real arithmetic uses closed intervals stored as integer endpoints in units of $10^{-52}$. Integer floor and negative floor after sign reversal give outward division. Products use the minimum and maximum of all four endpoint products. Reciprocals require a positive lower endpoint. Square roots use integer square root, and higher roots verify adjacent powers. Explicit checks are active independently of Python assertion options. The tensor check uses ordered components over the Gaussian integers. Quantities rounded for stdout are always rounded outward. Analytic arguments, external physics inputs and the interpretation of the source equations are outside the scope of executable verification.

### Constants

Use Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ and bound each alternating sum after 40 terms by the next term. The identity follows from the tangent addition formula and the first-quadrant branch for $4\arctan(1/5)-\arctan(1/239)$. Sine and cosine use 21 terms each on $[-1.6,1.6]$, with absolute error at most $1.6^{42}/42!<10^{-40}$ by the alternating tail. For the full angular domain evaluate the functions after a shift by $\pi/2$. The checker does not assume a quoted decimal value for the warp integral.

### Proof of the integral bounds

For this paragraph only write

$$
A(z)=\frac{z\cosh z-\sinh z}{z^3},\quad B(z)=\frac{\sinh z}{z},\quad
 C(z)=\frac{\sinh(2z)-2z}{z^3}.
$$

Removable singularities are filled by continuity. On the positive axis the integrand of $I_0$ is $L(z)=zA(z)C(z)^{1/3}/B(z)^3$. The following representations follow by integration or Taylor expansion,

$$
B(z)=\int_0^1\cosh(tz)\,dt,\quad
 A(z)=\int_0^1 t^2 B(tz)\,dt,\quad
 C(z)=\frac12\int_0^2(2-t)^2\cosh(tz)\,dt .
$$

For $|\operatorname{Im}z|\le1/4$ the real parts of $B,C$ are positive by these integrals, so the branch continuing the positive root is analytic. Put $v=|\operatorname{Re}z|$. Then $|A|\le e^v$, $|C|\le8 e^{2v}$, $|B|\ge(19/20)B(v)$, and $|z|\le v+1/4$. These imply $|L|<256$. Indeed, for $v\le1$ use $B(v)\ge1$, and for $v\ge1$ use $B(v)\ge 2e^v/(5v)$ and $v^4e^{-4v/3}\le81e^{-4}$. The elementary numerical inequalities here follow, for instance, from $2.7<e<3$ and $\cos(1/4)\ge1-1/32$.

Use 120 cells of width $1/4$ on $[0,30]$ with centers $m=(2k+1)/8$. On a circle of radius $1/4$ about each center Cauchy's coefficient estimate gives the degree-52 Taylor tail on the cell at most $256\sum_{j>52}2^{-j}=256/2^{52}$. For $x\ge30$ the original integrand is at most $10x e^{-4x/3}$ by the exponential forms of the hyperbolic functions. Its tail integral is bounded by $10(30\cdot3/4+9/16)e^{-40}<10^{-14}$.

To compute local coefficients of $A,B,C$, their Maclaurin coefficients at even $n$ are, respectively,

$$
(n+2)/(n+3)!,\qquad 1/(n+1)!,\qquad 2^{n+3}/(n+3)! .
$$

Odd coefficients vanish. Shift through degree 256 by the binomial theorem. Since the omitted coefficients are nonnegative, the error of each shifted coefficient is bounded by the omitted series at $m+1\le31$. This is at most $8(62^{258}/258!)(4/3)<10^{-45}$, using the successive-term bound $62/259<1/4$ even if odd powers are included. The common integer denominator in `integral` is divisible by each $8^{n-j}(n+3)!$ used. For $w=C^{1/3}$ use $3Cw'=C'w$, giving

$$
w_n=\frac{\sum_{j=1}^n(4j-3n) C_j w_{n-j}}{3n C_0}
$$

in local series notation. Multiply by $A$, divide three times by $B$ by coefficient recursion, multiply by $z$, and integrate even terms about each center. Applying the preceding errors gives

$$
I_0\in[0.718049781462,0.718049781466],\qquad
 \beta\in[0.932660368542,0.932660368545].
$$

The numerical tests use the internal enclosures, before displayed rounding.

### Negative controls

Each control reruns the relevant computation with a mutation and requires a failure of the indicated check. The mutations change the warp Hessian, flip the magnetic sign, reverse just the Wess–Zumino sign, hold the projector fixed on the antibrane, omit the conjugate, normalize to one tension, demand the stronger gradient bound 40, reverse $c_5$, or replace $b$ by $b^2$. Rejection of an overstrong bound by the certificate by itself would not prove the opposite inequality. The log records the failing checks, and the program fails on unexpected exceptions or a surviving mutation.

## 9. What remains open

The first result evaluates charged bulk-field vertices in a fixed prescription. A full computation needs the neutral covariant completion with all contacts and exchanges treated consistently, control of nonlinear field choices, and a match to the single-brane state in the compact setting. [The action paper, §§4.3–6](https://arxiv.org/pdf/2612.27028v1) distinguishes the covariant on-shell vertices from the remaining light-cone tensors and discusses a future polarization calculation. No unknown neutral coefficient has been set to zero in a physical prediction here.

The second result supplies a sign theorem, quantitative derivative margins, and finite thresholds for a published incomplete action. Its singularities explicitly preclude continuation to the two physical endpoints without further input. Neither higher derivative terms nor the dependence on large worldvolume flux are controlled near a collapsing sphere. In particular a single antibrane has no noncommuting matrix configuration of transverse coordinates with which to justify that continuation. A different constraint from [arXiv:2612.25294](https://arxiv.org/abs/2612.25294) is derived numerically for supergravity solutions smeared over the tip. We have used no such bound for the localized probe.

At $X$ near one, an expansion in $1/X$ provides no small uniform remainder by itself. At $X\simeq3.45$ even the isolated disk term in (9) is close to one uplift unit. To decide the question requires the completed action or an independent controlled description of the transition and of the physical energy, including higher orders, followed by a coupled calculation of the compact moduli and stability. Neither a metastability verdict nor alignment for any of the listed compactifications follows from these partial results.
