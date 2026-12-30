# A Euclidean bound on inclusive glueball radiation in a slow singlet passage

**PC-12100 · Partial Result**

The observable is the total energy of asymptotically separated hidden hadrons leaving one encounter, counted in the initial pair rest frame. The zero of this observable includes passages with no real emission. Radiation from annihilation and production is excluded. This paper solves a restricted response model. The step from the microscopic quirk problem to this model remains open.

## 1. Result and kinematics

Use natural units and let $M>0$ be the lightest scalar glueball mass. In the nonrelativistic kinematics of the model, the two equal masses have momenta of magnitude $p$, relative speed $u=2p/m$, kinetic energy $K=p^2/m$ in the local straight portion of the trajectory, orbital angular momentum $J$, and impact parameter $b=J/p$. Thus

$$
 {\bf r}(t)=(b,0,ut),\qquad a=b/u=J/(2K),\qquad z=Ma.
$$

The center of mass stays at the origin. $K$ is a local kinetic energy. In using a total pair energy one must specify the potential energy reference and the internal state of the string to infer it. We consider

$$
 u\downarrow0,\qquad 0<a<\infty\ \text{fixed},\qquad m u^3/M\longrightarrow\infty .                 \tag{1}
$$

This is a family of close passages allowed by the question. It has $b\ll\Lambda^{-1}$, $p\gg\Lambda$, $K/M\to\infty$, $J\gg1$, and small Coulomb deflection parameter $O(\alpha_s/(m u^2 b))$ for fixed $M/\Lambda$. It is distinct from fixed $b$ and from fixed small $J$. The model treats the trajectory as prescribed.

**Passage theorem.** Under the assumptions in §2, with $\ell=\log(1/u)$,

$$
 P_{\ge1}=u^6\ell^2\, [C_0(z)+o(1)],\qquad
 \frac{\mathbb{E} E_{\rm esc}}{M}=u^6\ell^2\, [C_1(z)+o(1)].                  \tag{2}
$$

Both coefficients are positive. With $d\rho(\mu)$ the invariant-mass measure of the connected trace of the pure gauge stress tensor, normalized below,

$$
 \begin{split}
 F(x)&=\int_0^\infty v\,e^{-v-x^2/(4v)}\,dv=\tfrac12 x^2 K_2(x),\\
 S_j(z)&=\int_1^\infty \sqrt{x^2-1}\,x^{j-8}F(zx)^2\,dx,\quad j=0,1,\\
 C_j(z)&=\frac{64}{81M^j}\int_{[M,\infty)}\frac{d\rho(\mu)}{\mu^{6-j}} S_j(a\mu).
 \end{split}                                                               \tag{3}
$$

Here $K_\nu$ denotes a modified Bessel function. In particular $S_1(z)=\pi F(2z)/32$. Equations (8) below give **positive time integrals of just the zero-spatial-momentum Euclidean correlator at times at least $2a$** for both quantities. The three-sample bounds of §5 require no fit to a spectral density. For example, at $J=4K/M$, the central-input scenario in §6 gives

$$
 3.5532\,10^{-4}\le C_0(2)\le 6.5566\,10^{-4},\qquad
 4.3872\,10^{-4}\le C_1(2)\le 7.7162\,10^{-4}.
$$

These are conditional bounds on **leading coefficients**. Section 6 shows the effect of changing the inputs. There is no estimate here of the little-oh terms at a collider velocity. For an ensemble with identical independent resets every $\Delta t$, the associated mean loss rate is $M u^6\ell^2[C_1+o(1)]/\Delta t$. No independence across a physical oscillation is needed for (2).

## 2. Assumptions and origin of the model

1. **Vacuum and final states.** Use the zero-temperature, infinite-volume, Lorentz-invariant, confining pure SU(3) vacuum. Put $\Theta=T^\alpha{}_\alpha-\langle T^\alpha{}_\alpha\rangle$. Assume the positive Källén–Lehmann representation with a gap, a scalar pole of residue $s^2>0$ at $M$, and a polynomially bounded measure. Explicitly, for test functions $h$ of the total energy, the vacuum spectral sum at one spatial point is

$$
 \sum_{X\ne0}|\langle X|\Theta(0)|0\rangle|^2 h(E_X)
 =\int d\rho(\mu)\int\frac{d^3{\bf k}}{(2\pi)^3\,2\omega}\,h(\omega),
 \quad \omega=\sqrt{\mu^2+{\bf k}^2}.                                     \tag{4}
$$

The sum includes invariant phase space. A single state has normalization $2E(2\pi)^3\delta^3({\bf k}-{\bf k}')$, and $s=|\langle G|\Theta(0)|0\rangle|$. The measure is pushed forward to mass, so a pole contributes $s^2\delta_M(d\mu)$ with no extra Jacobian. Assume completeness for the radiative channel and that every nonvacuum final state here ends in at least one escaping glueball. Decays conserving hidden energy are allowed. There is no reabsorption, transfer back to the pair, or excitation left attached to it in this channel. In particular (4) is a **vacuum** spectral sum, a modeling choice for the short singlet encounter.

2. **Response.** Take a singlet without incoming radiation and use the scalar, local-in-time, one-insertion transition amplitude

$$
 {\cal A}_X=-i\,{\bf1}_{E_X\le B_u}\,\widehat h_u(E_X)\langle X|\Theta(0)|0\rangle,\quad
 \widehat h_u(\omega)=\int_{\mathbb{R}}e^{i\omega t} H(u\sqrt{a^2+t^2})\,dt . \tag{5}
$$

Use for instance $B_u=K/2$ to leave recoil energy available. Any $B_u\to\infty$ gives the same limits. Event weights are $|{\cal A}_X|^2$, with remaining probability assigned to no emission. This defines a probability law for sufficiently small $u$ by (2). Equivalently one may normalize the state with vacuum amplitude one, since division by $1+\sum_X|{\cal A}_X|^2$ leaves (2) unchanged. A multiglueball final state occurs once in $P_{\ge1}$, with weight equal to its **total** energy in the energy sum. Neither independent emissions nor a conversion from mean multiplicity is assumed.

3. **Short-distance response and smooth completion.** The real radial function $H$ is smooth for $r>0$, smoothly cut off at a fixed finite radius, and for some fixed length $r_*>0$ has, up to an overall sign,

$$
 H(r)=c_* r^3\log(r_*/r)+R(r),\qquad c_*=\frac{4\pi}{27},\qquad
 R^{(n)}(r)=o(r^{3-n}\log(r_*/r))\quad (r\downarrow0)                      \tag{6}
$$

for every nonnegative integer $n$. The cutoff defines which part of the trajectory is being modeled. Its detailed shape and the reference length disappear. The same theorem holds with a different constant $c_*$ upon replacing $64/81$ by $36 c_*^2/\pi^2$.

**Motivation for (6).** We spell out the matching convention to expose the physical approximations. Use the leading weak-coupling singlet-octet chromoelectric dipole vertex and static potentials of [arXiv:1510.05895, §II, Eqs. (1)–(2) and following text](https://arxiv.org/pdf/1510.05895). That work concerns bound quarkonium. The passage approximation below is additional. With $N=3,\ \mathrm{tr}(T^aT^b)=T_F\delta^{ab},\ T_F=1/2$, the color wave functions $1/\sqrt N,T^a/\sqrt{T_F}$ give the vertex $g\sqrt{T_F/N}\,{\bf r}\cdot{\bf E}^a$. The gap is

$$
 \Delta=V_o-V_s=(1/(2N)+C_F)\alpha_s/r=N\alpha_s/(2r).
$$

Local second-order elimination of the upper level gives a term of magnitude $(T_F/N) r_i r_j g^2 E_i^a E_j^a/\Delta$, with summation over $i,j,a$. This follows by expanding the lower eigenvalue of a block Hamiltonian with off-diagonal couplings $v_a$, giving $-\sum |v_a|^2/\Delta$. There is no additional time-ordering factor of two. We freeze the gap during the virtual transition. At $r\sim ua$, $a\Delta\sim\alpha_s/u\to\infty$, motivation for this step at fixed radiated frequency.

Keep the Lorentz scalar part. For signature $+---$, projection of $F_{\mu\nu}^a F_{\rho\sigma}^a$ onto the metric tensor product antisymmetric in the two pairs gives $(g_{\mu\rho}g_{\nu\sigma}-g_{\mu\sigma}g_{\nu\rho})F^2/12$, by contraction. Its $i0,j0$ component is $-\delta_{ij}F^2/12$. Adopt the pure gauge trace anomaly $\Theta=\beta(g)[F^2]/(2g)$ modulo vacuum terms and the one-loop inputs $\beta(g)=-\beta_0 g^3/(16\pi^2)+\cdots,\ \beta_0=11,\ \alpha_s^{-1}(1/r)\sim\beta_0\log(r_*/r)/(2\pi)$, in canonical field normalization. See [arXiv:0808.3151, §2](https://arxiv.org/pdf/0808.3151) for the trace convention. Thus the scalar projection of $g^2 E_i^a E_j^a$ is $8\pi^2\delta_{ij}\Theta/(3\beta_0)$ to leading order. The coefficient of $r^3\log(r_*/r)$ is

$$
 \frac{T_F}{N}\frac{2}{N}\frac{8\pi^2}{3\beta_0}\frac{\beta_0}{2\pi}
 =\frac{4\pi}{3N^2}.
$$

This projects the **operator** onto its scalar part. Rotational averaging of a passage probability does not implement that projection. Keeping only this response and using (6) including its derivative estimates are assumptions. In particular, the above calculation does not bound the remaining tensor operators or the effects of time-nonlocal interactions.

## 3. Why a smooth outer completion drops out

Let $f(t)=(a^2+t^2)^{3/2}$ and $h_u(t)=H(u\sqrt{a^2+t^2})$. For each $n\ge5$,

$$
 (u^3\ell)^{-1} h_u^{(n)}(t)\ \longrightarrow\ c_* f^{(n)}(t)
 \quad\text{in }L^1(dt).
$$

Indeed write $d=\sqrt{a^2+t^2}$. Each derivative $d^{(k)}$ for $k\ge1$ is bounded by a constant times $d^{1-k}$, by differentiating or homogeneity on the unit circle. Each chain-rule term is bounded by a constant times $u^3 d^{3-n}(1+|\log(ud/r_*)|)$ on the compact radial support, using (6) near zero and smoothness elsewhere. After division, for fixed $a>0$ and $\ell\ge1$ the logarithm factor is bounded by a constant since $ua\le ud$ and $ud$ is bounded above there. The majorant $d^{3-n}$ is integrable. At fixed $t$ the logarithm in the leading term equals $\ell+\log(r_*/d)$, and all differentiated remainder terms vanish after scaling. Dominated convergence proves the claim.

Integrate by parts $n$ times in (5). At $\omega>0$ this gives both a uniform bound $C_{a,n}\omega^{-n}$ on the scaled transform and its limit $c_* (-i\omega)^{-n}\widehat{f^{(n)}}$. As $f^{(4)}=9a^4/d^5$ and all subsequent derivatives decay, the latter equals $c_* \omega^{-4}\widehat{f^{(4)}}$. Insert $d^{-5}=\int_0^\infty y^{3/2}e^{-yd^2}dy/\Gamma(5/2)$, perform the Gaussian Fourier integral, and set $v=a^2 y$. Absolute integrability follows already with the oscillatory factor removed. This yields

$$
 \lim_{u\to0}\frac{\widehat h_u(\omega)}{u^3\ell}
 =\frac{12c_*}{\omega^4} F(a\omega).                                      \tag{7}
$$

In particular there is no sharp temporal window producing spurious power at positive energy.

Use (4) with $\omega^j|\widehat h_u|^2$ and the energy cutoff. The spatial momentum integral reduces to $\sqrt{\omega^2-\mu^2}\,d\omega/(4\pi^2)$ on $\omega\ge\mu$. For fixed $a>0$ the bounds just proved allow arbitrarily large $n$, so polynomial growth of $\rho([M,\omega])$ and the gap suffice for dominated convergence for both $j$. Substitute (7), set $x=\omega/\mu$, and use $144c_*^2/(4\pi^2)=64/81$. This proves (2)–(3). Positivity follows from the pole. This argument also shows stability under any extra transition vector of norm $o(u^3\ell)$ in the final-state space weighted by $1+E_X/M$, by Cauchy–Schwarz. Establishing such an estimate for the microscopic corrections remains open.

## 4. A positive Euclidean formula for each observable

Let

$$
 A(\tau)=\int d^3{\bf x}\,\langle\Theta(\tau,{\bf x})\Theta(0)\rangle_E
        =\int e^{-\mu\tau}\frac{d\rho(\mu)}{2\mu},\qquad \tau>0 .
$$

This follows from the same spectral representation, now projecting to zero spatial momentum. $A$ has mass dimension five. Write $y_+=\max(0,y)$, and use independent $T\sim{\rm Beta}(2,1/2)$, $D\sim{\rm Beta}(4,1/2)$. Then

$$
 \boxed{\begin{aligned}
 C_0(z)&=\frac{64}{81}\frac{8}{105\cdot12}
   \int_0^\infty \tau A(\tau)\,
       \mathbb{E}_{T,D}\!\left[\left(\tau^2-\frac{4a^2}{TD}\right)_+^{3/2}\right]d\tau,\\
 M C_1(z)&=\frac{64}{81}\frac{\pi}{96}
   \int_0^\infty A(\tau)(\tau^2-4a^2)_+^{3/2}\,d\tau .
 \end{aligned}}                                                             \tag{8}
$$

In particular, the weights have no support near contact terms. They also show how to compare two nonnegative spectral measures by comparing their correlators only on $[2a,\infty)$.

**Derivation.** Write
$F_k(d)=\Gamma(k)^{-1}\int_0^\infty v^{k-1}e^{-v-d^2/(4v)}dv$, so $F=F_2$.
All gamma variables below have rate one, with density $v^{k-1}e^{-v}/\Gamma(k)$. A beta variable of parameters $p,q$ has density proportional to $y^{p-1}(1-y)^{q-1}$ on $(0,1)$. By $Y=x^{-2}$ in (3),

$$
 S_j(0)=\tfrac12 {\rm B}((6-j)/2,3/2)
 =\begin{cases}8/105& j=0,\\ \pi/32& j=1.\end{cases}
$$

After normalization $Y\sim {\rm Beta}((6-j)/2,3/2)$. Let $U,V$ be independent gamma variables of shape 2 independent of $Y$. The square $F(zx)^2$ averages the exponential of $-z^2x^2(1/U+1/V)/4$. The change of variables $L=U+V,\ Q=U/L$, with Jacobian $L$ for the inverse, yields independent ${\rm Gamma}(4)$ and ${\rm Beta}(2,2)$ laws. More generally this same change of variables for shapes $p,q$ gives ${\rm Gamma}(p+q)$ and ${\rm Beta}(p,q)$, so multiplying independent variables of these latter laws gives a ${\rm Gamma}(p)$. The two inverse branches of $4Q(1-Q)$ give the law of $T$. Therefore

$$
 S_j(z)/S_j(0)=\mathbb{E}\exp[-z^2/(LTY)].
$$

For $j=1$, $LY$ has shape $5/2$ and multiplying by $T$ gives shape 2. For $j=0$, $LY$ has the same law as $W D$ with $W\sim{\rm Gamma}(3)$ independent of $D,T$. Indeed, for real $v$ near zero the $v$-th moments of both products equal
$\Gamma(4+v)\Gamma(3+v)\Gamma(9/2)/[\Gamma(4)\Gamma(3)\Gamma(9/2+v)]$.
Use uniqueness of a moment-generating function finite around zero for the logarithms. Thus

$$
 S_1(z)=\frac{\pi}{32}F(2z),\qquad
 S_0(z)=\frac{8}{105}\mathbb{E}_{T,D} F_3(2z/\sqrt{TD}).                      \tag{9}
$$

For $k=2,3$, one has

$$
 \int_d^\infty e^{-\mu\tau}(\tau^2-d^2)^{k-1/2}d\tau
   =\Gamma(2k)\mu^{-2k}F_k(\mu d).
$$

Insert the Gaussian identity $e^{-\mu\tau}=\tau/\sqrt\pi\int_0^\infty y^{-1/2}e^{-\mu^2/(4y)-y\tau^2}\,dy$. This identity follows by setting $w=\tau\sqrt y-\mu/(2\sqrt y)$ and integrating the even part of the Jacobian for $d\sqrt y$. Integrating first over $\tau^2-d^2$ gives $\Gamma(k+1/2)/(2\sqrt\pi)$ times the integral of $y^{-k-1}e^{-\mu^2/(4y)-d^2y}$. Substitute $v=\mu^2/(4y)$ and use the half-integer gamma values.

For $k=2$ the prefactor is $6/\mu^4$. For the other weight integrate by parts using $5\tau(\tau^2-d^2)^{3/2}=\partial_\tau(\tau^2-d^2)^{5/2}$, obtaining $24 F_3(\mu d)/\mu^5$ for the integral with the extra $\tau$ multiplying the $3/2$ power. Inserting $A$ now gives (8), by Tonelli's theorem for nonnegative integrands. The same $k=2$ identity gives the integral representation for $F$ used in the verifier.

## 5. Optimal extrapolation from three Euclidean times

Here is a bound on the entire radiating spectrum including many-particle states. Express time in units $M^{-1}$. Subtract the known pole,

$$
 B=s^2/(2M),\quad R(t)=A(t/M)-B e^{-t},\quad
 R_i=R(t_i),\quad t_0>t_1>t_2>0.
$$

Suppose the residual measure is supported at mass ratios $r=\mu/M\ge c\ge1$, and $R_0>0$. Tilt the residual $d\rho/(2\mu)$ by $e^{-t_0 r}/R_0$ to obtain a probability measure. With $\delta_i=t_0-t_i,\ p_*=\delta_2/\delta_1>1$, define

$$
 X=e^{\delta_1(r-c)},\qquad
 U=\mathbb{E} X=e^{-c\delta_1}R_1/R_0,\qquad
 V=\mathbb{E} X^{p_*}=e^{-c\delta_2}R_2/R_0 .
$$

Necessarily $U\ge1,\ V\ge U^{p_*}$. Equality in Jensen forces a single mass. If $U=1$ one must also have $V=1$. For $U>1,\ V>U^{p_*}$, define $y>U,\ w=(U-1)/(y-1)$ by

$$
 \frac{y^{p_*}-1}{y-1}=\frac{V-1}{U-1},\qquad
 r_y=c+\log y/\delta_1,\qquad r_L=\log(R_1/R_0)/\delta_1 .                  \tag{10}
$$

Strict convexity makes the secant slope strictly increasing to infinity and proves existence and uniqueness. For every $h\ge0$,

$$
 e^{-r_L h}\ \le\ R(t_0+h)/R_0
 \le (1-w)e^{-ch}+w e^{-r_y h}.                                           \tag{11}
$$

To prove this, remove $e^{-ch}$ and bound $\mathbb{E} X^{-q}$, $q=h/\delta_1$. The lower bound is Jensen. For $q>0$, interpolate $f(x)=x^{-q}$ by $g(x)=A_0+A_1 x+A_2 x^{p_*}$ at $1,y$, matching also $f'(y)$. The interpolant is unique because the derivative of $x^{p_*}$ at $y$ exceeds its secant slope. The same comparison for strictly convex $f$ gives $A_2>0$. The second derivative of $g-f$ has at most one positive zero and changes from negative to positive there, by the powers $p_*-2,-q-2$. Rolle's theorem applied to the zeros at $1,y$ and the stationary point at $y$ places that zero inside $(1,y)$. Hence $g-f$ is convex from this zero onwards with minimum zero at $y$, and on the preceding interval down to 1 it is concave with nonnegative endpoint values. It is a majorant. Its expectation depends only on $U,V$, which the two-point law $(1-w)\operatorname{Dirac}(1)+w\operatorname{Dirac}(y)$ on $X$ realizes. This gives the upper bound. For $q=0$ both bounds are exact.

The upper law works simultaneously at every later time. The lower bound is an infimum given these constraints alone. In fact for $L>y$ mix $X=x\in[1,U]$ and $X=L$ with weight $(U-x)/(L-x)$ at $L$. At $x=1$ the $p_*$-moment exceeds $V$, and at $x=U$ it is below $V$. Choose an intermediate $x$ giving $V$. Then $U-x\le V L^{1-p_*}\to0$. The claimed infimum follows. These statements of optimality concern the cone of positive measures with the specified data and support. Further field-theory constraints could narrow it. If $c=1$ and the pole exhausts the atom at $M$, the upper endpoint with an additional atom there is a supremum, approached by increasing $c$ slightly and using continuity in (10).

For $2z\ge t_0$, (8) integrates (11) against positive weights entirely at later times. Dominated convergence for the lower construction follows from $R(t_0+h)\le R_0 e^{-ch}$. Define

$$
 D_0=\frac{64}{81}(s/M^3)^2,\quad Q_0=\frac{R_0}{B e^{-t_0}},\qquad
 H_j(r)=e^{t_0(r-1)} r^{j-5} S_j(zr).
$$

An atom of unit tilted residual probability at $r$ has residue $2Mr R_0 e^{t_0 r}$ in (4). Substitution yields

$$
 \boxed{\ S_j(z)+Q_0 H_j(r_L)\ \le\ C_j(z)/D_0
 \le S_j(z)+Q_0[(1-w)H_j(c)+w H_j(r_y)]\ }.                               \tag{12}
$$

Each $H_j$ decreases because in (8) the corresponding integrand depends on $r$ only through a positive constant times $e^{-r(M\tau-t_0)}$. Equation (12) does not require pointwise control of a timelike continuum.

## 6. Numerical application and input limitations

Use Sommer units $r_0=1$ for the numerical inputs only. The following numbers are **proxies** for continuum vacuum data.

* [arXiv:0808.3151, Eqs. (2.2)–(2.4), (4.15), (4.17), (4.20)](https://arxiv.org/pdf/0808.3151) gives $M=3.958(47)$, $s=11.6(1.1)$, and $T_c=0.7463(64)$.
* Use the first column estimates $X_i=22.10(71),15.36(39),9.47(43)$ at $T_i/T_c=1.02,1.24,1.65$ in [arXiv:1002.3343, §§4.3–4.4, Eqs. (4.14)–(4.18)](https://arxiv.org/pdf/1002.3343). We interpret the examples as midpoint estimates, the kinematics of the subsequent comparison. At $\tau=\beta/2$ the two terms in (4.14) are equal. The first column alone models $2 A(1/(2T_i))/T_i^5$. Hence the scenario uses $t_i=M/(2T_i)$ and $A(t_i/M)=X_i T_i^5/2$. The second column concerns extra thermal images and is excluded. The low-temperature ensemble used as a vacuum proxy, finite volume, cutoff and scale-setting errors, the midpoint interpretation and combining two determinations are caveats. In particular we have no certified interval for the true vacuum data.

For reproducibility take central decimals as exact scenario parameters. This gives $t_0\simeq2.59975,\ Q_0\simeq1.23655$. The residual ratios imply $1.561859<r_L<1.561860$. A residual threshold above $r_L$ is incompatible with these central inputs even before the third sample. We report $c=1$ and separately a **hypothetical** $c=1.5$. The latter illustrates sensitivity to a scalar spectral gap. Neither residual threshold is inferred by fitting a single exponential. The root $r_y$ lies in $[3.288414,3.288415]$ for $c=1$ and $[6.452499,6.452500]$ for $c=1.5$. These effective extremal masses are devices for bounding integrals.

**Table 1. Bounds on $10^6 C_j(z)$** with central inputs. The common lower column applies to both support choices. Here $j=0$ is event probability and $j=1$ is unconditional mean energy in units of $M$, in both cases after dividing by $u^6\ell^2$ and taking the limit.

| $z$ | $j$ | Lower | Upper, $c=1$ | Upper, $c=1.5$ |
|---:|---:|---:|---:|---:|
| 1.5 | 0 | 738.79 | 1278.86 | 760.11 |
| 1.5 | 1 | 956.07 | 1536.10 | 985.86 |
| 2 | 0 | 355.32 | 655.66 | 364.26 |
| 2 | 1 | 438.72 | 771.62 | 451.81 |
| 4 | 0 | 14.54 | 29.35 | 14.66 |
| 4 | 1 | 16.39 | 32.87 | 16.56 |

For example the scalar pole alone at $z=2$ contributes $10^6(C_0,C_1)\simeq(321.18,377.95)$. The lower column requires additional escaping energy beyond this pole. That conclusion uses the Euclidean samples. The pole contribution itself only uses $M,s$ and the model.

**Input sensitivity.** To separate numerical precision from input sensitivity, also take a rectangular range given by the displayed parenthetical errors on $M,s,T_c,X_0$, keep the temperature ratios fixed, and discard the two shorter-time constraints. This is a deterministic stress test without statistical coverage claims. Let subscripts $-,+$ denote minima and maxima over this box, use $t=t_0$, and put $G=(64/81)X_0 e^t/(2t)^5=D_0(1+Q_0)$. One has $t_+<3$, so $G_+$ uses the upper $X_0$ and lower $t$ since $t<5$. Write $L_j=e^{t_+(c-1)}c^{j-5}S_j(zc)$. For $2z\ge t_+$,

$$
 (D_0)_- S_j(z)\le C_j(z)
 \le (D_0)_+ S_j(z)+[G_+-(D_0)_+]L_j .
$$

Indeed the residual is at most $(G-D_0)L_j$, and $L_j\le S_j(z)$ by monotonicity at $t_+$. At $z=2,\ c=1$ this gives conservative ranges $[245.15,779.20]$ and $[288.49,916.93]$ in the table units. The computation reports both support choices at all three $z$. A substantial decrease in radiation with scaled impact parameter survives this test. The tight central-value numbers for $c=1.5$ should not be read as comparable precision on the physical radiation rate.

## 7. Two limits of the coefficient functions

These limits are taken **after** (1), with the same spectral measure at each $a$. They illustrate why using one fixed energy per emission could misrepresent energy loss.

### Large $z$

For each invariant mass the energy kernel is explicit in (9). Both $S_j(z)$ are asymptotic to

$$
 \frac{\pi^{3/2}}{32}z^{3/2}e^{-2z}.
$$

Indeed the Laplace formula of §4 gives $F(w)=w^4\int_1^\infty e^{-wx}(x^2-1)^{3/2}dx/6$. With $x=1+v/w$, dominated convergence gives $F(w)\sim\sqrt{\pi/8}\,w^{3/2}e^{-w}$, with a constant times this envelope for $w\ge1$. Insert this in (3) and substitute $x=1+v/z$. After extracting $z^{3/2}e^{-2z}$, the integrand tends to $(\pi/8)\sqrt{2v}e^{-2v}$ and is bounded by a polynomial in $1+v$ times $e^{-2v}$. Integrating gives the constant. By the same bound, after dividing out this asymptotic scale the invariant-mass integral is dominated at $z\ge1$ by a polynomial in $\mu/M$ times $e^{-2(\mu/M-1)}$. If $s^2$ is the full atom at $M$, only that pole survives. Thus $C_j(z)\sim D_0\pi^{3/2} z^{3/2}e^{-2z}/32$ for both $j$. The mean energy per radiating event approaches $M$.

### Small $z$ under one additional short-time hypothesis

Assume for this subsection an asymptotically free short-time form

$$
 A(\tau)\sim \frac{3}{\pi^2\tau^5\log^2(1/(\Lambda\tau))} \quad(\tau\downarrow0).  \tag{13}
$$

The hypothesis concerns Euclidean data alone. To motivate its normalization, use the free canonical Euclidean propagator $\delta_{\mu\nu}\delta^{ab}/(4\pi^2 x^2)$ in Feynman gauge at leading order. By rotating $x$ onto a coordinate axis, mixed derivatives at the two points give the diagonal entries $(1-4x_\mu^2/x^2)/(2\pi^2|x|^4)$. Thus the six distinct field-strength components per color have diagonal two-point entries of magnitude $1/(\pi^2|x|^4)$, since each component sums two such derivatives. The connected Wick contraction of $F^2$ with itself gives $4\cdot2\cdot6\cdot8/(\pi^4|x|^8)$. Multiplication by the squared one-loop trace factor $1/[16\log^2(1/(\Lambda|x|))]$ and spatial integration using $\int_{\mathbb{R}^3}(1+|{\bf y}|^2)^{-4}d^3{\bf y}=\pi^2/8$ give (13) at leading logarithmic accuracy. Uniform short-distance control remains an assumption.

With $L=\log(1/(a\Lambda))$ the consequences are

$$
 \begin{split}
 C_0(0)&=\frac{64}{81}\frac{8}{105\cdot12}\int_0^\infty \tau^4 A(\tau)d\tau<\infty,\\
 C_0(0)-C_0(z)&\sim\frac{128}{8505\pi^2 L},\\
 M C_1(z)&\sim\frac{1}{432\,a L^2}.
 \end{split}                                                               \tag{14}
$$

For the first line use monotone convergence in (8), (13) and the large-time gap. For the second line the missing integral on $(0,2a)$ contributes $3/(\pi^2 L)$ before the prefactor. For larger times the relative reduction of the probability weight is at most $6(a/\tau)^2\mathbb{E}[1/(TD)]$, by $1-(1-x)_+^{3/2}\le 3x/2$ for $x\ge0$. The beta parameters make the inverse moment finite. In units with $\Lambda=1$, split at $\sqrt a$. Below the split and above $2a$, the logarithm is at least $L/2$ so integration gives $O(L^{-2})$. Above it the relative reduction is $O(a)$. For the energy integral take the same split. Above it the integral is $O(a^{-1/2}+1)$ by (13) and the gap. Below it set $\tau=2a v$ and apply dominated convergence after multiplying by $2a L^2$, using the same log bound. The limiting integral apart from $3/\pi^2$ is $\int_1^\infty(v^2-1)^{3/2}v^{-5}dv=3\pi/16$, by $v=\sec\theta$. This proves (14). The probability coefficient stays finite while the energy coefficient becomes sensitive to increasingly hard radiation. Interchanging $a\downarrow0$ with the mass and speed limits could introduce recoil, a finite energy cutoff, or a Coulomb encounter. No divergence for a finite-energy pair follows.

## 8. Arithmetic certificate

The companion Python file is an offline single-threaded verifier. It uses only integers and rational endpoints, rounding outwards, and no stored special-function tables. It tests the color and phase-space normalization, the two constants in (14), and twelve moment identities for each gamma product. The analytic arguments above cover all moments. The following gives the error analysis for the integral and data certificates.

1. **Elementary functions.** Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows by tangent addition and the first-quadrant branch. Alternating sums through 50 terms are enclosed with the next term. Exponentials for $0\le x\le32$ use Taylor terms through 200 and a tail bounded by term 200 since further ratios are below $1/2$. Invert for negative $x$. Logarithms use powers of two to reduce to $1\le y\le2$, followed by the odd series for $2\,{\rm arctanh}((y-1)/(y+1))$. After power 239 the tail is at most three times the next power because the squared argument is at most $1/9$.

2. **Bessel factors.** Use the standard convergent series [DLMF 10.31.2](https://dlmf.nist.gov/10.31#E2), the [recurrences and derivative formulas](https://dlmf.nist.gov/10.29), and the [integral representations](https://dlmf.nist.gov/10.32) as external special-function identities. In detail set $p_k=(x^2/4)^k/(k!)^2$, $h_k=\sum_{i=1}^k 1/i$, and $I,J,H,D$ equal to the sums of $p_k,k p_k,h_k p_k,k h_k p_k$ starting at 0. Then $K_0=H-L_x I$ with $L_x=\log(x/2)+\gamma$. Differentiation and $K_2=K_0+2K_1/x,\ K_1=-K_0'$ give

$$
 F(x)= I-2D+2L_x J+\tfrac12 x^2(H-L_x I).
$$

The bound $0<K_0(128)\le e^{-128}\sqrt{\pi/256}<(3/8)^{128}$ follows by $\cosh v\ge1+v^2/2$ in $\int_0^\infty e^{-128\cosh v}dv$ and $e>8/3$. Thus compute $L_{128}$ by the same sums, then add $\log(x/128)$. All four tails after $k=300$ are at most $300^2 p_{300}$ because the dominating sequence $k^2p_k$ has successive ratio $x^2/(4k^2)\le4096/300^2$ there. The simultaneous recurrence for $h_k p_k$ uses $h_k=h_{k-1}+1/k$. At each step integer floor and ceiling enclose the results in units of $10^{-106}$. The square root at each node is enclosed by integer square root with a one-unit upper increment after scaling.

3. **Quadrature.** Set $x=1+t^2$ in $S_j$. The integrand becomes

$$
 g_j(t)=2t^2\sqrt{2+t^2}\,(1+t^2)^{j-8}F(z(1+t^2))^2 .
$$

Choose the first positive $T$ in steps of $1/8$ with $z(1+T^2)\ge32$ for the argument being evaluated. Beyond this point monotonicity of $F$ gives a tail at most $F(32)^2$ since $S_j(0)<1$. Using the Laplace formula of §7 and replacing $(x^2-1)^{3/2}$ by $x^3$ gives $F(32)\le (3/8)^{32}(32^3+3\cdot32^2+6\cdot32+6)/6$.

   On the complex strip $|\Im t|\le1/2$, put $v=1+t^2$. Then $\Re v\ge3/4$ and $|v|/\Re v\le2/\sqrt3$, since $|\Im v|\le|\Re t|$ and $\Re v\ge3/4+(\Re t)^2$. The same Laplace formula, holomorphic for positive real part, gives $|F(zv)|\le (|v|/\Re v)^4 F(z\Re v)\le(4/3)^2$. Also $|t|^2\le (7/3)|v|$ and $|1+v|\le(7/3)|v|$. These imply $|g_j|\le 2(7/3)^{3/2}(4/3)^{13/2}(4/3)^4<200$, using the principal analytic square root. Cauchy's derivative bound on disks of radius $1/2$ thus gives $|g_j^{(n)}|/n!\le200\cdot2^n$.

   Each panel of length $1/8$ uses degree $N=24$ interpolation on the $N+1$ equispaced nodes including endpoints, spacing $h=1/(8N)$. For an evaluation point in the interval from node $i$ to $i+1$, the product of distances to all nodes is at most $h^{N+1}(i+1)!(N-i)!\le h^{N+1}N!$. Hence the real interpolation remainder integrated over all panels has magnitude at most $200T(2h)^{N+1}N!$. Cardinal polynomial weights are integrated rationally and checked against monomials through degree $N$. All weight signs enter interval arithmetic. The independent formula (9) for $S_1$ must overlap its quadrature at every argument, including each auxiliary mass.

4. **Data and output.** Ratio brackets are checked by exponential inequalities. For (10) the code checks the signs of

$$
 (e^{\delta_2(r-c)}-1)(U-1)-(e^{\delta_1(r-c)}-1)(V-1)
$$

on the two sides of each bracket, above the Jensen mass. It encloses $w$ using both ends. To round (12) conservatively take the higher endpoint for $r_L$, the lower endpoint for $r_y$ and the lower endpoint for $w$. The printed intervals enclose these particular conservative endpoint evaluations, rather than the exact extremizers. Table 1 rounds the lower bounds down and the upper bounds up, checked by the verifier. Ten deliberately corrupted calculations must fail at the expected tests. They alter color, Fourier factor, phase space, two product laws, midpoint normalization, support threshold, time range, Bessel argument, and the choice of probability versus energy kernel.

The analytic proof uses ordinary real and complex analysis (Gaussian integrals, beta and gamma integrals, dominated and monotone convergence, Tonelli, uniqueness of a moment-generating function, Jensen, Rolle, Cauchy estimates and polynomial interpolation remainder). The physical inputs, spectral assumptions and optional short-time law are stated separately above. No verification by integer arithmetic of vacuum matrix elements or of the Yang–Mills dynamics is claimed.

## 9. Remaining gap for the card

The result replaces an unconstrained probability per passage by a computable pair of coefficients **in the stated response model**. The [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012100/) asks for the actual confining theory. The phenomenological uncertainty is described in [arXiv:2504.02940, §2.1](https://arxiv.org/pdf/2504.02940) and [arXiv:2506.11192, §II](https://arxiv.org/pdf/2506.11192). Neither a mass hierarchy nor the availability of kinetic energy alone proves (5).

A microscopic application needs a specified incoming flux state and a matching calculation of the transition to out-states in the presence of the outgoing string. In particular one must control tensor and higher multipole response, nonlocal propagation through excited color configurations, repeated insertions and rescattering or recapture. It would suffice in the limit (1) to bound the omitted amplitude in the weighted norm following (7), including changes in the available channels. Small deflection alone supplies no such bound. A controlled numerical prediction would also require continuum vacuum data with systematic errors. For $b\sim\Lambda^{-1}$, relativistic motion or small $J$, even the short-distance and straight-path arguments used to motivate the model can fail. The physical probability and mean loss at general specified pair energy and angular momentum remain unresolved.

