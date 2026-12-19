# PC-14190 · When can a single spin entangle with levitated translation?

**Partial result, theoretical.** I find an exact entanglement threshold for a two-level system exerting a longitudinal force on one thermally occupied, diffusing center-of-mass (COM) oscillator. The threshold optimizes over both interaction time and all paths of bounded speed in the rotating frame. I also give the threshold for a more restrictive train of spin inversions, and a test using three settings of local measurements. At a worked design point the test certifies negativity above 0.0343 in the model even with readout blur. A separable state reproduces **every first and second moment** at this same point.

The [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14190) asks for an experiment. No joint experimental record is supplied here. The design point requires several unverified capabilities on the same levitated particle. The theorem does not rule out other interactions, feedback, or different noise models.

## 1. What would count as evidence?

[Gonzalez-Ballestero et al.](https://doi.org/10.1126/science.abg3027) require coupling faster than decoherence on both sides in their discussion of quantum sensing and transduction. [Nayak et al.](https://doi.org/10.1126/sciadv.aeh0566) demonstrated translational driving by periodically polarizing an NV ensemble. A spin mixture with the same time-varying mean magnetic moment already produces the mean drive. [Gieseler et al.](https://doi.org/10.1103/PhysRevLett.124.163604) used an individual external spin to read a driven levitated magnet via fluorescence and calibrated a coupling from spectral power. [Deplano et al.](https://doi.org/10.1126/science.aeh1375) report COM entanglement with a propagating optical mode. Their continuous-variable optical mode does not establish control of a selected level pair. None of these measurements alone supplies both requested tests.

Here the two tests would be an independent same-apparatus comparison of rates and a negative-partial-transpose (NPT) witness on an initially uncorrelated spin and COM after interaction. Only the latter proves sharing of quantum coherence. Sections 2–3 give the witness and prove precisely when it can work. Sections 4–5 optimize the interaction. Sections 6–8 give physical scales, a finite-data protocol and a strict comparison with a published variance test.

## 2. A bounded test using local measurements

Take dimensionless COM quadratures $R=(Q,P)^T$, $[Q,P]=i$, $a=(Q+iP)/\sqrt2$, vacuum covariance $I/2$, and spin Pauli matrices $X,Y,Z$ in the ordered $Z=+1,-1$ basis. Write

```math
 J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
 D(u)=e^{-iu^TJR},\qquad D(u)^\dagger R D(u)=R+u,\qquad
 \rho=\begin{pmatrix}A_+&C\\ C^\dagger&A_-\end{pmatrix}.
```

For any vector $u$, unit vector $n$, and positive weight $h$ bounded above and away from zero, set

```math
 U=D(-2u),\quad \chi(u)=2\,{\rm tr}(UC),\quad q=n^TR,\quad
 B_h=\mathbb E\big[h(q+Zn^Tu)^Z\big].
```

The expectation uses a joint measurement of $Z,q$ with every outcome retained. A real projection of $\chi=\langle(X-iY)U\rangle$ uses two other settings. For instance

```math
 \mathrm{Re}\chi=\langle X\cos(2u^TJR)\rangle+
                         \langle Y\sin(2u^TJR)\rangle .
```

These are spin measurements paired with the same single mechanical quadrature, evaluated on separate trials. For a chosen complex phase shift, add the corresponding angle inside both trigonometric functions.

**Witness.** For any qubit–oscillator state, with negativity $`\mathcal N=(\|\rho^{T_s}\|_1-1)/2`$,

```math
 |\chi(u)|\le B_h+\mathcal N\ \sup_x(h(x)+1/h(x)).                 \tag{1}
```

In particular, $`|\chi|>B_h`$ certifies entanglement without a state model, energy cutoff or reconstruction of the Wigner function.

**Proof.** Spin transposition followed by spin exchange gives $T=X\rho^{T_s}X$ with diagonal blocks $`A_-,A_+`$ and top right block $C$. Let $H_q=h(q+n^Tu)$. Evaluate the trace against

```math
 M=\begin{pmatrix}
 U^\dagger H_q^{-1} U&-e^{-i\theta}U^\dagger\\
 -e^{i\theta}U&H_q
 \end{pmatrix}.
```

Conjugating away $U$ leaves pointwise matrices of determinant zero and trace $h+1/h$, hence $0\le M\le \sup(h+1/h) I$. The diagonal contribution to ${\rm tr}(MT)$ is $B_h$, since $U^\dagger q U=q-2n^Tu$. The rest is $-\mathrm{Re}(e^{i\theta}\chi)$. The negative part of $T$ has trace $\mathcal N$. Choose the phase for the modulus. Every separable state is PPT by transposition of product states and trace-norm continuity for a two-dimensional spin. This proves (1).

## 3. An exact boundary for Gaussian oscillator blocks

Let $G_V$ denote a normalized centered real Gaussian density of covariance $V$ in two dimensions. Use Wigner functions normalized to integrate to the operator trace, so that a Weyl expectation is the ordinary characteristic function at its wavevector. In particular one can take

```math
 W_C(q,p)=\frac1{2\pi}\int e^{-ipy}
 \langle q+y/2|C|q-y/2\rangle\,dy .
```

Fourier inversion determines the operator. For a thermal mode with mean occupation $\bar n$, the Wigner density is $G_{(\bar n+1/2)I}$. One direct derivation starts with the vacuum wavefunction $\pi^{-1/4}e^{-q^2/2}$, giving $G_{I/2}$ by the Gaussian integral. Displace it by a centered Gaussian vector $y$ with covariance $\bar n I$. For $`\alpha=(y_1+iy_2)/\sqrt2`$ the coherent ket has number amplitudes $e^{-|\alpha|^2/2}\alpha^j/\sqrt{j!}$, obtained from the annihilation eigenvalue equation. Averaging the phase kills off-diagonals. Integrating the squared amplitudes over the exponential distribution of $|\alpha|^2$ of mean $`\bar n>0`$ gives geometric probabilities $\bar n^j/(1+\bar n)^{j+1}$. The same mixture convolves the Wigner densities, proving the formula.

Consider physical states of the form

```math
 2W_{A_\pm}(r)=G_{vI}(r\mp d),\qquad
 2W_C(r)=c\,G_{vI}(r)e^{-2ib^TJr},                                   \tag{2}
```

with $`v>1/2`$, real vectors $d,b$ and complex $c$. The vectors need not be parallel. A pure spin-controlled displacement of a thermal oscillator has $b=d$, whereas noise during the force can make them different. The joint state need not be Gaussian.

**Theorem 1.** For (2), separability, PPT and satisfaction of all PPT bounds $|\chi|\le B_h$ in (1) are equivalent. The exact condition is

```math
        -\log |c|\ \ge\ \frac{v|b+d|^2}{2(v^2-1/4)} .                 \tag{3}
```

Take $-\log 0=+\infty$.

**Necessity.** Here $`\chi(u)=c\,e^{-2v|u-b|^2}`$. In the two spin branches, the shifted measurement $q+Zn^Tu$ has normal densities $p_\pm$ with means $\pm n^T(d+u)$ and variance $v$. Minimize $B_h$ by taking $`h=\sqrt{p_-/p_+}`$ pointwise. Clipping this choice to $[1/j,j]$ and sending $j$ to infinity gives the infimum by dominated convergence, since the integrand is bounded by the one at $h=1$. It is $`\int\sqrt{p_-p_+}=\exp[-(n^T(d+u))^2/(2v)]`$ by completing the square. Align $n$ with $d+u$, taking any direction if zero. Thus the largest log ratio is

```math
 \log |c|+\max_u\left\{\frac{|d+u|^2}{2v}-2v|u-b|^2\right\}
 =\log |c|+\frac{v|b+d|^2}{2(v^2-1/4)},
 \quad u_*=\frac{4v^2 b+d}{4v^2-1}.
```

A strict violation needs only a finite clip. Applying the positive-matrix argument directly to $\rho$ instead of $T$ interchanges the diagonal blocks, giving the additional physicality requirement with $d$ replaced by $-d$.

**Sufficiency by an explicit separable mixture.** Write $a_v=v^2-1/4$. The two bounds together imply

```math
 -\log|c|\ge E_*=\frac{v}{2a_v}(|d|^2+|b|^2+2|d^Tb|).
```

Choose a pure oscillator Gaussian covariance $`0<S<vI`$, $\det S=1/4$. Such a Gaussian is a rotated squeezed vacuum, obtained by scaling the two vacuum quadratures reciprocally and then rotating. Let $V=vI-S,\ R_0=V^{-1}$ and $k=-2J^Tb$. Mix translates by $y$ of this pure state against a spin matrix density with entries

```math
 \begin{aligned}
  2m_{\pm\pm}(y)&=G_V(y\mp d),\\
  2m_{+-}(y)&=c\,G_V(y)\exp[(v^2 k^TR_0 k-v|k|^2)/2]\,
                    e^{ivk^TR_0y},\qquad m_{-+}=m_{+-}^* .
 \end{aligned}
```

Convolution with $G_S$ gives exactly (2). Indeed the off-diagonal Fourier transform with sign $+i\ell^Ty$, after convolution and cancellation of the constant, is $c\exp[-v|\ell+k|^2/2]/2$. The integrated spin trace is one. By the two-by-two determinant test $m(y)\ge0$ for every $y$ iff

```math
 -\log |c|\ge E(S)=\tfrac12{\rm tr}(R_0 M_0)-2v|b|^2,\qquad
 M_0=dd^T+4v^2(Jb)(Jb)^T .
```

This integral of product states is separable in the trace-norm closed convex hull sense.

To optimize, the admissible $R_0$ are precisely $(v/a_v)I+K$ with $`K>0,\ \det K=1/(4a_v^2)`$. This follows by multiplying $\det(vI-R_0^{-1})=1/4$ by $\det R_0$. The eigenvalues of $S$ exceed $1/(4v)$ since their product is $1/4$ and each is below $v$. Conversely the stated $K$ gives those inequalities and the required determinant. The trace of $K^{1/2}M_0K^{1/2}$ is at least twice the square root of its determinant. Equality holds for
$`K=\sqrt{\det M_0}\,M_0^{-1}/(2a_v)`$ when $M_0$ is invertible. In rank one the same infimum follows by making the eigenvalue along its range tend to zero at fixed determinant. Rank zero is immediate. Since $\sqrt{\det M_0}=2v|d^Tb|$, substitution gives $`\inf E(S)=E_*`$. If the infimum is unattained at equality, approximate $c$ by $(1-\epsilon)c$ and take a trace-norm limit. This proves sufficiency. At $v=1/2$ and $c\ne0$, the two shift inequalities are bounded for all $u$ only if $b=d$ for physicality and $b=-d$ for PPT. Together these give a product state. For $c=0$ the state is a classical mixture in the spin basis.

**Relation to earlier results.** [Tufarelli et al.](https://arxiv.org/abs/1205.0251) treat controlled displacements and derive an asymptotic negativity result at large displacement. [Pernice and Strunz](https://doi.org/10.1103/PhysRevA.84.062121) use a partial coherent-state representation for a sufficient separability criterion. In our one-mode case $b=d$, using just $S=I/2$ in the construction costs $(v+1/2)|d|^2/(v-1/2)$. The exact cost is $2v|d|^2/(v^2-1/4)$, strictly smaller for $d\ne0$. For $v=3/2,\ |d|=1,\ |c|=e^{-7/4}$, the coherent-state cost is 2 and the exact cost is $3/2$, certifying separability where the former test is inconclusive. The converse in Theorem 1 concerns this particular family, with no general claim that PPT suffices for qubit–oscillator systems.

## 4. Sharp threshold over bounded forces

Start in the $X=+1$ spin state times a thermal COM state of variance $A=\bar n_0+1/2$. Work in a rotating frame and remove any common displacement and known spin phase. The control applies infinitesimal displacements $`D(\pm\,d'(s)\,ds)`$ in the two branches, $d(0)=0$, with absolutely continuous path $|d'|\le F$. Spin inversions can be included by changing the force sign in a toggling frame. Assume independent exponential spin dephasing $\Gamma\ge0$ and independent, isotropic Gaussian random displacements with covariance $`H I\,ds`$ per increment, $`H>0`$. This is an additive heating model with $d\langle a^\dagger a\rangle/ds=H$ for the undriven COM since $a^\dagger a=(Q^2+P^2-1)/2$. It omits friction, spin flips, leakage, other modes and correlated noise. An anisotropic laboratory force need not produce this rotating-frame noise over short times.

For a gate ending at $`t>0`$, write $d_t=d(t)$ and $v=A+Ht$. The diagonal branches have the claimed means and variance. The exact coherence is

```math
 \chi_t(u)=
 \exp\left[-\Gamma t-2A|u-d_t|^2
       -2H\int_0^t |u-d_t+d(s)|^2\,ds\right].                       \tag{4}
```

Indeed a conditional increment $\Delta$ sends $C$ to $D(\Delta)CD(\Delta)$, shifting the argument of $\chi$ by $-\Delta$ with the two Weyl phases cancelling. Averaging a common random translation gives the factor $\exp[-2H|u|^2ds]$ from its characteristic function. Composing increments backwards from the readout gives (4) by integration. Completing the square gives (2), with
$`b=d_t-(H/v)\int_0^t d(s)\,ds`$ and $c=\chi_t(b)$.
Thus the state is entangled iff some $u$ makes
$`\log\chi_t(u)+|u+d_t|^2/(2v)>0`$.
This includes the diffusion along the entire path.

**Theorem 2.** For $`F>0`$ and the controls just specified, some path and duration generate entanglement iff

```math
 \frac{\Gamma H}{F^2}<\Lambda(A),\qquad
 \Lambda(A)=\sup_{w>0} f_A(w),\qquad
 f_A(w)=\frac{2w[12A+(7-4A^2)w-5Aw^2-w^3]}
                   {3[4(A+w)^2-1]}.                              \tag{5}
```

A straight path at full speed suffices. For a restricted physical force, failure of (5) still excludes every allowed path. Passing it may require directional control beyond the apparatus.

**Proof.** Put $w=Ht,\ r=Hs$ and $y(r)=(H/F)(u-d_t+d(s))$. Then $|y'|\le1$. The positive-log-ratio condition becomes

```math
 \frac{\Gamma H}{F^2}< \frac{\mathcal J[y]}w,\qquad
 \mathcal J[y]=
 \frac{|2y(w)-y(0)|^2}{2(A+w)}-2A|y(0)|^2-2\int_0^w|y(r)|^2\,dr .
```

For positive score, project onto the direction of $2y(w)-y(0)$. This leaves the numerator of the first term unchanged and only reduces costs. Call the scalar endpoints $`r_0,r_1`$, with $`2r_1-r_0>0`$. Positivity forces $`2r_1-r_0>|r_0|`$ since $4A(A+w)\ge1$. Hence $`r_1>\max(0,r_0)`$. The scalar path obeys

```math
 w\ge r_1-r_0,\qquad \int y^2\,dr\ \ge\ \int y^2 y'\,dr=(r_1^3-r_0^3)/3 .
```

The increasing unit-slope segment attains both minima. Shortening to this segment increases or preserves the positive reward, decreases or preserves the costs and reduces or preserves the divisor. This proves global optimality of straight ramps at variable duration.

For $y(r)=r_0+r$, $v=A+w$, the numerator becomes

```math
 \frac{(r_0+2w)^2}{2v}-2v r_0^2-2w^2r_0-\frac23 w^3 .
```

Its strictly concave maximum occurs at $r_0=2w(1-vw)/(4v^2-1)$. Dividing the maximum by $w$ yields (5). Every such straight ramp corresponds to a permitted path and a readout shift. Equality in the rate threshold cannot give a strict witness violation, so by Theorem 1 it cannot give entanglement.

**Computing the supremum.** Set $`C_0=4A^2-1,\ D_0=4(A+w)^2-1`$. The sign of $f_A'$ equals that of

```math
 12AC_0+2(7-4A^2)C_0 w-23AC_0w^2
 -(80A^2+4C_0)w^3-44Aw^4-8w^5 .                                  \tag{6}
```

At $A=1/2$ this is negative and $\Lambda=1$ by the right limit. Otherwise there is one positive root by the single coefficient sign change and the endpoint signs. It lies below 4 since $f_A$ is initially positive and is negative for $w\ge4$. For $A=3/2$, the root is in $(0.552073055,0.552073057)$ and $\Lambda$ is in $(0.3354737359,0.3354737362)$.

There is also a simple, asymptotically sharp hot-state exclusion,

```math
 \Lambda(A)\le\min\{1,3/(2A^2)\},\qquad
 \lim_{A\to\infty} A^2\Lambda(A)=3/2 .                              \tag{7}
```

The score decreases with $A$ for every path. For the second upper bound, write $`f_A=2p/(3D_0)`$, $z=Aw$. Direct expansion gives

```math
 9D_0-4A^2p=(4A^2-1)(2z-3)^2+z(60-24z+20z^2)+w^2(36+4z^2)>0 .
```

The matching limit follows from $w=3/(2A)$. For example, at $`\bar n_0=100,\ \Gamma=H,\ F=\sqrt2\,g,\ g=40H`$, the left side of (5) is $1/3200$, above the bound $3/(2\cdot100.5^2)$. Even this large ratio of bare interaction to heating and spin dephasing cannot entangle the state in the model. This obstruction is specific to unconditional longitudinal control with the stated initial state and noise.

## 5. A static gradient with spin inversions

For an aligned NV pair with magnetic quantum numbers $0,1$, use the transition slope $\gamma=28\times10^9$ Hz/T as in [Nayak et al.](https://doi.org/10.1126/sciadv.aeh0566). For COM mass $m$, frequency $f=\omega/(2\pi)$, and projected gradient magnitude $G$,

```math
 x=x_{\rm zpf}(a+a^\dagger),\quad
 x_{\rm zpf}=\sqrt{\hbar/(2m\omega)},\quad
 \mathcal H_{\rm int}/\hbar=gZ(a+a^\dagger),\quad g=\pi\gamma G x_{\rm zpf}.
```

The spin projector is $(I\pm Z)/2$, explaining the half transition slope after removing the common force. Rates use inverse seconds, with angular coupling $g$, and $`F=\sqrt2\,g`$. This is a conditional displacement interaction. There is no assumption of a resonant excitation swap.

Invert the spin at each half-period, with instantaneous ideal pulses. During half-period $j=0,\ldots,L-1$, $x'=\omega s-j\pi\in[0,\pi]$, the rotating-frame velocity is $F(\sin x',-\cos x')$. Integrating gives

```math
 d(s)=\frac F\omega(2j+1-\cos x',-\sin x'),\quad
 t=\frac L{2f},\quad d_t=(d,0),\quad d=2LF/\omega=\sqrt2\,g_{\rm eff}t,
 \qquad g_{\rm eff}=2g/\pi .
```

There is no averaging approximation in these formulas. Over the gate,

```math
 \overline{d(s)}=(d/2,-d/(L\pi)),\qquad
 \overline{|d(s)|^2}=d^2(1/3+1/(6L^2)),\qquad \max_s|d(s)|=d .
```

These follow by integrating sine and cosine on each arc and summing $(2j+1)^2+1$. The squared radius increases along each arc.

**Exact restricted threshold.** Put $\delta=H/(2f),\ w=L\delta,\ v=A+w$. For this particular pulse train stopped at a half-period boundary the threshold replacing $\Lambda$ in (5) is

```math
 K_L=\frac4{\pi^2}\left[f_A(w)+\delta^2
        \left(-\frac13+\frac{8vw}{\pi^2(4v^2-1)}\right)\right].       \tag{8}
```

Indeed put $x(r)=(H/F)d(r/H),\ e=x(w)$. Maximizing $\mathcal J$ over the constant offset $y-x$ by completing the square gives

```math
 \max\mathcal J=2|e|^2/v-2w\overline{|x|^2}
          +\frac{|e/v-2w\bar x|^2}{2(v-1/(4v))}.
```

Insert the arc averages and divide by $w$ to obtain (8). The correction inside parentheses in (8) is negative since $4vw\le4v^2-1$ and $`2/\pi^2<1/3`$. Thus only integers $`1\le L<4/\delta`$ could work. The best threshold among these pulse trains can be certified by a finite enumeration. If none has positive score there is no entangling train of this form.

## 6. Rate comparisons and numerical scales

**The supplied experiment.** The [128 mg resonator](https://doi.org/10.1126/sciadv.aeh0566) had $f=17.6$ Hz and quality factor 55. At the top of the stated 10–100 T/m range even the full spin-one slope bound $2\pi\gamma G x_{\rm zpf}$ on the magnitude of a single-spin force coefficient gives only $0.001074\ {\rm s}^{-1}$ rounded up. Here the spin-one projection has norm one. The mechanical energy linewidth $\omega/55$ is about $2.011\ {\rm s}^{-1}$, before considering thermal heating. This comparison concerns a hypothetical individual spin on that mass. The measured ensemble drive cannot be assigned to an addressed single transition. A mechanical linewidth alone cannot determine the coherence of a hot oscillator.

**Nanodiamond calculation.** Choose a sphere of radius 50 nm, assumed density $3500\ {\rm kg/m^3}$, $m=4\pi\rho_{\rm mass}r^3/3$, $f=100$ kHz, $G=10^5\ {\rm T/m}$ and $\bar n_0=1$. These are design inputs. With $`h_{\rm P}=6.62607015\times10^{-34}\ {\rm J\,s}`$, the mass is $1.832596\times10^{-18}$ kg, $x_{\rm zpf}=6.76706$ pm, $g=59526.14\ {\rm s}^{-1}$ and $g_{\rm eff}=37895.52\ {\rm s}^{-1}$.

For a stress test take the nominal 3.3 microsecond echo decay from [Delord et al., Fig. 4 and accompanying discussion](https://arxiv.org/abs/1801.07798) for a levitated diamond ensemble under vacuum, and the inferred total heating $\Gamma_x/(2\pi)=20.6\pm2.3$ kHz from [Delić et al., discussion of heating](https://arxiv.org/abs/1911.04406) for optically trapped silica. Use $`\Gamma=1/(3.3\,\mu{\rm s})`$ and $H=2\pi\cdot20600\ {\rm s}^{-1}$ just as noise scales. The materials, sizes, pulse sequences and traps differ. In particular the latter heating rate is not a measurement of isotropic diffusion in a magnetic nanodiamond apparatus. Echo decay in that experiment need not equal dephasing under repeated inversion here. Both scales individually exceed the calculated $g$.

The second row assumes improved rates. The table gives theoretical **onset of entanglement** at fixed noise and geometry as $G$ is varied. One must exceed the listed critical gradient, with no implication that the rate or readout requirements already hold there. The ideal column allows every direction at speed $F$. The last column restricts the control to Section 5. Entries are rounded.

| Inputs in ${\rm s}^{-1}$ | $\Gamma H/(2g^2)$ at $10^5$ T/m | Ideal critical $G$ (T/m) | Best $L$ | $\max K_L$ | Inversion critical $G$ (T/m) |
|---|---:|---:|---:|---:|---:|
| Separate measurements used as scales, $\Gamma=303030,\ H=129434$ | 5.53462 | 406176 | 1 | 0.087654 | 794618 |
| Assumed targets, $\Gamma=10000,\ H=5000$ | 0.00705545 | 14502 | 22 | 0.135891 | 22786 |

For either threshold $`B>0`$ the critical gradient is $\sqrt{\Gamma H/(2B)}/(\pi\gamma x_{\rm zpf})$. The verifier checks all $L=1,\ldots,6$ and $1,\ldots,159$ respectively, with larger $L$ excluded analytically. $L=1$ has no interior inversion. Comparisons that hold $\Gamma,H$ fixed as pulses or gradients change require experimental revalidation. In particular, the stress test cannot predict a short unrefocused spin lifetime from an echo measurement.

**A gate with a substantial witness signal.** For the target row take $L=6$, hence $`t=30\,\mu{\rm s}`$, $d=1.60777064$, $v=1.65$. The selection prioritizes a measurable signal over the smallest gradient for incipient entanglement. For the matched coherence $`\chi_t(d_t)`$, (4) gives a spin cost per time $\Gamma$ and instantaneous mechanical attenuation $2H|d(s)|^2$ along the tracked fringe. The latter peaks at $25849.27\ {\rm s}^{-1}$ rounded up. Even their sum is below $g_{\rm eff}$. Also $`3H=15000\ {\rm s}^{-1}<g_{\rm eff}`$. To interpret this auxiliary scale, an infinitesimal displacement of complex amplitude $\alpha$ has $`\mathbb E|\alpha|^2=H\,ds`$. Expansion of $`\exp(\alpha a^\dagger-\alpha^*a)`$ gives escape rates $H(n+1)$ and $Hn$ to adjacent levels, hence $H$ and $3H$ total for $n=0,1$. For the thermal state the exact path attenuation in (4) is the relevant test here. A heating rate cannot by itself bound decoherence of arbitrarily distant branches.

## 7. A finite test with imprecise quadrature readout

Assume independent additive centered Gaussian readout noise of variance $\sigma^2=0.04$ on each measured quadrature, referred to the input in the units of Section 2. This assumption is demanding. The two noisy distributions are exactly those obtained by a single local random displacement channel of covariance $\sigma^2 I$ before ideal quadrature measurements. Applying (1) to that state is conservative for the pre-readout negativity by convexity of the trace norm and invariance under local displacements. The model could be replaced by another calibrated common local channel for the validity of (1).

Use $n=(1,0)^T,\ u=d_t$, and $h(x)=1/8$ for $x\ge0$, $8$ otherwise. With $`Q_o,P_o`$ the observed quadratures, the three settings give

```math
 S=\langle X\cos(2dP_o)\rangle+\langle Y\sin(2dP_o)\rangle,\qquad
 B=\tfrac18+\tfrac{63}{8}\Pr[Z Q_o+d<0].
```

The formula disregards a zero-probability tie for continuous readout. For digitized ties use the original $h(Q_o+Zd)^Z$ with the specified convention. In particular the spin sign in the shift is essential. For the target,

```math
 S=\exp[-\Gamma t-2Ht\,d^2(1/3+1/(6L^2))-2\sigma^2d^2]
       >0.46353,\qquad
 \Pr[ZQ_o+d<0]=\Phi\!\left(-\frac{2d}{\sqrt{v+\sigma^2}}\right)<0.00757 .
```

Here $\Phi$ is the standard normal CDF. The bound follows by integrating $y/x$ times the normal density over $`y>x>0`$ instead of the density alone, giving $\Phi(-x)\le e^{-x^2/2}/(x\sqrt{2\pi})$. The unrounded enclosures give $`B<0.18461,\ S-B>0.2789`$ and

```math
                   \mathcal N\ge (S-B)/(8+1/8)>0.0343 .
```

These are predictions for expectations. No positive signal or uncertainty bar is claimed from data.

**How much blur can the optimized test tolerate?** The sign rule is deliberately simple. For comparison the full family (1) has an exact boundary in the output of the local displacement channel. Write $`V=v+\sigma^2,\ m_b=2vb,\ R_c=-\log\chi_t(0)>0,\ T_b=|m_b|^2+d^2,\ L_b=m_b^Td_t`$. Gaussian blur multiplies the fringe by $e^{-2\sigma^2|u|^2}$ and increases the diagonal variance to $V$, preserving the family (2). Its log ratio after optimizing the measured direction and weights is

```math
 -R_c+2m_b^Tu-2V|u|^2+|u+d_t|^2/(2V).
```

Maximizing at $`u=(2Vm_b+d_t)/(4V^2-1)`$ gives
$`-R_c+(2VT_b+2L_b)/(4V^2-1)`$. This is positive iff

```math
 V<\frac{T_b+\sqrt{T_b^2+4R_c(R_c+2L_b)}}{4R_c},
```

since the quadratic $`4R_c V^2-2T_b V-R_c-2L_b`$ is nonpositive at $V=1/2$. For the six arcs $m_b=((2v-w)d,2wd/(L\pi))^T$ and $`R_c=\Gamma t+2Ad^2+2w\,\overline{|d(s)|^2}`$ by (4), using the equal time averages of $|d_t-d(s)|^2$ and $|d(s)|^2$. Thus the critical added variance is between 0.40694812 and 0.40694814. At and above it, Theorem 1 proves separability of the blurred state. This limitation applies to direct tests on that state. A calibrated inference about the state before measurement noise is a different statistical problem.

**Finite-sample decision rule.** Fix the settings, gain, phase and shifts before taking test data. With independent, identically prepared trials, allocate $N$ trials to the fringe, choosing $X$ or $Y$ uniformly, and $N$ others to $Z$. The fringe sample is twice the signed cosine or sine, of range length 4. The sign-cost sample has range length $63/8$. For an ideal spin measurement use $\eta=1$. A calibrated independent symmetric binary spin error with mean recorded sign $\eta$ times the true sign, $`0<\eta\le1`$, can also be handled. Divide recorded fringe signs by $\eta$. For fixed $Q_o$, write the two possible costs as $`b_+,b_-`$ and use

```math
 (b_++b_-)/2+Z_{\rm rec}(b_+-b_-)/(2\eta).
```

This gives unbiased scores of range lengths at most $4/\eta$ and $63/(8\eta)$. Both $b_\pm$ belong to $[1/8,8]$, so the global corrected range lies within the interval of length $63/(8\eta)$ centered at their extreme midpoint.

For $N\ge40000/\eta^2$, certify only if the observed difference of sample means exceeds $19/160=0.11875$, plus any independently bounded systematic bias in the difference. The one-sided false-positive bound under PPT is $`2e^{-8}<0.001`$. To see this, for a bounded sample of range length $R_s$ the centered log moment-generating function has value and derivative zero at zero and second derivative equal to the tilted variance, at most $R_s^2/4$ by comparison to the midpoint. Integrating twice, applying exponential Markov to independent sums, and minimizing the exponent gives a one-sided deviation probability $\le e^{-2N\epsilon^2/R_s^2}$. Use $\epsilon=0.01$ times each original range length and sum the two error probabilities. The same bound in the opposite directions gives power at least $1-2e^{-8}$ for the predicted gap with zero systematic error, since $`0.2789>2(19/160)`$. A real lower confidence bound on negativity uses the observed gap minus the allowance, divided by $65/8$, clipped below at zero.

## 8. Why the phase measurement matters

[Premawardhana et al., Eqs. (2), (6)–(13)](https://arxiv.org/abs/2603.16487) propose spin–COM entanglement in a magnetic trap and use a sum of variances of linear combinations of spin and mechanical observables. A failure for specific coefficients could just reflect poor optimization. The following construction proves a stronger limitation for the Section 6 target state, even **before** readout noise.

Take $d_t=(d,0)^T$, $c$ real positive as in (4), and define $s=\chi_t(0)$, $\ell=\langle YR\rangle$. The spin mean is $(s,0,0)$, the COM mean is zero and the symmetrized COM covariance is $`vI+d_t d_t^T`$. Also $\langle ZR\rangle=d_t,\ \langle XR\rangle=0,\ |\ell|=2v s|b|$. These identities follow by taking first derivatives of $\langle(X-iY)D(-2u)\rangle$ at zero and reading the diagonal Gaussian means. Put $a_1=\sqrt{v-1/2+d^2}$, $a_2=\sqrt{v-1/2}$. Draw independent uniform signs $`\xi_1,\xi_2`$. Prepare a coherent oscillator state of mean $`(a_1\xi_1,a_2\xi_2)^T`$ and, independently conditional on those signs, a spin state of Bloch vector

```math
 \left(s,\ \ell_1\xi_1/a_1+\ell_2\xi_2/a_2,\ d\xi_1/a_1\right).
```

All four vectors have length squared bounded by

```math
 s^2+2|\ell|^2/(v-1/2)+d^2/(v-1/2+d^2)<0.693 ,
```

using $s\le e^{-2Ad^2-\Gamma t}$ from (4) and $|b|\le d(1+Ht/v)$. This is therefore a valid separable mixture. Averaging the signs gives exactly the means and all mixed second moments just listed. The vacuum covariance contributes $I/2$ to complete the COM variances. Spin products are fixed by the Pauli algebra and the antisymmetric COM moment by the commutator.

Consequently **no universally valid entanglement test using only these first and second moments** can detect this example, including every coefficient choice in the cited variance family. The same moment equality survives common independent Gaussian blur. In contrast, the mimic has $`|\chi(u)|\le\sqrt{s^2+2|\ell|^2/(v-1/2)}<0.004`$ for every $u$ by the unitary expectation bound on each product state. This is below even the minimum cost $1/8$. Complete dephasing also gives zero fringe. Both controls fail the test. The comparison concerns the witness family at this parameter point, without a claim that the proposal fails in all regimes or that these assumed parameters have been achieved.

## 9. What remains to establish experimentally

A suitable experiment must calibrate the selected single transition, gradient, COM displacement scale and gate time in the same trap. It must measure spin decay under the actual pulse train and motional diffusion and phase noise during the gate, with uncertainties small enough to order the rates. Starting with independently prepared spin and motion, it would need to switch off or refocus the interaction before the local measurements, verify the COM quadrature response and exclude contamination by rotation, internal strain, spin-dependent optical forces during readout or setting-dependent selection. Detuned, gradient-off and deliberately dephased runs would test these backgrounds. Reduced fluorescence contrast, pulse imperfections, optical recoil, orientation drift, non-Markovian noise and the feasibility of simultaneously cooling and reading the diamond remain practical issues. Neither the ideal gradient thresholds nor combining results from separate devices resolves them.

**Reproduction.** Run the accompanying verifier with Python 3.8 or newer, for example

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B -S verify_all.py
~~~

It uses standard-library rational arithmetic and outward enclosures. The identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows by the tangent addition formula in the first quadrant. Alternating sums bound the arctangents, integer square roots enclose radicals, and a positive Taylor series with a geometric bound on its tail encloses exponentials before reciprocation. The program checks algebraic identities, brackets the unique optimum, checks the arc formula against summed path moments, enumerates candidate pulse counts, and tests the numerical and negative examples. Its enclosures concern mathematical calculations for nominal inputs. The analytical arguments establish the continuum statements. The script cannot validate physical assumptions or replace the missing experiment.

