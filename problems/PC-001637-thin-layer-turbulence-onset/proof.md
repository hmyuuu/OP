# Can the drag fraction have a sharp onset in a thin layer?

**Partial result for [PC-1637](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1637).** Write $`\delta=(H_c-H)/\ell_f`$. The results below distinguish a fixed large-scale sink from one receding to infinite length. They do not determine a universal $\beta$.

* **Fixed sink.** For a class of stochastic forcings, a positive amount of normalized power must reach an unforced, damped band strictly below the forcing wavenumber. The lower bound is uniform in box size, viscosity and spectral resolution if the rms speed has a bounded quantile. In this class there is **no zero side and hence no onset exponent**. For low-band drag alone we also give a necessary energy divergence if $Q$ tends to zero. The mechanism is interaction of a pair of excited waves during short forcing bursts. It can give a very small background even in the absence of a developed inverse inertial range.
* **Receding sink.** A continuously varying infrared spectral slope $`m(H)>-5/3`$ cannot persist to arbitrarily large scales at positive $Q$ with bounded normalized third moments as specified below. We quantify the required growth of these moments. Even without a spectral slope, a Lipschitz change in the octave-averaged compensated energies in (8a) forces $\beta\ge3/2$ if those energies vanish on average at threshold and the moment ratios stay bounded on a positive fraction of octaves. For a thermal crossover at $`k_t/k_f\asymp\delta^\gamma`$ the bounds give $\beta\ge 2\gamma$ under explicit moment envelopes and $\beta\ge4\gamma$ if a fixed fraction is supplied by comparable or lower wavenumbers. We locate how far into the higher modes one must go when the latter inequality fails. The transfer estimates have sharp powers as kinematic bounds.
* **Testing a putative onset.** For a horizontal forcing shell and a separated drag band, two fixed horizontal separations suffice for sharp two-sided bounds on $Q$, including the three-dimensional contribution and a viscous correction. A true linear onset precludes differentiability across the threshold in a specified combination of viscosity-corrected third moments at *every* such pair. We give a sufficient response criterion for an actual asymptotic equivalent even if the distribution of drag power within the band is unknown.

## 1. Framework and relation to the evidence

Use the periodic box $[0,L]^2\times[0,H]$, zero spatial mean, density one, volume-normalized spatial integrals and stationary averages. All vector components are retained. Use $P$ for the solenoidal Fourier projection and write

```math
 B(a,b)=P[(a\cdot\nabla)b],\qquad D=-\nu\Delta+\mathcal A .
```

The linear drag $\mathcal A$ is a nonnegative self-adjoint Fourier multiplier preserving solenoidality. In a Fourier Galerkin system include the truncation in $P$ and use the exact projected quadratic term. Frequencies are angular wavenumbers. Write $`\epsilon>0`$ for mean power input per unit mass. Take $P_J$ to be an orthogonal projection onto an unforced low band $J$, commuting with the drag and Laplacian. Define

```math
 Q_J=\epsilon^{-1}{\mathbb E}(P_Ju,\mathcal A P_Ju)_2 .
```

If all the large-scale drag power counted in the problem lies there, $Q=Q_J$. If the counted band is larger, $Q\ge Q_J$. No drag work at the forcing scale is credited. When the projected work is integrable, the stationary projected energy balance gives

```math
 -{\mathbb E}(P_Ju,B(u,u))_2=\epsilon Q_J+\nu{\mathbb E}\|\nabla P_Ju\|_2^2 .
```

Thus the drag power in this band is supplied by nonlinear transfer. This definition does not by itself test locality of the transfer.

[Alexakis & Biferale, §4.2.3, Fig. 30 and Eq. (143)](https://arxiv.org/abs/1808.06186) discuss a moving spectral crossover and a changing slope, as well as the possibility of no finite threshold. [Van Kan, §§II–III, Fig. 3 and Eq. (12)](https://arxiv.org/abs/2408.02844) distinguishes the frictional Reynolds number from the ordinary one. The plotted near-linear behavior is from [Benavides & Alexakis](https://doi.org/10.1017/jfm.2017.293), a reduced vertical model. Their thickness coordinate is proportional to $1/H$, a regular change of variable at positive finite $H_c$. [Poujol, van Kan & Alexakis, Figs. 3–5](https://arxiv.org/abs/2003.11485) vary the forcing and use linear extrapolation to estimate critical heights. This cannot independently establish the exponent. [Van Kan & Alexakis](https://arxiv.org/abs/1808.00578) also study condensates, whose equilibrium amplitude is a different observable. None of the arguments below uses data from the second transition to exactly two-dimensional flow.

## 2. A uniform positive lower bound at fixed drag

### Theorem 1

Consider the additive white-in-time equation

```math
 du+[Du+B(u,u)]\,dt=\sum_j g_j\,dW_j,\qquad
 \epsilon=\tfrac12\sum_j\|g_j\|_2^2
```

with independent standard Brownian motions, deterministic divergence-free coefficients and $`P_Jg_j=0`$. Use fixed physical or nondimensional units throughout a family. Suppose

1. $`\mathcal A\ge\alpha_* I`$ on $J$, with $`\alpha_*>0`$.
2. A smooth finite real combination $`\phi=\sum_j a_jg_j`$ satisfies, with $\psi=B(\phi,\phi)$,

```math
   \|P_J\psi\|_2\ge d>0.
```

3. Put $v(s)=s\phi-s^3\psi/3$. For $`0<s\le1`$ there is a common $M\ge1$ bounding

```math
   \epsilon,\quad |a|^2,\quad
   \|\nabla v(s)\|_\infty/s,\quad
   \|Dv(s)\|_2/s,\quad
   \|v'(s)+B(v(s),v(s))-\phi\|_2/s^4.
   \tag{1}
```

   These are just finite-mode bounds for the explicit example below. The gradient norm can use the pointwise Frobenius norm.

The theorem holds for stationary Galerkin solutions. Low-mode controllability and ergodicity have a broader literature, for example [Agrachev & Sarychev](https://arxiv.org/abs/math/0507365) and [Romito](https://arxiv.org/abs/math/0210082). The estimate here concerns a single transfer and its probability with constants uniform in the indicated parameters. It also holds directly for stationary adapted energy solutions of the full equation with the weak momentum equation and the pathwise Itô energy inequality from time zero, finite mean energy and future Brownian increments independent of initial data. Specifically the inequality used is

```math
 \tfrac12\|u(t)\|_2^2+\int_0^t(u,Du)_2\,dr
 \le \tfrac12\|u(0)\|_2^2+\epsilon t+
 \sum_j\int_0^t(u,g_j)_2\,dW_j .
 \tag{2}
```

Assume (2) holds simultaneously for all times outside a common null set, with the continuous version of the stochastic integral. It then also holds at bounded stopping times. No uniqueness or smoothness of the turbulent solution is required.

Choose $`0<t\le1`$ and $K\ge1$ so that

```math
 (2M+1)t\le1,\qquad t^3\le d^2/(144M^2),\qquad
 3(1+2Mt+2M^2t^3/3)/K^2\le d^2t^6/144 .
 \tag{3}
```

Then for **every** $R\ge0$, with $A=K(1+R)$ and $`p_R=\Pr(\|u(0)\|_2\le R)`$,

```math
 \boxed{\displaystyle
 Q_J\ \ge\ \frac{\alpha_* d^2t^6}{144\epsilon}
             A^2 e^{-Mt A^3}\,p_R .}
 \tag{4}
```

In particular it suffices that some fixed $R$ has $p_R$ uniformly bounded below. A uniform mean kinetic energy bound is stronger than needed.

### Proof

Fix $R$ with $`p_R>0`$ and condition on the initial ball. On $0\le r\le t/A$ tilt the conditional probability by the density

```math
 Z=\exp\{A^2 a\cdot W(t/A)-\tfrac12 A^3t|a|^2\}.
```

It has mean one and second moment $\exp(A^3t|a|^2)$. Factoring the density over disjoint Brownian increments and completing each Gaussian square shows that $`W_j(r)-A^2a_jr`$ are Brownian motions under the tilt, also relative to the given filtration by independence of future increments. The initial conditional law is unchanged. The measures are equivalent on this interval.

With $w(s)=u(s/A)/A$ the tilted equation becomes

```math
 dw+[A^{-1}Dw+B(w,w)]ds=\phi\,ds+A^{-3/2}\sum_jg_j\,d\widetilde W_j(s).
```

The energy inequality transforms by the same substitution, including the extra work of $\phi$. This follows also by writing the stochastic integrals as limits in probability of simple integrals under the two equivalent measures. The choice of $v$ cancels the $s^2$ interaction exactly, leaving

```math
 v'+B(v,v)-\phi=
 -\tfrac{s^4}3[B(\phi,\psi)+B(\psi,\phi)]
 +\tfrac{s^6}9 B(\psi,\psi).
 \tag{5}
```

Thus the desired low-mode signal is order $t^3$, while the integrated deterministic error starts at order $t^5$.

Let $e=w-v$, $F=v'+B(v,v)-\phi+A^{-1}Dv$, and let $\widetilde{\mathbb E}$ denote the tilted conditional mean. Testing the weak equation against the smooth $v$ and adding its deterministic energy identity to the inequality for $w$ gives the relative energy inequality. In the nonlinear term $(e,B(w,e))_2=0$, leaving only $(e,B(e,v))_2$, bounded by $`\|\nabla v\|_\infty\|e\|_2^2`$. Dropping the nonnegative dissipation of $e$, using $`2|(e,F)_2|\le\|e\|_2^2+\|F\|_2^2`$ and taking expectations gives

```math
 \widetilde{\mathbb E}\|e(t)\|_2^2\le
 e^{(2M+1)t}\left[
 R^2/A^2+2Mt/A^3+2M^2t^3/(3A^2)+2M^2t^9/9
 \right].
 \tag{6}
```

Here $`\|F(s)\|_2^2\le2M^2(s^8+s^2/A^2)`$, and the exponential follows by integrating the scalar Grönwall inequality.

For clarity on integrability, one can first stop when the integral of $`\|e\|_2^2`$ reaches $n$. The martingale for squared error has quadratic variation bounded by $`8M A^{-3}\int\|e\|_2^2 ds`$. For the stopped error at $s\wedge\tau_n$, the integrand $`1_{\{r\le\tau_n\}}\|e(r)\|_2^2`$ is bounded by $`\|e(r\wedge\tau_n)\|_2^2`$. Thus the same Grönwall estimate holds for the stopped process. The stopping times eventually exceed $t$ almost surely by local time integrability and equivalence of the measures. Fatou's inequality gives (6).

By (3), the first three terms including the exponential are at most $d^2t^6/144$, and the last at most $d^2t^6/216$. In particular (6) is at most $d^2t^6/72$. Since $`\|P_Jv(t)\|_2\ge dt^3/3`$, Markov's inequality gives tilted conditional probability at least $1/2$ to

```math
 \mathcal E=\{\|P_J u(t/A)\|_2\ge A dt^3/6\}.
```

Cauchy–Schwarz applied to $`Z\,1_{\mathcal E}`$ gives original conditional probability at least $\frac14 e^{-A^3t|a|^2}$. Multiply by $p_R$, use stationarity under the **original unconditioned** law, and lower bound the drag on this event. This proves (4).

In each finite Galerkin system with $`\nu>0`$, the energy estimate and the positive smallest nonzero wavenumber bound the time averages of the expected squared norm. The same estimate stopped on balls excludes explosion. Smooth local coefficients plus this exit estimate give continuous dependence in probability for fixed times by solving on balls first. Thus the time averages of the laws are tight in finite dimension and any weak limit along increasing averaging times is invariant, by shifting the time interval by a fixed amount and testing bounded continuous functions. For a fixed box and fixed finite $J$, the probability lower bound on the closed event $\mathcal E$ passes to limits in distribution of those modes whenever the same $R,p_R$ bounds apply along the approximation. No interchange of an unbounded energy moment with weak convergence is needed.

### A pair at a single horizontal forcing radius

Take $\theta=1/n$ with fixed integer $n\ge 5$, $m=2\pi/H$, and $L$ any integer multiple of $2\pi n$. Let

```math
 p=(1,\theta,m),\quad q=(1,-\theta,m),\quad
 b=(0,1,-\theta/m),\quad c=(1,0,-1/m),
 \qquad
 \phi=b\cos(p\cdot x)+c\cos(q\cdot x).
```

Use these two terms as two noise directions. Sine partners of equal strength can be added for translation-invariant noise. Other independent directions with bounded total input and no direct input to $J$ are allowed. Fixed positive rescalings can be absorbed in $a$. Both modes have horizontal wavenumber $k_f=\sqrt{1+\theta^2}$ and equal full wavenumber. Here $`\ell_f=2\pi/k_f`$ uses the horizontal convention. The full forcing radius depends on $H$.

We have $b\cdot p=c\cdot q=c\cdot p=0$, $b\cdot q=-2\theta$. Consequently the projected interaction is exactly

```math
 \psi=\theta c[\sin((p+q)\cdot x)+\sin((q-p)\cdot x)].
```

Both waves are already solenoidal. Take $J$ to include the horizontal transverse component at $\pm(q-p)$, with wavenumber $2\theta$, strictly below $k_f$. Then $d=\theta/\sqrt2$ works. This is a **horizontal** large-scale motion, at a wavelength independent of the growing box. For $H$ in any compact subinterval of $(0,\infty)$, $`0<\nu\le\nu_0`$, bounded drag on the displayed waves and sufficiently resolved truncations, (1) follows from the finite sums and (5). All constants are independent of $L$ and the upper spectral cutoff. The width of separation can be made large by choosing $n$ large once. The bound deteriorates when $n$ tends to infinity.

There is also an example with purely horizontal, vertically invariant forcing in an arbitrarily narrow **band**. Take $p=(1,0,0)$, $q=(1,-\theta,0)$, $b=(0,1,0)$, $c=(\theta,1,0)$. The horizontal $x$ component of the interaction at $q-p$ has sine amplitude $\theta^2/2$ and survives projection. In contrast, purely horizontal, vertically invariant forcing on a single exact circle gives $B(\phi,\phi)=0$ for every such combination. Its scalar vorticity is proportional to its stream function, so the advective vorticity term vanishes, as does the mean of the advective term. The coupling hypothesis matters.

### Consequences and limitations of (4)

* With Rayleigh friction $\mathcal A=\alpha I$, $`\alpha>0`$ fixed, (2) and stationarity give $`\mathbb E\|u\|_2^2\le \epsilon/\alpha`$. Taking $R^2=2M/\alpha$ gives $p_R\ge1/2$. Only subforcing drag is counted in (4). This variant supplies an unconditional positive floor within the stated solution class.
* With drag confined to large scales, or acting on the vertical mean as in [van Kan, Eq. (1)](https://arxiv.org/abs/2408.02844), that total-energy estimate does not follow. Still, if $Q\to0$ while the constants in (1)–(4) stay uniform, then $`\|u\|_2\to\infty`$ **in probability**. More quantitatively, let $R$ be an rms-speed median with $p_R\ge1/2$. Then $`Q\ge c_0\exp[-C_0(1+R)^3]`$, with $`c_0,C_0>0`$ independent of the run. A power onset $Q\asymp\delta^\beta$, $`\beta>0`$, would require $1+R\gtrsim(\log(1/\delta))^{1/3}$ along the approach. Conversely any uniform bounded quantile rules out even a single limiting zero. For fixed $`\nu>0`$ a complete drag band covering all $|k|\le k_d$ with rate at least $`\alpha_*`$ gives an explicit finite-box estimate $`R^2=2M/\min(\alpha_*,\nu k_d^2)`$ by (2), which by itself degenerates as $\nu\downarrow0$.
* The bound also restricts a **joint** approach to weak drag and small $\delta$. In fixed dimensionless units suppose $D\ge\lambda I$, $`0<\lambda\le1`$, and the drag on $J$ is at least $\lambda I$. Keep $M,d$ uniform. With $R^2=2M/\lambda$, (2) gives $p_R\ge1/2$. Now $\lambda A^2\ge2MK^2$ and $A^3\le K^3(1+\sqrt{2M})^3\lambda^{-3/2}$. Thus (4) implies $Q\ge c\exp(-C\lambda^{-3/2})$. A joint path with $Q=O(\delta^\beta)$, $`\beta>0`$, requires $\lambda\lesssim(\log(1/\delta))^{-2/3}$. For Rayleigh friction one may use $\lambda=\alpha\le1$. This restriction concerns the signal before the inner limit and puts no lower bound on $Q$ after $\lambda$ has gone to zero.
* A receding drag band, a vanishing drag coefficient, noise spread over more and more modes with no bounded-cost combination, or deterministic forcing need not satisfy these hypotheses. The rare-event floor does not establish a constant-flux inverse cascade. It shows why exact zeros of the specified drag observable require care, even with unbounded scale separation between forcing and box.

## 3. Restrictions on the two spectral scenarios

These results use stationary mode balances. They allow deterministic or stochastic forcing and require none of the coupling assumptions of Theorem 1. Use units $k_f=\epsilon=1$, with velocity unit $(\epsilon/k_f)^{1/3}$ in dimensional notation. Write $U=\bar u$ for the vertical average, including its vertical component. Here $`\|\cdot\|_p`$ includes both spatial and statistical averages. Use $`0<k<1/2`$ with no forcing in the vertically constant modes of horizontal frequency below $2k$. All drag power counted in $Q$ is assumed in vertically constant modes with horizontal frequency at most $k$. Extra nonnegative losses only improve the upper bound. For fixed $H$, sufficiently low full frequencies necessarily have zero vertical wavenumber.

### Theorem 2. How much of the transfer can come from below a cutoff?

Fix a real even smooth horizontal filter $G_s$ with multiplier $g(\xi/s)$, $0\le g\le1$, equal to one for $|\xi|\le s$ and zero for $|\xi|\ge2s$ in the scaled multiplier. Put $`v_s=G_s U`$. For $\Lambda\ge2k$ use the signed transfers

```math
 T_\Lambda=\mathbb E\langle \nabla_h v_k:
 G_k(v_\Lambda\otimes v_{\Lambda,h})\rangle,\qquad
 T_*=\mathbb E\langle \nabla_h v_k:
 G_k\overline{u\otimes u_h}\rangle .
```

Here $\langle\cdot\rangle$ means spatial mean, $h$ indexes the first two components, and the derivative index is second in the matrix. In particular $`T_*`$ includes transfers involving three-dimensional modes. Then

```math
 Q\le T_*,\qquad
 |T_\Lambda|\le C_g\|\nabla_h v_k\|_3
 \left(k^{-1}\|\nabla_h v_k\|_3+\|v_\Lambda-v_k\|_3\right)^2.
 \tag{7}
```

The same estimate holds for $`T_*`$ with $v_\Lambda$ inside the norm replaced by $u$. The first factor can alternatively use $L^2$ with both interior norms in $L^4$.

**Proof.** The energy balance for $v_k$ gives $`T_*=\mathbb E(v_k,Dv_k)_2`$ by integration by parts. The pressure has zero work since $`\nabla_h\cdot v_{k,h}=0`$, and vertical derivatives of periodic fluxes average to zero. The multiplier is one on the counted band. This proves the first inequality.

Use $w=v_\Lambda$ or $w=u$. Then $`G_k\bar w=v_k`$. The integral against $`v_k\otimes v_{k,h}`$ is zero by horizontal incompressibility. Subtract this tensor and write the difference as

```math
 \int_{\mathbb R^2} k^2 G(ky)
 \overline{[w(x-y,z)-v_k(x)]\otimes
 [w_h(x-y,z)-v_{k,h}(x)]}\,dy ,
```

using periodic extension in the horizontal coordinates. $G$ is the inverse Fourier transform of $g$, of integral one. The identity follows by expanding. The norm of the first difference in $L^3$ is at most
$`\|w-v_k\|_3+|y|\|\nabla_h v_k\|_3`$
by translation and the fundamental theorem of calculus. Apply Hölder to the three factors, integrate against the absolute kernel, and take e.g. $`C_g=2\int |G(y)|(1+|y|^2)dy<\infty`$. Smooth compact support gives this finiteness by repeated integration by parts. This also proves the $2,4,4$ version. The constants are independent of $L,H,\nu$.

The difference $`T_*-T_\Lambda`$ involves either two nonzero opposite vertical frequencies or two zero-vertical-frequency inputs with one horizontal magnitude above $\Lambda$ and the other above $\Lambda-2k$. This is the convolution support condition since output magnitude is below $2k$. It is a statement about the two inputs of a triad, with smooth weights in the transition band.

### Changing slope at fixed height

Let the sink move towards zero wavenumber, with $k\downarrow0$ still above its support. Consider a spectral upper envelope of slope $`m>-3`$. More precisely, assume the squared $L^2$ norm of $U$ in each dyadic shell $`[s,2s)`$ below 1 is at most $C s^{m+1}$, including the low shells down to the box scale. Assume the remaining high-frequency and vertically varying energy is bounded. The constants may depend on fixed $H$. It suffices to impose the implied low-gradient and high-energy estimates below if the spectrum is different near the sink. Define

```math
 I(k)=\max\left\{
 \frac{\|\nabla_hv_k\|_3}{\|\nabla_hv_k\|_2},
 \frac{\|u-v_k\|_3}{\|u-v_k\|_2},1\right\},
```

omitting ratios with zero denominator. Dyadic summation by Parseval gives

```math
 \|\nabla_h v_k\|_2^2\lesssim k^{m+3},\qquad
 \|u-v_k\|_2^2\lesssim 1+\sum_{k/2\le s\le1}s^{m+1}
```

where the sum uses dyadic scales. Indeed low modes are weighted by at most $(2s)^2$ in the first sum and vanish below $k$ in the second. Inserting these estimates in (7) yields

```math
 Q\ \lesssim\ I(k)^3
 \begin{cases}
 k^{(3m+5)/2},&-3<m<-1,\\
 k(1+|\log k|),&m=-1,\\
 k^{(m+3)/2},&m>-1 .
 \end{cases}
 \tag{8}
```

Thus for **every $`m>-5/3`$** positive limiting flux forces a diverging normalized third moment, at least the cube root of the reciprocal of the displayed power or log-corrected power. At $m=-5/3$ the power becomes zero. For example a flat spectrum down to the infrared end at positive flux requires $I(k)\gtrsim k^{-1/2}$. These are restrictions on a slope persisting to the infrared end. They leave open continuously varying effective slopes on finite ranges, a low-frequency excess outside the envelope, or growing intermittency.

### A bound on the onset exponent without fitting a crossover

One can sum (7) to get a restriction directly on the response of **second-order** statistics. This avoids both a fitted spectral slope and a locality assumption. Put $s_j=2^{-j}$, $j\ge1$. Let $E_j$ be the squared $L^2$ norm of $U$ in the horizontal shell $`[s_j,2s_j)`$, and $B_0$ the remaining squared norm of $u$, including vertically varying modes. Write $`A_j=s_j^{2/3} E_j`$, the shell energy compensated for a $-5/3$ spectrum. These quantities are for individual runs. Suppose the counted sink lies at or below $s_N$, $N\ge2$, and (7) applies at $k=s_i$ for $2\le i\le N$. Define

```math
 \begin{split}
 J_N&=\frac1N\sum_{i=2}^N I(s_i)^{-2},\\
 W_N&=\frac1N\left[B_0+\sum_{j=1}^N A_j+
       \sum_{j>N}2^{-4(j-N)/3} A_j\right].
 \end{split}
```

The last term allows for energy at wavelengths even longer than the nominal sink scale. Then

```math
 \qquad Q^{2/3} J_N\ \le\ C_g' W_N .\qquad \tag{8a}
```

In particular $J_N$ is bounded below if the two normalized moment ratios stay bounded on even a fixed positive fraction of the octaves.

Indeed, abbreviate $`G_2=\|\nabla_h v_{s_i}\|_2,\ H_2=\|u-v_{s_i}\|_2`$. Since $`G_2\le s_i(G_2/s_i+H_2)`$, (7) implies

```math
 \frac{Q^{2/3}}{I(s_i)^2}
 \ \lesssim\ s_i^{-4/3}G_2^2+s_i^{2/3}H_2^2
 \ \le\ 4\sum_{j\ge i}2^{-4(j-i)/3} A_j+
       \sum_{1\le j\le i}2^{-2(i-j)/3} A_j+s_i^{2/3} B_0.
```

The gradient only uses frequencies below $2s_i$, and the complementary filter vanishes up through $s_i$. This proves the second inequality by Parseval. Summing over $i$ costs two convergent geometric series. For $`j>N`$ the first series starts with $2^{-4(j-N)/3}$, which proves (8a).

Compare matched runs at $\delta$ and zero, using the same normalized wavenumbers and $N$. Let $D_N(\delta)$ be $W_N$ formed with $`|B_0(\delta)-B_0(0)|`$ and $`|A_j(\delta)-A_j(0)|`$ instead of the original entries. Suppose in the inner large-box, high-Reynolds-number, receding-sink limit $N\to\infty$ that

```math
 W_N(0)\longrightarrow0,\qquad
 \liminf J_N(\delta)\ge c\,\delta^\kappa,\qquad
 \limsup D_N(\delta)\le C\,\delta^\sigma
```

with constants independent of small $`\delta>0`$. The first condition holds, for example, under the preceding critical spectral envelope with $`m>-5/3`$ and bounded remaining energy. Since $`W_N(\delta)\le W_N(0)+D_N(\delta)`$, **any power onset must satisfy**

```math
 \qquad\beta\ \ge\ \tfrac32(\sigma-\kappa).\qquad \tag{8b}
```

Thus if $J_N$ stays bounded below, linear onset needs a change at least of order $\delta^{2/3}$ in this averaged spectral statistic. A Lipschitz bound on that change gives $\beta\ge3/2$. Conversely, a linear onset and a Lipschitz spectral change would force $\limsup J_N(\delta)\lesssim\delta^{1/3}$, by (8a). This forces $I(s_i)\gtrsim\delta^{-1/6}$ on at least half the octaves in sufficiently long runs, by counting the terms of the sum for $J_N$. Lipschitz continuity on each *fixed* octave with arbitrary octave-dependent constants would not justify the averaged Lipschitz bound.

The energy power $3/2$ reflects the cubic transfer. As a check on the scaling, an envelope $`E_j\le C(s_j^2+P s_j^{-2/3})`$ uniform in $j,N$, with bounded $B_0$, gives $W_N\lesssim P+1/N$. The estimate then gives $Q\lesssim P^{3/2}$ in the inner limit for $J_N$ bounded below. No lower bound on flux follows from this envelope alone.

### Moving crossover and the onset exponent

Let $`k=k_t/k_f\to0`$ denote a putative transition from an infrared range into an $E(s)\sim s$ range. For an explicit sufficient set of **moment** hypotheses take a fixed $`s_0<1/2`$, choose $`S=2^J k\in(s_0/2,s_0]`$, and suppose

```math
 \|\nabla_h v_k\|_3\le C k^2,\qquad
 \|v_{2s}-v_s\|_3\le C s\quad(s=k,2k,\dots,S/2),\qquad
 \|u-v_S\|_3\le C
 \tag{9}
```

uniformly on approach. The first bound includes the infrared side. It cannot be inferred from the thermal side alone. For instance the $L^2$ versions of the first two follow if the shell energies are bounded by $C s^2$ above $k$ through $2S$ and by $C k^2(s/k)^{1-p}$ below $k$ for some $`p<3`$. The low-gradient sum then has terms $O(k^4(s/k)^{3-p})$. Bounded corresponding $L^3/L^2$ ratios give the first two bounds in (9). The last bound separately controls the fine scales and the vertically varying part. This example does not assume the inverse-range amplitude is a specified power of $Q$.

Telescoping in (9) costs at most $C\Lambda$ up to any dyadic $\Lambda\in[2k,S]$. Hence

```math
 \boxed{\quad Q\le T_*\lesssim k^2,\qquad |T_\Lambda|\lesssim k^2\Lambda^2,
 \qquad T_*-T_\Lambda\ge Q-C' k^2\Lambda^2 .\quad}
 \tag{10}
```

In particular, if $k\asymp\delta^\gamma$ and $Q\asymp\delta^\beta$, then $\beta\ge2\gamma$. If $T_{Mk}\ge cQ$ for some fixed dyadic $M\ge2$, $`c>0`$, then $\beta\ge4\gamma$. This last condition is a specific locality hypothesis on the **signed** transfer. If $Q/k^4\to\infty$, the residual must carry at least $Q/2$ whenever $2k\le\Lambda\le S$ and $\Lambda\le\sqrt{Q/(2C')}/k$. In this case the ratio of the largest such dyadic cutoff to $k$ diverges. A contribution from high modes or vertically varying modes is necessary even if one allows a growing range of horizontal input scales.

For the proposed $\beta=1$, (9) therefore requires $\gamma\le1/2$, strengthened to $\gamma\le1/4$ under the stated locality condition. If the ratio $`T_*/k^4`$ has two-sided positive bounds with viscous and other uncounted losses $o(k^4)$, then $\beta=4\gamma$ for power laws. This lower estimate on the transfer is extra physics. The upper bounds do not establish it. For an iterated limit, one can first pass to the inner large-box, high-Reynolds-number, receding-sink limit at fixed $`\delta>0`$. The constants in the resulting bounds must stay uniform as $\delta$ decreases.

### Sharpness of the powers in the transfer estimate

For horizontal position $x=(x_1,y)$ on a commensurate torus put $a\ge4k$, $P_1=(a,a)$, $P_2=(a,a-k)$. Consider the horizontal solenoidal field

```math
 U=(k,0)\cos(ky)
 +a(-1,1)\sin(P_1\cdot x)
 +a(-(1-k/a),1)\cos(P_2\cdot x).
```

The first term is $v_k$, and for $\Lambda=2a$ all three are retained in $v_\Lambda$. The only nonzero derivative of $v_k$ is $-k^2\sin(ky)$. In $`U_x U_y`$ the coefficient of $\sin(ky)$ is $-a^2(2-k/a)/2$. Thus

```math
 T_\Lambda=T_*=\tfrac14 k^2a^2(2-k/a).
```

The bounds (9) hold uniformly for $4k\le a\le s_0/4$, because a dyadic difference sees a wave only at comparable scale. Taking $a$ fixed along dyadically decreasing $k=a/2^j$, or taking $a=4k$, realizes the two powers in (10) for the trilinear form. This sharpness claim is kinematic. These test fields are not asserted to be stationary turbulent solutions.

## 4. A fixed-separation test for a power onset

This section gives an independent criterion using velocity statistics. It uses the same two-point energy balance that underlies third-order laws, as in [Xie & Bühler](https://arxiv.org/abs/1906.11935) for isotropic bidirectional transfer and [Bedrossian, Coti Zelati, Punshon-Smith & Weber](https://arxiv.org/abs/1905.03299) for two-dimensional cascade laws. Here we average over vertical displacements, keep the full nonlinear transfer, remove an unknown forcing coefficient, and bound the effect of a finite drag band.

Use $k_f=1$ and keep $\epsilon$ explicit. Suppose forcing work in vertically constant modes is supported at horizontal radius 1, with unknown total $b\epsilon$. Allow arbitrary injection in modes with nonzero vertical wavenumber. Assume the counted drag acts on vertically constant modes at horizontal radii $`\le\rho<1`$ and that there is no other drag on the vertical mean. Let $\mu$ be the nonnegative drag power measure divided by $\epsilon$, in the variable $z=|\xi|^2$ for horizontal frequency $\xi$. Thus $`\mu([0,\rho^2])=Q`$. Known extra drag on the mean can be subtracted exactly like the viscosity below.

For a horizontal unit vector $n$ and vertical shift $h$, put

```math
 \Delta u=u(x+rn,x_3+h)-u(x,x_3),\quad
 Y(r)=\mathbb E\langle (\Delta u_h\cdot n)|\Delta u|^2\rangle_{x,x_3,n,h},
 \quad S_2(r)=\mathbb E\langle|\Delta u|^2\rangle_{x,x_3,n,h}.
```

Here $x$ is horizontal, the subscript on $\Delta u_h$ means horizontal components, and the means include uniform $n$ on the circle and $h$ on one full vertical period. Define

```math
 A(r)=\frac{Y(r)}{2r\epsilon}-\frac{\nu S_2'(r)}{r\epsilon},\qquad
 F(x)=\sum_{j=0}^{\infty}\frac{(-x)^j}{4^j j!(j+1)!}.
```

Assume ordinary viscosity and the stationary energy inequality including all drag and viscous losses. The formulas hold for Galerkin solutions with finite third moments or full stationary solutions admitting the two-point balance below, for example with finite space-time ensemble $L^3$, finite mean dissipation and the usual weak momentum equation with integrable work correlations. Spatial means remove any need for statistical homogeneity. Angular averaging requires no isotropy.

### Theorem 3. Bounds and response

For every $`0<a\le1`$, define

```math
 D_a=F(a^2)-F(4a^2),\qquad
 X_a=\frac{F(a^2) A(2a)-F(4a^2) A(a)}{D_a},\qquad
 K_a(z)=\frac{F(a^2) F(4a^2z)-F(4a^2) F(a^2z)}{D_a}.
```

Then

```math
 \boxed{\quad \tfrac49(1-\rho^2)Q\le K_a(\rho^2)Q
 \le X_a=\int K_a(z)\,d\mu(z)\le Q .\quad}
 \tag{11}
```

In particular $`X_a\le Q\le X_a/K_a(\rho^2)`$ with no additive background. The endpoints of this last interval are optimal for these two observations with unrestricted unknown $b$ and arbitrary positive measures on the band. A mean-zero periodic field has no atom at zero, so that endpoint can be a limiting one.

**Two-point identity.** For a full displacement $y$, use primes for values at $x+y$, and initially average only over base points and realizations. The displacement divergence of $\langle(u'-u)|u'-u|^2\rangle$ equals
$-2\langle u\cdot (u'\cdot\nabla')u'+u'\cdot(u\cdot\nabla)u\rangle$.
To see this expand the cube. Derivatives of the pure one-point terms and of the two terms containing just one vector at one point times the squared speed at the other vanish by periodicity and incompressibility. Differentiate the two cross terms and move a derivative to the unprimed point by integration by parts. Pressure correlations drop by the same argument. Stationarity of $\langle u\cdot u'\rangle$ now makes the divergence equal to four times the symmetrized dissipation correlation minus four times the symmetrized work correlation. For additive white noise the latter is $`\frac12\sum_j\langle g_j(x)\cdot g_j(x+y)\rangle`$ by the quadratic variation term. For Galerkin flow the projection disappears when paired with a translated retained field. For weak solutions the calculation can first be made with a smooth displacement test, equivalently by taking finite Fourier sums in the correlation balance. The cubic products converge against smooth tests by Hölder, and translations are continuous in $L^3$. For the vertical mean the dissipation and shell work correlations have absolutely summable Fourier coefficients, hence are continuous. Smoothing disk indicators in the following integration therefore gives the same identity.

Averaging over vertical shift kills the vertical derivative and retains only zero vertical frequency in the two correlations on the right. The horizontal disk average of the divergence is $2Y(r)/r$ by the boundary integral. The disk average of a Fourier phase is $F(r^2|\xi|^2)$. Indeed expand the exponential on the unit disk and average its even powers, using $\langle\cos^{2j}\theta\rangle=\binom{2j}{j}/4^j$ from the binomial formula and radial mean $1/(j+1)$. If $C(r)$ is the circle and vertical-shift averaged velocity correlation, the disk average of its negative horizontal Laplacian is $-2C'(r)/r=S_2'(r)/r$. This proves

```math
 A(r)=\int F(r^2z)\,d\mu(z)-bF(r^2).
 \tag{12}
```

In particular the cubic statistic must be formed **before** vertical averaging. The cubic statistic of $U$ alone loses the stress of the three-dimensional fluctuations. The viscous correction is measurable. Its absolute value is at most $`2\sqrt{\nu\mathbb E\|U\|_2^2/\epsilon}/r`$ by differentiating the mean correlation, Cauchy–Schwarz and the energy inequality. It may be dropped in a limit where this bound tends to zero at fixed $r$, or where the correction is directly shown negligible. For relative errors near onset it must be small compared with $Q$ after combination.

**Positivity and sharpness.** Substitution cancels $b$. On $0\le x\le4$, alternating series give $1-x/8\le F(x)\le1$ and $1/12\le1/8-x/96\le -F'(x)\le1/8$. The successive absolute term ratios are $`x/[4(j+1)(j+2)]`$ for $F$ and $`x/[4(j+1)(j+3)]`$ starting at $j=0$ for its derivative. Hence $a^2/4\le D_a\le3a^2/8$, and on $[0,1]$,

```math
 -K_a'(z)\ \ge\
 \frac{a^2}{D_a}\left[4(7/8)(1/12)-1/8\right]\ \ge\ 4/9 .
```

Since $`K_a(0)=1,\ K_a(1)=0`$, (11) follows. For given observations with $`X_a>0`$, a point mass of size $`X_a/K_a(z)`$ at either endpoint $z$ reproduces $X_a$. Choosing $b$ to match $A(a)$ then matches $A(2a)$ automatically. This is optimality for the inverse problem (12), without asserting dynamical realizability of the extremizers. If the two $A$'s have absolute errors at most $\eta$, the error of $X_a$ is at most $8\eta/a^2$. If there is extra uncorrected mean drag of normalized mass $\eta$ outside the band, the same additive error bound holds since a disk average of a phase has modulus at most one. A receding band has $K_a(\rho^2)\to1$.

**Consequences for onset.** Take any fixed $a$. With a uniform gap $`\rho<1`$, $Q$ and $X_a$ vanish together, have the same log-log exponent whenever one exists, and have the same two-sided power bounds. These statements survive any limit in which the corresponding statistics converge. Suppose the limiting $Q$ vanishes for $\delta\le0$.

* If the limiting $A(a)$ and $A(2a)$ are differentiable across zero, $X_a'(0)=0$ and $Q=o(\delta)$. If both are $C^{1,\eta}$ there, $`0<\eta\le1`$, then $Q=O(\delta^{1+\eta})$ by integrating the Hölder derivative. Thus an onset $Q\sim C\delta$, $`C>0`$, demands a failure of differentiability across zero for at least one member of **each** pair. This conclusion concerns the limiting statistics. There is a finite-size test of the loss of regularity. Suppose $X_a$ of a finite run is twice continuously differentiable in height coordinate $\delta$, with $Q(0)\le e$ and $Q(h)\ge c h^\beta$ at a positive $h$. Then

```math
  \sup_{[-h,h]}|X_a''|\ \ge\
  \frac{K_a(\rho^2)c h^\beta-2e}{h^2}.
```

  Indeed $X_a(-h)\ge0$, so (11) bounds the centered second difference from below. Its integral representation against the triangular weight $h-|s|$ bounds it above by $h^2\sup|X_a''|$. If the growth estimate holds at $h=(4e/(c K_a(\rho^2)))^{1/\beta}$ for positive $e\downarrow0$, the required curvature grows at least as $e^{1-2/\beta}$ for $`\beta<2`$.
* For a receding band in the inner limit, $X_a=Q$ in that limit. A strictly positive finite right derivative of $X_a$ suffices for $\beta=1$ and gives its prefactor. For a finite-width band one pair need only give comparability. For example, varying the position of a point mass in (12) can keep $X_a/\delta$ constant while $Q/\delta$ oscillates.
* More generally let $`f(\delta)>0`$ tend to zero. Suppose $X_a/f(\delta)$ has a finite limit for every $a$ in a set in $(0,1]$ with an accumulation point in $[0,1]$, and at one of them the limit is positive. Then **$Q/f(\delta)$ has a finite positive limit**, with no assumed limiting shape for the normalized drag spectrum. This applies in particular to right derivatives with $f(\delta)=\delta$.

To prove the last claim, (11) bounds the masses of $\mu/f$ above and away from zero. Along any sequence take a diagonal subsequence on which every moment converges, using boundedness of each real moment. Compare any two such subsequences and let $m_j$ be the difference of the limiting moments of order $j$. Then $|m_j|\le C\rho^{2j}$. Define the entire series $L(x)$ by replacing the numerator $(-x)^j$ of $F$ with $m_j(-x)^j$. Absolute convergence permits passage to the subsequential limits term by term. Equality of the observed limits gives

```math
 F(x)L(4x)-F(4x)L(x)=0\qquad (x=a^2).
```

An analytic function with accumulating zeros vanishes identically, since any first nonzero Taylor coefficient would isolate its zero. Near zero $L/F$ is analytic and unchanged by $x\mapsto4x$, so every coefficient of positive degree vanishes. Thus $L=m_0 F$, all $`m_j=m_0`$, and $`\rho<1`$ forces $m_0=0$. This proves uniqueness of the limiting mass. The same proof works after an inner limit by extracting the bounded moments of the unnormalized measures first. It requires convergence of the indicated observables, not convergence of the velocity fields.

## 5. What remains open

The fixed-sink lower bound gives a mechanism for rounding independent of ordinary Reynolds number and box size for the stated class. It does not apply automatically to the deterministic or reduced-model runs in the sources. The spectral and response tests constrain a genuine onset in other limits. Neither the rate of motion of the spectral crossover nor the required singular response in height has been derived for the turbulent ensemble in the question. In particular, a fit of the drag power alone cannot distinguish all these mechanisms. Establishing a finite $H_c$ and computing $\beta$ for the intended separated-cascade limit remain open here.

The accompanying verifier checks finite identities, constant bounds, and counterchecks for the arguments above using rational arithmetic and rigorous series brackets. It does not run a turbulence simulation or certify the moment hypotheses.
